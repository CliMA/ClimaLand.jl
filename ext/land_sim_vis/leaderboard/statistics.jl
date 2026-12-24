import ClimaAnalysis
import Dates
import Statistics

"""
    _land_intersection_mask(vars...)

Return a masking function that sets every cell outside the intersection of the
land areas of `vars` to `NaN`.
"""
function _land_intersection_mask(vars...)
    # The sum is NaN if either the sim or obs value is NaN
    footprint = ClimaAnalysis.propagate_nans(sum(vars); dims = "time")
    outside = isnan.(footprint.data)
    return function (var)
        data = copy(var.data)
        data[outside] .= NaN
        return ClimaAnalysis.remake(var; data)
    end
end

"""
    _area_mean_series(sim, obs)

Return `(dates, sim_mean, obs_mean)`: the date of every output time and the
lonlat-weighted mean of `sim` and `obs` there over their non-`NaN` cells.

`sim` and `obs` are expected to cover the same cells (see
`_land_intersection_mask`), so the SIM/OBS gap here matches the global bias in
the ANN column.
"""
function _area_mean_series(sim, obs)
    area_mean(var) = vec(ClimaAnalysis.weighted_average_lonlat(var).data)
    return (ClimaAnalysis.dates(sim), area_mean(sim), area_mean(obs))
end

"""
    _hemisphere_mask(var, hemisphere)

Return a copy of `var` with every cell outside the northern (`:NH`) or southern
(`:SH`) `hemisphere` set to `NaN`. A latitude row centered on the equator counts
as northern, so the two hemispheres partition the globe.
"""
function _hemisphere_mask(var, hemisphere)
    hemisphere in (:NH, :SH) ||
        error("hemisphere must be :NH or :SH, got $(repr(hemisphere))")
    # Grid latitudes can miss zero by round-off.
    north = ClimaAnalysis.latitudes(var) .>= -1e-6
    outside = findall(hemisphere == :NH ? .!north : north)
    # Masked rather than windowed: `weighted_average_lonlat` takes latitudes
    # that are all negative to be in radians and warns.
    masked = deepcopy(var)
    isempty(outside) && return masked
    outside_var = ClimaAnalysis.view_select(
        masked;
        by = ClimaAnalysis.Index(),
        lat = outside,
    )
    fill!(outside_var.data, NaN)
    return masked
end

"""
    _monthly_climatology(dates, sim_mean, obs_mean)

Return `(sim_monthly, obs_monthly, sim_spread, obs_spread)`, each a 12-element
vector indexed by calendar month. The first two are the climatology of the
area means from `_area_mean_series`; the last two their standard deviation
across years, drawn as the interannual band on the MON panels. Months with no
valid sample are `NaN`, months sampled in a single year get a spread of zero.
"""
function _monthly_climatology(dates, sim_mean, obs_mean)
    isempty(dates) && return ntuple(_ -> fill(NaN, 12), 4)
    months = Dates.month.(dates)
    out_sim, out_obs = fill(NaN, 12), fill(NaN, 12)
    spread_sim, spread_obs = fill(NaN, 12), fill(NaN, 12)
    for m in 1:12
        idxs = findall(==(m), months)
        isempty(idxs) && continue
        for (mean_vals, means, spreads) in
            ((sim_mean, out_sim, spread_sim), (obs_mean, out_obs, spread_obs))
            vals = filter(isfinite, mean_vals[idxs])
            isempty(vals) && continue
            means[m] = sum(vals) / length(vals)
            spreads[m] = length(vals) > 1 ? Statistics.std(vals) : 0.0
        end
    end
    return (out_sim, out_obs, spread_sim, spread_obs)
end

"""
    _annual_means(dates, sim_global, obs_global)

Return `(years, sim_annual, obs_annual)`, one entry per calendar year of the
global means from `_area_mean_series`.

Only years covering all twelve months in both series contribute: a partial
year's mean is aliased by whichever part of the seasonal cycle it sampled. Each
month is weighted by its length.
"""
function _annual_means(dates, sim_global, obs_global)
    years, sim_annual, obs_annual = Int[], Float64[], Float64[]
    for year in sort(unique(Dates.year.(dates)))
        idxs = findall(d -> Dates.year(d) == year, dates)
        valid = filter(
            i -> isfinite(sim_global[i]) && isfinite(obs_global[i]),
            idxs,
        )
        length(unique(Dates.month.(dates[valid]))) == 12 || continue
        weights = Dates.daysinmonth.(dates[valid])
        push!(years, year)
        push!(sim_annual, sum(weights .* sim_global[valid]) / sum(weights))
        push!(obs_annual, sum(weights .* obs_global[valid]) / sum(weights))
    end
    return (years, sim_annual, obs_annual)
end

"""
    _zonal_means(var)

Return `(latitudes, values)` for the zonal (longitudinal) mean of the
time-averaged `var`. Latitudes whose band is entirely masked or missing come
back as `NaN`, which `Makie` skips when drawing the line.

All cells in a latitude band subtend the same area, so no area weighting is
needed.
"""
function _zonal_means(var)
    zonal = ClimaAnalysis.average_lon(var)
    return (ClimaAnalysis.latitudes(zonal), vec(zonal.data))
end

"""
    _zonal_std(var)

Return the standard deviation over longitude of the time-averaged `var` within
each latitude band, skipping masked cells the way `_zonal_means` does.
"""
function _zonal_std(var)
    # A band holds the whole population of cells at that latitude rather than a
    # sample of it, so the variance is not Bessel-corrected.
    variance = ClimaAnalysis.variance_lon(var; corrected = false)
    return sqrt.(vec(variance.data))
end

"""
    _year_range(var)

Return the years spanned by `var` as a display string, e.g. `"2008–2010"`.
"""
function _year_range(var)
    first_year, last_year = Dates.year.(extrema(ClimaAnalysis.dates(var)))
    return first_year == last_year ? "$first_year" : "$first_year–$last_year"
end

"""
    _interannual_stats(obs_annual, sim_annual)

Return `(slope, intercept, r2, amplitude_ratio)` for the least squares fit of
the simulated annual means on the observed ones, and `std(sim) / std(obs)`.

Both are reported because they answer different questions: r² is whether the
model varies in the right years, the ratio whether it varies by the right
amount. A model can do the first while damping every anomaly.
"""
function _interannual_stats(obs_annual, sim_annual)
    length(obs_annual) < 3 && return ntuple(_ -> NaN, 4)
    obs_var = Statistics.var(obs_annual)
    sim_var = Statistics.var(sim_annual)
    (obs_var == 0 || sim_var == 0) && return ntuple(_ -> NaN, 4)
    slope = Statistics.cov(obs_annual, sim_annual) / obs_var
    intercept =
        Statistics.mean(sim_annual) - slope * Statistics.mean(obs_annual)
    r2 = Statistics.cor(obs_annual, sim_annual)^2
    return (slope, intercept, r2, sqrt(sim_var / obs_var))
end

"""
    error_statistics(sim, obs)

Return the global mean of `sim`, and its global RMSE and bias against `obs`, as
`(; sim_mean, rmse, bias)`.
"""
function error_statistics(sim, obs)
    return (;
        sim_mean = ClimaAnalysis.weighted_average_lonlat(sim).data[],
        rmse = ClimaAnalysis.global_rmse(sim, obs),
        bias = ClimaAnalysis.global_bias(sim, obs),
    )
end

"""
    partition_by_val(val, x_vec, y_vecs...)

Partition `x_vec` and `y_vecs` into subarrays, so that the last value of each
subarray is `val` if possible.

Examples
=========

```jldoctest
julia> partition_by_val(4, [3,4,1,2,3,4,1,2], collect(1:8))
2-element Vector{Vector{Vector{Int64}}}:
 [[3, 4], [1, 2, 3, 4], [1, 2]]
 [[1, 2], [3, 4, 5, 6], [7, 8]]
```
"""
function partition_by_val(val, x_vec, y_vecs...)
    for vec in y_vecs
        length(x_vec) != length(vec) && error(
            "Length of $x_vec ($(length(x_vec))) and length of $vec ($(length(vec))) are not the same",
        )
    end
    start_and_end_indices = vcat(0, findall(==(val), x_vec))
    if !(length(x_vec) in start_and_end_indices)
        push!(start_and_end_indices, length(x_vec))
    end
    vecs = (x_vec, y_vecs...)
    ret_vecs = [Vector{eltype(vec)}[] for vec in vecs]
    for idx in eachindex(start_and_end_indices[1:(end - 1)])
        for (vec, ret_vec) in zip(vecs, ret_vecs)
            start_idx = start_and_end_indices[idx] + 1
            end_idx = start_and_end_indices[idx + 1]
            push!(ret_vec, vec[start_idx:end_idx])
        end
    end
    return ret_vecs
end

"""
    compute_group_averages(groups, vals)

Return a dictionary mapping values in `groups` to average of the corresponding
values in `vals`.

Examples
=========

```jldoctest
julia> compute_group_averages([1,2,3,4,1,2], [1,2,100,200,11,-2])
Dict{Int64, Float64} with 4 entries:
  4 => 200.0
  2 => 0.0
  3 => 100.0
  1 => 6.0
```
"""
function compute_group_averages(groups, vals)
    length(groups) != length(vals) &&
        error("Length of $groups and $vals are not the same")
    group_to_vals = Dict{eltype(groups), Vector{eltype(vals)}}()
    for (group, val) in zip(groups, vals)
        if group ∉ keys(group_to_vals)
            group_to_vals[group] = [val]
        else
            push!(group_to_vals[group], val)
        end
    end
    return Dict(group => mean(vals) for (group, vals) in group_to_vals)
end
