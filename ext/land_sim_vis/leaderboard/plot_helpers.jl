import CairoMakie
import ClimaAnalysis
import ClimaLand.LandSimVis as LandSimVis
import Dates
import Printf
import Statistics

const Place = Union{CairoMakie.GridPosition, CairoMakie.GridSubposition}

"""Styles of the lines of the simulation and of the observations."""
const SIM_LINE = (; color = :firebrick, linewidth = 4, label = "SIM")
const OBS_LINE = (; color = :black, linewidth = 4, label = "OBS")

"""The months with their initials, as ticks of an axis."""
const MONTH_TICKS = (1:12, first.(Dates.monthname.(1:12), 1))

"""
    get_pair(model_eval, data_source, short_name, period)

Return the pair of simulation and observational `OutputVar`s of `short_name`
over the season or month `period`, or throw an error if it can't be compared.
"""
function get_pair(model_eval, data_source, short_name, period)
    pair = LandSimVis.paired_vars(model_eval, data_source, short_name, period)
    isnothing(pair) &&
        error("No $period data to compare for $short_name with $data_source")
    return pair
end

"""
    get_monthly_pair(model_eval, data_source, short_name)

Return the pair of monthly simulation and observational `OutputVar`s of
`short_name`, or throw an error if it can't be compared.
"""
function get_monthly_pair(model_eval, data_source, short_name)
    pair = LandSimVis.monthly_paired_vars(model_eval, data_source, short_name)
    isnothing(pair) &&
        error("No data to compare for $short_name with $data_source")
    return pair
end

"""
    has_pair(model_eval, data_source, short_name, season)

Return whether `short_name` can be compared with `data_source` over `season`.
"""
function has_pair(model_eval, data_source, short_name, season)
    return !isnothing(
        LandSimVis.paired_vars(model_eval, data_source, short_name, season),
    )
end

"""
    labeled_figure(title, row_labels, col_labels; size)

Return a figure with `title` at the top, `col_labels` above the columns, and
`row_labels` to the left of the rows.

Draw the panels after calling this. Adding a `Label` to a figure that already
holds a `GeoAxis` can send GridLayoutBase into infinite recursion (see
MakieOrg/GeoMakie.jl#330).
"""
function labeled_figure(
    title,
    row_labels,
    col_labels;
    size = (600 * length(col_labels), 400 * length(row_labels)),
)
    fig = CairoMakie.Figure(; size)
    title_layout = CairoMakie.GridLayout(
        fig[-1, 1:length(col_labels)],
        halign = :center,
        tellwidth = false,
    )
    CairoMakie.Label(title_layout[1, 1], title, fontsize = 40)
    for (col, label) in enumerate(col_labels)
        CairoMakie.Label(fig[0, col], label, tellwidth = false, fontsize = 30)
    end
    for (row, label) in enumerate(row_labels)
        CairoMakie.Label(fig[row, 0], label, tellheight = false, fontsize = 30)
    end
    return fig
end

"""
    latitude_axis(place; kwargs...)

Return an axis in `place` with latitude on the vertical axis, to read alongside
the maps. The `kwargs` are passed to `CairoMakie.Axis`.
"""
function latitude_axis(place; kwargs...)
    ax = CairoMakie.Axis(
        place;
        ylabel = "Latitude (degrees)",
        yticks = -90:30:90,
        kwargs...,
    )
    CairoMakie.ylims!(ax, -90, 90)
    return ax
end

"""
    _percentile_contour_kwargs(var; low_q = 0.05, high_q = 0.95, nlevels = 11)

Build a `more_kwargs` dictionary for `ClimaAnalysis.Visualize.contour2D_on_globe!`
that clips the colormap to `[quantile(data, low_q), quantile(data, high_q)]`
and lets `Makie.contourf!` draw extend-arrows for values outside that range.

Returns an empty `Dict` (i.e. fall back to the plotting defaults) when the
field is all-NaN, has fewer than two finite samples, or has a degenerate
percentile range.
"""
function _percentile_contour_kwargs(
    var;
    low_q = 0.05,
    high_q = 0.95,
    nlevels = 11,
)
    vals = filter(isfinite, vec(var.data))
    isempty(vals) && return Dict{Symbol, Any}()
    lo = Statistics.quantile(vals, low_q)
    hi = Statistics.quantile(vals, high_q)
    lo == hi && return Dict{Symbol, Any}()
    levels = collect(range(lo, hi; length = nlevels))
    return Dict(
        :plot =>
            Dict(:levels => levels, :extendhigh => :auto, :extendlow => :auto),
    )
end

"""
    _nee_diverging_contour_kwargs(var, q; nlevels = 21)

Build `more_kwargs` for `contour2D_on_globe!` that uses a diverging
green → white → red colormap centered at zero, so NEE ≈ 0 reads as white,
strong sinks (NEE ≪ 0) as saturated green, and strong sources (NEE ≫ 0)
as saturated red. The half-range is set to the `q`-th percentile of
`|NEE|` so single-cell outliers don't dominate.
"""
function _nee_diverging_contour_kwargs(var, q; nlevels = 21)
    vals = filter(isfinite, vec(var.data))
    isempty(vals) && return Dict{Symbol, Any}()
    bound = Statistics.quantile(abs.(vals), q)
    bound == 0 && return Dict{Symbol, Any}()
    levels = collect(range(-bound, bound; length = nlevels))
    return Dict(
        :plot => Dict(
            :levels => levels,
            :colormap => CairoMakie.cgrad([:darkgreen, :white, :darkred]),
            :extendhigh => :auto,
            :extendlow => :auto,
        ),
    )
end

"""
    _band_interannual_spread!(ax, means, spread, color)

Shade `means ± spread` over the 12 calendar months on `ax`. Months whose mean is
missing stay blank, and a month sampled in a single year contributes no width.
"""
function _band_interannual_spread!(ax, means, spread, color)
    half_width = [isfinite(s) ? s : 0.0 for s in spread]
    all(iszero, half_width) && return nothing
    CairoMakie.band!(
        ax,
        1:12,
        means .- half_width,
        means .+ half_width;
        color = (color, 0.2),
    )
    return nothing
end

"""
    _band_zonal_spread!(ax, values, spread, lats, color)

Shade `values ± spread` against latitude on `ax`, whose value axis is the
horizontal one. Fully masked latitude bands interrupt the shading rather than
being bridged across.
"""
function _band_zonal_spread!(ax, values, spread, lats, color)
    valid = isfinite.(values) .& isfinite.(spread)
    i = firstindex(valid)
    while i <= lastindex(valid)
        if !valid[i]
            i += 1
            continue
        end
        j = i
        while j < lastindex(valid) && valid[j + 1]
            j += 1
        end
        if j > i
            band = i:j
            CairoMakie.band!(
                ax,
                CairoMakie.Point2f.(values[band] .- spread[band], lats[band]),
                CairoMakie.Point2f.(values[band] .+ spread[band], lats[band]);
                color = (color, 0.2),
            )
        end
        i = j + 1
    end
    return nothing
end

"""
The IAV column is only drawn when some variable has more than this many complete
years; below that a scatter of annual means says nothing about year-to-year
variability.
"""
const _MIN_IAV_YEARS = 3

"""
    fit_iav_column!(fig, columns)

Fix the width of the `"IAV"` column of `fig`, if `columns` has one. The axis of
the panel is square, so in a column as wide as a map it would sit in the middle
of a blank margin.
"""
function fit_iav_column!(fig, columns)
    col = findfirst(==("IAV"), columns)
    isnothing(col) && return nothing
    CairoMakie.colsize!(fig.layout, col, CairoMakie.Fixed(420))
    return nothing
end

"""Ends of the blue → red ramp the IAV points are colored by."""
const _IAV_FIRST_YEAR_COLOR = :royalblue
const _IAV_LAST_YEAR_COLOR = :firebrick

"""
    _label_first_and_last_year!(ax, years, xs, ys)

Write the first and last year beside their own points, in the colors at the ends
of the ramp those points are drawn with. This does the work of a colorbar
without spending a strip of the panel on it, and marks where in the cloud the
run started and ended.
"""
function _label_first_and_last_year!(ax, years, xs, ys)
    x_mid, y_mid = Statistics.mean(xs), Statistics.mean(ys)
    for (idx, color) in (
        (firstindex(years), _IAV_FIRST_YEAR_COLOR),
        (lastindex(years), _IAV_LAST_YEAR_COLOR),
    )
        # Grow the label horizontally back towards the middle; endpoints sit in
        # a corner, where a label growing outwards would be clipped.
        outward = ys[idx] > y_mid
        CairoMakie.text!(
            ax,
            xs[idx],
            ys[idx];
            text = string(years[idx]),
            offset = (0, outward ? 10 : -10),
            align = (
                xs[idx] > x_mid ? :right : :left,
                outward ? :bottom : :top,
            ),
            color,
            fontsize = 14,
        )
    end
    return nothing
end

"""
    _plot_interannual!(position, years, sim_annual, obs_annual;
                       label, show_title)

Draw the IAV panel: one point per year of the area-weighted global annual mean,
simulated against observed, with the 1:1 line, the least squares fit and the
statistics from `_interannual_stats`.

Points run blue to red with the year, so a drift shows up as a march along the
cloud. The axes share one range, putting the 1:1 line at 45°.
"""
function _plot_interannual!(
    position,
    years,
    sim_annual,
    obs_annual;
    label,
    show_title,
)
    ax = CairoMakie.Axis(
        position,
        xlabel = "OBS $label",
        ylabel = "SIM $label",
        aspect = CairoMakie.AxisAspect(1),
        title = show_title ?
                "Annual global means, one point per year\n(dashed 1:1, black least squares fit)" :
                "",
    )
    # Leave room above and below the cloud for the year labels.
    lo, hi = extrema(vcat(sim_annual, obs_annual))
    pad = hi > lo ? 0.14 * (hi - lo) : 1.0
    limits = [lo - pad, hi + pad]
    CairoMakie.limits!(ax, limits..., limits...)
    CairoMakie.lines!(ax, limits, limits; color = :gray, linestyle = :dash)
    slope, intercept, r2, amplitude_ratio =
        _interannual_stats(obs_annual, sim_annual)
    isfinite(slope) && CairoMakie.lines!(
        ax,
        limits,
        intercept .+ slope .* limits;
        color = :black,
        linewidth = 2,
    )
    CairoMakie.scatter!(
        ax,
        obs_annual,
        sim_annual;
        color = years,
        colormap = CairoMakie.cgrad([
            _IAV_FIRST_YEAR_COLOR,
            _IAV_LAST_YEAR_COLOR,
        ]),
        colorrange = (first(years), last(years)),
        markersize = 14,
        strokewidth = 0.5,
        strokecolor = :black,
    )
    _label_first_and_last_year!(ax, years, obs_annual, sim_annual)
    # Annotate the corner the cloud leaves free: points above the 1:1 line fill
    # the upper left, points below it the lower right.
    above = Statistics.mean(sim_annual .- obs_annual) > 0
    CairoMakie.text!(
        ax,
        above ? 0.97 : 0.03,
        above ? 0.03 : 0.97;
        text = Printf.@sprintf(
            "slope %.2f\nr² %.2f\nσ_sim/σ_obs %.2f\n%d years",
            slope,
            r2,
            amplitude_ratio,
            length(years),
        ),
        space = :relative,
        align = above ? (:right, :bottom) : (:left, :top),
        fontsize = 18,
    )
    return nothing
end
