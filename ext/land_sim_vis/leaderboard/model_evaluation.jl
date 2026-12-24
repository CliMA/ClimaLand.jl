import ClimaAnalysis
import ClimaLand.LandSimVis as LandSimVis
import Dates

const SEASONS = ("ANN", "MAM", "JJA", "SON", "DJF")
const VarPair = Tuple{ClimaAnalysis.OutputVar, ClimaAnalysis.OutputVar}

"""
    LandSimVis.LandModelEvaluation(
        diagnostics_path::AbstractString;
        spinup::Integer = 12,
    )

Construct a `LandModelEvaluation` for the diagnostics in `diagnostics_path`,
leaving out the first `spinup` months of the simulation.
"""
function LandSimVis.LandModelEvaluation(
    diagnostics_path::AbstractString;
    spinup::Integer = 12,
)
    return LandSimVis.LandModelEvaluation(
        String(diagnostics_path),
        Int(spinup),
        Dict{Tuple{String, String}, Union{Nothing, VarPair}}(),
        Dict{Tuple{String, String, String}, Union{Nothing, VarPair}}(),
    )
end

"""
    get_data_loader(data_source::AbstractString)

Return the observational data loader for `data_source` (case-insensitive), one
of `"ERA5"`, `"ERA5Partitioning"`, `"Fan2017"`, `"FlagshipCarbonMetrics"`,
`"FlagshipVegetationMetrics"`, or `"ILAMB"`. Errors on anything else.
"""
function get_data_loader(data_source::AbstractString)
    source = uppercase(data_source)
    source == "ERA5" && return ERA5DataLoader()
    source == "ERA5PARTITIONING" && return ERA5DataLoader(;
        era5_to_clima_names = ERA5_PARTITION_TO_CLIMA_NAMES,
    )
    source == "FAN2017" && return Fan2017DataLoader()
    source == "FLAGSHIPCARBONMETRICS" &&
        return FlagshipCarbonMetricsDataLoader()
    source == "FLAGSHIPVEGETATIONMETRICS" &&
        return FlagshipVegetationMetricsDataLoader()
    source == "ILAMB" && return ILAMBDataLoader()
    return error(
        "Unknown data_source \"$data_source\"; expected \"ERA5\", \"ERA5Partitioning\", \"Fan2017\", \"FlagshipCarbonMetrics\", \"FlagshipVegetationMetrics\", or \"ILAMB\".",
    )
end

"""
    monthly_average_names(diagnostics_path::AbstractString)

Return the short names of the diagnostics in `diagnostics_path` that are saved
as monthly averages.
"""
function monthly_average_names(diagnostics_path::AbstractString)
    sim_dir = ClimaAnalysis.SimDir(diagnostics_path)
    return filter(collect(ClimaAnalysis.available_vars(sim_dir))) do short_name
        reductions = ClimaAnalysis.available_reductions(sim_dir; short_name)
        "average" in reductions && "1M" in ClimaAnalysis.available_periods(
            sim_dir;
            short_name,
            reduction = "average",
        )
    end
end

"""
    comparable_vars(
        model_eval::LandSimVis.LandModelEvaluation,
        data_source::AbstractString,
    )

Return the sorted short names of the variables that the simulation saves as
monthly averages and that `data_source` has observations of.
"""
function comparable_vars(
    model_eval::LandSimVis.LandModelEvaluation,
    data_source::AbstractString,
)
    return sort(
        intersect(
            monthly_average_names(model_eval.diagnostics_path),
            available_vars(get_data_loader(data_source)),
        ),
    )
end

"""
    LandSimVis.monthly_paired_vars(
        model_eval::LandSimVis.LandModelEvaluation,
        data_source::AbstractString,
        short_name::AbstractString,
    )

Return the monthly simulation and observational `OutputVar`s of `short_name`,
preprocessed for comparison, as `(sim, obs)`, or `nothing` if they can't be
compared. The observations come from `data_source` (see `get_data_loader`).

The "Preprocessing" and "Missing data" sections of the "Leaderboard" page in the
ClimaLand documentation list the preprocessing steps and what happens when data
is missing.
"""
function LandSimVis.monthly_paired_vars(
    model_eval::LandSimVis.LandModelEvaluation,
    data_source::AbstractString,
    short_name::AbstractString,
)
    # Failures are cached as nothing, so a variable loads and warns once
    return get!(model_eval.monthly_pairs, (data_source, short_name)) do
        vars = load_vars(model_eval.diagnostics_path, data_source, short_name)
        isnothing(vars) ? nothing :
        make_monthly_pair(vars...; model_eval.spinup)
    end
end

"""
    LandSimVis.paired_vars(
        model_eval::LandSimVis.LandModelEvaluation,
        data_source::AbstractString,
        short_name::AbstractString,
        season::AbstractString,
    )

Return the time averages over `season` of the variables from
`LandSimVis.monthly_paired_vars` as `(sim, obs)`, or `nothing` if they can't be
compared.

`season` is one of `"ANN"`, `"MAM"`, `"JJA"`, `"SON"`, and `"DJF"`.
"""
function LandSimVis.paired_vars(
    model_eval::LandSimVis.LandModelEvaluation,
    data_source::AbstractString,
    short_name::AbstractString,
    season::AbstractString,
)
    season in SEASONS || error("season ($season) must be one of $SEASONS")
    return get!(
        model_eval.seasonal_pairs,
        (data_source, short_name, season),
    ) do
        pair = LandSimVis.monthly_paired_vars(
            model_eval,
            data_source,
            short_name,
        )
        isnothing(pair) ? nothing : average_over_season(pair..., season)
    end
end

"""
    LandSimVis.paired_vars(
        model_eval::LandSimVis.LandModelEvaluation,
        data_source::AbstractString,
        short_name::AbstractString,
        month::Dates.TimeType,
    )

Return the variables from `LandSimVis.monthly_paired_vars` in the calendar month
of the date `month` as `(sim, obs)`, or `nothing` if they can't be compared.
"""
function LandSimVis.paired_vars(
    model_eval::LandSimVis.LandModelEvaluation,
    data_source::AbstractString,
    short_name::AbstractString,
    month::Dates.TimeType,
)
    pair = LandSimVis.monthly_paired_vars(model_eval, data_source, short_name)
    isnothing(pair) && return nothing
    dates = ClimaAnalysis.dates(first(pair))
    index = findfirst(
        date -> Dates.yearmonth(date) == Dates.yearmonth(month),
        dates,
    )
    isnothing(index) && return nothing
    return slice_time(pair, index)
end

"""
    slice_time(pair, index)

Return the simulation and observational `OutputVar`s in `pair` at the time with
the index `index`.
"""
function slice_time(pair, index)
    return map(
        var -> ClimaAnalysis.slice(
            var;
            by = ClimaAnalysis.Index(),
            time = index,
        ),
        pair,
    )
end

"""
    load_vars(
        diagnostics_path::AbstractString,
        data_source::AbstractString,
        short_name::AbstractString,
    )

Return the monthly simulation and observational `OutputVar`s of `short_name` as
`(sim, obs)`, or `nothing` with a warning if either is missing. The observations
stay on their own grid.
"""
function load_vars(
    diagnostics_path::AbstractString,
    data_source::AbstractString,
    short_name::AbstractString,
)
    if !(short_name in monthly_average_names(diagnostics_path))
        @warn "Skipping $short_name: no monthly averages in $diagnostics_path"
        return nothing
    end
    data_loader = get_data_loader(data_source)
    if !(short_name in available_vars(data_loader))
        @warn "Skipping $short_name: no observations in $data_source"
        return nothing
    end
    sim = load_sim_var(diagnostics_path, short_name)
    return sim, get(data_loader, String(short_name))
end

"""
    load_sim_var(diagnostics_path::AbstractString, short_name::AbstractString)

Return the monthly averages of `short_name` in `diagnostics_path`, preprocessed
to match the conventions of the observations.
"""
function load_sim_var(
    diagnostics_path::AbstractString,
    short_name::AbstractString,
)
    sim = get(
        ClimaAnalysis.SimDir(diagnostics_path);
        short_name = String(short_name),
        reduction = "average",
        period = "1M",
    )
    return preprocess_sim_var(sim)
end

"""
    remove_spinup(sim::ClimaAnalysis.OutputVar, spinup::Integer)

Return `sim` without its first `spinup` calendar months. Errors if no month is
left.
"""
function remove_spinup(sim::ClimaAnalysis.OutputVar, spinup::Integer)
    dates = ClimaAnalysis.dates(sim)
    first_index = findfirst(>=(first(dates) + Dates.Month(spinup)), dates)
    isnothing(first_index) && error(
        "A spinup of $spinup months leaves no month of $(ClimaAnalysis.short_name(sim)), which goes from $(first(dates)) to $(last(dates))",
    )
    return ClimaAnalysis.window(
        sim,
        "time";
        left = first_index,
        by = ClimaAnalysis.Index(),
    )
end

"""
    window_dates(var::ClimaAnalysis.OutputVar, first_date, last_date)

Return `var` at its dates from `first_date` to `last_date`, both included, or
`nothing` if it has none.
"""
function window_dates(var::ClimaAnalysis.OutputVar, first_date, last_date)
    indices =
        findall(d -> first_date <= d <= last_date, ClimaAnalysis.dates(var))
    isempty(indices) && return nothing
    return ClimaAnalysis.window(
        var,
        "time";
        left = first(indices),
        right = last(indices),
        by = ClimaAnalysis.Index(),
    )
end

"""
    make_monthly_pair(
        sim::ClimaAnalysis.OutputVar,
        obs::ClimaAnalysis.OutputVar;
        spinup::Integer,
    )

Return the monthly simulation and observational `OutputVar`s on the grid of
`sim` and over the same months and land cells as `(sim, obs)`, or `nothing` with
a warning if the observations don't overlap the simulation after its first
`spinup` months.

An `obs` without a time dimension is compared with every month of `sim`.
"""
function make_monthly_pair(
    sim::ClimaAnalysis.OutputVar,
    obs::ClimaAnalysis.OutputVar;
    spinup::Integer,
)
    sim = remove_spinup(sim, spinup)
    if ClimaAnalysis.has_time(obs)
        sim = limit_to_observed_months(sim, obs)
        isnothing(sim) && return nothing
        obs = ClimaAnalysis.resampled_as(obs, sim; nan_threshold = 0.5)
    else
        obs = repeat_over_times(obs, sim)
    end
    mask_fn = _land_intersection_mask(sim, obs)
    return mask_fn(sim), mask_fn(obs)
end

"""
    limit_to_observed_months(
        sim::ClimaAnalysis.OutputVar,
        obs::ClimaAnalysis.OutputVar,
    )

Return `sim` over the period that `obs` covers, with a warning if that leaves
out months of `sim`, or `nothing` with a warning if it leaves out all of them.
"""
function limit_to_observed_months(
    sim::ClimaAnalysis.OutputVar,
    obs::ClimaAnalysis.OutputVar,
)
    short_name = ClimaAnalysis.short_name(sim)
    sim_dates, obs_dates = ClimaAnalysis.dates(sim), ClimaAnalysis.dates(obs)
    observed = window_dates(sim, first(obs_dates), last(obs_dates))
    if isnothing(observed)
        @warn "Skipping $short_name: the observations ($(first(obs_dates)) to $(last(obs_dates))) don't overlap the simulation after spinup ($(first(sim_dates)) to $(last(sim_dates)))"
        return nothing
    end
    dates = ClimaAnalysis.dates(observed)
    length(dates) < length(sim_dates) &&
        @warn "Comparing $short_name only over the months with observations, $(first(dates)) to $(last(dates))"
    return observed
end

"""
    average_over_season(
        sim::ClimaAnalysis.OutputVar,
        obs::ClimaAnalysis.OutputVar,
        season::AbstractString,
    )

Return the time averages of `sim` and `obs` over the months in `season` as
`(sim, obs)`, or `nothing` if no month of `sim` is in `season`.

`season` is `"ANN"` for all the months, or one of `"MAM"`, `"JJA"`, `"SON"`, and
`"DJF"`. `sim` and `obs` must have the same dates, as they do after
`make_monthly_pair`.
"""
function average_over_season(
    sim::ClimaAnalysis.OutputVar,
    obs::ClimaAnalysis.OutputVar,
    season::AbstractString,
)
    if season != "ANN"
        sim = only(ClimaAnalysis.split_by_season(sim; seasons = (season,)))
        obs = only(ClimaAnalysis.split_by_season(obs; seasons = (season,)))
        isempty(sim) && return nothing
    end
    return ClimaAnalysis.average_time(sim), ClimaAnalysis.average_time(obs)
end

"""
    annual_global_rmse(
        model_eval::LandSimVis.LandModelEvaluation,
        data_source::AbstractString,
        short_name::AbstractString,
    )

Return the global RMSE of `short_name` averaged over the whole year against
`data_source`, or `NaN` if it can't be compared.
"""
function annual_global_rmse(
    model_eval::LandSimVis.LandModelEvaluation,
    data_source::AbstractString,
    short_name::AbstractString,
)
    pair = LandSimVis.paired_vars(model_eval, data_source, short_name, "ANN")
    return isnothing(pair) ? NaN : ClimaAnalysis.global_rmse(pair...)
end

"""
    LandSimVis.write_rmses(
        path::AbstractString,
        model_eval::LandSimVis.LandModelEvaluation,
        data_source::AbstractString,
        short_names = comparable_vars(model_eval, data_source),
    )

Write the global RMSE and bias of each variable in `short_names` and each season
against `data_source` to the CSV file `path`, so the numbers can be followed as a
time series across runs. The table is also printed to the log, which outlives
the job's artifacts.

The columns are `short_name`, `season`, `data_source`, `rmse`, `bias`, and
`units`. Seasons without data are `NaN`. Variables that can't be compared over
the whole year (`"ANN"`) are left out.
"""
function LandSimVis.write_rmses(
    path::AbstractString,
    model_eval::LandSimVis.LandModelEvaluation,
    data_source::AbstractString,
    short_names = comparable_vars(model_eval, data_source),
)
    get_season(short_name, season) =
        LandSimVis.paired_vars(model_eval, data_source, short_name, season)
    short_names =
        filter(name -> !isnothing(get_season(name, "ANN")), short_names)
    open(path, "w") do io
        println(io, "short_name,season,data_source,rmse,bias,units")
        for short_name in sort(short_names), season in SEASONS
            pair = get_season(short_name, season)
            rmse, bias, units =
                isnothing(pair) ? (NaN, NaN, "") :
                (
                    ClimaAnalysis.global_rmse(pair...),
                    ClimaAnalysis.global_bias(pair...),
                    ClimaAnalysis.units(first(pair)),
                )
            row = (short_name, season, data_source, rmse, bias, "\"$units\"")
            println(io, join(row, ","))
        end
    end
    @info "$(basename(path)):\n$(rstrip(read(path, String)))"
    return nothing
end
