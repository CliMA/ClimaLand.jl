import CairoMakie
import ClimaAnalysis
import ClimaLand.LandSimVis as LandSimVis
import Dates

"""
    plot_errors!(place, short_name, units, statistics, groups, group_names; xlabel)

Plot the global mean of the simulation, the global RMSE, and the global bias of
`short_name` on three axes in the grid position `place`.

`statistics` is a time series of the results of `error_statistics`, and `groups`
the index in `group_names` of the month or season of each. Each year is a blue
line, more transparent for earlier years, and the average over the years is an
orange line.
"""
function plot_errors!(
    place,
    short_name,
    units,
    statistics,
    groups,
    group_names;
    xlabel,
)
    layout = CairoMakie.GridLayout(place)
    num_groups = length(group_names)
    for (row, (statistic, title, ylabel)) in enumerate((
        (:sim_mean, "Global sim lonlat averages", "Global lonlat averages"),
        (:rmse, "Global RMSE", "Global RMSE"),
        (:bias, "Global bias", "Global bias"),
    ))
        ax = CairoMakie.Axis(
            layout[row, 1];
            title = "$title for $short_name",
            xlabel,
            ylabel = "$ylabel ($units)",
            xticks = (1:num_groups, group_names),
        )
        series = getproperty.(statistics, statistic)
        groups_by_year, series_by_year =
            partition_by_val(num_groups, groups, series)
        num_years = length(groups_by_year)
        for year in 1:num_years
            CairoMakie.lines!(
                ax,
                groups_by_year[year],
                series_by_year[year];
                color = :blue,
                alpha = year / num_years,
            )
        end
        averages = compute_group_averages(groups, series)
        CairoMakie.lines!(
            ax,
            1:num_groups,
            [get(averages, group, NaN) for group in 1:num_groups];
            color = :orange,
        )
    end
    return nothing
end

"""
    LandSimVis.plot_monthly_errors!(
        place,
        model_eval::LandSimVis.LandModelEvaluation,
        data_source::AbstractString,
        short_name::AbstractString,
    )

Plot the global mean, the global RMSE, and the global bias of the simulated
`short_name` against `data_source` in each month, in the grid position `place`.
See `plot_errors!` for the meaning of the lines.
"""
function LandSimVis.plot_monthly_errors!(
    place::Place,
    model_eval::LandSimVis.LandModelEvaluation,
    data_source::AbstractString,
    short_name::AbstractString,
)
    pair = get_monthly_pair(model_eval, data_source, short_name)
    dates = ClimaAnalysis.dates(first(pair))
    statistics =
        [error_statistics(slice_time(pair, i)...) for i in eachindex(dates)]
    plot_errors!(
        place,
        short_name,
        ClimaAnalysis.units(first(pair)),
        statistics,
        Dates.month.(dates),
        Dates.monthabbr.(1:12);
        xlabel = "Month",
    )
    return nothing
end

"""
    LandSimVis.plot_seasonal_errors!(
        place,
        model_eval::LandSimVis.LandModelEvaluation,
        data_source::AbstractString,
        short_name::AbstractString,
    )

Plot the global mean, the global RMSE, and the global bias of the simulated
`short_name` against `data_source` averaged over each season of each year, in
the grid position `place`. See `plot_errors!` for the meaning of the lines.
"""
function LandSimVis.plot_seasonal_errors!(
    place::Place,
    model_eval::LandSimVis.LandModelEvaluation,
    data_source::AbstractString,
    short_name::AbstractString,
)
    pair = get_monthly_pair(model_eval, data_source, short_name)
    # The averages assume that no month is missing between the first and the last
    sims, obs = map(pair) do var
        ClimaAnalysis.average_time.(
            ClimaAnalysis.split_by_season_across_time(var),
        )
    end
    season_names = ["MAM", "JJA", "SON", "DJF"]
    groups = [
        findfirst(==(sim.attributes["season"]), season_names) for sim in sims
    ]
    plot_errors!(
        place,
        short_name,
        ClimaAnalysis.units(first(pair)),
        error_statistics.(sims, obs),
        groups,
        season_names;
        xlabel = "Season",
    )
    return nothing
end

"""
    make_error_plots(
        plot_panel!,
        model_eval,
        file_name,
        data_source,
        short_names;
        period,
    )

Save to `file_name` a figure with a column for each variable in `short_names`,
drawn by `plot_panel!`, and a legend for the lines of `plot_errors!`. The points
of the lines are a `period` apart, `"month"` or `"season"`.
"""
function make_error_plots(
    plot_panel!,
    model_eval,
    file_name,
    data_source,
    short_names;
    period,
)
    short_names = filter(
        name -> has_pair(model_eval, data_source, name, "ANN"),
        short_names,
    )
    isempty(short_names) && return nothing
    fig = CairoMakie.Figure(size = (250 + 450 * length(short_names), 900))
    panels = CairoMakie.GridLayout(fig[1, 1])
    for (col, short_name) in enumerate(short_names)
        plot_panel!(panels[1, col], model_eval, data_source, short_name)
    end
    CairoMakie.Legend(
        fig[1, 2],
        [
            CairoMakie.LineElement(color = :blue),
            CairoMakie.LineElement(color = :orange),
        ],
        [
            "More transparent - earlier years\nLess transparent - later years",
            "Average over each $period",
        ],
    )
    CairoMakie.save(file_name, fig)
    return fig
end

"""
    LandSimVis.make_monthly_error_plots(
        model_eval::LandSimVis.LandModelEvaluation,
        file_name::AbstractString,
        data_source::AbstractString,
        short_names = comparable_vars(model_eval, data_source),
    )

Save to `file_name` a figure of the monthly errors against `data_source` (see
`LandSimVis.plot_monthly_errors!`), with a column for each variable in
`short_names`.

Variables that can't be compared are left out. If none is left, no figure is
saved and `nothing` is returned.
"""
function LandSimVis.make_monthly_error_plots(
    model_eval::LandSimVis.LandModelEvaluation,
    file_name::AbstractString,
    data_source::AbstractString,
    short_names = comparable_vars(model_eval, data_source),
)
    return make_error_plots(
        LandSimVis.plot_monthly_errors!,
        model_eval,
        file_name,
        data_source,
        short_names;
        period = "month",
    )
end

"""
    LandSimVis.make_seasonal_error_plots(
        model_eval::LandSimVis.LandModelEvaluation,
        file_name::AbstractString,
        data_source::AbstractString,
        short_names = comparable_vars(model_eval, data_source),
    )

Save to `file_name` a figure of the seasonal errors against `data_source` (see
`LandSimVis.plot_seasonal_errors!`), with a column for each variable in
`short_names`.

Variables that can't be compared are left out. If none is left, no figure is
saved and `nothing` is returned.
"""
function LandSimVis.make_seasonal_error_plots(
    model_eval::LandSimVis.LandModelEvaluation,
    file_name::AbstractString,
    data_source::AbstractString,
    short_names = comparable_vars(model_eval, data_source),
)
    return make_error_plots(
        LandSimVis.plot_seasonal_errors!,
        model_eval,
        file_name,
        data_source,
        short_names;
        period = "season",
    )
end
