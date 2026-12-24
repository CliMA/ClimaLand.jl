import CairoMakie
import ClimaAnalysis
import ClimaLand.LandSimVis as LandSimVis
import Dates

"""
    get_compare_vars_biases_plot_extrema(; annual = false)

Return a dictionary mapping short names to ranges for the bias plots.

If `annual = true`, the limits are tightened since the errors in annual means
are smaller.

Each key is the short name of a variable, and each value a tuple
`(lower, upper)` with the color scale bounds of its bias plots. A variable
without an entry gets a range symmetric about zero up to its largest absolute
bias.
"""
function get_compare_vars_biases_plot_extrema(; annual = false)
    factor = annual ? 1 / sqrt(2) : 1.0 # treats each season as ~ independent
    compare_vars_biases_plot_extrema = Dict(
        "et" => (-2.0, 2.0) .* factor,
        "gpp" => (-6.0, 6.0) .* factor,
        "er" => (-6.0, 6.0) .* factor,
        "nee" => (-4.0, 4.0) .* factor,
        "hr" => (-4.0, 4.0) .* factor,
        "lwu" => (-25.0, 25.0) .* factor,
        "shf" => (-25.0, 25.0) .* factor,
        "lhf" => (-25.0, 25.0) .* factor,
        "swu" => (-25.0, 25.0) .* factor,
        "lai" => (-3.0, 3.0) .* factor,
        "fc3" => (-1.0, 1.0) .* factor,
        "ftr" => (-1.0, 1.0) .* factor,
        "cveg" => (-15.0, 15.0) .* factor,
    )
    return compare_vars_biases_plot_extrema
end

"""
    symmetric_colorrange(data)

Return a color range symmetric about zero, from minus to plus the largest
absolute value in `data`, ignoring NaNs, or `(-1, 1)` if that value is zero.
"""
function symmetric_colorrange(data)
    bound = maximum(x -> isnan(x) ? zero(x) : abs(x), data)
    return iszero(bound) ? (-1, 1) : (-bound, bound)
end

"""
    LandSimVis.plot_bias_map!(
        place,
        model_eval::LandSimVis.LandModelEvaluation,
        data_source::AbstractString,
        short_name::AbstractString,
        period::Union{AbstractString, Dates.TimeType};
        colorrange = nothing,
    )

Plot the bias (simulation minus observations) of `short_name` against
`data_source` over `period` on a globe with a colorbar, in the grid position
`place`. The title gives the global RMSE and the global bias.

`period` is a season, as in `LandSimVis.paired_vars`, or a date in the month to
plot. The default `colorrange` is that of
`get_compare_vars_biases_plot_extrema`.
"""
function LandSimVis.plot_bias_map!(
    place::Place,
    model_eval::LandSimVis.LandModelEvaluation,
    data_source::AbstractString,
    short_name::AbstractString,
    period::Union{AbstractString, Dates.TimeType};
    colorrange = nothing,
)
    sim, obs = get_pair(model_eval, data_source, short_name, period)
    if period isa AbstractString
        # Copied, as `sim` is cached in `model_eval`
        sim = ClimaAnalysis.remake(sim)
        ClimaAnalysis.set_short_name!(sim, "mean $short_name")
    end
    colorrange = something(
        colorrange,
        get(get_compare_vars_biases_plot_extrema(), short_name, nothing),
        symmetric_colorrange(sim.data .- obs.data),
    )
    ClimaAnalysis.Visualize.plot_bias_on_globe!(
        CairoMakie.GridLayout(place),
        sim,
        obs;
        cmap_extrema = colorrange,
    )
    return nothing
end

"""
    LandSimVis.make_bias_plots(
        model_eval::LandSimVis.LandModelEvaluation,
        file_name::AbstractString,
        data_source::AbstractString,
        short_names = comparable_vars(model_eval, data_source);
        seasons = SEASONS,
    )

Save to `file_name` a figure of the biases against `data_source` (see
`LandSimVis.plot_bias_map!`), with a row for each variable in `short_names` and
a column for each season in `seasons`.

Variables and seasons that can't be compared are left out. If none is left, no
figure is saved and `nothing` is returned.
"""
function LandSimVis.make_bias_plots(
    model_eval::LandSimVis.LandModelEvaluation,
    file_name::AbstractString,
    data_source::AbstractString,
    short_names = comparable_vars(model_eval, data_source);
    seasons = SEASONS,
)
    can_compare(name, season) = has_pair(model_eval, data_source, name, season)
    short_names =
        filter(name -> any(s -> can_compare(name, s), seasons), short_names)
    seasons =
        filter(s -> any(name -> can_compare(name, s), short_names), seasons)
    isempty(short_names) && return nothing
    fig = labeled_figure(
        "Annual and seasonal biases over all years excluding spin up ($(model_eval.spinup) months)",
        short_names,
        seasons,
    )
    for (row, short_name) in enumerate(short_names),
        (col, season) in enumerate(seasons)

        can_compare(short_name, season) || continue
        LandSimVis.plot_bias_map!(
            fig[row, col],
            model_eval,
            data_source,
            short_name,
            season,
        )
    end
    CairoMakie.save(file_name, fig)
    return fig
end

"""
    LandSimVis.make_monthly_bias_plots(
        model_eval::LandSimVis.LandModelEvaluation,
        file_name::AbstractString,
        data_source::AbstractString,
        short_name::AbstractString,
    )

Save to `file_name` a figure of the biases of `short_name` against `data_source`
(see `LandSimVis.plot_bias_map!`) in each of the last twelve months that can be
compared.

If no month can be compared, no figure is saved and `nothing` is returned.
"""
function LandSimVis.make_monthly_bias_plots(
    model_eval::LandSimVis.LandModelEvaluation,
    file_name::AbstractString,
    data_source::AbstractString,
    short_name::AbstractString,
)
    pair = LandSimVis.monthly_paired_vars(model_eval, data_source, short_name)
    isnothing(pair) && return nothing
    months = last(ClimaAnalysis.dates(first(pair)), 12)
    fig = CairoMakie.Figure(size = (650 * cld(length(months), 2), 900))
    for (i, month) in enumerate(months)
        col, row = fldmod1(i, 2)
        layout = CairoMakie.GridLayout(fig[row, col])
        CairoMakie.Label(
            layout[0, 1],
            Dates.format(month, "U yyyy"),
            tellwidth = false,
            fontsize = 30,
        )
        LandSimVis.plot_bias_map!(
            layout[1, 1],
            model_eval,
            data_source,
            short_name,
            month,
        )
    end
    CairoMakie.save(file_name, fig)
    return fig
end
