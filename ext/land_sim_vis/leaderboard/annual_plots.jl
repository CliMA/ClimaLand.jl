import CairoMakie
import ClimaAnalysis
import ClimaLand.LandSimVis as LandSimVis
import Printf

"""
    LandSimVis.plot_sim_map!(
        place,
        model_eval::LandSimVis.LandModelEvaluation,
        data_source::AbstractString,
        short_name::AbstractString,
        season::AbstractString,
    )

Plot the simulated `short_name` averaged over `season` on a globe with a
colorbar, in the grid position `place`. The title gives the years averaged over
and the range of the data.

The data is over the months and land cells compared with `data_source`.
"""
function LandSimVis.plot_sim_map!(
    place::Place,
    model_eval::LandSimVis.LandModelEvaluation,
    data_source::AbstractString,
    short_name::AbstractString,
    season::AbstractString,
)
    monthly_sim, _ = get_monthly_pair(model_eval, data_source, short_name)
    # Copied, as plotting changes the attributes and the pair is cached
    sim = ClimaAnalysis.remake(
        first(get_pair(model_eval, data_source, short_name, season)),
    )
    ClimaAnalysis.set_short_name!(sim, "mean $short_name")
    # NEE's sign is physical, so it gets a diverging colormap centered at zero:
    # green = sink, red = source.
    more_kwargs =
        short_name == "nee" ? _nee_diverging_contour_kwargs(sim, 0.95) :
        _percentile_contour_kwargs(sim)
    # The default title gives times in seconds, and the clipped colorbar hides
    # the range of the data.
    more_kwargs[:axis] = Dict(:title => sim_map_title(monthly_sim, sim, season))
    ClimaAnalysis.Visualize.contour2D_on_globe!(
        CairoMakie.GridLayout(place),
        sim;
        more_kwargs,
    )
    return nothing
end

"""
    sim_map_title(monthly_sim, sim, season)

Return the title of the map of `sim`, the average of `monthly_sim` over
`season`.
"""
function sim_map_title(monthly_sim, sim, season)
    # Strip the `, average within …` that the diagnostics append to `long_name`
    long_name = first(
        split(
            get(
                monthly_sim.attributes,
                "long_name",
                ClimaAnalysis.short_name(monthly_sim),
            ),
            ", average",
        ),
    )
    period = season == "ANN" ? "mean" : "$season mean"
    title = "$long_name, $period over $(_year_range(monthly_sim))"
    units = ClimaAnalysis.units(sim)
    finite_data = filter(isfinite, vec(sim.data))
    isempty(finite_data) && return "$title [$units]"
    low, high = extrema(finite_data)
    return Printf.@sprintf(
        "%s, range %.3g to %.3g [%s]",
        title,
        low,
        high,
        units,
    )
end

"""
    LandSimVis.plot_zonal_means!(
        place,
        model_eval::LandSimVis.LandModelEvaluation,
        data_source::AbstractString,
        short_name::AbstractString,
        season::AbstractString;
        header::Bool = true,
    )

Plot the zonal means of the simulation and the observations of `short_name`
averaged over `season` against latitude, in the grid position `place`. The bands
give the standard deviation along each latitude band.

The title and the legend are drawn only if `header` is true.
"""
function LandSimVis.plot_zonal_means!(
    place::Place,
    model_eval::LandSimVis.LandModelEvaluation,
    data_source::AbstractString,
    short_name::AbstractString,
    season::AbstractString;
    header::Bool = true,
)
    sim, obs = get_pair(model_eval, data_source, short_name, season)
    lats, sim_zonal = _zonal_means(sim)
    _, obs_zonal = _zonal_means(obs)
    period = season == "ANN" ? "annual" : season
    ax = latitude_axis(
        place;
        xlabel = "$short_name ($(ClimaAnalysis.units(sim)))",
        title = header ? "Zonal mean of the $period mean" : "",
    )
    _band_zonal_spread!(ax, obs_zonal, _zonal_std(obs), lats, OBS_LINE.color)
    _band_zonal_spread!(ax, sim_zonal, _zonal_std(sim), lats, SIM_LINE.color)
    CairoMakie.lines!(ax, obs_zonal, lats; OBS_LINE...)
    CairoMakie.lines!(ax, sim_zonal, lats; SIM_LINE...)
    header && CairoMakie.axislegend(ax, position = :rb, framevisible = false)
    return nothing
end

"""
    LandSimVis.plot_seasonal_cycle!(
        place,
        model_eval::LandSimVis.LandModelEvaluation,
        data_source::AbstractString,
        short_name::AbstractString;
        header::Bool = true,
    )

Plot the monthly means of the simulation and the observations of `short_name`
over each hemisphere, in the grid position `place`. The bands give the standard
deviation across years.

The title, which explains the lines, is drawn only if `header` is true.
"""
function LandSimVis.plot_seasonal_cycle!(
    place::Place,
    model_eval::LandSimVis.LandModelEvaluation,
    data_source::AbstractString,
    short_name::AbstractString;
    header::Bool = true,
)
    pair = get_monthly_pair(model_eval, data_source, short_name)
    # Explained in the title rather than a legend: with the two hemispheres out
    # of phase, the curves reach every corner.
    ax = CairoMakie.Axis(
        place;
        xlabel = "Month",
        ylabel = "$short_name ($(ClimaAnalysis.units(first(pair))))",
        xticks = MONTH_TICKS,
        title = header ?
                "Hemispheric means: solid NH, dashed SH\n(black OBS, red SIM)" :
                "",
    )
    climatologies = map((:NH, :SH)) do hemisphere
        masked_pair = map(var -> _hemisphere_mask(var, hemisphere), pair)
        _monthly_climatology(_area_mean_series(masked_pair...)...)
    end
    # Bands go in first so that no band covers a line
    for (sim_monthly, obs_monthly, sim_spread, obs_spread) in climatologies
        _band_interannual_spread!(ax, obs_monthly, obs_spread, OBS_LINE.color)
        _band_interannual_spread!(ax, sim_monthly, sim_spread, SIM_LINE.color)
    end
    for ((sim_monthly, obs_monthly, _, _), linestyle) in
        zip(climatologies, (:solid, :dash))
        CairoMakie.lines!(ax, 1:12, obs_monthly; OBS_LINE..., linestyle)
        CairoMakie.lines!(ax, 1:12, sim_monthly; SIM_LINE..., linestyle)
    end
    return nothing
end

"""
    annual_means(model_eval, data_source, short_name)

Return the complete years compared with `data_source` and the global means of
the simulation and the observations of `short_name` in each of them, as
`(years, sim_annual, obs_annual)` (see `_annual_means`).
"""
function annual_means(model_eval, data_source, short_name)
    pair = get_monthly_pair(model_eval, data_source, short_name)
    return _annual_means(_area_mean_series(pair...)...)
end

"""
    LandSimVis.plot_interannual_variability!(
        place,
        model_eval::LandSimVis.LandModelEvaluation,
        data_source::AbstractString,
        short_name::AbstractString;
        header::Bool = true,
    )

Plot the global annual means of the simulation against those of the observations
of `short_name`, one point per complete year, in the grid position `place`, with
the 1:1 line and the least squares fit.

The title is drawn only if `header` is true. An error is thrown if there are
`_MIN_IAV_YEARS` complete years or fewer.
"""
function LandSimVis.plot_interannual_variability!(
    place::Place,
    model_eval::LandSimVis.LandModelEvaluation,
    data_source::AbstractString,
    short_name::AbstractString;
    header::Bool = true,
)
    sim, _ = get_monthly_pair(model_eval, data_source, short_name)
    years, sim_annual, obs_annual =
        annual_means(model_eval, data_source, short_name)
    length(years) > _MIN_IAV_YEARS || error(
        "The interannual variability of $short_name needs more than $_MIN_IAV_YEARS complete years, not $(length(years))",
    )
    _plot_interannual!(
        place,
        years,
        sim_annual,
        obs_annual;
        label = "$short_name ($(ClimaAnalysis.units(sim)))",
        show_title = header,
    )
    return nothing
end

"""
    LandSimVis.make_annual_plots(
        model_eval::LandSimVis.LandModelEvaluation,
        file_name::AbstractString,
        data_source::AbstractString,
        short_names = comparable_vars(model_eval, data_source),
    )

Save to `file_name` a figure of the comparison with `data_source` over all
years, with a row for each variable in `short_names`. The columns are

- `SIM`, the simulated annual mean (see `LandSimVis.plot_sim_map!`),
- `ANN`, its bias (see `LandSimVis.plot_bias_map!`),
- `LAT`, the zonal means (see `LandSimVis.plot_zonal_means!`),
- `MON`, the seasonal cycle (see `LandSimVis.plot_seasonal_cycle!`),
- `IAV`, the global annual means (see
  `LandSimVis.plot_interannual_variability!`), only if some variable has more
  than `_MIN_IAV_YEARS` complete years.

Variables that can't be compared are left out. If none is left, no figure is
saved and `nothing` is returned.
"""
function LandSimVis.make_annual_plots(
    model_eval::LandSimVis.LandModelEvaluation,
    file_name::AbstractString,
    data_source::AbstractString,
    short_names = comparable_vars(model_eval, data_source),
)
    short_names = filter(
        name -> has_pair(model_eval, data_source, name, "ANN"),
        short_names,
    )
    isempty(short_names) && return nothing
    iav_names = filter(short_names) do name
        years, _, _ = annual_means(model_eval, data_source, name)
        length(years) > _MIN_IAV_YEARS
    end
    columns = ["SIM", "ANN", "LAT", "MON"]
    isempty(iav_names) || push!(columns, "IAV")
    fig = labeled_figure(
        "Time average for simulation and bias data\nexcluding spin up ($(model_eval.spinup) months)",
        short_names,
        columns,
    )
    annual_extrema = get_compare_vars_biases_plot_extrema(; annual = true)
    for (row, short_name) in enumerate(short_names)
        args = (model_eval, data_source, short_name)
        header = row == 1
        LandSimVis.plot_sim_map!(fig[row, 1], args..., "ANN")
        LandSimVis.plot_bias_map!(
            fig[row, 2],
            args...,
            "ANN";
            colorrange = get(annual_extrema, short_name, nothing),
        )
        LandSimVis.plot_zonal_means!(fig[row, 3], args..., "ANN"; header)
        LandSimVis.plot_seasonal_cycle!(fig[row, 4], args...; header)
        short_name in iav_names && LandSimVis.plot_interannual_variability!(
            fig[row, 5],
            args...;
            header = short_name == first(iav_names),
        )
    end
    fit_iav_column!(fig, columns)
    CairoMakie.save(file_name, fig)
    return fig
end
