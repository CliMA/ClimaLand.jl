import CairoMakie
import ClimaAnalysis
import ClimaLand.LandSimVis as LandSimVis

"""
Depth bins (m) of the DIST panel of the water table leaderboard. The last one
holds every cell deeper than 10 m, including those without a water table in the
soil column.
"""
const _WATER_TABLE_BINS = [(0, 1), (1, 2), (2, 3), (3, 5), (5, 10), (10, Inf)]

"""
    LandSimVis.make_water_table_plots(
        model_eval::LandSimVis.LandModelEvaluation,
        file_name::AbstractString;
        data_source::AbstractString = "Fan2017",
        cap_val = 12,
    )

Save to `file_name` a figure of the simulated water table depth (`wtd`) against
the estimate of Fan et al. (2017), "Hydrologic regulation of plant rooting
depth", PNAS 114 (40), 10572-10577. Since the simulation is capped at a specific
depth, both are capped to `cap_val`, in m.

Columns are

- `SIM`, the simulated depth averaged over time,
- `ANN`, its bias against the estimate,
- `LAT`, zonal means of both,
- `DIST`, the land area by depth.

If the simulation has no monthly averages of `wtd`, no figure is saved and
`nothing` is returned.
"""
function LandSimVis.make_water_table_plots(
    model_eval::LandSimVis.LandModelEvaluation,
    file_name::AbstractString;
    data_source::AbstractString = "Fan2017",
    cap_val = 12,
)
    if !("wtd" in comparable_vars(model_eval, data_source))
        @info "Skipping the water table plots: no wtd in $(model_eval.diagnostics_path)"
        return nothing
    end
    monthly_sim, _ = get_monthly_pair(model_eval, data_source, "wtd")
    sim, obs = map(
        var -> cap_depth(var, cap_val),
        get_pair(model_eval, data_source, "wtd", "ANN"),
    )

    fig = labeled_figure(
        "Water table depth\nexcluding spin up ($(model_eval.spinup) months)",
        String[],
        ["SIM", "ANN", "LAT", "DIST"];
        size = (2400, 500),
    )
    title = "Water table depth (m), mean over $(_year_range(monthly_sim))"
    ClimaAnalysis.Visualize.contour2D_on_globe!(
        CairoMakie.GridLayout(fig[1, 1]),
        sim;
        more_kwargs = Dict(
            :plot => Dict(:levels => collect(0:1:15), :extendhigh => :auto),
            :axis => Dict(:title => title),
        ),
    )
    ClimaAnalysis.Visualize.plot_bias_on_globe!(
        CairoMakie.GridLayout(fig[1, 2]),
        sim,
        obs;
        cmap_extrema = (-10, 10),
    )

    lats, sim_zonal = _zonal_means(sim)
    _, obs_zonal = _zonal_means(obs)
    ax = latitude_axis(
        fig[1, 3];
        xlabel = "Water table depth (m)",
        title = "Zonal mean",
    )
    CairoMakie.lines!(ax, obs_zonal, lats; OBS_LINE...)
    CairoMakie.lines!(ax, sim_zonal, lats; SIM_LINE...)
    CairoMakie.axislegend(ax, position = :rb, framevisible = false)

    _plot_water_table_area_shares!(fig[1, 4], sim, obs)

    CairoMakie.save(file_name, fig)
    return fig
end

"""
    cap_depth(var, cap_val)

Return `var` with the values above `cap_val` replaced by `cap_val`.
"""
cap_depth(var, cap_val) =
    ClimaAnalysis.remake(var; data = min.(var.data, cap_val))

"""
    _plot_water_table_area_shares!(position, sim, obs)

Draw the DIST panel: the land area of `sim` and `obs` in each depth bin (see
`_water_table_area_shares`).
"""
function _plot_water_table_area_shares!(position, sim, obs)
    nbins = length(_WATER_TABLE_BINS)
    colors = [OBS_LINE.color, SIM_LINE.color]
    ax = CairoMakie.Axis(
        position;
        xlabel = "Water table depth (m)",
        ylabel = "Land area (%)",
        xticks = (1:nbins, _water_table_bin_labels()),
        title = "Land area by depth",
    )
    CairoMakie.barplot!(
        ax,
        vcat(1:nbins, 1:nbins),
        vcat(_water_table_area_shares(obs), _water_table_area_shares(sim));
        dodge = repeat(1:2; inner = nbins),
        color = repeat(colors; inner = nbins),
    )
    CairoMakie.axislegend(
        ax,
        [CairoMakie.PolyElement(; color) for color in colors],
        ["OBS", "SIM"],
        position = :lt,
        framevisible = false,
    )
    return nothing
end

"""
    _water_table_area_shares(var)

Return the percentage of the unmasked area of `var` in each depth bin of
`_WATER_TABLE_BINS`, weighting cells by the cosine of their latitude.

This plot is retricted to latitudes within ±50∘.
"""
function _water_table_area_shares(var)
    lats = ClimaAnalysis.latitudes(var)
    lat_dim = var.dim2index[ClimaAnalysis.latitude_name(var)]
    mask = abs.(lats) .< 50
    weights = reshape(
        cosd.(lats) .* mask,
        ntuple(d -> d == lat_dim ? length(lats) : 1, ndims(var.data)),
    )
    weights = weights .* ones(size(var.data))
    valid = isfinite.(var.data) .&& weights .> 0
    total = sum(weights[valid])
    return [
        100 * sum(weights[valid .& (lo .<= var.data .< hi)]) / total for
        (lo, hi) in _WATER_TABLE_BINS
    ]
end

_water_table_bin_labels() =
    [hi == Inf ? "> $(lo)" : "$(lo)–$(hi)" for (lo, hi) in _WATER_TABLE_BINS]
