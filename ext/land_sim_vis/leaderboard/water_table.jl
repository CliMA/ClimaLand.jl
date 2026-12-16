"""
Depth bins (m) of the DIST panel of the water table leaderboard. The last one
holds every cell deeper than 10 m, including those without a water table in the
soil column.
"""
const _WATER_TABLE_BINS = [(0, 1), (1, 2), (2, 3), (3, 5), (5, 10), (10, Inf)]

"""
    compute_water_table_leaderboard(
        leaderboard_base_path,
        diagnostics_folder_path;
        spin_up_months = 12,
        obs_path = ClimaLand.Artifacts.fan2017_water_table_depth_path(),
        cap_val = 12,
    )

Plot the simulated water table depth (`wtd`) against the estimate of Fan et al.
(2017), "Hydrologic regulation of plant rooting depth", PNAS 114 (40),
10572-10577. Since the simulation is capped at a specific depth, we also cap the data to `cap_val`, in m.

Columns are

- `SIM`, the simulated depth averaged over time,
- `ANN`, its bias against the estimate,
- `LAT`, zonal means of both,
- `DIST`, the land area by depth.

`obs_path` is a NetCDF file holding `wtd_mean(lon, lat)` in m, by default the
1-degree aggregate of the estimate in the `fan2017_water_table_depth_1degree`
artifact. The leaderboard is skipped when the simulation has no `wtd`.
"""
function compute_water_table_leaderboard(
    leaderboard_base_path,
    diagnostics_folder_path;
    spin_up_months = 12,
    obs_path = ClimaLand.Artifacts.fan2017_water_table_depth_path(),
    cap_val = 12,
)
    sim_dir = ClimaAnalysis.SimDir(diagnostics_folder_path)
    if !("wtd" in ClimaAnalysis.available_vars(sim_dir))
        @info "Skipping the water table leaderboard: no wtd in $diagnostics_folder_path"
        return nothing
    end
    sim_series = _load_partition_sim_var(sim_dir, "wtd", spin_up_months)
    year_range = _year_range(sim_series)
    sim = ClimaAnalysis.average_time(sim_series)
    obs = ClimaAnalysis.OutputVar(obs_path, "wtd_mean")
    obs.attributes["short_name"] = "wtd"
    obs.attributes["long_name"] = "Water table depth (Fan et al. 2017)"
    obs = ClimaAnalysis.resampled_as(obs, sim; nan_threshold = 0.5)
    mask_fn = _intersect_mask(sim, obs)
    sim, obs = mask_fn(sim), mask_fn(obs)
    sim, obs = cap_depth(sim, cap_val), cap_depth(obs, cap_val)

    groups = ["SIM", "ANN", "LAT", "DIST"]
    fig = CairoMakie.Figure(; size = (600 * length(groups), 500))
    # The title and the column labels go in before any globe panel; see
    # `compute_partitioning_leaderboard`.
    titlelayout = CairoMakie.GridLayout(
        fig[-1, 1:length(groups)],
        halign = :center,
        tellwidth = false,
    )
    CairoMakie.Label(
        titlelayout[1, 1],
        "Water table depth\nexcluding spin up ($spin_up_months months)",
        fontsize = 40,
    )
    for (col_idx, group) in enumerate(groups)
        CairoMakie.Label(
            fig[0, col_idx],
            group,
            tellwidth = false,
            fontsize = 30,
        )
    end

    layout = fig[1, 1] = CairoMakie.GridLayout()
    ClimaAnalysis.Visualize.contour2D_on_globe!(
        layout,
        sim;
        more_kwargs = Dict(
            :plot => Dict(:levels => collect(0:1:15), :extendhigh => :auto),
            :axis =>
                Dict(:title => "Water table depth (m), mean over $year_range"),
        ),
    )

    layout = fig[1, 2] = CairoMakie.GridLayout()
    ClimaAnalysis.Visualize.plot_bias_on_globe!(
        layout,
        sim,
        obs,
        cmap_extrema = (-10, 10),
    )

    lats, sim_zonal = _zonal_means(sim)
    _, obs_zonal = _zonal_means(obs)
    ax = CairoMakie.Axis(
        fig[1, 3],
        xlabel = "Water table depth (m)",
        ylabel = "Latitude (degrees)",
        yticks = -90:30:90,
        title = "Zonal mean",
    )
    CairoMakie.ylims!(ax, -90, 90)
    CairoMakie.lines!(
        ax,
        obs_zonal,
        lats;
        color = :black,
        linewidth = 4,
        label = "OBS",
    )
    CairoMakie.lines!(
        ax,
        sim_zonal,
        lats;
        color = :firebrick,
        linewidth = 4,
        label = "SIM",
    )
    CairoMakie.axislegend(ax, position = :rb, framevisible = false)

    sim_shares = _water_table_area_shares(sim)
    obs_shares = _water_table_area_shares(obs)
    nbins = length(_WATER_TABLE_BINS)
    ax = CairoMakie.Axis(
        fig[1, 4],
        xlabel = "Water table depth (m)",
        ylabel = "Land area (%)",
        xticks = (1:nbins, _water_table_bin_labels()),
        title = "Land area by depth",
    )
    CairoMakie.barplot!(
        ax,
        vcat(1:nbins, 1:nbins),
        vcat(obs_shares, sim_shares);
        dodge = vcat(fill(1, nbins), fill(2, nbins)),
        color = vcat(fill(:black, nbins), fill(:firebrick, nbins)),
    )
    CairoMakie.axislegend(
        ax,
        [
            CairoMakie.PolyElement(color = :black),
            CairoMakie.PolyElement(color = :firebrick),
        ],
        ["OBS", "SIM"],
        position = :lt,
        framevisible = false,
    )

    CairoMakie.save(
        joinpath(leaderboard_base_path, "WaterTable_leaderboard.png"),
        fig,
    )
    return nothing
end

function cap_depth(var, cap_val)
    data = var.data
    data[data .> cap_val] .= cap_val
    return var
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
