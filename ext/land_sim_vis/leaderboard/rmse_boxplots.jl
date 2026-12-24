# Energy and carbon RMSE boxplots: compare ClimaLand against an ILAMB land-hist
# cohort. "Other-model" RMSE values are inlined from the ILAMB land-hist
# dashboards (https://www.ilamb.org/land-hist/) and from the LE intercomparison
# in the CliMA-Land RMSE tracker. ClimaLand RMSE is computed by
# `annual_global_rmse`.

import CairoMakie
import ClimaLand.LandSimVis as LandSimVis
import Statistics

# Convert ET in mm/day to LE in W/m^2 using the latent heat of vaporization
# (2.45e6 J/kg) and seconds per day.
const _ET_TO_LE = 2.45e6 / 86400

# Panel definitions (sim short_name + benchmark used by the cohort + cohort RMSEs).
const _ENERGY_PANELS = (
    (
        title = "H",
        sim_short_name = "shf",
        data_source = "ERA5",
        units = "W m⁻²",
        bench = "vs FLUXCOM",
        others = [
            19.1,
            18.0,
            15.3,
            17.9,
            18.9,
            15.8,
            22.9,
            24.0,
            22.6,
            16.8,
            17.8,
            14.8,
        ],
    ),
    (
        title = "LE",
        sim_short_name = "lhf",
        data_source = "ERA5",
        units = "W m⁻²",
        bench = "vs ERA5",
        others = [
            0.529,
            0.789,
            0.600,
            0.491,
            0.657,
            0.621,
            0.756,
            0.618,
            0.779,
            0.805,
            0.569,
            0.702,
            0.494,
            0.563,
            0.622,
            0.671,
            0.566,
            0.561,
            0.650,
            0.620,
            0.616,
        ] .* _ET_TO_LE,
    ),
    (
        title = "SWup",
        sim_short_name = "swu",
        data_source = "ERA5",
        units = "W m⁻²",
        bench = "vs CERESed4.1",
        others = [
            12.7,
            12.3,
            13.4,
            15.1,
            13.7,
            14.8,
            17.5,
            15.4,
            17.5,
            12.9,
            12.0,
            13.7,
        ],
    ),
    (
        title = "LWup",
        sim_short_name = "lwu",
        data_source = "ERA5",
        units = "W m⁻²",
        bench = "vs CERESed4.1",
        others = [12.1, 12.6, 12.3, 13.3, 10.8, 11.3, 11.5, 10.3, 11.0],
    ),
)

const _CARBON_PANELS = (
    (
        title = "GPP",
        sim_short_name = "gpp",
        data_source = "ILAMB",
        units = "g m⁻² day⁻¹",
        bench = "vs FLUXCOM",
        others = [
            1.39,
            1.08,
            1.97,
            1.01,
            1.04,
            1.13,
            0.950,
            0.828,
            0.907,
            1.42,
            1.19,
            1.67,
        ],
    ),
    (
        title = "ER",
        sim_short_name = "er",
        data_source = "ILAMB",
        units = "g m⁻² day⁻¹",
        bench = "vs FLUXCOM",
        others = [
            1.78,
            1.38,
            2.01,
            4.07,
            3.03,
            3.87,
            4.87,
            2.98,
            4.12,
            2.01,
            2.19,
            2.07,
        ],
    ),
)

# Box-and-whisker statistics with Tukey-style 1.5*IQR fences clipped to data
# extrema.
function _bstats(vals)
    s = sort(collect(filter(isfinite, vals)))
    length(s) < 2 && return nothing
    q1 = Statistics.quantile(s, 0.25)
    med = Statistics.quantile(s, 0.50)
    q3 = Statistics.quantile(s, 0.75)
    iqr = q3 - q1
    lo = max(minimum(s), q1 - 1.5 * iqr)
    hi = min(maximum(s), q3 + 1.5 * iqr)
    return (; q1, med, q3, lo, hi)
end

"""
    boxplot_panel(short_name)

Return the panel definition of `short_name` from `_ENERGY_PANELS` or
`_CARBON_PANELS`, or throw an error if it has none.
"""
function boxplot_panel(short_name)
    panels = (_ENERGY_PANELS..., _CARBON_PANELS...)
    index = findfirst(panel -> panel.sim_short_name == short_name, panels)
    isnothing(index) && error("No RMSEs of other models for $short_name")
    return panels[index]
end

"""
    boxplot_rmses(panel, model_eval, previous_model_eval)

Return the annual global RMSEs of `model_eval` and `previous_model_eval` for the
variable of `panel`. They are `NaN` if it can't be compared, or if
`previous_model_eval` is `nothing`.
"""
function boxplot_rmses(panel, model_eval, previous_model_eval)
    return map((model_eval, previous_model_eval)) do evaluation
        isnothing(evaluation) ? NaN :
        annual_global_rmse(evaluation, panel.data_source, panel.sim_short_name)
    end
end

"""
    boxplot_y_max(panels, model_eval, previous_model_eval)

Return the upper limit of the vertical axis that fits every RMSE in `panels`.
"""
function boxplot_y_max(panels, model_eval, previous_model_eval)
    rmses = Float64[]
    for panel in panels
        append!(rmses, panel.others)
        append!(rmses, boxplot_rmses(panel, model_eval, previous_model_eval))
    end
    return 1.18 * maximum(filter(isfinite, rmses))
end

"""
    LandSimVis.plot_rmse_boxplot!(
        place,
        model_eval::LandSimVis.LandModelEvaluation,
        short_name::AbstractString;
        previous_model_eval::Union{Nothing, LandSimVis.LandModelEvaluation} = nothing,
        y_max = nothing,
        ylabelvisible::Bool = true,
    )

Plot a box plot of the annual global RMSEs of other models for `short_name` in
the grid position `place`, with their RMSEs as blue dots and that of the
simulation as a red dot.

If `previous_model_eval` is given, its RMSE is a gray dot, with the change in
percent between the two. `y_max` is the upper limit of the vertical axis, which
fits every RMSE by default.

An error is thrown if there are no RMSEs of other models for `short_name`. The
dot is left out if the simulation can't be compared.
"""
function LandSimVis.plot_rmse_boxplot!(
    place::Place,
    model_eval::LandSimVis.LandModelEvaluation,
    short_name::AbstractString;
    previous_model_eval::Union{Nothing, LandSimVis.LandModelEvaluation} = nothing,
    y_max = nothing,
    ylabelvisible::Bool = true,
)
    panel = boxplot_panel(short_name)
    rmse_current, rmse_prev =
        boxplot_rmses(panel, model_eval, previous_model_eval)
    isnothing(y_max) &&
        (y_max = boxplot_y_max((panel,), model_eval, previous_model_eval))
    ax = CairoMakie.Axis(
        place;
        title = panel.title,
        titlesize = 18,
        ylabel = "RMSE [$(panel.units)]",
        ylabelvisible,
        xlabel = "$(panel.bench)\nn=$(length(panel.others))",
        xlabelsize = 12,
        xlabelcolor = :gray,
        xticks = (Float64[], String[]),
        xgridvisible = false,
        limits = (0, 1, 0, y_max),
    )
    CairoMakie.hidexdecorations!(
        ax;
        ticks = true,
        ticklabels = true,
        label = false,
        grid = true,
    )

    cx = 0.40
    box_half = 0.085

    s = _bstats(panel.others)
    if !isnothing(s)
        # IQR box
        CairoMakie.poly!(
            ax,
            CairoMakie.Rect(cx - box_half, s.q1, 2 * box_half, s.q3 - s.q1);
            color = (:dodgerblue, 0.10),
            strokecolor = :dodgerblue,
            strokewidth = 1.5,
        )
        # Median
        CairoMakie.lines!(
            ax,
            [cx - box_half, cx + box_half],
            [s.med, s.med];
            color = :darkorange,
            linewidth = 3,
        )
        # Whiskers
        CairoMakie.lines!(
            ax,
            [cx, cx],
            [s.lo, s.q1];
            color = :dodgerblue,
            linewidth = 1.5,
        )
        CairoMakie.lines!(
            ax,
            [cx, cx],
            [s.q3, s.hi];
            color = :dodgerblue,
            linewidth = 1.5,
        )
        CairoMakie.lines!(
            ax,
            [cx - 0.04, cx + 0.04],
            [s.lo, s.lo];
            color = :dodgerblue,
            linewidth = 1.5,
        )
        CairoMakie.lines!(
            ax,
            [cx - 0.04, cx + 0.04],
            [s.hi, s.hi];
            color = :dodgerblue,
            linewidth = 1.5,
        )
    end

    # Jittered model dots (deterministic golden-ratio jitter for stable layout)
    for (i, v) in enumerate(panel.others)
        jx = cx + ((i * 0.618033) % 1) * 0.16 - 0.08
        CairoMakie.scatter!(
            ax,
            [jx],
            [v];
            color = (:dodgerblue, 0.4),
            strokecolor = :white,
            strokewidth = 0.7,
            markersize = 11,
        )
    end

    # ClimaLand dots offset to the right of the box
    dx = cx + box_half + 0.18

    if isfinite(rmse_prev) && isfinite(rmse_current)
        CairoMakie.lines!(
            ax,
            [dx, dx],
            [rmse_prev, rmse_current];
            color = :gray,
            linewidth = 1.5,
        )
    end
    if isfinite(rmse_prev)
        CairoMakie.scatter!(
            ax,
            [dx],
            [rmse_prev];
            color = :gray,
            strokecolor = :white,
            strokewidth = 2,
            markersize = 16,
        )
    end
    if isfinite(rmse_current)
        CairoMakie.scatter!(
            ax,
            [dx],
            [rmse_current];
            color = :firebrick,
            strokecolor = :white,
            strokewidth = 2,
            markersize = 16,
        )
    end
    if isfinite(rmse_prev) && isfinite(rmse_current) && rmse_prev > 0
        pct = round(Int, (rmse_prev - rmse_current) / rmse_prev * 100)
        sign = pct >= 0 ? "−" : "+"
        CairoMakie.text!(
            ax,
            dx + 0.04,
            (rmse_prev + rmse_current) / 2;
            text = "$(sign)$(abs(pct))%",
            color = pct >= 0 ? :forestgreen : :firebrick,
            fontsize = 14,
            font = :bold,
            align = (:left, :center),
        )
    end
    return nothing
end

"""
    LandSimVis.make_rmse_boxplots(
        model_eval::LandSimVis.LandModelEvaluation,
        file_name::AbstractString;
        previous_model_eval::Union{Nothing, LandSimVis.LandModelEvaluation} = nothing,
    )

Save to `file_name` a figure with four energy panels (H, LE, SWup, LWup) and two
carbon panels (GPP, ER) side by side, separated by a slightly wider column gap
because the two groups use different units.

Each panel compares the annual global RMSE of the simulation, and of an earlier
simulation if `previous_model_eval` is given, with those of other models from
the ILAMB land-hist dashboards (see `LandSimVis.plot_rmse_boxplot!`).

Energy panels are RMSE in W m⁻² (ClimaLand vs ERA5); the cohort benchmark
differs per panel — see the per-panel label. Carbon panels are RMSE in
g m⁻² day⁻¹ (ClimaLand and cohort both vs ILAMB FLUXCOM).

If the simulation can't be compared for any of the panels, no figure is saved
and `nothing` is returned.
"""
function LandSimVis.make_rmse_boxplots(
    model_eval::LandSimVis.LandModelEvaluation,
    file_name::AbstractString;
    previous_model_eval::Union{Nothing, LandSimVis.LandModelEvaluation} = nothing,
)
    panel_groups = (_ENERGY_PANELS, _CARBON_PANELS)
    num_panels = sum(length, panel_groups)
    can_compare(panel) =
        has_pair(model_eval, panel.data_source, panel.sim_short_name, "ANN")
    any(can_compare, Iterators.flatten(panel_groups)) || return nothing

    fig = CairoMakie.Figure(size = (260 * num_panels + 280, 560))
    col = 0
    for panels in panel_groups
        y_max = boxplot_y_max(panels, model_eval, previous_model_eval)
        for panel in panels
            col += 1
            LandSimVis.plot_rmse_boxplot!(
                fig[1, col],
                model_eval,
                panel.sim_short_name;
                previous_model_eval,
                y_max,
                ylabelvisible = panel == first(panels),
            )
        end
    end
    # Widen the gap between the last energy panel and the first carbon panel
    # so the unit change reads as a deliberate split rather than another panel.
    CairoMakie.colgap!(fig.layout, length(_ENERGY_PANELS), 50)

    CairoMakie.Label(
        fig[0, :],
        "ClimaLand RMSE — Global energy and carbon fluxes";
        fontsize = 18,
        font = :bold,
    )

    legend_elems = [
        CairoMakie.MarkerElement(
            color = (:dodgerblue, 0.4),
            marker = :circle,
            markersize = 11,
        ),
        CairoMakie.LineElement(color = :darkorange, linewidth = 3),
        CairoMakie.PolyElement(
            color = (:dodgerblue, 0.10),
            strokecolor = :dodgerblue,
            strokewidth = 1.5,
        ),
        CairoMakie.MarkerElement(
            color = :firebrick,
            marker = :circle,
            markersize = 14,
        ),
    ]
    legend_labels = [
        "Other models (ILAMB land-hist)",
        "Ensemble median",
        "IQR box",
        "ClimaLand · current",
    ]
    if !isnothing(previous_model_eval)
        push!(
            legend_elems,
            CairoMakie.MarkerElement(
                color = :gray,
                marker = :circle,
                markersize = 14,
            ),
        )
        push!(legend_labels, "ClimaLand · previous")
    end
    CairoMakie.Legend(
        fig[2, :],
        legend_elems,
        legend_labels;
        orientation = :horizontal,
        tellheight = true,
        framevisible = false,
        labelsize = 12,
    )

    disclaimer =
        "Disclaimer: For internal use only. A proper Model Intercomparison " *
        "Project (MIP) is beyond scope here, so this comparison is not " *
        "strictly fair: reference datasets and forcings differ across " *
        "models, tuning targets differ, and some variables are prescribed " *
        "rather than predicted (e.g., LAI in ClimaLand). Only a MIP would " *
        "enable a fair comparison."
    CairoMakie.Label(
        fig[3, :],
        disclaimer;
        fontsize = 11,
        color = :gray30,
        word_wrap = true,
        justification = :left,
        halign = :left,
        tellheight = true,
        tellwidth = false,
        padding = (10, 10, 6, 0),
    )

    CairoMakie.save(file_name, fig)
    return fig
end
