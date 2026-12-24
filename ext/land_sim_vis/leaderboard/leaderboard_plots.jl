import ClimaLand.LandSimVis as LandSimVis

"""
    LandSimVis.make_data_source_plots(
        model_eval::LandSimVis.LandModelEvaluation,
        output_dir::AbstractString,
        data_source::AbstractString,
    )

Save the figures that compare the simulation with `data_source` (see
`get_data_loader`) in `output_dir`, and the global RMSEs and biases in
`<data_source>_leaderboard_rmse.csv`. All the variables that the simulation
saves as monthly averages and that `data_source` has are compared.

The "Leaderboard" page in the ClimaLand documentation lists the figures.
"""
function LandSimVis.make_data_source_plots(
    model_eval::LandSimVis.LandModelEvaluation,
    output_dir::AbstractString,
    data_source::AbstractString,
)
    mkpath(output_dir)
    output_path(name) = joinpath(output_dir, "$(data_source)_$name")
    short_names = comparable_vars(model_eval, data_source)
    for short_name in short_names
        LandSimVis.make_monthly_bias_plots(
            model_eval,
            output_path("$(short_name)_bias_plot.png"),
            data_source,
            short_name,
        )
    end
    LandSimVis.make_monthly_error_plots(
        model_eval,
        output_path("global_rmse_and_bias_graphs.png"),
        data_source,
        short_names,
    )
    LandSimVis.write_rmses(
        output_path("leaderboard_rmse.csv"),
        model_eval,
        data_source,
        short_names,
    )
    LandSimVis.make_bias_plots(
        model_eval,
        output_path("seasonal_avg_over_all_years.png"),
        data_source,
        short_names,
    )
    LandSimVis.make_annual_plots(
        model_eval,
        output_path("sim_annual_time_avg_over_all_years.png"),
        data_source,
        short_names,
    )
    LandSimVis.make_seasonal_error_plots(
        model_eval,
        output_path("seasonal_global_rmse_and_bias_graphs.png"),
        data_source,
        short_names,
    )
    return nothing
end

"""
    LandSimVis.make_leaderboard_plots(
        model_eval::LandSimVis.LandModelEvaluation,
        output_dir::AbstractString;
        data_sources = ["ERA5", "ILAMB"],
    )

Save the figures of the leaderboard in `output_dir`: those of
`LandSimVis.make_data_source_plots` for each of `data_sources`, the RMSE box
plots, the partitioning leaderboard, and the water table leaderboard.

The "Leaderboard" page in the ClimaLand documentation lists the figures.
"""
function LandSimVis.make_leaderboard_plots(
    model_eval::LandSimVis.LandModelEvaluation,
    output_dir::AbstractString;
    data_sources = ["ERA5", "ILAMB"],
)
    mkpath(output_dir)
    for data_source in data_sources
        LandSimVis.make_data_source_plots(model_eval, output_dir, data_source)
    end
    LandSimVis.make_rmse_boxplots(
        model_eval,
        joinpath(output_dir, "boxplot_rmse.png"),
    )
    LandSimVis.make_partitioning_plots(
        model_eval,
        joinpath(output_dir, "Partitioning_leaderboard.png"),
    )
    LandSimVis.make_water_table_plots(
        model_eval,
        joinpath(output_dir, "WaterTable_leaderboard.png"),
    )
    return nothing
end
