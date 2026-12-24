module LandSimVis

"""
    LandModelEvaluation

A struct for evaluating the land model against observations.

Construct it with `LandModelEvaluation(diagnostics_path; spinup = 12)`, which
needs the extension loaded by
`import CairoMakie, ClimaAnalysis, GeoMakie, Printf, Statistics`.

The dictionaries hold `ClimaAnalysis.OutputVar`s. Their types are parameters
because ClimaAnalysis is a weak dependency.
"""
struct LandModelEvaluation{MONTHLY <: AbstractDict, SEASONAL <: AbstractDict}
    """Path to the folder with the diagnostics of the simulation."""
    diagnostics_path::String

    """Number of months at the start of the simulation to remove for the
    comparison."""
    spinup::Int

    """A dictionary mapping `(data_source, short_name)` to the monthly
    simulation and observational data of the variable, or to `nothing` if they
    can't be compared. The simulation and observational data are preprocessed."""
    monthly_pairs::MONTHLY

    """A dictionary mapping `(data_source, short_name, season)` to the
    simulation and observational data of the variable averaged over the season,
    or to `nothing` if they can't be compared."""
    seasonal_pairs::SEASONAL
end

# Comparison against observations

function monthly_paired_vars end

function paired_vars end

function write_rmses end

# Figures of the leaderboard

function make_leaderboard_plots end

function make_data_source_plots end

function make_bias_plots end

function make_monthly_bias_plots end

function make_annual_plots end

function make_monthly_error_plots end

function make_seasonal_error_plots end

function make_rmse_boxplots end

function make_partitioning_plots end

function make_water_table_plots end

# Panels of the leaderboard

function plot_sim_map! end

function plot_bias_map! end

function plot_zonal_means! end

function plot_seasonal_cycle! end

function plot_interannual_variability! end

function plot_monthly_errors! end

function plot_seasonal_errors! end

function plot_rmse_boxplot! end

# Figures of a simulation

function make_heatmaps end

function make_timeseries end

function make_annual_timeseries end

function make_diurnal_timeseries end

function check_conservation end

end
