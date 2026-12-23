# # Global run of land model

# The code sets up and runs ClimaLand v1, which
# includes soil, canopy, and snow, on a spherical domain,
# using ERA5 data as forcing. In this simulation, we have
# turned lateral flow off because horizontal boundary conditions and the
# land/sea mask are not yet supported by ClimaCore.

# Simulation Setup
# Number of spatial elements: 101 in horizontal, 15 in vertical
# Soil depth: 50 m
# Simulation duration: 730 d
# Timestep: 900 s
# Timestepper: ARS111
# Fixed number of iterations: 3
# Jacobian update: every new Newton iteration
# Atmos forcing update: every 3 hours

import ClimaComms
ClimaComms.@import_required_backends
using ClimaUtilities.ClimaArtifacts
import ClimaUtilities.TimeManager: ITime, date

import ClimaDiagnostics
import ClimaUtilities

import ClimaUtilities.TimeVaryingInputs:
    TimeVaryingInput, LinearInterpolation, PeriodicCalendar
import ClimaUtilities.ClimaArtifacts: @clima_artifact
import ClimaParams as CP
using ClimaCore
using ClimaLand
using ClimaLand.Snow
using ClimaLand.Soil
using ClimaLand.Canopy
import ClimaLand
import ClimaLand.Parameters as LP
import ClimaLand.Simulations: LandSimulation, solve!

using Dates

using CairoMakie, GeoMakie, ClimaAnalysis
import ClimaLand.LandSimVis as LandSimVis

using Flux, StaticArrays, JLD2, Adapt, InteractiveUtils
NeuralSnow =
    Base.get_extension(ClimaLand, :ConstrainedNeuralModelExt).NeuralSnow;

const FT = Float64;
# If you want to do a very long run locally, you can enter `export
# LONGER_RUN=""` in the terminal and run this script. If you want to do a very
# long run on Buildkite manually, then make a new build and pass `LONGER_RUN=""`
# as an environment variable. In both cases, the value of `LONGER_RUN` does not
# matter.
const LONGER_RUN = haskey(ENV, "LONGER_RUN") ? true : false
# If you want to check conservation, set CONSERVATION to anything as an environmental variable.
const CONSERVATION = haskey(ENV, "CONSERVATION") ? true : false
# If you want to do run the simulation with uncalibrated parameters, type
# `export UNCALIBRATED=""` in the terminal and run this script, or
# pass `UNCALIBRATED=""` as an environment variable on buildkite.
const UNCALIBRATED = haskey(ENV, "UNCALIBRATED") ? true : false
# If you want to run with prognostic (modeled) LAI from the optimal-LAI model
# (Zhou et al. 2025, `ZhouOptimalLAIModel`) instead of prescribed MODIS LAI,
# type `export PROGNOSTIC_LAI=""` in the terminal and run this script, or pass
# `PROGNOSTIC_LAI=""` as an environment variable on Buildkite. The default
# (unset) prescribes MODIS LAI. With prognostic LAI, the canopy also carries the
# carbon pools (`PrognosticCarbonModel`), spun up over the first two years.
const PROGNOSTIC_LAI = haskey(ENV, "PROGNOSTIC_LAI") ? true : false
context = ClimaComms.context()
ClimaComms.init(context)
device = ClimaComms.device()
device_suffix = device isa ClimaComms.CPUSingleThreaded ? "cpu" : "gpu"
lai_suffix = PROGNOSTIC_LAI ? "_opt_lai" : ""
root_path = "snowy_land_pmodel$(lai_suffix)_longrun_$(device_suffix)"
diagnostics_outdir = joinpath(root_path, "global_diagnostics")
outdir =
    ClimaUtilities.OutputPathGenerator.generate_output_path(diagnostics_outdir)

function setup_model(
    ::Type{FT},
    start_date,
    stop_date,
    Δt,
    domain,
    toml_dict;
    prognostic_lai = false,
    conservation = false,
) where {FT}
    surface_space = domain.space.surface
    # Forcing data - high resolution
    atmos, radiation = ClimaLand.prescribed_forcing_era5(
        start_date,
        stop_date,
        surface_space,
        toml_dict,
        FT;
        max_wind_speed = 25.0,
        context,
    )
    forcing = (; atmos, radiation)

    prognostic_land_components = (:canopy, :lake, :snow, :soil, :soilco2)
    α_snow = NeuralSnow.NeuralAlbedoModel(toml_dict, domain.space.surface, Δt = Δt)
    ρ_snow = NeuralSnow.NeuralDepthModel(toml_dict, Δt = Δt)
    snow = ClimaLand.Snow.SnowModel(FT,
                                    ClimaLand.Domains.obtain_surface_domain(domain),
                                    forcing,
                                    toml_dict,
                                    Δt;
                                    prognostic_land_components,
                                    α_snow,
                                    density = snow_ρ,
                                    )
    if prognostic_lai
        # The LandModel constructor uses the prognostic LAI model if no
        # prescribed LAI is passed; the carbon pools wrap it. Crops have the
        # MODIS LAI.
        biomass = ClimaLand.Canopy.PrognosticCarbonModel{FT}(
            ClimaLand.Canopy.ZhouOptimalLAIModel{FT}(
                ClimaLand.Domains.obtain_surface_domain(domain),
                toml_dict;
                cropland = ClimaLand.Canopy.CroplandLAI(surface_space),
            ),
            toml_dict,
        )
        land = LandModel{FT}(
            forcing,
            toml_dict,
            domain,
            Δt;
            prognostic_land_components,
            biomass,
            conservation,
            snow
        )
    else
        # Prescribed LAI (default): read LAI from MODIS data.
        LAI = ClimaLand.Canopy.prescribed_lai_modis(
            surface_space,
            start_date,
            stop_date,
        )
        land = LandModel{FT}(
            forcing,
            LAI,
            toml_dict,
            domain,
            Δt;
            prognostic_land_components,
            conservation,
            snow
        )
    end
    return land
end

# If not LONGER_RUN, run for 2 years (3 with prognostic LAI, whose canopy composition
# and carbon pools relax over 2 years); note that the forcing from 2008 is repeated.
# The leaderboard compares the last year. If LONGER run, run for 19 years, with the
# correct forcing each year, and leave out the first year (two with prognostic LAI). Note that since the Northern hemisphere's winter season is defined as
# DJF, we simulate from and until the beginning of March so that a full season is
# included in seasonal metrics.
start_date = LONGER_RUN ? DateTime("2000-03-01") : DateTime("2008-03-01")
stop_date =
    LONGER_RUN ? DateTime("2019-03-01") :
    PROGNOSTIC_LAI ? DateTime("2011-03-01") : DateTime("2010-03-01")
spin_up_months = PROGNOSTIC_LAI ? 24 : 12
Δt = 900.0
domain =
    ClimaLand.Domains.global_box_domain(FT; context, mask_threshold = FT(0.99))

if UNCALIBRATED
    override_params_path = "toml/uncalibrated_parameters.toml"
    toml_dict = LP.create_toml_dict(FT, override_files = [override_params_path])
else
    toml_dict = LP.create_toml_dict(FT)
end

model = setup_model(
    FT,
    start_date,
    stop_date,
    Δt,
    domain,
    toml_dict;
    prognostic_lai = PROGNOSTIC_LAI,
    conservation = CONSERVATION,
)
diagnostics = ClimaLand.default_diagnostics(
    model,
    start_date,
    outdir;
    conservation_period = Day(10),
)
simulation =
    LandSimulation(start_date, stop_date, Δt, model; outdir, diagnostics)
@info "Run: Global Soil-Canopy-Snow Model"
@info "LAI: $(PROGNOSTIC_LAI ? "prognostic (ZhouOptimalLAIModel)" : "prescribed (MODIS)")"
@info "Resolution: $(domain.nelements)"
@info "Timestep: $Δt s"
@info "Start Date: $start_date"
@info "Stop Date: $stop_date"
CP.log_parameter_information(toml_dict, joinpath(root_path, "parameters.toml"))
# The pools do not feed back on GPP, so their equilibrium under the mean drivers of a
# year is analytic (`Canopy.equilibrium_carbon_pools`) and two simulated years replace
# decades of wood growth. The pools are set to it at the end of the first year, then of
# the second, which follows the transient of the initial state; the leaderboards leave
# out both years. Only the second year, whose litter comes from spun-up pools, also sets
# the soil carbon to its equilibrium, which slow deep decomposition would take centuries
# to reach
if PROGNOSTIC_LAI
    ClimaLand.Simulations.spin_up_carbon_pools!(
        simulation,
        start_date + Year(1),
    )
    ClimaLand.Simulations.spin_up_carbon_pools!(
        simulation,
        start_date + Year(2);
        soil_carbon = true,
    )
end
ClimaLand.Simulations.solve!(simulation)
CONSERVATION ? LandSimVis.check_conservation(simulation; savedir = root_path) :
nothing

LandSimVis.make_annual_timeseries(simulation; savedir = root_path)
LandSimVis.make_heatmaps(simulation; savedir = root_path, date = stop_date)
leaderboard_data_sources = ["ERA5", "FlagshipCarbonMetrics"]
PROGNOSTIC_LAI && push!(leaderboard_data_sources, "FlagshipVegetationMetrics")
LandSimVis.make_leaderboard_plots(
    simulation;
    savedir = root_path,
    leaderboard_data_sources,
    spin_up_months,
)

if LONGER_RUN
    include("../ilamb/ilamb_conversion.jl")
    make_compatible_with_ILAMB(
        joinpath(root_path, "global_diagnostics", "output_active"),
        joinpath(root_path, "global_diagnostics", "ILAMB_diagnostics"),
    )
end
