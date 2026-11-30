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

ClimaComms.@import_required_backends
const FT = Float64;
context = ClimaComms.context()
ClimaComms.init(context)
device = ClimaComms.device()
device_suffix = device isa ClimaComms.CPUSingleThreaded ? "cpu" : "gpu"
root_path = "snowy_land_pmodel_single_site_fmax_alaska"
diagnostics_outdir = joinpath(root_path, "global_diagnostics")
outdir =
    ClimaUtilities.OutputPathGenerator.generate_output_path(diagnostics_outdir)

function setup_model(
    ::Type{FT},
    start_date,
    stop_date,
    Δt,
    domain,
    toml_dict,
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
        use_lowres_forcing = false,
    )
    forcing = (; atmos, radiation)

    # Read in LAI from MODIS data
    LAI = ClimaLand.Canopy.prescribed_lai_modis(
        surface_space,
        start_date,
        stop_date,
    )
    land = LandModel{FT}(forcing, LAI, toml_dict, domain, Δt;)
    return land
end

start_date = DateTime("2008-03-01")
stop_date = DateTime("2012-03-01")
Δt = 900.0
longlat = FT.((-151.2, 67.7))#FT.((-74.62, 48.8))
zlim = FT.((-15, 0))
nelements = 20
dz_tuple = FT.((3, 0.04))
domain = ClimaLand.Domains.Column(; zlim, longlat, nelements, dz_tuple);
toml_dict = LP.create_toml_dict(FT)

model = setup_model(FT, start_date, stop_date, Δt, domain, toml_dict);
diagnostics = ClimaLand.default_diagnostics(
    model,
    start_date;
    output_writer = ClimaDiagnostics.Writers.NetCDFWriter(
        domain.space.subsurface,
        outdir;
        start_date,
    ),
    reduction_period = :monthly,
    reduction_type = :average,
    output_vars = [
        "shf",
        "lhf",
        "trans",
        "swu",
        "lwu",
        "sr",
        "ssr",
        "precip",
        "et",
        "lai", "sath", "sfsat", "infil", "swc", "si", "tsoil", "swe", "snowc", "iwc"
    ],
);
simulation =
    LandSimulation(start_date, stop_date, Δt, model; outdir, diagnostics);

@info "Run: Global Soil-Canopy-Snow-SoilCO2 Model"
@info "Resolution: $(domain.nelements)"
@info "Timestep: $Δt s"
@info "Start Date: $start_date"
@info "Stop Date: $stop_date"
CP.log_parameter_information(toml_dict, joinpath(root_path, "parameters.toml"))
ClimaLand.Simulations.solve!(simulation);
swc_data = NCDataset(joinpath(outdir, "swc_1M_average.nc"))["swc"]
times = NCDataset(joinpath(outdir, "swc_1M_average.nc"))["time"]
z = NCDataset(joinpath(outdir, "swc_1M_average.nc"))["z"]
si_data = NCDataset(joinpath(outdir, "si_1M_average.nc"))["si"]
tsoil_data = NCDataset(joinpath(outdir, "tsoil_1M_average.nc"))["tsoil"]
snowc_data = NCDataset(joinpath(outdir, "snowc_1M_average.nc"))["snowc"]
sr_data = NCDataset(joinpath(outdir, "sr_1M_average.nc"))["sr"]
ssr_data = NCDataset(joinpath(outdir, "ssr_1M_average.nc"))["ssr"]
infil_data = NCDataset(joinpath(outdir, "infil_1M_average.nc"))["infil"]
sfsat_data = NCDataset(joinpath(outdir, "sfsat_1M_average.nc"))["sfsat"]
sath_data = NCDataset(joinpath(outdir, "sath_1M_average.nc"))["sath"]
iwc_data = NCDataset(joinpath(outdir, "iwc_1M_average.nc"))["iwc"]

ν = parent(model.soil.parameters.ν)[:]
θ_r = parent(model.soil.parameters.θ_r)[:]
S(x; ν = ν,θ_r = 0.0 ) = (x .- θ_r)./(ν .- θ_r)
using CairoMakie
fig = Figure()
ax = Axis(fig[1,1], xlabel = "S", ylabel = "z", title = "April")
lines!(ax, S(swc_data[times[:] .== DateTime("2011-04-01"), :][:]),z[:],  label = "April", color = :red)
lines!(ax, S(si_data[times[:] .== DateTime("2011-04-01"), :][:]),z[:],  label = "", color = :red, linestyle= :dash)
ylims!(ax, [-6, 0])
ax = Axis(fig[2,1], xlabel = "S", ylabel = "z", title = "June")
lines!(ax, S(swc_data[times[:] .== DateTime("2011-06-01"), :][:]), z[:],label = "June", color = :blue)
lines!(ax, S(si_data[times[:] .== DateTime("2011-06-01"), :][:]),z[:],  label = "", color = :blue, linestyle= :dash)
ylims!(ax, [-6, 0])
ax = Axis(fig[3,1], xlabel = "S", ylabel = "z", title = "August")
lines!(ax, S(swc_data[times[:] .== DateTime("2011-08-01"), :][:]), z[:],label = "Aug", color = :purple)
lines!(ax, S(si_data[times[:] .== DateTime("2011-08-01"), :][:]),z[:],  label = "", color = :purple, linestyle= :dash)
ylims!(ax, [-6, 0])
ax = Axis(fig[1,2], xlabel = "S", ylabel = "z", title = "October")
lines!(ax, S(swc_data[times[:] .== DateTime("2011-10-01"), :][:]), z[:],label = "Oct", color = :yellow)
lines!(ax, S(si_data[times[:] .== DateTime("2011-10-01"), :][:]),z[:],  label = "", color = :yellow, linestyle= :dash)
ylims!(ax, [-6, 0])
ax = Axis(fig[2,2], xlabel = "S", ylabel = "z", title = "December")
lines!(ax, S(swc_data[times[:] .== DateTime("2011-12-01"), :][:]), z[:],label = "Dec", color = :pink)
lines!(ax, S(si_data[times[:] .== DateTime("2011-12-01"), :][:]),z[:],  label = "", color = :pink, linestyle= :dash)
ylims!(ax, [-6, 0])
ax = Axis(fig[3,2], xlabel = "S", ylabel = "z", title = "Feb")
lines!(ax, S(swc_data[times[:] .== DateTime("2012-02-01"), :][:]), z[:],label = "Feb", color = :brown)
lines!(ax, S(si_data[times[:] .== DateTime("2012-02-01"), :][:]),z[:],  label = "", color = :brown, linestyle= :dash)
ylims!(ax, [-6, 0])
save(joinpath(outdir, "swc.png"), fig)


fig = Figure()
ax = Axis(fig[1,1], xlabel = "", ylabel = "", title = "iwc")
lines!(ax, times[:],iwc_data[:, 1][:])
ax = Axis(fig[2,1], xlabel = "", ylabel = "", title = "runoff")
lines!(ax, times[:],sr_data[:, 1][:])
lines!(ax, times[:],ssr_data[:, 1][:], color = :red)
ax = Axis(fig[2,2], xlabel = "", ylabel = "", title = "wtd")
lines!(ax, times[:],15 .- sath_data[:, 1][:])
ax = Axis(fig[1,2], xlabel = "", ylabel = "", title = "fsat")
lines!(ax, times[:],sfsat_data[:, 1][:])
save(joinpath(outdir, "rates.png"), fig)
