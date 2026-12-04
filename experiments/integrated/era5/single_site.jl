import ClimaComms
ClimaComms.@import_required_backends
using ClimaUtilities.ClimaArtifacts
import ClimaUtilities.TimeManager: ITime, date

import ClimaDiagnostics
import ClimaUtilities
using NCDatasets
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
root_path = "snowy_land_pmodel_single_site_sweden"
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

start_date = DateTime("2008-01-01")
stop_date = DateTime("2012-12-31")
Δt = 900.0
longlat = FT.((16.17,63.6))#FT.((-151.2, 67.7))#FT.((-74.62, 48.8))
zlim = FT.((-20, 0))
nelements = 20
dz_tuple = FT.((5, 0.04))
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
        "lai", "wtd", "sfsat", "swc", "si", "tsoil", "swe", "snowc", "iwc", "zfr","msf",
    ],
);
ic_path = "../ClimaArtifacts/tmp_spinup/tmp_ic/tmp_spunup_ic.nc"
    set_ic! = ClimaLand.Simulations.make_set_initial_state_from_file(ic_path,
        model,
    )
#    set_ic! = ClimaLand.Simulations.make_set_initial_state_from_atmos_and_parameters(model)
simulation =
    LandSimulation(start_date, stop_date, Δt, model; set_ic!, outdir, diagnostics);

@info "Run: Global Soil-Canopy-Snow-SoilCO2 Model"
@info "Resolution: $(domain.nelements)"
@info "Timestep: $Δt s"
@info "Start Date: $start_date"
@info "Stop Date: $stop_date"
CP.log_parameter_information(toml_dict, joinpath(root_path, "parameters.toml"))
ClimaLand.Simulations.solve!(simulation);
diag_dt_suffix = "1M"
swc_data = NCDataset(joinpath(outdir, "swc_$(diag_dt_suffix)_average.nc"))["swc"]
times = NCDataset(joinpath(outdir, "swc_$(diag_dt_suffix)_average.nc"))["time"]
z = NCDataset(joinpath(outdir, "swc_$(diag_dt_suffix)_average.nc"))["z"]
si_data = NCDataset(joinpath(outdir, "si_$(diag_dt_suffix)_average.nc"))["si"]
tsoil_data = NCDataset(joinpath(outdir, "tsoil_$(diag_dt_suffix)_average.nc"))["tsoil"]
snowc_data = NCDataset(joinpath(outdir, "snowc_$(diag_dt_suffix)_average.nc"))["snowc"]
sr_data = NCDataset(joinpath(outdir, "sr_$(diag_dt_suffix)_average.nc"))["sr"]
ssr_data = NCDataset(joinpath(outdir, "ssr_$(diag_dt_suffix)_average.nc"))["ssr"]
sfsat_data = NCDataset(joinpath(outdir, "sfsat_$(diag_dt_suffix)_average.nc"))["sfsat"]
wtd_data = NCDataset(joinpath(outdir, "wtd_$(diag_dt_suffix)_average.nc"))["wtd"]
iwc_data = NCDataset(joinpath(outdir, "iwc_$(diag_dt_suffix)_average.nc"))["iwc"]
zfr_data = NCDataset(joinpath(outdir, "zfr_$(diag_dt_suffix)_average.nc"))["zfr"]
msf_data = NCDataset(joinpath(outdir, "msf_$(diag_dt_suffix)_average.nc"))["msf"]
et_data =  NCDataset(joinpath(outdir, "et_$(diag_dt_suffix)_average.nc"))["et"]
p_data =  NCDataset(joinpath(outdir, "precip_$(diag_dt_suffix)_average.nc"))["precip"]
trans_data =  NCDataset(joinpath(outdir, "trans_$(diag_dt_suffix)_average.nc"))["trans"]
ν = parent(model.soil.parameters.ν)[:]
θ_r = parent(model.soil.parameters.θ_r)[:]
S(x; ν = ν,θ_r = 0.0 ) = (x .- θ_r)./(ν .- θ_r)
y1 = "2011"
dates= [DateTime("$(y1)-01-01"), DateTime("$(y1)-03-01"), DateTime("$(y1)-05-01"), DateTime("$(y1)-07-01"), DateTime("$(y1)-09-01"), DateTime("$(y1)-11-01")]
using CairoMakie
fig = Figure()
for (i, d) in enumerate(dates)
    row = i % 2
    column = i % 3
ax = Axis(fig[row,column], xlabel = "S", ylabel = "z", title = "$d")
lines!(ax, S(swc_data[times[:] .== d, :][:]),z[:],  label = "", color = :red)
lines!(ax, S(si_data[times[:] .== d, :][:]),z[:],  label = "", color = :red, linestyle= :dash)
ylims!(ax, [-4, 0])
end
save(joinpath(root_path, "swc2.png"), fig)


fig = Figure(size = (1000,1000))
ax = Axis(fig[1,1], xlabel = "", ylabel = "", title = "iwc")
lines!(ax, times[:],iwc_data[:, 1][:])
ax = Axis(fig[2,1], xlabel = "", ylabel = "", title = "runoff")
lines!(ax, times[:],sr_data[:, 1][:])
lines!(ax, times[:],ssr_data[:, 1][:], color = :red)
#lines!(ax, times[:],-1 .* infc_data[:, 1][:], color = :green)
lines!(ax, times[:],sr_data[:, 1][:].+ssr_data[:, 1][:], color = :purple)
ax = Axis(fig[2,2], xlabel = "", ylabel = "", title = "wtd")
lines!(ax, times[:],wtd_data[:, 1][:])
lines!(ax, times[:],zfr_data[:, 1][:], color = :red)
ylims!(ax, [-4, 4])
ax = Axis(fig[1,2], xlabel = "", ylabel = "", title = "fsat")
lines!(ax, times[:],sfsat_data[:, 1][:])
save(joinpath(root_path, "rates2.png"), fig)


fig = Figure(size = (1000,1000))
ax = Axis(fig[1,1], xlabel = "", ylabel = "")
lines!(ax, times[:],et_data[:, 1][:])
lines!(ax, times[:],trans_data[:, 1][:])
ax = Axis(fig[2,1], xlabel = "", ylabel = "")
lines!(ax, times[:],-1 .* p_data[:, 1][:])
lines!(ax, times[:],(sr_data[:, 1][:] .+ ssr_data[:,1][:]) .* 1000)
lines!(ax, times[:], zeros(length(times[:])) .+ parent(model.soil.parameters.K_sat)[end])
ax = Axis(fig[1,2], xlabel = "", ylabel = "")
lines!(ax, times[:],iwc_data[:, 1][:]./ 1000 ./ 0.1 ./ 0.52)
ax = Axis(fig[2,2], xlabel = "", ylabel = "")
lines!(ax, times[:],swc_data[:, end][:] ./ 0.52)
lines!(ax, times[:],swc_data[:, end-1][:] ./ 0.52)
lines!(ax, times[:],si_data[:, end][:] ./ 0.52)
lines!(ax, times[:],si_data[:, end-1][:] ./ 0.52)

save(joinpath(root_path, "else.png"), fig)

