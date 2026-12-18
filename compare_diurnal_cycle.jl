using ClimaAnalysis
using Dates
using CairoMakie
using Statistics
cl_era5_1 = ClimaAnalysis.OutputVar("snowy_land_pmodel_longrun_gpu/global_diagnostics/output_0000/tsoil_era5_1_1h_average.nc", "tsoil_era5_1")
lon = cl_era5_1.dims["lon"]
lat = cl_era5_1.dims["lat"]
#cl_era5_2 = ClimaAnalysis.OutputVar("snowy_land_pmodel_longrun_gpu/global_diagnostics/output_0001/tsoil_era5_2_1h_average.nc", "tsoil_era5_2")
cl_ct = ClimaAnalysis.OutputVar("snowy_land_pmodel_longrun_gpu/global_diagnostics/output_0000/ct_1h_average.nc", "ct")

era5_1 = ClimaAnalysis.OutputVar("/scratch/kdeck/9484e4ce55efee36130df15d9b127167.nc", "stl1")
era5_1 = ClimaAnalysis.shift_longitude(era5_1, -180.0, 180.0)
ClimaAnalysis.reverse_dim!(era5_1, "latitude")
era5_1 = ClimaAnalysis.resampled_as(era5_1; lon = lon, lat = lat)


era5_tsk = ClimaAnalysis.OutputVar("/scratch/kdeck/9484e4ce55efee36130df15d9b127167.nc", "skt")
era5_tsk = ClimaAnalysis.shift_longitude(era5_tsk, -180.0, 180.0)
ClimaAnalysis.reverse_dim!(era5_tsk, "latitude")
era5_tsk = ClimaAnalysis.resampled_as(era5_tsk; lon = lon, lat = lat)

cl_dates = DateTime(cl_era5_1.attributes["start_date"]) .+ Second.(cl_era5_1.dims["time"])
era5_dates = DateTime(era5_1.attributes["start_date"]) .+ Second.(era5_1.dims["valid_time"])
hod = Hour.(collect(0:2:22))
days = DateTime(2009)+Month(6) .+ Day.(collect(0:1:30))



cl_1_diurnal = zeros(360,180, 12)
era5_1_diurnal = zeros(360,180, 12)

cl_ct_diurnal = zeros(360,180, 12)
era5_tsk_diurnal = zeros(360,180, 12)
for (i,hour) in enumerate(hod)
    cl_mask = (Hour.(cl_dates) .== hour) .&& (Month.(cl_dates) .== Month(7))
    era5_mask = (Hour.(era5_dates) .== hour)
    @assert era5_dates[era5_mask] == cl_dates[cl_mask]
    cl_1_diurnal[:,:,i] .= mean(cl_era5_1.data[cl_mask,:,:], dims = 1)[1,:,:]
    tmp = era5_1.data[:,:,era5_mask];
    tmp[ismissing.(tmp)] .= NaN
    era5_1_diurnal[:,:,i] .= mean(tmp, dims = 3)[:,:,1]

    cl_ct_diurnal[:,:,i] .= mean(cl_ct.data[cl_mask,:,:], dims = 1)[1,:,:]
    tmp = era5_tsk.data[:,:,era5_mask];
    tmp[ismissing.(tmp)] .= NaN
    era5_tsk_diurnal[:,:,i] .= mean(tmp, dims = 3)[:,:,1]
end

era5_1_amplitude = (maximum(era5_1_diurnal, dims = 3) .- minimum(era5_1_diurnal, dims = 3))[:,:,1]
era5_1_mean = (mean(era5_1_diurnal, dims = 3))[:,:,1]
cl_1_amplitude = (maximum(cl_1_diurnal, dims = 3) .- minimum(cl_1_diurnal, dims = 3))[:,:,1]
cl_1_mean = (mean(cl_1_diurnal, dims = 3))[:,:,1]

fig = Figure(size = (600, 500))
ax = Axis(fig[1,1], title = "ERA5 Daily Mean - July")
hm = heatmap!(ax, lon, lat, era5_1_mean, )
Colorbar(fig[1, 2], hm)

ax2 = Axis(fig[2,1], title = "Bias Daily Mean")
hm2 = heatmap!(ax2, lon, lat, (cl_1_mean .- era5_1_mean), colorrange = (-4,4), colormap = Reverse(:RdBu),)
Colorbar(fig[2, 2], hm2)
save("daily_mean_everydt.png", fig)

fig = Figure(size = (600, 500))
ax = Axis(fig[1,1], title = "ERA5 Diurnal Amp - July")
hm = heatmap!(ax, lon, lat, era5_1_amplitude, )
Colorbar(fig[1, 2], hm)

ax2 = Axis(fig[2,1], title = "Bias Diurnal Amp")
hm2 = heatmap!(ax2, lon, lat, (cl_1_amplitude .- era5_1_amplitude), colorrange = (-10,10), colormap = Reverse(:RdBu),)
Colorbar(fig[2, 2], hm2)
save("daily_amp_everydt.png", fig)



era5_ct_amplitude = (maximum(era5_tsk_diurnal, dims = 3) .- minimum(era5_tsk_diurnal, dims = 3))[:,:,1]
era5_ct_mean = (mean(era5_tsk_diurnal, dims = 3))[:,:,1]
cl_ct_amplitude = (maximum(cl_ct_diurnal, dims = 3) .- minimum(cl_ct_diurnal, dims = 3))[:,:,1]
cl_ct_mean = (mean(cl_ct_diurnal, dims = 3))[:,:,1]

fig = Figure(size = (600, 500))
ax = Axis(fig[1,1], title = "ERA5 Daily Mean - July")
hm = heatmap!(ax, lon, lat, era5_ct_mean, )
Colorbar(fig[1, 2], hm)

ax2 = Axis(fig[2,1], title = "Bias Daily Mean")
hm2 = heatmap!(ax2, lon, lat, (cl_ct_mean .- era5_ct_mean), colorrange = (-4,4), colormap = Reverse(:RdBu),)
Colorbar(fig[2, 2], hm2)
save("sk_daily_mean.png", fig)

fig = Figure(size = (600, 500))
ax = Axis(fig[1,1], title = "ERA5 Diurnal Amp - July")
hm = heatmap!(ax, lon, lat, era5_ct_mean, )
Colorbar(fig[1, 2], hm)

ax2 = Axis(fig[2,1], title = "Bias Diurnal Amp")
hm2 = heatmap!(ax2, lon, lat, (cl_ct_amplitude .- era5_ct_amplitude), colorrange = (-10,10), colormap = Reverse(:RdBu),)
Colorbar(fig[2, 2], hm2)
save("sk_daily_amp.png", fig)
