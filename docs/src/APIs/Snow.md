Snow Model

```@meta
CurrentModule = ClimaLand.Snow
```
## Snow Model and Parameters

```@docs
ClimaLand.Snow.SnowModel
ClimaLand.Snow.SnowModel()
ClimaLand.Snow.SnowModel(
    FT,
    domain,
    forcing,
    toml_dict::CP.ParamDict,
    Δt;
)
ClimaLand.Snow.SnowParameters
ClimaLand.Snow.SnowParameters(toml_dict::CP.ParamDict, Δt)
```

## Snow Functions of State

```@docs
ClimaLand.Snow.specific_heat_capacity
ClimaLand.Snow.snow_thermal_conductivity
ClimaLand.Snow.snow_bulk_temperature
ClimaLand.Snow.liquid_mass_fraction
ClimaLand.Snow.maximum_liquid_mass_fraction
ClimaLand.Snow.runoff_timescale
ClimaLand.Snow.compute_water_runoff
ClimaLand.Snow.energy_from_q_l_and_swe
ClimaLand.Snow.energy_from_T_and_swe
ClimaLand.Snow.update_snow_cover_fraction!
ClimaLand.Snow.wuwu_snow_cover_fraction
ClimaLand.Snow.effective_snow_depth_scale
ClimaLand.Snow.subgrid_topographic_std
update_snow_albedo!
ClimaLand.Snow.spectral_albedo_contrast
ClimaLand.Snow.snow_albedo_par
ClimaLand.Snow.snow_albedo_nir
ClimaLand.Snow.minimum_snow_albedo
maximum_snow_cover_fraction!(p, prognostic_land_components)
maximum_snow_cover_fraction!(
    p,
    prognostic_land_components::Union{
        Val{(:canopy, :lake, :snow, :soil, :soilco2)},
        Val{(:canopy, :lake, :snow, :soil)},},
)
```

## Computing fluxes for snow

```@docs
ClimaLand.Snow.snow_boundary_fluxes!
ClimaLand.Snow.phase_change_flux
ClimaLand.Snow.AtmosDrivenSnowBC
```

## Snow parameterizations

```@docs
ClimaLand.Snow.WuWuSnowCoverFractionModel
ClimaLand.Snow.JordanSnowConductivityModel
ClimaLand.Snow.SturmSnowConductivityModel
ClimaLand.Snow.ZenithAngleAlbedoModel
ClimaLand.Snow.ConstantAlbedoModel
```
