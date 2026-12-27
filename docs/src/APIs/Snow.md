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

!!! note "Latent heat flux reference enthalpy convention"
    [`SnowModel`](@ref) stores internal energy under the liquid-water-at-`T_0`
    reference enthalpy convention (`h_l(T_0) = 0`, `h_i(T_0) = -LH_f0`,
    `h_v(T_0) = LH_v0`, where `h_v(T_0)` is a reference enthalpy, not vapor
    internal energy, and `shf` carries the vapor sensible/geopotential part).
    Only the phase-independent virtual heat capacity `ρ_l * ΔS * cp_i` is
    referenced to `T_freeze` (`U = U_f + C * (T - T_freeze)`), while real snow
    storage and the latent-only incoming snowfall convention (`-LH_f0` per kg)
    remain unchanged. The reported per-snow-area turbulent latent heat flux
    `lhf = LH_v0 * E` (where `E = ρ_l * vapor_flux` in kg/(m² s)) represents the
    reference latent component of exchanged vapor energy; the fusion-enthalpy
    jump `(1 - q_l) * LH_f0 * E` is accounted for in the prognostic ice-mass
    budget rather than in `lhf` itself, so `lhf` is consistent with bulk `dU/dt`
    under this convention. When comparing snow-tile `lhf` against diagnostic
    products that apply `LH_s0 = LH_v0 + LH_f0` over snow/ice, add the reference
    jump `(1 - q_l) * LH_f0 * E` on snow-covered area (matching sign and area
    weighting conventions) rather than comparing `lhf` directly to `LH_s0 * E`.

!!! note "Liquid-water drainage on MinimumDensityModel"
    For `MinimumDensityModel`, snow runoff drains excess liquid at fixed
    ice toward the exact drained-state equilibrium ratio
    `r = q* * (1 + (1 - b) * q*) / (1 - θ_r)`, where `b = ρ_min / ρ_l` and
    `q* >= 0` is the positive root of `q* * (b + (1 - b) * q*) = θ_r`, without
    a `T > T_freeze` switch. Other `AbstractDensityModel`s (including
    `NeuralDepthModel`) retain the existing `compute_water_runoff` /
    `maximum_liquid_mass_fraction` fallback (which includes the `T > T_freeze`
    switch).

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
