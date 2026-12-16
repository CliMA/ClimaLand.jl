# Canopy Interception

```@meta
CurrentModule = ClimaLand.Canopy
```

## Models and Parameters

```@docs
ClimaLand.Canopy.AbstractCanopyInterceptionModel
ClimaLand.Canopy.NoCanopyInterception
ClimaLand.Canopy.CanopyInterceptionModel
ClimaLand.Canopy.CanopyInterceptionModel{FT}(toml_dict::CP.ParamDict, Δt) where {FT <: AbstractFloat}
ClimaLand.Canopy.CanopyInterceptionParameters
```

## Methods

```@docs
ClimaLand.Canopy.update_interception!
ClimaLand.Canopy.update_interception_evaporation!
ClimaLand.Canopy.update_flux_temperature_derivatives!
ClimaLand.Canopy.interception_capacity
ClimaLand.Canopy.canopy_wet_fraction
ClimaLand.Canopy.intercepted_rain
ClimaLand.Canopy.canopy_drip
ClimaLand.Canopy.wet_fraction
ClimaLand.Canopy.wet_supply
ClimaLand.Canopy.capped_wet_fraction
ClimaLand.Canopy.canopy_vapor_conductance
ClimaLand.Canopy.capped_canopy_vapor_conductance
ClimaLand.Canopy.wet_conductance_share
ClimaLand.Canopy.canopy_transpiration
ClimaLand.Canopy.ground_liquid_precipitation
ClimaLand.Canopy.interception_energy_flux
```
