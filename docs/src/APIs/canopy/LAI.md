# Optimal LAI

```@meta
CurrentModule = ClimaLand.Canopy
```

## Models and Parameters

```@docs
ClimaLand.Canopy.ZhouOptimalLAIModel
ClimaLand.Canopy.CroplandLAI
ClimaLand.Canopy.CroplandLAI(surface_space)
ClimaLand.Canopy.OptimalLAIParameters
ClimaLand.Canopy.OptimalLAIParameters{FT}(toml_dict::CP.ParamDict) where {FT}
ClimaLand.Canopy.ClimateRootingDepth
```

## Methods

```@docs
ClimaLand.Canopy.compute_A0
ClimaLand.Canopy.potential_gpp_transpiration
ClimaLand.Canopy.compute_L_steady_target
ClimaLand.Canopy.compute_L_max
ClimaLand.Canopy.compute_m
ClimaLand.Canopy.compute_steady_state_LAI
ClimaLand.Canopy.lambertw0
ClimaLand.Canopy.storage_index
ClimaLand.Canopy.climate_rooting_depth
ClimaLand.Canopy.climate_rooting_depth_map
ClimaLand.Canopy.rooting_depth_from_d95
```
