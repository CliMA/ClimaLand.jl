# Radiative Transfer

```@meta
CurrentModule = ClimaLand.Canopy
```

## Models and Parameters

```@docs
ClimaLand.Canopy.TwoStreamModel
ClimaLand.Canopy.TwoStreamModel{FT}(
    domain,
    toml_dict::CP.ParamDict
) where {FT <: AbstractFloat}
ClimaLand.Canopy.BeerLambertModel
ClimaLand.Canopy.BeerLambertModel{FT}(
    domain,
    toml_dict::CP.ParamDict;
) where {FT <: AbstractFloat}
ClimaLand.Canopy.EnvBeerLambertModel
ClimaLand.Canopy.EnvBeerLambertModel{FT}(
    domain,
    toml_dict::CP.ParamDict;
) where {FT <: AbstractFloat}
ClimaLand.Canopy.BeerLambertParameters
ClimaLand.Canopy.BeerLambertParameters(toml_dict::CP.ParamDict)
ClimaLand.Canopy.EnvBeerLambertParameters
ClimaLand.Canopy.TwoStreamParameters
ClimaLand.Canopy.TwoStreamParameters(toml_dict::CP.ParamDict)
```

## Radiative Transfer Parameterizations
```@docs
ClimaLand.Canopy.ConstantGFunction
ClimaLand.Canopy.CLMGFunction
ClimaLand.Canopy.EnvGFunction
```

## Methods

```@docs
ClimaLand.Canopy.canopy_radiant_energy_fluxes!
ClimaLand.Canopy.ground_albedo_PAR
ClimaLand.Canopy.ground_albedo_NIR
ClimaLand.Canopy.compute_fractional_absorbances!
ClimaLand.Canopy.stem_area_fraction
ClimaLand.Canopy.plant_area_weighted
ClimaLand.Canopy.leaf_absorption_fraction
ClimaLand.Canopy.leaf_fAPAR
ClimaLand.Canopy.canopy_sw_rt_beer_lambert
ClimaLand.Canopy.canopy_sw_rt_env_beer_lambert
ClimaLand.Canopy.canopy_ground_sw_fractions
ClimaLand.Canopy.canopy_sw_rt_two_stream
ClimaLand.Canopy.extinction_coeff
ClimaLand.Canopy.compute_G
ClimaLand.Canopy.compute_PAR!
ClimaLand.Canopy.compute_NIR!
ClimaLand.Canopy.compute_PPFD
```
