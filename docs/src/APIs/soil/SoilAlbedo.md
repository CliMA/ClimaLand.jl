## Parameterizing Soil Albedo

The soil model calls [`ClimaLand.Soil.update_albedo!`](@ref) to set albedo
in the photosynthetically active radiation (PAR) and near-infrared (NIR)
bands. Two subtypes of `AbstractSoilAlbedoParameterization` provide this
method:

- [`ClimaLand.Soil.ConstantTwoBandSoilAlbedo`](@ref) holds both bands fixed
  in time.
- [`ClimaLand.Soil.CLMTwoBandSoilAlbedo`](@ref) darkens each band as the
  near-surface water content `θ_sfc` increases, up to the wet limit.

The CLM parameterization counts pore ice as its liquid water equivalent.
Freezing at fixed water mass thus leaves `θ_sfc` unchanged. This is a
moisture proxy, not a model of exposed ice or its optical properties.
The model applies [`ClimaLand.Soil.albedo_from_moisture`](@ref) to each
band after averaging moisture over the surface layers:

```julia
@. p.soil.PAR_albedo = albedo_from_moisture(
    θ_sfc,
    PAR_albedo_dry,
    PAR_albedo_wet,
    moisture_intercept,
    moisture_slope,
)
@. p.soil.NIR_albedo = albedo_from_moisture(
    θ_sfc,
    NIR_albedo_dry,
    NIR_albedo_wet,
    moisture_intercept,
    moisture_slope,
)
```

The intercept and slope of the dependence on moisture are the parameters
`soil_albedo_moisture_intercept` and `soil_albedo_moisture_slope` in
`toml/default_parameters.toml`.

### Creating a new albedo parameterization

Suppose you want to define a new parameterization which models albedo
as a linear combination of the albedos of quartz, organic matter, minerals
and water, treating NIR and PAR albedos the same.

First, create the type:

```julia
using ClimaLand

struct SoilAlbedoFromComposition{FT <: AbstractFloat} <:
       ClimaLand.Soil.AbstractSoilAlbedoParameterization
    α_quartz::FT
    α_minerals::FT
    α_om::FT
    α_water::FT
end
```

And then create the method of `update_albedo!`:

```julia
function ClimaLand.Soil.update_albedo!(
    bc::ClimaLand.Soil.AtmosDrivenFluxBC,
    albedo::SoilAlbedoFromComposition,
    Y,
    p,
    soil_domain,
    model_parameters,
)
    # unpack parameters of the albedo model
    (; α_quartz, α_minerals, α_om, α_water) = albedo
    # unpack composition parameters from the soil parameters
    (; ν_ss_om, ν_ss_quartz) = model_parameters
    # Extract the values at the top level
    ν_ss_om_sfc = ClimaLand.Domains.top_center_to_surface(ν_ss_om)
    ν_ss_quartz_sfc = ClimaLand.Domains.top_center_to_surface(ν_ss_quartz)
    # Extract the top layer's volumetric water content
    θ_l_sfc = ClimaLand.Domains.top_center_to_surface(p.soil.θ_l)

    # Compute the linear combination on the surface space
    @. p.soil.PAR_albedo =
        α_water * θ_l_sfc +
        (1 - θ_l_sfc) * (
            α_quartz * ν_ss_quartz_sfc +
            α_om * ν_ss_om_sfc +
            α_minerals * (1 - ν_ss_om_sfc - ν_ss_quartz_sfc)
        )
    p.soil.NIR_albedo .= p.soil.PAR_albedo
end
```

```@docs
ClimaLand.Soil.CLMTwoBandSoilAlbedo
ClimaLand.Soil.ConstantTwoBandSoilAlbedo
ClimaLand.Soil.albedo_from_moisture
ClimaLand.Soil.update_albedo!
```
