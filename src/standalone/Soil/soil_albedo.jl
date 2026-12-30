export update_albedo!, CLMTwoBandSoilAlbedo, ConstantTwoBandSoilAlbedo

abstract type AbstractSoilAlbedoParameterization end

"""
    ConstantTwoBandSoilAlbedo{
        SF <: Union{AbstractFloat, ClimaCore.Fields.Field},
    } <: AbstractSoilAlbedoParameterization

A parameterization for soil albedo: the soil albedo is 
defined in two bands (PAR and NIR), can spatially vary or
be set to scalar, but is assumed not to vary in time (or
with water content).
"""
struct ConstantTwoBandSoilAlbedo{
    SF <: Union{AbstractFloat, ClimaCore.Fields.Field},
} <: AbstractSoilAlbedoParameterization
    "Soil PAR Albedo"
    PAR_albedo::SF
    "Soil NIR Albedo"
    NIR_albedo::SF
end

function ConstantTwoBandSoilAlbedo{FT}(;
    PAR_albedo::FT = FT(0.2),
    NIR_albedo::FT = FT(0.4),
) where {FT}
    ConstantTwoBandSoilAlbedo{FT}(PAR_albedo, NIR_albedo)
end


"""
    update_albedo!(
        bc::AtmosDrivenFluxBC,
        albedo::ConstantTwoBandSoilAlbedo,
        Y,
        p,
        soil_domain,
        model_parameters,
    )

Updates PAR and NIR albedo using the temporally-constant parameters 
provided in `albedo`; these values may be spatially varying.

For the temporally-constant albedo model, there is no need to update 
the values each step, or have an allocated spot in the cache for them. This
can be optimized in the future.
"""
function update_albedo!(
    bc::AtmosDrivenFluxBC,
    albedo::ConstantTwoBandSoilAlbedo,
    Y,
    p,
    soil_domain,
    model_parameters,
)
    @. p.soil.PAR_albedo = albedo.PAR_albedo
    @. p.soil.NIR_albedo = albedo.NIR_albedo
end

"""
    CLMTwoBandSoilAlbedo{
        FT <: AbstractFloat,
        SF <: Union{FT, ClimaCore.Fields.Field},
    } <: AbstractSoilAlbedoParameterization

A parameterization for soil albedo: the soil albedo is
defined in two bands (PAR and NIR), and can spatially vary or
be set to scalar. In each band, it decreases from a dry to a wet value
as the surface moisture increases; see [`albedo_from_moisture`](@ref).

The surface moisture is the average over the depth `albedo_calc_top_thickness`
of the liquid-water-equivalent (LWE) volumetric water content
```math
\\theta = \\mathrm{clamp}(\\theta_l + (\\rho_i / \\rho_l) \\theta_i, 0, \\nu),
```
where ``\\theta_l`` and ``\\theta_i`` are volumetric liquid and ice contents
[m³/m³], ``\\rho_l`` and ``\\rho_i`` are their densities [kg/m³], and ``\\nu``
is the porosity [m³/m³]. Freezing or melting pore water at fixed total water
mass leaves ``\\theta`` and the albedo unchanged; ice enters as equivalent
liquid mass rather than liquid-plus-ice volume or separate ice optics, so it
follows the same darkening curve as liquid water. The average includes layers
centered within this depth, and always the top layer.

Default dry and wet albedos come from the CLM 3.0 soil color map
[LawrenceChase2007](@cite).

# Fields
- `PAR_albedo_dry`: Dry-soil PAR albedo [-].
- `NIR_albedo_dry`: Dry-soil NIR albedo [-].
- `PAR_albedo_wet`: Wet-soil PAR albedo [-].
- `NIR_albedo_wet`: Wet-soil NIR albedo [-].
- `albedo_calc_top_thickness`: Averaging depth below the surface [m]; defaults
  to `0.02`.
- `moisture_intercept`: Maximum albedo increase above wet value at zero water
  content [-]; defaults to `toml_dict["soil_albedo_moisture_intercept"]`.
- `moisture_slope`: Albedo decrease per unit volumetric water content [-];
  defaults to `toml_dict["soil_albedo_moisture_slope"]`.

# Examples
```julia
using ClimaLand
import ClimaLand.Parameters as LP

toml_dict = LP.create_toml_dict(Float64)
albedo = ClimaLand.Soil.CLMTwoBandSoilAlbedo(
    toml_dict;
    PAR_albedo_dry = 0.20,
    NIR_albedo_dry = 0.40,
    PAR_albedo_wet = 0.09,
    NIR_albedo_wet = 0.29,
)
```
"""
struct CLMTwoBandSoilAlbedo{
    FT <: AbstractFloat,
    SF <: Union{FT, ClimaCore.Fields.Field},
} <: AbstractSoilAlbedoParameterization
    PAR_albedo_dry::SF
    NIR_albedo_dry::SF
    PAR_albedo_wet::SF
    NIR_albedo_wet::SF
    albedo_calc_top_thickness::FT
    moisture_intercept::FT
    moisture_slope::FT
end

"""
    CLMTwoBandSoilAlbedo(
        toml_dict::CP.ParamDict;
        PAR_albedo_dry,
        NIR_albedo_dry,
        PAR_albedo_wet,
        NIR_albedo_wet,
        albedo_calc_top_thickness = 0.02,
        moisture_intercept = toml_dict["soil_albedo_moisture_intercept"],
        moisture_slope = toml_dict["soil_albedo_moisture_slope"],
    )

Create a [`CLMTwoBandSoilAlbedo`](@ref) using parameters from `toml_dict`.
Keyword arguments match the struct fields and default to the values listed
there.
"""
function CLMTwoBandSoilAlbedo(
    toml_dict::CP.ParamDict;
    PAR_albedo_dry,
    NIR_albedo_dry,
    PAR_albedo_wet,
    NIR_albedo_wet,
    albedo_calc_top_thickness = CP.float_type(toml_dict)(0.02),
    moisture_intercept = toml_dict["soil_albedo_moisture_intercept"],
    moisture_slope = toml_dict["soil_albedo_moisture_slope"],
)
    FT = CP.float_type(toml_dict)
    return CLMTwoBandSoilAlbedo{FT, typeof(PAR_albedo_dry)}(
        PAR_albedo_dry,
        NIR_albedo_dry,
        PAR_albedo_wet,
        NIR_albedo_wet,
        albedo_calc_top_thickness,
        moisture_intercept,
        moisture_slope,
    )
end


"""
    albedo_from_moisture(θ_sfc, albedo_dry, albedo_wet, intercept, slope)

Compute the soil albedo [-] in one band from the surface volumetric water
content `θ_sfc`, dry and wet albedos, `intercept` ``a``, and `slope` ``b``:
```math
\\alpha = \\min[
    \\alpha_{\\mathrm{wet}} + \\max(a - b \\theta_{\\mathrm{sfc}}, 0),
    \\alpha_{\\mathrm{dry}}
],
```
following the Community Land Model (`SurfaceAlbedoMod.F90` in
<https://github.com/ESCOMP/CTSM>), where ``a = 0.11`` and ``b = 0.40``. For
``\\theta_{\\mathrm{sfc}} \\ge 0``, ``a \\ge 0``, ``b > 0``, and
``\\alpha_{\\mathrm{wet}} \\le \\alpha_{\\mathrm{dry}}``, the albedo equals
``\\alpha_{\\mathrm{wet}}`` when ``\\theta_{\\mathrm{sfc}} \\ge a / b`` and
exceeds ``\\alpha_{\\mathrm{wet}}`` by at most ``a``, capped at
``\\alpha_{\\mathrm{dry}}``.

# Arguments
- `θ_sfc`: Surface volumetric water content [m³/m³].
- `albedo_dry`: Dry-soil albedo for the band [-].
- `albedo_wet`: Wet-soil albedo for the band [-].
- `intercept`: Maximum increase above `albedo_wet` at
  ``\\theta_{\\mathrm{sfc}} = 0`` [-].
- `slope`: Albedo decrease per unit volumetric water content [-].

See also [`CLMTwoBandSoilAlbedo`](@ref) and [`update_albedo!`](@ref).
"""
@inline function albedo_from_moisture(
    θ_sfc,
    albedo_dry,
    albedo_wet,
    intercept,
    slope,
)
    Δalbedo = max(intercept - slope * θ_sfc, zero(θ_sfc))
    return min(albedo_wet + Δalbedo, albedo_dry)
end

"""
    update_albedo!(
        bc::AtmosDrivenFluxBC,
        albedo::CLMTwoBandSoilAlbedo,
        Y,
        p,
        soil_domain,
        model_parameters,
    )

Update `p.soil.PAR_albedo` and `p.soil.NIR_albedo` in place from the
near-surface liquid-water-equivalent water content; see
[`CLMTwoBandSoilAlbedo`](@ref).

Reads `Y.soil.θ_i`, `p.soil.θ_l`, `model_parameters.ν`,
`model_parameters.earth_param_set`, and `soil_domain.fields.{z, z_sfc, Δz_top}`.
Overwrites `p.soil.sfc_scratch` and `p.soil.sub_sfc_scratch`.

See also [`albedo_from_moisture`](@ref).
"""
function update_albedo!(
    bc::AtmosDrivenFluxBC,
    albedo::CLMTwoBandSoilAlbedo,
    Y,
    p,
    soil_domain,
    model_parameters,
)
    (;
        PAR_albedo_dry,
        NIR_albedo_dry,
        PAR_albedo_wet,
        NIR_albedo_wet,
        albedo_calc_top_thickness,
        moisture_intercept,
        moisture_slope,
    ) = albedo
    (; ν, earth_param_set) = model_parameters
    (; z, z_sfc, Δz_top) = soil_domain.fields
    FT = eltype(z)
    _ρ_l = FT(LP.ρ_cloud_liq(earth_param_set))
    _ρ_i = FT(LP.ρ_cloud_ice(earth_param_set))

    # Mask of layers centered within max(albedo_calc_top_thickness, Δz_top),
    # where Δz_top is the top-center depth. ClimaLand.heaviside(x, a) is 1 only
    # for x - a > eps(FT), so a sqrt(eps(FT)) margin (not eps(FT)) is needed to
    # include boundary-centered layers and prevent top_thickness == 0.
    in_top = @. lazy(
        ClimaLand.heaviside(
            max(albedo_calc_top_thickness, Δz_top) + sqrt(eps(FT)),
            z_sfc - z,
        ),
    )
    top_thickness = p.soil.sfc_scratch
    @. p.soil.sub_sfc_scratch = in_top
    ClimaCore.Operators.column_integral_definite!(
        top_thickness,
        p.soil.sub_sfc_scratch,
    )
    @. p.soil.sub_sfc_scratch =
        in_top * clamp(p.soil.θ_l + _ρ_i / _ρ_l * Y.soil.θ_i, zero(FT), ν) /
        top_thickness
    θ_sfc = p.soil.sfc_scratch
    ClimaCore.Operators.column_integral_definite!(θ_sfc, p.soil.sub_sfc_scratch)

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
end

# Without this method, an albedo type that lacks its own would fall through to
# the no-op below and leave the albedo unset.
update_albedo!(
    bc::AtmosDrivenFluxBC,
    albedo::AbstractSoilAlbedoParameterization,
    _...,
) = throw(
    ArgumentError(
        "No method `update_albedo!(bc, albedo, Y, p, soil_domain, " *
        "model_parameters)` for an albedo of type $(nameof(typeof(albedo)))",
    ),
)

"""
    update_albedo!(bc::AbstractEnergyHydrologyBC, _...)

Does nothing for boundary conditions where albedo is not used.
"""
function update_albedo!(bc::AbstractEnergyHydrologyBC, _...) end


"""
    ClimaLand.surface_albedo(
        model::EnergyHydrology{FT},
        Y,
        p,
    ) where {FT}

Returns the surface albedo field of the
`EnergyHydrology` soil model.
"""
function ClimaLand.surface_albedo(model::EnergyHydrology{FT}, Y, p) where {FT}
    return @. lazy((p.soil.PAR_albedo + p.soil.NIR_albedo) / 2)
end
