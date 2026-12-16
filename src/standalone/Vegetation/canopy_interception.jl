export AbstractCanopyInterceptionModel,
    NoCanopyInterception, CanopyInterceptionModel, CanopyInterceptionParameters

"""
    AbstractCanopyInterceptionModel{FT} <: AbstractCanopyComponent{FT}

An abstract type for the interception of rain by the canopy: water held on the
leaves and stems, which evaporates without passing through the stomata.
"""
abstract type AbstractCanopyInterceptionModel{FT} <: AbstractCanopyComponent{FT} end

ClimaLand.name(::AbstractCanopyInterceptionModel) = :interception

"""
    NoCanopyInterception{FT} <: AbstractCanopyInterceptionModel{FT}

No interception: all rain reaches the ground, and the canopy vapor flux is
transpiration only.
"""
struct NoCanopyInterception{FT} <: AbstractCanopyInterceptionModel{FT} end

"""
    CanopyInterceptionParameters{FT <: AbstractFloat}

The parameters of the [`CanopyInterceptionModel`](@ref).
$(DocStringExtensions.FIELDS)
"""
Base.@kwdef struct CanopyInterceptionParameters{FT <: AbstractFloat}
    "Water held by a saturated canopy per unit plant area index, LAI + SAI (m)"
    capacity_per_area_index::FT
    "Extinction coefficient of the fraction of rain caught by the canopy, 1 - exp(-k (LAI + SAI)) (unitless)"
    extinction_coefficient::FT
    "Maximum wet fraction of the plant surfaces (unitless)"
    maximum_wet_fraction::FT
end

Base.eltype(::CanopyInterceptionParameters{FT}) where {FT} = FT
Base.broadcastable(ps::CanopyInterceptionParameters) = tuple(ps)

"""
    CanopyInterceptionModel{FT, PS <: CanopyInterceptionParameters{FT}} <: AbstractCanopyInterceptionModel{FT}

A canopy water store `W` (m of liquid water per unit ground area) filled by
rain, following Rutter et al. (1971) with the wet fraction of Deardorff (1978):

- the canopy catches the fraction `1 - exp(-k (LAI + SAI))` of the rain;
- it holds at most `S = s (LAI + SAI)`; rain caught beyond that drips to the
  ground within the step;
- the wet fraction `f_wet = min(f_max, (W/S)^(2/3))` of the plant surfaces,
  with `W` the store after the step's rain and drip, evaporates through the
  leaf boundary layer conductance, without stomatal resistance, while the dry
  fraction transpires;
- `f_wet` is capped so that the wet surfaces evaporate at most `W` over the
  step ([`capped_wet_fraction`](@ref)): a trace of water does not wet the
  canopy for longer than it lasts, and the transpiration is the dry path's
  flux.

With interception, the temperature derivatives of the canopy fluxes in the
implicit step are finite differences
([`update_flux_temperature_derivatives!`](@ref)).

The ground receives the rain that is not caught and the drip. `Δt` is the
timestep (s), with which the drip and the evaporation of the store are limited
so that the store stays between zero and `S`.
$(DocStringExtensions.FIELDS)
"""
struct CanopyInterceptionModel{FT, PS <: CanopyInterceptionParameters{FT}} <:
       AbstractCanopyInterceptionModel{FT}
    "Parameters of the model"
    parameters::PS
    "Timestep (s)"
    Δt::FT
end

"""
    CanopyInterceptionModel{FT}(
        toml_dict::CP.ParamDict,
        Δt;
        capacity_per_area_index = toml_dict["canopy_interception_capacity_per_area_index"],
        extinction_coefficient = toml_dict["canopy_interception_extinction_coefficient"],
        maximum_wet_fraction = toml_dict["canopy_interception_maximum_wet_fraction"],
    ) where {FT <: AbstractFloat}

A [`CanopyInterceptionModel`](@ref) with the timestep `Δt` (s) of the
simulation and the parameters of `toml_dict`, which can be changed with the
keyword arguments.
"""
function CanopyInterceptionModel{FT}(
    toml_dict::CP.ParamDict,
    Δt;
    capacity_per_area_index = toml_dict["canopy_interception_capacity_per_area_index"],
    extinction_coefficient = toml_dict["canopy_interception_extinction_coefficient"],
    maximum_wet_fraction = toml_dict["canopy_interception_maximum_wet_fraction"],
) where {FT <: AbstractFloat}
    parameters = CanopyInterceptionParameters{FT}(;
        capacity_per_area_index = FT(capacity_per_area_index),
        extinction_coefficient = FT(extinction_coefficient),
        maximum_wet_fraction = FT(maximum_wet_fraction),
    )
    return CanopyInterceptionModel{FT, typeof(parameters)}(parameters, FT(Δt))
end

ClimaLand.prognostic_vars(::CanopyInterceptionModel) = (:W,)
ClimaLand.prognostic_types(::CanopyInterceptionModel{FT}) where {FT} = (FT,)
ClimaLand.prognostic_domain_names(::CanopyInterceptionModel) = (:surface,)
ClimaLand.auxiliary_vars(::CanopyInterceptionModel) = (
    :f_wet,
    :intercepted,
    :drip,
    :supply,
    :evaporation,
    :T_unperturbed,
    :perturbed_fluxes,
)
ClimaLand.auxiliary_types(::CanopyInterceptionModel{FT}) where {FT} =
    (FT, FT, FT, FT, FT, FT, NamedTuple{(:lhf, :shf), Tuple{FT, FT}})
ClimaLand.auxiliary_domain_names(::CanopyInterceptionModel) =
    (:surface, :surface, :surface, :surface, :surface, :surface, :surface)

"""
    interception_capacity(s, LAI, SAI)

The water held by a saturated canopy (m), `s (LAI + SAI)`.
"""
interception_capacity(s, LAI, SAI) = s * (LAI + SAI)

"""
    canopy_wet_fraction(W, S)

The fraction of the plant surfaces covered by water, `min(1, (W/S)^(2/3))`
(Deardorff 1978), for the stored water `W` and the capacity `S` (m); zero
without a canopy.
"""
canopy_wet_fraction(W, S) =
    ifelse(S > 0, min(one(W), max(W, zero(W)) / S)^(oftype(W, 2) / 3), zero(W))

"""
    intercepted_rain(P_liq, k, LAI, SAI)

The rain caught by the canopy (m/s, non-negative), the fraction
`1 - exp(-k (LAI + SAI))` of the liquid precipitation `P_liq` (negative
downward); zero where plants are absent (`plants_present`).
"""
intercepted_rain(P_liq, k, LAI, SAI) = ifelse(
    plants_present(LAI, SAI),
    -expm1(-k * (LAI + SAI)) * max(-P_liq, zero(P_liq)),
    zero(P_liq),
)

"""
    canopy_drip(W, intercepted, S, Δt)

The water that drips from the canopy (m/s, non-negative): what the store `W`
and the rain caught over the step, `intercepted Δt`, hold beyond the
capacity `S`.
"""
canopy_drip(W, intercepted, S, Δt) = max(W + intercepted * Δt - S, zero(W)) / Δt

"""
    capped_wet_fraction(f_wet, E_max, g_dry, g_wet, g_h, ρΔq)

The wet fraction `f_wet`, at most the fraction whose evaporation is `E_max`
(kg m-2 s-1), the water the store can give over the step. The wet surfaces
evaporate `ρΔq g_h f g_wet / ((1 - f) g_dry + f g_wet + g_h)`: the wet path,
`f g_wet`, is in parallel with the dry path, `(1 - f) g_dry` (stomata and leaf
boundary layer), and both in series with the aerodynamic conductance `g_h`
(m/s); `ρΔq` is the air density times the excess of the saturation specific
humidity of the plant surfaces over that of the air (kg m-3). The flux is
linear in `f` once multiplied out, so the cap is exact. There is no cap
without evaporation (`ρΔq ≤ 0`) or where the wet surfaces cannot evaporate
`E_max` even fully wet.
"""
function capped_wet_fraction(f_wet, E_max, g_dry, g_wet, g_h, ρΔq)
    denominator = g_wet * (ρΔq * g_h - E_max) + E_max * g_dry
    f_max = E_max * (g_dry + g_h) / denominator
    return ifelse((ρΔq > 0) & (denominator > 0), min(f_wet, f_max), f_wet)
end

"""
    update_interception!(p, Y, t, model::AbstractCanopyInterceptionModel, canopy)

Update the rain caught, the drip, the water the store can evaporate over the
step (`supply`, m/s), and the wet fraction of the store after the step's rain
and drip, from the state, the area indices, and the precipitation; they do not
depend on the fluxes, which use the wet fraction and the supply. Does nothing
without interception.
"""
update_interception!(p, Y, t, ::NoCanopyInterception, canopy) = nothing

function update_interception!(p, Y, t, model::CanopyInterceptionModel, canopy)
    (; capacity_per_area_index, extinction_coefficient, maximum_wet_fraction) =
        model.parameters
    LAI = p.canopy.biomass.area_index.leaf
    SAI = p.canopy.biomass.area_index.stem
    W = Y.canopy.interception.W
    S = @. lazy(interception_capacity(capacity_per_area_index, LAI, SAI))
    Δt = model.Δt
    (; intercepted, drip, supply) = p.canopy.interception
    @. intercepted =
        intercepted_rain(p.drivers.P_liq, extinction_coefficient, LAI, SAI)
    @. drip = canopy_drip(W, intercepted, S, Δt)
    @. supply = max(W / Δt + intercepted - drip, zero(W))
    @. p.canopy.interception.f_wet =
        min(maximum_wet_fraction, canopy_wet_fraction(supply * Δt, S))
    return nothing
end

"""
    wet_fraction(p, model::AbstractCanopyInterceptionModel)

The wet fraction of the plant surfaces, zero without interception.
"""
wet_fraction(p, ::NoCanopyInterception{FT}) where {FT} = FT(0)
wet_fraction(p, ::CanopyInterceptionModel) = p.canopy.interception.f_wet

"""
    wet_supply(p, model::AbstractCanopyInterceptionModel)

The water the canopy store can evaporate over the step (m/s), zero without
interception.
"""
wet_supply(p, ::NoCanopyInterception{FT}) where {FT} = FT(0)
wet_supply(p, ::CanopyInterceptionModel) = p.canopy.interception.supply

"""
    canopy_vapor_conductance(g_dry, g_wet, f_wet)

The conductance (m/s) between the plant surfaces and the canopy air for water
vapor: the dry fraction `1 - f_wet` through `g_dry`, the stomata and the leaf
boundary layer in series, and the wet fraction `f_wet` through the boundary
layer of all plant surfaces, `g_wet`.
"""
canopy_vapor_conductance(g_dry, g_wet, f_wet) =
    (1 - f_wet) * g_dry + f_wet * g_wet

"""
    wet_conductance_share(g_dry, g_wet, f_wet)

The share of the canopy vapor flux that evaporates from the wet plant surfaces:
the wet pathway's conductance over the total, the two pathways being in
parallel and in series with the aerodynamic conductance.
"""
function wet_conductance_share(g_dry, g_wet, f_wet)
    g_land = canopy_vapor_conductance(g_dry, g_wet, f_wet)
    return ifelse(iszero(g_land), zero(g_land), f_wet * g_wet / g_land)
end

"""
    update_interception_evaporation!(p, Y, model::AbstractCanopyInterceptionModel, canopy)

Update the evaporation of the stored water, `p.canopy.interception.evaporation`
(m/s), after the canopy turbulent fluxes: the wet plant surfaces' share of the
canopy vapor flux, at most the supply. Where the fluxes used a capped wet
fraction ([`capped_wet_fraction`](@ref)), the share of the uncapped one
exceeds the wet path's flux, which is then the supply. Called after both the
explicit and the implicit flux updates: the tendencies use the explicit one,
and the cache after a step holds the evaporation and transpiration of the
implicit fluxes. Does nothing without interception.
"""
update_interception_evaporation!(p, Y, ::NoCanopyInterception, canopy) = nothing

function update_interception_evaporation!(
    p,
    Y,
    model::CanopyInterceptionModel,
    canopy,
)
    leaf_Cd = canopy.boundary_conditions.turbulent_flux_parameterization.Cd
    LAI = p.canopy.biomass.area_index.leaf
    SAI = p.canopy.biomass.area_index.stem
    (; vapor_flux, ustar) = p.canopy.turbulent_fluxes
    (; f_wet, supply) = p.canopy.interception
    r_stomata_canopy = p.canopy.conductance.r_stomata_canopy
    @. p.canopy.interception.evaporation = clamp(
        vapor_flux * wet_conductance_share(
            series_conductance(
                max(1 / r_stomata_canopy, zero(r_stomata_canopy)),
                leaf_Cd * ustar * LAI,
            ),
            leaf_Cd * ustar * (LAI + SAI),
            f_wet,
        ),
        zero(vapor_flux),
        supply,
    )
    return nothing
end

"""
    update_flux_temperature_derivatives!(turbulent_fluxes, model::AbstractCanopyInterceptionModel, canopy, Y, p, t)

Replace the derivatives `∂lhf∂T` and `∂shf∂T` of the canopy `turbulent_fluxes`
with forward differences over 0.1 K of the canopy temperature, which include
the change of the aerodynamic conductance with the stability of the air. The
analytic derivatives hold that conductance fixed; for a wet canopy, whose vapor
conductance exceeds the aerodynamic one, they underestimate `∂lhf∂T`
severalfold near neutral stability, and the Newton iterations of the implicit
step cycle. Uses one more flux solve; does nothing without interception.
"""
update_flux_temperature_derivatives!(
    turbulent_fluxes,
    ::NoCanopyInterception,
    canopy,
    Y,
    p,
    t,
) = nothing

function update_flux_temperature_derivatives!(
    turbulent_fluxes,
    ::CanopyInterceptionModel{FT},
    canopy,
    Y,
    p,
    t,
) where {FT}
    δT = FT(0.1)
    (; T_unperturbed, perturbed_fluxes) = p.canopy.interception
    T = Y.canopy.energy.T
    # The flux solve reads the canopy temperature from Y, which is restored exactly
    T_unperturbed .= T
    @. T += δT
    ClimaLand.turbulent_fluxes!(
        perturbed_fluxes,
        canopy.boundary_conditions.atmos,
        canopy,
        Y,
        p,
        t,
    )
    T .= T_unperturbed
    @. turbulent_fluxes.∂lhf∂T =
        (perturbed_fluxes.lhf - turbulent_fluxes.lhf) / δT
    @. turbulent_fluxes.∂shf∂T =
        (perturbed_fluxes.shf - turbulent_fluxes.shf) / δT
    return nothing
end

"""
    canopy_transpiration(p, model::AbstractCanopyInterceptionModel)

The water drawn from the plants (m/s per unit ground area): the canopy vapor
flux less the evaporation of the stored water.
"""
canopy_transpiration(p, ::NoCanopyInterception) =
    p.canopy.turbulent_fluxes.vapor_flux
canopy_transpiration(p, ::CanopyInterceptionModel) = @. lazy(
    p.canopy.turbulent_fluxes.vapor_flux - p.canopy.interception.evaporation,
)

"""
    ground_liquid_precipitation(p, model::AbstractCanopyInterceptionModel)

The rain reaching the ground (m/s, negative downward): the liquid
precipitation, less the rain caught by the canopy, plus the drip.
"""
ground_liquid_precipitation(p, ::NoCanopyInterception) = p.drivers.P_liq
ground_liquid_precipitation(p, ::CanopyInterceptionModel) = @. lazy(
    p.drivers.P_liq + p.canopy.interception.intercepted -
    p.canopy.interception.drip,
)

"""
    interception_energy_flux(p, model::AbstractCanopyInterceptionModel, earth_param_set)

The energy (W m-2 per unit ground area, positive into the canopy) of the rain
the canopy keeps, at the air temperature, as for the water the roots bring
(`fa_energy_roots`); zero without interception.
"""
interception_energy_flux(
    p,
    ::NoCanopyInterception{FT},
    earth_param_set,
) where {FT} = FT(0)
interception_energy_flux(p, ::CanopyInterceptionModel, earth_param_set) =
    @. lazy(
        Soil.volumetric_internal_energy_liq(p.drivers.T, earth_param_set) *
        (p.canopy.interception.intercepted - p.canopy.interception.drip),
    )

function ClimaLand.make_compute_exp_tendency(
    model::CanopyInterceptionModel,
    canopy,
)
    function compute_exp_tendency!(dY, Y, p, t)
        @. dY.canopy.interception.W =
            p.canopy.interception.intercepted - p.canopy.interception.drip -
            p.canopy.interception.evaporation
    end
    return compute_exp_tendency!
end

"""
    total_liq_water_vol_per_area!(surface_field, model::AbstractCanopyInterceptionModel, Y)

Add the water stored on the canopy (m) to `surface_field`.
"""
total_liq_water_vol_per_area!(surface_field, ::NoCanopyInterception, Y) =
    nothing
function total_liq_water_vol_per_area!(
    surface_field,
    ::CanopyInterceptionModel,
    Y,
)
    @. surface_field += Y.canopy.interception.W
    return nothing
end
