using SurfaceFluxes
using Thermodynamics
using StaticArrays
import SurfaceFluxes.Parameters as SFP

import ClimaLand: turbulent_fluxes!, AbstractBC, get_earth_param_set

function get_earth_param_set(model::CanopyModel)
    return model.earth_param_set
end

"""
    AbstractCanopyBC <: ClimaLand.AbstractBC

An abstract type for boundary conditions for the canopy model.
"""
abstract type AbstractCanopyBC <: ClimaLand.AbstractBC end
"""
    AtmosDrivenCanopyBC{
        A <: AbstractAtmosphericDrivers,
        B <: AbstractRadiativeDrivers,
        G <: AbstractGroundConditions,
        R <: AbstractCanopyFluxParameterization,
        C::Tuple
    } <: AbstractCanopyBC

A struct used to specify the canopy fluxes, referred
to as "boundary conditions", at the surface and
bottom of the canopy, for water and energy.

These fluxes include turbulent surface fluxes
computed with Monin-Obukhov theory, radiative fluxes,
and root extraction.
$(DocStringExtensions.FIELDS)
"""
struct AtmosDrivenCanopyBC{
    A <: AbstractAtmosphericDrivers,
    B <: AbstractRadiativeDrivers,
    G <: AbstractGroundConditions,
    R <: AbstractCanopyFluxParameterization,
    C <: Tuple,
} <: AbstractCanopyBC
    "The atmospheric conditions driving the model"
    atmos::A
    "The radiative fluxes driving the model"
    radiation::B
    "Ground conditions"
    ground::G
    "Turbulent flux (latent, sensible, vapor, and momentum) parameterization"
    turbulent_flux_parameterization::R
    "Prognostic land components present"
    prognostic_land_components::C
end

"""
    AtmosDrivenCanopyBC(
        atmos,
        radiation,
        ground,
        turbulent_flux_parameterization;
        prognostic_land_components = (:canopy,),
    )

An outer constructor for `AtmosDrivenCanopyBC` which is
intended for use as a default when running canopy
models.

This is also checks the logic that:
- If the `ground` field is Prescribed, :soil should not be a prognostic_land_component
- If the `ground` field is not Prescribed, :soil should be modeled prognostically.
"""
function AtmosDrivenCanopyBC(
    atmos,
    radiation,
    ground,
    turbulent_flux_parameterization;
    prognostic_land_components = (:canopy,),
)
    if typeof(ground) <: PrescribedGroundConditions
        @assert !(:soil ∈ prognostic_land_components)
    else
        @assert :soil ∈ prognostic_land_components
    end
    if atmos isa PrescribedAtmosphere &&
       turbulent_flux_parameterization isa MoninObukhovCanopyFluxes
        (; displ, z_0m, z_0b) = turbulent_flux_parameterization
        if atmos.reference isa SurfaceFluxes.ReferenceAboveSurface
            clearance = minimum(@. atmos.h - displ - max(z_0m, z_0b))
            clearance > 0 || throw(
                ArgumentError(
                    "The atmospheric height `atmos.h` relative to the surface must exceed the canopy displacement height plus the larger of the roughness lengths for momentum and heat everywhere; the minimum clearance is $clearance m.",
                ),
            )
        end
    end

    args = (
        atmos,
        radiation,
        ground,
        turbulent_flux_parameterization,
        prognostic_land_components,
    )
    return AtmosDrivenCanopyBC(args...)
end

function ClimaLand.get_drivers(bc::AtmosDrivenCanopyBC)
    if typeof(bc.ground) <: PrescribedGroundConditions
        return (bc.atmos, bc.radiation, bc.ground)
    else
        return (bc.atmos, bc.radiation)
    end
end


function make_update_boundary_fluxes(canopy::CanopyModel)
    function update_boundary_fluxes!(p, Y, t)
        canopy_boundary_fluxes!(p, canopy, Y, t)
    end
    return update_boundary_fluxes!
end

"""
    canopy_boundary_fluxes!(p::NamedTuple,
                            canopy::CanopyModel,
                            Y::ClimaCore.Fields.FieldVector,
                            t,
                            )

Computes the boundary fluxes for the canopy prognostic
equations; updates the specific fields in the auxiliary
state `p` which hold these variables. This function is called
within the explicit tendency of the canopy model.

- `p.canopy.turbulent_fluxes`: Canopy SHF, LHF, transpiration, their
  derivatives with respect to T, the canopy temperature and effective surface
  humidity of the flux solve, and its similarity scales
- `p.canopy.hydraulics.fa[end]`: Transpiration
- `p.canopy.hydraulics.fa_roots`: Root water flux
- `p.canopy.radiative_transfer.LW_n`: net long wave radiation
- `p.canopy.radiative_transfer.SW_n`: net short wave radiation
"""
NVTX.@annotate function canopy_boundary_fluxes!(
    p::NamedTuple,
    canopy::CanopyModel,
    Y::ClimaCore.Fields.FieldVector,
    t,
)
    # Note that in three functions below,
    # we dispatch off of the ground conditions `bc.ground`
    # to handle standalone canopy simulations vs integrated ones

    bc = canopy.boundary_conditions

    # Update the canopy radiation
    canopy_radiant_energy_fluxes!(
        p,
        bc.ground,
        canopy,
        bc.radiation,
        canopy.earth_param_set,
        Y,
        t,
    )
    canopy_turbulent_fluxes!(p, canopy, Y, t)
    canopy_root_fluxes!(p, canopy, Y, t) # for the steady state option, this requires transpiration, computed above
end

"""
    canopy_turbulent_fluxes!(p, canopy::CanopyModel, Y, t)

Compute the canopy turbulent fluxes `p.canopy.turbulent_fluxes` (sensible and
latent heat, vapor flux, their temperature derivatives, and the canopy-air
state and similarity scales of the solve) with `ClimaLand.turbulent_fluxes!`,
zero them where plants are absent
([`zero_canopy_fluxes_without_plants!`](@ref)), and split off the evaporation
of the water stored on the canopy ([`update_interception_evaporation!`](@ref));
return `nothing`.

Called from [`canopy_boundary_fluxes!`](@ref) and, before the ground skin
solves that read the canopy-air state, from the integrated models.
"""
function canopy_turbulent_fluxes!(p, canopy::CanopyModel, Y, t)
    bc = canopy.boundary_conditions
    ClimaLand.turbulent_fluxes!(
        p.canopy.turbulent_fluxes,
        bc.atmos,
        canopy,
        Y,
        p,
        t,
    )
    zero_canopy_fluxes_without_plants!(p.canopy.turbulent_fluxes, p)
    update_interception_evaporation!(p, Y, canopy.interception, canopy)
    return nothing
end

"""
    canopy_root_fluxes!(p, canopy::CanopyModel, Y, t)

Update the root fluxes of water `p.canopy.hydraulics.fa_roots` and of energy
`p.canopy.energy.fa_energy_roots` per unit ground area in place; return
`nothing`. Called from [`canopy_boundary_fluxes!`](@ref) and from the
integrated models.
"""
function canopy_root_fluxes!(p, canopy::CanopyModel, Y, t)
    bc = canopy.boundary_conditions
    root_water_flux_per_ground_area!(
        p.canopy.hydraulics.fa_roots,
        bc.ground,
        canopy.hydraulics,
        canopy,
        Y,
        p,
        t,
    )
    # Update the root flux of energy per unit ground area in place
    root_energy_flux_per_ground_area!(
        p.canopy.energy.fa_energy_roots,
        bc.ground,
        canopy.energy,
        canopy,
        Y,
        p,
        t,
    )
    return nothing
end

# Area index below which a canopy is treated as absent; below it, the
# Monin-Obukhov solve exchanges heat with a canopy of negligible conductance
const MIN_CANOPY_AREA_INDEX = 0.05

"""
    plants_present(LAI, SAI)

Whether the plant area index `LAI + SAI` reaches the threshold
`MIN_CANOPY_AREA_INDEX` (0.05) below which the canopy exchanges no heat with
the air and the ground below it is forced as a standalone surface. Called from
[`zero_canopy_fluxes_without_plants!`](@ref), [`subcanopy_forcing`](@ref), and
the screen-level diagnostics.
"""
plants_present(LAI, SAI) = LAI + SAI >= MIN_CANOPY_AREA_INDEX

"""
    leaves_present(LAI)

Whether the leaf area index `LAI` reaches the threshold `MIN_CANOPY_AREA_INDEX`
(0.05) below which the canopy transpires no water. Stems exchange heat but do
not transpire, so this test uses the leaf area index alone. Called from
[`zero_canopy_fluxes_without_plants!`](@ref).
"""
leaves_present(LAI) = LAI >= MIN_CANOPY_AREA_INDEX

"""
    zero_canopy_fluxes_without_plants(tf::NamedTuple, lai, sai)

Return the canopy turbulent fluxes `tf` at a point with the fluxes of absent
plants and leaves set to zero, as in
[`zero_canopy_fluxes_without_plants!`](@ref), at leaf and stem area indices
`lai` and `sai`.
"""
function zero_canopy_fluxes_without_plants(tf::NamedTuple, lai, sai)
    has_plants = plants_present(lai, sai)
    # A NaN flux is kept, so that the NaN check reports it
    has_transpiration = leaves_present(lai) && !(tf.vapor_flux <= 0)
    zero_plant(x) = ifelse(has_plants, x, zero(x))
    zero_leaf(x) = ifelse(has_transpiration, x, zero(x))
    base = (;
        lhf = zero_leaf(tf.lhf),
        shf = zero_plant(tf.shf),
        vapor_flux = zero_leaf(tf.vapor_flux),
        ∂lhf∂T = zero_leaf(tf.∂lhf∂T),
        ∂shf∂T = zero_plant(tf.∂shf∂T),
    )
    extra =
        hasproperty(tf, :ρτxz) ?
        (;
            ρτxz = zero_plant(tf.ρτxz),
            ρτyz = zero_plant(tf.ρτyz),
            buoyancy_flux = zero_plant(tf.buoyancy_flux),
        ) : (;)
    return merge(tf, base, extra)
end

"""
    zero_canopy_fluxes_without_plants!(turbulent_fluxes, p)

Set the canopy sensible heat flux and its temperature derivative, momentum
fluxes, and buoyancy flux to zero where plants are absent
([`plants_present`](@ref)), and the latent heat flux, transpiration, and the
latent heat flux derivative to zero where leaves are absent
([`leaves_present`](@ref)) or the transpiration is not positive (the canopy
does not condense water); modify `turbulent_fluxes` in place and return
`nothing`. The area indices are read from `p.canopy.biomass.area_index`.

Below these area indices the Monin-Obukhov solve exchanges heat with a
canopy of negligible conductance, and the fluxes it returns are roundoff.

Called from `canopy_boundary_fluxes!` and from the implicit boundary flux
update of the canopy energy model, so that the explicit and implicit
fluxes agree.
"""
function zero_canopy_fluxes_without_plants!(turbulent_fluxes, p)
    area_index = p.canopy.biomass.area_index
    @. turbulent_fluxes = zero_canopy_fluxes_without_plants(
        turbulent_fluxes,
        area_index.leaf,
        area_index.stem,
    )
    return nothing
end

"""
    ClimaLand.component_temperature(model::CanopyModel, Y, p)

a helper function which returns the component temperature for the canopy
model, which is stored in the aux state.
"""
function ClimaLand.component_temperature(model::CanopyModel, Y, p)
    return canopy_temperature(model.energy, model, Y, p)
end

"""
    ClimaLand.component_specific_humidity(model::CanopyModel, Y, p)

a helper function which returns the surface specific humidity for the canopy
model.
"""
function ClimaLand.component_specific_humidity(model::CanopyModel, Y, p)
    earth_param_set = get_earth_param_set(model)
    thermo_params = LP.thermodynamic_parameters(earth_param_set)
    T_sfc = component_temperature(model, Y, p)
    T_air = p.drivers.T
    P_air = p.drivers.P
    q_air = p.drivers.q
    # Below we approximate the surface air density with the
    # atmospheric density to make it independent of T
    # This makes our estimate of the derivatives more exact later on
    q_sfc = @. lazy(
        Thermodynamics.q_vap_saturation(
            thermo_params,
            T_sfc,
            Thermodynamics.air_density(thermo_params, T_air, P_air, q_air),
            Thermodynamics.Liquid(),
        ),
    )
    return q_sfc
end

"""
    ClimaLand.surface_displacement_height(model::CanopyModel, Y, p)

a helper function which returns the displacement height for the canopy
model.
"""
function ClimaLand.surface_displacement_height(model::CanopyModel, Y, p)
    sfp = model.boundary_conditions.turbulent_flux_parameterization
    return sfp.displ
end

"""
    ClimaLand.surface_roughness_model(model::CanopyModel, Y, p)

a helper function which returns the surface roughness model for the canopy
model.
"""
function ClimaLand.surface_roughness_model(
    model::CanopyModel{FT},
    Y,
    p,
) where {FT}
    sfp = model.boundary_conditions.turbulent_flux_parameterization
    return @. lazy(
        SurfaceFluxes.ConstantRoughnessParams{FT}(sfp.z_0m, sfp.z_0b),
    )
end

"""
    series_conductance(g_1, g_2)

Return the conductance `g_1 g_2 / (g_1 + g_2)` of the non-negative
conductances `g_1` and `g_2` in series, and zero where both vanish, as for the
stomatal and leaf boundary layer conductances of a leafless canopy at night.
"""
series_conductance(g_1, g_2) =
    ifelse(iszero(g_1 + g_2), zero(g_1 + g_2), g_1 * g_2 / (g_1 + g_2))

"""
    capped_canopy_vapor_conductance(g_stomata, Cd_ustar, area_index, f_wet, E_max, g_h, ρΔq)

The canopy vapor conductance (m/s) of [`canopy_vapor_conductance`](@ref), with
the dry path through the stomata, `g_stomata`, and the boundary layer of the
leaves, `Cd_ustar LAI`, and the wet path through the boundary layer of the
leaves and stems, `Cd_ustar (LAI + SAI)`, wet over the fraction `f_wet` capped
by the water the store can evaporate, `E_max` (kg m-2 s-1), with
[`capped_wet_fraction`](@ref).
"""
function capped_canopy_vapor_conductance(
    g_stomata,
    Cd_ustar,
    area_index,
    f_wet,
    E_max,
    g_h,
    ρΔq,
)
    g_dry = series_conductance(g_stomata, Cd_ustar * area_index.leaf)
    g_wet = Cd_ustar * (area_index.leaf + area_index.stem)
    f = capped_wet_fraction(f_wet, E_max, g_dry, g_wet, g_h, ρΔq)
    return canopy_vapor_conductance(g_dry, g_wet, f)
end

"""
    air_density_of_drivers(model::CanopyModel, p)

The density of the air at the height of the atmospheric drivers (kg m-3), as
a lazy field.
"""
function air_density_of_drivers(model::CanopyModel, p)
    thermo_params = LP.thermodynamic_parameters(get_earth_param_set(model))
    return @. lazy(
        Thermodynamics.air_density(
            thermo_params,
            p.drivers.T,
            p.drivers.P,
            p.drivers.q,
        ),
    )
end

"""
    ClimaLand.get_update_surface_humidity_function(model::CanopyModel, Y, p)

a helper function which computes and returns the function which updates the guess 
for surface specific humidity to the actual value, for the canopy model.
"""
function ClimaLand.get_update_surface_humidity_function(
    model::CanopyModel,
    Y,
    p,
)
    sfp = model.boundary_conditions.turbulent_flux_parameterization
    Cd = sfp.Cd
    area_index = p.canopy.biomass.area_index
    r_stomata_canopy = p.canopy.conductance.r_stomata_canopy
    q_canopy = component_specific_humidity(model, Y, p)
    f_wet = wet_fraction(p, model.interception)
    supply = wet_supply(p, model.interception)
    ρ_air = air_density_of_drivers(model, p)
    ρ_liq = LP.ρ_cloud_liq(get_earth_param_set(model))
    function update_q_vap_sfc_at_a_point(
        ζ,
        param_set,
        thermo_params,
        inputs,
        scheme,
        T_sfc,
        u_star,
        z_0m,
        z_0b,
        leaf_Cd,
        area_index_pt,
        r_stomata_canopy,
        q_canopy,
        f_wet,
        supply,
        ρ_air,
        ρ_liq,
    )
        g_h = SurfaceFluxes.heat_conductance(
            param_set,
            ζ,
            u_star,
            inputs,
            z_0m,
            z_0b,
            scheme,
        )
        q_vap_int = SurfaceFluxes.interior_vapor_specific_humidity(inputs)
        g_land = capped_canopy_vapor_conductance(
            max(1 / r_stomata_canopy, zero(r_stomata_canopy)),
            leaf_Cd * u_star,
            area_index_pt,
            f_wet,
            ρ_liq * supply,
            g_h,
            ρ_air * (q_canopy - q_vap_int),
        )

        # Solve for q_sfc analytically to satisfy balance of fluxes:
        # Flux_aero = ρ * g_h * (q_sfc - q_atm)
        # Flux_stom = ρ * (q_canopy - q_sfc) / r_land
        # Equating fluxes: g_h * (q_sfc - q_atm) = (q_canopy - q_sfc) / r_land
        # q_sfc * (g_h + 1/r_land) = q_canopy/r_land + g_h * q_atm
        # q_sfc = (q_canopy + g_h * r_land * q_atm) / (1 + g_h * r_land)

        q_new = (g_land / g_h * q_canopy + q_vap_int) / (1 + g_land / g_h)
        # Condensation is not modelled, so the surface is at least as moist
        # as the air; the conductance-weighted mean stays below q_canopy
        return clamp(q_new, q_vap_int, max(q_canopy, q_vap_int))
    end
    # Closure
    update_q_vap_sfc_field(Cd, AI, r, qc, fw, sup, ρa, ρl) =
        (args...) ->
            update_q_vap_sfc_at_a_point(args..., Cd, AI, r, qc, fw, sup, ρa, ρl)
    return @. lazy(
        update_q_vap_sfc_field(
            Cd,
            area_index,
            r_stomata_canopy,
            q_canopy,
            f_wet,
            supply,
            ρ_air,
            ρ_liq,
        ),
    )
end

"""
    ClimaLand.get_update_surface_temperature_function(model::CanopyModel, Y, p)

a helper function which computes and returns the function which updates the guess 
for surface temperature to the actual value, for the canopy model.
"""
function ClimaLand.get_update_surface_temperature_function(
    model::CanopyModel,
    Y,
    p,
)
    sfp = model.boundary_conditions.turbulent_flux_parameterization
    Cd = sfp.Cd
    # Sensible heat is exchanged by all plant surfaces, leaves and stems
    # (plant area index); transpiration (humidity callback) passes through
    # stomata and uses the leaf area only.
    area_index = p.canopy.biomass.area_index
    T_canopy = canopy_temperature(model.energy, model, Y, p)
    function update_T_sfc_at_a_point(
        ζ,
        param_set,
        thermo_params,
        inputs,
        scheme,
        u_star,
        z_0m,
        z_0b,
        leaf_Cd,
        area_index_pt,
        T_canopy,
    )
        Φ_sfc = SurfaceFluxes.surface_geopotential(param_set, inputs)
        Φ_int = SurfaceFluxes.interior_geopotential(param_set, inputs)
        T_int = inputs.T_int
        g_h = SurfaceFluxes.heat_conductance(
            param_set,
            ζ,
            u_star,
            inputs,
            z_0m,
            z_0b,
            scheme,
        )
        AI = area_index_pt.leaf + area_index_pt.stem
        g_land = leaf_Cd * u_star * AI

        ΔΦ = Φ_int - Φ_sfc
        cp_d = Thermodynamics.Parameters.cp_d(thermo_params)
        T_sfc =
            (T_int + T_canopy * g_land / g_h + ΔΦ / cp_d) / (1 + g_land / g_h)
        return T_sfc
    end
    # Closure
    update_T_sfc_field(Cd, AI, T_c) =
        (args...) -> update_T_sfc_at_a_point(args..., Cd, AI, T_c)
    return @. lazy(update_T_sfc_field(Cd, area_index, T_canopy))
end


"""
    ClimaLand.get_∂q_sfc∂T_function(model::CanopyModel, Y, p)

a helper function which creates and returns the function which computes
the partial derivative of the surface specific humididity with respect to
the canopy temperature.

The derivative is zero where the surface humidity is held at the
atmospheric value by `get_update_surface_humidity_function`, i.e. where
the saturation specific humidity of the canopy `q_sat` does not exceed
the atmospheric specific humidity.
"""
function ClimaLand.get_∂q_sfc∂T_function(model::CanopyModel, Y, p)
    sfp = model.boundary_conditions.turbulent_flux_parameterization
    Cd = sfp.Cd
    area_index = p.canopy.biomass.area_index
    r_stomata_canopy = p.canopy.conductance.r_stomata_canopy
    q_air = p.drivers.q
    f_wet = wet_fraction(p, model.interception)
    supply = wet_supply(p, model.interception)
    ρ_air = air_density_of_drivers(model, p)
    ρ_liq = LP.ρ_cloud_liq(get_earth_param_set(model))
    function update_∂q_sfc∂T_at_a_point(
        u_star,
        g_h,
        q_sat,
        T_sfc,
        earth_param_set,
        leaf_Cd,
        area_index_pt,
        r_stomata_canopy,
        q_air,
        f_wet,
        supply,
        ρ_air,
        ρ_liq,
    )
        g_land = capped_canopy_vapor_conductance(
            max(1 / r_stomata_canopy, zero(r_stomata_canopy)),
            leaf_Cd * u_star,
            area_index_pt,
            f_wet,
            ρ_liq * supply,
            g_h,
            ρ_air * (q_sat - q_air),
        )
        ∂q_sfc∂q = (g_land / g_h) / (1 + g_land / g_h)
        ∂q_sfc∂T =
            ∂q_sfc∂q * ClimaLand.partial_q_sat_partial_T(
                q_sat,
                T_sfc,
                Thermodynamics.Liquid(),
                earth_param_set,
            )
        return ifelse(q_sat > q_air, ∂q_sfc∂T, zero(∂q_sfc∂T))
    end
    # Closure
    update_∂q_sfc∂T_field(AI_val, r_val, leaf_Cd, q_air_val, fw, sup, ρa, ρl) =
        (args...) -> update_∂q_sfc∂T_at_a_point(
            args...,
            leaf_Cd,
            AI_val,
            r_val,
            q_air_val,
            fw,
            sup,
            ρa,
            ρl,
        )
    return @. lazy(
        update_∂q_sfc∂T_field(
            area_index,
            r_stomata_canopy,
            Cd,
            q_air,
            f_wet,
            supply,
            ρ_air,
            ρ_liq,
        ),
    )
end

"""
    ClimaLand.get_∂T_sfc∂T_function(model::CanopyModel, Y, p)

a helper function which creates and returns the function which computes
the partial derivative of the surface temperature with respect to
the canopy temperature.
"""
function ClimaLand.get_∂T_sfc∂T_function(model::CanopyModel, Y, p)
    sfp = model.boundary_conditions.turbulent_flux_parameterization
    Cd = sfp.Cd
    area_index = p.canopy.biomass.area_index
    function update_∂T_sfc∂T_at_a_point(
        u_star,
        g_h,
        earth_param_set,
        leaf_Cd,
        area_index_pt,
    )
        AI = area_index_pt.leaf + area_index_pt.stem
        g_land = leaf_Cd * u_star * AI
        ∂T_sfc∂T = (g_land / g_h) / (1 + g_land / g_h)
        return ∂T_sfc∂T
    end
    # Closure
    update_∂T_sfc∂T_field(AI_val, leaf_Cd) =
        (args...) -> update_∂T_sfc∂T_at_a_point(args..., leaf_Cd, AI_val)
    return @. lazy(update_∂T_sfc∂T_field(area_index, Cd))
end

"""
    canopy_flux_names(return_extra_fluxes::Val)

Return, as a `Val`, the names of the quantities of
`ClimaLand.turbulent_fluxes_at_a_point` stored in `p.canopy.turbulent_fluxes`:
the energy and vapor fluxes and their temperature derivatives, the momentum
and buoyancy fluxes if `return_extra_fluxes` is `Val(true)` (coupled runs),
the canopy-air temperature `T_sfc` and specific humidity `q_sfc`, and the
similarity scales `ustar`, `ζ`, `Δz_eff` of the solve.
"""
canopy_flux_names(::Val{false}) = Val((
    :lhf,
    :shf,
    :vapor_flux,
    :∂lhf∂T,
    :∂shf∂T,
    :T_sfc,
    :q_sfc,
    :ustar,
    :ζ,
    :Δz_eff,
))
canopy_flux_names(::Val{true}) = Val((
    :lhf,
    :shf,
    :vapor_flux,
    :∂lhf∂T,
    :∂shf∂T,
    :ρτxz,
    :ρτyz,
    :buoyancy_flux,
    :T_sfc,
    :q_sfc,
    :ustar,
    :ζ,
    :Δz_eff,
))

"""
    boundary_vars(bc, ::ClimaLand.TopBoundary)
    boundary_var_domain_names(bc, ::ClimaLand.TopBoundary)
    boundary_var_types(::CanopyModel, bc, ::ClimaLand.TopBoundary)

Fallbacks for the boundary conditions methods which add the turbulent
fluxes to the auxiliary variables.
"""
boundary_vars(bc, ::ClimaLand.TopBoundary) = (:turbulent_fluxes,)
boundary_var_domain_names(bc, ::ClimaLand.TopBoundary) = (:surface,)
boundary_var_types(::CanopyModel{FT}, bc, ::ClimaLand.TopBoundary) where {FT} =
    (ClimaLand.flux_tuple_type(canopy_flux_names(Val(false)), FT),)

"""
    boundary_var_types(
        ::CanopyModel{FT},
        ::AtmosDrivenCanopyBC{<:CoupledAtmosphere, <:CoupledRadiativeFluxes},
        ::ClimaLand.TopBoundary,
    ) where {FT}

An extension of the `boundary_var_types` method for AtmosDrivenCanopyBC. This
specifies the type of the additional variables.

This method includes additional flux-related properties needed by the atmosphere:
momentum fluxes (`ρτxz`, `ρτyz`) and the buoyancy flux (`buoy_flux`).
These are updated in place when the coupler computes turbulent fluxes,
rather than in `canopy_boundary_fluxes!`.

Note that we currently store these in the land model because the coupler
computes turbulent land/atmosphere fluxes using ClimaLand functions, and
the land model needs to be able to store the fluxes as an intermediary.
Once we compute fluxes entirely within the coupler, we can remove this.
"""
boundary_var_types(
    ::CanopyModel{FT},
    ::AtmosDrivenCanopyBC{<:CoupledAtmosphere, <:CoupledRadiativeFluxes},
    ::ClimaLand.TopBoundary,
) where {FT} = (ClimaLand.flux_tuple_type(canopy_flux_names(Val(true)), FT),)
"""
    atmos_elevation_rel_ground(h_forcing, displ, z_0m, reference)

Return the height [m] of the forcing above the ground: `h_forcing` under
`SurfaceFluxes.ReferenceAboveSurface`, and `h_forcing + displ + z_0m` under
`SurfaceFluxes.ReferenceAboveApparentSink`, with the displacement height
`displ` and momentum roughness length `z_0m` of the canopy.
"""
atmos_elevation_rel_ground(
    h_forcing,
    displ,
    z_0m,
    reference::SurfaceFluxes.ReferenceAboveSurface,
) = h_forcing
atmos_elevation_rel_ground(
    h_forcing,
    displ,
    z_0m,
    reference::SurfaceFluxes.ReferenceAboveApparentSink,
) = h_forcing + displ + z_0m

"""
    subcanopy_forcing(canopy::CanopyModel, p, Y)

Return the NamedTuple `(; h_atmos, u_atmos, T_atmos, q_atmos, gustiness, reference)`
of lazy broadcasts of the reference height above the ground [m], the wind
[m/s], the air temperature [K], the specific humidity [kg/kg], and the
gustiness model for the turbulent fluxes of a ground surface (soil or snow)
below the canopy, from the atmospheric forcing in `p.drivers`,
the canopy height and plant area index in `canopy.biomass` and
`p.canopy.biomass.area_index`, the canopy-air state in
`p.canopy.turbulent_fluxes`, and the canopy turbulent flux parameterization;
see [`subcanopy_reference_height`](@ref), [`subcanopy_wind`](@ref), and
[`ground_gustiness`](@ref). Since `h_atmos` is a height above the ground,
`reference` is always `SurfaceFluxes.ReferenceAboveSurface()`, whatever the
reference of the forcing; callers must pass it on to the ground flux solves.

Where plants are present ([`plants_present`](@ref)), the reference height is
the sub-canopy height, the wind the attenuated wind there, and the gustiness the
model of the forcing without its floor, which is folded into that wind;
`T_atmos` and `q_atmos` are the canopy-air temperature
`p.canopy.turbulent_fluxes.T_sfc` and specific humidity
`p.canopy.turbulent_fluxes.q_sfc` at the scalar roughness height `d + z_0b`
from the canopy Monin-Obukhov solve, which the integrated models run first,
so that the ground exchanges heat and water vapor with the canopy air space
rather than directly with the atmosphere above the canopy (Shuttleworth and
Wallace, 1985). Where plants are absent, the ground is forced by the
atmosphere directly: the wind, temperature, humidity, and gustiness model of
`p.drivers` and the atmospheric driver, at the height of the forcing above the
ground (`atmos_elevation_rel_ground`).

The coupling is one-way: the canopy solve that sets the canopy-air state
includes the exchange of the canopy itself only, and the ground fluxes pass to
the atmosphere without a budget of the canopy air space. The air pressure of
the forcing, `p.drivers.P`, serves at the sub-canopy height too; the
hydrostatic difference across a canopy is below 0.1 %.
"""
function subcanopy_forcing(canopy::CanopyModel, p, Y)
    atmos = canopy.boundary_conditions.atmos
    sfp = canopy.boundary_conditions.turbulent_flux_parameterization
    (; displ, z_0m, subcanopy_min_reference_height, subcanopy_wind_extinction) =
        sfp
    h_forcing = atmos.h # measured according to atmos.reference
    atmos_gustiness = ClimaLand.gustiness_spec(atmos)
    surface_flux_params =
        LP.surface_fluxes_parameters(ClimaLand.get_earth_param_set(canopy))
    floor =
        SurfaceFluxes.minimum_wind_speed(atmos_gustiness, surface_flux_params)
    h_canopy = canopy.biomass.height
    area_index = p.canopy.biomass.area_index
    u = p.drivers.u
    plants = @. lazy(plants_present(area_index.leaf, area_index.stem))
    z_subcanopy = @. lazy(
        subcanopy_reference_height(
            displ,
            z_0m,
            subcanopy_min_reference_height,
            h_forcing,
            atmos.reference,
        ),
    ) # Relative to the ground
    z_atmos = @. lazy(
        atmos_elevation_rel_ground(h_forcing, displ, z_0m, atmos.reference),
    )
    u_atmos = @. lazy(
        ifelse(
            plants,
            subcanopy_wind(
                u,
                floor,
                z_atmos, # relative to ground
                z_subcanopy,
                h_canopy, # elevation of canopy top relative to ground
                displ,
                z_0m,
                area_index.leaf + area_index.stem,
                subcanopy_wind_extinction,
            ),
            u,
        ),
    )
    T_ca = p.canopy.turbulent_fluxes.T_sfc
    q_ca = p.canopy.turbulent_fluxes.q_sfc
    T_atmos = @. lazy(ifelse(plants, T_ca, p.drivers.T))
    q_atmos = @. lazy(ifelse(plants, q_ca, p.drivers.q))
    h_atmos = @. lazy(ifelse(plants, z_subcanopy, z_atmos))
    gustiness = ground_gustiness(atmos_gustiness, plants)
    return (;
        h_atmos,
        u_atmos,
        T_atmos,
        q_atmos,
        gustiness,
        reference = SurfaceFluxes.ReferenceAboveSurface(),
    )
end
