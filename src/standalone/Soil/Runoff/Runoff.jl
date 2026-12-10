module Runoff
using DocStringExtensions
using LazyBroadcast: lazy
using ClimaCore
using ClimaCore.Operators: column_integral_definite!, column_reduce!
using ClimaLand
import ClimaLand: source!
using ..ClimaLand.Soil:
    AbstractSoilSource,
    AbstractSoilModel,
    RichardsModel,
    EnergyHydrology,
    volumetric_internal_energy_liq
import ClimaLand.Parameters as LP
import ClimaParams as CP
export TOPMODELRunoff,
    NoRunoff,
    SurfaceRunoff,
    AbstractRunoffModel,
    TOPMODELSubsurfaceRunoff,
    subsurface_runoff_source,
    update_infiltration_water_flux!

"""
    AbstractRunoffModel

The soil runoff models are only to be used with
the following boundary condition types:
- `ClimaLand.Soil.AtmosDrivenFluxBC`
- `ClimaLand.Soil.RichardsAtmosDrivenFluxBC`.
It must have methods for
- `subsurface_runoff_source` (defined in this module)
- `update_infiltration_water_flux!` (defined in this module)
- `ClimaLand.source!`.
Please see the documentation for these for more details.

Your runoff model must specify the subsurface runoff sink term as well
as the surface runoff implementation.
"""
abstract type AbstractRunoffModel end

"""
    subsurface_runoff_source(runoff::AbstractRunoffModel)

A helper function which returns the subsurface source of the runoff
model `runoff`.
"""
subsurface_runoff_source(runoff::AbstractRunoffModel) = runoff.subsurface_source

"""
    NoRunoff <: AbstractRunoffModel
A concrete type of soil runoff model; the
default choice, which does not include any
runoff.
"""
struct NoRunoff <: AbstractRunoffModel
    subsurface_source::Nothing
    function NoRunoff()
        return new(nothing)
    end
end

"""
    update_infiltration_water_flux!(p, runoff::NoRunoff, input, _...)

Updates the runoff variables in the cache `p.soil` in place
in the case of NoRunoff: sets infiltration = precipitation.
"""
function update_infiltration_water_flux!(p, runoff::NoRunoff, input, _...)
    p.soil.infiltration .= input
end

runoff_vars(::NoRunoff) = (:infiltration,)
runoff_var_domain_names(::NoRunoff) = (:surface,)
runoff_var_types(::NoRunoff, FT) = (FT,)

"""
    SurfaceRunoff <: AbstractRunoffModel

A simple model for runoff appropriate for single column runs.

Only surface runoff is computed, using a combination of Dunne
and Hortonian runoff.
"""
struct SurfaceRunoff <: AbstractRunoffModel
    subsurface_source::Nothing
    function SurfaceRunoff()
        return new(nothing)
    end
end

"""
    surface_infiltration(
        f_ic::FT,
        input::FT,
        is_saturated::FT,
    ) where {FT}

Computes the surface infiltration for the simple surface
runoff model. If the soil is saturated at the surface,
all input is converted to runoff (infiltration is zero).

If the soil is not saturated, the maximum of the infiltration
capacity or the input is used as infiltration. Recall that
both are negative (towards the soil).
"""
function surface_infiltration(f_ic::FT, input::FT, is_saturated::FT) where {FT}
    return (1 - is_saturated) * max(f_ic, input)
end

"""
    update_infiltration_water_flux!(
        p,
        runoff::SurfaceRunoff,
        input,
        Y,
        t,
        model::AbstractSoilModel,
)

The update_infiltration_water_flux! function for the SurfaceRunoff model.

Updates the runoff model variables in place in `p.soil` for the SurfaceRunoff
parameterization:
p.soil.R_s
p.soil.is_saturated
p.soil.infiltration
"""
function update_infiltration_water_flux!(
    p,
    runoff::SurfaceRunoff,
    input,
    Y,
    t,
    model::AbstractSoilModel,
)

    ic = soil_infiltration_capacity(model, Y, p) # should be non-allocating
    ϑ_l = Y.soil.ϑ_l
    FT = eltype(ϑ_l)
    θ_i = model_agnostic_volumetric_ice_content(Y, FT)
    @. p.soil.is_saturated = is_saturated(ϑ_l + θ_i, model.parameters.ν)
    is_saturated_sfc =
        ClimaLand.Domains.top_center_to_surface(p.soil.is_saturated) # a view

    @. p.soil.infiltration = surface_infiltration(ic, input, is_saturated_sfc)
    @. p.soil.R_s = abs(input .- p.soil.infiltration)
end

runoff_vars(::SurfaceRunoff) =
    (:is_saturated, :R_s, :infiltration, :subsfc_scratch)
runoff_var_domain_names(::SurfaceRunoff) =
    (:subsurface, :surface, :surface, :subsurface)
runoff_var_types(::SurfaceRunoff, FT) = (FT, FT, FT, FT)

# TOPMODEL

"""
    TOPMODELSubsurfaceRunoff{FT} <: AbstractSoilSource{FT}

The TOPMODEL subsurface runoff parameterization, which is implemented
as a sink term in the soil equations.

The runoff flux is given by Equation 12 of Niu et al. (2005),
"A simple TOPMODEL-based runoff parameterization (SIMTOP) for
use in global climate models".

This is currently treated implicitly (evaluated at the next value of
ϑ\\_l) but not included in the Jacobian approximation. This is because
`update_infiltration_water_flux` is called as part of the implicit tendency.

$(DocStringExtensions.FIELDS)
"""
struct TOPMODELSubsurfaceRunoff{FT} <: AbstractSoilSource{FT}
    "The subsurface runoff flux (m/s) when the depth to the water table = 1/f_over; calibrated"
    R_sb::FT
    "A calibrated parameter defining how subsurface runoff decays with depth to water table (1/m ; calibrated)"
    f_over::FT
    "Explicit vs implicit stepping"
    explicit::Bool
    TOPMODELSubsurfaceRunoff{FT}(R_sb, f_over) where {FT} =
        new{FT}(R_sb, f_over, false)
end

"""
    TOPMODELRunoff{FT <: AbstractFloat, F <: ClimaCore.Fields.Field} <: AbstractRunoffModel

The TOPMODEL surface runoff parameterization, which is affects the surface boundary
condition of the soil model.

The runoff flux is given by Equation 8 of with fsat given
by Equation (11), of Niu et al. (2005),
"A simple TOPMODEL-based runoff parameterization (SIMTOP) for
use in global climate models".

$(DocStringExtensions.FIELDS)
"""
struct TOPMODELRunoff{FT <: AbstractFloat, F <: ClimaCore.Fields.Field} <:
       AbstractRunoffModel
    "A calibrated parameter defining how subsurface runoff decays with depth to water table (1/m ; calibrated)"
    f_over::FT
    "The maximum saturated fraction of a grid cell, computed from the topographic index CDF per grid cell."
    f_max::F
    "The subsurface source term corresponding to this implementation of TOPMODEL."
    subsurface_source::TOPMODELSubsurfaceRunoff{FT}
end

function TOPMODELRunoff{FT}(; f_over::FT, f_max::F, R_sb::FT) where {FT, F}
    subsurface_source = TOPMODELSubsurfaceRunoff{FT}(R_sb, f_over)
    return TOPMODELRunoff{FT, F}(f_over, f_max, subsurface_source)
end

function TOPMODELRunoff(
    toml_dict::CP.ParamDict;
    f_max::F,
    f_over = toml_dict["f_over"],
    R_sb = toml_dict["R_sb"],
) where {F}
    FT = CP.float_type(toml_dict)
    subsurface_source = TOPMODELSubsurfaceRunoff{FT}(R_sb, f_over)
    return TOPMODELRunoff{FT, F}(f_over, f_max, subsurface_source)
end

"""
    update_infiltration_water_flux!(p, runoff::TOPMODELRunoff, input, Y,t, model::AbstractSoilModel)

Updates the runoff model variables in place in `p.soil` for the TOPMODELRunoff
parameterization:
p.soil.is_impermeable
p.soil.z_frost
p.soil.is_saturated
p.soil.h∇
p.soil.z∇
p.soil.R_s
p.soil.R_ss
p.soil.infiltration

Water cannot drain through impermeable (frozen) layers, so the water table is
measured from the frost table `z_frost`: the top of the shallowest impermeable
layer, or the bottom of the column if no layer is impermeable. The
liquid-saturated layers above the frost table, of total thickness `h∇`, form
the water table, which is at the depth `z∇ = z_sfc - (z_frost + h∇)`. Only these
layers drain as subsurface runoff. A saturated zone below the frost table, if
any, does not drain until the layers above it thaw.
"""
function update_infiltration_water_flux!(
    p,
    runoff::TOPMODELRunoff,
    input,
    Y,
    t,
    model::AbstractSoilModel,
)
    ϑ_l = Y.soil.ϑ_l
    ν = model.parameters.ν
    θ_r = model.parameters.θ_r
    (; z, Δz, z_sfc, depth) = model.domain.fields

    update_is_impermeable!(p, Y, model)
    # Column maximum of the height above the bottom of the column of the top of
    # each impermeable layer
    @. p.soil.subsfc_scratch =
        p.soil.is_impermeable * (z + Δz / 2 - (z_sfc - depth))
    column_reduce!(max, p.soil.z_frost, p.soil.subsfc_scratch)
    @. p.soil.z_frost += z_sfc - depth

    @. p.soil.is_saturated =
        is_saturated(ϑ_l - θ_r, ν - θ_r) *
        ClimaLand.heaviside(z, p.soil.z_frost)
    column_integral_definite!(p.soil.h∇, p.soil.is_saturated)
    @. p.soil.z∇ = max(z_sfc - (p.soil.z_frost + p.soil.h∇), 0)

    ic = soil_infiltration_capacity(model, Y, p) # should be non-allocating
    @. p.soil.infiltration = topmodel_surface_infiltration(
        runoff.f_max,
        runoff.f_over,
        p.soil.z∇,
        ic,
        input,
    )
    @. p.soil.R_s = abs(input - p.soil.infiltration)
    @. p.soil.R_ss = topmodel_ss_flux(
        runoff.subsurface_source.R_sb,
        runoff.f_over,
        p.soil.z∇,
        p.soil.h∇,
    )
    update_subsurface_energy_runoff!(p, model)
end

"""
    update_is_impermeable!(p, Y, model::EnergyHydrology)

Sets `p.soil.is_impermeable` to one in the layers where ice reduces the
hydraulic conductivity to less than 1% of its ice-free value, with the ice
impedance factor of the conductivity, and to zero elsewhere.
"""
function update_is_impermeable!(p, Y, model::EnergyHydrology)
    (; θ_r, Ω) = model.parameters
    FT = eltype(Y.soil.θ_i)
    @. p.soil.is_impermeable = ClimaLand.heaviside(
        FT(0.01),
        ClimaLand.Soil.impedance_factor(
            Y.soil.θ_i / (p.soil.θ_l + Y.soil.θ_i - θ_r),
            Ω,
        ),
    )
end

"""
    update_is_impermeable!(p, Y, model::RichardsModel)

Sets `p.soil.is_impermeable` to zero, since the Richards model has no ice.
"""
update_is_impermeable!(p, Y, model::RichardsModel) = p.soil.is_impermeable .= 0

function update_subsurface_energy_runoff!(
    p,
    model::EnergyHydrology{FT},
) where {FT}
    @. p.soil.subsfc_scratch =
        p.soil.is_saturated * volumetric_internal_energy_liq(
            p.soil.T,
            model.parameters.earth_param_set,
        )
    column_integral_definite!(p.soil.R_ess, p.soil.subsfc_scratch) # this actual just computes the average volumetric energy of the liquid in the saturated layers multiplied by the water table height
    @. p.soil.R_ess *= p.soil.R_ss / max(p.soil.h∇, eps(FT)) #this divides by the water table height (to get average energy) and multiplies by volumetric liquid water runoff.
end
update_subsurface_energy_runoff!(p, model::RichardsModel) = nothing

runoff_vars(::TOPMODELRunoff) = (
    :infiltration,
    :is_saturated,
    :R_s,
    :R_ss,
    :R_ess,
    :h∇,
    :z∇,
    :is_impermeable,
    :z_frost,
    :subsfc_scratch,
)
runoff_var_domain_names(::TOPMODELRunoff) = (
    :surface,
    :subsurface,
    :surface,
    :surface,
    :surface,
    :surface,
    :surface,
    :subsurface,
    :surface,
    :subsurface,
)
runoff_var_types(::TOPMODELRunoff, FT) =
    (FT, FT, FT, FT, FT, FT, FT, FT, FT, FT)

"""
    model_agnostic_volumetric_ice_content(Y, FT)

Helper function which returns the volumetric ice content stored
in Y.soil.θ_i, if present, as it is for EnergyHydrologyModels, or
else returns a scalar zero of type FT if it is not present,
as it is not for RichardsModel.
"""
model_agnostic_volumetric_ice_content(Y, FT) =
    :θ_i ∈ propertynames(Y.soil) ? Y.soil.θ_i : zero(FT)

"""
    ClimaLand.source!(
        dY::ClimaCore.Fields.FieldVector,
        src::TOPMODELSubsurfaceRunoff,
        Y::ClimaCore.Fields.FieldVector,
        p::NamedTuple,
        model::RichardsModel{FT},
    ) where {FT}

Adjusts dY.soil.ϑ_l in place to account for the loss of
water due to subsurface runoff.

The sink term is given by - R_ss/h∇ `is_saturated`, where `is_saturated` is
one in the liquid-saturated layers above the frost table and zero elsewhere,
h∇ is the total thickness of these layers, and R_ss is the runoff as a
flux (m/s).
"""
function ClimaLand.source!(
    dY::ClimaCore.Fields.FieldVector,
    src::TOPMODELSubsurfaceRunoff{FT},
    Y::ClimaCore.Fields.FieldVector,
    p::NamedTuple,
    model::RichardsModel{FT},
) where {FT}
    h∇ = p.soil.h∇
    ϵ = eps(FT)
    @. dY.soil.ϑ_l -= (p.soil.R_ss / max(h∇, ϵ)) * p.soil.is_saturated # apply only to saturated layers above frost depth
end

"""
    ClimaLand.source!(
        dY::ClimaCore.Fields.FieldVector,
        src::TOPMODELSubsurfaceRunoff,
        Y::ClimaCore.Fields.FieldVector,
        p::NamedTuple,
        model::EnergyHydrology{FT},
    ) where {FT}

Adjusts dY.soil.ϑ_l and dY.soil.ρe_int in place
 to account for the loss of water and energy due to subsurface runoff.
"""
function ClimaLand.source!(
    dY::ClimaCore.Fields.FieldVector,
    src::TOPMODELSubsurfaceRunoff{FT},
    Y::ClimaCore.Fields.FieldVector,
    p::NamedTuple,
    model::EnergyHydrology{FT},
) where {FT}

    h∇ = p.soil.h∇
    ϵ = eps(FT)
    @. dY.soil.ϑ_l -= (p.soil.R_ss / max(h∇, ϵ)) * p.soil.is_saturated # apply only to saturated layers above frost depth
    @. dY.soil.ρe_int -= (p.soil.R_ess / max(h∇, ϵ)) * p.soil.is_saturated # apply only to saturated layers above frost depth   
end

"""
    topmodel_surface_infiltration(f_max, f_over, z∇, f_ic, precip)

A pointwise function which returns the infiltration into the soil,
given the precipitation flux (m/s),
the depth to the water table z∇>0, the infiltration capacity flux f_ic,
and the TOPMODEL parameters f_max and f_over.

see: Niu et al. (2005),
"A simple TOPMODEL-based runoff parameterization (SIMTOP) for
use in global climate models", Equations (8) and (11).
"""
function topmodel_surface_infiltration(f_max, f_over, z∇, f_ic, precip)
    f_sat = min(f_max * exp(-f_over / 2 * z∇), 1)
    return (1 - f_sat) * max(f_ic, precip)
end

"""
    soil_infiltration_capacity(model::RichardsModel, Y, p)

Computes the soil infiltration capacity on the surface space
 for Richards Model.

Currently approximates i_c = -K_sat at the surface.
"""
function soil_infiltration_capacity(model::RichardsModel, Y, p)
    @. p.soil.subsfc_scratch = -1 * model.parameters.K_sat
    return ClimaLand.Domains.top_center_to_surface(p.soil.subsfc_scratch)
end

"""
    soil_infiltration_capacity(model::EnergyHydrology, Y, p)

Computes the soil infiltration capacity on the surface space
 for the full soil model.

Currently approximates i_c = -K_sat*F(θ_i)*G(T) at the surface, where F and G
are the functions which adjust the conductivity for the presence ice and taking into
account the temperature dependence of the viscosity of water.
"""
function soil_infiltration_capacity(model::EnergyHydrology, Y, p)
    (; K_sat, θ_r, Ω, γ, γT_ref) = model.parameters

    @. p.soil.subsfc_scratch =
        -K_sat *
        ClimaLand.Soil.impedance_factor(
            Y.soil.θ_i / (p.soil.θ_l + Y.soil.θ_i - θ_r),
            Ω,
        ) *
        ClimaLand.Soil.viscosity_factor(p.soil.T, γ, γT_ref)
    return ClimaLand.Domains.top_center_to_surface(p.soil.subsfc_scratch)
end

"""
    topmodel_ss_flux(R_sb::FT, f_over::FT, z∇::FT, h∇::FT) where {FT}

A pointwise function which returns the subsurface runoff flux,
given the depth to the water table z∇ ≥ 0, the thickness h∇ of the saturated
layers which drain, and the TOPMODEL parameters R_sb and f_over.

The flux is zero when no layer drains (h∇ = 0), as when the top layer is
impermeable: the water table is then at the surface, but has no water.

see: Niu et al. (2005),
"A simple TOPMODEL-based runoff parameterization (SIMTOP) for
use in global climate models", Equations (12).
"""
function topmodel_ss_flux(R_sb::FT, f_over::FT, z∇::FT, h∇::FT) where {FT}
    return ifelse(h∇ > 0, R_sb * exp(-f_over * max(z∇, zero(FT))), zero(FT))
end

"""
    is_saturated(twc::FT, ν::FT) where {FT}

A helper function which can be used to indicate whether a layer of soil is
saturated based on if the total volumetric water content, `twc` is greater
than porosity `ν`.
"""
function is_saturated(twc::FT, ν::FT) where {FT}
    return ClimaLand.heaviside(twc - ν)
end

"""
    get_surface_runoff(runoff_model, Y, p)

A helper function which returns the surface runoff variable
based on the type of runoff model being used.
"""
get_surface_runoff(runoff_model::AbstractRunoffModel, Y, p) = nothing
get_surface_runoff(runoff_model::Union{SurfaceRunoff, TOPMODELRunoff}, Y, p) =
    p.soil.R_s

"""
    get_subsurface_runoff(runoff_model, Y, p)

A helper function which returns the subsurface runoff variable
based on the type of runoff model being used.
"""
get_subsurface_runoff(runoff_model::AbstractRunoffModel, Y, p) = nothing
get_subsurface_runoff(runoff_model::TOPMODELRunoff, Y, p) = p.soil.R_ss

"""
    get_total_runoff(runoff_model, Y, p)

Return the total (surface plus subsurface) soil runoff (m/s) as a lazy
broadcast, which is zero for a runoff model without runoff.
"""
function get_total_runoff(runoff_model::AbstractRunoffModel, Y, p)
    surface = something(get_surface_runoff(runoff_model, Y, p), 0)
    subsurface = something(get_subsurface_runoff(runoff_model, Y, p), 0)
    return @. lazy(surface + subsurface)
end

"""
    get_water_table_depth(runoff_model, Y, p)

A helper function which returns the depth below the surface of the water table
based on the type of runoff model being used. For `TOPMODELRunoff`, this is
the water table that drains: it is perched on the shallowest impermeable
(frozen) layer if there is one, and it is at the surface when the top layer is
impermeable.
"""
get_water_table_depth(runoff_model::AbstractRunoffModel, Y, p) = nothing
get_water_table_depth(runoff_model::TOPMODELRunoff, Y, p) = p.soil.z∇

"""
    get_soil_fsat(runoff_model, Y, p)

A helper function which returns the surface saturated fraction
 based on the type of runoff model being used.
"""
get_soil_fsat(runoff_model::AbstractRunoffModel, Y, p) = nothing
get_soil_fsat(runoff_model::TOPMODELRunoff, Y, p) =
    @. lazy(runoff_model.f_max * exp(-runoff_model.f_over / 2 * p.soil.z∇))

end
