module Runoff
using DocStringExtensions
using LazyBroadcast: lazy
using ClimaCore
using ClimaCore.Operators: column_integral_definite!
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
    "Value of ice impedance factor below which the soil is considered impermeable (unitless)"
    impedance_cutoff::FT
end

function TOPMODELRunoff{FT}(;
    f_over::FT,
    f_max::F,
    R_sb::FT,
    impedance_cutoff::FT,
) where {FT, F}
    subsurface_source = TOPMODELSubsurfaceRunoff{FT}(R_sb, f_over)
    return TOPMODELRunoff{FT, F}(
        f_over,
        f_max,
        subsurface_source,
        impedance_cutoff,
    )
end

function TOPMODELRunoff(
    toml_dict::CP.ParamDict;
    f_max::F,
    f_over = toml_dict["f_over"],
    R_sb = toml_dict["R_sb"],
    impedance_cutoff = toml_dict["impedance_cutoff"],
) where {F}
    FT = CP.float_type(toml_dict)
    Ω = toml_dict["ice_impedance_omega"]
    @assert -log10(impedance_cutoff)/Ω < 1 # If this does not hold, no ice amount would ever render the soil impermeable.
    subsurface_source = TOPMODELSubsurfaceRunoff{FT}(R_sb, f_over)
    return TOPMODELRunoff{FT, F}(
        f_over,
        f_max,
        subsurface_source,
        impedance_cutoff,
    )
end

"""
    update_infiltration_water_flux!(p, runoff::TOPMODELRunoff, input, Y,t, model::AbstractSoilModel)

Updates the runoff model variables in place in `p.soil` for the TOPMODELRunoff
parameterization:
p.soil.R_s
p.soil.R_ss
p.soil.R_ess # not needed by RichardsModel
p.soil.h∇
p.soil.infiltration
p.soil.z_frost # not needed by RichardsModel
p.soil.is_impermeable # not needed by RichardsModel
"""
function update_infiltration_water_flux!(
    p,
    runoff::TOPMODELRunoff,
    input,
    Y,
    t,
    model::EnergyHydrology,
)
    ϑ_l = Y.soil.ϑ_l
    ν = model.parameters.ν
    θ_r = model.parameters.θ_r
    z = model.domain.fields.z
    bedrock_depth = model.domain.fields.depth
    z_sfc = model.domain.fields.z_sfc
    FT = eltype(ϑ_l)
    θ_i = Y.soil.θ_i
    θ_l = p.soil.θ_l
    is_impermeable = p.soil.is_impermeable
    @. is_impermeable = ClimaLand.heaviside(
        (θ_i/(θ_i+θ_l - θ_r)),
        -log10(FT(runoff.impedance_cutoff))/model.parameters.Ω,
    )
    z_frost = p.soil.z_frost
    z_relative_bedrock_weighted = @. lazy(is_impermeable * (z + bedrock_depth))
    ClimaCore.Operators.column_reduce!(
        max,
        z_frost,
        z_relative_bedrock_weighted,
    )
    @. z_frost += (-1 * bedrock_depth) #
    # Surface runoff first
    ic = soil_infiltration_capacity(model, Y, p) # should be non-allocating
    @. p.soil.is_saturated =
        is_saturated(ϑ_l, ν) * ClimaLand.heaviside(z, z_frost) # saturated and z > z_frost
    column_integral_definite!(p.soil.h∇, p.soil.is_saturated) # can be bigger than the depth only if \vartheta > \nu
    @. p.soil.infiltration = topmodel_surface_infiltration(
        runoff.f_max,
        runoff.f_over,
        max(z_sfc - (z_frost + p.soil.h∇), 0), # By this definition, if z_frost = z_sfc (which implies h∇ = 0), the depth to WT is zero.
        ic,
        input,
    )
    @. p.soil.R_s = abs(input - p.soil.infiltration)

    @. p.soil.R_ss = topmodel_ss_flux(
        runoff.subsurface_source.R_sb,
        runoff.f_over,
        p.soil.h∇,
        max(z_sfc - (z_frost + p.soil.h∇), 0), # By this definition, if z_frost = z_sfc (which implies h∇ = 0), the depth to WT is zero.
        max(z_sfc - z_frost, sqrt(eps(FT))), # Maximum possible h∇ according to our definition.
    )
    update_subsurface_energy_runoff!(p, model)
end

function update_infiltration_water_flux!(
    p,
    runoff::TOPMODELRunoff,
    input,
    Y,
    t,
    model::RichardsModel,
)
    ϑ_l = Y.soil.ϑ_l
    ν = model.parameters.ν
    z = model.domain.fields.z
    bedrock_depth = model.domain.fields.depth
    z_sfc = model.domain.fields.z_sfc
    FT = eltype(ϑ_l)
    is_impermeable = p.soil.is_impermeable
    @. is_impermeable = 0
    @. p.soil.R_ess = 0
    z_frost = p.soil.z_frost
    @. z_frost = -bedrock_depth # no frozen layers: the table sits on the bottom
    # Surface runoff first
    ic = soil_infiltration_capacity(model, Y, p) # should be non-allocating
    @. p.soil.is_saturated =
        is_saturated(ϑ_l, ν) * ClimaLand.heaviside(z, z_frost) # saturated and z > z_frost
    column_integral_definite!(p.soil.h∇, p.soil.is_saturated) # can be bigger than the depth only if \vartheta > \nu
    @. p.soil.infiltration = topmodel_surface_infiltration(
        runoff.f_max,
        runoff.f_over,
        max(z_sfc - (z_frost + p.soil.h∇), 0), # By this definition, if z_frost = z_sfc (which implies h∇ = 0), the depth to WT is zero.
        ic,
        input,
    )
    @. p.soil.R_s = abs(input - p.soil.infiltration)

    @. p.soil.R_ss = topmodel_ss_flux(
        runoff.subsurface_source.R_sb,
        runoff.f_over,
        p.soil.h∇,
        max(z_sfc - (z_frost + p.soil.h∇), 0),
        max(z_sfc - z_frost, sqrt(eps(FT))),
    )
end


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

runoff_vars(::TOPMODELRunoff) = (
    :infiltration,
    :is_saturated,
    :R_s,
    :R_ss,
    :R_ess,
    :h∇,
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
    :subsurface,
    :surface,
    :subsurface,
)
runoff_var_types(::TOPMODELRunoff, FT) = (FT, FT, FT, FT, FT, FT, FT, FT, FT)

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

The sink term is given by - R_ss/h∇ H(twc - ν),
where H is the Heaviside function, h∇ is the water table
thickness (defined to be where twc>ν), where twc is the total water content,
 and R_ss is the runoff as a
flux(m/s).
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
    topmodel_ss_flux(R_sb::FT, f_over::FT, h∇::FT, z∇::FT, h∇_max::FT) where {FT}

A pointwise function which returns the subsurface runoff flux,
given the depth to the water table z∇>0,
and the TOPMODEL parameters R_sb and f_over.

Note that the water table can be zero if the entire column is frozen. In this case,
we do not want to return R_sb as the flux (this is not physical),
 so we weight by h∇/h∇_max, which returns zero in this case. Note that for surface funoff,
having the exponential return 1 in this case is 
OK, since a frozen column does mean there is a large impermeable fraction, but we may
be conflating two different things here and should return to this.

see: Niu et al. (2005),
"A simple TOPMODEL-based runoff parameterization (SIMTOP) for
use in global climate models", Equations (12).
"""
function topmodel_ss_flux(
    R_sb::FT,
    f_over::FT,
    h∇::FT,
    z∇::FT,
    h∇_max::FT,
) where {FT}
    return R_sb * exp(-f_over * max(z∇, zero(FT))) * h∇/h∇_max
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
    get_water_table_depth(runoff_model, soil, Y, p)

A helper function which returns the depth to the water table.

In areas with permafrost, z_frost is meant to indicate the elevation of the
highest frozen/impermeable layer. In the winter, this is the surface of the 
soil, and so the water table depth is zero.
"""
get_water_table_depth(runoff_model::AbstractRunoffModel, soil, Y, p) = nothing
function get_water_table_depth(runoff_model::TOPMODELRunoff, soil, Y, p)
    return @. lazy(max(-(p.soil.z_frost + p.soil.h∇), 0))
end


"""
    get_soil_fsat(runoff_model, Y, p, depth)

A helper function which returns the surface saturated fraction
 based on the type of runoff model being used.
"""
get_soil_fsat(runoff_model::AbstractRunoffModel, Y, p, depth) = nothing
function get_soil_fsat(runoff_model::TOPMODELRunoff, Y, p, depth)
    z_frost = p.soil.z_frost
    z∇ = @. lazy(max(-(z_frost+p.soil.h∇), 0))
    @. lazy(runoff_model.f_max * exp(-runoff_model.f_over / 2 * z∇))
end

end
