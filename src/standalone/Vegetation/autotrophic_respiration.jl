export AutotrophicRespirationParameters,
    AutotrophicRespirationModel, PoolBasedAutotrophicRespirationModel

abstract type AbstractAutotrophicRespirationModel{FT} <:
              AbstractCanopyComponent{FT} end

"""
    AutotrophicRespirationParameters{FT<:AbstractFloat}

The required parameters for the autrophic respiration model, inspired by the
JULES model.
Clark, D. B., et al. "The Joint UK Land Environment Simulator (JULES), model description–Part 2: carbon fluxes and vegetation dynamics." Geoscientific Model Development 4.3 (2011): 701-722.
$(DocStringExtensions.FIELDS)
"""
Base.@kwdef struct AutotrophicRespirationParameters{FT <: AbstractFloat}
    "Live stem wood coefficient (kg C m-3)"
    ηsl::FT
    "Specific leaf density (kg C m-2 [leaf])"
    σl::FT
    "Ratio stem nitrogen to root nitrogen (-)"
    μs::FT
    "Relative contribution or Rgrowth (-)"
    Rel::FT
    "Q10 temperature sensitivity of maintenance respiration (-), JULES default 2.0"
    Q10::FT
    "Reference temperature for the Q10 maintenance-respiration factor (K), JULES default 298.15"
    T_ref::FT
    "Reference leaf-level dark respiration rate (mol CO2 m-2 s-1) used as the base rate for the LAI-independent root and stem maintenance respiration"
    Rd_ref::FT
end

Base.eltype(::AutotrophicRespirationParameters{FT}) where {FT} = FT

"""
    AutotrophicRespirationModel{FT, ARP <: AutotrophicRespirationParameters{FT},} <: AbstractAutotrophicRespirationModel{FT}

Autotrophic respiration model inspired by JULES.

Clark, D. B., et al. "The Joint UK Land Environment Simulator (JULES), model description–Part 2: carbon fluxes and vegetation dynamics." Geoscientific Model Development 4.3 (2011): 701-722.
"""
struct AutotrophicRespirationModel{
    FT,
    ARP <: AutotrophicRespirationParameters{FT},
} <: AbstractAutotrophicRespirationModel{FT}
    parameters::ARP
end

function AutotrophicRespirationModel{FT}(
    parameters::AutotrophicRespirationParameters{FT},
) where {FT <: AbstractFloat}
    return AutotrophicRespirationModel{eltype(parameters), typeof(parameters)}(
        parameters,
    )
end

ClimaLand.name(model::AbstractAutotrophicRespirationModel) =
    :autotrophic_respiration
ClimaLand.auxiliary_vars(model::AbstractAutotrophicRespirationModel) = (:Ra,)
ClimaLand.auxiliary_types(
    model::AbstractAutotrophicRespirationModel{FT},
) where {FT} = (FT,)
ClimaLand.auxiliary_domain_names(::AbstractAutotrophicRespirationModel) =
    (:surface,)



"""
    update_autotrophic_respiration!(p, Y, autotrophic_respiration::AutotrophicRespirationModel, canopy)

Computes the autotrophic respiration rate  (mol co2 m^-2 s^-1) as the sum of the plant maintenance
and growth respirations, inspired by the JULES model.

Clark, D. B., et al. "The Joint UK Land Environment Simulator (JULES), model
description–Part 2: carbon fluxes and vegetation dynamics." Geoscientific Model Development 4.3 (2011): 701-722.
"""
function update_autotrophic_respiration!(
    p,
    Y,
    autotrophic_respiration::AutotrophicRespirationModel,
    canopy,
)
    area_index = p.canopy.biomass.area_index
    SAI = area_index.stem
    RAI = area_index.root
    Rd_canopy = get_Rd_canopy(p, canopy.photosynthesis)
    GPP_canopy = get_GPP(p, canopy.photosynthesis)
    T_canopy = canopy_temperature(canopy.energy, canopy, Y, p)
    @. p.canopy.autotrophic_respiration.Ra = compute_autrophic_respiration(
        autotrophic_respiration,
        SAI,
        RAI,
        GPP_canopy,
        Rd_canopy,
        T_canopy,
    )
end

"""
    compute_autrophic_respiration(model::AutotrophicRespirationModel,
                                  SAI,
                                  RAI,
                                  GPP_canopy,
                                  Rd_canopy,
                                  T_canopy,
                                 )

Computes the autotrophic respiration (mol co2 m^-2 s^-1) as the sum of the plant maintenance
and growth respirations, inspired by the JULES model.

Maintenance respiration is split by tissue. The leaf term uses `Rd_canopy`
(∝ LAI) so it vanishes when leafless; the root and stem terms use a reference
rate `Rd_ref` scaled by the time-constant area indices RAI/SAI, so they persist
through winter. The root and stem terms are scaled by the Q10 factor
`Q10^((T_canopy - T_ref)/10)`. The leaf term is not, since `Rd_canopy` already
carries the temperature response of the photosynthesis model. Growth respiration
is a fraction of the gross assimilation left after maintenance respiration
(Clark et al. 2011, Eq. 41), so leaf dark respiration, which is part of the
maintenance term, is subtracted once.

Clark, D. B., et al. "The Joint UK Land Environment Simulator (JULES), model description–Part 2: carbon fluxes and vegetation dynamics." Geoscientific Model Development 4.3 (2011): 701-722.
"""
function compute_autrophic_respiration(
    model::AutotrophicRespirationModel,
    SAI,
    RAI,
    GPP_canopy,
    Rd_canopy,
    T_canopy,
)

    (; μs, Rel, Q10, T_ref, Rd_ref) = model.parameters
    FT = typeof(T_canopy)
    f_T = Q10^((T_canopy - T_ref) / FT(10))
    # Rd_canopy already carries the moisture-stress weighting, so R_leaf needs no
    # extra β factor.
    R_leaf = Rd_canopy
    R_root = Rd_ref * RAI
    R_stem = Rd_ref * μs * SAI
    Rpm = R_leaf + f_T * (R_root + R_stem)
    Rg = plant_respiration_growth(Rel, GPP_canopy, Rpm)
    Ra = Rpm + Rg
    return Ra # already canopy level
end

Base.broadcastable(model::AutotrophicRespirationModel) = tuple(model) # this is so that @. does not broadcast on Ref(canopy.autotrophic_respiration)

## For interfacing with ClimaParams

"""
    AutotrophicRespirationParameters(toml_dict::CP.ParamDict; kwargs...)

Constructor for the `AutotrophicRespirationParameters` struct by passing a TOML
dictionary.
You can manually override any parameter via keyword arguments:
```julia
AutotrophicRespirationParameters(toml_dict; μs = 0.1)
```
"""
function AutotrophicRespirationParameters(
    toml_dict::CP.ParamDict;
    ηsl = toml_dict["live_stem_wood_coeff"],
    σl = toml_dict["specific_leaf_density"],
    Rel = toml_dict["relative_contribution_factor"],
    μs = toml_dict["stem_leaf_nitrogen_ratio"],
    Q10 = toml_dict["autotrophic_respiration_Q10"],
    T_ref = toml_dict["autotrophic_respiration_T_ref"],
    Rd_ref = toml_dict["autotrophic_respiration_Rd_ref"],
)
    FT = CP.float_type(toml_dict)
    AutotrophicRespirationParameters{FT}(; ηsl, σl, Rel, μs, Q10, T_ref, Rd_ref)
end

"""
    plant_respiration_growth(
        Rel::FT, # Factor of relative contribution
        GPP::FT, # Gross photosynthesis
        Rpm::FT # Plant maintenance respiration
        ) where {FT}

Computes plant growth respiration as a fraction `Rel` of the gross
photosynthesis (GPP) left after the plant maintenance respiration (Rpm),
`Rel (GPP - Rpm)` (Clark et al. 2011, Eq. 41).
"""
function plant_respiration_growth(Rel::FT, GPP::FT, Rpm::FT) where {FT}
    # Growth respiration cannot be negative.
    Rg = Rel * max(GPP - Rpm, FT(0))
    return Rg
end

"""
    PoolBasedAutotrophicRespirationModel{FT} <: AbstractAutotrophicRespirationModel{FT}

Autotrophic respiration of the carbon pools of a [`PrognosticCarbonModel`](@ref), which
it requires: `Ra = Rm + Rg`, the maintenance respiration of the leaves, sapwood and fine
roots plus the growth respiration, as computed by `update_carbon_pools!`. Unlike
[`AutotrophicRespirationModel`](@ref), which respires prescribed stem and root area
indices, it vanishes where the pools are empty.
"""
struct PoolBasedAutotrophicRespirationModel{FT} <:
       AbstractAutotrophicRespirationModel{FT} end

"""
    update_autotrophic_respiration!(p, Y, model::PoolBasedAutotrophicRespirationModel, canopy)

Sets `Ra` (mol CO2 m^-2 s^-1) to the respiration of the carbon pools.
"""
function update_autotrophic_respiration!(
    p,
    Y,
    model::PoolBasedAutotrophicRespirationModel,
    canopy,
)
    M_C = canopy.biomass.parameters.M_C
    @. p.canopy.autotrophic_respiration.Ra = p.canopy.biomass.carbon.Ra / M_C
    return nothing
end

"""
    default_autotrophic_respiration(biomass, toml_dict)

The autotrophic respiration model used with `biomass` by default: that of the carbon
pools for a `PrognosticCarbonModel`, and `AutotrophicRespirationModel` otherwise.
"""
default_autotrophic_respiration(
    ::AbstractBiomassModel{FT},
    toml_dict,
) where {FT} = AutotrophicRespirationModel{FT}(toml_dict)
default_autotrophic_respiration(
    ::PrognosticCarbonModel{FT},
    toml_dict,
) where {FT} = PoolBasedAutotrophicRespirationModel{FT}()
