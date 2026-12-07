export TuzetMoistureStressModel,
    NoMoistureStressModel,
    PiecewiseMoistureStressModel,
    compute_piecewise_moisture_stress,
    compute_tuzet_moisture_stress,
    update_piecewise_soil_moisture_stress!,
    irrigated_moisture_stress,
    irrigation_flux

# define an abstract type for all soil moisture stress models
abstract type AbstractSoilMoistureStressModel{FT} <: AbstractCanopyComponent{FT} end

"""
    TuzetMoistureStressModel{FT} <: AbstractSoilMoistureStressModel{FT}

An implementation of the Tuzet moisture stress function.

βm = min(1, (1 + exp(sc * pc)) / (1 + exp(sc * (pc - p_leaf)))), where sc and pc
are stored in the parameter struct.

TUZET, A., PERRIER, A. and LEUNING, R. (2003), A coupled model of stomatal conductance,
    photosynthesis and transpiration. Plant, Cell & Environment, 26: 1097-1116.
    https://doi.org/10.1046/j.1365-3040.2003.01035.x

Duursma, R. A., and Medlyn, B. E. (2012). MAESPA: A model to study interactions between
water limitation, environmental drivers and vegetation function at tree and stand levels,
with an example application to [CO2] ! drought interactions.
Geoscientific Model Development, 5, 919–940.
"""
Base.@kwdef struct TuzetMoistureStressModel{FT} <:
                   AbstractSoilMoistureStressModel{FT}
    "Sensitivity to low water pressure, in the moisture stress factor, (Pa^{-1})"
    sc::FT
    "Reference water pressure for the moisture stress factor (Pa)"
    pc::FT
end

ClimaLand.name(model::AbstractSoilMoistureStressModel) = :soil_moisture_stress
ClimaLand.auxiliary_vars(model::TuzetMoistureStressModel) = (:βm,)
ClimaLand.auxiliary_types(model::TuzetMoistureStressModel{FT}) where {FT} =
    (FT,)
ClimaLand.auxiliary_domain_names(::TuzetMoistureStressModel) = (:surface,)


"""
    compute_tuzet_moisture_stress(
        p_leaf::FT,
        pc::FT,
        sc::FT
    ) where {FT}

This pointwise function computes the soil moisture stress factor using the leaf water potential (Pa) and two
parameters `sc` (sensitivity to low water potential, Pa^-1) and `pc` (reference water potential, Pa).
"""
function compute_tuzet_moisture_stress(p_leaf::FT, pc::FT, sc::FT) where {FT}
    β = min(FT(1), (1 + exp(sc * pc)) / (1 + exp(sc * (pc - p_leaf))))
    return β
end

"""
    update_soil_moisture_stress!(
        p,
        Y,
        model::TuzetMoistureStressModel,
        canopy,
    )

Computes and updates in place the soil moisture stress for the Tuzet formulation.
"""
function update_soil_moisture_stress!(
    p,
    Y,
    model::TuzetMoistureStressModel,
    canopy,
)
    # unpack constants
    earth_param_set = canopy.earth_param_set
    grav = LP.grav(earth_param_set)
    ρ_water = LP.ρ_cloud_liq(earth_param_set)
    ψ = p.canopy.hydraulics.ψ
    (; sc, pc) = model
    # Compute the moisture stress factor
    @. p.canopy.soil_moisture_stress.βm =
        compute_tuzet_moisture_stress(ψ * ρ_water * grav, pc, sc)
end

"""
    struct NoMoistureStressModel{FT} <: AbstractSoilMoistureStressModel{FT} end

A constructor for NoMoistureStressModel, which sets βm = 1.0 always.
"""
struct NoMoistureStressModel{FT} <: AbstractSoilMoistureStressModel{FT} end

Base.eltype(::NoMoistureStressModel{FT}) where {FT} = FT

ClimaLand.auxiliary_vars(model::NoMoistureStressModel) = (:βm,)
ClimaLand.auxiliary_types(model::NoMoistureStressModel{FT}) where {FT} = (FT,)
ClimaLand.auxiliary_domain_names(::NoMoistureStressModel) = (:surface,)

function update_soil_moisture_stress!(
    p,
    Y,
    model::NoMoistureStressModel,
    canopy,
)
    @. p.canopy.soil_moisture_stress.βm = 1
end

"""
    PiecewiseMoistureStressModel{FT,  F <: Union{FT, ClimaCore.Fields.Field}, I}
    <: AbstractSoilMoistureStressModel{FT}

An implementation of a piecewise moisture stress model, taking the form

βm(z) = min(1, [(θ(z)-θ_low)/(θ_high - θ_low)]^c), where θ_high,
θ_low, and c are parameters, and θ(z) is the soil moisture at z.

The parameters should fall within
the following ranges:
- θ_high>θ_low should be in (θ_r, ν) where ν is the porosity of the soil
- c should be positive
- ψ_wilt should be negative, and measured in `m`.

See Egea et al. (2011) for details.
Citation: https://doi.org/10.1016/j.agrformet.2011.05.019

With an `irrigated_fraction` f (a scalar or Field, `nothing` without irrigation), the
irrigated crops are unstressed and the rest of the land is rainfed, so that the stress
factor is `f + (1 - f) β_rainfed` (`irrigated_moisture_stress`), where `β_rainfed` is
that of the soil moisture. The irrigation is the transpiration beyond that of a rainfed
canopy (`irrigation_flux`); in land models it reaches the soil surface like rain, and
the roots take all of the transpiration from the soil.
"""
struct PiecewiseMoistureStressModel{
    FT,
    F <: Union{FT, ClimaCore.Fields.Field},
    I <: Union{Nothing, FT, ClimaCore.Fields.Field},
} <: AbstractSoilMoistureStressModel{FT}
    """Water content above which stomata are unstressed (m^3 / m^3)"""
    θ_high::F
    """Water content below which stomata are closed (m^3 / m^3)"""
    θ_low::F
    """Curvature parameter (unitless)"""
    c::FT
    """Wilting point (m)"""
    ψ_wilt::FT
    """Fraction of the land under irrigated crops (unitless), or `nothing` without irrigation"""
    irrigated_fraction::I
end

function PiecewiseMoistureStressModel{FT}(;
    θ_high,
    θ_low,
    c::FT,
    ψ_wilt::FT,
    irrigated_fraction = nothing,
) where {FT <: AbstractFloat}
    return PiecewiseMoistureStressModel{
        FT,
        typeof(θ_high),
        typeof(irrigated_fraction),
    }(
        θ_high,
        θ_low,
        c,
        ψ_wilt,
        irrigated_fraction,
    )
end

"""
    IrrigatedMoistureStressModel

A `PiecewiseMoistureStressModel` with an irrigated fraction.
"""
const IrrigatedMoistureStressModel = PiecewiseMoistureStressModel{
    FT,
    F,
    I,
} where {FT, F, I <: Union{AbstractFloat, ClimaCore.Fields.Field}}

ClimaLand.auxiliary_vars(
    model::PiecewiseMoistureStressModel{FT, F, Nothing},
) where {FT, F} = (:βm,)
ClimaLand.auxiliary_vars(model::IrrigatedMoistureStressModel) =
    (:βm, :βm_rainfed, :irrigation)
ClimaLand.auxiliary_types(model::PiecewiseMoistureStressModel{FT}) where {FT} =
    map(_ -> FT, ClimaLand.auxiliary_vars(model))
ClimaLand.auxiliary_domain_names(model::PiecewiseMoistureStressModel) =
    map(_ -> :surface, ClimaLand.auxiliary_vars(model))

"""
    irrigated_moisture_stress(β_rainfed, irrigated_fraction)

The moisture stress factor (unitless) of land with an irrigated fraction
`irrigated_fraction` of unstressed crops, the rest rainfed with the stress factor
`β_rainfed`.
"""
irrigated_moisture_stress(β_rainfed, irrigated_fraction) =
    irrigated_fraction + (1 - irrigated_fraction) * β_rainfed

"""
    irrigation_flux(transpiration, β_rainfed, βm)

The irrigation (m s^-1, positive) for the transpiration `transpiration` (m s^-1,
positive upward) of a canopy with the stress factor `βm`: the transpiration in excess of
that of a rainfed canopy, with the stress factor `β_rainfed`, as transpiration scales
with the stress factor. It is zero when the canopy takes up water (dew).
"""
function irrigation_flux(transpiration, β_rainfed, βm)
    irrigated_share = ifelse(βm > 0, 1 - β_rainfed / βm, zero(βm))
    return max(transpiration, zero(transpiration)) * irrigated_share
end

"""
    irrigate_moisture_stress!(p, soil_moisture_stress)

With irrigation, keeps the stress factor of the soil moisture in
`p.canopy.soil_moisture_stress.βm` as that of the rainfed land, `βm_rainfed`, and sets
`βm` to that of the land with the irrigated fraction (`irrigated_moisture_stress`);
does nothing otherwise.
"""
irrigate_moisture_stress!(p, soil_moisture_stress) = nothing
function irrigate_moisture_stress!(p, model::IrrigatedMoistureStressModel)
    sms = p.canopy.soil_moisture_stress
    @. sms.βm_rainfed = sms.βm
    @. sms.βm =
        irrigated_moisture_stress(sms.βm_rainfed, model.irrigated_fraction)
    return nothing
end

"""
    update_irrigation!(p, soil_moisture_stress)

With irrigation, updates the irrigation, `p.canopy.soil_moisture_stress.irrigation`
(`irrigation_flux`), from the canopy transpiration; does nothing otherwise.
"""
update_irrigation!(p, soil_moisture_stress) = nothing
function update_irrigation!(p, model::IrrigatedMoistureStressModel)
    sms = p.canopy.soil_moisture_stress
    @. sms.irrigation = irrigation_flux(
        p.canopy.turbulent_fluxes.vapor_flux,
        sms.βm_rainfed,
        sms.βm,
    )
    return nothing
end

"""
    irrigation(p, soil_moisture_stress)

The irrigation (m s^-1, positive into the land):
`p.canopy.soil_moisture_stress.irrigation` with irrigation, and zero otherwise.
"""
irrigation(p, ::AbstractSoilMoistureStressModel{FT}) where {FT} = zero(FT)
irrigation(p, ::IrrigatedMoistureStressModel) =
    p.canopy.soil_moisture_stress.irrigation

"""
    rainfed_moisture_stress(p, soil_moisture_stress)

The moisture stress factor of the rainfed land: `p.canopy.soil_moisture_stress.βm_rainfed`
with irrigation, and `p.canopy.soil_moisture_stress.βm` otherwise.
"""
rainfed_moisture_stress(p, soil_moisture_stress) =
    p.canopy.soil_moisture_stress.βm
rainfed_moisture_stress(p, ::IrrigatedMoistureStressModel) =
    p.canopy.soil_moisture_stress.βm_rainfed

"""
    compute_piecewise_moisture_stress(
        θ_high::FT,
        θ_low::FT,
        c::FT,
        θ::FT,
    ) where {FT}

This function computes at a point the soil moisture stress factor using the volumetric water content θ (m^3/m^3)
and four parameters: `θ_high` (field capacity, m^3/m^3), `θ_low` (wilting point, m^3/m^3), `c` (curvature parameter,
unitless). See  Egea et al. (2011).

Citation: https://doi.org/10.1016/j.agrformet.2011.05.019
"""
function compute_piecewise_moisture_stress(
    θ_high::FT,
    θ_low::FT,
    c::FT,
    θ::FT,
) where {FT}
    # avoid taking e.g. sqrt of negative numbers for rational c
    arg = max((θ - θ_low) / (θ_high - θ_low), FT(0))
    return min(FT(1), arg^c)
end

"""
    update_soil_moisture_stress!(
        p,
        Y,
        model::PiecewiseMoistureStressModel,
        canopy,
    )

This updates the soil moisture stress factor according to the piecewise soil moisture stress model.
It calls the function `update_piecewise_soil_moisture_stress!`, which has different methods
for `PrognosticGroundConditions` and `PrescribedGroundConditions`, and then accounts for
irrigation (`irrigate_moisture_stress!`).
"""
function update_soil_moisture_stress!(
    p,
    Y,
    model::PiecewiseMoistureStressModel,
    canopy,
)
    ground = canopy.boundary_conditions.ground
    update_piecewise_soil_moisture_stress!(ground, p, Y, model, canopy)
    irrigate_moisture_stress!(p, model)
end

"""
    update_piecewise_soil_moisture_stress!(ground::PrescribedGroundConditions, p, Y, model, canopy)

Updates the soil moisture stress using the piecewise model for PrescribedGroundConditions.
Since θ is prescribed, we access the relevant parameters from the moisture
stress model and compute the stress factor directly from `p.drivers.θ`.
"""
function update_piecewise_soil_moisture_stress!(
    ground::PrescribedGroundConditions,
    p,
    Y,
    model,
    canopy,
)
    @. p.canopy.soil_moisture_stress.βm = compute_piecewise_moisture_stress(
        model.θ_high,
        model.θ_low,
        model.c,
        p.drivers.θ,
    )
end

"""
    piecewise_moisture_stress_thresholds(ν, θ_r, hydrology_cm, ψ_wilt)

Return the thresholds `(θ_high, θ_low)` of the `PiecewiseMoistureStressModel`
for a soil with porosity `ν`, residual water content `θ_r`, and retention
model `hydrology_cm`: the water contents at field capacity and at the wilting
potential `ψ_wilt` (m). The soil parameters may be ClimaCore fields or floats.
"""
function piecewise_moisture_stress_thresholds(ν, θ_r, hydrology_cm, ψ_wilt)
    S_fc = Soil.field_capacity_saturation(hydrology_cm)
    S_wilt = Soil.wilting_saturation(hydrology_cm, ψ_wilt)
    θ_high = @. θ_r + S_fc * (ν - θ_r)
    θ_low = @. θ_r + S_wilt * (ν - θ_r)
    return θ_high, θ_low
end
