export PrescribedCanopyTempModel,
    BigLeafEnergyModel,
    AbstractCanopyEnergyModel,
    canopy_temperature,
    root_energy_flux_per_ground_area!,
    BigLeafEnergyParameters,
    total_energy_per_area!

"""
    AbstractCanopyEnergyModel{FT}

An abstract struct for the Canopy Energy Models. Both `PrescribedCanopyTempModel` and
`BigLeafEnergyModel` are subtypes of this abstract type.
"""
abstract type AbstractCanopyEnergyModel{FT} <: AbstractCanopyComponent{FT} end

ClimaLand.name(model::AbstractCanopyEnergyModel) = :energy


ClimaLand.auxiliary_vars(model::AbstractCanopyEnergyModel) =
    (:fa_energy_roots, :∂LW_n∂T)
ClimaLand.auxiliary_types(model::AbstractCanopyEnergyModel{FT}) where {FT} =
    (FT, FT)
ClimaLand.auxiliary_domain_names(model::AbstractCanopyEnergyModel) =
    (:surface, :surface)

"""
    PrescribedCanopyTempModel{FT} <: AbstractCanopyEnergyModel{FT}

A model for the energy of the canopy which assumes the canopy temperature
is the same as the atmosphere temperature prescribed in the
`PrescribedAtmos` struct.

No equation for the energy of the canopy is solved.
"""
struct PrescribedCanopyTempModel{FT} <: AbstractCanopyEnergyModel{FT} end

"""
    canopy_temperature(model::PrescribedCanopyTempModel, canopy, Y, p)

Returns the canopy temperature under the `PrescribedCanopyTemp` model,
where the canopy temperature is assumed to be the same as the atmosphere
temperature.
"""
function canopy_temperature(model::PrescribedCanopyTempModel, canopy, Y, p)
    p.drivers.T
end

## Prognostic Canopy Temperature
"""
    BigLeafEnergyParameters{FT <: AbstractFloat}

$(DocStringExtensions.FIELDS)

"""
struct BigLeafEnergyParameters{FT <: AbstractFloat}
    "Specific heat per emitting area [J/m^2/K]"
    ac_canopy::FT
    "Relaxation time of the temperature of an absent canopy [s]"
    absent_canopy_relaxation_time::FT
end

Base.eltype(::BigLeafEnergyParameters{FT}) where {FT} = FT

"""
    BigLeafEnergyParameters{FT}(;
        ac_canopy = FT(2e3),
        absent_canopy_relaxation_time = FT(3600),
    ) where {FT}

Construct `BigLeafEnergyParameters` with the defaults `ac_canopy = 2e3` and
`absent_canopy_relaxation_time = 3600`.
"""
function BigLeafEnergyParameters{FT}(;
    ac_canopy = FT(2e3),
    absent_canopy_relaxation_time = FT(3600),
) where {FT}
    return BigLeafEnergyParameters{FT}(ac_canopy, absent_canopy_relaxation_time)
end

"""
    BigLeafEnergyParameters(
        toml_dict::CP.ParamDict;
        ac_canopy = toml_dict["ac_canopy"],
        absent_canopy_relaxation_time =
            toml_dict["absent_canopy_relaxation_time"],
    )

Construct `BigLeafEnergyParameters` from a TOML dict.
"""
function BigLeafEnergyParameters(
    toml_dict::CP.ParamDict;
    ac_canopy = toml_dict["ac_canopy"],
    absent_canopy_relaxation_time = toml_dict["absent_canopy_relaxation_time"],
)
    FT = CP.float_type(toml_dict)
    return BigLeafEnergyParameters{FT}(ac_canopy, absent_canopy_relaxation_time)
end


"""
    BigLeafEnergyModel{FT} <: AbstractCanopyEnergyModel{FT}
"""
struct BigLeafEnergyModel{FT, BEP <: BigLeafEnergyParameters{FT}} <:
       AbstractCanopyEnergyModel{FT}
    parameters::BEP
end

function BigLeafEnergyModel{FT}(
    parameters::BigLeafEnergyParameters{FT},
) where {FT <: AbstractFloat}
    return BigLeafEnergyModel{eltype(parameters), typeof(parameters)}(
        parameters,
    )
end

ClimaLand.prognostic_vars(model::BigLeafEnergyModel) = (:T,)
ClimaLand.prognostic_types(model::BigLeafEnergyModel{FT}) where {FT} = (FT,)
ClimaLand.prognostic_domain_names(model::BigLeafEnergyModel) = (:surface,)

"""
    canopy_temperature(model::BigLeafEnergyModel, canopy, Y, p)

Returns the canopy temperature under the `BigLeafEnergyModel` model,
where the canopy temperature is modeled prognostically.
"""
canopy_temperature(model::BigLeafEnergyModel, canopy, Y, p) = Y.canopy.energy.T

function make_update_implicit_boundary_fluxes(
    model::BigLeafEnergyModel{FT},
    canopy,
) where {FT}
    function update_implicit_boundary_fluxes!(p, Y, t)
        bc = canopy.boundary_conditions
        radiation = bc.radiation
        atmos = bc.atmos
        ground = bc.ground
        canopy_tf = p.canopy.turbulent_fluxes

        # Compute transpiration, SHF, LHF
        ClimaLand.turbulent_fluxes!(canopy_tf, atmos, canopy, Y, p, t)
        zero_canopy_fluxes_without_plants!(canopy_tf, p)
        update_flux_temperature_derivatives!(
            canopy_tf,
            canopy.interception,
            canopy,
            Y,
            p,
            t,
        )
        update_interception_evaporation!(p, Y, canopy.interception, canopy)
        # Update the canopy radiation
        canopy_radiant_energy_fluxes!(
            p,
            ground,
            canopy,
            radiation,
            canopy.earth_param_set,
            Y,
            t,
        )
    end
    return update_implicit_boundary_fluxes!
end

function make_compute_imp_tendency(
    model::BigLeafEnergyModel{FT},
    canopy,
) where {FT}
    function compute_imp_tendency!(dY, Y, p, t)
        area_index = p.canopy.biomass.area_index
        (; ac_canopy, absent_canopy_relaxation_time) = model.parameters
        # Energy Equation:
        # (ρc_canopy h_canopy AI) ∂T∂t = -∑F
        # or( ac_canopy AI)∂T∂t = -∑F
        # where AI = LAI + SAI is the plant area index: leaves and stems
        # share the canopy temperature and both store heat.
        # where ∑F = F_sfc - F_bot, and both F_sfc and F_bot are per
        # unit area ground [W/m^2].
        # Because they are per unit area ground, we need the factor of
        # area index on the LHF, as ac_canopy [J/m^2/K]
        # is per unit area plant.

        e_flux_intercepted = interception_energy_flux(
            p,
            canopy.interception,
            canopy.earth_param_set,
        )
        # d(energy.T) = - net_energy_flux / specific_heat_capacity
        # An absent canopy (plants_present) has no plant area and stores no
        # heat; its temperature relaxes to the air temperature, so that a
        # regrowing canopy starts near it
        @. dY.canopy.energy.T = ifelse(
            plants_present(area_index.leaf, area_index.stem),
            -(
                -p.canopy.radiative_transfer.LW_n -
                p.canopy.radiative_transfer.SW_n +
                p.canopy.turbulent_fluxes.shf +
                p.canopy.turbulent_fluxes.lhf -
                p.canopy.energy.fa_energy_roots - e_flux_intercepted
            ) /
            (ac_canopy * max(area_index.leaf + area_index.stem, eps(FT))),
            (p.drivers.T - Y.canopy.energy.T) / absent_canopy_relaxation_time,
        )
    end
    return compute_imp_tendency!
end

"""
    root_energy_flux_per_ground_area!(
        fa_energy::ClimaCore.Fields.Field,
        ground::PrescribedGroundConditions{FT},
        model::AbstractCanopyEnergyModel{FT},
        canopy,
        Y::ClimaCore.Fields.FieldVector,
        p::NamedTuple,
        t,
    ) where {FT}


A method which updates the ClimaCore.Fields.Field `fa_energy` in place
with  the energy flux associated with the root-soil
water flux for the `CanopyModel` run in standalone mode,
with a `PrescribedGroundConditions`.This value is ignored and set to zero
in this case.

Background information: This energy
flux is not typically included in land surface
models. We account for it when the soil model is prognostic because
the soil model includes the energy in the soil water in its energy
balance; therefore, in order to conserve energy, the canopy model
must account for it as well.
"""
function root_energy_flux_per_ground_area!(
    fa_energy::ClimaCore.Fields.Field,
    ground::PrescribedGroundConditions{FT},
    model::AbstractCanopyEnergyModel{FT},
    canopy,
    Y::ClimaCore.Fields.FieldVector,
    p::NamedTuple,
    t,
) where {FT}
    fa_energy .= FT(0)
end

function ClimaLand.make_compute_jacobian(
    model::BigLeafEnergyModel{FT},
    canopy,
) where {FT}
    function compute_jacobian!(
        jacobian::MatrixFields.FieldMatrixWithSolver,
        Y,
        p,
        dtγ,
        t,
    )
        (; matrix) = jacobian

        # The derivative of the residual with respect to the prognostic variable
        ∂Tres∂T = matrix[@name(canopy.energy.T), @name(canopy.energy.T)]
        ∂lhf∂T = p.canopy.turbulent_fluxes.∂lhf∂T
        ∂shf∂T = p.canopy.turbulent_fluxes.∂shf∂T
        ∂LW_n∂T = p.canopy.energy.∂LW_n∂T
        ϵ_c = p.canopy.radiative_transfer.ϵ
        area_index = p.canopy.biomass.area_index
        (; ac_canopy, absent_canopy_relaxation_time) = model.parameters
        earth_param_set = canopy.earth_param_set
        _σ = LP.Stefan(earth_param_set)
        @. ∂LW_n∂T = -2 * 4 * _σ * ϵ_c * Y.canopy.energy.T^3 # ≈ ϵ_ground = 1
        @. ∂Tres∂T =
            float(dtγ) * MatrixFields.DiagonalMatrixRow(
                ifelse(
                    plants_present(area_index.leaf, area_index.stem),
                    (∂LW_n∂T - ∂shf∂T - ∂lhf∂T) / (
                        ac_canopy *
                        max(area_index.leaf + area_index.stem, eps(FT))
                    ),
                    -1 / absent_canopy_relaxation_time,
                ),
            ) - (I,)
    end
    return compute_jacobian!
end

"""
    ClimaLand.total_energy_per_area!(
        surface_field,
        model::BigLeafEnergyModel,
        canopy,
        Y,
        p,
        t,
)

A function which updates `surface_field` in place with the value of
the big leaf model's energy.

Note that this assumes that there is at most a single canopy and stem
component, and that the area index for them refers to the integrated
area index (in height) - not the value per layer.
"""
function ClimaLand.total_energy_per_area!(
    surface_field,
    model::BigLeafEnergyModel,
    canopy,
    Y,
    p,
    t,
)
    area_index = p.canopy.biomass.area_index
    @. surface_field .=
        model.parameters.ac_canopy *
        (area_index.leaf + area_index.stem) *
        Y.canopy.energy.T
    return nothing
end

"""
    ClimaLand.total_energy_per_area!(
        surface_field,
        model::AbstractCanopyEnergyModel,
        Y,
        p,
        t,
)

A default function which errors for generic energy models for the
canopy.

Note that we only support two models for canopy energy. The `BigLeafEnergyModel` has a special method for this, and the other has the temperature
prescribed and does not conserve energy.
"""
function ClimaLand.total_energy_per_area!(
    surface_field,
    model::AbstractCanopyEnergyModel,
    Y,
    p,
    t,
)
    @error("This method has not been implemented.")
end
