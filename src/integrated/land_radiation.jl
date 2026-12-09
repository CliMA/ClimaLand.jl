"""
    set_eff_land_radiation_properties!(p, earth_param_set)

Set the effective land broadband albedo `p.α_sfc`, emissivity `p.ϵ_sfc`, and
corresponding blackbody temperature `p.T_sfc` in place from downwelling and
upwelling SW and upwelling LW radiation. When downwelling SW is zero or
negligible (`SW_d <= eps(FT)`), evaluate `p.α_sfc` from the PAR and NIR
canopy/ground reflectance factors under the 50/50 spectral partition so that the
surface albedo does not collapse to zero at night.
"""
function set_eff_land_radiation_properties!(p, earth_param_set)
    # Effective (radiative) land properties
    _σ = LP.Stefan(earth_param_set)
    FT = typeof(_σ)
    _half = FT(0.5)
    _eps = eps(FT)
    f_refl_par = p.canopy.radiative_transfer.par.refl
    f_refl_nir = p.canopy.radiative_transfer.nir.refl
    # Fall back to mean PAR/NIR reflectance when SW_d == 0 so nighttime steps do
    # not leave α_sfc = 0 for the first sunlit atmospheric radiation call.
    @. p.α_sfc = ifelse(
        p.drivers.SW_d > _eps,
        p.SW_u / max(p.drivers.SW_d, _eps),
        _half * (f_refl_par + f_refl_nir),
    )
    @. p.ϵ_sfc = 1
    @. p.T_sfc = (p.LW_u / (p.ϵ_sfc * _σ))^(1 / 4)
end


"""
    Canopy.canopy_radiant_energy_fluxes!(p::NamedTuple,
                                         s::PrognosticGroundConditions,
                                         canopy,
                                         radiation::PrescribedRadiativeFluxes,
                                         earth_param_set::PSE,
                                         Y::ClimaCore.Fields.FieldVector,
                                         t,
                                        ) where {PSE}

In standalone mode, this function computes and stores the net
long and short wave radition, in W/m^2,
absorbed by the canopy.

In integrated mode, we have already computed those quantities in
`lsm_radiant_energy_fluxes!`, so this method does nothing additional.

LW and SW net radiation are stored in `p.canopy.radiative_transfer.LW_n`
and `p.canopy.radiative_transfer.SW_n`.
"""
function Canopy.canopy_radiant_energy_fluxes!(
    p::NamedTuple,
    s::PrognosticGroundConditions,
    canopy,
    radiation::AbstractRadiativeDrivers,
    earth_param_set::PSE,
    Y::ClimaCore.Fields.FieldVector,
    t,
) where {PSE}
    nothing
end

"""
    Canopy.ground_albedo_PAR(
        prognostic_land_components::Val{(:canopy, :soil, :soilco2)},
        ground,
        Y,
        p,
        t,
    )

A method of Canopy.Canopy.ground_albedo_PAR for a prognostic soil.
"""
function Canopy.ground_albedo_PAR(
    prognostic_land_components::Val{(:canopy, :soil, :soilco2)},
    ground,
    Y,
    p,
    t,
)
    return p.soil.PAR_albedo
end

"""
    Canopy.ground_albedo_NIR(
        prognostic_land_components::Val{(:canopy, :soil, :soilco2)},
        ground,
        Y,
        p,
        t,
    )

A method of Canopy.ground_albedo_NIR for a prognostic soil.
"""
function Canopy.ground_albedo_NIR(
    prognostic_land_components::Val{(:canopy, :soil, :soilco2)},
    ground,
    Y,
    p,
    t,
)
    return p.soil.NIR_albedo
end

"""
    Canopy.ground_albedo_PAR(
        prognostic_land_components::Union{
            Val{(:canopy, :snow, :soil, :soilco2)},
            Val{(:canopy, :snow, :soil)},
            Val{(:canopy, :lake, :snow, :soil, :soilco2)},
            Val{(:canopy, :lake, :snow, :soil)},
            },
        ground,
        Y,
        p,
        t,
    )

A method of Canopy.ground_albedo_NIR for a prognostic soil/snow. This function is called in
the Canopy update_aux! function.
"""
function Canopy.ground_albedo_PAR(
    prognostic_land_components::Union{
        Val{(:canopy, :snow, :soil, :soilco2)},
        Val{(:canopy, :snow, :soil)},
        Val{(:canopy, :lake, :snow, :soil, :soilco2)},
        Val{(:canopy, :lake, :snow, :soil)},
    },
    ground,
    Y,
    p,
    t,
)
    return p.α_ground.PAR
end

"""
    Canopy.ground_albedo_NIR(
        prognostic_land_components::Union{
            Val{(:canopy, :snow, :soil, :soilco2)},
            Val{(:canopy, :snow, :soil)},
            Val{(:canopy, :lake, :snow, :soil, :soilco2)},
            Val{(:canopy, :lake, :snow, :soil)},
            },
        ground,
        Y,
        p,
        t,
    )

A method of Canopy.ground_albedo_NIR for a prognostic soil/snow. This function is called in
the Canopy update_aux! function.
"""
function Canopy.ground_albedo_NIR(
    prognostic_land_components::Union{
        Val{(:canopy, :snow, :soil, :soilco2)},
        Val{(:canopy, :snow, :soil)},
        Val{(:canopy, :lake, :snow, :soil, :soilco2)},
        Val{(:canopy, :lake, :snow, :soil)},
    },
    ground,
    Y,
    p,
    t,
)
    return p.α_ground.NIR
end
