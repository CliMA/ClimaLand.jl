export SIFParameters, Lee2015SIFModel

abstract type AbstractSIFModel{FT} <: AbstractCanopyComponent{FT} end

"""
    SIFParameters{FT<:AbstractFloat}

The required parameters for the SIF parameterisation 
Lee et al, 2015. Global Change Biology 21, 3469-3477, doi:10.1111/gcb.12948.
$(DocStringExtensions.FIELDS)
"""
@kwdef struct SIFParameters{FT <: AbstractFloat}
    "The rate coefficient for florescence, unitless"
    kf::FT
    "Parameter used to compute the rate coefficient for heat loss in dark-adapted conditions, Tol et al. 2014, unitless"
    kd_p1::FT
    "Parameter used to compute the rate coefficient for heat loss in dark-adapted conditions, Tol et al. 2014, unitless"
    kd_p2::FT
    "Parameter used to compute the rate coefficient for heat loss in dark-adapted conditions, Tol et al. 2014, unitless"
    min_kd::FT
    "Parameter used to compute the rate coefficient for heat loss in light-adapted conditions, Lee et al 2013 (unitless)"
    kn_p1::FT
    "Parameter used to compute the rate coefficient for heat loss in light-adapted conditions, Lee et al 2013 (unitless)"
    kn_p2::FT
    "Rate coefficient for photochemical quenching"
    kp::FT
    "Slope of line relating leaf-level fluorescence to spectrometer-observed fluorescence as a function of Vcmax 25 (leaf level). Lee et al 2015."
    kappa_p1::FT
    "Intercept of line relating leaf-level fluorescence to spectrometer-observed fluorescence as a function of Vcmax 25 (leaf level).  Lee et al 2015."
    kappa_p2::FT
end

Base.eltype(::SIFParameters{FT}) where {FT} = FT

"""
    Lee2015SIFModel{FT, SP <: SIFParameters{FT}} <: AbstractSIFModel{FT}

`Lee2015SIFModel` struct containing the parameters needed to compute
the SIF parameterization described in:
Lee et al, 2015. Global Change Biology 21, 3469-3477, doi:10.1111/gcb.12948.
"""
struct Lee2015SIFModel{FT, SP <: SIFParameters{FT}} <: AbstractSIFModel{FT}
    parameters::SP
end

ClimaLand.name(model::AbstractSIFModel) = :sif
ClimaLand.auxiliary_vars(model::Lee2015SIFModel) = (:SIF,)
ClimaLand.auxiliary_types(model::Lee2015SIFModel{FT}) where {FT} = (FT,)
ClimaLand.auxiliary_domain_names(::Lee2015SIFModel) = (:surface,)

Base.broadcastable(m::SIFParameters) = tuple(m)

"""
    update_SIF!(p, Y, sif_model::Lee2015SIFModel, photosynthesis_model::PModel, canopy)

Updates observed SIF at 755 nm in W/m^2 assuming photosynthesis is modelled using the Pmodel.

Computes a weighted sum of SIF from C4 and C3 plants using the C3 fraction per grid cell.

Lee et al, 2015. Global Change Biology 21, 3469-3477, doi:10.1111/gcb.12948
"""
function update_SIF!(
    p,
    Y,
    sif_model::Lee2015SIFModel,
    photosynthesis_model::PModel,
    canopy,
)
    SIF = p.canopy.sif.SIF
    earth_param_set = canopy.earth_param_set

    # Compute APAR
    f_abs_par = leaf_fAPAR(p, canopy.radiative_transfer) # PAR absorbed by leaves
    par_d = p.canopy.radiative_transfer.par_d
    (; λ_γ_PAR,) = canopy.radiative_transfer.parameters
    c = LP.light_speed(earth_param_set)
    planck_h = LP.planck_constant(earth_param_set)
    N_a = LP.avogadro_constant(earth_param_set)
    APAR_canopy_moles = @. lazy(
        compute_APAR_canopy_moles(f_abs_par, par_d, λ_γ_PAR, c, planck_h, N_a),
    )
    T_canopy = canopy_temperature(canopy.energy, canopy, Y, p)
    T_freeze = LP.T_freeze(earth_param_set)
    sif_parameters = sif_model.parameters

    Vcmax25_c3 = Y.canopy.photosynthesis.acclimated.Vcmax25_c3
    Vcmax25_c4 = Y.canopy.photosynthesis.acclimated.Vcmax25_c4
    Jmax25_c3 = Y.canopy.photosynthesis.acclimated.Jmax25_c3
    Jmax25_c4 = Y.canopy.photosynthesis.acclimated.Jmax25_c4
    LAI = p.canopy.biomass.area_index.leaf
    fraction_c3 = get_fractional_c3(p, canopy)
    @. SIF = compute_SIF_at_a_point_pmodel(
        APAR_canopy_moles,
        T_canopy,
        Vcmax25_c3,
        Vcmax25_c4,
        Jmax25_c3,
        Jmax25_c4,
        LAI,
        fraction_c3,
        T_freeze,
        sif_parameters,
        photosynthesis_model.parameters,
        photosynthesis_model.constants,
        Y.canopy.photosynthesis.T_growth,
    )
end

"""
    update_SIF!(p, Y, sif_model::Lee2015SIFModel, photosynthesis_model::FarquharModel, canopy)

Updates observed SIF at 755 nm in W/m^2 assuming photosynthesis is modelled using the FarquharModel.

Lee et al, 2015. Global Change Biology 21, 3469-3477, doi:10.1111/gcb.12948
"""
function update_SIF!(
    p,
    Y,
    sif_model::Lee2015SIFModel,
    photosynthesis_model::FarquharModel,
    canopy,
)
    SIF = p.canopy.sif.SIF
    earth_param_set = canopy.earth_param_set

    f_abs_par = leaf_fAPAR(p, canopy.radiative_transfer) # PAR absorbed by leaves
    par_d = p.canopy.radiative_transfer.par_d
    (; λ_γ_PAR,) = canopy.radiative_transfer.parameters
    c = LP.light_speed(earth_param_set)
    planck_h = LP.planck_constant(earth_param_set)
    R = LP.gas_constant(earth_param_set)
    N_a = LP.avogadro_constant(earth_param_set)
    APAR_canopy_moles = @. lazy(
        compute_APAR_canopy_moles(f_abs_par, par_d, λ_γ_PAR, c, planck_h, N_a),
    )
    T_canopy = canopy_temperature(canopy.energy, canopy, Y, p)
    T_freeze = LP.T_freeze(earth_param_set)
    sif_parameters = sif_model.parameters

    # Canopy-mean leaf capacity, as in the photosynthesis update
    Vcmax25_leaf = get_Vcmax25_leaf(Y, p, photosynthesis_model, canopy)
    LAI = p.canopy.biomass.area_index.leaf

    @. SIF = compute_SIF_at_a_point_farquhar(
        APAR_canopy_moles,
        T_canopy,
        Vcmax25_leaf,
        LAI,
        T_freeze,
        R,
        sif_parameters,
        photosynthesis_model.parameters,
    )
end

"""
    compute_SIF_at_a_point_farquhar(
        APAR_canopy_moles::FT,
        Tc::FT,
        Vcmax25_leaf::FT,
        LAI::FT,
        T_freeze::FT,
        R::FT,
       sif_parameters::SIFParameters{FT},
       photo_parameters::FarquharParameters{FT},
    ) where {FT}
    
Computes the Solar Induced Fluorescence (SIF) at 755 nm in W/m^2 using the Lee et al. 2015 model,
assuming photosynthesis is computed using the Farquhar model. The material differences between
the `_farquhar` and `_pmodel` implementations are that (1) for Farquhar, Vcmax25 leaf is prescribed,
whereas for the Pmodel, Vcmax25 for the canopy is known, and (2) the PModel implementation allows
for fractional C3 coverage in a grid cell, whereas the Farquhar parameterization only computes assuming
a single PFT is present and hence does not need to know a fractional C3/C4 value.

This takes as parameters `APAR` for the canopy (absorbed photosynthetically active radiation, mol/m^2/s), `Tc`
(canopy temperature, K), `Vcmax25` for the leaf, (maximum carboxylation rate at 25 °C, mol/m^2/s), `LAI`, leaf area
index, and various parameters: `T_freeze`  and `R`,  `sif_parameters`, and `photo_parameters`.
"""
function compute_SIF_at_a_point_farquhar(
    APAR_canopy_moles::FT,
    Tc::FT,
    Vcmax25_leaf::FT,
    LAI::FT,
    T_freeze::FT,
    R::FT,
    sif_parameters::SIFParameters{FT},
    photo_parameters::FarquharParameters{FT},
) where {FT}
    APAR_leaf_moles = APAR_canopy_moles/max(LAI, eps(FT))
    (; θj, ϕ, ΔHJmax, To) = photo_parameters
    # In the Farquhar model we have implemented, Jmax is proportional to Vcmax at the leaf level and should never be zero in vegetated areas.
    Jmax = max_electron_transport_farquhar(Vcmax25_leaf, ΔHJmax, Tc, To, R)
    J_over_Jmax = electron_transport_farquhar(APAR_leaf_moles, Jmax, θj, ϕ)/Jmax
    return sif_755_lee_model(
        sif_parameters,
        J_over_Jmax,
        Vcmax25_leaf,
        APAR_canopy_moles,
        Tc,
        T_freeze,
    )
end

"""
    compute_SIF_at_a_point_pmodel(
        APAR_canopy_moles::FT,
        Tc::FT,
        Vcmax25_c3::FT,
        Vcmax25_c4::FT,
        Jmax25_c3::FT,
        Jmax25_c4::FT,
        LAI::FT,
        fraction_c3::FT,
        T_freeze::FT,
        sif_parameters::SIFParameters{FT},
        pmodel_parameters::PModelParameters{FT},
        pmodel_constants::PModelConstants{FT},
        T_growth::FT = Tc,
    ) where {FT}
    
Computes the Solar Induced Fluorescence (SIF) at 755 nm in W/m^2 using the Lee et al. 2015 model,
assuming photosynthesis is computed using the Pmodel. The material differences between
the `_farquhar` and `_pmodel` implementations are that (1) for Farquhar, Vcmax25 leaf is prescribed,
whereas for the Pmodel, Vcmax25 for the canopy is known, and (2) the PModel implementation allows
for fractional C3 coverage in a grid cell, whereas the Farquhar parameterization only computes assuming
a single PFT is present and hence does not need to know a fractional C3/C4 value.

This takes as parameters `APAR` for the canopy (absorbed photosynthetically active radiation, mol/m^2/s), `Tc`
(canopy temperature, K), `Vcmax25` and `Jmax25` for c3 and c4 plants (canopy level),`LAI`, leaf area
index, the C3 fraction of the grid cell, and various parameters: `T_freeze`  and `R`,  `sif_parameters`, `photo_parameters`,
`photo_constants`. `T_growth` is the growth temperature (K) of the Kattge & Knorr (2007) entropy
term (see `compute_optimal_capacities`).
"""
function compute_SIF_at_a_point_pmodel(
    APAR_canopy_moles::FT,
    Tc::FT,
    Vcmax25_c3::FT,
    Vcmax25_c4::FT,
    Jmax25_c3::FT,
    Jmax25_c4::FT,
    LAI::FT,
    fraction_c3::FT,
    T_freeze::FT,
    sif_parameters::SIFParameters{FT},
    pmodel_parameters::PModelParameters{FT},
    pmodel_constants::PModelConstants{FT},
    T_growth::FT = Tc,
) where {FT}

    ϕ0_c3 = c3_intrinsic_quantum_yield(Tc, pmodel_parameters)
    ϕ0_c4 = c4_intrinsic_quantum_yield(Tc, pmodel_parameters)
    inst_temp_scaling_Jmax_factor = inst_temp_scaling(
        Tc,
        T_growth,
        pmodel_constants.To,
        pmodel_constants.Ha_Jmax,
        pmodel_constants.Hd_Jmax,
        pmodel_constants.aS_Jmax,
        pmodel_constants.bS_Jmax,
        pmodel_constants.R,
    )
    # The following Jmax and Vcmax are canopy level
    Jmax_c3 = Jmax25_c3 * inst_temp_scaling_Jmax_factor
    Jmax_c4 = Jmax25_c4 * inst_temp_scaling_Jmax_factor
    # If Jmax = 0, J/Jmax = 1. If APAR = 0, Jmax is also zero
    # and this would return 1
    x_c3 = max(4 * ϕ0_c3 * APAR_canopy_moles, eps(FT))
    x_c4 = max(4 * ϕ0_c4 * APAR_canopy_moles, eps(FT))
    J_over_Jmax_c3 = 1/sqrt(1+(Jmax_c3/x_c3)^2)
    J_over_Jmax_c4 = 1/sqrt(1+(Jmax_c4/x_c4)^2)
    # Lee et al 2015 formula uses leaf level Vcmax25
    Vcmax25_leaf_c4 = Vcmax25_c4/max(LAI, eps(FT))
    Vcmax25_leaf_c3 = Vcmax25_c3/max(LAI, eps(FT))
    SIF_755_c3 = sif_755_lee_model(
        sif_parameters,
        J_over_Jmax_c3,
        Vcmax25_leaf_c3,
        APAR_canopy_moles,
        Tc,
        T_freeze,
    )
    SIF_755_c4 = sif_755_lee_model(
        sif_parameters,
        J_over_Jmax_c4,
        Vcmax25_leaf_c4,
        APAR_canopy_moles,
        Tc,
        T_freeze,
    )
    return SIF_755_c3*fraction_c3+(1-fraction_c3)*SIF_755_c4
end

"""
    sif_755_lee_model(
        sif_parameters,
        J_over_Jmax::FT,
        Vcmax25_leaf::FT,
        APAR_canopy_moles::FT,
        Tc::FT,
        T_freeze::FT,
        ) where {FT}

Computes SIFT at 755nm according to the Lee et al 2015 paper. This employs
a fit function to convert Vcmax25 at the leaf level to SIF at 755nm at canopy
level.
"""
function sif_755_lee_model(
    sif_parameters,
    J_over_Jmax::FT,
    Vcmax25_leaf::FT,
    APAR_canopy_moles::FT,
    Tc::FT,
    T_freeze::FT,
) where {FT}
    (; kf, kd_p1, kd_p2, min_kd, kn_p1, kn_p2, kp, kappa_p1, kappa_p2) =
        sif_parameters
    kd = max(kd_p1 * (Tc - T_freeze) + kd_p2, min_kd)

    x = 1 - J_over_Jmax
    kn = (kn_p1 * x - kn_p2) * x
    ϕp0 = kp / max(kf + kp + kd, eps(FT))
    ϕp = J_over_Jmax * ϕp0
    ϕf = kf / max(kf + kd + kn, eps(FT)) * (1 - ϕp)
    κ = kappa_p1 * Vcmax25_leaf * FT(1e6) + kappa_p2 # formula expects Vcmax25 in μmol/m^2/s
    SIF_755 = APAR_canopy_moles * ϕf / max(κ, eps(FT))
    return SIF_755
end
