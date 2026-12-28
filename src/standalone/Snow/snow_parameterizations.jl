export specific_heat_capacity,
    snow_thermal_conductivity,
    snow_bulk_temperature,
    liquid_mass_fraction,
    maximum_liquid_mass_fraction,
    runoff_timescale,
    compute_water_runoff,
    energy_from_q_l_and_swe,
    energy_from_T_and_swe,
    update_snow_cover_fraction!,
    phase_change_flux,
    update_snow_albedo!,
    spectral_albedo_contrast,
    snow_albedo_par,
    snow_albedo_nir,
    minimum_snow_albedo

"""
    update_snow_albedo!(α, m::ConstantAlbedoModel, Y, p, t, earth_param_set)

Updates the snow albedo `α` in place with the current albedo,
according to the ConstantAlbedoModel.
"""
function update_snow_albedo!(
    α,
    m::ConstantAlbedoModel,
    Y,
    p,
    t,
    earth_param_set,
)
    @. α = m.α
end

"""
    spectral_albedo_contrast(m::AbstractAlbedoModel)

Return the relative contrast `δ_sp` between the PAR and NIR snow albedo of
the albedo model `m`. It is zero unless `m` is a
[`ZenithAngleAlbedoModel`](@ref).

See also [`snow_albedo_par`](@ref) and [`snow_albedo_nir`](@ref).
"""
spectral_albedo_contrast(::AbstractAlbedoModel{FT}) where {FT} = zero(FT)
spectral_albedo_contrast(m::ZenithAngleAlbedoModel) = m.δ_sp

"""
    snow_albedo_par(α_snow, δ_sp)

Return the snow albedo in the PAR band, `min((1 + δ_sp) α_snow, 1)`, given
the broadband snow albedo `α_snow ∈ [0, 1]` and the spectral contrast
`δ_sp ∈ [0, 1]`.

See also [`snow_albedo_nir`](@ref).
"""
@inline snow_albedo_par(α_snow, δ_sp) = min((1 + δ_sp) * α_snow, one(α_snow))

"""
    snow_albedo_nir(α_snow, δ_sp)

Return the snow albedo in the NIR band,
`2 α_snow - snow_albedo_par(α_snow, δ_sp)`, so that `α_snow` is the mean of
the PAR and NIR albedos: the broadband albedo for equal downwelling PAR and
NIR fluxes.
"""
@inline snow_albedo_nir(α_snow, δ_sp) =
    2 * α_snow - snow_albedo_par(α_snow, δ_sp)

"""
    minimum_snow_albedo(T_snow, α_0, α_0_warm, ΔT, T_freeze)

Return the minimum snow albedo of the [`ZenithAngleAlbedoModel`](@ref) at
the bulk snow temperature `T_snow` [K]. It is `α_0` for
`T_snow ≤ T_freeze - ΔT` and `α_0_warm` for `T_snow ≥ T_freeze`, with a C¹
cubic Hermite smoothstep interpolation in between:

    s = clamp(1 - (T_freeze - T_snow) / ΔT, 0, 1),
    α_0,eff = α_0 + (α_0_warm - α_0) s² (3 - 2s).

Called from [`update_snow_albedo!`](@ref).
"""
@inline function minimum_snow_albedo(T_snow, α_0, α_0_warm, ΔT, T_freeze)
    x = 1 - (T_freeze - T_snow) / ΔT
    s = clamp(x, zero(x), one(x))
    # Cubic Hermite smoothstep: unique degree-3 polynomial g(s) = 3s² - 2s³
    # with g(0) = 0, g(1) = 1, and g'(0) = g'(1) = 0 for a C¹ transition.
    return α_0 + (α_0_warm - α_0) * s^2 * (3 - 2 * s)
end

"""
    update_snow_albedo!(α, m::ZenithAngleAlbedoModel, Y, p, t, earth_param_set)

Updates the snow albedo `α` in place with the current albedo,
according to the ZenithAngleAlbedoModel.
"""
function update_snow_albedo!(
    α,
    m::ZenithAngleAlbedoModel,
    Y,
    p,
    t,
    earth_param_set,
)
    FT = eltype(earth_param_set)
    _ρ_liq = LP.ρ_cloud_liq(earth_param_set)
    _T_freeze = LP.T_freeze(earth_param_set)
    # Temperature and density darken complementary regimes: under
    # MinimumDensityModel (x0 = ρ_min / ρ_liq), the density factor stays 1
    # when q_l == 0 and darkens wet snow (q_l > 0) or compacted snow under
    # NeuralDepthModel. The bulk-temperature ramp darkens dry, near-melting
    # snow across [T_freeze - ΔT, T_freeze].
    @. α =
        min(1 - m.β * (p.snow.ρ_snow / _ρ_liq - m.x0), 1) * (
            minimum_snow_albedo(p.snow.T, m.α_0, m.α_0_warm, m.ΔT, _T_freeze) +
            m.Δα * exp(-m.k * max(p.drivers.cosθs, eps(FT)))
        )
    @. α = max(min(α, 1), 0)
end

"""
    update_snow_cover_fraction!(x::FT; z0 = FT(1e-1), β_scf = FT(2))::FT where {FT}

Returns the snow cover fraction from ground-area snow depth `z`, from
Wu, Tongwen, and Guoxiong Wu. "An empirical formula to compute
snow cover fraction in GCMs." Advances in Atmospheric Sciences
21 (2004): 529-535.
"""
function update_snow_cover_fraction!(
    p,
    m::WuWuSnowCoverFractionModel,
    Y,
    t,
    earth_param_set,
    prognostic_land_components,
)
    scf = p.snow.snow_cover_fraction
    z = p.snow.z_snow #ground-area snow depth in this case
    @. scf = min(m.β_scf * (z / m.z0) / (z / m.z0 + 1), 1)
    maximum_snow_cover_fraction!(p, Val(prognostic_land_components))
end

"""
    maximum_snow_cover_fraction!(p, prognostic_land_components)

Default method that clips `p.snow.snow_cover_fraction` against any
upper bound implied by the set of prognostic land components; the
fallback does nothing.

Currently, this only acts when an inland water (lake) component is
present in an integrated `LandModel`, in which case the snow cover
fraction is restricted to the non-lake area.
"""
maximum_snow_cover_fraction!(p, plc_val) = nothing

"""
    surface_albedo(model::SnowModel, Y, p)

A helper function which computes and returns the snow albedo.
"""
function ClimaLand.surface_albedo(model::SnowModel, Y, p)
    return p.snow.α_snow
end

"""
    surface_emissivity(model::SnowModel, Y, p)

A helper function which computes and returns the snow emissivity.
"""
function ClimaLand.surface_emissivity(model::SnowModel, _...)
    return model.parameters.ϵ_snow
end

"""
    ClimaLand.component_temperature(model::SnowModel, Y, p)

a helper function which returns the surface temperature for the snow
model, which is stored in the aux state.
"""
function ClimaLand.component_temperature(model::SnowModel, Y, p)
    return p.snow.turbulent_fluxes.T_sfc
end

"""
    ClimaLand.get_∂T_sfc∂T_function(model::SnowModel, Y, p)
    ClimaLand.get_∂q_sfc∂T_function(model::SnowModel, Y, p)

Return `nothing`: `p.snow.turbulent_fluxes` stores no derivatives of the
fluxes with respect to the snow temperature, so
`ClimaLand.turbulent_fluxes_from_output` omits them and the surface density
extrapolation they need.
"""
ClimaLand.get_∂T_sfc∂T_function(model::SnowModel, Y, p) = nothing
ClimaLand.get_∂q_sfc∂T_function(model::SnowModel, Y, p) = nothing

"""
    ClimaLand.component_specific_humidity(
        model::SnowModel,
        Y,
        p,
        forcing = (;
            h_atmos = model.boundary_conditions.atmos.h,
            T_atmos = p.drivers.T,
            q_atmos = p.drivers.q,
            reference = model.boundary_conditions.atmos.reference,
        ),
    )

Returns the precomputed specific humidity over snow as a weighted
fraction of the saturated specific humidity over liquid and frozen
water.

The surface air density is extrapolated from the air temperature `T_atmos`
and specific humidity `q_atmos` at the `reference` height `h_atmos` of
`forcing`, which default to the atmospheric forcing; below a canopy, the
sub-canopy forcing is passed.
"""
function ClimaLand.component_specific_humidity(
    model::SnowModel,
    Y,
    p,
    forcing = (;
        h_atmos = model.boundary_conditions.atmos.h,
        T_atmos = p.drivers.T,
        q_atmos = p.drivers.q,
        reference = model.boundary_conditions.atmos.reference,
    ),
)
    (; h_atmos, T_atmos, q_atmos, reference) = forcing
    displ = ClimaLand.surface_displacement_height(model, Y, p)
    surface_flux_params =
        LP.surface_fluxes_parameters(model.parameters.earth_param_set)
    thermo_params =
        LP.thermodynamic_parameters(model.parameters.earth_param_set)
    z_0m = model.parameters.z_0m
    Δz_eff = @. lazy(ClimaLand.compute_Δz_eff(h_atmos, z_0m, displ, reference))

    @. p.snow.q_sfc = snow_surface_specific_humidity(
        p.snow.turbulent_fluxes.T_sfc,
        p.snow.q_l,
        T_atmos,
        p.drivers.P,
        q_atmos,
        Δz_eff,
        surface_flux_params,
        thermo_params,
    )

    return p.snow.q_sfc
end

"""
    ClimaLand.surface_roughness_model(model::SnowModel, Y, p)

a helper function which returns the surface roughness model for the snow
model.
"""
function ClimaLand.surface_roughness_model(
    model::SnowModel{FT},
    Y,
    p,
) where {FT}
    return SurfaceFluxes.ConstantRoughnessParams{FT}(
        model.parameters.z_0m,
        model.parameters.z_0b,
    )
end

"""
    snow_surface_specific_humidity(T_sfc, q_l, ρ_sfc, thermo_params)
    snow_surface_specific_humidity(T_sfc, q_l, T_air, P_air, q_air, h, surface_flux_params, thermo_params)

Computes the snow surface specific humidity at a point as the average,
weighted by mass fraction, of the saturated specific humidity over ice and over
liquid at temperature `T_sfc` and surface air density `ρ_sfc`. The second
method extrapolates `ρ_sfc` from the air state at the height `h` above the
apparent sink for momentum.
"""
function snow_surface_specific_humidity(T_sfc, q_l, ρ_sfc, thermo_params)
    qsat_over_ice = Thermodynamics.q_vap_saturation(
        thermo_params,
        T_sfc,
        ρ_sfc,
        Thermodynamics.Ice(),
    )
    qsat_over_liq = Thermodynamics.q_vap_saturation(
        thermo_params,
        T_sfc,
        ρ_sfc,
        Thermodynamics.Liquid(),
    )
    return qsat_over_ice * (1 - q_l) + q_l * qsat_over_liq
end

"""
    snow_surface_humidity_and_derivative(T_sfc, q_l, ρ_sfc, thermo_params)

Return `(; q_sfc, ∂q∂T)`: the snow surface specific humidity
(`snow_surface_specific_humidity`) and its temperature derivative at surface
temperature `T_sfc`, liquid mass fraction `q_l`, and surface air density
`ρ_sfc`.
"""
function snow_surface_humidity_and_derivative(T_sfc, q_l, ρ_sfc, thermo_params)
    qsat_over_ice = Thermodynamics.q_vap_saturation(
        thermo_params,
        T_sfc,
        ρ_sfc,
        Thermodynamics.Ice(),
    )
    qsat_over_liq = Thermodynamics.q_vap_saturation(
        thermo_params,
        T_sfc,
        ρ_sfc,
        Thermodynamics.Liquid(),
    )
    q_sfc = qsat_over_ice * (1 - q_l) + q_l * qsat_over_liq
    ∂q∂T =
        Thermodynamics.∂q_vap_sat_∂T_from_L(
            thermo_params,
            qsat_over_ice,
            Thermodynamics.latent_heat_sublim(thermo_params, T_sfc),
            T_sfc,
        ) * (1 - q_l) +
        q_l * Thermodynamics.∂q_vap_sat_∂T_from_L(
            thermo_params,
            qsat_over_liq,
            Thermodynamics.latent_heat_vapor(thermo_params, T_sfc),
            T_sfc,
        )
    return (; q_sfc, ∂q∂T)
end

function snow_surface_specific_humidity(
    T_sfc,
    q_l,
    T_air,
    P_air,
    q_air,
    h,
    surface_flux_params,
    thermo_params,
)
    ρ_sfc = ClimaLand.compute_ρ_sfc(
        surface_flux_params,
        T_air,
        P_air,
        q_air,
        h,
        T_sfc,
    )
    return snow_surface_specific_humidity(T_sfc, q_l, ρ_sfc, thermo_params)
end

"""
    specific_heat_capacity(q_l::FT,
                           earth_param_set
                           ) where {FT}

Computes the specific heat capacity of the snow, neglecting
any contribution from air in the pore spaces, given
the liquid water mass fraction q_l and other parameters.
"""
function specific_heat_capacity(q_l::FT, earth_param_set) where {FT}
    q_i = 1 - q_l
    _cp_i = FT(LP.cp_i(earth_param_set))
    _cp_l = FT(LP.cp_l(earth_param_set))
    cp_s = q_l * _cp_l + q_i * _cp_i
    return cp_s
end

"""
    snow_thermal_conductivity(
        scheme::JordanSnowConductivityModel,
        ρ_snow::FT,
        earth_param_set,
    ) where {FT}

Computes the thermal conductivity, given the density
of the snow, according to Equation
5.33 from Bonan's textbook, which in turn is taken from
Jordan (1991).

We have adjusted the original equation to make the coefficients
non-dimensional by multiplying by the first by x = ρ\\_ice/ρ\\_ice
and the second by x², with ρ\\_ice in kg/m³.

When ρ\\_snow = ρ\\_ice, we recover κ\\_snow = κ\\_ice.
"""
function snow_thermal_conductivity(
    scheme::JordanSnowConductivityModel,
    ρ_snow::FT,
    earth_param_set,
) where {FT}
    κ_ice = scheme.κ_ice
    _κ_air = LP.K_therm(earth_param_set)
    _ρ_ice = LP.ρ_cloud_ice(earth_param_set)
    return _κ_air +
           (
        scheme.linear_coeff * (ρ_snow / _ρ_ice) +
        scheme.quadratic_coeff * (ρ_snow / _ρ_ice)^2
    ) * (κ_ice - _κ_air)
end

"""
    snow_thermal_conductivity(
        scheme::SturmSnowConductivityModel,
        ρ_snow::FT,
        earth_param_set,
    ) where {FT}

Computes the thermal conductivity, given the density
of the snow, according to Sturm, M., Holmgren, J., König, M., 
and Morris, K.: The thermal conductivity of seasonal snow, J. Glaciol., 43, 26–41,
https://doi.org/10.3189/S0022143000002781, 1997.

We have adjusted the original equation to make the coefficients
non-dimensional by multiplying and dividing by ρ\\_ice as appropriate.
"""
function snow_thermal_conductivity(
    scheme::SturmSnowConductivityModel,
    ρ_snow::FT,
    earth_param_set,
) where {FT}
    _ρ_ice = LP.ρ_cloud_ice(earth_param_set)

    x = min(ρ_snow / _ρ_ice, scheme.max / _ρ_ice)
    if x < scheme.threshold
        return scheme.b1 + scheme.m1 * x
    else
        return scheme.b2 + scheme.m2 * x + scheme.q2 * x^2
    end
end

"""
    diurnal_damping_depth(κ, ρ, earth_param_set)

Provides the characteristic depth for diurnal variations in temperature in snow, used in the
calculation of the surface tempearture. Formula is replicated from the Utah Energy Balance (UEB) model.
A paper describing the formula can be found at https://hess.copernicus.org/articles/18/5061/2014/.
"""
function diurnal_damping_depth(κ, ρ, earth_param_set)
    _cp_i = LP.cp_i(earth_param_set)
    _DT_ = earth_param_set.insol_params.day
    return sqrt(κ * _DT_ / (pi * _cp_i * ρ))
end

"""
    surface_temp_scaling_length(κ, ρ, z, earth_param_set)

Provides the scaling length scale for calculation of the surface temperature, which is stable
in the small-snowpack limit (it becomes (output) -> (input z) as (input z) -> 0).
We recomment inputting the z-per-ground-area (i.e. averaged over the grid by the snow cover fraction) to this function,
since 0 < z-per-ground-area <= z-per-snow-area, which means the reference depth will always remain inside the snowpack as (true z) -> 0.
"""
function surface_temp_scaling_length(κ, ρ, z, earth_param_set)
    d0 = diurnal_damping_depth(κ, ρ, earth_param_set)
    z_pos = max(z, zero(z))
    return -d0 * expm1(-z_pos / d0)
end

"""
    liquid_mass_fraction(S::FT, S_l::FT)::FT where {FT}

Diagnoses the liquid mass fraction `S_l / S` clamped to `[0, 1]` for `S > 0`
(including sub-`eps(FT)` snow) without `eps(FT)` bias, returning `0` for
`S <= 0` and propagating `NaN`.
"""
function liquid_mass_fraction(S::FT, S_l::FT)::FT where {FT}
    zero_ft = zero(FT)
    S_pos = max(S, zero_ft)
    A = min(max(S_l, zero_ft), S_pos)
    return A / ifelse(S_pos > zero_ft, S_pos, one(FT))
end

"""
    snow_freezing_energy(S, A, earth_param_set)

Return the snowpack internal energy per ground area at `T_freeze` (J/m²),
`ρ_l * (I * h_i + A * h_l)`, where `I = S - A`, `δ = T_freeze - T_0`,
`h_i = cp_i * δ - LH_f0`, and `h_l = cp_l * δ`. Independent of the virtual
heat capacity `ΔS`, with exact affine slope `∂U_f / ∂A = ρ_l * L_fus`.
"""
@inline function snow_freezing_energy(S, A, earth_param_set)
    _ρ_l = oftype(S, LP.ρ_cloud_liq(earth_param_set))
    _cp_i = oftype(S, LP.cp_i(earth_param_set))
    _cp_l = oftype(S, LP.cp_l(earth_param_set))
    _LH_f0 = oftype(S, LP.LH_f0(earth_param_set))
    δ =
        oftype(S, LP.T_freeze(earth_param_set)) -
        oftype(S, LP.T_0(earth_param_set))
    h_i = _cp_i * δ - _LH_f0
    h_l = _cp_l * δ
    I = S - A
    return _ρ_l * (I * h_i + A * h_l)
end

"""
    snow_heat_capacity(S, A, _ΔS, earth_param_set)

Return the snowpack heat capacity per ground area (J/(m² K)),
`ρ_l * ((I + _ΔS) * cp_i + A * cp_l)` with `I = S - A`, using a
phase-independent ice-equivalent virtual heat capacity `_ΔS`.
"""
@inline function snow_heat_capacity(S, A, _ΔS, earth_param_set)
    _ρ_l = oftype(S, LP.ρ_cloud_liq(earth_param_set))
    _cp_i = oftype(S, LP.cp_i(earth_param_set))
    _cp_l = oftype(S, LP.cp_l(earth_param_set))
    I = S - A
    return _ρ_l * ((I + _ΔS) * _cp_i + A * _cp_l)
end

"""
    snow_bulk_temperature(U::FT,
                          S::FT,
                          q_l::FT,
                          _ΔS::FT,
                          earth_param_set) where {FT}

Computes the bulk snow temperature `T_freeze + (U - U_f) / C` from snow water
equivalent `S`, energy per ground area `U`, liquid mass fraction `q_l`, and
ice-equivalent virtual heat capacity depth `_ΔS`. For `U = S = q_l = 0` (and in
the `C = 0` empty limit when `_ΔS = 0`), returns `T_freeze`; propagates `NaN`.
"""
function snow_bulk_temperature(
    U::FT,
    S::FT,
    q_l::FT,
    _ΔS::FT,
    earth_param_set,
) where {FT}
    zero_ft = zero(FT)
    S_safe = max(S, zero_ft)
    A = S_safe * q_l
    U_f = snow_freezing_energy(S_safe, A, earth_param_set)
    C = snow_heat_capacity(S_safe, A, _ΔS, earth_param_set)
    _T_freeze = FT(LP.T_freeze(earth_param_set))
    C_safe = ifelse(C > zero_ft, C, one(FT))
    dU = U - U_f
    return ifelse(
        C > zero_ft,
        _T_freeze + dU / C_safe,
        ifelse(isfinite(dU) & !isnan(C), _T_freeze, dU + C),
    )
end

"""
    snow_bulk_density(SWE::FT, z::FT, earth_param_set) where {FT}

Returns the snow density given the current model state when depth and SWE are available.
Ensure the passed values are consistent in whether both have been multiplied by the snow-cover-fraction
or not (both must be per-snow-area or per-ground-area.)
"""
function snow_bulk_density(
    SWE_area::FT,
    z_area::FT,
    earth_param_set,
)::FT where {FT}
    _ρ_l = LP.ρ_cloud_liq(earth_param_set)
    ε = eps(FT) #for preventing dividing by zero
    #return SWE/z * ρ_l but tend to ρ_l as SWE → 0
    #also handle instabilities when z, SWE both near machine precision
    return max(SWE_area, ε) / max(z_area, SWE_area, ε) * _ρ_l
end

"""
    maximum_liquid_mass_fraction(ρ_snow::FT, T::FT, θ_r::FT, earth_param_set) where {FT}

Computes the maximum liquid water mass fraction, given the density of the snow
`ρ_snow` and other parameters. Returns `0` for `T > T_freeze`. Used by the
fallback `compute_water_runoff` path for non-`MinimumDensityModel` density
models (such as `NeuralDepthModel`); `MinimumDensityModel` uses the continuous
drained-state equilibrium ratio via `drained_liquid_to_ice_ratio` instead.
"""
function maximum_liquid_mass_fraction(
    ρ_snow::FT,
    T::FT,
    θ_r::FT,
    earth_param_set,
) where {FT}
    _ρ_l = LP.ρ_cloud_liq(earth_param_set)
    _T_freeze = LP.T_freeze(earth_param_set)
    if T > _T_freeze
        return FT(0)
    else
        θ_r * _ρ_l / ρ_snow
    end
end

"""
    runoff_timescale(z::FT, Ksat::FT, Δt::FT) where {FT}

Computes the timescale for liquid water to percolate and leave the snowpack,
given the depth of the snowpack z and the hydraulic conductivity Ksat.
the passed "z" should be p.snow.z; that of the snow depth averaged over
the ground area (not the snow area), as it is in a ratio with Y.snow.S.
"""
function runoff_timescale(z::FT, Ksat::FT, Δt::FT) where {FT}
    τ = max(Δt, z / Ksat)
    return τ
end

"""
    volumetric_internal_energy_liq(T, earth_param_set)

Computes the volumetric internal energy of the liquid water
in the snowpack at a point at temperature T.
"""
function volumetric_internal_energy_liq(T::FT, earth_param_set) where {FT}
    _ρ_l = LP.ρ_cloud_liq(earth_param_set)
    _cp_l = LP.cp_l(earth_param_set)
    _T_ref = LP.T_0(earth_param_set)

    I_liq = _ρ_l * _cp_l * (T .- _T_ref)
    return I_liq
end

"""
    compute_water_runoff(
        S::FT,
        S_l::FT,
        T::FT,
        ρ_snow::FT,
        z::FT,
        Ksat::FT,
        Δt::FT,
        θ_r::FT,
        earth_param_set,
    )

Computes the rate of change in the snow water equivalent S due to loss of
liquid water (runoff) from the snowpack.

Runoff occurs as the snow melts and exceeds the water holding capacity.
"""
function compute_water_runoff(
    S::FT,
    S_l::FT,
    T::FT,
    ρ_snow::FT,
    z::FT,
    Ksat::FT,
    Δt::FT,
    θ_r::FT,
    earth_param_set,
) where {FT}
    τ = runoff_timescale(z, Ksat, Δt)
    q_l_max::FT = maximum_liquid_mass_fraction(ρ_snow, T, θ_r, earth_param_set)
    S_safe = max(S, FT(0))
    return -(S_l - q_l_max * S_safe) / τ * heaviside(S_l - q_l_max * S_safe)
end

"""
    drained_liquid_to_ice_ratio(ρ_min, θ_r, earth_param_set)

Return the exact drained-state equilibrium liquid-to-ice mass ratio
`r = q* / (1 - q*)` for `MinimumDensityModel` (`ρ_snow / ρ_l = b + (1 - b) q`,
`b = ρ_min / ρ_l`), where `q*` solves `q* * (b + (1 - b) * q*) = θ_r`.
Evaluates the equivalent pole-free identity
`r = q* * (1 + (1 - b) * q*) / (1 - θ_r)` so `r` remains finite even when `q*`
rounds to `1` near `θ_r = prevfloat(one(FT))`. Validates `0 < b <= 1` and
`0 <= θ_r < 1` (intended to be called once outside GPU broadcasts).
"""
@inline function drained_liquid_to_ice_ratio(ρ_min, θ_r, earth_param_set)
    FT = typeof(float(zero(ρ_min) + zero(θ_r)))
    zero_ft = zero(FT)
    one_ft = one(FT)
    _ρ_l = FT(LP.ρ_cloud_liq(earth_param_set))
    b = FT(ρ_min) / _ρ_l
    θ = FT(θ_r)
    @assert isfinite(b) && zero_ft < b <= one_ft
    @assert isfinite(θ) && zero_ft <= θ < one_ft
    disc = b * b + FT(4) * (one_ft - b) * θ
    q_star = FT(2) * θ / (b + sqrt(disc))
    r = q_star * (one_ft + (one_ft - b) * q_star) / (one_ft - θ)
    @assert isfinite(r) && r >= zero_ft
    return r
end

"""
    compute_water_runoff_from_ratio(S, S_l, z, Ksat, Δt, r_max)

Compute the per-ground-area snow liquid-water runoff rate (m LWE/s, nonpositive)
for a fixed equilibrium liquid-to-ice mass ratio `r_max >= 0` without a
temperature switch: `S_safe = max(S, 0)`, `A = min(max(S_l, 0), S_safe)`,
`I = S_safe - A`, `runoff = -max(A - r_max * I, 0) / τ` with
`τ = max(Δt, z / Ksat)`. Uses `min`/`max` rather than `clamp` or `heaviside` so
`NaN` propagates from `S` and `S_l` and no `eps(FT)` deadband is introduced.
"""
@inline function compute_water_runoff_from_ratio(S, S_l, z, Ksat, Δt, r_max)
    τ = runoff_timescale(promote(z, Ksat, Δt)...)
    zero_s = zero(S)
    S_safe = max(S, zero_s)
    A = min(max(S_l, zero_s), S_safe)
    I = S_safe - A
    return -max(A - r_max * I, zero_s) / τ
end

"""
    phase_change_flux(
        U::FT, S::FT, q_l::FT, energy_flux::FT, Δt::FT, ΔS::FT, earth_param_set,
    ) where {FT}

Compute the inventory-bounded bulk liquid-water phase-change flux (m LWE/s,
positive for freezing) for fixed total mass by delegating to
`snow_phase_change_split` with `F_w = F_wl0 = R_req = 0` and
`S_l = max(S, 0) * q_l`. `ΔS` is retained for signature compatibility and is
unused at `T_freeze`.
"""
function phase_change_flux(
    U::FT,
    S::FT,
    q_l::FT,
    energy_flux::FT,
    Δt::FT,
    ΔS::FT,
    earth_param_set,
) where {FT}
    zero_ft = zero(FT)
    S_safe = max(S, zero_ft)
    return snow_phase_change_split(
        U,
        S_safe,
        S_safe * q_l,
        zero_ft,
        zero_ft,
        energy_flux,
        zero_ft,
        Δt,
        ΔS,
        earth_param_set,
    ).B
end

"""
    fusion_latent_heat(earth_param_set)

Return the specific latent heat of fusion at `T_freeze` (J/kg):
`LH_f0 + (cp_l - cp_i) * (T_freeze - T_0)`.
"""
@inline function fusion_latent_heat(earth_param_set)
    return LP.LH_f0(earth_param_set) +
           (LP.cp_l(earth_param_set) - LP.cp_i(earth_param_set)) *
           (LP.T_freeze(earth_param_set) - LP.T_0(earth_param_set))
end

"""
    cap_residual_melt_rate(raw_residual, T_sfc, T_f, scf)

Convert the per-snow-area raw skin residual `raw_residual = J / (ρ_l L_fus)`
(m LWE/s, negative for downward excess energy) into the ground-area requested
surface melt rate. Only nonpositive residuals when the skin is capped at
`T_sfc >= T_f` produce surface melt; off-cap numerical residuals and positive
residuals yield `0`. Propagates `NaN` from `T_sfc`, `raw_residual`, and `scf`.
"""
@inline function cap_residual_melt_rate(raw_residual, T_sfc, T_f, scf)
    zero_r = zero(raw_residual)
    val = ifelse(T_sfc >= T_f, min(raw_residual, zero_r), zero_r)
    return scf *
           ifelse(isnan(T_sfc) | isnan(raw_residual), oftype(val, NaN), val)
end

"""
    snow_phase_change_split(
        U, S, S_l, F_w, F_wl0, F_e, R_req, Δt, ΔS, earth_param_set,
    )

Branchless single-step snow liquid-water and phase-change split for positive
`Δt` (s). All fluxes are per ground area and positive upward (loss from snow):
applied total water `F_w` (m LWE/s), raw external liquid `F_wl0` (m LWE/s),
applied total energy `F_e` (W/m²), and requested surface residual melt/freeze
`R_req` (m LWE/s).

Uses the same bounded external liquid rate `E_l` in both predictor and final
flux assignment, bounds `R` by pre-melt ice/liquid inventory, and bounds the
ungated bulk phase-change request `B_req` by remaining pre-melt/pre-freeze
inventory so newly melted surface water is protected for one step against bulk
refreezing (and newly frozen ice cannot fund bulk melt). Uses
`fusion_latent_heat` at `T_freeze` consistently with `get_residual_melt_flux`.
"""
@inline function snow_phase_change_split(
    U,
    S,
    S_l,
    F_w,
    F_wl0,
    F_e,
    R_req,
    Δt,
    _ΔS,
    earth_param_set,
)
    zero_s = zero(S)
    S_pred = max(S - Δt * F_w, zero_s)
    F_lo = (S_l - S_pred) / Δt
    F_hi = S_l / Δt
    E_l = clamp(F_wl0, F_lo, F_hi)
    A = clamp(S_l - Δt * E_l, zero_s, S_pred)
    I = S_pred - A
    R = clamp(R_req, -I / Δt, A / Δt)
    U_f = snow_freezing_energy(S_pred, A, earth_param_set)
    ρ_l = oftype(S_pred, LP.ρ_cloud_liq(earth_param_set))
    L_fus = oftype(S_pred, fusion_latent_heat(earth_param_set))
    B_req = (U_f - (U - Δt * (F_e - ρ_l * L_fus * R))) / (Δt * ρ_l * L_fus)
    zero_r = zero(R)
    I_rate = max(zero_r, I / Δt - max(-R, zero_r))
    A_rate = max(zero_r, A / Δt - max(R, zero_r))
    B = clamp(B_req, -I_rate, A_rate)
    F_wl = clamp(E_l + R + B, F_lo, F_hi)
    return (; B, F_wl, E_l, R, B_req, S_pred, A, I)
end

@inline snow_bulk_phase_change_flux(args...) =
    snow_phase_change_split(args...).B
@inline snow_total_liquid_water_flux(args...) =
    snow_phase_change_split(args...).F_wl

"""
    energy_from_q_l_and_swe(S::FT, q_l::FT, ΔS::FT, earth_param_set) where {FT}

Compute the snow internal energy per ground area at `T_freeze` (J/m²) given snow
water equivalent `S` and liquid mass fraction `q_l`. `_ΔS` is retained for
signature compatibility and does not affect the freezing-point energy.
"""
function energy_from_q_l_and_swe(
    S::FT,
    q_l::FT,
    _ΔS::FT,
    earth_param_set,
) where {FT}
    return snow_freezing_energy(S, S * q_l, earth_param_set)
end

"""
    energy_from_T_and_swe(S::FT, T::FT, _ΔS::FT, earth_param_set) where {FT}

Compute snow internal energy per ground area from snow water equivalent `S`,
bulk temperature `T`, and ice-equivalent virtual heat capacity depth `_ΔS`.
Uses dry ice for `T <= T_freeze` and liquid water for `T > T_freeze`.
"""
function energy_from_T_and_swe(
    S::FT,
    T::FT,
    _ΔS::FT,
    earth_param_set,
) where {FT}
    _T_freeze = FT(LP.T_freeze(earth_param_set))
    A = ifelse(T > _T_freeze, S, zero(S))
    U_f = snow_freezing_energy(S, A, earth_param_set)
    C = snow_heat_capacity(S, A, _ΔS, earth_param_set)
    return U_f + C * (T - _T_freeze)
end

"""
    update_density_and_depth!(ρ_snow, z_snow, density::MinimumDensityModel, Y, p, earth_param_set)

Extends the update_density_and_depth! function for the MinimumDensityModel type; updates the snow density and depth in place.
"""
function update_density_and_depth!(
    ρ_snow,
    z_snow,
    density::MinimumDensityModel{FT},
    Y,
    p,
    earth_param_set,
) where {FT}
    _ρ_l = LP.ρ_cloud_liq(earth_param_set)
    @. ρ_snow = density.ρ_min * (1 - p.snow.q_l) + _ρ_l * p.snow.q_l
    @. z_snow = _ρ_l * Y.snow.S / ρ_snow #z_snow is per ground area, matching Y.snow.S
end

"""
    compute_extra_prog_tendency!(
        parameterization::Union{MinimumDensityModel, ConstantAlbedoModel, ZenithAngleAlbedoModel},
        model::SnowModel,
        dY,
        Y,
        p,
        t
        )

Updates all prognostic variables associated with the albedo and/or density models given the current model state.
This is the default method for the constant minimum density model and ConstantAlbedoModel or ZenithAngleAlbedoModel,
 which have no additional prognostic variables.
"""
function compute_extra_prog_tendency!(
    parameterization::Union{
        MinimumDensityModel,
        ConstantAlbedoModel,
        ZenithAngleAlbedoModel,
    },
    model::SnowModel,
    dY,
    Y,
    p,
    t,
)
    return nothing
end

"""
    update_q_vap_sfc_scheme(
        ζ,
        param_set,
        thermo_params,
        inputs,
        scheme,
        T_sfc,
        u_star,
        z_0m,
        z_0b,
        q_l
)

A helper function for the Surface Fluxes computation which, given a 
required and fixed set of positional arguments (ζ, `param_set`, `thermo_params`
inputs, scheme, `T_sfc`, `u_star`, `z_0m`, `z_0b`) and the snow
liquid fraction `q_l`, computes the snow surface specific humidity at the
surface air density extrapolated over the effective height with the current
surface humidity guess of the solve.

This function is required because with the EquilibriumGradient parameterization
for surface temperature, we must recompute q.
"""
function update_q_vap_sfc_scheme(
    ζ,
    param_set,
    thermo_params,
    inputs,
    scheme,
    T_sfc,
    u_star,
    z_0m,
    z_0b,
    q_l,
)
    ρ_sfc = SurfaceFluxes.surface_density(
        param_set,
        inputs,
        T_sfc,
        inputs.q_vap_sfc_guess,
    )
    return snow_surface_specific_humidity(T_sfc, q_l, ρ_sfc, thermo_params)
end

"""
    update_T_sfc_scheme(
        ζ,
        param_set,
        thermo_params,
        inputs,
        scheme,
        u_star,
        z_0m,
        z_0b,
        q_l,
        T_bulk, 
        κ,
        d,
        σ,
        ϵ,
        SW_n,
        LW_d,
)

A helper function for the Surface Fluxes computation which, given a 
required and fixed set of positional arguments (ζ, `param_set`, `thermo_params`
inputs, scheme, `u_star`, `z_0m`, `z_0b`) and the snow
liquid fraction `q_l`, bulk temperature `T_bulk`, snow conductivity κ, effective
depth of the top layer d, Stefan Boltzman constant σ, emissivity ϵ, net shortwave
radiation `SW_n`, and long wave radiation downwards `LW_d`, computes an updated
snow surface temperature.

It makes this estimate by incrementing the initial guess for snow surface temperature
`T_0` (stored in `inputs`) by the Newton update ΔT, where `ΔT = -f(T_0)/f'(T_0)` and
f(T) = SW_n + LW_n(T) + H(T) + L(T) + (1 - q_l) LH_f0 E(T) + κ(T - T̄)/d = 0,
and capping the result at the freezing temperature, with
`ClimaLand.surface_temperature_newton_update` (passing `f_ice = 1 - q_l`) and
the thermal resistance `d/κ` between the surface and the bulk snow.
"""
function update_T_sfc_scheme(
    ζ,
    param_set,
    thermo_params,
    inputs,
    scheme,
    u_star,
    z_0m,
    z_0b,
    q_l,
    T_bulk,
    κ,
    d,
    σ,
    ϵ,
    SW_n,
    LW_d,
)
    T_sfc = inputs.T_sfc_guess
    ρ_sfc = SurfaceFluxes.surface_density(
        param_set,
        inputs,
        T_sfc,
        inputs.q_vap_sfc_guess,
    )
    (; q_sfc, ∂q∂T) =
        snow_surface_humidity_and_derivative(T_sfc, q_l, ρ_sfc, thermo_params)

    g_h = SurfaceFluxes.heat_conductance(
        param_set,
        ζ,
        u_star,
        inputs,
        z_0m,
        z_0b,
        scheme,
    )
    # Energy that would warm the surface above freezing melts snow instead
    _T_freeze = Thermodynamics.Parameters.T_freeze(thermo_params)
    return ClimaLand.surface_temperature_newton_update(
        inputs,
        param_set,
        thermo_params,
        g_h,
        ρ_sfc,
        q_sfc,
        ∂q∂T,
        T_bulk,
        d / κ, # r
        _T_freeze,
        ϵ,
        σ,
        SW_n,
        LW_d,
        one(q_l) - q_l,
    )
end

"""
    solve_for_surface_temp_at_a_point(
        return_extra_fluxes::Val,
        T_initial_guess,
        T_bulk,
        z_snow,
        κ_snow,
        ρ_snow,
        ϵ_snow,
        SW_net,
        LW_d,
        q_l,
        z_sfc,
        displ,
        P_atmos,
        T_atmos,
        q_atmos,
        u_atmos,
        roughness_model,
        atmos_h,
        gustiness,
        reference,
        update_∂T_sfc∂T,
        update_∂q_sfc∂T,
        earth_param_set,
        surf_temp::EquilibriumGradientTemperatureModel,
    )

Solves for T satisfying:
(A) f(T) = SW_n + LW_n(T) + H(T) + L(T) + (1 - q_l) LH_f0 E(T) + κ(T - T̄)/d = 0

by
(1) first defining the update_T(T; ...) and update_q(T; ...) functions, which create
        T_{i+1} = ΔT(T_i) + T_i; ΔT = -f(T_i)/f'(T_i)
        q_{i+1} = q_sat(T_{i+1}; liq)* q_l + (1-q_l) q_sat(T_{i+1}; ice)
(2) Solving for the root of f(T) by evaluating these update functions each iteration of
    the surface fluxes solve.

The update of T is capped at the freezing temperature of water, and the excess
energy flux goes into melting (see `get_residual_melt_flux`). Because the cap is
applied within the Monin-Obukhov iterations, the fluxes of the solve are those at
the capped temperature, and they are returned with it: the NamedTuple stored in
`p.snow.turbulent_fluxes` (with the momentum and buoyancy fluxes if
`return_extra_fluxes` is `Val(true)`, for a coupled atmosphere), with `T_sfc`
appended. `update_∂T_sfc∂T` and `update_∂q_sfc∂T` are the derivative callbacks
of `ClimaLand.turbulent_fluxes_from_output`; `nothing` for `SnowModel`, whose
cache stores no flux derivatives.
"""
@inline function solve_for_surface_temp_at_a_point(
    return_extra_fluxes::Val,
    T_initial_guess,
    T_bulk,
    z_snow,
    κ_snow,
    ρ_snow,
    ϵ_snow,
    SW_net,
    LW_d,
    q_l,
    z_sfc,
    displ,
    P_atmos,
    T_atmos,
    q_atmos,
    u_atmos,
    roughness_model,
    atmos_h,
    gustiness,
    reference,
    update_∂T_sfc∂T::UDT,
    update_∂q_sfc∂T::UDQ,
    earth_param_set,
    surf_temp::EquilibriumGradientTemperatureModel,
) where {UDT, UDQ}
    thermo_params = LP.thermodynamic_parameters(earth_param_set)
    surface_flux_params = LP.surface_fluxes_parameters(earth_param_set)
    _σ = LP.Stefan(earth_param_set)
    d = surface_temp_scaling_length(κ_snow, ρ_snow, z_snow, earth_param_set)
    update_q(args...) = update_q_vap_sfc_scheme(args..., q_l)
    update_T(args...) = update_T_sfc_scheme(
        args...,
        q_l,
        T_bulk,
        κ_snow,
        d,
        _σ,
        ϵ_snow,
        SW_net,
        LW_d,
    )
    z_0m = SurfaceFluxes.momentum_roughness(
        roughness_model,
        nothing,
        surface_flux_params,
        nothing,
    )
    Δz_eff = ClimaLand.compute_Δz_eff(atmos_h, z_0m, displ, reference)
    q_sfc = snow_surface_specific_humidity(
        T_initial_guess,
        q_l,
        T_atmos,
        P_atmos,
        q_atmos,
        Δz_eff,
        surface_flux_params,
        thermo_params,
    )
    output = ClimaLand.surface_fluxes_at_a_point(
        T_initial_guess,
        q_sfc,
        update_T,
        update_q,
        P_atmos,
        T_atmos,
        q_atmos,
        u_atmos,
        atmos_h,
        z_sfc,
        displ,
        roughness_model,
        gustiness,
        reference,
        earth_param_set,
    )
    fluxes = ClimaLand.turbulent_fluxes_from_output(
        return_extra_fluxes,
        output,
        output.T_sfc,
        output.q_vap_sfc,
        update_∂T_sfc∂T,
        update_∂q_sfc∂T,
        P_atmos,
        T_atmos,
        q_atmos,
        atmos_h,
        displ,
        roughness_model,
        reference,
        earth_param_set,
    )
    return ClimaLand.select_fluxes(snow_flux_names(return_extra_fluxes), fluxes)
end

"""
    update_surf_temp!(model::SnowModel, surf_temp::EquilibriumGradientTemperatureModel,
                      SW_net, LW_d, Y, p, t;
                      h_atmos = bc.atmos.h,
                      u_atmos = p.drivers.u,
                      T_atmos = p.drivers.T,
                      q_atmos = p.drivers.q,
                      gustiness = ClimaLand.gustiness_spec(bc.atmos))
                      reference = bc.atmos.reference

Solves for the snow surface temperature, capped at the freezing temperature,
and stores it with the turbulent fluxes at it, from the same Monin-Obukhov
solve, in `p.snow.turbulent_fluxes` (the surface temperature is
`p.snow.turbulent_fluxes.T_sfc`). The surface specific humidity `p.snow.q_sfc`
is updated at the new surface temperature.

The reference height, the wind, temperature, and humidity at it, and the
gustiness model default to those of the atmospheric forcing
(`ClimaLand.gustiness_spec`); integrated models pass the sub-canopy reference
height, attenuated wind, canopy-air temperature and humidity, and gustiness
model for snow beneath a canopy (see `Canopy.subcanopy_forcing`).
"""
function update_surf_temp!(
    model::SnowModel,
    surf_temp::EquilibriumGradientTemperatureModel,
    SW_net,
    LW_d,
    Y,
    p,
    t;
    h_atmos = model.boundary_conditions.atmos.h,
    u_atmos = p.drivers.u,
    T_atmos = p.drivers.T,
    q_atmos = p.drivers.q,
    gustiness = ClimaLand.gustiness_spec(model.boundary_conditions.atmos),
    reference = model.boundary_conditions.atmos.reference,
)
    bc = model.boundary_conditions
    _T_freeze = LP.T_freeze(model.parameters.earth_param_set)

    #If roughness length is updated during the Monin-Obukhov iterations, we might need to move this inside of the root solve.
    z_sfc = ClimaLand.surface_elevation(model, Y, p)
    roughness_model = ClimaLand.surface_roughness_model(model, Y, p)
    displ = ClimaLand.surface_displacement_height(model, Y, p)

    return_extra_fluxes = Val(ClimaLand.return_momentum_fluxes(bc.atmos))
    update_∂T_sfc∂T = ClimaLand.get_∂T_sfc∂T_function(model, Y, p)
    update_∂q_sfc∂T = ClimaLand.get_∂q_sfc∂T_function(model, Y, p)
    # The initial guess depends only on the state and drivers, not on the
    # cached surface temperature, so a restart from the state alone reproduces
    # the solve; it starts at or below the freezing cap of the solution
    p.snow.turbulent_fluxes .= solve_for_surface_temp_at_a_point.(
        return_extra_fluxes,
        min.((T_atmos .+ p.snow.T) ./ 2, _T_freeze), # initial guess
        p.snow.T,
        p.snow.z_snow,
        p.snow.κ,
        p.snow.ρ_snow,
        model.parameters.ϵ_snow,
        SW_net, #passing radiation as args allows different radiation situations, i.e. open ground vs canopy-shielded
        LW_d, #passing radiation as args enables different radiation situations, i.e. open ground vs canopy-shielded
        p.snow.q_l,
        z_sfc,
        displ,
        p.drivers.P,
        T_atmos,
        q_atmos,
        u_atmos,
        roughness_model,
        h_atmos,
        gustiness,
        reference,
        update_∂T_sfc∂T,
        update_∂q_sfc∂T,
        model.parameters.earth_param_set,
        surf_temp,
    )
    # Updates the cached surface humidity to match the new surface temperature
    ClimaLand.component_specific_humidity(
        model,
        Y,
        p,
        (; h_atmos, T_atmos, q_atmos, reference),
    )
    return nothing
end

"""
    update_surf_temp!(model::SnowModel, surf_temp::BulkSurfaceTemperatureModel,
                      SW_net, LW_d, Y, p, t;
                      h_atmos = bc.atmos.h,
                      u_atmos = p.drivers.u,
                      T_atmos = p.drivers.T,
                      q_atmos = p.drivers.q,
                      gustiness = ClimaLand.gustiness_spec(bc.atmos))

Updates the surface temperature variable so that it matches the bulk temperature,
and computes the turbulent fluxes, `p.snow.turbulent_fluxes`, at it, with the
wind `u_atmos`, temperature `T_atmos`, and specific humidity `q_atmos` at the
reference height `h_atmos` and the gustiness model `gustiness`.
"""
function update_surf_temp!(
    model::SnowModel,
    surf_temp::BulkSurfaceTemperatureModel,
    SW_net,
    LW_d,
    Y,
    p,
    t;
    h_atmos = model.boundary_conditions.atmos.h,
    u_atmos = p.drivers.u,
    T_atmos = p.drivers.T,
    q_atmos = p.drivers.q,
    gustiness = ClimaLand.gustiness_spec(model.boundary_conditions.atmos),
    reference = model.boundary_conditions.atmos.reference,
)
    p.snow.turbulent_fluxes.T_sfc .= p.snow.T
    ClimaLand.turbulent_fluxes!(
        p.snow.turbulent_fluxes,
        model.boundary_conditions.atmos,
        model,
        Y,
        p,
        t;
        h_atmos,
        u_atmos,
        T_atmos,
        q_atmos,
        gustiness,
        reference,
    )
    return nothing
end

"""
    get_residual_melt_flux(surf_temp::BulkSurfaceTemperatureModel, Y, p)

Returns any residual melt flux as defined by the surface temperature parameterization choice.
"""
function get_residual_melt_flux(
    surf_temp::BulkSurfaceTemperatureModel,
    Y,
    p,
    eps,
)
    return FTfromY(Y)(0)
end

"""
    get_residual_melt_flux(
        surf_temp::EquilibriumGradientTemperatureModel, Y, p, earth_param_set,
    )

Returns any residual melt flux as defined by the surface temperature parameterization choice;
The `EquilibriumGradientTemperatureModel` solves for `T_sfc` satisfying
`F_sfc(T_sfc) + κ(T_sfc - T)/d = 0`, where
`F_sfc = lhf + shf + (1 - q_l) LH_f0 ρ_l vapor_flux + R_n` (W/m², per snow area)
includes the constant-reference ice-to-liquid enthalpy jump under the
liquid-water-at-`T_0` reference enthalpy convention (`h_l(T_0) = 0`,
`h_i(T_0) = -LH_f0`, `h_v(T_0) = LH_v0`). Writes and returns the raw
per-snow-area residual `J / (ρ_l L_fus)` (m LWE/s) in
`p.snow.surf_residual_flux`, where `L_fus = fusion_latent_heat(earth_param_set)`
at `T_freeze`. Only nonpositive residuals when `T_sfc >= T_freeze` are applied
as surface melt (via `cap_residual_melt_rate`).
"""
function get_residual_melt_flux(
    surf_temp::EquilibriumGradientTemperatureModel{FT},
    Y,
    p,
    earth_param_set,
) where {FT}
    _LH_f0 = FT(LP.LH_f0(earth_param_set))
    _ρ_l = FT(LP.ρ_cloud_liq(earth_param_set))
    ρL_ref = _LH_f0 * _ρ_l
    ρL_fus = _ρ_l * FT(fusion_latent_heat(earth_param_set))
    one_ft = one(FT)
    eps_ft = eps(FT)
    κ = p.snow.κ
    ρ = p.snow.ρ_snow
    z = p.snow.z_snow
    @. p.snow.surf_residual_flux =
        (
            p.snow.turbulent_fluxes.lhf +
            p.snow.turbulent_fluxes.shf +
            (one_ft - p.snow.q_l) *
            ρL_ref *
            p.snow.turbulent_fluxes.vapor_flux +
            p.snow.R_n +
            κ * (p.snow.turbulent_fluxes.T_sfc - p.snow.T) /
            max(surface_temp_scaling_length(κ, ρ, z, earth_param_set), eps_ft)
        ) / ρL_fus
    return p.snow.surf_residual_flux
end
