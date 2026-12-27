using Test
import ForwardDiff
import ClimaComms
ClimaComms.@import_required_backends
import ClimaCore
import ClimaParams as CP
using ClimaLand.Snow
import ClimaLand
import ClimaLand.Parameters as LP
import Random
using Thermodynamics, SurfaceFluxes

Random.seed!(1234)

struct _DummySnowDensityModel{FT} <: Snow.AbstractDensityModel{FT} end

for FT in (Float32, Float64)
    toml_dict = LP.create_toml_dict(FT)
    @testset "Snow Parameterizations, FT = $FT" begin
        param_set = LP.LandParameters(toml_dict)
        thermo_params = LP.thermodynamic_parameters(param_set)

        # Density of liquid water (kg/m``^3``)
        _ρ_l = FT(LP.ρ_cloud_liq(param_set))
        # Density of ice water (kg/m``^3``)
        _ρ_i = FT(LP.ρ_cloud_ice(param_set))
        _cp_l = FT(LP.cp_l(param_set))
        _cp_i = FT(LP.cp_i(param_set))
        # Reference temperature (K)
        _T_ref = FT(LP.T_0(param_set))
        # Freezing temperature (K)
        _T_freeze = FT(LP.T_freeze(param_set))
        # Latent heat of fusion at ``T_0`` (J/kg)
        _LH_f0 = FT(LP.LH_f0(param_set))
        # Thermal conductivity of dry air
        κ_air = FT(LP.K_therm(param_set))

        ρ_min = FT(200)
        densitymodel = Snow.MinimumDensityModel(ρ_min)
        z_0m = FT(0.0024)
        α_snow = Snow.ConstantAlbedoModel(FT(0.8))
        scf = Snow.WuWuSnowCoverFractionModel(
            FT(0.106),
            FT(1.81),
            FT(0.08),
            FT(1.77),
            FT(1),
            FT(1),
        )

        # These values should match the default parameters
        ϵ_snow = FT(0.97)
        z_0b = FT(1e-3)
        θ_r = FT(0.08)
        Ksat = FT(1e-3)
        ΔS = FT(0.1)
        Δt = Float64(180.0)
        parameters = SnowParameters(
            toml_dict,
            Δt,
            density = densitymodel,
            α_snow = α_snow,
            surf_temp = Snow.EquilibriumGradientTemperatureModel{FT}(),
        )
        @test parameters.density.ρ_min == ρ_min
        @test typeof(parameters.density.ρ_min) == FT
        @test parameters.ΔS == ΔS
        @test typeof(parameters.ΔS) == FT
        @test parameters.z_0m == z_0m
        @test typeof(parameters.z_0m) == FT
        @test parameters.z_0b == z_0b
        @test typeof(parameters.z_0b) == FT
        @test parameters.α_snow == α_snow
        @test typeof(parameters.α_snow) == Snow.ConstantAlbedoModel{FT}
        @test parameters.scf == scf
        @test typeof(parameters.scf) == Snow.WuWuSnowCoverFractionModel{FT}
        @test parameters.ϵ_snow == ϵ_snow
        @test typeof(parameters.ϵ_snow) == FT
        @test parameters.Ksat == Ksat
        @test typeof(parameters.Ksat) == FT
        @test parameters.θ_r == θ_r
        @test typeof(parameters.θ_r) == FT
        @test typeof(parameters.κ_snow) == Snow.SturmSnowConductivityModel{FT}

        roughness_model = SurfaceFluxes.ConstantRoughnessParams{FT}(z_0m, z_0b)

        T = FT.([275.0, 272, _T_freeze])
        @test specific_heat_capacity(FT(1.0), param_set) == _cp_l
        @test specific_heat_capacity(FT(0.0), param_set) == _cp_i

        sturm = parameters.κ_snow
        ρ_snow = ρ_min
        x = min(ρ_snow / _ρ_i, sturm.max / _ρ_i)
        @test snow_thermal_conductivity(parameters.κ_snow, ρ_snow, param_set) ==
              sturm.b2 + sturm.m2 * x + sturm.q2 * x^2
        @test typeof(sturm) == Snow.SturmSnowConductivityModel{FT}
        # densities below the threshold, above the threshold, and above the
        # maximum density (where the non-dimensional density is capped)
        for ρ_test in FT.([100, 350, 800])
            x = min(ρ_test / _ρ_i, sturm.max / _ρ_i)
            expected =
                x < sturm.threshold ? sturm.b1 + sturm.m1 * x :
                sturm.b2 + sturm.m2 * x + sturm.q2 * x^2
            @test snow_thermal_conductivity(sturm, ρ_test, param_set) ==
                  expected
        end

        @test all(
            maximum_liquid_mass_fraction.(ρ_min, T, θ_r, Ref(param_set)) .-
            [FT(0), θ_r * _ρ_l / ρ_snow, θ_r * _ρ_l / ρ_snow] .== 0,
        )

        SWE = cat(FT.(rand(10)), FT(0), dims = 1)
        z = SWE * _ρ_l ./ ρ_snow
        @test runoff_timescale.(z, Ksat, FT(Δt)) ≈ max.(Δt, z ./ Ksat)
        ρ_calc = Snow.snow_bulk_density.(SWE, z, param_set)
        @test all(ρ_calc[1:(end - 1)] .≈ ρ_snow)
        @test ρ_calc[end] == _ρ_l
        @test Snow.snow_bulk_density(eps(FT(0)), 2 * eps(FT(0)), param_set) ==
              _ρ_l

        U = energy_from_q_l_and_swe(FT(1), FT(0.5), ΔS, param_set)
        T = snow_bulk_temperature(U, FT(1), FT(0.5), parameters.ΔS, param_set)
        @test T ≈ _T_freeze

        U = energy_from_T_and_swe.(
            FT(1),
            FT.([272, 274]),
            parameters.ΔS,
            param_set,
        )
        T = snow_bulk_temperature.(
            U,
            FT(1),
            FT.([0.0, 1.0]),
            parameters.ΔS,
            param_set,
        )
        @test all(T .≈ FT.([272, 274]))

        #Tests for surface_temp use unphysical args for straightforward formula checks:
        κ_surf_test = FT(pi * _cp_i)
        ρ_surf_test = FT(86400)
        d0 = Snow.diurnal_damping_depth(κ_surf_test, ρ_surf_test, param_set)
        @test d0 ≈ FT(1)
        d1 = Snow.surface_temp_scaling_length(
            κ_surf_test,
            ρ_surf_test,
            FT(log(2)),
            param_set,
        )
        @test d1 ≈ FT(0.5)
        κ_surf_test = FT(0.08)
        ρ_surf_test = FT(500)
        T_sfc_test = FT(272)
        T_bulk_test = FT(270)
        gustiness = SurfaceFluxes.ConstantGustinessSpec(FT(1))
        SW_net = (parameters.α_snow.α - FT(1)) .* FT(20)
        LW_d = FT(20)
        q_l = FT(0)
        h_sfc = FT(0)
        displ = FT(0)
        P_atmos = FT(101325)
        T_atmos = FT(245)
        q_atmos = FT(0.003)
        u_atmos = FT(3)
        atmos_h = FT(1)
        # The snow cache stores no flux derivatives, so the derivative
        # callbacks are omitted
        ∂T_sfc∂T = nothing
        ∂q_sfc∂T = nothing
        reference = SurfaceFluxes.ReferenceAboveSurface()
        #No snow - should T_bulk
        result = Snow.solve_for_surface_temp_at_a_point(
            Val(false),
            T_sfc_test,
            T_bulk_test,
            FT(0),
            κ_surf_test,
            ρ_surf_test,
            ϵ_snow,
            SW_net,
            LW_d,
            q_l,
            h_sfc,
            displ,
            P_atmos,
            T_atmos,
            q_atmos,
            u_atmos,
            roughness_model,
            atmos_h,
            gustiness,
            reference,
            ∂T_sfc∂T,
            ∂q_sfc∂T,
            param_set,
            Snow.EquilibriumGradientTemperatureModel{FT}(),
        ).T_sfc
        @test result == T_bulk_test
        #nonzero depth, from the initial guess of `update_surf_temp!`
        sol = Snow.solve_for_surface_temp_at_a_point(
            Val(false),
            min((T_atmos + T_bulk_test) / 2, _T_freeze),
            T_bulk_test,
            FT(1),
            κ_surf_test,
            ρ_surf_test,
            ϵ_snow,
            SW_net,
            LW_d,
            q_l,
            h_sfc,
            displ,
            P_atmos,
            T_atmos,
            q_atmos,
            u_atmos,
            roughness_model,
            atmos_h,
            gustiness,
            reference,
            ∂T_sfc∂T,
            ∂q_sfc∂T,
            param_set,
            Snow.EquilibriumGradientTemperatureModel{FT}(),
        )
        T_sfc = sol.T_sfc
        _σ = LP.Stefan(param_set)
        LW_n = -ϵ_snow * (LW_d - _σ * T_sfc^4)
        d = Snow.surface_temp_scaling_length(
            κ_surf_test,
            ρ_surf_test,
            FT(1),
            param_set,
        )
        _LH_f0 = LP.LH_f0(param_set)
        _ρ_l = LP.ρ_cloud_liq(param_set)
        sfc_flux = (
            SW_net +
            LW_n +
            sol.lhf +
            (one(FT) - q_l) * _LH_f0 * _ρ_l * sol.vapor_flux +
            sol.shf
        )
        residual = (sfc_flux + κ_surf_test * (T_sfc - T_bulk_test) / d)
        @test abs(residual) / abs(sfc_flux) < 1e-4

        # Independent fixed-T_sfc flux solve on an uncapped sub-saturated case
        # (avoids the near-neutral ζ = 0 bracketing quirk on the supersaturated
        # q_atmos = 0.003 fixture above).
        q_atm_sub = FT(1e-4)
        sol_s = Snow.solve_for_surface_temp_at_a_point(
            Val(false),
            min((T_atmos + T_bulk_test) / 2, _T_freeze),
            T_bulk_test,
            FT(1),
            κ_surf_test,
            ρ_surf_test,
            ϵ_snow,
            SW_net,
            LW_d,
            q_l,
            h_sfc,
            displ,
            P_atmos,
            T_atmos,
            q_atm_sub,
            u_atmos,
            roughness_model,
            atmos_h,
            gustiness,
            reference,
            ∂T_sfc∂T,
            ∂q_sfc∂T,
            param_set,
            Snow.EquilibriumGradientTemperatureModel{FT}(),
        )
        @test sol_s.T_sfc < _T_freeze
        sfp_t = LP.surface_fluxes_parameters(param_set)
        q_sfc_s = Snow.snow_surface_specific_humidity(
            sol_s.T_sfc,
            q_l,
            T_atmos,
            P_atmos,
            q_atm_sub,
            atmos_h,
            sfp_t,
            thermo_params,
        )
        tf_s = ClimaLand.turbulent_fluxes_at_a_point(
            Val(false),
            P_atmos,
            T_atmos,
            q_atm_sub,
            u_atmos,
            atmos_h,
            sol_s.T_sfc,
            q_sfc_s,
            roughness_model,
            nothing,
            nothing,
            h_sfc,
            displ,
            (args...) -> FT(1),
            (args...) -> FT(1),
            gustiness,
            reference,
            param_set,
        )
        LW_n_s = -ϵ_snow * (LW_d - _σ * sol_s.T_sfc^4)
        sfc_tf_s =
            SW_net +
            LW_n_s +
            tf_s.lhf +
            (one(FT) - q_l) * _LH_f0 * _ρ_l * tf_s.vapor_flux +
            tf_s.shf
        res_tf_s = sfc_tf_s + κ_surf_test * (sol_s.T_sfc - T_bulk_test) / d
        @test abs(res_tf_s) / abs(sfc_tf_s) < 0.01
    end

    @testset "Snow surface specific humidity, FT = $FT" begin
        param_set = LP.LandParameters(toml_dict)
        thermo_params = LP.thermodynamic_parameters(param_set)
        T_sfc, q_l, ρ_sfc = FT(270), FT(0.2), FT(1.2)
        q_sfc = Snow.snow_surface_specific_humidity(
            T_sfc,
            q_l,
            ρ_sfc,
            thermo_params,
        )
        qsat_ice = Thermodynamics.q_vap_saturation(
            thermo_params,
            T_sfc,
            ρ_sfc,
            Thermodynamics.Ice(),
        )
        qsat_liq = Thermodynamics.q_vap_saturation(
            thermo_params,
            T_sfc,
            ρ_sfc,
            Thermodynamics.Liquid(),
        )
        @test q_sfc ≈ (1 - q_l) * qsat_ice + q_l * qsat_liq
        # Arguments of different types, as with dual numbers, promote
        q_mixed = Snow.snow_surface_specific_humidity(
            T_sfc,
            Float64(q_l),
            ρ_sfc,
            thermo_params,
        )
        @test q_mixed isa Float64
        @test q_mixed ≈ q_sfc rtol = 10 * eps(FT)
        # The joint evaluation of the snow surface temperature solve returns
        # the same humidity, with the derivative at fixed density
        joint = Snow.snow_surface_humidity_and_derivative(
            T_sfc,
            q_l,
            ρ_sfc,
            thermo_params,
        )
        @test joint.q_sfc == q_sfc
        δ = FT(0.1)
        q_at(T) =
            Snow.snow_surface_specific_humidity(T, q_l, ρ_sfc, thermo_params)
        @test joint.∂q∂T ≈ (q_at(T_sfc + δ) - q_at(T_sfc - δ)) / (2δ) rtol =
            1e-3
    end

    @testset "Alternative parameterizations, FT = $FT" begin
        param_set = LP.LandParameters(toml_dict)
        m = Snow.WuWuSnowCoverFractionModel(
            FT(0.08),
            FT(1.77),
            FT(1),
            FT(2);
            z0 = FT(0.05),
        )
        depth = Array(FT(0):FT(0.01):FT(0.2))
        ρ_snow = FT.(range(0.0, 1000.0, 21))
        scf = zeros(FT, length(depth))
        α_snow = zeros(FT, length(depth))
        p = (;
            snow = (;
                z_snow = depth,
                ρ_snow = ρ_snow,
                snow_cover_fraction = scf,
                T = FT.(range(265, 275, length(depth))),
            ),
            drivers = (; cosθs = FT(0.5)),
        )

        update_snow_cover_fraction!(p, m, nothing, 0.0, param_set, nothing)
        @test m.β_scf == max(FT(1.77 - 0.08 * (2 - 1.5)), FT(1.0))
        @test all(
            @. scf ≈
               min(m.β_scf * depth / FT(0.05) / (depth / FT(0.05) + 1), 1)
        )

        m = Snow.ZenithAngleAlbedoModel(FT(0.6), FT(0.1), FT(2); β = FT(0.7))
        update_snow_albedo!(α_snow, m, nothing, p, 0.0, param_set)
        @test all(
            @. α_snow ≈
               min(1 - FT(0.7) * (ρ_snow / FT(1000) - FT(0.2)), 1) *
               (FT(0.6) + (FT(0.1) * exp(-FT(2) * FT(0.5))))
        )

        # test physical limits
        x0 = FT.([0, 1])
        β = FT.([0, 1])
        for x in x0
            for b in β
                m = Snow.ZenithAngleAlbedoModel(
                    FT(0.6),
                    FT(0.0),
                    FT(0);
                    β = b,
                    x0 = x,
                )
                update_snow_albedo!(α_snow, m, nothing, p, 0.0, param_set)
                @test minimum(α_snow) >= FT(0)
                @test maximum(α_snow) <= FT(1)
            end
        end

        # The PAR and NIR snow albedos average to the broadband albedo
        m = Snow.ZenithAngleAlbedoModel(toml_dict)
        @test Snow.spectral_albedo_contrast(m) === m.δ_sp
        @test Snow.spectral_albedo_contrast(
            Snow.ConstantAlbedoModel(FT(0.8)),
        ) === FT(0)
        @test Snow.snow_albedo_par(FT(0.6), FT(0.15)) ≈ FT(0.69)
        @test Snow.snow_albedo_nir(FT(0.6), FT(0.15)) ≈ FT(0.51)
        for α in FT.((0, 0.2, 0.72, 0.95, 1)), δ_sp in FT.((0, 0.15, 1))
            α_par = @inferred Snow.snow_albedo_par(α, δ_sp)
            α_nir = @inferred Snow.snow_albedo_nir(α, δ_sp)
            @test α <= α_par <= 1
            @test 0 <= α_nir <= α
            @test (α_par + α_nir) / 2 ≈ α
            iszero(δ_sp) && @test α_par === α_nir === α
        end

        # The minimum albedo is α_0 at T_freeze - ΔT and below, α_0_warm at
        # T_freeze and above, and has zero slope at both ends of the transition
        (; α_0, α_0_warm, ΔT) = m
        _T_freeze = LP.T_freeze(param_set)
        _ρ_l = LP.ρ_cloud_liq(param_set)
        α_0_eff(T) = Snow.minimum_snow_albedo(T, α_0, α_0_warm, ΔT, _T_freeze)
        @test (@inferred α_0_eff(_T_freeze - 2 * ΔT)) === α_0
        @test α_0_eff(_T_freeze - ΔT) ≈ α_0
        @test α_0_eff(_T_freeze - ΔT / 2) ≈ (α_0 + α_0_warm) / 2
        @test α_0_eff(_T_freeze) ≈ α_0_warm
        @test α_0_eff(_T_freeze + 1) ≈ α_0_warm
        δT = ΔT / 100
        @test abs(α_0_eff(_T_freeze - ΔT + δT) - α_0) / δT <
              abs(α_0_warm - α_0) / ΔT / 10
        @test abs(α_0_eff(_T_freeze - δT) - α_0_warm) / δT <
              abs(α_0_warm - α_0) / ΔT / 10

        update_snow_albedo!(α_snow, m, nothing, p, 0.0, param_set)
        @test all(
            @. α_snow ≈ clamp(
                min(1 - m.β * (ρ_snow / _ρ_l - m.x0), 1) *
                (α_0_eff(p.snow.T) + m.Δα * exp(-m.k * FT(0.5))),
                0,
                1,
            )
        )

        @test_throws AssertionError Snow.ZenithAngleAlbedoModel(
            FT(0.72),
            FT(0.14),
            FT(1.96);
            δ_sp = FT(1.01),
        )
        @test_throws AssertionError Snow.ZenithAngleAlbedoModel(
            FT(0.72),
            FT(0.14),
            FT(1.96);
            α_0_warm = FT(-1),
        )
        @test_throws AssertionError Snow.ZenithAngleAlbedoModel(
            FT(0.72),
            FT(0.14),
            FT(1.96);
            ΔT = FT(0),
        )
    end

    @testset "Sublimation skin SEB & post-flux phase change, FT = $FT" begin
        ps = LP.LandParameters(toml_dict)
        # Parameter set with T_freeze == T_0 for exact zero-residual checks at
        # the reference temperature, and an amplified offset T_freeze = 270 K.
        function _override_tf(tf_val)
            return mktempdir() do dir
                fp = joinpath(dir, "tf_override.toml")
                write(fp, "[temperature_water_freeze]\nvalue = $(tf_val)\n")
                LP.LandParameters(
                    LP.create_toml_dict(FT; override_files = [fp]),
                )
            end
        end
        ps_eq = _override_tf(Float64(LP.T_0(ps)))
        ps_amp = _override_tf(270.0)
        @test LP.T_freeze(ps_eq) == LP.T_0(ps_eq)
        @test LP.T_freeze(ps_amp) == FT(270)
        _ρ_l = FT(LP.ρ_cloud_liq(ps_eq))
        _LH_f0 = FT(LP.LH_f0(ps_eq))
        _LH_v0 = FT(LP.LH_v0(ps_eq))
        _LH_s0 = _LH_v0 + _LH_f0
        _T_0 = FT(LP.T_0(ps_eq))
        _T_f = FT(LP.T_freeze(ps))
        _cp_i = FT(LP.cp_i(ps))
        _L_fus = FT(Snow.fusion_latent_heat(ps))
        _L_fus_eq = FT(Snow.fusion_latent_heat(ps_eq))
        _L_fus_amp = FT(Snow.fusion_latent_heat(ps_amp))
        @test _L_fus_eq == _LH_f0
        @test _L_fus < _LH_f0
        @test _L_fus_amp < _L_fus
        Δt = FT(1000)
        ΔS = FT(0.1)
        st = Snow.EquilibriumGradientTemperatureModel{FT}()
        st_bulk = Snow.BulkSurfaceTemperatureModel{FT}()
        atol_f = FT === Float32 ? FT(1e-10) : FT(1e-16)
        rtol_f = FT === Float32 ? FT(1e-5) : FT(1e-12)

        function _mock_p(lhf, shf, vf, R_n, q_l, T_sfc, T_b)
            return (;
                snow = (;
                    κ = FT[0.2],
                    ρ_snow = FT[200.0],
                    z_snow = FT[0.5],
                    q_l = FT[q_l],
                    R_n = FT[R_n],
                    T = FT[T_b],
                    surf_residual_flux = FT[0],
                    turbulent_fluxes = (;
                        lhf = FT[lhf],
                        shf = FT[shf],
                        vapor_flux = FT[vf],
                        T_sfc = FT[T_sfc],
                    ),
                ),
            )
        end

        # (a) Steady dry-sublimation equilibrium at T_0 (1 kg sublimated)
        S0 = FT(10) / _ρ_l
        Sl0 = FT(0)
        U0 = Snow.energy_from_q_l_and_swe(S0, FT(0), ΔS, ps_eq)
        E_sub = FT(1) / Δt
        vf_sub = E_sub / _ρ_l
        lhf_sub = _LH_v0 * E_sub
        Rn_eq = -_LH_s0 * E_sub
        p_a = _mock_p(lhf_sub, FT(0), vf_sub, Rn_eq, FT(0), _T_0, _T_0)
        raw_a = Snow.get_residual_melt_flux(st, nothing, p_a, ps_eq)[1]
        @test abs(raw_a) <= atol_f
        R_req_a = Snow.cap_residual_melt_rate(raw_a, _T_0, _T_0, FT(1))
        Fe_a = Rn_eq + lhf_sub
        sp_a = @inferred Snow.snow_phase_change_split(
            U0,
            S0,
            Sl0,
            vf_sub,
            FT(0),
            Fe_a,
            R_req_a,
            Δt,
            ΔS,
            ps_eq,
        )
        @test sp_a.B isa FT && sp_a.F_wl isa FT
        @test abs(sp_a.B) <= atol_f
        @test abs(sp_a.R) <= atol_f
        @test abs(sp_a.F_wl) <= atol_f
        S_new = S0 - vf_sub * Δt
        Sl_new = Sl0 - sp_a.F_wl * Δt
        U_new = U0 - Fe_a * Δt
        @test S_new ≈ FT(9) / _ρ_l
        @test abs(Sl_new) <= atol_f * Δt
        @test Snow.snow_bulk_temperature(U_new, S_new, FT(0), ΔS, ps_eq) ≈ _T_0

        # (b) Sublimation + excess melt at T_0 (1 kg sub, 1 kg melt)
        Rn_b = -(_LH_s0 + _LH_f0) * E_sub
        p_b = _mock_p(lhf_sub, FT(0), vf_sub, Rn_b, FT(0), _T_0, _T_0)
        raw_b = Snow.get_residual_melt_flux(st, nothing, p_b, ps_eq)[1]
        @test raw_b ≈ -FT(1) / (_ρ_l * Δt)
        R_req_b = Snow.cap_residual_melt_rate(raw_b, _T_0, _T_0, FT(1))
        sp_b = Snow.snow_phase_change_split(
            U0,
            S0,
            Sl0,
            vf_sub,
            FT(0),
            Rn_b + lhf_sub,
            R_req_b,
            Δt,
            ΔS,
            ps_eq,
        )
        @test abs(sp_b.B) <= atol_f
        @test -sp_b.R * Δt ≈ FT(1) / _ρ_l
        @test -sp_b.F_wl * Δt ≈ FT(1) / _ρ_l

        # (c) Snowfall onto wet snow at T_0: zero spurious refreezing
        Sl_e = FT(2) / _ρ_l
        Ue = Snow.energy_from_q_l_and_swe(S0, FT(0.2), ΔS, ps_eq)
        sp_e = Snow.snow_phase_change_split(
            Ue,
            S0,
            Sl_e,
            -FT(1) / (_ρ_l * Δt),
            FT(0),
            _LH_f0 / Δt,
            FT(0),
            Δt,
            ΔS,
            ps_eq,
        )
        @test abs(sp_e.B) <= atol_f
        @test abs(sp_e.F_wl) <= atol_f

        # (d) Mixed-phase q_l = 0.5 & pure-liquid q_l = 1.0 in residual melt,
        # plus rho * L_fus * R_req == scf * min(J, 0) at default & amplified tf.
        p_liq = _mock_p(lhf_sub, FT(0), vf_sub, -lhf_sub, FT(1), _T_0, _T_0)
        @test abs(Snow.get_residual_melt_flux(st, nothing, p_liq, ps_eq)[1]) <=
              atol_f
        p_mix = _mock_p(lhf_sub, FT(0), vf_sub, -lhf_sub, FT(0.5), _T_0, _T_0)
        @test Snow.get_residual_melt_flux(st, nothing, p_mix, ps_eq)[1] ≈
              FT(0.5) * vf_sub
        for (pset, L_f) in ((ps, _L_fus), (ps_amp, _L_fus_amp))
            Tf_i = FT(LP.T_freeze(pset))
            ρ_l_i = FT(LP.ρ_cloud_liq(pset))
            LHf_i = FT(LP.LH_f0(pset))
            scf_i = FT(0.4)
            J_neg = FT(-80)
            p_cap = _mock_p(
                lhf_sub,
                FT(5),
                vf_sub,
                J_neg - lhf_sub - FT(5) - FT(0.7) * LHf_i * E_sub,
                FT(0.3),
                Tf_i,
                Tf_i,
            )
            raw_cap = Snow.get_residual_melt_flux(st, nothing, p_cap, pset)[1]
            R_cap = Snow.cap_residual_melt_rate(raw_cap, Tf_i, Tf_i, scf_i)
            @test ρ_l_i * L_f * R_cap ≈ scf_i * min(J_neg, FT(0)) rtol = rtol_f
            # Positive residual on wet snow at cap -> diagnosed nonzero, R_req=0
            J_pos = FT(40)
            p_pos = _mock_p(lhf_sub, J_pos, vf_sub, -lhf_sub, FT(1), Tf_i, Tf_i)
            raw_pos = Snow.get_residual_melt_flux(st, nothing, p_pos, pset)[1]
            @test ρ_l_i * L_f * raw_pos ≈ J_pos rtol = rtol_f
            @test Snow.cap_residual_melt_rate(raw_pos, Tf_i, Tf_i, scf_i) ==
                  FT(0)
            # Both signs off cap (T_sfc < T_f) -> R_req == 0
            T_cold = Tf_i - FT(0.5)
            @test Snow.cap_residual_melt_rate(raw_cap, T_cold, Tf_i, scf_i) ==
                  FT(0)
            @test Snow.cap_residual_melt_rate(raw_pos, T_cold, Tf_i, scf_i) ==
                  FT(0)
        end

        # (e) Cold bulk (268 K) + 50 W/m^2 surface melt over 1000 s with 0,
        # 0.001, and 0.1 kg/m^2 rain retains ~0.14989 kg/m^2 new melt
        # continuously in both Float32 and Float64; test second step.
        S_cold = FT(0.1)
        U_cold = Snow.energy_from_T_and_swe(S_cold, FT(268), ΔS, ps)
        Fe_cold = FT(-60)
        R_50 = -FT(50) / (_ρ_l * _L_fus)
        m_melt_exp = FT(50) * Δt / _L_fus # ~0.14989 kg/m^2
        @test isapprox(m_melt_exp, FT(0.14989); atol = FT(2e-4))
        Sl_retained = FT[]
        for m_rain in (FT(0), FT(0.001), FT(0.1))
            Fw_r = -m_rain / (_ρ_l * Δt)
            sp_c = Snow.snow_phase_change_split(
                U_cold,
                S_cold,
                FT(0),
                Fw_r,
                Fw_r,
                Fe_cold,
                R_50,
                Δt,
                ΔS,
                ps,
            )
            Sl_1 = -Δt * sp_c.F_wl
            S_1 = S_cold - Δt * Fw_r
            U_1 = U_cold - Δt * Fe_cold
            push!(Sl_retained, Sl_1)
            @test _ρ_l * Sl_1 ≈ m_melt_exp rtol = rtol_f
            @test _ρ_l * sp_c.B * Δt ≈ m_rain rtol = rtol_f atol =
                FT === Float32 ? FT(1e-6) : FT(1e-12)
            # Second step with no melt: prior-step surface melt refreezes
            sp_2a = Snow.snow_phase_change_split(
                U_1,
                S_1,
                Sl_1,
                FT(0),
                FT(0),
                FT(0),
                FT(0),
                Δt,
                ΔS,
                ps,
            )
            @test abs(Sl_1 - Δt * sp_2a.F_wl) <=
                  (FT === Float32 ? FT(1e-7) : FT(1e-15))
            # Second step with continued melt: old refreezes, new is protected
            sp_2b = Snow.snow_phase_change_split(
                U_1,
                S_1,
                Sl_1,
                FT(0),
                FT(0),
                Fe_cold,
                R_50,
                Δt,
                ΔS,
                ps,
            )
            @test _ρ_l * (Sl_1 - Δt * sp_2b.F_wl) ≈ m_melt_exp rtol = rtol_f
        end
        @test abs(Sl_retained[2] - Sl_retained[1]) <=
              (FT === Float32 ? FT(1e-7) : FT(1e-15))
        @test abs(Sl_retained[3] - Sl_retained[1]) <=
              (FT === Float32 ? FT(1e-7) : FT(1e-15))

        # (f) Both external liquid overdraw directions in actual advance
        # Direction 1: runoff + evaporation overdraw (F_wl0 > S_l / dt)
        So1 = FT(0.1)
        Slo1 = FT(0.02)
        Uo1 = Snow.energy_from_T_and_swe(So1, FT(268), ΔS, ps)
        Fw_o1 = FT(0.0201) / Δt # S' = 0.0799
        Fwl0_o1 = FT(0.02002) / Δt # drains 20.02 kg/m^2 > 20 kg/m^2
        sp_o1 = Snow.snow_phase_change_split(
            Uo1,
            So1,
            Slo1,
            Fw_o1,
            Fwl0_o1,
            Fe_cold,
            R_50,
            Δt,
            ΔS,
            ps,
        )
        @test sp_o1.E_l ≈ Slo1 / Δt rtol = rtol_f
        @test sp_o1.A == FT(0)
        @test sp_o1.B == FT(0)
        @test _ρ_l * (Slo1 - Δt * sp_o1.F_wl) ≈ m_melt_exp rtol = rtol_f
        # Direction 2: negative F_wl0 < (S_l - S') / dt
        So2 = FT(0.05)
        Slo2 = FT(0.02)
        Uo2 = Snow.energy_from_T_and_swe(So2, FT(268), ΔS, ps)
        Fw_o2 = FT(0.04) / Δt # S' = 0.01
        Fwl0_o2 = -FT(0.005) / Δt # < (0.02 - 0.01) / dt
        sp_o2 = Snow.snow_phase_change_split(
            Uo2,
            So2,
            Slo2,
            Fw_o2,
            Fwl0_o2,
            FT(0),
            FT(0),
            Δt,
            ΔS,
            ps,
        )
        @test sp_o2.E_l ≈ (Slo2 - sp_o2.S_pred) / Δt rtol = rtol_f
        @test sp_o2.A ≈ sp_o2.S_pred rtol = rtol_f
        @test abs(Slo2 - Δt * sp_o2.F_wl) <=
              (FT === Float32 ? FT(1e-7) : FT(1e-15))

        # (g) Inventory exhaustion, signed freeze, zero/near-zero mass, NaN
        Sc, Slc = FT(2) / _ρ_l, FT(1) / _ρ_l
        Uc = Snow.energy_from_q_l_and_swe(Sc, FT(0.5), ΔS, ps_eq)
        sp_ex = Snow.snow_phase_change_split(
            Uc,
            Sc,
            Slc,
            FT(0),
            FT(0),
            -FT(5) * _LH_f0 / Δt,
            -FT(5) / (_ρ_l * Δt),
            Δt,
            ΔS,
            ps_eq,
        )
        @test sp_ex.R ≈ -FT(1) / (_ρ_l * Δt)
        @test sp_ex.B == FT(0)
        @test Slc - Δt * sp_ex.F_wl ≈ Sc rtol = rtol_f
        # Signed surface freeze R_req > 0 cannot fund bulk melt
        sp_frz = Snow.snow_phase_change_split(
            Uc,
            Sc,
            Slc,
            FT(0),
            FT(0),
            -FT(10) * _LH_f0 / Δt,
            FT(0.8) / (_ρ_l * Δt),
            Δt,
            ΔS,
            ps_eq,
        )
        @test sp_frz.R ≈ FT(0.8) / (_ρ_l * Δt)
        @test sp_frz.B >= -sp_frz.I / Δt
        @test Slc - Δt * sp_frz.F_wl <= Sc - Δt * sp_frz.R + atol_f * Δt
        # Zero mass & near-zero depth
        sp_z = Snow.snow_phase_change_split(
            FT(0),
            FT(0),
            FT(0),
            FT(0),
            FT(0),
            FT(0),
            R_50,
            Δt,
            ΔS,
            ps,
        )
        @test sp_z.R == FT(0) && sp_z.B == FT(0) && sp_z.F_wl == FT(0)
        d_tiny = eps(FT) / FT(2)
        sp_tiny = Snow.snow_phase_change_split(
            FT(0),
            d_tiny,
            FT(0),
            FT(0),
            FT(0),
            FT(0),
            R_50,
            Δt,
            ΔS,
            ps,
        )
        @test isfinite(sp_tiny.B) && isfinite(sp_tiny.F_wl)
        Sl_tiny = -Δt * sp_tiny.F_wl
        @test -eps(FT) <= Sl_tiny <= d_tiny + eps(FT)
        # NaN propagation
        sp_nan = Snow.snow_phase_change_split(
            FT(NaN),
            S0,
            Sl0,
            FT(0),
            FT(0),
            FT(0),
            FT(0),
            Δt,
            ΔS,
            ps,
        )
        @test isnan(sp_nan.B) && isnan(sp_nan.F_wl)

        # (h) Zero-state pure-snowfall onset (1 & 10 um) + both dry controls
        exp_prod_q = clamp(-_cp_i * (_T_f - _T_0) / _L_fus, FT(0), FT(1))
        @test isapprox(exp_prod_q, FT(6.20543e-5); atol = FT(1e-6))
        atol_q = FT(8) * eps(FT)
        for d_um in (FT(1e-6), FT(1e-5))
            Fw_sn = -d_um / Δt
            # Production latent-only snowfall enthalpy (-LH_f0 J/kg)
            Fe_prod = -_ρ_l * _LH_f0 * Fw_sn
            sp_prod = Snow.snow_phase_change_split(
                FT(0),
                FT(0),
                FT(0),
                Fw_sn,
                FT(0),
                Fe_prod,
                FT(0),
                Δt,
                ΔS,
                ps,
            )
            @test isapprox(
                (-Δt * sp_prod.F_wl) / d_um,
                exp_prod_q;
                atol = atol_q,
            )
            # Dry control 1: snowfall carrying h_i at T_freeze
            Fe_hi = _ρ_l * (_cp_i * (_T_f - _T_0) - _LH_f0) * Fw_sn
            sp_hi = Snow.snow_phase_change_split(
                FT(0),
                FT(0),
                FT(0),
                Fw_sn,
                FT(0),
                Fe_hi,
                FT(0),
                Δt,
                ΔS,
                ps,
            )
            @test abs((-Δt * sp_hi.F_wl) / d_um) <= atol_q
            # Dry control 2: T_freeze == T_0
            sp_eq_on = Snow.snow_phase_change_split(
                FT(0),
                FT(0),
                FT(0),
                Fw_sn,
                FT(0),
                Fe_prod,
                FT(0),
                Δt,
                ΔS,
                ps_eq,
            )
            @test abs((-Δt * sp_eq_on.F_wl) / d_um) <= atol_q
        end

        # (h2) Freezing-referenced virtual heat capacity U <-> T, sub-eps q_l,
        # affine slope dU_f/dA = rho * L_fus, shallow depth, init constraint,
        # and phase_change_flux delegation.
        @test Snow.liquid_mass_fraction(eps(FT) / FT(2), eps(FT) / FT(4)) ≈
              FT(0.5)
        @test Snow.liquid_mass_fraction(FT(0), FT(0)) === FT(0)
        @test Snow.liquid_mass_fraction(FT(-1e-6), FT(0)) === FT(0)
        @test isnan(Snow.liquid_mass_fraction(FT(NaN), FT(0)))
        @test Snow.snow_bulk_temperature(FT(0), FT(0), FT(0), ΔS, ps) === _T_f
        @test Snow.snow_bulk_temperature(FT(0), FT(0), FT(0), FT(0), ps) ===
              _T_f
        @test isnan(
            Snow.snow_bulk_temperature(FT(NaN), FT(0), FT(0), FT(0), ps),
        )
        @test isnan(
            Snow.snow_bulk_temperature(FT(0), FT(0), FT(0), FT(NaN), ps),
        )
        @test isnan(Snow.cap_residual_melt_rate(FT(-1), FT(NaN), _T_f, FT(1)))
        @test isnan(
            Snow.cap_residual_melt_rate(FT(NaN), _T_f - FT(1), _T_f, FT(1)),
        )
        for pset in (ps, ps_eq, ps_amp)
            Tf_i = FT(LP.T_freeze(pset))
            Lf_i = FT(Snow.fusion_latent_heat(pset))
            # U_f independent of ΔS and affine slope ρ * L_fus
            for s_v in (FT(0), eps(FT) / FT(2), FT(1e-6), FT(1e-2), FT(1.0))
                u0 = Snow.energy_from_q_l_and_swe(s_v, FT(0.3), FT(0), pset)
                u1 = Snow.energy_from_q_l_and_swe(s_v, FT(0.3), ΔS, pset)
                @test u0 === u1
                if s_v > FT(0)
                    da = s_v * FT(0.5)
                    uf_lo = Snow.snow_freezing_energy(s_v, FT(0), pset)
                    uf_hi = Snow.snow_freezing_energy(s_v, da, pset)
                    @test (uf_hi - uf_lo) ≈ _ρ_l * Lf_i * da rtol =
                        FT === Float32 ? FT(1e-5) : FT(1e-12)
                end
            end
            # Round-trip U <-> T across S, ΔS, and mixed-phase q_l
            for ds_v in (FT(0), ΔS),
                s_v in (FT(0), eps(FT) / FT(10), FT(1e-6), FT(1.0)),
                T_v in (FT(240), FT(270), Tf_i, FT(275))

                (ds_v == FT(0) && s_v == FT(0)) && continue
                q_v = T_v > Tf_i ? FT(1) : FT(0)
                U_v = Snow.energy_from_T_and_swe(s_v, T_v, ds_v, pset)
                @test Snow.snow_bulk_temperature(U_v, s_v, q_v, ds_v, pset) ≈
                      T_v atol = FT(2) * eps(T_v)
                q_m = FT(0.3)
                A_m = s_v * q_m
                U_m =
                    Snow.snow_freezing_energy(s_v, A_m, pset) +
                    Snow.snow_heat_capacity(s_v, A_m, ds_v, pset) * (T_v - Tf_i)
                @test Snow.snow_bulk_temperature(U_m, s_v, q_m, ds_v, pset) ≈
                      T_v atol = FT(4) * eps(T_v)
            end
        end
        # Shallow surface_temp_scaling_length accuracy & z <= 0
        κ_st = FT(pi * _cp_i)
        ρ_st = FT(86400)
        @test Snow.surface_temp_scaling_length(κ_st, ρ_st, FT(1e-7), ps) ≈
              FT(1e-7) rtol = FT(1e-5)
        @test Snow.surface_temp_scaling_length(κ_st, ρ_st, FT(0), ps) === FT(0)
        @test Snow.surface_temp_scaling_length(κ_st, ρ_st, FT(-1e-6), ps) ===
              FT(0)
        # Initialization temperature constraint for trace & absent snow
        @test ClimaLand.Simulations.enforce_snow_temperature_constraint(
            eps(FT) / FT(2),
            FT(280),
            _T_f,
        ) === _T_f
        @test ClimaLand.Simulations.enforce_snow_temperature_constraint(
            eps(FT) / FT(2),
            FT(260),
            _T_f,
        ) === FT(260)
        @test ClimaLand.Simulations.enforce_snow_temperature_constraint(
            FT(0),
            FT(260),
            _T_f,
        ) === _T_f
        # Exported phase_change_flux delegates to snow_phase_change_split.B
        @test Snow.phase_change_flux(
            Uc,
            Sc,
            FT(0.5),
            FT(-100),
            Δt,
            ΔS,
            ps_eq,
        ) === Snow.snow_phase_change_split(
            Uc,
            Sc,
            Sc * FT(0.5),
            FT(0),
            FT(0),
            FT(-100),
            FT(0),
            Δt,
            ΔS,
            ps_eq,
        ).B

        # (i) surface_temperature_newton_update: default bitwise, E>0 & E<0
        sfp = LP.surface_fluxes_parameters(ps)
        tp = LP.thermodynamic_parameters(ps)
        _σ = FT(LP.Stefan(ps))
        _LH_f0_d = FT(LP.LH_f0(ps))
        T_ref = FT(265)
        P_atm = FT(101325)
        rm = SurfaceFluxes.ConstantRoughnessParams(FT(1e-3), FT(1e-3))
        gust = SurfaceFluxes.ConstantGustinessSpec(FT(1))
        ref_lvl = SurfaceFluxes.ReferenceAboveSurface()
        function _capture_inputs(q_atm)
            box_in = Ref{Any}(nothing)
            function _cb(ζ, pset, tpar, inputs, args...)
                isnothing(box_in[]) && (box_in[] = inputs)
                return T_ref
            end
            ClimaLand.turbulent_fluxes_at_a_point(
                Val((:lhf,)),
                P_atm,
                T_ref,
                q_atm,
                FT(3),
                FT(10),
                T_ref,
                FT(0.002),
                rm,
                _cb,
                nothing,
                FT(0),
                FT(0),
                nothing,
                nothing,
                gust,
                ref_lvl,
                ps,
            )
            return box_in[]
        end
        g_h = FT(0.01)
        ρ_s = FT(1.3)
        q_s = FT(0.002)
        dq = FT(1.5e-4)
        r_th = FT(0.5)
        ϵ_s = FT(0.98)
        LW_d_t = _σ * T_ref^4

        # Sublimation (E > 0): dry air q_atm < q_s
        in_sub = _capture_inputs(FT(0.0005))
        E_s = SurfaceFluxes.evaporation(
            sfp,
            in_sub,
            g_h,
            SurfaceFluxes.interior_vapor_specific_humidity(in_sub),
            q_s,
            ρ_s,
            in_sub.moisture_model,
        )
        L_s = SurfaceFluxes.latent_heat_flux(
            sfp,
            in_sub,
            E_s,
            in_sub.moisture_model,
        )
        H_s = SurfaceFluxes.sensible_heat_flux(
            sfp,
            in_sub,
            g_h,
            in_sub.T_int,
            T_ref,
            ρ_s,
            E_s,
        )
        @test E_s > FT(0)
        @test L_s ≈ Thermodynamics.Parameters.LH_v0(tp) * E_s rtol = rtol_f
        SW_bal = -(L_s + H_s + _LH_f0_d * E_s)
        T_def = @inferred ClimaLand.surface_temperature_newton_update(
            in_sub,
            sfp,
            tp,
            g_h,
            ρ_s,
            q_s,
            dq,
            T_ref,
            r_th,
            FT(280),
            ϵ_s,
            _σ,
            SW_bal,
            LW_d_t,
        )
        T_f0 = ClimaLand.surface_temperature_newton_update(
            in_sub,
            sfp,
            tp,
            g_h,
            ρ_s,
            q_s,
            dq,
            T_ref,
            r_th,
            FT(280),
            ϵ_s,
            _σ,
            SW_bal,
            LW_d_t,
            FT(0),
        )
        T_f1 = ClimaLand.surface_temperature_newton_update(
            in_sub,
            sfp,
            tp,
            g_h,
            ρ_s,
            q_s,
            dq,
            T_ref,
            r_th,
            FT(280),
            ϵ_s,
            _σ,
            SW_bal,
            LW_d_t,
            FT(1),
        )
        _LH_v0_d = Thermodynamics.Parameters.LH_v0(tp)
        _cp_d = Thermodynamics.Parameters.cp_d(tp)
        LW_n_t = -ϵ_s * (LW_d_t - _σ * T_ref^4)
        F_orig = SW_bal + LW_n_t + L_s + H_s
        dF_orig = 4 * ϵ_s * _σ * T_ref^3 + ρ_s * g_h * (_LH_v0_d * dq + _cp_d)
        T_orig = clamp(
            T_ref - (r_th * F_orig + (T_ref - T_ref)) / (r_th * dF_orig + 1),
            T_ref / 2,
            FT(280),
        )
        @test T_def === T_orig
        @test T_def === T_f0
        @test T_f1 ≈ T_ref atol = FT === Float32 ? FT(1e-4) : FT(1e-12)
        @test T_f1 < T_f0
        # Nonzero-residual Newton step exercises ∂F∂T with (LH_v0 + LH_f0)
        SW_pert = SW_bal - FT(10)
        T_f1_p = ClimaLand.surface_temperature_newton_update(
            in_sub,
            sfp,
            tp,
            g_h,
            ρ_s,
            q_s,
            dq,
            T_ref,
            r_th,
            FT(280),
            ϵ_s,
            _σ,
            SW_pert,
            LW_d_t,
            FT(1),
        )
        F_p = SW_pert + LW_n_t + L_s + H_s + _LH_f0_d * E_s
        dF_p =
            4 * ϵ_s * _σ * T_ref^3 +
            ρ_s * g_h * ((_LH_v0_d + _LH_f0_d) * dq + _cp_d)
        T_p_ref =
            clamp(T_ref - r_th * F_p / (r_th * dF_p + 1), T_ref / 2, FT(280))
        @test T_f1_p ≈ T_p_ref atol = FT(8) * eps(T_ref)

        # Frost deposition (E < 0): moist air q_atm > q_s -> warms skin
        in_dep = _capture_inputs(FT(0.004))
        E_dep = SurfaceFluxes.evaporation(
            sfp,
            in_dep,
            g_h,
            SurfaceFluxes.interior_vapor_specific_humidity(in_dep),
            q_s,
            ρ_s,
            in_dep.moisture_model,
        )
        @test E_dep < FT(0)
        T_dep0 = ClimaLand.surface_temperature_newton_update(
            in_dep,
            sfp,
            tp,
            g_h,
            ρ_s,
            q_s,
            dq,
            T_ref,
            r_th,
            FT(280),
            ϵ_s,
            _σ,
            FT(0),
            LW_d_t,
            FT(0),
        )
        T_dep1 = ClimaLand.surface_temperature_newton_update(
            in_dep,
            sfp,
            tp,
            g_h,
            ρ_s,
            q_s,
            dq,
            T_ref,
            r_th,
            FT(280),
            ϵ_s,
            _σ,
            FT(0),
            LW_d_t,
            FT(1),
        )
        @test T_dep1 > T_dep0

        # (j) ForwardDiff.Dual on U, R_req, f_ice & 0 B CPU broadcast sentinel
        d1(x) = ForwardDiff.Dual{Nothing}(x, one(x))
        D = ForwardDiff.Dual{Nothing, FT, 1}
        F_rm_d = -FT(0.1) / (_ρ_l * Δt)
        dR = @inferred Snow.snow_total_liquid_water_flux(
            U_cold,
            S_cold,
            FT(0),
            FT(0),
            FT(0),
            Fe_cold,
            d1(F_rm_d),
            Δt,
            ΔS,
            ps,
        )
        @test dR isa D && ForwardDiff.partials(dR, 1) == FT(1)
        dB = @inferred Snow.snow_bulk_phase_change_flux(
            d1(Uc),
            Sc,
            Slc,
            FT(0),
            FT(0),
            FT(0),
            FT(0),
            Δt,
            ΔS,
            ps_eq,
        )
        @test dB isa D
        dB_exp = -one(FT) / (Δt * _ρ_l * _LH_f0)
        @test ForwardDiff.partials(dB, 1) ≈ dB_exp rtol = rtol_f
        dt_fi = @inferred ClimaLand.surface_temperature_newton_update(
            in_sub,
            sfp,
            tp,
            g_h,
            ρ_s,
            q_s,
            dq,
            T_ref,
            r_th,
            FT(280),
            ϵ_s,
            _σ,
            SW_bal,
            LW_d_t,
            d1(FT(0.5)),
        )
        @test dt_fi isa D && ForwardDiff.partials(dt_fi, 1) < FT(0)

        if ClimaComms.device() isa ClimaComms.CPUSingleThreaded &&
           Base.JLOptions().check_bounds != 1 &&
           Base.JLOptions().opt_level >= 1
            ctx =
                ClimaComms.SingletonCommsContext(ClimaComms.CPUSingleThreaded())
            pl = ClimaLand.Domains.Plane(;
                xlim = (FT(0), FT(100)),
                ylim = (FT(0), FT(100)),
                nelements = (2, 2),
                periodic = (true, true),
                context = ctx,
            )
            sfc = pl.space.surface
            Y_fv =
                ClimaCore.Fields.FieldVector(; S = ClimaCore.Fields.zeros(sfc))
            @test Snow.get_residual_melt_flux(st_bulk, Y_fv, p_a, ps_eq) ===
                  FT(0)
            coords = ClimaCore.Fields.coordinate_field(sfc)
            Sf = @. FT(0.05) + FT(0.001) * coords.x
            Slf = @. FT(0.01) + FT(0.0001) * coords.y
            Uf = @. Snow.energy_from_T_and_swe(Sf, FT(268), ΔS, ps)
            Fwf = @. FT(-1e-7) * (one(FT) + FT(0.01) * coords.x)
            Fef = @. FT(-50) + FT(0.2) * coords.y
            Rf = @. -FT(40) / (_ρ_l * _L_fus) * (one(FT) + FT(0.005) * coords.x)
            out_f = ClimaCore.Fields.zeros(sfc)
            @noinline function _alloc_b(o, u, s, sl, fw, fwl, fe, r, dt, ds, e)
                @. o = Snow.snow_bulk_phase_change_flux(
                    u,
                    s,
                    sl,
                    fw,
                    fwl,
                    fe,
                    r,
                    dt,
                    ds,
                    e,
                )
                return @allocated @. o = Snow.snow_bulk_phase_change_flux(
                    u,
                    s,
                    sl,
                    fw,
                    fwl,
                    fe,
                    r,
                    dt,
                    ds,
                    e,
                )
            end
            @noinline function _alloc_l(o, u, s, sl, fw, fwl, fe, r, dt, ds, e)
                @. o = Snow.snow_total_liquid_water_flux(
                    u,
                    s,
                    sl,
                    fw,
                    fwl,
                    fe,
                    r,
                    dt,
                    ds,
                    e,
                )
                return @allocated @. o = Snow.snow_total_liquid_water_flux(
                    u,
                    s,
                    sl,
                    fw,
                    fwl,
                    fe,
                    r,
                    dt,
                    ds,
                    e,
                )
            end
            _alloc_b(out_f, Uf, Sf, Slf, Fwf, Fwf, Fef, Rf, Δt, ΔS, ps)
            @test _alloc_b(out_f, Uf, Sf, Slf, Fwf, Fwf, Fef, Rf, Δt, ΔS, ps) ==
                  0
            _alloc_l(out_f, Uf, Sf, Slf, Fwf, Fwf, Fef, Rf, Δt, ΔS, ps)
            @test _alloc_l(out_f, Uf, Sf, Slf, Fwf, Fwf, Fef, Rf, Δt, ΔS, ps) ==
                  0
            r_sc = Snow.drained_liquid_to_ice_ratio(FT(200), FT(0.08), ps)
            @noinline function _alloc_ro(o, s, sl, z, ks, dt, rm_)
                @. o =
                    Snow.compute_water_runoff_from_ratio(s, sl, z, ks, dt, rm_)
                return @allocated @. o =
                    Snow.compute_water_runoff_from_ratio(s, sl, z, ks, dt, rm_)
            end
            _alloc_ro(out_f, Sf, Slf, Sf, FT(1e-3), Δt, r_sc)
            @test _alloc_ro(out_f, Sf, Slf, Sf, FT(1e-3), Δt, r_sc) == 0
        end
    end

    @testset "MinimumDensityModel drained-state runoff, FT = $FT" begin
        ps = LP.LandParameters(toml_dict)
        _ρ_l = FT(LP.ρ_cloud_liq(ps))
        _T_f = FT(LP.T_freeze(ps))
        rtol_f = FT === Float32 ? FT(1e-5) : FT(1e-12)
        ρ_min = FT(200)
        θ_r = FT(0.08)
        b = ρ_min / _ρ_l
        r_def = @inferred Snow.drained_liquid_to_ice_ratio(ρ_min, θ_r, ps)
        @test r_def isa FT
        @test isapprox(r_def, FT(0.2739450111); atol = FT(1e-6))
        q_star = r_def / (one(FT) + r_def)
        @test isapprox(q_star, FT(0.21503676); atol = FT(1e-6))
        @test q_star * (b + (one(FT) - b) * q_star) ≈ θ_r rtol = rtol_f
        # Exact onset parity with θ_r * ρ_l / ρ_snow at q = q_star
        ρ_at_q = ρ_min + (_ρ_l - ρ_min) * q_star
        @test θ_r * _ρ_l / ρ_at_q ≈ q_star rtol = rtol_f
        Ksat = FT(1e-3)
        Δt = FT(3600)
        # Below/at/above threshold & one-step drainage at τ = Δt (no overshoot)
        S_1 = FT(1.0)
        @test Snow.compute_water_runoff_from_ratio(
            S_1,
            S_1 * (q_star - FT(1e-3)),
            FT(0.5),
            Ksat,
            Δt,
            r_def,
        ) == FT(0)
        ro_half = Snow.compute_water_runoff_from_ratio(
            S_1,
            FT(0.5),
            FT(0.5),
            Ksat,
            Δt,
            r_def,
        )
        Sl_after = FT(0.5) + Δt * ro_half
        S_after = S_1 + Δt * ro_half
        @test Sl_after / S_after ≈ q_star rtol = rtol_f
        @test (S_after - Sl_after) ≈ FT(0.5) rtol = rtol_f
        # Dry, fully liquid, disappearing ice, roundoff bounds, NaN propagation
        @test Snow.compute_water_runoff_from_ratio(
            S_1,
            FT(0),
            FT(0.5),
            Ksat,
            Δt,
            r_def,
        ) == FT(0)
        @test Snow.compute_water_runoff_from_ratio(
            FT(0.1),
            FT(0.1),
            FT(0.1),
            Ksat,
            Δt,
            r_def,
        ) ≈ -FT(0.1) / Δt rtol = rtol_f
        @test Snow.compute_water_runoff_from_ratio(
            FT(0.1),
            FT(0.1001),
            FT(0.1),
            Ksat,
            Δt,
            r_def,
        ) ≈ -FT(0.1) / Δt rtol = rtol_f
        @test Snow.compute_water_runoff_from_ratio(
            FT(0.1),
            FT(-1e-6),
            FT(0.1),
            Ksat,
            Δt,
            r_def,
        ) == FT(0)
        @test isnan(
            Snow.compute_water_runoff_from_ratio(
                FT(NaN),
                FT(0.05),
                FT(0.1),
                Ksat,
                Δt,
                r_def,
            ),
        )
        @test isnan(
            Snow.compute_water_runoff_from_ratio(
                FT(0.1),
                FT(NaN),
                FT(0.1),
                Ksat,
                Δt,
                r_def,
            ),
        )
        # Nondefault ρ_min, θ_r = 0, near-unity θ_r = prevfloat(1)
        @test Snow.drained_liquid_to_ice_ratio(ρ_min, FT(0), ps) === FT(0)
        for rm_v in (FT(50), FT(500), _ρ_l)
            rv = Snow.drained_liquid_to_ice_ratio(rm_v, θ_r, ps)
            qv = rv / (one(FT) + rv)
            bv = rm_v / _ρ_l
            @test qv * (bv + (one(FT) - bv) * qv) ≈ θ_r rtol = rtol_f
        end
        r_near1 =
            Snow.drained_liquid_to_ice_ratio(FT(50), prevfloat(one(FT)), ps)
        @test isfinite(r_near1) && r_near1 > FT(0)
        @test_throws AssertionError Snow.drained_liquid_to_ice_ratio(
            ρ_min,
            one(FT),
            ps,
        )
        @test_throws AssertionError Snow.drained_liquid_to_ice_ratio(
            ρ_min,
            FT(-0.01),
            ps,
        )
        @test_throws AssertionError Snow.drained_liquid_to_ice_ratio(
            FT(0),
            θ_r,
            ps,
        )
        @test_throws AssertionError Snow.drained_liquid_to_ice_ratio(
            FT(2) * _ρ_l,
            θ_r,
            ps,
        )
        # T_freeze ULP neighbors give identical runoff on MinimumDensityModel
        dm = Snow.MinimumDensityModel(ρ_min)
        dd = _DummySnowDensityModel{FT}()
        pars = (; Ksat, Δt, θ_r, earth_param_set = ps)
        Ym = (; snow = (; S = FT[1.0], S_l = FT[0.1]))
        ro_out = FT[0]
        vals_T = FT[]
        for Tv in (prevfloat(_T_f), _T_f, nextfloat(_T_f))
            pm = (; snow = (; T = FT[Tv], ρ_snow = FT[280], z_snow = FT[0.5]))
            Snow._update_water_runoff!(ro_out, dm, Ym, pm, pars)
            push!(vals_T, ro_out[1])
        end
        @test vals_T[1] === vals_T[2] === vals_T[3] && vals_T[1] == FT(0)
        # Invalid Ksat / Δt guards
        pm_t = (; snow = (; T = FT[_T_f], ρ_snow = FT[280], z_snow = FT[0.5]))
        @test_throws AssertionError Snow._update_water_runoff!(
            ro_out,
            dm,
            Ym,
            pm_t,
            (; Ksat = FT(0), Δt, θ_r, earth_param_set = ps),
        )
        @test_throws AssertionError Snow._update_water_runoff!(
            ro_out,
            dm,
            Ym,
            pm_t,
            (; Ksat, Δt = FT(0), θ_r, earth_param_set = ps),
        )
        # Fallback parity for non-MinimumDensityModel
        pm_hi = (;
            snow = (;
                T = FT[nextfloat(_T_f)],
                ρ_snow = FT[280],
                z_snow = FT[0.5],
            ),
        )
        Snow._update_water_runoff!(ro_out, dd, Ym, pm_hi, pars)
        @test ro_out[1] === Snow.compute_water_runoff(
            FT(1.0),
            FT(0.1),
            nextfloat(_T_f),
            FT(280),
            FT(0.5),
            Ksat,
            Δt,
            θ_r,
            ps,
        )
        # ForwardDiff.Dual on S_l and θ_r
        d1(x) = ForwardDiff.Dual{Nothing}(x, one(x))
        D = ForwardDiff.Dual{Nothing, FT, 1}
        dro = @inferred Snow.compute_water_runoff_from_ratio(
            S_1,
            d1(FT(0.5)),
            FT(0.5),
            Ksat,
            Δt,
            r_def,
        )
        @test dro isa D
        @test ForwardDiff.partials(dro, 1) ≈ -(one(FT) + r_def) / Δt rtol =
            rtol_f
        dr = @inferred Snow.drained_liquid_to_ice_ratio(ρ_min, d1(θ_r), ps)
        @test dr isa D && ForwardDiff.partials(dr, 1) > FT(0)
    end
end
