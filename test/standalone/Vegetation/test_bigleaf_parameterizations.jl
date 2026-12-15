using Test
import ClimaComms
ClimaComms.@import_required_backends
import ClimaParams as CP
using ClimaLand.Canopy
using Thermodynamics
using ClimaCore
import ClimaLand
import ClimaLand.Parameters as LP
using Dates

for FT in (Float32, Float64)
    toml_dict = LP.create_toml_dict(FT)
    earth_param_set = LP.LandParameters(toml_dict)
    @testset "Big Leaf Parameterizations, FT = $FT" begin
        # Test with defaults
        ARparams = AutotrophicRespirationParameters(toml_dict)
        RTparams = BeerLambertParameters(
            toml_dict;
            G_Function = ConstantGFunction(CP.float_type(toml_dict)(0.5)),
            α_PAR_leaf = 0.1,
            α_NIR_leaf = 0.4,
            Ω = 1,
        )
        RT = BeerLambertModel{FT}(RTparams)
        is_c3 = FT(1) # set the photosynthesis mechanism to C3
        photosynthesisparams = FarquharParameters(
            toml_dict;
            fractional_c3 = is_c3,
            Vcmax25 = FT(5e-5),
        )
        stomatal_g_params = MedlynConductanceParameters(toml_dict; g1 = 790)

        LAI = FT(5.0) # m2 (leaf) m-2 (ground)
        RAI = FT(1.0)
        SAI = FT(1.0)
        thermo_params = LP.thermodynamic_parameters(earth_param_set)
        c = FT(LP.light_speed(earth_param_set))
        h = FT(LP.planck_constant(earth_param_set))
        N_a = FT(LP.avogadro_constant(earth_param_set))
        λ = FT(5e-7) # m (500 nm)
        energy_per_photon = h * c / λ
        sc = toml_dict["low_water_pressure_sensitivity"]
        pc = toml_dict["moisture_stress_ref_water_pressure"]

        # Drivers
        T = FT(290) # K
        P = FT(101250) #Pa
        q = FT(0.02)
        VPD = max(
            Thermodynamics.vapor_pressure_deficit(thermo_params, T, P, q),
            FT(0),
        ) #Pa
        p_l = FT(-2e6) # Pa
        ca = FT(4.11e-4) # mol/mol
        R = FT(LP.gas_constant(earth_param_set))
        θs = FT.(Array(0:0.1:(π / 2)))
        SW(θs) = cos.(θs) * FT.(500) # W/m^2
        K = extinction_coeff.(RTparams.G_Function, cos.(θs))
        α_soil_PAR = FT(0.2)
        output = canopy_sw_rt_beer_lambert.(
            RTparams.G_Function,
            cos.(θs),
            RTparams.Ω,
            RTparams.α_PAR_leaf,
            LAI,
            α_soil_PAR,
        )
        FAPAR = getproperty.(output, :abs)
        FTPAR = getproperty.(output, :trans)
        FRPAR = getproperty.(output, :refl)
        τ_canopy = @. exp(-K * LAI * RTparams.Ω)
        α_canopy = @. RTparams.α_PAR_leaf * (1 - τ_canopy)
        @test all(@. FTPAR ≈ τ_canopy / (1 - α_canopy * α_soil_PAR))
        @test all(@. FRPAR ≈ FT(1) - FAPAR - FTPAR * (1 - α_soil_PAR))

        @test all(
            @. FAPAR ≈
               (1 - RTparams.α_PAR_leaf) *
               (1 - τ_canopy) *
               (1 + α_soil_PAR * FTPAR)
        )
        To = photosynthesisparams.To
        Vcmax =
            photosynthesisparams.Vcmax25 *
            arrhenius_function(T, To, R, photosynthesisparams.ΔHVcmax)
        Kc = ClimaLand.Canopy.MM_Kc(
            photosynthesisparams.Kc25,
            photosynthesisparams.ΔHkc,
            T,
            To,
            R,
        )
        Ko = ClimaLand.Canopy.MM_Ko(
            photosynthesisparams.Ko25,
            photosynthesisparams.ΔHko,
            T,
            To,
            R,
        )
        Γstar = ClimaLand.Canopy.co2_compensation_farquhar(
            photosynthesisparams.Γstar25,
            photosynthesisparams.ΔHΓstar,
            T,
            To,
            R,
        )

        @test photosynthesisparams.Kc25 *
              arrhenius_function(T, To, R, photosynthesisparams.ΔHkc) ≈ Kc
        @test photosynthesisparams.Ko25 *
              arrhenius_function(T, To, R, photosynthesisparams.ΔHko) ≈ Ko
        @test photosynthesisparams.Γstar25 *
              arrhenius_function(T, To, R, photosynthesisparams.ΔHΓstar) ≈ Γstar
        @test photosynthesisparams.Vcmax25 *
              arrhenius_function(T, To, R, photosynthesisparams.ΔHVcmax) ≈ Vcmax

        m_t = medlyn_term(stomatal_g_params.g1, T, P, q, thermo_params)

        @test m_t == 1 + stomatal_g_params.g1 / sqrt(sqrt(eps(FT)) + VPD)
        ci = ClimaLand.Canopy.intercellular_co2_farquhar(ca, Γstar, m_t)
        @test ci == ca * (1 - 1 / m_t)
        @test ClimaLand.Canopy.intercellular_co2_farquhar(ca, FT(1), m_t) ==
              FT(1)
        Kmm = @. Kc * (1 + photosynthesisparams.oi / Ko)
        Ac = ClimaLand.Canopy.rubisco_assimilation_farquhar(
            photosynthesisparams.is_c3,
            Vcmax,
            ci,
            Γstar,
            Kmm,
        )
        @test Ac ==
              Vcmax * (ci - Γstar) /
              (ci + Kc * (1 + photosynthesisparams.oi / Ko))
        Jmax = ClimaLand.Canopy.max_electron_transport_farquhar(
            photosynthesisparams.Vcmax25,
            photosynthesisparams.ΔHJmax,
            T,
            To,
            R,
        )
        @test Jmax ==
              photosynthesisparams.Vcmax25 *
              FT(exp(1)) *
              arrhenius_function(T, To, R, photosynthesisparams.ΔHJmax)
        APAR = FT(1)
        J = ClimaLand.Canopy.electron_transport_farquhar.(
            APAR,
            Jmax,
            photosynthesisparams.θj,
            photosynthesisparams.ϕ,
        ) # mol m-2 s-1
        @test all(
            @.(
                photosynthesisparams.θj * J^2 -
                (photosynthesisparams.ϕ * APAR / 2 + Jmax) * J +
                photosynthesisparams.ϕ * APAR / 2 * Jmax < eps(FT)
            ),
        )

        Aj = ClimaLand.Canopy.light_assimilation_farquhar.(
            Ref(photosynthesisparams.is_c3),
            J,
            ci,
            Γstar,
        )
        @test all(@.(Aj == J * (ci - Γstar) / (4 * (ci + 2 * Γstar))))
        β = compute_tuzet_moisture_stress(p_l, pc, sc)
        @test β == (1 + exp(sc * pc)) / (1 + exp(sc * (p_l - pc)))
        #    C4 tests

        is_c3 = 0.0
        (;
            Q10,
            s1,
            s2,
            s3,
            s4,
            s5,
            s6,
            Vcmax25,
            ΔHVcmax,
            E,
            fC4,
            fC3,
            To,
            ΔHRd,
        ) = photosynthesisparams
        @test ClimaLand.Canopy.compute_Vcmax_farquhar(
            is_c3,
            Vcmax25,
            T,
            R,
            To,
            ΔHVcmax,
            Q10,
            s1,
            s2,
            s3,
            s4,
        ) ==
              Vcmax25 * Q10^((T - To) / 10) / (1 + exp(s1 * (T - s2))) /
              (1 + exp(s3 * (s4 - T)))
        Kmm = @. Kc * (1 + photosynthesisparams.oi / Ko)
        @test ClimaLand.Canopy.rubisco_assimilation_farquhar(
            is_c3,
            Vcmax,
            ci,
            Γstar,
            Kmm,
        ) == Vcmax
        @test ClimaLand.Canopy.light_assimilation_farquhar(
            is_c3,
            J,
            ci,
            Γstar,
            APAR,
            E,
        ) == APAR * E

        Rd = ClimaLand.Canopy.dark_respiration_farquhar(
            is_c3,
            Vcmax25,
            β,
            T,
            R,
            To,
            fC3,
            ΔHRd,
            Q10,
            s5,
            s6,
            fC4,
        )
        @test Rd ≈
              photosynthesisparams.Vcmax25 * β * fC4 * Q10^((T - To) / 10) /
              (1 + exp(s5 * (T - s6)))
        A = ClimaLand.Canopy.gross_photosynthesis.(Ac, Aj)
        An = ClimaLand.Canopy.net_photosynthesis.(A .* β, Rd)
        stomatal_conductance = medlyn_conductance.(
            stomatal_g_params.g0,
            stomatal_g_params.Drel,
            m_t,
            An,
            ca,
        )
        @test all(
            @.(
                stomatal_conductance ≈ (
                    stomatal_g_params.g0 +
                    stomatal_g_params.Drel * m_t * (An / ca)
                )
            ),
        )

        @test all(
            @.(
                ClimaLand.Canopy.conductance_molar_flux_to_m_per_s(
                    stomatal_conductance,
                    T,
                    R,
                    P,
                ) ≈ stomatal_conductance * R * T / P
            ),
        )

        # Tests for Autotrophic Respiration parameterisation
        ARmodel = AutotrophicRespirationModel{FT}(ARparams)
        Rd_canopy = Rd * LAI
        GPP_canopy = A .* β .* LAI
        Ra = ClimaLand.Canopy.compute_autrophic_respiration.(
            ARmodel,
            SAI,
            RAI,
            GPP_canopy,
            Rd_canopy,
            T,
        )
        f_T = ARparams.Q10^((T - ARparams.T_ref) / FT(10))
        Rpm = @. Rd_canopy +
           f_T * (ARparams.Rd_ref * RAI + ARparams.Rd_ref * ARparams.μs * SAI)
        Rg = @. ARparams.Rel * max(GPP_canopy - Rpm, FT(0))
        @test all(@.(Ra ≈ Rpm + Rg))
        # Rd has its own temperature response: Q10 scales only roots and stems
        ARmodel_Q10 = AutotrophicRespirationModel{FT}(
            AutotrophicRespirationParameters(toml_dict; Q10 = FT(2)),
        )
        f_T_Q10 = FT(2)^((T - ARparams.T_ref) / FT(10))
        @test !(f_T_Q10 ≈ 1)
        Rpm_Q10 = @. Rd_canopy +
           f_T_Q10 *
           (ARparams.Rd_ref * RAI + ARparams.Rd_ref * ARparams.μs * SAI)
        @test all(
            @.(
                ClimaLand.Canopy.compute_autrophic_respiration(
                    ARmodel_Q10,
                    SAI,
                    RAI,
                    GPP_canopy,
                    Rd_canopy,
                    T,
                ) ≈ Rpm_Q10 + ARparams.Rel * max(GPP_canopy - Rpm_Q10, FT(0))
            ),
        )
        @test all(
            @.(
                ClimaLand.Canopy.plant_respiration_growth(
                    ARparams.Rel,
                    GPP_canopy,
                    Rpm,
                ) ≈ Rg
            ),
        )

    end
    @testset "Environmental BL, FT = $FT" begin
        domain = ClimaLand.Domains.global_box_domain(FT)
        BL_model = ClimaLand.Canopy.EnvBeerLambertModel{FT}(
            ClimaLand.Domains.obtain_surface_domain(domain),
            toml_dict,
        )
        cds = ClimaLand.Domains.coordinates(domain)
        latitude = cds.surface.lat
        longitude = cds.surface.long
        insol_params = earth_param_set.insol_params
        cos_zenith_angle =
            (t, s) -> ClimaLand.default_cos_zenith_angle(
                t,
                s;
                latitude = latitude,
                longitude = longitude,
                insol_params = insol_params,
            )
        t = 0
        s = DateTime(2008)+Month(3)
        μ = Base.materialize(cos_zenith_angle(t, s))
        α_g = FT(0.2)
        LAI = FT(1)
        f_diff = FT(0.4)
        @test BL_model.parameters.G_Function isa ClimaLand.Canopy.EnvGFunction
        G = ClimaCore.Fields.zeros(domain.space.surface)
        @. G =
            (1 - toml_dict["sum_fvh"]) * 1/2 +
            toml_dict["f_h"] * μ +
            (toml_dict["sum_fvh"] - toml_dict["f_h"]) * 2/π * sin(acos(μ))
        land_mask = Array(parent(domain.space.surface.grid.mask.is_active))[:]
        @test all(
            abs.(
                Array(parent(G))[land_mask] .-
                Array(parent(compute_G.(BL_model.parameters.G_Function, μ)))[land_mask],
            ) .< eps(FT),
        )
        @test all(Array(parent(G))[land_mask] .> 0)
        output = ClimaLand.Canopy.canopy_sw_rt_env_beer_lambert.(
            BL_model.parameters.G_Function,
            BL_model.parameters.K_diff,
            f_diff,
            μ,
            BL_model.parameters.α_PAR_leaf,
            LAI,
            α_g,
        )
        residual = 1 .- output.refl .- (output.abs .+ output.trans .* (1-α_g))
        @test all(abs.(Array(parent(residual))[land_mask]) .< eps(FT)*10)
        p = (;
            canopy = (;
                radiative_transfer = (; par = (; abs = FT(2.0),)),
                biomass = (; area_index = (; leaf = LAI, stem = FT(1))),
            )
        )
        @test ClimaLand.Canopy.leaf_fAPAR(p, BL_model) == FT(2.0)
    end

end
