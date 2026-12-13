using Test
import ClimaComms
ClimaComms.@import_required_backends
using ClimaCore
using ClimaLand
using ClimaLand.Canopy
using ClimaLand.Soil
using Dates
import ClimaLand.Parameters as LP

for FT in (Float32, Float64)
    @testset "set_eff_land_radiation_properties! unit tests, FT = $FT" begin
        toml_dict = ClimaLand.Parameters.create_toml_dict(FT)
        earth_param_set = LP.LandParameters(toml_dict)
        _σ = LP.Stefan(earth_param_set)
        domain = ClimaLand.Domains.Point(; z_sfc = FT(0))
        space = domain.space.surface

        p = (;
            α_sfc = ClimaCore.Fields.zeros(space),
            ϵ_sfc = ClimaCore.Fields.zeros(space),
            T_sfc = ClimaCore.Fields.zeros(space),
            SW_u = ClimaCore.Fields.zeros(space),
            LW_u = ClimaCore.Fields.zeros(space),
            drivers = (; SW_d = ClimaCore.Fields.zeros(space)),
            canopy = (;
                radiative_transfer = (;
                    par = ClimaCore.Fields.zeros(
                        NamedTuple{(:abs, :refl, :trans), Tuple{FT, FT, FT}},
                        space,
                    ),
                    nir = ClimaCore.Fields.zeros(
                        NamedTuple{(:abs, :refl, :trans), Tuple{FT, FT, FT}},
                        space,
                    ),
                )
            ),
        )
        p.canopy.radiative_transfer.par .=
            Ref((; abs = FT(0.8), refl = FT(0.08), trans = FT(0.12)))
        p.canopy.radiative_transfer.nir .=
            Ref((; abs = FT(0.4), refl = FT(0.42), trans = FT(0.18)))
        @. p.LW_u = _σ * FT(290)^4

        # Nighttime: SW_d == 0 falls back to mean PAR/NIR reflectance.
        @. p.drivers.SW_d = FT(0)
        @. p.SW_u = FT(0)
        ClimaLand.set_eff_land_radiation_properties!(p, earth_param_set)
        expected_night = FT(0.5) * (FT(0.08) + FT(0.42))
        @test all(parent(p.α_sfc) .== expected_night)
        @test all(parent(p.ϵ_sfc) .== FT(1))
        @test all(isfinite, parent(p.T_sfc))

        # Sub-epsilon SW_d uses the fallback without dividing by eps(FT).
        @. p.drivers.SW_d = FT(0.5) * eps(FT)
        @. p.SW_u = FT(0)
        ClimaLand.set_eff_land_radiation_properties!(p, earth_param_set)
        @test all(parent(p.α_sfc) .== expected_night)

        # Daytime: 0-ULP parity with SW_u / SW_d even for asymmetric bands.
        @. p.drivers.SW_d = FT(500)
        @. p.SW_u = FT(137)
        ClimaLand.set_eff_land_radiation_properties!(p, earth_param_set)
        @test all(parent(p.α_sfc) .=== FT(137) / FT(500))
    end

    @testset "Integrated nighttime and daytime albedo, FT = $FT" begin
        toml_dict = ClimaLand.Parameters.create_toml_dict(FT)
        domain = ClimaLand.Domains.Column(;
            zlim = (FT(-2), FT(0)),
            nelements = 5,
            longlat = (FT(-92.2), FT(38.7)),
        )
        surface_domain = ClimaLand.Domains.obtain_surface_domain(domain)
        start_date = DateTime(2010, 6, 24)

        lai_ref = Ref(FT(0))
        sw_ref = Ref(FT(0))
        cosz_ref = Ref(FT(0))
        fd_ref = Ref(FT(0))

        atmos, _ = ClimaLand.prescribed_analytic_forcing(FT; toml_dict)
        radiation = ClimaLand.PrescribedRadiativeFluxes(
            FT,
            TimeVaryingInput((t) -> sw_ref[]),
            TimeVaryingInput((t) -> FT(350)),
            start_date;
            cosθs = (t, sd) -> cosz_ref[],
            frac_diff = TimeVaryingInput((t) -> fd_ref[]),
            toml_dict,
        )
        forcing = (; atmos, radiation)
        LAI = TimeVaryingInput((t) -> lai_ref[])
        # Keep canopy height below h_atmos = 1 m of prescribed_analytic_forcing.
        biomass = Canopy.PrescribedBiomassModel{FT}(;
            LAI,
            SAI = FT(0.5),
            RAI = FT(1),
            rooting_depth = FT(1),
            height = FT(0.3),
        )
        canopy = Canopy.CanopyModel{FT}(
            surface_domain,
            (;
                atmos,
                radiation,
                ground = ClimaLand.PrognosticGroundConditions{FT}(),
            ),
            LAI,
            toml_dict;
            prognostic_land_components = (:canopy, :soil, :soilco2),
            biomass,
        )
        model = SoilCanopyModel{FT}(forcing, LAI, toml_dict, domain; canopy)
        Y, p, _ = initialize(model)
        Y.soil.ϑ_l .= FT(0.25)
        Y.soil.θ_i .= FT(0)
        ρc_s = Soil.volumetric_heat_capacity.(
            Y.soil.ϑ_l,
            Y.soil.θ_i,
            model.soil.parameters.ρc_ds,
            model.soil.parameters.earth_param_set,
        )
        Y.soil.ρe_int .= Soil.volumetric_internal_energy.(
            Y.soil.θ_i,
            ρc_s,
            FT(290),
            model.soil.parameters.earth_param_set,
        )
        Y.soilco2.CO2 .= FT(0.000412)
        Y.soilco2.O2 .= FT(0.21)
        Y.soilco2.SOC .= FT(5)
        Y.canopy.hydraulics.ϑ_l .= model.canopy.hydraulics.parameters.ν
        Y.canopy.energy.T .= FT(290)

        set_initial_cache! = make_set_initial_cache(model)
        update_imp_cache! = ClimaLand.make_update_implicit_cache(model)

        for (lai_val, sw_d_val, cosz_val, fd_val) in (
            (FT(0), FT(0), FT(0), FT(0)),
            (FT(2), FT(0), FT(0), FT(0)),
            (FT(2), FT(0), FT(0), FT(1)),
            (FT(2), FT(600), FT(0.8), FT(0.3)),
        )
            lai_ref[] = lai_val
            sw_ref[] = sw_d_val
            cosz_ref[] = cosz_val
            fd_ref[] = fd_val
            set_initial_cache!(p, Y, FT(0))
            update_imp_cache!(p, Y, FT(0))

            α = parent(p.α_sfc)
            @test all(isfinite, α)
            @test all((FT(0) .< α) .& (α .<= FT(1)))
            expected =
                FT(0.5) .* (
                    parent(p.canopy.radiative_transfer.par.refl) .+
                    parent(p.canopy.radiative_transfer.nir.refl)
                )
            if sw_d_val == FT(0)
                @test all(α .=== expected)
            else
                @test all(α .=== parent(p.SW_u) ./ parent(p.drivers.SW_d))
            end
        end

        # Full LandModel with snow on ground preserves albedo at night & day.
        land_biomass = Canopy.PrescribedBiomassModel{FT}(;
            LAI,
            SAI = FT(0.5),
            RAI = FT(1),
            rooting_depth = FT(1),
            height = FT(0.3),
        )
        land = LandModel{FT}(
            forcing,
            LAI,
            toml_dict,
            domain,
            FT(450);
            biomass = land_biomass,
        )
        Y_l, p_l, _ = initialize(land)
        Y_l.soil.ϑ_l .= FT(0.25)
        Y_l.soil.θ_i .= FT(0)
        ρc_l = Soil.volumetric_heat_capacity.(
            Y_l.soil.ϑ_l,
            Y_l.soil.θ_i,
            land.soil.parameters.ρc_ds,
            land.soil.parameters.earth_param_set,
        )
        Y_l.soil.ρe_int .= Soil.volumetric_internal_energy.(
            Y_l.soil.θ_i,
            ρc_l,
            FT(268),
            land.soil.parameters.earth_param_set,
        )
        if hasproperty(land.canopy.hydraulics, :parameters)
            Y_l.canopy.hydraulics.ϑ_l .= land.canopy.hydraulics.parameters.ν
        end
        Y_l.canopy.energy.T .= FT(268)
        Y_l.snow.S .= FT(0.5)
        Y_l.snow.S_l .= FT(0)
        Y_l.snow.U .= ClimaLand.Snow.energy_from_T_and_swe(
            FT(0.5),
            FT(268),
            land.snow.parameters.ΔS,
            land.snow.parameters.earth_param_set,
        )

        set_land_cache! = make_set_initial_cache(land)
        update_land_imp! = ClimaLand.make_update_implicit_cache(land)

        for (sw_d_val, cosz_val, fd_val) in
            ((FT(0), FT(0), FT(0)), (FT(600), FT(0.8), FT(0.3)))
            lai_ref[] = FT(0.5)
            sw_ref[] = sw_d_val
            cosz_ref[] = cosz_val
            fd_ref[] = fd_val
            set_land_cache!(p_l, Y_l, FT(0))
            update_land_imp!(p_l, Y_l, FT(0))

            α = parent(p_l.α_sfc)
            @test all(isfinite, α)
            @test all((FT(0) .< α) .& (α .<= FT(1)))
            expected =
                FT(0.5) .* (
                    parent(p_l.canopy.radiative_transfer.par.refl) .+
                    parent(p_l.canopy.radiative_transfer.nir.refl)
                )
            if sw_d_val == FT(0)
                @test all(α .=== expected)
            else
                @test all(α .=== parent(p_l.SW_u) ./ parent(p_l.drivers.SW_d))
            end
        end

        # Wave-1B: Step-0 p.snow.T ordering + S2-MP spectral split + SW+LW energy closure
        # (both lake::Nothing and lake::SlabLakeModel)
        mktempdir() do td
            ov_path = joinpath(td, "w1b_snow_albedo.toml")
            write(
                ov_path,
                """
                [alpha_0]
                value = 0.72
                type = "float"
                [alpha_0_warm]
                value = 0.64
                type = "float"
                [snow_albedo_temp_cold]
                value = 272.0
                type = "float"
                [snow_albedo_temp_warm]
                value = 273.15
                type = "float"
                [delta_alpha]
                value = 0.14
                type = "float"
                [snow_spectral_albedo_contrast]
                value = 0.15
                type = "float"
                """,
            )
            td_w1b = LP.create_toml_dict(FT; override_files = [ov_path])
            land_w1b = LandModel{FT}(
                forcing,
                LAI,
                td_w1b,
                domain,
                FT(450);
                biomass = land_biomass,
            )
            Y_w, p_w, _ = initialize(land_w1b)
            Y_w.soil.ϑ_l .= FT(0.25)
            Y_w.soil.θ_i .= FT(0)
            ρc_w = Soil.volumetric_heat_capacity.(
                Y_w.soil.ϑ_l,
                Y_w.soil.θ_i,
                land_w1b.soil.parameters.ρc_ds,
                land_w1b.soil.parameters.earth_param_set,
            )
            Y_w.soil.ρe_int .= Soil.volumetric_internal_energy.(
                Y_w.soil.θ_i,
                ρc_w,
                FT(270),
                land_w1b.soil.parameters.earth_param_set,
            )
            if hasproperty(land_w1b.canopy.hydraulics, :parameters)
                Y_w.canopy.hydraulics.ϑ_l .=
                    land_w1b.canopy.hydraulics.parameters.ν
            end
            Y_w.canopy.energy.T .= FT(270)
            Y_w.snow.S .= FT(0.5)
            Y_w.snow.S_l .= FT(0)

            set_w1b_cache! = make_set_initial_cache(land_w1b)
            update_w1b_imp! = ClimaLand.make_update_implicit_cache(land_w1b)
            lai_ref[] = FT(0.5)
            sw_ref[] = FT(600)
            cosz_ref[] = FT(0.8)
            fd_ref[] = FT(0.3)

            # 1) Cold snow (T = 260 K) vs warm ripening snow (T = 273.15 K)
            #    Starting with corrupted p_w.snow.T .= 0 K verifies p.snow.T is
            #    updated BEFORE update_snow_albedo! on Step 0.
            Y_w.snow.U .= ClimaLand.Snow.energy_from_T_and_swe(
                FT(0.5),
                FT(260),
                land_w1b.snow.parameters.ΔS,
                land_w1b.snow.parameters.earth_param_set,
            )
            p_w.snow.T .= FT(0)
            set_w1b_cache!(p_w, Y_w, FT(0))
            update_w1b_imp!(p_w, Y_w, FT(0))
            α_cold = copy(Array(parent(p_w.snow.α_snow)))
            T_cold_got = copy(Array(parent(p_w.snow.T)))
            @test all(x -> isapprox(x, FT(260); atol = FT(1e-2)), T_cold_got)

            Y_w.snow.U .= ClimaLand.Snow.energy_from_T_and_swe(
                FT(0.5),
                FT(273.15),
                land_w1b.snow.parameters.ΔS,
                land_w1b.snow.parameters.earth_param_set,
            )
            p_w.snow.T .= FT(0)
            set_w1b_cache!(p_w, Y_w, FT(0))
            update_w1b_imp!(p_w, Y_w, FT(0))
            α_warm = copy(Array(parent(p_w.snow.α_snow)))
            T_warm_got = copy(Array(parent(p_w.snow.T)))
            @test all(x -> isapprox(x, FT(273.15); atol = FT(1e-2)), T_warm_got)
            # Warm ripening snow has α_0_warm = 0.64 < α_0 = 0.72 -> exact ~0.08 drop
            @test all(α_cold .- α_warm .≈ FT(0.08))

            # 2) S2-MP PAR > NIR contrast & exact radiative energy closure
            @test all(
                Array(parent(p_w.α_ground.PAR)) .>
                Array(parent(p_w.α_ground.NIR)),
            )
            rt = p_w.canopy.radiative_transfer
            net_in =
                Array(parent(rt.par_d)) .+ Array(parent(rt.nir_d)) .-
                Array(parent(p_w.SW_u)) .+ Array(parent(p_w.drivers.LW_d)) .-
                Array(parent(p_w.LW_u))
            net_parts =
                Array(parent(rt.SW_n)) .+ Array(parent(rt.LW_n)) .-
                Array(parent(p_w.bare_soil_fraction)) .*
                Array(parent(p_w.soil.R_n)) .-
                Array(parent(p_w.snow.snow_cover_fraction)) .*
                Array(parent(p_w.snow.R_n))
            tol_rad = FT === Float32 ? FT(5e-4) : FT(1e-10)
            @test maximum(abs.(net_in .- net_parts)) < tol_rad

            # 3) SlabLakeModel ground-albedo PAR/NIR consistency with S2-MP
            lake = ClimaLand.InlandWater.SlabLakeModel(
                FT,
                surface_domain,
                forcing,
                td_w1b,
            )
            p_lk = (;
                bare_soil_fraction = copy(p_w.bare_soil_fraction) .* FT(0.5),
                lake_fraction = ClimaCore.Fields.zeros(
                    surface_domain.space.surface,
                ) .+ FT(0.2),
                soil = (;
                    PAR_albedo = copy(p_w.soil.PAR_albedo),
                    NIR_albedo = copy(p_w.soil.NIR_albedo),
                ),
                snow = (;
                    snow_cover_fraction = ClimaCore.Fields.zeros(
                        surface_domain.space.surface,
                    ) .+ FT(0.5),
                    α_snow = copy(p_w.snow.α_snow),
                ),
                lake = (;
                    albedo = ClimaCore.Fields.zeros(
                        surface_domain.space.surface,
                    ) .+ FT(0.06),
                ),
                α_ground = (;
                    PAR = similar(p_w.α_ground.PAR),
                    NIR = similar(p_w.α_ground.NIR),
                ),
            )
            ClimaLand.update_ground_albedo_PAR!(
                p_lk,
                Y_w,
                land_w1b.soil,
                land_w1b.snow,
                lake,
            )
            ClimaLand.update_ground_albedo_NIR!(
                p_lk,
                Y_w,
                land_w1b.soil,
                land_w1b.snow,
                lake,
            )
            α_s = Array(parent(p_lk.snow.α_snow))
            δ = FT(0.15)
            exp_par =
                Array(parent(p_lk.bare_soil_fraction)) .*
                Array(parent(p_lk.soil.PAR_albedo)) .+
                FT(0.5) .* ClimaLand.Snow.snow_albedo_par.(α_s, δ) .+
                FT(0.2) * FT(0.06)
            exp_nir =
                Array(parent(p_lk.bare_soil_fraction)) .*
                Array(parent(p_lk.soil.NIR_albedo)) .+
                FT(0.5) .* ClimaLand.Snow.snow_albedo_nir.(α_s, δ) .+
                FT(0.2) * FT(0.06)
            @test Array(parent(p_lk.α_ground.PAR)) ≈ exp_par
            @test Array(parent(p_lk.α_ground.NIR)) ≈ exp_nir
        end
    end
end
