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

        # Snow at the freezing temperature is darker than cold snow by
        # α_0 - α_0_warm (the daytime forcing of the last iteration is active)
        snow_params = land.snow.parameters
        function snow_albedo_at(T)
            Y_l.snow.U .= ClimaLand.Snow.energy_from_T_and_swe(
                FT(0.5),
                T,
                snow_params.ΔS,
                snow_params.earth_param_set,
            )
            set_land_cache!(p_l, Y_l, FT(0))
            update_land_imp!(p_l, Y_l, FT(0))
            return copy(parent(p_l.snow.α_snow))
        end
        (; α_0, α_0_warm) = snow_params.α_snow
        α_cold = snow_albedo_at(FT(260))
        α_warm = snow_albedo_at(LP.T_freeze(snow_params.earth_param_set))
        @test all(α_cold .- α_warm .≈ α_0 - α_0_warm)

        # The snow-covered ground reflects more PAR than NIR
        @test all(parent(p_l.α_ground.PAR) .> parent(p_l.α_ground.NIR))

        # Energy conservation: the net radiation at the top of the canopy
        # equals the sum of the canopy, soil, and snow net radiation
        rt = p_l.canopy.radiative_transfer
        R_n_top =
            @. rt.par_d + rt.nir_d - p_l.SW_u + p_l.drivers.LW_d - p_l.LW_u
        R_n_components =
            @. rt.SW_n + rt.LW_n - p_l.bare_soil_fraction * p_l.soil.R_n -
               p_l.snow.snow_cover_fraction * p_l.snow.R_n
        @test maximum(abs, parent(R_n_top) .- parent(R_n_components)) <
              (FT === Float32 ? FT(5e-4) : FT(1e-10))
    end
end
