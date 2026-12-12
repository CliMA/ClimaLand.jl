using Test
import ClimaComms
ClimaComms.@import_required_backends
using ClimaCore
using ClimaLand
using ClimaLand.Soil
using ClimaLand.Canopy
using Dates
using ClimaParams
import SurfaceFluxes
import ClimaLand.Parameters as LP
using ClimaUtilities
import NCDatasets
for FT in (Float32, Float64)
    toml_dict = ClimaLand.Parameters.create_toml_dict(FT)
    @testset "Default constructors, FT = $FT" begin
        domain = ClimaLand.Domains.global_domain(FT)
        atmos, radiation = ClimaLand.prescribed_analytic_forcing(FT; toml_dict) # h_atmos = 1 relative to the ground
        forcing = (; atmos, radiation)
        toml_dict = ClimaLand.Parameters.create_toml_dict(FT)
        LAI = TimeVaryingInput((t) -> FT(1.0))
        Δt = FT(450)
        # Choose a canopy height such that h_atmos > displ
        biomass = ClimaLand.Canopy.PrescribedBiomassModel{FT}(;
            LAI,
            SAI = FT(0),
            RAI = FT(1),
            rooting_depth = FT(1),
            height = FT(0.3),
        )
        canopy = ClimaLand.Canopy.CanopyModel{FT}(
            ClimaLand.Domains.obtain_surface_domain(domain),
            (;
                atmos = forcing.atmos,
                radiation = forcing.radiation,
                ground = ClimaLand.PrognosticGroundConditions{FT}(),
            ),
            LAI,
            toml_dict;
            prognostic_land_components = (:canopy, :soil, :soilco2),
            biomass,
        )
        model = SoilCanopyModel{FT}(forcing, LAI, toml_dict, domain; canopy)
        # The constructor has many asserts that check the model
        # components, so we don't need to check them again here.
        # Without canopy carbon pools, SOC is not prognostic
        @test !(
            ClimaLand.PrognosticSoilOrganicCarbon{FT}() in
            model.soilco2.sources
        )
        Y, p, cds = initialize(model)
        @test !haskey(p, :soil_litter_input)
        # check that albedos have been added to cache
        @test haskey(p.soil, :PAR_albedo)
        @test haskey(p.soil, :NIR_albedo)
        # Check that dryness norm was not added to cache
        @test haskey(p, :root_dryness_norm) == false
        # initialize cache, then check that albedos are set to the correct values
        set_initial_cache! = make_set_initial_cache(model)
        set_initial_cache!(p, Y, 0.0)
        canopy_bc = model.canopy.boundary_conditions
        α_soil_PAR = Canopy.ground_albedo_PAR(
            Val(canopy_bc.prognostic_land_components),
            canopy_bc.ground,
            Y,
            p,
            0.0,
        )
        @test p.soil.PAR_albedo == α_soil_PAR
        α_soil_NIR = Canopy.ground_albedo_NIR(
            Val(canopy_bc.prognostic_land_components),
            canopy_bc.ground,
            Y,
            p,
            0.0,
        )
        @test p.soil.NIR_albedo == α_soil_NIR
    end
    @testset "Steady state plant hydraulics with prognostic soil, FT = $FT" begin
        domain = ClimaLand.Domains.Column(;
            zlim = (FT(-2), FT(0)),
            nelements = 10,
            longlat = (FT(-92.2), FT(38.7)),
        )
        LAI = TimeVaryingInput((t) -> 1.0)
        # Near local solar noon in July, so that the canopy transpires
        start_date = DateTime(2005, 7, 1, 18)
        stop_date = start_date + Day(1)
        forcing = prescribed_forcing_era5(
            start_date,
            stop_date,
            domain.space.surface,
            toml_dict,
            FT;
            use_lowres_forcing = true,
        )
        t0 = ClimaUtilities.TimeManager.ITime(0, Second(1), start_date)
        z = domain.fields.z
        function initialize_state(model; ϑ_l = nothing)
            Y, p, _ = initialize(model)
            set_ic! =
                ClimaLand.Simulations.make_set_initial_state_from_atmos_and_parameters(
                    model,
                )
            set_ic!(Y, p, t0, model)
            isnothing(ϑ_l) || (Y.soil.ϑ_l .= ϑ_l)
            make_set_initial_cache(model)(p, Y, t0)
            return Y, p
        end
        steady_state_canopy(soil_moisture_stress) = Canopy.CanopyModel{FT}(
            ClimaLand.Domains.obtain_surface_domain(domain),
            (;
                atmos = forcing.atmos,
                radiation = forcing.radiation,
                ground = ClimaLand.PrognosticGroundConditions{FT}(),
            ),
            LAI,
            toml_dict;
            prognostic_land_components = (:canopy, :soil, :soilco2),
            soil_moisture_stress,
            hydraulics = Canopy.SteadyStateModel{FT}(),
        )
        transpiration(p) = Array(parent(p.canopy.turbulent_fluxes.vapor_flux))
        fa_roots(p) = Array(parent(p.canopy.hydraulics.fa_roots))

        model = SoilCanopyModel{FT}(forcing, LAI, toml_dict, domain)
        @test model.canopy.hydraulics isa Canopy.SteadyStateModel
        (; θ_high, θ_low, c, ψ_wilt) = model.canopy.soil_moisture_stress
        Y, p = initialize_state(model)
        # The soil air starts with no more O2 than the atmosphere. The soilco2
        # cache is updated before the soil's here, so update it again first
        ClimaLand.make_update_aux(model.soilco2)(p, Y, t0)
        O2_f = @. Soil.Biogeochemistry.o2_fraction_from_concentration(
            Y.soilco2.O2 / p.soilco2.θ_eff_o2,
            p.soilco2.T,
            p.drivers.P,
            model.soilco2.parameters,
        )
        @test maximum(Array(parent(O2_f))) <= FT(0.21)
        tmp = p.scratch1
        ClimaCore.Operators.column_integral_definite!(
            tmp,
            Canopy.compute_piecewise_moisture_stress.(
                θ_high,
                θ_low,
                c,
                p.soil.θ_l,
            ) .*
            Canopy.root_distribution.(z, model.canopy.biomass.rooting_depth),
        )
        @test parent(p.root_dryness_norm) ≈ parent(tmp)
        ϑ_wet = copy(Y.soil.ϑ_l)
        T = transpiration(p)
        # Root extraction balances transpiration, so the plant water is constant
        @test fa_roots(p) ≈ T rtol = 100 * eps(FT)
        dY = similar(Y)
        ClimaLand.make_compute_exp_tendency(
            model.canopy.hydraulics,
            model.canopy,
        )(
            dY,
            Y,
            p,
            t0,
        )
        @test all(
            abs.(Array(parent(dY.canopy.hydraulics.ϑ_l))) .<=
            100 * eps(FT) .* T,
        )

        # The root zone stress factor is the root-weighted layer stress factor
        βm = @. Canopy.compute_piecewise_moisture_stress(
            θ_high,
            θ_low,
            c,
            p.soil.θ_l,
        )
        norm = p.scratch1 # A surface scratch field
        root_weight =
            @. Canopy.root_distribution(z, model.canopy.biomass.rooting_depth)
        ClimaCore.Operators.column_integral_definite!(norm, root_weight)
        tmp = ClimaCore.Fields.zeros(domain.space.surface)
        ClimaCore.Operators.column_integral_definite!(
            tmp,
            βm .* root_weight ./ norm,
        )
        @test all(
            abs.(
                Array(parent((p.canopy.soil_moisture_stress.βm .- tmp) ./ tmp)),
            ) .< (100*eps(FT)),
        )

        # Layers at the wilting point give no water to the canopy, and the
        # leaf water potential is a weighted potential of the wetter layers
        dry = Array(parent(z)) .> -0.4
        Y, p = initialize_state(model; ϑ_l = @. ifelse(z > -0.4, θ_low, ϑ_wet))
        root_extraction = Array(parent(p.root_extraction))
        @test all(root_extraction[dry] .== 0)
        @test all(root_extraction[.!dry] .> 0)
        @test fa_roots(p) ≈ transpiration(p) rtol = 100 * eps(FT)
        ψ_wet = Array(parent(p.soil.ψ))[.!dry]
        ψ_leaf = only(Array(parent(p.canopy.hydraulics.ψ)))
        @test minimum(ψ_wet) * (1 + sqrt(eps(FT))) <=
              ψ_leaf <=
              maximum(ψ_wet) * (1 - sqrt(eps(FT)))

        # At the wilting point everywhere, no water is extracted and the leaf
        # is at the wilting potential
        Y, p = initialize_state(model; ϑ_l = θ_low)
        @test all(parent(p.root_extraction) .== 0)
        @test all(fa_roots(p) .== 0)
        @test all(parent(p.canopy.hydraulics.ψ) .== ψ_wilt)

        # A non-default wilting potential, with spatially varying soil
        # parameters, gives consistent thresholds
        soil_params = (;
            ν = model.soil.parameters.ν,
            θ_r = model.soil.parameters.θ_r,
            hydrology_cm = model.soil.parameters.hydrology_cm,
        )
        sms_wet_wilt = Canopy.PiecewiseMoistureStressModel{FT}(
            domain,
            toml_dict;
            ψ_wilt = FT(-100),
            soil_params,
        )
        @test all(parent(sms_wet_wilt.θ_low) .> parent(θ_low))
        @test SoilCanopyModel{FT}(
            forcing,
            LAI,
            toml_dict,
            domain;
            soil = model.soil,
            canopy = steady_state_canopy(sms_wet_wilt),
        ) isa SoilCanopyModel
        # Thresholds not computed from the soil parameters are rejected
        sms_no_cm = Canopy.PiecewiseMoistureStressModel{FT}(
            domain,
            toml_dict;
            soil_params = (; soil_params.ν, soil_params.θ_r),
        )
        @test_throws AssertionError SoilCanopyModel{FT}(
            forcing,
            LAI,
            toml_dict,
            domain;
            soil = model.soil,
            canopy = steady_state_canopy(sms_no_cm),
        )

        # Moisture stress independent of soil moisture: layers at the residual
        # water content give no water to the canopy
        model_no_stress = SoilCanopyModel{FT}(
            forcing,
            LAI,
            toml_dict,
            domain;
            soil = model.soil,
            canopy = steady_state_canopy(Canopy.NoMoistureStressModel{FT}()),
        )
        θ_r = model.soil.parameters.θ_r
        Y, p = initialize_state(
            model_no_stress;
            ϑ_l = @. ifelse(z > -0.4, θ_r, ϑ_wet)
        )
        @test haskey(p, :root_dryness_norm)
        root_extraction = Array(parent(p.root_extraction))
        @test all(root_extraction[dry] .== 0)
        @test all(root_extraction[.!dry] .> 0)
        @test fa_roots(p) ≈ transpiration(p) rtol = 100 * eps(FT)
        ψ_leaf = only(Array(parent(p.canopy.hydraulics.ψ)))
        @test isfinite(ψ_leaf)
        @test ψ_leaf <= maximum(Array(parent(p.soil.ψ)))
        tmp = p.scratch1
        ClimaCore.Operators.column_integral_definite!(
            tmp,
            p.soil.K .* Canopy.root_distribution.(
                z,
                model_no_stress.canopy.biomass.rooting_depth,
            ),
        )
        @test parent(p.root_dryness_norm) ≈ parent(tmp)

        @testset "Prognostic plant hydraulics, piecewise moisture stress" begin
            model_ph = SoilCanopyModel{FT}(
                forcing,
                LAI,
                toml_dict,
                domain;
                soil = model.soil,
                canopy = Canopy.CanopyModel{FT}(
                    ClimaLand.Domains.obtain_surface_domain(domain),
                    (;
                        atmos = forcing.atmos,
                        radiation = forcing.radiation,
                        ground = ClimaLand.PrognosticGroundConditions{FT}(),
                    ),
                    LAI,
                    toml_dict;
                    prognostic_land_components = (:canopy, :soil, :soilco2),
                    soil_moisture_stress = model.canopy.soil_moisture_stress,
                ),
            )
            @test model_ph.canopy.hydraulics isa Canopy.PlantHydraulicsModel
            # Dry upper layers, so that βm lies strictly between 0 and 1
            Y, p = initialize_state(
                model_ph;
                ϑ_l = @. ifelse(z > -0.4, θ_low, ϑ_wet)
            )
            @test haskey(p, :root_dryness_norm)
            root_weight = @. Canopy.root_distribution(
                z,
                model_ph.canopy.biomass.rooting_depth,
            )
            ∫βp = ClimaCore.Fields.zeros(domain.space.surface)
            ∫p = ClimaCore.Fields.zeros(domain.space.surface)
            ClimaCore.Operators.column_integral_definite!(
                ∫βp,
                root_weight .* Canopy.compute_piecewise_moisture_stress.(
                    θ_high,
                    θ_low,
                    c,
                    p.soil.θ_l,
                ),
            )
            ClimaCore.Operators.column_integral_definite!(∫p, root_weight)
            βm = only(Array(parent(p.canopy.soil_moisture_stress.βm)))
            @test 0 < βm < 1
            @test βm ≈ only(Array(parent(∫βp))) / only(Array(parent(∫p))) rtol =
                100 * eps(FT)
        end
    end
    @testset "Soil carbon coupled to canopy carbon pools, FT = $FT" begin
        domain = ClimaLand.Domains.Column(;
            zlim = FT.((-2, 0)),
            nelements = 10,
            longlat = FT.((-92, 39)),
        )
        atmos, radiation = ClimaLand.prescribed_analytic_forcing(FT; toml_dict)
        forcing = (; atmos, radiation)
        LAI = TimeVaryingInput((t) -> FT(2))
        prognostic_land_components = (:canopy, :soil, :soilco2)
        soil = Soil.EnergyHydrology{FT}(
            domain,
            forcing,
            toml_dict;
            prognostic_land_components,
            additional_sources = (ClimaLand.RootExtraction{FT}(),),
        )
        surface_domain = ClimaLand.Domains.obtain_surface_domain(domain)
        lai_model =
            Canopy.PrescribedBiomassModel{FT}(surface_domain, LAI, toml_dict)
        canopy = Canopy.CanopyModel{FT}(
            surface_domain,
            (;
                atmos,
                radiation,
                ground = ClimaLand.PrognosticGroundConditions{FT}(),
            ),
            LAI,
            toml_dict;
            prognostic_land_components,
            soil_moisture_stress = Canopy.PiecewiseMoistureStressModel{FT}(
                domain,
                toml_dict;
                soil_params = (;
                    ν = soil.parameters.ν,
                    θ_r = soil.parameters.θ_r,
                    hydrology_cm = soil.parameters.hydrology_cm,
                ),
            ),
            biomass = Canopy.PrognosticCarbonModel{FT}(
                lai_model,
                toml_dict;
                tree_share = FT(0.5),
            ),
        )
        model =
            SoilCanopyModel{FT}(forcing, LAI, toml_dict, domain; soil, canopy)
        @test ClimaLand.PrognosticSoilOrganicCarbon{FT}() in
              model.soilco2.sources
        # The litter source is required with the pools
        soilco2_without_litter = Soil.Biogeochemistry.SoilCO2Model{FT}(
            domain,
            Soil.Biogeochemistry.SoilDrivers(
                ClimaLand.PrognosticMet(soil.parameters),
                atmos,
            ),
            toml_dict,
        )
        @test_throws AssertionError SoilCanopyModel{FT}(
            forcing,
            LAI,
            toml_dict,
            domain;
            soil,
            canopy,
            soilco2 = soilco2_without_litter,
        )

        Y, p, _ = initialize(model)
        Y.soil.ϑ_l .= FT(0.3)
        ρc_s = Soil.volumetric_heat_capacity.(
            FT(0.3),
            FT(0),
            soil.parameters.ρc_ds,
            soil.parameters.earth_param_set,
        )
        Y.soil.ρe_int .= Soil.volumetric_internal_energy.(
            FT(0),
            ρc_s,
            FT(285),
            soil.parameters.earth_param_set,
        )
        Y.soilco2.CO2 .= FT(4)
        Y.soilco2.O2 .= FT(0.23)
        Y.soilco2.SOC .= FT(5)
        Y.canopy.hydraulics.ϑ_l .= canopy.hydraulics.parameters.ν
        Y.canopy.energy.T .= FT(285)
        Y.canopy.biomass.C_leaf .= FT(0.2)
        Y.canopy.biomass.C_stem .= FT(5)
        Y.canopy.biomass.C_root .= FT(1)
        make_set_initial_cache(model)(p, Y, FT(0))

        # The soil receives exactly the litter the pools shed
        (; L_leaf, L_stem, L_root) = p.canopy.biomass.carbon
        litter = ClimaCore.Fields.zeros(axes(L_leaf))
        ClimaCore.Operators.column_integral_definite!(
            litter,
            p.soil_litter_input,
        )
        @test parent(litter) ≈ parent(@. L_leaf + L_stem + L_root)

        dY = similar(Y)
        make_exp_tendency(model)(dY, Y, p, FT(0))
        @test all(parent(p.soilco2.Sm) .> 0)
        @test parent(dY.soilco2.SOC) ≈
              parent(p.soil_litter_input .- p.soilco2.Sm)
    end

    @testset "Plant water initial conditions from the soil, FT = $FT" begin
        domain = ClimaLand.Domains.Column(;
            zlim = (FT(-2), FT(0)),
            nelements = 10,
            longlat = (FT(-92.2), FT(38.7)),
        )
        forcing = ClimaLand.prescribed_analytic_forcing(FT; toml_dict)
        LAI = TimeVaryingInput((t) -> FT(1.0))
        model = SoilCanopyModel{FT}(
            (; atmos = forcing[1], radiation = forcing[2]),
            LAI,
            toml_dict,
            domain,
        )
        ψ_soil = ClimaCore.Fields.zeros(domain.space.subsurface) .- FT(50)
        ψ_roots =
            ClimaLand.Simulations.root_weighted_soil_potential(ψ_soil, model)
        @test all(parent(ψ_roots) .≈ FT(-50))

        hydraulics = Canopy.PlantHydraulicsModel{FT}(
            ClimaLand.Domains.obtain_surface_domain(domain),
            toml_dict,
        )
        (; ν, retention_model) = hydraulics.parameters
        ϑ_l = ClimaCore.Fields.zeros(domain.space.surface)
        ClimaLand.Simulations.set_plant_water_from_potential!(
            ϑ_l,
            hydraulics,
            ψ_roots,
        )
        @test all(parent(ϑ_l) .≈ ν * (1 + retention_model.a * FT(-50)))
        # Below the potential at zero saturation, the water content is floored
        ψ_very_dry = ClimaCore.Fields.zeros(domain.space.surface) .- FT(1e4)
        ClimaLand.Simulations.set_plant_water_from_potential!(
            ϑ_l,
            hydraulics,
            ψ_very_dry,
        )
        @test all(parent(ϑ_l) .== eps(FT))
    end

    @testset "ERA5-Land bounded psi-matching soil and canopy IC, FT = $FT" begin
        # Validator rejects out-of-range and non-finite fractions.
        for bad in (-1e-6, -1.0, 1.0001, NaN, Inf, -Inf)
            @test_throws ArgumentError ClimaLand.Simulations.make_set_initial_state_from_era5land(
                "unused.nc";
                psi_match_frac = bad,
            )
        end

        # Dry-sand overflow guard: S_H = 1e-4 stays finite in Float32/Float64,
        # including high n where (α |ψ_H|)^n exceeds Float32 range.
        cm_sand = Soil.vanGenuchten{FT}(; α = FT(5.5), n = FT(2.5))
        cm_steep = Soil.vanGenuchten{FT}(; α = FT(5.5), n = FT(6.0))
        θ_r_s, ν_s = FT(0.045), FT(0.41)
        swvl_dry = FT(0.010 + 1e-4 * (0.439 - 0.010))
        for (cm_c, sw_c) in (
            (cm_sand, swvl_dry),
            (cm_steep, swvl_dry),
            (cm_sand, FT(0)),
            (cm_sand, FT(0.6)),
        )
            θ_c = ClimaLand.Simulations.era5land_psi_matched_soil_water(
                sw_c,
                cm_c,
                θ_r_s,
                ν_s,
                FT(1),
            )
            @test isfinite(θ_c) && θ_r_s <= θ_c <= ν_s
        end

        # Arid loam dries toward target matric potential; f blends linearly.
        cm_loam = Soil.vanGenuchten{FT}(; α = FT(2.25), n = FT(1.67))
        θ_r_l, ν_l = FT(0.075), FT(0.483)
        swvl_l = FT(0.20)
        θ_0 = @inferred ClimaLand.Simulations.era5land_psi_matched_soil_water(
            swvl_l,
            cm_loam,
            θ_r_l,
            ν_l,
            FT(0),
        )
        θ_eps = ClimaLand.Simulations.era5land_psi_matched_soil_water(
            swvl_l,
            cm_loam,
            θ_r_l,
            ν_l,
            FT(1e-5),
        )
        θ_05 = ClimaLand.Simulations.era5land_psi_matched_soil_water(
            swvl_l,
            cm_loam,
            θ_r_l,
            ν_l,
            FT(0.5),
        )
        θ_1 = @inferred ClimaLand.Simulations.era5land_psi_matched_soil_water(
            swvl_l,
            cm_loam,
            θ_r_l,
            ν_l,
            FT(1),
        )
        @test θ_0 === swvl_l
        @test θ_r_l <= θ_1 < θ_05 < swvl_l
        @test θ_05 ≈ FT(0.5) * (swvl_l + θ_1)
        @test abs(θ_eps - θ_0) <= FT(1e-5)

        # Round-trip matric-potential check on uncapped, unclamped arid loam.
        cm_htessel = Soil.vanGenuchten{Float64}(; α = 3.14, n = 1.180)
        S_H = (Float64(swvl_l) - 0.010) / (0.439 - 0.010)
        ψ_H = Soil.matric_potential(cm_htessel, S_H)
        cm_loam64 = Soil.vanGenuchten{Float64}(;
            α = Float64(cm_loam.α),
            n = Float64(cm_loam.n),
        )
        S_1 = (Float64(θ_1) - Float64(θ_r_l)) / (Float64(ν_l) - Float64(θ_r_l))
        ψ_1 = Soil.matric_potential(cm_loam64, S_1)
        @test isapprox(ψ_1, ψ_H; rtol = FT === Float64 ? 1e-12 : 1e-4)

        # Organic-soil cap: high-porosity ν = 0.70 never wets above raw swvl.
        cm_org = Soil.vanGenuchten{FT}(; α = FT(1.5), n = FT(1.18))
        swvl_org = FT(0.28)
        θ_org = ClimaLand.Simulations.era5land_psi_matched_soil_water(
            swvl_org,
            cm_org,
            FT(0.05),
            FT(0.70),
            FT(1),
        )
        @test θ_org == swvl_org

        # Root-zone clamped canopy water stays in S_c,eq ∈ [0.20, 1.0].
        domain = ClimaLand.Domains.Column(;
            zlim = (FT(-2), FT(0)),
            nelements = 10,
            longlat = (FT(65.0), FT(42.0)),
        )
        forcing = ClimaLand.prescribed_analytic_forcing(FT; toml_dict)
        forcing_nt = (; atmos = forcing[1], radiation = forcing[2])
        LAI = TimeVaryingInput((t) -> FT(1.0))
        surface_domain = ClimaLand.Domains.obtain_surface_domain(domain)
        soil = Soil.EnergyHydrology{FT}(
            domain,
            forcing_nt,
            toml_dict;
            prognostic_land_components = (:canopy, :soil, :soilco2),
            additional_sources = (ClimaLand.RootExtraction{FT}(),),
        )
        hydraulics = Canopy.PlantHydraulicsModel{FT}(surface_domain, toml_dict)
        canopy = Canopy.CanopyModel{FT}(
            surface_domain,
            (;
                atmos = forcing[1],
                radiation = forcing[2],
                ground = ClimaLand.PrognosticGroundConditions{FT}(),
            ),
            LAI,
            toml_dict;
            prognostic_land_components = (:canopy, :soil, :soilco2),
            soil_moisture_stress = Canopy.PiecewiseMoistureStressModel{FT}(
                domain,
                toml_dict;
                soil_params = (;
                    ν = soil.parameters.ν,
                    θ_r = soil.parameters.θ_r,
                    hydrology_cm = soil.parameters.hydrology_cm,
                ),
            ),
            hydraulics,
        )
        model = SoilCanopyModel{FT}(
            forcing_nt,
            LAI,
            toml_dict,
            domain;
            soil,
            canopy,
        )
        Y, _, _ = initialize(model)
        ν_c = model.canopy.hydraulics.parameters.ν
        # Dry soil at θ_r (|ψ| >> 1000 m) clamps at -400 m,
        # S_c,eq ∈ [0.20, 1.0].
        @. Y.soil.ϑ_l = model.soil.parameters.θ_r
        Y.soil.θ_i .= zero(FT)
        ClimaLand.Simulations.set_canopy_water_from_root_soil_potential!(
            Y,
            model,
            FT(1),
        )
        ϑ_dry = copy(Array(parent(Y.canopy.hydraulics.ϑ_l)))
        sc_dry = ϑ_dry ./ ν_c
        @test all(x -> isfinite(x) && FT(0.20) <= x <= FT(1.0), sc_dry)
        # f = 0.5 (Float64, testing FT derived from Y) blends linearly.
        ClimaLand.Simulations.set_canopy_water_from_root_soil_potential!(
            Y,
            model,
            0.5,
        )
        @test all(
            Array(parent(Y.canopy.hydraulics.ϑ_l)) .≈ FT(0.5) .* (ν_c .+ ϑ_dry),
        )
        # Invalid f values throw ArgumentError directly.
        for bad in (-0.1, 1.1, NaN, Inf)
            @test_throws ArgumentError ClimaLand.Simulations.set_canopy_water_from_root_soil_potential!(
                Y,
                model,
                bad,
            )
        end
        # Non-vanGenuchten hydrology_cm (scalar and Field) throws ArgumentError.
        bc_scalar = Soil.BrooksCorey{FT}(; c = FT(0.2), ψb = FT(-0.3))
        bc_field = map(_ -> bc_scalar, Y.soil.ϑ_l)
        for bad_cm in (bc_scalar, bc_field)
            @test_throws ArgumentError ClimaLand.Simulations.set_soil_initial_conditions_from_temperature_and_total_water!(
                Y,
                domain.space.subsurface,
                "unused.nc",
                (; parameters = (; hydrology_cm = bad_cm));
                psi_match_frac = 0.5,
            )
        end
        # f = 1e-5 continuity to full saturation ν_c.
        ClimaLand.Simulations.set_canopy_water_from_root_soil_potential!(
            Y,
            model,
            FT(1e-5),
        )
        @test maximum(abs.(Array(parent(Y.canopy.hydraulics.ϑ_l)) .- ν_c)) <=
              FT(2e-5)
        # Saturated soil -> S_c,eq == 1.0.
        @. Y.soil.ϑ_l = model.soil.parameters.ν
        ClimaLand.Simulations.set_canopy_water_from_root_soil_potential!(
            Y,
            model,
            FT(1),
        )
        @test all(Array(parent(Y.canopy.hydraulics.ϑ_l)) .≈ ν_c)

        # End-to-end make_set_initial_state_from_era5land: 0-ULP default parity,
        # active f ∈ (0, 0.5, 1.0), and PlantHydraulicsModel guard.
        mktempdir() do tmpdir
            ic_path = joinpath(tmpdir, "era5land_ic.nc")
            swvl_val = FT(0.20)
            NCDatasets.NCDataset(ic_path, "c") do ds
                NCDatasets.defDim(ds, "lon", 3)
                NCDatasets.defDim(ds, "lat", 3)
                NCDatasets.defDim(ds, "z", 3)
                NCDatasets.defVar(ds, "lon", Float64, ("lon",))[:] =
                    [-180.0, 0.0, 180.0]
                NCDatasets.defVar(ds, "lat", Float64, ("lat",))[:] =
                    [-90.0, 0.0, 90.0]
                NCDatasets.defVar(ds, "z", Float64, ("z",))[:] =
                    [-3.0, -1.0, 0.0]
                NCDatasets.defVar(ds, "tsn", Float64, ("lon", "lat"))[:] =
                    fill(285.0, 3, 3)
                NCDatasets.defVar(ds, "swe", Float64, ("lon", "lat"))[:] =
                    zeros(3, 3)
                NCDatasets.defVar(ds, "swvl", Float64, ("lon", "lat", "z"))[:] =
                    fill(Float64(swvl_val), 3, 3, 3)
                NCDatasets.defVar(ds, "stl", Float64, ("lon", "lat", "z"))[:] =
                    fill(290.0, 3, 3, 3)
            end

            Δt = FT(450)
            comps = (:canopy, :snow, :soil)
            land_ss = ClimaLand.LandModel{FT}(
                forcing_nt,
                LAI,
                toml_dict,
                domain,
                Δt;
                prognostic_land_components = comps,
            )
            @test !(land_ss.canopy.hydraulics isa Canopy.PlantHydraulicsModel)
            soil_ph = Soil.EnergyHydrology{FT}(
                domain,
                forcing_nt,
                toml_dict;
                prognostic_land_components = comps,
                additional_sources = (ClimaLand.RootExtraction{FT}(),),
            )
            canopy_ph = Canopy.CanopyModel{FT}(
                surface_domain,
                (;
                    atmos = forcing[1],
                    radiation = forcing[2],
                    ground = ClimaLand.PrognosticGroundConditions{FT}(),
                ),
                LAI,
                toml_dict;
                prognostic_land_components = comps,
                soil_moisture_stress = Canopy.PiecewiseMoistureStressModel{FT}(
                    domain,
                    toml_dict;
                    soil_params = (;
                        ν = soil_ph.parameters.ν,
                        θ_r = soil_ph.parameters.θ_r,
                        hydrology_cm = soil_ph.parameters.hydrology_cm,
                    ),
                ),
                hydraulics = Canopy.PlantHydraulicsModel{FT}(
                    surface_domain,
                    toml_dict,
                ),
            )
            land_ph = ClimaLand.LandModel{FT}(
                forcing_nt,
                LAI,
                toml_dict,
                domain,
                Δt;
                prognostic_land_components = comps,
                soil = soil_ph,
                canopy = canopy_ph,
            )
            t0 = FT(0)
            Y_def, p_def, _ = initialize(land_ph)
            Y_0, p_0, _ = initialize(land_ph)
            Y_05, p_05, _ = initialize(land_ph)
            Y_1, p_1, _ = initialize(land_ph)
            ClimaLand.Simulations.make_set_initial_state_from_era5land(ic_path)(
                Y_def,
                p_def,
                t0,
                land_ph,
            )
            ClimaLand.Simulations.make_set_initial_state_from_era5land(
                ic_path;
                psi_match_frac = 0.0,
            )(
                Y_0,
                p_0,
                t0,
                land_ph,
            )
            ClimaLand.Simulations.make_set_initial_state_from_era5land(
                ic_path;
                psi_match_frac = 0.5,
            )(
                Y_05,
                p_05,
                t0,
                land_ph,
            )
            ClimaLand.Simulations.make_set_initial_state_from_era5land(
                ic_path;
                psi_match_frac = 1.0,
            )(
                Y_1,
                p_1,
                t0,
                land_ph,
            )

            # Default call and psi_match_frac = 0.0 are 0-ULP identical.
            @test Array(parent(Y_0.soil.ϑ_l)) == Array(parent(Y_def.soil.ϑ_l))
            @test Array(parent(Y_0.soil.θ_i)) == Array(parent(Y_def.soil.θ_i))
            @test Array(parent(Y_0.soil.ρe_int)) ==
                  Array(parent(Y_def.soil.ρe_int))
            @test Array(parent(Y_0.canopy.hydraulics.ϑ_l)) ==
                  Array(parent(Y_def.canopy.hydraulics.ϑ_l))
            @test all(Array(parent(Y_0.soil.ϑ_l)) .≈ swvl_val)
            @test all(
                Array(parent(Y_0.canopy.hydraulics.ϑ_l)) .==
                land_ph.canopy.hydraulics.parameters.ν,
            )

            # Active f = 0.5 and 1.0 match the expected soil/canopy blends.
            (; hydrology_cm, θ_r, ν) = land_ph.soil.parameters
            for (Yf, fv) in ((Y_05, FT(0.5)), (Y_1, FT(1.0)))
                exp_θ = ClimaLand.Simulations.era5land_psi_matched_soil_water.(
                    Y_0.soil.ϑ_l,
                    hydrology_cm,
                    θ_r,
                    ν,
                    fv,
                )
                @test all(Array(parent(Yf.soil.ϑ_l)) .≈ Array(parent(exp_θ)))
            end
            c0 = Array(parent(Y_0.canopy.hydraulics.ϑ_l))
            c05 = Array(parent(Y_05.canopy.hydraulics.ϑ_l))
            c1 = Array(parent(Y_1.canopy.hydraulics.ϑ_l))
            @test all(c1 .< c05 .< c0)

            # Non-PlantHydraulicsModel leaves canopy ϑ_l at 0 while updating
            # soil water identically.
            Y_ss, p_ss, _ = initialize(land_ss)
            ClimaLand.Simulations.make_set_initial_state_from_era5land(
                ic_path;
                psi_match_frac = 1.0,
            )(
                Y_ss,
                p_ss,
                t0,
                land_ss,
            )
            @test all(iszero, Array(parent(Y_ss.canopy.hydraulics.ϑ_l)))
            @test Array(parent(Y_ss.soil.ϑ_l)) == Array(parent(Y_1.soil.ϑ_l))

            # Sub-freezing top layer (stl < T_freeze) + vertically varying swvl:
            # psi-matching applies to total water before freeze/thaw split.
            ic_frozen = joinpath(tmpdir, "era5land_ic_frozen.nc")
            swvl_prof = [0.30, 0.25, 0.20]
            stl_prof = [285.0, 275.0, 265.0]
            NCDatasets.NCDataset(ic_frozen, "c") do ds
                NCDatasets.defDim(ds, "lon", 3)
                NCDatasets.defDim(ds, "lat", 3)
                NCDatasets.defDim(ds, "z", 3)
                NCDatasets.defVar(ds, "lon", Float64, ("lon",))[:] =
                    [-180.0, 0.0, 180.0]
                NCDatasets.defVar(ds, "lat", Float64, ("lat",))[:] =
                    [-90.0, 0.0, 90.0]
                NCDatasets.defVar(ds, "z", Float64, ("z",))[:] =
                    [-2.5, -1.0, 0.0]
                NCDatasets.defVar(ds, "tsn", Float64, ("lon", "lat"))[:] =
                    fill(265.0, 3, 3)
                NCDatasets.defVar(ds, "swe", Float64, ("lon", "lat"))[:] =
                    zeros(3, 3)
                swvl_arr = reshape(repeat(swvl_prof; inner = 9), 3, 3, 3)
                stl_arr = reshape(repeat(stl_prof; inner = 9), 3, 3, 3)
                NCDatasets.defVar(ds, "swvl", Float64, ("lon", "lat", "z"))[:] =
                    swvl_arr
                NCDatasets.defVar(ds, "stl", Float64, ("lon", "lat", "z"))[:] =
                    stl_arr
            end
            Y_fr0, p_fr0, _ = initialize(land_ph)
            Y_fr1, p_fr1, _ = initialize(land_ph)
            ClimaLand.Simulations.make_set_initial_state_from_era5land(
                ic_frozen;
                psi_match_frac = 0.0,
            )(
                Y_fr0,
                p_fr0,
                t0,
                land_ph,
            )
            ClimaLand.Simulations.make_set_initial_state_from_era5land(
                ic_frozen;
                psi_match_frac = 1.0,
            )(
                Y_fr1,
                p_fr1,
                t0,
                land_ph,
            )
            # Frozen layers set θ_i = twc - θ_r, and then
            # enforce_residual_constraint floors ϑ_l to 1.05 * θ_r.
            twc_raw = ifelse.(
                Y_fr0.soil.θ_i .> zero(FT),
                Y_fr0.soil.θ_i .+ θ_r,
                Y_fr0.soil.ϑ_l,
            )
            twc_exp = Array(
                parent(
                    ClimaLand.Simulations.era5land_psi_matched_soil_water.(
                        twc_raw,
                        hydrology_cm,
                        θ_r,
                        ν,
                        FT(1),
                    ),
                ),
            )
            ϑl_fr1 = Array(parent(Y_fr1.soil.ϑ_l))
            θi_fr1 = Array(parent(Y_fr1.soil.θ_i))
            θi_fr0 = Array(parent(Y_fr0.soil.θ_i))
            θr_arr =
                θ_r isa ClimaCore.Fields.Field ? Array(parent(θ_r)) :
                fill(θ_r, size(ϑl_fr1))
            frozen = θi_fr0 .> zero(FT)
            rtol = FT === Float64 ? 1e-12 : 1e-5
            @test any(frozen) && any(.!frozen)
            @test all(isapprox.(ϑl_fr1[.!frozen], twc_exp[.!frozen]; rtol))
            @test all(θi_fr1[.!frozen] .== zero(FT))
            @test all(ϑl_fr1[frozen] .== θr_arr[frozen] .* FT(1.05))
            @test all(
                isapprox.(
                    θi_fr1[frozen],
                    max.(twc_exp[frozen] .- θr_arr[frozen], zero(FT));
                    rtol,
                ),
            )
            @test zero(FT) < θi_fr1[end] < θi_fr0[end]
            @test twc_exp[1] > twc_exp[end]
        end
    end
end

@testset "Soil below a canopy is forced above the ground" begin
    FT = Float64
    toml_dict = ClimaLand.Parameters.create_toml_dict(FT)
    domain = ClimaLand.Domains.Column(;
        zlim = (FT(-2), FT(0)),
        nelements = 10,
        longlat = (FT(-92.2), FT(38.7)),
    )
    surface_domain = ClimaLand.Domains.obtain_surface_domain(domain)
    start_date = DateTime(2008, 7, 1)
    # Forcing at a height above the apparent sink of the canopy, as for
    # reanalysis forcing
    atmos = ClimaLand.PrescribedAtmosphere(
        TimeVaryingInput((t) -> 0.0),
        TimeVaryingInput((t) -> 0.0),
        TimeVaryingInput((t) -> 298.0),
        TimeVaryingInput((t) -> 3.0),
        TimeVaryingInput((t) -> 0.012),
        TimeVaryingInput((t) -> 101325.0),
        start_date,
        FT(10),
        toml_dict;
        reference = SurfaceFluxes.ReferenceAboveApparentSink(),
    )
    radiation = ClimaLand.PrescribedRadiativeFluxes(
        FT,
        TimeVaryingInput((t) -> 600.0),
        TimeVaryingInput((t) -> 380.0),
        start_date;
        cosθs = (t, start_date) -> FT(0.8),
        frac_diff = TimeVaryingInput((t) -> 0.3),
        toml_dict,
    )
    forcing = (; atmos, radiation)
    LAI = TimeVaryingInput((t) -> FT(2))
    biomass = Canopy.PrescribedBiomassModel{FT}(;
        LAI,
        SAI = FT(0.5),
        RAI = FT(1),
        rooting_depth = FT(1),
        height = FT(10),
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
    earth_param_set = model.soil.parameters.earth_param_set
    Y.soil.ϑ_l .= FT(0.25)
    Y.soil.θ_i .= FT(0)
    ρc_s = Soil.volumetric_heat_capacity.(
        Y.soil.ϑ_l,
        Y.soil.θ_i,
        model.soil.parameters.ρc_ds,
        earth_param_set,
    )
    Y.soil.ρe_int .= Soil.volumetric_internal_energy.(
        Y.soil.θ_i,
        ρc_s,
        FT(295),
        earth_param_set,
    )
    Y.soilco2.CO2 .= FT(0.000412)
    Y.soilco2.O2 .= FT(0.21)
    Y.soilco2.SOC .= FT(5)
    Y.canopy.hydraulics.ϑ_l .= model.canopy.hydraulics.parameters.ν
    Y.canopy.energy.T .= FT(298)
    set_initial_cache! = make_set_initial_cache(model)
    set_initial_cache!(p, Y, 0.0)
    ClimaLand.Simulations.set_canopy_component_initial_conditions!(
        Y,
        p,
        model.canopy.photosynthesis,
        model.canopy,
    )
    set_initial_cache!(p, Y, 0.0)

    # The soil exchanges with the canopy air at the apparent sink of the
    # canopy, d + z_0m above the ground; the soil has no displacement height
    sfp = model.canopy.boundary_conditions.turbulent_flux_parameterization
    @test ClimaLand.ground_forcing(model, Y, p).reference ==
          SurfaceFluxes.ReferenceAboveSurface()
    @test all(parent(p.soil.turbulent_fluxes.Δz_eff) .≈ sfp.displ + sfp.z_0m)
    @test all(isfinite, parent(p.soil.turbulent_fluxes.shf))
    @test all(isfinite, parent(p.soil.turbulent_fluxes.lhf))

    # The 2 m temperature is the mean over the surfaces weighted by area
    # fraction and heat conductance
    @test :screen_level_sums in propertynames(p)
    t2m = ClimaLand.Diagnostics.compute_t2m!(nothing, Y, p, 0.0, model)
    pairs = ClimaLand.Diagnostics.screen_level_pairs(model, Y, p)
    t2m_mean = ClimaLand.screen_level_mean.(
        Val(:T),
        (
            Base.broadcasted(tuple, w, Base.materialize(s)) for (w, s) in pairs
        )...,
    )
    @test parent(t2m) == parent(t2m_mean)
end
