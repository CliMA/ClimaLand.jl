using Test
using Dates
import ClimaComms
ClimaComms.@import_required_backends
using ClimaCore
import NCDatasets
using ClimaLand
using ClimaLand.Canopy
using ClimaLand.Domains: Point
import ClimaLand.Parameters as LP
import ClimaUtilities.TimeManager: ITime

point(x) = first(Array(parent(x)))

for FT in (Float32, Float64)
    toml_dict = LP.create_toml_dict(FT)
    model = Canopy.ClimateRootingDepth{FT}(toml_dict)

    @testset "ClimateRootingDepth parameters, FT = $FT" begin
        @test model.a_tree == FT(1.062)
        @test model.b_tree == FT(0.957)
        @test model.a_grass == FT(0.429)
        @test model.b_grass == FT(0.536)
        @test model.S_half == FT(0.3)
        @test model.D95_min == FT(0.3)
        @test model.D95_max == FT(10)
        @test model.τ_tree == FT(3.1536e8)
        @test model.τ_grass == FT(3.1536e7)
        @test model isa Canopy.ClimateRootingDepth{FT}
    end

    @testset "storage_index, FT = $FT" begin
        S(PET, W, W_def) = Canopy.storage_index(FT(PET), FT(W), FT(W_def))
        # wet all year: no deficit to store
        @test S(1, 2, 0) == 0
        # a desert: the deficit exceeds the surplus, which is nothing
        @test S(2, 0.2, 1.8) == 0
        # seasonally dry: the smaller of the deficit and the surplus
        @test S(1.5, 1.5, 0.4) ≈ 0.4
        @test S(1.5, 1.2, 0.4) ≈ 0.1
        @test S(1.5, 1.2, 0.4) isa FT
    end

    @testset "climate_rooting_depth, FT = $FT" begin
        d(PET, S, tree) =
            Canopy.climate_rooting_depth(FT(PET), FT(S), FT(tree), model)
        # without a seasonal store, D95 = PET_a a of the growth form
        @test d(1, 0, 1) ≈ FT(1.062 / 3) rtol = 1e-3
        @test d(1, 0, 0) ≈ FT(0.429 / 3) rtol = 1e-3
        # savanna trees at PET_a 1.5 m, S 0.3 m: D95 2.31 m (Schenk & Jackson 2009: 2.67 m)
        @test 3 * d(1.5, 0.3, 1) ≈ FT(2.31) rtol = 1e-2
        # a large store adds b PET_a
        @test 3 * d(1, 2, 1) ≈ FT(1.062 + 0.957) rtol = 1e-3
        # deeper with a larger store, for trees than grasses, and linear in the share
        @test d(1.5, 0.4, 0.5) > d(1.5, 0.2, 0.5)
        @test d(1.5, 0.3, 1) > d(1.5, 0.3, 0)
        @test d(1.5, 0.3, 0.25) ≈ (3 * d(1.5, 0.3, 0) + d(1.5, 0.3, 1)) / 4
        # the floor in the cold, the cap where PET is very large
        @test 3 * d(0.1, 0, 0.5) ≈ model.D95_min
        @test 3 * d(10, 2, 1) ≈ model.D95_max
        @test d(1.5, 0.3, 0.5) isa FT
        # the depth of given D95 of trees and grasses
        D(D95_tree, D95_grass, tree) = Canopy.rooting_depth_from_d95(
            FT(D95_tree),
            FT(D95_grass),
            FT(tree),
            model,
        )
        @test D(2.4, 0.6, 0.5) ≈ FT(0.5)
        @test D(30, 30, 0.5) ≈ model.D95_max / 3
        @test D(2.4, 0.6, 0.5) isa FT
    end

    longlat = (FT(-118.14), FT(34.15))
    pt = Point(; z_sfc = FT(0), longlat)

    @testset "ZhouOptimalLAIModel with a ClimateRootingDepth, FT = $FT" begin
        mapped = Canopy.ZhouOptimalLAIModel{FT}(
            pt,
            toml_dict;
            rooting_depth = FT(0.5),
        )
        climate =
            Canopy.ZhouOptimalLAIModel{FT}(pt, toml_dict; rooting_depth = model)
        # only the climate depth adds its state and cache
        new_vars = (:deficit_annual, :D95_tree, :D95_grass)
        @test ClimaLand.prognostic_vars(climate) ==
              (ClimaLand.prognostic_vars(mapped)..., new_vars...)
        @test isempty(intersect(ClimaLand.prognostic_vars(mapped), new_vars))
        @test :rooting_depth in ClimaLand.auxiliary_vars(climate)
        @test :rooting_depth ∉ ClimaLand.auxiliary_vars(mapped)
        @test length(ClimaLand.auxiliary_types(climate)) ==
              length(ClimaLand.auxiliary_vars(climate)) ==
              length(ClimaLand.auxiliary_domain_names(climate))
        # the carbon pools inherit it
        wrapped = Canopy.PrognosticCarbonModel{FT}(climate, toml_dict)
        @test issubset(new_vars, ClimaLand.prognostic_vars(wrapped))
        @test wrapped.rooting_depth === model
        # the accessor
        p = (; canopy = (; biomass = (; rooting_depth = FT(1.7))))
        @test Canopy.get_rooting_depth(p, mapped) == FT(0.5)
        @test Canopy.get_rooting_depth(p, climate) == FT(1.7)
        @test Canopy.get_rooting_depth(p, wrapped) == FT(1.7)
        @test Canopy.initial_rooting_depth(mapped) == FT(0.5)
        @test Canopy.initial_rooting_depth(wrapped) ≈ model.D95_min / 3
        # the climate depth is the default
        @test Canopy.ZhouOptimalLAIModel{FT}(pt, toml_dict).rooting_depth isa
              Canopy.ClimateRootingDepth{FT}
    end

    @testset "A canopy with a ClimateRootingDepth, FT = $FT" begin
        earth_param_set = LP.LandParameters(toml_dict)
        start_date = DateTime(2005)
        radiation = PrescribedRadiativeFluxes(
            FT,
            TimeVaryingInput((t) -> FT(300)),
            TimeVaryingInput((t) -> FT(300)),
            start_date;
            cosθs = (t, s) -> default_cos_zenith_angle(
                t,
                s;
                insol_params = earth_param_set.insol_params,
                latitude = FT(40),
                longitude = FT(-120),
            ),
            toml_dict,
        )
        precip = TimeVaryingInput((t) -> FT(0))
        atmos = ClimaLand.PrescribedAtmosphere(
            precip,
            precip,
            TimeVaryingInput((t) -> FT(290)),
            TimeVaryingInput((t) -> FT(2)),
            TimeVaryingInput((t) -> FT(0.011)),
            TimeVaryingInput((t) -> FT(101325)),
            start_date,
            FT(3),
            toml_dict,
        )
        forcing =
            (; atmos, radiation, ground = PrescribedGroundConditions{FT}())
        biomass = Canopy.PrognosticCarbonModel{FT}(
            Canopy.ZhouOptimalLAIModel{FT}(
                pt,
                toml_dict;
                rooting_depth = model,
            ),
            toml_dict,
        )
        canopy = Canopy.CanopyModel{FT}(pt, forcing, toml_dict; biomass)
        Y, p, _ = initialize(canopy)
        Y.canopy.hydraulics.ϑ_l .= canopy.hydraulics.parameters.ν / 2
        Y.canopy.energy.T .= FT(290.5)
        ClimaLand.Simulations.set_canopy_component_initial_conditions!(
            Y,
            p,
            canopy.biomass,
            canopy;
            state_path = nothing,
        )
        b = Y.canopy.biomass
        # without the monthly states, the deficit starts at the annual one
        @test point(b.deficit_annual) ≈
              max(point(b.PET_annual) - point(b.precip_annual), 0)
        # and without a state, the D95 start at their climate values
        ρ_m_liq = LP.ρ_m_liq(earth_param_set)
        PET_a = point(b.PET_annual) / ρ_m_liq
        S =
            Canopy.storage_index(
                point(b.PET_annual),
                point(b.precip_annual),
                point(b.deficit_annual),
            ) / ρ_m_liq
        d95(a, b_U) = Canopy.growth_form_d95(
            PET_a,
            S,
            a,
            b_U,
            model.S_half,
            model.D95_min,
        )
        @test point(b.D95_tree) ≈ d95(model.a_tree, model.b_tree)
        @test point(b.D95_grass) ≈ d95(model.a_grass, model.b_grass)
        t0 = 0.0
        make_set_initial_cache(canopy)(p, Y, t0)
        d = point(p.canopy.biomass.rooting_depth)
        @test d ≈ Canopy.climate_rooting_depth(
            PET_a,
            S,
            point(p.canopy.biomass.composition.tree),
            model,
        )
        @test model.D95_min / 3 <= d <= model.D95_max / 3
        dY = similar(Y)
        dY .= 0
        make_compute_exp_tendency(canopy)(dY, Y, p, t0)
        # the 30-day totals are seeded from the yearly ones, so the deficit starts in
        # balance, and the D95 start at their climate values
        scale = point(b.deficit_annual) + eps(FT)
        @test point(dY.canopy.biomass.deficit_annual) ≈ 0 atol = 1e-6 * scale
        @test point(dY.canopy.biomass.D95_tree) ≈ 0 atol = 1e-6 / model.τ_tree
        @test point(dY.canopy.biomass.D95_grass) ≈ 0 atol = 1e-6 / model.τ_grass
        # away from it, each relaxes over its own timescale
        Y.canopy.biomass.D95_tree .+= 1
        Y.canopy.biomass.D95_grass .-= FT(0.1)
        make_compute_exp_tendency(canopy)(dY, Y, p, t0)
        @test point(dY.canopy.biomass.D95_tree) ≈ -1 / model.τ_tree rtol = 1e-3
        @test point(dY.canopy.biomass.D95_grass) ≈ FT(0.1) / model.τ_grass rtol =
            1e-3

        diagnostics = String[]
        ClimaLand.Diagnostics.add_diagnostics!(diagnostics, canopy, biomass)
        @test "rootd" in diagnostics
        mapped_canopy = Canopy.CanopyModel{FT}(
            pt,
            forcing,
            toml_dict;
            biomass = Canopy.ZhouOptimalLAIModel{FT}(
                pt,
                toml_dict;
                rooting_depth = FT(0.5),
            ),
        )
        mapped_diagnostics = String[]
        ClimaLand.Diagnostics.add_diagnostics!(
            mapped_diagnostics,
            mapped_canopy,
            mapped_canopy.biomass,
        )
        @test "rootd" ∉ mapped_diagnostics
    end

    @testset "PrescribedBiomassModel with a ClimateRootingDepth, FT = $FT" begin
        LAI = TimeVaryingInput((t) -> FT(2))
        tree_share = FT(0.4)
        prescribed(rooting_depth) = Canopy.PrescribedBiomassModel{FT}(
            pt,
            LAI,
            FT(3),
            toml_dict;
            tree_share,
            SAI = FT(0.5),
            RAI = FT(1),
            rooting_depth,
            height = FT(5),
        )
        mapped = prescribed(FT(0.5))
        climate = prescribed(model)
        # only the climate depth adds a state, that of the optimal-LAI model's climate
        @test isempty(ClimaLand.prognostic_vars(mapped))
        @test ClimaLand.prognostic_vars(climate) == (
            :precip_annual,
            :PET_annual,
            :water_30d,
            :PET_30d,
            :deficit_annual,
            :D95_tree,
            :D95_grass,
            :age,
        )
        @test :rooting_depth in ClimaLand.auxiliary_vars(climate)
        @test :rooting_depth ∉ ClimaLand.auxiliary_vars(mapped)
        @test length(ClimaLand.auxiliary_types(climate)) ==
              length(ClimaLand.auxiliary_vars(climate)) ==
              length(ClimaLand.auxiliary_domain_names(climate))
        @test isnothing(mapped.tree_share)
        @test climate.tree_share == tree_share
        # the climate depth needs a tree share
        @test_throws ErrorException Canopy.PrescribedBiomassModel{FT}(
            pt,
            LAI,
            toml_dict;
            rooting_depth = model,
            height = FT(5),
        )
        # the carbon pools inherit it
        wrapped =
            Canopy.PrognosticCarbonModel{FT}(climate, toml_dict; tree_share)
        @test issubset(
            ClimaLand.prognostic_vars(climate),
            ClimaLand.prognostic_vars(wrapped),
        )
        @test wrapped.rooting_depth === model

        earth_param_set = LP.LandParameters(toml_dict)
        start_date = DateTime(2005)
        radiation = PrescribedRadiativeFluxes(
            FT,
            TimeVaryingInput((t) -> FT(300)),
            TimeVaryingInput((t) -> FT(300)),
            start_date;
            cosθs = (t, s) -> default_cos_zenith_angle(
                t,
                s;
                insol_params = earth_param_set.insol_params,
                latitude = FT(40),
                longitude = FT(-120),
            ),
            toml_dict,
        )
        precip = TimeVaryingInput((t) -> FT(0))
        atmos = ClimaLand.PrescribedAtmosphere(
            precip,
            precip,
            TimeVaryingInput((t) -> FT(290)),
            TimeVaryingInput((t) -> FT(2)),
            TimeVaryingInput((t) -> FT(0.011)),
            TimeVaryingInput((t) -> FT(101325)),
            start_date,
            FT(3),
            toml_dict,
        )
        forcing =
            (; atmos, radiation, ground = PrescribedGroundConditions{FT}())
        canopy = Canopy.CanopyModel{FT}(
            pt,
            forcing,
            LAI,
            toml_dict;
            biomass = climate,
        )
        Y, p, _ = initialize(canopy)
        Y.canopy.hydraulics.ϑ_l .= canopy.hydraulics.parameters.ν / 2
        Y.canopy.energy.T .= FT(290.5)
        ClimaLand.Simulations.set_canopy_component_initial_conditions!(
            Y,
            p,
            canopy.biomass,
            canopy;
            state_path = nothing,
        )
        b = Y.canopy.biomass
        # without a state, the yearly totals start from the climatological
        # precipitation, the PET equal to it
        @test point(b.precip_annual) > 0
        @test point(b.PET_annual) == point(b.precip_annual)
        @test point(b.water_30d) ≈ point(b.precip_annual) * 30 / 365
        @test point(b.deficit_annual) == 0
        @test point(b.age) == 0
        t0 = 0.0
        make_set_initial_cache(canopy)(p, Y, t0)
        ρ_m_liq = LP.ρ_m_liq(earth_param_set)
        # no deficit, no store: the D95 start at those of the PET alone
        @test point(p.canopy.biomass.rooting_depth) ≈
              Canopy.climate_rooting_depth(
            point(b.PET_annual) / ρ_m_liq,
            FT(0),
            tree_share,
            model,
        )
        dY = similar(Y)
        dY .= 0
        make_compute_exp_tendency(canopy)(dY, Y, p, t0)
        db = dY.canopy.biomass
        # no precipitation: the yearly total decays over the long memory
        τ_long = FT(toml_dict["optimal_lai_tau_long_term"])
        @test point(db.precip_annual) ≈ -point(b.precip_annual) / τ_long
        # radiation drives a PET, which fills its totals
        @test point(db.PET_30d) > 0
        @test point(db.water_30d) < 0
        @test point(db.age) == 1

        diagnostics = String[]
        ClimaLand.Diagnostics.add_diagnostics!(diagnostics, canopy, climate)
        @test "rootd" in diagnostics
        mapped_diagnostics = String[]
        ClimaLand.Diagnostics.add_diagnostics!(
            mapped_diagnostics,
            canopy,
            mapped,
        )
        @test "rootd" ∉ mapped_diagnostics
    end

    @testset "Map of the climate rooting depth, FT = $FT" begin
        # Monthly states whose PET exceeds the water input by 1600 mol m^-2 in the 30 days
        # to each of the first 4 months; they hold the D95 of trees, not that of grasses
        path = joinpath(mktempdir(), "optimal_lai_state.nc")
        lon = collect(-180.0:10.0:170.0)
        lat = collect(-90.0:10.0:80.0)
        months = 1:12
        NCDatasets.NCDataset(path, "c") do ds
            NCDatasets.defVar(ds, "lon", lon, ("lon",))
            NCDatasets.defVar(ds, "lat", lat, ("lat",))
            NCDatasets.defVar(
                ds,
                "time",
                [DateTime(2008, month, 1) for month in months],
                ("time",);
                attrib = ["units" => "days since 2000-01-01 00:00:00"],
            )
            state(f) = Float32[f(month) for _ in lon, _ in lat, month in months]
            for (name, f) in (
                ("PET_annual", month -> 20000 + 100 * month),
                ("precip_annual", month -> 20000),
                ("PET_30d", month -> 1700),
                ("water_30d", month -> month <= 4 ? 100 : 2000),
                ("D95_tree", month -> 2.5),
                ("D95_grass", month -> NaN),
            )
                NCDatasets.defVar(ds, name, state(f), ("lon", "lat", "time"))
            end
        end
        surface_space = pt.space.surface
        tree_share = FT(0.4)
        depth = Canopy.climate_rooting_depth_map(
            surface_space,
            toml_dict;
            tree_share,
            state_path = path,
        )
        ρ_m_liq = LP.ρ_m_liq(LP.LandParameters(toml_dict))
        # the climate is the mean of the monthly states
        PET_annual = 20000 + 100 * 6.5
        precip_annual = 20000
        deficit = 4 * 1600 * 365 / 360
        D95_grass = Canopy.growth_form_d95(
            FT(PET_annual / ρ_m_liq),
            FT(
                Canopy.storage_index(PET_annual, precip_annual, deficit) /
                ρ_m_liq,
            ),
            model.a_grass,
            model.b_grass,
            model.S_half,
            model.D95_min,
        )
        @test point(depth) ≈ Canopy.rooting_depth_from_d95(
            FT(2.5),
            D95_grass,
            tree_share,
            model,
        ) rtol = 1e-4

        # the default prescribed-LAI depth is the map, with the CLM tree share
        LAI = TimeVaryingInput((t) -> FT(2))
        default = Canopy.PrescribedBiomassModel{FT}(
            pt,
            LAI,
            FT(3),
            toml_dict;
            height = FT(5),
        )
        @test default.rooting_depth isa ClimaCore.Fields.Field
        @test isempty(ClimaLand.prognostic_vars(default))
        @test isnothing(default.tree_share)
        @test point(default.rooting_depth) ≈ point(
            Canopy.climate_rooting_depth_map(
                surface_space,
                toml_dict;
                tree_share = Canopy.clm_tree_share(surface_space),
            ),
        )
    end

    @testset "Deficit from monthly states, FT = $FT" begin
        # The PET exceeds the water input by 10 mol m^-2 in the 30 days to each of the
        # first 4 months
        path = joinpath(mktempdir(), "optimal_lai_state.nc")
        lon = collect(-180.0:10.0:170.0)
        lat = collect(-90.0:10.0:80.0)
        months = 1:12
        NCDatasets.NCDataset(path, "c") do ds
            NCDatasets.defVar(ds, "lon", lon, ("lon",))
            NCDatasets.defVar(ds, "lat", lat, ("lat",))
            NCDatasets.defVar(
                ds,
                "time",
                [DateTime(2008, month, 1) for month in months],
                ("time",);
                attrib = ["units" => "days since 2000-01-01 00:00:00"],
            )
            state(f) = Float32[f(month) for _ in lon, _ in lat, month in months]
            NCDatasets.defVar(
                ds,
                "PET_30d",
                state(month -> 50),
                ("lon", "lat", "time"),
            )
            NCDatasets.defVar(
                ds,
                "water_30d",
                state(month -> month <= 4 ? 40 : 80),
                ("lon", "lat", "time"),
            )
            # a state holds the D95 of trees; that of grasses has no data
            NCDatasets.defVar(
                ds,
                "D95_tree",
                state(month -> 2.5),
                ("lon", "lat", "time"),
            )
            NCDatasets.defVar(
                ds,
                "D95_grass",
                state(month -> NaN),
                ("lon", "lat", "time"),
            )
        end
        zhou =
            Canopy.ZhouOptimalLAIModel{FT}(pt, toml_dict; rooting_depth = model)
        surface_space = pt.space.surface
        Y = ClimaCore.Fields.FieldVector(;
            canopy = (;
                biomass = NamedTuple(
                    var => ClimaCore.Fields.zeros(surface_space) for
                    var in ClimaLand.prognostic_vars(zhou)
                )
            ),
        )
        earth_param_set = LP.LandParameters(toml_dict)
        ClimaLand.Simulations.set_canopy_component_initial_conditions!(
            Y,
            nothing,
            zhou,
            (; earth_param_set),
            ClimaLand.Artifacts.optimal_lai_initial_conditions_path(),
            Canopy.modis_max_lai(surface_space),
            FT(1),
            FT(0.0120107);
            state_path = path,
            t0 = ITime(0; epoch = DateTime(2008, 3, 1)),
        )
        b = Y.canopy.biomass
        @test point(b.deficit_annual) ≈ 4 * 10 * 365 / 360 rtol = 1e-4
        @test point(b.D95_tree) ≈ FT(2.5)
        ρ_m_liq = LP.ρ_m_liq(earth_param_set)
        @test point(b.D95_grass) ≈ Canopy.growth_form_d95(
            point(b.PET_annual) / ρ_m_liq,
            Canopy.storage_index(
                point(b.PET_annual),
                point(b.precip_annual),
                point(b.deficit_annual),
            ) / ρ_m_liq,
            model.a_grass,
            model.b_grass,
            model.S_half,
            model.D95_min,
        )
    end
end
