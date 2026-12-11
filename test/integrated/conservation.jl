using ClimaComms
ClimaComms.@import_required_backends
import ClimaTimeSteppers as CTS
using ClimaCore.MatrixFields
import ClimaCore.MatrixFields: @name
using ClimaUtilities.ClimaArtifacts
using Dates
using Test
import ClimaParams as CP
using ClimaLand
using ClimaLand.Domains
using ClimaLand.Soil
using ClimaLand.Canopy
using ClimaLand.Snow
import ClimaLand.Parameters as LP
using ClimaCore
using ClimaUtilities.TimeManager: ITime
using ClimaUtilities.TimeVaryingInputs: TimeVaryingInput
import ClimaTimeSteppers
FT = Float64
context = ClimaComms.context()
toml_dict = LP.create_toml_dict(FT)
longlat = FT.((-118.68524, 37.06156));
domain =
    ClimaLand.Domains.Column(; zlim = FT.((-15, 0)), nelements = 15, longlat)
surface_space = domain.space.surface

start_date = DateTime(2008)
stop_date = start_date + Second(450)

atmos, radiation = ClimaLand.prescribed_forcing_era5(
    start_date,
    stop_date,
    surface_space,
    toml_dict,
    FT;
    use_lowres_forcing = true,
    context,
);
forcing = (; atmos, radiation);

@testset "No lake LandModel, $(nameof(typeof(runoff)))" for runoff in (
    Soil.Runoff.TOPMODELRunoff(
        toml_dict;
        f_max = Soil.topmodel_fmax(surface_space, FT),
    ),
    Soil.Runoff.SurfaceRunoff(),
    Soil.Runoff.NoRunoff(),
)
    LAI = TimeVaryingInput((t) -> 1.0 * float(t)/450.0)
    prognostic_land_components = (:canopy, :snow, :soil)
    soil = Soil.EnergyHydrology{FT}(
        domain,
        forcing,
        toml_dict;
        prognostic_land_components,
        additional_sources = (ClimaLand.RootExtraction{FT}(),),
        runoff,
    )
    land = LandModel{FT}(
        forcing,
        LAI,
        toml_dict,
        domain,
        450.0;
        prognostic_land_components,
        soil,
        conservation = true,
    )

    Y, p, cds = initialize(land)
    # Test that the variables are added
    @test :∫F_vol_e_dt ∈ propertynames(Y)
    @test :∫F_vol_liq_water_dt ∈ propertynames(Y)
    @test :total_water ∈ propertynames(p)
    @test :total_energy ∈ propertynames(p)

    t0 = ITime(0, Second(1), start_date)
    tf = ITime(450, Second(1), start_date)
    Δt = tf - t0
    set_ic! =
        ClimaLand.Simulations.make_set_initial_state_from_atmos_and_parameters(
            land,
        )

    set_ic!(Y, p, t0, land)
    set_initial_cache! = ClimaLand.make_set_initial_cache(land)
    set_initial_cache!(p, Y, t0)
    # Test that the cache is set correctly
    sfc_cache = p.scratch1 .* 0
    energy_cache = similar(sfc_cache) .* 0
    water_cache = similar(sfc_cache) .* 0
    ClimaLand.total_liq_water_vol_per_area!(
        water_cache,
        land,
        Y,
        p,
        t0,
        sfc_cache,
    )
    @test water_cache == p.total_water
    ClimaLand.total_energy_per_area!(energy_cache, land, Y, p, t0, sfc_cache)
    @test energy_cache == p.total_energy
    exp_tendency! = ClimaLand.make_exp_tendency(land)
    imp_tendency! = ClimaLand.make_compute_imp_tendency(land)
    update_jacobian! = ClimaLand.make_compute_jacobian(land)
    jacobian = ClimaLand.initialize_jacobian(Y)
    jac_kwargs = (; jac_prototype = jacobian, Wfact = update_jacobian!)
    T_imp! = ClimaTimeSteppers.ODEFunction(imp_tendency!; jac_kwargs...)
    CL_cache_imp! = ClimaLand.make_update_implicit_cache(land)
    cache_imp! = (Y, p, t) -> CL_cache_imp!(p, Y, t)
    problem = ClimaTimeSteppers.ODEProblem(
        ClimaTimeSteppers.ClimaODEFunction(
            T_exp! = exp_tendency!,
            T_imp! = T_imp!,
            dss! = ClimaLand.dss!,
            cache_imp! = cache_imp!,
        ),
        Y,
        (t0, tf),
        p,
    )
    timestepper = ClimaTimeSteppers.IMEXAlgorithm(
        ClimaTimeSteppers.ARS111(),
        ClimaTimeSteppers.NewtonsMethod(
            max_iters = 3,
            update_j = ClimaTimeSteppers.UpdateEvery(
                ClimaTimeSteppers.NewNewtonIteration,
            ),
        ),
    )
    _integrator =
        ClimaTimeSteppers.init(problem, timestepper; dt = Δt, adaptive = false)
    ClimaTimeSteppers.step!(_integrator)
    Y = deepcopy(_integrator.u)
    p = deepcopy(_integrator.p)
    ClimaLand.total_liq_water_vol_per_area!(
        p.total_water,
        land,
        Y,
        p,
        t0,
        sfc_cache,
    )
    ClimaLand.total_energy_per_area!(p.total_energy, land, Y, p, t0, sfc_cache)
    Δ_water = p.total_water .- water_cache
    @test Array(parent(Y.∫F_vol_liq_water_dt))[1] .≈ Array(parent(Δ_water))[1]
    Δ_energy = p.total_energy .- energy_cache
    @test Array(parent(Y.∫F_vol_e_dt))[1] .≈ Array(parent(Δ_energy))[1]
end


@testset "Lake pixel Conservation" begin
    LAI = TimeVaryingInput((t) -> 0.0)
    land = LandModel{FT}(
        forcing,
        LAI,
        toml_dict,
        domain,
        450.0;
        prognostic_land_components = (:canopy, :lake, :snow, :soil),
        conservation = true,
    )
    # make it a lake!
    land.lake.inland_water_mask .= 1

    Y, p, cds = initialize(land)
    t0 = ITime(0, Second(1), start_date)
    tf = ITime(450, Second(1), start_date)
    Δt = tf - t0
    set_ic! =
        ClimaLand.Simulations.make_set_initial_state_from_atmos_and_parameters(
            land,
        )

    set_ic!(Y, p, t0, land)
    set_initial_cache! = ClimaLand.make_set_initial_cache(land)
    set_initial_cache!(p, Y, t0)
    # Test that the cache is set correctly
    sfc_cache = p.scratch1 .* 0
    energy_cache = similar(sfc_cache) .* 0
    water_cache = similar(sfc_cache) .* 0
    ClimaLand.total_liq_water_vol_per_area!(
        water_cache,
        land,
        Y,
        p,
        t0,
        sfc_cache,
    )
    @test water_cache == p.total_water
    ClimaLand.total_energy_per_area!(energy_cache, land, Y, p, t0, sfc_cache)
    @test energy_cache == p.total_energy
    exp_tendency! = ClimaLand.make_exp_tendency(land)
    imp_tendency! = ClimaLand.make_compute_imp_tendency(land)
    update_jacobian! = ClimaLand.make_compute_jacobian(land)
    jacobian = ClimaLand.initialize_jacobian(Y)
    jac_kwargs = (; jac_prototype = jacobian, Wfact = update_jacobian!)
    T_imp! = ClimaTimeSteppers.ODEFunction(imp_tendency!; jac_kwargs...)
    CL_cache_imp! = ClimaLand.make_update_implicit_cache(land)
    cache_imp! = (Y, p, t) -> CL_cache_imp!(p, Y, t)
    problem = ClimaTimeSteppers.ODEProblem(
        ClimaTimeSteppers.ClimaODEFunction(
            T_exp! = exp_tendency!,
            T_imp! = T_imp!,
            dss! = ClimaLand.dss!,
            cache_imp! = cache_imp!,
        ),
        Y,
        (t0, tf),
        p,
    )
    timestepper = ClimaTimeSteppers.IMEXAlgorithm(
        ClimaTimeSteppers.ARS111(),
        ClimaTimeSteppers.NewtonsMethod(
            max_iters = 3,
            update_j = ClimaTimeSteppers.UpdateEvery(
                ClimaTimeSteppers.NewNewtonIteration,
            ),
        ),
    )
    _integrator =
        ClimaTimeSteppers.init(problem, timestepper; dt = Δt, adaptive = false)
    ClimaTimeSteppers.step!(_integrator)
    Y = deepcopy(_integrator.u)
    p = deepcopy(_integrator.p)
    ClimaLand.total_liq_water_vol_per_area!(
        p.total_water,
        land,
        Y,
        p,
        t0,
        sfc_cache,
    )
    ClimaLand.total_energy_per_area!(p.total_energy, land, Y, p, t0, sfc_cache)
    Δ_water = p.total_water .- water_cache
    @test Array(parent(Y.∫F_vol_liq_water_dt))[1] .≈ Array(parent(Δ_water))[1]
    Δ_energy = p.total_energy .- energy_cache
    @test Array(parent(Y.∫F_vol_e_dt))[1] .≈ Array(parent(Δ_energy))[1]
end

@testset "Irrigated LandModel" begin
    # Local noon in July, when the canopy transpires
    irrigation_start = DateTime(2008, 7, 1, 20)
    atmos, radiation = ClimaLand.prescribed_forcing_era5(
        irrigation_start,
        irrigation_start + Second(450),
        surface_space,
        toml_dict,
        FT;
        use_lowres_forcing = true,
        context,
    )
    forcing = (; atmos, radiation)
    t0 = ITime(0, Second(1), irrigation_start)
    tf = ITime(450, Second(1), irrigation_start)

    # By default, a soil between the wilting point and field capacity: the canopy is
    # stressed
    function step_land(
        land;
        soil_water = (θ_low, θ_high, ν, z) -> (θ_high + θ_low) / 2,
    )
        Y, p, cds = initialize(land)
        set_ic! =
            ClimaLand.Simulations.make_set_initial_state_from_atmos_and_parameters(
                land,
            )
        set_ic!(Y, p, t0, land)
        (; θ_high, θ_low) = land.canopy.soil_moisture_stress
        @. Y.soil.ϑ_l = soil_water(
            θ_low,
            θ_high,
            land.soil.parameters.ν,
            land.soil.domain.fields.z,
        )
        ClimaLand.make_set_initial_cache(land)(p, Y, t0)
        sfc_cache = p.scratch1 .* 0
        water_0 = copy(p.total_water)
        energy_0 = copy(p.total_energy)
        exp_tendency! = ClimaLand.make_exp_tendency(land)
        imp_tendency! = ClimaLand.make_compute_imp_tendency(land)
        update_jacobian! = ClimaLand.make_compute_jacobian(land)
        jacobian = ClimaLand.initialize_jacobian(Y)
        T_imp! = ClimaTimeSteppers.ODEFunction(
            imp_tendency!;
            jac_prototype = jacobian,
            Wfact = update_jacobian!,
        )
        CL_cache_imp! = ClimaLand.make_update_implicit_cache(land)
        problem = ClimaTimeSteppers.ODEProblem(
            ClimaTimeSteppers.ClimaODEFunction(
                T_exp! = exp_tendency!,
                T_imp! = T_imp!,
                dss! = ClimaLand.dss!,
                cache_imp! = (Y, p, t) -> CL_cache_imp!(p, Y, t),
            ),
            Y,
            (t0, tf),
            p,
        )
        timestepper = ClimaTimeSteppers.IMEXAlgorithm(
            ClimaTimeSteppers.ARS111(),
            ClimaTimeSteppers.NewtonsMethod(
                max_iters = 3,
                update_j = ClimaTimeSteppers.UpdateEvery(
                    ClimaTimeSteppers.NewNewtonIteration,
                ),
            ),
        )
        integrator = ClimaTimeSteppers.init(
            problem,
            timestepper;
            dt = tf - t0,
            adaptive = false,
        )
        ClimaTimeSteppers.step!(integrator)
        Y = deepcopy(integrator.u)
        p = deepcopy(integrator.p)
        ClimaLand.total_liq_water_vol_per_area!(
            p.total_water,
            land,
            Y,
            p,
            t0,
            sfc_cache,
        )
        ClimaLand.total_energy_per_area!(
            p.total_energy,
            land,
            Y,
            p,
            t0,
            sfc_cache,
        )
        return (;
            Y,
            p,
            Δ_water = p.total_water .- water_0,
            Δ_energy = p.total_energy .- energy_0,
        )
    end
    scalar(x) = Array(parent(x))[1]
    LAI = TimeVaryingInput((t) -> 2.0)
    land_model(land_use) = LandModel{FT}(
        forcing,
        LAI,
        toml_dict,
        domain,
        450.0;
        land_use,
        conservation = true,
    )

    rainfed = step_land(land_model(nothing))
    # About 4 mm of irrigation per day
    irrigation(flux) =
        ClimaLand.PrescribedIrrigation{FT}(TimeVaryingInput((t) -> -flux))
    irrigated_land = land_model(LandUse(nothing, irrigation(FT(5e-8))))
    @test ClimaLand.get_drivers(irrigated_land)[end] ===
          irrigated_land.irrigation
    irrigated = step_land(irrigated_land)
    @test scalar(irrigated.p.drivers.irrigation) == -FT(5e-8)
    # Irrigation reaches the soil surface like rain, and the budgets close
    @test scalar(irrigated.p.soil.infiltration) <
          scalar(rainfed.p.soil.infiltration)
    @test scalar(irrigated.p.total_water) > scalar(rainfed.p.total_water)
    @test scalar(irrigated.Y.∫F_vol_liq_water_dt) ≈ scalar(irrigated.Δ_water)
    @test scalar(irrigated.Y.∫F_vol_e_dt) ≈ scalar(irrigated.Δ_energy)

    # Over a water table just below the roots, part of the irrigation runs off;
    # TOPMODEL counts only layers wetter than the porosity as saturated
    shallow = step_land(
        irrigated_land;
        soil_water = (θ_low, θ_high, ν, z) ->
            ifelse(z < -1, ν + oftype(ν, 0.001), θ_low),
    )
    @test scalar(shallow.p.soil.R_s) > 0
    @test scalar(shallow.Y.∫F_vol_liq_water_dt) ≈ scalar(shallow.Δ_water)
    @test scalar(shallow.Y.∫F_vol_e_dt) ≈ scalar(shallow.Δ_energy)

    # No irrigation is the same as no land use
    unirrigated = step_land(land_model(LandUse(nothing, irrigation(FT(0)))))
    for (a, b) in (
        (unirrigated.Y.soil.ϑ_l, rainfed.Y.soil.ϑ_l),
        (unirrigated.Y.soil.ρe_int, rainfed.Y.soil.ρe_int),
        (unirrigated.Y.canopy.energy.T, rainfed.Y.canopy.energy.T),
        (unirrigated.Y.∫F_vol_liq_water_dt, rainfed.Y.∫F_vol_liq_water_dt),
        (unirrigated.Y.∫F_vol_e_dt, rainfed.Y.∫F_vol_e_dt),
    )
        @test Array(parent(a)) == Array(parent(b))
    end

    # Lakes get no irrigation
    dry_lake, irrigated_lake =
        map((nothing, LandUse(nothing, irrigation(FT(5e-8))))) do land_use
            land = LandModel{FT}(
                forcing,
                LAI,
                toml_dict,
                domain,
                450.0;
                prognostic_land_components = (:canopy, :lake, :snow, :soil),
                land_use,
                conservation = true,
            )
            land.lake.inland_water_mask .= 1
            step_land(land)
        end
    @test scalar(irrigated_lake.p.drivers.irrigation) == -FT(5e-8)
    for (a, b) in (
        (irrigated_lake.p.soil.infiltration, dry_lake.p.soil.infiltration),
        (irrigated_lake.Y.soil.ϑ_l, dry_lake.Y.soil.ϑ_l),
        (irrigated_lake.Y.soil.ρe_int, dry_lake.Y.soil.ρe_int),
        (irrigated_lake.Y.∫F_vol_liq_water_dt, dry_lake.Y.∫F_vol_liq_water_dt),
        (irrigated_lake.Y.∫F_vol_e_dt, dry_lake.Y.∫F_vol_e_dt),
    )
        @test Array(parent(a)) == Array(parent(b))
    end

    # With the optimal LAI model, the crops have the MODIS climatological LAI
    land_use = LandUse(FT(0.4), irrigation(FT(5e-8)))
    cropland_land = LandModel{FT}(
        forcing,
        toml_dict,
        domain,
        450.0;
        land_use,
        conservation = true,
    )
    @test cropland_land.canopy.biomass.cropland.crop_fraction ===
          land_use.crop_fraction
    @test cropland_land.irrigation === land_use.irrigation
    cropland = step_land(cropland_land)
    @test scalar(cropland.p.canopy.biomass.crop_LAI) > 0
    @test scalar(cropland.Y.∫F_vol_liq_water_dt) ≈ scalar(cropland.Δ_water)
    @test scalar(cropland.Y.∫F_vol_e_dt) ≈ scalar(cropland.Δ_energy)

    # The prognostic carbon model takes the cropland of its LAI model
    crop_fraction = FT(0.4)
    biomass = Canopy.PrognosticCarbonModel{FT}(
        Canopy.ZhouOptimalLAIModel{FT}(
            ClimaLand.Domains.obtain_surface_domain(domain),
            toml_dict;
            cropland = Canopy.CroplandLAI(surface_space; crop_fraction),
        ),
        toml_dict,
    )
    carbon_land = LandModel{FT}(
        forcing,
        toml_dict,
        domain,
        450.0;
        biomass,
        land_use = LandUse(crop_fraction, irrigation(FT(5e-8))),
    )
    @test :crop_LAI in ClimaLand.auxiliary_vars(carbon_land.canopy.biomass)

    # Land use is on by default
    default_land = LandModel{FT}(forcing, LAI, toml_dict, domain, 450.0)
    @test default_land.irrigation isa ClimaLand.PrescribedIrrigation
end
