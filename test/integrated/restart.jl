using Test
import ClimaComms
ClimaComms.@import_required_backends
import ClimaCore
import ClimaUtilities
import ClimaUtilities.TimeManager: ITime, date, epoch
import ClimaLand
import ClimaLand.Parameters as LP
import ClimaLand.Simulations: LandSimulation, step!
using Dates

@testset "Land restart, prognostic LAI: $prognostic_lai, climate rooting depth: $climate_depth" for (
    prognostic_lai,
    climate_depth,
) in (
    (false, false),
    (false, true),
    (true, false),
    (true, true),
)
    # Integrate the global land model (soil, snow, soil CO2, inland water, and a
    # canopy which uses the P-model for photosynthesis; this is the configuration of
    # experiments/long_runs/snowy_land_pmodel.jl) for `n_steps`, saving a checkpoint
    # after `n_steps_to_checkpoint`. Then restart from that checkpoint and integrate
    # to the same final time, and compare against the uninterrupted simulation.
    # With `prognostic_lai`, LAI comes from the `ZhouOptimalLAIModel`, wrapped in the
    # carbon pools of `PrognosticCarbonModel` as in the long run, whose time-integrated
    # variables and pools are part of the state. With `climate_depth`, the rooting depth
    # is a `ClimateRootingDepth`, which lives in the cache and is rebuilt from the state.
    FT = Float64
    context = ClimaComms.context()
    start_date = DateTime(2008, 3, 1)
    Δt = 900.0
    n_steps = 18
    # 3 hours, the interval at which `LandSimulation` updates the drivers by default.
    # The checkpoint is taken on one of those updates so that the restarted
    # simulation, whose update schedule starts at the checkpoint rather than at
    # `start_date`, sees the same forcing as the original run.
    n_steps_to_checkpoint = 12
    stop_date = start_date + Second(n_steps * Δt)
    checkpoint_date = start_date + Second(n_steps_to_checkpoint * Δt)
    t0 = ITime(0, Second(1), start_date)

    root_path =
        "land_pmodel" *
        (prognostic_lai ? "_opt_lai" : "") *
        (climate_depth ? "_rootd" : "") *
        "_restart"
    output_dir =
        ClimaUtilities.OutputPathGenerator.generate_output_path(root_path)

    # A coarse version of the long run: the restart machinery does not depend on
    # resolution, and this keeps the solves cheap.
    domain = ClimaLand.Domains.global_domain(
        FT;
        nelements = (10, 5),
        mask_threshold = FT(0.99),
        context,
    )
    toml_dict = LP.create_toml_dict(FT)
    atmos, radiation = ClimaLand.prescribed_forcing_era5(
        start_date,
        stop_date,
        domain.space.surface,
        toml_dict,
        FT;
        use_lowres_forcing = true,
        context,
    )
    prognostic_land_components = (:canopy, :lake, :snow, :soil, :soilco2)
    model = if prognostic_lai
        surface_domain = ClimaLand.Domains.obtain_surface_domain(domain)
        rooting_depth =
            climate_depth ?
            ClimaLand.Canopy.ClimateRootingDepth{FT}(toml_dict) :
            ClimaLand.Canopy.clm_rooting_depth(surface_domain.space.surface)
        ClimaLand.LandModel{FT}(
            (; atmos, radiation),
            toml_dict,
            domain,
            Δt;
            prognostic_land_components,
            biomass = ClimaLand.Canopy.PrognosticCarbonModel{FT}(
                ClimaLand.Canopy.ZhouOptimalLAIModel{FT}(
                    surface_domain,
                    toml_dict;
                    rooting_depth,
                ),
                toml_dict,
            ),
        )
    else
        LAI = ClimaLand.Canopy.prescribed_lai_modis(
            domain.space.surface,
            start_date,
            stop_date,
        )
        # With `climate_depth`, the prescribed-LAI biomass integrates the climate of
        # its `ClimateRootingDepth`, as in the long run.
        surface_domain = ClimaLand.Domains.obtain_surface_domain(domain)
        biomass =
            climate_depth ?
            ClimaLand.Canopy.PrescribedBiomassModel{FT}(
                surface_domain,
                LAI,
                ClimaLand.Canopy.modis_max_lai(surface_domain.space.surface),
                toml_dict;
                rooting_depth = ClimaLand.Canopy.ClimateRootingDepth{FT}(
                    toml_dict,
                ),
            ) : nothing
        ClimaLand.LandModel{FT}(
            (; atmos, radiation),
            LAI,
            toml_dict,
            domain,
            Δt;
            biomass,
            prognostic_land_components,
        )
    end
    @test model.canopy.photosynthesis isa ClimaLand.Canopy.PModel
    @test (model.canopy.biomass isa ClimaLand.Canopy.PrognosticCarbonModel) ==
          prognostic_lai
    if prognostic_lai
        # A `canopy` passed with a `biomass` must use it.
        components =
            (; model.canopy, model.snow, model.soil, model.soilco2, model.lake)
        with_biomass(biomass) = ClimaLand.LandModel{FT}(
            (; atmos, radiation),
            toml_dict,
            domain,
            Δt;
            prognostic_land_components,
            biomass,
            components...,
        )
        @test with_biomass(model.canopy.biomass).canopy === model.canopy
        @test_throws ErrorException with_biomass(
            ClimaLand.Canopy.ZhouOptimalLAIModel{FT}(
                model.canopy.biomass.lai_model.parameters;
                SAI = FT(0),
                RAI = FT(1),
                rooting_depth = FT(1),
                height = FT(1),
                tree_share = FT(1),
            ),
        )
    end

    set_ic! = ClimaLand.Simulations.make_set_initial_state_from_file(
        ClimaLand.Artifacts.soil_ic_2008_50m_path(; context),
        model;
        enforce_constraints = true,
    )

    simulation = LandSimulation(
        start_date,
        stop_date,
        Δt,
        model;
        set_ic!,
        user_callbacks = (
            ClimaLand.CheckpointCallback(
                ITime(n_steps_to_checkpoint * Δt, epoch = start_date),
                output_dir,
                t0;
                model,
            ),
        ),
        diagnostics = nothing,
    )
    for _ in 1:n_steps_to_checkpoint
        step!(simulation)
    end
    Y_checkpoint = deepcopy(simulation._integrator.u)
    for _ in 1:(n_steps - n_steps_to_checkpoint)
        step!(simulation)
    end
    @test date(simulation._integrator.t) == stop_date

    restart_file = ClimaLand.find_restart(root_path)
    @test !isnothing(restart_file)
    t_restart = ClimaLand.initial_time_from_checkpoint(restart_file; model)
    @test date(t_restart) == checkpoint_date
    # The restarted simulation keeps the epoch of the original one, as ClimaCoupler
    # does, so its time counts from `start_date` and not from the checkpoint.
    @test epoch(t_restart) == start_date

    restart_t0, restart_tf, restart_Δt = promote(
        t_restart,
        ITime(Dates.value(Second(stop_date - start_date)); epoch = start_date),
        ITime(Δt; epoch = start_date),
    )
    @test float(restart_t0) == n_steps_to_checkpoint * Δt

    restarted_simulation() = LandSimulation(
        restart_t0,
        restart_tf,
        restart_Δt,
        model;
        set_ic! = (Y, p, t, model) ->
            ClimaLand.set_initial_conditions_from_checkpoint!(
                Y,
                restart_file;
                model,
            ),
        user_callbacks = (),
        diagnostics = nothing,
    )

    """
        prognostic_fields(Y, prefix = "")

    Return the fields of the state `Y` paired with their names, e.g.
    `"soil.ϑ_l" => Y.soil.ϑ_l`.
    """
    function prognostic_fields(Y, prefix = "")
        fields = Pair{String, Any}[]
        for property_name in propertynames(Y)
            field = getproperty(Y, property_name)
            name = isempty(prefix) ? "$property_name" : "$prefix.$property_name"
            if field isa ClimaCore.Fields.Field
                push!(fields, name => field)
            else
                append!(fields, prognostic_fields(field, name))
            end
        end
        return fields
    end

    """
        compare_states(expected, actual; rtol = 0)

    Test that every field of the state `actual` matches `expected` to a relative
    tolerance of `rtol`, comparing the largest deviation of a field against the
    largest value it takes. With the default `rtol` the states must be identical.
    """
    function compare_states(expected, actual; rtol = 0)
        for ((name, expected_field), (_, actual_field)) in
            zip(prognostic_fields(expected), prognostic_fields(actual))
            @testset "$name" begin
                expected_values = Array(parent(expected_field))
                actual_values = Array(parent(actual_field))
                @test maximum(abs.(expected_values .- actual_values)) <=
                      rtol * maximum(abs.(expected_values))
            end
        end
    end

    restart = restarted_simulation()
    @testset "State read from the checkpoint" begin
        compare_states(Y_checkpoint, restart._integrator.u)
    end

    for _ in 1:(n_steps - n_steps_to_checkpoint)
        step!(restart)
    end
    @test date(restart._integrator.t) == stop_date
    # The state evolves after the checkpoint, so the comparisons below are not
    # satisfied trivially.
    @test Array(parent(restart._integrator.u.soil.ρe_int)) !=
          Array(parent(Y_checkpoint.soil.ρe_int))
    if prognostic_lai
        @test Array(parent(restart._integrator.u.canopy.biomass.LAI)) !=
              Array(parent(Y_checkpoint.canopy.biomass.LAI))
        @test Array(parent(restart._integrator.u.canopy.biomass.A0c4_annual)) !=
              Array(parent(Y_checkpoint.canopy.biomass.A0c4_annual))
        @test Array(parent(restart._integrator.u.canopy.biomass.C_leaf)) !=
              Array(parent(Y_checkpoint.canopy.biomass.C_leaf))
    end

    # Only the state is checkpointed, so the restarted simulation rebuilds its cache
    # from it
    @testset "Final state after restarting" begin
        compare_states(simulation._integrator.u, restart._integrator.u)
    end
    if climate_depth
        @test Array(
            parent(restart._integrator.p.canopy.biomass.rooting_depth),
        ) == Array(
            parent(simulation._integrator.p.canopy.biomass.rooting_depth),
        )
    end

    rm(root_path; recursive = true)

end
