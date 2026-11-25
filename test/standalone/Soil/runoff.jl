import ClimaComms
ClimaComms.@import_required_backends
import ClimaUtilities
import ClimaUtilities.TimeVaryingInputs: TimeVaryingInput
using Dates
import ClimaParams as CP
import ClimaLand.Parameters as LP
using ClimaLand
using ClimaLand.Soil.Runoff
using Test
using ClimaCore, NCDatasets
FT = Float32
@testset "Base runoff functionality, FT = $FT" begin
    runoff = Runoff.NoRunoff()
    @test Runoff.runoff_vars(runoff) == (:infiltration,)
    @test Runoff.runoff_var_domain_names(runoff) == (:surface,)
    @test Runoff.runoff_var_types(runoff, FT) == (FT,)

    precip = 5.0
    @test Runoff.subsurface_runoff_source(runoff) == nothing
    struct Foo{FT} <: Runoff.AbstractSoilSource{FT} end
    srcs = (1, 2, 3)
    @test ClimaLand.Soil.append_source(nothing, srcs) == srcs
    @test ClimaLand.Soil.append_source(Foo{FT}(), srcs) == (srcs..., Foo{FT}())
end

@testset "Richards model, no runoff FT =$FT" begin
    domain = ClimaLand.Domains.SphericalShell(;
        radius = FT(6300e3),
        depth = FT(50.0),
        nelements = (101, 15),
        dz_tuple = FT.((5.0, 0.05)),
    )
    surface_space = domain.space.surface
    subsurface_space = domain.space.subsurface
    vg_α = ClimaCore.Fields.ones(subsurface_space) .* FT(0.2)
    hydrology_cm = map(vg_α) do (α)
        FT = typeof(α)
        ClimaLand.Soil.vanGenuchten{FT}(; α = α, n = α + FT(2))
    end
    θ_r = ClimaCore.Fields.zeros(subsurface_space)
    ν = ClimaCore.Fields.zeros(subsurface_space) .+ FT(0.5)
    K_sat = ClimaCore.Fields.zeros(subsurface_space) .+ FT(1e-6)
    S_s = ClimaCore.Fields.zeros(subsurface_space) .+ FT(1e-3)
    soil_params = ClimaLand.Soil.RichardsParameters(;
        hydrology_cm = hydrology_cm,
        ν = ν,
        K_sat = K_sat,
        S_s = S_s,
        θ_r = θ_r,
    )
    lat = ClimaCore.Fields.coordinate_field(surface_space).lat
    precip_field = @. FT(-1e-6) + FT(5e-7) * sin(lat / FT(90.0 * 2π))
    function precip_function(t; fieldvals = precip_field)
        return fieldvals
    end

    precip = TimeVaryingInput(precip_function)
    atmos = ClimaLand.PrescribedPrecipitation{FT, typeof(precip)}(precip)

    noflux = ClimaLand.Soil.WaterFluxBC((p, t) -> 0.0)
    bc = (;
        top = ClimaLand.Soil.RichardsAtmosDrivenFluxBC(atmos),
        bottom = noflux,
    )
    model = ClimaLand.Soil.RichardsModel{FT}(;
        parameters = soil_params,
        domain = domain,
        boundary_conditions = bc,
        sources = (),
    )
    Y, p, t = initialize(model)
    # set initial conditions
    z = ClimaCore.Fields.coordinate_field(domain.space.subsurface).z
    Y.soil.ϑ_l .= FT(0.6) .- FT(0.3 / 50) .* (z .+ FT(50))
    evaluate!(p.drivers.P_liq, atmos.liquid_precip, FT(0))
    set_initial_cache! = make_set_initial_cache(model)
    set_initial_cache!(p, Y, FT(0))
    @test p.soil.top_bc == p.drivers.P_liq
    @test typeof(bc.top.runoff) <: Runoff.NoRunoff
    @test :infiltration ∈ propertynames(p.soil)

    @test Runoff.get_subsurface_runoff(bc.top.runoff, Y, p) isa Nothing
    @test Runoff.get_surface_runoff(bc.top.runoff, Y, p) isa Nothing
    total_runoff = ClimaCore.Fields.ones(surface_space)
    total_runoff .= Runoff.get_total_runoff(bc.top.runoff, Y, p)
    @test total_runoff == ClimaCore.Fields.zeros(surface_space)
    @test Runoff.get_soil_fsat(bc.top.runoff, Y, p, model.domain.depth) isa
          Nothing
    @test Runoff.get_water_table_depth(
        bc.top.runoff,
        Y,
        p,
        model.domain.depth,
    ) isa Nothing

end

@testset "Richards model, TOPMODEL runoff FT =$FT" begin
    domain = ClimaLand.Domains.SphericalShell(;
        radius = FT(6300e3),
        depth = FT(50.0),
        nelements = (101, 15),
        dz_tuple = FT.((5.0, 0.05)),
    )
    surface_space = domain.space.surface
    subsurface_space = domain.space.subsurface
    f_max = ClimaCore.Fields.ones(surface_space) .* FT(0.5)
    f_over = FT(3.28) # 1/m
    R_sb = FT(1.484e-4 / 1000) # m/s
    runoff_model = Runoff.TOPMODELRunoff{FT}(;
        f_over = f_over,
        f_max = f_max,
        R_sb = R_sb,
        impedance_cutoff = FT(0.01),
    )
    @test Runoff.runoff_vars(runoff_model) == (
        :infiltration,
        :is_saturated,
        :R_s,
        :R_ss,
        :R_ess,
        :h∇,
        :is_impermeable,
        :z_frost,
        :subsfc_scratch,
    )
    @test Runoff.runoff_var_domain_names(runoff_model) == (
        :surface,
        :subsurface,
        :surface,
        :surface,
        :surface,
        :surface,
        :subsurface,
        :surface,
        :subsurface,
    )
    @test Runoff.runoff_var_types(runoff_model, FT) ==
          (FT, FT, FT, FT, FT, FT, FT, FT, FT)

    @test runoff_model.f_over == f_over
    @test runoff_model.f_max == f_max
    @test runoff_model.subsurface_source ==
          Runoff.TOPMODELSubsurfaceRunoff{FT}(R_sb, f_over)

    vg_α = ClimaCore.Fields.ones(subsurface_space) .* FT(0.2)
    hydrology_cm = map(vg_α) do (α)
        FT = typeof(α)
        ClimaLand.Soil.vanGenuchten{FT}(; α = α, n = α + FT(2))
    end
    θ_r = ClimaCore.Fields.zeros(subsurface_space)
    ν = ClimaCore.Fields.zeros(subsurface_space) .+ FT(0.5)
    K_sat = ClimaCore.Fields.zeros(subsurface_space) .+ FT(1e-6)
    S_s = ClimaCore.Fields.zeros(subsurface_space) .+ FT(1e-3)
    soil_params = ClimaLand.Soil.RichardsParameters(;
        hydrology_cm = hydrology_cm,
        ν = ν,
        K_sat = K_sat,
        S_s = S_s,
        θ_r = θ_r,
    )
    lat = ClimaCore.Fields.coordinate_field(surface_space).lat
    precip_field = @. FT(-1e-6) + FT(5e-7) * sin(lat / FT(90.0 * 2π))
    function precip_function(t; fieldvals = precip_field)
        return fieldvals
    end

    precip = TimeVaryingInput(precip_function)
    atmos = ClimaLand.PrescribedPrecipitation{FT, typeof(precip)}(precip)

    noflux = ClimaLand.Soil.WaterFluxBC((p, t) -> 0.0)
    bc = (;
        top = ClimaLand.Soil.RichardsAtmosDrivenFluxBC(atmos, runoff_model),
        bottom = noflux,
    )
    model = ClimaLand.Soil.RichardsModel{FT}(;
        parameters = soil_params,
        domain = domain,
        boundary_conditions = bc,
        sources = (),
    )
    Y, p, t = initialize(model)
    @test :R_s ∈ propertynames(p.soil)
    @test :R_ss ∈ propertynames(p.soil)
    @test :R_ess ∈ propertynames(p.soil)
    @test :h∇ ∈ propertynames(p.soil)
    @test :infiltration ∈ propertynames(p.soil)
    @test :is_saturated ∈ propertynames(p.soil)
    @test :subsfc_scratch ∈ propertynames(p.soil)

    # set initial conditions
    z = ClimaCore.Fields.coordinate_field(domain.space.subsurface).z
    Y.soil.ϑ_l .= FT(0.6) .- FT(0.3 / 50) .* (z .+ FT(50))
    evaluate!(p.drivers.P_liq, atmos.liquid_precip, FT(0))
    set_initial_cache! = make_set_initial_cache(model)
    set_initial_cache!(p, Y, FT(0))
    scratch = ClimaCore.zeros(surface_space)
    ClimaCore.Operators.column_integral_definite!(
        scratch,
        ClimaLand.heaviside.(Y.soil.ϑ_l .- model.parameters.ν),
    )
    @test scratch == p.soil.h∇
    @test p.soil.R_ss == Runoff.topmodel_ss_flux.(
        runoff_model.subsurface_source.R_sb,
        runoff_model.f_over,
        p.soil.h∇,
        model.domain.depth .- p.soil.h∇,
        model.domain.depth,
    )
    ic = Runoff.soil_infiltration_capacity(model, Y, p)
    @test ic == ClimaCore.Fields.zeros(surface_space) .- FT(1e-6) #Ksat
    @test p.soil.infiltration == @. Runoff.topmodel_surface_infiltration(
        f_max,
        f_over,
        model.domain.depth - p.soil.h∇,
        ic,
        precip_field,
    )
    @test p.soil.R_s == abs.(precip_field .- p.soil.infiltration)

    @test Base.materialize(
        Runoff.get_soil_fsat(runoff_model, Y, p, model.domain.depth),
    ) == @. runoff_model.f_max * exp(
        -runoff_model.f_over / 2 * max(model.domain.depth - p.soil.h∇, 0),
    )
    @test Runoff.get_subsurface_runoff(runoff_model, Y, p) == p.soil.R_ss
    @test Runoff.get_surface_runoff(runoff_model, Y, p) == p.soil.R_s
    total_runoff = ClimaCore.Fields.zeros(surface_space)
    total_runoff .= Runoff.get_total_runoff(runoff_model, Y, p)
    @test total_runoff == p.soil.R_s .+ p.soil.R_ss
    tmp = p.soil.R_s
    tmp .= Runoff.get_soil_fsat(runoff_model, Y, p, model.domain.depth)
    @test tmp == @. runoff_model.f_max *
             exp(-runoff_model.f_over / 2 * (model.domain.depth - p.soil.h∇))
    tmp .= Runoff.get_water_table_depth(runoff_model, model, Y, p)
    @test tmp == @. max(model.domain.depth - p.soil.h∇, 0)

    # A repeated update must leave the frost table at the bottom
    set_initial_cache!(p, Y, FT(0))
    @test all(parent(p.soil.z_frost) .== -model.domain.depth)
end

@testset "EnergyHydrology model, TOPMODEL runoff FT =$FT" begin
    domain = ClimaLand.Domains.global_box_domain(FT)
    toml_dict = LP.create_toml_dict(FT)
    atmos, radiation = ClimaLand.prescribed_forcing_era5(
        DateTime(2008),
        DateTime(2009),
        domain.space.surface,
        toml_dict,
        FT;
        max_wind_speed = 25.0,
        use_lowres_forcing = true,
    )
    forcing = (; atmos, radiation)
    model = ClimaLand.Soil.EnergyHydrology{FT}(domain, forcing, toml_dict)
    Y, p, t = initialize(model)
    @test :R_s ∈ propertynames(p.soil)
    @test :R_ss ∈ propertynames(p.soil)
    @test :R_ess ∈ propertynames(p.soil)
    @test :h∇ ∈ propertynames(p.soil)
    @test :z_frost ∈ propertynames(p.soil)
    @test :is_impermeable ∈ propertynames(p.soil)
    @test :infiltration ∈ propertynames(p.soil)
    @test :is_saturated ∈ propertynames(p.soil)
    @test :subsfc_scratch ∈ propertynames(p.soil)

    # set initial conditions
    ic_path = ClimaLand.Artifacts.spunup_ic_path()
    ClimaLand.Simulations.set_soil_initial_conditions!(
        Y,
        domain.space.subsurface,
        ic_path,
        model,
    )
    t0 = ClimaUtilities.TimeManager.ITime(0, Second(1), DateTime(2008))
    set_initial_cache! = make_set_initial_cache(model)
    set_initial_cache!(p, Y, t0)
    surface_space = domain.space.surface
    scratch = ClimaCore.zeros(surface_space)
    runoff_model = model.boundary_conditions.top.runoff
    z = domain.fields.z
    ClimaCore.Operators.column_integral_definite!(
        scratch,
        ClimaLand.heaviside.(Y.soil.ϑ_l .- model.parameters.ν) .*
        ClimaLand.heaviside.(z, p.soil.z_frost),
    )
    @test scratch == p.soil.h∇
    z_sfc = FT(0)

    function is_approx(field1, field2, land_mask; tol = eps(eltype(field2)))
        Δ = abs.(Array(parent(field1 .- field2))[land_mask])
        return all(Δ .< tol)
    end
    land_mask = Array(parent(domain.space.surface.grid.mask.is_active))[:]
    R_ss = @. Runoff.topmodel_ss_flux(
        runoff_model.subsurface_source.R_sb,
        runoff_model.f_over,
        p.soil.h∇,
        max(z_sfc - (p.soil.z_frost + p.soil.h∇), 0),
        max(z_sfc - p.soil.z_frost, sqrt(eps(FT))),
    )
    @test is_approx(p.soil.R_ss, R_ss, land_mask)
    ic = Runoff.soil_infiltration_capacity(model, Y, p)
    inf = @. Runoff.topmodel_surface_infiltration(
        runoff_model.f_max,
        runoff_model.f_over,
        max(z_sfc - (p.soil.z_frost + p.soil.h∇), 0),
        ic,
        p.drivers.P_liq,
    )
    @test is_approx(p.soil.infiltration, inf, land_mask)
    @test is_approx(
        p.soil.R_s,
        abs.(p.drivers.P_liq .- p.soil.infiltration),
        land_mask,
    )
    scratch2 = ClimaCore.zeros(surface_space)
    ClimaCore.Operators.column_integral_definite!(
        scratch2,
        p.soil.is_saturated .* ClimaLand.Soil.volumetric_internal_energy_liq.(
            p.soil.T,
            model.parameters.earth_param_set,
        ),
    )
    @test is_approx(
        p.soil.R_ess,
        scratch2 .* (p.soil.R_ss ./ max.(p.soil.h∇, eps(FT))),
        land_mask,
    )
    @test Runoff.get_subsurface_runoff(runoff_model, Y, p) == p.soil.R_ss
    @test Runoff.get_surface_runoff(runoff_model, Y, p) == p.soil.R_s
    tmp = Base.materialize(
        Runoff.get_soil_fsat(runoff_model, Y, p, domain.fields.depth),
    )
    z∇ = @. max(-(p.soil.z_frost+p.soil.h∇), 0)
    fsat = @. runoff_model.f_max * exp(-runoff_model.f_over / 2 * z∇)
    @test is_approx(tmp, fsat, land_mask)
    tmp = Base.materialize(
        Runoff.get_water_table_depth(runoff_model, model, Y, p),
    )
    @test is_approx(tmp, z∇, land_mask)

    scratch2 = ClimaCore.zeros(surface_space)
    ClimaCore.Operators.column_integral_definite!(
        scratch2,
        p.soil.is_impermeable,
    )
    z_frost_set = Array(parent(scratch2 .> eps(FT)))[land_mask]
    z_frost = Array(parent(p.soil.z_frost))[land_mask]
    @test all(z_frost[.~z_frost_set] .+ model.domain.fields.depth .≈ 0)
    @test all(z_frost[z_frost_set] .> -1 * model.domain.fields.depth)
end

@testset "Richards model, Site level runoff FT =$FT" begin
    domain = ClimaLand.Domains.SphericalShell(;
        radius = FT(6300e3),
        depth = FT(50.0),
        nelements = (101, 15),
        dz_tuple = FT.((5.0, 0.05)),
    )
    surface_space = domain.space.surface
    subsurface_space = domain.space.subsurface
    runoff_model = Runoff.SurfaceRunoff()
    @test Runoff.runoff_vars(runoff_model) ==
          (:is_saturated, :R_s, :infiltration, :subsfc_scratch)
    @test Runoff.runoff_var_domain_names(runoff_model) ==
          (:subsurface, :surface, :surface, :subsurface)
    @test Runoff.runoff_var_types(runoff_model, FT) == (FT, FT, FT, FT)


    @test runoff_model.subsurface_source == nothing

    vg_α = ClimaCore.Fields.ones(subsurface_space) .* FT(0.2)
    hydrology_cm = map(vg_α) do (α)
        FT = typeof(α)
        ClimaLand.Soil.vanGenuchten{FT}(; α = α, n = α + FT(2))
    end
    θ_r = ClimaCore.Fields.zeros(subsurface_space)
    ν = ClimaCore.Fields.zeros(subsurface_space) .+ FT(0.5)
    K_sat = ClimaCore.Fields.zeros(subsurface_space) .+ FT(1e-6)
    S_s = ClimaCore.Fields.zeros(subsurface_space) .+ FT(1e-3)
    soil_params = ClimaLand.Soil.RichardsParameters(;
        hydrology_cm = hydrology_cm,
        ν = ν,
        K_sat = K_sat,
        S_s = S_s,
        θ_r = θ_r,
    )
    lat = ClimaCore.Fields.coordinate_field(surface_space).lat
    precip_field = @. FT(-1e-6) + FT(5e-7) * sin(lat / FT(90.0 * 2π))
    function precip_function(t; fieldvals = precip_field)
        return fieldvals
    end

    precip = TimeVaryingInput(precip_function)
    atmos = ClimaLand.PrescribedPrecipitation{FT, typeof(precip)}(precip)

    noflux = ClimaLand.Soil.WaterFluxBC((p, t) -> 0.0)
    bc = (;
        top = ClimaLand.Soil.RichardsAtmosDrivenFluxBC(atmos, runoff_model),
        bottom = noflux,
    )
    model = ClimaLand.Soil.RichardsModel{FT}(;
        parameters = soil_params,
        domain = domain,
        boundary_conditions = bc,
        sources = (),
    )
    Y, p, t = initialize(model)
    @test :R_s ∈ propertynames(p.soil)
    @test :infiltration ∈ propertynames(p.soil)
    @test :is_saturated ∈ propertynames(p.soil)

    # set initial conditions
    z = ClimaCore.Fields.coordinate_field(domain.space.subsurface).z
    Y.soil.ϑ_l .= FT(0.6) .- FT(0.3 / 50) .* (z .+ FT(50))
    evaluate!(p.drivers.P_liq, atmos.liquid_precip, FT(0))
    set_initial_cache! = make_set_initial_cache(model)
    set_initial_cache!(p, Y, FT(0))
    ic = Runoff.soil_infiltration_capacity(model, Y, p)
    @test ic == ClimaCore.Fields.zeros(surface_space) .- FT(1e-6) #Ksat
    @test p.soil.infiltration == Runoff.surface_infiltration.(
        ic,
        precip_field,
        ClimaLand.Domains.top_center_to_surface(p.soil.is_saturated),
    )
    @test p.soil.R_s == abs.(precip_field .- p.soil.infiltration)
    @test Runoff.get_surface_runoff(runoff_model, Y, p) == p.soil.R_s
    total_runoff = ClimaCore.Fields.zeros(surface_space)
    total_runoff .= Runoff.get_total_runoff(runoff_model, Y, p)
    @test total_runoff == p.soil.R_s
end
