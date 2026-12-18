import ClimaComms
ClimaComms.@import_required_backends
import ClimaLand.Parameters as LP
using ClimaCore
using Test
using StaticArrays
using ClimaUtilities.TimeVaryingInputs: TimeVaryingInput
import ClimaUtilities.TimeManager: ITime
using ClimaLand
import Thermodynamics
import ClimaParams as CP
using Dates
import SurfaceFluxes
import SurfaceFluxes.Parameters as SFP

FT = Float32
@testset "Default model, FT = $FT" begin
    toml_dict = LP.create_toml_dict(FT)
    (pa, pr) = ClimaLand.prescribed_analytic_forcing(FT; toml_dict)
    liquid_precip = TimeVaryingInput((t) -> -1.0)
    pp = ClimaLand.PrescribedPrecipitation{FT}(liquid_precip)

    domain = ClimaLand.Domains.Plane(;
        xlim = FT.((1.0, 2.0)),
        ylim = FT.((1.0, 2.0)),
        nelements = (1, 1),
        periodic = (true, true),
    )
    coords = ClimaLand.Domains.coordinates(domain)
    zero_instance = ClimaCore.Fields.zeros(axes(coords.surface))
    @test ClimaLand.initialize_drivers((pp,), coords) ==
          NamedTuple{(:P_liq,)}((zero_instance,))
    @test ClimaLand.initialize_drivers((), coords) == (;)
    pa_keys = (:P_liq, :P_snow, :T, :P, :u, :q, :c_co2)
    pa_vals = ([zero_instance for k in pa_keys]...,)
    all_pa_keys = (pa_keys...,)
    all_pa_vals = (pa_vals...,)
    @test ClimaLand.initialize_drivers((pa,), coords) ==
          NamedTuple{all_pa_keys}(all_pa_vals)
    pr_keys = (:SW_d, :LW_d, :cosθs, :frac_diff)
    pr_vals = ([zero_instance for k in pr_keys]...,)
    all_papr_keys = (pa_keys..., pr_keys...)
    all_papr_vals = (pa_vals..., pr_vals...)
    @test ClimaLand.initialize_drivers((pa, pr), coords) ==
          NamedTuple{all_papr_keys}(all_papr_vals)
end

@testset "Driver update functions" begin
    toml_dict = LP.create_toml_dict(FT)
    f = TimeVaryingInput((t) -> 10.0)
    pa = ClimaLand.PrescribedAtmosphere(f, f, f, f, f, f, f, FT(1), toml_dict)
    pr = ClimaLand.PrescribedRadiativeFluxes(FT, f, f, f)
    domain = ClimaLand.Domains.HybridBox(;
        xlim = FT.((1.0, 2.0)),
        ylim = FT.((1.0, 2.0)),
        zlim = FT.((1.0, 2.0)),
        nelements = (1, 1, 1),
    )
    coords = ClimaLand.Domains.coordinates(domain)
    sfc_instance = ClimaCore.Fields.zeros(axes(coords.surface)) .+ 10
    p = (; drivers = ClimaLand.initialize_drivers((), coords))
    nothing_update! = ClimaLand.make_update_drivers(())
    nothing_update!(p, 0.0)
    @test p.drivers == (;)
    p = (; drivers = ClimaLand.initialize_drivers((pa,), coords))
    atmos_only_update! = ClimaLand.make_update_drivers((pa,))
    atmos_only_update!(p, 0.0)
    @test p.drivers.P_liq == sfc_instance
    @test p.drivers.P_snow == sfc_instance
    @test p.drivers.P == sfc_instance
    @test p.drivers.T == sfc_instance
    @test p.drivers.q == sfc_instance
    @test p.drivers.u == sfc_instance
    @test p.drivers.c_co2 == (sfc_instance .* 0 .+ FT(4.2e-4))

    p = (; drivers = ClimaLand.initialize_drivers((pa, pr), coords))
    update! = ClimaLand.make_update_drivers((pa, pr))
    update!(p, 0.0)
    @test p.drivers.P_liq == sfc_instance
    @test p.drivers.P_snow == sfc_instance
    @test p.drivers.P == sfc_instance
    @test p.drivers.T == sfc_instance
    @test p.drivers.q == sfc_instance
    @test p.drivers.u == sfc_instance
    @test p.drivers.c_co2 == (sfc_instance .* 0 .+ FT(4.2e-4))
    @test p.drivers.SW_d == sfc_instance
    @test p.drivers.LW_d == sfc_instance
    @test all(isnan.(parent(p.drivers.cosθs)))
    @test all(isnan.(parent(p.drivers.frac_diff)))

    p = (; drivers = ClimaLand.initialize_drivers((pr,), coords))
    rad_only_update! = ClimaLand.make_update_drivers((pr,))
    rad_only_update!(p, 0.0)
    @test p.drivers.SW_d == sfc_instance
    @test p.drivers.LW_d == sfc_instance
    @test all(isnan.(parent(p.drivers.cosθs)))
    @test all(isnan.(parent(p.drivers.frac_diff)))

    liquid_precip = TimeVaryingInput((t) -> -1.0)
    pp = ClimaLand.PrescribedPrecipitation{FT}(liquid_precip)
    precip_update! = ClimaLand.make_update_drivers((pp,))
    p = (; drivers = ClimaLand.initialize_drivers((pp,), coords))
    precip_update!(p, 0.0)
    @test p.drivers.P_liq == sfc_instance .* 0 .- FT(1)
end

@testset "PrescribedAtmosphere and PrescribedRadiativeFluxes show and summary" begin
    toml_dict = LP.create_toml_dict(FT)
    f = TimeVaryingInput((t) -> 10.0)
    start_date = DateTime(2005, 1, 1)
    for x in (
        ClimaLand.PrescribedAtmosphere(
            f,
            f,
            f,
            f,
            f,
            f,
            start_date,
            FT(1),
            toml_dict,
        ),
        ClimaLand.PrescribedRadiativeFluxes(FT, f, f, start_date),
    )
        typename = string(nameof(typeof(x)))

        out = sprint(show, MIME("text/plain"), x)
        @test occursin(typename, out)
        @test count(==('\n'), out) <= 10

        out2 = sprint(show, x)
        @test occursin(typename, out2)
        @test !occursin('\n', out2)
        out3 = sprint(show, MIME("text/plain"), x; context = :compact => true)
        @test out2 == out3

        out_summary = sprint(summary, x)
        @test occursin(typename, out_summary)
        @test !occursin('\n', out_summary)
    end
end

@testset "Gustiness models, FT = $FT" begin
    toml_dict = LP.create_toml_dict(FT)
    earth_param_set = LP.LandParameters(toml_dict)
    sf_params = LP.surface_fluxes_parameters(earth_param_set)
    β = SFP.gustiness_coeff(sf_params)
    z_i = SFP.gustiness_zi(sf_params)

    spec = SurfaceFluxes.FlooredDeardorffGustinessSpec(FT(1))
    @test spec isa SurfaceFluxes.AbstractGustinessSpec
    # The gustiness is a function of the stability parameter and the state,
    # so SurfaceFluxes uses its closed-form friction velocity
    @test !SurfaceFluxes.depends_on_ustar(spec)
    # Stable or neutral (non-positive buoyancy flux): only the floor applies
    for B in (FT(0), FT(-0.01))
        @test SurfaceFluxes.gustiness_value(spec, sf_params, B) == FT(1)
    end
    # Unstable: Deardorff value when it exceeds the floor
    B = FT(0.02)
    expected = β * cbrt(B * z_i)
    @test expected > 1
    @test SurfaceFluxes.gustiness_value(spec, sf_params, B) ≈ expected
    # A floor above the convective value wins
    @test SurfaceFluxes.gustiness_value(
        SurfaceFluxes.FlooredDeardorffGustinessSpec(FT(10)),
        sf_params,
        B,
    ) == FT(10)

    # Floors
    c = SurfaceFluxes.ConstantGustinessSpec(FT(2))
    @test SurfaceFluxes.minimum_wind_speed(spec, sf_params) == FT(1)
    @test SurfaceFluxes.minimum_wind_speed(c, sf_params) == FT(2)
    @test SurfaceFluxes.minimum_wind_speed(
        SurfaceFluxes.DeardorffGustinessSpec(),
        sf_params,
    ) == 0

    # A flux solve with the model: in calm unstable conditions the effective
    # wind speed is at least the floor, so the fluxes exceed those of a solve
    # without gustiness; the solve is a function of its inputs alone
    roughness_model = SurfaceFluxes.ConstantRoughnessParams(FT(0.01), FT(0.001))
    reference = SurfaceFluxes.ReferenceAboveSurface()
    solve(gustiness) = ClimaLand.surface_fluxes_at_a_point(
        FT(300), # T_sfc
        FT(0.015), # q_sfc
        nothing,
        nothing,
        FT(101325), # P_atmos
        FT(290), # T_atmos
        FT(0.005), # q_atmos
        FT(0.1), # u_atmos
        FT(10), # h_atmos
        FT(0), # h_sfc
        FT(0), # displ
        roughness_model,
        gustiness,
        reference,
        earth_param_set,
    )
    with_gust = solve(spec)
    @test with_gust == solve(spec)
    no_gust = solve(SurfaceFluxes.ConstantGustinessSpec(FT(0)))
    floor_only = solve(SurfaceFluxes.ConstantGustinessSpec(FT(1)))
    @test with_gust.shf > no_gust.shf > 0 # upward sensible heat flux
    @test with_gust.shf >= floor_only.shf
    @test with_gust.ustar >= floor_only.ustar
    @test with_gust.ζ < 0 # unstable
    @test isfinite(with_gust.lhf) && isfinite(with_gust.L_MO)
    # Self-consistency: the effective wind speed of the solve, u* / sqrt(Cd),
    # is the gustiness β w* of its own buoyancy flux (the mean wind is
    # negligible here), and a solve with that constant gustiness agrees to
    # within the tolerance of the stability solve
    ΔU = with_gust.ustar / sqrt(with_gust.Cd)
    B = -with_gust.ustar^3 / (SFP.von_karman_const(sf_params) * with_gust.L_MO)
    @test B > 0
    @test ΔU ≈ β * cbrt(B * z_i) rtol = sqrt(eps(FT))
    @test ΔU > 1
    same = solve(SurfaceFluxes.ConstantGustinessSpec(ΔU))
    @test same.shf ≈ with_gust.shf rtol = 1e-3
    @test same.ustar ≈ with_gust.ustar rtol = 1e-3

    # Atmospheric drivers accept a number or a gustiness model
    f = TimeVaryingInput((t) -> 10.0)
    pa = ClimaLand.PrescribedAtmosphere(f, f, f, f, f, f, f, FT(1), toml_dict)
    @test pa.gustiness == SurfaceFluxes.FlooredDeardorffGustinessSpec(FT(1))
    pa2 = ClimaLand.PrescribedAtmosphere(
        f,
        f,
        f,
        f,
        f,
        f,
        f,
        FT(1),
        toml_dict;
        gustiness = 2,
    )
    @test pa2.gustiness == SurfaceFluxes.ConstantGustinessSpec(FT(2))
    @test ClimaLand.gustiness_spec(pa2) === pa2.gustiness
    # A CoupledAtmosphere keeps the number the coupler reads; the flux solves
    # use it as the floor of a FlooredDeardorffGustinessSpec
    ca = ClimaLand.CoupledAtmosphere{FT, FT}(FT(1), FT(1))
    @test ca.gustiness == FT(1)
    @test ca.reference === SurfaceFluxes.ReferenceAboveApparentSink()
    @test ClimaLand.gustiness_spec(ca) ==
          SurfaceFluxes.FlooredDeardorffGustinessSpec(FT(1))
    @test SurfaceFluxes.without_floor(ClimaLand.gustiness_spec(ca)) ==
          SurfaceFluxes.FlooredDeardorffGustinessSpec(FT(0))
end

@testset "Turbulent flux selections, FT = $FT" begin
    toml_dict = LP.create_toml_dict(FT)
    earth_param_set = LP.LandParameters(toml_dict)
    z_0m = FT(0.01)
    z_0b = FT(0.001)
    roughness_model = SurfaceFluxes.ConstantRoughnessParams(z_0m, z_0b)
    gustiness = SurfaceFluxes.ConstantGustinessSpec(FT(1))
    reference = SurfaceFluxes.ReferenceAboveSurface()
    displ = FT(0)
    fluxes(stored) = ClimaLand.turbulent_fluxes_at_a_point(
        stored,
        FT(101325), # P_atmos
        FT(290), # T_atmos
        FT(0.005), # q_atmos
        FT(2), # u_atmos
        FT(10), # h_atmos
        FT(295), # T_sfc
        FT(0.015), # q_sfc
        roughness_model,
        nothing,
        nothing,
        FT(0), # h_sfc
        displ,
        (args...) -> FT(1),
        (args...) -> FT(1),
        gustiness,
        reference,
        earth_param_set,
    )
    # The Boolean selections are the contract of ClimaCoupler, which
    # evaluates them directly into its flux fields
    @test propertynames(fluxes(Val(false))) ==
          (:lhf, :shf, :vapor_flux, :∂lhf∂T, :∂shf∂T)
    @test propertynames(fluxes(Val(true))) == (
        :lhf,
        :shf,
        :vapor_flux,
        :∂lhf∂T,
        :∂shf∂T,
        :ρτxz,
        :ρτyz,
        :buoyancy_flux,
    )
    # A tuple of names selects from the full output, in the order given
    stored = Val((:ustar, :shf, :T_sfc, :q_sfc, :ζ, :Δz_eff, :buoyancy_flux))
    selected = fluxes(stored)
    @test propertynames(selected) ==
          (:ustar, :shf, :T_sfc, :q_sfc, :ζ, :Δz_eff, :buoyancy_flux)
    @test selected.shf == fluxes(Val(false)).shf
    @test selected.buoyancy_flux == fluxes(Val(true)).buoyancy_flux
    @test selected.T_sfc == FT(295)
    @test selected.q_sfc == FT(0.015)
    @test selected.Δz_eff == FT(10) - displ
    @test selected.ustar > 0
    @test selected.ζ < 0 # unstable
    @test eltype(values(selected)) == FT
    # Above the apparent sink, the forcing lies z_0m above the displacement
    # height in addition
    above_sink = ClimaLand.turbulent_fluxes_at_a_point(
        Val((:Δz_eff,)),
        FT(101325),
        FT(290),
        FT(0.005),
        FT(2),
        FT(10),
        FT(295),
        FT(0.015),
        roughness_model,
        nothing,
        nothing,
        FT(0),
        displ,
        (args...) -> FT(1),
        (args...) -> FT(1),
        gustiness,
        SurfaceFluxes.ReferenceAboveApparentSink(),
        earth_param_set,
    )
    @test above_sink.Δz_eff ≈ FT(10) + z_0m
    # The deprecated form without a reference, which the ClimaCoupler bucket
    # calls, measures the forcing height from the ground
    no_reference(return_extra_fluxes) = ClimaLand.turbulent_fluxes_at_a_point(
        return_extra_fluxes,
        FT(101325),
        FT(290),
        FT(0.005),
        FT(2),
        FT(10),
        FT(295),
        FT(0.015),
        roughness_model,
        nothing,
        nothing,
        FT(0),
        displ,
        (args...) -> FT(1),
        (args...) -> FT(1),
        gustiness,
        earth_param_set,
    )
    @test no_reference(Val(false)) == fluxes(Val(false))
    @test no_reference(Val(true)) == fluxes(Val(true))
end

@testset "CoupledAtmosphere and CoupledRadiativeFluxes initialization" begin
    domain = ClimaLand.Domains.global_domain(FT)
    coords = ClimaLand.Domains.coordinates(domain)

    atmos = ClimaLand.CoupledAtmosphere{FT, FT}(FT(1), FT(1))
    radiation = ClimaLand.CoupledRadiativeFluxes{FT}()
    p = (; drivers = ClimaLand.initialize_drivers((atmos, radiation), coords))

    @test keys(p.drivers) == (
        :P_liq,
        :P_snow,
        :c_co2,
        :T,
        :P,
        :q,
        :u,
        :SW_d,
        :LW_d,
        :cosθs,
        :frac_diff,
    )
end

@testset "CoupledRadiativeFluxes" begin
    toml_dict = LP.create_toml_dict(FT)
    start_date = DateTime(Date(2020, 6, 15), Time(12, 0, 0))
    domain = ClimaLand.Domains.HybridBox(;
        xlim = FT.((0, 9)),
        ylim = FT.((0, 9)),
        zlim = FT.((1, 2)),
        nelements = (10, 10, 1),
        longlat = FT.((0, 0)),
    )
    coords = ClimaLand.Domains.coordinates(domain)

    # test CoupledRadiativeFluxes with no start_date provided (will not update cosθs)
    crf_no_zenith = ClimaLand.CoupledRadiativeFluxes{FT}()
    p = (; drivers = ClimaLand.initialize_drivers((crf_no_zenith,), coords))
    p.drivers.cosθs .= FT(0)
    no_update = ClimaLand.make_update_drivers((crf_no_zenith,))
    no_update(p, 0)
    @test all(isequal(FT(0)), ClimaCore.Fields.field2array(p.drivers.cosθs))
    crf = ClimaLand.CoupledRadiativeFluxes{FT}(
        start_date;
        latitude = coords.surface.lat,
        longitude = coords.surface.long,
        toml_dict,
    )
    p = (; drivers = ClimaLand.initialize_drivers((crf,), coords))
    update_cosθs_only = ClimaLand.make_update_drivers((crf,))
    update_cosθs_only(p, 0) # populate cosθs with cos(zenith) at noon mid-summer at equator
    @test all(
        x -> isapprox(x, 0.95; atol = 0.05),
        ClimaCore.Fields.field2array(p.drivers.cosθs),
    )
    update_cosθs_only(p, 60 * 60 * 12) # populate with cos(zenith) at night
    @test all((==)(0), ClimaCore.Fields.field2array(p.drivers.cosθs)) # cos(zenith angle) at nighttime should be 0
end

# Function barriers for CPU zero-allocation checks on compute_PAR!/compute_NIR!.
function _alloc_compute_par_nir(par_buf, nir_buf, rt, rad, p, t)
    ClimaLand.Canopy.compute_PAR!(par_buf, rt, rad, p, t)
    ClimaLand.Canopy.compute_NIR!(nir_buf, rt, rad, p, t)
    return @allocated begin
        ClimaLand.Canopy.compute_PAR!(par_buf, rt, rad, p, t)
        ClimaLand.Canopy.compute_NIR!(nir_buf, rt, rad, p, t)
    end
end

@testset "Spectral SW CoupledRadiativeFluxes and band albedos" begin
    for FT in (Float32, Float64)
        toml_dict = LP.create_toml_dict(FT)
        start_date = DateTime(Date(2020, 6, 15), Time(12, 0, 0))
        domain = ClimaLand.Domains.Column(;
            zlim = (FT(-2), FT(0)),
            nelements = 5,
            longlat = (FT(-92.2), FT(38.7)),
        )
        surface_domain = ClimaLand.Domains.obtain_surface_domain(domain)
        coords = ClimaLand.Domains.coordinates(domain)

        # Default spectral_sw = false omits SW_d_vis/SW_d_nir.
        crf_inner = ClimaLand.CoupledRadiativeFluxes{FT, Nothing, Nothing}(
            nothing,
            nothing,
        )
        @test crf_inner.spectral_sw === false
        @test isnothing(crf_inner.cosθs) && isnothing(crf_inner.start_date)
        crf_def = ClimaLand.CoupledRadiativeFluxes{FT}()
        @test crf_def.spectral_sw === false
        crf_nz_spec = ClimaLand.CoupledRadiativeFluxes{FT}(; spectral_sw = true)
        @test crf_nz_spec.spectral_sw === true
        crf_type_spec = ClimaLand.CoupledRadiativeFluxes(FT; spectral_sw = true)
        @test crf_type_spec.spectral_sw === true
        crf = ClimaLand.CoupledRadiativeFluxes{FT}(
            start_date;
            latitude = coords.surface.lat,
            longitude = coords.surface.long,
            toml_dict,
        )
        crf_spec = ClimaLand.CoupledRadiativeFluxes{FT}(
            start_date;
            latitude = coords.surface.lat,
            longitude = coords.surface.long,
            toml_dict,
            spectral_sw = true,
        )
        @test crf.spectral_sw === false
        @test crf_spec.spectral_sw === true

        p_def = (; drivers = ClimaLand.initialize_drivers((crf,), coords))
        p_spec = (; drivers = ClimaLand.initialize_drivers((crf_spec,), coords))
        p_nz_spec =
            (; drivers = ClimaLand.initialize_drivers((crf_nz_spec,), coords))
        @test keys(p_def.drivers) == (:SW_d, :LW_d, :cosθs, :frac_diff)
        @test keys(p_spec.drivers) ==
              (:SW_d, :LW_d, :cosθs, :frac_diff, :SW_d_vis, :SW_d_nir)
        @test keys(p_nz_spec.drivers) == keys(p_spec.drivers)

        # Broadband 50/50 fallback (0-ULP) and active two-band routing.
        atmos, prf = ClimaLand.prescribed_analytic_forcing(FT; toml_dict)
        p_prf = (; drivers = ClimaLand.initialize_drivers((prf,), coords))
        p_prf.drivers.SW_d .= FT(400)
        p_def.drivers.SW_d .= FT(400)
        p_spec.drivers.SW_d .= FT(400)
        p_spec.drivers.SW_d_vis .= FT(180)
        p_spec.drivers.SW_d_nir .= FT(220)
        par_buf = similar(p_def.drivers.SW_d)
        nir_buf = similar(p_def.drivers.SW_d)
        for rt in (
            ClimaLand.Canopy.BeerLambertModel{FT}(surface_domain, toml_dict),
            ClimaLand.Canopy.TwoStreamModel{FT}(surface_domain, toml_dict),
        )
            @inferred ClimaLand.Canopy.compute_PAR!(
                par_buf,
                rt,
                prf,
                p_prf,
                FT(0),
            )
            @inferred ClimaLand.Canopy.compute_NIR!(
                nir_buf,
                rt,
                prf,
                p_prf,
                FT(0),
            )
            @test all(
                Array(parent(par_buf)) .===
                Array(parent(p_prf.drivers.SW_d)) ./ 2,
            )
            @test all(
                Array(parent(nir_buf)) .===
                Array(parent(p_prf.drivers.SW_d)) ./ 2,
            )

            @inferred ClimaLand.Canopy.compute_PAR!(
                par_buf,
                rt,
                crf,
                p_def,
                FT(0),
            )
            @inferred ClimaLand.Canopy.compute_NIR!(
                nir_buf,
                rt,
                crf,
                p_def,
                FT(0),
            )
            @test all(
                Array(parent(par_buf)) .===
                Array(parent(p_def.drivers.SW_d)) ./ 2,
            )
            @test all(
                Array(parent(nir_buf)) .===
                Array(parent(p_def.drivers.SW_d)) ./ 2,
            )

            @inferred ClimaLand.Canopy.compute_PAR!(
                par_buf,
                rt,
                crf_spec,
                p_spec,
                FT(0),
            )
            @inferred ClimaLand.Canopy.compute_NIR!(
                nir_buf,
                rt,
                crf_spec,
                p_spec,
                FT(0),
            )
            @test all(Array(parent(par_buf)) .=== FT(180))
            @test all(Array(parent(nir_buf)) .=== FT(220))

            if ClimaComms.device(surface_domain.space.surface) isa
               ClimaComms.CPUSingleThreaded
                @test _alloc_compute_par_nir(
                    par_buf,
                    nir_buf,
                    rt,
                    crf,
                    p_def,
                    FT(0),
                ) == 0
                @test _alloc_compute_par_nir(
                    par_buf,
                    nir_buf,
                    rt,
                    crf_spec,
                    p_spec,
                    FT(0),
                ) == 0
            end
        end

        # Verify surface_albedo_par/nir on LandModel, SoilCanopyModel, and
        # default AbstractModel fallback, plus flux-weighted broadband parity.
        LAI = TimeVaryingInput((t) -> FT(2.0))
        biomass = ClimaLand.Canopy.PrescribedBiomassModel{FT}(;
            LAI,
            SAI = FT(0.5),
            RAI = FT(1),
            rooting_depth = FT(1),
            height = FT(0.3),
        )
        land = ClimaLand.LandModel{FT}(
            (; atmos, radiation = crf_nz_spec),
            LAI,
            toml_dict,
            domain,
            FT(450);
            prognostic_land_components = (:canopy, :snow, :soil),
            biomass,
        )
        Y_l, p_l, _ = ClimaLand.initialize(land)
        Y_l.soil.ϑ_l .= FT(0.25)
        Y_l.soil.θ_i .= FT(0)
        ρc_l = ClimaLand.Soil.volumetric_heat_capacity.(
            Y_l.soil.ϑ_l,
            Y_l.soil.θ_i,
            land.soil.parameters.ρc_ds,
            land.soil.parameters.earth_param_set,
        )
        Y_l.soil.ρe_int .= ClimaLand.Soil.volumetric_internal_energy.(
            Y_l.soil.θ_i,
            ρc_l,
            FT(290),
            land.soil.parameters.earth_param_set,
        )
        Y_l.canopy.energy.T .= FT(290)
        Y_l.snow.S .= FT(0)
        Y_l.snow.S_l .= FT(0)
        Y_l.snow.U .= FT(0)
        p_l.drivers.SW_d .= FT(400)
        p_l.drivers.SW_d_vis .= FT(180)
        p_l.drivers.SW_d_nir .= FT(220)
        p_l.drivers.LW_d .= FT(350)
        p_l.drivers.cosθs .= FT(0.8)
        p_l.drivers.frac_diff .= FT(0.25)
        ClimaLand.make_set_initial_cache(land)(p_l, Y_l, FT(0))
        ClimaLand.make_update_implicit_cache(land)(p_l, Y_l, FT(0))

        α_par = @inferred ClimaLand.surface_albedo_par(land, Y_l, p_l)
        α_nir = @inferred ClimaLand.surface_albedo_nir(land, Y_l, p_l)
        α_bb = @inferred ClimaLand.surface_albedo(land, Y_l, p_l)
        @test Array(parent(α_par)) ==
              Array(parent(p_l.canopy.radiative_transfer.par.refl))
        @test Array(parent(α_nir)) ==
              Array(parent(p_l.canopy.radiative_transfer.nir.refl))
        exp_sw_u =
            FT(180) .* Array(parent(α_par)) .+ FT(220) .* Array(parent(α_nir))
        @test Array(parent(p_l.SW_u)) ≈ exp_sw_u
        @test Array(parent(α_bb)) ≈ exp_sw_u ./ FT(400)

        # Nighttime (SW_d = SW_d_vis = SW_d_nir = 0, cosθs = 0): band albedos
        # remain finite in (0, 1] on LandModel.
        p_l.drivers.SW_d .= zero(FT)
        p_l.drivers.SW_d_vis .= zero(FT)
        p_l.drivers.SW_d_nir .= zero(FT)
        p_l.drivers.cosθs .= zero(FT)
        ClimaLand.make_set_initial_cache(land)(p_l, Y_l, FT(0))
        ClimaLand.make_update_implicit_cache(land)(p_l, Y_l, FT(0))
        α_par_n = Array(parent(ClimaLand.surface_albedo_par(land, Y_l, p_l)))
        α_nir_n = Array(parent(ClimaLand.surface_albedo_nir(land, Y_l, p_l)))
        @test all(x -> isfinite(x) && zero(FT) < x <= one(FT), α_par_n)
        @test all(x -> isfinite(x) && zero(FT) < x <= one(FT), α_nir_n)

        # Default AbstractModel fallback delegates to surface_albedo.
        soil_bb = Array(
            parent(
                Base.materialize(ClimaLand.surface_albedo(land.soil, Y_l, p_l)),
            ),
        )
        @test Array(
            parent(
                Base.materialize(
                    ClimaLand.surface_albedo_par(land.soil, Y_l, p_l),
                ),
            ),
        ) == soil_bb
        @test Array(
            parent(
                Base.materialize(
                    ClimaLand.surface_albedo_nir(land.soil, Y_l, p_l),
                ),
            ),
        ) == soil_bb

        # SoilCanopyModel surface_albedo_par/nir return canopy-ground refl.
        scm_canopy = ClimaLand.Canopy.CanopyModel{FT}(
            surface_domain,
            (;
                atmos,
                radiation = crf_nz_spec,
                ground = ClimaLand.PrognosticGroundConditions{FT}(),
            ),
            LAI,
            toml_dict;
            prognostic_land_components = (:canopy, :soil, :soilco2),
            biomass,
        )
        scm = ClimaLand.SoilCanopyModel{FT}(
            (; atmos, radiation = crf_nz_spec),
            LAI,
            toml_dict,
            domain;
            canopy = scm_canopy,
        )
        Y_s, p_s, _ = ClimaLand.initialize(scm)
        p_s.canopy.radiative_transfer.par .=
            Ref((; abs = FT(0.8), refl = FT(0.08), trans = FT(0.12)))
        p_s.canopy.radiative_transfer.nir .=
            Ref((; abs = FT(0.4), refl = FT(0.42), trans = FT(0.18)))
        @test all(
            Array(
                parent(@inferred ClimaLand.surface_albedo_par(scm, Y_s, p_s)),
            ) .=== FT(0.08),
        )
        @test all(
            Array(
                parent(@inferred ClimaLand.surface_albedo_nir(scm, Y_s, p_s)),
            ) .=== FT(0.42),
        )
    end
end

@testset "Ground Conditions" begin
    for FT in (Float32, Float64)
        soil_driver = PrescribedGroundConditions{FT}()
        prognostic_soil_driver = ClimaLand.PrognosticGroundConditions{FT}()
        @test ClimaLand.Canopy.ground_albedo_PAR(
            Val((:canopy,)),
            soil_driver,
            nothing,
            nothing,
            nothing,
        ) == FT(0.2)
        @test ClimaLand.Canopy.ground_albedo_NIR(
            Val((:canopy,)),
            soil_driver,
            nothing,
            nothing,
            nothing,
        ) == FT(0.4)
        dest = [-1.0]
        t = 2.0

        evaluate!(dest, soil_driver.θ, t)
        @test dest[1] == FT(0.4)
        evaluate!(dest, soil_driver.T, t)
        @test dest[1] == FT(298.0)

        domain = ClimaLand.Domains.Plane(;
            xlim = FT.((1.0, 2.0)),
            ylim = FT.((1.0, 2.0)),
            nelements = (1, 1),
            periodic = (true, true),
        )
        coords = ClimaLand.Domains.coordinates(domain)
        zero_instance = ClimaCore.Fields.zeros(axes(coords.surface))
        p_soil_driver = (;
            drivers = (;
                θ = copy(zero_instance),
                T_ground = copy(zero_instance),
            )
        )
        @test ClimaLand.initialize_drivers((soil_driver,), coords) ==
              p_soil_driver.drivers
        update_drivers! = make_update_drivers((soil_driver,))
        update_drivers!(p_soil_driver, 0.0)
        @test p_soil_driver.drivers.θ == zero_instance .+ FT(0.4)
        @test p_soil_driver.drivers.T_ground == zero_instance .+ 298

        @test ClimaLand.initialize_drivers((prognostic_soil_driver,), coords) ==
              (;)
        update_drivers! = make_update_drivers((prognostic_soil_driver,))
        p_soil_driver.drivers.θ .= FT(0.1)
        p_soil_driver.drivers.T_ground .= -1
        update_drivers!(p_soil_driver, 0.0)
        # no change
        @test p_soil_driver.drivers.θ == (zero_instance .+ FT(0.1))
        @test p_soil_driver.drivers.T_ground == (zero_instance .- 1)
    end
end

@testset "Screen-level reconstruction, FT = $FT" begin
    toml_dict = LP.create_toml_dict(FT)
    earth_param_set = LP.LandParameters(toml_dict)
    sf_params = LP.surface_fluxes_parameters(earth_param_set)
    thermo_params = LP.thermodynamic_parameters(earth_param_set)
    κ = SFP.von_karman_const(sf_params)
    g = LP.grav(earth_param_set)
    cp_d = Thermodynamics.Parameters.cp_d(thermo_params)
    # The neutral heat profile carries the neutral turbulent Prandtl number
    Pr_0 = SFP.Pr_0(sf_params)

    z0m, z0h, Δz_eff = FT(0.1), FT(0.01), FT(20)
    T_sfc, T_air, q_sfc, q_air, ustar =
        FT(300), FT(290), FT(0.02), FT(0.01), FT(0.3)
    s = ClimaLand.screen_level_values(
        T_sfc,
        q_sfc,
        ustar,
        FT(0),
        Δz_eff,
        z0m,
        z0h,
        T_air,
        q_air,
        FT(2),
        FT(10),
        earth_param_set,
    )
    r = log((z0h + 2) / z0h) / log(Δz_eff / z0h)
    @test s.T ≈
          T_sfc + (T_air - T_sfc) * r + g / cp_d * (r * Δz_eff - (z0h + 2))
    @test s.q ≈ q_sfc + (q_air - q_sfc) * r
    @test s.u ≈ ustar / κ * log((z0m + 10) / z0m)
    @test s.g_h ≈ κ * ustar / (Pr_0 * log(Δz_eff / z0h))
    # Forcing at or below the screen height: forcing values are returned
    s_low = ClimaLand.screen_level_values(
        T_sfc,
        q_sfc,
        ustar,
        FT(0),
        FT(1.5),
        z0m,
        z0h,
        T_air,
        q_air,
        FT(2),
        FT(10),
        earth_param_set,
    )
    @test s_low.T ≈ T_air
    @test s_low.q ≈ q_air
    @test s_low.u ≈ ustar / κ * log(FT(1.5) / z0m)
    # Screen height at or below the roughness length is clamped to z0h
    s_z0 = ClimaLand.screen_level_values(
        T_sfc,
        q_sfc,
        ustar,
        FT(0),
        Δz_eff,
        z0m,
        z0h,
        T_air,
        q_air,
        FT(-1),
        FT(-1),
        earth_param_set,
    )
    @test s_z0.T ≈ T_sfc - g / cp_d * z0h
    @test s_z0.q ≈ q_sfc
    @test s_z0.u == 0
    # Arguments of different types, as with dual numbers, promote
    s_mixed = ClimaLand.screen_level_values(
        Float64(T_sfc),
        q_sfc,
        ustar,
        FT(0),
        Δz_eff,
        z0m,
        z0h,
        T_air,
        q_air,
        FT(2),
        FT(10),
        earth_param_set,
    )
    @test s_mixed.T isa Float64
    @test s_mixed.T ≈ s.T rtol = 10 * eps(FT)

    # Weighted mean over surfaces: area fraction times conductance
    s1 = (; T = FT(1), q = FT(1), u = FT(1), g_h = FT(2))
    s2 = (; T = FT(3), q = FT(3), u = FT(3), g_h = FT(1))
    @test ClimaLand.screen_level_mean(Val(:T), (FT(1), s1)) == 1
    @test ClimaLand.screen_level_mean(Val(:T), (FT(1), s1), (FT(1), s2)) ≈
          (2 * 1 + 1 * 3) / 3
    @test ClimaLand.screen_level_mean(Val(:u), (FT(0.5), s1), (FT(1), s2)) ≈
          (1 * 1 + 1 * 3) / 2
    s0 = (; T = FT(7), q = FT(0), u = FT(0), g_h = FT(0))
    @test ClimaLand.screen_level_mean(Val(:T), (FT(1), s0), (FT(1), s0)) == 7
end

@testset "Mauna Loa CO2" begin
    start_date = DateTime(2000, 3, 1)
    seconds_since_start(date) = Dates.value(date - start_date) / 1000
    for FT in (Float32, Float64)
        c_co2 = ClimaLand.prescribed_co2_mauna_loa(start_date, FT)
        dest = [zero(FT)]
        # De-seasonalized monthly means are placed on the 15th
        evaluate!(dest, c_co2, seconds_since_start(DateTime(2000, 3, 15)))
        @test dest[1] ≈ FT(369.24e-6)
        evaluate!(dest, c_co2, seconds_since_start(DateTime(2000, 3, 30, 12)))
        @test dest[1] ≈ FT((369.24e-6 + 369.44e-6) / 2)
        # Outside the record, the first or last monthly mean
        evaluate!(dest, c_co2, seconds_since_start(DateTime(1950, 1, 1)))
        @test dest[1] ≈ FT(314.44e-6)
        evaluate!(dest, c_co2, seconds_since_start(DateTime(2025, 6, 1)))
        @test dest[1] ≈ FT(425.46e-6)

        # Simulations evaluate drivers at an ITime into a surface Field
        domain = ClimaLand.Domains.Plane(;
            xlim = FT.((1.0, 2.0)),
            ylim = FT.((1.0, 2.0)),
            nelements = (1, 1),
            periodic = (true, true),
        )
        field = ClimaCore.Fields.zeros(domain.space.surface)
        t = ITime(
            Dates.value(Second(DateTime(2019, 3, 15) - start_date));
            epoch = start_date,
        )
        evaluate!(field, c_co2, t)
        @test all(parent(field) .≈ FT(410.71e-6))

        # Default CO2 of the ERA5 forcing
        column = ClimaLand.Domains.Column(;
            zlim = FT.((-1.0, 0.0)),
            nelements = 2,
            longlat = FT.((-118.1, 34.1)),
        )
        era5_start_date = DateTime(2008, 3, 15)
        (; atmos) = ClimaLand.prescribed_forcing_era5(
            era5_start_date,
            DateTime(2008, 4, 1),
            column.space.surface,
            LP.create_toml_dict(FT),
            FT;
            use_lowres_forcing = true,
        )
        surface_field = ClimaCore.Fields.zeros(column.space.surface)
        evaluate!(surface_field, atmos.c_co2, 0.0)
        @test all(parent(surface_field) .≈ FT(384.72e-6))
    end
end
@testset "ERA5 forcing read at the middle of the driver window, FT = $FT" begin
    start_date = DateTime(2008, 7, 1)
    stop_date = DateTime(2008, 7, 3)
    domain = ClimaLand.Domains.global_domain(FT; nelements = (10, 5))
    surface_space = domain.space.surface
    toml_dict = LP.create_toml_dict(FT)
    # Fields are only defined over land on the masked domain
    is_land = Array(parent(ClimaLand.Domains.landsea_mask(domain))) .> 0.5
    land(field) = Array(parent(field))[is_land]
    plain = ClimaLand.prescribed_forcing_era5(
        start_date,
        stop_date,
        surface_space,
        toml_dict,
        FT;
        use_lowres_forcing = true,
    )
    centred = ClimaLand.prescribed_forcing_era5(
        start_date,
        stop_date,
        surface_space,
        toml_dict,
        FT;
        use_lowres_forcing = true,
        driver_window = Hour(3),
    )
    value = ClimaCore.Fields.zeros(surface_space)
    expected = ClimaCore.Fields.zeros(surface_space)
    # ERA5 stamps hourly mean rates at the end of the hour they average: the
    # hour centred on the middle of [t0, t0 + 3 h) is stamped t0 + 2 h
    for t0 in (0.0, 6 * 3600.0, 15 * 3600.0)
        for (drivers, name, at) in (
            (:radiation, :SW_d, 2 * 3600),
            (:radiation, :LW_d, 2 * 3600),
            (:radiation, :frac_diff, 2 * 3600),
            (:atmos, :liquid_precip, 2 * 3600),
            (:atmos, :snow_precip, 2 * 3600),
            (:atmos, :T, 1.5 * 3600),
            (:atmos, :q, 1.5 * 3600),
            (:atmos, :P, 1.5 * 3600),
            (:atmos, :u, 1.5 * 3600),
        )
            plain_input = getproperty(getproperty(plain, drivers), name)
            centred_input = getproperty(getproperty(centred, drivers), name)
            evaluate!(expected, plain_input, t0 + at)
            # At the start of the window, as ITime, and later in the window
            for t in
                (t0, ITime(Int(t0), Second(1), start_date), t0 + 2 * 3600 + 900)
                evaluate!(value, centred_input, t)
                @test land(value) ≈ land(expected)
            end
        end

        # Insolation-weighted cos zenith from 12 samples over the window
        insol_params = LP.LandParameters(toml_dict).insol_params
        coords = ClimaCore.Fields.coordinate_field(surface_space)
        # Fields on the land-masked space are written in place, as the driver
        # update does: out-of-place broadcasts can leave masked-in cells undefined
        μ = ClimaCore.Fields.zeros(surface_space)
        sum_μ = ClimaCore.Fields.zeros(surface_space)
        sum_μ² = ClimaCore.Fields.zeros(surface_space)
        for k in 1:12
            μ .= FT.(
                ClimaLand.default_cos_zenith_angle(
                    t0 + (k - 0.5) * 900,
                    start_date;
                    latitude = coords.lat,
                    longitude = coords.long,
                    insol_params,
                ),
            )
            sum_μ .+= μ
            sum_μ² .+= μ .^ 2
        end
        expected_μ = ClimaCore.Fields.zeros(surface_space)
        @. expected_μ = ifelse(sum_μ > 0, sum_μ² / sum_μ, FT(0))
        cosθs = ClimaCore.Fields.zeros(surface_space)
        for t in (t0, t0 + 3600)
            cosθs .= FT.(centred.radiation.cosθs(t, start_date))
            @test land(cosθs) ≈ land(expected_μ) atol = 1e-5
        end
    end
end
