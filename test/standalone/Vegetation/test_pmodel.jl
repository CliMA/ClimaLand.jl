"""
# P-Model Regression Tests

This module tests the ClimaLand P-Model implementation against reference outputs
from the R-based P-Model package. The P-Model predicts photosynthetic carbon
assimilation and related variables based on environmental conditions.

## Test Structure

The tests load input and expected output data from CSV files provided by the
`pmodel_unittests` artifact. Each test case includes:

### Input Variables:
- `tc`: Temperature in Celsius
- `patm`: Atmospheric pressure in Pa
- `vpd`: Vapor pressure deficit
- `co2`: CO2 concentration in ppm
- `fapar`: Fraction of absorbed photosynthetically active radiation
- `ppfd`: Photosynthetic photon flux density
- `soilm`: Soil moisture (when soil moisture stress is enabled)
- `beta`: Beta parameter for CO2 limitation
- `kphio`: intrinsic quantum yield parameter
- `do_ftemp_kphio`: Flag for temperature-dependent intrinsic quantum yield
- `do_soilmstress`: Flag for soil moisture stress

### Expected Outputs:
- `gpp`: Gross primary productivity
- Additional photosynthetic variables as computed by the P-Model

## Validation Criteria

Tests use relative tolerance of 1e-3 and absolute tolerance of 1e-3 to account
for numerical differences between implementations while ensuring scientific accuracy.
"""

using Test
using ClimaLand
import ClimaComms
ClimaComms.@import_required_backends
using ClimaLand.Canopy
using DelimitedFiles
using ClimaLand.Domains: Point
import ClimaLand.Parameters as LP
import ClimaUtilities.TimeManager: ITime
import ClimaParams
using Dates

"""
    percent_difference(a, b)

Calculate the percentage difference between `a` and `b` (reference).
"""
function percent_difference(a, b)
    return abs(a - b) / abs(b) * 100
end

"""
    create_pmodel_parameters(inputs::Dict{String, Any}, FT)

Constructs the parameter structure for the P-Model
"""
function PModelParameters(inputs::Dict{String, Any}, FT)
    # these are default values used in Stocker 2020, Scott and Smith 2022
    β_c3 = FT(inputs["beta"])
    β_c4 = FT(inputs["beta"]) / FT(9)
    cstar = FT(0.41)

    # handle temperature-dependent quantum yield
    # John B. Skillman, Quantum yield variation across the three pathways of photosynthesis: not yet out of the dark, Journal of Experimental Botany, Volume 59, Issue 7, May 2008
    ϕ0_c3 = FT(inputs["kphio"])
    ϕ0_c4 = FT(inputs["kphio"])
    ϕc = FT(inputs["kphio"])
    # Eqn 20 from Stocker 2020
    ϕa0_c3 = FT(0.352 * ϕc)
    ϕa1_c3 = FT(0.022 * ϕc)
    ϕa2_c3 = FT(-0.00034 * ϕc)
    # Scott and Smith 2022
    ϕa0_c4 = FT(0.352 * ϕc)
    ϕa1_c4 = FT(0.022 * ϕc)
    ϕa2_c4 = FT(-0.00034 * ϕc)
    temperature_dep_yield = Bool(inputs["do_ftemp_kphio"])

    return ClimaLand.Canopy.PModelParameters(;
        cstar,
        β_c3,
        β_c4,
        temperature_dep_yield,
        ϕ0_c3,
        ϕ0_c4,
        ϕa0_c3,
        ϕa1_c3,
        ϕa2_c3,
        ϕa0_c4,
        ϕa1_c4,
        ϕa2_c4,
        α = FT(1),
    )
end


"""
    csv_to_dict(data, header, row_idx)

Convert a CSV row to a dictionary, skipping missing values and the testcase column.
"""
function csv_to_dict(data, header, row_idx)
    dict = Dict{String, Any}()
    for (col_idx, col_name) in enumerate(header)
        col_name_str = string(col_name)
        value = data[row_idx, col_idx]

        # Skip testcase column and missing values
        if col_name_str != "testcase" && !ismissing(value)
            dict[col_name_str] = value
        end
    end
    return dict
end

@testset "P-model regression tests against R output" begin
    # verbose output?
    verbose = false

    # Directory containing CSV test cases
    include("../../Artifacts.jl")
    datadir = pmodel_unittests_path()
    inputs_file = joinpath(datadir, "inputs.csv")
    outputs_file = joinpath(datadir, "outputs.csv")

    # tolerances
    atol = 1e-2
    rtol = 1e-2

    # read inputs and outputs from CSV files
    inputs_data, inputs_header = readdlm(inputs_file, ',', header = true)
    outputs_data, outputs_header = readdlm(outputs_file, ',', header = true)
    inputs_header = vec(inputs_header)
    outputs_header = vec(outputs_header)

    # Get testcase column indices
    inputs_testcase_idx = findfirst(h -> string(h) == "testcase", inputs_header)
    outputs_testcase_idx =
        findfirst(h -> string(h) == "testcase", outputs_header)

    # Process each test case
    for row_idx in 1:size(inputs_data, 1)
        testcase_name = inputs_data[row_idx, inputs_testcase_idx]

        # Find corresponding output row
        output_row_idx = findfirst(
            r -> outputs_data[r, outputs_testcase_idx] == testcase_name,
            1:size(outputs_data, 1),
        )

        if output_row_idx === nothing
            @warn "No output data found for testcase: $testcase_name"
            continue
        end

        # Create inputs and outputs dictionaries using helper function
        inputs = csv_to_dict(inputs_data, inputs_header, row_idx)
        ref_outputs = csv_to_dict(outputs_data, outputs_header, output_row_idx)

        for FT in (Float32, Float64)
            toml_dict = LP.create_toml_dict(FT)
            # Convert ref_outputs to the correct FT
            ref_outputs_typed =
                Dict{String, FT}(k => FT(v) for (k, v) in ref_outputs)

            @testset "Test $testcase_name, FT = $FT" begin
                verbose &&
                    println("Running test case: $testcase_name with FT = $FT")

                # prepare constants, parameters, and drivers for the current FT
                is_c3 = FT(1)
                constants = PModelConstants(toml_dict)
                parameters = PModelParameters(inputs, FT)

                T_canopy = FT(inputs["tc"] + 273.15)  # Convert from Celsius to Kelvin
                VPD = FT(inputs["vpd"])
                ca = FT(inputs["co2"]) * FT(1e-6)  # Convert ppm to mol/mol
                P_air = FT(get(inputs, "patm", 101325.0))
                APAR = FT(inputs["fapar"]) * FT(inputs["ppfd"])
                βm =
                    Bool(inputs["do_soilmstress"]) ?
                    quadratic_soil_moisture_stress(FT(inputs["soilm"])) :
                    FT(1.0)

                # Run the model
                outputs = compute_full_pmodel_outputs(
                    parameters,
                    constants,
                    T_canopy,
                    P_air,
                    VPD,
                    ca,
                    βm,
                    APAR,
                )

                # Compare each output field
                for key in keys(ref_outputs_typed)
                    # Convert string key to symbol for named tuple access
                    key_symbol = Symbol(key)

                    if haskey(outputs, key_symbol)
                        r_out = ref_outputs_typed[key]
                        # convert gpp to kg/m^2/s
                        r_out = key == "gpp" ? r_out / FT(1000.0) : r_out

                        # convert gs to mol/m^2/s
                        r_out = key == "gs" ? r_out * P_air : r_out

                        j_out = getproperty(outputs, key_symbol)
                        diff = percent_difference(j_out, r_out)

                        # Verbose output
                        if verbose
                            println("Output: $key")
                            println("  Expected: $r_out")
                            println("  Computed: $j_out")
                            println("  Percent Difference: $diff%")
                        end
                        # Test for approximate equality
                        @test isapprox(j_out, r_out, rtol = rtol, atol = atol)
                    else
                        verbose && @warn "Missing key $key in Julia outputs"
                    end
                end
            end
        end
    end
end

@testset "Test P-model registers no callbacks" begin
    FT = Float32

    lat = FT(38.7441)
    long = FT(-92.2000)
    t0 = ITime(0, epoch = DateTime(2025))
    dt = ITime(600)
    # Canopy domain
    canopy_domain = Point(; z_sfc = FT(0.0), longlat = (long, lat))

    # Dummy atmospheric and radiation forcing
    toml_dict = LP.create_toml_dict(FT)
    atmos, radiation = prescribed_analytic_forcing(FT; toml_dict)
    ground = PrescribedGroundConditions{FT}()
    forcing = (; atmos = atmos, radiation = radiation, ground = ground)
    LAI = TimeVaryingInput(t -> FT(0.0))
    toml_dict = ClimaLand.Parameters.create_toml_dict(FT)

    canopy = CanopyModel{FT}(
        canopy_domain,
        forcing,
        LAI,
        toml_dict;
        photosynthesis = PModel{FT}(canopy_domain, toml_dict),
        conductance = PModelConductance{FT}(toml_dict),
    )
    # The P-model acclimation is a continuous prognostic RunningMean, so the model
    # registers no local-noon callback.
    @test isempty(get_model_callbacks(canopy; t0, Δt = dt))

    # With prescribed LAI, the C3 fraction is the P-model's static map.
    @test ClimaLand.Canopy.get_fractional_c3(nothing, canopy) ===
          canopy.photosynthesis.fractional_c3

    # The optimal-LAI model (the default biomass when no LAI is given) sets the
    # C3 fraction through the P-model, so it cannot be paired with Farquhar.
    @test_throws AssertionError CanopyModel{FT}(
        canopy_domain,
        forcing,
        toml_dict;
        photosynthesis = ClimaLand.Canopy.FarquharModel{FT}(
            canopy_domain,
            toml_dict,
        ),
        conductance = ClimaLand.Canopy.MedlynConductanceModel{FT}(
            canopy_domain,
            toml_dict,
        ),
    )
end


@testset "Test compute_optimal_capacities optimality computation" begin
    rtol = 1e-5
    atol = 1e-6

    for FT in (Float32, Float64)
        toml_dict = LP.create_toml_dict(FT)
        parameters = ClimaLand.Canopy.PModelParameters(
            cstar = FT(0.41),
            β_c3 = FT(146),
            β_c4 = FT(146 / 9),
            temperature_dep_yield = true,
            ϕ0_c3 = FT(0.052),
            ϕ0_c4 = FT(0.057),
            ϕa0_c3 = FT(0.352 * 0.087),
            ϕa1_c3 = FT(0.022 * 0.087),
            ϕa2_c3 = FT(-0.00034 * 0.087),
            ϕa0_c4 = FT(-0.352 * 0.087),
            ϕa1_c4 = FT(0.022 * 0.087),
            ϕa2_c4 = FT(-0.00034 * 0.087),
            α = FT(1),
        )
        constants = PModelConstants(toml_dict)

        T_canopy = FT(281.25)
        APAR = FT(0.0013948839623481035)
        ca = FT(0.00039482)
        P_air = FT(99230.0)
        VPD = FT(756.2)
        βm = FT(1.0)

        outputs_full = compute_full_pmodel_outputs(
            parameters,
            constants,
            T_canopy,
            P_air,
            VPD,
            ca,
            βm,
            APAR,
        )

        @testset "Test compute_optimal_capacities for $FT" begin
            accvars = compute_optimal_capacities(
                parameters,
                constants,
                T_canopy,
                P_air,
                VPD,
                ca,
                βm,
                APAR,
            )
            @test isapprox(
                accvars.ξ_c3,
                outputs_full.xi,
                rtol = rtol,
                atol = atol,
            )
            @test isapprox(
                accvars.Vcmax25_c3,
                outputs_full.vcmax25,
                rtol = rtol,
                atol = atol,
            )
            @test isapprox(
                accvars.Jmax25_c3,
                outputs_full.jmax25,
                rtol = rtol,
                atol = atol,
            )
        end

        @testset "Instantaneous moisture stress for $FT" begin
            βs = FT(0.4)
            unstressed = compute_optimal_capacities(
                parameters,
                constants,
                T_canopy,
                P_air,
                VPD,
                ca,
                FT(1),
                APAR,
            )
            out1 = ClimaLand.Canopy.compute_blended_pmodel_photosynthesis(
                unstressed,
                FT(1),
                P_air,
                VPD,
                ca,
                T_canopy,
                APAR,
                FT(1),
                parameters,
                constants,
            )
            outβ = ClimaLand.Canopy.compute_blended_pmodel_photosynthesis(
                unstressed,
                FT(1),
                P_air,
                VPD,
                ca,
                T_canopy,
                APAR,
                βs,
                parameters,
                constants,
            )
            # βm scales GPP, Rd, An and gs linearly
            @test outβ.GPP ≈ βs * out1.GPP
            @test outβ.Rd ≈ βs * out1.Rd
            @test outβ.An ≈ βs * out1.An
            @test outβ.gs_co2 ≈ βs * out1.gs_co2
            # At the acclimation light level, this equals the stressed optimum
            # (rpmodel convention, βm inside Vcmax25 and Jmax25)
            stressed_full = compute_full_pmodel_outputs(
                parameters,
                constants,
                T_canopy,
                P_air,
                VPD,
                ca,
                βs,
                APAR,
            )
            @test isapprox(
                outβ.GPP * constants.Mc,
                stressed_full.gpp,
                rtol = FT(1e-4),
            )
            @test isapprox(outβ.Rd, stressed_full.rd, rtol = FT(1e-4))
            @test isapprox(outβ.gs_co2, stressed_full.gs, rtol = FT(1e-4))
        end
    end
end

@testset "Test edge cases" begin
    FT = Float64
    @test !isnan(
        ClimaLand.Canopy.electron_transport_pmodel(FT(0.5), FT(0.5), FT(0)),
    )
    for FT_edge in (Float32, Float64)
        toml_dict = LP.create_toml_dict(FT_edge)
        constants = PModelConstants(toml_dict)
        parameters = PModelParameters(
            Dict{String, Any}(
                "beta" => 146,
                "kphio" => 0.087,
                "do_ftemp_kphio" => true,
            ),
            FT_edge,
        )
        # Canopy temperature at which Γstar exceeds Γ_ratio_max * ca_pp, so
        # the capped ci lies below Γstar and the unfloored mj and mc are
        # negative
        T_hot = FT_edge(355)
        P_air = FT_edge(95000)
        VPD = FT_edge(2000)
        ca = FT_edge(4e-4)
        opt = compute_optimal_capacities(
            parameters,
            constants,
            T_hot,
            P_air,
            VPD,
            ca,
            FT_edge(1),
            FT_edge(1e-3),
        )
        @test opt.Vcmax25_c3 >= 0
        @test opt.Jmax25_c3 >= 0
        acclim = compute_optimal_capacities(
            parameters,
            constants,
            FT_edge(300),
            P_air,
            VPD,
            ca,
            FT_edge(1),
            FT_edge(1e-3),
        )
        for APAR in (FT_edge(0), FT_edge(1e-3))
            inst = ClimaLand.Canopy.compute_blended_pmodel_photosynthesis(
                acclim,
                FT_edge(1),
                P_air,
                VPD,
                ca,
                T_hot,
                APAR,
                FT_edge(1),
                parameters,
                constants,
            )
            @test inst.GPP >= 0
            @test inst.gs_co2 >= 0
        end
    end
end

@testset "Growth temperature of the entropy term" begin
    for FT in (Float32, Float64)
        toml_dict = LP.create_toml_dict(FT)
        constants = PModelConstants(toml_dict)
        parameters = PModelParameters(
            Dict{String, Any}(
                "beta" => 146,
                "kphio" => 0.087,
                "do_ftemp_kphio" => true,
            ),
            FT,
        )
        T_canopy = FT(303)
        P_air = FT(95000)
        VPD = FT(1500)
        ca = FT(4e-4)
        APAR = FT(1e-3)
        args = (parameters, constants, T_canopy, P_air, VPD, ca, FT(1), APAR)
        inst_args = (
            FT(1),
            P_air,
            VPD,
            ca,
            T_canopy,
            APAR,
            FT(1),
            parameters,
            constants,
        )
        # by default the growth temperature is the canopy temperature, as in rpmodel
        opt = compute_optimal_capacities(args...)
        @test opt === compute_optimal_capacities(args..., T_canopy)
        inst = ClimaLand.Canopy.compute_blended_pmodel_photosynthesis(
            opt,
            inst_args...,
        )
        @test inst === ClimaLand.Canopy.compute_blended_pmodel_photosynthesis(
            opt,
            inst_args...,
            T_canopy,
        )
        Vcmax_factor(T, T_g) = ClimaLand.Canopy.inst_temp_scaling(
            T,
            T_g,
            constants.To,
            constants.Ha_Vcmax,
            constants.Hd_Vcmax,
            constants.aS_Vcmax,
            constants.bS_Vcmax,
            constants.R,
        )
        # the scaling is 1 at 25 °C whatever the growth temperature
        for T_g in FT.((260, 273.15, 290, 310))
            @test Vcmax_factor(constants.To, T_g) ≈ 1
        end
        # the growth temperature changes only the conversion to 25 °C: the optimal
        # Vcmax at the canopy temperature is the same, with no clamp on cold growth
        # temperatures, and the round trip returns the same assimilation
        for T_g in FT.((268.15, 290))
            opt_g = compute_optimal_capacities(args..., T_g)
            @test !(opt_g.Vcmax25_c3 ≈ opt.Vcmax25_c3)
            @test opt_g.Vcmax25_c3 * Vcmax_factor(T_canopy, T_g) ≈
                  opt.Vcmax25_c3 * Vcmax_factor(T_canopy, T_canopy)
            inst_g = ClimaLand.Canopy.compute_blended_pmodel_photosynthesis(
                opt_g,
                inst_args...,
                T_g,
            )
            @test inst_g.GPP ≈ inst.GPP
            @test inst_g.gs_co2 ≈ inst.gs_co2
        end
    end

    FT = Float64
    toml_dict = LP.create_toml_dict(FT)
    domain = Point(; z_sfc = FT(0), longlat = (FT(-92.2), FT(38.7)))
    model = PModel{FT}(domain, toml_dict)
    @test ClimaLand.prognostic_vars(model) == (:acclimated, :T_growth)
    @test model.constants.τ_growth == 30 * 86400
    @test model.time_integrated_vars.T_growth.reduction.τ ==
          model.constants.τ_growth
end

function setup_and_initialize_model(
    ::Type{FT},
    domain,
    toml_dict;
    fractional_c3,
    binarize,
) where {FT}
    start_date = DateTime("2008-03-01")
    stop_date = DateTime("2008-04-01")
    Δt = 450.0

    surface_domain = ClimaLand.Domains.obtain_surface_domain(domain)
    surface_space = domain.space.surface

    atmos, radiation = ClimaLand.prescribed_forcing_era5(
        start_date,
        stop_date,
        surface_space,
        toml_dict,
        FT;
        max_wind_speed = 25.0,
        use_lowres_forcing = true,
    )
    ground = ClimaLand.PrognosticGroundConditions{FT}()
    forcing = (; atmos, radiation)
    canopy_forcing = (; atmos, radiation, ground)

    # Read in LAI from MODIS data
    LAI = ClimaLand.Canopy.prescribed_lai_modis(
        surface_space,
        start_date,
        stop_date,
    )
    # Construct the P model manually since it is not a default
    conductance = PModelConductance{FT}(toml_dict)

    photosynthesis = PModel{FT}(domain, toml_dict; fractional_c3, binarize)

    canopy = ClimaLand.Canopy.CanopyModel{FT}(
        surface_domain,
        canopy_forcing,
        LAI,
        toml_dict;
        photosynthesis,
        prognostic_land_components = (:canopy, :snow, :soil),
        conductance,
    )

    # Construct the land model with all default components except for canopy
    land = LandModel{FT}(forcing, LAI, toml_dict, domain, Δt; canopy)

    Y, p, _ = ClimaLand.initialize(land)

    parent(p.canopy.photosynthesis.instantaneous.An) .= NaN
    parent(p.canopy.photosynthesis.instantaneous.GPP) .= NaN
    parent(p.canopy.photosynthesis.instantaneous.Rd) .= NaN
    parent(p.canopy.photosynthesis.instantaneous.gs_co2) .= NaN

    set_ic! = ClimaLand.Simulations.make_set_initial_state_from_file(
        ClimaLand.Artifacts.saturated_land_ic_path(;
            context = ClimaComms.context(land),
        ),
        land,
    )
    set_ic!(Y, p, 0.0, land)
    set_initial_cache! = make_set_initial_cache(land)
    set_initial_cache!(p, Y, 0.0)
    return Y, p, land
end

@testset "Binarize" begin
    # These tests run out of parameter memory on GPU, so they are skipped
    ClimaComms.device() isa ClimaComms.CUDADevice && return
    FT = Float32
    domain = ClimaLand.Domains.global_box_domain(
        FT;
        mask_threshold = FT(0.99),
        nelements = (10, 20, 15),
    )

    toml_dict = LP.create_toml_dict(FT)

    # c3_fraction is all ones with binarize = false
    ones_field = ones(domain.space.surface)
    Y_ones, p_ones, land_ones = setup_and_initialize_model(
        FT,
        domain,
        toml_dict;
        fractional_c3 = ones_field,
        binarize = false,
    )

    # c3_fraction is all 0.6 with binarize = true
    more_half_field = FT(0.6) .* ones(domain.space.surface)
    Y_ones2, p_ones2, land_ones2 = setup_and_initialize_model(
        FT,
        domain,
        toml_dict;
        fractional_c3 = more_half_field,
        binarize = true,
    )

    # Call update_photosynthesis! once and check the contents are the same
    ClimaLand.Canopy.update_photosynthesis!(
        p_ones,
        Y_ones,
        land_ones.canopy.photosynthesis,
        land_ones.canopy,
    )
    ClimaLand.Canopy.update_photosynthesis!(
        p_ones2,
        Y_ones2,
        land_ones2.canopy.photosynthesis,
        land_ones2.canopy,
    )

    # These quantities are weighted averages of c3
    GPP1 = p_ones.canopy.photosynthesis.instantaneous.GPP
    Rd1 = p_ones.canopy.photosynthesis.instantaneous.Rd
    gs1 = p_ones.canopy.photosynthesis.instantaneous.gs_co2

    GPP2 = p_ones2.canopy.photosynthesis.instantaneous.GPP
    Rd2 = p_ones2.canopy.photosynthesis.instantaneous.Rd
    gs2 = p_ones2.canopy.photosynthesis.instantaneous.gs_co2

    @test isequal(parent(GPP1), parent(GPP2))
    @test isequal(parent(Rd1), parent(Rd2))
    @test isequal(parent(gs1), parent(gs2))

    # Compare against c3 = 0, c3 = 1, and 0 <= c3 <= 1
    zero_field = zeros(domain.space.surface)
    Y_zeros, p_zeros, land_zeros = setup_and_initialize_model(
        FT,
        domain,
        toml_dict;
        fractional_c3 = zero_field,
        binarize = false,
    )
    ClimaLand.Canopy.update_photosynthesis!(
        p_zeros,
        Y_zeros,
        land_zeros.canopy.photosynthesis,
        land_zeros.canopy,
    )

    half_field = FT(0.5) .* ones(domain.space.surface)
    Y_half, p_half, land_half = setup_and_initialize_model(
        FT,
        domain,
        toml_dict;
        fractional_c3 = half_field,
        binarize = false,
    )
    ClimaLand.Canopy.update_photosynthesis!(
        p_half,
        Y_half,
        land_half.canopy.photosynthesis,
        land_half.canopy,
    )

    GPP0 = p_zeros.canopy.photosynthesis.instantaneous.GPP
    Rd0 = p_zeros.canopy.photosynthesis.instantaneous.Rd
    gs0 = p_zeros.canopy.photosynthesis.instantaneous.gs_co2

    GPP_half = p_half.canopy.photosynthesis.instantaneous.GPP
    Rd_half = p_half.canopy.photosynthesis.instantaneous.Rd
    gs_half = p_half.canopy.photosynthesis.instantaneous.gs_co2

    GPP_weighted = similar(GPP0)
    Rd_weighted = similar(Rd0)
    gs_weighted = similar(gs0)

    parent(GPP_weighted) .= NaN
    parent(Rd_weighted) .= NaN
    parent(gs_weighted) .= NaN

    @. GPP_weighted = FT(0.5) * (GPP0 + GPP1)
    @. Rd_weighted = FT(0.5) * (Rd0 + Rd1)
    @. gs_weighted = FT(0.5) * (gs0 + gs1)

    @test isequal(parent(GPP_weighted), parent(GPP_half))
    @test isequal(parent(Rd_weighted), parent(Rd_half))
    @test isequal(parent(gs_weighted), parent(gs_half))
end

@testset "Growth temperature state" begin
    # Same setup as the Binarize tests, which skip on GPU
    ClimaComms.device() isa ClimaComms.CUDADevice && return
    FT = Float32
    domain = ClimaLand.Domains.global_box_domain(
        FT;
        mask_threshold = FT(0.99),
        nelements = (10, 20, 15),
    )
    toml_dict = LP.create_toml_dict(FT)
    Y, p, land = setup_and_initialize_model(
        FT,
        domain,
        toml_dict;
        fractional_c3 = ones(domain.space.surface),
        binarize = false,
    )
    model = land.canopy.photosynthesis
    T_growth = Y.canopy.photosynthesis.T_growth
    # broadcasts skip the ocean columns of the masked domain
    active = Array(parent(domain.space.surface.grid.mask.is_active))[:] .== 1
    on_land(x) = Array(parent(x))[:][active]
    # the growth temperature starts at the initial air temperature
    @test on_land(T_growth) == on_land(p.drivers.T)

    # and relaxes toward the air temperature on its timescale
    T_growth .= p.drivers.T .- FT(5)
    dY = similar(Y)
    tendency! = ClimaLand.make_compute_exp_tendency(model, land.canopy)
    tendency!(dY, Y, p, 0.0)
    @test all(
        isapprox.(
            on_land(dY.canopy.photosynthesis.T_growth),
            FT(5) / model.constants.τ_growth;
            rtol = FT(1e-3),
        ),
    )

    # the canopy update converts the capacities with the growth temperature
    ClimaLand.Canopy.update_photosynthesis!(p, Y, model, land.canopy)
    (; parameters, constants) = model
    thermo_params = LP.thermodynamic_parameters(land.canopy.earth_param_set)
    fAPAR = ClimaLand.Canopy.leaf_fAPAR(p, land.canopy.radiative_transfer)
    APAR = @. ClimaLand.Canopy.compute_APAR_canopy_moles(
        fAPAR,
        p.canopy.radiative_transfer.par_d,
        land.canopy.radiative_transfer.parameters.λ_γ_PAR,
        constants.lightspeed,
        constants.planck_h,
        constants.N_a,
    )
    (; T, P, q, c_co2) = p.drivers
    T_canopy = Y.canopy.energy.T
    optimal(T_g) = @. compute_optimal_capacities(
        parameters,
        constants,
        thermo_params,
        T_canopy,
        T,
        P,
        q,
        c_co2,
        FT(1),
        APAR,
        T_g,
    )
    Vcmax25 = on_land(p.canopy.photosynthesis.optimal.Vcmax25_c3)
    @test Vcmax25 == on_land(optimal(T_growth).Vcmax25_c3)
    @test Vcmax25 != on_land(optimal(T_canopy).Vcmax25_c3)
    instantaneous = @. ClimaLand.Canopy.compute_blended_pmodel_photosynthesis(
        Y.canopy.photosynthesis.acclimated,
        FT(1),
        P,
        T,
        q,
        c_co2,
        T_canopy,
        APAR,
        p.canopy.soil_moisture_stress.βm,
        parameters,
        constants,
        thermo_params,
        T_growth,
    )
    for name in (:GPP, :Rd, :An, :gs_co2)
        @test on_land(
            getproperty(p.canopy.photosynthesis.instantaneous, name),
        ) == on_land(getproperty(instantaneous, name))
    end
end
