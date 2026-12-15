# This script tests `canopy_sw_rt_two_stream` against `pySellersTwoStream`,
# checks radiative energy conservation and physical bounds across `Float32` and
# `Float64`, exercises the removable singularity at `σ → 0` and degenerate edge
# inputs, verifies `n_layers` invariance, and checks CPU/GPU `Field` parity.

using Test
using ClimaLand
import ClimaComms
ClimaComms.@import_required_backends
using ClimaLand.Canopy
using DelimitedFiles
using ClimaLand.Domains: Point, Plane
import Random
import ClimaLand.Parameters as LP
import ClimaParams
using ClimaCore

@testset "Comparison to pySellersTwoStream" begin
    include("../../Artifacts.jl")

    # Read the test data from the ClimaArtifact
    datapath = twostr_test_data_path()

    data = joinpath(datapath, "twostr_test.csv")
    test_set = readdlm(data, ',')

    # Floating point precision to use
    FT = Float32
    @testset "Two-Stream Model Correctness, FT = $FT" begin
        toml_dict = LP.create_toml_dict(FT)
        # Read the conditions for each setup parameter from the test file
        column_names = test_set[1, :]
        cosθs = FT.(test_set[2:end, column_names .== "mu"])
        LAI = FT.(test_set[2:end, column_names .== "LAI"])
        a_soil = FT.(test_set[2:end, column_names .== "a_soil"])
        n_layers = UInt64.(test_set[2:end, column_names .== "n_layers"])
        PropDif = FT.(test_set[2:end, column_names .== "prop_diffuse"])

        # setup spatially varying params as both float and spatially varying
        domain = Point(; z_sfc = FT(0.0))
        lds = FT.(test_set[2:end, column_names .== "ld"])
        lds_field = map(x -> fill(x, domain.space.surface), lds)
        α_PAR_leaf_scalars = FT.(test_set[2:end, column_names .== "rho"])
        α_PAR_leaf_fields =
            map(x -> fill(x, domain.space.surface), α_PAR_leaf_scalars)
        τ_scalars = FT.(test_set[2:end, column_names .== "tau"])
        τ_fields = map(x -> fill(x, domain.space.surface), τ_scalars)
        # loop through once with params as floats, then with params as fields
        Ω_cases = (FT(1), fill(FT(1), domain.space.surface))
        α_PAR_leaf_cases = (α_PAR_leaf_scalars, α_PAR_leaf_fields)
        τ_PAR_leaf_cases = (τ_scalars, τ_fields)
        α_NIR_leaf_cases = (FT(0.4), fill(FT(0.4), domain.space.surface))
        τ_NIR_leaf_cases = (FT(0.25), fill(FT(0.24), domain.space.surface))
        lds_cases = (lds, lds_field)
        zipped_params = zip(
            Ω_cases,
            α_PAR_leaf_cases,
            τ_PAR_leaf_cases,
            α_NIR_leaf_cases,
            τ_NIR_leaf_cases,
            lds_cases,
        )
        output = ClimaCore.Fields.zeros(
            @NamedTuple{abs::FT, refl::FT, trans::FT},
            domain.space.surface,
        )
        for (Ω, α_PAR_leaf, τ_PAR_leaf, α_NIR_leaf, τ_NIR_leaf, lds) in
            zipped_params
            # Read the result for each setup from the Python output
            py_FAPAR = FT.(test_set[2:end, column_names .== "FAPAR"])

            # Python code does not use clumping index, and λ_γ does not impact FAPAR
            # Test over all rows in the stored output from the Python module
            for i in 2:(size(test_set, 1) - 1)

                # Set the parameters based on the setup read from the file
                RT_params = TwoStreamParameters(
                    toml_dict;
                    Ω = Ω,
                    G_Function = ConstantGFunction.(FT.(lds[i])),
                    α_PAR_leaf = α_PAR_leaf[i],
                    τ_PAR_leaf = τ_PAR_leaf[i],
                    α_NIR_leaf = α_NIR_leaf,
                    τ_NIR_leaf = τ_NIR_leaf,
                    n_layers = n_layers[i],
                )

                # Initialize the TwoStream model
                RT = TwoStreamModel(RT_params)

                # Compute the predicted FAPAR using the ClimaLand TwoStream implementation
                @. output = canopy_sw_rt_two_stream(
                    RT_params.G_Function,
                    RT_params.Ω,
                    RT_params.n_layers,
                    RT_params.α_PAR_leaf,
                    RT_params.τ_PAR_leaf,
                    LAI[i],
                    cosθs[i],
                    a_soil[i],
                    PropDif[i],
                )
                FAPAR = output.abs
                # Check that the predictions are app. equivalent to the Python model
                # Create a field of the expect value because isapprox cannot be broadcast
                # over a field of floats. The domain is a point, so it makes no difference
                # to the error when FAPAR is a float
                expected_output = fill(py_FAPAR[i], domain.space.surface)
                @test isapprox(0, sum(FAPAR .- expected_output), atol = 0.005)
            end
        end
    end
end

const CLM_NIR_OPTICS =
    (α_leaf = 0.45, α_stem = 0.78, τ_leaf = 0.25, τ_stem = 0.001)
const AMIP_POLE_CASES = [
    (; # NSW/QLD pole point
        LAI = 0.80167115,
        SAI = 0.07163314,
        Ω = 0.7564766,
        cosθs = 0.87396675,
        α_soil = 0.295,
        frac_diff = 0.081776336,
    ),
    (; # Bay of Bengal pole point
        LAI = 0.50722814,
        SAI = 0.0368475,
        Ω = 1.0,
        cosθs = 0.87376827,
        α_soil = 0.25,
        frac_diff = 0.08,
    ),
]

function check_two_stream_invariants(out, α_soil::FT, atol_cons::FT) where {FT}
    @test zero(FT) <= out.abs <= one(FT)
    @test zero(FT) <= out.refl <= one(FT)
    # `trans` is the downward flux at the canopy bottom and can exceed 1 when
    # `α_soil` is large due to multiple reflections between canopy and soil.
    @test out.trans >= zero(FT) && isfinite(out.trans)
    cons = (one(FT) - α_soil) * out.trans + out.abs + out.refl
    @test isapprox(cons, one(FT); atol = atol_cons)
end

# Solve 1 / (2 cosθs) - μh(cosθs) == 0 by bisection on cosθs ∈ (0.2, 0.99)
# to locate the exact pole where σ = (μ̄ K)² - μh² vanishes in Float64.
function exact_pole_cosθs(G_fn, α_l, τ_l)
    function Δμ_fn(μ)
        G = ClimaLand.Canopy.compute_G(G_fn, μ)
        ω = min(max(α_l + τ_l, 1e-4), 1 - 1e-4)
        c²θ̄ = pi * G / 4
        β = 0.5 * (ω + (α_l - τ_l) * c²θ̄) / ω
        b = 1 - ω + ω * β
        c = ω * β
        μh = sqrt(max((1 - ω) * (b + c), 0.0))
        return 1 / (2 * μ) - μh
    end
    lo, hi = 0.2, 0.99
    f_lo, f_hi = Δμ_fn(lo), Δμ_fn(hi)
    @assert f_lo * f_hi <= 0 "Pole not bracketed on [$lo, $hi]"
    for _ in 1:60
        mid = 0.5 * (lo + hi)
        if Δμ_fn(mid) * f_lo <= 0
            hi = mid
        else
            lo = mid
        end
    end
    return 0.5 * (lo + hi)
end

@testset "Physicality and Float32/Float64 parity" begin
    rng = Random.Xoshiro(42)
    N = 10_000
    θs = [rand(rng, Float32, N - 1) .* Float32(2π)..., Float32(π / 2)]
    cosθs32 = cos.(θs)
    α32 = [
        rand(rng, Float32, N - 4)...,
        Float32(0),
        Float32(0),
        Float32(1),
        Float32(1),
    ]
    τ32 = (Float32(1) .- α32) .* rand(rng, Float32, N)
    τ32[end - 2] = Float32(0)
    α_soil32 = [
        rand(rng, Float32, N - 6)...,
        Float32(0),
        Float32(1),
        Float32(0.2),
        Float32(0.99),
        Float32(0.2),
        Float32(0.2),
    ]
    frac_diff32 = rand(rng, Float32, N)
    Ω32 = rand(rng, Float32, N)
    LAI32 = round.(rand(rng, Float32, N))
    n_layers = UInt64(20)

    out_by_ft = Dict{Type, Any}()
    for FT in (Float32, Float64)
        G_Function = ConstantGFunction(FT(0.5))
        out = ClimaLand.Canopy.canopy_sw_rt_two_stream.(
            G_Function,
            FT.(Ω32),
            n_layers,
            FT.(α32),
            FT.(τ32),
            FT.(LAI32),
            FT.(cosθs32),
            FT.(α_soil32),
            FT.(frac_diff32),
        )
        @test eltype(out) == @NamedTuple{abs::FT, refl::FT, trans::FT}
        @test all(
            o -> zero(FT) <= o.abs <= one(FT) && zero(FT) <= o.refl <= one(FT),
            out,
        )
        @test all(o -> o.trans >= zero(FT) && isfinite(o.trans), out)
        cons = [
            (one(FT) - FT(α_soil32[i])) * out[i].trans +
            out[i].abs +
            out[i].refl for i in 1:N
        ]
        # Shift-band δ = 3√eps(FT) limits Float32 conservation error to ~5e-5.
        atol_cons = FT == Float32 ? FT(1e-3) : FT(1e-8)
        @test all(x -> isapprox(x, one(FT); atol = atol_cons), cons)
        out_by_ft[FT] = out
    end

    # Direct Float32 vs Float64 regression on identical physical inputs
    out32, out64 = out_by_ft[Float32], out_by_ft[Float64]
    @test all(i -> isapprox(out32[i].abs, out64[i].abs; atol = 2e-3), 1:N)
    @test all(i -> isapprox(out32[i].refl, out64[i].refl; atol = 2e-3), 1:N)
    @test all(i -> isapprox(out32[i].trans, out64[i].trans; atol = 2e-3), 1:N)
end

@testset "Removable singularity and type stability" begin
    # Pole shift δ = 3√eps(FT) sets the continuity margin (jump up to ~1.5e-3
    # Float32, ~6e-8 Float64); conservation margin allows for GPU FMA noise.
    for FT in (Float32, Float64)
        n_layers = UInt64(20)
        G_clm = CLMGFunction(FT(0.25))
        atol_cons = FT == Float32 ? FT(1e-3) : FT(1e-8)
        atol_pole = FT == Float32 ? FT(2e-3) : FT(1e-4)

        @testset "Near-pole AMIP cases ($FT)" begin
            for case in AMIP_POLE_CASES
                LAI, SAI = FT(case.LAI), FT(case.SAI)
                α_w = ClimaLand.Canopy.plant_area_weighted(
                    FT(CLM_NIR_OPTICS.α_leaf),
                    FT(CLM_NIR_OPTICS.α_stem),
                    LAI,
                    SAI,
                )
                τ_w = ClimaLand.Canopy.plant_area_weighted(
                    FT(CLM_NIR_OPTICS.τ_leaf),
                    FT(CLM_NIR_OPTICS.τ_stem),
                    LAI,
                    SAI,
                )
                PAI = LAI + SAI
                out = @inferred ClimaLand.Canopy.canopy_sw_rt_two_stream(
                    G_clm,
                    FT(case.Ω),
                    n_layers,
                    α_w,
                    τ_w,
                    PAI,
                    FT(case.cosθs),
                    FT(case.α_soil),
                    FT(case.frac_diff),
                )
                @test out isa @NamedTuple{abs::FT, refl::FT, trans::FT}
                check_two_stream_invariants(out, FT(case.α_soil), atol_cons)

                # Compare Float32 against mean of off-pole ±1e-4 cosθs offsets
                if FT == Float32
                    out_lo = ClimaLand.Canopy.canopy_sw_rt_two_stream(
                        CLMGFunction(0.25),
                        case.Ω,
                        n_layers,
                        Float64(α_w),
                        Float64(τ_w),
                        Float64(PAI),
                        case.cosθs - 1e-4,
                        case.α_soil,
                        case.frac_diff,
                    )
                    out_hi = ClimaLand.Canopy.canopy_sw_rt_two_stream(
                        CLMGFunction(0.25),
                        case.Ω,
                        n_layers,
                        Float64(α_w),
                        Float64(τ_w),
                        Float64(PAI),
                        case.cosθs + 1e-4,
                        case.α_soil,
                        case.frac_diff,
                    )
                    for k in (:abs, :refl, :trans)
                        ref_k =
                            0.5 * (getfield(out_lo, k) + getfield(out_hi, k))
                        @test isapprox(getfield(out, k), ref_k; atol = 1e-3)
                    end
                end
            end
        end

        @testset "Exact σ == 0 poles ($FT)" begin
            α_test, τ_test = FT(0.45), FT(0.25)
            for (G_fn, G_f64) in (
                (ConstantGFunction(FT(0.5)), ConstantGFunction(0.5)),
                (G_clm, CLMGFunction(0.25)),
            )
                cosθ_crit =
                    exact_pole_cosθs(G_f64, Float64(α_test), Float64(τ_test))
                ref = ClimaLand.Canopy.canopy_sw_rt_two_stream(
                    G_f64,
                    0.8,
                    n_layers,
                    Float64(α_test),
                    Float64(τ_test),
                    1.2,
                    cosθ_crit + 1e-5,
                    0.28,
                    0.15,
                )
                for δθ in (-1e-2, -1e-4, -1e-6, 0.0, 1e-6, 1e-4, 1e-2)
                    out = @inferred ClimaLand.Canopy.canopy_sw_rt_two_stream(
                        G_fn,
                        FT(0.8),
                        n_layers,
                        α_test,
                        τ_test,
                        FT(1.2),
                        FT(cosθ_crit + δθ),
                        FT(0.28),
                        FT(0.15),
                    )
                    check_two_stream_invariants(out, FT(0.28), atol_cons)
                    if abs(δθ) <= 1e-4
                        for k in (:abs, :refl, :trans)
                            @test isapprox(
                                getfield(out, k),
                                getfield(ref, k);
                                atol = atol_pole,
                            )
                        end
                    end
                end
            end
        end

        @testset "Degenerate limits and n_layers invariance ($FT)" begin
            α_test, τ_test = FT(0.45), FT(0.25)
            for (lai, αs, μ) in (
                (zero(FT), FT(0.3), FT(0.87396675)),
                (FT(1.5), zero(FT), FT(0.87396675)),
                (FT(1.5), FT(0.3), zero(FT)),
                (FT(1.5), FT(0.3), FT(1e-5)),
                (zero(FT), FT(0.62), FT(-0.5)),
                (FT(1.5), FT(0.62), FT(-0.5)),
            )
                out_edge = @inferred ClimaLand.Canopy.canopy_sw_rt_two_stream(
                    G_clm,
                    FT(0.8),
                    n_layers,
                    α_test,
                    τ_test,
                    lai,
                    μ,
                    αs,
                    FT(0.2),
                )
                check_two_stream_invariants(out_edge, αs, atol_cons)
            end

            # Analytical boundary telescoping makes output invariant to n_layers
            ref_n1 = ClimaLand.Canopy.canopy_sw_rt_two_stream(
                G_clm,
                FT(0.8),
                UInt64(1),
                α_test,
                τ_test,
                FT(1.5),
                FT(0.87396675),
                FT(0.28),
                FT(0.2),
            )
            for nl in (UInt64(20), UInt64(200))
                out_nl = ClimaLand.Canopy.canopy_sw_rt_two_stream(
                    G_clm,
                    FT(0.8),
                    nl,
                    α_test,
                    τ_test,
                    FT(1.5),
                    FT(0.87396675),
                    FT(0.28),
                    FT(0.2),
                )
                @test out_nl === ref_n1
            end
        end
    end
end

@testset "Field broadcast parity (CPU/GPU)" begin
    case = AMIP_POLE_CASES[1]
    n_layers = UInt64(20)
    for FT in (Float32, Float64)
        plane = Plane(;
            xlim = (FT(0), FT(10)),
            ylim = (FT(0), FT(10)),
            nelements = (2, 2),
        )
        sfc = plane.space.surface
        G_f = CLMGFunction(FT(0.25))
        lai_f = fill(FT(case.LAI), sfc)
        sai_f = fill(FT(case.SAI), sfc)
        αs_f = fill(FT(case.α_soil), sfc)
        fdiff_f = fill(FT(case.frac_diff), sfc)
        out_f = ClimaCore.Fields.zeros(
            @NamedTuple{abs::FT, refl::FT, trans::FT},
            sfc,
        )
        LAI_s, SAI_s = FT(case.LAI), FT(case.SAI)
        atol_cons = FT == Float32 ? FT(1e-3) : FT(1e-8)
        # Away from the pole, devices agree to roundoff. In the shift band,
        # roundoff is amplified by 1/δ, and fused multiply-adds can change the
        # sign of `μ̄ K - μ̄ h`, so devices agree only to within the pole jump.
        atol_off_pole = FT == Float32 ? FT(1e-5) : FT(1e-12)
        atol_pole = FT == Float32 ? FT(2e-3) : FT(1e-6)
        for (cosθs, atol_dev) in
            ((FT(0.5), atol_off_pole), (FT(case.cosθs), atol_pole))
            cosθ_f = fill(cosθs, sfc)
            @. out_f = ClimaLand.Canopy.canopy_sw_rt_two_stream(
                G_f,
                FT(case.Ω),
                n_layers,
                ClimaLand.Canopy.plant_area_weighted(
                    FT(CLM_NIR_OPTICS.α_leaf),
                    FT(CLM_NIR_OPTICS.α_stem),
                    lai_f,
                    sai_f,
                ),
                ClimaLand.Canopy.plant_area_weighted(
                    FT(CLM_NIR_OPTICS.τ_leaf),
                    FT(CLM_NIR_OPTICS.τ_stem),
                    lai_f,
                    sai_f,
                ),
                lai_f + sai_f,
                cosθ_f,
                αs_f,
                fdiff_f,
            )
            ref = ClimaLand.Canopy.canopy_sw_rt_two_stream(
                G_f,
                FT(case.Ω),
                n_layers,
                ClimaLand.Canopy.plant_area_weighted(
                    FT(CLM_NIR_OPTICS.α_leaf),
                    FT(CLM_NIR_OPTICS.α_stem),
                    LAI_s,
                    SAI_s,
                ),
                ClimaLand.Canopy.plant_area_weighted(
                    FT(CLM_NIR_OPTICS.τ_leaf),
                    FT(CLM_NIR_OPTICS.τ_stem),
                    LAI_s,
                    SAI_s,
                ),
                LAI_s + SAI_s,
                cosθs,
                FT(case.α_soil),
                FT(case.frac_diff),
            )
            abs_h = Array(parent(out_f.abs))
            refl_h = Array(parent(out_f.refl))
            trans_h = Array(parent(out_f.trans))
            @test all(x -> isapprox(x, ref.abs; atol = atol_dev), abs_h)
            @test all(x -> isapprox(x, ref.refl; atol = atol_dev), refl_h)
            @test all(x -> isapprox(x, ref.trans; atol = atol_dev), trans_h)
            cons_h = @. (one(FT) - FT(case.α_soil)) * trans_h + abs_h + refl_h
            @test all(x -> isapprox(x, one(FT); atol = atol_cons), cons_h)
        end
    end
end
