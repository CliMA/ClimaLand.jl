using Test
import ClimaComms
ClimaComms.@import_required_backends
using ClimaLand.Canopy
import ClimaLand
import ClimaLand.Parameters as LP

for FT in (Float32, Float64)
    @testset "Canopy interception model, FT = $FT" begin
        toml_dict = LP.create_toml_dict(FT)
        Δt = FT(900)
        model = Canopy.CanopyInterceptionModel{FT}(toml_dict, Δt)
        (;
            capacity_per_area_index,
            extinction_coefficient,
            maximum_wet_fraction,
        ) = model.parameters
        @test capacity_per_area_index == FT(1e-4)
        @test extinction_coefficient == FT(0.5)
        @test maximum_wet_fraction == FT(0.05)
        @test model.Δt == Δt
        @test ClimaLand.name(model) == :interception
        @test ClimaLand.prognostic_vars(model) == (:W,)
        @test ClimaLand.auxiliary_vars(model) == (
            :f_wet,
            :intercepted,
            :drip,
            :supply,
            :evaporation,
            :T_unperturbed,
            :perturbed_fluxes,
        )
        no_interception = Canopy.NoCanopyInterception{FT}()
        @test ClimaLand.prognostic_vars(no_interception) == ()
        @test ClimaLand.auxiliary_vars(no_interception) == ()
        @test Canopy.wet_fraction(nothing, no_interception) === FT(0)
        @test Canopy.wet_supply(nothing, no_interception) === FT(0)
        @test Canopy.interception_energy_flux(
            nothing,
            no_interception,
            nothing,
        ) === FT(0)
        custom = Canopy.CanopyInterceptionModel{FT}(
            toml_dict,
            Δt;
            capacity_per_area_index = 2e-4,
        )
        @test custom.parameters.capacity_per_area_index == FT(2e-4)
    end

    @testset "Canopy interception parameterizations, FT = $FT" begin
        s = FT(1e-4)
        k = FT(0.5)
        Δt = FT(900)
        LAI = FT(5)
        SAI = FT(1)
        S = Canopy.interception_capacity(s, LAI, SAI)
        @test S ≈ FT(6e-4)

        # Deardorff (1978) wet fraction, bounded by one, zero without a canopy
        @test Canopy.canopy_wet_fraction(FT(0), S) == FT(0)
        @test Canopy.canopy_wet_fraction(S / 8, S) ≈ FT(1 / 4)
        @test Canopy.canopy_wet_fraction(S, S) == FT(1)
        @test Canopy.canopy_wet_fraction(2S, S) == FT(1)
        @test Canopy.canopy_wet_fraction(FT(1e-5), FT(0)) == FT(0)

        # The canopy catches 1 - exp(-k PAI) of the rain, none without plants
        P_liq = FT(-1e-6)
        intercepted = Canopy.intercepted_rain(P_liq, k, LAI, SAI)
        @test intercepted ≈ (1 - exp(-k * (LAI + SAI))) * -P_liq
        @test Canopy.intercepted_rain(FT(0), k, LAI, SAI) == FT(0)
        @test Canopy.intercepted_rain(P_liq, k, FT(0), FT(0)) == FT(0)

        # What the store and the step's catch hold beyond capacity drips
        @test Canopy.canopy_drip(FT(0), FT(1e-8), S, Δt) == FT(0)
        drip = Canopy.canopy_drip(S / 2, intercepted, S, Δt)
        @test drip ≈ (S / 2 + intercepted * Δt - S) / Δt
        @test S / 2 + (intercepted - drip) * Δt ≈ S

        # Without water on the plants the vapor flux is transpiration only;
        # with stomata closed it is all evaporation of the stored water
        g_dry = Canopy.series_conductance(FT(0.01), FT(0.1))
        g_wet = FT(0.12)
        @test Canopy.canopy_vapor_conductance(g_dry, g_wet, FT(0)) == g_dry
        @test Canopy.canopy_vapor_conductance(g_dry, g_wet, FT(1)) == g_wet
        @test Canopy.wet_conductance_share(g_dry, g_wet, FT(0)) == FT(0)
        @test Canopy.wet_conductance_share(g_dry, g_wet, FT(1)) == FT(1)
        @test Canopy.wet_conductance_share(FT(0), g_wet, FT(0.3)) == FT(1)
        share = Canopy.wet_conductance_share(g_dry, g_wet, FT(0.3))
        @test FT(0) < share < FT(1)
        @test Canopy.wet_conductance_share(FT(0), FT(0), FT(0.3)) == FT(0)

        # The capped wet fraction evaporates at most the supply
        g_h = FT(0.03)
        ρΔq = FT(1.2 * 0.01)
        wet_flux(f) =
            ρΔq * g_h * f * g_wet / ((1 - f) * g_dry + f * g_wet + g_h)
        E_max = wet_flux(FT(0.3)) / 10
        f = Canopy.capped_wet_fraction(FT(0.3), E_max, g_dry, g_wet, g_h, ρΔq)
        @test f < FT(0.3)
        @test wet_flux(f) ≈ E_max
        # The share of the uncapped fraction, times the total flux with the
        # capped one, is at least the wet path's flux, so clamping it to the
        # supply gives that flux
        total_flux(f) =
            ρΔq * g_h * Canopy.canopy_vapor_conductance(g_dry, g_wet, f) /
            (Canopy.canopy_vapor_conductance(g_dry, g_wet, f) + g_h)
        @test Canopy.wet_conductance_share(g_dry, g_wet, FT(0.3)) *
              total_flux(f) >= wet_flux(f) * (1 - sqrt(eps(FT)))
        # No cap with ample water, without evaporation, or where even a fully
        # wet canopy cannot evaporate the supply
        @test Canopy.capped_wet_fraction(
            FT(0.3),
            10 * wet_flux(FT(0.3)),
            g_dry,
            g_wet,
            g_h,
            ρΔq,
        ) == FT(0.3)
        @test Canopy.capped_wet_fraction(
            FT(0.3),
            E_max,
            g_dry,
            g_wet,
            g_h,
            -ρΔq,
        ) == FT(0.3)
        @test Canopy.capped_wet_fraction(
            FT(0.3),
            2 * wet_flux(FT(1)),
            g_dry,
            g_wet,
            g_h,
            ρΔq,
        ) == FT(0.3)
        @test Canopy.capped_wet_fraction(
            FT(0.3),
            FT(0),
            g_dry,
            g_wet,
            g_h,
            ρΔq,
        ) == FT(0)
        @test Canopy.capped_wet_fraction(
            FT(0),
            FT(0),
            g_dry,
            g_wet,
            g_h,
            ρΔq,
        ) == FT(0)
    end
end
