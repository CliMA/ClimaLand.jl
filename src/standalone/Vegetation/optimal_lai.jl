export OptimalLAIParameters,
    compute_L_max, compute_m, lambertw0, compute_steady_state_LAI

"""
    OptimalLAIParameters{FT<:AbstractFloat}

The required parameters for the optimal LAI model based on Zhou et al. (2025).

Water limitation is handled through the f0*P/E0 term following Zhou et al. (2025) Equation 11,
where P is annual precipitation and E0 the annual transpiration of the potential GPP.

# References
Zhou et al. (2025) "A General Model for the Seasonal to Decadal Dynamics of Leaf Area"
Global Change Biology. https://onlinelibrary.wiley.com/doi/pdf/10.1111/gcb.70125

$(DocStringExtensions.FIELDS)
"""
Base.@kwdef struct OptimalLAIParameters{FT <: AbstractFloat}
    """Light extinction coefficient (dimensionless), typically 0.5"""
    k::FT
    """Unit cost of constructing and maintaining tree leaves (mol m^-2 yr^-1): the leaf
    cost `z` of Zhou et al. (2025), fitted as 12.227 mol m^-2 yr^-1. See `leaf_cost`."""
    z_tree::FT
    """Unit cost of grass leaves (mol m^-2 yr^-1), above that of trees: `z` includes the
    below-ground allocation that supplies the leaves, which is larger for grasses."""
    z_grass::FT
    """Ratio of the yearly sum of LAI to that of a square wave holding LAI_max over the
    growing season (dimensionless), which sets the ratio `m` of the steady-state LAI to the
    steady-state GPP (`compute_m`); Zhou et al. (2025) fit 0.771. It does not prescribe
    the seasonal cycle of LAI, which follows the daily potential GPP."""
    sigma::FT
    """Smoothing factor for exponential moving average (dimensionless, 0-1): LAI relaxes toward its steady state over 1/alpha days. Zhou et al. (2025) use 0.067, ~15 days of memory"""
    alpha::FT
    """Peak fraction of annual precipitation available for transpiration (dimensionless,
    0-1), reached at the energy-water limitation transition. The fraction actually used,
    `f0 = f0_max * exp(-0.604 * ln^2(AI/1.9))` with `AI` the aridity index, falls off
    toward both extremes; Zhou et al. (2025) fit `f0_max = 0.65`. See `f0_from_aridity`."""
    f0_max::FT
    """Long-term memory timescale (s) of the A0 and precipitation running-mean annual
    totals that set LAI_max and the steady-state LAI. Default 2 years; a longer value
    filters the seasonal cycle more strongly, avoiding aliasing of the annual cycle."""
    tau_long_term::FT
    """Steepness of the logistic mapping the proportional C4 GPP advantage to the
    expected C4 fraction (dimensionless), fitted by Lavergne et al. (2022)."""
    c3c4_k::FT
    """Midpoint of that logistic (dimensionless): the C4 GPP advantage at which C4
    and C3 are equally expected."""
    c3c4_q::FT
    """Coefficient `a` of the C3 tree-cover relation `tc(g) = a·g^b + c`, with `g`
    the annual C3 GPP (kg C m^-2 yr^-1)."""
    tc_a::FT
    """Exponent `b` of the tree-cover relation (dimensionless)."""
    tc_b::FT
    """Offset `c` of the tree-cover relation; negative, so tree cover vanishes below
    a threshold GPP."""
    tc_c::FT
    """Reference annual C3 GPP (kg C m^-2 yr^-1) normalizing the tree-cover relation:
    `tc(g)/tc(tc_gpp_ref)`, clamped to [0, 1], is the C3 tree proportion."""
    tc_gpp_ref::FT
    """Intercept of the logistic of the climate tree share (dimensionless); see
    `climate_tree_share`."""
    tree_b0::FT
    """Coefficient of the LAI_max of a tree canopy in that logistic (m^-2 m^2)."""
    tree_b_lai::FT
    """Coefficient of the number of dry months in that logistic (month^-1)."""
    tree_b_dry::FT
    """Coefficient of the growing-season air temperature in that logistic (°C^-1)."""
    tree_b_temp::FT
    """Fraction of their LAI_max that trees keep through the unfavourable season
    (dimensionless): the evergreen and semi-evergreen part of their canopy."""
    tree_retention::FT
    """Share of the leaf cost that is maintenance, which accrues while the air is above
    freezing and with its temperature (dimensionless); see `leaf_cost_scale`."""
    maintenance_share::FT
    """Temperature sensitivity of that maintenance (dimensionless Q10)."""
    maintenance_q10::FT
end

Base.eltype(::OptimalLAIParameters{FT}) where {FT} = FT

# make these custom structs broadcastable as tuples
Base.broadcastable(x::OptimalLAIParameters) = tuple(x)

"""
    OptimalLAIParameters{FT}(toml_dict::CP.ParamDict) where {FT}

Creates an `OptimalLAIParameters` object from a TOML parameter dictionary.
"""
function OptimalLAIParameters{FT}(toml_dict::CP.ParamDict) where {FT}
    return OptimalLAIParameters{FT}(
        k = FT(toml_dict["optimal_lai_k"]),
        z_tree = FT(toml_dict["optimal_lai_z_tree"]),
        z_grass = FT(toml_dict["optimal_lai_z_grass"]),
        sigma = FT(toml_dict["optimal_lai_sigma"]),
        alpha = FT(toml_dict["optimal_lai_alpha"]),
        f0_max = FT(toml_dict["optimal_lai_f0_max"]),
        tau_long_term = FT(toml_dict["optimal_lai_tau_long_term"]),
        c3c4_k = FT(toml_dict["optimal_lai_c3c4_k"]),
        c3c4_q = FT(toml_dict["optimal_lai_c3c4_q"]),
        tc_a = FT(toml_dict["optimal_lai_tc_a"]),
        tc_b = FT(toml_dict["optimal_lai_tc_b"]),
        tc_c = FT(toml_dict["optimal_lai_tc_c"]),
        tc_gpp_ref = FT(toml_dict["optimal_lai_tc_gpp_ref"]),
        tree_b0 = FT(toml_dict["optimal_lai_tree_b0"]),
        tree_b_lai = FT(toml_dict["optimal_lai_tree_b_lai"]),
        tree_b_dry = FT(toml_dict["optimal_lai_tree_b_dry"]),
        tree_b_temp = FT(toml_dict["optimal_lai_tree_b_temp"]),
        tree_retention = FT(toml_dict["optimal_lai_tree_retention"]),
        maintenance_share = FT(toml_dict["optimal_lai_maintenance_share"]),
        maintenance_q10 = FT(toml_dict["optimal_lai_maintenance_q10"]),
    )
end

"""
    ClimateTreeShare()

Tree share of `ZhouOptimalLAIModel` computed from the simulated climate
(`climate_tree_share`) rather than prescribed by a map.
"""
struct ClimateTreeShare end

"""
    ClimateRootingDepth{FT}(a_tree, b_tree, a_grass, b_grass, S_half, D95_min, D95_max, τ_tree, τ_grass)
    ClimateRootingDepth{FT}(toml_dict)

Rooting depth of `ZhouOptimalLAIModel` or `PrescribedBiomassModel` that follows the
simulated climate and tree share rather than a map. The depth D95 above which 95% of
the roots lie of each growth form relaxes over its own timescale, `τ_tree` or
`τ_grass`, to the regression of Schenk & Jackson (2009):

    D95_k* = max(D95_min, PET_a (a_k + b_k U)),  U = 1 / (1 + ((S_a + 0.001 m) / S_half)^-6),

with PET_a the annual potential evaporation (m yr^-1) and S_a the storage index (m) of
`storage_index` (`growth_form_d95`); the D95 of trees and grasses are weighted by the
tree share and capped at `D95_max` (`rooting_depth_from_d95`). From `toml_dict`, the
parameters are `"rooting_depth_a_tree"`, `"rooting_depth_b_tree"`,
`"rooting_depth_a_grass"`, `"rooting_depth_b_grass"`, `"rooting_depth_S_half"`,
`"rooting_depth_D95_min"`, `"rooting_depth_D95_max"`, `"rooting_depth_tau_tree"` and
`"rooting_depth_tau_grass"`.

# References
Schenk, H. J. & Jackson, R. B. (2009), ISLSCP II Ecosystem Rooting Depths, ORNL DAAC,
https://doi.org/10.3334/ORNLDAAC/929.
Schenk, H. J. & Jackson, R. B. (2005), Geoderma 126, 129-140,
https://doi.org/10.1016/j.geoderma.2004.11.018.
"""
struct ClimateRootingDepth{FT <: AbstractFloat}
    "Factor of the annual PET in the D95 of trees (yr)"
    a_tree::FT
    "Factor of the annual PET in the D95 of trees at a large storage index (yr)"
    b_tree::FT
    "Factor of the annual PET in the D95 of grasses (yr)"
    a_grass::FT
    "Factor of the annual PET in the D95 of grasses at a large storage index (yr)"
    b_grass::FT
    "Storage index at which the seasonal term is half its maximum (m)"
    S_half::FT
    "Minimum D95 (m)"
    D95_min::FT
    "Maximum D95 (m)"
    D95_max::FT
    "Timescale over which the D95 of trees relaxes to its climate value (s)"
    τ_tree::FT
    "Timescale over which the D95 of grasses relaxes to its climate value (s)"
    τ_grass::FT
end

ClimateRootingDepth{FT}(toml_dict::CP.ParamDict) where {FT <: AbstractFloat} =
    ClimateRootingDepth{FT}(
        toml_dict["rooting_depth_a_tree"],
        toml_dict["rooting_depth_b_tree"],
        toml_dict["rooting_depth_a_grass"],
        toml_dict["rooting_depth_b_grass"],
        toml_dict["rooting_depth_S_half"],
        toml_dict["rooting_depth_D95_min"],
        toml_dict["rooting_depth_D95_max"],
        toml_dict["rooting_depth_tau_tree"],
        toml_dict["rooting_depth_tau_grass"],
    )

Base.broadcastable(x::ClimateRootingDepth) = tuple(x)

"""
    storage_index(PET_a, W_a, W_def)

Storage index S (m) of Schenk & Jackson (2005), the smaller of the dry-season water
deficit `W_def` and the wet-season surplus, `W_def + W_a - PET_a`, from the annual
potential evaporation `PET_a`, water input `W_a` and dry-season deficit `W_def` (m yr^-1):
the water that a soil must store from the wet to the dry season. It is small where it
is wet all year (no deficit) and in deserts (no surplus), and largest in seasonally dry
climates.
"""
storage_index(PET_a, W_a, W_def) =
    max(W_def + min(W_a - PET_a, zero(PET_a)), zero(PET_a))

"""
    growth_form_d95(PET_a, S, a, b, S_half, D95_min)

D95 (m) of one growth form (`ClimateRootingDepth`) for the annual potential
evaporation `PET_a` (m yr^-1) and storage index `S` (m).
"""
function growth_form_d95(PET_a, S, a, b, S_half, D95_min)
    FT = typeof(PET_a)
    U = 1 / (1 + ((S + FT(0.001)) / S_half)^(-6))
    return max(D95_min, PET_a * (a + b * U))
end

"""
    rooting_depth_from_d95(D95_tree, D95_grass, tree_share, model::ClimateRootingDepth)

E-folding rooting depth (m) of `root_distribution`, D95/3, with D95 the
tree-share-weighted D95 (m) of trees and grasses, capped at `model.D95_max`.
"""
function rooting_depth_from_d95(
    D95_tree,
    D95_grass,
    tree_share,
    model::ClimateRootingDepth,
)
    D95 = tree_share * D95_tree + (1 - tree_share) * D95_grass
    return min(D95, model.D95_max) / 3
end

"""
    climate_rooting_depth(PET_a, S, tree_share, model::ClimateRootingDepth)

E-folding rooting depth (m) of `root_distribution` at equilibrium with the annual
potential evaporation `PET_a` (m yr^-1), the storage index `S` (m) and the tree share:
`rooting_depth_from_d95` of the D95 of trees and grasses of `growth_form_d95`.
"""
function climate_rooting_depth(PET_a, S, tree_share, model::ClimateRootingDepth)
    (; a_tree, b_tree, a_grass, b_grass, S_half, D95_min) = model
    D95_tree = growth_form_d95(PET_a, S, a_tree, b_tree, S_half, D95_min)
    D95_grass = growth_form_d95(PET_a, S, a_grass, b_grass, S_half, D95_min)
    return rooting_depth_from_d95(D95_tree, D95_grass, tree_share, model)
end

"""
    leaf_cost(tree_share, z_tree, z_grass)

Unit cost of leaves `z` (mol m^-2 yr^-1) of a canopy whose share of trees is
`tree_share`: `exp(tree_share·ln z_tree + (1 − tree_share)·ln z_grass)`, the tree and
grass costs averaged geometrically.
"""
leaf_cost(tree_share, z_tree, z_grass) =
    exp(tree_share * log(z_tree) + (1 - tree_share) * log(z_grass))

"""
    maintenance_rate(T, T_freeze, q10)

Relative rate of leaf maintenance at air temperature `T` (K): `q10^((T - T_freeze - 25)/10)`
above freezing (1 at 25 °C), zero below.
"""
maintenance_rate(T, T_freeze, q10) =
    ifelse(T > T_freeze, q10^((T - T_freeze - 25) / 10), zero(T))

"""
    leaf_cost_scale(maintenance_days, maintenance_share)

Scale of the leaf cost `z` with the season: its construction share is fixed, and its
maintenance share `maintenance_share` scales with the yearly maintenance load, the
days above freezing weighted by `maintenance_rate` (`maintenance_days`, 365 for a
year-round 25 °C season). Leaves of short, cold seasons are cheaper to hold.
"""
leaf_cost_scale(maintenance_days, maintenance_share) =
    1 - maintenance_share + maintenance_share * maintenance_days / 365

"""
    climate_tree_share(L_tree, dry_months, T_growing, parameters)

Share of trees in the vegetation from the climate: a logistic of the LAI_max a tree
canopy would reach (`L_tree`, m^2 m^-2), the number of dry months of the growing season
(`dry_months`, warm months whose 30-day water input is below half the potential
evaporation) and the mean air temperature of the growing season (`T_growing`, °C),
with coefficients fitted to the tree share of the natural vegetation in the CLM5
surface data. Trees need water through the dry season and enough productivity to
pay for their canopy; grasses take over where the dry season is long.
"""
function climate_tree_share(
    L_tree::FT,
    dry_months::FT,
    T_growing::FT,
    parameters::OptimalLAIParameters{FT},
) where {FT}
    (; tree_b0, tree_b_lai, tree_b_dry, tree_b_temp) = parameters
    x =
        tree_b0 +
        tree_b_lai * L_tree +
        tree_b_dry * dry_months +
        tree_b_temp * T_growing
    return 1 / (1 + exp(-x))
end

"""
    potential_gpp_transpiration(A0, T, P_air, ca, vpd, β, constants)

Transpiration (mol H2O, in the area and time units of `A0`) that goes with the potential
GPP `A0` (mol CO2) of one photosynthetic pathway: `A0 / iWUE`, with the intrinsic water
use efficiency `iWUE = ca (1 - χ) / (Drel D)` (Zhou et al. 2025, Equations 4 and 5), the
relative diffusivity of water vapour and CO2 `Drel` (1.6) of the P-model `constants`,
and the optimal ratio of intercellular to ambient CO2 χ of unit cost ratio `β`
(`optimal_chi`) at air temperature `T` (K), air pressure `P_air` (Pa), CO2 mixing ratio
`ca` (mol mol^-1) and vapor pressure deficit `vpd` (Pa).

A canopy blends the GPP and stomatal conductance of pure C3 and pure C4 canopies with
its C3 fraction, so its transpiration blends theirs, each with its own χ.
"""
function potential_gpp_transpiration(
    A0::FT,
    T::FT,
    P_air::FT,
    ca::FT,
    vpd::FT,
    β::FT,
    constants,
) where {FT}
    χ = optimal_chi(T, P_air, ca, vpd, β, constants)
    return A0 * constants.Drel * vpd / max(ca * P_air * (1 - χ), eps(FT))
end

"""
    compute_L_max(Ao_annual, k, z, precip_annual, f0, E0_annual)

Compute seasonal maximum leaf area index (LAI_max) based on annual potential GPP
and water availability, following Zhou et al. (2025) Equation 11.

LAI_max is determined by the minimum of energy-limited and water-limited fAPAR:
- Energy-limited: fAPAR_energy = 1 - z/(k*A0)
- Water-limited: fAPAR_water = f0*P/E0

# Arguments
- `Ao_annual::FT`: Annual total potential GPP (mol CO2 m^-2 yr^-1).
- `k::FT`: Light extinction coefficient (dimensionless), typically 0.5
- `z::FT`: Unit cost of constructing and maintaining leaves (mol m^-2 yr^-1); see `leaf_cost`
- `precip_annual::FT`: Mean annual precipitation (mol H2O m^-2 yr^-1): the depth of
  liquid water times its molar density
- `f0::FT`: Fraction of precipitation available for transpiration (dimensionless); see `f0_from_aridity`
- `E0_annual::FT`: Annual transpiration of the potential GPP (mol H2O m^-2 yr^-1); see
  `potential_gpp_transpiration`

# Returns
- `LAI_max::FT`: Seasonal maximum leaf area index (m^2 m^-2)

# Notes
The energy-limited fAPAR maximizes the carbon gain net of the leaf cost. The
water-limited fAPAR is the one at which the canopy transpires `f0*P`. For a single
photosynthetic pathway, `E0 = A0 * Drel*D / (ca(1-chi))`, with `Drel` = 1.6, and the
water limit is `f0*P/A0 * ca(1-chi)/(Drel*D)`, as in Zhou et al. (2025) Equation 11.

The energy limit is below 1, and negative where `A0 < z/k`: no leaf pays back its
cost, and LAI_max is 0.

# References
Zhou et al. (2025) Global Change Biology, Equation 11
"""
function compute_L_max(
    Ao_annual::FT,      # mol CO2 m^-2 yr^-1
    k::FT,              # dimensionless
    z::FT,              # mol m^-2 yr^-1
    precip_annual::FT,  # mol H2O m^-2 yr^-1
    f0::FT,             # dimensionless
    E0_annual::FT,      # mol H2O m^-2 yr^-1
) where {FT}
    # Ao_annual ~ 0 (e.g., polar regions) would make z / (k * Ao_annual) infinite.
    Ao_annual_safe = max(Ao_annual, eps(FT))

    # Energy-limited fAPAR (Equation 11, first term)
    # Plants optimize leaf area to maximize carbon gain minus construction cost
    fAPAR_energy = FT(1) - z / (k * Ao_annual_safe)

    # Water-limited fAPAR (Equation 11, second term)
    fAPAR_water = f0 * precip_annual / max(E0_annual, eps(FT))

    # fAPAR_max is the minimum of energy and water constraints (Equation 11)
    fAPAR_max = min(fAPAR_energy, fAPAR_water)

    # No canopy where the energy limit is negative
    fAPAR_max = max(FT(0), min(FT(1), fAPAR_max))

    # Convert fAPAR to LAI using Beer's law (Equation 12)
    # fAPAR = 1 - exp(-k * LAI)  ->  LAI = -(1/k) * ln(1 - fAPAR)
    # Guard against fAPAR_max = 1 which would give -log(0) = Inf
    fAPAR_max_safe = min(fAPAR_max, FT(1) - eps(FT))
    LAI_max = -(FT(1) / k) * log(FT(1) - fAPAR_max_safe)

    return LAI_max
end

fAPAR_max_fun(k::FT, LAI_max::FT) where {FT} = FT(1) - exp(-k * LAI_max)

"""
    compute_m(GSL, LAI_max, Ao_annual, sigma, k)

Compute the parameter m, which represents the ratio of steady-state LAI to steady-state GPP.

This implements Equation 20 from Zhou et al. (2025). The parameter m quantifies the
relationship between LAI and GPP dynamics, representing the extent to which seasonal LAI
dynamics depart from a "square wave" (where maximum LAI would be maintained throughout
the growing season).

# Arguments
- `GSL::FT`: Growing season length (days). `ZhouOptimalLAIModel` uses the trailing-year
  count of days above freezing; Zhou et al. (2025) use the continuous period above 0C
  longer than 5 days.
- `LAI_max::FT`: Seasonal maximum leaf area index (m^2 m^-2, dimensionless)
- `Ao_annual::FT`: Annual total potential GPP (mol m^-2 yr^-1). This is the integral of daily
  A0 over the year.
- `sigma::FT`: Dimensionless parameter representing departure from square-wave LAI dynamics.
  Globally fitted as sigma = 0.771
- `k::FT`: Light extinction coefficient (dimensionless)

# Returns
- `m::FT`: Parameter relating steady-state LAI to steady-state GPP (dimensionless, units
  work out as: days * m^2 m^-2 / (mol m^-2 yr^-1 * dimensionless) with implicit conversion)

# References
Zhou et al. (2025) Global Change Biology, Equation 20
"""
function compute_m(
    GSL::FT,        # days
    LAI_max::FT,    # m^2 m^-2 (dimensionless)
    Ao_annual::FT,  # mol m^-2 yr^-1
    sigma::FT,      # dimensionless
    k::FT,
) where {FT}
    # Equation 20: m = (sigma * GSL * LAI_max) / (A0_sum * fAPAR_max)
    fAPAR_max = fAPAR_max_fun(k, LAI_max)

    # Guard against division by zero: when LAI_max ~ 0, fAPAR_max ~ 0,
    # but the numerator (sigma * GSL * LAI_max) is also ~ 0, so m ~ 0 naturally.
    fAPAR_max_safe = max(fAPAR_max, eps(FT))
    Ao_annual_safe = max(Ao_annual, eps(FT))
    m = (sigma * GSL * LAI_max) / (Ao_annual_safe * fAPAR_max_safe)
    return m
end

const MINARG = -inv(Base.MathConstants.e)

"""
    _lambertw0_initial_guess(x::T) where {T<:AbstractFloat}

Provide a robust initial guess for the Lambert W0 function for use in iterative solvers.

# Arguments
- `x::T`: Input value, should be >= -1/e

# Returns
- Initial guess for W0(x)

# Algorithm
- For x > 1: uses log(x) - log(log(x)) approximation
- For x < -0.32 (near -1/e): uses series expansion for accurate convergence near branch point
- For -0.32 <= x <= 1: uses max(x, -0.3) as a simple starting point
"""
@inline function _lambertw0_initial_guess(x::T) where {T <: AbstractFloat}
    if x > one(T)
        return log(x) - log(max(log(x), T(1e-6)))
    elseif x < T(-0.32)
        # Near the branch point -1/e, use series expansion
        # This handles the singular behavior at x = -1/e where W(x) = -1
        p = sqrt(T(2) * (T(ℯ) * x + one(T)))
        return -one(T) + p - p^2 / T(3) + p^3 * T(11) / T(72)
    else
        return max(x, T(-0.3))
    end
end

"""
    lambertw0(x::T; maxiter::Int = 8) where {T<:AbstractFloat}

Compute the principal branch (W0) of the Lambert W function for x in [-1/e, Inf).

This is a GPU-device-friendly implementation using a fixed number of Halley iterations.
The Lambert W function satisfies W(x)*exp(W(x)) = x.

# Arguments
- `x::T`: Input value, must be >= -1/e ~ -0.36788
- `maxiter::Int`: Maximum number of Halley iterations (default: 8; Halley's method has cubic convergence, so 8 is generous)

# Returns
- `W::T`: Lambert W0(x), the principal branch value, or NaN for invalid inputs

# Algorithm
Uses Halley's method with a fixed number of iterations for GPU compatibility:
- No dynamic memory allocation
- No conditional breaks (runs all iterations)
- Broadcastable for use with CuArrays: lambertw0.(cuarray)

# Device Compatibility
This implementation is designed to work on both CPU and GPU:
- All operations are scalar and supported on CUDA.jl
- No array allocations or dynamic loops
- Type-generic over AbstractFloat (Float32, Float64)

# References
Corless et al. (1996) "On the Lambert W function"
"""
@inline function lambertw0(x::T; maxiter::Int = 8) where {T <: AbstractFloat}
    # In our usage, arg = -k*mu*exp(-k*mu) with k > 0, mu >= 0,
    # so x is always in [-1/e, 0]. This check is a safety net.
    if !(isfinite(x)) || x < T(MINARG)
        return T(NaN)
    end
    w = _lambertw0_initial_guess(x)
    for _ in 1:maxiter
        ew = exp(w)
        f = w * ew - x
        # Halley denominator
        # Special case: when w ~ -1, both numerator and denominator approach 0
        # This happens at the branch point x = -1/e, where W(-1/e) = -1
        w_plus_1 = w + one(T)
        if abs(w_plus_1) < eps(T)
            # Already at or very near the solution w = -1, no update needed
            Δ = zero(T)
        else
            two_w_plus_2 = T(2) * w_plus_1
            if abs(two_w_plus_2) < eps(T)
                # Near w = -1, use Newton's method instead of Halley
                Δ = f / (ew * w_plus_1)
            else
                denom = ew * w_plus_1 - (w + T(2)) * f / two_w_plus_2
                if abs(denom) < eps(T)
                    Δ = f / (ew * w_plus_1)
                else
                    Δ = f / denom
                end
            end
        end
        w -= Δ
    end
    return w
end

"""
    compute_steady_state_LAI(Ao_daily, m, k, LAI_max)

Compute steady-state LAI from daily potential GPP using the Lambert W function solution.

This implements Equations 13-15 from Zhou et al. (2025). The steady-state LAI (L_s) is
the LAI that would be in equilibrium with GPP if weather conditions were held constant.
Given daily meteorological conditions, this is computed on a daily basis.

# Arguments
- `Ao_daily::FT`: Daily potential GPP (mol m^-2 day^-1). This is the GPP that would be
  achieved if fAPAR = 1, calculated from LUE * PPFD.
- `m::FT`: Parameter relating steady-state LAI to steady-state GPP (dimensionless), from
  `compute_m()`
- `k::FT`: Light extinction coefficient (dimensionless), typically 0.5
- `LAI_max::FT`: Seasonal maximum LAI constraint (m^2 m^-2, dimensionless)

# Returns
- `L_steady::FT`: Steady-state leaf area index (m^2 m^-2, dimensionless). Always >= 0.

# Notes
The solution uses the Lambert W0 function: L_s = min{mu + (1/k)W0[-k*mu*exp(-k*mu)], LAI_max}
where mu = m * A0. The result is constrained to be non-negative and below LAI_max.

# References
Zhou et al. (2025) Global Change Biology, Equations 13-15
"""
function compute_steady_state_LAI(
    Ao_daily::FT,  # mol m^-2 day^-1
    m::FT,         # dimensionless
    k::FT,         # dimensionless
    LAI_max::FT,   # m^2 m^-2 (dimensionless)
) where {FT}
    # mu = m * A0 (Equation 15)
    mu = m * Ao_daily

    # Compute argument for Lambert W function
    arg = -k * mu * exp(-k * mu)

    # Check if argument is in valid range for W0 branch: [-1/e, 0]
    # If outside this range, use boundary solution
    if arg < -FT(1) / FT(exp(1))
        # Beyond valid range; use maximum possible LAI
        L_s = LAI_max
    else
        # Equation 15: L_s = mu + (1/k) * W0[-k mu exp(-k mu)]
        # Using our custom lambertw0 function (W0 is the principal branch)
        w_val = lambertw0(arg)
        L_s = mu + (FT(1) / k) * w_val

        # Take minimum with LAI_max (Equation 15)
        L_s = min(L_s, LAI_max)
    end

    # Ensure non-negative (should be guaranteed mathematically, but enforce for numerical stability)
    L_s = max(zero(FT), L_s)

    return L_s
end

"""
    compute_L_steady_target(A0_daily, k, A0_annual, z, GSL, sigma, precip_annual, f0, E0_annual)

Compute the steady-state LAI target `L_steady` (Zhou et al. 2025 Eqs. 11-15) from
the daily and annual potential GPP and the water-limitation inputs, without the
Eq. 16 acclimation lag: `compute_L_max`, `compute_m` and `compute_steady_state_LAI`
in turn. `ZhouOptimalLAIModel` computes the same target from its cached `LAI_max`,
and its prognostic `LAI` relaxes toward it, so the acclimation `alpha` is applied
there rather than here.
"""
function compute_L_steady_target(
    A0_daily::FT,
    k::FT,
    A0_annual::FT,
    z::FT,
    GSL::FT,
    sigma::FT,
    precip_annual::FT,
    f0::FT,
    E0_annual::FT,
) where {FT}
    LAI_max = compute_L_max(A0_annual, k, z, precip_annual, f0, E0_annual)
    m = compute_m(GSL, LAI_max, A0_annual, sigma, k)
    return compute_steady_state_LAI(A0_daily, m, k, LAI_max)
end

# Aridity index at which Zhou et al. (2025)'s f0(AI) peaks, and the width of its
# falloff; part of the published relation, not tunable.
const AI_PEAK = 1.9
const AI_WIDTH = 0.604

"""
    f0_from_aridity(PET_annual::FT, precip_annual::FT, f0_max::FT) where {FT}

Climate-responsive fraction of precipitation available for transpiration
(Zhou et al. 2025): `f0 = f0_max·exp(−0.604·ln²(AI/1.9))` with aridity index
`AI = PET_annual/precip_annual`. Peaks at `f0_max` at the energy–water transition
(AI = 1.9) and declines toward both the arid and humid extremes.
"""
function f0_from_aridity(
    PET_annual::FT,
    precip_annual::FT,
    f0_max::FT,
) where {FT}
    AI = max(PET_annual, eps(FT)) / max(precip_annual, eps(FT))
    return f0_max * exp(-FT(AI_WIDTH) * log(AI / FT(AI_PEAK))^2)
end

"""
    aridity_from_f0(f0::FT, f0_max::FT) where {FT}

Inverse of [`f0_from_aridity`](@ref), used to seed `PET_annual` so the online `f0`
starts at the value of the map it replaces. `f0` is symmetric in `ln(AI/1.9)`, so
this returns the arid branch (`AI ≥ 1.9`), where the map was fitted. An `f0` at or
above `f0_max` has no preimage and returns the peak `1.9`.
"""
function aridity_from_f0(f0::FT, f0_max::FT) where {FT}
    f0 = clamp(f0, eps(FT), f0_max)
    return FT(AI_PEAK) * exp(sqrt(log(f0_max / f0) / FT(AI_WIDTH)))
end

"""
    canopy_composition_from_competition(A0c3_annual, A0c4_annual, GPPc3_annual, GSL, Mc, parameters)

Partition of the canopy into C3 trees, C3 grasses and C4 grasses from the C3/C4
competition of Lavergne et al. (2022), as implemented in pyrealm, on the trailing
per-pathway potential GPP `A0c3_annual`/`A0c4_annual` and the trailing realized C3
GPP `GPPc3_annual` (the potential scaled by fAPAR and soil-moisture stress; all
mol CO2 m^-2 yr^-1), with `GSL` the growing-season length (days); `Mc` is the molar mass
of carbon (kg mol^-1). Returns a `NamedTuple` `(; tree, c3_grass, c4_grass)` summing to
one.

The fractions weight the fluxes of pure C3 and pure C4 canopies, each with the full
LAI; they do not split the LAI. The proportional C4 GPP
advantage `(A0c4 − A0c3)/A0c3` goes through a logistic to an expected C4 share of
the open canopy, and the tree share is the C3 tree cover estimated from the realized C3
GPP (`tree_share_from_gpp`), normalized by the cover at canopy closure (`tc_gpp_ref`). C4 grasses
are shaded out under trees, so the C4 and C3 grass shares are the open-canopy split
scaled by `1 − tree`.
"""
function canopy_composition_from_competition(
    A0c3_annual::FT,
    A0c4_annual::FT,
    GPPc3_annual::FT,
    GSL::FT,
    Mc::FT,
    parameters::OptimalLAIParameters{FT},
) where {FT}
    tree = tree_share_from_gpp(GPPc3_annual, GSL, Mc, parameters)
    return canopy_composition(
        tree,
        open_canopy_c4_share(A0c3_annual, A0c4_annual, parameters),
    )
end

"""
    open_canopy_c4_share(A0c3_annual, A0c4_annual, parameters)

Expected C4 share of the open (non-tree) canopy in the C3/C4 competition of Lavergne
et al. (2022): a logistic of the proportional C4 advantage in potential GPP,
`(A0c4 − A0c3)/A0c3`.
"""
function open_canopy_c4_share(
    A0c3_annual::FT,
    A0c4_annual::FT,
    parameters::OptimalLAIParameters{FT},
) where {FT}
    (; c3c4_k, c3c4_q) = parameters
    a0c3 = max(A0c3_annual, eps(FT))
    adv = (A0c4_annual - a0c3) / a0c3
    # pyrealm scales the advantage by exp(1/(1+TC)) with TC the observed tree
    # cover; with no such input, TC = 0 leaves the divisor ℯ.
    return 1 / (1 + exp(-c3c4_k * (adv / FT(ℯ) - c3c4_q)))
end

"""
    canopy_composition(tree, open_c4)

Shares of C3 trees, C3 grasses and C4 grasses, `(; tree, c3_grass, c4_grass)`, from the
tree share `tree` and the C4 share of the open canopy `open_c4`: C4 grasses are shaded
out under trees.
"""
canopy_composition(tree, open_c4) = (;
    tree,
    c3_grass = (1 - open_c4) * (1 - tree),
    c4_grass = open_c4 * (1 - tree),
)

"""
    c3_fraction_from_competition(A0c3_annual, A0c4_annual, GPPc3_annual, GSL, Mc, parameters)

C3 fraction of the canopy, `1 − c4_grass` of
`canopy_composition_from_competition` (trees are all C3).
"""
function c3_fraction_from_competition(
    A0c3_annual::FT,
    A0c4_annual::FT,
    GPPc3_annual::FT,
    GSL::FT,
    Mc::FT,
    parameters::OptimalLAIParameters{FT},
) where {FT}
    composition = canopy_composition_from_competition(
        A0c3_annual,
        A0c4_annual,
        GPPc3_annual,
        GSL,
        Mc,
        parameters,
    )
    return 1 - composition.c4_grass
end

"""
    tree_share_from_gpp(GPPc3_annual, GSL, Mc, parameters)

C3 tree share of the canopy in `canopy_composition_from_competition`: the Lavergne
et al. (2022) tree cover `tc(g) = a·g^b + c`, relative to the cover at canopy closure
`tc_gpp_ref` and clamped to [0, 1], at the realized C3 GPP `GPPc3_annual`
(mol CO2 m^-2 yr^-1, converted with the molar mass of carbon `Mc`) scaled to a year-long
growing season, `g = GPPc3_annual·365/GSL` with `GSL` in days.

The relation was fitted where the growing season lasts all year; scaling by the season
length lets boreal forests, whose annual GPP is low only because their season is
short, keep the tree cover of their productivity during it.
"""
function tree_share_from_gpp(
    GPPc3_annual::FT,
    GSL::FT,
    Mc::FT,
    parameters::OptimalLAIParameters{FT},
) where {FT}
    (; tc_a, tc_b, tc_c, tc_gpp_ref) = parameters
    # The tree-cover relation is fitted to annual realized GPP in kg C m^-2 yr^-1.
    gppc3 = max(GPPc3_annual, FT(0)) * Mc * 365 / max(GSL, one(FT))
    tc(g) = tc_a * g^tc_b + tc_c
    return clamp(tc(gppc3) / tc(tc_gpp_ref), FT(0), FT(1))
end

"""
    c4_advantage_for_c3_fraction(fractional_c3, tree, parameters)

Inverse of the C3/C4 competition: the proportional C4 GPP advantage
`(A0c4 − A0c3)/A0c3` for which `canopy_composition_from_competition` returns the C3
fraction `fractional_c3`, given the tree share `tree`. Used to seed `A0c4_annual` so
the competition starts at a prescribed C3 map.

The advantage is bounded below by −1 (`A0c4 ≥ 0`), so a pure-C3 cell keeps a small
C4 grass share, and a C4 grass share above the open canopy `1 − tree` has no preimage
and saturates.
"""
function c4_advantage_for_c3_fraction(
    fractional_c3::FT,
    tree::FT,
    parameters::OptimalLAIParameters{FT},
) where {FT}
    (; c3c4_k, c3c4_q) = parameters
    δ = sqrt(eps(FT))
    open_c4 = clamp((1 - fractional_c3) / max(1 - tree, δ), δ, 1 - δ)
    adv = FT(ℯ) * (c3c4_q + log(open_c4 / (1 - open_c4)) / c3c4_k)
    return max(adv, -one(FT))
end

# SPLASH v1.0 (Davis et al., 2017), whose potential evapotranspiration Zhou et al.
# (2025) built the aridity index behind f0(AI) from: the Priestley-Taylor coefficient,
# and the albedo of the SPLASH reference surface.
const PRIESTLEY_TAYLOR_COEFFICIENT = 1.26
const SPLASH_ALBEDO = 0.17

"""
    potential_evaporation(SW_d, LW_d, T_air, P_air, ϵ_sfc, σ, M_w, thermo_params)

Priestley-Taylor potential evapotranspiration (mol H2O m^-2 s^-1), the numerator of
the aridity index `AI = PET_annual/precip_annual` behind `f0`. Zhou et al. (2025)
computed `AI` with the PET of SPLASH v1.0 (Davis et al., 2017):

    λE = PRIESTLEY_TAYLOR_COEFFICIENT Δ/(Δ + γ) max(Rn, 0),
    Rn = (1 - SPLASH_ALBEDO) SW_d + ϵ_sfc (LW_d - σ T^4),

with `Δ` the slope of the saturation vapour pressure curve, `γ` the psychrometric
constant, the Priestley-Taylor coefficient `PRIESTLEY_TAYLOR_COEFFICIENT` = 1.26 and the
albedo of the SPLASH reference surface, not of the simulated canopy, `SPLASH_ALBEDO` =
0.17. As in SPLASH, negative (night-time) net radiation does not count,
and the ground heat flux is neglected.
"""
function potential_evaporation(
    SW_d::FT,
    LW_d::FT,
    T_air::FT,
    P_air::FT,
    ϵ_sfc::FT,
    σ::FT,
    M_w::FT,
    thermo_params,
) where {FT}
    Rn = (1 - FT(SPLASH_ALBEDO)) * SW_d + ϵ_sfc * (LW_d - σ * T_air^4)
    λv = TP.LH_v0(thermo_params)
    R_v = TP.R_v(thermo_params)
    # Clausius-Clapeyron slope de_sat/dT, and the psychrometric constant with the
    # dry-to-vapour gas constant ratio standing in for the molar mass ratio.
    e_sat = Thermodynamics.saturation_vapor_pressure(
        thermo_params,
        T_air,
        Thermodynamics.Liquid(),
    )
    Δ = e_sat * λv / (R_v * T_air^2)
    γ = TP.cp_d(thermo_params) * P_air * R_v / (TP.R_d(thermo_params) * λv)
    λE = FT(PRIESTLEY_TAYLOR_COEFFICIENT) * Δ / (Δ + γ) * max(Rn, zero(FT))
    return λE / (λv * M_w)
end
