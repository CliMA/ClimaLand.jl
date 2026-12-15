export BeerLambertParameters,
    BeerLambertModel,
    EnvBeerLambertParameters,
    EnvBeerLambertModel,
    TwoStreamParameters,
    TwoStreamModel,
    canopy_radiant_energy_fluxes!,
    ConstantGFunction,
    CLMGFunction,
    ground_albedo_PAR,
    ground_albedo_NIR,
    canopy_sw_rt_beer_lambert,
    canopy_sw_rt_two_stream,
    extinction_coeff,
    compute_G,
    compute_PPFD

abstract type AbstractRadiationModel{FT} <: AbstractCanopyComponent{FT} end

abstract type AbstractGFunction{FT <: AbstractFloat} end

"""
    ConstantGFunction

A type for a constant G function, which is used to represent the leaf angle
distribution function in the radiative transfer models.
"""
struct ConstantGFunction{FT} <: AbstractGFunction{FT}
    "Leaf angle distribution value (unitless)"
    ld::FT
end

# Make the ConstantGFunction broadcastable
Base.broadcastable(G::ConstantGFunction) = tuple(G)

"""
    EnvGFunction

A type for a constant G function, only to be used with the EnvBeerLambertModel
as it was calibrated within the context of that model. The leaf angle distribution
is modeled as a blend of vertical, horizontal, and spherically distributed leaves,
where μ=cosZ, fh is the fraction of horizontal leaves, sum_fvh is the sum of the fraction
of horizontal and vertical leaves, such that 1-sum_fvh is the fraction of spherically
distributed leaves:

`G = fh* μ + (1-sum_fvh) * 1/2 + (sum_fvh - fh) * 2/π * sin(acos(μ))`
"""
struct EnvGFunction{FT} <: AbstractGFunction{FT}
    "Fraction of leaves with a horizontal leaf angle distribution"
    fh::FT
    "Fraction of leaves with a horizontal or vertical leaf angle distribution"
    sum_fvh::FT
end

# Make the EnvGFunction broadcastable
Base.broadcastable(G::EnvGFunction) = tuple(G)

"""
    CLMGFunction

A type for a G function that is parameterized by the cosine of the
solar zenith angle,
following the CLM approach to parameterizing the leaf angle distribution function.
"""
struct CLMGFunction{FT} <: AbstractGFunction{FT}
    "Leaf orientation index (unitless)"
    χl::FT
end

# Make the CLMGFunction broadcastable
Base.broadcastable(G::CLMGFunction) = tuple(G)

"""
    BeerLambertParameters{
        FT <: AbstractFloat,
        G <: Union{AbstractGFunction, ClimaCore.Fields.Field},
        F <: Union{FT, ClimaCore.Fields.Field},
    }

The required parameters for the Beer-Lambert radiative transfer model.
$(DocStringExtensions.FIELDS)
"""
Base.@kwdef struct BeerLambertParameters{
    FT <: AbstractFloat,
    G <: Union{AbstractGFunction, ClimaCore.Fields.Field},
    F <: Union{FT, ClimaCore.Fields.Field},
    FF <: Union{FT, ClimaCore.Fields.Field},
    S <: Union{FT, ClimaCore.Fields.Field},
}
    "PAR leaf reflectance (unitless)"
    α_PAR_leaf::F
    "NIR leaf reflectance"
    α_NIR_leaf::F
    "PAR stem reflectance (unitless)"
    α_PAR_stem::S
    "NIR stem reflectance (unitless)"
    α_NIR_stem::S
    "Emissivity of the canopy"
    ϵ_canopy::FT
    "Extinction coefficient for longwave"
    K_lw::FT
    "Clumping index following Braghiere (2021) (unitless)"
    Ω::FF
    "Typical wavelength per PAR photon (m)"
    λ_γ_PAR::FT
    "Leaf angle distribution function"
    G_Function::G
end

Base.eltype(::BeerLambertParameters{FT}) where {FT} = FT

struct BeerLambertModel{FT, BLP <: BeerLambertParameters{FT}} <:
       AbstractRadiationModel{FT}
    parameters::BLP
end

function BeerLambertModel{FT}(
    parameters::BeerLambertParameters{FT},
) where {FT <: AbstractFloat}
    return BeerLambertModel{eltype(parameters), typeof(parameters)}(parameters)
end

"""
    EnvBeerLambertParameters{
        FT <: AbstractFloat,
        G <: EnvGFunction,
        F <: Union{FT, ClimaCore.Fields.Field},
    }

The required parameters for the environmentally determined
Beer-Lambert radiative transfer model.

In this model, α_leaf has been modelled offline using a collection
of environmentally determined inputs, such as growing season length,
Vcmax25 (predicted by the P-model), and tree share (which can be predicted by our
prognostic LAI model).
$(DocStringExtensions.FIELDS)
"""
Base.@kwdef struct EnvBeerLambertParameters{
    FT <: AbstractFloat,
    G <: EnvGFunction,
    F <: Union{FT, ClimaCore.Fields.Field},
}
    "PAR leaf reflectance (unitless)"
    α_PAR_leaf::F
    "NIR leaf reflectance (unitless)"
    α_NIR_leaf::F
    "Emissivity of the canopy (unitless)"
    ϵ_canopy::FT
    "Extinction coefficient for longwave (unitless)"
    K_lw::FT
    "Extinction coefficient for diffuse shortwave (unitless)"
    K_diff::FT
    "Typical wavelength per PAR photon (m)"
    λ_γ_PAR::FT
    "Leaf angle distribution function"
    G_Function::G
end

Base.eltype(::EnvBeerLambertParameters{FT}) where {FT} = FT

"""
    EnvBeerLambertModel{FT, BLP <: EnvBeerLambertParameters{FT}} <: AbstractRadiationModel{FT}

A Beer-Lambert model for canopy shortwave radiative transfer, with leaf albedos
and a leaf angle distribution learned from observations of land albedo and
fAPAR. The transmittance blends direct and diffuse light, and stems are not
represented. See [`canopy_sw_rt_env_beer_lambert`](@ref).
"""
struct EnvBeerLambertModel{FT, BLP <: EnvBeerLambertParameters{FT}} <:
       AbstractRadiationModel{FT}
    parameters::BLP
end

function EnvBeerLambertModel{FT}(
    parameters::EnvBeerLambertParameters{FT},
) where {FT <: AbstractFloat}
    return EnvBeerLambertModel{eltype(parameters), typeof(parameters)}(
        parameters,
    )
end

"""
    TwoStreamParameters{FT <: AbstractFloat}

The required parameters for the two-stream radiative transfer model.
$(DocStringExtensions.FIELDS)
"""
Base.@kwdef struct TwoStreamParameters{
    FT <: AbstractFloat,
    G <: Union{AbstractGFunction, ClimaCore.Fields.Field},
    F <: Union{FT, ClimaCore.Fields.Field},
    S <: Union{FT, ClimaCore.Fields.Field},
}
    "PAR leaf reflectance (unitless)"
    α_PAR_leaf::F
    "PAR leaf element transmittance"
    τ_PAR_leaf::F
    "NIR leaf reflectance"
    α_NIR_leaf::F
    "NIR leaf element transmittance"
    τ_NIR_leaf::F
    "PAR stem reflectance (unitless)"
    α_PAR_stem::S
    "PAR stem element transmittance (unitless)"
    τ_PAR_stem::S
    "NIR stem reflectance (unitless)"
    α_NIR_stem::S
    "NIR stem element transmittance (unitless)"
    τ_NIR_stem::S
    "Emissivity of the canopy"
    ϵ_canopy::FT
    "Extinction coefficient for longwave"
    K_lw::FT
    "Clumping index following Braghiere 2021 (unitless)"
    Ω::F
    "Typical wavelength per PAR photon (m)"
    λ_γ_PAR::FT
    "Number of layers to partition the canopy into when integrating the
    absorption over the canopy vertically. Unrelated to the number of layers in
    the vertical discretization of the canopy for the plant hydraulics model.
    (Constant, and should eventually move to ClimaParams)"
    n_layers::UInt64
    "Leaf angle distribution function"
    G_Function::G
end

Base.eltype(::TwoStreamParameters{FT}) where {FT} = FT

struct TwoStreamModel{FT, TSP <: TwoStreamParameters{FT}} <:
       AbstractRadiationModel{FT}
    parameters::TSP
end

function TwoStreamModel{FT}(
    parameters::TwoStreamParameters{FT},
) where {FT <: AbstractFloat}
    return TwoStreamModel{eltype(parameters), typeof(parameters)}(parameters)
end

"""
    compute_PAR!(par,
        model::AbstractRadiationModel,
        solar_radiation::ClimaLand.AbstractRadiativeDrivers,
        p,
        t,
    )

Update `par` with the estimated PAR (W/m^2) given the input solar radiation
for a radiative transfer model.

The estimated PAR is `p.drivers.SW_d_vis` when spectral shortwave coupling is
enabled (`CoupledRadiativeFluxes` with `spectral_sw = true`), and half of the
incident broadband shortwave radiation `p.drivers.SW_d / 2` otherwise.
"""
function compute_PAR!(
    par,
    model::AbstractRadiationModel,
    solar_radiation::ClimaLand.AbstractRadiativeDrivers,
    p,
    t,
)
    if hasproperty(p.drivers, :SW_d_vis)
        @. par = p.drivers.SW_d_vis
    else
        @. par = p.drivers.SW_d / 2
    end
end

"""
    compute_NIR!(nir,
        model::AbstractRadiationModel,
        solar_radiation::ClimaLand.AbstractRadiativeDrivers,
        p,
        t,
    )

Update `nir` with the estimated NIR (W/m^2) given the input solar radiation
for a radiative transfer model.

The estimated NIR is `p.drivers.SW_d_nir` when spectral shortwave coupling is
enabled (`CoupledRadiativeFluxes` with `spectral_sw = true`), and half of the
incident broadband shortwave radiation `p.drivers.SW_d / 2` otherwise.
"""
function compute_NIR!(
    nir,
    model::AbstractRadiationModel,
    solar_radiation::ClimaLand.AbstractRadiativeDrivers,
    p,
    t,
)
    if hasproperty(p.drivers, :SW_d_nir)
        @. nir = p.drivers.SW_d_nir
    else
        @. nir = p.drivers.SW_d / 2
    end
end

# Make radiation models broadcastable
Base.broadcastable(RT::AbstractRadiationModel) = tuple(RT)

ClimaLand.name(model::AbstractRadiationModel) = :radiative_transfer
ClimaLand.auxiliary_vars(model::AbstractRadiationModel) =
    (:nir_d, :par_d, :nir, :par, :LW_n, :SW_n, :ϵ)
ClimaLand.auxiliary_types(model::AbstractRadiationModel{FT}) where {FT} = (
    FT,
    FT,
    NamedTuple{(:abs, :refl, :trans), Tuple{FT, FT, FT}},
    NamedTuple{(:abs, :refl, :trans), Tuple{FT, FT, FT}},
    FT,
    FT,
    FT,
)
ClimaLand.auxiliary_domain_names(m::AbstractRadiationModel) =
    (:surface, :surface, :surface, :surface, :surface, :surface, :surface)

"""
    canopy_radiant_energy_fluxes!(p::NamedTuple,
                                  ground::PrescribedGroundConditions
                                  canopy,
                                  radiation::PrescribedRadiativeFluxes,
                                  earth_param_set::PSE,
                                  Y::ClimaCore.Fields.FieldVector,
                                  t,
                                 ) where {PSE}


Computes and stores the net long and short wave radiation, in W/m^2, over all bands,
absorbed by the canopy when the canopy is run in standalone mode, with only
a :canopy model as a prognostic component,
with PrescribedGroundConditions.

LW and SW net radiation are stored in `p.canopy.radiative_transfer.LW_n`
and `p.canopy.radiative_transfer.SW_n`.
"""
function canopy_radiant_energy_fluxes!(
    p::NamedTuple,
    ground::PrescribedGroundConditions,
    canopy,
    radiation::PrescribedRadiativeFluxes,
    earth_param_set::PSE,
    Y::ClimaCore.Fields.FieldVector,
    t,
) where {PSE}
    FT = eltype(earth_param_set)
    par_d = p.canopy.radiative_transfer.par_d
    nir_d = p.canopy.radiative_transfer.nir_d
    f_abs_par = p.canopy.radiative_transfer.par.abs
    f_abs_nir = p.canopy.radiative_transfer.nir.abs
    @. p.canopy.radiative_transfer.SW_n = f_abs_par * par_d + f_abs_nir * nir_d
    ϵ_canopy = p.canopy.radiative_transfer.ϵ # this takes into account LAI/SAI
    # Long wave: use ground conditions from the ground driver
    T_ground = p.drivers.T_ground
    ϵ_ground = ground.ϵ
    _σ = FT(LP.Stefan(earth_param_set))
    LW_d = p.drivers.LW_d
    T_canopy = canopy_temperature(canopy.energy, canopy, Y, p)
    LW_d_canopy = @. lazy((1 - ϵ_canopy) * LW_d + ϵ_canopy * _σ * T_canopy^4)
    LW_u_ground =
        @. lazy(ϵ_ground * _σ * T_ground^4 + (1 - ϵ_ground) * LW_d_canopy)
    @. p.canopy.radiative_transfer.LW_n =
        ϵ_canopy * LW_d - 2 * ϵ_canopy * _σ * T_canopy^4 +
        ϵ_canopy * LW_u_ground
end


"""
    ground_albedo_PAR(prognostic_land_components::Val{(:canopy,)}, ground::PrescribedGroundConditions, _...)

Returns the ground albedo in the PAR for a `PrescribedGroundConditions` driver. In this case,
the `prognostic_land_components` only contain `:canopy`, because the canopy is being run in standalone
mode.
"""
function ground_albedo_PAR(
    prognostic_land_components::Val{(:canopy,)},
    ground::PrescribedGroundConditions,
    _...,
)
    return ground.α_PAR
end

"""
    ground_albedo_NIR(prognostic_land_components::Val{(:canopy,)}, ground::PrescribedGroundConditions, _...)

Returns the ground albedo in the NIR for a `PrescribedGroundConditions` driver. In this case,
the `prognostic_land_components` only contain `:canopy`, because the canopy is being run in standalone
mode.
"""
function ground_albedo_NIR(
    prognostic_land_components::Val{(:canopy,)},
    ground::PrescribedGroundConditions,
    _...,
)
    return ground.α_NIR
end


## For interfacing with ClimaParams

"""
    function TwoStreamParameters(
        toml_dict::CP.ParamDict;
        G_Function,
        α_PAR_leaf,
        τ_PAR_leaf,
        α_NIR_leaf,
        τ_NIR_leaf,
        Ω,
        n_layers = UInt64(20),
        ϵ_canopy = toml_dict["canopy_emissivity"],
        K_lw = toml_dict["canopy_K_lw"],
        α_PAR_stem = toml_dict["stem_PAR_reflectance"],
        τ_PAR_stem = toml_dict["stem_PAR_transmittance"],
        α_NIR_stem = toml_dict["stem_NIR_reflectance"],
        τ_NIR_stem = toml_dict["stem_NIR_transmittance"],
    )

TOML dict based constructor supplying default values for the
`TwoStreamParameters` struct. The stem optical properties are used, together
with the leaf properties, to form plant-area-weighted optical properties of the
canopy elements when the stem area index is nonzero.
"""
function TwoStreamParameters(
    toml_dict::CP.ParamDict;
    G_Function,
    α_PAR_leaf,
    τ_PAR_leaf,
    α_NIR_leaf,
    τ_NIR_leaf,
    Ω,
    n_layers = UInt64(20),
    ϵ_canopy = toml_dict["canopy_emissivity"],
    K_lw = toml_dict["canopy_K_lw"],
    α_PAR_stem = toml_dict["stem_PAR_reflectance"],
    τ_PAR_stem = toml_dict["stem_PAR_transmittance"],
    α_NIR_stem = toml_dict["stem_NIR_reflectance"],
    τ_NIR_stem = toml_dict["stem_NIR_transmittance"],
)
    FT = CP.float_type(toml_dict)
    λ_γ_PAR = toml_dict["wavelength_per_PAR_photon"]
    # default value for keyword args must be converted manually
    # automatic conversion not possible to Union types
    α_PAR_leaf = FT.(α_PAR_leaf)
    τ_PAR_leaf = FT.(τ_PAR_leaf)
    α_NIR_leaf = FT.(α_NIR_leaf)
    τ_NIR_leaf = FT.(τ_NIR_leaf)
    α_PAR_stem = FT.(α_PAR_stem)
    τ_PAR_stem = FT.(τ_PAR_stem)
    α_NIR_stem = FT.(α_NIR_stem)
    τ_NIR_stem = FT.(τ_NIR_stem)
    return TwoStreamParameters{
        FT,
        typeof(G_Function),
        typeof(α_PAR_leaf),
        typeof(α_PAR_stem),
    }(;
        G_Function,
        α_PAR_leaf,
        τ_PAR_leaf,
        α_NIR_leaf,
        τ_NIR_leaf,
        α_PAR_stem,
        τ_PAR_stem,
        α_NIR_stem,
        τ_NIR_stem,
        Ω,
        n_layers,
        ϵ_canopy,
        K_lw,
        λ_γ_PAR,
    )
end

"""
    function BeerLambertParameters(
        toml_dict::CP.ParamDict;
        G_Function,
        α_PAR_leaf,
        α_NIR_leaf,
        Ω,
        ϵ_canopy = toml_dict["canopy_emissivity"],
        K_lw = toml_dict["canopy_K_lw"],
        α_PAR_stem = toml_dict["stem_PAR_reflectance"],
        α_NIR_stem = toml_dict["stem_NIR_reflectance"],
    )

TOML dict based constructor supplying default values for the
`BeerLambertParameters` struct. Additional parameter values can be directly set
via kwargs.
"""
function BeerLambertParameters(
    toml_dict::CP.ParamDict;
    G_Function,
    α_PAR_leaf,
    α_NIR_leaf,
    Ω,
    ϵ_canopy = toml_dict["canopy_emissivity"],
    K_lw = toml_dict["canopy_K_lw"],
    α_PAR_stem = toml_dict["stem_PAR_reflectance"],
    α_NIR_stem = toml_dict["stem_NIR_reflectance"],
)
    FT = CP.float_type(toml_dict)
    # default value for keyword args must be converted manually
    # automatic conversion not possible to Union types
    α_PAR_leaf = FT.(α_PAR_leaf)
    α_NIR_leaf = FT.(α_NIR_leaf)
    α_PAR_stem = FT.(α_PAR_stem)
    α_NIR_stem = FT.(α_NIR_stem)
    Ω = FT.(Ω)
    λ_γ_PAR = toml_dict["wavelength_per_PAR_photon"]
    return BeerLambertParameters{
        FT,
        typeof(G_Function),
        typeof(α_PAR_leaf),
        typeof(Ω),
        typeof(α_PAR_stem),
    }(;
        G_Function,
        α_PAR_leaf,
        α_NIR_leaf,
        α_PAR_stem,
        α_NIR_stem,
        Ω,
        ϵ_canopy,
        K_lw,
        λ_γ_PAR,
    )
end

# 1. Radiative transfer

"""
    compute_G(
        G::ConstantGFunction,
        _,
    )

Returns the constant leaf angle distribution value for the given G function.
Takes in an arbitrary value for the cosine of the solar zenith angle, which is not used.
"""
function compute_G(G::ConstantGFunction, _)
    return G.ld
end

"""
    compute_G(
        G::CLMGFunction,
        cosθs,
    )

Returns the leaf angle distribution value for CLM G function as a function of the
cosine of the solar zenith angle and the leaf orientation index.
See section 3.1 of https://www2.cesm.ucar.edu/models/cesm2/land/CLM50_Tech_Note.pdf.

Note that the zenith angle is defined ∈ [0,2π), so to prevent a negative value
of G when the sun is below the horizon, we clip cosθs >= 0.
"""
function compute_G(G::CLMGFunction, cosθs::FT) where {FT}
    χl = G.χl
    ϕ1 = 0.5 - 0.633 * χl - 0.33 * χl^2
    ϕ2 = 0.877 * (1 - 2 * ϕ1)
    return FT(ϕ1 + ϕ2 * max(cosθs, 0))
end

"""
    compute_G(
        G::EnvGFunction,
        cosθs,
    )

Returns the leaf angle distribution value for the EnvGFunction as a function of the
cosine of the solar zenith angle. See the documentation for `EnvGFunction`.

`cosθs` is not clipped here: `canopy_sw_rt_env_beer_lambert` clamps it to be
positive before calling this function.
"""
function compute_G(G::EnvGFunction, cosθs::FT) where {FT}
    sum_fvh = G.sum_fvh
    fh = G.fh
    μ = cosθs
    return fh * μ + (1-sum_fvh) * 1/2 + (sum_fvh - fh) * 2/π * sin(acos(μ))
end

"""
    stem_area_fraction(LAI, SAI)

Return the fraction `SAI/(LAI + SAI)` of the plant area index that is stem
area, used to weight the optical properties of the canopy elements (Sellers
et al., 1996); return exactly zero when `SAI = 0`.

Called from `plant_area_weighted`.
"""
@inline stem_area_fraction(LAI, SAI) = SAI / max(LAI + SAI, eps(one(LAI)))

"""
    plant_area_weighted(x_leaf, x_stem, LAI, SAI)

Return the plant-area-weighted average `(LAI x_leaf + SAI x_stem)/(LAI + SAI)`
of a leaf and a stem optical property; return exactly `x_leaf` when `SAI = 0`.

Called from `compute_fractional_absorbances!`.
"""
@inline plant_area_weighted(x_leaf, x_stem, LAI, SAI) =
    x_leaf + (x_stem - x_leaf) * stem_area_fraction(LAI, SAI)

"""
    leaf_absorption_fraction(LAI, SAI)

Return the fraction `LAI/(LAI + SAI)` of the radiation absorbed by the canopy
(leaves and stems) that is absorbed by leaves; return exactly one when
`LAI + SAI = 0`. Leaves and stems are assumed to be randomly mixed in the
canopy and to have similar absorptivities in the PAR band, so that absorption
is shared in proportion to area.

Called from `leaf_fAPAR`.
"""
@inline leaf_absorption_fraction(LAI, SAI) =
    ifelse(LAI + SAI > 0, LAI / max(LAI + SAI, eps(one(LAI))), one(LAI))

"""
    leaf_fAPAR(p, ::AbstractRadiationModel)

Return a lazy field with the fraction of incident PAR absorbed by leaves: the
canopy (leaf + stem) absorbed fraction `p.canopy.radiative_transfer.par.abs`
times the leaf share of the plant area index. This is the absorbed PAR that
drives photosynthesis and fluorescence; the total canopy absorption enters the
canopy energy balance.
"""
function leaf_fAPAR(p, ::AbstractRadiationModel)
    area_index = p.canopy.biomass.area_index
    return @. lazy(
        p.canopy.radiative_transfer.par.abs *
        leaf_absorption_fraction(area_index.leaf, area_index.stem),
    )
end

"""
    leaf_fAPAR(p, ::EnvBeerLambertModel)

Return a lazy field with the fraction of incident PAR absorbed by leaves. For
the EnvBeerLambertModel, stems are not taken into account.
"""
function leaf_fAPAR(p, ::EnvBeerLambertModel)
    return @. lazy(p.canopy.radiative_transfer.par.abs)
end

"""
    compute_fractional_absorbances!(
        p,
        RT::BeerLambertModel{FT},
        LAI,
        SAI,
        α_soil_PAR,
        α_soil_NIR,
    )

Computes the PAR and NIR fractional absorbances, reflectances, and tranmittances
for a canopy in the case of the
Beer-Lambert model. The absorbances are a function of the radiative transfer
model, as well as the leaf area index, the clumping index,
the cosine of the zenith angle, the leaf angle distribution,
the extinction coefficient, and the
soil albedo in the PAR and NIR bands. Returns a
NamedTuple of NamedTuple, of the form:
(; par = (; refl = , trans = , abs = ),  nir = (; refl = , trans = , abs = ))
"""
function compute_fractional_absorbances!(
    p,
    RT::BeerLambertModel{FT},
    LAI,
    SAI,
    α_soil_PAR,
    α_soil_NIR,
) where {FT}
    RTP = RT.parameters
    cosθs = p.drivers.cosθs
    # Leaves and stems are treated as randomly mixed canopy elements with
    # plant-area-weighted optical properties (Sellers et al., 1996)
    @. p.canopy.radiative_transfer.par = canopy_sw_rt_beer_lambert(
        RTP.G_Function,
        cosθs,
        RTP.Ω,
        plant_area_weighted(RTP.α_PAR_leaf, RTP.α_PAR_stem, LAI, SAI),
        LAI + SAI,
        α_soil_PAR,
    )
    @. p.canopy.radiative_transfer.nir = canopy_sw_rt_beer_lambert(
        RTP.G_Function,
        cosθs,
        RTP.Ω,
        plant_area_weighted(RTP.α_NIR_leaf, RTP.α_NIR_stem, LAI, SAI),
        LAI + SAI,
        α_soil_NIR,
    )
end

"""
    compute_fractional_absorbances!(
        p,
        RT::EnvBeerLambertModel{FT},
        LAI,
        _,
        α_soil_PAR,
        α_soil_NIR,
    )

Computes the PAR and NIR fractional absorbances, reflectances, and transmittances
for a canopy in the case of the environmentally determined Beer-Lambert model.

The absorbances are a function of the leaf area index, the cosine of the zenith
angle, the leaf angle distribution, the diffuse fraction, the diffuse
extinction coefficient, the leaf albedo, and the ground albedo in the PAR and
NIR bands. Stems are not represented, so the stem area index is not used.
Returns a NamedTuple of NamedTuple, of the form:
(; par = (; refl = , trans = , abs = ),  nir = (; refl = , trans = , abs = ))
"""
function compute_fractional_absorbances!(
    p,
    RT::EnvBeerLambertModel{FT},
    LAI,
    _, # placeholder since other methods of `compute_fractional_absorbances` use SAI
    α_soil_PAR,
    α_soil_NIR,
) where {FT}
    RTP = RT.parameters
    cosθs = p.drivers.cosθs
    @. p.canopy.radiative_transfer.par = canopy_sw_rt_env_beer_lambert(
        RTP.G_Function,
        RTP.K_diff,
        p.drivers.frac_diff,
        cosθs,
        RTP.α_PAR_leaf,
        LAI,
        α_soil_PAR,
    )
    @. p.canopy.radiative_transfer.nir = canopy_sw_rt_env_beer_lambert(
        RTP.G_Function,
        RTP.K_diff,
        p.drivers.frac_diff,
        cosθs,
        RTP.α_NIR_leaf,
        LAI,
        α_soil_NIR,
    )
end

"""
    compute_fractional_absorbances!(p,
        RT::TwoStreamModel{FT},
        LAI,
        SAI,
        α_soil_PAR,
        α_soil_NIR,
    )

Computes the PAR and NIR fractional absorbances, reflectances, and tranmittances
for a canopy in the case of the
Two-stream model. The absorbances are a function of the radiative transfer
model, as well as the leaf area index, the clumping index,
the cosine of the zenith angle, the leaf angle distribution,
the extinction coefficient, and the
soil albedo in the PAR and NIR bands.

This model also depends on the diffuse fraction.
Returns a
NamedTuple of NamedTuple, of the form:
(; par = (; refl = , trans = , abs = ),  nir = (; refl = , trans = , abs = ))
"""
function compute_fractional_absorbances!(
    p,
    RT::TwoStreamModel{FT},
    LAI,
    SAI,
    α_soil_PAR,
    α_soil_NIR,
) where {FT}
    RTP = RT.parameters
    cosθs = p.drivers.cosθs
    frac_diff = p.drivers.frac_diff
    # Leaves and stems are treated as randomly mixed canopy elements with
    # plant-area-weighted optical properties (Sellers et al., 1996)
    @. p.canopy.radiative_transfer.par = canopy_sw_rt_two_stream(
        RTP.G_Function,
        RTP.Ω,
        RTP.n_layers,
        plant_area_weighted(RTP.α_PAR_leaf, RTP.α_PAR_stem, LAI, SAI),
        plant_area_weighted(RTP.τ_PAR_leaf, RTP.τ_PAR_stem, LAI, SAI),
        LAI + SAI,
        cosθs,
        α_soil_PAR,
        frac_diff,
    )
    @. p.canopy.radiative_transfer.nir = canopy_sw_rt_two_stream(
        RTP.G_Function,
        RTP.Ω,
        RTP.n_layers,
        plant_area_weighted(RTP.α_NIR_leaf, RTP.α_NIR_stem, LAI, SAI),
        plant_area_weighted(RTP.τ_NIR_leaf, RTP.τ_NIR_stem, LAI, SAI),
        LAI + SAI,
        cosθs,
        α_soil_NIR,
        frac_diff,
    )
end

"""
    canopy_sw_rt_beer_lambert(
        G_Function,
        cosθs::FT,
        Ω::FT,
        α_leaf::FT,
        LAI::FT,
        α_g::FT,
    )

Computes the absorbed, reflected, and transmitted flux fractions by radiation band.

This applies the Beer-Lambert law, which is a function of leaf reflectance
(`α_leaf`), the leaf angle distribution and zenith angle (defined via `G_Function`, and `cosθs`), leaf area index (`LAI`),
and the albedo of the ground (`α_g`).

Returns a NamedTuple `(; abs, refl, trans)`; see [`canopy_ground_sw_fractions`](@ref).
"""
function canopy_sw_rt_beer_lambert(
    G_Function,
    cosθs::FT,
    Ω::FT,
    α_leaf::FT,
    LAI::FT,
    α_g::FT,
) where {FT}
    K = extinction_coeff(G_Function, cosθs)
    T = exp(-K * LAI * Ω)
    return canopy_ground_sw_fractions(T, α_leaf, α_g)
end

"""
    canopy_sw_rt_env_beer_lambert(
        G_Function,
        K_diff::FT,
        f_diff::FT,
        cosθs::FT,
        α_leaf::FT,
        LAI::FT,
        α_g::FT,
    )

Computes the absorbed, reflected, and transmitted flux fractions by radiation
band for the [`EnvBeerLambertModel`](@ref).

The transmittance of one pass through the canopy blends direct light, with
extinction coefficient `G(cosθs)/cosθs` from the leaf angle distribution
`G_Function`, and diffuse light, with extinction coefficient `K_diff`,
weighted by the diffuse fraction `f_diff`:
`T = (1 - f_diff) exp(-G/cosθs LAI) + f_diff exp(-K_diff LAI)`.

Returns a NamedTuple `(; abs, refl, trans)`; see [`canopy_ground_sw_fractions`](@ref).
"""
function canopy_sw_rt_env_beer_lambert(
    G_Function,
    K_diff::FT,
    f_diff::FT,
    cosθs::FT,
    α_leaf::FT,
    LAI::FT,
    α_g::FT,
) where {FT}
    cosθs = max(cosθs, eps(FT))
    G = compute_G(G_Function, cosθs)
    K_dir = min(G / cosθs, FT(100))
    T = exp(-K_dir * LAI) * (1 - f_diff) + f_diff * exp(-K_diff * LAI)
    return canopy_ground_sw_fractions(T, α_leaf, α_g)
end

"""
    canopy_ground_sw_fractions(T, α_leaf, α_g)

Returns the fractions of incident shortwave radiation absorbed by the canopy
(`abs`), reflected by the land (`refl`), and reaching the ground (`trans`), for
a canopy with single-pass transmittance `T` and albedo `α_c = α_leaf (1 - T)`
above a ground with albedo `α_g`, summing all reflections between canopy and
ground. The ground absorbs `(1 - α_g) trans`, and
`abs + refl + (1 - α_g) trans = 1`.
"""
function canopy_ground_sw_fractions(T, α_leaf, α_g)
    α_c = α_leaf * (1 - T)
    gs_sum = T / (1 - α_c * α_g)
    R = α_c + T * α_g * gs_sum
    C_abs = (1 - α_c - T) * (α_g * gs_sum + 1)
    return (; abs = C_abs, refl = R, trans = gs_sum)
end

"""
    canopy_sw_rt_two_stream(
        G_Function,
        Ω::FT,
        n_layers::UInt64,
        SW_d::FT,
        α_leaf::FT,
        τ_leaf::FT,
        LAI::FT,
        cosθs::FT,
        α_soil::FT,
        frac_diff::FT,
    )

Computes the absorbed, reflected, and transmitted flux fractions by radiation band.

This applies the two-stream radiative transfer solution which takes into account
the impacts of scattering within the canopy. The function takes in all
parameters from the parameter struct of a TwoStreamModel, along with the
incident radiation, LAI, extinction coefficient K, soil albedo from the
canopy soil_driver, the cosine of the solar zenith angle, and τ.

Returns a tuple of reflected, absorbed, and transmitted radiation fractions.
"""
function canopy_sw_rt_two_stream(
    G_Function,
    Ω::FT,
    n_layers::UInt64,
    α_leaf::FT,
    τ_leaf::FT,
    LAI::FT,
    cosθs::FT,
    α_soil::FT,
    frac_diff::FT,
) where {FT}
    α_soil = max(eps(FT), α_soil) # this prevents division by zero, below.
    cosθs = max(eps(FT), cosθs) # The insolations package returns cosθs=0 (nighttime), but this assumes cosθs >0
    G = compute_G(G_Function, cosθs)
    K = extinction_coeff(G_Function, cosθs)
    # Compute μ̄, the average inverse diffuse optical length per LAI
    μ̄ = 1 / max(2G, eps(FT))

    # Clip this to prevent dividing by zero; the sum must also be < 1. Note that using eps(FT)
    # as the threshold leads to numerical errors, so we use 1e-4
    ω = min(max(α_leaf + τ_leaf, FT(1e-4)), 1 - FT(1e-4))

    # Compute aₛ, the single scattering albedo
    aₛ =
        0.5 * ω * (1 - cosθs * log((abs(cosθs) + 1) / max(abs(cosθs), eps(FT))))

    # Compute β₀, the direct upscattering parameter
    β₀ = (1 / ω) * aₛ * (1 + μ̄ * K) / (μ̄ * K)

    # Compute β, the diffuse upscattering parameter
    diff = α_leaf - τ_leaf
    # With uniform distribution, Dickinson integral becomes following:
    c²θ̄ = pi * G / 4
    β = 0.5 * (ω + diff * c²θ̄) / ω

    # Compute coefficients for two-stream solution
    b = 1 - ω + ω * β
    c = ω * β
    d = ω * β₀ * μ̄ * K
    f = ω * μ̄ * K * (1 - β₀)
    h = √(b^2 - c^2) / μ̄
    σ = (μ̄ * K)^2 + c^2 - b^2

    u₁ = b - c / α_soil
    u₂ = b - c * α_soil
    u₃ = f + c * α_soil

    s₁ = exp(-h * LAI * Ω)
    s₂ = exp(-K * LAI * Ω)

    p₁ = b + μ̄ * h
    p₂ = b - μ̄ * h
    p₃ = b + μ̄ * K
    p₄ = b - μ̄ * K

    d₁ = p₁ * (u₁ - μ̄ * h) / s₁ - p₂ * (u₁ + μ̄ * h) * s₁
    d₂ = (u₂ + μ̄ * h) / s₁ - (u₂ - μ̄ * h) * s₁

    # h coefficients for direct upward flux
    h₁ = -d * p₄ - c * f
    h₂ =
        1 / d₁ * (
            (d - h₁ / σ * p₃) * (u₁ - μ̄ * h) / s₁ -
            p₂ * s₂ * (d - c - h₁ / σ * (u₁ + μ̄ * K))
        )
    h₃ =
        -1 / d₁ * (
            (d - h₁ / σ * p₃) * (u₁ + μ̄ * h) * s₁ -
            p₁ * s₂ * (d - c - h₁ / σ * (u₁ + μ̄ * K))
        )

    # h coefficients for direct downward flux
    h₄ = -f * p₃ - c * d
    h₅ =
        -1 / d₂ *
        (h₄ * (u₂ + μ̄ * h) / (σ * s₁) + (u₃ - h₄ / σ * (u₂ - μ̄ * K)) * s₂)
    h₆ =
        1 / d₂ *
        (h₄ / σ * (u₂ - μ̄ * h) * s₁ + (u₃ - h₄ / σ * (u₂ - μ̄ * K)) * s₂)

    # h coefficients for diffuse upward flux
    h₇ = c * (u₁ - μ̄ * h) / (d₁ * s₁)
    h₈ = -c * s₁ * (u₁ + μ̄ * h) / d₁

    # h coefficients for diffuse downward flux
    h₉ = (u₂ + μ̄ * h) / (d₂ * s₁)
    h₁₀ = -s₁ * (u₂ - μ̄ * h) / d₂

    # Compute the LAI per layer for this canopy
    Lₗ = LAI / n_layers

    # Initialize the fraction absorbed value and layer counter
    F_abs = 0
    i = 0

    # Total light reflected from top of canopy
    F_refl = 0

    # Total light transmitted through the canopy on the downward pass
    F_trans = 0

    # Intialize vars to save computed fluxes from each layer for the next layer
    I_dir_up_prev = 0
    I_dir_dn_prev = 0
    I_dif_up_prev = 0
    I_dif_dn_prev = 0


    # Compute F_abs in each canopy layer
    while i <= n_layers

        # Compute cumulative LAI at this layer
        L = i * Lₗ

        # Compute the direct fluxes into/out of the layer
        I_dir_up =
            h₁ * exp(-K * L * Ω) / σ +
            h₂ * exp(-h * L * Ω) +
            h₃ * exp(h * L * Ω)
        I_dir_dn =
            h₄ * exp(-K * L * Ω) / σ +
            h₅ * exp(-h * L * Ω) +
            h₆ * exp(h * L * Ω)

        # Add collimated radiation to downward flux
        I_dir_dn += exp(-K * L * Ω)

        # Compute the diffuse fluxes into/out of the layer
        I_dif_up = h₇ * exp(-h * L * Ω) + h₈ * exp(h * L * Ω)
        I_dif_dn = h₉ * exp(-h * L * Ω) + h₁₀ * exp(h * L * Ω)

        # Energy balance giving radiation absorbed in the layer
        if i == 0
            I_dir_abs = 0
            I_dif_abs = 0
        else
            I_dir_abs = I_dir_up - I_dir_up_prev - I_dir_dn + I_dir_dn_prev
            I_dif_abs = I_dif_up - I_dif_up_prev - I_dif_dn + I_dif_dn_prev
        end

        if i == 1 # prev = top of layer
            F_refl =
                (1 - frac_diff) * I_dir_up_prev + (frac_diff) * I_dif_up_prev
        end
        if i == n_layers # not prev = bottom of layer
            F_trans = (1 - frac_diff) * I_dir_dn + (frac_diff) * I_dif_dn
        end


        # Add radiation absorbed in the layer to total absorbed radiation
        F_abs += (1 - frac_diff) * I_dir_abs + (frac_diff) * I_dif_abs

        # Save input/output values to compute energy balance of next layer
        I_dir_up_prev = I_dir_up
        I_dir_dn_prev = I_dir_dn
        I_dif_up_prev = I_dif_up
        I_dif_dn_prev = I_dif_dn

        # Move on to the next layer
        i += 1
    end

    # Reflected is reflected from the land surface. F_abs
    # refers to radiation absorbed by the canopy on either pass.
    # F_trans refers to the downward pass only. Note that
    # (1-α_soil)*F_trans + F_abs = total absorbed fraction by land, so the following
    # must hold
    # @assert (1 - α_soil) * FT(F_trans) + FT(F_abs) + FT(F_refl) ≈ 1
    # This is tested in test/standalone/Vegetation/test_two_stream.jl
    return (; abs = FT(F_abs), refl = FT(F_refl), trans = FT(F_trans))
end

"""
    extinction_coeff(G_Function,
                     cosθs::FT) where {FT}

Computes the vegetation extinction coefficient (`K`), as a function
of the cosine of the sun zenith angle (`cosθs`),
and the leaf angle distribution function(`G_Function`).

In the two-stream scheme, values of K ~ 1/epsilon can lead to numerical issues.
Here we clip it to 1e6.
"""
function extinction_coeff(G_Function, cosθs::FT) where {FT}
    G = compute_G(G_Function, cosθs)
    K = min(G / max(cosθs, eps(FT)), FT(1e6))
    return K
end

"""
   update_radiative_transfer!(p, Y, t, radiative_transfer::AbstractRadiationModel, canopy)

Updates the following cache variables in place:
- downwelling PAR and NIR in W/m^2: p.canopy.radiative_transfer.par_d, .nir_d
- absorbed (by leaves and stems), reflected, and transmitted fractions of PAR
  and NIR: p.canopy.radiative_transfer.par, .nir
- canopy emissivity: p.canopy.radiative_transfer.ϵ

In the `BeerLambertModel` and `TwoStreamModel`, leaves and stems are treated as
randomly mixed canopy elements, with the plant area index `LAI + SAI` and
plant-area-weighted optical properties (Sellers et al., 1996); the
`EnvBeerLambertModel` does not represent stems. The leaf share of the absorbed
PAR is given by [`leaf_fAPAR`](@ref).

This implies that all concrete types of AbstractRadiationModel must
set these variables.
"""
function update_radiative_transfer!(
    p,
    Y,
    t,
    radiative_transfer::AbstractRadiationModel,
    canopy,
)
    par_d = p.canopy.radiative_transfer.par_d
    nir_d = p.canopy.radiative_transfer.nir_d
    area_index = p.canopy.biomass.area_index
    LAI = area_index.leaf
    SAI = area_index.stem
    bc = canopy.boundary_conditions

    # update radiative transfer; leaves and stems both absorb and emit, so the
    # canopy emissivity grows with the plant area index LAI + SAI
    # (Beer-Lambert attenuation of longwave radiation; Sellers et al., 1996)
    (; K_lw) = radiative_transfer.parameters
    @. p.canopy.radiative_transfer.ϵ =
        radiative_transfer.parameters.ϵ_canopy * (1 - exp(-K_lw * (LAI + SAI)))
    compute_PAR!(par_d, radiative_transfer, bc.radiation, p, t)
    compute_NIR!(nir_d, radiative_transfer, bc.radiation, p, t)

    compute_fractional_absorbances!(
        p,
        radiative_transfer,
        LAI,
        SAI,
        ground_albedo_PAR(
            Val(bc.prognostic_land_components),
            bc.ground,
            Y,
            p,
            t,
        ),
        ground_albedo_NIR(
            Val(bc.prognostic_land_components),
            bc.ground,
            Y,
            p,
            t,
        ),
    )
end

"""
    compute_PPFD(par_d::FT, λ_γ_PAR::FT, lightspeed::FT, planck_h::FT, N_a::FT) where {FT}

Compute photosynthetic photon flux density (PPFD) from PAR downwelling flux.
This is the total incoming PAR (not absorbed), in units of mol photons m^-2 s^-1.
"""
function compute_PPFD(
    par_d::FT,
    λ_γ_PAR::FT,
    lightspeed::FT,
    planck_h::FT,
    N_a::FT,
) where {FT}
    energy_per_mole_photon_par = planck_h * lightspeed * N_a / λ_γ_PAR
    return par_d / energy_per_mole_photon_par
end
