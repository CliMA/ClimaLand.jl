using ClimaComms
using ClimaCore
import Interpolations
import ClimaUtilities.Regridders: InterpolationsRegridder
import ClimaUtilities.SpaceVaryingInputs: SpaceVaryingInput
import ClimaUtilities.DataHandling
import ClimaUtilities.ClimaArtifacts: @clima_artifact
import ClimaLand: Artifacts

zeros_to_val(x, v) = x == 0 ? eltype(x)(v) : x
nans_to_val(x, val) = isnan(x) ? eltype(x)(val) : x
nans_to_one(x) = nans_to_val(x, 1)

"""
    env_canopy_radiation_parameters(
        surface_space;
        regridder_type = :InterpolationsRegridder,
        extrapolation_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
            Interpolations.Flat(),
        ),
        interpolation_method = Interpolations.Constant(),
    )

Reads the leaf albedos in the PAR and NIR bands used by the
`EnvBeerLambertModel` from the `leaf_optical_properties` artifact, and regrids
them to the `surface_space` of the simulation. Points without data take the
median of the map over land. Returns a NamedTuple of ClimaCore Fields,
`(; α_PAR_leaf, α_NIR_leaf)`.
"""
function env_canopy_radiation_parameters(
    surface_space;
    regridder_type = :InterpolationsRegridder,
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    ),
    interpolation_method = Interpolations.Constant(),
)
    context = ClimaComms.context(surface_space)
    artifact_path = ClimaLand.Artifacts.leaf_optical_properties_path(; context)
    α_PAR_leaf = SpaceVaryingInput(
        artifact_path,
        "par_albedo",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    α_PAR_leaf .= nans_to_val.(α_PAR_leaf, 0.063)# This is the median of the non NaN values over land

    α_NIR_leaf = SpaceVaryingInput(
        artifact_path,
        "nir_albedo",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    α_NIR_leaf .= nans_to_val.(α_NIR_leaf, 0.291)# This is the median of the non NaN values over land

    return (; α_PAR_leaf = α_PAR_leaf, α_NIR_leaf = α_NIR_leaf)
end

"""
    clm_canopy_radiation_parameters(
        surface_space;
        regridder_type = :InterpolationsRegridder,
        extrapolation_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
            Interpolations.Flat(),
        ),
        interpolation_method = Interpolations.Constant(),
        lowres = false
    )

Reads spatially varying parameters for the canopy radiative transfer schemes,
from NetCDF files based on CLM and MODIS data, and regrids them to the grid defined by the
`surface_space` of the Clima simulation. Returns a NamedTuple of ClimaCore
Fields.

In particular, this file returns a field for
- clumping index Ω
- albedo and transmissitivy in PAR and NIR bands
- leaf angle distribution G function parameter χl

The values correspond to the value of the dominant PFT at each point.

The NetCDF files are stored in ClimaArtifacts and more detail on their origin
is provided there. The keyword arguments `regridder_type`, `extrapolation_bc`, and
`regridder_kwargs`
affect the regridding by (1) changing how we interpolate to ClimaCore points which
are not in the data, and (2) changing how extrapolate to points beyond the range of the
data, and (3) changed the spatial interpolation method.

The keyword argument lowres is a flag that determines if the 0.9x1.25 or 0.125x0.125
resolution CLM data artifact is used.

By default nearest neighbor interpolation is used. This can be changed to linear by passing
`interpolation_method = Interpolations.Linear()`.
"""
function clm_canopy_radiation_parameters(
    surface_space;
    regridder_type = :InterpolationsRegridder,
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    ),
    interpolation_method = Interpolations.Constant(),
    lowres = false,
)
    context = ClimaComms.context(surface_space)
    clm_artifact_path = Artifacts.clm_data_folder_path(; context, lowres)
    # Foliage clumping index data derived from MODIS
    modis_ci_artifact_path = Artifacts.modis_ci_data_folder_path(; context)

    # TwoStreamModel parameters
    # Clumping index missing value is NaN - set to 1
    Ω = SpaceVaryingInput(
        joinpath(modis_ci_artifact_path, "He_et_al_2012_1x1.nc"),
        "ci",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
        file_reader_kwargs = (; preprocess_func = nans_to_one,),
    )

    # We run into a small issue where LAI may be nonzero where these plant properties from CLM
    # are not defined (set to zero)
    # Here we set them equal to temperature broadleaf deciduous BDT values from CLM5
    # Values over the ocean will still be zero

    χl = SpaceVaryingInput(
        joinpath(clm_artifact_path, "vegetation_properties_map.nc"),
        "xl",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    χl .= zeros_to_val.(χl, 0.25)
    G_Function = ClimaLand.Canopy.CLMGFunction.(χl)
    α_PAR_leaf = SpaceVaryingInput(
        joinpath(clm_artifact_path, "vegetation_properties_map.nc"),
        "rholvis",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    α_PAR_leaf .= zeros_to_val.(α_PAR_leaf, 0.1)

    τ_PAR_leaf = SpaceVaryingInput(
        joinpath(clm_artifact_path, "vegetation_properties_map.nc"),
        "taulvis",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    τ_PAR_leaf .= zeros_to_val.(τ_PAR_leaf, 0.05)
    α_NIR_leaf = SpaceVaryingInput(
        joinpath(clm_artifact_path, "vegetation_properties_map.nc"),
        "rholnir",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    α_NIR_leaf .= zeros_to_val.(α_NIR_leaf, 0.45)
    τ_NIR_leaf = SpaceVaryingInput(
        joinpath(clm_artifact_path, "vegetation_properties_map.nc"),
        "taulnir",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    τ_NIR_leaf .= zeros_to_val.(τ_NIR_leaf, 0.25)
    return (;
        Ω = Ω,
        G_Function = G_Function,
        α_PAR_leaf = α_PAR_leaf,
        τ_PAR_leaf = τ_PAR_leaf,
        α_NIR_leaf = α_NIR_leaf,
        τ_NIR_leaf = τ_NIR_leaf,
    )
end

"""
    clm_photosynthesis_parameters(
        surface_space;
        regridder_type = :InterpolationsRegridder,
        extrapolation_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
            Interpolations.Flat(),
        ),
        interpolation_method = Interpolations.Constant(),
        lowres = false,
    )

Reads spatially varying parameters for the canopy, from NetCDF files
based on CLM data, and regrids them to the grid defined by the
`surface_space` of the Clima simulation. Returns a NamedTuple of ClimaCore
Fields.

In particular, this file returns a field for
- C3 flag
- VCmax25

The values correspond to the value of the dominant PFT at each point.

The NetCDF files are stored in ClimaArtifacts and more detail on their origin
is provided there. The keyword arguments `regridder_type`, `extrapolation_bc`, and
`regridder_kwargs`
affect the regridding by (1) changing how we interpolate to ClimaCore points which
are not in the data, and (2) changing how extrapolate to points beyond the range of the
data, and (3) changed the spatial interpolation method.

The keyword argument lowres is a flag that determines if the 0.9x1.25 or 0.125x0.125
resolution CLM data artifact is used.

By default nearest neighbor interpolation is used. This can be changed to linear by passing
`interpolation_method = Interpolations.Linear()`.
"""
function clm_photosynthesis_parameters(
    surface_space;
    regridder_type = :InterpolationsRegridder,
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    ),
    interpolation_method = Interpolations.Constant(),
    lowres = false,
)
    context = ClimaComms.context(surface_space)
    clm_artifact_path = Artifacts.clm_data_folder_path(; context, lowres)
    # We run into a small issue where LAI may be nonzero where these plant properties from CLM
    # are not defined (set to zero)
    # Here we set Vcmax25 equal to the median value over land.
    # The missing value for fractional c3 is already 1 

    # vcmax is read in units of umol CO2/m^2/s and then converted to mol CO2/m^2/s
    Vcmax25 = SpaceVaryingInput(
        joinpath(clm_artifact_path, "vegetation_properties_map.nc"),
        "vcmx25",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
        file_reader_kwargs = (; preprocess_func = (data) -> data / 1_000_000,),
    )
    Vcmax25 .= zeros_to_val.(Vcmax25, 43 / 1_000_000) # 43 is the median in the nonzero values
    # photosynthesis mechanism is read as a proportion of c3 plants (0 to 1)
    # 1.0 indicates all c3 and 0.0 indicates all c4
    fractional_c3 = SpaceVaryingInput(
        joinpath(clm_artifact_path, "vegetation_properties_map.nc"),
        "c3_proportion",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    return (; fractional_c3 = fractional_c3, Vcmax25 = Vcmax25)
end


"""
    clm_rooting_depth(
        surface_space;
        regridder_type = :InterpolationsRegridder,
        extrapolation_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
            Interpolations.Flat(),
        ),
        interpolation_method = Interpolations.Constant(),
        lowres = false,
    )

Reads spatially varying rooting depth for the canopy, from a NetCDF file
based on CLM data, and regrids it to the grid defined by the
`surface_space` of the Clima simulation. Returns a NamedTuple of ClimaCore
Fields.

The values correspond to the value of the dominant PFT at each point.

The NetCDF files are stored in ClimaArtifacts and more detail on their origin
is provided there. The keyword arguments `regridder_type`, `extrapolation_bc`, and
`regridder_kwargs`
affect the regridding by (1) changing how we interpolate to ClimaCore points which
are not in the data, and (2) changing how extrapolate to points beyond the range of the
data, and (3) changed the spatial interpolation method.

The keyword argument lowres is a flag that determines if the 0.9x1.25 or 0.125x0.125
resolution CLM data artifact is used.

By default nearest neighbor interpolation is used. This can be changed to linear by passing
`interpolation_method = Interpolations.Linear()`.
"""
function clm_rooting_depth(
    surface_space;
    regridder_type = :InterpolationsRegridder,
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    ),
    interpolation_method = Interpolations.Constant(),
    lowres = false,
)
    context = ClimaComms.context(surface_space)
    clm_artifact_path = Artifacts.clm_data_folder_path(; context, lowres)
    # The missing value for fractional c3 is already something sensible
    rooting_depth = SpaceVaryingInput(
        joinpath(clm_artifact_path, "vegetation_properties_map.nc"),
        "rooting_depth",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    return rooting_depth
end

"""
    climate_rooting_depth_map(
        surface_space,
        toml_dict::CP.ParamDict;
        tree_share = clm_tree_share(surface_space),
        state_path = Artifacts.optimal_lai_state_path(; context),
        ic_path = Artifacts.optimal_lai_initial_conditions_path(; context),
    )

The rooting depth (m) of a `ClimateRootingDepth` with the parameters of `toml_dict`, in
equilibrium with the climate of the optimal-LAI state at `state_path`, on `surface_space`: a
fixed map of the depth that the optimal-LAI model computes as it runs, for a prescribed-LAI
canopy.

The climate is the mean over the monthly states of the file: the annual potential evaporation
`PET_annual`, the precipitation `precip_annual` and the dry-season deficit, `deficit_annual`
or else the 30-day deficit `max(PET_30d - water_30d, 0)` scaled to 365 days. Where the file
has no data, the precipitation is the climatological one of the file at `ic_path`, the
potential evaporation equals it and the deficit is zero, as in the initial conditions of a
`ClimateRootingDepth`. The D95 of trees and of grasses are the mean of `D95_tree` and
`D95_grass` where the file holds them, and elsewhere their values for that climate
(`growth_form_d95`, `storage_index`); `tree_share` (scalar or Field) weights them
(`rooting_depth_from_d95`).
"""
function climate_rooting_depth_map(
    surface_space,
    toml_dict::CP.ParamDict;
    tree_share = clm_tree_share(surface_space),
    state_path = Artifacts.optimal_lai_state_path(;
        context = ClimaComms.context(surface_space),
    ),
    ic_path = Artifacts.optimal_lai_initial_conditions_path(;
        context = ClimaComms.context(surface_space),
    ),
)
    FT = ClimaCore.Spaces.undertype(surface_space)
    model = ClimateRootingDepth{FT}(toml_dict)
    ρ_m_liq = LP.ρ_m_liq(LP.LandParameters(toml_dict))
    regridder_kwargs = (;
        extrapolation_bc = (Interpolations.Periodic(), Interpolations.Flat()),
        interpolation_method = Interpolations.Constant(),
    )
    precip = SpaceVaryingInput(
        ic_path,
        "precip_annual",
        surface_space;
        regridder_type = :InterpolationsRegridder,
        regridder_kwargs,
    )
    @. precip = ifelse(isnan(precip), zero(FT), precip)
    in_state = NCDatasets.NCDataset(ds -> collect(keys(ds)), state_path)
    state_mean(varnames...; compose_function = identity) =
        all(in(in_state), varnames) ?
        mean_state(
            state_path,
            collect(varnames),
            surface_space,
            regridder_kwargs;
            compose_function,
        ) : ClimaCore.Fields.zeros(surface_space) .+ FT(NaN)
    PET_annual = state_mean("PET_annual")
    @. PET_annual = ifelse(isnan(PET_annual), precip, PET_annual)
    precip_annual = state_mean("precip_annual")
    @. precip_annual = ifelse(isnan(precip_annual), precip, precip_annual)
    deficit = state_mean("deficit_annual")
    deficit_30d = state_mean(
        "PET_30d",
        "water_30d";
        compose_function = (PET, water) -> max.(PET .- water, 0),
    )
    @. deficit = ifelse(
        isnan(deficit),
        ifelse(
            isnan(deficit_30d),
            max(PET_annual - precip_annual, zero(FT)),
            deficit_30d * FT(365 / 30),
        ),
        deficit,
    )
    PET_a = @. lazy(PET_annual / ρ_m_liq)
    S = @. lazy(storage_index(PET_annual, precip_annual, deficit) / ρ_m_liq)
    (; a_tree, b_tree, a_grass, b_grass, S_half, D95_min) = model
    D95_tree = state_mean("D95_tree")
    @. D95_tree = ifelse(
        isnan(D95_tree),
        growth_form_d95(PET_a, S, a_tree, b_tree, S_half, D95_min),
        D95_tree,
    )
    D95_grass = state_mean("D95_grass")
    @. D95_grass = ifelse(
        isnan(D95_grass),
        growth_form_d95(PET_a, S, a_grass, b_grass, S_half, D95_min),
        D95_grass,
    )
    return @. rooting_depth_from_d95(D95_tree, D95_grass, tree_share, model)
end

"""
    mean_state(path, varnames, surface_space, regridder_kwargs; compose_function = identity)

The mean over the states of the NetCDF file at `path` of `compose_function` of the arrays of
its variables `varnames`, regridded to `surface_space`, NaN where the file has no data; the
only state of a file without time.
"""
function mean_state(
    path,
    varnames,
    surface_space,
    regridder_kwargs;
    compose_function = identity,
)
    data_handler = DataHandling.DataHandler(
        path,
        varnames,
        surface_space;
        regridder_type = :InterpolationsRegridder,
        regridder_kwargs,
        compose_function,
    )
    dates = DataHandling.available_dates(data_handler)
    isempty(dates) && return copy(DataHandling.regridded_snapshot(data_handler))
    total = ClimaCore.Fields.zeros(surface_space)
    for date in dates
        total .+= DataHandling.regridded_snapshot(data_handler, date)
    end
    return total ./ length(dates)
end


"""
    clm_medlyn_g1(
        surface_space;
        regridder_type = :InterpolationsRegridder,
        extrapolation_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
            Interpolations.Flat(),
        ),
        interpolation_method = Interpolations.Constant(),
        lowres = false,
    )

Reads spatially varying g1 for the canopy, from a NetCDF file
based on CLM data, and regrids it to the grid defined by the
`surface_space` of the Clima simulation. Returns a NamedTuple of ClimaCore
Fields.

The values correspond to the value of the dominant PFT at each point.

The NetCDF files are stored in ClimaArtifacts and more detail on their origin
is provided there. The keyword arguments `regridder_type`, `extrapolation_bc`, and
`regridder_kwargs`
affect the regridding by (1) changing how we interpolate to ClimaCore points which
are not in the data, and (2) changing how extrapolate to points beyond the range of the
data, and (3) changed the spatial interpolation method.

The keyword argument lowres is a flag that determines if the 0.9x1.25 or 0.125x0.125
resolution CLM data artifact is used.

By default nearest neighbor interpolation is used. This can be changed to linear by passing
`interpolation_method = Interpolations.Linear()`.
"""
function clm_medlyn_g1(
    surface_space;
    regridder_type = :InterpolationsRegridder,
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    ),
    interpolation_method = Interpolations.Constant(),
    lowres = false,
)
    context = ClimaComms.context(surface_space)
    clm_artifact_path = Artifacts.clm_data_folder_path(; context, lowres)
    # We run into a small issue where LAI may be nonzero where these plant properties from CLM
    # are not defined (set to zero)
    # Here we set g1 equal to the value for BDT: 4.45 sqrt(kPa)
    # g1 is read in units of sqrt(kPa) and then converted to sqrt(Pa)
    g1 = SpaceVaryingInput(
        joinpath(clm_artifact_path, "vegetation_properties_map.nc"),
        "medlynslope",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
        file_reader_kwargs = (; preprocess_func = (data) -> data * 10^(3 / 2),),
    )
    g1 .= zeros_to_val.(g1, 4.45 * 10^(3 / 2)) # 4.45 is BDT g1

    return g1
end

"""
    clm_canopy_height(
        surface_space;
        regridder_type = :InterpolationsRegridder,
        extrapolation_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
            Interpolations.Flat(),
        ),
        interpolation_method = Interpolations.Constant(),
        lowres = false,
    )

Read spatially-varying canopy height (m) data from CLM vegetation properties onto the `surface_space`.
"""
function clm_canopy_height(
    surface_space;
    regridder_type = :InterpolationsRegridder,
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    ),
    interpolation_method = Interpolations.Constant(),
    lowres = false,
)
    context = ClimaComms.context(surface_space)
    clm_artifact_path = Artifacts.clm_data_folder_path(; context, lowres)

    canopy_height = SpaceVaryingInput(
        joinpath(clm_artifact_path, "vegetation_properties_map.nc"),
        "z_top",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    return canopy_height
end

"""
    clm_tree_share(
        surface_space;
        regridder_type = :InterpolationsRegridder,
        extrapolation_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
            Interpolations.Flat(),
        ),
        interpolation_method = Interpolations.Constant(),
    )

Read the tree share of the natural vegetation in the CLM surface data (the cover of the
tree PFTs over that of all vegetated PFTs) onto the `surface_space`, zero where there is
no vegetation.
"""
function clm_tree_share(
    surface_space;
    regridder_type = :InterpolationsRegridder,
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    ),
    interpolation_method = Interpolations.Constant(),
)
    tree_share = SpaceVaryingInput(
        Artifacts.clm_tree_share_path(;
            context = ClimaComms.context(surface_space),
        ),
        "tree_share",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    @. tree_share = ifelse(isnan(tree_share), zero(tree_share), tree_share)
    return tree_share
end

"""
    clm_crop_fraction(
        surface_space;
        regridder_type = :InterpolationsRegridder,
        extrapolation_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
            Interpolations.Flat(),
        ),
        interpolation_method = Interpolations.Constant(),
    )

Read the fraction of the land under crops in the CLM5 surface data for the year 2000
onto the `surface_space`, zero over ocean.
"""
function clm_crop_fraction(
    surface_space;
    regridder_type = :InterpolationsRegridder,
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    ),
    interpolation_method = Interpolations.Constant(),
)
    crop_fraction = SpaceVaryingInput(
        Artifacts.clm_crop_fraction_path(;
            context = ClimaComms.context(surface_space),
        ),
        "crop_fraction",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    @. crop_fraction =
        ifelse(isnan(crop_fraction), zero(crop_fraction), crop_fraction)
    return crop_fraction
end

"""
    clm_irrigated_fraction(
        surface_space;
        regridder_type = :InterpolationsRegridder,
        extrapolation_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
            Interpolations.Flat(),
        ),
        interpolation_method = Interpolations.Constant(),
    )

Read the fraction of the land under irrigated crops in the CLM5 surface data for the
year 2000 onto the `surface_space`, zero over ocean.
"""
function clm_irrigated_fraction(
    surface_space;
    regridder_type = :InterpolationsRegridder,
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    ),
    interpolation_method = Interpolations.Constant(),
)
    irrigated_fraction = SpaceVaryingInput(
        Artifacts.clm_irrigated_fraction_path(;
            context = ClimaComms.context(surface_space),
        ),
        "irrigated_fraction",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    @. irrigated_fraction = ifelse(
        isnan(irrigated_fraction),
        zero(irrigated_fraction),
        irrigated_fraction,
    )
    return irrigated_fraction
end
