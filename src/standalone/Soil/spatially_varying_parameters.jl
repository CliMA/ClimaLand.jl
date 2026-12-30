using ClimaComms
using ClimaCore
using Interpolations
import NCDatasets
import ClimaUtilities.Regridders
import ClimaUtilities.SpaceVaryingInputs: SpaceVaryingInput
import ClimaUtilities.ClimaArtifacts: @clima_artifact

using ClimaLand
import ClimaLand: Artifacts

masked_to_value(field, mask, value) = mask == 1.0 ? field : eltype(field)(value)

"""
    _soil_albedo_land_mask(soil_path, names, imerg_path)

Select CLM pixels with less than 50% water by area in IMERG and finite
albedos in all maps in `names` for [`clm_soil_albedo_parameters`](@ref).
"""
function _soil_albedo_land_mask(soil_path, names, imerg_path)
    # IMERG repeats its periodic neighbors at both ends of the longitude axis.
    water_percent, imerg_lon, imerg_lat = NCDatasets.NCDataset(imerg_path) do ds
        ds["landseamask"][2:(end - 1), :], ds["lon"][2:(end - 1)], ds["lat"][:]
    end
    return NCDatasets.NCDataset(soil_path) do ds
        soil_axes = (ds["lon"][:], ds["lat"][:])
        regridder = Regridders.AreaWeightedRegridder(soil_axes)
        water_on_soil_grid =
            Regridders.regrid(regridder, water_percent, (imerg_lon, imerg_lat))
        is_land = water_on_soil_grid .< 50
        for name in names
            is_land .&= isfinite.(coalesce.(ds[name][:, :], NaN32))
        end
        return is_land
    end
end

"""
    clm_soil_albedo_parameters(surface_space; lowres = false,
                               extrapolation_bc = nothing,
                               interpolation_method = nothing,
                               regridder_type = ...) -> NamedTuple

Read the dry and wet soil albedos in the PAR and NIR bands from CLM.

By default, each node averages only pixels with less than 50% water by
area in IMERG and finite values in all four maps. This excludes ocean
and lake fill values even where the model and source masks differ. Points
and footprints with at most 0.01% valid land use the nearest valid pixel
in four-neighbor grid steps.

# Arguments
- `surface_space`: A surface or point space with geographic coordinates.

# Keyword Arguments
- `lowres = false`: Use the 0.125° maps. Set to `true` for 0.9° × 1.25°.
- `regridder_type`: Select the sampling method.
  - `:AreaWeightedRegridder` (default) averages over land. Passing
    interpolation options with this explicit choice raises `ArgumentError`.
  - `:InterpolationsRegridder` (default with interpolation options) and
    `nothing` (ClimaUtilities default) sample the unmasked maps.
- `extrapolation_bc = nothing`: For interpolation, the default is periodic
  longitude and flat latitude.
- `interpolation_method = nothing`: For interpolation, the default is
  `Interpolations.Constant()`.

# Returns
A `NamedTuple` of surface fields `PAR_albedo_wet`, `NIR_albedo_wet`,
`PAR_albedo_dry`, and `NIR_albedo_dry` [-]. Area averaging sets inactive
nodes to zero.

# Examples
```julia
import ClimaLand
site = ClimaLand.Domains.Point(; z_sfc = 0.0, longlat = (10.0, 23.0))
albedos = ClimaLand.Soil.clm_soil_albedo_parameters(site.space.surface)
```

See also [`ClimaLand.Soil.CLMTwoBandSoilAlbedo`](@ref).
"""
function clm_soil_albedo_parameters(
    surface_space;
    lowres = false,
    extrapolation_bc = nothing,
    interpolation_method = nothing,
    regridder_type = isnothing(extrapolation_bc) &&
                     isnothing(interpolation_method) ? :AreaWeightedRegridder :
                     :InterpolationsRegridder,
)
    context = ClimaComms.context(surface_space)
    soil_path = joinpath(
        Artifacts.clm_data_folder_path(; context, lowres),
        "soil_properties_map.nc",
    )
    names = (:PAR_albedo_wet, :NIR_albedo_wet, :PAR_albedo_dry, :NIR_albedo_dry)
    regridder_kwargs = if regridder_type === :AreaWeightedRegridder
        isnothing(extrapolation_bc) && isnothing(interpolation_method) ||
            throw(
                ArgumentError(
                    "Area averaging does not take interpolation options",
                ),
            )
        imerg_path = Artifacts.imerg_landsea_mask_path(; context)
        is_land = _soil_albedo_land_mask(soil_path, names, imerg_path)
        # Float32 coordinate roundoff can give a coastal node a sliver of
        # land. Below 0.01% coverage, the nearest land pixel sets the value.
        (; weights = is_land, fallback = :nearest, min_coverage = 1e-4)
    elseif regridder_type === :InterpolationsRegridder ||
           isnothing(regridder_type)
        global_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
            Interpolations.Flat(),
        )
        (;
            extrapolation_bc = something(extrapolation_bc, global_bc),
            interpolation_method = something(
                interpolation_method,
                Interpolations.Constant(),
            ),
        )
    else
        isnothing(extrapolation_bc) && isnothing(interpolation_method) ||
            throw(
                ArgumentError(
                    "Interpolation options require InterpolationsRegridder",
                ),
            )
        (;)
    end
    fields = map(names) do name
        SpaceVaryingInput(
            soil_path,
            String(name),
            surface_space;
            regridder_type,
            regridder_kwargs,
        )
    end
    return NamedTuple{names}(fields)
end

"""
    soil_vangenuchten_parameters(
        surface_space,
        subsurface_space,
        regridder_type = :InterpolationsRegridder,
        extrapolation_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
            Interpolations.Flat(),
        ),
       interpolation_method = Interpolations.Constant(),
    )

Reads spatially varying van Genuchten parameters for the soil model, from NetCDF files
based the van Genuchten data product from Gupta et al 2020,
 and regrids them to the grid defined by the
`subsurface_space` and `surface_space` of the Clima simulation, as appropriate.
Returns a NamedTuple of ClimaCore Fields.

In particular, this file returns a field for
- (α, n, m) (van Genuchten parameters)
- Ksat
- porosity
- residual water content

The NetCDF files are stored in ClimaArtifacts and more detail on their origin
is provided there. The keyword arguments `regridder_type`, `extrapolation_bc`, and
`interpolation_method`
affect the regridding by (1) changing how we interpolate to ClimaCore points which
are not in the data, and (2) changing how extrapolate to points beyond the range of the
data, and (3) changed the spatial interpolation method.

Since these parameters are read from discretized data sets,
they carry an inherent land/sea mask. This land/sea mask may not match the
underlying land sea mask of the simulation. While values over the ocean do
not matter, we need to ensure that values in the simulation are set to
something physical, even if they are not set in the data.
In the future, this should be handled by ClimaUtilities via extrapolation.
Here we set them manually.

Please note that the saved initial conditions are compatible with
the high resolution (0.1 degree) parameters. If you use the lowres option,
you may need to regenerate the spun-up initial conditions!
"""
function soil_vangenuchten_parameters(
    subsurface_space,
    FT;
    regridder_type = :InterpolationsRegridder,
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    ),
    interpolation_method = Interpolations.Constant(),
    lowres = false,
)
    context = ClimaComms.context(subsurface_space)
    soil_params_artifact_path =
        Artifacts.soil_params_artifact_folder_path(; context, lowres)
    file_tail = lowres ? "1x1x4" : "0.1x0.1x4"
    vg_α = SpaceVaryingInput(
        joinpath(
            soil_params_artifact_path,
            "vGalpha_map_gupta_etal2020_$(file_tail).nc",
        ),
        "α",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    vg_n = SpaceVaryingInput(
        joinpath(
            soil_params_artifact_path,
            "vGn_map_gupta_etal2020_$(file_tail).nc",
        ),
        "n",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    # The soil parameters may not have been defined on the same land
    # sea mask. Here we make sure that soil parameters over land,
    # but not set in the soil data, are set to something reasonable
    soil_params_mask = SpaceVaryingInput(
        joinpath(
            soil_params_artifact_path,
            "vGalpha_map_gupta_etal2020_$(file_tail).nc",
        ),
        "α",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
        file_reader_kwargs = (; preprocess_func = (data) -> data > 0,),
    )
    # If the parameter mask =  0, set to physical value
    # (equal to the mean where we have data; the mean of α is in log space)
    # This function in applied in **simulation mask** aware
    # manner.
    # That is, we replace values in the simulation, but without data, with the mean
    # over the data.
    masked_to_value(field, mask, value) =
        mask == 1.0 ? field : eltype(field)(value)

    μ = FT(0.22)
    vg_α .= masked_to_value.(vg_α, soil_params_mask, 10.0^μ)
    μ = FT(1.76)
    vg_n .= masked_to_value.(vg_n, soil_params_mask, μ)

    vg_fields_to_hcm_field(α::FT, n::FT) where {FT} =
        ClimaLand.Soil.vanGenuchten{FT}(; @NamedTuple{α::FT, n::FT}((α, n))...)
    hydrology_cm = vg_fields_to_hcm_field.(vg_α, vg_n)

    θ_r = SpaceVaryingInput(
        joinpath(
            soil_params_artifact_path,
            "residual_map_gupta_etal2020_$(file_tail).nc",
        ),
        "θ_r",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )

    ν = SpaceVaryingInput(
        joinpath(
            soil_params_artifact_path,
            "porosity_map_gupta_etal2020_$(file_tail).nc",
        ),
        "ν",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    K_sat = SpaceVaryingInput(
        joinpath(
            soil_params_artifact_path,
            "ksat_map_gupta_etal2020_$(file_tail).nc",
        ),
        "Ksat",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )

    # Set missing values to the mean. For Ksat, we use the mean in log space.
    μ = FT(-5.08)
    K_sat .= masked_to_value.(K_sat, soil_params_mask, 10.0^μ)
    # Physical floor (m/s), below every value in the K_sat maps; independent of FT
    K_sat .= max.(K_sat, FT(1e-8))

    ν .= masked_to_value.(ν, soil_params_mask, 0.47)

    θ_r .= masked_to_value.(θ_r, soil_params_mask, 0.09)

    return (; ν = ν, hydrology_cm = hydrology_cm, K_sat = K_sat, θ_r = θ_r)
end

"""
    rosetta_soil_vangenuchten_parameters(
        surface_space,
        subsurface_space,
        regridder_type = :InterpolationsRegridder,
        extrapolation_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
            Interpolations.Flat(),
        ),
       interpolation_method = Interpolations.Constant(),
    )

Reads spatially varying van Genuchten parameters for the soil model, from NetCDF files
based the van Genuchten data product from Montzka, C et al. (2017)
 and regrids them to the grid defined by the
`subsurface_space` and `surface_space` of the Clima simulation, as appropriate.
Returns a NamedTuple of ClimaCore Fields.

In particular, this file returns a field for
- (α, n, m) (van Genuchten parameters)
- Ksat
- porosity
- residual water content

Please see the docstring for `soil_vangenuchten_parameters` for more
details.

Note that saved initial conditions are parameter dependent.
"""
function rosetta_soil_vangenuchten_parameters(
    subsurface_space,
    FT;
    regridder_type = :InterpolationsRegridder,
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    ),
    interpolation_method = Interpolations.Constant(),
)
    context = ClimaComms.context(subsurface_space)
    soil_params_artifact_path =
        Artifacts.rosetta_soil_params_artifact_path(; context)
    vg_α = SpaceVaryingInput(
        soil_params_artifact_path,
        "vg_α",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    vg_n = SpaceVaryingInput(
        soil_params_artifact_path,
        "vg_n",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    masked_to_value(field, value) = field == 0.0 ? eltype(field)(value) : field

    μ = FT(0.14)
    vg_α .= masked_to_value.(vg_α, 10.0^μ)
    μ = FT(1.52)
    vg_n .= masked_to_value.(vg_n, μ)

    vg_fields_to_hcm_field(α::FT, n::FT) where {FT} =
        ClimaLand.Soil.vanGenuchten{FT}(; @NamedTuple{α::FT, n::FT}((α, n))...)
    hydrology_cm = vg_fields_to_hcm_field.(vg_α, vg_n)

    θ_r = SpaceVaryingInput(
        soil_params_artifact_path,
        "θ_r",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )

    ν = SpaceVaryingInput(
        soil_params_artifact_path,
        "ν",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    K_sat = SpaceVaryingInput(
        soil_params_artifact_path,
        "Ksat",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )

    # Set missing values to the mean. For Ksat, we use the mean in log space.
    μ = FT(-5.4)
    K_sat .= masked_to_value.(K_sat, 10.0^μ)
    # Physical floor (m/s), below every value in the K_sat maps; independent of FT
    K_sat .= max.(K_sat, FT(1e-8))
    K_sat .= min.(K_sat, FT(5e-5))

    ν .= masked_to_value.(ν, 0.44)

    θ_r .= masked_to_value.(θ_r, 0.07)

    return (; ν = ν, hydrology_cm = hydrology_cm, K_sat = K_sat, θ_r = θ_r)
end



"""
    soil_composition_parameters(
        surface_space,
        subsurface_space,
        regridder_type = :InterpolationsRegridder,
        extrapolation_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
            Interpolations.Flat(),
        ),
        interpolation_method = Interpolations.Constant(),
        path = Artifacts.soil_grids_params_artifact_path(;
                                                                   lowres = true,
                                                                   ClimaComms.context(subsurface_space),
                                                                   )
    )

Reads spatially varying parameters for the soil model, from NetCDF files
based on SoilGrids,
 and regrids them to the grid defined by the
`subsurface_space` and `surface_space` of the Clima simulation, as appropriate.
Returns a NamedTuple of ClimaCore Fields.

In particular, this file returns a field for
- various texture variables: volumetric fractions of organic matter, coarse fragments, and quartz.

The NetCDF files are stored in ClimaArtifacts and more detail on their origin
is provided there. The keyword arguments `regridder_type`, `extrapolation_bc`, and
`interpolation_method`
affect the regridding by (1) changing how we interpolate to ClimaCore points which
are not in the data, and (2) changing how extrapolate to points beyond the range of the
data, and (3) changed the spatial interpolation method.

Any `path` can be provided, but this assumes that the parameters are stored under the names
`nu_ss_om`, `nu_ss_sand`, and `nu_ss_cf`.
"""
function soil_composition_parameters(
    subsurface_space,
    FT;
    regridder_type = :InterpolationsRegridder,
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    ),
    interpolation_method = Interpolations.Constant(),
    path = Artifacts.soil_grids_params_artifact_path(;
        lowres = true,
        context = ClimaComms.context(subsurface_space),
    ),
)
    ν_ss_om = SpaceVaryingInput(
        path,
        "nu_ss_om",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )

    ν_ss_quartz = SpaceVaryingInput(
        path,
        "nu_ss_sand",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )

    ν_ss_gravel = SpaceVaryingInput(
        path,
        "nu_ss_cf",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    # we require that the sum of these be less than 1 and equal to or bigger than zero.
    # The input should satisfy this almost exactly, but the regridded values may not (if linear
    # interpolation is used).
    # Values of zero are OK here, so we dont need to apply any masking
    # if sum > 1, normalize by sum, else "normalize" by 1 (i.e., do not normalize)
    texture_norm = @. max(ν_ss_gravel + ν_ss_quartz + ν_ss_om, 1)
    @. ν_ss_gravel = ν_ss_gravel / texture_norm
    @. ν_ss_om = ν_ss_om / texture_norm
    @. ν_ss_quartz = ν_ss_quartz / texture_norm

    return (;
        ν_ss_om = ν_ss_om,
        ν_ss_quartz = ν_ss_quartz,
        ν_ss_gravel = ν_ss_gravel,
    )
end

"""
    topmodel_fmax(
        surface_space,
        FT;
        regridder_type = :InterpolationsRegridder,
        extrapolation_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
            Interpolations.Flat(),
        ),
        interpolation_method = Interpolations.Constant(),
    )

Returns the spatially varying parameter `fmax` of the TOPMODEL
parameterization; this is read from a nc file and then regridded
to the simulation grid.

The TOPMODEL data have their own land mask, which differs from the model's at
coasts. Points outside it, and points where the data give `fmax = 0`, get 0.39,
the mean `fmax` of the data. With `fmax = 0` a saturated column has no
saturation-excess runoff.

The keyword arguments `regridder_type`, `extrapolation_bc`, and
`interpolation_method`
affect the regridding by (1) changing how we interpolate to ClimaCore points which
are not in the data, and (2) changing how extrapolate to points beyond the range of the
data, and (3) changed the spatial interpolation method.
"""
function topmodel_fmax(
    surface_space,
    FT;
    regridder_type = :InterpolationsRegridder,
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    ),
    interpolation_method = Interpolations.Constant(),
)
    # Read in f_max data and topmodel data land sea mask
    infile_path = Artifacts.topmodel_data_path()
    f_max =
        SpaceVaryingInput(infile_path, "fmax", surface_space; regridder_type)
    topmodel_params_mask = SpaceVaryingInput(
        infile_path,
        "landsea_mask",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    # The mean fmax of the data; a reduction over the field would also add up
    # the points under the simulation's land mask
    @. f_max =
        ifelse((topmodel_params_mask == 1) & (f_max > 0), f_max, FT(0.39))
    return f_max
end
