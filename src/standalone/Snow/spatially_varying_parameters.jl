"""
    subgrid_topographic_std(surface_space)

Compute the standard deviation of land elevation around each surface node.

The `land_topography_statistics` artifact summarizes 60-arcsecond
`ETOPO_2022` surface elevations. The regridder
`ClimaUtilities.Regridders.AreaWeightedRegridder` combines these statistics
by the law of total variance:

```math
\\sigma_{\\mathrm{topo}}^2 =
    \\frac{\\sum_k w_k [\\sigma_k^2 + (\\mu_k - \\bar\\mu)^2]}{\\sum_k w_k},
\\qquad
\\bar\\mu = \\frac{\\sum_k w_k \\mu_k}{\\sum_k w_k},
```

where ``w_k``, ``\\mu_k``, and ``\\sigma_k^2`` are the land area, mean, and
variance of elevation in 5-arcminute tiles. The sums run over the tiles within

- a spherical cap with the area of a grid cell, for `AbstractCubedSphere`
  meshes. Each tile row whose center latitude lies in the cap is weighted by
  its longitude overlap with the cap. If the cap includes no tile with land,
  the variance is that of the tile enclosing the node.
- a latitude-longitude box with the size of a grid cell, for `RectilinearMesh`
  meshes, with tiles weighted by the fraction that overlaps the box.

The artifact excludes the ocean, Lake Baikal's bed, and most other lake beds
below sea level. Tiles without land have zero weight and zero variance.

Refining the grid below the 5-arcminute (about 9 km) tile size does not
resolve relief within a tile. A footprint inside a single tile retains
the standard deviation of that tile.

# Arguments
- `surface_space`: A `ClimaCore.Spaces.SpectralElementSpace2D` with latitude
  and longitude coordinates [degrees].

# Returns
A surface field of elevation standard deviations [m]. Inactive nodes are
zero. At or below the regridder's default land fraction threshold (`1e-12`),
the enclosing tile supplies the standard deviation, zero for ocean tiles.

# Examples
```julia
import ClimaLand
domain = ClimaLand.Domains.SphericalSurface(; radius = 6.378e6, nelements = 3)
relief = ClimaLand.Snow.subgrid_topographic_std(domain.space.surface)
```

See also [`WuWuSnowCoverFractionModel`](@ref).
"""
function subgrid_topographic_std(
    surface_space::ClimaCore.Spaces.SpectralElementSpace2D,
)
    context = ClimaComms.context(surface_space)
    path = ClimaLand.Artifacts.land_topography_statistics_file_path(; context)
    return _subgrid_topographic_std(surface_space, path)
end

# The file-based helper lets tests exercise the same NetCDF-to-field path.
function _subgrid_topographic_std(surface_space, path)
    return SpaceVaryingInput(
        path,
        ["mean_elevation", "elevation_variance", "land_fraction"],
        surface_space;
        regridder_type = :AreaWeightedRegridder,
        regridder_kwargs = (; statistic = :std, fallback = :center),
        compose_function = (values, variances, weights) ->
            (; values, variances, weights),
    )
end

function _default_subgrid_topo_std(surface_space, ::Type{FT}) where {FT}
    if !(surface_space isa ClimaCore.Spaces.SpectralElementSpace2D)
        return zero(FT)
    end
    coords = ClimaCore.Fields.coordinate_field(surface_space)
    CT = eltype(coords)
    if !(
        CT <: Union{
            ClimaCore.Geometry.LatLongPoint,
            ClimaCore.Geometry.LatLongZPoint,
        }
    )
        return zero(FT)
    end
    return subgrid_topographic_std(surface_space)
end
