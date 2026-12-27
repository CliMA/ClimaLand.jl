# Subgrid topographic relief for `WuWuSnowCoverFractionModel`. Elevation
# statistics of 5' tiles are combined over the footprint of each target node.

"""
    TileGrid(weight, mean, variance)

Land elevation statistics on a regular global grid of `2ny × ny` tiles.
The matrices run east from 180°W and north from 90°S. Combining these three
moments preserves relief both within and between tiles.

# Fields
- `weight`: Land area in each tile, up to a common factor. Zero for ocean.
- `mean`, `variance`: Land elevation mean [m] and variance [m²].
- `nx`, `ny`: Number of tiles in longitude and latitude.
- `dl`: Tile width [degree].
- `cos_lon`, `sin_lon`, `cos_lat`, `sin_lat`: Values at tile centers.
- `sin_lat_edges`: Sine of latitude at the `ny + 1` tile edges.
"""
struct TileGrid
    weight::Matrix{Float64}
    mean::Matrix{Float64}
    variance::Matrix{Float64}
    nx::Int
    ny::Int
    dl::Float64
    cos_lon::Vector{Float64}
    sin_lon::Vector{Float64}
    cos_lat::Vector{Float64}
    sin_lat::Vector{Float64}
    sin_lat_edges::Vector{Float64}
end

function TileGrid(weight, mean, variance)
    nx, ny = size(weight)
    ny > 0 && nx == 2 * ny && size(mean) == size(variance) == (nx, ny) ||
        throw(DimensionMismatch("Expected three 2ny × ny topography grids"))
    dl = 180.0 / ny
    lon = [-180.0 + (i - 0.5) * dl for i in 1:nx]
    lat = [-90.0 + (j - 0.5) * dl for j in 1:ny]
    sin_lat_edges = [sind(-90.0 + (j - 1) * dl) for j in 1:(ny + 1)]
    return TileGrid(
        weight,
        mean,
        variance,
        nx,
        ny,
        dl,
        cosd.(lon),
        sind.(lon),
        cosd.(lat),
        sind.(lat),
        sin_lat_edges,
    )
end

"""
    _merge_moments(w0, μ0, m0, w, μ, σ²)

Merge a sample of weight `w > 0`, mean `μ`, and variance `σ²` into the running
weight `w0`, mean `μ0`, and weighted sum of squared deviations `m0`.
"""
@inline function _merge_moments(w0, μ0, m0, w, μ, σ²)
    w1 = w0 + w
    δ = μ - μ0
    return (w1, μ0 + (w / w1) * δ, m0 + w * σ² + (w * w0 / w1) * δ^2)
end

"""
    _tile_index(x, x_min, inv_dl, n)

Return the index of the tile that contains coordinate `x` [degree], among `n`
tiles of width `1 / inv_dl` that start at `x_min`.
"""
@inline _tile_index(x, x_min, inv_dl, n) =
    clamp(floor(Int, (x - x_min) * inv_dl) + 1, 1, n)

"""
    _topography_tiles(filepath)

Return the `TileGrid` of the land elevation statistics in the
`land_topography_statistics` file at `filepath`.
"""
function _topography_tiles(filepath)
    grid = NCDatasets.NCDataset(filepath) do ds
        for (axis, span) in (("lon", 360), ("lat", 180))
            values = ds[axis][:]
            n = length(values)
            centers = ((1:n) .- (n + 1) / 2) .* (span / n)
            values ≈ centers || error("Expected centered, ascending $axis")
        end
        TileGrid(
            ds["land_fraction"][:, :],
            ds["mean_elevation"][:, :],
            ds["elevation_variance"][:, :],
        )
    end
    # Convert land fraction to area up to a common longitude and radius factor.
    grid.weight .*= reshape(diff(grid.sin_lat_edges), 1, :)
    return grid
end

"""
    SphericalCap(lon, lat, radius)

Spherical cap of angular `radius` [degree] centered at (`lon`, `lat`) [degree].
It covers the tiles whose centers lie inside it.
"""
struct SphericalCap
    lon::Float64
    lat::Float64
    radius::Float64
    cos_radius::Float64
    cos_lat::Float64
    x::Float64
    y::Float64
    z::Float64
end

SphericalCap(lon, lat, radius) = SphericalCap(
    lon,
    lat,
    radius,
    cosd(radius),
    cosd(lat),
    cosd(lat) * cosd(lon),
    cosd(lat) * sind(lon),
    sind(lat),
)

"""
    LatLonBox(lon, lat, half_lon, half_lat)

Latitude-longitude box centered at (`lon`, `lat`) with half-widths `half_lon`
and `half_lat` [degree]. It covers the overlapping fraction of each tile.
"""
struct LatLonBox
    lon_min::Float64
    lon_max::Float64
    lat_min::Float64
    lat_max::Float64
    sin_lat_min::Float64
    sin_lat_max::Float64
end

function LatLonBox(lon, lat, half_lon, half_lat)
    lat_min = max(-90.0, lat - half_lat)
    lat_max = min(90.0, lat + half_lat)
    return LatLonBox(
        lon - half_lon,
        lon + half_lon,
        lat_min,
        lat_max,
        sind(lat_min),
        sind(lat_max),
    )
end

_center(cap::SphericalCap) = (cap.lon, cap.lat)
_center(box::LatLonBox) =
    ((box.lon_min + box.lon_max) / 2, (box.lat_min + box.lat_max) / 2)

_lat_bounds(cap::SphericalCap) = (cap.lat - cap.radius, cap.lat + cap.radius)
_lat_bounds(box::LatLonBox) = (box.lat_min, box.lat_max)

"""
    _lon_bounds(footprint, grid, j)

Return the longitudes [degree] between which `footprint` can cover tiles of row
`j`. They span at least 360° if it can cover all of them, and are reversed if it
covers none.
"""
@inline function _lon_bounds(cap::SphericalCap, grid, j)
    num = cap.cos_radius - grid.sin_lat[j] * cap.z
    den = grid.cos_lat[j] * cap.cos_lat
    half_lon = if den <= 1e-12 || num <= -den
        180.0
    elseif num > den
        return (cap.lon, cap.lon - 360.0)
    else
        acosd(num / den) + grid.dl
    end
    return (cap.lon - half_lon, cap.lon + half_lon)
end
@inline _lon_bounds(box::LatLonBox, grid, j) = (box.lon_min, box.lon_max)

"""
    _covered_fraction(footprint, grid, m, j)

Return the fraction of the tile in row `j` that `footprint` covers, where `m` is
the zero-based longitude index of the tile, not wrapped to the grid.
"""
@inline function _covered_fraction(cap::SphericalCap, grid, m, j)
    i = mod(m, grid.nx) + 1
    cos_distance =
        grid.cos_lat[j] * (grid.cos_lon[i] * cap.x + grid.sin_lon[i] * cap.y) +
        grid.sin_lat[j] * cap.z
    return ifelse(cos_distance >= cap.cos_radius, 1.0, 0.0)
end
@inline function _covered_fraction(box::LatLonBox, grid, m, j)
    (; dl, sin_lat_edges) = grid
    s0 = sin_lat_edges[j]
    s1 = sin_lat_edges[j + 1]
    lat_fraction =
        (min(s1, box.sin_lat_max) - max(s0, box.sin_lat_min)) / (s1 - s0)
    box.lon_max - box.lon_min >= 360.0 && return max(lat_fraction, 0.0)
    lon0 = -180.0 + m * dl
    lon_fraction = (min(lon0 + dl, box.lon_max) - max(lon0, box.lon_min)) / dl
    return max(lat_fraction, 0.0) * max(lon_fraction, 0.0)
end

"""
    _footprint_std(footprint, grid)

Combine the land elevation statistics of `grid` over `footprint` and return
its standard deviation [m]. Interpolating tile standard deviations misses
the variance of the tile means.
"""
function _footprint_std(footprint, grid)
    (; nx, ny, dl) = grid
    inv_dl = 1.0 / dl
    lat_min, lat_max = _lat_bounds(footprint)
    j0 = _tile_index(lat_min, -90.0, inv_dl, ny)
    j1 = clamp(ceil(Int, (lat_max + 90.0) * inv_dl), 1, ny)
    weight, mean, m2 = 0.0, 0.0, 0.0
    @inbounds for j in j0:j1
        lon_min, lon_max = _lon_bounds(footprint, grid, j)
        m0, m1 = if lon_max - lon_min >= 360.0
            (0, nx - 1)
        else
            (
                floor(Int, (lon_min + 180.0) * inv_dl),
                ceil(Int, (lon_max + 180.0) * inv_dl) - 1,
            )
        end
        for m in m0:m1
            i = mod(m, nx) + 1
            w = grid.weight[i, j]
            w > 0.0 || continue
            w *= _covered_fraction(footprint, grid, m, j)
            w > 0.0 || continue
            weight, mean, m2 = _merge_moments(
                weight,
                mean,
                m2,
                w,
                grid.mean[i, j],
                grid.variance[i, j],
            )
        end
    end
    weight > 0.0 && return sqrt(m2 / weight)
    # A cap smaller than a tile can miss every tile center. The variance of the
    # enclosing tile is 0 if that tile has no land.
    lon, lat = _center(footprint)
    i = _tile_index(mod(lon + 180.0, 360.0), 0.0, inv_dl, nx)
    j = _tile_index(lat, -90.0, inv_dl, ny)
    return sqrt(grid.variance[i, j])
end

"""
    subgrid_topographic_std(surface_space)

Return a `Field` with the standard deviation of land elevation [m] within the
grid cell around each node of `surface_space`.

`surface_space` must be a `SpectralElementSpace2D` with latitude-longitude
coordinates. The standard deviation is computed from the
`land_topography_statistics` artifact, which is based on 60-arcsecond
`ETOPO_2022` surface elevations, as

```math
\\sigma_{\\mathrm{topo}}^2 =
    \\frac{\\sum_k w_k [\\sigma_k^2 + (\\mu_k - \\bar\\mu)^2]}{\\sum_k w_k},
\\qquad
\\bar\\mu = \\frac{\\sum_k w_k \\mu_k}{\\sum_k w_k},
```

where ``w_k``, ``\\mu_k``, and ``\\sigma_k^2`` are the land area, mean, and
variance of elevation in 5-arcminute tiles. The sums run over the tiles within

- a spherical cap with the area of a grid cell, for `AbstractCubedSphere`
  meshes. A tile is included if its center lies in the cap. If the cap includes
  no tile with land, the variance is that of the tile enclosing the node.
- a latitude-longitude box with the size of a grid cell, for `RectilinearMesh`
  meshes, with tiles weighted by the fraction that overlaps the box.

The artifact excludes the ocean, Lake Baikal's bed, and most other lake beds
below sea level. Tiles without land have zero weight and zero variance.

Below the 5-arcminute (about 9 km) tile size, ``\\sigma_{\\mathrm{topo}}`` is that
of the enclosing tiles and does not decrease with grid spacing.

See also [`WuWuSnowCoverFractionModel`](@ref).
"""
function subgrid_topographic_std(surface_space)
    footprint = _topographic_footprint(surface_space)
    context = ClimaComms.context(surface_space)
    grid = _topography_tiles(
        ClimaLand.Artifacts.land_topography_statistics_file_path(; context),
    )
    return _relief_field(surface_space, grid, footprint)
end

function _relief_field(surface_space, grid, footprint)
    coords = ClimaCore.Fields.coordinate_field(surface_space)
    lons = Float64.(Array(parent(coords.long)))
    lats = Float64.(Array(parent(coords.lat)))
    FT = ClimaCore.Spaces.undertype(surface_space)
    arr = map(lons, lats) do lon, lat
        FT(_footprint_std(footprint(lon, lat), grid))
    end
    out = ClimaCore.Fields.zeros(surface_space)
    copyto!(parent(out), arr)
    return out
end

function _topographic_footprint(surface_space)
    mesh = ClimaCore.Spaces.topology(surface_space).mesh
    if mesh isa ClimaCore.Meshes.AbstractCubedSphere
        hscale = Float64(
            ClimaCore.Spaces.node_horizontal_length_scale(surface_space),
        )
        R = Float64(mesh.domain.radius)
        radius = acosd(max(1.0 - hscale^2 / (2.0 * pi * R^2), -1.0))
        return (lon, lat) -> SphericalCap(lon, lat, radius)
    elseif mesh isa ClimaCore.Meshes.RectilinearMesh
        i1 = mesh.intervalmesh1
        i2 = mesh.intervalmesh2
        dof = ClimaCore.Quadratures.unique_degrees_of_freedom(
            ClimaCore.Spaces.quadrature_style(surface_space),
        )
        half_width(interval_mesh) =
            0.5 * abs(
                Float64(
                    ClimaCore.Geometry.component(
                        interval_mesh.domain.coord_max,
                        1,
                    ) - ClimaCore.Geometry.component(
                        interval_mesh.domain.coord_min,
                        1,
                    ),
                ),
            ) / (ClimaCore.Meshes.nelements(interval_mesh) * dof)
        if i1.domain.coord_min isa ClimaCore.Geometry.LatPoint
            half_lat, half_lon = half_width(i1), half_width(i2)
        else
            half_lon, half_lat = half_width(i1), half_width(i2)
        end
        return (lon, lat) -> LatLonBox(lon, lat, half_lon, half_lat)
    else
        error(
            "Unsupported mesh type $(typeof(mesh)) for subgrid_topographic_std",
        )
    end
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
