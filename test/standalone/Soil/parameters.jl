using Test

import ClimaComms
ClimaComms.@import_required_backends
using ClimaCore
using ClimaUtilities.ClimaArtifacts
import Interpolations
import NCDatasets
import ClimaUtilities
import ClimaUtilities.Regridders: InterpolationsRegridder
import ClimaUtilities.ClimaArtifacts: @clima_artifact
import ClimaParams as CP

using ClimaLand
import ClimaLand
import ClimaLand.Parameters as LP
const context = ClimaComms.context()
ClimaComms.init(context)

@testset "IMERG water threshold and shared soil albedo mask" begin
    mktempdir() do dir
        imerg_path = joinpath(dir, "imerg.nc")
        soil_path = joinpath(dir, "soil.nc")
        dims = ("lon", "lat")
        lat = [-45.0, 45.0]
        # Two IMERG pixels per soil pixel, plus periodic neighbors at both ends.
        NCDatasets.NCDataset(imerg_path, "c") do ds
            lon = collect(-22.5:45.0:382.5)
            water = repeat([0, 0, 98, 0, 100, 100, 100, 0, 0, 0], 1, 2)
            NCDatasets.defVar(ds, "lon", lon, ("lon",))
            NCDatasets.defVar(ds, "lat", lat, ("lat",))
            NCDatasets.defVar(ds, "landseamask", water, dims)
        end
        names =
            (:PAR_albedo_wet, :NIR_albedo_wet, :PAR_albedo_dry, :NIR_albedo_dry)
        NCDatasets.NCDataset(soil_path, "c") do ds
            NCDatasets.defVar(ds, "lon", collect(45.0:90.0:315.0), ("lon",))
            NCDatasets.defVar(ds, "lat", lat, ("lat",))
            for name in names
                albedo = fill(0.2, 4, 2)
                name === :NIR_albedo_dry && (albedo[4, 2] = NaN)
                NCDatasets.defVar(ds, String(name), albedo, dims)
            end
        end
        mask =
            ClimaLand.Soil._soil_albedo_land_mask(soil_path, names, imerg_path)
        @test mask[:, 1] == [true, false, false, true]
        @test mask[:, 2] == [true, false, false, false]
    end
end

@testset "CLM soil albedos over land ($FT)" for FT in (Float32, Float64)
    read_albedos = ClimaLand.Soil.clm_soil_albedo_parameters
    caspian = (FT(50), FT(41))
    sahara = (FT(10), FT(23))
    site = ClimaLand.Domains.Point(; z_sfc = FT(0), longlat = caspian)
    ensemble = ClimaLand.Domains.ColumnEnsemble(;
        zlim = (FT(-1), FT(0)),
        nelements = 2,
        longlat = [caspian, sahara],
    )
    space = site.space.surface
    albedos = read_albedos(space; lowres = true)
    sites = read_albedos(ensemble.space.surface; lowres = true)
    for (α, α_sites) in zip(albedos, sites)
        @test eltype(α) == eltype(α_sites) == FT
        @test axes(α) == space
        @test axes(α_sites) == ensemble.space.surface
        @test only(Array(parent(α))) == first(Array(parent(α_sites)))
    end
    @test all(
        Array(parent(sites.PAR_albedo_dry)) .>
        Array(parent(sites.PAR_albedo_wet)),
    )

    # At this Caspian pixel, land and water fill albedos differ.
    unmasked = read_albedos(
        space;
        lowres = true,
        regridder_type = :InterpolationsRegridder,
    )
    @test only(Array(parent(albedos.PAR_albedo_dry))) == FT(0.14f0)
    @test only(Array(parent(unmasked.PAR_albedo_dry))) == FT(0.25f0)
    default_unmasked =
        read_albedos(space; lowres = true, regridder_type = nothing)
    @test only(Array(parent(default_unmasked.PAR_albedo_dry))) == FT(0.25f0)
    @test_throws ArgumentError read_albedos(
        space;
        regridder_type = :AreaWeightedRegridder,
        interpolation_method = Interpolations.Linear(),
    )

    box = ClimaLand.Domains.global_box_domain(
        FT;
        nelements = (36, 72, 4),
        npolynomial = 0,
        depth = 4.0,
        mask_threshold = 0.99f0,
    )
    sphere = ClimaLand.Domains.SphericalSurface(;
        radius = FT(6.378e6),
        nelements = 3,
    )
    spherical = read_albedos(sphere.space.surface; lowres = true)
    @test all(α -> all(0 .< Array(parent(α)) .< 1), spherical)
    maps = read_albedos(box.space.surface)
    mask = ClimaCore.Spaces.get_mask(box.space.surface)
    active = Array(parent(mask.is_active))
    @test ClimaComms.allreduce(context, any(active), |)
    @test ClimaComms.allreduce(context, any(.!active), |)
    for field in maps
        values = Array(parent(field))
        @test all(0 .< values[active] .< 1)
        @test all(iszero, values[.!active])
    end
end

const FT = Float64

@testset "Explicit CLM interpolation options select unmasked maps" begin
    box = ClimaLand.Domains.global_box_domain(
        FT;
        apply_mask = false,
        nelements = (18, 36, 4),
        depth = 4.0,
    )
    space = box.space.surface
    path = joinpath(
        ClimaLand.Artifacts.clm_data_folder_path(; context, lowres = true),
        "soil_properties_map.nc",
    )
    read_albedos = ClimaLand.Soil.clm_soil_albedo_parameters
    for options in (
        (; interpolation_method = Interpolations.Linear()),
        (; extrapolation_bc = (Interpolations.Flat(), Interpolations.Flat())),
    )
        expected = ClimaUtilities.SpaceVaryingInputs.SpaceVaryingInput(
            path,
            "PAR_albedo_dry",
            space;
            regridder_type = :InterpolationsRegridder,
            regridder_kwargs = (;
                extrapolation_bc = (
                    Interpolations.Periodic(),
                    Interpolations.Flat(),
                    Interpolations.Flat(),
                ),
                interpolation_method = Interpolations.Constant(),
                options...,
            ),
        )
        maps = read_albedos(space; lowres = true, options...)
        @test Array(parent(maps.PAR_albedo_dry)) == Array(parent(expected))
    end
end

@testset "Spatially varying soil parameters" begin
    regridder_type = :InterpolationsRegridder
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    )

    radius = FT(6378.1e3)
    depth = FT(50)
    domain = ClimaLand.Domains.SphericalShell(;
        radius = radius,
        depth = depth,
        nelements = (101, 15),
        dz_tuple = FT.((10.0, 0.05)),
    )
    surface_space = domain.space.surface
    subsurface_space = domain.space.subsurface
    soil_albedo_params = ClimaLand.Soil.clm_soil_albedo_parameters(
        surface_space;
        regridder_type = regridder_type,
        extrapolation_bc = extrapolation_bc,
    )
    composition_params = ClimaLand.Soil.soil_composition_parameters(
        subsurface_space,
        FT;
        regridder_type = regridder_type,
        extrapolation_bc = extrapolation_bc,
    )
    vg_params = ClimaLand.Soil.soil_vangenuchten_parameters(
        subsurface_space,
        FT;
        regridder_type = regridder_type,
        extrapolation_bc = extrapolation_bc,
    )
    for p in soil_albedo_params
        @test axes(p) == surface_space
    end
    for p in [composition_params..., vg_params...]
        @test axes(p) == subsurface_space
    end

    hcm = vg_params.hydrology_cm
    @test eltype(hcm) == ClimaLand.Soil.vanGenuchten{FT}

    # Points outside the TOPMODEL data's own land mask must not get f_max = 0
    f_max = ClimaLand.Soil.topmodel_fmax(surface_space, FT)
    @test axes(f_max) == surface_space
    @test all(x -> 0 < x <= 1, Array(parent(f_max)))
end

# this tests if the upstream ClimaArtifacts generation for the low res (1 deg x 1 deg)
# van Genuchten param maps is creating depth-varying maps as expected
@testset "Depth varying van Genuchten parameters" begin
    regridder_type = :InterpolationsRegridder
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    )

    # construct a column domain at the US-Ha1 and check that the vG params are depth varying
    domain = ClimaLand.Domains.Column(;
        zlim = (FT(-1.0), FT(0.0)),
        nelements = 10,
        dz_tuple = (FT(0.2), FT(0.05)),
        longlat = (FT(-72.1715), FT(42.5378)),
    )

    vg_params = ClimaLand.Soil.soil_vangenuchten_parameters(
        domain.space.subsurface,
        FT;
        regridder_type = regridder_type,
        extrapolation_bc = extrapolation_bc,
    )

    # check that vG params are not all the same
    for p in vg_params
        # the first axis of `parent(p)` is the vertical; compare each level
        # against the first
        vals = parent(p)
        @test size(vals, 1) > 1 && any(vals .!= selectdim(vals, 1, 1:1))
    end
end

@testset "Scalar Parameters" begin
    toml_dict = LP.create_toml_dict(FT)
    ν = FT(0.495)
    K_sat = FT(0.0443 / 3600 / 100) # m/s
    S_s = FT(1e-3) #inverse meters
    vg_n = FT(2.0)
    vg_α = FT(2.6) # inverse meters
    vg_m = FT(1) - FT(1) / vg_n
    hcm = ClimaLand.Soil.vanGenuchten{FT}(; α = vg_α, n = vg_n)
    θ_r = FT(0.1)
    S_c = hcm.S_c

    ν_ss_om = FT(0.0)
    ν_ss_quartz = FT(1.0)
    ν_ss_gravel = FT(0.0)

    overwritten_params = ClimaLand.Soil.EnergyHydrologyParameters(
        toml_dict;
        ν,
        ν_ss_om,
        ν_ss_quartz,
        ν_ss_gravel,
        hydrology_cm = hcm,
        K_sat,
        S_s,
        θ_r,
        emissivity = FT(0.8),
        z_0m = FT(0.1),
        z_0b = FT(0.1),
    )
    @test overwritten_params.emissivity == FT(0.8)
    @test overwritten_params.z_0m == FT(0.1)
    @test overwritten_params.z_0b == FT(0.1)

end
