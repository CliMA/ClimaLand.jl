using Test

import ClimaComms
ClimaComms.@import_required_backends
using ClimaCore
using ClimaUtilities.ClimaArtifacts
import Interpolations
import ClimaUtilities
import ClimaUtilities.Regridders: InterpolationsRegridder
import ClimaUtilities.ClimaArtifacts: @clima_artifact
using ClimaUtilities.TimeManager: ITime
using Dates
import ClimaParams as CP

using ClimaLand
import ClimaLand
import ClimaLand.Parameters as LP
const FT = Float64;
@testset "Spatially varying canopy parameters" begin

    regridder_type = :InterpolationsRegridder
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    )
    context = ClimaComms.context()
    ClimaComms.init(context)

    toml_dict = LP.create_toml_dict(FT)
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

    g1 = ClimaLand.Canopy.clm_medlyn_g1(
        surface_space;
        regridder_type = regridder_type,
        extrapolation_bc = extrapolation_bc,
    )
    @test axes(g1) == surface_space
    rooting_depth = ClimaLand.Canopy.clm_rooting_depth(
        surface_space;
        regridder_type = regridder_type,
        extrapolation_bc = extrapolation_bc,
    )
    @test axes(rooting_depth) == surface_space
    (; fractional_c3, Vcmax25) = ClimaLand.Canopy.clm_photosynthesis_parameters(
        surface_space;
        regridder_type = regridder_type,
        extrapolation_bc = extrapolation_bc,
    )
    @test axes(fractional_c3) == surface_space
    @test axes(Vcmax25) == surface_space
    (; Ω, G_Function, α_PAR_leaf, τ_PAR_leaf, α_NIR_leaf, τ_NIR_leaf) =
        ClimaLand.Canopy.clm_canopy_radiation_parameters(
            surface_space;
            regridder_type = regridder_type,
            extrapolation_bc = extrapolation_bc,
        )
    @test axes(Ω) == surface_space
    @test axes(G_Function.χl) == surface_space
    @test axes(α_PAR_leaf) == surface_space
    @test axes(α_NIR_leaf) == surface_space
    @test axes(τ_PAR_leaf) == surface_space
    @test axes(τ_NIR_leaf) == surface_space
end

@testset "Spatially varying canopy height" begin
    regridder_type = :InterpolationsRegridder
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    )
    context = ClimaComms.context()
    ClimaComms.init(context)

    toml_dict = LP.create_toml_dict(FT)
    radius = FT(6378.1e3)
    depth = FT(50)
    domain = ClimaLand.Domains.SphericalShell(;
        radius = radius,
        depth = depth,
        nelements = (101, 15),
        dz_tuple = FT.((10.0, 0.05)),
    )
    surface_space = domain.space.surface

    # Test clm_canopy_height function (reads raw CLM data)
    raw_height = ClimaLand.Canopy.clm_canopy_height(
        surface_space;
        regridder_type = regridder_type,
        extrapolation_bc = extrapolation_bc,
    )

    # Check that field is on the correct space
    @test axes(raw_height) == surface_space

    # Check that heights are positive
    @test all(Array(parent(raw_height)) .>= 0)

    # Check that some heights are non-zero (there should be vegetation somewhere)
    @test any(Array(parent(raw_height)) .> 0)

    # Check that maximum height is reasonable (should be < 50m based on CLM data)
    @test maximum(Array(parent(raw_height))) < 50.0
end


@testset "Climatological LAI" begin
    FT = Float32
    domain = ClimaLand.Domains.global_box_domain(
        FT;
        nelements = (180, 360, 5),
        mask_threshold = FT(0.99),
    )
    surface_space = domain.space.surface
    LAI = ClimaLand.Canopy.prescribed_climatological_lai_modis(surface_space)
    t1 = ITime(0, Second(1), DateTime(1975))
    tmp1 = ClimaCore.Fields.zeros(surface_space)
    tmp2 = ClimaCore.Fields.zeros(surface_space)
    evaluate!(tmp1, LAI, t1)
    t2 = ITime(0, Second(1), DateTime(2050))
    evaluate!(tmp2, LAI, t2)
    # checks that both evaluate without error even though beyond the bounds of the data
end

@testset "Land use maps" begin
    domain = ClimaLand.Domains.SphericalShell(;
        radius = FT(6378.1e3),
        depth = FT(50),
        nelements = (101, 15),
        dz_tuple = FT.((10.0, 0.05)),
    )
    surface_space = domain.space.surface
    crop_fraction = ClimaLand.Canopy.clm_crop_fraction(surface_space)
    @test axes(crop_fraction) == surface_space
    crop = Array(parent(crop_fraction))
    @test all(0 .<= crop .<= 1)
    @test maximum(crop) > 0.5

    # The irrigated crops are a part of the crops
    irrigated_fraction = ClimaLand.Canopy.clm_irrigated_fraction(surface_space)
    @test axes(irrigated_fraction) == surface_space
    irrigated_crop = Array(parent(irrigated_fraction))
    @test all(0 .<= irrigated_crop .<= crop)
    @test maximum(irrigated_crop) > 0.5

    # Irrigation in July, in m s^-1, negative into the land
    irrigation = ClimaLand.prescribed_irrigation_huang2018(surface_space)
    @test irrigation isa ClimaLand.PrescribedIrrigation{FT}
    july = ClimaCore.Fields.zeros(surface_space)
    evaluate!(
        july,
        irrigation.irrigation,
        ITime(0, Second(1), DateTime(2008, 7, 15)),
    )
    irrigated = Array(parent(july))
    @test all(isfinite, irrigated)
    @test all(irrigated .<= 0)
    # Up to about 4 mm per day
    @test -6e-8 < minimum(irrigated) < -3e-8

    land_use = ClimaLand.LandUse(surface_space, LP.create_toml_dict(FT))
    @test Array(parent(land_use.crop_fraction)) == crop
    @test land_use.irrigation isa ClimaLand.DemandIrrigation{FT}
    @test Array(parent(land_use.irrigation.irrigated_fraction)) ==
          irrigated_crop
    @test land_use.irrigation.scale == FT(1.5)
    @test land_use.irrigation.β_min == FT(0.01)
end

@testset "Map of the climate rooting depth" begin
    domain = ClimaLand.Domains.SphericalShell(;
        radius = FT(6378.1e3),
        depth = FT(50),
        nelements = (101, 15),
        dz_tuple = FT.((10.0, 0.05)),
    )
    surface_space = domain.space.surface
    toml_dict = LP.create_toml_dict(FT)
    depth = ClimaLand.Canopy.climate_rooting_depth_map(surface_space, toml_dict)
    @test axes(depth) == surface_space
    model = ClimaLand.Canopy.ClimateRootingDepth{FT}(toml_dict)
    values = Array(parent(depth))
    # the points without a state, the ocean among them, take the depth of their
    # climatological precipitation
    @test all(isfinite, values)
    @test all(model.D95_min / 3 .<= values .<= model.D95_max / 3)
    # roots go deep somewhere (savannas), and are shallow in the tundra
    @test maximum(values) > 1
    @test minimum(values) < FT(0.3)
end
