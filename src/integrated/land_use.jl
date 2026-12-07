export LandUse

"""
    LandUse{C, I}

Present-day land use, fixed in time, for the default `LandModel`s (their `land_use`
keyword): the fraction of the land under crops, `crop_fraction`, and under irrigated
crops, `irrigated_fraction` (unitless, scalars or Fields), each `nothing` to leave it
out.

- Irrigated crops are not stressed by soil moisture, and irrigation supplies the
  transpiration the soil does not (`Canopy.PiecewiseMoistureStressModel`).
- With the optimal LAI model, the crops have the MODIS climatological LAI
  (`Canopy.CroplandLAI`). Prescribed LAI already includes the crops, so the crop
  fraction is not used with it.
"""
struct LandUse{C, I}
    "Fraction of the land under crops (unitless), or `nothing`"
    crop_fraction::C
    "Fraction of the land under irrigated crops (unitless), or `nothing`"
    irrigated_fraction::I
end

"""
    LandUse(
        surface_space;
        crop_fraction = Canopy.clm_crop_fraction(surface_space),
        irrigated_fraction = Canopy.clm_irrigated_fraction(surface_space),
    )

Land use on the `surface_space`, by default that of the CLM5 surface data for the year
2000.
"""
LandUse(
    surface_space;
    crop_fraction = Canopy.clm_crop_fraction(surface_space),
    irrigated_fraction = Canopy.clm_irrigated_fraction(surface_space),
) = LandUse(crop_fraction, irrigated_fraction)

"""
    land_use_irrigated_fraction(land_use)

The irrigated fraction of `land_use`, or `nothing` without land use.
"""
land_use_irrigated_fraction(::Nothing) = nothing
land_use_irrigated_fraction(land_use::LandUse) = land_use.irrigated_fraction

"""
    land_use_cropland(land_use, surface_space)

The `Canopy.CroplandLAI` of the crops of `land_use` on the `surface_space`, or
`nothing` without crops.
"""
land_use_cropland(::Nothing, surface_space) = nothing
land_use_cropland(land_use::LandUse, surface_space) =
    isnothing(land_use.crop_fraction) ? nothing :
    Canopy.CroplandLAI(surface_space; land_use.crop_fraction)

"""
    check_land_use(land_use, canopy)

Check that the `canopy` of a `LandModel` uses the `land_use` it is built with: its
irrigated fraction and, with an optimal LAI model, its crop fraction.
"""
check_land_use(::Nothing, canopy) = nothing
function check_land_use(land_use::LandUse, canopy)
    sms = canopy.soil_moisture_stress
    sms_fraction =
        sms isa Canopy.PiecewiseMoistureStressModel ? sms.irrigated_fraction :
        nothing
    if !(
        sms_fraction === land_use.irrigated_fraction &&
        uses_crop_fraction(canopy.biomass, land_use.crop_fraction)
    )
        error("The `canopy` does not use the `land_use` passed with it")
    end
    return nothing
end

"""
    uses_crop_fraction(biomass, crop_fraction)

Whether the `biomass` model uses the crop fraction `crop_fraction`: that of the cropland
of an optimal LAI model; any crop fraction for a prescribed LAI, which already includes
the crops.
"""
uses_crop_fraction(biomass, crop_fraction) = true
uses_crop_fraction(biomass::Canopy.ZhouOptimalLAIModel, crop_fraction) =
    isnothing(biomass.cropland) ? isnothing(crop_fraction) :
    biomass.cropland.crop_fraction === crop_fraction
uses_crop_fraction(biomass::Canopy.PrognosticCarbonModel, crop_fraction) =
    uses_crop_fraction(biomass.lai_model, crop_fraction)
