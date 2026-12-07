export LandUse

"""
    LandUse{C, I}

Present-day land use, fixed in time, for the default `LandModel`s (their `land_use`
keyword): the fraction of the land under crops, `crop_fraction`, and under irrigated
crops, `irrigated_fraction` (unitless, scalars or Fields), each `nothing` to leave it
out.

- Irrigated crops are not stressed by soil moisture. Irrigation, the transpiration the
  soil does not supply (`Canopy.PiecewiseMoistureStressModel`), reaches the soil
  surface like rain (`ground_irrigation`).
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
    ground_irrigation(p)

The irrigation (m s^-1, positive) of a land model with a canopy, from its cache `p`,
which reaches the soil surface like rain; `nothing` without irrigation.
"""
ground_irrigation(p) = get(p.canopy.soil_moisture_stress, :irrigation, nothing)

"""
    add_irrigation_influx(liquid_influx, irrigation)

The liquid water volume flux at the surface of the soil, `liquid_influx` (m s^-1,
negative downward), with the `irrigation` (m s^-1, positive) added.
"""
add_irrigation_influx(liquid_influx, ::Nothing) = liquid_influx
add_irrigation_influx(liquid_influx, irrigation) =
    @. lazy(liquid_influx - irrigation)

"""
    add_irrigation_infiltration_energy(
        infiltration_energy_flux,
        irrigation,
        p,
        liquid_influx,
        earth_param_set,
    )

The energy flux of the water infiltrating the soil (W m^-2), `infiltration_energy_flux`,
with that of the irrigation that infiltrates added: the irrigation infiltrates in the
same fraction as the rest of the liquid influx, `liquid_influx`, which includes it.
"""
add_irrigation_infiltration_energy(
    infiltration_energy_flux,
    ::Nothing,
    p,
    liquid_influx,
    earth_param_set,
) = infiltration_energy_flux
add_irrigation_infiltration_energy(
    infiltration_energy_flux,
    irrigation,
    p,
    liquid_influx,
    earth_param_set,
) = @. lazy(
    infiltration_energy_flux -
    Soil.compute_infiltration_fraction(p.soil.infiltration, liquid_influx) *
    irrigation_energy_flux(irrigation, p.drivers.T, earth_param_set),
)

"""
    irrigation_energy_flux(irrigation, T_air, earth_param_set)

The energy flux (W m^-2) of the irrigation, `irrigation` (m s^-1, positive), which
arrives at the air temperature `T_air` (K).
"""
irrigation_energy_flux(irrigation, T_air, earth_param_set) =
    irrigation *
    ClimaLand.Soil.volumetric_internal_energy_liq(T_air, earth_param_set)
