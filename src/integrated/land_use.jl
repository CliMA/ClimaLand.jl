export LandUse, prescribed_irrigation_huang2018

"""
    LandUse{C, I}

Present-day land use, fixed in time, for the default `LandModel`s (their `land_use`
keyword): the fraction of the land under crops, `crop_fraction` (unitless, a scalar or
Field), and the irrigation, `irrigation` (a `PrescribedIrrigation`), each `nothing` to
leave it out.

- Irrigation is a driver of the `LandModel`, which adds it to the water reaching the soil
  surface like rain, except on lakes (`ground_irrigation`). The vegetation feels it only
  through the soil moisture.
- With the optimal LAI model, the crops have the MODIS climatological LAI
  (`Canopy.CroplandLAI`). Prescribed LAI already includes the crops, so the crop
  fraction is not used with it.
"""
struct LandUse{C, I}
    "Fraction of the land under crops (unitless), or `nothing`"
    crop_fraction::C
    "Irrigation, a `PrescribedIrrigation`, or `nothing`"
    irrigation::I
end

"""
    LandUse(
        surface_space;
        crop_fraction = Canopy.clm_crop_fraction(surface_space),
        irrigation = prescribed_irrigation_huang2018(surface_space),
    )

Land use on the `surface_space`, by default the crop fraction of the CLM5 surface data for
the year 2000 and the irrigation of Huang et al. (2018) for 2001–2010.
"""
LandUse(
    surface_space;
    crop_fraction = Canopy.clm_crop_fraction(surface_space),
    irrigation = prescribed_irrigation_huang2018(surface_space),
) = LandUse(crop_fraction, irrigation)

"""
    prescribed_irrigation_huang2018(
        surface_space;
        varname = "consumption",
        time_interpolation_method = LinearInterpolation(
            PeriodicCalendar(Year(1), DateTime(2000)),
        ),
        regridder_type = :InterpolationsRegridder,
        interpolation_method = Interpolations.Linear(),
        context = ClimaComms.context(surface_space),
    )

The irrigation (`PrescribedIrrigation`) on the `surface_space` from the monthly
climatology over 2001–2010 of the irrigation water consumption of Huang et al. (2018), the
mean of four global hydrological models, repeated every year; zero where there are no
data. The consumption is the part of the water taken for irrigation that evaporates; the
rest returns to rivers and aquifers, which the land model does not have.
`varname = "withdrawal"` gives instead all the water taken.

Huang, Z., et al. (2018). Reconstruction of global gridded monthly sectoral water
withdrawals for 1971–2010 and analysis of their spatiotemporal patterns. Hydrology and
Earth System Sciences, 22, 2117–2133. https://doi.org/10.5194/hess-22-2117-2018
"""
function prescribed_irrigation_huang2018(
    surface_space;
    varname = "consumption",
    time_interpolation_method = LinearInterpolation(
        PeriodicCalendar(Year(1), DateTime(2000)),
    ),
    regridder_type = :InterpolationsRegridder,
    interpolation_method = Interpolations.Linear(),
    context = ClimaComms.context(surface_space),
)
    FT = Spaces.undertype(surface_space)
    path = Artifacts.huang2018_irrigation_path(; context)
    # From mm day^-1 into the land to m s^-1, negative into the land
    to_flux(x) = isnan(x) ? zero(x) : -x * oftype(x, 1e-3 / 86400)
    irrigation = TimeVaryingInput(
        path,
        varname,
        surface_space;
        regridder_type,
        regridder_kwargs = (; interpolation_method),
        file_reader_kwargs = (; preprocess_func = to_flux),
        method = time_interpolation_method,
    )
    return PrescribedIrrigation{FT}(irrigation)
end

"""
    land_use_irrigation(land_use)

The irrigation of `land_use`, or `nothing` without land use.
"""
land_use_irrigation(::Nothing) = nothing
land_use_irrigation(land_use::LandUse) = land_use.irrigation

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
    irrigation_drivers(irrigation)

The drivers of the `irrigation` of a land model: a tuple of it, or an empty tuple for
`nothing`.
"""
irrigation_drivers(::Nothing) = ()
irrigation_drivers(irrigation) = (irrigation,)

"""
    ground_irrigation(p)

The irrigation (m s^-1, negative into the land) that reaches the soil surface of a land
model, like rain, from the drivers and the lake fraction in its cache `p`: lakes get no
irrigation. `nothing` without irrigation.
"""
ground_irrigation(p) =
    ground_irrigation(get(p.drivers, :irrigation, nothing), p)
ground_irrigation(::Nothing, p) = nothing
ground_irrigation(irrigation, p) = @. lazy(irrigation * (1 - p.lake_fraction))

"""
    add_irrigation_influx(liquid_influx, irrigation)

The liquid water volume flux at the surface of the soil, `liquid_influx` (m s^-1,
negative downward), with the `irrigation` (m s^-1, negative into the land) added.
"""
add_irrigation_influx(liquid_influx, ::Nothing) = liquid_influx
add_irrigation_influx(liquid_influx, irrigation) =
    @. lazy(liquid_influx + irrigation)

"""
    add_irrigation_infiltration_energy(
        infiltration_energy_flux,
        irrigation,
        p,
        liquid_influx,
        earth_param_set,
    )

The energy flux of the water infiltrating the soil (W m^-2, negative into the soil),
`infiltration_energy_flux`, with that of the irrigation that infiltrates added: the
irrigation infiltrates in the same fraction as the rest of the liquid influx,
`liquid_influx`, which includes it.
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
    infiltration_energy_flux +
    Soil.compute_infiltration_fraction(p.soil.infiltration, liquid_influx) *
    irrigation_energy_flux(irrigation, p.drivers.T, earth_param_set),
)

"""
    irrigation_energy_flux(irrigation, T_air, earth_param_set)

The energy flux (W m^-2, negative into the land) of the irrigation, `irrigation` (m s^-1,
negative into the land), which arrives at the air temperature `T_air` (K), like rain.
"""
irrigation_energy_flux(irrigation, T_air, earth_param_set) =
    irrigation *
    ClimaLand.Soil.volumetric_internal_energy_liq(T_air, earth_param_set)
