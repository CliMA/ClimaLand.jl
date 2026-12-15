export LandUse,
    PrescribedIrrigation,
    DemandIrrigation,
    demand_irrigation,
    prescribed_irrigation_huang2018

"""
    LandUse{C, I}

Present-day land use, fixed in time, for the default `LandModel`s (their `land_use`
keyword): the fraction of the land under crops, `crop_fraction` (unitless, a scalar or
Field), and the irrigation, `irrigation` (an `AbstractIrrigationModel`), each `nothing` to
leave it out.

- The irrigation goes into the top boundary condition of the soil. The land model adds it
  to the water reaching the soil surface like rain, except on lakes
  (`ground_irrigation`), and the vegetation feels it only through the soil moisture.
- With the optimal LAI model, all the crops, rain-fed or irrigated, have the MODIS
  climatological LAI (`Canopy.CroplandLAI`). Prescribed LAI already includes the crops,
  so the crop fraction is not used with it.
- The irrigated crops are part of the crops: in the CLM5 data, the irrigated fraction is
  nowhere larger than the crop fraction.
"""
struct LandUse{C, I}
    "Fraction of the land under crops (unitless), or `nothing`"
    crop_fraction::C
    "Irrigation, an `AbstractIrrigationModel`, or `nothing`"
    irrigation::I
end

"""
    LandUse(
        surface_space,
        toml_dict::CP.ParamDict;
        crop_fraction = Canopy.clm_crop_fraction(surface_space),
        irrigation = demand_irrigation(surface_space, toml_dict),
    )

Land use on the `surface_space`, by default the crops and the irrigated crops of the CLM5
surface data for the year 2000.
"""
LandUse(
    surface_space,
    toml_dict::CP.ParamDict;
    crop_fraction = Canopy.clm_crop_fraction(surface_space),
    irrigation = demand_irrigation(surface_space, toml_dict),
) = LandUse(crop_fraction, irrigation)

"""
    AbstractIrrigationModel{FT}

The irrigation of a `LandModel`, held by the top boundary condition of its soil: a volume
flux of liquid water per area of land (m s^-1), negative into the land like
precipitation. The land model sets it every step in `p.soil.irrigation`
(`update_irrigation!`) and adds it to the water reaching the soil surface like rain
(`ground_irrigation`); the vegetation feels it only through the soil moisture.
"""
abstract type AbstractIrrigationModel{FT} end

"""
    PrescribedIrrigation{FT, I <: AbstractTimeVaryingInput} <: AbstractIrrigationModel{FT}

Irrigation prescribed in space and time, as a volume flux of liquid water per area of
land (m s^-1), negative into the land like precipitation.
$(DocStringExtensions.FIELDS)
"""
struct PrescribedIrrigation{FT, I <: AbstractTimeVaryingInput} <:
       AbstractIrrigationModel{FT}
    "Irrigation (m s^-1), function of time: negative into the land"
    irrigation::I
end

PrescribedIrrigation{FT}(irrigation) where {FT} =
    PrescribedIrrigation{FT, typeof(irrigation)}(irrigation)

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
    DemandIrrigation{FT, F, S} <: AbstractIrrigationModel{FT}

Irrigation of the water that the irrigated crops lack: `scale` times the transpiration that
the fraction of the land under irrigated crops, `irrigated_fraction`, lacks to be
unstressed, `scale × irrigated_fraction × T (1 − βm) / max(βm, β_min)`, for the canopy
transpiration `T` and soil moisture stress factor `βm` of the column (transpiration scales
with `βm`), and none when the air is at or below freezing. `scale` makes up for the water
that evaporates from the soil of the whole column before the roots of the irrigated crops
take it up.
$(DocStringExtensions.FIELDS)
"""
struct DemandIrrigation{
    FT,
    F <: Union{FT, ClimaCore.Fields.Field},
    S <: Union{FT, ClimaCore.Fields.Field},
} <: AbstractIrrigationModel{FT}
    "Fraction of the land under irrigated crops (unitless)"
    irrigated_fraction::F
    "Smallest stress factor used to infer the unstressed transpiration (unitless)"
    β_min::FT
    "Applied water over the transpiration deficit (unitless)"
    scale::S
end

"""
    demand_irrigation(
        surface_space,
        toml_dict::CP.ParamDict;
        irrigated_fraction = Canopy.clm_irrigated_fraction(surface_space),
        β_min = toml_dict["irrigation_min_moisture_stress"],
        scale = toml_dict["irrigation_demand_scale"],
    )

The `DemandIrrigation` of the irrigated crops on the `surface_space`, by default those of
the CLM5 surface data for the year 2000. `irrigated_fraction` and `scale` are scalars or
Fields on the `surface_space`.
"""
function demand_irrigation(
    surface_space,
    toml_dict::CP.ParamDict;
    irrigated_fraction = Canopy.clm_irrigated_fraction(surface_space),
    β_min = toml_dict["irrigation_min_moisture_stress"],
    scale = toml_dict["irrigation_demand_scale"],
)
    FT = Spaces.undertype(surface_space)
    irrigated_fraction isa Number &&
        (irrigated_fraction = FT(irrigated_fraction))
    scale isa Number && (scale = FT(scale))
    return DemandIrrigation{FT, typeof(irrigated_fraction), typeof(scale)}(
        irrigated_fraction,
        FT(β_min),
        scale,
    )
end

"""
    update_irrigation!(p, irrigation, t, earth_param_set)

Sets the irrigation of a land model at time `t`, `p.soil.irrigation` (m s^-1, negative
into the land): from the data of a `PrescribedIrrigation`, or, for a `DemandIrrigation`,
from the canopy transpiration, the soil moisture stress and the air temperature in the
cache `p`. Does nothing without irrigation.
"""
update_irrigation!(p, ::Nothing, t, earth_param_set) = nothing
function update_irrigation!(
    p,
    irrigation::PrescribedIrrigation,
    t,
    earth_param_set,
)
    evaluate!(p.soil.irrigation, irrigation.irrigation, t)
    return nothing
end
function update_irrigation!(p, irrigation::DemandIrrigation, t, earth_param_set)
    βm = p.canopy.soil_moisture_stress.βm
    transpiration = p.canopy.turbulent_fluxes.vapor_flux
    (; irrigated_fraction, β_min, scale) = irrigation
    T_freeze = LP.T_freeze(earth_param_set)
    @. p.soil.irrigation = ifelse(
        p.drivers.T > T_freeze,
        -scale * irrigated_fraction * max(transpiration, 0) * (1 - βm) /
        max(βm, β_min),
        zero(βm),
    )
    return nothing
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
    ground_irrigation(p, irrigation)

The irrigation (m s^-1, negative into the land) that reaches the soil surface of a land
model, like rain, from its cache `p` and the `irrigation` of its soil: lakes get no
irrigation. `nothing` without irrigation.
"""
ground_irrigation(p, ::Nothing) = nothing
ground_irrigation(p, irrigation::AbstractIrrigationModel) =
    @. lazy(p.soil.irrigation * (1 - p.lake_fraction))

"""
    add_irrigation_influx(liquid_influx, irrigation, p)

The liquid water volume flux at the surface of the soil, `liquid_influx` (m s^-1,
negative downward), plus the irrigation that reaches it (`ground_irrigation`), for the
`irrigation` of the soil (an `AbstractIrrigationModel`, or `nothing`) and the cache `p`.
"""
add_irrigation_influx(liquid_influx, ::Nothing, p) = liquid_influx
function add_irrigation_influx(
    liquid_influx,
    irrigation::AbstractIrrigationModel,
    p,
)
    irrigation_flux = ground_irrigation(p, irrigation)
    return @. lazy(liquid_influx + irrigation_flux)
end

"""
    add_irrigation_infiltration_energy(
        infiltration_energy_flux,
        irrigation,
        p,
        liquid_influx,
        earth_param_set,
    )

The energy flux of the water infiltrating the soil (W m^-2, negative into the soil),
`infiltration_energy_flux`, plus that of the irrigation that infiltrates, for the
`irrigation` of the soil (an `AbstractIrrigationModel`, or `nothing`).

The liquid water volume flux at the surface, `liquid_influx`, includes the rain, the
snowmelt and the irrigation (`ground_irrigation`), but `infiltration_energy_flux` has the
energy of only the rain and snowmelt that infiltrate. The irrigation infiltrates in the
same fraction as the rest, infiltration / `liquid_influx`, so its energy flux
(`irrigation_energy_flux`) is weighted by that fraction, as the rain and snowmelt are in
the `compute_infiltration_energy_flux` of the soil+snow model (`Val((:snow, :soil))`).
"""
add_irrigation_infiltration_energy(
    infiltration_energy_flux,
    ::Nothing,
    p,
    liquid_influx,
    earth_param_set,
) = infiltration_energy_flux
function add_irrigation_infiltration_energy(
    infiltration_energy_flux,
    irrigation::AbstractIrrigationModel,
    p,
    liquid_influx,
    earth_param_set,
)
    irrigation_flux = ground_irrigation(p, irrigation)
    return @. lazy(
        infiltration_energy_flux +
        Soil.compute_infiltration_fraction(p.soil.infiltration, liquid_influx) *
        irrigation_energy_flux(irrigation_flux, p.drivers.T, earth_param_set),
    )
end

"""
    irrigation_energy_flux(irrigation, T_air, earth_param_set)

Computes the energy flux (W m^-2, negative into the land) of the irrigation at a point,
`irrigation` (m s^-1, negative into the land), which arrives at the air temperature
`T_air` (K), like rain, but no colder than freezing.
"""
irrigation_energy_flux(irrigation, T_air, earth_param_set) =
    irrigation * ClimaLand.Soil.volumetric_internal_energy_liq(
        max(T_air, LP.T_freeze(earth_param_set)),
        earth_param_set,
    )
