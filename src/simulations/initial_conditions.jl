import ClimaUtilities.SpaceVaryingInputs: SpaceVaryingInput
import ClimaUtilities.TimeVaryingInputs: LinearInterpolation, PeriodicCalendar
import ClimaUtilities.Regridders: InterpolationsRegridder
import Interpolations
using ClimaCore

export make_set_initial_state_from_file,
    make_set_initial_state_from_era5land,
    make_set_initial_state_from_atmos_and_parameters

regridder_type = :InterpolationsRegridder
extrapolation_bc =
    (Interpolations.Periodic(), Interpolations.Flat(), Interpolations.Flat())
interpolation_method = Interpolations.Constant()
"""
    set_soil_initial_conditions!(Y, subsurface_space, soil_ic_path, soil; enforce_constraints = false, T_bounds = nothing)

Sets the soil initial conditions, stored in `Y.soil.ϑ_l`, `Y.soil.θ_i`,
`Y.soil.ρe_int`, and defined on the `subsurface_space`, using the values
in the net cdf file stored at `soil_ic_path`.

Since the values in the netcdf file have been interpolated once (to save the output),
and interpolated again (onto the model grid), there is no guarantee that the liquid water
content is above the residual, or that the total water is below porosity.
 Although our model can simulate oversaturated soils, there
is no guarantee that the initial conditions read in will be stable. Because of this, you
can optionally enforce the constraint of ϑ_l > θ_r and θ_i + ϑ_l < ν
by setting `enforce_constraints = true`. This will also clip the temperature to be
in the range of `T_bounds`.
"""
function set_soil_initial_conditions!(
    Y,
    subsurface_space,
    soil_ic_path,
    soil,
    ;
    regridder_type = regridder_type,
    extrapolation_bc = extrapolation_bc,
    interpolation_method = interpolation_method,
    enforce_constraints = false,
    T_bounds = nothing,
)
    (; ν, θ_r) = soil.parameters

    Y.soil.ϑ_l .= SpaceVaryingInput(
        soil_ic_path,
        "swc",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    Y.soil.θ_i .= SpaceVaryingInput(
        soil_ic_path,
        "si",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )

    Y.soil.ρe_int .= SpaceVaryingInput(
        soil_ic_path,
        "sie",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    if enforce_constraints
        Y.soil.ϑ_l .= enforce_residual_constraint.(Y.soil.ϑ_l, θ_r)
        Y.soil.ϑ_l .= enforce_porosity_constraint.(Y.soil.ϑ_l, ν)
        Y.soil.θ_i .=
            enforce_residual_constraint.(Y.soil.θ_i, eltype(Y.soil.θ_i)(0))
        Y.soil.θ_i .= enforce_porosity_constraint.(Y.soil.ϑ_l, Y.soil.θ_i, ν)
        ρc_s = ClimaLand.Soil.volumetric_heat_capacity.(
            Y.soil.ϑ_l,
            Y.soil.θ_i,
            soil.parameters.ρc_ds,
            soil.parameters.earth_param_set,
        )
        if ~isnothing(T_bounds)
            T = ClimaLand.Soil.temperature_from_ρe_int.(
                Y.soil.ρe_int,
                Y.soil.θ_i,
                ρc_s,
                soil.parameters.earth_param_set,
            )
            T .= clip_to_bounds.(T, T_bounds[1], T_bounds[2])
            Y.soil.ρe_int .= ClimaLand.Soil.volumetric_internal_energy.(
                Y.soil.θ_i,
                ρc_s,
                T,
                soil.parameters.earth_param_set,
            )
        end
    end
    return nothing
end

"""
    set_soilco2_initial_conditions!(Y, p, land)

Initialize the soil CO2 and O2 storage with [`set_soil_gas_initial_conditions!`](@ref),
and the soil organic carbon from SoilGrids.

This assumes that the soil state (`Y.soil`) and the surface pressure and CO2
(`p.drivers.P`, `p.drivers.c_co2`) have already been set.
"""
function set_soilco2_initial_conditions!(Y, p, land)
    set_soil_gas_initial_conditions!(Y, p, land)
    set_soilco2_SOC_from_soilgrids!(Y.soilco2.SOC)
    return nothing
end

"""
    set_soil_gas_initial_conditions!(Y, p, land)

Initialize the soil CO2 and O2 storage (kg C and kg O₂ per m³ of soil) so that the
soil air holds the atmospheric CO2 mole fraction and an O2 fraction decaying from
0.21 at the surface, whatever the soil water and ice content.

This assumes that the soil state (`Y.soil`) and the surface pressure and CO2
(`p.drivers.P`, `p.drivers.c_co2`) have already been set.
"""
function set_soil_gas_initial_conditions!(Y, p, land)
    FT = eltype(Y.soilco2.CO2)
    soil = land.soil
    soilco2 = land.soilco2
    params = soilco2.parameters

    θ_i = Y.soil.θ_i
    ν = soil.parameters.ν
    # Clip ϑ_l so total water θ_l + θ_i ≤ ν; otherwise effective_porosity
    # is computed from unphysical θ_l.
    θ_l = min.(Y.soil.ϑ_l, ν .- θ_i)
    θ_w = θ_l .+ θ_i

    ρc_s = ClimaLand.Soil.volumetric_heat_capacity.(
        θ_l,
        θ_i,
        soil.parameters.ρc_ds,
        soil.parameters.earth_param_set,
    )
    T_soil = ClimaLand.Soil.temperature_from_ρe_int.(
        Y.soil.ρe_int,
        θ_i,
        ρc_s,
        soil.parameters.earth_param_set,
    )

    θ_a = ClimaLand.Soil.Biogeochemistry.volumetric_air_content.(θ_w, ν)
    R = ClimaLand.Parameters.gas_constant(params.earth_param_set)
    M_C = params.M_C

    # Each gas dissolves in the pore water by its own Henry's law factor β, so CO2
    # and O2 have different effective porosities θ_a + β θ_l
    K_H_co2 = @. ClimaLand.Soil.Biogeochemistry.henry_constant(
        params.K_H_co2_298,
        params.dln_K_H_co2_dT,
        T_soil,
        params.T_ref_henry,
    )
    β_co2 = @. ClimaLand.Soil.Biogeochemistry.beta_gas(K_H_co2, R, T_soil)
    θ_eff_co2 =
        @. ClimaLand.Soil.Biogeochemistry.effective_porosity(θ_a, θ_l, β_co2)
    @. Y.soilco2.CO2 =
        θ_eff_co2 * p.drivers.c_co2 * p.drivers.P * M_C / (R * T_soil)
    # Exponential O2 profile: 0.21 at z=0, 0.15 at z=-1 m (k = ln(0.21/0.15)).
    # Soil O2 decreases with depth as roots and microbes consume it; the exact
    # profile depends on porosity, biological activity, and water content, but a
    # decaying profile is a more realistic starting point than uniform atmospheric
    # 0.21.
    K_H_o2 = @. ClimaLand.Soil.Biogeochemistry.henry_constant(
        params.K_H_o2_298,
        params.dln_K_H_o2_dT,
        T_soil,
        params.T_ref_henry,
    )
    β_o2 = @. ClimaLand.Soil.Biogeochemistry.beta_gas(K_H_o2, R, T_soil)
    θ_eff_o2 =
        @. ClimaLand.Soil.Biogeochemistry.effective_porosity(θ_a, θ_l, β_o2)
    z = soil.domain.fields.z
    k_o2 = FT(log(0.21 / 0.15))
    @. Y.soilco2.O2 =
        θ_eff_o2 * FT(0.21) * p.drivers.P * params.M_O2 / (R * T_soil) *
        exp(k_o2 * z)
    return nothing
end

"""
    set_soilco2_SOC_from_soilgrids!(SOC_field)

Initialize the prognostic soil organic carbon field `SOC_field` (kgC m⁻³)
using the SoilGrids organic carbon density dataset.

The data is regridded onto the 3D subsurface space of `SOC_field`. Above
the shallowest data level (-0.025 m) values are extrapolated flat in depth,
matching the convention used for the SoilGrids-based soil composition
parameters. Below the deepest data level (-1.5 m) the regridder also holds
the value flat; we then apply an exponential decay with e-folding depth
`L_decay` to better represent the typical decline of SOC at depth (e.g.
Jobbágy & Jackson, 2000). Ocean / missing-data grid points are zero in the
source file and therefore come through as zero.
"""
function set_soilco2_SOC_from_soilgrids!(SOC_field)
    FT = eltype(SOC_field)
    subsurface_space = axes(SOC_field)
    path = ClimaLand.Artifacts.soil_grids_ocd_artifact_path(;
        context = ClimaComms.context(subsurface_space),
    )
    SOC_field .= SpaceVaryingInput(
        path,
        "ocd",
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    z = ClimaCore.Fields.coordinate_field(subsurface_space).z
    z_data_bottom = FT(-1.5)
    L_decay = FT(0.5)
    @. SOC_field = ifelse(
        z < z_data_bottom,
        SOC_field * exp((z - z_data_bottom) / L_decay),
        SOC_field,
    )
    return nothing
end

"""
    clip_to_bounds(
    T::FT,
    lb::FT,
    ub::FT,
) where {FT <: AbstractFloat}

Clips `T` to be in the bounds [lb, ub].

In our initial condition function, this is used to ensure that the temperature of the soil
is within a physical range.
"""
function clip_to_bounds(T::FT, lb::FT, ub::FT) where {FT <: AbstractFloat}
    if T > ub
        return ub
    elseif T < lb
        return lb
    else
        return T
    end
end

"""
     enforce_residual_constraint(ϑ_l::FT ,θ_r::FT)

Enforces the constraint that ϑ_l > θ_r by returning 1.1 θ_r
if ϑ_l < θ_r, and ϑ_l otherwise.
"""
function enforce_residual_constraint(ϑ_l::FT, θ_r::FT) where {FT}
    if ϑ_l < θ_r * FT(1.05)
        return θ_r * FT(1.05)
    else
        return ϑ_l
    end
end


"""
    enforce_porosity_constraint(ϑ_l::FT, ν::FT)

Enforces the constraint that ϑ_l <= ν.
"""
function enforce_porosity_constraint(ϑ_l::FT, ν::FT) where {FT}
    if ϑ_l > ν * FT(0.95) # if we exceed porosity
        return FT(0.95) * ν # clip water content to 95% of available pore space
    else
        return ϑ_l
    end
end
"""
        enforce_porosity_constraint(ϑ_l::FT, θ_i::FT, ν::FT, θ_r::FT)

Enforces the constraint that ϑ_l + θ_i <= ν, by clipping the ice content to be
95% (ν-ϑ_l), or leaving it unchanged if the constraint is already satisfied.
"""
function enforce_porosity_constraint(ϑ_l::FT, θ_i::FT, ν::FT) where {FT}
    if ϑ_l + θ_i > FT(0.95) * ν # if we exceed porosity
        return FT(0.95) * (ν - ϑ_l) # clip ice content to 95% of available pore space
    else
        return θ_i
    end
end


"""
    set_snow_initial_conditions!(Y, p, surface_space, snow_ic_path, params)

Sets the snow initial conditions, stored in `Y.snow.S`, `Y.snow.S_l`,
`Y.snow.U`, and defined on the `surface_space`, using the values
in the net cdf file stored at `snow_ic_path`.

We assume that S_l = 0 and that the temperature of the snow has been updated
in p.snow.T.
"""
function set_snow_initial_conditions!(
    Y,
    p,
    surface_space,
    snow_ic_path,
    params;
    regridder_type = regridder_type,
    extrapolation_bc = extrapolation_bc,
    interpolation_method = interpolation_method,
)
    Y.snow.S .= SpaceVaryingInput(
        snow_ic_path,
        "swe",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    Y.snow.S_l .= 0
    p.snow.T .= enforce_snow_temperature_constraint.(Y.snow.S, p.snow.T)
    Y.snow.U .= ClimaLand.Snow.energy_from_T_and_swe.(
        Y.snow.S,
        p.snow.T,
        params.ΔS,
        params.earth_param_set,
    )
    FT = eltype(Y.snow.U)
    if :Z in propertynames(Y.snow)
        #no depth field in spin-up file: start with reasonable guess (snow density 333 kg/m^3)
        Y.snow.Z .= FT(3) .* Y.snow.S
    end
    if :A in propertynames(Y.snow)
        FT = eltype(Y.snow.S)
        #no albedo field in spin-up file: start with reasonable guess
        Y.snow.A .= FT(0.8)
    end
    return nothing
end

"""
    enforce_snow_temperature_constraint(S::FT, T::FT)

Enforces the constraint that T < 273.15 if S > 0.
"""
function enforce_snow_temperature_constraint(S::FT, T::FT) where {FT}
    if S > sqrt(eps(FT)) # if snow is on the ground
        return min(T, FT(273.15))
    else
        return FT(273.16)
    end
end

"""
    set_canopy_component_initial_conditions!(Y, p, model::ClimaLand.Canopy.AbstractCanopyComponent, canopy; kwargs...)

Sets the initial state of the canopy component in `Y`. Keyword arguments, which some
components take (e.g. the initial time `t0` of `ZhouOptimalLAIModel`), are ignored.
"""
set_canopy_component_initial_conditions!(
    Y,
    p,
    model::ClimaLand.Canopy.AbstractCanopyComponent,
    canopy;
    kwargs...,
) = nothing

"""
    set_canopy_component_initial_conditions!(Y, p, model::ClimaLand.Canopy.BigLeafEnergyModel, canopy)

Sets the initial state of the canopy energy component in `Y` using the air temperature.
"""
function set_canopy_component_initial_conditions!(
    Y,
    p,
    model::ClimaLand.Canopy.BigLeafEnergyModel,
    canopy,
)
    Y.canopy.energy.T .= p.drivers.T
end


"""
    optimal_lai_initial_conditions(
        surface_space,
        data_path = ClimaLand.Artifacts.optimal_lai_initial_conditions_path(; context = ClimaComms.context(surface_space));
        regridder_type = :InterpolationsRegridder,
        extrapolation_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
        ),
        interpolation_method = Interpolations.Constant(),
    )

Reads the optimal-LAI climatology from a NetCDF file and regrids it to
`surface_space`, returning a NamedTuple of ClimaCore Fields. It is read once, by
`set_canopy_component_initial_conditions!`, to set the optimal-LAI prognostic state;
the tendencies do not use it.

This function returns fields for:
- `GSL`: Growing season length (days)
- `A0_annual`: Annual potential GPP (mol CO2 m^-2 yr^-1)
- `precip_annual`: Mean annual precipitation (mol H2O m^-2 yr^-1)
- `vpd_gs`: Average VPD during growing season (Pa)
- `lai_init`: Initial LAI from MODIS (m^2 m^-2)
- `f0`: Spatially varying fraction of precipitation for transpiration (dimensionless)

The NetCDF file should contain variables `gsl`, `a0_annual`, `precip_annual`, `vpd_gs`,
`lai_init`, and `f0` on a (lon, lat) grid.

# Arguments
- `surface_space`: The ClimaCore surface space to regrid to
- `data_path`: Path to the NetCDF file containing the data (default: from ClimaArtifacts)

# Keyword Arguments
- `regridder_type`: Type of regridder to use (default: `:InterpolationsRegridder`)
- `extrapolation_bc`: Boundary conditions for extrapolation (default: Periodic in lon, Flat in lat)
- `interpolation_method`: Interpolation method (default: `Interpolations.Constant()`)

# Example
```julia
ic_data = optimal_lai_initial_conditions(surface_space)
lai_init = ic_data.lai_init
```

# Notes
- The file is expected to have lon and lat coordinates
- All variables (gsl, a0_annual, precip_annual, vpd_gs, lai_init, f0) are required
"""
function optimal_lai_initial_conditions(
    surface_space,
    data_path::AbstractString = ClimaLand.Artifacts.optimal_lai_initial_conditions_path(;
        context = ClimaComms.context(surface_space),
    );
    regridder_type = :InterpolationsRegridder,
    extrapolation_bc = (Interpolations.Periodic(), Interpolations.Flat()),
    interpolation_method = Interpolations.Constant(),
)
    GSL = SpaceVaryingInput(
        data_path,
        "gsl",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )

    A0_annual = SpaceVaryingInput(
        data_path,
        "a0_annual",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )

    precip_annual = SpaceVaryingInput(
        data_path,
        "precip_annual",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )

    vpd_gs = SpaceVaryingInput(
        data_path,
        "vpd_gs",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )

    lai_init = SpaceVaryingInput(
        data_path,
        "lai_init",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )

    f0 = SpaceVaryingInput(
        data_path,
        "f0",
        surface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )

    return (;
        GSL = GSL,
        A0_annual = A0_annual,
        precip_annual = precip_annual,
        vpd_gs = vpd_gs,
        lai_init = lai_init,
        f0 = f0,
    )
end

"""
    set_canopy_component_initial_conditions!(
        Y,
        p,
        model::ClimaLand.Canopy.ZhouOptimalLAIModel{FT},
        canopy,
        ic_path = ClimaLand.Artifacts.optimal_lai_initial_conditions_path(;
            context = ClimaComms.context(axes(Y.canopy.biomass.LAI)),
        ),
        max_lai = ClimaLand.Canopy.modis_max_lai(axes(Y.canopy.biomass.LAI)),
        fractional_c3 = ClimaLand.Canopy.static_fractional_c3(canopy.photosynthesis),
        Mc = canopy.photosynthesis.constants.Mc;
        state_path = ClimaLand.Artifacts.optimal_lai_state_path(;
            context = ClimaComms.context(axes(Y.canopy.biomass.LAI)),
        ),
        t0 = nothing,
    ) where {FT}

Sets the optimal-LAI prognostic state in `Y.canopy.biomass` from a climatology, the
netCDF file at `ic_path`, which must contain `lai_init`, `a0_annual`, `precip_annual`,
`vpd_gs`, `gsl` and `f0` on a (lon, lat) grid, and then, where it has data, from a
state of the model, the netCDF file at `state_path` (unless it is `nothing`).

With the default path, `LAI` starts from the MODIS observation, which shortens the
spin-up. The annual totals start at their climatological values, which are their
steady state whatever `tau_long_term`; `A0_daily` starts at the daily share of
`A0_annual`.

`PET_annual`, `VPDgs_annual` and `growing_days` are seeded so that `f0`, `vpd_gs`
and `GSL` start at the artifact values they replace, then relax to the simulated
climate over `tau_long_term`. Since `f0(AI)` peaks at `f0_max`, the `f0` seed uses
the arid branch of the inverse, and a cell whose artifact `f0` exceeds the peak
seeds to the peak.

Where the file has no data (over ocean, which a coastal cell can pick up, and `f0`
south of 60°S), the state starts from a bare canopy with no climate history: `LAI`
and the annual totals are zero, and `f0` is seeded at `f0_max`.

`A0c3_annual` starts at `a0_annual`. `GPPc3_annual`, the realized C3 GPP the tree
cover is estimated from, is seeded as `A0c3_annual` scaled by the fAPAR of the MODIS
annual maximum LAI (`max_lai`) rather than of `lai_init`, a single-date snapshot: over
a year the potential GPP is concentrated in the leafy season, so the peak fAPAR is the
closer estimate of the GPP-weighted annual value.

No per-pathway climatology exists, so `A0c4_annual` is seeded by inverting the C3/C4
competition (`c4_advantage_for_c3_fraction`): given that tree share, it is the C4
potential GPP at which the competition returns the static C3 map `fractional_c3` (the
photosynthesis model's; `Mc` is the molar mass of carbon). Where the map is pure C3 the
seed is `A0c4_annual = 0`, which leaves a small C4 grass share in the open canopy. With
the climate tree share, the competition's initial tree share is the climate one, so its
initial C3 fraction can differ from the map where the state file has no data.

The 30-day totals start at the 30-day share of the annual ones, and the yearly sums of
the moist growing season and of the days, degree-days and maintenance load above
freezing at zero: they average their history until it reaches `tau_long_term`.

The state at `state_path`, on a (lon, lat) grid, replaces these seeds for every variable
it holds, in particular the `PET_annual` seed, which is far too high where the climate
is humid. It holds a single state, or the states of the first day of each month of a
calendar year (a `time` dimension), which are read at the day of the year of the date
of the initial time `t0`, interpolated between months. By default, it holds the states
of a spin-up of the model, in the `optimal_lai_state_and_clm_maps` artifact.
"""
function set_canopy_component_initial_conditions!(
    Y,
    p,
    model::ClimaLand.Canopy.ZhouOptimalLAIModel{FT},
    canopy,
    ic_path = ClimaLand.Artifacts.optimal_lai_initial_conditions_path(;
        context = ClimaComms.context(axes(Y.canopy.biomass.LAI)),
    ),
    max_lai = ClimaLand.Canopy.modis_max_lai(axes(Y.canopy.biomass.LAI)),
    fractional_c3 = ClimaLand.Canopy.static_fractional_c3(
        canopy.photosynthesis,
    ),
    Mc = canopy.photosynthesis.constants.Mc;
    state_path = ClimaLand.Artifacts.optimal_lai_state_path(;
        context = ClimaComms.context(axes(Y.canopy.biomass.LAI)),
    ),
    t0 = nothing,
) where {FT}
    ic = optimal_lai_initial_conditions(axes(Y.canopy.biomass.LAI), ic_path)
    nan_to_zero(x) = ifelse(isnan(x), zero(x), x)
    Y.canopy.biomass.LAI .= nan_to_zero.(ic.lai_init)
    Y.canopy.biomass.A0_annual .= nan_to_zero.(ic.A0_annual)
    Y.canopy.biomass.precip_annual .= nan_to_zero.(ic.precip_annual)
    Y.canopy.biomass.A0_daily .= Y.canopy.biomass.A0_annual ./ FT(365)

    # Seed PET so the online f0 starts at the artifact value it replaces.
    f0_max = model.parameters.f0_max
    AI_seed = @. ClimaLand.Canopy.aridity_from_f0(
        ifelse(isnan(ic.f0), f0_max, ic.f0),
        f0_max,
    )
    Y.canopy.biomass.PET_annual .= AI_seed .* Y.canopy.biomass.precip_annual
    Y.canopy.biomass.growing_days .= nan_to_zero.(ic.GSL)
    # vpd_gs is recovered as VPDgs_annual / (growing_days in s).
    seconds_per_day = FT(86400)
    Y.canopy.biomass.VPDgs_annual .=
        nan_to_zero.(ic.vpd_gs) .* Y.canopy.biomass.growing_days .*
        seconds_per_day
    Y.canopy.biomass.A0c3_annual .= Y.canopy.biomass.A0_annual
    k = model.parameters.k
    @. Y.canopy.biomass.GPPc3_annual =
        Y.canopy.biomass.A0c3_annual * (1 - exp(-k * nan_to_zero(max_lai)))
    parameters = model.parameters
    @. Y.canopy.biomass.A0c4_annual =
        Y.canopy.biomass.A0c3_annual * (
            1 + ClimaLand.Canopy.c4_advantage_for_c3_fraction(
                fractional_c3,
                ClimaLand.Canopy.tree_share_from_gpp(
                    Y.canopy.biomass.GPPc3_annual,
                    Y.canopy.biomass.growing_days,
                    Mc,
                    parameters,
                ),
                parameters,
            )
        )

    Y.canopy.biomass.water_30d .= Y.canopy.biomass.precip_annual .* FT(30 / 365)
    Y.canopy.biomass.PET_30d .= Y.canopy.biomass.PET_annual .* FT(30 / 365)
    for name in (
        :VPD_moist_annual,
        :moist_days,
        :degree_days,
        :warm_days,
        :maintenance_days,
        :age,
    )
        getproperty(Y.canopy.biomass, name) .= 0
    end

    if !isnothing(state_path)
        names = read_optimal_lai_state!(Y, model, state_path, t0)
        # 30-day totals the state does not hold follow its annual ones
        :water_30d in names || (
            Y.canopy.biomass.water_30d .=
                Y.canopy.biomass.precip_annual .* FT(30 / 365)
        )
        :PET_30d in names || (
            Y.canopy.biomass.PET_30d .=
                Y.canopy.biomass.PET_annual .* FT(30 / 365)
        )
    end
    set_rooting_depth_initial_conditions!(
        Y,
        model.rooting_depth,
        state_path,
        LP.ρ_m_liq(canopy.earth_param_set),
        t0,
    )
    return nothing
end

"""
    read_optimal_lai_state!(Y, model, state_path, t0)

Replaces the prognostic variables of the biomass model `model` in `Y.canopy.biomass`
that the optimal-LAI state file at `state_path` holds by their state, where it has data,
and returns their names. A file of monthly states is read at the day of the year of the
date of the initial time `t0` (`read_optimal_lai_state`).
"""
function read_optimal_lai_state!(Y, model, state_path, t0)
    b = Y.canopy.biomass
    surface_space =
        axes(getproperty(b, first(ClimaLand.prognostic_vars(model))))
    names, dates = NCDataset(state_path) do ds
        filter(n -> haskey(ds, String(n)), ClimaLand.prognostic_vars(model)),
        haskey(ds, "time") ? ds["time"][:] : nothing
    end
    isnothing(dates) ||
        !isnothing(t0) ||
        error("$state_path holds monthly states; pass the initial time `t0`")
    start_date = isnothing(dates) ? nothing : date(t0)
    for name in names
        state = read_optimal_lai_state(
            state_path,
            String(name),
            surface_space,
            dates,
            start_date,
        )
        field = getproperty(b, name)
        @. field = ifelse(isnan(state), field, state)
    end
    return names
end

"""
    set_canopy_component_initial_conditions!(
        Y,
        p,
        model::ClimaLand.Canopy.PrescribedBiomassModel,
        canopy;
        state_path = ClimaLand.Artifacts.optimal_lai_state_path(; context),
        t0 = nothing,
        ic_path = ClimaLand.Artifacts.optimal_lai_initial_conditions_path(; context),
    )

With a `ClimateRootingDepth`, sets the climate it responds to like that of a
`ZhouOptimalLAIModel`: from the optimal-LAI state at `state_path`
(`read_optimal_lai_state!`), unless it is `nothing`, and where it has no data from the
climatological precipitation of the netCDF file at `ic_path`, with the PET equal to it,
the 30-day totals the 30-day shares of the annual ones and `age` zero; then the
variables of the depth itself (`set_rooting_depth_initial_conditions!`). A prescribed
depth has no state.
"""
set_canopy_component_initial_conditions!(
    Y,
    p,
    model::ClimaLand.Canopy.PrescribedBiomassModel,
    canopy;
    kwargs...,
) = set_prescribed_rooting_depth_initial_conditions!(
    Y,
    model,
    model.rooting_depth,
    canopy;
    kwargs...,
)
set_prescribed_rooting_depth_initial_conditions!(
    Y,
    model,
    rooting_depth,
    canopy;
    kwargs...,
) = nothing
function set_prescribed_rooting_depth_initial_conditions!(
    Y,
    model,
    rooting_depth::ClimaLand.Canopy.ClimateRootingDepth{FT},
    canopy;
    state_path = ClimaLand.Artifacts.optimal_lai_state_path(;
        context = ClimaComms.context(axes(Y.canopy.biomass.age)),
    ),
    t0 = nothing,
    ic_path = ClimaLand.Artifacts.optimal_lai_initial_conditions_path(;
        context = ClimaComms.context(axes(Y.canopy.biomass.age)),
    ),
) where {FT}
    b = Y.canopy.biomass
    surface_space = axes(b.age)
    precip = SpaceVaryingInput(
        ic_path,
        "precip_annual",
        surface_space;
        regridder_type = :InterpolationsRegridder,
        regridder_kwargs = (;
            extrapolation_bc = (
                Interpolations.Periodic(),
                Interpolations.Flat(),
            ),
            interpolation_method = Interpolations.Constant(),
        ),
    )
    @. b.precip_annual = ifelse(isnan(precip), zero(FT), precip)
    b.PET_annual .= b.precip_annual
    b.age .= 0
    names =
        isnothing(state_path) ? () :
        read_optimal_lai_state!(Y, model, state_path, t0)
    :water_30d in names || (b.water_30d .= b.precip_annual .* FT(30 / 365))
    :PET_30d in names || (b.PET_30d .= b.PET_annual .* FT(30 / 365))
    set_rooting_depth_initial_conditions!(
        Y,
        rooting_depth,
        state_path,
        LP.ρ_m_liq(canopy.earth_param_set),
        t0,
    )
    return nothing
end

"""
    set_rooting_depth_initial_conditions!(Y, rooting_depth, state_path, ρ_m_liq, t0)

With a `ClimateRootingDepth`, sets the time integrated variables of the rooting depth,
once the other variables of the biomass model are set. Unless the optimal-LAI state at
`state_path` holds it, the yearly dry-season deficit `deficit_annual` sums the monthly
30-day deficits `max(PET_30d - water_30d, 0)` of the state, scaled to 365 days, or,
without them, is the annual deficit `max(PET_annual - precip_annual, 0)`, a lower
bound. The D95 of trees and grasses, `D95_tree` and `D95_grass`, are those of the state,
read at the date of the initial time `t0`, where it has them, and elsewhere their
values for the yearly totals (`growth_form_d95`, `storage_index`), with `ρ_m_liq` the
molar density of liquid water (mol m^-3). A prescribed depth needs nothing.
"""
set_rooting_depth_initial_conditions!(
    Y,
    rooting_depth,
    state_path,
    ρ_m_liq,
    t0,
) = nothing
function set_rooting_depth_initial_conditions!(
    Y,
    model::ClimaLand.Canopy.ClimateRootingDepth{FT},
    state_path,
    ρ_m_liq,
    t0,
) where {FT}
    b = Y.canopy.biomass
    surface_space = axes(b.deficit_annual)
    in_state, dates =
        isnothing(state_path) ? ((), nothing) :
        NCDataset(state_path) do ds
            filter(
                n -> haskey(ds, n),
                (
                    "deficit_annual",
                    "D95_tree",
                    "D95_grass",
                    "PET_30d",
                    "water_30d",
                ),
            ),
            haskey(ds, "time") ? ds["time"][:] : nothing
        end
    if !("deficit_annual" in in_state)
        @. b.deficit_annual = max(b.PET_annual - b.precip_annual, zero(FT))
        if "PET_30d" in in_state && "water_30d" in in_state && !isnothing(dates)
            deficit = ClimaCore.Fields.zeros(surface_space)
            for d in dates
                at = DateTime(year(d), month(d), day(d))
                PET_month = read_optimal_lai_state(
                    state_path,
                    "PET_30d",
                    surface_space,
                    dates,
                    at,
                )
                water_month = read_optimal_lai_state(
                    state_path,
                    "water_30d",
                    surface_space,
                    dates,
                    at,
                )
                @. deficit += max(PET_month - water_month, zero(FT))
            end
            scale = FT(365 / (30 * length(dates)))
            @. b.deficit_annual =
                ifelse(isnan(deficit), b.deficit_annual, deficit * scale)
        end
    end
    (; a_tree, b_tree, a_grass, b_grass, S_half, D95_min) = model
    PET_a = @. lazy(b.PET_annual / ρ_m_liq)
    S = @. lazy(
        ClimaLand.Canopy.storage_index(
            b.PET_annual,
            b.precip_annual,
            b.deficit_annual,
        ) / ρ_m_liq,
    )
    start_date = isnothing(dates) ? nothing : date(t0)
    for (name, a, b_U) in
        (("D95_tree", a_tree, b_tree), ("D95_grass", a_grass, b_grass))
        field = getproperty(b, Symbol(name))
        @. field =
            ClimaLand.Canopy.growth_form_d95(PET_a, S, a, b_U, S_half, D95_min)
        if name in in_state
            state = read_optimal_lai_state(
                state_path,
                name,
                surface_space,
                dates,
                start_date,
            )
            @. field = ifelse(isnan(state), field, state)
        end
    end
    return nothing
end

"""
    read_optimal_lai_state(path, name, surface_space, dates, start_date)

The variable `name` of the optimal-LAI state file `path`, regridded to `surface_space`:
its only state if `dates` is `nothing`, or else its monthly states of a calendar year,
at the `dates`, interpolated to the day of the year of `start_date`.
"""
function read_optimal_lai_state(path, name, surface_space, dates, start_date)
    regridder_type = :InterpolationsRegridder
    regridder_kwargs = (;
        extrapolation_bc = (Interpolations.Periodic(), Interpolations.Flat()),
        interpolation_method = Interpolations.Constant(),
    )
    isnothing(dates) && return SpaceVaryingInput(
        path,
        name,
        surface_space;
        regridder_type,
        regridder_kwargs,
    )
    state = TimeVaryingInput(
        path,
        name,
        surface_space;
        start_date,
        regridder_type,
        regridder_kwargs,
        method = LinearInterpolation(
            PeriodicCalendar(Year(1), DateTime(year(first(dates)))),
        ),
    )
    field = ClimaCore.Fields.zeros(surface_space)
    evaluate!(field, state, start_date)
    return field
end

"""
    set_canopy_component_initial_conditions!(
        Y,
        p,
        component::ClimaLand.Canopy.PrognosticCarbonModel,
        canopy;
        kwargs...,
    )

Sets the initial state of the LAI model wrapped by `component`, to which the keyword
arguments are passed, then that of the carbon pools, which start empty, with their mean
annual temperature `T_annual` at the air temperature.
"""
function set_canopy_component_initial_conditions!(
    Y,
    p,
    component::ClimaLand.Canopy.PrognosticCarbonModel,
    canopy;
    kwargs...,
)
    set_canopy_component_initial_conditions!(
        Y,
        p,
        component.lai_model,
        canopy;
        kwargs...,
    )
    for pool in (:C_sugar, :C_leaf, :C_stem, :C_root)
        getproperty(Y.canopy.biomass, pool) .= 0
    end
    Y.canopy.biomass.T_annual .= p.drivers.T
    return nothing
end

"""
    set_canopy_component_initial_conditions!(
        Y,
        p,
        model::ClimaLand.Canopy.PModel{FT},
        canopy,
    ) where {FT}

Sets the PModel initial conditions: the acclimated capacities are those optimal for
the initial atmospheric state under a nominal midday light level, rather than under
the instantaneous one, so that a simulation starting at night does not begin with
zero capacities and spend ~1 month (two e-folding timescales of α) climbing out of
them.

The capacities are canopy-level and linear in absorbed light, so the nominal light
level is scaled by the vegetated fraction of the column: over an inland water cell,
where the canopy area indices are masked to zero, the acclimated capacities start at
zero as well, and no phantom canopy respiration is carried into the run.

An alternative to this approach is to initialize the initial optimal values to some reasonable values
based on a spun-up simulation.

The growth temperature starts at the initial air temperature.
"""
function set_canopy_component_initial_conditions!(
    Y,
    p,
    model::ClimaLand.Canopy.PModel{FT},
    canopy,
) where {FT}
    parameters = model.parameters
    constants = model.constants
    # drivers
    P_air = p.drivers.P
    T_air = p.drivers.T
    q_air = p.drivers.q
    c_co2_air = p.drivers.c_co2
    T_canopy = T_air
    thermo_params = LP.thermodynamic_parameters(canopy.earth_param_set)
    βm = FT(1)
    # nominal midday light (mol/m^2/s, from 1000 μmol/m^2/s) over the vegetated
    # fraction of the column. This allocates, but only on initialization.
    APAR_canopy_moles =
        hasproperty(p, :lake_fraction) ? FT(1e-3) .* (1 .- p.lake_fraction) :
        FT(1e-3)
    Y.canopy.photosynthesis.T_growth .= T_air
    @. Y.canopy.photosynthesis.acclimated =
        ClimaLand.Canopy.compute_optimal_capacities(
            parameters,
            constants,
            thermo_params,
            T_canopy,
            T_air,
            P_air,
            q_air,
            c_co2_air,
            βm,
            APAR_canopy_moles,
            Y.canopy.photosynthesis.T_growth,
        )

    return nothing
end

"""
    root_weighted_soil_potential(ψ_soil, land)

Return a surface field with the soil water potential `ψ_soil` (m) averaged
over the root distribution of the canopy of `land`.

This allocates, and should only be used for initialization.
"""
function root_weighted_soil_potential(ψ_soil, land)
    z = land.soil.domain.fields.z
    rooting_depth = ClimaLand.Canopy.initial_rooting_depth(land.canopy.biomass)
    root_weight = @. ClimaLand.Canopy.root_distribution(z, rooting_depth)
    norm = ClimaCore.Fields.zeros(land.soil.domain.space.surface)
    ψ_roots = ClimaCore.Fields.zeros(land.soil.domain.space.surface)
    ClimaCore.Operators.column_integral_definite!(norm, root_weight)
    ClimaCore.Operators.column_integral_definite!(
        ψ_roots,
        root_weight .* ψ_soil,
    )
    @. ψ_roots /= norm
    return ψ_roots
end

"""
    set_plant_water_from_potential!(ϑ_l, hydraulics, ψ)

Set the plant water content `ϑ_l` in place to its value in equilibrium with
the water potential `ψ` (m) on the retention curve of the plant hydraulics
model `hydraulics`. The water content is floored at `eps`, as in
`Canopy.augmented_liquid_fraction`, since the linear retention curve gives
negative water contents below the potential at zero saturation.
"""
function set_plant_water_from_potential!(ϑ_l, hydraulics, ψ)
    (; retention_model, ν, S_s) = hydraulics.parameters
    @. ϑ_l = ClimaLand.Canopy.augmented_liquid_fraction(
        ν,
        ClimaLand.Canopy.inverse_water_retention_curve(
            retention_model,
            ψ,
            ν,
            S_s,
        ),
    )
    return nothing
end

"""
    make_set_initial_state_from_file(
        ic_path,
        land::LandModel{FT};
        enforce_constraints = false,
        optimal_lai_state_path = ClimaLand.Artifacts.optimal_lai_state_path(;
            context = ClimaComms.context(ClimaLand.get_domain(land).space.surface),
        ),
    ) where {FT}

Returns a function which takes (Y,p,t0,land) as arguments, and updates
the state Y in place with initial conditions from `ic_path`, a netCDF file.
Fields in the cache `p` are used as pre-allocated memory and are updated as
well, but this does not mean that the cache state is consitent with Y and t entirely.

Currently only tested and used for global simulations, but the same returned
function should work for column simulations.

The returned function is a closure for `ic_path`. It could also be for `land`, as
many other ClimaLand functions are, but we wish to preserve the argument `land`
in `set_ic!` for users who wish to define their own initial condition function,
which may require parameters, etc, stored in `land`.

If `enforce_constraints = true`, we ensure the soil water content is between porosity and the
residual value, and that the temperature is bounded to be within the extrema of the air temperature
at the surface.

With a `ZhouOptimalLAIModel`, its state is read from `optimal_lai_state_path` at the
date of `t0`, or only from the climatology if it is `nothing` (see
`set_canopy_component_initial_conditions!`).

It is assumed that in CoupledAtmosphere simulations that `p.drivers` has
been updated already.
"""
function make_set_initial_state_from_file(
    ic_path,
    land::LandModel{FT};
    enforce_constraints = false,
    optimal_lai_state_path = ClimaLand.Artifacts.optimal_lai_state_path(;
        context = ClimaComms.context(ClimaLand.get_domain(land).space.surface),
    ),
) where {FT}
    function set_land_ic!(Y, p, t0, land)
        atmos = land.soil.boundary_conditions.top.atmos
        if atmos isa ClimaLand.PrescribedAtmosphere
            evaluate!(p.drivers.T, atmos.T, t0)
            evaluate!(p.drivers.P, atmos.P, t0)
            evaluate!(p.drivers.q, atmos.q, t0)
            evaluate!(p.drivers.c_co2, atmos.c_co2, t0)
        end
        # Soil IC
        if enforce_constraints
            # get only the values over land
            T_atmos = Array(parent(p.drivers.T))[:]
            T_bounds = extrema(T_atmos[T_atmos .> sqrt(eps(FT))])
        else
            T_bounds = nothing
        end

        set_soil_initial_conditions!(
            Y,
            land.soil.domain.space.subsurface,
            ic_path,
            land.soil;
            T_bounds,
            enforce_constraints,
        )

        # SoilCO2 IC (requires soil state)
        if !isnothing(land.soilco2)
            set_soilco2_initial_conditions!(Y, p, land)
        end

        # Snow IC
        # Use soil temperature at top to set IC
        soil = land.soil
        ρc_s = ClimaLand.Soil.volumetric_heat_capacity.(
            min.(Y.soil.ϑ_l, soil.parameters.ν .- Y.soil.θ_i), # θ_l
            Y.soil.θ_i,
            soil.parameters.ρc_ds,
            soil.parameters.earth_param_set,
        )
        p.soil.T .= ClimaLand.Soil.temperature_from_ρe_int.(
            Y.soil.ρe_int,
            Y.soil.θ_i,
            ρc_s,
            soil.parameters.earth_param_set,
        )
        T_sfc = ClimaLand.Domains.top_center_to_surface(p.soil.T)
        p.snow.T .= T_sfc
        set_snow_initial_conditions!(
            Y,
            p,
            land.snow.domain.space.surface,
            ic_path,
            land.snow.parameters,
        )

        # Canopy component IC
        # The lake fraction is needed by the canopy ICs, which must not seed
        # canopy state where the canopy is masked out; the cache update sets it
        # again later.
        ClimaLand.set_lake_fraction!(p, land)
        # First determine if leaf water potential is in the file. If so, use
        # that to set the IC; otherwise choose steady state with the soil water.
        ds = NCDataset(ic_path, "r")
        variable_names = keys(ds)
        close(ds)
        if land.canopy.hydraulics isa ClimaLand.Canopy.PlantHydraulicsModel
            if "lwp" ∈ variable_names
                ψ_roots = SpaceVaryingInput(
                    ic_path,
                    "lwp",
                    land.canopy.domain.space.surface;
                    regridder_type,
                    regridder_kwargs = (;
                        extrapolation_bc,
                        interpolation_method,
                    ),
                )
            else
                @. p.soil.ψ = ClimaLand.Soil.pressure_head(
                    land.soil.parameters.hydrology_cm,
                    land.soil.parameters.θ_r,
                    Y.soil.ϑ_l,
                    land.soil.parameters.ν - Y.soil.θ_i,
                    land.soil.parameters.S_s,
                )
                ψ_roots = root_weighted_soil_potential(p.soil.ψ, land)
            end
            set_plant_water_from_potential!(
                Y.canopy.hydraulics.ϑ_l,
                land.canopy.hydraulics,
                ψ_roots,
            )
        else
            Y.canopy.hydraulics.ϑ_l .= 0
        end

        set_canopy_component_initial_conditions!(
            Y,
            p,
            land.canopy.energy,
            land.canopy,
        )
        set_canopy_component_initial_conditions!(
            Y,
            p,
            land.canopy.biomass,
            land.canopy;
            state_path = optimal_lai_state_path,
            t0,
        )
        set_canopy_component_initial_conditions!(
            Y,
            p,
            land.canopy.photosynthesis,
            land.canopy,
        )

        # Lake IC
        if !isnothing(land.lake)
            set_lake_initial_conditions!(Y, p, t0, land.lake)
        end
    end
    return set_land_ic!
end

"""
    make_set_initial_state_from_file(ic_path, land::SoilCanopyModel{FT}; enforce_constraints = false) where {FT}

Returns a function which takes (Y,p,t0,land) as arguments, and updates
the state Y in place with initial conditions from `ic_path`, a netCDF file.
Fields in the cache `p` are used as pre-allocated memory and are updated as
well, but this does not mean that the cache state is consitent with Y and t entirely.

Currently only tested and used for global simulations, but the same returned
function should work for column simulations.

The returned function is a closure for `ic_path`. It could also be for `land`, as
many other ClimaLand functions are, but we wish to preserve the argument `land`
in `set_ic!` for users who wish to define their own initial condition function,
which may require parameters, etc, stored in `land`.

If `enforce_constraints = true`, we ensure the soil water content is between porosity and the
residual value, and that the temperature is bounded to be within the extrema of the air temperature
at the surface.

It is assumed that in CoupledAtmosphere simulations that `p.drivers` has
been updated already.
"""
function make_set_initial_state_from_file(
    ic_path,
    land::SoilCanopyModel{FT};
    enforce_constraints = false,
) where {FT}
    function set_ic!(Y, p, t0, land)
        atmos = land.soil.boundary_conditions.top.atmos
        if atmos isa ClimaLand.PrescribedAtmosphere
            evaluate!(p.drivers.T, atmos.T, t0)
            evaluate!(p.drivers.P, atmos.P, t0)
            evaluate!(p.drivers.q, atmos.q, t0)
            evaluate!(p.drivers.c_co2, atmos.c_co2, t0)
        end

        if enforce_constraints
            # get only the values over land
            T_atmos = Array(parent(p.drivers.T))[:]
            T_bounds = extrema(T_atmos[T_atmos .> sqrt(eps(FT))])
        else
            T_bounds = nothing
        end

        set_soil_initial_conditions!(
            Y,
            land.soil.domain.space.subsurface,
            ic_path,
            land.soil;
            T_bounds,
            enforce_constraints,
        )

        # SoilCO2 IC (requires soil state)
        if !isnothing(land.soilco2)
            set_soilco2_initial_conditions!(Y, p, land)
        end

        # Canopy IC
        # First determine if leaf water potential is in the file. If so, use
        # that to set the IC; otherwise choose steady state with the soil water.
        ds = NCDataset(ic_path, "r")
        variable_names = keys(ds)
        close(ds)
        if land.canopy.hydraulics isa ClimaLand.Canopy.PlantHydraulicsModel
            if "lwp" ∈ variable_names
                ψ_roots = SpaceVaryingInput(
                    ic_path,
                    "lwp",
                    land.canopy.domain.space.surface;
                    regridder_type,
                    regridder_kwargs = (;
                        extrapolation_bc,
                        interpolation_method,
                    ),
                )
            else
                @. p.soil.ψ = ClimaLand.Soil.pressure_head(
                    land.soil.parameters.hydrology_cm,
                    land.soil.parameters.θ_r,
                    Y.soil.ϑ_l,
                    land.soil.parameters.ν - Y.soil.θ_i,
                    land.soil.parameters.S_s,
                )
                ψ_roots = root_weighted_soil_potential(p.soil.ψ, land)
            end
            set_plant_water_from_potential!(
                Y.canopy.hydraulics.ϑ_l,
                land.canopy.hydraulics,
                ψ_roots,
            )
        else
            Y.canopy.hydraulics.ϑ_l .= 0
        end
        # Canopy component IC
        # The lake fraction is needed by the canopy ICs, which must not seed
        # canopy state where the canopy is masked out; the cache update sets it
        # again later.
        ClimaLand.set_lake_fraction!(p, land)
        set_canopy_component_initial_conditions!(
            Y,
            p,
            land.canopy.energy,
            land.canopy,
        )
        set_canopy_component_initial_conditions!(
            Y,
            p,
            land.canopy.biomass,
            land.canopy;
            t0,
        )
        set_canopy_component_initial_conditions!(
            Y,
            p,
            land.canopy.photosynthesis,
            land.canopy,
        )
    end
    return set_ic!
end

"""
    make_set_initial_state_from_file(ic_path, model::ClimaLand.Soil.EnergyHydrology{FT}; enforce_constraints = false) where {FT}

Returns a function which takes (Y,p,t0,model) as arguments, and updates
the state Y in place with initial conditions from `ic_path`, a netCDF file.
Fields in the cache `p` are used as pre-allocated memory and are updated as
well, but this does not mean that the cache state is consitent with Y and t entirely.

Currently only tested and used for global simulations, but the same returned
function should work for column simulations.

The returned function is a closure for `ic_path`. It could also be for `model`, as
many other ClimaLand functions are, but we wish to preserve the argument `model`
in `set_ic!` for users who wish to define their own initial condition function,
which may require parameters, etc, stored in `model`.

If `enforce_constraints = true`, we ensure the soil water content is between porosity and the
residual value, and that the temperature is bounded to be within the extrema of the air temperature
at the surface.

It is assumed that in CoupledAtmosphere simulations that `p.drivers.T` has
been updated already.
"""
function make_set_initial_state_from_file(
    ic_path,
    model::ClimaLand.Soil.EnergyHydrology{FT};
    enforce_constraints = false,
) where {FT}
    function set_ic!(Y, p, t0, model)
        atmos = model.boundary_conditions.top.atmos
        if atmos isa ClimaLand.PrescribedAtmosphere
            evaluate!(p.drivers.T, atmos.T, t0)
        end
        if enforce_constraints
            # get only the values over land
            T_atmos = Array(parent(p.drivers.T))[:]
            T_bounds = extrema(T_atmos[T_atmos .> sqrt(eps(FT))])
        else
            T_bounds = nothing
        end
        set_soil_initial_conditions!(
            Y,
            model.domain.space.subsurface,
            ic_path,
            model;
            T_bounds,
            enforce_constraints,
        )
    end
    return set_ic!
end

# ECMWF HTESSEL Class-2 (Medium) van Genuchten parameters (Balsamo et al., 2009,
# Table 2), the retention curve of the ERA5-Land soil moisture `swvl`.
const _HTESSEL_ALPHA = 3.14        # m⁻¹
const _HTESSEL_N = 1.180
const _HTESSEL_NU = 0.439          # m³ m⁻³
const _HTESSEL_THETA_R = 0.010     # m³ m⁻³
# Bounds that keep the HTESSEL matric potential finite and negative.
const _HTESSEL_S_MIN = 1.0e-4
const _HTESSEL_S_MAX = 0.9999
const _HTESSEL_PSI_MIN = -1.0e6    # m

"""
    era5land_psi_matched_soil_water(swvl, cm, θ_r, ν)

Return the volumetric water content [m³ m⁻³] on the retention curve `cm`, with
residual water content `θ_r` and porosity `ν`, at the matric potential that the
ERA5-Land volumetric water content `swvl` has on the ECMWF HTESSEL Class-2
(Medium) van Genuchten curve (Balsamo et al., 2009, Table 2).

The HTESSEL matric potential is bounded below by `-1e6 m`. The result is capped
at `swvl`, so that soils more porous than the HTESSEL soil do not start wetter
than ERA5-Land.
"""
function era5land_psi_matched_soil_water(
    swvl::FT,
    cm,
    θ_r::FT,
    ν::FT,
) where {FT <: AbstractFloat}
    cm_H = ClimaLand.Soil.vanGenuchten{FT}(;
        α = FT(_HTESSEL_ALPHA),
        n = FT(_HTESSEL_N),
    )
    S_H = clamp(
        (swvl - FT(_HTESSEL_THETA_R)) / FT(_HTESSEL_NU - _HTESSEL_THETA_R),
        FT(_HTESSEL_S_MIN),
        FT(_HTESSEL_S_MAX),
    )
    ψ = max(ClimaLand.Soil.matric_potential(cm_H, S_H), FT(_HTESSEL_PSI_MIN))
    ϑ_ψ = θ_r + ClimaLand.Soil.inverse_matric_potential(cm, ψ) * (ν - θ_r)
    return clamp(min(ϑ_ψ, swvl), θ_r, ν)
end

"""
    set_canopy_water_from_root_soil_potential!(Y, land)

Set `Y.canopy.hydraulics.ϑ_l` in place to the plant water content in
equilibrium with the root-weighted soil pressure head, computed from
`Y.soil.ϑ_l` and `Y.soil.θ_i`.

The soil pressure head is clamped to `[-400, 0] m` before averaging over the
roots, so that frozen or very dry layers do not empty the canopy.
"""
function set_canopy_water_from_root_soil_potential!(Y, land)
    FT = eltype(Y.soil.ϑ_l)
    (; hydrology_cm, θ_r, ν, S_s) = land.soil.parameters
    ψ_soil = @. clamp(
        ClimaLand.Soil.pressure_head(
            hydrology_cm,
            θ_r,
            Y.soil.ϑ_l,
            ν - Y.soil.θ_i,
            S_s,
        ),
        FT(-400),
        FT(0),
    )
    ψ_roots = root_weighted_soil_potential(ψ_soil, land)
    set_plant_water_from_potential!(
        Y.canopy.hydraulics.ϑ_l,
        land.canopy.hydraulics,
        ψ_roots,
    )
    return nothing
end

"""
    make_set_initial_state_from_era5land(
        ic_path;
        regridder_type = :InterpolationsRegridder,
        extrapolation_bc = (
            Interpolations.Periodic(),
            Interpolations.Flat(),
            Interpolations.Flat(),
        ),
        interpolation_method = Interpolations.Linear(),
    )

Creates and returns a function `set_ic!(Y,p,t,model)` which updates `Y` in place with
the initial conditions from the file `ic_path`, which is assumed to be an nc file
using the naming convention of ERA5 Land.
These initial conditions are analytical for some variables and read in from file for others.

The input file `ic_path` is expected to contain the following variables:
- "tsn": snow temperature
- "swe": snow water equivalent
- "swvl": soil total water content
- "stl": soil temperature

The soil water content is set to the value with the same matric potential on
the retention curve of the soil model as `swvl` has on the retention curve of
the ERA5-Land soil model ([Balsamo2009](@citet)), without exceeding `swvl`.
With a `PlantHydraulicsModel`, the canopy water content starts in equilibrium
with the root-weighted soil water potential.

It is assumed that in CoupledAtmosphere simulations that `p.drivers` has
been updated already.
"""
function make_set_initial_state_from_era5land(
    ic_path;
    regridder_type = :InterpolationsRegridder,
    extrapolation_bc = (
        Interpolations.Periodic(),
        Interpolations.Flat(),
        Interpolations.Flat(),
    ),
    interpolation_method = Interpolations.Linear(),
)
    function set_ic!(Y, p, t, land)
        atmos = ClimaLand.get_drivers(land)[1]
        if atmos isa ClimaLand.PrescribedAtmosphere
            evaluate!(p.drivers.T, atmos.T, t)
            evaluate!(p.drivers.P, atmos.P, t)
            evaluate!(p.drivers.q, atmos.q, t)
            evaluate!(p.drivers.c_co2, atmos.c_co2, t)
        end
        domain = ClimaLand.get_domain(land)
        surface_space = domain.space.surface
        subsurface_space = domain.space.subsurface
        FT = eltype(Y.soil.ϑ_l)

        set_canopy_component_initial_conditions!(
            Y,
            p,
            land.canopy.energy,
            land.canopy,
        )
        set_canopy_component_initial_conditions!(
            Y,
            p,
            land.canopy.biomass,
            land.canopy;
            t0 = t,
        )
        set_canopy_component_initial_conditions!(
            Y,
            p,
            land.canopy.photosynthesis,
            land.canopy,
        )
        # Set snow T first to use in computing snow internal energy from IC file
        p.snow.T .= SpaceVaryingInput(
            ic_path,
            "tsn",
            surface_space;
            regridder_type,
            regridder_kwargs = (; extrapolation_bc, interpolation_method),
        )

        set_snow_initial_conditions!(
            Y,
            p,
            surface_space,
            ic_path,
            land.snow.parameters;
            regridder_type = regridder_type,
            extrapolation_bc = extrapolation_bc,
            interpolation_method = interpolation_method,
        )

        set_soil_initial_conditions_from_temperature_and_total_water!(
            Y,
            subsurface_space,
            ic_path,
            land.soil;
            regridder_type = regridder_type,
            extrapolation_bc = extrapolation_bc,
            interpolation_method = interpolation_method,
        )
        if !isnothing(land.soilco2)
            set_soilco2_initial_conditions!(Y, p, land)
        end
        if land.canopy.hydraulics isa ClimaLand.Canopy.PlantHydraulicsModel
            set_canopy_water_from_root_soil_potential!(Y, land)
        else
            Y.canopy.hydraulics.ϑ_l .= 0
        end
    end
    return set_ic!
end

"""
    set_soil_initial_conditions_from_temperature_and_total_water!(
        Y,
        subsurface_space,
        soil_ic_path,
        soil;
        water_varname = "swvl",
        temp_varname = "stl",
        regridder_type,
        extrapolation_bc,
        interpolation_method,
    )

Set `Y.soil.ϑ_l`, `Y.soil.θ_i`, and `Y.soil.ρe_int` in place from the ERA5-Land
total volumetric water content `water_varname` and temperature `temp_varname`
in the file `soil_ic_path`.

The total water content is first mapped onto the retention curve of `soil` with
`era5land_psi_matched_soil_water`, and then partitioned into liquid
water and ice by temperature.
"""
function set_soil_initial_conditions_from_temperature_and_total_water!(
    Y,
    subsurface_space,
    soil_ic_path,
    soil;
    water_varname = "swvl",
    temp_varname = "stl",
    regridder_type = regridder_type,
    extrapolation_bc = extrapolation_bc,
    interpolation_method = interpolation_method,
)
    total_water_content = SpaceVaryingInput(
        soil_ic_path,
        water_varname,
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    temperature = SpaceVaryingInput(
        soil_ic_path,
        temp_varname,
        subsurface_space;
        regridder_type,
        regridder_kwargs = (; extrapolation_bc, interpolation_method),
    )
    # The interpolation of gridded date to field is not mask aware.
    # This results in unphysical values along the coast.
    # To mitigate, we find the bounds of the land values in the data
    # (ocean values assumed set to zero),
    # and clip the interpolated field to lie within those bounds.
    raw_data = NCDataset(soil_ic_path)
    raw_temp_data = raw_data[temp_varname][:]
    FT = eltype(Y.soil.ϑ_l)
    T_bounds = FT.(extrema(raw_temp_data[raw_temp_data .> 0]))
    close(raw_data)
    temperature .= clip_to_bounds.(temperature, T_bounds[1], T_bounds[2])
    (; hydrology_cm, θ_r, ν, ρc_ds, earth_param_set) = soil.parameters
    total_water_content .= era5land_psi_matched_soil_water.(
        total_water_content,
        hydrology_cm,
        θ_r,
        ν,
    )
    _T_freeze = LP.T_freeze(earth_param_set)
    function liquid_soil_water(twc, T, θ_r, ν)
        if T > _T_freeze
            return twc
        else
            return θ_r
        end
    end

    Y.soil.ϑ_l .= liquid_soil_water.(total_water_content, temperature, θ_r, ν)
    Y.soil.θ_i .= total_water_content .- Y.soil.ϑ_l

    Y.soil.ϑ_l .= enforce_residual_constraint.(Y.soil.ϑ_l, θ_r)
    Y.soil.ϑ_l .= enforce_porosity_constraint.(Y.soil.ϑ_l, ν)
    Y.soil.θ_i .=
        enforce_residual_constraint.(Y.soil.θ_i, eltype(Y.soil.θ_i)(0))
    Y.soil.θ_i .= enforce_porosity_constraint.(Y.soil.ϑ_l, Y.soil.θ_i, ν)
    ρc_s = ClimaLand.Soil.volumetric_heat_capacity.(
        Y.soil.ϑ_l,
        Y.soil.θ_i,
        ρc_ds,
        earth_param_set,
    )
    Y.soil.ρe_int .= ClimaLand.Soil.volumetric_internal_energy.(
        Y.soil.θ_i,
        ρc_s,
        temperature,
        earth_param_set,
    )
    return nothing
end

"""
    make_set_initial_state_from_file(ic_path, model::ClimaLand.Bucket.BucketModel)

Returns a function which takes (Y,p,t0,model) as arguments, and updates
the state Y of the `BucketModel` in place with initial conditions from
`ic_path`, a path to a netCDF file with variables `W`, `Ws`, `T`, and `S`.

The returned function is a closure for `ic_path` and `model`.
"""
function make_set_initial_state_from_file(
    ic_path,
    land::ClimaLand.Bucket.BucketModel,
)
    function set_ic!(Y, p, t0, land)
        ds = NCDataset(ic_path)
        has_all_variables = all(key -> haskey(ds, key), ["W", "Ws", "T", "S"])
        @assert has_all_variables "The bucket iniital condition file is expected to contain the variables W, Ws, T, and S (read documentation about requirements)."
        close(ds)

        domain = land.domain
        surface_space = domain.space.surface
        subsurface_space = domain.space.subsurface

        Y.bucket.W .= SpaceVaryingInput(
            ic_path,
            "W",
            surface_space;
            regridder_type,
            regridder_kwargs = (; extrapolation_bc,),
        )
        Y.bucket.Ws .= SpaceVaryingInput(
            ic_path,
            "Ws",
            surface_space;
            regridder_type,
            regridder_kwargs = (; extrapolation_bc,),
        )
        Y.bucket.T .= SpaceVaryingInput(
            ic_path,
            "T",
            subsurface_space;
            regridder_type,
            regridder_kwargs = (; extrapolation_bc,),
        )
        Y.bucket.σS .= SpaceVaryingInput(
            ic_path,
            "S",
            surface_space;
            regridder_type,
            regridder_kwargs = (; extrapolation_bc,),
        )
        FT = eltype(Y.bucket.W)
        # clip negative values from horizontal regridding
        Y.bucket.σS .= max.(Y.bucket.σS, FT(0))
        Y.bucket.W .= max.(Y.bucket.W, FT(0))
        Y.bucket.Ws .= max.(Y.bucket.Ws, FT(0))
        # ensure initial storage < bucket capacity
        Y.bucket.W .= min.(Y.bucket.W, land.parameters.W_f)
    end
    return set_ic!
end


"""
    make_set_initial_state_from_atmos_and_parameters(
               land::ClimaLand.Bucket.BucketModel
    )

Returns a function set_ic!(Y,p,t0,bucket) which sets the bucket initial conditions like:
Y.bucket.W .= bucket.parameters.W_f
Y.bucket.Ws .= 0
Y.bucket.σS .= 0
Y.bucket.T .= p.drivers.T # at every level

It is assumed that in CoupledAtmosphere simulations that `p.drivers.T` has
been updated already.
"""
function make_set_initial_state_from_atmos_and_parameters(
    land::ClimaLand.Bucket.BucketModel,
)
    function set_ic!(Y, p, t0, land)
        if land.atmos isa ClimaLand.PrescribedAtmosphere
            evaluate!(p.drivers.T, land.atmos.T, t0)
        end
        Y.bucket.W .= land.parameters.W_f
        Y.bucket.Ws .= 0
        Y.bucket.σS .= 0
        # Broadcasting over the data extrudes the surface temperature over every
        # level in one kernel. The `zero` term contributes nothing but makes the
        # spaces match
        ClimaCore.Fields.field_values(Y.bucket.T) .=
            ClimaCore.Fields.field_values(p.drivers.T) .+
            zero.(ClimaCore.Fields.field_values(Y.bucket.T))
    end
    return set_ic!
end


"""
    make_set_initial_state_from_atmos_and_parameters(land::LandModel{FT}) where {FT}

Returns a function which takes (Y,p,t0,land) as arguments, and updates
the state Y in place with initial conditions from parameter values and the
atmospheric temperature.

It is assumed that in CoupledAtmosphere simulations that `p.drivers` has
been updated already.
"""
function make_set_initial_state_from_atmos_and_parameters(
    land::LandModel{FT},
) where {FT}
    function set_ic!(Y, p, t0, land)
        atmos = ClimaLand.get_drivers(land)[1]
        earth_param_set = ClimaLand.get_earth_param_set(land.soil)
        if atmos isa ClimaLand.PrescribedAtmosphere
            evaluate!(p.drivers.T, atmos.T, t0)
            evaluate!(p.drivers.P, atmos.P, t0)
            evaluate!(p.drivers.q, atmos.q, t0)
            evaluate!(p.drivers.c_co2, atmos.c_co2, t0)
        end
        (; θ_r, ν, ρc_ds) = land.soil.parameters
        @. Y.soil.ϑ_l = θ_r + (ν - θ_r) * FT(0.95)
        Y.soil.θ_i .= FT(0.0)
        ρc_s = ClimaLand.Soil.volumetric_heat_capacity.(
            Y.soil.ϑ_l,
            Y.soil.θ_i,
            ρc_ds,
            earth_param_set,
        )
        Y.soil.ρe_int .= ClimaLand.Soil.volumetric_internal_energy.(
            Y.soil.θ_i,
            ρc_s,
            p.drivers.T,
            earth_param_set,
        )

        # SoilCO2 IC (requires soil state)
        if !isnothing(land.soilco2)
            set_soilco2_initial_conditions!(Y, p, land)
        end

        Y.snow.S .= FT(0)
        Y.snow.S_l .= FT(0)
        Y.snow.U .= FT(0)

        # Canopy component IC
        # The lake fraction is needed by the canopy ICs, which must not seed
        # canopy state where the canopy is masked out; the cache update sets it
        # again later.
        ClimaLand.set_lake_fraction!(p, land)
        if land.canopy.hydraulics isa ClimaLand.Canopy.PlantHydraulicsModel
            Y.canopy.hydraulics.ϑ_l .= land.canopy.hydraulics.parameters.ν
        else
            Y.canopy.hydraulics.ϑ_l .= 0
        end

        set_canopy_component_initial_conditions!(
            Y,
            p,
            land.canopy.energy,
            land.canopy,
        )
        set_canopy_component_initial_conditions!(
            Y,
            p,
            land.canopy.biomass,
            land.canopy;
            t0,
        )
        set_canopy_component_initial_conditions!(
            Y,
            p,
            land.canopy.photosynthesis,
            land.canopy,
        )

        # Lake IC
        if !isnothing(land.lake)
            set_lake_initial_conditions!(Y, p, t0, land.lake)
        end
    end
    return set_ic!
end

"""
    make_set_initial_state_from_atmos_and_parameters(land::SoilCanopyModel{FT}) where {FT}

Returns a function which takes (Y,p,t0,land) as arguments, and updates
the state Y in place with initial conditions from parameter values and the
atmospheric temperature.

It is assumed that in CoupledAtmosphere simulations that `p.drivers` has
been updated already.
"""
function make_set_initial_state_from_atmos_and_parameters(
    land::SoilCanopyModel{FT},
) where {FT}
    function set_ic!(Y, p, t0, land)
        atmos = ClimaLand.get_drivers(land)[1]
        earth_param_set = ClimaLand.get_earth_param_set(land.soil)
        if atmos isa ClimaLand.PrescribedAtmosphere
            evaluate!(p.drivers.T, atmos.T, t0)
            evaluate!(p.drivers.P, atmos.P, t0)
            evaluate!(p.drivers.q, atmos.q, t0)
            evaluate!(p.drivers.c_co2, atmos.c_co2, t0)
        end
        (; θ_r, ν, ρc_ds) = land.soil.parameters
        @. Y.soil.ϑ_l = θ_r + (ν - θ_r) / 2
        Y.soil.θ_i .= FT(0.0)
        ρc_s = ClimaLand.Soil.volumetric_heat_capacity.(
            Y.soil.ϑ_l,
            Y.soil.θ_i,
            ρc_ds,
            earth_param_set,
        )
        Y.soil.ρe_int .= ClimaLand.Soil.volumetric_internal_energy.(
            Y.soil.θ_i,
            ρc_s,
            p.drivers.T,
            earth_param_set,
        )

        # SoilCO2 IC (requires soil state)
        if !isnothing(land.soilco2)
            set_soilco2_initial_conditions!(Y, p, land)
        end

        # Canopy component IC
        if land.canopy.hydraulics isa ClimaLand.Canopy.PlantHydraulicsModel
            Y.canopy.hydraulics.ϑ_l .= land.canopy.hydraulics.parameters.ν
        else
            Y.canopy.hydraulics.ϑ_l .= 0
        end

        set_canopy_component_initial_conditions!(
            Y,
            p,
            land.canopy.energy,
            land.canopy,
        )
        set_canopy_component_initial_conditions!(
            Y,
            p,
            land.canopy.biomass,
            land.canopy;
            t0,
        )
        set_canopy_component_initial_conditions!(
            Y,
            p,
            land.canopy.photosynthesis,
            land.canopy,
        )

    end
    return set_ic!
end

"""
    set_lake_initial_conditions!(Y, p, t0, model::ClimaLand.InlandWater.SlabLakeModel{FT}) where {FT}

Set initial conditions for the slab lake model.

The lake energy is initialised using the atmospheric temperature (`p.drivers.T`),
We assume that this has already
been updated in the case where the atmosphere model is a CoupledAtmosphere.
"""
function set_lake_initial_conditions!(
    Y,
    p,
    t0,
    model::ClimaLand.InlandWater.SlabLakeModel{FT},
) where {FT}
    atmos = model.boundary_conditions.atmos
    if atmos isa ClimaLand.PrescribedAtmosphere
        evaluate!(p.drivers.T, atmos.T, t0)
    end
    @. Y.lake.U = ClimaLand.InlandWater.lake_energy_from_temperature(
        p.drivers.T,
        model.parameters,
    )
    return nothing
end
