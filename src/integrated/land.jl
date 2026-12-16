using ClimaUtilities.TimeManager: ITime
export LandModel
"""
    struct LandModel{
        FT,
        MM <: Union{Soil.Biogeochemistry.SoilCO2Model{FT}, Nothing},
        SM <: Soil.EnergyHydrology{FT},
        VM <: Canopy.CanopyModel{FT},
        SnM <: Snow.SnowModel{FT},
        LM <: Union{InlandWater.SlabLakeModel{FT}, Nothing},
    } <: AbstractLandModel{FT}
        "The soil microbe model to be used, or `nothing` if no soil microbe model is used"
        soilco2::MM
        "The soil model to be used"
        soil::SM
        "The canopy model to be used"
        canopy::VM
        "The snow model to be used"
        snow::SnM
        "The slab lake model to be used, or `nothing` if no lake model is used"
        lake::LM
        "Whether to add prognostic and diagnostic vars for conservation"
        conservation::Bool
    end

A concrete type of land model used for simulating systems with
soil, canopy, snow, soilco2, and optionally a slab lake.

# Fields
- `soilco2`: The soil CO2 model (can be nothing)
- `soil`: The soil model
- `canopy`: The canopy model
- `snow`: The snow model
- `lake`: The lake model (can be nothing)

If you would like to add additional variables for tracking conservation, 
set `conservation` to true.
$(DocStringExtensions.FIELDS)
"""
mutable struct LandModel{
    FT,
    MM <: Union{Soil.Biogeochemistry.SoilCO2Model{FT}, Nothing},
    SM <: Soil.EnergyHydrology{FT},
    VM <: Canopy.CanopyModel{FT},
    SnM <: Snow.SnowModel{FT},
    LM <: Union{InlandWater.SlabLakeModel{FT}, Nothing},
} <: AbstractLandModel{FT}
    const soilco2::MM
    const soil::SM
    const canopy::VM
    const snow::SnM
    const lake::LM
    "Whether to add prognostic and diagnostic vars for conservation"
    const conservation::Bool
    function LandModel{FT}(
        canopy::VM,
        snow::SnM,
        soil::SM,
        soilco2::MM,
        lake::LM;
        conservation = false,
    ) where {
        FT,
        MM <: Union{Soil.Biogeochemistry.SoilCO2Model{FT}, Nothing},
        SM <: Soil.EnergyHydrology{FT},
        VM <: Canopy.CanopyModel{FT},
        SnM <: Snow.SnowModel{FT},
        LM <: Union{InlandWater.SlabLakeModel{FT}, Nothing},
    }
        prognostic_land_components = if !isnothing(soilco2) && !isnothing(lake)
            (:canopy, :lake, :snow, :soil, :soilco2)
        elseif !isnothing(soilco2)
            (:canopy, :snow, :soil, :soilco2)
        elseif !isnothing(lake)
            (:canopy, :lake, :snow, :soil)
        else
            (:canopy, :snow, :soil)
        end
        top_soil_bc = soil.boundary_conditions.top
        canopy_bc = canopy.boundary_conditions
        snow_bc = snow.boundary_conditions

        # Integrated model checks
        @assert top_soil_bc.prognostic_land_components ==
                prognostic_land_components
        @assert canopy_bc.prognostic_land_components ==
                prognostic_land_components
        @assert snow_bc.prognostic_land_components == prognostic_land_components

        @assert top_soil_bc.atmos == canopy_bc.atmos
        @assert top_soil_bc.radiation == canopy_bc.radiation
        @assert top_soil_bc.atmos == snow_bc.atmos
        @assert top_soil_bc.radiation == snow_bc.radiation

        @assert Domains.obtain_surface_domain(soil.domain) == canopy.domain
        @assert snow.domain == canopy.domain

        @assert soil.parameters.earth_param_set == canopy.earth_param_set
        @assert soil.parameters.earth_param_set ==
                snow.parameters.earth_param_set
        if !isnothing(soilco2)
            @assert (PrognosticSoilOrganicCarbon{FT}() in soilco2.sources) ==
                    (canopy.biomass isa Canopy.PrognosticCarbonModel) "The soil CO2 model must include PrognosticSoilOrganicCarbon if and only if the canopy carries carbon pools (PrognosticCarbonModel)"
        end

        # Check that soil moisture stress parameters are consistent between canopy and soil
        check_moisture_stress_thresholds(
            canopy.soil_moisture_stress,
            soil.parameters,
        )

        # LandModel-specific checks
        # Runoff and sublimation are also automatically included in the soil model
        @assert RootExtraction{FT}() in soil.sources
        @assert Soil.PhaseChange{FT}() in soil.sources
        @assert canopy_bc.ground isa PrognosticGroundConditions{FT}
        comparison = PrognosticMet(soil.parameters)
        # soilco2 checks, if present
        if !isnothing(soilco2)
            @assert top_soil_bc.atmos == soilco2.drivers.atmos
            @assert Domains.obtain_surface_domain(soilco2.domain) ==
                    canopy.domain
            @assert soilco2.drivers.met isa PrognosticMet
            @assert soil.parameters.earth_param_set ==
                    soilco2.parameters.earth_param_set
            # check_land_equality allocates, and should only be used in initialization
            for property in propertynames(soilco2.drivers.met)
                check_land_equality(
                    getproperty(soilco2.drivers.met, property),
                    getproperty(comparison, property),
                )
            end
        end

        # Lake checks, if present
        if !isnothing(lake)
            @assert lake.domain == canopy.domain
            @assert lake.parameters.earth_param_set ==
                    soil.parameters.earth_param_set
            @assert lake.boundary_conditions.prognostic_land_components ==
                    prognostic_land_components

        end

        return new{FT, MM, SM, VM, SnM, LM}(
            soilco2,
            soil,
            canopy,
            snow,
            lake,
            conservation,
        )
    end
end

"""
    LandModel{FT}(
        forcing,
        LAI,
        toml_dict::CP.ParamDict,
        domain::Union{
            ClimaLand.Domains.Column,
            ClimaLand.Domains.SphericalShell,
            ClimaLand.Domains.HybridBox,
        },
        Δt;
        prognostic_land_components = (:canopy, :snow, :soil),
        land_use = LandUse(
            Domains.obtain_surface_domain(domain).space.surface,
            toml_dict,
        ),
        soil = Soil.EnergyHydrology{FT}(
            domain,
            forcing,
            toml_dict;
            prognostic_land_components,
            additional_sources = (ClimaLand.RootExtraction{FT}(),),
            irrigation = land_use_irrigation(land_use),
        ),
        biomass = nothing,
        interception = Canopy.NoCanopyInterception{FT}(),
        canopy = Canopy.CanopyModel{FT}(
            Domains.obtain_surface_domain(domain),
            (;
                atmos = forcing.atmos,
                radiation = forcing.radiation,
                ground = ClimaLand.PrognosticGroundConditions{FT}(),
            ),
            LAI,
            toml_dict;
            prognostic_land_components,
            soil_moisture_stress = Canopy.PiecewiseMoistureStressModel{FT}(domain, toml_dict; soil_params = (;ν = soil.parameters.ν, θ_r = soil.parameters.θ_r, hydrology_cm = soil.parameters.hydrology_cm)),
            biomass = isnothing(biomass) ? Canopy.PrescribedBiomassModel{FT}(Domains.obtain_surface_domain(domain), LAI, Canopy.modis_max_lai(Domains.obtain_surface_domain(domain).space.surface), toml_dict) : biomass,
            hydraulics = Canopy.SteadyStateModel{FT}(),
            interception,
        ),
        soilco2 = :soilco2 in prognostic_land_components ?
                Soil.Biogeochemistry.SoilCO2Model{FT}(
            domain,
            Soil.Biogeochemistry.SoilDrivers(
                PrognosticMet(soil.parameters),
                forcing.atmos,
            ),
            toml_dict;
            sources = soilco2_sources(canopy.biomass),
        ) : nothing,
        snow = Snow.SnowModel(
            FT,
            ClimaLand.Domains.obtain_surface_domain(domain),
            forcing,
            toml_dict,
            Δt;
            prognostic_land_components,
        ),
        lake = :lake in prognostic_land_components ?
           InlandWater.SlabLakeModel(
            FT,
            Domains.obtain_surface_domain(domain),
            forcing,
            toml_dict;
            prognostic_land_components,
        ) : nothing,
         conservation = false
    ) where {FT}

A convenience constructor for setting up the default LandModel,
where all the parameterizations and parameter values are set to default values
or passed in via the `toml_dict`. The boundary conditions of all models
correspond to `forcing` with the atmosphere, as specified by `forcing`, a NamedTuple
of the form (;atmos, radiation), with `atmos` an AbstractAtmosphericDriver and `radiation`
and AbstractRadiativeDriver. The leaf area index `LAI` must be provided (prescribed)
as a TimeVaryingInput, and the domain must be a ClimaLand domain with a vertical extent.
Finally, since the snow model requires the timestep, that is a required argument as well.

By default, no soilco2 model is included; to include the default, include `:soilco2` in the
`prognostic_land_components` keyword argument. Similarly, to include the default slab lake model for
inland water points, include `:lake` in `prognostic_land_components`.

If you wish to include a lake or soilco2 model which is not the default, provide the model as a keyword
argument and add :lake, :soilco2 to `prognostic_land_components`.

A biomass model other than the default `PrescribedBiomassModel`, e.g. a
`PrognosticCarbonModel`, can be passed as `biomass`, which the default canopy then uses; a
`canopy` passed with it must use that same biomass model. With a `PrognosticCarbonModel`,
the default soilco2 model receives the litter of the canopy carbon pools, which makes its
soil organic carbon prognostic (`PrognosticSoilOrganicCarbon`).

By default, the land model has the land use of `LandUse(surface_space, toml_dict)`: the
irrigation of the irrigated crops of the CLM5 surface data (`DemandIrrigation`), which the
default soil receives at its surface like rain. The prescribed LAI already includes the
crops. Pass `land_use = nothing` for no land use. A `soil` passed in is used as is, so it
has irrigation only if built with an `irrigation`.

The default canopy does not intercept rain; pass, e.g.,
`interception = Canopy.CanopyInterceptionModel{FT}(toml_dict, Δt)` for a canopy that
stores rain and evaporates it from its wet leaves and stems.

Also by default the additional prognostic variables for tracking conservation are not added.
"""
function LandModel{FT}(
    forcing,
    LAI,
    toml_dict::CP.ParamDict,
    domain::Union{
        ClimaLand.Domains.Column,
        ClimaLand.Domains.SphericalShell,
        ClimaLand.Domains.HybridBox,
    },
    Δt;
    prognostic_land_components = (:canopy, :snow, :soil),
    land_use = LandUse(
        Domains.obtain_surface_domain(domain).space.surface,
        toml_dict,
    ),
    soil = Soil.EnergyHydrology{FT}(
        domain,
        forcing,
        toml_dict;
        prognostic_land_components,
        additional_sources = (ClimaLand.RootExtraction{FT}(),),
        irrigation = land_use_irrigation(land_use),
    ),
    biomass = nothing,
    interception = Canopy.NoCanopyInterception{FT}(),
    canopy = Canopy.CanopyModel{FT}(
        Domains.obtain_surface_domain(domain),
        (;
            atmos = forcing.atmos,
            radiation = forcing.radiation,
            ground = ClimaLand.PrognosticGroundConditions{FT}(),
        ),
        LAI,
        toml_dict;
        prognostic_land_components,
        soil_moisture_stress = Canopy.PiecewiseMoistureStressModel{FT}(
            domain,
            toml_dict;
            soil_params = (;
                ν = soil.parameters.ν,
                θ_r = soil.parameters.θ_r,
                hydrology_cm = soil.parameters.hydrology_cm,
            ),
        ),
        biomass = isnothing(biomass) ?
                  Canopy.PrescribedBiomassModel{FT}(
            Domains.obtain_surface_domain(domain),
            LAI,
            Canopy.modis_max_lai(
                Domains.obtain_surface_domain(domain).space.surface,
            ),
            toml_dict,
        ) : biomass,
        hydraulics = Canopy.SteadyStateModel{FT}(),
        interception,
    ),
    soilco2 = :soilco2 in prognostic_land_components ?
              Soil.Biogeochemistry.SoilCO2Model{FT}(
        domain,
        Soil.Biogeochemistry.SoilDrivers(
            PrognosticMet(soil.parameters),
            forcing.atmos,
        ),
        toml_dict;
        sources = soilco2_sources(canopy.biomass),
    ) : nothing,
    snow = Snow.SnowModel(
        FT,
        ClimaLand.Domains.obtain_surface_domain(domain),
        forcing,
        toml_dict,
        Δt;
        prognostic_land_components,
    ),
    lake = :lake in prognostic_land_components ?
           InlandWater.SlabLakeModel(
        FT,
        Domains.obtain_surface_domain(domain),
        forcing,
        toml_dict;
        prognostic_land_components,
    ) : nothing,
    conservation = false,
) where {FT}
    isnothing(biomass) ||
        canopy.biomass === biomass ||
        error("The `canopy` does not use the `biomass` passed with it")
    return LandModel{FT}(canopy, snow, soil, soilco2, lake; conservation)
end


"""
    LandModel{FT}(
        forcing,
        toml_dict::CP.ParamDict,
        domain::Union{
            ClimaLand.Domains.Column,
            ClimaLand.Domains.SphericalShell,
            ClimaLand.Domains.HybridBox,
        },
        Δt;
        prognostic_land_components = (:canopy, :snow, :soil),
        land_use = LandUse(
            Domains.obtain_surface_domain(domain).space.surface,
            toml_dict,
        ),
        soil = Soil.EnergyHydrology{FT}(
            domain,
            forcing,
            toml_dict;
            prognostic_land_components,
            additional_sources = (ClimaLand.RootExtraction{FT}(),),
            irrigation = land_use_irrigation(land_use),
        ),
        biomass = nothing,
        interception = Canopy.NoCanopyInterception{FT}(),
        canopy = Canopy.CanopyModel{FT}(
            Domains.obtain_surface_domain(domain),
            (;
                atmos = forcing.atmos,
                radiation = forcing.radiation,
                ground = ClimaLand.PrognosticGroundConditions{FT}(),
            ),
            toml_dict;
            prognostic_land_components,
            soil_moisture_stress = Canopy.PiecewiseMoistureStressModel{FT}(domain, toml_dict; soil_params = (;ν = soil.parameters.ν, θ_r = soil.parameters.θ_r, hydrology_cm = soil.parameters.hydrology_cm)),
            biomass = isnothing(biomass) ? Canopy.ZhouOptimalLAIModel{FT}(Domains.obtain_surface_domain(domain), toml_dict; cropland = land_use_cropland(land_use, Domains.obtain_surface_domain(domain).space.surface)) : biomass,
            hydraulics = Canopy.SteadyStateModel{FT}(),
            interception,
        ),
        soilco2 = :soilco2 in prognostic_land_components ?
                Soil.Biogeochemistry.SoilCO2Model{FT}(
            domain,
            Soil.Biogeochemistry.SoilDrivers(
                PrognosticMet(soil.parameters),
                forcing.atmos,
            ),
            toml_dict;
            sources = soilco2_sources(canopy.biomass),
        ) : nothing,
        snow = Snow.SnowModel(
            FT,
            ClimaLand.Domains.obtain_surface_domain(domain),
            forcing,
            toml_dict,
            Δt;
            prognostic_land_components,
        ),
        lake = :lake in prognostic_land_components ?
           InlandWater.SlabLakeModel(
            FT,
            Domains.obtain_surface_domain(domain),
            forcing,
            toml_dict;
            prognostic_land_components,
        ) : nothing,
    conservation = false
    ) where {FT}

A convenience constructor for setting up the default LandModel using prognostic (modeled) LAI
via the `ZhouOptimalLAIModel`. This is identical to the LAI-prescribing constructor, except
that `LAI` is not a required argument and the default canopy model does not take an LAI as input.
Instead it uses `ZhouOptimalLAIModel` for the biomass component instead of `PrescribedBiomassModel`.
A different biomass model, e.g. a `ZhouOptimalLAIModel` with a prescribed tree share, or a
`PrognosticCarbonModel`, can be passed as `biomass`, which the default canopy then uses; a
`canopy` passed with it must use that same biomass model. With a `PrognosticCarbonModel`,
the default soilco2 model receives the litter of the canopy carbon pools.

By default, the land model has the land use of `LandUse(surface_space, toml_dict)`: the
irrigation of the irrigated crops of the CLM5 surface data (`DemandIrrigation`), which the
default soil receives at its surface like rain, and, in the default
`ZhouOptimalLAIModel`, crops with the MODIS climatological LAI and the crop fraction of
the CLM5 surface data (`Canopy.CroplandLAI`). Pass `land_use = nothing` for no land use.
The land use only sets the default soil and biomass models: a `soil`, `canopy` or
`biomass` passed in is used as is, so a soil has irrigation only if built with an
`irrigation`, and an optimal LAI model passed as `biomass` has crops only if built with a
`cropland`.

See also the constructor `LandModel{FT}(forcing, LAI, toml_dict, domain, Δt; ...)` for
the version that uses prescribed LAI from a `TimeVaryingInput`.

The default canopy does not intercept rain; pass, e.g.,
`interception = Canopy.CanopyInterceptionModel{FT}(toml_dict, Δt)` for a canopy that
stores rain and evaporates it from its wet leaves and stems.

Also by default the additional prognostic variables for tracking conservation are not added.
"""
function LandModel{FT}(
    forcing,
    toml_dict::CP.ParamDict,
    domain::Union{
        ClimaLand.Domains.Column,
        ClimaLand.Domains.SphericalShell,
        ClimaLand.Domains.HybridBox,
    },
    Δt;
    prognostic_land_components = (:canopy, :snow, :soil),
    land_use = LandUse(
        Domains.obtain_surface_domain(domain).space.surface,
        toml_dict,
    ),
    soil = Soil.EnergyHydrology{FT}(
        domain,
        forcing,
        toml_dict;
        prognostic_land_components,
        additional_sources = (ClimaLand.RootExtraction{FT}(),),
        irrigation = land_use_irrigation(land_use),
    ),
    biomass = nothing,
    interception = Canopy.NoCanopyInterception{FT}(),
    canopy = Canopy.CanopyModel{FT}(
        Domains.obtain_surface_domain(domain),
        (;
            atmos = forcing.atmos,
            radiation = forcing.radiation,
            ground = ClimaLand.PrognosticGroundConditions{FT}(),
        ),
        toml_dict;
        prognostic_land_components,
        soil_moisture_stress = Canopy.PiecewiseMoistureStressModel{FT}(
            domain,
            toml_dict;
            soil_params = (;
                ν = soil.parameters.ν,
                θ_r = soil.parameters.θ_r,
                hydrology_cm = soil.parameters.hydrology_cm,
            ),
        ),
        biomass = isnothing(biomass) ?
                  Canopy.ZhouOptimalLAIModel{FT}(
            Domains.obtain_surface_domain(domain),
            toml_dict;
            cropland = land_use_cropland(
                land_use,
                Domains.obtain_surface_domain(domain).space.surface,
            ),
        ) : biomass,
        hydraulics = Canopy.SteadyStateModel{FT}(),
        interception,
    ),
    soilco2 = :soilco2 in prognostic_land_components ?
              Soil.Biogeochemistry.SoilCO2Model{FT}(
        domain,
        Soil.Biogeochemistry.SoilDrivers(
            PrognosticMet(soil.parameters),
            forcing.atmos,
        ),
        toml_dict;
        sources = soilco2_sources(canopy.biomass),
    ) : nothing,
    snow = Snow.SnowModel(
        FT,
        ClimaLand.Domains.obtain_surface_domain(domain),
        forcing,
        toml_dict,
        Δt;
        prognostic_land_components,
    ),
    lake = :lake in prognostic_land_components ?
           InlandWater.SlabLakeModel(
        FT,
        Domains.obtain_surface_domain(domain),
        forcing,
        toml_dict;
        prognostic_land_components,
    ) : nothing,
    conservation = false,
) where {FT}
    isnothing(biomass) ||
        canopy.biomass === biomass ||
        error("The `canopy` does not use the `biomass` passed with it")
    return LandModel{FT}(canopy, snow, soil, soilco2, lake; conservation)
end


"""
    ClimaLand.land_components(land::LandModel)

Returns the prognostic components of the `LandModel`.
"""
function ClimaLand.land_components(land::LM) where {LM <: LandModel}
    possible_land_components = Tuple(sort([propertynames(land)...])) # in Julia1.10, Tuples are immutable so we cannot sort the tuple returned by propertynames directly
    return Tuple([
        n for n in possible_land_components if
        (!(getproperty(land, n) isa Nothing) && n != :conservation)
    ])
end

"""
    lsm_aux_vars(m::LandModel)

The names of the additional auxiliary variables that are
included in the land model.
"""
function lsm_aux_vars(m::LandModel)
    base = (
        :snow_T_bot,
        :root_extraction,
        :root_energy_extraction,
        :LW_u,
        :SW_u,
        :scratch1,
        :scratch2,
        :scratch3,
        :excess_water_flux,
        :excess_heat_flux,
        :ground_heat_flux,
        :effective_soil_sfc_T,
        :sfc_scratch,
        :subsfc_scratch,
        :effective_soil_sfc_depth,
        :T_sfc,
        :ϵ_sfc,
        :α_sfc,
        :α_ground,
        :bare_soil_fraction,
        :lake_fraction,
        :screen_level_sums,
        :ground_liquid_precipitation,
    )
    base =
        has_root_dryness_norm(m.canopy) ? (base..., :root_dryness_norm) : base
    base =
        has_soil_litter_input(m.canopy.biomass) ?
        (base..., :soil_litter_input) : base
    if m.conservation
        return (base..., :total_water, :total_energy, :lai_tendency)
    else
        return base
    end
end


"""
    lsm_aux_types(m::LandModel)

The types of the additional auxiliary variables that are
included in the land model.
"""
function lsm_aux_types(m::LandModel{FT}) where {FT}
    base = (
        FT,
        FT,
        FT,
        FT,
        FT,
        FT,
        FT,
        FT,
        FT,
        FT,
        FT,
        FT,
        FT,
        FT,
        FT,
        FT,
        FT,
        FT,
        NamedTuple{(:PAR, :NIR), Tuple{FT, FT}},
        FT,
        FT,
        NamedTuple{(:weighted, :total), Tuple{FT, FT}},
        FT,
    )
    base = has_root_dryness_norm(m.canopy) ? (base..., FT) : base
    base = has_soil_litter_input(m.canopy.biomass) ? (base..., FT) : base
    if m.conservation
        return (base..., FT, FT, FT)
    else
        return base
    end
end

"""
    lsm_aux_domain_names(m::LandModel)

The domain names of the additional auxiliary variables that are
included in the land model.
"""
function lsm_aux_domain_names(m::LandModel)
    base = (
        :surface,
        :subsurface,
        :subsurface,
        :surface,
        :surface,
        :surface,
        :surface,
        :surface,
        :surface,
        :surface,
        :surface,
        :surface,
        :surface,
        :subsurface,
        :surface,
        :surface,
        :surface,
        :surface,
        :surface,
        :surface,
        :surface,
        :surface,
        :surface,
    )
    base = has_root_dryness_norm(m.canopy) ? (base..., :surface) : base
    base =
        has_soil_litter_input(m.canopy.biomass) ? (base..., :subsurface) : base
    if m.conservation
        return (base..., :surface, :surface, :surface)
    else
        return base
    end
end

function initialize_prognostic(
    model::LandModel{FT},
    coords::NamedTuple,
) where {FT}
    components = land_components(model)
    Y_state_list = map(components) do (component)
        submodel = getproperty(model, component)
        getproperty(initialize_prognostic(submodel, coords), component)
    end
    if model.conservation
        conservation_vars = (:∫F_vol_liq_water_dt, :∫F_vol_e_dt)
        conservation_types = (FT, FT)
        conservation_domain_names = (:surface, :surface)
        conservation_state_list = initialize_vars(
            conservation_vars,
            conservation_types,
            conservation_domain_names,
            coords,
            :conservation_check,
        )
        Y = ClimaCore.Fields.FieldVector(;
            NamedTuple{(components..., conservation_vars...)}((
                Y_state_list...,
                conservation_state_list.conservation_check...,
            ))...,
        )
    else
        Y = ClimaCore.Fields.FieldVector(;
            NamedTuple{(components...,)}((Y_state_list...,))...,
        )
    end

    return Y
end

"""
    make_update_boundary_fluxes(
        land::LandModel{FT, MM, SM, RM, SnM},
    ) where {
        FT,
        MM <: Soil.Biogeochemistry.SoilCO2Model{FT},
        SM <: Soil.RichardsModel{FT},
        RM <: Canopy.CanopyModel{FT}
        SnM <: Snow.SnowModel{FT}
        }

A method which makes a function; the returned function
updates the additional auxiliary variables for the integrated model,
as well as updates the boundary auxiliary variables for all component
models.

This function is called each ode function evaluation, prior to the tendency function
evaluation.
"""
function make_update_boundary_fluxes(
    land::LandModel{FT, MM, SM, RM, SnM, LM},
) where {
    FT,
    MM <: Union{Soil.Biogeochemistry.SoilCO2Model{FT}, Nothing},
    SM <: Soil.EnergyHydrology{FT},
    RM <: Canopy.CanopyModel{FT},
    SnM <: Snow.SnowModel{FT},
    LM <: Union{InlandWater.SlabLakeModel{FT}, Nothing},
}
    update_soil_bf! = make_update_boundary_fluxes(land.soil)
    update_soilco2_bf! =
        isnothing(land.soilco2) ? Returns(nothing) :
        make_update_boundary_fluxes(land.soilco2)
    update_snow_bf! = make_update_boundary_fluxes(land.snow)
    update_lake_bf! =
        isnothing(land.lake) ? Returns(nothing) :
        make_update_boundary_fluxes(land.lake)

    NVTX.@annotate function update_boundary_fluxes!(p, Y, t)
        # The canopy turbulent fluxes come first: the ground skin solves in
        # lsm_radiant_energy_fluxes! read the canopy-air state they produce
        Canopy.canopy_turbulent_fluxes!(p, land.canopy, Y, t)
        # Demand irrigation needs the transpiration; the soil fluxes below use it
        update_irrigation!(
            p,
            land.soil.boundary_conditions.top.irrigation,
            t,
            land.soil.parameters.earth_param_set,
        )

        # update root extraction
        # For steady state plant hydraulics, this requires transpiration to be computed first, above
        update_root_extraction!(p, Y, t, land) # defined in src/integrated/soil_canopy_root_interactions.jl
        update_soil_litter_input!(p, Y, t, land) # defined in src/integrated/soil_canopy_carbon_interactions.jl

        # Radiation - updates Rn for soil, lake, snow also
        lsm_radiant_energy_fluxes!(
            p,
            land,
            land.canopy.radiative_transfer,
            Y,
            t,
        )
        # Compute the ground heat flux in place:
        update_soil_snow_ground_heat_flux!(
            p,
            Y,
            land.soil.parameters,
            land.snow.parameters,
            land.soil.domain,
            FT,
        )
        #Now update snow boundary conditions, which rely on the ground heat flux
        update_snow_bf!(p, Y, t)

        # Now we have access to the actual applied and initially computed fluxes for snow
        @. p.excess_water_flux =
            (p.snow.total_water_flux - p.snow.applied_water_flux)
        @. p.excess_heat_flux =
            (p.snow.total_energy_flux - p.snow.applied_energy_flux)

        # Update lake sediment heat flux (soil-lake interaction) and then
        # the lake surface boundary fluxes. Sediment heat flux must be computed
        # before the soil BC, which uses p.lake.sediment_heat_flux.
        # the following do nothing if no lake is modelled.
        update_lake_sediment_heat_flux!(p, land.lake, land.soil)
        update_lake_bf!(p, Y, t)

        # Now we can update the soil BC, and use the precomputed excess
        # fluxes from snow in that function in order to ensure conservation.
        update_soil_bf!(p, Y, t)
        # Add in lake sediment flux if appropriate
        update_soil_heat_flux_with_lake_sediment_flux!(
            p.soil.top_bc.heat,
            p,
            land.lake,
        )

        # Update the canopy root fluxes
        Canopy.canopy_root_fluxes!(p, land.canopy, Y, t)
        # Update soil CO2
        update_soilco2_bf!(p, Y, t)
    end
    return update_boundary_fluxes!
end

function make_update_implicit_cache(
    land::LandModel{FT, MM, SM, RM, SnM, LM},
) where {
    FT,
    MM <: Union{Soil.Biogeochemistry.SoilCO2Model{FT}, Nothing},
    SM <: Soil.EnergyHydrology{FT},
    RM <: Canopy.CanopyModel{FT},
    SnM <: Snow.SnowModel{FT},
    LM <: Union{InlandWater.SlabLakeModel{FT}, Nothing},
}
    # We assume/know that the lake and snow models do not have any implicit variables.
    update_imp_aux_soil! = make_update_implicit_aux(land.soil)
    update_imp_aux_soilco2! =
        isnothing(land.soilco2) ? Returns(nothing) :
        make_update_implicit_aux(land.soilco2)
    update_imp_aux_canopy! = make_update_implicit_aux(land.canopy)
    update_imp_bf_soil! = make_update_implicit_boundary_fluxes(land.soil)
    update_imp_bf_soilco2! =
        isnothing(land.soilco2) ? Returns(nothing) :
        make_update_implicit_boundary_fluxes(land.soilco2)
    update_imp_bf_canopy! = make_update_implicit_boundary_fluxes(land.canopy)
    NVTX.@annotate function update_implicit_cache!(p, Y, t)
        update_imp_aux_soil!(p, Y, t)
        update_imp_aux_soilco2!(p, Y, t)
        update_imp_aux_canopy!(p, Y, t)
        # Implicit Radiation terms
        implicit_radiant_energy_fluxes!(
            p,
            land,
            land.canopy.radiative_transfer,
            Y,
            t,
        )
        # Effective (radiative) land properties
        set_eff_land_radiation_properties!(
            p,
            land.soil.parameters.earth_param_set,
        )
        update_imp_bf_soil!(p, Y, t)
        update_imp_bf_soilco2!(p, Y, t)
        update_imp_bf_canopy!(p, Y, t)
    end
    return update_implicit_cache!
end

"""
    lsm_radiant_energy_fluxes!(p,land::LandModel{FT},
                                canopy_radiation::Canopy.AbstractRadiationModel{FT},
                                Y,
                                t,
                                ) where {FT}


A function which computes the net radiation at the ground surface
give the canopy radiation model, as well as the outgoing radiation,
and the net canopy radiation.

Returns the correct radiative fluxes for bare ground in the case
where the canopy LAI is zero. Note also that this serves the role of
`canopy_radiant_energy_fluxes!`, which computes the net canopy radiation
when the Canopy is run in standalone mode.
"""
NVTX.@annotate function lsm_radiant_energy_fluxes!(
    p,
    land::LandModel,
    canopy_radiation::Canopy.AbstractRadiationModel,
    Y,
    t,
)
    canopy = land.canopy
    snow = land.snow
    earth_param_set = canopy.earth_param_set
    _σ = LP.Stefan(earth_param_set)
    LW_d = p.drivers.LW_d

    T_canopy = ClimaLand.Canopy.canopy_temperature(canopy.energy, canopy, Y, p)

    α_soil_PAR = p.soil.PAR_albedo
    α_soil_NIR = p.soil.NIR_albedo
    ϵ_soil = ClimaLand.surface_emissivity(land.soil, Y, p)

    α_snow_NIR = p.snow.α_snow
    α_snow_PAR = p.snow.α_snow
    ϵ_snow = land.snow.parameters.ϵ_snow

    # in W/m^2
    LW_d_canopy = p.scratch1
    LW_u_soil = p.scratch2
    LW_u_snow = p.scratch3
    LW_net_canopy = p.canopy.radiative_transfer.LW_n
    SW_net_canopy = p.canopy.radiative_transfer.SW_n
    R_net_soil = p.soil.R_n
    R_net_snow = p.snow.R_n
    LW_u = p.LW_u
    SW_u = p.SW_u
    par_d = p.canopy.radiative_transfer.par_d
    nir_d = p.canopy.radiative_transfer.nir_d
    f_abs_par = p.canopy.radiative_transfer.par.abs
    f_abs_nir = p.canopy.radiative_transfer.nir.abs
    f_refl_par = p.canopy.radiative_transfer.par.refl
    f_refl_nir = p.canopy.radiative_transfer.nir.refl
    f_trans_par = p.canopy.radiative_transfer.par.trans
    f_trans_nir = p.canopy.radiative_transfer.nir.trans
    # in total: d - u = CANOPY_ABS + (1-α_ground)*CANOPY_TRANS
    # SW_u  = reflected par + reflected nir
    @. SW_u = par_d * f_refl_par + f_refl_nir * nir_d

    # net canopy
    @. SW_net_canopy = f_abs_par * par_d + f_abs_nir * nir_d

    # net radiative flux for soil = -((1-α)*trans for par and nir)
    @. R_net_soil .= -(
        f_trans_nir * nir_d * (1 - α_soil_NIR) +
        f_trans_par * par_d * (1 - α_soil_PAR)
    )

    @. R_net_snow .= -(
        f_trans_nir * nir_d * (1 - α_snow_NIR) +
        f_trans_par * par_d * (1 - α_snow_PAR)
    ) #at this point, R_net_snow equals the SW_net for evaluating the snow surface temperature

    ϵ_canopy = p.canopy.radiative_transfer.ϵ # this takes into account LAI/SAI

    # Working through the math, this satisfies: LW_d - LW_u = LW_c + LW_soil + LW_snow
    @. LW_d_canopy = ((1 - ϵ_canopy) * LW_d + ϵ_canopy * _σ * T_canopy^4) # double checked

    # The snow and soil surfaces below the canopy exchange with the air at the
    # sub-canopy reference height, with the wind there; bare ground is forced
    # as a standalone surface
    forcing = ground_forcing(land, Y, p)
    Snow.update_surf_temp!(
        snow,
        snow.parameters.surf_temp,
        R_net_snow,
        LW_d_canopy,
        Y,
        p,
        t;
        forcing...,
    )

    # Solve for the soil skin temperature, T_soil, and the soil turbulent fluxes
    # at it; the snow-soil ground heat flux uses the top cell temperature
    Soil.update_soil_surface_temperature!(
        land.soil,
        R_net_soil, # at this point, R_net_soil equals the SW_net of the soil
        LW_d_canopy,
        Y,
        p,
        t;
        forcing...,
    )

    T_soil = ClimaLand.component_temperature(land.soil, Y, p)
    T_snow = ClimaLand.component_temperature(land.snow, Y, p)

    @. LW_u_soil = ϵ_soil * _σ * T_soil^4 + (1 - ϵ_soil) * LW_d_canopy # double checked
    @. LW_u_snow = ϵ_snow * _σ * T_snow^4 + (1 - ϵ_snow) * LW_d_canopy # identical to soil, checked
    @. R_net_soil -= ϵ_soil * LW_d_canopy - ϵ_soil * _σ * T_soil^4 # double checked
    @. R_net_snow -= ϵ_snow * LW_d_canopy - ϵ_snow * _σ * T_snow^4 # identical to soil, checked
    LW_u_lake = p.sfc_scratch
    # updates lake p.lake.R_n and LW_u_lake
    update_lake_radiative_fluxes!(land.lake, p, LW_u_lake, LW_d_canopy, _σ)
    LW_u_ground =
        ground_lw_upwelling(land.lake, p, LW_u_soil, LW_u_snow, LW_u_lake)
    @. LW_net_canopy =
        ϵ_canopy * LW_d - 2 * ϵ_canopy * _σ * T_canopy^4 +
        ϵ_canopy * LW_u_ground
    @. LW_u = (1 - ϵ_canopy) * LW_u_ground + ϵ_canopy * _σ * T_canopy^4
end

"""
    implicit_radiant_energy_fluxes!(p,land::LandModel{FT},
                                    canopy_radiation::Canopy.AbstractRadiationModel{FT},
                                    Y,
                                    t,
                                    ) where {FT}


A function which updates terms which depend on canopy temperature
and are implicit.
"""
NVTX.@annotate function implicit_radiant_energy_fluxes!(
    p,
    land::LandModel{FT},
    canopy_radiation::Canopy.AbstractRadiationModel{FT},
    Y,
    t,
) where {FT}
    canopy = land.canopy
    earth_param_set = canopy.earth_param_set
    _σ = LP.Stefan(earth_param_set)
    LW_d = p.drivers.LW_d

    ϵ_canopy = p.canopy.radiative_transfer.ϵ # this takes into account LAI/SAI
    T_canopy = ClimaLand.Canopy.canopy_temperature(canopy.energy, canopy, Y, p)

    ϵ_soil = ClimaLand.surface_emissivity(land.soil, Y, p)
    T_soil = ClimaLand.component_temperature(land.soil, Y, p)

    ϵ_snow = land.snow.parameters.ϵ_snow
    T_snow = ClimaLand.component_temperature(land.snow, Y, p)

    # in W/m^2
    LW_d_canopy = p.scratch1
    LW_u_soil = p.scratch2
    LW_u_snow = p.scratch3
    LW_net_canopy = p.canopy.radiative_transfer.LW_n
    LW_u = p.LW_u

    # Working through the math, this satisfies: LW_d - LW_u = LW_c + LW_soil + LW_snow
    @. LW_d_canopy = ((1 - ϵ_canopy) * LW_d + ϵ_canopy * _σ * T_canopy^4) # double checked

    @. LW_u_soil = ϵ_soil * _σ * T_soil^4 + (1 - ϵ_soil) * LW_d_canopy # double checked
    @. LW_u_snow = ϵ_snow * _σ * T_snow^4 + (1 - ϵ_snow) * LW_d_canopy # identical to soil, checked
    LW_u_lake = p.sfc_scratch
    # updates lake p.lake.R_n and LW_u_lake
    if land.lake isa Nothing
        LW_u_lake .= 0
    else
        ϵ_lake = land.lake.parameters.emissivity
        T_lake = p.lake.T
        @. LW_u_lake = ϵ_lake * _σ * T_lake^4 + (1 - ϵ_lake) * LW_d_canopy
    end
    LW_u_ground =
        ground_lw_upwelling(land.lake, p, LW_u_soil, LW_u_snow, LW_u_lake)
    @. LW_net_canopy =
        ϵ_canopy * LW_d - 2 * ϵ_canopy * _σ * T_canopy^4 +
        ϵ_canopy * LW_u_ground
    @. LW_u = (1 - ϵ_canopy) * LW_u_ground + ϵ_canopy * _σ * T_canopy^4
end

function make_exp_tendency(land::LandModel)
    components = land_components(land)
    compute_exp_tendency_list =
        map(x -> make_compute_exp_tendency(getproperty(land, x)), components)
    update_cache! = make_update_cache(land)
    NVTX.@annotate function exp_tendency!(dY, Y, p, t)
        update_cache!(p, Y, t)
        for f! in compute_exp_tendency_list
            f!(dY, Y, p, t)
        end
        if land.conservation
            FT = FTfromY(Y)
            runoff = Soil.Runoff.get_total_runoff(
                land.soil.boundary_conditions.top.runoff,
                Y,
                p,
            )
            lai_prev = p.canopy.biomass.lai_prev
            lai_tendency = p.lai_tendency
            # Estimate the time derivative dLAI/dt using Euler/backward difference
            # Is there a better place to get dt?
            @. lai_tendency =
                (p.canopy.biomass.area_index.leaf-lai_prev)/land.snow.parameters.Δt
            effective_height = Canopy.hydraulic_height(
                p,
                Y,
                land.canopy.hydraulics,
                land.canopy,
            )
            lai_contribution = p.scratch3
            @. lai_contribution =
                lai_tendency * Y.canopy.hydraulics.ϑ_l * effective_height
            irrigation = something(
                ground_irrigation(
                    p,
                    land.soil.boundary_conditions.top.irrigation,
                ),
                FT(0),
            )
            @. dY.∫F_vol_liq_water_dt = -(
                p.drivers.P_snow +
                p.drivers.P_liq +
                irrigation +
                runoff +
                p.snow.turbulent_fluxes.vapor_flux *
                p.snow.snow_cover_fraction +
                p.bare_soil_fraction * (
                    p.soil.turbulent_fluxes.vapor_flux_liq +
                    p.soil.turbulent_fluxes.vapor_flux_ice
                ) +
                p.canopy.turbulent_fluxes.vapor_flux -
                p.soil.bottom_bc.water
            )
            @. dY.∫F_vol_liq_water_dt += lai_contribution
            atmos = land.snow.boundary_conditions.atmos
            e_flux_falling_snow = energy_flux_falling_snow(
                atmos,
                p,
                land.snow.parameters.earth_param_set,
            )
            e_flux_falling_rain = energy_flux_falling_rain(
                atmos,
                p,
                land.snow.parameters.earth_param_set,
            )
            e_flux_irrigation = @. lazy(
                irrigation_energy_flux(
                    irrigation,
                    p.drivers.T,
                    land.soil.parameters.earth_param_set,
                ),
            )
            bc = land.soil.boundary_conditions.top
            liquid_influx = Soil.compute_liquid_influx(
                p,
                land.soil,
                Val(bc.prognostic_land_components),
            )
            e_flux_ground_rain =
                ground_rain_energy_flux(p, land.soil.parameters.earth_param_set)
            runoff_energy_flux = @. lazy(
                -1 *
                (
                    1 - Soil.compute_infiltration_fraction(
                        p.soil.infiltration,
                        liquid_influx,
                    )
                ) *
                (
                    e_flux_ground_rain * p.bare_soil_fraction +
                    p.snow.energy_runoff * p.snow.snow_cover_fraction +
                    e_flux_irrigation
                ),
            )
            energy_subsurface_runoff =
                :R_ess ∈ propertynames(p.soil) ? p.soil.R_ess : FT(0)
            @. dY.∫F_vol_e_dt = -(
                e_flux_falling_snow +
                e_flux_falling_rain +
                e_flux_irrigation +
                runoff_energy_flux +
                (
                    p.snow.turbulent_fluxes.lhf +
                    p.snow.turbulent_fluxes.shf +
                    p.snow.R_n
                ) * p.snow.snow_cover_fraction +
                p.bare_soil_fraction * (
                    p.soil.turbulent_fluxes.lhf +
                    p.soil.turbulent_fluxes.shf +
                    p.soil.R_n
                ) - p.canopy.radiative_transfer.SW_n -
                p.soil.bottom_bc.heat + energy_subsurface_runoff
            )
            if !(land.lake isa Nothing)
                @. dY.∫F_vol_e_dt +=
                    -p.lake_fraction * (
                        p.lake.turbulent_fluxes.shf +
                        p.lake.turbulent_fluxes.lhf +
                        p.lake.R_n +
                        p.lake.runoff_energy_flux
                    )
                @. dY.∫F_vol_liq_water_dt +=
                    -p.lake_fraction *
                    (p.lake.turbulent_fluxes.vapor_flux + p.lake.runoff)
            end
        end

    end
    return exp_tendency!
end

function make_compute_imp_tendency(land::LandModel)
    components = land_components(land)
    compute_imp_tendency_list =
        map(x -> make_compute_imp_tendency(getproperty(land, x)), components)
    function imp_tendency!(dY, Y, p, t)
        for f! in compute_imp_tendency_list
            f!(dY, Y, p, t)
        end
        if land.conservation
            @. dY.∫F_vol_e_dt = -(
                p.canopy.turbulent_fluxes.shf + p.canopy.turbulent_fluxes.lhf -
                p.canopy.radiative_transfer.LW_n
            )
            Tc = ClimaLand.Canopy.canopy_temperature(
                land.canopy.energy,
                land.canopy,
                Y,
                p,
            )
            lai_contribution = p.scratch3
            # This assumes that d(SAI)/dt = 0
            @. lai_contribution =
                p.lai_tendency * land.canopy.energy.parameters.ac_canopy * Tc
            @. dY.∫F_vol_e_dt += lai_contribution
        end
    end
    return imp_tendency!
end

function make_compute_jacobian(land::LandModel{FT}) where {FT}
    components = land_components(land)
    compute_jacobian_function_list =
        map(x -> make_compute_jacobian(getproperty(land, x)), components)
    function compute_jacobian!(jacobian, Y, p, dtγ, t)
        for f! in compute_jacobian_function_list
            f!(jacobian, Y, p, dtγ, t)
        end
        if land.conservation
            (; matrix) = jacobian

            # The derivative of the residual with respect to the prognostic variable
            area_index = p.canopy.biomass.area_index
            ac_canopy = land.canopy.energy.parameters.ac_canopy
            ∂lhf∂T = p.canopy.turbulent_fluxes.∂lhf∂T
            ∂shf∂T = p.canopy.turbulent_fluxes.∂shf∂T
            ∂LW_n∂T = p.canopy.energy.∂LW_n∂T
            ∂Xres∂T = matrix[@name(∫F_vol_e_dt), @name(canopy.energy.T)]
            @. ∂Xres∂T =
                float(dtγ) * DiagonalMatrixRow((∂LW_n∂T - ∂shf∂T - ∂lhf∂T))
        end

    end
    return compute_jacobian!
end

### Extensions of existing functions to account for prognostic soil/canopy
"""
    soil_boundary_fluxes!(
        bc::AtmosDrivenFluxBC{<:PrescribedAtmosphere, <:PrescribedRadiativeFluxes},
        prognostic_land_components::Val{(:canopy, :snow, :soil,:soilco2,)},
        soil::EnergyHydrology{FT},
        Y,
        p,
        t,
    ) where {FT}

A method of `ClimaLand.Soil.soil_boundary_fluxes!` which is used for
integrated land surface models; this computes and returns the net
energy and water flux at the surface of the soil for use as boundary
conditions when a canopy and Soil CO2  model is also included, though only
the presence of the canopy modifies the soil BC.
"""
NVTX.@annotate function soil_boundary_fluxes!(
    bc::AtmosDrivenFluxBC,
    prognostic_land_components::Union{
        Val{(:canopy, :snow, :soil, :soilco2)},
        Val{(:canopy, :snow, :soil)},
        Val{(:canopy, :lake, :snow, :soil, :soilco2)},
        Val{(:canopy, :lake, :snow, :soil)},
    },
    soil::EnergyHydrology,
    Y,
    p,
    t,
)
    # The soil turbulent fluxes were computed with the skin temperature in
    # `lsm_radiant_energy_fluxes!`
    # Liquid influx is a combination of precipitation and snowmelt in general
    liquid_influx =
        Soil.compute_liquid_influx(p, soil, prognostic_land_components)
    # This partitions the influx into runoff and infiltration
    Soil.update_infiltration_water_flux!(
        p,
        bc.runoff,
        liquid_influx,
        Y,
        t,
        soil,
    )
    # This computes the energy of the infiltrating water
    infiltration_energy_flux = Soil.compute_infiltration_energy_flux(
        p,
        bc.runoff,
        bc.atmos,
        prognostic_land_components,
        liquid_influx,
        soil,
        Y,
        t,
    )
    @. p.soil.top_bc.water =
        p.soil.infiltration +
        p.excess_water_flux +
        p.bare_soil_fraction * p.soil.turbulent_fluxes.vapor_flux_liq
    # The actual boundary condition is a mix of liquid water infiltration and
    # evaporation. The infiltration already has accounted for snow cover fraction,
    # because the influx it is computed from has accounted for that.
    # The last term, `excess water flux`, arises when snow melts in a timestep but
    # has a nonzero sublimation which was applied for the entire step.

    @. p.soil.top_bc.heat =
        p.bare_soil_fraction * (
            p.soil.R_n +
            p.soil.turbulent_fluxes.lhf +
            p.soil.turbulent_fluxes.shf
        ) +
        p.excess_heat_flux +
        p.snow.snow_cover_fraction * p.ground_heat_flux +
        infiltration_energy_flux
    return nothing
end

"""
   compute_liquid_influx(p,
            model,
            prognostic_land_components::Union{
                Val{(:canopy, :snow, :soil, :soilco2)},
                Val{(:canopy, :snow, :soil)},
            },
    )

Returns the liquid water volume flux at the surface of the soil: the water leaving the
snowpack and the rain below the canopy on snow-free ground
(`p.ground_liquid_precipitation`), plus the irrigation of the soil (`ground_irrigation`).
"""
function Soil.compute_liquid_influx(
    p,
    model,
    prognostic_land_components::Union{
        Val{(:canopy, :snow, :soil, :soilco2)},
        Val{(:canopy, :snow, :soil)},
        Val{(:canopy, :lake, :snow, :soil, :soilco2)},
        Val{(:canopy, :lake, :snow, :soil)},
    },
)
    influx = @. lazy(
        p.snow.water_runoff * p.snow.snow_cover_fraction +
        p.bare_soil_fraction * p.ground_liquid_precipitation,
    )
    return add_irrigation_influx(
        influx,
        model.boundary_conditions.top.irrigation,
        p,
    )
end

"""
    ground_rain_energy_flux(p, earth_param_set)

The energy flux (W m^-2, negative into the land) of the rain below the canopy,
`p.ground_liquid_precipitation`, at the air temperature.
"""
ground_rain_energy_flux(p, earth_param_set) = @. lazy(
    Soil.volumetric_internal_energy_liq(p.drivers.T, earth_param_set) *
    p.ground_liquid_precipitation,
)

"""
    Canopy.ground_water_input(p, prognostic_land_components)

The water input of the moist growing season of `ZhouOptimalLAIModel` in a land model
with snow: the liquid water input of the soil, rain on snow-free ground and the water
leaving the snowpack, without the irrigation, which waters crops rather than the
natural vegetation.
"""
Canopy.ground_water_input(
    p,
    prognostic_land_components::Union{
        Val{(:canopy, :snow, :soil, :soilco2)},
        Val{(:canopy, :snow, :soil)},
        Val{(:canopy, :lake, :snow, :soil, :soilco2)},
        Val{(:canopy, :lake, :snow, :soil)},
    },
) = Soil.compute_liquid_influx(p, nothing, Val((:snow, :soil)))

"""
    compute_infiltration_energy_flux(
        p,
        runoff,
        atmos,
        prognostic_land_components:Union{
            Val{(:canopy, :snow, :soil, :soilco2)},
            Val{(:canopy, :snow, :soil)},
            Val{(:canopy, :lake, :snow, :soil, :soilco2)},
            Val{(:canopy, :lake, :snow, :soil)},
            },
        liquid_influx,
        model::EnergyHydrology,
        Y,
        t,
    )

Computes the energy associated with infiltration of
liquid water into the soil, as the soil+snow integrated model does, but with the rain
below the canopy, plus the energy of the irrigation that infiltrates.
"""
function Soil.compute_infiltration_energy_flux(
    p,
    runoff,
    atmos,
    prognostic_land_components::Union{
        Val{(:canopy, :snow, :soil, :soilco2)},
        Val{(:canopy, :snow, :soil)},
        Val{(:canopy, :lake, :snow, :soil, :soilco2)},
        Val{(:canopy, :lake, :snow, :soil)},
    },
    liquid_influx,
    model::EnergyHydrology,
    Y,
    t,
)
    earth_param_set = model.parameters.earth_param_set
    infiltration_fraction = @. lazy(
        Soil.compute_infiltration_fraction(p.soil.infiltration, liquid_influx),
    )
    e_flux_ground_rain = ground_rain_energy_flux(p, earth_param_set)
    infiltration_energy_flux = @. lazy(
        infiltration_fraction * (
            e_flux_ground_rain * p.bare_soil_fraction +
            p.snow.energy_runoff * p.snow.snow_cover_fraction
        ),
    )
    return add_irrigation_infiltration_energy(
        infiltration_energy_flux,
        model.boundary_conditions.top.irrigation,
        p,
        liquid_influx,
        model.parameters.earth_param_set,
    )
end

NVTX.@annotate function snow_boundary_fluxes!(
    bc::Snow.AtmosDrivenSnowBC,
    prognostic_land_components::Union{
        Val{(:canopy, :snow, :soil, :soilco2)},
        Val{(:canopy, :snow, :soil)},
        Val{(:canopy, :lake, :snow, :soil, :soilco2)},
        Val{(:canopy, :lake, :snow, :soil)},
    },
    model::SnowModel{FT},
    Y,
    p,
    t,
) where {FT}

    #In this integrated version, the surface temperature and turbulent fluxes
    #are instead set in the previous function call, in
    #lsm_radiant_energy_fluxes!().

    P_snow = p.drivers.P_snow
    P_liq = p.ground_liquid_precipitation

    @. p.snow.total_water_flux =
        P_snow * (1 - p.lake_fraction) +
        (P_liq + p.snow.turbulent_fluxes.vapor_flux - p.snow.water_runoff) *
        p.snow.snow_cover_fraction
    @. p.snow.liquid_water_flux =
        (
            P_liq + p.snow.turbulent_fluxes.vapor_flux * p.snow.q_l -
            p.snow.water_runoff
        ) * p.snow.snow_cover_fraction

    e_flux_falling_snow = Snow.energy_flux_falling_snow(
        bc.atmos,
        p,
        model.parameters.earth_param_set,
    )
    e_flux_falling_rain =
        ground_rain_energy_flux(p, model.parameters.earth_param_set)

    # positive fluxes are TOWARDS atmos, but R_n positive if snow absorbs energy
    @. p.snow.total_energy_flux =
        e_flux_falling_snow * (1 - p.lake_fraction) +
        (
            p.snow.turbulent_fluxes.lhf +
            p.snow.turbulent_fluxes.shf +
            p.snow.R_n - p.snow.energy_runoff - p.ground_heat_flux +
            e_flux_falling_rain
        ) * p.snow.snow_cover_fraction
    return nothing
end


function ClimaLand.Soil.sublimation_source(
    prognostic_land_components::Union{
        Val{(:canopy, :snow, :soil, :soilco2)},
        Val{(:canopy, :snow, :soil)},
        Val{(:canopy, :lake, :snow, :soil, :soilco2)},
        Val{(:canopy, :lake, :snow, :soil)},
    },
    FT,
)
    return PartialAreaSoilSublimation{FT}()
end

"""
    ClimaLand.get_drivers(model::LandModel)

Returns the "drivers", or forcing variables, for the LandModel.

These consist of atmospheric and radiative forcing.
"""
function ClimaLand.get_drivers(model::LandModel)
    return (
        model.canopy.boundary_conditions.atmos,
        model.canopy.boundary_conditions.radiation,
    )
end

"""
    ClimaLand.surface_albedo(::LandModel, Y, p)

Returns the surface albedo for the land model, which is computed
from the ratio of the upwelling and downwelling shortwave radiation.
"""
ClimaLand.surface_albedo(::LandModel, Y, p) = p.α_sfc
ClimaLand.surface_albedo_par(::LandModel, Y, p) =
    p.canopy.radiative_transfer.par.refl
ClimaLand.surface_albedo_nir(::LandModel, Y, p) =
    p.canopy.radiative_transfer.nir.refl

"""
    make_set_initial_cache(model::LandModel)

Creates the function with arguments (p,Y0,t0) that updates the cache
`p` with initial values corresponding to Y0 and t0.

We require a different method from the default because the lake fraction must be set before the cache is updated.
"""
function make_set_initial_cache(model::LandModel)
    drivers = get_drivers(model)
    update_drivers! = make_update_drivers(drivers)
    update_cache! = make_update_cache(model)
    function set_initial_cache!(p, Y0, t0)
        update_drivers!(p, t0)
        set_lake_fraction!(p, model)
        update_cache!(p, Y0, t0)
    end
    return set_initial_cache!
end

"""
    bare_soil_fraction(p, snow, lake::Nothing)

Returns the bare soil fraction of 1-snow cover fraction when no lakes are modelled.
"""
bare_soil_fraction(p, snow, lake::Nothing) =
    @. lazy(1 - p.snow.snow_cover_fraction)

"""
    update_lake_sediment_heat_flux!(p, lake::Nothing, soil)

Compute the sediment heat flux between the lake and the top soil layer.
"""
update_lake_sediment_heat_flux!(p, ::Nothing, soil) = nothing

"""
    update_soil_heat_flux_with_lake_sediment_flux!(energy_bc, p, lake::Nothing)

Does not alter the energy flux boundary condition of the soil model if no lake is present.
"""
update_soil_heat_flux_with_lake_sediment_flux!(energy_bc, p, lake::Nothing) =
    nothing

"""
    update_ground_albedo_PAR!(p, Y, soil, snow, lake::Nothing)

Computes the ground albedo in the PAR band when no lake is present.
"""
function update_ground_albedo_PAR!(p, Y, soil, snow, lake::Nothing)
    snow_frac = p.snow.snow_cover_fraction
    α_soil = p.soil.PAR_albedo
    α_snow = p.snow.α_snow
    @. p.α_ground.PAR = p.bare_soil_fraction * α_soil + snow_frac * α_snow
end

"""
    update_ground_albedo_NIR!(p, Y, soil, snow, lake::Nothing)

Computes the ground albedo in the NIR band when no lake is present.
"""
function update_ground_albedo_NIR!(p, Y, soil, snow, lake::Nothing)
    snow_frac = p.snow.snow_cover_fraction
    α_soil = p.soil.NIR_albedo
    α_snow = p.snow.α_snow
    @. p.α_ground.NIR = p.bare_soil_fraction * α_soil + snow_frac * α_snow
end

"""
    update_lake_radiative_fluxes!(lake::Nothing, p, LW_u_lake, LW_d_canopy, _σ)

Does nothing when no lake is present.
"""
function update_lake_radiative_fluxes!(
    lake::Nothing,
    p,
    LW_u_lake,
    LW_d_canopy,
    _σ,
)
    return nothing
end

"""
    ground_lw_upwelling(lake::Nothing, p, LW_u_soil, LW_u_snow, LW_u_lake)

Return the area-weighted ground LW upwelling flux when no lake is modelled.
"""
function ground_lw_upwelling(lake::Nothing, p, LW_u_soil, LW_u_snow, LW_u_lake)
    snow_frac = p.snow.snow_cover_fraction
    return @. lazy(p.bare_soil_fraction * LW_u_soil + snow_frac * LW_u_snow)
end

function make_update_aux(land::LandModel)
    update_soil_aux! = make_update_aux(land.soil)
    update_soilco2_aux! =
        isnothing(land.soilco2) ? Returns(nothing) :
        make_update_aux(land.soilco2)
    update_canopy_aux! = make_update_aux(land.canopy)
    update_snow_aux! = make_update_aux(land.snow)
    update_lake_aux! =
        isnothing(land.lake) ? Returns(nothing) : make_update_aux(land.lake)
    NVTX.@annotate function update_aux!(p, Y, t)        # we require the following ordering so that soil and snow albedo fields
        # in p are updated to the current step, so that they can be used by the canopy
        # to compute shortwave radiation
        # In principle radiation, GPP, etc should be computed as a flux in boundary_fluxes,
        # and then we would not have this ordering requirement.
        update_soil_aux!(p, Y, t)
        update_snow_aux!(p, Y, t)
        update_lake_aux!(p, Y, t)
        # update the bare soil fraction
        p.bare_soil_fraction .= bare_soil_fraction(p, land.snow, land.lake)
        # Update albedo for the canopy
        update_ground_albedo_PAR!(p, Y, land.soil, land.snow, land.lake)
        update_ground_albedo_NIR!(p, Y, land.soil, land.snow, land.lake)
        # Update the canopy and soil co2
        update_canopy_aux!(p, Y, t)
        # Rain below the canopy, for the snow, soil, and lake
        p.ground_liquid_precipitation .=
            Canopy.ground_liquid_precipitation(p, land.canopy.interception)
        update_soilco2_aux!(p, Y, t)
        if land.conservation
            sfc_cache = p.scratch1
            @. sfc_cache *= 0
            ClimaLand.total_liq_water_vol_per_area!(
                p.total_water,
                land,
                Y,
                p,
                t,
                sfc_cache,
            )
            ClimaLand.total_energy_per_area!(
                p.total_energy,
                land,
                Y,
                p,
                t,
                sfc_cache,
            )
        end

    end
    return update_aux!
end

"""
    ground_forcing(land::Union{SoilCanopyModel, LandModel}, Y, p)

Return the sub-canopy forcing ([`Canopy.subcanopy_forcing`](@ref)) of the
ground surfaces of `land`. The same forcing works for all ground
components (soil or snow).
"""
ground_forcing(land::Union{SoilCanopyModel, LandModel}, Y, p) =
    Canopy.subcanopy_forcing(land.canopy, p, Y)
