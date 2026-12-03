export SoilCanopyModel
"""
    struct SoilCanopyModel{
        FT,
        MM <: Soil.Biogeochemistry.SoilCO2Model{FT},
        SM <: Soil.EnergyHydrology{FT},
        VM <: Canopy.CanopyModel{FT},
    } <: AbstractLandModel{FT}
        "The soil microbe model to be used"
        soilco2::MM
        "The soil model to be used"
        soil::SM
        "The canopy model to be used"
        canopy::VM
    end

A concrete type of land model used for simulating systems with a
canopy, a soil, and a soilco2 component.

ClimaLand v1: SoilCO2 is still under testing, but errors in soilco2
do not propagate into the other components.

$(DocStringExtensions.FIELDS)
"""
struct SoilCanopyModel{
    FT,
    MM <: Soil.Biogeochemistry.SoilCO2Model{FT},
    SM <: Soil.EnergyHydrology{FT},
    VM <: Canopy.CanopyModel{FT},
} <: AbstractLandModel{FT}
    "The soil microbe model to be used"
    soilco2::MM
    "The soil model to be used"
    soil::SM
    "The canopy model to be used"
    canopy::VM
    function SoilCanopyModel{FT}(
        soilco2::MM,
        soil::SM,
        canopy::VM,
    ) where {
        FT,
        MM <: Soil.Biogeochemistry.SoilCO2Model{FT},
        SM <: Soil.EnergyHydrology{FT},
        VM <: Canopy.CanopyModel{FT},
    }
        prognostic_land_components = (:canopy, :soil, :soilco2)
        top_soil_bc = soil.boundary_conditions.top
        canopy_bc = canopy.boundary_conditions

        # Integrated model checks
        @assert top_soil_bc.prognostic_land_components ==
                prognostic_land_components
        @assert canopy_bc.prognostic_land_components ==
                prognostic_land_components

        @assert top_soil_bc.atmos == soilco2.drivers.atmos
        @assert top_soil_bc.atmos == canopy_bc.atmos
        @assert top_soil_bc.radiation == canopy_bc.radiation

        @assert Domains.obtain_surface_domain(soil.domain) == canopy.domain
        @assert Domains.obtain_surface_domain(soilco2.domain) == canopy.domain

        @assert soil.parameters.earth_param_set ==
                soilco2.parameters.earth_param_set
        @assert soil.parameters.earth_param_set == canopy.earth_param_set

        # SoilCanopyModel-specific checks
        # Runoff and sublimation are also automatically included in the soil model
        @assert RootExtraction{FT}() in soil.sources
        @assert (PrognosticSoilOrganicCarbon{FT}() in soilco2.sources) ==
                (canopy.biomass isa Canopy.PrognosticCarbonModel) "The soil CO2 model must include PrognosticSoilOrganicCarbon if and only if the canopy carries carbon pools (PrognosticCarbonModel)"
        @assert Soil.PhaseChange{FT}() in soil.sources
        @assert canopy_bc.ground isa PrognosticGroundConditions{FT}
        @assert soilco2.drivers.met isa PrognosticMet

        comparison = PrognosticMet(soil.parameters)
        # check_land_equality allocates, and should only be used in initialization
        for property in propertynames(soilco2.drivers.met)
            check_land_equality(
                getproperty(soilco2.drivers.met, property),
                getproperty(comparison, property),
            )
        end

        check_moisture_stress_thresholds(
            canopy.soil_moisture_stress,
            soil.parameters,
        )

        return new{FT, MM, SM, VM}(soilco2, soil, canopy)
    end
end

"""
    SoilCanopyModel{FT}(
        forcing,
        LAI,
        toml_dict::CP.ParamDict,
        domain::Union{ClimaLand.Domains.Column, ClimaLand.Domains.SphericalShell};
        soil = Soil.EnergyHydrology{FT}(
            domain,
            forcing,
            toml_dict;
            prognostic_land_components = (:canopy, :soil, :soilco2),
            additional_sources = (ClimaLand.RootExtraction{FT}(),),
        ),
        biomass = nothing,
        canopy = Canopy.CanopyModel{FT}(
            Domains.obtain_surface_domain(domain),
            (;
                atmos = forcing.atmos,
                radiation = forcing.radiation,
                ground = ClimaLand.PrognosticGroundConditions{FT}(),
            ),
            LAI,
            toml_dict;
            prognostic_land_components = (:canopy, :soil, :soilco2),
            energy = Canopy.PrescribedCanopyTempModel{FT}(),
            soil_moisture_stress = PiecewiseMoistureStressModel{FT}(domain, toml_dict; soil_params = (;ν = soil.parameters.ν, θ_r = soil.parameters.θ_r, hydrology_cm = soil.parameters.hydrology_cm)),
            biomass = isnothing(biomass) ? Canopy.PrescribedBiomassModel{FT}(Domains.obtain_surface_domain(domain), LAI, Canopy.modis_max_lai(Domains.obtain_surface_domain(domain).space.surface), toml_dict) : biomass,
            hydraulics = Canopy.SteadyStateModel{FT}(),
        ),
        soilco2 = Soil.Biogeochemistry.SoilCO2Model{FT}(
            domain,
            Soil.Biogeochemistry.SoilDrivers(
               PrognosticMet(soil.parameters),
                forcing.atmos,
            ),
            toml_dict;
            sources = soilco2_sources(canopy.biomass),
        ),
    ) where {FT}

A convenience constructor for setting up the default SoilCanpyModel,
where all the parameterizations and parameter values are set to default values
or passed in via the `toml_dict`. The boundary conditions of all models
correspond to `forcing` with the atmosphere, as specified by `forcing`, a NamedTuple
of the form (;atmos, radiation), with `atmos` an AbstractAtmosphericDriver and `radiation`
and AbstractRadiativeDriver. The leaf area index `LAI` must be provided (prescribed)
as a TimeVaryingInput, and the domain must be a ClimaLand domain with a vertical extent.
A biomass model other than the default `PrescribedBiomassModel`, e.g. a
`PrognosticCarbonModel`, can be passed as `biomass`, which the default canopy then uses; a
`canopy` passed with it must use that same biomass model. With a `PrognosticCarbonModel`,
the default soilco2 model receives the litter of the canopy carbon pools, which makes its
soil organic carbon prognostic (`PrognosticSoilOrganicCarbon`).
"""
function SoilCanopyModel{FT}(
    forcing,
    LAI,
    toml_dict::CP.ParamDict,
    domain::Union{ClimaLand.Domains.Column, ClimaLand.Domains.SphericalShell};
    soil = Soil.EnergyHydrology{FT}(
        domain,
        forcing,
        toml_dict;
        prognostic_land_components = (:canopy, :soil, :soilco2),
        additional_sources = (ClimaLand.RootExtraction{FT}(),),
    ),
    biomass = nothing,
    canopy = Canopy.CanopyModel{FT}(
        Domains.obtain_surface_domain(domain),
        (;
            atmos = forcing.atmos,
            radiation = forcing.radiation,
            ground = ClimaLand.PrognosticGroundConditions{FT}(),
        ),
        LAI,
        toml_dict;
        prognostic_land_components = (:canopy, :soil, :soilco2),
        energy = Canopy.PrescribedCanopyTempModel{FT}(),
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
    ),
    soilco2 = Soil.Biogeochemistry.SoilCO2Model{FT}(
        domain,
        Soil.Biogeochemistry.SoilDrivers(
            PrognosticMet(soil.parameters),
            forcing.atmos,
        ),
        toml_dict;
        sources = soilco2_sources(canopy.biomass),
    ),
) where {FT}
    isnothing(biomass) ||
        canopy.biomass === biomass ||
        error("The `canopy` does not use the `biomass` passed with it")
    return SoilCanopyModel{FT}(soilco2, soil, canopy)
end

"""
    lsm_aux_vars(m::SoilCanopyModel)

The names of the additional auxiliary variables that are
included in the integrated Soil-Canopy model.

These include the broadband albedo of the land surface
`α_sfc`, defined as the ratio of SW_u/SW_d,
and `T_sfc`, defined as the temperature a blackbody with emissivity
`ϵ_sfc` would have
in order to emit the same `LW_u` as the land surface does. This is called the
[effective temperature](https://en.wikipedia.org/wiki/Effective_temperature) in some fields,
and is not the same as the skin temperature (defined e.g. Equation 7.13 of  Bonan, 2019, Climate Change and Terrestrial Ecosystem Modeling.  DOI: 10.1017/9781107339217).
"""
function lsm_aux_vars(m::SoilCanopyModel)
    base = (:turbulent_fluxes,
        :root_extraction,
        :root_energy_extraction,
        :LW_u,
        :SW_u,
        :scratch1,
        :scratch2,
        :screen_level_sums,
    )
    base =
        has_root_dryness_norm(m.canopy) ? (base..., :root_dryness_norm) : base
    return has_soil_litter_input(m.canopy.biomass) ?
           (base..., :soil_litter_input) : base
end

"""
    lsm_aux_types(m::SoilCanopyModel)

The types of the additional auxiliary variables that are
included in the integrated Soil-Canopy model.
"""
function lsm_aux_types(m::SoilCanopyModel{FT}) where {FT}
    tftype = @NamedTuple{lhf::FT, shf::FT, G::FT, soil_vapor_flux_ice::FT, soil_vapor_flux_liq::FT, transpiration::FT, T_sfc::FT}
    base = (tftype, FT, FT, FT, FT, FT, FT, NamedTuple{(:weighted, :total), Tuple{FT, FT}}
    base = has_root_dryness_norm(m.canopy) ? (base..., FT) : base
    return has_soil_litter_input(m.canopy.biomass) ? (base..., FT) : base
end

"""
    lsm_aux_domain_names(m::SoilCanopyModel)

The domain names of the additional auxiliary variables that are
included in the integrated Soil-Canopy model.
"""
function lsm_aux_domain_names(m::SoilCanopyModel)
    base = (:surface,
        :subsurface,
        :subsurface,
        :surface,
        :surface,
        :surface,
        :surface,
        :surface,
    )
    base = has_root_dryness_norm(m.canopy) ? (base..., :surface) : base
    return has_soil_litter_input(m.canopy.biomass) ? (base..., :subsurface) :
           base
end
include("skin_temp.jl")
"""
    make_update_boundary_fluxes(
        land::SoilCanopyModel{FT, MM, SM, RM},
    ) where {
        FT,
        MM <: Soil.Biogeochemistry.SoilCO2Model{FT},
        SM <: Soil.RichardsModel{FT},
        RM <: Canopy.CanopyModel{FT}
        }

A method which makes a function; the returned function
updates the additional auxiliary variables for the integrated model,
as well as updates the boundary auxiliary variables for all component
models.

This function is called each ode function evaluation, prior to the tendency function
evaluation.
"""
function make_update_boundary_fluxes(
    land::SoilCanopyModel{FT, MM, SM, RM},
) where {
    FT,
    MM <: Soil.Biogeochemistry.SoilCO2Model{FT},
    SM <: Soil.EnergyHydrology{FT},
    RM <: Canopy.CanopyModel{FT},
}
    update_soil_bf! = make_update_boundary_fluxes(land.soil)
    update_soilco2_bf! = make_update_boundary_fluxes(land.soilco2)
    NVTX.@annotate function update_boundary_fluxes!(p, Y, t)
        update_skin_temperature!(land, Y, p, t)# computes ET, H, LE, LW_u, SW_u# currently ignores energy extraction of roots
        #p.turbulent_fluxes.vapor_flux_liq_soil, p.turbulent_fluxes.vapor_flux_ice_soil, p.turbulent_fluxes.G
        p.canopy.turbulent_fluxes.vapor_flux .= p.turbulent_fluxes.transpiration
        # update root extraction - uses p.canopy.turbulent_fluxes.vapor_flux
        update_root_extraction!(p, Y, t, land) # sets sink for soil
        update_soil_litter_input!(p, Y, t, land) # defined in src/integrated/soil_canopy_carbon_interactions.jl
        update_soil_bf!(p, Y, t) # sets a state BC on soil temp at the surface= T_skin
        Canopy.canopy_root_fluxes!(p, land.canopy, Y, t) # sets fa_roots and fa_energy_roots for the canopy
        update_soilco2_bf!(p, Y, t)
    end
    return update_boundary_fluxes!
end

function make_update_implicit_cache(
    land::SoilCanopyModel{FT, MM, SM, RM},
) where {
    FT,
    MM <: Union{Soil.Biogeochemistry.SoilCO2Model{FT}, Nothing},
    SM <: Soil.EnergyHydrology{FT},
    RM <: Canopy.CanopyModel{FT},
}
    update_imp_aux_soil! = make_update_implicit_aux(land.soil)
    update_imp_aux_soilco2! = make_update_implicit_aux(land.soilco2)
    update_imp_aux_canopy! = make_update_implicit_aux(land.canopy)
    update_imp_bf_soil! = make_update_implicit_boundary_fluxes(land.soil)
    update_imp_bf_soilco2! = make_update_implicit_boundary_fluxes(land.soilco2)
    update_imp_bf_canopy! = make_update_implicit_boundary_fluxes(land.canopy)
    NVTX.@annotate function update_implicit_cache!(p, Y, t)
        update_imp_aux_soil!(p, Y, t)
        update_imp_aux_soilco2!(p, Y, t)
        update_imp_aux_canopy!(p, Y, t)
        update_imp_bf_soil!(p, Y, t)
        update_imp_bf_soilco2!(p, Y, t)
        update_imp_bf_canopy!(p, Y, t)
    end
    return update_implicit_cache!
end

### Extensions of existing functions to account for prognostic soil/canopy
"""
    soil_boundary_fluxes!(
        bc::AtmosDrivenFluxBC{<:PrescribedAtmosphere, <:PrescribedRadiativeFluxes},
        prognostic_land_components::Val{(:canopy, :soil,:soilco2,)},
        soil::EnergyHydrology,
        Y,
        p,
        t,
    )

A method of `ClimaLand.Soil.soil_boundary_fluxes!` which is used for
integrated land surface models; this computes and returns the net
energy and water flux at the surface of the soil for use as boundary
conditions when a canopy and Soil CO2  model is also included, though only
the presence of the canopy modifies the soil BC.
"""
function soil_boundary_fluxes!(
    bc::AtmosDrivenFluxBC,
    prognostic_land_components::Val{(:canopy, :soil, :soilco2)},
    model::EnergyHydrology,
    Y,
    p,
    t,
)
    # The soil turbulent fluxes were computed with the skin temperature in
    # `lsm_radiant_energy_fluxes!`
    # Liquid influx is a combination of precipitation and snowmelt in general
    liquid_influx =
        Soil.compute_liquid_influx(p, model, prognostic_land_components)
    # This partitions the influx into runoff and infiltration
    Soil.update_infiltration_water_flux!(
        p,
        bc.runoff,
        liquid_influx,
        Y,
        t,
        model,
    )
    # This computes the energy of the infiltrating water
    infiltration_energy_flux = Soil.compute_infiltration_energy_flux(
        p,
        bc.runoff,
        bc.atmos,
        prognostic_land_components,
        liquid_influx,
        model,
        Y,
        t,
    )
    # The actual boundary condition is a mix of liquid water infiltration and
    # evaporation.
    p.soil.turbulent_fluxes.vapor_flux_liq .= p.turbulent_fluxes.soil_vapor_flux_liq
    p.soil.turbulent_fluxes.vapor_flux_ice .= p.turbulent_fluxes.soil_vapor_flux_ice # used in the soil source
    @. p.soil.top_bc.water =
        p.soil.infiltration + p.soil.turbulent_fluxes.vapor_flux_liq
    @. p.soil.top_bc.heat = p.turbulent_fluxes.G + infiltration_energy_flux
    return nothing
end

"""
    compute_infiltration_energy_flux(
        p,
        runoff,
        atmos,
        prognostic_land_components::Val{(:canopy, :soil, :soilco2)},
        liquid_influx,
        model::EnergyHydrology,
        Y,
        t,
    )

Computes the energy associated with infiltration of
liquid water into the soil; uses the same method
as the standalone soil model.
"""
function Soil.compute_infiltration_energy_flux(
    p,
    runoff,
    atmos,
    prognostic_land_components::Val{(:canopy, :soil, :soilco2)},
    liquid_influx,
    model::EnergyHydrology,
    Y,
    t,
)
    return Soil.compute_infiltration_energy_flux(
        p,
        runoff,
        atmos,
        Val((:soil,)),
        liquid_influx,
        model,
        Y,
        t,
    )
end

"""
   compute_liquid_influx(p,
                         model,
                         prognostic_land_components::Val{(:canopy, :soil, :soilco2)},
    )

Returns the liquid water volume flux at the surface of the soil; in
 a model without snow as a prognostic variable, the influx is
the liquid precipitation as a volume flux.
"""
function Soil.compute_liquid_influx(
    p,
    model,
    prognostic_land_components::Val{(:canopy, :soil, :soilco2)},
)
    return p.drivers.P_liq
end

function ClimaLand.Soil.sublimation_source(
    prognostic_land_components::Val{(:canopy, :soil, :soilco2)},
    FT,
)
    return ClimaLand.Soil.SoilSublimation{FT}()
end

ClimaLand.surface_albedo_par(::SoilCanopyModel, Y, p) =
    p.canopy.radiative_transfer.par.refl
ClimaLand.surface_albedo_nir(::SoilCanopyModel, Y, p) =
    p.canopy.radiative_transfer.nir.refl

function ClimaLand.get_drivers(model::SoilCanopyModel)
    return (
        model.canopy.boundary_conditions.atmos,
        model.canopy.boundary_conditions.radiation,
    )
end
