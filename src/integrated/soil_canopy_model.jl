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
    base = (
        :root_extraction,
        :root_energy_extraction,
        :LW_u,
        :SW_u,
        :T_sfc,
        :ϵ_sfc,
        :α_sfc,
        :scratch1,
        :scratch2,
        :screen_level_sums,
        :ground_liquid_precipitation,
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
        NamedTuple{(:weighted, :total), Tuple{FT, FT}},
        FT,
    )
    base = has_root_dryness_norm(m.canopy) ? (base..., FT) : base
    return has_soil_litter_input(m.canopy.biomass) ? (base..., FT) : base
end

"""
    lsm_aux_domain_names(m::SoilCanopyModel)

The domain names of the additional auxiliary variables that are
included in the integrated Soil-Canopy model.
"""
function lsm_aux_domain_names(m::SoilCanopyModel)
    base = (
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
    )
    base = has_root_dryness_norm(m.canopy) ? (base..., :surface) : base
    return has_soil_litter_input(m.canopy.biomass) ? (base..., :subsurface) :
           base
end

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
        p.ground_liquid_precipitation .=
            Canopy.ground_liquid_precipitation(p, land.canopy.interception)
        # The canopy turbulent fluxes come first: the soil skin solve in
        # lsm_radiant_energy_fluxes! reads the canopy-air state they produce
        Canopy.canopy_turbulent_fluxes!(p, land.canopy, Y, t)

        # update root extraction - for steady state hydraulics models, transpiration, computed above, is needed here.
        update_root_extraction!(p, Y, t, land)
        update_soil_litter_input!(p, Y, t, land) # defined in src/integrated/soil_canopy_carbon_interactions.jl

        # Radiation
        lsm_radiant_energy_fluxes!(
            p,
            land,
            land.canopy.radiative_transfer,
            Y,
            t,
        )

        update_soil_bf!(p, Y, t)
        Canopy.canopy_root_fluxes!(p, land.canopy, Y, t)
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
        # Radiation - updates Rn for soil and snow also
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
    lsm_radiant_energy_fluxes!(p, land::SoilCanopyModel{FT},
                                canopy_radiation::Canopy.AbstractRadiationModel{FT},
                                Y,
                                t,
                                ) where {FT}


A function which computes the net radiation at the ground surface
given the canopy radiation model, as well as the upwelling radiation - and hence
effective albedo, emissivity, and temperature -  and the net canopy radiation.

Returns the correct radiative fluxes for bare ground in the case
where the canopy LAI is zero. Note also that this serves the role of
`canopy_radiant_energy_fluxes!`, which computes the net canopy radiation
when the Canopy is run in standalone mode.
"""
function lsm_radiant_energy_fluxes!(
    p,
    land::SoilCanopyModel,
    canopy_radiation::Canopy.AbstractRadiationModel,
    Y,
    t,
)
    canopy = land.canopy
    earth_param_set = canopy.earth_param_set
    _σ = LP.Stefan(earth_param_set)
    LW_d = p.drivers.LW_d

    T_canopy = ClimaLand.Canopy.canopy_temperature(canopy.energy, canopy, Y, p)

    α_soil_PAR = p.soil.PAR_albedo
    α_soil_NIR = p.soil.NIR_albedo
    ϵ_soil = land.soil.parameters.emissivity

    # in W/m^2
    LW_d_canopy = p.scratch1
    LW_u_soil = p.scratch2
    LW_net_canopy = p.canopy.radiative_transfer.LW_n
    SW_net_canopy = p.canopy.radiative_transfer.SW_n
    R_net_soil = p.soil.R_n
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
    # in total: d - u = CANOPY_ABS + (1-α_soil)*CANOPY_TRANS
    # SW upwelling  = reflected par + reflected nir
    @. SW_u = par_d * f_refl_par + f_refl_nir * nir_d

    # net canopy
    @. SW_net_canopy = f_abs_par * par_d + f_abs_nir * nir_d

    # net soil SW = (1-α)*trans for par and nir, the SW_n of the skin solve
    @. R_net_soil .=
        f_trans_nir * nir_d * (1 - α_soil_NIR) +
        f_trans_par * par_d * (1 - α_soil_PAR)

    ϵ_canopy = p.canopy.radiative_transfer.ϵ # this takes into account LAI/SAI
    @. LW_d_canopy = ((1 - ϵ_canopy) * LW_d + ϵ_canopy * _σ * T_canopy^4) # double checked

    # R_net_soil is positive towards the soil; the skin solve takes SW_n
    # positive upward
    SW_n_soil = @. lazy(-R_net_soil)
    # The soil surface below the canopy exchanges with the air at the
    # sub-canopy reference height, with the wind there; bare ground is forced
    # as a standalone surface
    soil_forcing = ground_forcing(land, Y, p)
    Soil.update_soil_surface_temperature!(
        land.soil,
        SW_n_soil,
        LW_d_canopy,
        Y,
        p,
        t;
        soil_forcing...,
    )

    T_soil = ClimaLand.component_temperature(land.soil, Y, p)

    # Working through the math, this satisfies: LW_d - LW_u = LW_c + LW_soil
    @. LW_u_soil = ϵ_soil * _σ * T_soil^4 + (1 - ϵ_soil) * LW_d_canopy # double checked
    # This is a sign inconsistency. Here Rn is positive if towards soil. X_X
    @. R_net_soil += ϵ_soil * LW_d_canopy - ϵ_soil * _σ * T_soil^4 # double checked
    @. LW_net_canopy =
        ϵ_canopy * LW_d - 2 * ϵ_canopy * _σ * T_canopy^4 + ϵ_canopy * LW_u_soil

    @. LW_u = (1 - ϵ_canopy) * LW_u_soil + ϵ_canopy * _σ * T_canopy^4 # double checked
end

"""
    implicit_radiant_energy_fluxes!(p, land::SoilCanopyModel{FT},
                                    canopy_radiation::Canopy.AbstractRadiationModel{FT},
                                    Y,
                                    t,
                                    ) where {FT}


A function which updates terms which depend on canopy temperature
and are implicit.
"""
function implicit_radiant_energy_fluxes!(
    p,
    land::SoilCanopyModel{FT},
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
    ϵ_soil = land.soil.parameters.emissivity
    T_soil = ClimaLand.component_temperature(land.soil, Y, p)

    # in W/m^2
    LW_d_canopy = p.scratch1
    LW_u_soil = p.scratch2
    LW_net_canopy = p.canopy.radiative_transfer.LW_n
    LW_u = p.LW_u
    # Working through the math, this satisfies: LW_d - LW_u = LW_c + LW_soil
    @. LW_d_canopy = ((1 - ϵ_canopy) * LW_d + ϵ_canopy * _σ * T_canopy^4) # double checked
    @. LW_u_soil = ϵ_soil * _σ * T_soil^4 + (1 - ϵ_soil) * LW_d_canopy # double checked
    @. LW_net_canopy =
        ϵ_canopy * LW_d - 2 * ϵ_canopy * _σ * T_canopy^4 + ϵ_canopy * LW_u_soil

    @. LW_u = (1 - ϵ_canopy) * LW_u_soil + ϵ_canopy * _σ * T_canopy^4 # double checked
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
    @. p.soil.top_bc.water =
        p.soil.infiltration + p.soil.turbulent_fluxes.vapor_flux_liq
    @. p.soil.top_bc.heat =
        -p.soil.R_n +
        p.soil.turbulent_fluxes.lhf +
        p.soil.turbulent_fluxes.shf +
        infiltration_energy_flux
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
the rain below the canopy, `p.ground_liquid_precipitation`, as a volume flux.
"""
function Soil.compute_liquid_influx(
    p,
    model,
    prognostic_land_components::Val{(:canopy, :soil, :soilco2)},
)
    return p.ground_liquid_precipitation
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
