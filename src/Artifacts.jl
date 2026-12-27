module Artifacts

import Dates

import ClimaUtilities.ClimaArtifacts: @clima_artifact

import LazyArtifacts
"""
     spunup_ic_path(; context = nothing)

Returns the path to the spun-up land initial conditions created with zero
flux at the bottom of the soil domain, which extends 15 m in vertical
extent; these boundary conditions allow for a water table to form.

These initial conditions were generated	using the ROSETTA van
Genuchten retention curve parameters, and are not consistent with the
default	Gupta et al. parameters.

This was spunup allowing for the water table to form on top
of the frozen soil.

This file contains the following variables:
- soil ϑ_l
- soil θ_i
- soil ρe_int
- leaf water potential
- snow water equivalent
"""
function spunup_ic_path(; context = nothing)
    dir = @clima_artifact("frost_table_ic", context)
    return joinpath(dir, "spunup_ic.nc")
end

"""
     rosetta_spunup_ic_path(; context = nothing)

Returns the path to the spun-up land initial conditions created with zero
flux at the bottom of the soil domain, which extends 15 m in vertical
extent; these boundary conditions allow for a water table to form.

These initial conditions were generated	using the ROSETTA van
Genuchten retention curve parameters, and are not consistent with the
default	Gupta et al. parameters.

This file contains the following variables:
- soil ϑ_l
- soil θ_i
- soil ρe_int
- leaf water potential
- snow water equivalent

Spun-up initial conditions similar to these can be created by
running the spinup_model.jl file for 100 years,
using the default global_box_domain, with a soil model with no flux
at the bottom boundary,
and then running the ClimaArtifacts script
`rosetta_spunup_ic/create_artifacts.jl` with a command line argument
pointing to the correct path, as documented in that file.
"""
function rosetta_spunup_ic_path(; context = nothing)
    dir = @clima_artifact("rosetta_spunup_ic", context)
    return joinpath(dir, "rosetta_spunup_ic.nc")
end


"""
     saturated_land_ic_path(; context = nothing)

Returns the path to the spun-up land initial conditions created with zero
flux at the bottom of the soil domain, which extends 15 m in vertical 
extent; these boundary conditions allow for a water table to form.

These initial conditions were generated using the Gupta et al. van
Genuchten retention curve parameters, and are not consistent with the
default ROSETTA parameters.

This file contains the following variables:
- soil ϑ_l
- soil θ_i
- soil ρe_int
- leaf water potential
- snow water equivalent

Spun-up initial conditions similar to these can be created by 
running the snowy_land_pmodel.jl file for 20 years (LONGER_RUN set),
using the default global_box_domain, with a soil model with no flux
at the bottom boundary,
and then running the ClimaArtifacts script 
`saturated_land_15m/create_artifacts.jl` with a command line argument
pointing to the correct path, as documented in that file.
"""
function saturated_land_ic_path(; context = nothing)
    dir = @clima_artifact("saturated_land_15m", context)
    return joinpath(dir, "saturated_land_ic.nc")
end

"""
    soil_ic_2008_50m_path(; context)

Return the path to the file that contains the spun-up soil and snow initial
conditions for Jan 1, 2008. A free drainage boundary condition was used.
The soil domain has a depth of 50m.

Initial conditions corresponding to a no flux boundary condition, and for
a shallower domain, can be obtained using `satured_land_ic_path`.

This file contains the following variables:
- soil ϑ_l
- soil θ_i
- soil ρe_int
- snow water equivalent

Spun-up initial conditions similar to these can be created by 
running the snowy_land_pmodel.jl file for 20 years (LONGER_RUN set),
using the default global domain (not box), changing the soil boundary
condition to free drainage at the bottom of the domain,
and then running the ClimaArtifacts script 
`soil_ic_2008_50m/create_artifacts.jl` with a command line argument
pointing to the correct path, as documented in that file.
"""
function soil_ic_2008_50m_path(; context = nothing)
    dir = @clima_artifact("soil_ic_2008_50m", context)
    return joinpath(dir, "soil_ic_2008_50m.nc")
end

"""
    era5_land_forcing_data_forty_years_folder_path(; context = nothing)

Return the path to the directory that contains the forty years of ERA5 forcing
data.
"""
function era5_land_forcing_data_forty_years_folder_path(; context = nothing)
    @clima_artifact("forty_yrs_era5_land_forcing_data", context)
end

"""
    grace_twsa_data(; context = nothing)

Return the path to the net cdf file containing the TWSA computed from GRACE data. GRACE land are available at http://grace.jpl.nasa.gov, supported by the NASA MEaSUREs Program.
"""
function grace_twsa_data(; context = nothing)
    joinpath(@clima_artifact("grace", context), "twsa_0.5x0.5.nc")
end

"""
    mauna_loa_co2_path(; context = nothing)

Return the path to the text file of monthly mean atmospheric CO2 at Mauna Loa (ppm), from
March 1958 to September 2024: Lan, X., Tans, P. and Thoning, K.W., NOAA/GML
(gml.noaa.gov/ccgg/trends/), and Keeling, R., Scripps Institution of Oceanography
(scrippsco2.ucsd.edu/).
"""
function mauna_loa_co2_path(; context = nothing)
    return joinpath(@clima_artifact("co2_dataset", context), "co2_mm_mlo.txt")
end

"""
    find_era5_year_paths(start_date, stop_date; context = nothing)

Find the appropriate files of ERA5 forcing data to run a simuation starting on
`start_date` and ending on `stop_date`. These will be returned as a list of paths,
one for each year of data needed. The artifact contains data from 1979 to 2024.

We add 1 year to the final date to ensure that everything between
start_date and stop_date is covered. (This is needed, e.g., if the last file
is up to Dec 15th but we want to simulate past that date.)
"""
function find_era5_year_paths(start_date, stop_date; context = nothing)
    year0 = Dates.year(start_date)
    yearf = Dates.year(stop_date)
    era5_forty_yrs_path =
        era5_land_forcing_data_forty_years_folder_path(context = context)
    years = collect(
        joinpath(era5_forty_yrs_path, "era5_$(year)_1.0x1.0.nc") for
        year in year0:yearf
    )
    for year in years
        isfile(year) || error(
            "The year $year does not exist in the ERA5 forcing data artifact; please use dates between 1979 and 2024.",
        )
    end
    return years
end

"""
    era5_land_forcing_data2008_lowres_path(; context, lowres=false)

Return the path to the file that contains the ERA5 forcing data for 2008.
Note that this uses a lower resolution of the ERA5 data, downsampled from
1.0x1.0 degrees to 8.0x8.0 degrees.
"""
function era5_land_forcing_data2008_lowres_path(; context = nothing)
    return joinpath(
        @clima_artifact("era5_land_forcing_data2008_lowres", context),
        "era5_2008_1.0x1.0_lowres.nc",
    )
end

"""
    era5_monthly_averages_single_level_path(; context)

Return the path to the directory that contains ERA5 monthly averages single
level for 1979 to 2024.
"""
function era5_monthly_averages_single_level_path(; context = nothing)
    return @clima_artifact(
        "era5_monthly_averages_surface_single_level_1979_2024",
        context
    )
end

"""
    era5_lai_forcing_data2008_path(; context)

Return the path to the directory that contains the ERA5 LAI forcing data for 2008.
"""
function era5_lai_forcing_data2008_folder_path(; context = nothing)
    return @clima_artifact("era5_land_forcing_data2008_lai", context)
end

"""
    era5_lai_forcing_data2008_folder_path(; context = nothing)

Return the path to the directory that contains the ERA5 LAI covers.
"""
function era5_lai_covers_data_folder_path(; context = nothing)
    return @clima_artifact("era5_lai_covers", context)
end

"""
    modis_lai_forcing_data_path(; context)

Return the path to the directory that contains the MODIS LAI forcing data for
the years 2000 to 2020, at 0.25°, with the LAI of the land part of each cell.
"""
function modis_lai_forcing_data_path(; context = nothing)
    return @clima_artifact("modis_lai_0.25deg", context)
end

"""
    modis_lai_climatology_data_path(; context)

Return the path to the netcdf file that contains the climatological MODIS LAI forcing data, computed from data from 2000-2020, at 0.25°.
"""
function modis_lai_climatology_data_path(; context = nothing)
    return joinpath(
        @clima_artifact("modis_lai_climatology_0.25deg", context),
        "modis_lai_climatology_0.25x0.25.nc",
    )
end

"""
    modis_max_lai_data_path(; context)

Return the path to the netcdf file that contains the max LAI from MODIS forcing
data, computed from data from 2000-2020, at 0.25°.
"""
function modis_max_lai_data_path(; context = nothing)
    return joinpath(
        @clima_artifact("modis_max_lai_0.25deg", context),
        "modis_max_lai_0.25x0.25.nc",
    )
end

"""
    modis_lai_single_year_path(; context = nothing, year = Dates.year(DateTime(2008)))

Return the path to the file that contains the MODIS LAI data for the provided single year.
"""
function modis_lai_single_year_path(;
    context = nothing,
    year = Dates.year(DateTime(2008)),
)
    modis_lai_data_path = modis_lai_forcing_data_path(context = context)
    return joinpath(modis_lai_data_path, "Yuan_et_al_$(year)_0.25x0.25.nc")
end

"""
    modis_lai_multiyear_paths(; start_date, stop_date, context = nothing)

Return the appropriate files of MODIS LAI data to run a simuation starting on
`start_date` and ending on `stop_date`. The artifact contains data from 2000 to 2020.

If the final date falls in the month of December, we add 1 year to the final date
to ensure that everything between start_date and stop_date is covered.
This is needed, e.g., if the last file is up to Dec 15th but we want to
simulate past that date.
"""
function modis_lai_multiyear_paths(; start_date, stop_date, context = nothing)
    # Get the year of the start and final dates
    year0 = Dates.year(start_date)
    yearf =
        Dates.month(stop_date) == 12 ? Dates.year(stop_date) + 1 :
        Dates.year(stop_date)
    modis_lai_data_path = modis_lai_forcing_data_path(context = context)
    paths = collect(
        joinpath(modis_lai_data_path, "Yuan_et_al_$(year)_0.25x0.25.nc") for
        year in year0:yearf
    )
    for path in paths
        isfile(path) ||
            error("The file $path does not exist in the MODIS LAI artifact")
    end
    return paths
end

"""
    optimal_lai_initial_conditions_path(; context = nothing)

Return the path to the NetCDF file containing spatially varying initial conditions
for the prognostic optimal LAI model:
- GSL: Growing season length (days)
- A0_annual: Annual potential GPP (mol CO₂ m⁻² yr⁻¹)
- precip_annual: Mean annual precipitation (mol H₂O m⁻² yr⁻¹)
- vpd_gs: Growing season VPD (Pa)
- lai_init: Initial LAI from MODIS (m² m⁻²)
"""
function optimal_lai_initial_conditions_path(; context = nothing)
    dir = @clima_artifact("optimal_lai_inputs", context)
    return joinpath(dir, "optimal_lai_inputs.nc")
end

"""
    clm_tree_share_path(; context = nothing)

Return the path to the tree share of the natural vegetation in the CLM5 surface data
for the year 2000 (0.9°×1.25°), NaN where there is no vegetation.
"""
function clm_tree_share_path(; context = nothing)
    dir = @clima_artifact("optimal_lai_state_and_clm_maps", context)
    return joinpath(dir, "clm_tree_share.nc")
end

"""
    leaf_optical_properties_path(; context = nothing)

Return the path to the optical properties of the leaves under an environmentally
informed Beer-Lambert model.
"""
function leaf_optical_properties_path(; context = nothing)
    dir = @clima_artifact("leaf_optical_properties", context)
    return joinpath(dir, "leaf_optical_properties.nc")
end

"""
    optimal_lai_state_path(; context = nothing)

Return the path to the states of `ZhouOptimalLAIModel` on the first day of each month
of 2008, on a 1° grid, NaN over ocean, from a spin-up of the model forced by ERA5 (see
the README of the `optimal_lai_state_and_clm_maps` artifact in ClimaArtifacts).
"""
function optimal_lai_state_path(; context = nothing)
    dir = @clima_artifact("optimal_lai_state_and_clm_maps", context)
    return joinpath(dir, "optimal_lai_state.nc")
end

"""
    clm_crop_fraction_path(; context = nothing)

Return the path to the fraction of the land in the crop land unit of the CLM5 surface
data for the year 2000 (0.9°×1.25°), NaN over ocean.
"""
function clm_crop_fraction_path(; context = nothing)
    dir = @clima_artifact("optimal_lai_state_and_clm_maps", context)
    return joinpath(dir, "clm_crop_fraction.nc")
end

"""
    clm_irrigated_fraction_path(; context = nothing)

Return the path to the fraction of the land under irrigated crops in the CLM5 surface
data for the year 2000 (0.9°×1.25°), NaN over ocean: the crop land unit times the share
of its irrigated crop type.
"""
function clm_irrigated_fraction_path(; context = nothing)
    dir = @clima_artifact("clm_irrigated_fraction", context)
    return joinpath(dir, "clm_irrigated_fraction.nc")
end

"""
    huang2018_irrigation_path(; context = nothing)

Return the path to the monthly climatology over 2001–2010 of the irrigation water
withdrawal and consumption (mm day^-1) of Huang et al. (2018), the mean of four global
hydrological models, on a 0.5° grid, NaN outside the land cells of the data, with the
months dated in the year 2000.

Huang, Z., et al. (2018). Reconstruction of global gridded monthly sectoral water
withdrawals for 1971–2010 and analysis of their spatiotemporal patterns. Hydrology and
Earth System Sciences, 22, 2117–2133. https://doi.org/10.5194/hess-22-2117-2018
"""
function huang2018_irrigation_path(; context = nothing)
    dir = @clima_artifact("huang2018_irrigation_water_use", context)
    return joinpath(dir, "huang2018_irrigation_2001_2010.nc")
end

"""
    xusaatchi_woody_carbon_path(; context = nothing)

Return the path to the 2000-2019 mean carbon of the live woody vegetation, above and
below ground, of Xu et al. (2021), in kg C m^-2 on a 1° grid, NaN over ocean.
"""
function xusaatchi_woody_carbon_path(; context = nothing)
    dir = @clima_artifact("xusaatchi_woody_carbon", context)
    return joinpath(dir, "xusaatchi_woody_carbon_1deg.nc")
end

"""
    fan2017_water_table_depth_path(; context = nothing)

Return the path to the water table depth of Fan et al. (2017) on a 
1° grid; NaN without land data.
"""
function fan2017_water_table_depth_path(; context = nothing)
    dir = @clima_artifact("fan2017_water_table_depth_1degree", context)
    return joinpath(dir, "fan2017_wtd_1deg.nc")
end


"""
    clm_data__folder_path(; context, lowres = false)

Return the path to the folder that contains the clm data. If the lowres flag is set to true,
the 0.9x1.25 version of the data is returned. Otherwise, the 0.125x0.125 version is returned.
"""
function clm_data_folder_path(; context = nothing, lowres = false)
    if lowres
        return @clima_artifact("clm_data_0.9x1.25", context)
    else
        return @clima_artifact("clm_data_0.125x0.125", context)
    end
end

"""
    modis_ci_data_folder_path(; context = nothing)

Return the path to the folder that contains the MODIS clumping index data.
"""
function modis_ci_data_folder_path(; context = nothing)
    return @clima_artifact("modis_clumping_index", context)
end

"""
    soil_params_artifact_path(; context)

Return the path to the folder that contains the soil parameters.

Returns a 0.1 degree version by default (lowres = false). The low resolution (1 degree) is also available.
"""
function soil_params_artifact_folder_path(; context = nothing, lowres = false)
    if lowres
        dir = @clima_artifact("soil_params_Gupta2020_2022_lowres", context)
    else
        dir = @clima_artifact("soil_params_Gupta2020_2022", context)
    end
    return dir
end

"""
    rosetta_soil_params_artifact_path(; context)

Return the path to the folder that contains the soil hydraulic parameters 
from Montzka, C et al. (2017): A global data set of soil hydraulic 
properties and sub-grid variability of soil water retention and 
hydraulic conductivity curves. Earth System Science Data, 9(2), 
529-543, https://doi.org/10.5194/essd-9-529-2017..
"""
function rosetta_soil_params_artifact_path(; context = nothing)
    dir = @clima_artifact("soil_params_rosetta", context)
    return joinpath(dir, "soil_params_rosetta.nc")
end

"""
    soil_grids_params_artifact_path(; lowres = true, context)

Return the path to the file that contains the soil texture parameters
needed for the Balland and Arp (2005) thermal conductivity model.

Returns a ~1 degree version by default (lowres = true).
"""
function soil_grids_params_artifact_path(; context = nothing, lowres = true)
    if lowres
        dir = @clima_artifact("soilgrids_lowres", context)
        file = "soil_solid_vol_fractions_soilgrids_lowres.nc"
        return joinpath(dir, file)
    else
        dir = @clima_artifact("soilgrids", context)
        file = "soil_solid_vol_fractions_soilgrids.nc"
        return joinpath(dir, file)
    end
end

"""
    soil_grids_ocd_artifact_path(; context = nothing)

Return the path to the file that contains the soil organic carbon density
(`ocd`, kg/m³) at six depth levels, derived from SoilGrids. This is a ~1 degree
regridded version used for initializing the prognostic SOC in the soil
biogeochemistry model.
"""
function soil_grids_ocd_artifact_path(; context = nothing)
    dir = @clima_artifact("soilgrids_ocd_lowres_interp", context)
    return joinpath(dir, "soil_ocd_soilgrids_lowres.nc")
end

const _DOWNLOADABLE_FLUXNET_SITES = ("US-MOz", "US-Var", "US-NR1", "US-Ha1")

"""
    experiment_fluxnet_data_path(
        site_ID;
        context = nothing,
    )

Return the path to the half-hourly (preferred) or hourly fluxnet CSV file for
the given `site_ID`. Resolution order:

1. For US-MOz, US-NR1, US-Ha1 and US-Var, return the curated single-year CSV
   from the downloadable `fluxnet_sites` artifact. These are the date windows
   the fluxnet experiments are validated against; the full FLUXNET2015 record
   would change the start/stop dates and include years outside the
   `modis_lai_0.25deg` artifact's coverage.
2. For any other `site_ID`, return the half-hourly (preferred) or hourly
   FULLSET CSV of the site in the `fluxnet2015` artifact. That artifact is too
   large to be downloadable: download the data from fluxnet.org and set it up
   as described in
   [ClimaArtifacts](https://github.com/CliMA/ClimaArtifacts/tree/main/fluxnet2015).

Site publications and licenses for the `fluxnet_sites` artifact:
US-Ha1:

Urbanski, S., Barford, C., Wofsy, S., Kucharik, C., Pyle, E., Budney, J., McKain, K., Fitzjarrald, D., Czikowsky, M., Munger, J. W. 2007. Factors Controlling CO2 Exchange On Timescales From Hourly To Decadal At Harvard Forest, Journal Of Geophysical Research, 112:G2, .

AmeriFlux FLUXNET: https://doi.org/10.17190/AMF/1871137
Citation: J. William Munger (2022), AmeriFlux FLUXNET-1F US-Ha1 Harvard Forest EMS Tower (HFR1), Ver. 3-5, AmeriFlux AMP, (Dataset). https://doi.org/10.17190/AMF/1871137

AmeriFlux CC-BY-4.0 Policy

US-MOz

Gu, L., Pallardy, S. G., Yang, B., Hosman, K. P., Mao, J., Ricciuto, D., Shi, X., Sun, Y. 2016. Testing a Land Model In Ecosystem Functional Space via a Comparison of Observed and Modeled Ecosystem Responses to Precipitation Regimes and Associated Stresses in a Central U.S. Forest, Journal Of Geophysical Research: Biogeosciences, 121:7, 1884-1902.

AmeriFlux FLUXNET: https://doi.org/10.17190/AMF/1854370
Citation: Jeffrey Wood, Lianhong Gu (2021), AmeriFlux FLUXNET-1F US-MOz Missouri Ozark Site, Ver. 3-5, AmeriFlux AMP, (Dataset). https://doi.org/10.17190/AMF/1854370

AmeriFlux CC-BY-4.0 Policy

US-NR1

Burns, S. P., Blanken, P. D., Turnipseed, A. A., Hu, J., Monson, R. K. 2015. The Influence Of Warm-Season Precipitation On The Diel Cycle Of The Surface Energy Balance And Carbon Dioxide At A Colorado Subalpine Forest Site, Biogeosciences, 12:23, 7349-7377.

AmeriFlux FLUXNET: https://doi.org/10.17190/AMF/1871141
Citation: Peter D. Blanken, Russel K. Monson, Sean P. Burns, David R. Bowling, Andrew A. Turnipseed (2022), AmeriFlux FLUXNET-1F US-NR1 Niwot Ridge Forest (LTER NWT1), Ver. 3-5, AmeriFlux AMP, (Dataset). https://doi.org/10.17190/AMF/1871141

AmeriFlux CC-BY-4.0 License

US-Var

AmeriFlux FLUXNET: https://doi.org/10.17190/AMF/1993904
Citation: Siyan Ma, Liukang Xu, Joseph Verfaillie, Dennis Baldocchi (2023), AmeriFlux FLUXNET-1F US-Var Vaira Ranch- Ione, Ver. 3-5, AmeriFlux AMP, (Dataset). https://doi.org/10.17190/AMF/1993904

AmeriFlux CC-BY-4.0 License
"""
function experiment_fluxnet_data_path(site_ID; context = nothing)
    if site_ID in _DOWNLOADABLE_FLUXNET_SITES
        folder_path = @clima_artifact("fluxnet_sites", context)
        return joinpath(folder_path, "$(site_ID).csv")
    end

    full_fluxnet_path = @clima_artifact("fluxnet2015", context)
    dirs = filter(
        d -> isdir(joinpath(full_fluxnet_path, d)),
        readdir(full_fluxnet_path),
    )
    match_idx = findfirst(d -> startswith(d, "FLX_$(site_ID)_"), dirs)
    match_idx === nothing &&
        error("No FLUXNET2015 directory matched site ID $site_ID")

    site_dir = dirs[match_idx]
    parts = split(site_dir, "FULLSET")
    hh_csv = string(parts[1], "FULLSET_HH", parts[2], ".csv")
    hr_csv = string(parts[1], "FULLSET_HR", parts[2], ".csv")

    if isfile(joinpath(full_fluxnet_path, site_dir, hh_csv))
        return joinpath(full_fluxnet_path, site_dir, hh_csv)
    elseif isfile(joinpath(full_fluxnet_path, site_dir, hr_csv))
        return joinpath(full_fluxnet_path, site_dir, hr_csv)
    else
        error(
            "Site directory $site_dir for $site_ID does not contain a half-hourly or hourly CSV.",
        )
    end
end

"""
    fluxnet2015_data_path(; context = nothing)

Return the directory of the full FLUXNET2015 dataset (`fluxnet2015` artifact).
Used by `FluxnetSimulations.get_site_info` to locate `metadata_DD_clean.csv`.

The `fluxnet2015` artifact is too large to be downloadable: download the data
from fluxnet.org and set it up as described in
[ClimaArtifacts](https://github.com/CliMA/ClimaArtifacts/tree/main/fluxnet2015).
This throws an error on a machine where it is not available.
"""
function fluxnet2015_data_path(; context = nothing)
    return @clima_artifact("fluxnet2015", context)
end

"""
    esm_snowmip_data_path(; context = nothing)

Returns the path to the ESM-Snowmip data set.

Citation:
Menard, Cecile; Essery, Richard (2019): ESM-SnowMIP meteorological and evaluation datasets at ten reference sites (in situ and bias corrected reanalysis data) [dataset]. PANGAEA, https://doi.org/10.1594/PANGAEA.897575, Supplement to: Menard, Cecile; Essery, Richard; Barr, Alan; Bartlett, Paul; Derry, Jeff; Dumont, Marie; Fierz, Charles; Kim, Hyungjun; Kontu, Anna; Lejeune, Yves; Marks, Danny; Niwano, Masashi; Raleigh, Mark; Wang, Libo; Wever, Nander (2019): Meteorological and evaluation datasets for snow modelling at 10 reference sites: description of in situ and bias-corrected reanalysis data. Earth System Science Data, 11(2), 865-880, https://doi.org/10.5194/essd-11-865-2019

Creative Commons Attribution-NonCommercial 4.0 International (CC-BY-NC-4.0)
"""
function esm_snowmip_data_path(; context = nothing)
    return @clima_artifact("snowmip", context)
end

"""
    richards_eqn_bonan_data_path(; context = nothing)

Returns the file path for data created solving Richards equation
with G. Bonan's matlab code, found here:
https://github.com/gbonan/bonanmodeling/tree/master/sp_08_01
This folder contains two data files: bonan_data_clay.txt and
bonan_data_sand.txt.

The data files correspond to the clay and sand data set described in
that code and in G. Bonan's book,
Climate Change and Terrestrial Ecosystem Modeling
DOI: https://doi.org/10.1017/9781107339217
Publisher: Cambridge University Press
Print publication year: 2019
"""
function richards_eqn_bonan_data_path(; context = nothing)
    return @clima_artifact("bonan_richards_eqn", context)
end

"""
    topmodel_data_path(; context = nothing)

Returns the path to the file which contains the necessary information for the TOPMODEL
runoff parameterization at 1.0 degrees resolution.

This file was created using the data provided by
Marthews, T.R., Dadson, S.J., Lehner, B., Abele, S., Gedney, N. (2015). High-resolution global topographic index values. NERC Environmental Information Data Centre. (Dataset). https://doi.org/10.5285/6b0c4358-2bf3-4924-aa8f-793d468b92be

This resource is available under the Open Government Licence (OGL), and contains data supplied by Natural Environment Research Council.

This product, High-resolution global topographic index values, has been created with use of data from the HydroSHEDS database which is © World Wildlife Fund, Inc. (2006-2013) and has been used herein under license. The HydroSHEDS database and more information are available at http://www.hydrosheds.org.
"""
function topmodel_data_path(; context = nothing)
    dir = @clima_artifact("topmodel", context)
    return joinpath(dir, "topographic_index_statistics_1.0x1.0.nc")
end

"""
    lehmann2008_evaporation_data(; context=nothing)

Returns the path to file containing measured evaporation rate as a function of time
for bare soil.

Data was originally collected by Lehmann, Peter, Shmuel Assouline,
and Dani Or. "Characteristic lengths affecting evaporative drying of
porous media." Physical Review E 77.5 (2008): 056309 and presented
in Figure 8 of that work.

https://doi.org/10.1103/PhysRevE.77.056309
"""
function lehmann2008_evaporation_data(; context = nothing)
    return joinpath(
        @clima_artifact("lehmann2008_evaporation", context),
        "lehmann2008_fig8_evaporation.csv",
    )
end

"""
    huang_et_al2011_soil_van_genuchten_data(; context=nothing)

Local path to file containing soil van Genuchten parameters as a
function of depth for soil
from site SV62 in Fort McMurray, Alberta, Canada.

Data was originally collected by Huang, Mingbin, et al.
"Infiltration and drainage processes in multi-layered coarse soils."
Canadian Journal of Soil Science 91.2 (2011): 169-183
and presented in Table 1b of that work.

https://doi.org/10.4141/cjss09118
"""
function huang_et_al2011_soil_van_genuchten_data(; context = nothing)
    return joinpath(
        @clima_artifact("huang_van_genuchten_data", context),
        "sv_62.csv",
    )
end

"""
    mizoguchi1990_soil_freezing_data(; context=nothing)

Local path to file containing soil volumetric content as a function
of depth and time during a freezing
soil column experiment.

Data was originally collected in Mizoguchi, M. 1990. Water, heat and
salt transport in freezing soil, Ph.D. thesis. (In Japanese.)
University of Tokyo, Tokyo.

Data was obtained by us from Figure 4 of Hansson, Klas, et al.
"Water flow and heat transport in frozen soil: Numerical solution
and freeze–thaw applications." Vadose Zone Journal 3.2 (2004): 693-704
using a plot digitizer; we did not quantify uncertainties introduced
in this process.
"""
function mizoguchi1990_soil_freezing_data(; context = nothing)
    return joinpath(
        @clima_artifact("mizoguchi_soil_freezing_data", context),
        "mizoguchi_all_data.csv",
    )
end

"""
    sw_albedo_dataset_folder(; context = nothing)

Triggers the download of the sw_albedo folder, if not
already downloaded, using Julia Artifacts, and returns the path to
this file.

This dataset contains surface shortwave albedo calculated from CESM2 and CERES data.
"""
function sw_albedo_dataset_folder(; context = nothing)
    return @clima_artifact("sw_albedo", context)
end

"""
    cesm2_albedo_dataset_path(; context = nothing)

Triggers the download of the CESM2 land albedo dataset, if not
already downloaded, using Julia Artifacts, and returns the path to
this file.

This dataset contains monthly albedo data from 15/01/1850
to 15/12/2014.
"""
function cesm2_albedo_dataset_path(; context = nothing)
    return joinpath(
        sw_albedo_dataset_folder(; context),
        "sw_albedo_Amon_CESM2_historical_r1i1p1f1_gn_185001-201412_v2_no-nans.nc",
    )
end

"""
    bareground_albedo_dataset_path(; context = nothing)

Triggers the download of the average bareground land albedo dataset, if not
already downloaded, using Julia Artifacts, and returns the path to
this file.

This dataset does not contain a time component.
"""
function bareground_albedo_dataset_path(; context = nothing)
    return joinpath(sw_albedo_dataset_folder(; context), "bareground_albedo.nc")
end

"""
    ceres_albedo_dataset_path(; context = nothing)

Triggers the download of the CERES land albedo dataset, if not
already downloaded, using Julia Artifacts, and returns the path to
this file.

This dataset contains the monthly average shortwave albedo in the
`sw_alb` variable, and the monthly average clear-sky shortwave albedo in the
`sw_alb_clr` variable. Both variables cover from 15/03/2000 to 15/10/2019.
"""
function ceres_albedo_dataset_path(; context = nothing)
    return joinpath(
        sw_albedo_dataset_folder(; context),
        "sw_albedo_Amon_CERES_EBAF_Ed4.2_Subset_200003-201910.nc",
    )
end

"""
    ilamb_dataset_path(filename; context = nothing)

Triggers the download of the ILAMB dataset, if not already downloaded, using
Julia Artifacts, and returns the path to this file.

There are only three datasets available which are "rlus_CERESed4.2_rlus.nc",
"gpp_FLUXCOM_gpp.nc", and "evspsbl_MODIS_et_0.5x0.5.nc".
"""
function ilamb_dataset_path(filename; context = nothing)
    return joinpath(@clima_artifact("ilamb_data", context), filename)
end

"""
    ilamb_respiration_nee_dataset_path(filename; context = nothing)

Triggers the download of the ILAMB respiration and NEE dataset, if not already
downloaded, using Julia Artifacts, and returns the path to this file.

Available datasets are "reco_FLUXCOM_reco.nc" (ecosystem respiration) and
"nee_FLUXCOM_nee.nc" (net ecosystem exchange), both in g m-2 day-1.
"""
function ilamb_respiration_nee_dataset_path(filename; context = nothing)
    return joinpath(@clima_artifact("ilamb_respiration_nee", context), filename)
end

"""
    inversion_nee_dataset_path(; context = nothing)

Triggers the download of the inversion-derived NEE, GPP, ER, and Rh dataset
(monthly, 1°×1°, 2002–2020), and returns the path to the NetCDF file.

The file `derived_nee_gpp_er_rh_2002_2020.nc` contains:
  - `nee` — NEE from CarbonTracker CT2022 `bio_flux_opt`, g C m⁻² month⁻¹
    (positive = source, fire separated, includes residual LUC and lateral
    fluxes)
  - `gpp` — GOSIF-GPP v2, regridded to 1°, g C m⁻² month⁻¹
    (positive = uptake)
  - `er`  — Ecosystem respiration, residual ER = NEE + GPP, g C m⁻² month⁻¹
    (positive = source)
  - `rh`  — Heterotrophic respiration derived from Hashimoto 2015 monthly
    Rs × annual Rh/Rs ratio, **g C m⁻² day⁻¹** (Hashimoto native units;
    different from nee/gpp/er, see artifact README). Positive = source.
    Hashimoto coverage 1965–2012; 2013–2020 are filled with the 2002–2012
    monthly climatology.
  - `fire_ct`, `fire_gfed5` — diagnostic fire fluxes (GFED4.1s and GFED5.1)

See the artifact README for sign conventions, biases, and citations.
"""
function inversion_nee_dataset_path(; context = nothing)
    dir = @clima_artifact("inversion_nee", context)
    return joinpath(dir, "derived_nee_gpp_er_rh_2002_2020.nc")
end

"""
    imerg_landsea_mask_path(; context = nothing)

Return the path to the IMERG land-sea mask NetCDF file.
The file contains a `landseamask` variable encoding water fraction
(0 = pure land, 100 = pure water/ocean).
"""
function imerg_landsea_mask_path(; context = nothing)
    dir = @clima_artifact("imerg_landsea_mask", context)
    return joinpath(dir, "IMERG_land_sea_mask.nc")
end

"""
    landseamask_file_path(; resolution = "60arcs", context=nothing)

Construct the file path for the landsea mask data NetCDF file,
using 60arcseconds by default.

The other options available include "30arcs" (30arcseconds) or "1deg" (1degree).
"""
function landseamask_file_path(; resolution = "60arcs", context = nothing)
    @assert resolution in ["60arcs", "30arcs", "1deg"]
    filename = "landsea_mask.nc"
    if resolution == "60arcs"
        return joinpath(
            @clima_artifact("landsea_mask_60arcseconds", context),
            filename,
        )
    elseif resolution == "30arcs"
        return joinpath(
            @clima_artifact("landsea_mask_30arcseconds", context),
            filename,
        )
    else
        return joinpath(@clima_artifact("landsea_mask_1deg", context), filename)
    end

end

"""
    earth_orography_file_path(; context=nothing)

Construct the file path for the 60arcsecond orography data NetCDF file.

Downloads the 60arc-second dataset by default.
"""
function earth_orography_file_path(; context = nothing)
    filename = "ETOPO_2022_v1_60s_N90W180_surface.nc"
    return joinpath(
        @clima_artifact("earth_orography_60arcseconds", context),
        filename,
    )
end

"""
    land_topography_statistics_file_path(; context = nothing)

Return the path to the NetCDF file with the land area fraction `land_fraction`
[-], mean land elevation `mean_elevation` [m], and variance of land elevation
`elevation_variance` [m²] of 5-arcminute tiles.
"""
function land_topography_statistics_file_path(; context = nothing)
    dir = @clima_artifact("land_topography_statistics", context)
    return joinpath(dir, "land_topography_statistics.nc")
end

"""
    bedrock_depth_file_path(; context=nothing)

Construct the file path for the 60arcsecond bedrock depth data NetCDF file.

Downloads the 60arc-second dataset by default.
"""
function bedrock_depth_file_path(; context = nothing)
    filename = "ETOPO_2022_v1_60s_N90W180_bed.nc"
    return joinpath(
        @clima_artifact("bedrock_depth_60arcseconds", context),
        filename,
    )
end

"""
    era5_surface_data_1979_2024_path(; context)
Return the path to the folder that contains the ERA5 monthly surface data
from 1979 to 2024.
"""
function era5_surface_data_1979_2024_path(; context = nothing)
    return @clima_artifact(
        "era5_monthly_averages_surface_single_level_1979_2024",
        context
    )
end

"""
    crujra_forcing_data_folder_path(; context = nothing)

Return the path to the directory that contains the forty years of CRU-JRA forcing
data.
"""
function crujra_forcing_data_folder_path(; context = nothing)
    @clima_artifact("crujra_forcing_data", context)
end

"""
    find_crujra_year_paths(start_date, stop_date; context = nothing)

Find the appropriate files of CRU-JRA forcing data to run a simuation starting on
`start_date` and ending on `stop_date`. These will be returned as a list of paths,
one for each year of data needed. The artifact contains data from 1901 to 2023.

We add 1 year to the final date to ensure that everything between
start_date and stop_date is covered. (This is needed, e.g., if the last file
is up to Dec 15th but we want to simulate past that date.)
"""
function find_crujra_year_paths(start_date, stop_date; context = nothing)
    year0 = Dates.year(start_date)
    yearf = Dates.year(stop_date)
    crujra_path = crujra_forcing_data_folder_path(context = context)
    years = collect(
        joinpath(crujra_path, "crujra_forcing_data_$(year)_0.5x0.5.nc") for
        year in year0:yearf
    )
    for year in years
        isfile(year) || error(
            "The year $year does not exist in the CRU-JRA forcing data artifact; please use dates between 1901 and 2023.",
        )
    end
    return years
end

"""
    neural_depth_model_structure_path(;context = nothing)

Return the path to the NeuralDepthModel structure object. This is combined
with the parameters object (see `neural_depth_model_params_path`) to build
the NeuralDepthModel as it appears in Charbonneau et. al. (2025) (https://doi.org/10.1175/AIES-D-24-0040.1)
"""
function neural_depth_model_structure_path(; context = nothing)
    dir = @clima_artifact("neural_snow", context)
    return joinpath(dir, "NeuralDepthModelStructure.jld2")
end

"""
    neural_depth_model_params_path(;context = nothing)

Return the path to the NeuralDepthModel parameters object. This is combined
with the structure object (see `neural_depth_model_structure_path`) to build
the NeuralDepthModel as it appears in Charbonneau et. al. (2025) (https://doi.org/10.1175/AIES-D-24-0040.1)
"""
function neural_depth_model_params_path(; context = nothing)
    dir = @clima_artifact("neural_snow", context)
    return joinpath(dir, "NeuralDepthModelParameters.jld2")
end

"""
    neural_albedo_model_structure_path(;context = nothing)

Return the path to the NeuralAlbedoModel structure object. This is combined
with the parameters object (see `neural_albedo_model_params_path`) to build
the NeuralAlbedoModel as it appears in Charbonneau et. al. (2026) (under review)
"""
function neural_albedo_model_structure_path(; context = nothing)
    dir = @clima_artifact("neural_snow", context)
    return joinpath(dir, "NeuralAlbedoModelStructure.jld2")
end

"""
    neural_albedo_model_params_path(;context = nothing)

Return the path to the NeuralAlbedoModel parameters object. This is combined
with the structure object (see `neural_albedo_model_structure_path`) to build
the NeuralAlbedoModel as it appears in Charbonneau et. al. (2026) (under review)
"""
function neural_albedo_model_params_path(; context = nothing)
    dir = @clima_artifact("neural_snow", context)
    return joinpath(dir, "NeuralAlbedoModelParameters.jld2")
end

end
