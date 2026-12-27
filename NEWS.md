ClimaLand.jl Release Notes
========================
main
----
- ![][badge-💥breaking] ![][badge-🐛bugfix] ![][badge-🔥behavioralΔ] Fixed snow
  sublimation skin energy balance, post-flux phase-change splitting, and
  virtual snow heat-capacity regularization (zero new parameters; external
  `lhf = LH_v0 * E` and latent-only snowfall enthalpy `-LH_f0` are unchanged):
  - Added optional trailing `f_ice = zero(q_sfc)` to
    `surface_temperature_newton_update` (default `0`, leaving `Soil` unchanged;
    `SnowModel` passes `1 - q_l`), added `+(1 - q_l) * LH_f0 * ρ_l * vapor_flux`
    and unified `L_fus` at `T_freeze` in `get_residual_melt_flux` (applying only
    nonpositive residuals at `T_sfc >= T_freeze` as surface melt), and switched
    `surface_temp_scaling_length` to `-d0 * expm1(-max(z, 0) / d0)`.
  - Updated `SnowModel` to share one bounded, branchless external-liquid and
    inventory-limited phase-change split (preserving newly melted surface water
    for one step against bulk refreezing), and delegated `phase_change_flux` to
    the same split.
  - Referenced the phase-independent virtual heat capacity `ρ_l * ΔS * cp_i` to
    `T_freeze` (`U = U_f + C * (T - T_freeze)`), removed the `eps(FT)` bias in
    `liquid_mass_fraction`, and updated snow initialization to use `T_freeze`
    for all `S > 0` (`T = T_freeze, U = 0` for absent snow). **Restart note:**
    existing nonempty snow checkpoints must be reinitialized or converted from
    decoded temperature via `U_new - U_old = ρ_l * ΔS * [cp_i * (T - T_freeze) -
    cp_s(q_l) * (T - T_0)]` (not silently reinterpreted).
  - For `MinimumDensityModel`, replaced the discontinuous `T > T_freeze` runoff
    switch and `heaviside` deadband with continuous fixed-ice drainage to the
    exact drained-state equilibrium ratio `r = q* * (1 + (1 - b) * q*) /
    (1 - θ_r)` (`b = ρ_min / ρ_l`, and `q* >= 0` solving
    `q* * (b + (1 - b) * q*) = θ_r`), vanishing continuously as ice goes to
    zero. Other `AbstractDensityModel`s (including `NeuralDepthModel`) and the
    exported 4-argument `maximum_liquid_mass_fraction` retain their existing
    behavior.

v1.17.4
----
- Updated spun up initial conditions to include the effects of irrigation. PR [#2029](https://github.com/CliMA/ClimaLand.jl/pull/2029)
- ![][badge-✨feature] ![][badge-🔥behavioralΔ] `ZenithAngleAlbedoModel` now
  has a larger snow albedo in the PAR band than in the NIR band, with the
  relative contrast `snow_spectral_albedo_contrast` (default 0.15), and a
  minimum albedo that decreases from `alpha_0` to `alpha_0_warm` (default 0.64)
  over the `snow_albedo_temp_range` (default 1.15 K) below freezing. The
  defaults of `alpha_0` and `delta_alpha` changed from 0.59 and 0.40 to 0.72
  and 0.14. Setting `snow_spectral_albedo_contrast = 0` and
  `alpha_0_warm = alpha_0` removes the two dependencies.
  PR [#2026](https://github.com/CliMA/ClimaLand.jl/pull/2026)

v1.17.3
----
- ![][badge-🔥behavioralΔ] Add perched water table; change runoff parameters; start from fresh set of spun up IC
  PR [#2009](https://github.com/CliMA/ClimaLand.jl/pull/2009)
- ![][badge-🔥behavioralΔ] `make_set_initial_state_from_era5land` now sets the
  soil water content by matching the matric potential of ERA5-Land `swvl`
  between the ERA5-Land (HTESSEL) retention curve and that of the soil model,
  without exceeding `swvl`, and starts the canopy water of a
  `PlantHydraulicsModel` in equilibrium with the root-weighted soil water
  potential.
  PR [#2013](https://github.com/CliMA/ClimaLand.jl/pull/2013)
- ![][badge-✨feature] Added `EnvBeerLambertModel`, a Beer-Lambert radiative
  transfer scheme with leaf albedos and a leaf angle distribution learned from
  environmental conditions, and made it the default. The `BeerLambertModel`
  now also sums the reflections between canopy and ground, so its `trans` is
  the total flux reaching the ground, and `leaf_fAPAR` takes the radiative
  transfer model as a second argument.
  PR [#2012](https://github.com/CliMA/ClimaLand.jl/pull/2012)
- ![][badge-✨feature] Land use, on by default in the default `LandModel` constructors
  (keyword `land_use`, `nothing` to turn it off). The irrigation, held by the top boundary
  condition of the soil (`irrigation`), reaches the soil surface like rain, except on
  lakes, and, like precipitation, is negative into the land (new diagnostic `irr`). By
  default it is `DemandIrrigation`: 1.5 times the transpiration that the irrigated crops
  lack to be unstressed, set every step from the state of the land model, and none when the
  air is below freezing, with the irrigated fraction of the CLM5 surface data for the year
  2000 (new artifact `clm_irrigated_fraction`; new parameters `irrigation_demand_scale` and
  `irrigation_min_moisture_stress`). `prescribed_irrigation_huang2018`
  gives instead a `PrescribedIrrigation`, the monthly climatology over 2001–2010 of the
  irrigation water consumption (the part of the withdrawal that evaporates) of Huang et
  al. (2018), from the new artifact `huang2018_irrigation_water_use`. With the optimal LAI
  model, the cropland of the CLM5 surface data for the year 2000 has the MODIS
  climatological LAI (`Canopy.CroplandLAI`), weighted with the optimal LAI by the crop
  fraction; an optimal LAI model passed as `biomass` has crops only if built with a
  `cropland`.
  Issue [#2002](https://github.com/CliMA/ClimaLand.jl/issues/2002),
  PR [#2004](https://github.com/CliMA/ClimaLand.jl/pull/2004)

v1.17.2
----
- ![][badge-🐛bugfix] ![][badge-🤖precisionΔ] Fixed `canopy_sw_rt_two_stream`
  radiative spikes (`O(10⁵ W m⁻²)` / `NaN`) in `Float32` near the
  direct-diffuse resonance (`cosθs ≈ 0.874` for CLM NIR optics) and
  eliminated low-sun and `α_soil → 0` cancellation by keeping the function
  in uniform `FT` precision, shifting `K` away from `h` within
  `3√eps(FT)`, simplifying the boundary coefficients, and telescoping the
  layer absorption sum to top and bottom canopy fluxes. Near the resonance,
  the flux fractions change by up to `~1e-3` in `Float32`, with a jump of up
  to `~1.5e-3` across it. `n_layers` no longer affects the result.
  PR [#2016](https://github.com/CliMA/ClimaLand.jl/pull/2016)
- ![][badge-✨feature] Added `surface_albedo_par` and `surface_albedo_nir`
  helpers (defaulting to broadband `surface_albedo`, returning canopy-ground
  `par.refl` and `nir.refl` on `LandModel` and `SoilCanopyModel`) and optional
  `spectral_sw::Bool = false` on `CoupledRadiativeFluxes` to allocate
  `SW_d_vis` and `SW_d_nir` and route `compute_PAR!` and `compute_NIR!` to them
  when present.
  PR [#2014](https://github.com/CliMA/ClimaLand.jl/pull/2014)

v1.17.1
----
- ![][badge-🚀performance] The in-place screen-level diagnostics `t2m`, `q2m`,
  and `u10m` no longer allocate a field per surface; on CPUs they allocate
  nothing. The surfaces of integrated models accumulate their area- and
  conductance-weighted sums in the new cache variable `p.screen_level_sums`,
  one surface per kernel. The values are unchanged.
  PR [#2010](https://github.com/CliMA/ClimaLand.jl/pull/2010)
- ![][badge-🐛bugfix] `AutotrophicRespirationModel` counted the leaf dark respiration `Rd`
  twice. Growth respiration is now a fraction of the GPP left after maintenance respiration,
  `Rel * max(GPP - Rpm, 0)` (Clark et al. 2011, Eq. 41), instead of the net assimilation
  `GPP - Rd` minus `Rpm`, which already contains `Rd`; plant respiration rises by `Rel * Rd`.
  The Q10 factor of the maintenance respiration now scales only the root and stem terms, since
  `Rd` has its own temperature response (no change at the default Q10 = 1).
  PR [#2000](https://github.com/CliMA/ClimaLand.jl/pull/2000)

v1.17.0
----
- ![][badge-🐛bugfix] P-model: the Kattge & Knorr (2007) entropy terms of Vcmax and Jmax took
  the instantaneous canopy temperature as the growth temperature. The growth temperature is now a
  prognostic 30-day running mean of the air temperature, `Y.canopy.photosynthesis.T_growth` (new
  parameter `pmodel_growth_temperature_timescale`), used wherever Vcmax and Jmax are converted to or
  from 25 °C.
  PR [#2001](https://github.com/CliMA/ClimaLand.jl/pull/2001)
- ![][badge-🐛bugfix] `set_eff_land_radiation_properties!` now evaluates
  `p.α_sfc` as the mean of the PAR and NIR canopy/ground reflectance factors
  when `SW_d <= eps(FT)` instead of returning `0` at night.
- ![][badge-✨feature] Add `Soil.Runoff.get_total_runoff`, which returns the total (surface
  plus subsurface) soil runoff as a lazy broadcast. The `tr` and `twsa` diagnostics and the
  `LandModel` water budget (`conservation = true`) use it, so `twsa` also works with
  `SurfaceRunoff` and `NoRunoff`, and `conservation = true` also works with `NoRunoff`.
  PR [#1991](https://github.com/CliMA/ClimaLand.jl/pull/1991)
- ![][badge-✨feature] Diagnostic `wtd`, the depth to the water table,
  and a water table leaderboard against
  Fan et al. (2017), from the new artifact `fan2017_water_table_depth_1degree`.
  PR [#1961](https://github.com/CliMA/ClimaLand.jl/pull/1961)
- ![][badge-🐛bugfix] TOPMODEL: points outside the TOPMODEL data's own land mask,
  or where the data give `fmax = 0`, get 0.39, the mean `fmax` of the data, instead
  of 0. With `fmax = 0` a saturated column has no saturation-excess runoff.
  PR [#1961](https://github.com/CliMA/ClimaLand.jl/pull/1961)
- ![][badge-✨feature] Add `prescribed_co2_mauna_loa`, a time-varying, spatially uniform
  atmospheric CO2 from the de-seasonalized monthly means measured at Mauna Loa (1958-2024).
  It replaces the constant 420 ppm as the default `c_co2` of `prescribed_forcing_era5`,
  `prescribed_forcing_crujra`, `prescribed_perturbed_temperature_era5` and
  `prescribed_perturbed_rh_era5`, so every run forced by them (long runs, calibration,
  benchmarks, tutorials) now sees the CO2 of its dates. Pass
  `c_co2 = TimeVaryingInput((t) -> 4.2e-4)` to keep 420 ppm.
  PR [#1990](https://github.com/CliMA/ClimaLand.jl/pull/1990)
- ![][badge-🐛bugfix] The soil O₂ initial condition used the effective porosity of CO₂,
  which dissolves about 30 times more in water than O₂. In layers full of water or ice, the
  soil O₂ volumetric fraction `so2` started far above the atmospheric 0.21 (about 3 at 2 m
  in the long run) and stayed there, since gas barely diffuses through full pores. The
  ERA5-Land, atmosphere-and-parameters and FLUXNET initial conditions, which set uniform
  soil CO₂ and O₂, now also start from the soil state like the one read from file.
  PR [#1984](https://github.com/CliMA/ClimaLand.jl/pull/1984)
- ![][badge-🐛bugfix] O₂ squeezed out when water or ice fills soil pores now leaves the
  soil. It used to stay in the layer, where the soil O₂ fraction `so2` could rise many times
  above the atmospheric 0.21. O₂ above the atmospheric concentration is now released within
  about an hour, and its column total is kept as a flux to the atmosphere
  (`o2_release_flux`), so O₂ mass is conserved.
  PR [#1985](https://github.com/CliMA/ClimaLand.jl/pull/1985)
- ![][badge-🐛bugfix] `Simulations.solve!` rethrows errors from a crashed simulation instead
  of only logging them.
- ![][badge-🐛bugfix] The reference air content `θ_a100` of the soil CO₂ and O₂ diffusivities
  was the water content at a matric potential of -100 cm H₂O instead of the air-filled
  porosity there (`ν` minus that water content). It is now computed by
  `Soil.Biogeochemistry.air_filled_porosity_100cm`. The diffusivities change most in clays
  and in coarse soils, where they were larger than the diffusivity in open air (soil can
  only lower it).
  PR [#1983](https://github.com/CliMA/ClimaLand.jl/pull/1983)
- ![][badge-🔥behavioralΔ] Slow DAMM decomposition with depth, as in Koven et al. (2013):
  the microbial source is multiplied by `exp(-depth / z_τ)`, with
  `soilCO2_decomposition_efolding_depth` z_τ = 0.5 m, and `soilCO2_reference_rate` rises
  from 6.7e-7 to 1.273e-6 kg C m⁻³ s⁻¹ so that global heterotrophic respiration at
  SoilGrids SOC stays about the same. A larger share of it then comes from the topsoil,
  where temperature and moisture vary with the seasons, rather than from deeper soil,
  where they vary little. `Simulations.spin_up_carbon_pools!` takes `soil_carbon = true`
  to also set the soil organic carbon to its equilibrium with the litter of the pools,
  which the long run with prognostic LAI does in its second year.
  PR [#1975](https://github.com/CliMA/ClimaLand.jl/pull/1975)

v1.16.0
----
- Add conservation tracking for the full land model (energy and water)
- ![][badge-🔥behavioralΔ] Raise the DAMM `soilCO2_reference_rate` and `michaelis_constant`
  so soil carbon reaches a steady state (heterotrophic respiration roughly doubles), and
  add the `slit` diagnostic. PR [#1968](https://github.com/CliMA/ClimaLand.jl/pull/1968)
- Run CI on Julia 1.13 instead of 1.12.
  PR [#1955](https://github.com/CliMA/ClimaLand.jl/pull/1955) PR [#1962](https://github.com/CliMA/ClimaLand.jl/pull/1962)
- ![][badge-✨feature] Add `PrognosticCarbonModel`, which carries live vegetation carbon in
  four prognostic pools (sugar, leaf, wood, fine roots) around an LAI model, with the
  allocation of trees and grasses weighted by the tree share of the LAI model (grasses build
  no wood); it respires through `PoolBasedAutotrophicRespirationModel`, and in `LandModel`
  and `SoilCanopyModel` feeds its litter to a prognostic soil organic carbon
  (`PrognosticSoilOrganicCarbon`). Also adds `Canopy.equilibrium_carbon_pools`,
  `Simulations.spin_up_carbon_pools!`, which sets the pools to their equilibrium under the
  mean drivers of a spin-up period, a `biomass` keyword to the integrated-model
  constructors, and the `crd` (canopy leaf respiration) diagnostic. The long run with
  prognostic LAI carries the pools, and its vegetation leaderboard compares `cveg` with the
  live woody carbon of Xu et al. (2021).
  PR [#1846](https://github.com/CliMA/ClimaLand.jl/pull/1846)
- `Canopy.update_biomass!` is renamed `Canopy.update_plant_area_indices!`. The old name is
  deprecated and forwards to the new one. Methods added to `update_biomass!` for custom
  biomass models are no longer called by the canopy's `update_aux!`; define them on
  `update_plant_area_indices!` instead.
  PR [#1846](https://github.com/CliMA/ClimaLand.jl/pull/1846) PR [#1978](https://github.com/CliMA/ClimaLand.jl/pull/1978)
- ![][badge-🐛bugfix] With `PlantHydraulicsModel`, `PiecewiseMoistureStressModel`, and a
  prognostic soil, the root zone moisture stress factor `βm` was zero since v1.15.0, which
  shut down photosynthesis; it is again the root-weighted mean of the layer stress factors.
  PR [#1952](https://github.com/CliMA/ClimaLand.jl/pull/1952)

v1.15.0
----
- ![][badge-🔥behavioralΔ] Introduce steady state hydraulics model and make default.
  Adjust piecewise soil moisture stress low value to be equal to the wilting point;
  correct bug in the high value.
  PR [#1937](https://github.com/CliMA/ClimaLand.jl/pull/1937)
- ![][badge-🐛bugfix] TOPMODEL subsurface runoff treats a water table above the
  surface as one at the surface, so the flux never exceeds `R_sb`.
  PR [#1945](https://github.com/CliMA/ClimaLand.jl/pull/1945)
- ![][badge-🔥behavioralΔ] The scalar roughness length of snow is 1 mm instead of
  ClimaParams' 8 cm. PR [#1947](https://github.com/CliMA/ClimaLand.jl/pull/1947)

v1.14.1
----
- ![][badge-🐛bugfix] Fix broken Box links for modis_clumping_index,
  bonan_richards_eqn, and lehmann2008_evaporation artifacts.

v1.14.0
----
- ![][badge-💥breaking] API changes of the optimal-LAI model: `optimal_lai_z` is replaced
  by `optimal_lai_z_tree` and `optimal_lai_z_grass`, and `SAI_coeff` and `RAI_coeff` by
  `SAI_coeff_tree`, `SAI_coeff_grass`, `RAI_coeff_tree` and `RAI_coeff_grass`;
  `ZhouOptimalLAIModel{FT}(parameters; ...)` requires a `tree_share`; its prognostic
  `VPDA0_annual`, an A0-weighted VPD sum, is replaced by `VPDgs_annual`, the VPD summed
  while the air is above freezing, and eight time-integrated variables are added;
  `compute_A0_and_χ` is replaced by `compute_A0`, which returns no χ and takes no
  growing-season VPD; `compute_L_max` and `compute_L_steady_target` take the annual
  transpiration of the potential GPP (`potential_gpp_transpiration`) in place of `ca_pa`,
  `chi` and `vpd_gs`; `potential_evaporation` drops its humidity, wind and height
  arguments; and the C3/C4 competition functions take the growing-season length.
  PR [#1901](https://github.com/CliMA/ClimaLand.jl/pull/1901)
- ![][badge-🔥behavioralΔ] The unit cost ratios and the cost of Jmax of the P-model
  (`pmodel_β_c3`, `pmodel_β_c4`, `pmodel_cstar`) default to the P-model values of
  pyrealm, 146, 146/9 and 0.41, rather than the 112, 1.76 and 0.463 calibrated in #1926.
  They set both GPP and the potential GPP of `ZhouOptimalLAIModel`, with which Zhou et al.
  (2025) and the C3/C4 competition were fitted; the calibrated values favoured C4 in
  tropical forests and lowered the potential GPP by 12–20%.
  PR [#1901](https://github.com/CliMA/ClimaLand.jl/pull/1901)
- ![][badge-🔥behavioralΔ] `ZhouOptimalLAIModel` follows Zhou et al. (2025) more
  closely, and extends it where LAI was too compressed against MODIS. The PET of the
  aridity index behind `f0` is the Priestley-Taylor PET of SPLASH rather than FAO-56. The
  water limit of the seasonal maximum LAI uses the VPD of the moist growing season (above
  freezing, with the water input of the last 30 days at least half the PET; in a land
  model with snow, the water reaching the soil, which includes snowmelt) rather than an
  A0-weighted VPD, and the transpiration of the potential GPP blends those of the C3 and
  C4 pathways, each with its own ci/ca ratio at the growing-season temperature. The unit
  cost of leaves is the geometric mean of those of trees and grasses weighted by the tree
  share, by default diagnosed from the simulated climate (`tree_share =
  ClimateTreeShare()`: a logistic of the LAI_max of a tree canopy, the number of dry
  months and the growing-season temperature), or prescribed, e.g. from the natural
  vegetation of the CLM surface data (`clm_tree_share`); its maintenance share
  (`optimal_lai_maintenance_share`) scales with the days and temperature above freezing.
  Trees keep `optimal_lai_tree_retention` of their LAI_max through the unfavourable
  season. The realized C3 GPP of the competition's tree cover includes the soil-moisture
  stress and is scaled to a year-long growing season. The leaf costs, the maintenance
  share, `optimal_lai_sigma`, the tree retention and the climate tree share are
  calibrated against MODIS LAI and the CLM tree share in an offline emulator of the
  model (annual-mean LAI RMSE 0.73 and bias −0.05 at 226 natural-vegetation points).
  This raises humid tropical and boreal forests and lowers savannas and grasslands,
  whose LAI range was too compressed.
  PR [#1901](https://github.com/CliMA/ClimaLand.jl/pull/1901)
- ![][badge-🔥behavioralΔ] The stem and root area indices are proportional to the
  maximum LAI with factors that the tree share weights between trees and grasses, which
  have little stem area but more root area per unit of leaf area. With prescribed LAI,
  the MODIS maximum LAI is weighted by the CLM tree share, which keeps the land means of
  the previous SAI and RAI; `ZhouOptimalLAIModel`, which had a constant SAI of 0 and RAI
  of 1, follows its own seasonal maximum LAI (`LAI_max`, now in the cache) and tree
  share by default (`AreaIndexFromMaxLAI`), and takes the canopy height of the CLM
  surface data instead of a constant 1 m. New `sai` diagnostic.
  PR [#1901](https://github.com/CliMA/ClimaLand.jl/pull/1901)
- ![][badge-✨feature] `ZhouOptimalLAIModel` starts from the monthly states of 2008 of a
  spin-up of the model where they have data, read at the date of the initial time and
  interpolated between months, and from the climatology of the `optimal_lai_inputs`
  artifact elsewhere. The states and the CLM5 tree share and crop fraction are in the new
  `optimal_lai_state_and_clm_maps` artifact (`Artifacts.optimal_lai_state_path`,
  `Artifacts.clm_tree_share_path`, `Artifacts.clm_crop_fraction_path`).
  `set_canopy_component_initial_conditions!` takes the keywords `state_path` and `t0`,
  and `make_set_initial_state_from_file` for a `LandModel` takes an
  `optimal_lai_state_path` (`nothing` for the climatology alone). The prognostic-LAI
  `LandModel` constructor takes its biomass model as a `biomass` keyword.
  PR [#1901](https://github.com/CliMA/ClimaLand.jl/pull/1901)
- ![][badge-✨feature] A `FlagshipVegetationMetrics` leaderboard source compares LAI
  with MODIS, and the C3 fraction and the tree share with static maps of the CLM surface
  data, over natural vegetation: cells where cropland covers more than half of the land
  are left out. LAI moves out of `FlagshipCarbonMetrics`. `make_leaderboard_plots` takes
  a `spin_up_months` keyword. The optimal-LAI long run plots the new source, and runs for
  3 years, comparing the last.
  PR [#1901](https://github.com/CliMA/ClimaLand.jl/pull/1901)
- ![][badge-🔥behavioralΔ] Update to ClimaDiagnostics v0.4. NetCDF diagnostics
  no longer have `date` and `date_bnds`, and `time` is in seconds since
  `start_date`. Time-reduced diagnostics no longer include the initial state,
  and the times saved for the `DictWriter` and `HDF5Writer` are saved at the
  start of the output window. The default NetCDF diagnostics of a restarted
  `LandSimulation` are now correctly dated.
  PR [#1932](https://github.com/CliMA/ClimaLand.jl/pull/1932)
- ![][badge-✨feature] Diagnostics are reproducible when restarting a
  simulation.
  PR [#1932](https://github.com/CliMA/ClimaLand.jl/pull/1932)
- ![][badge-✨feature] Add GRACE terrestrial water storage data (`grace` artifact) as
  a calibration target, and the `twsa` diagnostic.
  PR [#1930](https://github.com/CliMA/ClimaLand.jl/pull/1930)
- ![][badge-🚀performance] Make the model structs mutable, which halves the compile
  time of the global snowy land model.
  PR [#1906](https://github.com/CliMA/ClimaLand.jl/pull/1906)
- ![][badge-🔥behavioralΔ] Recalibrate 18 default parameters of the global
  P-model land model against seasonal ERA5 latent and sensible heat fluxes and
  upwelling longwave radiation, and GOSIF GPP (Dec 2003 - Nov 2019, prescribed
  MODIS LAI): the P-model costs and acclimation rate, `moisture_stress_c`, the
  canopy roughness, `leaf_Cd`, `canopy_K_lw`, `SAI_coeff`, `RAI_coeff`, the
  stem reflectances, the sub-canopy wind extinction and minimum reference
  height, and the bare-soil `maximum_dry_soil_layer_depth` and
  `soil_scalar_roughness_length`, now set in `default_parameters.toml`. Over
  Dec 2017 - Nov 2019, the annual-mean RMSE drops from 16.2 to 11.3 W m⁻² for
  the latent heat flux, from 16.5 to 10.9 W m⁻² for the sensible heat flux,
  from 4.6 to 4.0 W m⁻² for the upwelling longwave radiation, and from 1.21 to
  1.13 g C m⁻² day⁻¹ for GPP.
  PR [#1926](https://github.com/CliMA/ClimaLand.jl/pull/1926)
- ![][badge-🐛bugfix] Close the soil skin energy balance within the
  Monin-Obukhov iterations of SurfaceFluxes 1.6, which prevent surface-callback
  oscillations at low wind speed under buoyancy-dependent gustiness; decide the
  phase of the soil surface once per solve from the top cell, so that the
  balance keeps a root when the skin cools through the freezing temperature;
  and return one from `soil_evaporation_beta` when the aerodynamic and soil
  vapor conductances both vanish.
  PR [#1928](https://github.com/CliMA/ClimaLand.jl/pull/1928)
- ![][badge-🔥behavioralΔ] Use spatially varying canopy height and
  stem/root area indices in global models with a prescribed LAI, by default;
  replace true canopy height in plant hydraulics with a hydraulic height,
  floored at `minimum_hydraulic_height` (1 m); lower
  `canopy_subcanopy_min_reference_height` to 0.5 m. The atmospheric drivers
  carry the SurfaceFluxes.jl reference convention of their height
  (`reference`), which all turbulent flux functions take: ERA5, CRU-JRA, and
  `CoupledAtmosphere` forcing heights are above the apparent sink for momentum
  (`ReferenceAboveApparentSink`), and FLUXNET and `PrescribedAtmosphere`
  heights are above the ground (`ReferenceAboveSurface`) by default.
  `surface_height` is renamed `surface_elevation`; the old name, and the form
  of `turbulent_fluxes_at_a_point` without a reference (measured from the
  ground), are deprecated and kept for ClimaCoupler.
  PR [#1907](https://github.com/CliMA/ClimaLand.jl/pull/1907)
- ![][badge-🔥behavioralΔ] Fix unbounded canopy heating in coupled simulations:
  `CoupledAtmosphere` keeps convective gustiness, the P-model stomatal conductance
  cannot go negative, and an absent canopy relaxes to the air temperature (new
  parameter `absent_canopy_relaxation_time`).
  PR [#1923](https://github.com/CliMA/ClimaLand.jl/pull/1923)
- ![][badge-🔥behavioralΔ] Use 0.25° MODIS LAI of the land part of each cell
  (`modis_lai_0.25deg`, `modis_lai_climatology_0.25deg`, and
  `modis_max_lai_0.25deg` artifacts, from
  [ClimaArtifacts#186](https://github.com/CliMA/ClimaArtifacts/pull/186)) for
  the prescribed, climatological, and maximum LAI, `get_maxLAI_at_site`, and
  the leaderboard and calibration LAI target. The previous 1° data counted
  water as LAI = 0, so the LAI of coastal and lake-side cells was too low by
  their land fraction. Ocean cells are filled from the nearest land cells.
  PR [#1918](https://github.com/CliMA/ClimaLand.jl/pull/1918)
- ![][badge-✨feature] The MON column of the annual leaderboards
  (`*_sim_annual_time_avg_over_all_years.png`) shows the seasonal cycle of the
  northern and southern hemisphere means (solid and dashed) instead of the
  global mean, which is dominated by the northern hemisphere.
  PR [#1909](https://github.com/CliMA/ClimaLand.jl/pull/1909)
- ![][badge-🔥behavioralΔ] Cap the stability of the land surface turbulent
  fluxes at the stability of maximum sensible heat flux
  (`SurfaceFluxes.MaxHeatFluxStabilityCap`, set in
  `ClimaLand.surface_flux_config`), so that canopies, bare soil, and snow stay
  coupled to the atmosphere in stable conditions.
- ![][badge-🔥behavioralΔ] Add convective gustiness: the default gustiness of
  `PrescribedAtmosphere` and of the ERA5, CRU-JRA, and FLUXNET forcing helpers
  is `SurfaceFluxes.FlooredDeardorffGustinessSpec(1 m/s)`, the larger of a
  1 m/s floor and the Deardorff convective velocity of the flux solve.
  `PrescribedAtmosphere` stores a number passed for `gustiness` as a
  `SurfaceFluxes.ConstantGustinessSpec`; `CoupledAtmosphere` keeps a constant
  gustiness, which `ClimaLand.gustiness_spec` wraps the same way.
- ![][badge-🔥behavioralΔ] Evaluate the soil and snow turbulent fluxes below a
  canopy at a sub-canopy reference height, the canopy apparent sink height
  `d + z_0m` but at least `canopy_subcanopy_min_reference_height` (default
  0.5 m) above the ground, with the wind attenuated by `exp(-α (LAI + SAI))`
  (`canopy_subcanopy_wind_extinction_coefficient`, default 0.5) and the
  temperature and humidity of the canopy air (`Canopy.subcanopy_forcing`);
  the coupling is one-way, without a budget of the canopy air space.
  Where plants are absent (`LAI + SAI < 0.05`), the ground is forced by the
  atmosphere directly. `LandModel` and `SoilCanopyModel` compute the canopy
  turbulent fluxes before the ground skin solves and the root fluxes after
  them.
- ![][badge-🔥behavioralΔ] Floor the canopy surface humidity at the
  atmospheric value and zero the canopy latent heat flux and transpiration
  where the vapor flux is not positive, so that condensation does not reverse
  transpiration through stomata.
- ![][badge-🔥behavioralΔ] Use the plant area index `LAI + SAI` and
  plant-area-weighted optical properties for canopy shortwave and longwave
  radiation, heat capacity, and sensible heat exchange; the absorbed PAR that
  drives photosynthesis and fluorescence is weighted by the leaf share
  `LAI / (LAI + SAI)` (`Canopy.leaf_fAPAR`).
- ![][badge-🔥behavioralΔ] `FarquharModel`: `Vcmax25` is the capacity at the
  top of the canopy, scaled to the canopy-mean leaf value by
  `(1 - exp(-kn LAI)) / (kn LAI)` (Bonan 2019, Eq. 15.6), with `kn` from the
  new TOML parameter `canopy_nitrogen_extinction_coefficient` (default 0.5).
  Setting it to zero recovers canopy-mean values of `Vcmax25`.
- ![][badge-🔥behavioralΔ] `PModel`: apply the soil moisture stress factor
  `βm` instantaneously while the acclimated capacities stay well-watered.
  `PiecewiseMoistureStressModel`: set the upper threshold to the field capacity
  at the inflection point of the van Genuchten curve
  (`Soil.field_capacity_saturation`) when soil hydrology parameters are given.
- ![][badge-🔥behavioralΔ] Set the canopy displacement height coefficient
  `canopy_d_coeff` to 0.67.
- ![][badge-🔥behavioralΔ] Adopt the SurfaceFluxes 1.5 convention that the
  surface state applies at the displacement height `d`: the sensible heat flux
  is driven by `cp (T_atmos - T_sfc) + g (Δz - d)`, and the surface air
  density is extrapolated over `Δz - d`, in the solves and in the land code
  that reproduces parts of them.
- ![][badge-🔥behavioralΔ] `AtmosDrivenCanopyBC` throws an `ArgumentError` when
  the reference height of a `PrescribedAtmosphere` does not exceed the canopy
  displacement height plus the larger roughness length, where SurfaceFluxes
  would return `NaN` fluxes.
- ![][badge-🔥behavioralΔ] Start the snow surface temperature solve of the
  `EquilibriumGradientTemperatureModel` from
  `min((T_air + T_snow)/2, T_freeze)`, at or below the freezing cap of the
  solution.
- ![][badge-✨feature] Add the screen-level diagnostics `t2m`, `q2m`, and
  `u10m`: temperature and humidity 2 m above the apparent sink for heat and
  wind speed 10 m above the apparent sink for momentum, reconstructed from the
  Monin-Obukhov profiles of the flux solves (`ClimaLand.screen_level_values`).
  Integrated models average over their surfaces weighted by area fraction and
  heat conductance (`ClimaLand.screen_level_mean`), with the canopy counted
  only where plants are present. The turbulent flux caches store the solve
  state these need (`ustar`, `ζ`, `Δz_eff`, `q_sfc`, and for the canopy
  `T_sfc`).
- ![][badge-✨feature] Register the soil fluxes below the canopy, `soilrn`,
  `soilshf`, and `soillhf`, as possible diagnostics of `LandModel` and
  `SoilCanopyModel`.
- ![][badge-🐛bugfix] Bound the initial soil water content of FLUXNET
  simulations below by the permanent wilting point (ψ = -150 m), which avoids
  NaNs at sites whose observed water content lies below the residual water
  content (US-SRG).
- ![][badge-🐛bugfix] Convert `soil_vg_α` at US-NR1, US-MOz, and US-Ha1 to
  m⁻¹, set `K_sat_plant` at US-NR1 and US-Ha1 to the default, and mask frozen
  soil moisture readings when initializing FLUXNET simulations.
- ![][badge-🐛bugfix] Update `p.soil.θ_l` in `make_update_implicit_aux` of
  `Soil.EnergyHydrology`, so that implicit evaluations see the updated liquid
  water fraction.
- Requires SurfaceFluxes 1.6 and ClimaParams 1.3.1.

v1.13.0
----
- ![][badge-🔥behavioralΔ] Solve for the soil skin temperature (`p.soil.turbulent_fluxes.T_sfc`) from the surface energy
  balance within the Monin-Obukhov iterations, separating the radiating and
  turbulent-exchange surface of the soil from the top cell center by the
  half-cell conduction resistance `Δz_top/κ_top`, for standalone
  `EnergyHydrology` and all integrated models, with a prescribed or coupled
  atmosphere. The same solve yields the soil turbulent fluxes, which are
  stored with the skin temperature. Over a frozen top cell, the skin temperature is capped at the
  depressed freezing temperature. Conduction to a snowpack still uses the
  top cell temperature.
  PR [#1894](https://github.com/CliMA/ClimaLand.jl/pull/1894)
- ![][badge-🔥behavioralΔ] Include the porous-media tortuosity factor (`soil_tortuosity`) in the
  dry-soil-layer resistance of `soil_conductance`, evaluated with the
  air-filled porosity of the air-dry layer, `ν - θ_r - θ_i`, as in CLM5;
  `soil_conductance` is written in resistance form so that a saturated surface
  evaporates at the potential rate.
  PR [#1894](https://github.com/CliMA/ClimaLand.jl/pull/1894)
- ![][badge-🐛bugfix] Fix the conduction lengths in the snow-soil ground heat flux and the lake
  sediment heat flux: `Δz_top` is the half-thickness of the top soil layer and
  was halved once more, doubling the soil-side conductance; the snow-side path
  is now half the snow depth, capped at `Δz_top`.
  PR [#1894](https://github.com/CliMA/ClimaLand.jl/pull/1894)
- ![][badge-✨feature] Compare modeled soil temperature with FLUXNET observations at the depth of
  the sensor: `diagnostic_as_vectors` and `LandSimVis.make_timeseries` take a
  `depth` keyword that interpolates between layer centers, and
  `FluxnetSimulations.get_sensor_depths` records the documented sensor depths
  (US-Var: soil temperature at 2, 4, 8, 16, 32 cm; water content at the
  surface, 10, 20 cm), used by `run_fluxnet.jl` and `vaira_paper.jl`.
  PR [#1894](https://github.com/CliMA/ClimaLand.jl/pull/1894)
- ![][badge-🚀performance] The snow surface temperature of the
  `EquilibriumGradientTemperatureModel` is capped at the freezing temperature
  within the Monin-Obukhov iterations, so the same solve yields the snow
  turbulent fluxes at the capped temperature, and the second flux solve is
  dropped. The soil skin and snow surface temperature solves share the
  SurfaceFluxes.jl call (`surface_fluxes_at_a_point`), the flux
  post-processing (`turbulent_fluxes_from_output`), and the Newton update of
  the surface energy balance (`surface_temperature_newton_update`).
  PR [#1894](https://github.com/CliMA/ClimaLand.jl/pull/1894)
- ![][badge-💥breaking] The snow surface temperature is stored with the snow
  turbulent fluxes, in `p.snow.turbulent_fluxes.T_sfc`, as the soil skin
  temperature is in `p.soil.turbulent_fluxes.T_sfc`; `p.snow.T_sfc` is
  removed. `compute_turbulent_fluxes_at_a_point` is removed; use
  `turbulent_fluxes_at_a_point`, which returns the same fluxes as a
  NamedTuple. PR [#1894](https://github.com/CliMA/ClimaLand.jl/pull/1894)
- ![][badge-🐛bugfix] `SoilSnowModel` solves for the snow surface temperature
  before computing the snow-soil ground heat flux, which depends on it through
  the snowpack temperature profile; the flux used the snow surface temperature
  of the previous evaluation (zero at initialization).
  PR [#1894](https://github.com/CliMA/ClimaLand.jl/pull/1894)
- ![][badge-🔥behavioralΔ] The leaderboards and the calibration observations use
  NaN-aware resampling, so cells next to the ocean in the observations are no
  longer dropped. PR [#1891](https://github.com/CliMA/ClimaLand.jl/pull/1891)
- ![][badge-✨feature] `FluxnetSimulations.get_location` and `get_fluxtower_height` now
  work at any FLUXNET2015 site, reading the site metadata of the `fluxnet2015` artifact
  (not downloadable; see ClimaArtifacts), so the default `LandModel` can be run at any
  site (`experiments/integrated/generic_site/run_generic_site.jl`). Adds
  `get_site_info` and `get_canopy_height` metadata helpers, a
  `required_columns` keyword to `get_data_dates` that trims leading and trailing
  missing forcing, and ecosystem respiration (`er`) to the fluxnet comparison data.
  PR [#1896](https://github.com/CliMA/ClimaLand.jl/pull/1896)

1.12.3
----
- ![][badge-🔥behavioralΔ] Optimal-LAI climate inputs (`f0`, growing-season VPD and length)
  are now computed throughout the simulation from time-integrated prognostic variables;
  trees vs grass and C3 vs C4 are now predicted by `ZhouOptimalLAIModel` (stored in
  `p.canopy.biomass.composition`, diagnostics `ftr`, `fc3g`, `fc4g`, `fc3`) and used by
  photosynthesis; potential GPP now assumes moisture stress is 1. `z`/`sigma`/`alpha`
  recalibrated to 29.2/1.01/0.202, and the P-model, moisture-stress and canopy-flux defaults
  updated from a separate calibration.
  PR [#1831](https://github.com/CliMA/ClimaLand.jl/pull/1831)
- ![][badge-💥breaking] `ZhouOptimalLAIModel` no longer uses the `optimal_lai_inputs` keyword
  argument, and requires the P-model; `optimal_lai_f0` is renamed `optimal_lai_f0_max`;
  `get_Vcmax25_leaf` and `get_Vcmax25_canopy` take the canopy model as a fourth argument.
  PR [#1831](https://github.com/CliMA/ClimaLand.jl/pull/1831)
- ![][badge-✨feature] The global land model restart test (`test/integrated/restart.jl`)
  also runs with `ZhouOptimalLAIModel`, whose time-integrated variables are checkpointed
  with the rest of the state. PR [#1831](https://github.com/CliMA/ClimaLand.jl/pull/1831)
- ![][badge-🐛bugfix] Where the optimal-LAI initial-condition file has no data (`f0` south
  of 60°S, ocean pixels picked up by coastal cells), `ZhouOptimalLAIModel` starts from a
  bare canopy instead of NaN, so LAI is predicted over Antarctica.
  PR [#1831](https://github.com/CliMA/ClimaLand.jl/pull/1831)
- Fix the 10 cm soil water mass diagnostic for standalone soil models, register
  the optimal-LAI and soil CO2 ppm diagnostics only for models that support
  them, and fix the default time interpolation of the perturbed ERA5 drivers.
  Re-enable the neural snow tool tests (now using local data fixtures), add
  unit tests for the diagnostics compute methods, show methods, perturbed
  drivers and the `LandSimulation` interface, and exclude the plotting and
  Fluxnet extensions from Codecov.
  PR [#1883](https://github.com/CliMA/ClimaLand.jl/pull/1883)
- Add an ERA5-forced single column tutorial.
  PR [#1885](https://github.com/CliMA/ClimaLand.jl/pull/1885)
- Add a vapor pressure deficit diagnostic (`vpd`) for models with a canopy.
  PR [#1885](https://github.com/CliMA/ClimaLand.jl/pull/1885)

v1.12.2
----
- Bug fix in SIF computation PR[#1877](https://github.com/CliMA/ClimaLand.jl/pull/1877)
- Update compat to ClimaTimeSteppers v1 PR[#1878](https://github.com/CliMA/ClimaLand.jl/pull/1878)

v1.12.1
----
- Update compat to ClimaCore v0.16 PR[#1869](https://github.com/CliMA/ClimaLand.jl/pull/1869)

v1.12.0
----
- ![][badge-✨feature] Partitioning leaderboard, zonal-mean, and
  interannual-spread panels.
  PR [#1836](https://github.com/CliMA/ClimaLand.jl/pull/1836)
- ![][badge-✨feature] Change initial condition function name from
  set_subseasonal to set_from_era5land.
  PR [#1858](https://github.com/CliMA/ClimaLand.jl/pull/1858)
- ![][badge-✨feature] Add a `ColumnEnsemble` domain: a `Column` alias holding
  an ensemble of independent columns. PR
  [#1826](https://github.com/CliMA/ClimaLand.jl/pull/1826)
- ![][badge-✨feature] Use the `WorkerBackend` for calibration on Derecho, so
  workers start as soon as they are available and are packed onto a single node
  to save GPU hours. PR [#1860](https://github.com/CliMA/ClimaLand.jl/pull/1860)

v1.11.2
-------
- ![][badge-✨feature] Add a restart test for the global land model with the P-model
  (`test/integrated/restart.jl`): restarting from a checkpoint reproduces an uninterrupted
  run bit-for-bit. PR [#1840](https://github.com/CliMA/ClimaLand.jl/pull/1840)

v1.11.1
-------
- ![][badge-🔥behavioralΔ] Add support for ClimaCore v0.15.
  PR [#1849](https://github.com/CliMA/ClimaLand.jl/pull/1849)
- ![][badge-✨feature] Add a `TimeIntegratedVariable` utility for prognostic time-integrated
  variables — a running mean/sum or plain time-integral stored in `Y` and advanced by the
  time-stepper (no callback, checkpoint/restart-safe). PR [#1797](https://github.com/CliMA/ClimaLand.jl/pull/1797)
- ![][badge-🔥behavioralΔ] Make the optimal-LAI and P-model acclimation states continuous
  prognostic time-integrated variables in `Y`, replacing the local-noon callbacks so they
  evolve smoothly every timestep and are exactly reproducible across checkpoint/restart. The
  P-model `AccVars` relaxes toward the instantaneous optimum weighted onto solar noon (a
  smooth midday window, unit daily mean). The optimal-LAI state is set in `set_ic!`, so a
  custom initial-condition function must call `set_canopy_biomass_initial_conditions!`.
  Adds the `pra` diagnostic and the `optimal_lai_tau_long_term` parameter.
  PR [#1797](https://github.com/CliMA/ClimaLand.jl/pull/1797)
- ![][badge-✨feature] Add a leaderboard of the model's energy and water partitioning against
  ERA5 (`Partitioning_leaderboard.png`), and zonal-mean, seasonal-cycle and
  interannual-variability panels to the annual leaderboards.
  PR [#1836](https://github.com/CliMA/ClimaLand.jl/pull/1836)
- ![][badge-🚀performance] Resolve each leaderboard's land-sea mask once instead of on every
  masked slice, taking a 19-year run of all leaderboards from ~40 min to ~8 min.
  PR [#1836](https://github.com/CliMA/ClimaLand.jl/pull/1836)
- ![][badge-🐛bugfix] Correct the units of the `trans` diagnostic from `m s^-1` to
  `kg m^-2 s^-1`. PR [#1836](https://github.com/CliMA/ClimaLand.jl/pull/1836)
- ![][badge-🔥behavioralΔ] Read single-site plotting data through `site_timeseries`, which works
  with either output writer, and fix the `DictWriter` timestamps across a year boundary.
  PR [#1836](https://github.com/CliMA/ClimaLand.jl/pull/1836)

v1.11.0
-----
- ![][badge-🔥featureΔ] Use latest SF version which enables us to do a single rather than nested set of solves for the snow surface temperature. Since this SF release was a breaking change, upgrade compat to 1.2. We now use the snow surface temperature parameterization based on the equilibrium gradient approach by default [#1774](https://github.com/CliMA/ClimaLand.jl/pull/1774)

v1.10.3
-----
- ![][badge-🐛bugfix] Fix the P-model intercellular CO2 (`ci`): guard the water-stress factor
  `ξ` so `ci` no longer returns a `NaN` when `ξ = 0` (recovering the `ci = Γ*` limit), which
  previously propagated through GPP, `An`, stomatal conductance, and the canopy turbulent
  fluxes. PR [#1811](https://github.com/CliMA/ClimaLand.jl/pull/1811)
- ![][badge-🔥behavioralΔ] Update the SIF `kd_p2` parameter (0.0273 → 0.0773, Tol et al. 2014)
  and correct the `sif` diagnostic units to `W m^-2 sr^-1 μm^-1`. PR [#1812](https://github.com/CliMA/ClimaLand.jl/pull/1812)
- ![][badge-🐛bugfix] Fix a C4 typo in `compute_chi`: the C4 intercellular CO2 used the C3
  dryness sensitivity `ξ_c3` instead of `ξ_c4`, biasing the blended χ (and hence the
  optimal-LAI water-limitation term) at C4 and mixed C3/C4 cells. PR [#1805](https://github.com/CliMA/ClimaLand.jl/pull/1805)
- ![][badge-🐛bugfix] Build the leaderboard/calibration MODIS `lai` obs
  (`get_modis_lai_obs_var`) as a calendar-monthly mean instead of a month-start
  snapshot, matching the model's monthly-mean `lai` diagnostic. The snapshot led
  the mean by ~half a month, biasing the seasonal cycle of prescribed-LAI runs.
  Also shifts the LAI calibration target by up to ~0.2 m² m⁻².
  PR [#1806](https://github.com/CliMA/ClimaLand.jl/pull/1806)

v1.10.2
-----
- ![][badge-🔥behavioralΔ] Remove SAI from energy fluxes, tendency PR [#1782](https://github.com/CliMA/ClimaLand.jl/pull/1782)
- ![][badge-🔥behavioralΔ] Set the `optimal_lai_z`/`optimal_lai_sigma`/`optimal_lai_alpha`
  defaults to values calibrated against MODIS LAI (Yuan et al. 2017): 21.4 / 0.939 / 0.0701.
  Only affects runs using prognostic LAI (`ZhouOptimalLAIModel`); the prescribed-LAI default
  is unchanged. PR [#1794](https://github.com/CliMA/ClimaLand.jl/pull/1794)
- ![][badge-✨feature] Add a `PROGNOSTIC_LAI` switch to `experiments/long_runs/snowy_land_pmodel.jl`
  to run with prognostic optimal LAI instead of prescribed MODIS LAI, and run it weekly on CI
  (plus on demand via the `long run opt lai` label). PR [#1794](https://github.com/CliMA/ClimaLand.jl/pull/1794)
- ![][badge-✨feature] Add an `INVERSION` leaderboard (model vs inversion-derived NEE/GPP/ER,
  plus MODIS LAI on prognostic-LAI runs only) to the snowy-land long run. PR [#1794](https://github.com/CliMA/ClimaLand.jl/pull/1794)

v1.10.1
-----
- Fix GPU crash in CLM canopy radiation parameter regridding

v1.10.0
-----
- ![][badge-🔥behavioralΔ] use the Sturm et al snow thermal K parameterization, ROSETTA parameters,
   and new spun up initial conditions. PR [#1772](https://github.com/CliMA/ClimaLand.jl/pull/1766)
- ![][badge-✨feature] Add selectable snow thermal conductivity parameterizations
  (`JordanSnowConductivityModel`, default, after Jordan 1991; and
  `SturmSnowConductivityModel`, after Sturm et al. 1997) and a piecewise-linear
  snow-bottom-temperature parameterization (`snow_T_bottom`) used to compute the
  snow-soil ground heat flux. Adds the `snowtb`, `snowtsfc`, `snowtbot`, `snowk`, and
  `ghf` diagnostics. PR [#1766](https://github.com/CliMA/ClimaLand.jl/pull/1766)
- ![][badge-💥breaking] The `SnowParameters` field `κ_ice` is replaced by `κ_snow`, an
  `AbstractSnowConductivityModel` (default `JordanSnowConductivityModel`). PR [#1766](https://github.com/CliMA/ClimaLand.jl/pull/1766)
- ![][badge-🔥behavioralΔ] The snow-soil ground heat flux is now driven by the
  temperature at the bottom of the snowpack rather than the bulk snow temperature,
  changing the snow/soil energy exchange. PR [#1766](https://github.com/CliMA/ClimaLand.jl/pull/1766)
- Add Calibrate-Emulate-Sample (CES) UQ pipeline: `experiments/calibration/emulate.jl` and `sample.jl` extend the existing ClimaCalibrate workflow with GP emulation and RWMH-MCMC posterior sampling; add two site-level CES tutorials (perfect-model and observation-based) demonstrating full uncertainty quantification for Vcmax25 and g1 at US-MOz PR[#1764](https://github.com/CliMA/ClimaLand.jl/pull/1764)

v1.9.0
-----
- Add Rosetta-derived spatially varying van Genuchten soil parameters (Montzka et al. 2017) as an option PR[#1763](https://github.com/CliMA/ClimaLand.jl/pull/1763)
- Reduce unnecessary computation for sublimation, shortwave radiation, and implicit cache; removal of make_imp_tendency and make_update_jacobian functions PR[#1757](https://github.com/CliMA/ClimaLand.jl/pull/1757)
- Add `inversion_nee` artifact (inversion-derived NEE/GPP/ER/Rh, monthly 1°×1°, 2002–2020) and `inversion_nee_dataset_path` accessor PR[#1760](https://github.com/CliMA/ClimaLand.jl/pull/1760)
- Make SoilCO2 and O2 implicitly stepped PR[#1752](https://github.com/CliMA/ClimaLand.jl/pull/1752)
- Change timestep to 900s from 450s in calibration, longruns and benchmarks; reduce the number of short/default diagnostics PR[#1756](https://github.com/CliMA/ClimaLand.jl/pull/1756)

v1.8.3
-----
- Replace `CTS.DistributedODEAlgorithm` with `CTS.TimeSteppingAlgorithm` to match upstream CTS callback rename PR[#1751](https://github.com/CliMA/ClimaLand.jl/pull/1751)

v1.8.2
-----
- Remove allocation and clipping of Y PR[#1748](https://github.com/CliMA/ClimaLand.jl/pull/1748)
- Improve benchmarks pipeline PR[#1741](https://github.com/CliMA/ClimaLand.jl/pull/1741)
- Add plots to CI PR[#1740](https://github.com/CliMA/ClimaLand.jl/pull/1740)

v1.8.1
-----
- Change default land model to use the pmodel, piecewise soil moisture stress, and snow albedo zenith angle parameterization PR[#1726](https://github.com/CliMA/ClimaLand.jl/pull/1726)

v1.8.0
-----
- Remove `convert_cb` function PR[#1730](https://github.com/CliMA/ClimaLand.jl/pull/1730)
- ![breaking change][badge-💥breaking] Rewrite DAMM soil respiration in centered-Arrhenius form: `soilCO2_pre_exponential_factor` is replaced by `soilCO2_reference_rate` and `soilCO2_reference_temperature`, with retuned `Ea_sx` and `kM_sx` defaults PR[#1714](https://github.com/CliMA/ClimaLand.jl/pull/1714)
- ![][badge-🔥behavioralΔ] Diffuse soil CO2/O2 using an effective porosity that includes Henry's-law dissolved gas; initialize prognostic SOC from SoilGrids and hold it constant; pass soil ice into the biogeochemistry PR[#1714](https://github.com/CliMA/ClimaLand.jl/pull/1714)
- Use nearest neighbor to create higher resolution soil retention parameter data; use these by default and corresponding spun up initial condition PR[#1712](https://github.com/CliMA/ClimaLand.jl/pull/1712)
- ![breaking change][badge-💥breaking] Refactor `PlantHydraulicsModel` to a
  single above-ground compartment; `PlantHydraulics` submodule has been
  merged into `Canopy` PR[#1709](https://github.com/CliMA/ClimaLand.jl/pull/1709)

v1.7.0
-----
- ![breaking change][badge-💥breaking] Don't compute bucket fluxes in coupled case PR[#1677](https://github.com/CliMA/ClimaLand.jl/pull/1677)
- ![][badge-✨feature] Add slab lake model to integrated models PR[#1672](https://github.com/CliMA/ClimaLand.jl/pull/1672)

v1.6.5
-----
- drop SciMLBase dependency PR[#1678](https://github.com/CliMA/ClimaLand.jl/pull/1678)
- always use hi-resolution PFT maps and soil albedo map PR[#1697](https://github.com/CliMA/ClimaLand.jl/pull/1697)
- change limits on leaderboard annual plots PR[#1698](https://github.com/CliMA/ClimaLand.jl/pull/1698)
- add standalone lake model PR[#1695](https://github.com/CliMA/ClimaLand.jl/pull/1695)

v1.6.4
-----
- Update environment in ClimaCoupler.jl downstream test PR[#1685](https://github.com/CliMA/ClimaLand.jl/pull/1685)
- Update README PR[#1683](https://github.com/CliMA/ClimaLand.jl/pull/1683)
- Allow different beta values for C3 and C4 plants PR[#1684](https://github.com/CliMA/ClimaLand.jl/pull/1684)
- Test different bare soil evaporation scheme with calibratable parameters PR[#1663](https://github.com/CliMA/ClimaLand.jl/pull/1663)
- Add CFTime dep and compat to avoid bug in ClimaUtilities PR[#1682](https://github.com/CliMA/ClimaLand.jl/pull/1682)
- Change bare soil evaporation scheme PR[#1663](https://github.com/CliMA/ClimaLand.jl/pull/1663)
- ![breaking change][badge-💥breaking] Use fractional C3/C4 for `PModel` PR[#1680](https://github.com/CliMA/ClimaLand.jl/pull/1680)

v1.6.3
-----
- SOC diagnostic integrated over depth PR[#1662](https://github.com/CliMA/ClimaLand.jl/pull/1662)

v1.6.2
-----
- Update compat to SurfaceFluxes 1.0 PR[#1668](https://github.com/CliMA/ClimaLand.jl/pull/1668)
- Clean up pkgversion checks and set ClimaDiagnostics in compat to 0.3 PR[#1676](https://github.com/CliMA/ClimaLand.jl/pull/1676)

v1.6.1
------
- Update compat to Thermodynamics 1.0 PR[#1667](https://github.com/CliMA/ClimaLand.jl/pull/1667)

v1.6.0
------
- Initialize the cache in LandSimulation constructor only for offline runs PR[#1641](https://github.com/CliMA/ClimaLand.jl/pull/1641)
- Run tests on julia 1.12 instead of 1.11 PR[#1650](https://github.com/CliMA/ClimaLand.jl/pull/1650)
- Create set ic functions for the bucket PR[#1644](https://github.com/CliMA/ClimaLand.jl/pull/1644)
- Add CRUJRA forcing PR[#1624](https://github.com/CliMA/ClimaLand.jl/pull/1624)
- ![breaking change][badge-💥breaking] Unify radiation for bucket and integrated land PR[#1630](https://github.com/CliMA/ClimaLand.jl/pull/1630)
- ![breaking change][badge-💥breaking] Refactor NeuralSnow extension, reducing ClimaLand dependencies and breaking up extensions PR[#1631](https://github.com/CliMA/ClimaLand.jl/pull/1631)

v1.5.3
------
- Updated parameters, quantum yield for C4, canopy LW PR[#1613](https://github.com/CliMA/ClimaLand.jl/pull/1613)
- ![][badge-✨feature] Add prognostic optimal LAI model (Zhou et al. 2025) as a biomass model (`ZhouOptimalLAIModel`), computing LAI dynamically from energy and water constraints

v1.5.2
------
- Fix divide by zero bug

v1.5.1
------
- Adjust RootSolvers lower compat

v1.5.0
------
- Update to Insolation v1; use cosine zenith angle directly from Insolation.jl PR[#1617](https://github.com/CliMA/ClimaLand.jl/pull/1617)
- Add parameterization for snow surface temperature PR[#1593](https://github.com/CliMA/ClimaLand.jl/pull/1593)
- Make the soil model use the same turbulent fluxes function call as the other components PR[#1609](https://github.com/CliMA/ClimaLand.jl/pull/1609)
- ![breaking change][badge-💥breaking] Remove thermal state from ClimaLand, use latest Thermodynamics package [#1594](https://github.com/CliMA/ClimaLand.jl/pull/1594)

v1.4.0
------
- ![breaking change][badge-💥breaking] update ClimaLand to work with the new SurfaceFluxes package release PR[#1591](https://github.com/CliMA/ClimaLand.jl/pull/1591)
- Reduce duplicate cache updates and treat soil and snow boundary fluxes explicitly PR[#1559](https://github.com/CliMA/ClimaLand.jl/pull/1559)

v1.3.0
------
- ![breaking change][badge-💥breaking] `LandModel` now can be used without a soilco2 component. The convenience constructor now does not create a soilco2 component by default. PR[#1580](https://github.com/CliMA/ClimaLand.jl/pull/1580)
- ![breaking change][badge-💥breaking] Use new spun-up IC with zero flux at the bottom of the domain by default; miscellaneous bug fixes [#1584](https://github.com/CliMA/ClimaLand.jl/pull/1584)
- Use Gryanik surface flux parameters [#1578](https://github.com/CliMA/ClimaLand.jl/pull/1578)

v1.2.1
-------
- Previous bug fix to harmonic mean formula produces instability; revert until we can solve the issues fixing it causes [#1575](https://github.com/CliMA/ClimaLand.jl/pull/1575)

v1.2.0
-------
- Make soil organic carbon and soil O2 prognostic; remove prescribed Soil Organic Carbon driver [#1545](https://github.com/CliMA/ClimaLand.jl/pull/1545)

v1.1.1
-------
- Update SurfaceFluxes compatibility to support v0.14 PR[#1563](https://github.com/CliMA/ClimaLand.jl/pull/1563)
- Remove internal canopy PrescribedTranspiration type and method. PR[#1561](https://github.com/CliMA/ClimaLand.jl/pull/1561)

v1.1.0
-------
- ClimaLand LandModel computes fluxes when run with a coupled atmosphere. PR[#1561](https://github.com/CliMA/ClimaLand.jl/pull/1561)

v1.0.2
------
- Add runoff diagnostics [#1552](https://github.com/CliMA/ClimaLand.jl/pull/1552)
- Use fluxnet measured CO2 and allow non-integer time offsets  [#1509](https://github.com/CliMA/ClimaLand.jl/pull/1509)
- Add for global box domain [#1539](https://github.com/CliMA/ClimaLand.jl/pull/1539)
- Add ILAMB conversion script and ILAMB leaderboard [#1534](https://github.com/CliMA/ClimaLand.jl/pull/1534)

v1.0.1
------
- Switch to use the Vast filesystem on central

v1.0.0
------
- Release v1 PR[#1488](https://github.com/CliMA/ClimaLand.jl/pull/1488)
- Update benchmark scripts as they were out of date [#1490](https://github.com/CliMA/ClimaLand.jl/pull/1490)
- ![][badge-🐛bugfix] Fix periodic calendar to use all of the data rather than repeat the last year [#1489](https://github.com/CliMA/ClimaLand.jl/pull/1489)
- Update default snow albedo parameters PR[#1484](https://github.com/CliMA/ClimaLand.jl/pull/1484)
- Update default pmodel parameters PR[#1482](https://github.com/CliMA/ClimaLand.jl/pull/1482)
- Use linear interpolation with a periodic calendar in time by default for ERA5 forcing PR[#1468](https://github.com/CliMA/ClimaLand.jl/pull/1468)
- `PrescribedAtmosphere` fields can't be `nothing` PR[#1438](https://github.com/CliMA/ClimaLand.jl/pull/1438)
- ![][badge-🐛bugfix] Check for coupled forcing in available diagnostics PR[#1434](https://github.com/CliMA/ClimaLand.jl/pull/1434)
- ![breaking change][badge-💥breaking] Move the area indices and rooting depth to the biomass component PR[#1388](https://github.com/CliMA/ClimaLand.jl/pull/1388)
- Remove the unused integrated constructors based on args and types PR[#1408](https://github.com/CliMA/ClimaLand.jl/pull/1408)
- Add moisture stress component to the canopy model PR[#1387](https://github.com/CliMA/ClimaLand.jl/pull/1387)
- ![breaking change][badge-💥breaking] All callbacks are now constructed with `IntervalBasedCallback`,  which uses ClimaDiagnostics for scheduling. PR[#1380](https://github.com/CliMA/ClimaLand.jl/pull/1380)
  - `FrequencyBasedCallback` renamed to `IntervalBasedCallback`
  - `NonInterpSavingCallback` can no longer be constructed with a vector of
  times to save at. Instead, the callback can be constructed with one of the following methods

      ```julia
    # recommended constructors
    saving_cb = NonInterpSavingCallback(start_date, stop_date, callback_period)
    # OR
    saving_cb = NonInterpSavingCallback(t0, tf, callback_period)
    saved_values = saving_cb.affect!.saved_values # saved_values NamedTuple automatically constructed
      ```

  - `DriverUpdateCallback` can no longer be constructed with a vector of
  update times. Instead, it can now be constructed with `DriverUpdateCallback(updatefunc, update_period, t0)`.
  - The `LandSimulation` construtor now expects `updateat` to be the update period instead of a vector of times.
  - `CheckpointCallback` signature is changed to `CheckpointCallback(checkpoint_period, output_dir, t0; model, dt = nothing)`
  - `NaNCheckCallback` signature changed to `NaNCheckCallback(nancheck_period, t0; dt = nothing, mask = nothing)`
  - The `ReportCallback` constructor no longer accepts the number of steps between reports as an argument. The
  function signature is now `ReportCallback(period, t0; dt = nothing)`
- ![breaking change][badge-💥breaking] Model constructors should use toml dict PR[#1385](https://github.com/CliMA/ClimaLand.jl/pull/1385)

v0.20.1
-------
- Add C4 plant support to PModel PR[#1356](https://github.com/CliMA/ClimaLand.jl/pull/1356)
- Remove `PrognosticSoilConditions` in favor of using `PrognosticGroundConditions` more generally PR[#1411](https://github.com/CliMA/ClimaLand.jl/pull/1411)
- Diagnostics improvements PR[#1350](https://github.com/CliMA/ClimaLand.jl/pull/1350), PR[#1410](https://github.com/CliMA/ClimaLand.jl/pull/1410)
- Update to ClimaParams v1 PR[#1406](https://github.com/CliMA/ClimaLand.jl/pull/1406)
- Add error metrics to tutorials PR[#1407](https://github.com/CliMA/ClimaLand.jl/pull/1407)
- Fix Fluxnet UTC offset sign convention PR[#1405](https://github.com/CliMA/ClimaLand.jl/pull/1405)
- Format fix PR[#1402](https://github.com/CliMA/ClimaLand.jl/pull/1402)

v0.20.0
-------
- ![][badge-🐛bugfix] Correctly compare atmos/canopy heights when atmos height is Field or Float PR[#1394](https://github.com/CliMA/ClimaLand.jl/pull/1394)
- Add a function to set soil ICs from temperature and total water PR[#1384](https://github.com/CliMA/ClimaLand.jl/pull/1384)
- ![breaking change][badge-💥breaking] Move LAI artifact into Canopy module PR[#1386](https://github.com/CliMA/ClimaLand.jl/pull/1386)
- Various docs improvements PR[#1391](https://github.com/CliMA/ClimaLand.jl/pull/1391), PR[#1367](https://github.com/CliMA/ClimaLand.jl/pull/1367)

v0.19.0
-------
- ![breaking change][badge-💥breaking] Rename `end_date` to `stop_date`; hide MODIS LAI path in function args PR[#1344](https://github.com/CliMA/ClimaLand.jl/pull/1344)
- Use correct van Genuchten parameters as a function of depth PR[#1304](https://github.com/CliMA/ClimaLand.jl/pull/1304)
- Fix divide by zero when VPD is zero PR[#1363](https://github.com/CliMA/ClimaLand.jl/pull/1363)
- Remove Smith Optimality model; use PModel instead PR[#1361](https://github.com/CliMA/ClimaLand.jl/pull/1361)
- Use ClimaParams instead of hard coding values for long runs PR[#1300](https://github.com/CliMA/ClimaLand.jl/pull/1300)

v0.18.2
-------
- Fix rendering in docs PR[#1338](https://github.com/CliMA/ClimaLand.jl/pull/1338)
- Add calibration tutorial against observations PR[#1337](https://github.com/CliMA/ClimaLand.jl/pull/1337)
- Hide domain error in Soil CO2 diffusivity function PR[#1336](https://github.com/CliMA/ClimaLand.jl/pull/1336)

v0.18.1
-------
- Unify default diagnostics code PR[#1313](https://github.com/CliMA/ClimaLand.jl/pull/1313)
- Improve documentation of Fluxnet and global runs PR[#1288](https://github.com/CliMA/ClimaLand.jl/pull/1288)
- Implement sub-daily PModel PR[#1281](https://github.com/CliMA/ClimaLand.jl/pull/1281)
- Misc. bugfixes PR[#1310](https://github.com/CliMA/ClimaLand.jl/pull/1310)
- Use new constructors for LandModel PR[#1306](https://github.com/CliMA/ClimaLand.jl/pull/1306)
- Add ERA5 forcing artifact with perturbed atmospheric temperature PR[#1291](https://github.com/CliMA/ClimaLand.jl/pull/1291)
- Use new constructors for CanopyModel and SoilCanopyModel PR[#1284](https://github.com/CliMA/ClimaLand.jl/pull/1284)


v0.18.0
-------
- Use FluxnetSimulationsExt in fluxnet experiments PR[#1295](https://github.com/CliMA/ClimaLand.jl/pull/1295/files#diff-597adb6c799a803db91ad8d3f827958a793598e2b74423332705227b48b2507f)
- Use nearest neighbor spatial interpolation PR[#1290](https://github.com/CliMA/ClimaLand.jl/pull/1290)
- Use global MODIS LAI for all simulations; remove `modis_lai_fluxnet_sites` artifact PR[#1282](https://github.com/CliMA/ClimaLand.jl/pull/1282)
- Use ClimaUtilities v0.1.25 to read in spatial data to a point using lat/lon PR[#1279](https://github.com/CliMA/ClimaLand.jl/pull/1279)
- Add data handling tools to FluxnetSimulationsExt and use throughout docs and experiments PR[#1238](https://github.com/CliMA/ClimaLand.jl/pull/1238)
- Add convenience constructors for CanopyModel and integrated models PR[#1255](https://github.com/CliMA/ClimaLand.jl/pull/1255)
- Rename LandSimulationVisualization to LandSimulationVisualizationExt; add template for FluxnetSimulationsExt PR[#1259](https://github.com/CliMA/ClimaLand.jl/pull/1259)
- Remove root_depths from the PrescribeGroundConditions struct, and treat these ground ``drivers" consistently with how we handle atmospheric forcing PR[#1199](https://github.com/CliMA/ClimaLand.jl/pull/1240)
- Add constructors with default values for Canopy components PR[#1233](https://github.com/CliMA/ClimaLand.jl/pull/1233)

v0.17.2
-------
- ![][badge-🐛bugfix] Clip VPD to fix bug in medlyn term computation PR[#1242](https://github.com/CliMA/ClimaLand.jl/pull/1242)
- Create the extension LandSimulationsVisualization PR[#1199](https://github.com/CliMA/ClimaLand.jl/pull/1199)
- Enable constructing Point and Column domains with latitude and longitude PR[#1237](https://github.com/CliMA/ClimaLand.jl/pull/1237)

v0.17.1
-------
- ![][badge-🐛bugfix] Fix bug in soil boundary var types for coupled atmos PR[#1228](https://github.com/CliMA/ClimaLand.jl/pull/1228)

v0.17.0
-------
- ![][badge-🐛bugfix] Fix texure norm bug (soil composition) PR[#1217](https://github.com/CliMA/ClimaLand.jl/pull/1217)
- ![breaking change][badge-💥breaking] Remove ModelSetup.jl and split spatial parameter functions up PR[#1211](https://github.com/CliMA/ClimaLand.jl/pull/1211)
- ![breaking change][badge-💥breaking] Rename all `comms_ctx` to `context` PR[#1207](https://github.com/CliMA/ClimaLand.jl/pull/1207)
- Output NaNs in diagnostics where the ocean is PR[#1200](https://github.com/CliMA/ClimaLand.jl/pull/1200)
- ![breaking change][badge-💥breaking] Make soil albedo parameterization modular
PR[#1184](https://github.com/CliMA/ClimaLand.jl/pull/1184)
- Use new spun up initial conditions from 19 year run PR[#1196](https://github.com/CliMA/ClimaLand.jl/pull/1196)

v0.16.3
-------
- Clip ERA5 wind speeds PR[#1166](https://github.com/CliMA/ClimaLand.jl/pull/1166)
- Start and end simulations in March for seasonality PR[#1175](https://github.com/CliMA/ClimaLand.jl/pull/1175)
- Remove some fields from the canopy radiation cache PR[#1172](https://github.com/CliMA/ClimaLand.jl/pull/1172)
- Include energy of rain in snow energy fluxes PR[#1176](https://github.com/CliMA/ClimaLand.jl/pull/1176)
- Remove atmos fluxes from cache PR[#1177](https://github.com/CliMA/ClimaLand.jl/pull/1177)
- Run "longer" runs for 20 years PR[#1180](https://github.com/CliMA/ClimaLand.jl/pull/1180)
- Remove 3 variables from canopy cache PR[#1179](https://github.com/CliMA/ClimaLand.jl/pull/1179)
- Clean up canopy interfaces PR[#1181](https://github.com/CliMA/ClimaLand.jl/pull/1181)
- Add energy from precipitation PR[#1164](https://github.com/CliMA/ClimaLand.jl/pull/1164)

v0.16.2
-------
- Fix bug in reflected radiation PR[#1156](https://github.com/CliMA/ClimaLand.jl/pull/1156)
- Add `Simulations` module for global runs PR[#1152](https://github.com/CliMA/ClimaLand.jl/pull/1152)
- Improve stability of soil model when soil is frozen PR[#1158](https://github.com/CliMA/ClimaLand.jl/pull/1158)
- Fix bugs in ClimaComms method calls PR[#1160](https://github.com/CliMA/ClimaLand.jl/pull/1160)
- Add energy free drainage bottom BC for soil PR[#1161](https://github.com/CliMA/ClimaLand.jl/pull/1161)
- Add total energy and water to bucket cache PR[#1104](https://github.com/CliMA/ClimaLand.jl/pull/1104)
- Add calibration job script example to slurm [#1142](https://github.com/CliMA/ClimaLand.jl/pull/1142)
- Compute zenith angle when using `CoupledRadiativeFluxes` [#1135](https://github.com/CliMA/ClimaLand.jl/pull/1135)

v0.16.1
-------
- Don't add DSS buffer when npolynomial is 0 PR[#1153](https://github.com/CliMA/ClimaLand.jl/pull/1153)
- Simplify artifact paths PR[#1150](https://github.com/CliMA/ClimaLand.jl/pull/1150)
- Clean up IC setting PR[#1151](https://github.com/CliMA/ClimaLand.jl/pull/1151)
- Add default BCs and sources for soilCO2 PR[#1141](https://github.com/CliMA/ClimaLand.jl/pull/1141)

v0.16.0
-------
- Enforce physically in albedo model for snow PR[#1124](https://github.com/CliMA/ClimaLand.jl/pull/1124) and PR[#1131](https://github.com/CliMA/ClimaLand.jl/pull/1131)
- Add capability to step some sources implicitly PR[#1113](https://github.com/CliMA/ClimaLand.jl/pull/1113)

v0.15.14
-------
- add masking of ocean PR[#1050](https://github.com/CliMA/ClimaLand.jl/pull/1050)

v0.15.13
-------
- fix for GPU compatibility of integrated land model coupled
  flux calculations PR[#1093](https://github.com/CliMA/ClimaLand.jl/pull/1093)

v0.15.12
-------
- adds functions to compute turbulent fluxes for integrated land
  model in coupled simulations PR[#1062](https://github.com/CliMA/ClimaLand.jl/pull/1062), [PR#1089](https://github.com/CliMA/ClimaLand.jl/pull/1089)
- adds functions which compute total energy and water content per
  unit ground area PR[#1071](https://github.com/CliMA/ClimaLand.jl/pull/1071)

v0.15.11
--------
- update drivers to support running `LandModel` in coupled mode
  PR[#1035](https://github.com/CliMA/ClimaLand.jl/pull/1035)

v0.15.10
--------
- use GL vs GLL quadrature; speeds up simulation 2x globally
  PR[#1051](https://github.com/CliMA/ClimaLand.jl/pull/1051)
- Use MODIS LAI by default in experiments and longruns
  PR[#973](https://github.com/CliMA/ClimaLand.jl/pull/973)
- Revert PR993 changes to runoff
  PR[#1021](https://github.com/CliMA/ClimaLand.jl/pull/1021)
- Add ITime (see [ClimaUtilities documentation](https://clima.github.io/ClimaUtilities.jl/dev/timemanager/) for more information)
  PR[#1030](https://github.com/CliMA/ClimaLand.jl/pull/1030)

v0.15.9
-------
- Remove `ImplicitEquationJacobian` and use
  `ClimaCore.MatrixFields.FieldMatrixWithSolver` instead
  PR[#996](https://github.com/CliMA/ClimaLand.jl/pull/996)
- Add global seasonal plots for long runs
  PR[#923](https://github.com/CliMA/ClimaLand.jl/pull/923)
- Various snow model changes
  PR[#965](https://github.com/CliMA/ClimaLand.jl/pull/965)
  PR[#989](https://github.com/CliMA/ClimaLand.jl/pull/989)
  PR[#988](https://github.com/CliMA/ClimaLand.jl/pull/988)

v0.15.8
-------
- Add `soilco2.C` to `:short` default diagnostics
  PR[#984](https://github.com/CliMA/ClimaLand.jl/pull/984)
- Add function to count NaNs in state variables
  PR[#970](https://github.com/CliMA/ClimaLand.jl/pull/970)
- Reduce allocations by updating functions to modify in-place
  PR[#967](https://github.com/CliMA/ClimaLand.jl/pull/967)
  PR[#978](https://github.com/CliMA/ClimaLand.jl/pull/978)
  PR[#981](https://github.com/CliMA/ClimaLand.jl/pull/981)
  PR[#980](https://github.com/CliMA/ClimaLand.jl/pull/980)
- Include freezing point depression in `EnergyHydrology`,
  and generate plots for paper.
  PR[#963](https://github.com/CliMA/ClimaLand.jl/pull/963)
- Rename `LandHydrologyModel` to `SoilSnowModel`
  PR[#968](https://github.com/CliMA/ClimaLand.jl/pull/968)


v0.15.7
-------
- Run unit tests on GPU, and update code for GPU compatibility
  (including workaround for ClimaCore type inference failure)
  PR[#739](https://github.com/CliMA/ClimaLand.jl/pull/739)
- Initialize communications contexts, enabling experiments
  to run with MPI.
  PR[#954](https://github.com/CliMA/ClimaLand.jl/pull/954)

v0.15.6
-------
- Add progress log for snow land longrun
  PR[#943](https://github.com/CliMA/ClimaLand.jl/pull/943)
- Add tutorial to check the analytic solution of phase change
  in soil
  PR[#940](https://github.com/CliMA/ClimaLand.jl/pull/940)
- Update soil water bc and snow conductivity to match paper.
  Infiltration/runoff are now calculated from precip, snow melt,
  and evaporation, and infiltration is the boundary condition.
  PR[#931](https://github.com/CliMA/ClimaLand.jl/pull/931)
- Don't include snow depth in surface height. This fixes a bug
  that was causing NaNs when snow depth was >10m.
  PR[#935](https://github.com/CliMA/ClimaLand.jl/pull/935)
- Add snowy land benchmark
  PR[#932](https://github.com/CliMA/ClimaLand.jl/pull/932)
- Use ClimaArtifacts Lehmann 2008 dataset for evaporation experiment
  PR[#929](https://github.com/CliMA/ClimaLand.jl/pull/929)
- Use 2008 ERA forcing instead of 2021 for longruns, benchmarks,
  and other forced runs
  PR[#920](https://github.com/CliMA/ClimaLand.jl/pull/920)
- Update deprecated function calls to reduce test warnings
  PR[#925](https://github.com/CliMA/ClimaLand.jl/pull/925)
- Use the TOPMODEL artifact from ClimaArtifacts
  PR[#928](https://github.com/CliMA/ClimaLand.jl/pull/928)

v0.15.5
-------
- Integrated land model with snow, soil, canopy
  PR[#834](https://github.com/CliMA/ClimaLand.jl/pull/834)

v0.15.4
-------
- The foliage clumping index of the radiative transfer model now varies spatially, using MODIS data
  PR[#863](https://github.com/CliMA/ClimaLand.jl/pull/863)
- All outputs directories use activelink, described [here](https://clima.github.io/ClimaUtilities.jl/dev/outputpathgenerator/)
  PR[#804](https://github.com/CliMA/ClimaLand.jl/pull/804)
- Add functions to save simulations to checkpoints and read them back.
  PR[#853](https://github.com/CliMA/ClimaLand.jl/pull/853)
- Add `start_date` to output NetCDF files.
  PR[#853](https://github.com/CliMA/ClimaLand.jl/pull/853)

v0.15.3
-------
- It is now possible to call `ClimaComms.context` and `ClimaComms.device` Models
  and Domains. This provides a unambiguous way to determine the context and
  device for general simulations.
  PR[#852](https://github.com/CliMA/ClimaLand.jl/pull/852)
- `prescribed_analytic_forcing` is now available to simplify setting up analytic experiments.
  PR[#870](https://github.com/CliMA/ClimaLand.jl/pull/870)

v0.15.2
--------
- Boundary fluxes are non-allocating
PR[#819](https://github.com/CliMA/ClimaLand.jl/pull/819)
- Artifacts for the bucket model are now automatically downloaded. PR [#820](https://github.com/CliMA/ClimaLand.jl/pull/820)

v0.15.1
--------
- Add a tutorial of a single site calibration of a perfect model PR[#621](https://github.com/CliMA/ClimaLand.jl/pull/621)
- Add a longrun simulation for the bucket PR[#807](https://github.com/CliMA/ClimaLand.jl/pull/807)
- Add ground heat flux to snow-soil model PR[#796](https://github.com/CliMA/ClimaLand.jl/pull/796)
- Add snow-soil model PR [#779](https://github.com/CliMA/ClimaLand.jl/pull/779)
- Step canopy temperature implicitly. PR [#675](https://github.com/CliMA/ClimaLand.jl/pull/675)

v0.15.0
--------
- Add regional simulation example PR [#757](https://github.com/CliMA/ClimaLand.jl/pull/757)
- Reduced number of dependencies, leading to faster instantiation and import time,
- Improved compatibility of ClimaLand with older versions of packages.
  PR[#749](https://github.com/CliMA/ClimaLand.jl/pull/749)
  PR[#748](https://github.com/CliMA/ClimaLand.jl/pull/748)
- Added more inputs varying in space (MedlynConductance and Vcmax).
  PR[#759](https://github.com/CliMA/ClimaLand.jl/pull/759)
- Added a regional run example.
  PR[#757](https://github.com/CliMA/ClimaLand.jl/pull/757)
- ![breaking change][badge-💥breaking] Extend photosynthesis mechanism parameter to support fields.
PR[#774](https://github.com/CliMA/ClimaLand.jl/pull/774)
  - C3/C4 structs are removed. Now C3 is represented by a float of 1.0 and C4 by a float of 0.0

v0.14.3
--------
- Add support for regional simulations, box runs centered around a given
  longitude and latitude.
  PR [#710](https://github.com/CliMA/ClimaLand.jl/pull/710)
- Add support for SoilCanopyModel diagnostics
  PR [#699](https://github.com/CliMA/ClimaLand.jl/pull/699)

v0.14.1
--------
- Add simple model for single-column surface runoff
  PR[#702](https://github.com/CliMA/ClimaLand.jl/pull/702)

v0.14.0
--------
- Use the soil parameters in creating the biogeochemistry SoilMet driver for consistency.
  PR[#690](https://github.com/CliMA/ClimaLand.jl/pull/690)
- ![][badge-💥breaking] Generalize our forcing ``drivers" to include prescribed soil organic carbon
  PR[#692](https://github.com/CliMA/ClimaLand.jl/pull/692)
- Add a long run with diagnostics
  PR[#688](https://github.com/CliMA/ClimaLand.jl/pull/688)

v0.13.0
--------
- NOTE: the breaking PR below was merged by accident in v0.12.5
- ![][badge-💥breaking] rename update_jacobian to compute_jacobian
  and tendency_jacobian to jacobian
  PR[#685](https://github.com/CliMA/ClimaLand.jl/pull/685)

v0.12.5
--------
- Turn of dss
  PR[#650](https://github.com/CliMA/ClimaLand.jl/pull/650)
- Add ClimaCoupler downstream test
  PR [#680](https://github.com/CliMA/ClimaLand.jl/pull/680)
- Adds ClimaLand.Diagnostics
  PR [#628](https://github.com/CliMA/ClimaLand.jl/pull/628)
- Improve Performance of soil canopy model
  PR [#666](https://github.com/CliMA/ClimaLand.jl/pull/666)
  PR [#677](https://github.com/CliMA/ClimaLand.jl/pull/677)
- Add base global soil canopy run to benchmark and experiments
  PR [#591](https://github.com/CliMA/ClimaLand.jl/pull/591)
  PR [#669](https://github.com/CliMA/ClimaLand.jl/pull/669)
- updates Jacobian for soil energy
  PR[#678](https://github.com/CliMA/ClimaLand.jl/pull/678)

v0.12.4
--------
- Fix various canopy flux bugs
  PR [#641](https://github.com/CliMA/ClimaLand.jl/pull/641)
- Adds Richards to benchmark
  PR [#648](https://github.com/CliMA/ClimaLand.jl/pull/648)
- Reduce allocations in update runoffs
  PR [#664](https://github.com/CliMA/ClimaLand.jl/pull/664)
- Store z in cache instead of model
  PR [#658](https://github.com/CliMA/ClimaLand.jl/pull/658)

v0.12.3
--------
- Add benchmark pipeline
  PR [#592](https://github.com/CliMA/ClimaLand.jl/pull/592)
  PR [#642](https://github.com/CliMA/ClimaLand.jl/pull/642)
- Removed ArtifactWrappers
  PR [#627](https://github.com/CliMA/ClimaLand.jl/pull/627)
  PR [#540](https://github.com/CliMA/ClimaLand.jl/pull/640)
- Run RichardsModel on GPU
  PR [#638](https://github.com/CliMA/ClimaLand.jl/pull/638)

v0.12.2
--------
- Update implicit solver interface
  PR [#542](https://github.com/CliMA/ClimaLand.jl/pull/542)
- Add ClimaLand.Artifacts
  PR [#624](https://github.com/CliMA/ClimaLand.jl/pull/624)

v0.12.1
--------
- Add `regridder_type` option to albedo constructors.
  PR [#662](https://github.com/CliMA/ClimaLand.jl/pull/622)
- ![][badge-✨feature] Add simple snow model.
  PR [#147](https://github.com/CliMA/ClimaLand.jl/pull/147)
- ![][badge-✨feature] Implemented a simple sublimation model, which is now
  included in the soil model. PR [#373](https://github.com/CliMA/ClimaLand.jl/pull/373)

v0.12.0
--------
- Updated to ClimaComms 0.6 and ClimaCore 0.14. Now, `CUDA` and `MPI` are no
  longer automatically installed.

v0.11.2
--------
-  Add profiling of soil/canopy model to buildkite pipeline. This was the
   first global run of this model, and we also fixed dss! for tuple-valued fields,
   changed how we compute the zenith angle to allow for 2d fields, and changed
   instances of `sum` to a column integral.
   PR [#561](https://github.com/CliMA/ClimaLand.jl/pull/561)
- ![][badge-✨feature] Use
  [ClimaUtilities](https://github.com/CliMA/ClimaUtilities.jl) for `Space` and
  `Time` `VaryingInputs`. This adds support to non-conservative MPI/GPU
  compatible regridding of NetCDF input. PR
  [#560](https://github.com/CliMA/ClimaLand.jl/pull/560)
- Moved neural snow to extension, reducing latency by a factor 2. PR
  [#567](https://github.com/CliMA/ClimaLand.jl/pull/567)

v0.11.1
-------
- ![][badge-✨feature] Add option to profile albedo job. PR
  [#505](https://github.com/CliMA/ClimaLand.jl/pull/551)
- ![][badge-✨feature] ClimaLandSimulations: better plots (legend and style tweaks, added cumulative ET and P), unit tests, start and end time as an optional argument. PR [#494](https://github.com/CliMA/ClimaLand.jl/pull/494)
- ![][badge-🐛bugfix] ClimaLandSimulations: installation readme. PR [#494](https://github.com/CliMA/ClimaLand.jl/pull/494)

v0.11.0
-------
- Update SurfaceFluxes compat to include 0.11: PR [#548](https://github.com/CliMA/ClimaLand.jl/pull/548)
- Started changelog: PR [#547](https://github.com/CliMA/ClimaLand.jl/pull/547)
- ![][badge-🐛bugfix] Use ClimaCore v0.13.2, which includes remapping allocation fix for CPU case: PR [#546](https://github.com/CliMA/ClimaLand.jl/pull/546)
- ![][badge-💥breaking] Refactor BucketModelParameters, move some parameters to ClimaParams: PR [#507](https://github.com/CliMA/ClimaLand.jl/pull/507)
- ![][badge-✨feature] Add TOPMODEL runoff parameterization: PR [#511](https://github.com/CliMA/ClimaLand.jl/pull/511), Issue [#266](https://github.com/CliMA/ClimaLand.jl/issues/266)
- Add web dashboard for Fluxnet simulations: PR [#478](https://github.com/CliMA/ClimaLand.jl/pull/478)
- Use depot for buildkite pipeline: PR [#537](https://github.com/CliMA/ClimaLand.jl/pull/537)
- ![][badge-✨feature] Refactor EnergyHydrologyParameters, move some parameters to ClimaParams: PR [#505](https://github.com/CliMA/ClimaLand.jl/pull/505)
- Update to ClimaCore v0.13 (note: introduced CPU global bucket bug): PR [#536](https://github.com/CliMA/ClimaLand.jl/pull/536)
- Add ClimaLand logos: PR [#525](https://github.com/CliMA/ClimaLand.jl/pull/525)
- ![][badge-✨feature] Add infrastructure to use PFTs, add experiment running Ozark with PFTs: PR [#493](https://github.com/CliMA/ClimaLand.jl/pull/493)
- ![][badge-💥breaking] Refactor boundary condition types to unify types/structure: PR [#535](https://github.com/CliMA/ClimaLand.jl/pull/535)
- ![][badge-💥breaking] Update to ClimaParams v0.10, free Insolation and Thermodynamics, update SurfaceFluxes: PR [#508](https://github.com/CliMA/ClimaLand.jl/pull/508)
- ![][badge-✨feature] Add PrescribedPrecipitation driver to be used in global simulations: PR [#533](https://github.com/CliMA/ClimaLand.jl/pull/533)
- Switch to use new-central, pin Insolation (0.9.1) and Thermodynamics (0.12.3) versions: PR [#526](https://github.com/CliMA/ClimaLand.jl/pull/526)
- ![][badge-💥breaking] Refactor albedo parameterizations to have two albedo models, PrescribedBaregroundAlbedo and PrescribedSurfaceAlbedo: PR [#513](https://github.com/CliMA/ClimaLand.jl/pull/513)
- Add documentation of standalone models: PR [#474](https://github.com/CliMA/ClimaLand.jl/pull/474)

<!--
Contributors are welcome to begin the description of changelog items with badge(s) below. Here is a brief description of when to use badges for a particular pull request / set of changes:
 - 💥breaking - breaking changes. For example: removing deprecated functions/types, removing support for functionality, API changes, breaking changes in compats.
 - ✨feature - new feature added. For example: adding support for a new parameterization.
 - 🐛bugfix - bugfix. For example: fixing incorrect logic, resulting in incorrect results, or fixing code that otherwise might give a `MethodError`.
 - 🔥behavioralΔ - behavioral changes. For example: a new model is used, yielding more accurate results.
 - 🤖precisionΔ - machine-precision changes. For example, swapping the order of summed arguments can result in machine-precision changes.
 - 🚀performance - performance improvements. For example: improving type inference, reducing allocations, or code hoisting.
-->

[badge-💥breaking]: https://img.shields.io/badge/💥BREAKING-red.svg
[badge-✨feature]: https://img.shields.io/badge/feature/enhancement-blue.svg
[badge-🐛bugfix]: https://img.shields.io/badge/🐛bugfix-purple.svg
[badge-🔥behavioralΔ]: https://img.shields.io/badge/🔥behavioralΔ-orange.svg
[badge-🤖precisionΔ]: https://img.shields.io/badge/🤖precisionΔ-black.svg
[badge-🚀performance]: https://img.shields.io/badge/🚀performance-green.svg
