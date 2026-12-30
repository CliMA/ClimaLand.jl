## Snow modeling

The ClimaLand snow model is composed of a simple processed based model for conservation
of water mass and energy and parameterizations for albedo,
depth, and surface temperature.

The key conservative equations are

```math
\begin{aligned}
\rho_l\frac{\partial S}{\partial t} &=  P_{\rm {snow}} + \sigma(P_{\rm liq} - E - \rho_l R_{\rm snow}) \\
\frac{\partial U}{\partial t} &=  e_{i, \rm snow} P_{\rm {snow}} + \bigg( -\rho_l e_l R_{\mathrm{snow}} + e_{l, \rm rain} P_{\rm liq} +G -H - LE + R_n\bigg)\sigma \\
\rho_l \frac{\partial S_l}{\partial t} &=  \bigg(P_{\rm liq} - E_l + \rho_lM - \rho_lR_{\rm snow}\bigg) \sigma,
\end{aligned}
```
where:
- $S$ is the snow water equivalent per ground area, $t$ is the time, $P_{\rm {snow}}$ and $\sigma(P_{\rm liq}$ are the precpitation fluxes, $E$ is the vapor flux, and $\rho_l R_{\rm snow}$ is a mass flux of water due to meltwater leaving the snowpack,
- $U$ is the energy of the snowpack per unit ground area, and $G$ is the snow/soil ground heat flux, $H$ is the sensible het flux, $LE$ is the latent heat flux, and $R_n$ is the radiative heat flux, with terms like $e_x$ reflecting the energy associated with precipitation or runoff, with $x$ indicating snowfall, rain, or runoff of liquid water.
- $S_l$ is the liquid water equivalent per ground area, and $\rho_lM$ a flux associated with phase changes within the snowpack,
- $\sigma$ is the snow cover fraction.

In order to solve these equations, we must define parameterizations for computing the fluxes ($H, LE, R_n, M, R$).
Further detail on these will be added as the model details are finalized.

### Snow cover fraction and topographic relief

By default, `SnowModel` computes the snow cover fraction with
[`WuWuSnowCoverFractionModel`](@ref ClimaLand.Snow.WuWuSnowCoverFractionModel),
which extends the parameterization of [WuWu2004](@citet) to rugged terrain. Snow
in rugged terrain collects in drifts and gullies while ridges stay bare, so more
snow is needed to cover the same fraction of a grid cell. The snow depth scale
therefore increases with the standard deviation ``\sigma_{\mathrm{topo}}`` of land
elevation within a grid cell:

```math
\sigma = \min\!\left(\beta_{\mathrm{scf}}
    \frac{z / z_{\mathrm{eff}}}{z / z_{\mathrm{eff}} + 1},\, 1\right),
\qquad
z_{\mathrm{eff}} =
    z_0 \left[1 + (\sigma_{\mathrm{topo}} / \sigma_0)^2\right],
```

where ``z`` is the snow depth per ground area and ``z_0`` is the depth scale for
flat terrain. Grid spacing enters in two ways. The Wu and Wu coefficient
``\beta_{\mathrm{scf}}`` scales cover even on flat land. Its linear fit spans
1.5° to 4.5° and is extrapolated outside that range. Relief changes the depth
scale only where elevations vary within the grid footprint. The two effects
are not interchangeable: at fixed depth, changing the coefficient also changes
cover on the plains. To isolate the relief effect across grids, hold the
coefficient at its 1° value with
`WuWuSnowCoverFractionModel(toml_dict, domain; γ = 0, β0 = 1.81)`.

On geographic grids,
[`subgrid_topographic_std`](@ref ClimaLand.Snow.subgrid_topographic_std)
combines the 5′ elevation means and variances from `land_topography_statistics`
weighted by the land area in each grid footprint. To use the flat-terrain
formula without downloading the artifact, pass
`scf = WuWuSnowCoverFractionModel(toml_dict, domain; σ_topo = 0)` to `SnowModel`.
For precomputed relief on the model grid, pass the standard deviation in meters
as a surface field via `σ_topo`. A single map of standard deviations does not
transfer across resolutions: two flat tiles at different elevations each have
zero variance but together have nonzero relief.

#### Calibration of the relief scale

The default `snow_cover_fraction_topo_scale` (300 m) was selected from 250,
300, and 350 m in ERA5-forced runs on a 1° grid (2010–2011 spinup, 2012–2013
calibration). The reference was the daily MODIS Terra ground snow fraction
[ESA Snow_cci v4.0](https://doi.org/10.5285/375ffdb8f0a445e380b4b9548655f5f9)
(`scfg`, not the viewable fraction `scfv`). The 2014–2015 data were held out.
For elevations at or below sea level, the calibration runs used the ERA5 land
mask in place of IMERG. The published artifact also masks Lake Baikal's bed
separately; that exclusion was not part of the calibration.

- In November–March, sample the model at the three-hourly time closest to
  10:30 local solar time. Average valid satellite retrievals by area on the
  same grid. Require at least 50% non-water area, less than 10% permanent ice
  on land, and valid retrievals on at least half the ice-free land.
- Use land at 25–75°N outside Greenland, Tibet/Tarim, and Gobi/NE Asia, with
  monthly leaf area index below 1. Exclude persistent snow (minimum monthly
  snow water equivalent above 10 mm in 2013).
- For the evaluation bins only, compute relief from `ETOPO_2022` with negative
  elevations set to zero. Compute the area-weighted bias (model minus satellite)
  for rugged (≥200 m) and flat (<50 m) terrain in each ERA5 snow water
  equivalent bin (edges 5, 10, 20, 35, 50, 75, 100 mm). Give each of the six
  rugged-minus-flat differences equal weight to control for snow mass.

The 300 m scale reduced the bias contrast from 0.151 to 0.077. The 350 m scale
missed the 40% reduction target. At 250 m the rolling-terrain bias shifted by
−0.037 in a fixed-density sensitivity test (limit ±0.03). Check reflected
shortwave radiation alongside snow cover: a better snow mask need not imply a
better surface energy budget.
