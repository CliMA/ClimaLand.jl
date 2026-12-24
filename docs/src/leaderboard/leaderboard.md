# Leaderboard

ClimaLand.jl compares the monthly averages of a global simulation against
observations: bias maps, zonal means, seasonal cycles, interannual variability,
and global RMSEs against those of other land models.
`LandSimVis.make_leaderboard_plots(simulation)` makes all of them at the end of
a run.

All of them are built on `LandSimVis.LandModelEvaluation`, which loads and pairs
the simulation and observational data of each variable. The code is in the
`ext/land_sim_vis/leaderboard` folder.

## Making the standard plots

The plots can also be made from the diagnostics of a finished simulation:

```julia
import ClimaLand.LandSimVis as LandSimVis
import CairoMakie, ClimaAnalysis, GeoMakie, Printf, Statistics # loads the extension

model_eval = LandSimVis.LandModelEvaluation(
    "snowy_land_pmodel_longrun_gpu/global_diagnostics/output_active";
    spinup = 12, # months
)
LandSimVis.make_leaderboard_plots(
    model_eval,
    "plots";
    data_sources = ["ERA5", "ILAMB"],
)
```

`LandSimVis.make_leaderboard_plots` calls
`LandSimVis.make_data_source_plots(model_eval, "plots", data_source)` for each
data source, which saves these files, whose names start with the data source:

| File | Content | Made by |
|---|---|---|
| `<source>_<variable>_bias_plot.png` | bias maps of a variable in each of the last twelve months | `make_monthly_bias_plots` |
| `<source>_global_rmse_and_bias_graphs.png` | global mean, RMSE, and bias of each month | `make_monthly_error_plots` |
| `<source>_seasonal_global_rmse_and_bias_graphs.png` | the same for each season | `make_seasonal_error_plots` |
| `<source>_seasonal_avg_over_all_years.png` | annual and seasonal bias maps | `make_bias_plots` |
| `<source>_sim_annual_time_avg_over_all_years.png` | the comparison over all years (see [Columns of the annual figure](@ref)) | `make_annual_plots` |
| `<source>_leaderboard_rmse.csv` | global RMSE and bias of each variable and season | `write_rmses` |

It then saves the figures that have their own data sources:

| File | Content | Made by |
|---|---|---|
| `boxplot_rmse.png` | annual global RMSEs against those of other models | `make_rmse_boxplots` |
| `Partitioning_leaderboard.png` | energy and water partitioning (see [Partitioning leaderboard](@ref)) | `make_partitioning_plots` |
| `WaterTable_leaderboard.png` | water table depth (see [Water table leaderboard](@ref)) | `make_water_table_plots` |

Each `make_*` function in these tables saves one figure and returns it, and can
also be called on its own. Those that compare several variables with one data
source take the variables as their last argument. By default, they compare every
variable that the simulation saves as monthly averages and that the data source
has. For example:

```julia
LandSimVis.make_bias_plots(
    model_eval,
    "fluxes.png",
    "ERA5",
    ["lhf", "shf"];
    seasons = ["DJF", "JJA"],
)
```

The data sources are

| Data source | Observations | Variables |
|---|---|---|
| `"ERA5"` | ERA5 monthly averages | `lhf`, `lwu`, `shf`, `swu` |
| `"ILAMB"` | MODIS (`et`), FLUXCOM (`gpp`, `er`, `nee`), and CERES (`lwu`) | `er`, `et`, `gpp`, `lwu`, `nee` |
| `"FlagshipCarbonMetrics"` | GOSIF (`gpp`), CarbonTracker (`nee`), and their residual (`er`) | `er`, `gpp`, `nee` |
| `"FlagshipVegetationMetrics"` | MODIS (`lai`), CLM surface data (`fc3`, `ftr`), and Xu et al. (2021) (`cveg`) | `cveg`, `fc3`, `ftr`, `lai` |
| `"ERA5Partitioning"` | ERA5 monthly averages, for the partitioning leaderboard | those of `"ERA5"`, `et`, `sr`, `ssr` |
| `"Fan2017"` | Fan et al. (2017), for the water table leaderboard | `wtd` |

## Making your own figure

The `make_*` functions build their figures from `plot_*!` functions, each of
which draws one panel into a grid position, such as `fig[1, 1]`:

| Function | Panel |
|---|---|
| `plot_sim_map!` | map of the simulation |
| `plot_bias_map!` | map of the bias, over a season or in one month |
| `plot_zonal_means!` | zonal means of the simulation and the observations |
| `plot_seasonal_cycle!` | their monthly means over each hemisphere |
| `plot_interannual_variability!` | their global annual means against each other |
| `plot_monthly_errors!`, `plot_seasonal_errors!` | global mean, RMSE, and bias over time |
| `plot_rmse_boxplot!` | annual global RMSE against those of other models |

```julia
import Dates

july = Dates.DateTime(2009, 7)
fig = CairoMakie.Figure(size = (1200, 800))
LandSimVis.plot_bias_map!(fig[1, 1], model_eval, "ERA5", "lhf", "JJA")
LandSimVis.plot_bias_map!(fig[1, 2], model_eval, "ERA5", "lhf", july)
LandSimVis.plot_zonal_means!(fig[2, 1], model_eval, "ERA5", "lhf", "JJA")
LandSimVis.plot_seasonal_cycle!(fig[2, 2], model_eval, "ERA5", "lhf")
CairoMakie.save("lhf.png", fig)
```

For any other plot, get the data itself, as pairs of
[`OutputVar`](https://clima.github.io/ClimaAnalysis.jl/stable/var/)s on the grid
of the simulation:

```julia
sim, obs = LandSimVis.monthly_paired_vars(model_eval, "ERA5", "lhf")
sim, obs = LandSimVis.paired_vars(model_eval, "ERA5", "lhf", "JJA")
```

!!! warning "Copy before changing"
    These `OutputVar`s are cached in the `LandModelEvaluation`. Make a copy with
    `ClimaAnalysis.remake(sim)` before changing one in place or passing it to
    `ClimaAnalysis.Visualize.contour2D_on_globe!`, which changes its attributes.

## Columns of the annual figure

`LandSimVis.make_annual_plots` draws one row per variable and the columns below.
The names are the short headings drawn on the figure:

- `SIM` (simulation), the simulated annual mean,
- `ANN` (annual bias), its bias against observations,
- `LAT` (zonal mean), the mean along each latitude band of both, banded by the
  standard deviation along that band,
- `MON` (seasonal cycle), their monthly means over each hemisphere, banded by
  the spread across years,
- `IAV` (interannual variability), the area-weighted global annual mean of one
  against the other, one point per year, with the 1:1 line, the least squares
  fit, its slope, r² and `σ_sim / σ_obs`.

Only years covering all twelve months enter `IAV`, since the annual mean of a
partial year is aliased by whichever part of the seasonal cycle it sampled, and
the column is drawn only when some variable has more than `_MIN_IAV_YEARS` of
them.

## Color ranges

The bias maps take the color range of their variable from
`get_compare_vars_biases_plot_extrema` in `bias_plots.jl`. A variable without an
entry gets a range symmetric about zero up to its largest absolute bias. When
you add a variable, consider adding its range, as `"short_name" => (low, high)`.
To use another range, pass `colorrange` to `LandSimVis.plot_bias_map!`.

## Adding a variable

To compare a variable defined over longitude, latitude, and time, change
`data_sources.jl` in the two places below. The variable is then in every figure
of its data source. Optionally, set its color range (see [Color ranges](@ref)).

`data_sources.jl` is organized around data loaders such as `ILAMBDataLoader` and
`ERA5DataLoader`, which are subtypes of `AbstractDataLoader`. Each loader
exposes a `Base.get` method that returns a preprocessed `OutputVar`.

**1. Preprocess the simulation variable**

Add a `_preprocess_sim_var` method dispatching on `Val{:shortname}` to convert
units or perform any other preprocessing on the simulation output.

```julia
function _preprocess_sim_var(var, ::Val{:et})
    (ClimaAnalysis.units(var) == "kg m^-2 s^-1") && (
        var = ClimaAnalysis.convert_units(
            var,
            "mm / day",
            conversion_function = units -> units * 86400.0,
        )
    )
    return var
end
```

`preprocess_sim_var` is called automatically on the `OutputVar` loaded from the
simulation diagnostics.

**2. Add the observational variable to a data loader**

Observational data is provided by `ILAMBDataLoader` (ILAMB datasets) or
`ERA5DataLoader` (ERA5 monthly averages). To add a new variable to
`ILAMBDataLoader`, register the NetCDF file in the constructor and add a
`preprocess` method for the new short name.

In the `ILAMBDataLoader()` constructor:

```julia
new_var_filepath = ClimaLand.Artifacts.ilamb_dataset_path("new_var_dataset.nc")
ClimaAnalysis.add_file!(catalog, new_var_filepath, "nc_varname" => "new_var")
```

Then add a preprocessing method:

```julia
function preprocess(::ILAMBDataLoader, var, ::Val{:new_var})
    replace!(var, missing => NaN)
    return _preprocess_var(var)
end
```

`Base.get(loader, short_name)` will call `ClimaAnalysis.transform_dates!`
which shifts the times to the first day of the month before dispatching to
`preprocess`, so date alignment is handled automatically.

!!! tip "Preprocessing"
    Observational and simulation data should use the same units and time
    conventions. We follow the convention that a monthly average is associated
    with the first day of that month. The function `transform_dates!` is applied
    automatically in `Base.get` for both loaders, so you only need to handle
    unit conversion and `missing`/NaN cleanup in `preprocess`.

To add a data source, add a subtype of `AbstractDataLoader` with an
`available_vars` field and a `Base.get` method, and return it from
`get_data_loader` in `model_evaluation.jl`. The observations can also be a static
map without a time dimension, which is compared with every month of the
simulation.

## Preprocessing

Every plot gets its data from `LandSimVis.monthly_paired_vars` or
`LandSimVis.paired_vars`. The first call for a variable of a data source:

1. loads the monthly averages of the simulation and the observations;
2. drops the spinup months of the simulation and the months outside the period
   of the observations;
3. resamples the observations onto the simulation grid as a weighted average of
   nearby points, where `NaN` points (e.g. ocean) are skipped, and a value is
   kept if the remaining points carry at least half of the interpolation weight;
4. sets both to `NaN` in the cells where either is `NaN` in any month, so that
   they cover the same land area.

`LandSimVis.paired_vars` averages the result over the whole year (`"ANN"`) or a
season, or takes one month of it.

!!! note "Caching"
    The results are cached in the `LandModelEvaluation`, so each variable is
    loaded and preprocessed only once. The cache holds every month of every
    variable compared so far, which can take several gigabytes of memory for
    long simulations.

## Missing data

- A variable that is not saved as monthly averages or has no observations in the
  data source is left out, with a warning if it was requested by name.
- If the observations cover only part of the simulation after spinup, the
  comparison is over the months with observations, with a warning. Without any
  overlap, the variable is skipped with a warning.
- Seasons without a month of the simulation are skipped, and are `NaN` in the
  CSV file.
- A spinup as long as the simulation is an error.

Each warning is given once, the first time the variable is requested. The
`make_*` functions leave skipped variables and seasons out of their figures, and
save no figure, returning `nothing`, if none is left. The `plot_*!` functions
throw an error for them, apart from `plot_rmse_boxplot!`, which draws the other
models alone.

## Partitioning leaderboard

`LandSimVis.make_partitioning_plots` makes a separate figure of the dimensionless
fractions describing how the model splits energy and water: the evaporative fraction
`lhf / (lhf + shf)`, the surface runoff fraction `sr / (sr + ssr)`, the
evaporative index `et / precip`, and the transpiration fraction `trans / et`.
Its layout matches the annual figure, with the same `SIM`, `ANN`, `LAT`,
`MON` and `IAV` columns.

Each row is a `PartitionFraction`, so adding one means appending an entry to
`PARTITION_FRACTIONS` rather than touching the plotting code:

```julia
PartitionFraction(
    "ef",                # short name used in file names
    "Evaporative Fraction",
    "LHF/(LHF+SHF)",     # label shown on rows and axes
    ["lhf"],             # diagnostics summed for the numerator
    ["lhf", "shf"],      # diagnostics summed for the denominator
    String[],            # components taken from the simulation on the obs side
    (-0.2, 0.2),         # bias panel color scale
    nothing,             # published constraint, when there are no gridded obs
)
```

Two things to keep in mind:

**Aggregate, then divide.** Every panel sums the numerator and the denominator
over its domain or period and divides only at the end. The mean of a ratio is
not the ratio of the means, and a per-cell `et / precip` diverges wherever
precipitation approaches zero, so the order matters both physically and
numerically. Cells whose aggregated denominator falls below
`_MIN_DENOMINATOR_FRACTION` of its global mean are masked out for the same
reason.

**Observations are optional.** A row is compared against ERA5 only when every
component that is not listed as prescribed is available from the
`"ERA5Partitioning"` data source, whose variables are those of
`ERA5_PARTITION_TO_CLIMA_NAMES` in `data_sources.jl`. Components that *are*
listed as prescribed (such as precipitation, which is forcing) are taken from
the simulation on both sides. A row with no gridded observations, like the transpiration fraction,
shows the simulation alone next to the published global constraint given in its
`reference` field.

## Water table leaderboard

`LandSimVis.make_water_table_plots` compares the depth to the water table of TOPMODEL runoff, the
diagnostic `wtd`, with the estimate of Fan et al. (2017), "Hydrologic regulation
of plant rooting depth", PNAS 114 (40), 10572-10577. The observations are that
estimate aggregated to the simulation grid by taking the mean of the
30 arc-second data. Its columns are

- `SIM`, the simulated depth averaged over time,
- `ANN`, its bias against the estimate,
- `LAT`, zonal means of both,
- `DIST`, the land area in bins of depth.

The observations come from the `fan2017_water_table_depth_1degree` artifact,
whose file holds `wtd_mean(lon, lat)` in m on a 1° grid; see
[ClimaArtifacts](https://github.com/CliMA/ClimaArtifacts/tree/main/fan2017_water_table_depth)
for how it is made. The figure is made when the simulation outputs `wtd`, which
it does by default with TOPMODEL runoff. Currently only liquid water is used
to compute water table depth: since frozen ground holds little liquid water,
the permafrost `wtd` is close to the depth of the column.
