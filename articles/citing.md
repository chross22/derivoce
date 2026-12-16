# What to cite

derivoce computes covariates. It does not supply the data they are
computed from, and most of the methods are someone else’s. A study that
uses it owes up to three kinds of citation:

1.  **The methods** behind the covariates actually used. Where a
    function follows a paper, the paper is listed below and on the
    function’s [`?help`](https://rdrr.io/r/utils/help.html).
2.  **The data** the covariates were derived from. These citations
    travel with the gridded fields, not with this package.
3.  **The software**: derivoce itself, and the packages that do its
    geometry.

Where a function “follows” a paper, it implements that paper’s idea and
applies it to whatever data is supplied. None of them reproduces a
published time series. Cite the paper for the concept and describe your
own inputs.

The regional indices carry their sources at runtime:

``` r

as.data.frame(derived_indices())$source
```

## Methods

### Gradients, lags and accumulation

The gradient, lag and time-integration covariates were developed for a
right whale prey model, and that paper is the reference for treating
them as covariates.

| Function | Follows | Reference |
|----|----|----|
| [`horizontal_gradient()`](https://camilleross.org/derivoce/reference/horizontal_gradient.md) | Gradient covariates for habitat models | Ross et al. (2023), [10.3354/meps14204](https://doi.org/10.3354/meps14204) |
| [`lag_covariate()`](https://camilleross.org/derivoce/reference/lag_covariate.md) | Calendar-unit lags | Ross et al. (2023) |
| [`integrate_covariate()`](https://camilleross.org/derivoce/reference/integrate_covariate.md) | Time-integrated covariates | Ross et al. (2023) |
| [`current_speed()`](https://camilleross.org/derivoce/reference/current_speed.md) | Current speed as a covariate | Ross et al. (2023) |

[`vertical_gradient()`](https://camilleross.org/derivoce/reference/vertical_gradient.md),
[`temporal_gradient()`](https://camilleross.org/derivoce/reference/temporal_gradient.md),
[`rolling_covariate()`](https://camilleross.org/derivoce/reference/rolling_covariate.md),
the distance functions,
[`eke()`](https://camilleross.org/derivoce/reference/eke.md),
[`cell_anomaly()`](https://camilleross.org/derivoce/reference/cell_anomaly.md)
and
[`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md)
compute textbook quantities and follow no single paper. Describe them by
what they compute.

### Density and stratification

| Function | Follows | Reference |
|----|----|----|
| [`potential_density()`](https://camilleross.org/derivoce/reference/potential_density.md) | One-atmosphere equation of state | UNESCO (1983) |
| [`buoyancy_frequency()`](https://camilleross.org/derivoce/reference/buoyancy_frequency.md) | The same, through [`potential_density()`](https://camilleross.org/derivoce/reference/potential_density.md) | UNESCO (1983) |
| [`eady_growth_rate()`](https://camilleross.org/derivoce/reference/eady_growth_rate.md) *(experimental)* | Maximum Eady growth rate | Eady (1949), [10.3402/tellusa.v1i3.8507](https://doi.org/10.3402/tellusa.v1i3.8507); Lindzen and Farrell (1980), [10.1175/1520-0469(1980)037\<1648:ASARFT\>2.0.CO;2](https://doi.org/10.1175/1520-0469%281980%29037%3C1648:ASARFT%3E2.0.CO;2) |

### Flow structure and coherent structures

| Function | Follows | Reference |
|----|----|----|
| [`flow_deformation()`](https://camilleross.org/derivoce/reference/flow_deformation.md) | Okubo-Weiss parameter | Okubo (1970), [10.1016/0011-7471(70)90059-8](https://doi.org/10.1016/0011-7471(70)90059-8); Weiss (1991), [10.1016/0167-2789(91)90088-Q](https://doi.org/10.1016/0167-2789(91)90088-Q) |
| [`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md), [`distance_to_eddy()`](https://camilleross.org/derivoce/reference/distance_to_eddy.md) *(experimental)* | Okubo-Weiss eddy identification | Isern-Fontanet et al. (2003), [10.1175/1520-0426(2003)20\<772:IOMEFA\>2.0.CO;2](https://doi.org/10.1175/1520-0426(2003)20%3C772:IOMEFA%3E2.0.CO;2) |
| [`ftle()`](https://camilleross.org/derivoce/reference/ftle.md) *(experimental)* | Finite-time Lyapunov exponents | Haller (2015), [10.1146/annurev-fluid-010313-141322](https://doi.org/10.1146/annurev-fluid-010313-141322) |
| [`fsle()`](https://camilleross.org/derivoce/reference/fsle.md) *(experimental)* | Finite-size Lyapunov exponents | d’Ovidio et al. (2004), [10.1029/2004GL020328](https://doi.org/10.1029/2004GL020328) |
| [`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md), [`front_frequency()`](https://camilleross.org/derivoce/reference/front_frequency.md) *(experimental)* | Fronts by thresholding the gradient | Belkin and O’Reilly (2009), [10.1016/j.jmarsys.2008.11.018](https://doi.org/10.1016/j.jmarsys.2008.11.018) |

### Extremes

| Function | Follows | Reference |
|----|----|----|
| [`marine_heatwave()`](https://camilleross.org/derivoce/reference/marine_heatwave.md) *(experimental)* | Heatwave and cold-spell definition | Hobday et al. (2016), [10.1016/j.pocean.2015.12.014](https://doi.org/10.1016/j.pocean.2015.12.014) |
|  | Heatwave categories | Hobday et al. (2018), [10.5670/oceanog.2018.205](https://doi.org/10.5670/oceanog.2018.205) |

### Named regions and sections

The named cases place a box, a section or a set of endmembers where
published work says the signal is. Cite the paper that motivates the
case you use. The placement itself is this package’s, and the help pages
describe how it was chosen. Every function in this table is
experimental.

| Function | Follows | Reference |
|----|----|----|
| [`eastern_gom_salinity()`](https://camilleross.org/derivoce/reference/eastern_gom_salinity.md), [`eastern_gom_box()`](https://camilleross.org/derivoce/reference/eastern_gom_box.md) | Eastern Gulf of Maine salinity index | Grodsky et al. (2025), [10.1029/2024JC021891](https://doi.org/10.1029/2024JC021891) |
| [`scotian_shelf_inflow()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow.md), [`scotian_shelf_inflow_section()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow_section.md) | Scotian Shelf inflow to the Gulf of Maine | Feng et al. (2016), [10.1002/2016JC012337](https://doi.org/10.1002/2016JC012337); Wang et al. (2022), [10.1029/2021JC017663](https://doi.org/10.1029/2021JC017663) |
| [`northeast_channel_inflow()`](https://camilleross.org/derivoce/reference/northeast_channel_inflow.md), [`northeast_channel_section()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow_section.md) | Deep inflow through the Northeast Channel | Ramp et al. (1985), [10.1175/1520-0485(1985)015\<1790:TDFTTN\>2.0.CO;2](https://doi.org/10.1175/1520-0485%281985%29015%3C1790:TDFTTN%3E2.0.CO;2); Townsend et al. (2015), [10.1357/002224015815848811](https://doi.org/10.1357/002224015815848811); Du et al. (2022), [10.1175/JPO-D-21-0288.1](https://doi.org/10.1175/JPO-D-21-0288.1); Silver et al. (2023), [10.1038/s41598-023-34494-0](https://doi.org/10.1038/s41598-023-34494-0) |
| [`section_transport()`](https://camilleross.org/derivoce/reference/section_transport.md) | Transport across a section | Ramp et al. (1985) |
| [`water_mass_fraction()`](https://camilleross.org/derivoce/reference/water_mass_fraction.md) | Gulf of Maine water-mass endmembers | Townsend et al. (2015) |

Full entries for every paper are in the References section of the
[getting started
vignette](https://camilleross.org/derivoce/articles/derivoce.html#references).

## Data

The covariates are derived from whatever gridded fields are passed in,
usually fetched with datamatch. **Cite the products those fields came
from.** The [datamatch citation
guide](https://camilleross.org/datamatch/articles/sources.html#what-to-cite)
lists them with their DOIs, and `datamatch::variable_dataset()` says
which product each variable came from.

The getting started vignette fetches from the Copernicus Marine global
ocean physics reanalysis, GLORYS12V1. [Copernicus asks for a specific
form](https://help.marine.copernicus.eu/en/articles/4444611-citing-copernicus-marine-products-and-services),
including the access date:

> Global Ocean Physics Reanalysis. E.U. Copernicus Marine Service
> Information (CMEMS). Marine Data Store (MDS). DOI: 10.48670/moi-00021
> (Accessed on DD MMM YYYY)

A derived covariate carries the citation of every field it was computed
from.
[`potential_density()`](https://camilleross.org/derivoce/reference/potential_density.md)
from `SST` and `SSS` cites the product that supplied both. A transport
from `UO` and `VO` cites the product that supplied the velocities.

Two functions bring in data of their own:

- **Natural Earth** supplies the coastlines behind
  [`distance_to_shore()`](https://camilleross.org/derivoce/reference/distance_to_shore.md).
  It is public domain, read through `rnaturalearth`, and asks for no
  citation. A mention is courteous. <https://www.naturalearthdata.com/>
- **NOAA ETOPO 2022** is the depth grid the named sections were placed
  and checked on. It is also the source of `DEPTH` when that column
  comes from `datamatch::fetch_bathymetry()`. NOAA National Centers for
  Environmental Information (2022), ETOPO 2022 15 Arc-Second Global
  Relief Model. [10.25921/fd45-gt74](https://doi.org/10.25921/fd45-gt74)

## Software

``` r

citation("derivoce")
```

Cite derivoce for the implementation, alongside the method papers above.
The entry’s year is that of the installed release, so the citation
matches the version used.

The geometry and raster work is done by:

- **sf**: Pebesma E (2018). Simple features for R: standardized support
  for spatial vector data. *The R Journal* **10**(1), 439–446.
  [10.32614/RJ-2018-009](https://doi.org/10.32614/RJ-2018-009)
- **terra**: Hijmans R. *terra: Spatial Data Analysis*. R package.
  [doi:10.32614/CRAN.package.terra](https://doi.org/10.32614/CRAN.package.terra)
- **rnaturalearth**, for
  [`distance_to_shore()`](https://camilleross.org/derivoce/reference/distance_to_shore.md)
  only: Massicotte P, South A. *rnaturalearth: World Map Data from
  Natural Earth*. R package.
  [doi:10.32614/CRAN.package.rnaturalearth](https://doi.org/10.32614/CRAN.package.rnaturalearth)

`citation("terra")` and the equivalent calls give the current form of
each. Version and year are omitted here because both move with every
release.

## Keeping these current

DOIs are reissued and old ones retired, so a correct citation can go
stale. A scheduled workflow re-checks the list each quarter. It confirms
that every DOI is still registered at doi.org, that everything cited in
the code or the documentation appears in the registry, and that nothing
in the registry is cited nowhere. It opens an issue rather than editing
anything. Choosing a replacement reference is a judgement rather than a
lookup.

The workflow is `.github/workflows/check-citations.yaml`, and the
registry is `tools/citations.csv`. To run it outside the schedule:

``` bash
gh workflow run check-citations
```
