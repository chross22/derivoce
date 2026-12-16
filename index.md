# derivoce

The derivoce package computes derived oceanographic covariates from
gridded ocean data. These include spatial and temporal gradients,
time-integrated variables, temporal lags, and fluid dynamics.

Every function takes an `sf` point object with one row per location and
time step. That is the shape every
[`datamatch`](https://github.com/chross22/datamatch) access function
returns, whichever source it read. The same shape is returned with
derived columns added. The functions compose in a pipe.

No function here is tied to one product. datamatch currently serves
seven sources: Copernicus Marine, HYCOM, CCMP winds, FVCOM, ERDDAP,
seafloor terrain and climate indices. derivoce works on the shape rather
than on the source. An object of that shape works whatever produced it.
The distinction that does matter is grid geometry rather than
provenance. [Requirements on the input](#requirements-on-the-input) sets
out what it requires.

## Installation

``` r

# install.packages("remotes")
remotes::install_github("chross22/derivoce")
```

**[`datamatch`](https://github.com/chross22/datamatch) is not a declared
dependency.** Nothing installs it for you. It is not on CRAN either.
Install it directly:

``` r

remotes::install_github("chross22/datamatch")
```

datamatch is not listed under `Suggests` either. Everything here works
on the *shape* that datamatch’s access functions return. That shape is
an `sf` POINT object with one row per location and time step, plus
`YEAR`, `MONTH`, and `DAY`. It is the same from every source. Nothing in
this package calls datamatch. It appears only in documentation, in
`\dontrun{}` examples, and inside warning messages that name which
datamatch function a column came from. An object of that shape works
whatever produced it. The tests build their own. Declaring it anyway had
a cost. A suggested package that resolves from no repository makes
`R CMD check` report a dependency it cannot find, for a package that is
never loaded.

**The Copernicus client.** datamatch downloads through
`copernicusmarine`. That is not an R package. Nothing in derivoce
contacts Copernicus. The client is needed only for *getting* the data:

``` bash
pip install copernicusmarine
copernicusmarine login
```

R may not find it afterwards. That is common when it sits in a conda
environment whose `PATH` RStudio does not inherit. Point at it directly
in `~/.Rprofile`:

``` r

options(datamatch.copernicusmarine = "~/miniconda3/bin/copernicusmarine")
```

**Optional extras.**
[`distance_to_shore()`](https://camilleross.org/derivoce/reference/distance_to_shore.md)
needs `rnaturalearth`. `resolution = "large"` also needs
`rnaturalearthhires`, which is not on CRAN. If either is missing, the
function that needs it says so and gives the install command.

``` r

install.packages("rnaturalearth")
install.packages("rnaturalearthhires", repos = "https://ropensci.r-universe.dev")
```

## Usage

``` r

library(derivoce)

env <- datamatch::accessCopernicus(
  vars = c("SST", "BOTT"),               # product and dataset inferred
  years = 2003:2017, months = 1:12,
  bounding_box = list(xmin = -76, xmax = -65, ymin = 35, ymax = 45)
)

env <- env |>
  horizontal_gradient("SST") |>          # SST_grad, degrees C per km
  vertical_gradient() |>                 # SST - BOTT, the defaults
  temporal_gradient("SST", by = "month") |>
  lag_covariate("SST", by = "month") |>  # SST_lag1month
  integrate_covariate("SST")             # SST_int
```

[`vertical_gradient()`](https://camilleross.org/derivoce/reference/vertical_gradient.md)
needed no arguments there. Its defaults are already the datamatch
catalog names. See [Column names](#column-names).

## What it computes

The functions come in two kinds. The **stable** ones compute a textbook
quantity by a textbook formula and are checked against cases with a
known answer:

|  |  |
|----|----|
| **Gradients** | [`horizontal_gradient()`](https://camilleross.org/derivoce/reference/horizontal_gradient.md) (per **kilometre**, not per degree), [`vertical_gradient()`](https://camilleross.org/derivoce/reference/vertical_gradient.md) (stratification between two levels), [`temporal_gradient()`](https://camilleross.org/derivoce/reference/temporal_gradient.md) |
| **Time** | [`lag_covariate()`](https://camilleross.org/derivoce/reference/lag_covariate.md), [`integrate_covariate()`](https://camilleross.org/derivoce/reference/integrate_covariate.md), [`rolling_covariate()`](https://camilleross.org/derivoce/reference/rolling_covariate.md), [`index_series()`](https://camilleross.org/derivoce/reference/index_series.md) |
| **Anomalies** | [`cell_anomaly()`](https://camilleross.org/derivoce/reference/cell_anomaly.md), [`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md) |
| **Density** | [`potential_density()`](https://camilleross.org/derivoce/reference/potential_density.md) (sigma-theta, UNESCO 1983), [`buoyancy_frequency()`](https://camilleross.org/derivoce/reference/buoyancy_frequency.md) (N², between two depths) |
| **Contours and coast** | [`distance_to_contour()`](https://camilleross.org/derivoce/reference/distance_to_contour.md), [`distance_to_isobath()`](https://camilleross.org/derivoce/reference/distance_to_isobath.md), [`distance_to_shore()`](https://camilleross.org/derivoce/reference/distance_to_shore.md) |
| **Flow** | [`eke()`](https://camilleross.org/derivoce/reference/eke.md), [`current_speed()`](https://camilleross.org/derivoce/reference/current_speed.md), [`flow_deformation()`](https://camilleross.org/derivoce/reference/flow_deformation.md) |
| **Archiving** | [`eml_attributes()`](https://camilleross.org/derivoce/reference/eml_attributes.md), [`eml_custom_units()`](https://camilleross.org/derivoce/reference/eml_custom_units.md), [`eml_col_classes()`](https://camilleross.org/derivoce/reference/eml_col_classes.md), [`derived_indices()`](https://camilleross.org/derivoce/reference/derived_indices.md) |

The **experimental** ones involve method choices or tuning that have not
yet been validated against a reference. Their arguments and results may
change. Each help page says why under “Experimental”. The first call of
each in a session prints a short note
(`options(derivoce.quiet_experimental = TRUE)` silences it).
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md)
lists them.

|  |  |
|----|----|
| **Fronts** | [`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md), [`front_frequency()`](https://camilleross.org/derivoce/reference/front_frequency.md) |
| **Coherent structures** | [`ftle()`](https://camilleross.org/derivoce/reference/ftle.md), [`fsle()`](https://camilleross.org/derivoce/reference/fsle.md), [`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md), [`distance_to_eddy()`](https://camilleross.org/derivoce/reference/distance_to_eddy.md), [`residence_time()`](https://camilleross.org/derivoce/reference/residence_time.md) |
| **Time series** | [`decompose_covariate()`](https://camilleross.org/derivoce/reference/decompose_covariate.md) (trend, cycle, residual, fitted together), [`marine_heatwave()`](https://camilleross.org/derivoce/reference/marine_heatwave.md) (Hobday categories, warm or cold) |
| **Mixing and stratification** | [`eady_growth_rate()`](https://camilleross.org/derivoce/reference/eady_growth_rate.md), [`water_mass_fraction()`](https://camilleross.org/derivoce/reference/water_mass_fraction.md) |
| **Regional indices** | [`scotian_shelf_inflow()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow.md), [`northeast_channel_inflow()`](https://camilleross.org/derivoce/reference/northeast_channel_inflow.md), [`eastern_gom_salinity()`](https://camilleross.org/derivoce/reference/eastern_gom_salinity.md), [`section_transport()`](https://camilleross.org/derivoce/reference/section_transport.md), with `*_section()` and `*_box()` geometries |

**Contributions are welcome**, to the experimental functions above all.
A validation against a published result or a reference implementation, a
fix for a limitation listed in a help page or in
[`docs/audit.md`](https://camilleross.org/derivoce/docs/audit.md), or a
case where a function gives the wrong answer would all help. Open an
[issue](https://github.com/chross22/derivoce/issues) or a pull request.

Two choices shape how the results read. Horizontal gradients come back
in **covariate units per kilometre** rather than per degree. A degree of
longitude is about 83 km at 42°N and 111 km at the equator. A per-degree
gradient is stretched by latitude and is not comparable across a study
area. **Distance to a front is also usually a better predictor than the
local gradient.** A station in a smooth patch a kilometre from a front
and one in a smooth patch a hundred kilometres away have the same
gradient and very different prospects.

→ [**What derivoce
computes**](https://camilleross.org/derivoce/vignettes/derived-covariates.Rmd)
is the reference for every quantity. It covers what each one means, why
it is computed the way it is, FTLE against FSLE, the three ways of
measuring the same inflow, what the warnings mean, and what changes when
the input has been resampled or gap-filled.

## Column names

Every default is a datamatch catalog name. For example,
[`vertical_gradient()`](https://camilleross.org/derivoce/reference/vertical_gradient.md)
takes `SST` and `BOTT`,
[`eke()`](https://camilleross.org/derivoce/reference/eke.md),
[`current_speed()`](https://camilleross.org/derivoce/reference/current_speed.md),
[`ftle()`](https://camilleross.org/derivoce/reference/ftle.md) and
[`fsle()`](https://camilleross.org/derivoce/reference/fsle.md) take `UO`
and `VO`, and
[`distance_to_isobath()`](https://camilleross.org/derivoce/reference/distance_to_isobath.md)
takes `DEPTH`.

Every access function returns columns under the names you asked for
rather than under the source’s own codes. A catalog fetch needs no
column arguments. Here, the same
[`eke()`](https://camilleross.org/derivoce/reference/eke.md) call is
written twice, differing only in the fetch:

``` r

bb <- list(xmin = -76, xmax = -65, ymin = 35, ymax = 45)

# Catalog names, so the columns are UO and VO - what eke() expects by default.
env <- datamatch::accessCopernicus(vars = c("UO", "VO"), years = 2010, months = 1:12,
                               bounding_box = bb)
env <- eke(env)

# Copernicus codes, so the columns are uo and vo and have to be named.
env <- datamatch::accessCopernicus(vars = c("uo", "vo"), years = 2010, months = 1:12,
                               bounding_box = bb)
env <- eke(env, u = "uo", v = "vo")
```

[`distance_to_isobath()`](https://camilleross.org/derivoce/reference/distance_to_isobath.md)
is the exception. Its `DEPTH` column comes from
`datamatch::attach_bathymetry()` rather than from an access function.
`accessFVCOM()` does serve a `DEPTH` of its own, being a model with its
own bathymetry.

## Requirements on the input

Spatial derivatives are only defined on a grid. The spatial derivations
require points on a **regular lon/lat lattice**. This is the one
requirement that depends on where the data came from. It turns on the
grid geometry rather than on the provenance.

| Input | Spatial derivations | Everything else |
|----|----|----|
| Regular lattice (Copernicus, HYCOM, CCMP, most ERDDAP grids) | yes | yes |
| Unstructured mesh (`accessFVCOM()`) | no | yes |
| Scattered observations | no | yes |

An unstructured mesh returns one row per mesh node. Those nodes are
spaced irregularly by design, since the resolution follows the coastline
instead of a lattice. Irregular input is rejected rather than
interpolated. A gradient computed from interpolated data mostly measures
the interpolation. Be sure to regrid with `datamatch::upscale_grid()` or
`downscale_grid()` first if you need the spatial derivations on a mesh.

“Everything else” is most of the package. It covers every temporal
derivation: lags, rolling summaries, integrals, anomalies, decomposition
and heatwaves. It also covers
[`potential_density()`](https://camilleross.org/derivoce/reference/potential_density.md),
[`distance_to_shore()`](https://camilleross.org/derivoce/reference/distance_to_shore.md),
[`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md),
[`index_series()`](https://camilleross.org/derivoce/reference/index_series.md)
and the EML helpers. Those match points by coordinate and never need a
lattice. They work on a mesh unchanged.

Central differences are undefined at the grid edge. Boundary cells come
back `NA`. So do the first *n* steps of a lag and the first step of a
temporal gradient. These are genuine absences in the input rather than
failures of the computation.

## Describing the output for an archive

Derived covariates are the hardest part of a dataset to document. Their
meaning lives in how they were computed rather than in what was
measured. For example, `SST_grad` is degrees per kilometre by central
differences on a lon/lat lattice. Nothing in the column name or the
numbers says so. That knowledge is already held in this package.

[`eml_attributes()`](https://camilleross.org/derivoce/reference/eml_attributes.md)
emits it as the attribute table [Ecological Metadata
Language](https://eml.ecoinformatics.org/) wants, ready for
`EML::set_attributes()`. derivoce does not depend on the `EML` package
and does not write XML. It hands over the table instead:

``` r

attributes <- eml_attributes(env)
custom <- eml_custom_units(attributes)
```

A derived unit depends on the source unit. The source has to be known
first. For example, a gradient of temperature is °C/km while a gradient
of chlorophyll is mg/m³/km. Everything datamatch serves is already
known. That covers the Copernicus physics and biogeochemistry variables,
the seafloor terrain from `attach_bathymetry()`, and the climate indices
from `attach_climate_index()`. A workflow built on those needs no
`units` argument. Pass one for anything else, or to override a default.

A derived unit whose source unit is unknown comes back as `NA` rather
than as a guess. An archived dataset with confidently wrong units is
worse than one with an obvious hole. A temporal gradient (`<var>_tgrad`)
is `NA` until its unit is given. The column name does not record the
time unit. There is one exception. A column of your own under a name
derivoce also writes, such as `speed`, `N`, `radius` or `density`,
receives derivoce’s description and unit unless `units` names it. Be
sure to give those in `units` too.
[`eml_custom_units()`](https://camilleross.org/derivoce/reference/eml_custom_units.md)
then returns the declarations EML’s fixed 195-entry dictionary lacks,
including composed units such as `milligramsPerCubicMeterPerKilometer`.
The document then validates. Any unit that cannot be declared raises a
warning.

## Still to come

- **Vertical gradients from a full depth profile.** The two-level case
  is covered.
  [`vertical_gradient()`](https://camilleross.org/derivoce/reference/vertical_gradient.md)
  takes any two temperature columns, and
  [`buoyancy_frequency()`](https://camilleross.org/derivoce/reference/buoyancy_frequency.md)
  gives N² between any two depths. A true profile, and the potential
  energy anomaly that needs one, is still assembly work.
  `accessCopernicus()` returns one level per call. A profile is several
  fetches joined as columns. Doing that inside the functions is what
  remains.
- **Extending the LCR index past 2014.** This was tried twice and
  shelved. Monthly Copernicus fields fail for a physical reason. The
  averaging removes the narrow Labrador Current jet and the Grand Banks
  bifurcation that the index depends on. Daily fields with OceanParcels
  clear that obstacle and still do not reproduce the published series.
  The arrival regions, the particle count and the domain were all tested
  and eliminated. What is left is that this implementation counts
  particles entering a region while the paper counts them crossing a
  hydrographic section. Those coordinates are not published.
  [`docs/lcr-extension-experiment.md`](https://camilleross.org/derivoce/docs/lcr-extension-experiment.md)
  records both attempts. The pipeline in
  [`lcr-pipeline/`](https://camilleross.org/derivoce/lcr-pipeline/)
  still runs. It defaults to the 47.374 m level and keys its cached
  fetches by box. It writes `LCR_extended` with every row marked
  `unvalidated` and a JSON record of the parameters and versions beside
  it.
- **Gulf Stream Index.** NAO, AO, AMO, PDO, LCR, and AMOC are all in
  [datamatch](https://github.com/chross22/datamatch) via
  `attach_climate_index()`. The Gulf Stream Index is harder. It has
  several competing definitions published in papers rather than at a
  stable URL. A decision about which one to follow is needed first.

## Documentation

|  |  |
|----|----|
| [Getting started](https://camilleross.org/derivoce/vignettes/derivoce.Rmd) | a worked example end to end, plus the full reference list |
| [What derivoce computes](https://camilleross.org/derivoce/vignettes/derived-covariates.Rmd) | every quantity, what it means, and why it is computed that way |
| [`docs/methods.md`](https://camilleross.org/derivoce/docs/methods.md) | longer form, with the reasoning behind each quantity |

## References

Every derived quantity that follows a published method carries that
method’s citation. The full list of data sources, software, and the
papers behind each covariate is at the end of the [getting started
vignette](https://camilleross.org/derivoce/vignettes/derivoce.Rmd). Each
function’s own [`?help`](https://rdrr.io/r/utils/help.html) carries the
references relevant to it. `as.data.frame(derived_indices())$source`
names the source of every index at runtime.

A scheduled workflow re-checks these each quarter, confirming that every
DOI is still registered, that everything cited in the code or docs
appears in the list, and that nothing in the list is cited nowhere. It
opens an issue rather than trying to fix anything. Choosing the right
replacement reference is a judgement rather than a lookup.

### Citing derivoce

The [What to
cite](https://camilleross.org/derivoce/articles/citing.html) article
lists, function by function, the paper each covariate follows, and the
data and software citations that go with them. `citation("derivoce")`
gives the current form for the package itself. If a specific covariate
follows a published method, cite that paper too. The list says which.
Each function’s [`?help`](https://rdrr.io/r/utils/help.html) repeats it.
