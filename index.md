# derivoce

Derived oceanographic covariates: spatial and temporal gradients,
time-integrated variables, temporal lags, and fluid dynamics, computed
from gridded ocean data.

It takes an `sf` point object with one row per location and time step —
the shape every [`datamatch`](https://github.com/chross22/datamatch)
access function returns, whichever source it read. It returns the same
shape, with derived columns added, so every function composes in a pipe.

Nothing here is tied to one product. datamatch currently serves seven
sources — Copernicus Marine, HYCOM, CCMP winds, FVCOM, ERDDAP, seafloor
terrain and climate indices — and derivoce works on the shape rather
than the source, so an object of that shape works whatever produced it.
The one distinction that matters is grid geometry, not provenance: see
[Requirements on the input](#requirements-on-the-input).

## Installation

``` r

# install.packages("remotes")
remotes::install_github("chross22/derivoce")
```

**[`datamatch`](https://github.com/chross22/datamatch) is not a declared
dependency**, so nothing installs it for you, and it is not on CRAN:

``` r

remotes::install_github("chross22/datamatch")
```

Why not even suggested? Everything here works on the *shape* datamatch’s
access functions return: an `sf` POINT object with one row per location
and time step, plus `YEAR`, `MONTH`, and `DAY`. That shape is the same
from every source. Nothing in this package calls datamatch — it appears
only in documentation, in `\dontrun{}` examples, and inside warning
messages that name which datamatch function a column came from. An
object of that shape works whatever produced it, and the tests build
their own. Declaring it anyway had a cost: a suggested package that
resolves from no repository makes `R CMD check` report a dependency it
cannot find, for a package that is never loaded.

**The Copernicus client.** datamatch downloads through
`copernicusmarine`, which is not an R package. Nothing in derivoce
contacts Copernicus — this is only for *getting* the data:

``` bash
pip install copernicusmarine
copernicusmarine login
```

If R cannot find it afterwards — common when it sits in a conda
environment whose `PATH` RStudio does not inherit — point at it directly
in `~/.Rprofile`:

``` r

options(datamatch.copernicusmarine = "~/miniconda3/bin/copernicusmarine")
```

**Optional extras.**
[`distance_to_shore()`](https://camilleross.org/derivoce/reference/distance_to_shore.md)
needs `rnaturalearth`, and `resolution = "large"` also needs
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
needed no arguments there — see [Column names](#column-names) for why.

## What it computes

The functions come in two kinds. The **stable** ones compute a textbook
quantity by a textbook formula and are checked against cases with a
known answer:

|  |  |
|----|----|
| **Gradients** | [`horizontal_gradient()`](https://camilleross.org/derivoce/reference/horizontal_gradient.md) (per **kilometre**, not per degree), [`vertical_gradient()`](https://camilleross.org/derivoce/reference/vertical_gradient.md) (stratification between two levels), [`temporal_gradient()`](https://camilleross.org/derivoce/reference/temporal_gradient.md) |
| **Time** | [`lag_covariate()`](https://camilleross.org/derivoce/reference/lag_covariate.md), [`integrate_covariate()`](https://camilleross.org/derivoce/reference/integrate_covariate.md), [`rolling_covariate()`](https://camilleross.org/derivoce/reference/rolling_covariate.md), [`index_series()`](https://camilleross.org/derivoce/reference/index_series.md) |
| **Anomalies** | [`cell_anomaly()`](https://camilleross.org/derivoce/reference/cell_anomaly.md), [`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md) |
| **Density** | [`potential_density()`](https://camilleross.org/derivoce/reference/potential_density.md) (sigma-theta, UNESCO 1983), [`buoyancy_frequency()`](https://camilleross.org/derivoce/reference/buoyancy_frequency.md) (N², the real measure) |
| **Contours and coast** | [`distance_to_contour()`](https://camilleross.org/derivoce/reference/distance_to_contour.md), [`distance_to_isobath()`](https://camilleross.org/derivoce/reference/distance_to_isobath.md), [`distance_to_shore()`](https://camilleross.org/derivoce/reference/distance_to_shore.md) |
| **Flow** | [`eke()`](https://camilleross.org/derivoce/reference/eke.md), [`current_speed()`](https://camilleross.org/derivoce/reference/current_speed.md), [`flow_deformation()`](https://camilleross.org/derivoce/reference/flow_deformation.md) |
| **Archiving** | [`eml_attributes()`](https://camilleross.org/derivoce/reference/eml_attributes.md), [`eml_custom_units()`](https://camilleross.org/derivoce/reference/eml_custom_units.md), [`eml_col_classes()`](https://camilleross.org/derivoce/reference/eml_col_classes.md), [`derived_indices()`](https://camilleross.org/derivoce/reference/derived_indices.md) |

The **experimental** ones involve method choices or tuning that have not
yet been validated against a reference, and their arguments and results
may change. Each help page says why under “Experimental”, and the first
call of each in a session prints a short note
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

**Contributions are welcome**, to the experimental functions above all:
a validation against a published result or a reference implementation, a
fix for a limitation listed in a help page or in
[`docs/audit.md`](https://camilleross.org/derivoce/docs/audit.md), or a
case where a function gives the wrong answer. Open an
[issue](https://github.com/chross22/derivoce/issues) or a pull request.

Two choices worth knowing before you use any of it. Horizontal gradients
come back in **covariate units per kilometre** rather than per degree,
because a degree of longitude is about 83 km at 42°N and 111 km at the
equator, so a per-degree gradient is stretched by latitude and not
comparable across a study area. And **distance to a front is usually a
better predictor than the local gradient** — a station in a smooth patch
a kilometre from a front and one in a smooth patch a hundred kilometres
away have the same gradient and very different prospects.

→ [**What derivoce
computes**](https://camilleross.org/derivoce/vignettes/derived-covariates.Rmd)
is the reference for every quantity: what it means, why it is computed
the way it is, FTLE versus FSLE, the three ways to measure the same
inflow, what the warnings mean, and what changes when the input has been
resampled or gap-filled.

## Column names

Every default is a datamatch catalog name: `SST` and `BOTT` for
[`vertical_gradient()`](https://camilleross.org/derivoce/reference/vertical_gradient.md),
`UO` and `VO` for
[`eke()`](https://camilleross.org/derivoce/reference/eke.md),
[`current_speed()`](https://camilleross.org/derivoce/reference/current_speed.md),
[`ftle()`](https://camilleross.org/derivoce/reference/ftle.md) and
[`fsle()`](https://camilleross.org/derivoce/reference/fsle.md), and
`DEPTH` for
[`distance_to_isobath()`](https://camilleross.org/derivoce/reference/distance_to_isobath.md).

Every access function returns columns under the names you asked for,
rather than under the source’s own codes, so a catalog fetch needs no
column arguments. Here is the same
[`eke()`](https://camilleross.org/derivoce/reference/eke.md) call twice,
differing only in the fetch:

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
is the exception: its `DEPTH` column comes from
`datamatch::attach_bathymetry()` rather than from an access function —
though `accessFVCOM()` serves a `DEPTH` of its own, being a model with
its own bathymetry.

## Requirements on the input

Spatial derivatives are only defined on a grid, so the spatial
derivations require points on a **regular lon/lat lattice**. That is the
one place a source matters, and it is about geometry rather than
provenance.

| Input | Spatial derivations | Everything else |
|----|----|----|
| Regular lattice — Copernicus, HYCOM, CCMP, most ERDDAP grids | yes | yes |
| Unstructured mesh — `accessFVCOM()` | no | yes |
| Scattered observations | no | yes |

An unstructured mesh returns one row per mesh node, and those nodes are
spaced irregularly by design: resolution follows the coastline instead
of a lattice. Irregular input is rejected rather than interpolated,
because a gradient computed from interpolated data mostly measures the
interpolation. Regrid first with `datamatch::upscale_grid()` or
`downscale_grid()` if you need the spatial derivations on a mesh.

“Everything else” is most of the package: every temporal derivation —
lags, rolling summaries, integrals, anomalies, decomposition, heatwaves
— plus
[`potential_density()`](https://camilleross.org/derivoce/reference/potential_density.md),
[`distance_to_shore()`](https://camilleross.org/derivoce/reference/distance_to_shore.md),
[`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md),
[`index_series()`](https://camilleross.org/derivoce/reference/index_series.md)
and the EML helpers. Those match points by coordinate and never need a
lattice, so they work on a mesh unchanged.

Central differences are undefined at the grid edge, so boundary cells
come back `NA`. So do the first *n* steps of a lag and the first step of
a temporal gradient. These are genuine absences, not failures.

## Describing the output for an archive

Derived covariates are the hardest part of a dataset to document,
because their meaning lives in how they were computed rather than in
what was measured. `SST_grad` is degrees per kilometre by central
differences on a lon/lat lattice, and nothing in the column name or the
numbers says so. That knowledge is already in this package.

[`eml_attributes()`](https://camilleross.org/derivoce/reference/eml_attributes.md)
emits it as the attribute table [Ecological Metadata
Language](https://eml.ecoinformatics.org/) wants, ready for
`EML::set_attributes()`. derivoce does not depend on the `EML` package
and does not write XML — it hands over the table:

``` r

attributes <- eml_attributes(env)
custom <- eml_custom_units(attributes)
```

A derived unit depends on the source unit — a gradient of temperature is
°C/km, a gradient of chlorophyll mg/m³/km — so the source has to be
known first. Everything datamatch serves already is: the Copernicus
physics and biogeochemistry variables, the seafloor terrain from
`attach_bathymetry()`, and the climate indices from
`attach_climate_index()`. A workflow built on those needs no `units`
argument. Pass one for anything else, or to override a default.

A derived unit whose source unit is unknown comes back as `NA` rather
than a guess: an archived dataset with confidently wrong units is worse
than one with an obvious hole. A temporal gradient (`<var>_tgrad`) is
`NA` until its unit is given, since the column name does not record the
time unit. One exception remains: a column of your own under a name
derivoce also writes (`speed`, `N`, `radius`, `density`) receives
derivoce’s description and unit unless `units` names it, so give those
in `units` too.
[`eml_custom_units()`](https://camilleross.org/derivoce/reference/eml_custom_units.md)
then returns the declarations EML’s fixed 195-entry dictionary lacks,
including composed units such as `milligramsPerCubicMeterPerKilometer`,
so the document validates, and warns about any unit it cannot declare.

## Still to come

- **Vertical gradients from a full depth profile.** The two-level case
  is covered —
  [`vertical_gradient()`](https://camilleross.org/derivoce/reference/vertical_gradient.md)
  takes any two temperature columns and
  [`buoyancy_frequency()`](https://camilleross.org/derivoce/reference/buoyancy_frequency.md)
  gives N² between any two depths. A true profile, and the potential
  energy anomaly that needs one, is still assembly work:
  `accessCopernicus()` returns one level per call, so a profile is
  several fetches joined as columns. Doing that inside the functions is
  what remains.
- **Extending the LCR index past 2014.** Tried twice and shelved.
  Monthly Copernicus fields fail for a physical reason: the averaging
  removes the narrow Labrador Current jet and the Grand Banks
  bifurcation the index depends on. Daily fields with OceanParcels clear
  that obstacle and still do not reproduce the published series — and it
  is not the arrival regions, the particle count or the domain, all of
  which were tested and eliminated. What is left is that this counts
  particles entering a region while the paper counts them crossing a
  hydrographic section, and those coordinates are not published.
  [`docs/lcr-extension-experiment.md`](https://camilleross.org/derivoce/docs/lcr-extension-experiment.md)
  records both attempts. The pipeline in
  [`lcr-pipeline/`](https://camilleross.org/derivoce/lcr-pipeline/)
  still runs; it defaults to the 47.374 m level, keys its cached fetches
  by box, and writes `LCR_extended` with every row marked `unvalidated`
  and a JSON record of the parameters and versions beside it.
- **Gulf Stream Index.** NAO, AO, AMO, PDO, LCR, and AMOC are all in
  [datamatch](https://github.com/chross22/datamatch) via
  `attach_climate_index()`. The Gulf Stream Index is harder: it has
  several competing definitions published in papers rather than at a
  stable URL, so it needs a decision about which one.

## Documentation

|  |  |
|----|----|
| [Getting started](https://camilleross.org/derivoce/vignettes/derivoce.Rmd) | a worked example end to end, plus the full reference list |
| [What derivoce computes](https://camilleross.org/derivoce/vignettes/derived-covariates.Rmd) | every quantity, what it means, and why it is computed that way |
| [`docs/methods.md`](https://camilleross.org/derivoce/docs/methods.md) | longer form, with the reasoning behind each quantity |

## References

Every derived quantity that follows a published method carries that
method’s citation. The full list — data sources, software, and the
papers behind each covariate — is at the end of the [getting started
vignette](https://camilleross.org/derivoce/vignettes/derivoce.Rmd). Each
function’s own [`?help`](https://rdrr.io/r/utils/help.html) carries the
references relevant to it, and `as.data.frame(derived_indices())$source`
names the source of every index at runtime.

A scheduled workflow re-checks these each quarter: that every DOI is
still registered, that everything cited in the code or docs appears in
the list, and that nothing in the list is cited nowhere. It opens an
issue rather than trying to fix anything, since choosing the right
replacement reference is a judgement rather than a lookup.

### Citing derivoce

`citation("derivoce")` gives the current form. If a specific covariate
follows a published method, cite that paper too: the list says which,
and each function’s [`?help`](https://rdrr.io/r/utils/help.html) repeats
it.
