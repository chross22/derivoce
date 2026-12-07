# What derivoce computes

This vignette describes every quantity the derivoce package derives. It
gives what each one means and why it is computed the way it is. The
“Getting started” vignette walks through a worked example. This is the
reference behind it.

Nothing here runs when the vignette is built. The code is shown so that
it can be read and copied. A real fetch needs a network connection and
Copernicus credentials.

Functions marked *(experimental)* below involve method choices or tuning
that have not yet been validated against a reference.
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md)
lists them. Each help page says why under “Experimental”. Improvements
are welcome at <https://github.com/chross22/derivoce/issues>.

## What it computes

### Horizontal gradients

[`horizontal_gradient()`](https://camilleross.org/derivoce/reference/horizontal_gradient.md)
gives the magnitude of a covariate’s change with distance. That rate is
what picks out fronts, the convergence zones where plankton aggregate.
The eastward and northward components can be returned as well.

Results are given in **covariate units per kilometre** rather than per
degree. For example, a degree of longitude is about 83 km at 42°N but
111 km at the equator. A per-degree gradient is stretched by latitude
and is not comparable across a study area. The longitude spacing is
recomputed for every grid row.

The unit is a deliberate departure from the `raster::terrain()` call the
original pipeline used for `sst_grad` and `uv_grad` (Ross et al. 2023).
`terrain()` returns a slope *angle*. That is dimensionally meaningless
for a field in °C. This function returns a rate of change with a real
unit instead.

### Vertical gradients

[`vertical_gradient()`](https://camilleross.org/derivoce/reference/vertical_gradient.md)
takes the difference between two temperature columns in each cell. That
difference serves as a stratification index. It is large where a warm
surface layer sits over cold deep water and near zero where the column
is mixed. The default is surface minus bottom. Both of those columns
come from the same Copernicus dataset. The usual case needs no extra
download.

The two columns are arguments rather than fixed values. Any two levels
work. `accessCopernicus()` takes a `depth` and returns one level per
call. A second fetch gives a temperature at whatever depth is chosen.
Where both depths are known,
[`buoyancy_frequency()`](https://camilleross.org/derivoce/reference/buoyancy_frequency.md)
is the better measure. A temperature difference stands in for
stratification only where salinity is uniform. Scotian Shelf inflow is
fresh enough to stratify water barely warmer at the surface.

A `depth` column gives a per-metre rate instead of a total difference.
`datamatch::attach_bathymetry()` supplies that column:

``` r

bathy <- datamatch::fetch_bathymetry(bounding_box = bb)
env   <- datamatch::attach_bathymetry(env, bathy, "DEPTH")
env   <- vertical_gradient(env, depth = "DEPTH")   # degrees C per metre
```

### Temporal gradients, lags, and integrals

- [`temporal_gradient()`](https://camilleross.org/derivoce/reference/temporal_gradient.md)
  gives the rate of change since the previous calendar month, day or
  year, expressed per hour, day, month or year. It describes how fast
  conditions are shifting, as distinct from what they are.
- [`lag_covariate()`](https://camilleross.org/derivoce/reference/lag_covariate.md)
  gives the value *n* calendar units back. Populations respond with a
  delay. A bloom feeds the animals sampled a month later rather than
  those sampled during it. Ross et al. (2023) used a one-month SST lag,
  written `by = "month"` here.
- [`integrate_covariate()`](https://camilleross.org/derivoce/reference/integrate_covariate.md)
  accumulates over preceding steps. A survey samples the food built up
  since the season began rather than the food present at that instant.
  The default `window = "year"` reproduces the `int_chl` of Ross et al.
  (2023), chlorophyll integrated from January and reset each year. A
  numeric window rolls without resetting.
- [`rolling_covariate()`](https://camilleross.org/derivoce/reference/rolling_covariate.md)
  summarises a trailing window rather than accumulating it, as a mean,
  standard deviation, minimum, maximum, sum, median or range. The result
  is a different covariate from the integral rather than a variation on
  it. For example, two places with identical three-month totals can
  differ entirely in whether the total arrived steadily or in one pulse.
  For anything with a threshold response that difference is the signal.
  The window ends at, and includes, the current step. A three-month mean
  at March covers January to March.

Locations are matched by coordinate rather than by row order. Time steps
need not list their points in the same order.

#### Lags count calendar time

`by` says what `n` counts and is required. The options are `"hour"`,
`"day"`, `"month"` and `"year"`. There is no default and no way to count
positions in the series:

``` r

lag_covariate(env, "CHL", n = 3, by = "month")   # CHL_lag3month
lag_covariate(env, "SST", n = 1, by = "year")    # same month, last year
lag_covariate(env, "SST", n = 30, by = "day")    # daily products
```

“Three months ago” is a claim about the organism. “Three steps ago”
would be a claim about how the data was fetched. The two stop agreeing
the moment a month is missing. For example, in a monthly series missing
April a position count would make March the predecessor of May. A
one-month lag would quietly be a two-month one. A calendar lag is
returned as `NA` there instead. There is no default unit because the
right one depends on the data. A daily record and a monthly one differ.
A wrong guess would be silent.

`n` may be a vector. That is what an autoregressive design needs:

``` r

lag_covariate(env, "SST", n = 1:3, by = "year")
# adds SST_lag1year, SST_lag2year, SST_lag3year
```

With `by = "year"` the calendar month is held fixed and only the year
varies. The seasonal cycle drops out and what remains is interannual.

[`rolling_covariate()`](https://camilleross.org/derivoce/reference/rolling_covariate.md)
takes the same `by`, computed on the same month counter. A window and a
lag of the same size agree about what a month is. On a monthly series
missing April, a three-month window at June covers April, May and June
and finds only two of them. `min_obs` decides whether a window that
short is summarised anyway or returned as `NA`.

### Anomalies, extremes, and density

- [`cell_anomaly()`](https://camilleross.org/derivoce/reference/cell_anomaly.md)
  removes each cell’s own mean. What is left is the departure rather
  than the geography. Eight degrees is cold for the southern Gulf of
  Maine and warm for the Scotian Shelf. A model given raw temperature
  has to learn that geography before it can use the difference.
  `standardize = TRUE` divides by the cell’s own variability as well.
  That makes departures comparable across the domain at the cost of the
  magnitude. `detrend = TRUE` also removes the long-term trend, which
  matters in a warming shelf sea. An anomaly that still contains the
  trend largely encodes *which year it is*. It is the cell-wise
  counterpart of
  [`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md).
- [`decompose_covariate()`](https://camilleross.org/derivoce/reference/decompose_covariate.md)
  *(experimental)* splits a series additively into a trend, a repeating
  seasonal cycle and the residual. Each part can then be used or
  inspected on its own. `slope` gives the rate of change per year, one
  number per cell. `slope_se` gives its standard error. That error is a
  lower bound, since it assumes independent residuals. The trend and the
  cycle are fitted **together**. Taken one after the other, each one
  absorbs part of the other. The seasonal term is fitted only where
  there are about two full years of monthly data.
- [`index_series()`](https://camilleross.org/derivoce/reference/index_series.md)
  collapses a broadcast per-step column back to one row per time step.
  The region-scale indices below all compute one value per step and
  repeat it on every row so the object keeps its shape; this pulls the
  series back out for plotting or export. It refuses to collapse a
  column that varies across the grid. Doing so would keep one arbitrary
  cell and discard the map.
- [`marine_heatwave()`](https://camilleross.org/derivoce/reference/marine_heatwave.md)
  *(experimental)* flags periods that are unusually warm for the time of
  year, or unusually cold with `direction = "cold"`, following Hobday et
  al. (2016, 2018). It reports intensity, duration, cumulative intensity
  and the four categories. Whether an animal was there in an ordinary
  summer or a heatwave summer is often more useful than the temperature
  itself. `baseline` fixes the climatology to a span of years. The
  climatology is monthly rather than the published 11-day day-of-year
  window.
  [`?marine_heatwave`](https://camilleross.org/derivoce/reference/marine_heatwave.md)
  lists the departures.
- [`potential_density()`](https://camilleross.org/derivoce/reference/potential_density.md)
  gives sigma-theta from temperature and salinity, by the UNESCO (1983)
  equation of state. Stratification and buoyancy depend on density
  rather than on temperature. The two part company exactly where it
  matters here. For example, Scotian Shelf inflow is cold *and* fresh.
  Those two properties pull density in opposite directions.
- [`buoyancy_frequency()`](https://camilleross.org/derivoce/reference/buoyancy_frequency.md)
  gives N² between two depths. That is the stratification itself, where
  [`vertical_gradient()`](https://camilleross.org/derivoce/reference/vertical_gradient.md)
  only approximates it with a temperature difference. It needs a second
  `accessCopernicus()` call at a deeper `depth`, joined on as columns.
  Both levels must be on the same density convention, either full
  density or sigma-theta. Levels differing by more than 100 kg/m³ are
  refused as a mixed pair. For a bottom level, `depths` takes the name
  of a water-depth column. Each cell then gets its own layer thickness,
  as in `depths = c(0.494, "BOTTOM_DEPTH")`.
- [`eady_growth_rate()`](https://camilleross.org/derivoce/reference/eady_growth_rate.md)
  *(experimental)* says how fast baroclinic instability grows, from the
  vertical shear, the stratification and the Coriolis parameter. It is
  high where a sheared, weakly stratified flow can overturn, such as at
  the shelf-break front and the edges of warm-core rings. It complements
  [`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md).
  [`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md)
  finds the eddies that exist. This finds where conditions favour making
  them. Eady is a person rather than a spelling of “eddy”.

### Fronts, contours, and flow structure

- [`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md)
  *(experimental)* measures how far each point is from the nearest
  front. That distance is usually a better predictor than the local
  gradient. Fronts are found by thresholding the gradient, following
  Belkin and O’Reilly (2009). For example, a station in a smooth patch
  has zero gradient whether the nearest front is 2 km or 200 km away.
  Those are very different places to be. A quantile threshold on its own
  would find fronts in any field. The cutoff is held by default to at
  least 1.5 times the median gradient. A field with no gradient standing
  out from the background then has no fronts and raises a warning.
  `min_gradient` sets that floor.
- [`distance_to_contour()`](https://camilleross.org/derivoce/reference/distance_to_contour.md)
  and
  [`distance_to_isobath()`](https://camilleross.org/derivoce/reference/distance_to_isobath.md)
  measure the distance to where a covariate crosses a value. Plankton
  track the shelf break. “20 km inshore of the 100 m isobath” locates
  that better than “depth = 85 m” does.
- [`ftle()`](https://camilleross.org/derivoce/reference/ftle.md) and
  [`fsle()`](https://camilleross.org/derivoce/reference/fsle.md)
  *(experimental)* compute Lyapunov exponents (Haller 2015; d’Ovidio et
  al. 2004). **Backward** integration, the default, finds *attracting*
  structures, where water converges and material accumulates.
  **Forward** integration finds *repelling* structures, the transport
  barriers. For a depth-resolved version, fetch velocities at a chosen
  depth. Copernicus GLORYS carries `uo` and `vo` on 50 levels.
- [`front_frequency()`](https://camilleross.org/derivoce/reference/front_frequency.md)
  *(experimental)* asks how *reliably* a front sits in a place, rather
  than how far away one was at a single moment. Fronts move. A cell
  frontal in one step of twenty caught a passing filament. A cell
  frontal in fifteen sits on a shelf-break or tidal mixing front. Only
  the second aggregates plankton reliably enough for a predator to learn
  it.
- [`flow_deformation()`](https://camilleross.org/derivoce/reference/flow_deformation.md)
  gives vorticity, divergence, the strain components, the Okubo-Weiss
  parameter and the Rossby number from the velocity gradients. The
  measures are instantaneous and local. The function sits between
  [`eke()`](https://camilleross.org/derivoce/reference/eke.md), which
  needs a series, and the Lyapunov exponents, which need trajectories.
  Separating an eddy interior from the filaments around it costs one
  pass over the field rather than an integration.
- [`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md)
  *(experimental)* goes from a field to objects. The connected cells
  where rotation beats strain are grouped into individual eddies and
  each one is described. A cell then carries not “how eddy-like is the
  flow here” but “this point is inside an eddy, it turns this way, and
  it is this big”. Polarity is the part that earns its keep. Cyclonic
  cores upwell and often concentrate plankton while anticyclonic ones
  downwell. A covariate that only says “eddy” averages the two together
  and can easily find nothing.
- [`distance_to_eddy()`](https://camilleross.org/derivoce/reference/distance_to_eddy.md)
  *(experimental)* completes the `distance_to_*` family. A station 5 km
  outside a rotating core and one 300 km away are different places. An
  inside-or-outside flag scores both of them as zero. `polarity` narrows
  the search to cyclonic or anticyclonic cores.
- [`residence_time()`](https://camilleross.org/derivoce/reference/residence_time.md)
  *(experimental)* releases a particle at every point in a box and
  measures how long it stays. Long residence means a retentive place
  where anything with a life stage measured in weeks can complete it. A
  particle still inside the box at `max_days` is right-censored. A
  companion `<name>_censored` column marks it. Be sure to read the
  censoring note in
  [`?residence_time`](https://camilleross.org/derivoce/reference/residence_time.md)
  before averaging the result.
- [`eke()`](https://camilleross.org/derivoce/reference/eke.md) computes
  eddy kinetic energy. The reference the anomaly is measured against is
  chosen with `reference`, as the record mean, a monthly climatology or
  a rolling window. That choice decides what counts as an eddy rather
  than as mean flow.
- [`current_speed()`](https://camilleross.org/derivoce/reference/current_speed.md)
  gives speed from u and v, the `uv` of Ross et al. (2023). Their
  `uv_grad` is the spatial derivative of that speed field. It is
  [`current_speed()`](https://camilleross.org/derivoce/reference/current_speed.md)
  followed by
  [`horizontal_gradient()`](https://camilleross.org/derivoce/reference/horizontal_gradient.md)
  on the result. Differentiating `u` and `v` separately and combining
  them afterwards gives a different quantity.
- [`distance_to_shore()`](https://camilleross.org/derivoce/reference/distance_to_shore.md)
  gives kilometres to the nearest coast, from [Natural
  Earth](https://www.naturalearthdata.com/). The coastline is static.
  The distance is computed once per location and shared across time
  steps. It is a broad proxy for several things at once. Depth,
  terrestrial input, tidal mixing and larval retention all covary with
  it. That makes it useful as a covariate and poor as an explanation.
  Data in a projected CRS are transformed to EPSG:4326 for the
  calculation. The distances match the same points in longitude and
  latitude. The returned object keeps its own CRS. Distances are
  great-circle on a sphere (`sf` through `s2`), within about 0.5% of the
  ellipsoidal distance. They are unsigned. A point on land is given a
  positive distance to the coast just as a point at sea is.

### FTLE or FSLE?

The two ask inverse questions. **F**inite-**T**ime **L**yapunov
**E**xponents fix the integration time and measure how far parcels
separate. **F**inite-**S**ize **L**yapunov **E**xponents fix a
separation and measure how long it takes to reach.

``` r

env <- ftle(env, integration_days = 14)   # "how much separation in 14 days?"
env <- fsle(env, final_separation = 50)   # "how long to separate by 50 km?"
```

Prefer **FSLE** when the *spatial* scale is what matters, or when the
domain spans very different flow speeds. One fixed integration time
resolves fine structure where the flow is fast and coarse structure
where it is slow. The ridge intensity then ends up partly encoding
current speed rather than frontal activity. FSLE asks the same question
everywhere.

Prefer **FTLE** when the *timescale* is what matters and can be named,
such as a retention time, a cohort’s accumulation window, or the time
since a bloom. FSLE has nowhere to put that number.

Two caveats outweigh the choice between them. Monthly fields have
already averaged away the eddies that make sharp structures. Plankton
are also not passive surface tracers.
[`docs/methods.md`](https://github.com/chross22/derivoce/blob/master/docs/methods.md)
covers both.

### Regional indices

Most functions here return a value for every grid cell. The four
functions
[`derived_indices()`](https://camilleross.org/derivoce/reference/derived_indices.md)
lists describe a whole region instead. Three of them return one number
per month, broadcast to every row, so that they behave like a climate
index. They answer “how much water came in this month” rather than “what
was it like here”. The fourth,
[`water_mass_fraction()`](https://camilleross.org/derivoce/reference/water_mass_fraction.md),
is a regional index by subject rather than by shape. It returns a
fraction for every cell.

Two currents feed the Gulf of Maine. They carry very different water:

![Two doorways into the Gulf of Maine](water-mass-origins.png)

Two doorways into the Gulf of Maine

Cold, fresh, nutrient-poor water rounds Cape Sable from the Scotian
Shelf. Warm, salty, nutrient-rich water comes in deep through the
Northeast Channel. The two take turns. Which one is dominant changes
what the Gulf is like that season. They are two indices rather than one.

``` r

env <- scotian_shelf_inflow(env)       # m^2/s, positive = into the Gulf
env <- northeast_channel_inflow(env)
```

#### Three ways to measure the same inflow

Three different questions can be asked about Scotian Shelf water
arriving. The literature asks all three. They are not interchangeable:

| Question | Function | Needs | Follows |
|----|----|----|----|
| How much water crossed this line? | [`scotian_shelf_inflow()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow.md) *(experimental)* | `UO`, `VO` | Feng et al. 2016; Wang et al. 2022 |
| How much of the water here came from there? | [`water_mass_fraction()`](https://camilleross.org/derivoce/reference/water_mass_fraction.md) *(experimental)* | `SST`, `SSS` | Townsend et al. 2015 |
| Did the water here get fresher? | [`eastern_gom_salinity()`](https://camilleross.org/derivoce/reference/eastern_gom_salinity.md) *(experimental)* | `SSS` | Grodsky et al. 2025 |

The first measures the flow itself and is the only one that gives a
direction. The second measures what is present rather than what moved.
That is what matters for nutrients. It also works on data with no
currents in it. The third is the simplest and the least specific. It
reports that conditions changed rather than that water moved. Freshening
could equally be rain or runoff.

Where more than one is used, a disagreement between them is informative.
For example, strong inflow with no freshening means the water that
arrived was not unusually fresh. That is a real finding about the
Scotian Shelf that year.

``` r

env <- water_mass_fraction(env, endmembers = list(
  LSW = c(temperature = 6,  salinity = 34.4),
  WSW = c(temperature = 12, salinity = 35.4)
), residual = TRUE)

env <- eastern_gom_salinity(env)
```

[`derived_indices()`](https://camilleross.org/derivoce/reference/derived_indices.md)
lists all of them with their sources. `derived_indices(markdown = TRUE)`
returns a table for pasting elsewhere.

#### Using your own line or box

The named indices have fixed geometry. An index named after a place is
defined by that place. For anywhere else, the general versions take
their geometry as arguments:

``` r

env <- section_transport(env, from = c(-66.5, 43.3), to = c(-65.6, 42.6))
env <- box_anomaly(env, "SSS", box = list(xmin = -68, xmax = -66,
                                          ymin = 43, ymax = 44.5))
```

[`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md)
takes each cell’s anomaly against its own reference and then averages
over the box. A cell missing from one month changes which anomalies are
averaged rather than the level of the mean. A month in which fewer than
`min_coverage` of the box’s cells have a value, half of them by default,
is returned as `NA`.

#### Before you use these

**They flip sign in summer.** Both sections are positive through winter
and negative from June to September. That is the real surface
circulation rather than a bug. Be sure to treat them as winter indices.

**The numbers are not comparable to published transports.** These
integrate one surface layer along a line, where a mooring array
integrates the full depth of the section. The figures differ by orders
of magnitude. Read these as “more or less than usual” rather than as a
flux.

**The Northeast Channel changed after 2000.** Gulf Stream warm-core
rings drive slope water in. Ring formation nearly doubled around that
time (Silver et al. 2023). A record spanning 2000 covers two different
regimes. Be sure to check any long-term relationship on each side of it
separately.

**Check the residual on
[`water_mass_fraction()`](https://camilleross.org/derivoce/reference/water_mass_fraction.md).**
A fraction is always returned, even for water that is not a mixture of
the two endmembers at all. The function warns when any cell’s fraction
was clamped to 0 or 1, and when any cell lies farther from the mixing
line than the endmembers are from each other. `residual = TRUE` gives
that distance per cell. The endmember values above are illustrative
rather than taken from a cited characterisation. Named values
(`temperature`, `salinity`, or the column names) are read by name in
either order.

The section endpoints were chosen here by testing them against GLORYS
currents rather than taken from any paper. The choice was made
in-sample. The lines were selected on 2010 and 2008–2012 with net inflow
among the criteria and are judged on the same years. The index’s mostly
positive winters there are partly a consequence of the selection. No
out-of-sample or endpoint-sensitivity test exists yet.
[`docs/methods.md`](https://github.com/chross22/derivoce/blob/master/docs/methods.md#how-the-named-sections-were-placed)
shows how.
[`docs/section-placement-diagnostics.R`](https://github.com/chross22/derivoce/blob/master/docs/section-placement-diagnostics.R)
re-runs the test on your own data.

#### A note on “Follows”

“Follows” means that the idea was implemented here, not that the
published series is reproduced. Each function computes from whatever
data is given to it. The numbers will differ from the paper’s. Be sure
to cite the paper for the concept and describe your own inputs. Sources
are also available as `as.data.frame(derived_indices())$source`. All
work cited anywhere here is listed under
[References](https://camilleross.org/derivoce/articles/derivoce.html#references)
in the “Getting started” vignette.

### Describing the result for an archive

The other functions here add covariates. These describe them. That is a
different job and a harder one to do afterwards. A derived covariate’s
meaning lives in how it was computed rather than in what was measured.
For example, `SST_grad` is degrees per kilometre by central differences
on a longitude-latitude lattice with an `NA` outer ring. Nothing in the
column name or the numbers says so. By the time a dataset reaches an
archive, the person writing the metadata is often not the person who ran
the code.

[`eml_attributes()`](https://camilleross.org/derivoce/reference/eml_attributes.md)
emits what this package knows as the attribute table [Ecological
Metadata Language](https://eml.ecoinformatics.org/) expects, in the
shape `EML::set_attributes()` consumes, with
[`eml_col_classes()`](https://camilleross.org/derivoce/reference/eml_col_classes.md)
for the vector that goes alongside it:

``` r

attributes <- eml_attributes(env)
EML::set_attributes(attributes, col_classes = eml_col_classes(env))
```

The derivoce package does not depend on the `EML` package and writes no
XML. The table is handed over and the work stops there.

Units are where these functions earn their keep and where they
deliberately refuse to help. A derived unit is built from its source.
For example, a gradient of temperature is °C/km while a gradient of
chlorophyll is mg/m³/km. The source has to be known first. Everything
`datamatch` serves is already known, including the seafloor terrain and
the climate indices. A workflow built on those needs no `units`
argument. `SST_grad` comes back as `celsiusPerKilometer` unprompted.
Anything else is named explicitly. The same argument overrides a
default:

``` r

eml_attributes(env, units = c(TEMP_INSITU = "celsius"))
```

Anything still unresolved comes back as `NA` rather than as a guess. A
dataset archived with confidently wrong units is worse than one with a
visible hole. The hole gets filled. The wrong number gets believed.
Columns this package did not create are described as such for the same
reason.

EML also validates units against a fixed dictionary of 195 entries.
Several quantities here are outside it. Vorticity, strain and
`eady_growth_per_s` are per second, Okubo–Weiss and N² are per second
squared, and the Lyapunov exponents and `eady_growth` are per day. A
document using an undeclared unit does not validate. It fails at
submission rather than at authoring:

``` r

eml_custom_units(attributes)   # only the non-standard units actually used
```

## Warnings you may see

### Mostly NA from FTLE or FSLE

This is the most common surprise. It is not a failure. Both functions
follow parcels through the velocity field. A parcel that reaches the
edge of the data has no velocity left to follow. Its cell is returned as
`NA`.

The cost of this is a margin of roughly **speed × integration time**
around the domain. For example, at a shelf speed of 0.15 m/s the default
14 days is about 180 km. That removes a third of a 500 km box and all of
a 1° one:

``` r

ftle(env, integration_days = 14)
#> Warning: ftle() returned no values at all: every point is NA.
#>   A 14-day integration at this field's median speed (0.2 m/s) carries a
#>   parcel about 250 km, and the domain is 82 by 110 km. 507 of 507 particles
#>   left the velocity field or ran aground before the window was up, and 0 ran
#>   past the start of the record.
#>   Shorten integration_days, or fetch a larger bounding box...
```

A particle that reaches land is lost in the same way. Any land cell
among the four its velocity is interpolated from stops it. It cannot
cross a coastline. The warning also counts particles whose window ran
past the start or the end of the record. Where those are the majority,
the fix is a longer series rather than a larger box. A record of a
single time step gives `NA` everywhere. One field is never held steady.

Be sure to **fetch a bounding box larger than your study area**, by
about that margin. Backward integration loses the upstream edge and
forward integration loses the downstream one.

FSLE can also return nothing for a second reason. Parcels may stay in
the domain and never separate by `final_separation`. Its warning tells
the two cases apart. They need opposite fixes. Parcels lost to the edge
want a shorter `max_days`. Parcels that never separated want a longer
one.

The warning only fires when almost everything is `NA`. Losing a margin
is normal.

### A derivative that cannot carry information

`vars = NULL` means *every* covariate column. datamatch now attaches
columns that are not covariates to differentiate. A derivative that
cannot say anything raises a warning naming the column:

``` r

lag_covariate(env, "DEPTH", by = "month")
#> Warning: Static covariate(s) in a temporal operation: DEPTH.
#>   These hold the same value at each location in every time step, so a lag
#>   reproduces the column, a temporal gradient is zero, and an integral is a
#>   running multiple of it...
```

Two degeneracies, each checked only against the operation it actually
breaks:

|  | Temporal ([`lag_covariate()`](https://camilleross.org/derivoce/reference/lag_covariate.md), [`temporal_gradient()`](https://camilleross.org/derivoce/reference/temporal_gradient.md), [`integrate_covariate()`](https://camilleross.org/derivoce/reference/integrate_covariate.md)) | Spatial ([`horizontal_gradient()`](https://camilleross.org/derivoce/reference/horizontal_gradient.md), [`distance_to_contour()`](https://camilleross.org/derivoce/reference/distance_to_contour.md)) |
|----|----|----|
| **Static**: `DEPTH`, `SLOPE`, `ASPECT`, `TPI` | warns | fine, this is how you get slope |
| **Spatially uniform**: `NAO`, `AO`, `AMO`, `PDO`, `LCR`, `AMOC` | fine, a lagged index is real | warns |

The test looks at the data rather than at a list of known names. A
variable that happens to be constant in a particular extract is caught
too.

**Non-numeric columns are an error instead.** Nothing can be computed
from them at all. `fill_satellite_gaps()` adds a `<var>_source` factor.
Naming that column explicitly fails, while `vars = NULL` skips it
silently.

These warnings are a safety net rather than a substitute for naming your
variables once the object carries more than a plain access-function
fetch.

## Resampled and gap-filled input

The datamatch package can put two products on one grid with
`upscale_grid()` and `downscale_grid()`, or change the time step with
`upscale_time()` and `downscale_time()`. Resampled output keeps the
regular lattice and the `YEAR`, `MONTH` and `DAY` stamping. Everything
here runs on it. Two directions change what a derivative means:

- **A spatial gradient of a downscaled variable measures the source
  grid.** Rendering a 0.25° field at 4 km adds cells without adding
  information. The gradient is then the step between the original coarse
  cells divided by the new smaller spacing. Be sure to derive on the
  native grid and upscale the *result* instead.
- **[`temporal_gradient()`](https://camilleross.org/derivoce/reference/temporal_gradient.md)
  on time-interpolated data measures the interpolant.**
  `downscale_time(method = "linear")` puts a constant slope between
  source steps. That slope is what is returned.

Aggregating to a coarser grid is the safer direction. Every value in the
result summarises values that were actually measured. Note too that
`min_coverage` interacts with
[`integrate_covariate()`](https://camilleross.org/derivoce/reference/integrate_covariate.md).
A partial period returned as `NA` is a missing step in the running
total. With its own default `min_coverage = 1`, the total is then `NA`
until its window is complete again. For `window = "year"` that means
until the next January, rather than a sum that counts the gap as a low
value. A lower `min_coverage` on
[`integrate_covariate()`](https://camilleross.org/derivoce/reference/integrate_covariate.md)
fills the gap with the location’s mean over the window instead.

For gap-filled satellite data, satellite and model chlorophyll differ in
mean and variance. A gradient across a seam partly measures the change
of source. `rescale = TRUE` reduces the size of the step. `<var>_source`
says where the seams are. Leaving gaps unfilled costs the other way. A
central difference needs both neighbours. Every cloud hole erases a ring
around itself.
