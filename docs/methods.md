# How each derived covariate is computed, and why

This is the reasoning behind the numbers: what each quantity means, how it is
calculated, which choices were deliberate, and where the results differ from the
older pipeline they replace. The function documentation says *what*; this says
*why*.

<details>
<summary><b>Contents</b></summary>

- [Context](#context)
- [The data shape](#the-data-shape)
  - [Column names come from the catalog](#column-names-come-from-the-catalog)
  - [Not every column is a covariate](#not-every-column-is-a-covariate)
  - [Why this is a warning and not a narrower default](#why-this-is-a-warning-and-not-a-narrower-default)
  - [Non-numeric columns are an error instead](#non-numeric-columns-are-an-error-instead)
- [Stable and experimental functions](#stable-and-experimental-functions)
- [Horizontal gradients](#horizontal-gradients)
  - [The unit question, which is the whole design](#the-unit-question-which-is-the-whole-design)
  - [Why this is not `raster::terrain()`](#why-this-is-not-rasterterrain)
- [Vertical gradients](#vertical-gradients)
- [Temporal gradients](#temporal-gradients)
- [Lags](#lags)
- [Time integration](#time-integration)
- [Rolling summaries](#rolling-summaries)
- [Anomalies against a cell's own history](#anomalies-against-a-cells-own-history)
- [Trend, seasonal cycle, and what is left](#trend-seasonal-cycle-and-what-is-left)
- [Pulling an index back out as a series](#pulling-an-index-back-out-as-a-series)
- [Marine heatwaves](#marine-heatwaves)
- [Seawater density](#seawater-density)
- [Distance to fronts and contours](#distance-to-fronts-and-contours)
  - [What counts as a front](#what-counts-as-a-front)
  - [Contours and isobaths](#contours-and-isobaths)
- [How often a place is frontal](#how-often-a-place-is-frontal)
- [FTLE](#ftle)
  - [Details that matter](#details-that-matter)
  - [On monthly data](#on-monthly-data)
- [FSLE, and when to prefer it over FTLE](#fsle-and-when-to-prefer-it-over-ftle)
  - [Why the difference matters ecologically](#why-the-difference-matters-ecologically)
  - [Two caveats that outweigh the choice](#two-caveats-that-outweigh-the-choice)
  - [Implementation notes](#implementation-notes)
- [The domain is smaller than it looks](#the-domain-is-smaller-than-it-looks)
- [How the named sections were placed](#how-the-named-sections-were-placed)
  - [Two diagnostics](#two-diagnostics)
  - [What the first placement showed](#what-the-first-placement-showed)
  - [How the replacements were found](#how-the-replacements-were-found)
  - [The bathymetric cross-check](#the-bathymetric-cross-check)
  - [After, on the window it was fitted to](#after-on-the-window-it-was-fitted-to)
  - [The seasonal re-check, which found the fit was too narrow](#the-seasonal-re-check-which-found-the-fit-was-too-narrow)
  - [A limit no placement can fix](#a-limit-no-placement-can-fix)
  - [The transport reverses in summer, and that is the signal](#the-transport-reverses-in-summer-and-that-is-the-signal)
  - [The sign convention, checked rather than assumed](#the-sign-convention-checked-rather-than-assumed)
  - [What this does not settle](#what-this-does-not-settle)
- [Region-scale indices](#region-scale-indices)
  - [Three ways of measuring one thing](#three-ways-of-measuring-one-thing)
  - [Why the endmembers have no default](#why-the-endmembers-have-no-default)
- [Eddy kinetic energy](#eddy-kinetic-energy)
- [Velocity gradient diagnostics](#velocity-gradient-diagnostics)
- [Eddies as objects](#eddies-as-objects)
- [Stratification and baroclinic instability](#stratification-and-baroclinic-instability)
- [Residence time](#residence-time)
- [Requirements on the input, and what is rejected](#requirements-on-the-input-and-what-is-rejected)
  - [Resampled input passes the check, and that is the problem](#resampled-input-passes-the-check-and-that-is-the-problem)
- [Describing the output as EML](#describing-the-output-as-eml)
- [How this is tested](#how-this-is-tested)
- [Since resolved elsewhere](#since-resolved-elsewhere)
- [Not yet implemented](#not-yet-implemented)
- [FTLE at depth](#ftle-at-depth)

</details>

## Context

The pipeline these covariates feed —
[`taupatch`](https://github.com/chross22/taupatch), rebuilt from Ross et al.
(2023) — models high-abundance zooplankton patches from environmental
conditions. The environmental variables Copernicus serves directly (temperature,
salinity, currents, chlorophyll) describe *what conditions are*. The derived
quantities here describe *how conditions are arranged and how they are changing*,
which is often what actually concentrates plankton:

- A **front** — a sharp horizontal gradient — is a convergence zone where
  buoyant particles and weak swimmers accumulate. The temperature itself may be
  unremarkable on both sides; the *change* is what matters.
- **Stratification** — a vertical gradient — determines whether the surface layer
  is isolated from deep water, which controls both nutrient supply and where
  animals can stay.
- **Accumulated** food matters more than instantaneous food, because a copepod
  sampled in June grew on the spring bloom.
- **Lagged** conditions matter because population responses take time.

## The data shape

Everything takes and returns the output shape of
[`datamatch::accessCopernicus()`](https://github.com/chross22/datamatch): an `sf`
POINT object with one row per (grid point, time step), a column per covariate,
and `YEAR`/`MONTH`/`DAY` columns.

Keeping input and output shapes identical is what lets the functions compose:

```r
env |> horizontal_gradient("SST") |> lag_covariate("SST", by = "month")
```

Internally, spatial operations need a grid, so each time step is rasterized,
operated on, and sampled back to the points (`per_time_step()` in `R/grid.R`).
Temporal operations work directly on the point table, matching locations by
coordinate.

### Column names come from the catalog

`accessCopernicus()` returns columns under the names that were requested, so a fetch
of `vars = c("SST", "BOTT")` yields columns `SST` and `BOTT` rather than the
Copernicus codes `thetao` and `bottomT`. Every default column name here is a
[`variable_dictionary()`](https://github.com/chross22/datamatch) name — `SST`
and `BOTT` for `vertical_gradient()`, `UO`/`VO` for `eke()`, `current_speed()`,
`ftle()`, and `fsle()`, `DEPTH` for `distance_to_isobath()`.

That is a convenience, not an assumption: raw Copernicus codes still work at the
fetch, and every function takes the column names as arguments. The defaults
simply match what a dictionary fetch produces, so the common case needs no
arguments.

### Not every column is a covariate

"Covariate" here means everything that is not `YEAR`/`MONTH`/`DAY` or the
geometry — that is what `vars = NULL` expands to, via the internal
`covariate_columns()`, and `datamatch::covariate_columns()` reports the same set
if you want to see it. That set is now wider than it was when these functions
were written, because `datamatch` attaches three other kinds of column:

| Source | Columns | What they break | Response |
|---|---|---|---|
| `attach_bathymetry()` | `DEPTH`, `SLOPE`, `ASPECT`, `TPI` | static — no temporal derivative, no meaningful integral | warning |
| `attach_climate_index()` | `NAO`, `AO`, `AMO`, `PDO`, `LCR`, `AMOC` | no spatial dimension — horizontal gradient is identically zero | warning |
| `fill_satellite_gaps()` | `<var>_source` | a factor, not a measurement | error, or skipped |

The `vars = NULL` default — "all covariates" — dates from when the input was a
plain Copernicus fetch and every column was a gridded time-varying field. It is
still right for that case and wrong for an enriched object.

### Why this is a warning and not a narrower default

The tempting fix is to teach `vars = NULL` to skip these columns. It does not
work, because whether a column belongs depends on the *operation*, not on the
column. `DEPTH` is a perfectly sensible thing to take a horizontal gradient of —
that is slope, a genuinely useful predictor — and a meaningless thing to lag.
`NAO` is the mirror image: lagging it is real, and its horizontal gradient is
zero by construction. Any rule that silently dropped columns would be right for
one function and wrong for the other, and wrong *invisibly*: a covariate quietly
absent from the output is much harder to notice than one that is present and
useless.

So `resolve_vars()` takes the operation as an argument and warns, rather than
choosing for the caller:

| | `kind = "temporal"` | `kind = "spatial"` |
|---|---|---|
| static — constant through time at each location | warns | fine |
| spatially uniform — constant across the grid within each step | fine | warns |

Both are the same test, `constant_within()`, differing only in what they group
by: location for one, time step for the other. That is why the check is on the
data rather than on a list of known column names — nothing here needs to know
that `TPI` came from bathymetry, only that it does not change. A covariate that
happens to be constant in a particular extract is caught on the same footing.

Comparison is exact, so a nearly-flat field never trips it; only a genuinely
constant one does. A column that is entirely `NA` returns `FALSE` rather than
`TRUE` — it has a more obvious problem than this one, and reporting it here
would bury that. A single-time-step object skips the temporal check entirely,
since every column is trivially constant through time and the operation is
already all-`NA`.

Two functions are wrappers — `temporal_gradient()` delegates to
`lag_covariate()`, `distance_to_front()` to `horizontal_gradient()` — and pass
`kind = "any"` so the inner call issues exactly one warning per user-facing call.

### Non-numeric columns are an error instead

`fill_satellite_gaps()` adds a `<var>_source` factor. Unlike the degenerate
cases, there is no well-defined computation to warn about: a factor cannot be
differentiated or summed at all. Naming one explicitly is therefore an error.

`vars = NULL` skips them silently, which is the asymmetry worth justifying: a
caller who never mentioned `CHL_source` did not intend it, and erroring over a
column they did not ask for would make the `NULL` default unusable on every
gap-filled object. Explicit request, explicit failure; implicit sweep, implicit
skip.

---

## Stable and experimental functions

The exported functions are divided into two classes by how far their method is
settled.

**Stable.** The quantity is a textbook one, computed by a textbook formula, and
is checked against a case with a known answer: central-difference gradients,
calendar lags and windows, time integrals, cell and box anomalies, potential
density (UNESCO 1983), buoyancy frequency, current speed, eddy kinetic energy,
the velocity gradient diagnostics, distance to a contour or the coast, and the
index and EML helpers.

**Experimental.** The method involves choices or tuning that have not been
validated against a published result or a reference implementation, or it has
an open limitation in `docs/audit.md`. `experimental_functions()` returns the
list:

| Function | Reason | Audit item |
|---|---|---|
| `ftle()` | Fixed-step trajectories through gridded velocity; net contraction reported as zero; checked against an analytic strain field only | 2, 34, 50 to 52 |
| `fsle()` | Shares `ftle()`'s fixed-step trajectories; the crossing time is interpolated within a step on the assumption of exponential growth; checked against an analytic strain field only | 20 (corrected) |
| `residence_time()` | Exit is detected once per step, so a residence time is resolved only to `step_hours`; checked against analytic crossing times in a steady current only. Censored values are flagged in `<name>_censored` | 21 (corrected) |
| `detect_eddies()`, `distance_to_eddy()` | Patch labelling and radius are the package's own construction, checked against synthetic Gaussian vortices rather than an eddy atlas. Polarity is taken by hemisphere | 23 (corrected) |
| `front_frequency()`, `distance_to_front()` | Plain gradient threshold without the contextual filtering of Belkin and O'Reilly (2009); the default contrast floor (`min_gradient`, 1.5 times the median gradient) is a heuristic set on synthetic fields, not calibrated against an observed front climatology | 22 (corrected) |
| `marine_heatwave()` | Monthly step-function climatology and threshold rather than the smoothed 11-day day-of-year window; no minimum baseline length; gaps not interpolated; not checked against the reference implementation (heatwaveR) | 10 (corrected), 11 (documented) |
| `decompose_covariate()` | Fixed monthly seasonal step function and polynomial trend; `slope_se` assumes independent residuals and so understates trend uncertainty in autocorrelated data; not validated against STL | 13, 14 (corrected) |
| `eady_growth_rate()` | Bulk shear and stratification across one layer between two levels; the quasi-geostrophic formula is not checked against a resolved instability calculation on this shelf | 16, 35 (corrected) |
| `water_mass_fraction()` | Two-endmember mixing line with normalised axes is the package's own construction, not checked against a published decomposition; the example endmembers are illustrative, not from a cited characterisation | 17 (names and warnings corrected) |
| `section_transport()` | Missing points filled by scaling the observed flow | 1 |
| `scotian_shelf_inflow()`, `northeast_channel_inflow()` and their `*_section()` | Endpoints selected in-sample: the Cape Sable line on GLORYS January to April 2010 and re-checked over 2008 to 2012, the Northeast Channel line on 2008 to 2012, with net inflow among the criteria; no out-of-sample test or endpoint-jitter sensitivity band | 9 |
| `eastern_gom_salinity()`, `eastern_gom_box()` | Box approximates Grodsky et al. (2025); not checked against their series | Section 3 |

The class is stated in three places: under "Experimental" in each help page,
with the reason; as a separate group in the reference index; and at run time,
where the first call of each experimental function in a session prints one
message of class `derivoce_experimental`. The message is not repeated for an
experimental function called inside another, so `scotian_shelf_inflow()` gives
one note, not one for it and one for `section_transport()`.
`options(derivoce.quiet_experimental = TRUE)` silences it.

A message was chosen over a warning because nothing has gone wrong in the call:
a warning would be caught by code that treats warnings as failures and would
teach users to ignore warnings. Once per session keeps the note from repeating
in a loop.

A function moves to stable when its open audit items are closed and it has been
checked against an independent result. Contributions toward that are
welcome: a validation, a fix for a listed limitation, or a case that gives the
wrong answer, as an issue or pull request at
<https://github.com/chross22/derivoce/issues>.

---

## Horizontal gradients

**What:** the magnitude of a covariate's rate of change with horizontal distance,
`|∇C|`, in covariate units per kilometre.

**How:** central differences on the covariate's own grid.

```
∂C/∂x ≈ (C[i+1,j] - C[i-1,j]) / 2Δx
∂C/∂y ≈ (C[i,j+1] - C[i,j-1]) / 2Δy
|∇C|  = sqrt((∂C/∂x)² + (∂C/∂y)²)
```

Central differences rather than one-sided ones because they are second-order
accurate — the leading error term cancels — for the same computational cost. The
price is that the grid boundary has no value, since one neighbour is missing.
Those cells come back `NA` rather than being filled by a one-sided estimate,
because a boundary value computed by a different formula is not comparable to the
interior ones. The same holds beside land or any missing cell: a cell is `NA`
only when one of the four neighbours its central differences use is missing, or
its own value is. A missing diagonal neighbour, which the differences do not
use, no longer removes a cell; it previously did, widening the `NA` band along
coasts.

### The unit question, which is the whole design

The naive implementation leaves Δx and Δy in **degrees**. That is wrong in a way
that is easy to miss, because the output still looks like a sensible field.

A degree of latitude is about 111.32 km everywhere. A degree of *longitude* is
111.32 km at the equator and shrinks as `cos(latitude)`:

| Latitude | km per degree longitude |
|---|---|
| 0° | 111.3 |
| 35° | 91.2 |
| 42° | 82.7 |
| 45° | 78.7 |

Across taupatch's study area (35°N–45°N) that is a 16% spread. A gradient left in
per-degree units is therefore stretched by latitude: the same physical front
registers as a *weaker* east-west gradient in the north than in the south, purely
as an artifact. A model would learn that artifact as if it were a latitudinal
gradient in front strength.

So the spacing is converted to distance before dividing:

```
Δx(metres) = Δx(degrees) × 111320 × cos(latitude)
Δy(metres) = Δy(degrees) × 111320
```

`cos(latitude)` is evaluated **per grid row**, not once for the whole grid. Using
a single central latitude would leave a residual error across the domain —
roughly 30% at 45° for a wide grid.

`cell_size()` handles projected rasters too: if the CRS is already in linear
units, the resolution is used directly with no conversion.

The 111320 m figure is the length of a degree on a sphere of the WGS84
equatorial radius, 2π × 6378137 / 360. It is 0.11% longer than on a sphere of the
mean radius (111195 m); this document previously called it the mean-radius
value. Against the ellipsoid it is within 0.7% of the meridional degree at any
latitude (110574 m at the equator to 111694 m at the poles), and at 43°N about
0.2% long north-south and 0.2% short east-west. That is far below the error in
the underlying model fields and is not corrected. The same constant is used by
the Lagrangian and transport code, so distances agree across the package.

### Why this is not `raster::terrain()`

The older pipeline computed `sst_grad` and `uv_grad` with `raster::terrain(sst)`.
That function is built for **elevation** models. It assumes the cell values are a
length in the same units as the coordinates and returns a **slope angle**:

```
slope = atan(sqrt((∂z/∂x)² + (∂z/∂y)²))
```

For a temperature field this is dimensionally meaningless — it takes the
arctangent of a quantity in °C per degree-of-longitude, which is not an angle and
not anything else. It also saturates: `atan` compresses everything above a
moderate gradient toward π/2, so genuinely sharp fronts become indistinguishable
from moderate ones.

In practice the old values were probably still *useful*, because `atan` is
monotonic — a bigger gradient still gave a bigger number, so the random forest
could use it as a front detector. But the values were not a rate of change, were
not comparable across latitudes, and could not be interpreted or compared to
anything published in physical units.

**This means derived gradients here are not numerically comparable to the ones in
Ross et al. (2023).** Lags and integrals are; gradients are not. If bit-level
reproduction of the published model is ever needed, that would require adding a
`method = "terrain"` option rather than reinterpreting the current output.

---

## Vertical gradients

**What:** surface temperature minus bottom temperature in each cell — a
stratification index. Large where a warm surface layer sits over cold deep water;
near zero where tide and wind have mixed the column through.

**How:** a column-wise difference, `SST - BOTT`.

There is no depth-profile interpolation here, and deliberately so. Copernicus
serves `thetao` (surface) and `bottomT` (sea floor) as two separate variables in
the *same* physics dataset — `SST` and `BOTT` in the catalog — so both arrive in
a single fetch and the difference is already the quantity of interest.

This is worth stating because the obvious alternative is still not available in
one call. `accessCopernicus()` assigns its output column names **positionally**
(`c("x", "y", vars, "YEAR", "MONTH", "DAY")`), so it can only handle one raster
layer per requested variable. A `depth` range spanning several model levels
returns more layers than that, and datamatch now checks the count and stops:

```
Expected 1 variable column(s) but the download returned 3. This usually means
the depth range spans several model levels; request a single level, or one
variable at a time.
```

That is the change worth knowing: the failure mode used to include *silently
mislabelled columns*, where a caller could get a temperature field named as a
salinity one. It is now a refusal with a diagnosis. A true `dT/dz` from
intermediate levels still needs one fetch per level, stacked afterwards; the
surface-to-bottom difference sidesteps that entirely.

**Which is the default, not the limit.** `vertical_gradient()` takes the two
columns as arguments, so once two levels have been fetched and joined it will
difference those instead — nothing about it is tied to `SST` and `BOTT`. And
once the two depths are known rather than "the surface and whatever the sea
floor is here", [buoyancy frequency](#stratification-and-baroclinic-instability)
is the better quantity: a temperature difference stands in for stratification
only where salinity is uniform, and on this shelf it is not.

With a `depth` column supplied, the difference is divided by depth to give a
per-metre rate rather than a total difference. That column now has an obvious
source — `datamatch::fetch_bathymetry()` and `attach_bathymetry()` return
`DEPTH` from NOAA ETOPO, on whatever grid the environmental data is on:

```r
bathy <- datamatch::fetch_bathymetry(bounding_box = bb)
env   <- datamatch::attach_bathymetry(env, bathy, "DEPTH")
env   <- vertical_gradient(env, depth = "DEPTH")
```

ETOPO depth and the Copernicus model's own bathymetry are not the same number —
the model has its own discretised sea floor, and `bottomT` is the temperature at
*that* depth, not at ETOPO's. Over most of a shelf the difference is small
relative to the stratification signal, but the rate is a ratio of two sources
rather than one, which matters most where they disagree most: steep slopes and
canyon walls, where a coarse model level and a finer terrain grid can differ by
tens of metres.

Depths of zero or less become `NA` rather than `Inf` or a sign flip — a cell on
land or at the waterline has no meaningful stratification rate.
`attach_bathymetry()` already masks land to `NA`, so the two agree.

---

## Temporal gradients

**What:** the rate of change at a fixed location between consecutive time steps.
A water mass warming quickly is a different habitat from one sitting at the same
temperature.

**How:** `(C[t] - C[t-1]) / Δt`, where `t-1` is the step stamped exactly one
calendar `by` earlier (built on `lag_covariate()`), so a gap gives `NA`.

`Δt` depends on `per`, which defaults to `by`:

- `per = by` — exactly one calendar unit, `Δt = 1`. A monthly gradient is
  change per month with no calendar arithmetic at all.
- between months and years — counted in whole months, not days. A step one
  month back is exactly 1/12 of a year whatever the month's length, so
  `by = "month", per = "year"` multiplies the monthly change by exactly 12, and
  `by = "year", per = "month"` divides the yearly change by 12. Counting days
  instead made a steady change of +1 per month read anywhere from 11.78 to 13.04
  per year, depending on the month.
- any other pair — divides the actual elapsed days between the two steps by the
  length of the `per` unit: 1/24 for an hour, 1 for a day, 30.4375 for a month
  (the mean Gregorian month), 365.25 for a year. Month lengths vary from 28 to
  31 days, an 11% spread, so `per = "day"` on a monthly gradient differs from a
  constant divisor by more than rounding.

The first time step has no predecessor and is `NA`.

---

## Lags

**What:** a covariate's value `n` time steps earlier at the same location.

**How:** for each step, find the step `n` back and match points by coordinate.

**Matching by coordinate, not by row order,** is the important detail. It would
be simpler to assume both steps list their grid points in the same sequence, and
that assumption usually holds — until a fetch is reordered, a step is missing
points, or two products are joined. When it breaks, the failure is silent: every
row gets *a* value, just the wrong cell's. So `location_key()` builds a rounded
coordinate string and matches on that. Rounding (6 decimal places, ~0.1 m)
absorbs float noise from coordinates written and re-read at different precisions.

The first `n` steps have no predecessor and are `NA`.

`n = 1` reproduces the `lag_sst` of Ross et al. (2023) exactly, which was a
one-month lag of sea surface temperature. On a gapless monthly series `n = 1` and
`n = 1, by = "month"` agree; where a month is missing they do not, and the
calendar form is the faithful one.

---

## Time integration

**What:** a covariate accumulated over preceding time steps at each location. The
food a survey encounters is the food built up since the season began, not the
instantaneous concentration.

**How:** sum over the contributing steps, with `window` controlling which those
are:

- `"year"` (default) — every step so far in the same calendar year, reset at the
  year boundary. This reproduces the older pipeline's `int_chl`, which summed
  chlorophyll from January.
- `"all"` — every step from the start of the record, never resetting.
- a single whole number of at least 1 — a rolling total over that many trailing
  steps, crossing year boundaries. A fractional window (`2.5`), a vector of
  several numbers, or a number below 1 is an error: a fractional window gave
  fractional step indices and a total over a number of steps nobody asked for.

The year reset is not arbitrary. It encodes the assumption that the biological
year restarts — that January's productivity is the beginning of a new growing
season rather than a continuation of December's. That is defensible in the Gulf
of Maine, where the spring bloom is the dominant annual event, and it is what the
published model did. A rolling window makes no such assumption, which is why it
is available.

**Missing values are counted, not treated as zero.** If a location is absent from
a contributing step, adding zero would understate the total while looking like a
real number: a cell missing January to May read 6 in June against 21 elsewhere,
which looks like a poor year rather than a gap. Each contributing step is
therefore counted per location, and the coverage of the window is the fraction
of its steps with a value. `min_coverage` (default 1) sets the coverage
required:

- below `min_coverage` the result is `NA`. With the default, a location missing
  any step of its window is `NA` until the window is complete again: for
  `window = "year"`, until the next January.
- at or above it, the total is the mean of the values present times the number
  of steps in the window, so a lowered `min_coverage` fills a gap with the
  location's own mean rather than with zero.
- a location with no value in any contributing step is `NA` whatever
  `min_coverage` is.

The window is made of the record's own time steps. A record that starts in June
integrates `window = "year"` from June, and a step missing from the whole record
is in no window, so neither is reported as missing coverage.

---

## Rolling summaries

**What:** a summary of each location's trailing window — mean, standard
deviation, minimum, maximum, sum, median or range.

**Why it is not the integral.** `integrate_covariate()` accumulates a total.
This describes the distribution the total came from, and the two answer
different questions. A mean and a standard deviation over the same window carry
information their sum does not: two places with identical three-month totals can
differ entirely in whether that arrived steadily or in one pulse, and for
anything with a threshold response that difference is the signal.

**The window is trailing and inclusive.** A three-month mean at March covers
January, February and March. Ending the window before the current step would be
defensible for a strictly predictive covariate, but it is not what "the last
three months" means, and it would make the one-step window empty.

**Calendar time only**, exactly as in `lag_covariate()`, and computed on the
same month counter so a window and a lag of the same size agree about what a
month is. Counting positions in the record was removed, because a gap makes it
wrong silently: on a monthly series missing April, a three-*step* window at June
would cover March, May and June, while a three-*month* window covers April, May
and June and finds only
two of them. Which is right depends on whether the question is about the ocean
or about the record.

Windows with `by = "hour"` or `by = "day"` are measured in whole hours, as
`lag_covariate()` counts them, so on a sub-daily record a window of `n` hours
holds exactly `n` hourly steps. An earlier version measured them in fractional
days; `n / 24` is not exact in floating point, and the window edge then took in
one extra, earlier step on about a third of an hourly record's steps.

**Partial windows.** Early steps have less history than the window asks for, and
a location can be absent from some of the steps inside it. `min_obs` sets how
many values a window must actually contain before it is summarised. The default
of 1 is permissive, so the first steps get a summary of a short window rather
than nothing; raising it is right when a mean of two values would be read as a
mean of twelve.

---

## Anomalies against a cell's own history

**What:** each value minus the mean of that same grid cell, optionally divided
by that cell's standard deviation.

**Why per cell.** `box_anomaly()` averages each cell's anomaly over a region
into one number per time step, which behaves like a climate index (see
[Region-scale indices](#region-scale-indices)). This keeps the map and removes the
spatial pattern of the *mean* instead. That is what makes a covariate usable
across a domain with a strong background gradient: 8 °C is cold for the southern
Gulf of Maine and warm for the Scotian Shelf, and a model handed raw temperature
must first learn the geography before the departure from it becomes available.
An anomaly hands over the departure directly.

**Standardising** divides by the cell's own variability, so a departure is
expressed in units of how unusual it is rather than how large. That makes places
comparable — a 1 °C anomaly is unremarkable on the shelf and extreme in the deep
basin — which is what a single coefficient applied across a domain requires. It
also discards the magnitude, so it is the wrong choice when the question is how
much warmer rather than how unusual.

**Why it needs several years, and why that is a warning.** With
`reference = "climatology"` the mean is taken within calendar month, so a cell's
January is compared with its other Januaries. Given one year there is exactly
one January per cell, the mean of one value is that value, and **every anomaly
is identically zero**. Nothing errors: the result is a column of zeroes, which
is a perfectly plausible-looking covariate that carries no information at all.
That is the failure mode worth catching, so it warns and names the way out —
`reference = "record"`, which compares each cell against its whole-series mean
and needs only that the record be longer than one step.

The check counts **values, not rows**, and is made per covariate. A cell whose
second year is all `NA` has two rows per month but one value, so its anomalies
are exactly zero; it is counted as having one value. The warning fires if
**any** cell-month (or cell, under `"record"`) has a single value, and states
how many of how many do, so one thin cell is reported even when every other is
well covered. Groups with no values at all, such as land cells, return `NA` and
are not counted. With `detrend = TRUE` the same failure arises inside the fit: a
calendar month seen once has a seasonal term of its own that absorbs it
exactly, and that case warns too.

Two values per group are also warned of. Their mean lies halfway between them,
so each anomaly is plus or minus half their difference: a two-year record
compares its two years with each other, not with a typical state.

With `detrend = TRUE` a cell needs at least three values, so that a line leaves
a residual. A cell with one or two values has a detrended anomaly of `NA`, where
a line through two points used to give exactly zero, and the function warns
with the number of such cells. The seasonal term needs about two full years of
monthly data (see the next section); without it the anomaly is detrended but
keeps the seasonal cycle, and the function warns.

---

## Trend, seasonal cycle, and what is left

**What:** each cell's series split into a long-term trend, a repeating seasonal
cycle, and the residual, additively so that
`value = mean + trend + seasonal + residual`.

**Why separate them.** The parts answer different questions and are easy to
confuse. In a warming shelf sea, a temperature anomaly that still contains the
trend largely encodes *which year it is*: a model given it will fit the trend
and appear to have learned something about temperature. The residual is the part
that says whether this month was warm **for its year and season**, which is
usually the ecological question. The trend itself is the more interesting
covariate when the question is about change rather than about conditions, and
`slope` reports it as a rate per year, one number per cell.

**Both are fitted at once, and this was not the first implementation.** The
obvious approach is sequential — remove the trend, then take the seasonal cycle
from what remains — and it is wrong in both orders.

Removing the trend first lets the seasonal cycle leak into it. The trend is
fitted against *elapsed days*, which is deliberate, since it is what makes a gap
in the record leave a gap in the trend rather than compressing it. But calendar
months are of unequal length, so a twelve-month cycle sampled on the first of
each month is not orthogonal to a straight line in days. Testing this on a
series containing nothing but a seasonal cycle produced a spurious trend with a
standard deviation of 0.27 on an amplitude of 5 — around five percent of the
signal, invented from nothing.

Removing the seasonal cycle first fails the other way whenever the record does
not contain whole years. A series starting in July and warming throughout gives
the later months more warm years than the earlier ones, and the "cycle" acquires
a step that is really the trend.

Fitting a single model with both a polynomial in time and a factor for calendar
month estimates each conditional on the other, and neither failure occurs. The
cost is that the seasonal term needs enough observations to afford a parameter
per calendar month.

**How much data each part needs.** A trend of degree `d` is fitted only to a
cell with at least `d + 2` values, one more than the trend has parameters, so
that a residual degree of freedom remains. A cell with fewer is `NA` throughout,
with a warning, rather than a line through two points with a residual of exactly
zero. The seasonal term is fitted only when, after it, at least as many residual
degrees of freedom remain as it has parameters (one per calendar month present,
less one). With twelve months and a straight line that is two full years. A
seasonal term fitted on one or two residual degrees of freedom passes almost
exactly through the data and leaves the slope to chase noise: on pure noise the
per-cell slopes ranged from −0.14 to +0.80 °C per year. Where the term cannot be
afforded it is reported as zero, whatever it would have explained stays in the
residual, and the function warns.

**A calendar month with no values in a cell** has no seasonal term to estimate.
Its rows are `NA` for `seasonal` and `residual`; `trend` is still defined there,
being a function of time alone. Such a month previously stopped the fit.

**`slope_se`** is the standard error of `slope`, per year, from the same
least-squares fit. It shows a slope from three years as less certain than one
from thirty, which `slope` alone does not. It assumes independent residuals.
Monthly ocean anomalies are usually autocorrelated, which makes the standard
error too small, so it is a lower bound on the uncertainty. Like `slope`, it is
defined only for `degree = 1`.

**What it does not do.** The seasonal term repeats by construction, so it cannot
represent a seasonal cycle that is itself changing, which is exactly what a
warming sea may be doing. The method has not been validated against an
established decomposition such as STL. A linear trend fitted to a short record can also
absorb genuine low-frequency variability: a decade of a multidecadal oscillation
looks like a trend. The residual is a departure from a fitted line, not from a
known baseline.

---

## Pulling an index back out as a series

**What:** the inverse of broadcasting. The region-scale indices compute one
value per time step and repeat it on every row so the object keeps its shape and
can carry on down a pipe; this collapses such a column back to one row per step.

**Why the shape is broadcast in the first place** is that a covariate has to
line up with the observations to be modelled. That is right for modelling and
wrong for almost everything else: plotting a 22-year monthly index from a
broadcast column means plotting each value a few thousand times, and writing one
out means exporting a file mostly made of repetition.

**Why it refuses a map.** A column that varies within a time step is a map, not
an index. Collapsing it would return one arbitrary cell's value — whichever came
first — and the result would look entirely plausible while having silently
discarded the spatial pattern. That is the kind of quiet wrongness this package
tries not to produce, so it is an error rather than an implicit mean. Taking a
mean over a region is a real operation with a real choice in it, and
`box_anomaly()` is that operation with the region named.

With no columns specified, the constant-within-step columns are detected using
the same `constant_within()` test the input checks use, so an object passed
through several index functions gives all of them back at once.

---

## Marine heatwaves

**What:** periods when a cell was unusually warm, or unusually cold, for the
time of year, after Hobday et al. (2016) with the categories of Hobday et al.
(2018).

**The threshold is a percentile of the cell's own seasonal climatology,** not a
fixed temperature. A fixed temperature would flag the whole southern half of any
domain and nothing in the north.

**A percentile threshold always has exceedances.** About a tenth of steps sit
above the 90th percentile by construction. That is not a defect and it is the
reason an event is a *run* rather than a single step: `min_steps` is where the
definition lives, not a detail. Hobday et al. use five consecutive **days**, and
this works in time steps because `accessCopernicus()` serves monthly as readily as
daily — five consecutive months is a far rarer and larger thing than five
consecutive days, so the defaults are permissive and the choice is left to the
caller rather than fixed at a number that means something different on each
cadence.

**Intensity is measured from the climatology, not from the threshold.** Two
cells whose thresholds differ can then be compared: the number says how far
conditions departed from normal, rather than how far past a cell-specific line
they went. `cumulative` is the sum of `intensity` over the event, so it has the
sign of `intensity` and is negative for a cold spell.

**Category is a property of the event.** Following Hobday et al. (2018), the
event's peak is the step of largest excess over the climatology, and the
category is that excess in multiples of the threshold's margin over the
climatology at the same step. The category is repeated on every row of the
event, so a step on an event's shoulder carries the category of the peak.

**Minimum duration first, then joining.** As in Hobday et al. (2016), runs of
exceeding steps shorter than `min_steps` are discarded first, and only then are
the surviving runs joined across interruptions of up to `max_gap` steps, the
steps between included. Two short runs never make an event together. With the
order reversed, flags `T T F T T` and `min_steps = 5, max_gap = 2` made a
five-step event from two runs of two.

**What counts as consecutive.** Runs are counted in **calendar time**, not in
positions in the data. The record's step is read from the time columns as the
smallest spacing between its steps: in hours on a sub-daily record, in days on a
daily one, and in months otherwise (matched on year and month alone, so monthly
means stamped on varying days still follow one another). Two steps are
consecutive only when one falls exactly one record step after the other, by the
same calendar arithmetic as `lag_covariate()`.

A missing step therefore splits an event, whether one cell lacks it or the whole
record does: nothing shows the cell stayed warm through a step with no value.
The pieces either side are separate events, and `min_steps` is applied to each
piece. `max_gap` bridges only interruptions in the values, never a missing
step. Duration is always a span of consecutive steps in time.

Two earlier behaviours are corrected by this. A step missing from the whole
record was not in the sequence, so the steps either side were treated as
adjacent and an event ran straight through it. A step missing from one cell
discarded the whole run containing it, rather than splitting it.

**A thin threshold warns.** A percentile over three values is the largest of
the three. The warning counts the values present in each cell-month, not its
rows, and fires on the thinnest cell-month that has any, stating how many fall
short. A cell whose later years are all `NA` is therefore caught even when its
neighbours are well covered.

**The baseline.** By default the climatology and threshold are computed from
the whole series, so a warming trend within it raises the threshold and later
events are measured against a warmer baseline: events are relative to the
period as a whole. That is not the fixed-baseline definition used for detecting
long-term change. `baseline = c(first, last)` computes the climatology and
threshold from those years only, inclusive, and applies them to every step, as
Hobday et al. recommend. The thin-threshold warning then counts values in the
baseline years only. A baseline with no values in the record is an error.

**Departures from Hobday et al.** The event rule, the category at the event's
peak and a fixed baseline follow the published definition. The following do
not:

| Element | Hobday et al. (2016) | `marine_heatwave()` |
|---|---|---|
| Climatology and threshold | Each day of the year pooled with 5 days either side (11-day window) across the baseline, smoothed with a 31-day moving average | One value per cell and calendar month, a step function through the year |
| Baseline length | At least 30 years | Not enforced; a short record warns only when the percentile rests on too few values |
| Duration unit | Days | The record's own time step |
| Gaps in the series | Short gaps interpolated first | A missing step ends the event |

On daily data the threshold therefore jumps at month boundaries, and a day near
the end of a month is judged against the whole month's values. The function has
not been checked against the reference implementation (heatwaveR).

---

## Seawater density

**What:** potential density, conventionally as sigma-theta, from the UNESCO
(1983) one-atmosphere equation of state.

**Why not temperature.** Density is what stratification, mixing and buoyancy
depend on, and temperature is a poor stand-in wherever salinity varies. The Gulf
of Maine is exactly such a place: Scotian Shelf inflow arrives cold *and* fresh,
and the two pull density in opposite directions, so a cold anomaly may be either
denser or lighter than the water it displaces depending on how fresh it is. A
model given temperature alone cannot resolve that, and one given temperature and
salinity as separate covariates has to learn a non-linear combination of them
that the equation of state already knows.

**Potential, not in-situ.** Copernicus `thetao` is a potential temperature, so
applying the one-atmosphere formula to it gives potential density directly. That
is the right quantity for comparing water masses and deciding what floats over
what, and it deliberately ignores pressure, so it is not in-situ density and
should not be used where the compressibility of deep water matters.

**Range and units.** The polynomial is fitted over roughly −2 to 40 °C and 0 to
42 PSU, and outside that it still returns a number that is an extrapolation of a
fit rather than a density. Salinity given as a mass fraction rather than PSU
sits *inside* that range, so the range check cannot see it, and it would return
a plausible freshwater density near 1000 kg/m³ instead of about 1027. A column
entirely below 1 PSU is therefore flagged separately.

The implementation is checked against the published one-atmosphere check values,
which it reproduces to within 5 × 10⁻⁶ kg/m³, and against the shape of the
polynomial — fresh water is densest near 4 °C, and at 35 PSU that maximum has
been pushed below the freezing point so density falls monotonically with
temperature.

---

## Distance to fronts and contours

**What:** how far each point is from the nearest front, or from a named contour
such as an isobath.

**Why not just use the gradient:** the local gradient is a blunt predictor of
frontal influence. A station in the middle of a smooth patch has a gradient of
zero whether the nearest front is 2 km away or 200 km away, and those are very
different places to be — plankton accumulate *near* fronts, not only exactly on
them. Distance separates the two cases; the gradient cannot.

**How:** threshold the gradient to identify frontal cells (gradient at or above
the cutoff), then run a distance transform (`terra::distance()`) from every cell
to the nearest frontal one. A fixed `threshold` is in units of the covariate per
`per`: 0.05 with SST in °C and the default `per = "km"` is 0.05 °C per km, and
the same front with `per = "m"` is `threshold = 5e-5`.

Cells with no gradient are `NA` in the result, not given a distance. These are
the outermost ring, where the central difference has no neighbours, and any cell
where the covariate is missing, which over a masked product is land.
`terra::distance()` fills every `NA` cell, so the gradient's mask is applied to
its output; without that, a distance from land would read as a measurement.
`distance_to_eddy()` treats cells where there was nothing to judge the same way.

### What counts as a front

`scope` decides what the quantile threshold is taken over, and the two answers
answer different questions:

- **`"record"`** (default) — one threshold across the whole series, so "front"
  means the same physical sharpness every month. A weakly stratified winter may
  then contain *no* fronts. That is a real result, and suppressing it would be
  the error.
- **`"step"`** — a separate threshold per time step, so every month with any
  gradient contrast has fronts. Right when the question is where this month's
  sharpest features are; wrong when the question is whether this month has
  sharp features at all.

**A quantile alone always finds fronts,** even in a field that has none: on a
field of uniform gradient it called about 9% of cells frontal. The quantile
cutoff is therefore raised to a floor, `min_gradient`:

| `min_gradient` | Floor on the cutoff |
|---|---|
| `NULL` (default) | 1.5 times the median gradient over the same scope (record or step), when the cutoff comes from `quantile`; no floor with a fixed `threshold` |
| a number | that absolute gradient, in the units of `threshold` (the covariate per `per`); with `threshold`, the larger of the two applies |
| `0` | none: the plain quantile rule |

On a smooth ramp the 90th percentile of the gradient is within a few percent of
the median, so no cell reaches the default floor. No cell is then frontal, the
affected steps are `NA` in `distance_to_front()` and count as not frontal in
`front_frequency()`, and the function warns, naming the number of steps. A
smooth random field with no front has a 90th percentile about 1.8 times its
median (a Rayleigh-distributed magnitude), and a field with real fronts a
heavier tail still, so the default leaves their result unchanged. The factor
1.5 was chosen on these synthetic cases and has not been calibrated against an
observed front climatology. A gradient of exactly zero is never frontal,
whatever the cutoff. Both functions use the same cutoffs, so a cell frontal in
one is frontal in the other.

A time step with no front gives `NA`, not `0`. Reporting zero would assert "you
are standing on a front", the opposite of the truth.

### Contours and isobaths

`distance_to_contour()` measures to where a covariate crosses a value —
`distance_to_isobath()` is the depth case. Position relative to a contour is
frequently the better predictor: plankton track the shelf break, and "20 km
inshore of the 100 m isobath" locates that far better than "depth = 85 m".

A contour almost never falls exactly on a cell centre, so it is located by
**marching squares** on the lattice of cell centres. Along every edge between
two neighbouring centres on opposite sides of the level, the crossing is placed
by linear interpolation; within each square of four centres the crossings are
joined into a segment. A square crossed on all four edges (a saddle) is
resolved by the mean of its four corners. Squares with a missing corner
contribute no segment, since the field is not known across them, but their
crossed edges still contribute crossing points.

Distances are great-circle, from each point's own position to the nearest point
on that line (`sf::st_distance()`), not to the nearest cell it passes through.
An earlier version marked whole cells either side of the crossing, with a 3×3
focal range of the above/below indicator, and measured cell to cell; that put
the contour up to half a cell too close.

Centres whose value equals the level exactly are included as points. That is
what locates a level equal to the field's minimum or maximum: no edge crosses it
there, but the extreme cells lie on it. A level outside the field's range in a
time step gives `NA` for that step. A point where the covariate itself is `NA`
still gets a distance, since the contour's position is known even where the
field is not.

---

## How often a place is frontal

**What:** the fraction of time steps in which a cell's own gradient was sharp
enough to count as a front.

**Why distance is not enough.** Fronts move. A cell frontal in one step of
twenty happened to catch a passing filament; a cell frontal in fifteen sits on a
persistent feature — a shelf-break front, a tidal mixing front, the edge of a
plume — and those are the ones that aggregate plankton reliably enough for a
predator to learn them. An instantaneous distance cannot tell the two apart, and
neither can averaging distance over time, because a cell can be close to a
*different* transient front in every step and score well throughout.

**The threshold choice matters more here than for distance.** With
`scope = "record"` a single cutoff applies throughout, so frequency reflects both
how often a front is present and whether this part of the domain is
gradient-rich at all. With `scope = "step"` each step is cut at its own quantile,
so about a fixed fraction of cells is frontal in every step that has gradient
contrast (see the contrast floor above) and frequency becomes purely a
statement about location. The second is usually what persistence is
meant to mean.

**An undefined gradient leaves the denominator.** The outermost ring of cells
has no central difference, and a missing value has none either. Neither is
evidence that no front was present, so those steps are excluded from the count
rather than scored as zero — which would drag the frequency of every edge cell
towards nothing.

---

## FTLE

**What:** the Finite-Time Lyapunov Exponent — how fast two initially neighbouring
water parcels separate, in units of 1/day. Ridges mark Lagrangian coherent
structures: the lines that organise surface transport.

**Direction is the substantive choice**, which is why it is an argument:

- **Backward** (default) integrates into the past, so ridges are *attracting*
  structures — where water arriving from different origins converges. This is
  where buoyant particles and weak swimmers pile up, so it is usually the
  direction of interest for aggregation.
- **Forward** integrates into the future, so ridges are *repelling* structures —
  barriers that neighbouring parcels straddle and are pulled apart by.

**How:**

1. Seed particles on the covariate grid at each time step.
2. Advect them with fourth-order Runge-Kutta through the time-varying velocity
   field, bilinear in space and linear in time between bracketing fields. Land
   and the edge of the data are barriers: the velocity is `NA` wherever any of
   the four cells it is interpolated from is land (`NA` velocity), and outside
   the hull of cell centres.
3. Differentiate the resulting flow map by central differences to get the
   deformation gradient `F`.
4. Form the Cauchy-Green strain tensor `C = FᵀF` and take its largest eigenvalue.
5. `σ = ln(√λ_max) / |T|`.

The 2×2 eigenvalue is closed-form, so there is no per-cell `eigen()` call.

### Details that matter

**Velocities are converted from m/s to degrees per day at every evaluation
point**, with the longitude conversion scaled by `cos(latitude)` — the same
meridian-convergence issue as for gradients, but here it affects the trajectory
itself, not just the reported unit.

This has a consequence worth stating, because it looks like a bug: **a constant
velocity in m/s does not give zero FTLE.** Meridians converge poleward, so a
parcel at 43°N sweeps through more longitude per second than one at 42°N. That
differential is genuine shear. Across 42–43°N it is about 1.6%, giving an FTLE
around 6×10⁻⁴/day — orders of magnitude below real fronts (0.01–0.1/day), but not
zero. Only a motionless field gives exactly zero.

**Positions are converted to metres on an equirectangular plane about the grid
centre** before differentiating, so the strain tensor is computed in one
consistent metric rather than mixing degrees of longitude and latitude, which have
different physical lengths.

**λ < 1 is clamped to 1, so FTLE is never negative.** λ_max < 1 means a
neighbourhood was compressed in every direction over the window, which a
divergence-free flow cannot do but a surface flow with convergence can. It is a
real result, but not an exponential separation rate, and `ln` of it would be
negative. It is reported as 0. A value of zero therefore means "no net
separation" and covers both no deformation and net contraction. Where
convergence itself is the question, `flow_deformation()` gives the divergence
directly. This is stated under "Values of zero" in `?ftle`.

**Particles that run past the ends of the record are lost.** Time steps within
`integration_days` of the end of the series (the start, for a backward run) return
`NA`, as do FSLE and residence-time steps whose parcels need flow the record does
not have. Earlier versions held the first or last field steady instead, which
returned finite values that were steady-flow results rather than the record's own,
and no warning could separate them from real ones. A particle that answers before
the record ends (leaves the box, or separates to the target) still has its answer.

A record of a **single time step** is not held steady either. One field has no
time extent, so every time but its own instant is outside the record, and every
step of `ftle()`, `fsle()` and `residence_time()` is `NA`. The `ftle()` warning
names this case.

**Land is a barrier.** `terra::extract(method = "bilinear")` interpolates from
whichever of the four surrounding cells are not `NA`, so at the centre of a land
cell it returned the full velocity of the water beside it, and a particle sailed
through a one-cell wall of land. A 0/1 land layer (1 where either velocity
component is `NA`) is now interpolated alongside the velocity; wherever it is
above zero, part of the interpolation weight sits on land, and the velocity
there is `NA`. The particle has run aground and is lost. The raster also extends
half a cell beyond the outermost cell centres, where only one row of cells is
available; positions in that margin have no velocity either. The same sampler
serves `ftle()`, `fsle()` and `residence_time()`.

### On monthly data

Monthly-mean velocity fields have already averaged away the eddies that generate
the sharpest structures. FTLE from monthly means is a real diagnostic of the mean
circulation, but it is not the same quantity as FTLE from daily fields, and its
ridges are correspondingly smoother. Prefer a `P1D` product where the choice
exists.

`integration_days` sets the scale of structure resolved: too short and no
separation has accumulated; too long and ridges blur as particles wander far from
where they started. Days to a few weeks is the usual mesoscale range.

---

## FSLE, and when to prefer it over FTLE

Both find the same objects — Lagrangian coherent structures — but they ask
inverse questions:

| | FTLE | FSLE |
|---|---|---|
| You fix | the integration time `T` | the separation `δ_f` |
| It reports | how far parcels separated | how long separation took |
| Formula | `ln(√λ_max)/T` | `ln(δ_f/δ_0)/τ` |
| Natural when | the *timescale* is meaningful | the *spatial scale* is |
| Across energy regimes | confounded with flow speed | comparable |
| Cost | fixed and bounded | variable; parcels may never reach `δ_f` |
| Record needed | `T` | potentially much longer |

### Why the difference matters ecologically

**FSLE is scale-selective; FTLE is not.** `δ_f` targets structures at a chosen
spatial scale, and organisms respond at particular scales — a predator's search
radius, a patch, a survey's resolution. FTLE with fixed `T` returns whatever
scale the local flow happens to produce in that time.

**FSLE is comparable across a heterogeneous domain, and a shelf is
heterogeneous.** An energetic shelf-break current and a sluggish interior, mapped
with one fixed `T`, give crisp ridges in the fast region and washed-out structure
in the slow one. Ridge intensity then partly encodes background current speed
rather than frontal activity, and a model fed that covariate cannot tell the two
apart. FSLE asks the same question everywhere, so the answer means the same thing
everywhere.

**FTLE's fixed window is an advantage when the timescale is known.** If the
relevant duration can be named — a retention time, the window over which a cohort
accumulates, time since a bloom — FTLE with `T` set to it answers exactly that
question. FSLE has nowhere to put that knowledge.

### Two caveats that outweigh the choice

**Monthly fields undercut both.** A `P1M` product has already averaged away the
mesoscale eddies that generate sharp LCS. Either diagnostic computed from monthly
means describes the *mean circulation*, not the transient structures usually
associated with aggregation. Moving to a `P1D` product matters more than the
choice between them.

**Plankton are not passive surface tracers.** *C. finmarchicus* CV overwinter at
depth and ascend seasonally, and most copepods migrate vertically each day.
Surface FTLE/FSLE describes surface transport, which is most defensible for
surface-associated stages and seasons. Computing at the depth the modelled stage
actually occupies is the more faithful approach, and is possible — Copernicus
GLORYS carries `uo`/`vo` on 50 levels.

### Implementation notes

Each seed is advected together with two companions offset east and north by
`δ_0`, and the separation of each pair is checked after every step; `τ` is the
first time either reaches `δ_f`.

**The crossing is placed within the step.** `δ_f` is generally crossed partway
through a step. `τ` is placed by linear interpolation of `ln δ` between the two
checks that bracket the crossing, which is exact for exponential growth.
Counting the whole step instead biased `τ` high and the exponent low, by up to
one step in `τ`: about 3% at 9 days and 25% at 1 day with the default 6-hour
step.

**`δ_0` defaults to the smaller of the two cell dimensions**, so both companions
start within one grid cell. At 42.5°N a 0.1° grid gives 8.2 km east-west and
11.1 km north-south, so longitude sets it.

**Parcels that never reach `δ_f` within `max_days` return `NA`, not `max_days`.**
The question has no answer for them, and substituting the cap would report a slow
separation rate where there was none — inventing weak structure everywhere the
flow is quiet.

**Converged parcels stop being advected.** Without that, every parcel integrates
for the full `max_days` even after its answer is known, which dominates runtime:
in a real field most pairs separate early and the long tail is a small minority.
Parcels that drift off the grid or run aground lose their velocity and are
retired unanswered.

**`step_hours` must be no longer than `max_days`.** A single Runge-Kutta step
longer than the give-up time would overshoot it, so the combination is an
error.

---

## The domain is smaller than it looks

Both diagnostics follow parcels through the velocity field, and a parcel that
reaches the edge of the data has no velocity to follow. It is retired, and its
cell returns `NA`. So the usable area is never the area fetched: it is the area
fetched minus a margin of roughly **speed × integration time**, on the upstream
edge for backward integration and the downstream edge for forward.

That margin is larger than it sounds. A shelf speed of 0.15 m/s over the default
14 days is about 180 km. On a 500 km box that is a third of the field. On a 1°
box it is the whole thing, and the result is uniformly `NA`.

The NAs are individually correct, and the arithmetic is easy to verify: in a
uniform westward flow the boundary of the `NA` region sits exactly
`speed × integration_days` from the upstream edge. What was wrong was returning
an empty column in silence, which is indistinguishable from a broken function.

So `ftle()` counts two failures separately: particles that left the velocity
field or ran aground, and particles whose window ran past the start or end of
the record. The second were previously counted as leaving the domain, which
pointed at the wrong fix; when they are the majority the warning advises a
longer series rather than a larger box. `fsle()` likewise counts pairs lost to
the edge or to land, pairs that ran past the end of the record, and pairs that
stayed inside but never reached `final_separation`.

**The warning is given when fewer than half the points have a value.** It
states the usable fraction and the rule applied, then those counts along with
the median speed, the reach over the window, and the size of the box. Losing a
margin to the domain edge is normal; on a grid of ordinary size that margin is
well under half. Below half, the result describes a minority of the domain. The
threshold was previously 90% `NA`. `residence_time()` applies the same rule to
particles still inside the box when the record ends: it warns, with their
number and share, once they are half or more of those released.

**The two FSLE causes want opposite fixes**, which is why they are not merged.
Parcels lost to the edge need a *shorter* `max_days`, so they finish before
leaving. Parcels that never separated need a *longer* one, or a smaller
`final_separation`, or a daily product with eddies still in it. A single message
covering both would have to advise both directions at once, which is no advice.

The threshold is half rather than lower because losing a margin is the normal
condition, not an error, and a warning on every ordinary call is one the reader
learns to skip.

---

## How the named sections were placed

`scotian_shelf_inflow()` and `northeast_channel_inflow()` have fixed endpoints,
so those endpoints are part of the definition rather than a detail. This is how
they were arrived at, and how anyone can check them again.

The short version: the first pair were placed by reading a map, and measuring
them against real velocities showed one of them was measuring the wrong thing.

### Two diagnostics

A section is well placed when the current crosses it rather than running along
it, and when the section spans the current rather than cutting through it. Those
give one number each.

**Capture fraction** is `|mean flow · n̂|` over `|mean flow|`, where `n̂` is the
section normal. It is 1 when the flow is exactly perpendicular to the section
and 0 when the flow runs parallel. A low value means most of the water is
sliding past rather than through, and the transport is a small residual of a
much larger flow.

**Endpoint ratio** is the larger of the two endpoint normal velocities over the
peak along the section. Near zero means the flow has died away by the time the
section ends, so the section spans it. Large means the current continues past
the endpoint and the transport is truncated at an arbitrary place.

Both matter, and they fail differently. A section can be perfectly perpendicular
and still too short.

### What the first placement showed

Measured against GLORYS monthly surface velocities for January–April 2010:

| | Cape Sable | Northeast Channel |
|---|---|---|
| Flow vs. normal | 50° | 75° |
| Capture fraction | 0.65 | **0.27** |
| Endpoint normal velocity | −0.071 / +0.011 m/s | +0.030 / −0.031 m/s |

The Northeast Channel section was the serious one. At 75° it ran nearly *along*
the channel axis, so barely a quarter of the flow passed through it. Its normal
velocity profile was positive for the first 40 km and negative for the last 28,
which means the reported transport was the difference between two opposing
flows — a quantity acutely sensitive to exactly where the endpoints sit, and not
a robust index of anything.

Cape Sable was better but truncating. Its largest normal velocity anywhere on
the section was at the very first sample, −0.071 m/s, so the inshore end sat in
outflow that had not died away.

### How the replacements were found

A search over candidate centres, orientations, and lengths, scoring each on
`capture − 0.5 × endpoint_ratio` and requiring net transport to be positive into
the Gulf in every month. Scoring used all four months rather than one, so the
result is not fitted to January's circulation.

Candidates that left the water at any sample point were rejected outright, since
a section running onto land integrates over a gap.

The script is [`docs/section-placement-diagnostics.R`](section-placement-diagnostics.R),
and it needs only a GLORYS `uo`/`vo` extract to re-run.

### The bathymetric cross-check

A flow-derived answer alone would be overfitting: the best section for one
season's currents is not necessarily the right physical section. So the
Northeast Channel result was checked against ETOPO depth, which is what defines
that channel in the first place.

Along the line chosen on January–April 2010, at about 66.4°W, depth ran roughly
**120 m → 250 m → 80 m**: it started on the Browns Bank side, crossed the deep
channel, and ended on Georges Bank. That is a crossing. The original line stayed
inside the deep water for its whole length, which is the geometric signature of
running along a channel rather than across it. The 2010 line was itself replaced
after the seasonal re-check below; the current line runs 60 m on the Browns
Bank side, 250 m in the channel and 73 m on Georges Bank.

### After, on the window it was fitted to

| | Cape Sable | Northeast Channel |
|---|---|---|
| Flow vs. normal | 50° → **9°** | 75° → **21°** |
| Capture fraction | 0.65 → **0.99** | 0.27 → **0.93** |
| Endpoint normal velocity | → −0.012 / +0.020 m/s | → +0.002 / −0.002 m/s |

Those numbers are from January–April 2010, the same four months the search
scored on, and they are too good. See the next section.

### The seasonal re-check, which found the fit was too narrow

Four months sounded like enough to avoid fitting one month's circulation. It was
not, because all four came from the same year. Re-scoring on **60 months**
(2008–2012) told a different story:

| | fitted window (2010) | five winters | five summers |
|---|---|---|---|
| Cape Sable capture | 0.99 | 0.75 | 0.65 |
| Northeast Channel capture | 0.93 | **0.59** | 0.80 |

The Channel section had been tuned to a single winter and lost a third of its
capture on the others. So the search was re-run over all 60 months, scoring
`capture − 0.5·sd(capture) − 0.5·endpoint`, which rewards a section that works
consistently rather than one that peaks somewhere.

**The Northeast Channel section moved.** The replacement is better on every
measure:

| | before | after |
|---|---|---|
| Capture, five winters | 0.59 | **0.84** |
| Capture, all 60 months | 0.67 | **0.80** |
| Endpoint ratio | 0.45 | **0.36** |
| Winter transport | +456 | **+1,688** m²/s |
| Winters with positive transport | 70% | **80%** |

Depth along it runs 60, 126, 222, 253, 253, 201, 82, 81, 73 m: bank, channel,
bank, so it is still a crossing and not merely a better-scoring line.

**The Cape Sable section did not move**, and the reason is worth recording. The
60-month search found an orientation scoring higher on capture, 0.78 against
0.72. It was rejected: its winter transport collapsed from about +1,400 to +160
m²/s, and only 45% of winters came out positive against 75% before. It aligned
better with the *total* flow while nearly cancelling the *inflow*, which is the
thing the index exists to measure. Capturing the signal beats capturing the flow.

### A limit no placement can fix

Capture has a standard deviation of about 0.25 in every candidate tested. The
flow direction itself rotates through the year, so no fixed line can be
perpendicular to it in every month. A section is a compromise across seasons, and
0.8 sustained is close to the practical ceiling here.

### The transport reverses in summer, and that is the signal

| | winter (Jan–Apr) | summer (Jun–Sep) |
|---|---|---|
| Cape Sable | +1,404 ± 2,869 | **−2,989** ± 2,939 |
| Northeast Channel | +1,688 ± 2,339 | **−2,744** ± 2,454 |
| Months positive | 75–80% | 10–20% |

Surface transport at both sections runs *out* of the Gulf through summer. This is
not a placement error and not a sign convention bug: it is what the surface layer
does once the winter inflow weakens, and both sections agree on it independently.

The convention stays anchored on winter, when inflow dominates, so positive
continues to mean into the Gulf. A summer value is a real negative rather than a
failure, and the search was written to allow it: requiring every month to be
positive would have selected a section incapable of seeing the reversal.

The standard deviations are as large as the means, so a single month's value
carries little. These are seasonal indices.

![Section placement over GLORYS velocities](figures/section-placement.png)

![Normal velocity along each section](figures/section-profile.png)

The profile figure is the one to read. A well-placed section shows a single
lobe that rises from zero and returns to zero. Two lobes of opposite sign, or a
curve that is still high at an endpoint, is the signature to act on.

### The sign convention, checked rather than assumed

Both normals point into the Gulf: about 259° true (west-southwest) at Cape
Sable and about 290° true (west-northwest) at the Northeast Channel. An earlier
version of this section gave 259° and 260°, which was true of the superseded
Channel line. This was verified explicitly rather than inferred from the
endpoint order, because a sign error here is invisible: magnitudes stay entirely
plausible and only the interpretation inverts.

The regression tests assert that each normal points west and is *mostly* west
rather than north, and that the bearings are those stated here
(`test-transport.R`, "the section normals are the bearings their documentation
states"), so editing an endpoint pair cannot silently flip the meaning of the
index. An earlier version of that test asserted a northwest normal, which was
true of the original sections and became wrong when they moved; a test that
encodes accidental geometry rather than the invariant is worse than none.

### What this does not settle

**Surface only.** These are one model level. The Northeast Channel is strongly
baroclinic, and Ramp et al. (1985) measured a persistent *deep* inflow there. A
surface section can run opposite to it. If depth-resolved velocities are
available, fetch them at channel depth and pass them to `section_transport()`.

**Five years, monthly.** 2008–2012 covers seasonal and some interannual
variation, but not a regime shift, and monthly means have averaged away the
storm-driven pulses that move a lot of water. The diagnostics are worth re-running
on the period actually being modelled.

**A model, not measurements.** GLORYS is a reanalysis. The sections are placed
correctly relative to *its* circulation.

**In-sample selection.** Every score in this section is in-sample. The Cape
Sable line was selected on January–April 2010 and kept after the re-check over
2008–2012; the Northeast Channel line was selected over 2008–2012. Net transport
into the Gulf was among the criteria, and the choice between candidate lines
used their winter transport over the same five years. The index is therefore,
by construction, mostly positive in the winters of 2008–2012, and its sign there
is not evidence of anything; the reported capture of 0.80 for the Channel is a
fitted value, not a validation. The Cape Sable comparison shows that a modest
change of orientation moves the winter mean about nine-fold, so the magnitude
depends on the exact line. No out-of-sample test and no endpoint-jitter
sensitivity band exist, since they need GLORYS extracts that were not available
(`docs/audit.md`, item 9). Read the indices as relative variability along these
lines, and re-run `docs/section-placement-diagnostics.R` on the period being
modelled before relying on the magnitude.

---

## Region-scale indices

Most of this package returns a value per cell. Four functions do not: they return
one value per time step, broadcast to every row, describing an area rather than a
point. `section_transport()` and the two named inflows, `water_mass_fraction()`,
and `box_anomaly()` with its named case `eastern_gom_salinity()`.

That makes them behave like a climate index, and the degeneracy check treats them
as one: a horizontal gradient of a transport is identically zero, and
`horizontal_gradient()` says so.

`derived_indices()` is the catalogue, with the source behind each, and
`derived_indices(markdown = TRUE)` renders it for pasting elsewhere.

### Three ways of measuring one thing

Scotian Shelf inflow appears three times because the literature measures it three
ways, and they are not substitutes.

A **transport** integrates the flow normal to a line. It is the only one that
gives a direction and a flux, and the only one that needs velocities.

A **water-mass fraction** projects each cell's temperature and salinity onto the
mixing line between two endmembers. It measures how much of the water present
came from somewhere, which is what governs nutrients, and it works on products
that carry no velocity at all.

A **box anomaly** takes each cell's departure from its own reference, then
averages those departures over a region. It is the most robust of the three and
the least specific: it says conditions changed, not that water moved. A fresh
anomaly in the eastern Gulf is consistent with more Scotian Shelf inflow, and
equally with local runoff.

### Box anomalies: anomaly first, then average

The order matters when cells come and go. Averaging the values first and
subtracting a reference afterwards turns a change in which cells were observed
into a change in the index: a box of a 30 PSU cell and a 34 PSU cell reads 2 PSU
fresh in any month the 34 PSU cell is missing. Averaging departures does not,
because a missing cell removes its anomaly from the mean, not its level. Under
`reference = "climatology"` each cell's reference is its own mean for that
calendar month; under `"record"` it is its own mean over the whole series.
`reference = "none"` returns the box mean of the values themselves, which does
move with coverage.

`min_coverage` (default 0.5) sets the fraction of the box's cells that must have
a value at a step for that step to be reported; below it the step is `NA`. The
denominator is the cells inside the box that have a value at any step, so a land
cell inside the box does not count against every step. A step with no values in
the box is `NA` under every reference, not `NaN`.

The single-value check is per cell: if any cell has one value in a calendar
month, its anomaly for that month is exactly zero, and the function warns. It
also warns when a cell has only two values in a calendar month, since each
anomaly is then plus or minus half their difference.

They disagree informatively. Strong inflow with a normal salinity anomaly means
the arriving water was not unusually fresh, which is a finding about the upstream
shelf rather than a contradiction.

### Why the endmembers have no default

`water_mass_fraction()` requires them. They vary by region, season, and year, and
a wrong pair produces a confident number rather than an error, because projection
onto a line always returns something.

That is what `residual = TRUE` is for. It reports the distance from the mixing
line in the same normalised units: near zero means the two endmembers describe
the water, and large means they do not and the fraction is meaningless. Fractions
are clamped to `[0, 1]`, since a cell beyond an endmember indicates a third water
mass or a bad choice, and reporting 1.4 would dress that up as a measurement.

Temperature and salinity are normalised by the endmember separation before
projecting, so neither axis dominates for reasons of units rather than
oceanography.

**Endmember values are read by name where named.** Each endmember may be given
as `c(temperature = 6, salinity = 34.4)`, or named after the columns
(`c(SST = 6, SSS = 34.4)`), in either order. Unnamed values are read by
position, temperature first. Names that say neither variable, or one endmember
named and the other not, are an error. Read by position, a pair written
salinity first gave a confident wrong fraction (1.00 against 0.53).

**Clamping and poor fits are reported.** Two counts are warned of whenever
either is non-zero, with the number and share of cells: cells whose fraction was
clamped to 0 or 1, and cells farther from the mixing line than the endmembers
are from each other (a normalised residual above \(\sqrt{2}\), the line's own
length in these units). The second warning is given whether or not
`residual = TRUE` is asked for. The example endmembers on the help page are
illustrative values, not taken from a cited characterisation.

---

## Eddy kinetic energy

**What:** `EKE = ½(u′² + v′²)`, the kinetic energy in the *departure* of the flow
from its mean. High EKE marks an energetic, variable region — meanders, rings,
eddies — as distinct from a strong but steady current, which carries high total
kinetic energy and little eddy energy.

**The reference is the whole design.** EKE is only defined relative to a mean, and
that choice decides what counts as an eddy. It is a scientific decision, so it is
an argument:

- **`"record"`** (default) — the mean over the whole series at each location. The
  textbook definition. The seasonal cycle of the mean circulation remains in the
  anomaly, so a region whose currents merely strengthen every summer registers as
  energetic.
- **`"climatology"`** — a separate mean per calendar month, removing the
  repeatable seasonal cycle so only departures from *the usual conditions for that
  month* count. Use when asking about anomalous years rather than about which
  places are energetic.
- **an integer** — a centred rolling mean over that many steps, removing slow
  drift so only variability faster than the window survives. The window counts
  positions in the record, not time, so across a gap it spans more time than
  elsewhere and anomalies near the gap are measured against a longer, slower
  mean. A warning is given when the steps are irregularly spaced. A monthly
  record on the same day of each month counts as regular, though its months
  differ in length; a daily record missing one day does not.

**A reference of one value gives EKE of exactly zero.** A mean of one value is
that value, so the anomaly is zero however energetic the flow: a cell observed
at one time step under `"record"`, or in one year under `"climatology"`. The
function warns, naming how many cells (or cell-months) are affected. Groups with
no values, such as land cells, are not counted. Two years under `"climatology"`
give anomalies of plus or minus half the difference between the years, so EKE
then compares two years rather than each against a typical state.

**The rolling mean is biased at the ends of the record.** It is centred and
clipped: in the first and last half-window of steps it is taken over fewer
steps, all on one side, and the step itself carries more weight. Anomalies, and
so EKE, are biased toward zero there; drop those steps when comparing EKE
through time. A window holding only the step itself (the first step for
`reference = 2`, or a location absent from the neighbouring steps) gives `NA`
rather than an exact zero.

Means are computed **per location**, so a spatially varying mean circulation is
removed correctly rather than smeared into the anomaly. A domain-wide mean would
leave a large spurious anomaly wherever the mean flow differs from the domain
average — which, on a shelf with opposing currents, is everywhere.

`current_speed()` gives `sqrt(u² + v²)`, reproducing the `uv` of Ross et al.
(2023). Their `uv_grad` is the spatial derivative of that speed field, so it is
`current_speed()` followed by `horizontal_gradient()` on the result.

The order is not interchangeable. Speed is a non-linear function of the
components, so the gradient of the speed is not the speed of the gradients, and
differentiating `u` and `v` separately then combining gives a different
covariate.

---

## Velocity gradient diagnostics

**What:** vorticity, divergence, the two strain components and their magnitude,
the Okubo–Weiss parameter (Okubo 1970; Weiss 1991), and the Rossby number, all
from the four horizontal derivatives of the velocity components.

**Where they sit among the others.** These are instantaneous and local: they
describe the flow in one cell at one time step and need no history and no
trajectories. That places them between `eke()`, which needs a series to form an
anomaly, and `ftle()`/`fsle()`, which advect particles through many steps. The
three answer different questions about the same velocities — how variable is
this place, what is the flow doing here now, and where does water that started
together end up apart — and cost rises in that order.

**Okubo–Weiss** compares rotation against strain, \(W = S_n^2 + S_s^2 -
\zeta^2\). Negative means rotation wins, which is the interior of a coherent
eddy; positive means strain wins, which is the filaments between eddies where
water is drawn into long thin structures. Isern-Fontanet et al. (2003) use a
threshold of \(-0.2\sigma_W\) for eddy identification; this returns the parameter
rather than a classification, because the threshold is domain-dependent and
belongs to the caller.

**Derivatives are taken in metres, not kilometres,** so results come out in
s⁻¹ rather than in a mixed unit that Okubo–Weiss would then have to carry
squared. The Rossby number is \(\zeta/f\), which is the dimensionless form and
so comparable between latitudes; values approaching 1 mean the flow is fast
enough that geostrophic balance is breaking down. Because \(f\) vanishes at the
equator, the band within two degrees of it is returned as `NA` rather than as a
very large ratio that would look like a real signal.

**Curvature terms are omitted.** Derivatives are taken on a local plane at each
cell, with eastward distance scaled by the cosine of latitude. On a sphere of
radius \(a\) at latitude \(\phi\), vorticity and shear strain each lack
\(+u\tan\phi/a\), and divergence and normal strain each lack
\(-v\tan\phi/a\). At 43°N a 0.5 m/s current gives about 7×10⁻⁸ s⁻¹, under 1% of
the 10⁻⁵ s⁻¹ typical of mesoscale vorticity, and less at lower latitudes. The
omission matters for weak, broad flows at high latitude: a uniform eastward
current returns zero vorticity here, where on the sphere it has
\(u\tan\phi/a\). `detect_eddies()` uses the same planar forms. This is stated
in `?flow_deformation`.

**What they cannot tell you** is persistence. A coherent eddy lasting weeks and
a momentary filament can carry the same Okubo–Weiss value, because both are
single-step quantities. Persistence is what the Lyapunov exponents measure, at
much greater cost.

---

## Eddies as objects

**What:** the connected cells where rotation beats strain, grouped into
individual eddies, each described by which way it turns and how big it is.

**Why not just the Okubo-Weiss field.** A per-cell number says how eddy-like the
flow is at a point. It cannot say that a point is *inside* a particular feature,
how large that feature is, or what it is doing to the water column — and the
last is the one that matters. Cyclonic and anticyclonic eddies do opposite
things: a cyclonic core upwells, lifting nutrients and often concentrating
plankton, while an anticyclonic one downwells and its core is typically poorer.
A covariate that says only "eddy" averages the two together, and can find
nothing where a polarity-aware one finds a strong signal. That is the whole
reason for going from a field to objects.

**The criterion** is Isern-Fontanet et al. (2003): a cell is rotational where
\(W < -\alpha\sigma_W\), with \(\sigma_W\) the standard deviation of Okubo-Weiss
over that time step and \(\alpha = 0.2\) the published value. It is deliberately
*relative* and recomputed per step, so a quiet month still yields eddies. The
question it answers is which parts of this flow are most rotational, not whether
the flow is energetic in absolute terms — the absolute version is `eke()`.

Connected regions are labelled with an eight-way rule, and patches smaller than
`min_cells` are dropped. On a 1/12-degree product an eddy of oceanographic
interest spans many cells, so a two-cell patch is more likely an artefact of the
central differencing than a feature. Polarity comes from the sign of the patch mean
of vorticity times the sign of latitude, taken cell by cell: cyclonic is
counter-clockwise (positive vorticity) in the northern hemisphere and clockwise
in the southern, and in both it upwells at the core. Without the latitude factor
every southern eddy was given the wrong polarity. A cell on the equator
contributes nothing to the mean. On a projected grid the cell centres are
transformed to longitude-latitude to find the hemisphere, and a grid with no CRS
is an error. Size is reported as the equivalent radius
\(\sqrt{A/\pi}\) — real eddies are not discs, so that is a size and not a shape.

**No identity between steps, on purpose.** Detection is per time step and
nothing tracks an eddy through its life, so there is no age, no lifespan and no
propagation speed, and the same physical eddy carries unrelated labels in
consecutive steps. The patch id is therefore deliberately not returned: exposing
it would invite exactly the mistake of treating it as an identity. Tracking is a
substantially larger undertaking than detection, and it is not attempted here.

**Known limits of the criterion.** Okubo-Weiss is permissive in strongly strained
flow and sensitive to how smooth the velocity field is, which is why the
threshold is relative and the minimum size exists. It finds rotation-dominated
regions — a good working definition of an eddy, and not the same object as a
closed sea-surface-height contour from altimetry, which is what the published
eddy atlases use.

---

## Stratification and baroclinic instability

**What:** the buoyancy frequency \(N^2\) between two depths, and from it the
Eady growth rate — how fast baroclinic instability converts the potential energy
stored in tilted density surfaces into eddies.

**Why \(N^2\) rather than a temperature difference.** `vertical_gradient()`
approximates stratification as surface minus bottom temperature, which is a fair
proxy only where salinity is uniform. In the Gulf of Maine it is not: Scotian
Shelf inflow is fresh enough to stratify water that is barely warmer at the
surface, and a temperature-only measure misses it entirely. \(N^2\) is computed
from density, so it counts both contributions with the weights the equation of
state gives them.

**Eady is a person.** Eric Eady set out the model of baroclinic instability in
1949. The name collides awkwardly with "eddy", the more so because the rate is
precisely a predictor of where eddies form, so the two look interchangeable
beside each other and are not. The 0.31 coefficient is not Eady's own — it is
the maximum-growth-rate approximation of Lindzen and Farrell (1980), which is
the form actually computed here, and both are cited on the help page.

**Why it belongs next to the eddy diagnostics.** `detect_eddies()` finds eddies
that exist; this says where the conditions favour making them. Shear supplies
the energy and stratification resists the overturning, so the rate is high where
a sheared, weakly stratified flow can tip over — on this shelf, the shelf-break
front and the edges of warm-core rings.

**Both levels come from separate fetches.** `accessCopernicus()` takes a `depth`
argument and returns one level per call, so the deeper level is a second call
joined as columns on the same points. That is assembly rather than an obstacle,
and it is the same pattern the depth-resolved FTLE section describes.

**A two-level estimate is a bulk one.** It averages the stratification over the
layer between the levels, and where a sharp pycnocline sits inside that layer
the true peak \(N^2\) is far larger and its depth invisible. The choice of
levels therefore does much of the work, and the trap is the mixed layer: if the
two straddle its base, \(N^2\) is governed by how much of the well-mixed layer
was included, and it will then vary through the season for that reason alone
rather than because stratification changed. Compare the levels against `MLD`
before reading a seasonal cycle into it.

**The layer thickness is per cell where the levels are.** Water depth differs
from cell to cell, so for a bottom level `depths` takes the name of a column
holding each row's depth in metres in place of a number:
`depths = c(0.494, "BOTTOM_DEPTH")` or `list(0.494, "BOTTOM_DEPTH")`. Each level
is either a number shared by every row or such a column. A single number for the
bottom would give every cell the same thickness, and \(N^2\) would be off by
the ratio of the true to the assumed thickness: twice its value in 50 m of water
against an assumed 100 m. The column should come from the model's own
bathymetry, so it matches the level the bottom values came from.
`eady_growth_rate()` takes the same `depths`, so shear and \(N^2\) span the
same layer.

| Condition | Result |
|---|---|
| Two numbers, deeper first | Error |
| A column with negative values | Error; it is likely an elevation |
| A level that is neither a number nor a column | Error, listing the columns present |
| Some rows with the deeper level at or above the shallower (a cell shallower than a fixed upper level) | Those rows are `NA`, with a warning giving their number |
| Every row like that | Error: the levels are likely swapped |

**Where the assumptions fail, the answer is withheld.** \(N\) is only a
frequency in a stably stratified column, so an unstable one gets `NA` rather
than a growth rate. Dividing by a vanishing \(N\) would otherwise produce a very
large number precisely where the quasi-geostrophic assumption has broken down —
intense apparent instability as an artefact of the formula rather than a
finding. Negative \(N^2\) is still reported by `buoyancy_frequency()` itself,
because denser water over lighter is real in winter convection and worth seeing.

**Both warnings fire at any share.** `buoyancy_frequency()` warns whenever any
cell has negative \(N^2\), and `eady_growth_rate()` whenever any cell with a
stratification and a shear has no growth rate (an unstable column, or a latitude
too near the equator). Each message gives the count and share of cells, such as
"1 of 18 cells (5.6%)". Cells with no stratification or no shear at all (land,
missing data) are not counted, since they are missing data rather than
instability. Both warnings previously fired only above 10% of cells, so a
noticeable fraction of inverted cells went unremarked.

**Latitude is taken in degrees whatever the CRS.** The Coriolis parameter in
`eady_growth_rate()` needs latitude, so points in a projected CRS are
transformed to longitude-latitude for it, and points with no CRS are an error,
since their second coordinate could be a northing in metres. A projected CRS
previously gave a plausible-looking rate from a northing.

**Both levels must use the same density convention.** Only the difference
enters \(N^2\), so full density (near 1025 kg/m³) and sigma-theta (near 25) give
the same answer, but a pair with one of each puts about 1000 kg/m³ into the
difference and returns a positive \(N^2\) some 300 times too large. Within a
real column the two levels differ by a few kg/m³ at most, so a difference above
100 kg/m³ at any point is an error. Missing values are ignored by the check.

**The Eady rate's unit is in its column name.** `per = "day"` (the default)
writes `eady_growth`; `per = "second"` writes `eady_growth_per_s`. Each is
archived by `eml_attributes()` under its own unit, and passing either name for
the other unit is an error, since it would archive the rate wrongly by a factor
of 86400.

---

## Residence time

**What:** a particle is released at every point inside a box and advected until
it leaves; the time it took is the residence time of water starting there.

**Why it is worth the cost.** Long residence means a retentive place — a gyre, a
basin, the lee of a bank — where anything with a life stage measured in weeks
can complete it without being flushed out. That is the mechanism behind a good
deal of plankton distribution that concentration alone does not explain:
*Calanus* accumulates in the deep basins of the Gulf of Maine partly because the
circulation holds water there long enough, and a covariate saying so is closer
to the cause than one saying the water is currently cold.

**It reuses the same integrator as `ftle()`,** one Runge-Kutta step at a time so
that box membership can be tested as the particle moves, rather than carrying a
second copy of the advection code that could drift away from the first.

**Censoring is the thing to get right.** A particle still inside when `max_days`
runs out has a residence of *at least* that, not equal to it. The column records
`max_days` for those, which is right-censored data, and treating it as a
measurement biases every summary downwards — most severely at the most retentive
sites, which is usually the comparison being made. A second column, named after
the first with `_censored` appended (`forward_residence_censored` by default),
marks them: 1 where the particle was still inside at `max_days`, 0 where it left
and the value is a measured duration, and `NA` wherever the residence time is
`NA`. The value alone cannot say which, since a particle that left at exactly
`max_days` reads the same. The pair is the input a survival model expects, for
example `survival::Surv(time, 1 - censored)`. The function warns with the
fraction censored when it exceeds 10%. The honest responses are to raise `max_days`, to model the
column as censored with its flag, or to use it as an ordering rather than a
duration; what is not safe is to average it.

**Resolution.** Membership is tested once per step, so an answer is the first
check after the particle actually left: at or above the true value by less than
`step_hours`. On a short window that is a large share of the answer, and the step
should be shortened when the residences being compared are themselves short.

**Leaving the velocity field is not the same as leaving the box.** A particle
that runs off the edge of the fetched domain, or runs aground on land, while
still inside the box returns `NA`, because whether it was still residing is
unknowable. That is reported separately from censoring, since the fix is
different: fetch a larger bounding box, or move the box inside the domain and
away from land.

---

## Requirements on the input, and what is rejected

`horizontal_gradient()` requires points on a **regular lon/lat lattice**.
`rasterize_step()` verifies this per time step by recovering each axis of the
lattice from the unique longitudes and the unique latitudes (`lattice_axis()`),
and errors if either is not one. The cell spacing is estimated from the smallest
gaps and refined to the full extent divided by the whole number of cells it
spans. Every coordinate must then lie a whole number of cells from the first,
to within 0.001 of a cell. The tolerance absorbs float32 quantisation in Copernicus
coordinates.

A lattice **missing whole rows or columns** in a step, as a land mask or a
cropped fetch produces, is still a lattice and is accepted: the gap is a whole
number of cells, and its cells are filled with `NA`. A gap that is not a whole
number of cells is rejected. An earlier version required every interval to equal
the median spacing, and so rejected a grid with one column missing.

Three other conditions are checked:

- **No CRS is an error.** Grid spacing is converted to distance, which needs to
  know whether the coordinates are degrees or metres. Without a CRS the failure
  surfaced as "missing value where TRUE/FALSE needed"; it now names the cause
  and the fix (`sf::st_crs(env) <- 4326`).
- **A location repeated within a time step is an error.** Every derivation
  assumes one row per location and step. Matching by location kept the first of
  the duplicates and rasterizing kept the last, so the result depended on row
  order and nothing said so. Long-format data holding several depth levels is
  the usual cause, and a fetch bound to itself twice is another. The check is
  made per step by `rasterize_step()` for spatial operations, and across the
  record for temporal operations, `eke()`, `box_anomaly()` and
  `front_frequency()`. The same location in different time steps is not a
  duplicate.
- **Rows with an `NA` time stamp** (`NA` in `YEAR`, `MONTH`, `DAY`, or `HOUR`
  where present) belong to no time step. They are left out of the step table and
  get `NA` in every derived column, with one warning (class
  `derivoce_undated`) per user-facing call. Previously an undated row formed a
  step of its own and was lagged against itself, which returned its own value
  as its lag and a temporal gradient of exactly zero. The dated rows are
  unaffected.

This rejection is deliberate. Gridded model output (Copernicus and similar) is
regular; scattered observations are not. It would be easy to accept anything and
interpolate onto a grid first, and the result would look completely plausible —
but a gradient field computed from interpolated data mostly measures the
interpolation, not the ocean. Failing loudly is better than returning a covariate
that silently encodes the sampling pattern.

Boundary cells are `NA`, as are the first `n` steps of a lag and the first step of
a temporal gradient. These are genuine absences, not failures.

### Resampled input passes the check, and that is the problem

`datamatch` now resamples in both directions on both axes — `upscale_grid()` /
`downscale_grid()` for space, `upscale_time()` / `downscale_time()` for time —
and its output is a regular lattice with the usual `YEAR`/`MONTH`/`DAY`
stamping. So `rasterize_step()` accepts it, correctly: it *is* a regular grid.
The lattice check catches scattered observations, not data whose resolution
overstates its information content.

The two interpolating directions are where a derivative stops meaning what it
says:

**Spatial downscaling.** A 0.25° field rendered at 4 km has 4 km cells and still
resolves nothing below 0.25°. `horizontal_gradient()` divides the difference
between neighbouring cells by the new, smaller Δx — so with `nearest` or `step`,
most neighbours are identical (gradient 0) and the cells at each source-cell
boundary carry the entire step concentrated into one 4 km interval, giving a
gradient several times larger than the real one. The output is a grid of zeros
with a lattice of spurious fronts on it, at exactly the spacing of the source
grid. `bilinear` spreads the step smoothly instead, which is worse for being
plausible: a smooth gradient field whose structure is the interpolant's.

The rule this implies: **derive on the native grid, then resample the
derivative.** `upscale_grid()` on an `SST_grad` column is an average of real
gradients; `horizontal_gradient()` on a downscaled `SST` is not.

**Temporal downscaling.** `downscale_time(method = "linear")` places a constant
slope between each pair of source steps, so `temporal_gradient(by = "month", per = "day")`
returns that slope — a property of the interpolation, exactly constant within
each source interval and discontinuous at the joins. `method = "step"` is more
honest here and more obviously wrong-looking, which is the point: it gives zero
change on all but the transition days.

Aggregation is the safe direction, with one interaction worth naming.
`upscale_time()` returns `NA` for periods below `min_coverage` (0.5 by default),
and `integrate_covariate()` never adds a missing location-step as a zero. With
its default `min_coverage = 1`, a location whose window lacks any step is `NA`
until the window is complete again, so one partially covered month removes the
rest of that year's running total for that location. With a lower
`min_coverage`, a window holding at least that fraction of its steps returns the
mean of the values present times the number of steps in the window, so the gap
is filled with the location's own mean. The two functions compose correctly, but
an integral over a gappy series is either `NA` or partly an extrapolation.
`keep_counts = TRUE` on the upscale is how to see how many steps lie behind each
value.

---

## Describing the output as EML

**What:** the derived columns as an Ecological Metadata Language attribute
table, plus declarations for the units EML does not recognise.

**Why the package should be the one to say.** A derived covariate is the hardest
kind of column to document, because its meaning is not in what was measured but
in how it was computed. `SST_grad` is a gradient magnitude in degrees per
kilometre, taken by central differences on a lon/lat lattice, with the outermost
ring `NA` because a central difference needs a neighbour on both sides. None of
that is recoverable from the column name or from the numbers, and by the time a
dataset reaches an archive the person writing the metadata is often not the
person who ran the code. The knowledge is here; emitting it costs a registry.

**No dependency on the `EML` package.** This returns the data frame that
`EML::set_attributes()` consumes and stops there. Writing XML is that package's
job and it does it well, whereas a partial reimplementation here would be one
more thing to keep in step with the standard. It also keeps the metadata path
usable when `EML` is not installed, which matters because the table is worth
reading on its own.

**Units it refuses to guess.** Most derived units are functions of the source
unit: a gradient of temperature is °C/km, a gradient of chlorophyll is
mg/m³/km. The package knows the *structure* — "per kilometre" — but not what the
source column holds, since that is a property of the fetch rather than of the
derivation. The `units` argument supplies it, and anything still unresolved
comes back `NA` with a definition naming the gap.

A temporal gradient (`<var>_tgrad`) is a rate per hour, day, month or year, set
by `per` in `temporal_gradient()`, and the column name does not record which.
Its unit is therefore `NA` unless given in `units` under the column's own name,
for example `units = c(SST_tgrad = "celsiusPerMonth")`. It was previously
archived with the source unit, which omits the time denominator.

**A unit given in `units` under a column's own name is used first.** Some
registry names are common words: `speed`, `N`, `radius`, `density`. A column of
the caller's own under one of those names is otherwise described with
derivoce's definition and unit, as though derivoce had made it. Giving its unit
in `units` overrides the registry unit; the definition is still derivoce's,
which now names the function that writes the column (for example "as
`current_speed()` names it") so that a reader can see the assumption. Without a
`units` entry such a column receives derivoce's description and unit, so the
`NA` rule above does not reach it. That is the deliberate choice:
a dataset archived with confidently wrong units is worse than one with a visible
hole, because the hole gets filled and the wrong number gets believed.

Columns the package did not create are described as such rather than guessed at
for the same reason.

**Measurement scale follows the quantity, not the storage type.** Every numeric
column was previously archived as `ratio`. The scale is now:

| Scale | Columns |
|---|---|
| `ratio` | Quantities with a true zero: rates, gradients, distances, fractions, and any difference or spread (an anomaly, a standard deviation, a range), whatever its source |
| `interval` | Quantities with an arbitrary zero: temperature in Celsius or Fahrenheit, `SSH`, `ASPECT`, sigma-theta `density`, and lags and trailing means, minima, maxima, medians and sums of these |
| `nominal` | Flags and labels: `in_eddy`, `polarity`, `mhw_event`, `<name>_censored`, and any logical column |
| `ordinal` | `mhw_category` |

Nominal and ordinal columns carry a `textDomain` and no unit, since EML gives a
unit only to a quantity, and `eml_col_classes()` reports them as
`"character"` to agree. A unit given in `units` for a fixed-name column also
sets its scale, so a user's `density` in full density, not sigma-theta, is
ratio.

**Custom units, which are easy to get silently wrong.** EML validates against a
fixed dictionary of 195 unit ids, and several quantities here are outside it —
`perSecond` for vorticity, strain and `eady_growth_per_s`, `perSecondSquared`
for Okubo-Weiss and \(N^2\), `perDay` for the Lyapunov exponents and
`eady_growth`, `metersSquaredPerSecondSquared` for eddy kinetic energy. A document using an
undeclared unit does not validate, and the failure surfaces at submission rather
than at authoring. `eml_custom_units()` returns the declarations for whichever
non-standard units an attribute table actually used.

**Composed units are declared too.** A derived unit is the source unit with a
denominator appended: `UO_grad` is `metersPerSecondPerKilometer`, a chlorophyll
gradient `milligramsPerCubicMeterPerKilometer`, a chlorophyll trend
`milligramsPerCubicMeterPerYear`. These are not in the dictionary, and every
source unit times every denominator is too many to list, so they were
previously not declared and the document failed validation; the README's own
chlorophyll example was affected. `eml_custom_units()` now builds a declaration
for any unit that is a known unit (standard or in the registry) followed by
`PerKilometer`, `PerMeter`, `PerHour`, `PerDay`, `PerMonth` or `PerYear`. The
unit type, SI parent and multiplier are given where the quotient is a unit the
dictionary defines (a speed per length, or a dimensionless quantity per hour or
day, is a frequency in `hertz`) and are `NA` otherwise. A unit that is neither
standard, registered nor composable, such as one passed in `units` for a
column of the caller's own, is warned about, since it must be declared by hand.

The dictionary's 195 ids are held in the package (`eml_standard_units()`) so
that no suggested package is needed at run time. Tests assert that this list is
the dictionary shipped with `emld`, and that every unit a suffixed column can
take is either standard or declared.

**Units that changed.** These registry entries were corrected or added:

| Column | Unit | Note |
|---|---|---|
| `transport`, `scotian_inflow`, `channel_inflow` | `metersSquaredPerSecond` | Transport per unit depth: the normal velocity integrated along the section. Multiply by a layer thickness for a volume flux. Previously archived as `cubicMetersPerSecond`. `metersSquaredPerSecond` is in the EML dictionary and needs no declaration. |
| `<var>_tgrad` | `NA` unless given in `units` | The time unit is set by `per` and not recorded in the name. Previously archived in the source unit. |
| `<var>_slope_se` | source unit `PerYear` | Standard error of `slope` from `decompose_covariate()`, assuming independent residuals. |
| `<name>_censored` | none (nominal) | The censoring flag of `residence_time()`: 1 where the particle was still inside at `max_days`. |
| `eady_growth_per_s` | `perSecond` | The name `eady_growth_rate(per = "second")` now writes. Previously both units were written to `eady_growth` and archived as `perDay`. |
| `<name>_frac_residual` | `dimensionless` | The residual of `water_mass_fraction()`: the normalised T-S distance from the mixing line. Matched before the general `_residual` suffix, which describes the remainder of `decompose_covariate()` and would have given it the source unit. |
| `<var>_grad_per_m` (and `_x`, `_y`), `radius_m`, `eddy_dist_m` (and the cyclonic and anticyclonic forms), `<var>_front_dist_m` | source unit `PerMeter`, `meter` | The names `horizontal_gradient()`, `detect_eddies()`, `distance_to_eddy()` and `distance_to_front()` write with `per = "m"`. Previously the per-kilometre names were written in either unit and archived as per kilometre or kilometres, wrong by a factor of 1000 for metres. A per-kilometre name is refused with `per = "m"`, and the reverse. `celsiusPerMeter` is declared as a custom unit. Contour distances (`<var>_dist_<level>`) are not in the registry and are archived with no unit. |

The naming convention is also worth noting, since it is a trap: EML's unit ids
are plural where you would expect singular — `metersPerSecond`, not
`meterPerSecond` — and an id that does not match the dictionary exactly is
simply an undeclared custom unit.

## How this is tested

Gradients are checked against fields whose derivatives are known analytically,
which is stronger than checking that output looks reasonable:

- A **uniform field** must give exactly zero everywhere.
- A **north-south ramp** of 1 °C per degree of latitude must give exactly
  `1/111.32` °C/km at *every* point, since latitude spacing does not vary. It must
  also put the entire signal in the northward component and none in the eastward
  one.
- An **east-west ramp** of 1 °C per degree of longitude must give
  `1/(111.32·cos(lat))` — that is, a value that *increases* toward the pole. This
  is the test that catches the per-degree mistake: the naive implementation
  returns a constant here, which is exactly what a plausible-looking wrong answer
  would look like.
- Changing the unit from km to m must scale the result by exactly 1000.
- A field that is flat in space but jumps between months must give zero spatial
  gradient — catching any pooling of time steps.

Temporal functions are checked against fields with a planted linear trend, and
lag matching is checked by **shuffling one time step's rows** and confirming the
answer is unchanged.

The degeneracy warnings are tested against a fixture carrying all three awkward
column kinds at once — a static `DEPTH`, a basin-wide `NAO`, and a factor
`SST_source`. What is checked is as much where the warning *does not* fire as
where it does: `horizontal_gradient(env, "DEPTH")` must stay silent, since that
is slope, and `lag_covariate(env, "NAO")` must stay silent, since a lagged index
is a real covariate. A check that fired on both would be indistinguishable from
one that simply recognised the column names.

Two more absences are pinned down, because both would make the warning fire on
correct input: a **single-time-step** object must not trip the static check, and
an **all-`NA`** column must not trip either. The wrappers are tested to warn
**once**, not once per internal call.

---

## Since resolved elsewhere

Two things this document once listed as missing are now `datamatch`'s, which is
the right side of the line: they are retrieval problems, not derivation ones.

- **Climate indices** — `attach_climate_index()` joins NAO, AO, AMO, PDO, LCR,
  and AMOC
  (Labrador Current retroflection) on
  year and month, broadcasting one basin-wide value across every point in a
  step. Nothing here derives from them, and nothing should: a horizontal
  gradient of a spatially constant field is zero, and a lag of one is just the
  index lagged. They are model covariates that sit alongside these, not inputs
  to them. The Gulf Stream Index is still outstanding, and for a reason that is
  not about which package it belongs in — it has several competing published
  definitions rather than one stable source.
- **Bathymetry** — `fetch_bathymetry()` / `attach_bathymetry()` give `DEPTH`,
  `SLOPE`, `ASPECT`, and `TPI` from NOAA ETOPO. This one does feed derivations:
  `DEPTH` is what `distance_to_isobath()` contours and what
  `vertical_gradient(depth = )` divides by.

  Note the overlap. `SLOPE` from `attach_bathymetry()` is `terra::terrain()` on
  the depth grid — a slope *angle* in degrees — while
  `horizontal_gradient(env, "DEPTH")` on the same column gives metres of depth
  per kilometre. For bathymetry specifically, unlike for temperature, the
  `terrain()` answer is the dimensionally correct one, since depth and distance
  are both lengths: this is precisely the case the [`raster::terrain()`
  critique](#why-this-is-not-rasterterrain) above does *not* apply to. They are
  monotonically related and either works as a covariate; do not use both, and do
  not compare either to the other's units.

## Not yet implemented

- **Vertical gradients from a full depth profile** — the two-level case is
  covered: `vertical_gradient()` differences any two temperature columns and
  `buoyancy_frequency()` gives \(N^2\) between any two depths. A profile still
  needs several levels in one object, and `accessCopernicus()` returns one level per
  call (see above), so stacking per-level fetches remains the missing piece.
- **Depth-resolved FTLE in one call** — same constraint, same workaround; see
  below.
- **Extending the `LCR` index past 2014** — attempted twice and shelved, so it
  is not so much unimplemented as answered in the negative. Monthly Copernicus
  fields fail for a physical reason, and daily fields with a purpose-built
  Lagrangian pipeline clear that obstacle and still do not reproduce the
  published series. The arrival regions, the particle count and the domain were
  each tested and eliminated as explanations; what remains is that the
  reproduction counts particles entering a region while the paper counts them
  crossing a hydrographic section, and those coordinates are not published.
  [`lcr-extension-experiment.md`](lcr-extension-experiment.md) records both
  attempts and the diagnostics.

- **Stratification as a profile** — `buoyancy_frequency()` now covers the
  two-level case, which is enough for \(N^2\) and for the Eady growth rate. A
  genuine profile, and the potential energy anomaly that needs one, still waits
  on the same constraint as depth-resolved FTLE: `accessCopernicus()` returns one
  level per call, so a profile is several fetches joined as columns rather than
  one object. Nothing prevents it; it is assembly work.

  *An earlier version of this document said buoyancy frequency was impossible
  because `accessCopernicus()` served only surface values and a bottom temperature.
  That was wrong. It takes a `depth` argument, so temperature, salinity and
  velocity are available at any level, one level per call — as the section on
  FTLE at depth below already described.*
- **Wind-driven terms** — Ekman transport, Ekman pumping and upwelling indices.
  These are now *possible*: `datamatch` serves wind stress as `TAUX`, `TAUY` and
  `TAU`, and 10 m wind as `UWND`, `VWND` and `WSPD`. Nothing here computes them
  yet, and the Coriolis parameter they need is already available internally.

  *An earlier version of this document said wind stress was not among the
  variables `datamatch` serves, and that the gap was upstream. That was true
  when written and is not any more. `datamatch` also now serves bottom salinity
  as `BOTS`, which means a surface-to-bottom **density** difference is available
  where previously only a temperature difference was — pair
  `potential_density()` on `SST`/`SSS` with the same on `BOTT`/`BOTS` and hand
  both to `buoyancy_frequency()`.*

## FTLE at depth

FTLE is computed from whatever velocity field it is handed, so depth-resolved FTLE
needs only depth-resolved velocities — no change here.

Copernicus does provide them: `GLOBAL_MULTIYEAR_PHY_001_030` (GLORYS12V1) carries
`uo` and `vo` on 50 vertical levels, so a fetch at a chosen `depth` returns the
flow at that level and `ftle()` runs on it unmodified.

```r
deep <- datamatch::accessCopernicus(
  vars = c("UO", "VO"), depth = c(100, 100),   # one level
  years = 2010, months = 1:12, bounding_box = bb
)
deep <- ftle(deep, integration_days = 14)      # UO/VO are the defaults
```

The constraint is on the fetching side. `accessCopernicus()` names its output columns
positionally, so it returns **one level per call** — and a `depth` range spanning
several levels is now refused outright, with an error naming the depth range as
the likely cause, rather than returning mislabelled columns. Depth-resolved FTLE
therefore means one fetch per level, each producing its own FTLE field, which
works today and is not a single call.

Worth knowing before doing it: horizontal velocities weaken and decorrelate with
depth, so sub-surface FTLE ridges are generally weaker and less coherent than
surface ones. Surface FTLE is also the case validated against drifters in the
literature; deeper fields are less constrained by observation.
