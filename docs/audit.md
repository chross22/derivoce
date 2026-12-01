# derivoce audit: product sourcing and uncertainty reporting

Audit date: 2026-10-05. Package version: 0.2.0 (commit dbb5d91).

## 1. Scope

This document records an audit of derivoce covering two questions:

1. How each derived product is sourced: the formula or algorithm, the
   literature it follows, and whether the implementation matches that
   literature.
2. Whether the uncertainty of each product is conveyed to the user: through
   warnings, `NA` handling, output columns, documentation, or not at all.

Files in scope: `R/*.R`, `tests/testthat/`, `docs/methods.md`,
`vignettes/`, `README.md`, `NEWS.md`, `inst/CITATION`, the citation workflow,
and `lcr-pipeline/`. Upstream packages (datamatch, copernicusmarine,
OceanParcels) and the contents of the cited papers were not examined.

## 2. Method

The code was split into four groups and each was read in full by a separate
reviewer: (a) gradients and time series, (b) flow structure, (c) density and
regional products, (d) the LCR pipeline, EML output and citations. Each
reviewer applied the same rubric: provenance, fidelity to the cited method,
uncertainty signalling, and defects with file and line. Defects marked
"reproduced" were confirmed by running a snippet against `pkgload::load_all()`.
The five findings marked "confirmed" in section 7 were re-checked
independently by reading the code, and the rolling-window finding was also run.

## 3. Product sourcing

Fidelity: **exact** = matches the cited method; **partial** = matches with
undocumented deviations; **own** = construction of the package author.
Signalling: **good**, **partial**, or **none**.

| Product | Source cited | Fidelity | Signalling |
|---|---|---|---|
| `horizontal_gradient` | none (central differences) | own, textbook form | partial |
| `vertical_gradient` | none | own (temperature-only proxy) | partial |
| `temporal_gradient`, `lag_covariate`, `integrate_covariate`, `rolling_covariate` | Ross et al. 2023 for lag and integral | own | partial; `integrate_covariate` none |
| `decompose_covariate` | none | own (joint `lm` fit) | partial |
| `cell_anomaly`, `box_anomaly` | none | own | partial |
| `marine_heatwave` | Hobday et al. 2016, 2018 | partial (section 5.2) | partial |
| `front_frequency`, `distance_to_front` | Belkin and O'Reilly 2009 (idea only) | partial; quantile threshold | partial |
| `distance_to_contour`, `distance_to_isobath` | none | own | none |
| `distance_to_shore` | Natural Earth | exact | partial |
| `potential_density` | UNESCO 1983 | exact; 15 coefficients verified | good |
| `buoyancy_frequency` | none cited | partial; fixed rho0, surface-referenced density | partial |
| `eady_growth_rate` | Eady 1949; Lindzen and Farrell 1980 | exact formula | partial |
| `eke` | none | partial; total, not geostrophic, anomaly | none |
| `flow_deformation`, Okubo-Weiss | Okubo 1970; Weiss 1991 | exact; curvature terms omitted | partial |
| `detect_eddies` | Isern-Fontanet et al. 2003 | partial; labelling and radius are own | partial |
| `ftle` | Haller 2015 | exact definition; boundary clamp | partial |
| `fsle` | d'Ovidio et al. 2004 | partial; quantised separation time | partial |
| `residence_time` | none | own | partial |
| `water_mass_fraction` | Townsend et al. 2015 (concept) | own; endmembers uncited | partial |
| `section_transport`, `scotian_shelf_inflow`, `northeast_channel_inflow` | Ramp et al. 1985; Feng et al. 2016; Wang et al. 2022; Du et al. 2022; Silver et al. 2023 (context) | own; endpoints tuned on GLORYS 2008-2012 | partial |
| `eastern_gom_salinity` | Grodsky et al. 2025 | partial; box approximate | partial |
| `eml_attributes` | EML 2.2 unit dictionary | partial | none (section 5.1, items 5 to 8) |

External data enter the package at three points. None records a version in its
output.

| Item | Origin | Recorded in output |
|---|---|---|
| Velocity and scalar fields | datamatch (Copernicus, HYCOM, CCMP, FVCOM, ERDDAP) | no |
| `lcr_published.csv` | exported from datamatch; table of origin not stated | no |
| Shoreline | Natural Earth via `rnaturalearth`, resolution set by argument | no (`shore_dist` carries no resolution tag) |

## 4. Uncertainty reporting: cross-cutting findings

1. **No product returns a spread.** No function emits a standard error,
   confidence interval, sample count, or quality flag column. `slope`,
   `water_mass_fraction`, transport, front frequency and the climatology
   baselines are all point estimates.
2. **Warnings depend on `NA`, and several failure modes are not `NA`.**
   Frozen-flow advection past the record end (section 5.1), zero anomalies
   from one-year climatologies, and look-ahead windows all return finite,
   plausible values and so trigger no warning.
3. **Warning thresholds are coarse.** Lagrangian warnings fire at 90% `NA`;
   instability and Eady warnings at 10% of cells; the climatology warning
   tests the largest group rather than the smallest.
4. **Input provenance is not detected.** Resampled, gap-filled, monthly-mean
   and irregularly spaced inputs are accepted. The caveats exist in
   `docs/methods.md` and the vignette, not in `?help` or at runtime.
5. **Units are assumed.** `u` and `v` are assumed to be in m/s, temperature in
   degrees Celsius, depth positive down. None is checked.
6. **The LCR pipeline reports its failure well.** The README, `STATUS.md` and
   `lcr-extension-experiment.md` state that the recomputed series does not
   reproduce the published one, and `validate.py` withholds a verdict on short
   records. Exceptions are items 25 to 27 in section 5.2.

## 5. Defects

### 5.1 High severity

| # | Location | Defect | Correction |
|---|---|---|---|
| 1 | `R/transport.R:99-103` | Dropped (land or `NA`) sample points enter the sum as zero. A uniform 1 m/s flow with half the section masked returned 0.58 of the full transport. The docstring at lines 30-33 states the opposite. With the default `min_coverage = 0.5` the bias reaches 50% silently. (reproduced; confirmed) | Rescale by `1 / mean(usable)` or warn below full coverage; add a partial-coverage test. |
| 2 | `R/ftle.R:217`; reached from `fsle.R`, `residence.R` | Time is clamped to the record, so a particle past either end is advected in a frozen flow and returns a finite value. A 3-step record with `integration_days = 14` gave 78% non-`NA` cells and no warning. (reproduced; confirmed) | Return `NA` or warn with the number of affected steps; document in roxygen, not only `methods.md:760`. |
| 3 | `R/rolling.R:155-157` | Calendar windows ignore `DAY`. On daily data every later day of the current month is in the window; `n = 1, by = "month", stat = "max"` returned 31 on 1 January. This puts future data in a covariate. (reproduced; confirmed) | Build the window from timestamps as `by = "day"` does. |
| 4 | `R/region.R:65-71` | `box_anomaly(reference = "climatology")` on a one-year record yields an exact zero anomaly. (reproduced; confirmed by code) | Error or warn when any calendar month has one observation. |
| 5 | `R/eml-registry.R:21-29` | Transport, Scotian inflow and channel inflow are archived as `cubicMetersPerSecond`; the quantity is m^2/s per unit depth (`transport.R:3-4`). (confirmed) | Archive as `metersSquaredPerSecond`, which is in the standard EML unit dictionary and needs no custom declaration. |
| 6 | `R/eml-registry.R:149-151` | `_tgrad` is archived with the source unit; it is a rate per step, day or month. (confirmed) | Append the `per` denominator. |
| 7 | `R/eml.R:139-145`, `R/eml-registry.R` | Composed units (`UO_grad`, `CHL_grad`, `CHL_slope`) are not in the registry, and `eml_custom_units()` omits them, so the EML document fails validation. The README's own chlorophyll example is affected. | Emit declarations for every composed unit. |
| 8 | `R/eml.R:179-184` | Fixed-name registry columns (`speed`, `N`, `radius`, `density`) are matched before `units` is consulted. A user column of that name receives a confident unit. This contradicts the README claim that unresolved units return `NA`. (confirmed) | Consult `units` first, or require a derivoce marker. |
| 9 | `R/transport.R:295-321`; `docs/section-placement-diagnostics.R` | Section endpoints were selected in-sample on 2008-2012 by requiring positive net inflow; a rotation of the Cape Sable line changes the index about nine-fold. No out-of-sample test or sensitivity band exists. | State the selection in the function docs; add an endpoint-jitter sensitivity result. |

### 5.2 Medium severity

| # | Location | Defect | Correction |
|---|---|---|---|
| 10 | `R/heatwave.R:181-214`, `29-31` | `max_gap` bridging is applied before `min_steps`; Hobday applies the minimum duration first. Flags `T T F T T F F F` with `min_steps = 5, max_gap = 2` give a 5-step event. The claim that these settings reproduce the published definition is false. (reproduced) | Reorder operations or reword the claim. |
| 11 | `R/heatwave.R` | Climatology and threshold are monthly step functions, not an 11-day windowed day-of-year climatology over a 30-year baseline. Category is assigned per row, not per event peak. No fixed-baseline argument exists although the docs describe one. | Document each deviation in `?marine_heatwave`. |
| 12 | `R/anomaly.R:192`, `heatwave.R:262-268` | The thin-climatology warning tests the maximum group size across cells. Two years of data give anomalies of exactly plus or minus 2 with no warning. `detrend = TRUE` skips the warning. (reproduced) | Test the minimum group size; apply in both branches. |
| 13 | `R/decompose.R:147-148` | A seasonal term is fitted with as few as one residual degree of freedom; per-cell slopes ranged from -0.14 to +0.80 degrees C per year on pure noise. No standard error is reported. (reproduced) | Require a residual-df margin; return a slope standard error. |
| 14 | `R/decompose.R:151,165` | A calendar month wholly `NA` for a cell makes `predict()` fail with "new levels". (reproduced) | Drop unused levels before prediction. |
| 15 | `R/temporal.R:230-240` | `integrate_covariate` adds `NA` as zero. A cell missing January to May returned 10 against 60. `methods.md` states the opposite. (reproduced) | Return `NA` below a minimum count, or add a count column. |
| 16 | `R/stratification.R:27-32, 74-77, 224` | The surface-to-bottom route is advertised, but `depths` takes two scalars, so N^2 and Eady shear are wrong wherever water depth differs. | Accept a per-cell depth column. |
| 17 | `R/watermass.R:76-77, 93-103` | Endmember names are ignored (swapped order gave 1.00 against 0.53); clamping and the residual are silent; example endmembers are uncited. (reproduced) | Validate names; warn on clamped share. |
| 18 | `R/ftle.R:126`, `fsle.R:127`, `checks.R:51` | Lagrangian warnings fire only at 90% `NA`. | Report the usable fraction. |
| 19 | `R/eke.R:105-108, 158-170` | EKE is exactly zero for one step or fewer than two years under `"climatology"`; rolling EKE is biased toward zero at record ends. (reproduced) | Warn on degenerate reference; document edge behaviour. |
| 20 | `R/fsle.R:231, 120` | Separation time is quantised to the step, biasing the exponent low (about 3% at 9 days, about 25% at 1 day for a 6 h step). | Interpolate the crossing time. |
| 21 | `R/residence.R:127-128, 178` | Censored values are recorded as `max_days` with no flag; the warning fires only above 10%. | Add a censoring indicator column. |
| 22 | `R/fronts.R:87-101` | A quantile threshold always produces fronts; a uniform-gradient field scored about 9% of cells as front. (reproduced) | Add a minimum absolute gradient. |
| 23 | `R/eddies.R:248, 34` | Polarity is wrong in the Southern Hemisphere. (reproduced) | Multiply by `sign(lat)`. |
| 24 | `R/transport.R:272-283, 145-146`; `methods.md:1045` | Section documentation is stale: the superseded score pair, normals of 259 degrees for both sections (Channel is 290.3), inconsistent depth profiles. | Update from current code. |
| 25 | `lcr-pipeline/` | Defaults use the surface level that the README says fails silently; `fetch.py:34-42` reuses cached files after a box change; the output column is `index`, not `LCR_extended`, and nothing in the file marks it as unvalidated; `run_record.py` records no parameters or versions. | Change defaults; key cache files by box; write a header and metadata. |
| 26 | `docs/lcr-extension-experiment.md` | The detrended correlation (r = -0.334, confidence interval excluding zero) is in the results table but not discussed; the headline is r = +0.18. | Discuss it beside the headline. |
| 27 | `.github/workflows/check-citations.yaml:18-24`; vignette | Path triggers omit `vignettes/**`, `man/**`, `NEWS.md`, `lcr-pipeline/**`; the reusable workflow is pinned to `@main`; the documented `inst/scripts/check_citations.R` does not exist; Ramp 1985 and Townsend 2015 have no registry rows. | Extend triggers; pin; add the script or correct the docs. |

### 5.3 Low severity

| # | Location | Defect |
|---|---|---|
| 28 | `R/deformation.R:99-114` | Spherical curvature terms omitted (about 7e-8 per second at 43 N, 0.5 m/s). |
| 29 | `R/gradient.R:74-75` | A diagonal `NA` neighbour removes a cell, widening the coastal `NA` band beyond the documented outer ring. |
| 30 | `R/gradient.R:104` | 111320 m per degree is the equatorial value, not the mean-radius value as documented; error about 0.1%. |
| 31 | `R/heatwave.R:138, 145` | Cold-spell `intensity` is negative and `cumulative` positive on the same event. |
| 32 | `R/temporal.R:234` | `per = "month"` divides by days / 30.4375; monthly steps give a plus or minus 5% error. |
| 33 | `R/shore.R:25-26` | Documented as ellipsoidal; `s2` computes on a sphere. Distance is unsigned. |
| 34 | `R/ftle.R:296-297` | Eigenvalues below 1 are clamped to zero; documented in `methods.md` but not in roxygen. |
| 35 | `R/stratification.R:171-190` | No CRS check on the latitude used by `eady_growth_rate`; a projected CRS gives plausible values. |
| 36 | `inst/CITATION` | `year` is `Sys.Date()`, so it changes with each call. |
| 37 | EML scale | `measurementScale` is `ratio` for all numeric columns, including Celsius, flags and categories. |

### 5.4 Defects found 2026-11-12

These were found after the audit and corrected in the same change. Each code
correction has a regression test that fails on the previous code; the test is
named in the Correction column. File references are to functions rather than
lines, since the lines moved.

| # | Location | Defect | Correction |
|---|---|---|---|
| 38 | `R/rolling.R`, `window_steps()` | Hour and day windows were tested in fractional days. `n / 24` is not exact in floating point, so on about a third of an hourly record's steps the window took in one extra, earlier step, and a one-hour mean became a two-hour one. | Fixed: windows are counted in whole hours. Test: `test-rolling.R`, "an hourly window of one hour holds exactly one step". |
| 39 | `R/temporal.R`, `R/grid.R`, `R/checks.R` | A location repeated within a time step was accepted. Matching by location kept the first duplicate and rasterizing kept the last, so the result depended on row order with no message. Long-format data with several depth levels produces this. | Fixed: `check_unique_locations()` stops with the first duplicate and the likely cause. Applied per step in `rasterize_step()` and across the record for temporal operations, `eke()`, `box_anomaly()` and `front_frequency()`. Tests: `test-input-checks.R`, "a location repeated within a time step is an error, not a guess" and "flow and regional functions also refuse a repeated location". |
| 40 | `R/grid.R`, `time_steps()`, `match_step_index()`; `R/temporal.R`, `lag_source_step()` | A row with an `NA` time stamp formed a step of its own, since `paste()` turns `NA` into the string `"NA"`. The row was then lagged against itself: its lag was its own value and its temporal gradient exactly zero. | Fixed: undated rows form no step and get `NA` in every derived column, with one warning of class `derivoce_undated` per call. Tests: `test-input-checks.R`, "a row with no date gets NA, never its own value" and "an undated step never enters the step table". |
| 41 | `R/grid.R`, `is_regular()` | A lattice missing a whole column or row (a land mask, a cropped fetch) was rejected as irregular, because one interval was twice the median spacing. | Fixed: `lattice_axis()` accepts gaps of a whole number of cells and `rasterize_step()` fills them with `NA`. A fractional gap is still rejected. Tests: `test-input-checks.R`, "a lattice missing a column or row is still a lattice" and "a gap that is not a whole number of cells is still rejected". |
| 42 | `R/temporal.R`, `integrate_covariate()` | A fractional numeric `window` (e.g. 2.5) was accepted, giving fractional step indices and a total over a number of steps nobody asked for. A vector `window` was also accepted. | Fixed: `window` must be a single whole number of at least 1. Test: `test-temporal.R`, "integrate_covariate rejects an unusable window". |
| 43 | `R/gradient.R`, `elapsed_per()` | Between months and years the rate was converted through elapsed days, so a steady change of +1 per month read 11.78 to 13.04 per year depending on the month's length. Corrects item 32 for month and year pairs. | Fixed: month to year scales by exactly 12, and year to month by exactly 1/12. Other pairs still divide elapsed days by a mean unit length. Test: `test-gradient.R`, "a monthly change is scaled to a year by whole months, not days". |
| 44 | `R/grid.R`, `rasterize_step()` | Points with no CRS failed inside terra with "missing value where TRUE/FALSE needed", which names neither the cause nor the fix. | Fixed: `check_crs()` stops with a message naming the missing CRS and `sf::st_crs(env) <- 4326`. Test: `test-input-checks.R`, "points with no CRS are refused with a clear message". |
| 45 | `R/heatwave.R`, `event_runs()` | A run of exceeding steps that crossed a step missing from one cell failed the contiguity test and was discarded whole, rather than split at the gap. | Fixed: a run is split wherever a cell's steps are not one record step apart, and `min_steps` applies to each piece. Test: `test-heatwave.R`, "a cell missing a step splits its run there rather than losing it". |
| 46 | `R/heatwave.R`, `event_runs()`, `bridge_gaps()` | Contiguity was by position in the step table. A step missing from the whole record was not in the table, so an event ran straight through it and `max_gap` could bridge it. Duration was in steps present, not elapsed time. | Fixed: adjacency is in calendar time, at the record's own step (hours, days or months) via `previous_step()`. `max_gap` never bridges a missing step. Tests: `test-heatwave.R`, "a step missing from the whole record breaks the event", "max_gap does not bridge a step missing from the record" and "on daily data adjacency is in days". |
| 47 | `R/region.R`, `box_anomaly()` | The box mean was taken over the cells present, then a reference was subtracted. A change in which cells were observed became a change in the index: a box of a 30 PSU and a 34 PSU cell read 2 PSU fresh in any month the 34 PSU cell was missing. | Fixed: each cell's departure from its own reference is averaged over the box. New `min_coverage` (default 0.5) sets the fraction of the box's ever-observed cells a step needs; below it the step is `NA`. Tests: `test-indices.R`, "a cell dropping out is not read as a change in the box" and "a step below min_coverage is NA". |
| 48 | `R/anomaly.R`, `warn_thin_climatology()`; `R/heatwave.R`, `warn_thin_threshold()`; `R/region.R` | The thin-climatology and thin-threshold warnings counted rows, not values, and tested the largest group. A cell whose second year was all `NA` had two rows per month, one value, and anomalies of exactly zero, with no warning. `detrend = TRUE` skipped the check. Completes item 12. | Fixed: values are counted per covariate, the warning fires on the thinnest group with any values and states how many groups fall short, and the detrended fit warns when a calendar month is seen once. Tests: `test-anomaly.R`, "a year of rows that are all NA still counts as one value", "one thin cell warns even when the others are well covered", "the thin check is made per covariate", "detrending warns too when a cell-month has a single value"; `test-heatwave.R`, "the thin-threshold warning counts values, and the thinnest cell". |
| 49 | `R/region.R`, `box_anomaly()` | A step with no values in the box returned `NaN` (the mean of an empty vector), not `NA`. | Fixed: such a step is `NA` under every reference. Test: `test-indices.R`, "a step with nothing in the box is NA, not NaN". |
| 50 | `R/ftle.R`, `sample_velocity()`; reached from `fsle.R`, `residence.R` | A record of a single time step returned its one field for any time, so the flow was held frozen over the whole window: the steady-flow case item 2 removed for longer records. | Fixed: a single field has no time extent, so every other time is outside the record and every step is `NA`, with a warning naming the case. Tests: `test-ftle.R`, "a single time step is no flow over any window, and says so"; `test-fsle.R`, "a single time step gives no separation time, and says why"; `test-residence.R`, "a single time step is not held steady". |
| 51 | `R/ftle.R`, `sample_velocity()`; reached from `fsle.R`, `residence.R` | `terra::extract(method = "bilinear")` interpolates from whichever surrounding cells are not `NA`, so at the centre of a land cell it returned the velocity of the water beside it and particles crossed a one-cell land wall. Positions in the half-cell margin outside the hull of cell centres were also given a velocity. | Fixed: `sample_field()` interpolates a 0/1 land layer with the velocity and returns `NA` wherever any interpolation weight is on land, and outside the hull of cell centres. Tests: `test-ftle.R`, "a land cell has no velocity, even at its centre", "particles do not cross a one-cell land wall", "FTLE upstream of a land wall is NA, not a value from across it", "positions outside the hull of cell centres have no velocity"; `test-residence.R`, "a particle that runs aground is NA, not carried across the land". |
| 52 | `R/ftle.R`, `ftle()`, `advect()` | Particles lost because their window ran past the record were counted as having left the domain, so the warning advised a larger box when the cure was a longer series. | Fixed: the two are counted separately, and the advice follows the larger count. Test: `test-ftle.R`, "running past the record is not reported as leaving the field". |
| 53 | `R/fsle.R`, `fsle()` | `step_hours` longer than `max_days` was accepted; a single step then overshot the give-up time. | Fixed: the combination is an error. Test: `test-fsle.R`, "a step longer than the window is rejected". |
| 54 | `R/fronts.R`, `distance_to_contour()` | The contour was marked as whole cells either side of the crossing (a 3x3 focal range) and distance measured cell to cell, which put the contour up to half a cell too close. A level equal to the field's minimum or maximum was not located at all. | Fixed: `contour_geometry()` builds the interpolated contour line by marching squares, plus points at centres equal to the level, and distances are great-circle to that geometry. Tests: `test-fronts.R`, "distance is to the interpolated contour line, not to a cell" and "a level equal to the field's minimum or maximum is located". |
| 55 | `R/fronts.R`, `distance_to_front()` | The units of `threshold` were undocumented. It is compared with the gradient in units of `var` per `per`, so the same front is 0.05 with `per = "km"` and 5e-5 with `per = "m"`. | Documented in `?distance_to_front` and `docs/methods.md`. No change in behaviour, so no regression test. |
| 56 | `R/fronts.R`, `step_front_distance()`; `R/eddies.R`, `distance_to_eddy()` | `terra::distance()` fills every `NA` cell, so cells with no gradient (the outer ring, land) received a front or eddy distance, which read as a measurement. | Fixed: the gradient's mask, or `detect_eddies()`'s `defined` layer, is applied to the distances. Tests: `test-fronts.R`, "distance to a front is NA where the gradient is"; `test-eddies.R`, "distance to an eddy is NA where there was nothing to judge". |
| 57 | `R/eke.R`, `eke()` | A numeric (rolling) reference counts positions in the record, not time, so across a gap it spans more time than elsewhere and anomalies near the gap are measured against a longer, slower mean. Nothing said so. | Fixed: a warning is given when the steps are irregularly spaced (`regular_steps()`). A monthly record on the same day of each month counts as regular. Tests: `test-eke.R`, "a rolling reference warns when the record has gaps" and "a daily record missing a day is irregular". |
| 58 | `R/stratification.R`, `eady_growth_rate()`; `R/eml-registry.R` | `per = "second"` wrote the rate to `eady_growth`, which the registry archives as `perDay`: wrong by a factor of 86400. | Fixed: `per = "second"` writes `eady_growth_per_s`, archived as `perSecond`; either default name is refused for the other unit. Tests: `test-stratification.R`, "each Eady unit is archived under its own unit" and "a name the registry holds for the other unit is refused". |
| 59 | `R/eml-registry.R` | `<name>_frac_residual` from `water_mass_fraction()` matched the `_residual` suffix and was described as a decomposition remainder in the source unit. It is a normalised distance in T-S space. | Fixed: a `_frac_residual` entry, matched first, describes it as dimensionless. Test: `test-eml.R`, "a water-mass residual is not mistaken for a decomposition residual". |
| 60 | `R/shore.R`, `distance_to_shore()`, `shoreline()` | In a projected CRS the `margin`, in degrees, was added to a bounding box in metres. The coastline was cropped to a few metres around the data, and the wrong shore was reported as nearest. | Fixed: the calculation is made in EPSG:4326 and only the result is written back; the input's geometry and CRS are returned unchanged. Test: `test-shore.R`, "a projected CRS gives the same distances as longitude-latitude". |
| 61 | `R/stratification.R`, `buoyancy_frequency()` | A pair of density levels on different conventions (one sigma-theta, one full density) put about 1000 kg/m^3 into the difference and returned a positive N^2 some 300 times too large, with no message. | Fixed: a difference above 100 kg/m^3 anywhere is an error; missing values are ignored by the check. Tests: `test-stratification.R`, "density levels on different conventions are refused" and "missing density does not trip the convention check". |
| 62 | `R/gradient.R`, `R/eddies.R`, `R/fronts.R`; `R/eml-registry.R` | With `per = "m"`, `horizontal_gradient()`, `detect_eddies()`, `distance_to_eddy()` and `distance_to_front()` kept their per-kilometre column names, which the registry archives per kilometre or in kilometres: wrong by a factor of 1000. | Fixed: `per = "m"` writes `<var>_grad_per_m`, `radius_m`, `eddy_dist_m` and `<var>_front_dist_m`, each registered in metres; a name the registry holds for the other unit is refused (`unit_name()`). Tests: `test-eml.R`, "a gradient per metre is archived per metre, not per kilometre" and "a per-kilometre name is refused for a per-metre result"; `test-eddies.R`, "distances and radii in metres carry their own names and units"; `test-fronts.R`, "a front distance in metres is named and archived in metres". |
| 63 | `R/anomaly.R`, `warn_thin_climatology()`; `R/region.R`, `box_anomaly()` | A climatology from two years was accepted silently. Each anomaly is then exactly plus or minus half the difference between the two years. | Fixed: a warning when the thinnest group has two values. Tests: `test-anomaly.R` and `test-indices.R`, "a two-year climatology warns that it only compares the two years". |

## 6. Limitations

- Literature claims were not checked against the papers. Items such as the
  Silver et al. (2023) figures, the Townsend et al. (2015) water-mass
  characterisation and the Grodsky et al. (2025) box are unverified.
- Section transports were not evaluated on real GLORYS data; the extracts that
  `docs/section-*.R` require were not present.
- The Python pipeline was not executed end to end; its quoted statistics were
  not re-derived. Its unit tests (`lcr-pipeline/tests/`, 72 tests) pass.
- The R test suite (`devtools::test()`) passes with no failures. One test is
  skipped by design: it checks a guard that fires only when
  `rnaturalearthhires` is not installed.
- Findings marked "reproduced" rest on one reviewer's snippet unless also
  marked "confirmed".

## 7. Verification performed

| Finding | Check |
|---|---|
| 1 | Code read; summation at `transport.R:101` treats dropped points as zero |
| 2 | Code read at `ftle.R:216-217` |
| 3 | Code read; run on a 60-day daily series, value 31 on days 1 and 10 |
| 4 | Code read at `region.R:65-71` |
| 5, 6, 8 | Code read in `eml-registry.R` and `eml.R` |
| 6 to 37, section 4 | Corrections in section 8 each carry the regression test named there; the full R suite and the pipeline unit tests were run on 2026-12-01 and pass |

## 8. Planned work

Items 1 to 4 (silent wrong values) were corrected after this audit, each with a
regression test that fails on the previous code. See `NEWS.md`. Items 38 to 63
(section 5.4) were corrected on 2026-11-12, and the same change corrects three
earlier items:

| # | Status |
|---|---|
| 4 | Corrected. `box_anomaly()` warns when any cell has a single value in a calendar month, rather than when the box mean does, and averages per-cell anomalies (item 47). |
| 5 | Corrected. Transport, Scotian inflow and channel inflow are archived as `metersSquaredPerSecond`, transport per unit depth. That id is in the standard EML unit dictionary, so no custom declaration is needed. Test: `test-eml.R`, "section transports are archived per unit depth". |
| 12 | Corrected. The thin-climatology warning tests the smallest group, counts values rather than rows, and applies with `detrend = TRUE` (item 48). |

The remaining items of section 5 and the points of section 4 were closed in a
later change. Status is Corrected (the code no longer has the defect),
Documented (the behaviour is unchanged and is stated in the help page and
`docs/methods.md`), or Partial (part corrected, part open). Tests are in
`tests/testthat/` unless a path is given.

| # | Status | Change | Test |
|---|---|---|---|
| 6 | Corrected | The unit of `<var>_tgrad` is `NA` unless given in `units` under the column's own name. The time unit is set by `per` in `temporal_gradient()` and is not recorded in the name, so no unit can be built from it; the source unit omitted the time denominator. | `test-eml.R`, "a temporal gradient is not archived in the unit of its source" |
| 7 | Corrected | `eml_custom_units()` declares any unit composed of a standard or registered unit and a denominator (`PerKilometer`, `PerMeter`, `PerHour`, `PerDay`, `PerMonth`, `PerYear`), with SI parent and multiplier where the quotient is a dictionary unit, and warns about any unit it cannot declare. The dictionary's 195 ids are held in `eml_standard_units()`. | `test-eml.R`, "composed units outside the dictionary are declared", "every unit a suffixed column can take is standard or declared", "a unit nobody can declare is warned about", "the built-in standard unit list is EML's own" |
| 8 | Partial | A unit given in `units` under a column's name now overrides the registry unit for fixed-name columns, and the registry definitions name the function that writes each column. A user's own column named `speed`, `N`, `radius` or `density` with no `units` entry still receives derivoce's description and unit. The README states the exception. | `test-eml.R`, "a unit given for a fixed-name column is used" |
| 9 | Documented | The in-sample selection (Cape Sable on GLORYS January to April 2010, re-checked over 2008 to 2012; Northeast Channel over 2008 to 2012; net inflow among the criteria) is stated in `?scotian_shelf_inflow_section`, `?northeast_channel_section`, the inflow help pages and `docs/methods.md`. No endpoint-jitter sensitivity result exists; it needs GLORYS extracts that were not available. | none |
| 10 | Corrected | Runs shorter than `min_steps` are discarded before `max_gap` joins the survivors, as in Hobday et al. (2016). | `test-heatwave.R`, "min_steps applies before max_gap joins runs, as in Hobday et al." |
| 11 | Partial | Category is assigned from the event's peak and repeated on every row of the event; a `baseline` argument fixes the climatology and threshold to a span of years. The monthly step-function climatology, the absence of a minimum baseline length and the lack of gap interpolation are documented under "Departures from Hobday et al." in `?marine_heatwave`. Not checked against heatwaveR. | `test-heatwave.R`, "category is the event's, from its peak, on every row", "a fixed baseline sets the climatology from those years only", "an unusable baseline is rejected" |
| 13 | Corrected | The seasonal term is fitted only when at least as many residual degrees of freedom remain as it has parameters; a trend of degree `d` needs `d + 2` values. `slope_se` returns the slope's standard error per year, assuming independent residuals. `cell_anomaly(detrend = TRUE)` gives `NA` for a cell with fewer than three values. | `test-decompose.R`, "a seasonal term is not fitted on a residual degree of freedom or two", "the slope comes with its standard error, per year", "a slope standard error is refused for a curved trend", "a trend through as many points as it has parameters is NA"; `test-anomaly.R`, "detrending a cell with too few values for a trend is NA, and says so" |
| 14 | Corrected | A calendar month with no values in a cell no longer stops the fit; its `seasonal` and `residual` are `NA` and its `trend` is defined. | `test-decompose.R`, "a calendar month with no values in a cell does not stop the fit" |
| 15 | Corrected | `integrate_covariate()` gains `min_coverage` (default 1). Below it the total is `NA`; at or above it the mean of the values present is scaled to the whole window. | `test-temporal.R`, "a location missing part of its window is NA, not a partial sum", "min_coverage lets a partly covered window through, scaled up" |
| 16 | Corrected | Each level of `depths` in `buoyancy_frequency()` and `eady_growth_rate()` is a number or the name of a per-row depth column. Rows with no layer are `NA` with a warning; negative depth columns and swapped levels are errors. | `test-stratification.R`, "a depth column gives each cell its own layer thickness", "the Eady shear uses each cell's own layer thickness", "a cell shallower than the upper level is NA and counted", "a depth column that is not a depth is refused" |
| 17 | Corrected | Named endmember values are read by name (`temperature`/`salinity` or the column names); mixed or unrecognised names are errors. Warnings give the number and share of clamped cells and of cells off the mixing line by more than the endmember separation. The example endmembers remain illustrative and uncited; the help page says so. | `test-watermass.R`, "named endmember values are read by name, not by position", "endmember values may be named after the columns", "endmember names that say neither variable are refused", "clamping is reported with the share of cells it changed", "water far off the mixing line is reported even without residual", "water on the line between the endmembers raises no warning" |
| 18 | Corrected | `ftle()` and `fsle()` warn when fewer than half the points have a value, stating the usable fraction and the rule. `residence_time()` warns when half or more of its particles reach the record end. | `test-lagrangian-domain.R`, "a field with most points answered is not warned about", "a field with fewer than half its points answered is warned about", "the warning reports the usable fraction and the rule it applied" |
| 19 | Corrected | `eke()` warns when a `"record"` or `"climatology"` reference rests on one value. A rolling window holding only the current step gives `NA`. The bias toward zero at the record ends is documented in `?eke`. | `test-eke.R`, "a reference built from one value warns that EKE is exactly zero", "a rolling window holding only the current step is NA, not zero" |
| 20 | Corrected | The FSLE crossing time is interpolated within the step, linearly in the log of separation. | `test-fsle.R`, "the crossing time is interpolated between steps, not rounded up to one" |
| 21 | Corrected | `residence_time()` adds `<name>_censored` (1 still inside at `max_days`, 0 left, `NA` where the value is `NA`), archived as a nominal flag. The censoring warning still fires above 10%. Exit is still detected once per step. | `test-residence.R`, "censored values are marked in their own column"; `test-eml.R`, "the residence censoring flag is described as a flag" |
| 22 | Corrected | `distance_to_front()` and `front_frequency()` gain `min_gradient`. By default the quantile cutoff is raised to 1.5 times the median gradient, and the functions warn when that leaves a step with no front. The factor is not calibrated against observed fronts. | `test-fronts.R`, "a field without gradient contrast has no fronts by default", "min_gradient = 0 restores the plain quantile rule", "an absolute min_gradient removes fronts weaker than it", "a real front is unaffected by the default contrast floor", "min_gradient is validated"; `test-persistence.R`, "a field without gradient contrast is never frontal by default" |
| 23 | Corrected | Polarity is the sign of the patch mean of vorticity times the sign of latitude. A projected grid is transformed to find latitude; a grid with no CRS is an error. | `test-eddies.R`, "polarity is cyclonic by hemisphere, not by direction of turning" |
| 24 | Corrected | The transport help pages and `docs/methods.md` give the current score pair, normals of about 259 degrees (Cape Sable) and 290 degrees (Northeast Channel), and the current Channel depth profile (60 to 253 to 73 m). | `test-transport.R`, "the section normals are the bearings their documentation states" |
| 25 | Corrected | Every pipeline script defaults to `--depth 47.374`. Cache files are named with a digest of box, dataset, variables and depth band, and files under the old unkeyed name are ignored. The output column is `LCR_extended`, every row carries `validation = unvalidated`, and a JSON file beside it records status, parameters, regions, git commit and package versions; `run_record.py` records parameters and versions. | In `lcr-pipeline/tests/`: `test_fetch.py` (`test_a_box_change_changes_the_name`, `test_a_file_fetched_for_another_box_is_not_reused`, `test_a_file_under_the_old_unkeyed_name_is_not_reused`, `test_default_is_the_working_level`, `test_no_entry_point_defaults_to_the_surface`); `test_track.py` (`test_the_index_column_is_named_as_the_readme_says`, `test_every_row_is_marked_unvalidated`, `test_metadata_records_status_parameters_and_versions`); `test_run_record.py` (`test_the_record_carries_parameters_and_versions`); `test_validate.py` (`test_reads_the_lcr_extended_column`) |
| 26 | Corrected | `docs/lcr-extension-experiment.md` discusses the detrended correlation (r = -0.334) beside the headline: it is negative, keeps the annual cycle, falls to r = -0.051 when the cycle is also removed, and does not change the verdict. | none (documentation) |
| 27 | Corrected | The workflow triggers include `vignettes/**`, `man/**`, `NEWS.md` and `lcr-pipeline/**`; the reusable workflow and its engine are pinned to commit `b1d614f`; registry rows for Ramp et al. (1985) and Townsend et al. (2015) are added to `tools/citations.csv`; the vignette says to run `gh workflow run check-citations` in place of the missing script. | none (configuration) |
| 28 | Documented | The omitted curvature terms and their magnitude (about 7e-8 per second at 43 N for 0.5 m/s) are stated in `?flow_deformation` and `docs/methods.md`. | none |
| 29 | Corrected | Cells outside the central-difference stencil are `NA` weights, so a missing diagonal neighbour no longer removes a cell. | `test-gradient.R`, "a missing diagonal neighbour does not remove a cell" |
| 30 | Documented | The comment and `docs/methods.md` now call 111320 m per degree the WGS84 equatorial-radius value (0.11% above the mean-radius 111195 m). The constant is unchanged; it is used in `gradient.R`, `checks.R` and the Lagrangian and transport code, so distances agree across the package. | none |
| 31 | Corrected | `cumulative` is summed on `intensity`, so it is negative for a cold spell. | `test-heatwave.R`, "a cold spell's cumulative intensity has the sign of its intensity" |
| 32 | Corrected | Month and year pairs are scaled by whole months (item 43). Other pairs divide elapsed days by a mean unit length, which is documented. | `test-gradient.R`, "a monthly change is scaled to a year by whole months, not days" |
| 33 | Documented | `?distance_to_shore` states great-circle distance on a sphere of radius 6371 km (within about 0.5% of the ellipsoid), and that the distance is unsigned. | `test-shore.R`, "distance is great-circle on a sphere, as documented", "distance is unsigned: a point on land is not negative" |
| 34 | Documented | The clamp of eigenvalues below 1, and that a zero FTLE covers both no deformation and net contraction, are stated under "Values of zero" in `?ftle`. | none |
| 35 | Corrected | `eady_growth_rate()` takes latitude in degrees whatever the CRS and refuses points with no CRS. | `test-stratification.R`, "the Eady rate uses latitude in degrees whatever the CRS", "the Eady rate refuses points with no CRS" |
| 36 | Corrected | `inst/CITATION` takes the year from the installed version's `Date`, `Date/Publication` or `Packaged` field, not from the clock. | `test-citation.R`, "the citation year comes from the package, not the clock" |
| 37 | Corrected | The measurement scale follows the quantity: interval for Celsius, `SSH`, `ASPECT`, sigma-theta and level-keeping derivations of these; nominal for flags and logical columns; ordinal for `mhw_category`; ratio otherwise. Labels carry a `textDomain` and no unit. | `test-eml.R`, "the measurement scale follows the quantity, not the storage type", "a logical column is a nominal flag, and its class agrees" |

Section 4:

| Point | Status | Change |
|---|---|---|
| 1. No product returns a spread | Partial | `decompose_covariate()` returns `slope_se`; `residence_time()` returns a censoring flag; `water_mass_fraction()` reports clamped and off-line cells; `box_anomaly()` and `integrate_covariate()` return `NA` below `min_coverage`. Transport, front frequency, water-mass fraction and the climatology baselines remain point estimates with no spread. |
| 2. Warnings depend on `NA` | Corrected | Frozen-flow advection returns `NA` (items 2 and 50); one-year and two-year climatologies warn (items 4, 12, 48, 63); look-ahead windows are removed (item 3); a degenerate EKE reference warns (item 19); a detrended anomaly from too few values is `NA` (item 13). |
| 3. Warning thresholds are coarse | Corrected | Lagrangian warnings fire below half usable and state the fraction (item 18); the instability and Eady warnings fire at any affected cell with its count and share (`test-stratification.R`, "a few unstable cells are reported, with their count and share", "a few cells with no growth rate are reported, with their share", "missing stratification is not reported as instability"); the climatology warning tests the smallest group (item 48). |
| 4. Input provenance is not detected | Open | Unchanged. Resampled, gap-filled and monthly-mean inputs are still accepted; irregular spacing is warned of only by `eke()` with a rolling reference (item 57). |
| 5. Units are assumed | Partial | Every function that takes velocity warns when the 99th percentile speed exceeds 5 m/s, the signature of cm/s (`warn_velocity_units()`; `test-input-checks.R`, "velocity in cm/s is caught, and m/s passes"). Temperature and salinity outside sea water were already warned of by `potential_density()`, and `water_mass_fraction()` reports such values as clamped. A depth column with negative values is refused by `buoyancy_frequency()` and `eady_growth_rate()` (item 16). Covariates passed to the generic functions (gradients, lags, anomalies, heatwaves) carry whatever unit they arrive in, and none is checked. |
| 6. The LCR pipeline reports its failure well | Corrected | The exceptions, items 25 to 27, are corrected. |

Remaining: nothing from sections 4 and 5 except the partial and open entries
above. These are item 8 (a user column under a registry name with no `units`
entry still takes derivoce's description), item 11 (monthly climatology, no
minimum baseline length, no gap interpolation, no comparison with heatwaveR),
section 4 point 1 (most products still return no spread), and section 4 points
4 and 5 (input provenance and units are not checked). The documented items 9,
28, 30, 33 and 34 are unchanged in behaviour; item 9 needs an endpoint-jitter
sensitivity result on GLORYS extracts. Each fix should add a test that
reproduces the defect first.

The item 2 correction has one consequence for users: the last steps of a
record, within `integration_days` of its end, now return `NA` for `ftle()`.
Item 50 extends it: a record of a single time step returns `NA` throughout from
`ftle()`, `fsle()` and `residence_time()`.

## 9. References

Belkin and O'Reilly (2009); d'Ovidio et al. (2004); Eady (1949); Haller
(2015); Hobday et al. (2016, 2018); Isern-Fontanet et al. (2003); Lindzen and
Farrell (1980); Okubo (1970); Ramp et al. (1985); Townsend et al. (2015);
UNESCO (1983); Weiss (1991). Full entries are in
`vignettes/derivoce.Rmd`.
