# Changelog

## derivoce (development version)

- New article, “What to cite”
  ([`vignette("citing")`](https://camilleross.org/derivoce/articles/citing.md)).
  It maps each function to the paper it follows, and gives the data and
  software citations that go with the covariates.

## derivoce 0.3.0

### Stable and experimental functions

- The exported functions are now divided into stable and experimental.
  The experimental ones are
  [`decompose_covariate()`](https://camilleross.org/derivoce/reference/decompose_covariate.md),
  [`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md),
  [`distance_to_eddy()`](https://camilleross.org/derivoce/reference/distance_to_eddy.md),
  [`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md),
  [`eady_growth_rate()`](https://camilleross.org/derivoce/reference/eady_growth_rate.md),
  [`eastern_gom_box()`](https://camilleross.org/derivoce/reference/eastern_gom_box.md),
  [`eastern_gom_salinity()`](https://camilleross.org/derivoce/reference/eastern_gom_salinity.md),
  [`front_frequency()`](https://camilleross.org/derivoce/reference/front_frequency.md),
  [`fsle()`](https://camilleross.org/derivoce/reference/fsle.md),
  [`ftle()`](https://camilleross.org/derivoce/reference/ftle.md),
  [`marine_heatwave()`](https://camilleross.org/derivoce/reference/marine_heatwave.md),
  [`northeast_channel_inflow()`](https://camilleross.org/derivoce/reference/northeast_channel_inflow.md),
  [`northeast_channel_section()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow_section.md),
  [`residence_time()`](https://camilleross.org/derivoce/reference/residence_time.md),
  [`scotian_shelf_inflow()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow.md),
  [`scotian_shelf_inflow_section()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow_section.md),
  [`section_transport()`](https://camilleross.org/derivoce/reference/section_transport.md)
  and
  [`water_mass_fraction()`](https://camilleross.org/derivoce/reference/water_mass_fraction.md).
  Their methods involve choices or tuning not yet validated against a
  reference. Their arguments and results may change. \* Each says why in
  an “Experimental” section of its help page. They form their own group
  in the reference index, and the first call of each in a session prints
  a note. `options(derivoce.quiet_experimental = TRUE)` silences it. \*
  New
  [`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md)
  lists them. \* The README, the vignettes and `docs/methods.md` invite
  contributions, especially validations and fixes for the experimental
  functions.

### The rest of the audit

Every remaining item of `docs/audit.md` sections 4 and 5 is now
corrected, documented, or (items 6 and 8) partly corrected with the
remainder stated. Each correction has a test that fails on the previous
code.

#### Changed results

- [`marine_heatwave()`](https://camilleross.org/derivoce/reference/marine_heatwave.md)
  applies `min_steps` before `max_gap` joins runs, as Hobday et
  al. (2016) do. Short runs no longer combine into an event. `category`
  is the event’s, from its peak, on every row of it. A cold spell’s
  `cumulative` intensity is negative like its `intensity`. New
  `baseline = c(first, last)` sets the climatology from those years
  only. \*
  [`integrate_covariate()`](https://camilleross.org/derivoce/reference/integrate_covariate.md)
  returns `NA` where a location is missing part of its window, rather
  than adding the gap as zero. New `min_coverage` (default 1) admits
  partly covered windows, scaled up to the whole window. \*
  [`decompose_covariate()`](https://camilleross.org/derivoce/reference/decompose_covariate.md)
  fits the seasonal term only where the residual degrees of freedom at
  least match it, needs `degree + 2` values for a trend, returns a new
  `slope_se`, and no longer stops when a calendar month is missing for a
  cell. That month’s seasonal term and residual are `NA`. \*
  [`horizontal_gradient()`](https://camilleross.org/derivoce/reference/horizontal_gradient.md)
  no longer loses a cell whose diagonal neighbour is `NA`. The central
  differences never used it. \*
  [`fsle()`](https://camilleross.org/derivoce/reference/fsle.md) places
  the crossing time within the step by interpolation, which removes a
  bias toward low exponents that was largest for short crossings.
  *[`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md)
  and `distance_to_eddy(polarity = )` take polarity from vorticity times
  the sign of latitude. Cyclonic is now correct in the Southern
  Hemisphere.*
  [`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md)
  and
  [`front_frequency()`](https://camilleross.org/derivoce/reference/front_frequency.md)
  gain `min_gradient`. By default the quantile cutoff is raised to 1.5
  times the median gradient. A field with no frontal contrast then has
  no fronts and says so, instead of scoring about 9% of its cells as
  frontal. `min_gradient = 0` restores the previous rule. \*
  [`eke()`](https://camilleross.org/derivoce/reference/eke.md) returns
  `NA` where a rolling window holds only the current step, and warns
  when a reference is built from a single value. \*
  [`water_mass_fraction()`](https://camilleross.org/derivoce/reference/water_mass_fraction.md)
  reads named endmember values by name. Their order no longer matters.
  It warns with a count when cells are clamped or lie off the mixing
  line. \*
  [`buoyancy_frequency()`](https://camilleross.org/derivoce/reference/buoyancy_frequency.md)
  and
  [`eady_growth_rate()`](https://camilleross.org/derivoce/reference/eady_growth_rate.md)
  accept a depth column in `depths`, as in
  `depths = c(0, "BOTTOM_DEPTH")`. Each cell then has its own layer. A
  cell shallower than the upper level is `NA`.
  [`eady_growth_rate()`](https://camilleross.org/derivoce/reference/eady_growth_rate.md)
  takes latitude in degrees whatever the CRS, and refuses points with
  none.

#### New output

- [`residence_time()`](https://camilleross.org/derivoce/reference/residence_time.md)
  adds `<name>_censored`. It is 1 where the particle was still inside at
  `max_days`. The residence time is then a lower bound. \*
  [`decompose_covariate()`](https://camilleross.org/derivoce/reference/decompose_covariate.md)
  adds `<var>_slope_se` by default.

#### Warnings

- [`ftle()`](https://camilleross.org/derivoce/reference/ftle.md),
  [`fsle()`](https://camilleross.org/derivoce/reference/fsle.md) and
  [`residence_time()`](https://camilleross.org/derivoce/reference/residence_time.md)
  warn once fewer than half their points have a value, and give the
  usable share. They waited for 90% `NA`. *Every function that takes
  velocity warns when speeds look like cm/s rather than m/s. The test is
  a 99th percentile above 5 m/s, which no ocean current reaches.* The
  instability and Eady warnings fire on any affected cell and give the
  count and share, rather than waiting for 10% of cells.

#### Metadata

- [`eml_attributes()`](https://camilleross.org/derivoce/reference/eml_attributes.md)
  gives each column a measurement scale by what it holds. Celsius, sea
  surface height and sigma-theta, and their lags and trailing summaries,
  are interval. Flags such as `in_eddy`, `polarity`, `mhw_event` and
  `_censored` are nominal. Those also lose their unit and become
  `"character"` in
  [`eml_col_classes()`](https://camilleross.org/derivoce/reference/eml_col_classes.md).
  `mhw_category` is ordinal. Everything else is ratio. Every column used
  to be ratio. \*
  [`eml_custom_units()`](https://camilleross.org/derivoce/reference/eml_custom_units.md)
  declares composed units outside EML’s dictionary, such as
  `metersPerSecondPerKilometer`. The document then validates. It warns
  about any unit it cannot declare. \* A unit given in `units` under a
  column’s own name overrides the registry. \* `<var>_tgrad` is archived
  with no unit unless one is given in `units`. Its name carries no time
  unit, and the source unit it was given was wrong. \* New registry
  entries for `_slope_se` and `_censored`.

#### Documentation and housekeeping

- Help pages state how the named sections were chosen and what that
  means, the deformation curvature terms that are omitted, why some FTLE
  values are zero, and that shore distance is great-circle on a sphere
  and unsigned. *`citation("derivoce")` takes its year from the package,
  not the clock.* The LCR pipeline defaults to the 47 m level, keys
  cached velocity files by box and depth, writes `LCR_extended` marked
  as unvalidated with a JSON record of parameters and versions, and
  merges only the requested years. \* The citation check runs on changes
  to `man/`, `vignettes/`, `NEWS.md` and `lcr-pipeline/`, is pinned to a
  commit, and its registry lists Ramp et al. (1985) and Townsend et
  al. (2015).

### Calendar time only

Every function that looks back in time now counts in calendar units.
None has a default unit. Counting positions in the record
(`by = "step"`) is removed. Across a gap it reaches the wrong month
without saying so. A “one-month” lag could silently be a two-month one.

- [`lag_covariate()`](https://camilleross.org/derivoce/reference/lag_covariate.md),
  [`rolling_covariate()`](https://camilleross.org/derivoce/reference/rolling_covariate.md)
  and
  [`temporal_gradient()`](https://camilleross.org/derivoce/reference/temporal_gradient.md)
  require `by`, one of `"hour"`, `"day"`, `"month"` or `"year"`.
  [`front_frequency()`](https://camilleross.org/derivoce/reference/front_frequency.md)
  requires it when `n` is given. Omitting it, or passing `"step"`, is an
  error that says why. This is a breaking change. Calls that relied on
  the old default must now name the unit. \* Default column names always
  carry the unit: `SST_lag1month`, `SST_mean3month`. Previously a
  position count gave `SST_lag1` and `SST_mean3`. \*
  [`temporal_gradient()`](https://camilleross.org/derivoce/reference/temporal_gradient.md)
  takes the lag unit as `by` and expresses the rate `per` that unit by
  default. A monthly gradient is then exactly per month. A step with no
  predecessor one calendar unit earlier is `NA`, where a gap used to
  give a rate quietly spanning two months. `per = "month"` also no
  longer divides by 30.4375 days when `by = "month"`. That had made it
  about 5% off. \* `"hour"` is a calendar unit, for sub-daily records
  that used to be lagged by position. \*
  [`integrate_covariate()`](https://camilleross.org/derivoce/reference/integrate_covariate.md)
  with a numeric `window` still counts steps.

### Silent wrong values

Four functions returned a plausible number where the right answer was a
warning or an `NA`. Each now has a test that fails on the old behaviour.

- [`section_transport()`](https://camilleross.org/derivoce/reference/section_transport.md)
  and the indices built on it summed only the sample points that had a
  velocity. That counts the dropped ones as zero flow. For example, a
  uniform flow across a section with a third of its points off the data
  returned two thirds of the transport, with no sign anything was
  missing. The documentation said dropped points were not counted as
  zero. The flow over the surviving points is now scaled to the whole
  section. The `min_coverage` rule is unchanged. \*
  [`ftle()`](https://camilleross.org/derivoce/reference/ftle.md),
  [`fsle()`](https://camilleross.org/derivoce/reference/fsle.md) and
  [`residence_time()`](https://camilleross.org/derivoce/reference/residence_time.md)
  held the first or last velocity field steady once a particle ran past
  either end of the record. They returned finite values that were
  steady-flow results rather than the record’s. Nothing could flag them
  because they were not `NA`. Past the record there is now no flow.
  [`ftle()`](https://camilleross.org/derivoce/reference/ftle.md) is `NA`
  for steps within `integration_days` of the end of the series (the
  start, for a backward run).
  [`fsle()`](https://camilleross.org/derivoce/reference/fsle.md) and
  [`residence_time()`](https://camilleross.org/derivoce/reference/residence_time.md)
  count those particles apart from ones that left the domain. Each
  diagnosis names its own cause. A particle that answers before the
  record ends keeps its answer. A series shorter than the integration
  time now returns `NA` and warns, where before it returned numbers.
  *[`rolling_covariate()`](https://camilleross.org/derivoce/reference/rolling_covariate.md)
  with `by = "month"` or `"year"` on a record finer than monthly counted
  the later days of the current month. A daily series’ monthly maximum
  on the 1st included the whole month. The window is trailing. It
  reaches back by calendar month and stops at the current step. Monthly
  records are unchanged.* `box_anomaly(reference = "climatology")` on a
  record with one value per calendar month returned an anomaly of
  exactly zero for every step. It now warns, as
  [`cell_anomaly()`](https://camilleross.org/derivoce/reference/cell_anomaly.md)
  already did.

### Inputs that used to be guessed at

- A location that appears more than once within one time step, as two
  depth levels in long data do, is now an error that says to filter to
  one level. Gridded functions kept the last copy. The lag, rolling,
  [`front_frequency()`](https://camilleross.org/derivoce/reference/front_frequency.md),
  [`eke()`](https://camilleross.org/derivoce/reference/eke.md) and
  [`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md)
  functions kept the first. Both did so silently. *A row with `NA` in
  `YEAR`, `MONTH`, `DAY` or `HOUR` now belongs to no time step. Every
  derived column is `NA` for it, with one warning giving the count. Such
  a row used to form a step of its own and be lagged against itself. Its
  lag was its own value and its temporal gradient exactly zero.
  [`horizontal_gradient()`](https://camilleross.org/derivoce/reference/horizontal_gradient.md)
  stopped with a misleading error.* A lattice missing a whole row or
  column at some step is accepted. The missing cells are `NA`. It used
  to be rejected as irregular. \* Input with no coordinate reference
  system stops with a clear message. \*
  [`integrate_covariate()`](https://camilleross.org/derivoce/reference/integrate_covariate.md)
  requires a numeric `window` to be a whole number of at least 1. A
  fractional window used to build fractional step indices.

### More silent wrong values

- [`rolling_covariate()`](https://camilleross.org/derivoce/reference/rolling_covariate.md)
  and
  [`front_frequency()`](https://camilleross.org/derivoce/reference/front_frequency.md)
  with `by = "hour"` or `"day"` on sub-daily data pulled one extra
  earlier step into about a third of windows through floating-point
  rounding. Windows are now counted in whole hours.
  *[`temporal_gradient()`](https://camilleross.org/derivoce/reference/temporal_gradient.md)
  between months and years (`by = "month", per = "year"` and the
  reverse) scales by exactly 12. A steady +1 per month used to come out
  between 11.78 and 13.04 per year.*
  [`marine_heatwave()`](https://camilleross.org/derivoce/reference/marine_heatwave.md)
  discarded an entire event when one cell lacked a step inside it, and
  ran events through steps missing from the whole record. Adjacency is
  now judged in calendar time. A gap splits an event, `min_steps`
  applies to each piece, and `max_gap` never bridges a missing step.
  Durations can get shorter and event counts go up.
  *[`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md)
  and
  [`eastern_gom_salinity()`](https://camilleross.org/derivoce/reference/eastern_gom_salinity.md)
  averaged whichever cells were present. A cell dropping out moved the
  index. Each cell’s departure from its own reference is now averaged
  instead. A new `min_coverage` (default 0.5) makes a step `NA` when
  less than that fraction of the box’s cells is present. Results with
  full coverage are unchanged. A step with no cells is `NA`, not `NaN`.
  `reference = "none"` still averages raw values.* The thin-climatology
  warnings of
  [`cell_anomaly()`](https://camilleross.org/derivoce/reference/cell_anomaly.md)
  and
  [`marine_heatwave()`](https://camilleross.org/derivoce/reference/marine_heatwave.md)
  counted rows rather than values, and tested the best-covered group.
  They now warn when any cell or calendar month has few non-missing
  values, per variable, and also under `detrend = TRUE`. \*
  [`cell_anomaly()`](https://camilleross.org/derivoce/reference/cell_anomaly.md)
  and
  [`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md)
  also warn when a climatology group has only two values. Each anomaly
  is then plus or minus half the difference between the two years, a
  comparison of two years rather than a departure from a typical state.
  \* [`ftle()`](https://camilleross.org/derivoce/reference/ftle.md),
  [`fsle()`](https://camilleross.org/derivoce/reference/fsle.md) and
  [`residence_time()`](https://camilleross.org/derivoce/reference/residence_time.md)
  held a single-step record steady over the whole window. A one-step
  record now returns `NA` with a warning. \* Particles crossed land.
  Bilinear sampling filled a land cell from its water neighbours. A
  one-cell coastline or island was no barrier. Velocity is now `NA`
  wherever land contributes to the interpolation and outside the hull of
  cell centres. Results within half a cell of a coast or of the domain
  edge become `NA`. The
  [`ftle()`](https://camilleross.org/derivoce/reference/ftle.md) warning
  separates particles that left the field or ran aground from those that
  ran past the record. \*
  [`distance_to_contour()`](https://camilleross.org/derivoce/reference/distance_to_contour.md)
  and
  [`distance_to_isobath()`](https://camilleross.org/derivoce/reference/distance_to_isobath.md)
  marked whole cells either side of the crossing as contour. Distances
  were short by about half a cell. They now measure to the interpolated
  contour line. A level equal to the field minimum or maximum is found
  rather than `NA`.
  *[`distance_to_eddy()`](https://camilleross.org/derivoce/reference/distance_to_eddy.md)
  and
  [`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md)
  are `NA` where their input is, on land and the outer ring, instead of
  a finite distance.*
  [`distance_to_shore()`](https://camilleross.org/derivoce/reference/distance_to_shore.md)
  on a projected CRS added the degree `margin` in metres and returned
  wrong distances. Points are now worked in EPSG:4326 and the object is
  returned in its own CRS. \*
  [`buoyancy_frequency()`](https://camilleross.org/derivoce/reference/buoyancy_frequency.md)
  stops when the two density levels differ by more than 100 kg/m^3. That
  means sigma-theta was paired with full density. \*
  [`eke()`](https://camilleross.org/derivoce/reference/eke.md) with a
  numeric `reference` warns when steps are irregularly spaced. The
  rolling mean counts steps. \*
  [`fsle()`](https://camilleross.org/derivoce/reference/fsle.md) rejects
  a `step_hours` longer than `max_days`, as
  [`ftle()`](https://camilleross.org/derivoce/reference/ftle.md) does.

### Metadata

- `eady_growth_rate(per = "second")` names its column
  `eady_growth_per_s`, archived as `perSecond`. It was `eady_growth`,
  archived as `perDay`, 86400 times off. Code that read `eady_growth`
  after `per = "second"` must change. *`transport`, `scotian_inflow` and
  `channel_inflow` are archived as `metersSquaredPerSecond`, transport
  per unit depth, not `cubicMetersPerSecond`.*
  `water_mass_fraction(residual = TRUE)`’s `<name>_frac_residual` column
  has its own dimensionless entry. It was described as a decomposition
  residual. \* With `per = "m"`,
  [`horizontal_gradient()`](https://camilleross.org/derivoce/reference/horizontal_gradient.md),
  [`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md),
  [`distance_to_eddy()`](https://camilleross.org/derivoce/reference/distance_to_eddy.md)
  and
  [`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md)
  write `<var>_grad_per_m`, `radius_m`, `eddy_dist_m` and
  `<var>_front_dist_m`, archived in metres. They used the per-kilometre
  names, which
  [`eml_attributes()`](https://camilleross.org/derivoce/reference/eml_attributes.md)
  described per kilometre, 1000 times off. A per-kilometre name is
  refused with `per = "m"`. Code that read the old names after
  `per = "m"` must change. \*
  [`front_frequency()`](https://camilleross.org/derivoce/reference/front_frequency.md)’s
  `threshold` is documented as being in `var` units per `per`.

### Eddies

- [`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md)
  reported `in_eddy = 0` where there was no velocity to judge. That is
  the same value a cell gets when it was measured and found not to be an
  eddy. Over a masked product every land cell arrived as a confident
  absence, indistinguishable downstream from a real one. So did the
  outermost ring of the grid, where the central difference has no
  neighbours. `okubo_weiss`, `polarity` and `radius` were already `NA`
  in both places. Only `in_eddy` disagreed. It is now `NA` there too,
  and 0 only where there was something to judge and it was not an eddy.
  \*
  [`?detect_eddies`](https://camilleross.org/derivoce/reference/detect_eddies.md)
  now says what `radius` does and does not measure. The threshold is a
  multiple of the standard deviation of Okubo-Weiss for the whole time
  step. It is one absolute level applied to every eddy at once. A strong
  eddy loses almost nothing of its core to it, and a weak one loses
  most. Two eddies of the same physical size can report very different
  radii if one is spinning faster. On Gaussian vortices with 25 to 60 km
  cores, moving `threshold` from 0.05 to 1.5 changes the strongest
  eddy’s radius by 3 percent and the weakest by more than half. Hold
  `threshold` fixed across anything being compared. Read `radius` as an
  index rather than a measurement.

### Fixes

- [`flow_deformation()`](https://camilleross.org/derivoce/reference/flow_deformation.md)
  failed on a projected grid whatever `measures` asked for. All seven
  layers were built and then subset. `rossby` was computed on every
  call.
  [`coriolis()`](https://camilleross.org/derivoce/reference/coriolis.md)
  stopped for want of a latitude. A request for vorticity alone died
  citing a measure the caller had not named. Only the requested measures
  are evaluated now, and `rossby` is the only one a projected grid
  refuses.

### Documentation

- The package is titled and described by what it computes rather than by
  one use for it. Nothing here is specific to species distribution
  models. It takes gridded ocean data in and returns derived columns.
  What happens next is the caller’s business.

## derivoce 0.2.0

### Works with every datamatch source

datamatch now serves seven sources: Copernicus Marine, HYCOM, CCMP
winds, FVCOM, ERDDAP, seafloor terrain and climate indices. The
documentation here described only the first. It now describes the shape
rather than the product. What the package has always actually required
is one row per location and time step.

- The one real distinction is grid geometry, not provenance. Spatial
  derivations need a regular lon/lat lattice, which Copernicus, HYCOM,
  CCMP and most ERDDAP grids give. `accessFVCOM()` returns an
  unstructured mesh, whose nodes are irregularly spaced by design. Those
  derivations refuse it. Every temporal derivation, plus
  [`potential_density()`](https://camilleross.org/derivoce/reference/potential_density.md),
  [`distance_to_shore()`](https://camilleross.org/derivoce/reference/distance_to_shore.md),
  [`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md),
  [`index_series()`](https://camilleross.org/derivoce/reference/index_series.md)
  and the EML helpers, works on a mesh unchanged. README and
  [`?rasterize_step`](https://camilleross.org/derivoce/reference/rasterize_step.md)
  set this out, and tests pin it. \* That refusal used to arrive as
  terra’s “error in evaluating the argument ‘x’”. The grid was passed to
  the derivation as a promise and failed inside terra rather than before
  it. It is now forced first. The explanation survives. The explanation
  also names the mesh case and points at `datamatch::upscale_grid()`. \*
  Sub-daily data works. `accessCCMP(frequency = "6hourly")` and
  `accessHYCOM(frequency = "3hourly")` return an `HOUR` column. This
  package’s copy of
  [`time_columns()`](https://camilleross.org/derivoce/reference/time_columns.md)
  had fallen behind datamatch’s, which includes it. The failure was
  silent and severe. The hours of a day collapsed into one time step.
  Gradients rasterized whichever hour wrote last, lags drew from an
  arbitrary hour, the Lagrangian functions would have interpolated
  between duplicate times, and `HOUR` itself was swept up as a
  covariate. Hours are now distinct steps throughout. Calendar lags land
  on the same hour of the earlier day or month. Rolling day-windows
  trail from the instant rather than sweeping in later hours of the
  current day.
  [`index_series()`](https://camilleross.org/derivoce/reference/index_series.md)
  keeps the hour. A test now compares
  [`covariate_columns()`](https://camilleross.org/derivoce/reference/covariate_columns.md)
  behaviourally against datamatch’s own whenever datamatch is installed.
  This particular drift cannot recur unnoticed. \*
  [`eml_attributes()`](https://camilleross.org/derivoce/reference/eml_attributes.md)
  knows the units of all 44 variables across the seven sources,
  including CCMP winds, HYCOM bottom velocities, and FVCOM’s
  depth-averaged velocities, surface fluxes and wind stress. \* Two
  things this documentation had recorded as impossible are not any more.
  Wind stress is served (`TAUX`, `TAUY`, `TAU`). So is bottom salinity
  (`BOTS`), which makes a surface-to-bottom *density* difference
  available where only a temperature difference was before.
  `docs/methods.md` records both corrections rather than quietly editing
  them away.

Seven new derivations, none of which need any input `datamatch`’s access
functions do not already serve.

### Anomalies and extremes

- [`cell_anomaly()`](https://camilleross.org/derivoce/reference/cell_anomaly.md)
  removes each cell’s own mean, leaving the departure rather than the
  geography. It is the cell-wise counterpart of
  [`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md).
  `standardize = TRUE` gives a z-score, comparable across places of
  different variability at the cost of the magnitude. \*
  [`cell_anomaly()`](https://camilleross.org/derivoce/reference/cell_anomaly.md)
  gains `detrend`, which removes a fitted linear trend as well as the
  mean. In a warming shelf sea an anomaly that still contains the trend
  largely encodes which year it is. A model given it will fit the trend
  and appear to have learned something about temperature. \*
  [`decompose_covariate()`](https://camilleross.org/derivoce/reference/decompose_covariate.md)
  splits each cell’s series into a centred trend, a repeating seasonal
  cycle, a residual, and optionally the slope in units per year,
  additively so that `value = mean + trend + seasonal + residual`. The
  trend and the cycle are estimated in one fit rather than sequentially.
  Taken one after the other, each absorbs part of the other. A series
  containing nothing but a seasonal cycle acquires a spurious trend
  worth a few percent of its amplitude. \*
  [`index_series()`](https://camilleross.org/derivoce/reference/index_series.md)
  collapses a broadcast per-step column back to one row per time step,
  for plotting or export. It refuses a column that varies within a step.
  Collapsing a map would keep one arbitrary cell and discard the
  pattern.
  - [`marine_heatwave()`](https://camilleross.org/derivoce/reference/marine_heatwave.md)
    implements Hobday et al. (2016, 2018): a percentile threshold on
    each cell’s own seasonal climatology, events as runs of consecutive
    exceeding steps, and intensity, duration, cumulative intensity and
    the four categories. `direction = "cold"` gives cold spells.

Both used to fail silently given too little history. A monthly
climatology over one year is exactly zero everywhere, and a 90th
percentile over three values is the largest of the three. Both now warn
and say which way out applies.

### Flow structure

- [`flow_deformation()`](https://camilleross.org/derivoce/reference/flow_deformation.md)
  gives vorticity, divergence, the two strain components and their
  magnitude, the Okubo-Weiss parameter, and the Rossby number. It fills
  the gap between
  [`eke()`](https://camilleross.org/derivoce/reference/eke.md), which
  needs a series, and
  [`ftle()`](https://camilleross.org/derivoce/reference/ftle.md)/[`fsle()`](https://camilleross.org/derivoce/reference/fsle.md),
  which need trajectories. \*
  [`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md)
  identifies eddies as objects rather than as a field, by the
  Okubo-Weiss criterion of Isern-Fontanet et al. (2003), and reports
  whether a cell is inside one, which way it turns, and how big it is.
  Polarity matters ecologically. Cyclonic cores upwell and anticyclonic
  ones downwell. A covariate that only says “eddy” averages two opposite
  things together. \*
  [`distance_to_eddy()`](https://camilleross.org/derivoce/reference/distance_to_eddy.md)
  joins the `distance_to_*` family, optionally restricted to one
  polarity. \*
  [`residence_time()`](https://camilleross.org/derivoce/reference/residence_time.md)
  releases a particle at every point in a box and measures how long it
  stays, forward or backward. The result is right-censored at
  `max_days`, which the documentation and a warning both insist on.
  Averaging the column biases it downwards, most severely at the most
  retentive sites. \*
  [`front_frequency()`](https://camilleross.org/derivoce/reference/front_frequency.md)
  measures how reliably a place is frontal, where
  [`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md)
  measures how far one was at a moment.

### Water properties and history

- [`potential_density()`](https://camilleross.org/derivoce/reference/potential_density.md)
  is the UNESCO (1983) one-atmosphere equation of state, reproducing the
  published check values to within 5e-6 kg/m^3.
  *[`buoyancy_frequency()`](https://camilleross.org/derivoce/reference/buoyancy_frequency.md)
  computes N^2 between two depths, the stratification measure
  [`vertical_gradient()`](https://camilleross.org/derivoce/reference/vertical_gradient.md)
  only approximates with a temperature difference. That matters where
  salinity varies. For example, Scotian Shelf inflow is fresh enough to
  stratify water barely warmer at the surface.*
  [`eady_growth_rate()`](https://camilleross.org/derivoce/reference/eady_growth_rate.md)
  gives the growth rate of baroclinic instability, after Eady (1949) in
  the maximum-growth form of Lindzen and Farrell (1980). It complements
  [`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md).
  That function finds eddies that exist. This one finds where conditions
  favour making them. Eady is a person, not a spelling of “eddy”.

  Both need velocities or densities at two levels, which is two
  `datamatch::accessCopernicus()` calls at different `depth` ranges
  joined as columns. A previous version of `docs/methods.md` asserted
  this was impossible because only surface values and a bottom
  temperature were available. That was wrong, and is corrected there. \*
  [`rolling_covariate()`](https://camilleross.org/derivoce/reference/rolling_covariate.md)
  summarises a trailing window with mean, sd, min, max, sum, median or
  range. It makes the same step-versus-calendar distinction as
  [`lag_covariate()`](https://camilleross.org/derivoce/reference/lag_covariate.md),
  on the same month counter.

### Metadata

- [`eml_attributes()`](https://camilleross.org/derivoce/reference/eml_attributes.md)
  describes the derived columns as an Ecological Metadata Language
  attribute table, in the shape `EML::set_attributes()` consumes.
  Derived covariates are the hardest part of a dataset to document.
  Their meaning lives in how they were computed rather than in what was
  measured, and that knowledge is already here. \*
  [`eml_custom_units()`](https://camilleross.org/derivoce/reference/eml_custom_units.md)
  returns declarations for the units EML’s dictionary does not carry:
  per second, per second squared, per day, and metres squared per second
  squared among them. A document using an undeclared unit does not
  validate. A test asserts that every unit the package can emit is
  either standard or declared. \*
  [`eml_col_classes()`](https://camilleross.org/derivoce/reference/eml_col_classes.md)
  supplies the matching `col_classes` vector. \* Units for everything
  `datamatch` serves are built in: the Copernicus physics and
  biogeochemistry variables, the seafloor terrain from
  `attach_bathymetry()`, and the climate indices from
  `attach_climate_index()`. A workflow built on those needs no `units`
  argument. A derived unit such as a gradient’s is composed from its
  source. A test checks the table against datamatch’s live catalogue
  whenever datamatch is installed. It cannot quietly fall behind. That
  test caught seven variables added to datamatch part way through this
  work: bottom salinity (`BOTS`), 10 m wind (`WSPD`, `UWND`, `VWND`) and
  wind stress (`TAUX`, `TAUY`, `TAU`). They had made a statement in
  `docs/methods.md` about wind stress being unavailable go stale within
  the day.

There is no dependency on the `EML` package. derivoce hands over the
table and lets EML write the XML. Units that depend on the source
column, such as a gradient’s, come back as `NA` unless `units` says what
the source holds. A unit is never guessed.

### Documentation

- `docs/lcr-extension-experiment.md` now records the second attempt at
  extending the Labrador Current retroflection index. Daily fields with
  OceanParcels clear the obstacle that stopped the monthly attempt and
  still do not reproduce the published series. The arrival regions, the
  particle count and the domain were each tested and eliminated as
  explanations.

## derivoce 0.1.0

First release.

derivoce takes the output of `datamatch::accessEnvDat()`, an `sf` point
object per time step, and returns the same shape with derived columns
added. Derived covariates travel into whatever analysis follows
alongside the variables they came from.

### Gradients and change over time

- [`horizontal_gradient()`](https://camilleross.org/derivoce/reference/horizontal_gradient.md)
  and
  [`vertical_gradient()`](https://camilleross.org/derivoce/reference/vertical_gradient.md)
  for spatial gradients, and
  [`temporal_gradient()`](https://camilleross.org/derivoce/reference/temporal_gradient.md)
  for rate of change between time steps.
  *[`integrate_covariate()`](https://camilleross.org/derivoce/reference/integrate_covariate.md)
  accumulates a variable over a time window.*
  [`lag_covariate()`](https://camilleross.org/derivoce/reference/lag_covariate.md)
  lags a covariate either by position (`by = "step"`) or by calendar
  time (`by = "day"`, `"month"`, `"year"`). The two agree until the
  record has a gap and then disagree silently. The distinction is
  explicit rather than assumed. “Three months ago” is a statement about
  the organism, and “three steps ago” is a statement about the sampling.

### Fluid dynamics

- [`eke()`](https://camilleross.org/derivoce/reference/eke.md) for eddy
  kinetic energy and
  [`current_speed()`](https://camilleross.org/derivoce/reference/current_speed.md)
  for speed from velocity components. \*
  [`ftle()`](https://camilleross.org/derivoce/reference/ftle.md) and
  [`fsle()`](https://camilleross.org/derivoce/reference/fsle.md) for
  finite-time and finite-size Lyapunov exponents, advecting particles
  with fourth-order Runge-Kutta through a time-varying field. \* Both
  Lyapunov exponents lose a margin at the domain edge, where the
  neighbouring particles a deformation needs fall outside the data. The
  size of that margin is documented on each function, and empty output
  is explained rather than returned silently.

### Distances

- [`distance_to_shore()`](https://camilleross.org/derivoce/reference/distance_to_shore.md),
  [`distance_to_isobath()`](https://camilleross.org/derivoce/reference/distance_to_isobath.md),
  [`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md)
  and
  [`distance_to_contour()`](https://camilleross.org/derivoce/reference/distance_to_contour.md).

### Region-scale indices

Indices describing an area rather than a cell:

- [`section_transport()`](https://camilleross.org/derivoce/reference/section_transport.md)
  for volume transport across a section.
  *[`water_mass_fraction()`](https://camilleross.org/derivoce/reference/water_mass_fraction.md)
  for water-mass fractions from temperature-salinity endmember mixing.*
  [`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md)
  for regional property anomalies. \* Named cases for the regions this
  was built for:
  [`scotian_shelf_inflow()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow.md),
  [`northeast_channel_inflow()`](https://camilleross.org/derivoce/reference/northeast_channel_inflow.md)
  and
  [`eastern_gom_salinity()`](https://camilleross.org/derivoce/reference/eastern_gom_salinity.md),
  with their geometry exposed as
  [`scotian_shelf_inflow_section()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow_section.md),
  [`northeast_channel_section()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow_section.md)
  and
  [`eastern_gom_box()`](https://camilleross.org/derivoce/reference/eastern_gom_box.md)
  so the definitions can be inspected and plotted. \*
  [`derived_indices()`](https://camilleross.org/derivoce/reference/derived_indices.md)
  catalogues them: what each measures, what it needs as input, and where
  the concept comes from. Scotian Shelf inflow appears three times
  because the literature measures it three ways: a transport, a
  water-mass fraction and a box anomaly. They answer different
  questions.

The named sections were placed against real Copernicus velocities rather
than by eye, and the Northeast Channel section on 60 months rather than
a single season. How that was done is recorded in `docs/`.

### Documentation

- A vignette that runs its own examples. What it shows is what the code
  currently does. \* `docs/methods.md` for the derivations behind the
  functions.
  - Citations for the derived covariates and the source products they
    come from, on each function’s help page and in the README.
    `inst/CITATION` takes its version from `DESCRIPTION` rather than
    hard-coding one, and a test enforces that. \* A quarterly check that
    the cited links have not rotted.

### Known limitations

- Covariates that cannot be informed by the data given warn rather than
  returning a column of `NA` without comment. Examples are too few time
  steps for a lag, and too small a domain for a Lyapunov exponent. \*
  `datamatch::attach_climate_index()` serves `LCR`, the Labrador Current
  retroflection index, only for 1993–2014. Two attempts to recompute it
  so the series could be extended are recorded in
  `docs/lcr-extension-experiment.md`. Neither reproduces the published
  index, and the reasons are documented there.
