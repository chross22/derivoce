# Marine heatwaves and cold spells

Flags periods when a cell was unusually warm — or unusually cold — for
the time of year, and measures how unusual and for how long. Follows the
definition of Hobday et al. (2016): a threshold set by a high percentile
of the cell's own seasonally varying climatology, an event being a run
of consecutive steps above it, and an intensity measured from the
climatology rather than from the threshold.

## Usage

``` r
marine_heatwave(
  env_dat,
  var = "SST",
  percentile = 0.9,
  min_steps = 1L,
  max_gap = 0L,
  direction = c("warm", "cold"),
  measures = c("event", "intensity", "category", "duration", "cumulative"),
  prefix = NULL,
  baseline = NULL
)
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return

- var:

  the covariate to examine, typically sea surface temperature

- percentile:

  threshold percentile, between 0 and 1. Hobday et al. use 0.9 for
  heatwaves; the cold-spell equivalent is 0.1, which `direction` applies
  for you

- min_steps:

  shortest run of consecutive steps counted as an event. Use 5 on daily
  data for the published definition

- max_gap:

  runs separated by at most this many non-exceeding steps are joined
  into one event. Use 2 on daily data for the published definition

- direction:

  `"warm"` for heatwaves, `"cold"` for cold spells

- measures:

  which of `"event"`, `"intensity"`, `"category"`, `"duration"` and
  `"cumulative"` to add

- prefix:

  stem for the new column names. Defaults to `"mhw"`, or `"mcs"` when
  `direction = "cold"`

- baseline:

  `NULL` to compute the climatology and threshold from the whole record,
  or two years, first and last, to compute them from those years only
  (inclusive) and apply them to every step, e.g. `c(1991, 2020)`

## Value

`env_dat` with one column per requested measure

## Details

The Gulf of Maine is one of the fastest-warming shelf seas on record, so
whether an animal was there in an ordinary summer or a heatwave summer
is often a more useful covariate than the temperature itself.

## What each measure is

- **event** is `TRUE` where the cell is in an event that met
  `min_steps`.

- **intensity** is the departure from the climatological mean, in the
  units of `var`, and is `NA` outside an event. Measured from the
  climatology, not from the threshold, so it is comparable between cells
  whose thresholds differ.

- **category** is 1 to 4 — moderate, strong, severe, extreme — from how
  many multiples of the threshold's excess over the climatology the
  event reaches at its peak, as in Hobday et al. (2018). It is a
  property of the event, repeated on every row belonging to it, so a
  step on an event's shoulder carries the category of the peak.

- **duration** is the length of the event in time steps, repeated on
  every row belonging to it.

- **cumulative** is the summed intensity over the whole event, which
  distinguishes a long mild event from a short violent one. It has the
  sign of `intensity`, so it is negative for a cold spell.

## Time steps, not days

Hobday et al. define an event as five or more consecutive **days**. This
works in whatever step the data is in, because datamatch's access
functions serve monthly, daily and sub-daily archives alike. On daily
data `min_steps = 5` and `max_gap = 2` give the published event rule:
runs of at least five exceeding days are found first, and two such runs
separated by two days or fewer are then joined into one event, the days
between included. Two short runs never add up to an event, however close
together. The threshold they are applied to still differs from the
published one (see "Departures from Hobday et al."). On monthly data
these settings mean something else — five consecutive months is a far
rarer and larger thing — so the defaults here are deliberately
permissive and the choice is left to you.

Runs are counted in **calendar time**, not in positions in the data. The
record's step is read from the time columns – the smallest spacing
between its steps, in hours on a sub-daily record, days on a daily one
and months on a monthly one – and two steps are consecutive only when
one falls exactly that far after the other, by the same calendar
arithmetic as
[`lag_covariate()`](https://camilleross.org/derivoce/reference/lag_covariate.md).

So a missing step splits an event, whether one cell lacks it or the
whole record does: nothing shows the cell stayed warm through a step
with no value. The pieces either side are separate events, each kept if
it meets `min_steps`, and `max_gap` never bridges a missing step.
Duration is therefore always a span of consecutive steps in time.

## Why it needs a long series

A 90th percentile taken over three values is the largest of the three,
and every third step will then be a heatwave. The published definition
uses a 30-year baseline. This warns when the groups behind the threshold
are too thin for the percentile to mean anything, but it cannot tell you
that a 10-year baseline is short for your purpose.

By default the climatology is computed from the whole series, so a
warming trend within it raises the threshold and later heatwaves are
measured against a warmer baseline: events are relative to the period as
a whole. `baseline` fixes the climatology and threshold to a span of
years instead, as Hobday et al. recommend, and applies them to every
step. The warning then counts the values in the baseline years only.

## Departures from Hobday et al.

- **Monthly climatology.** The climatology and threshold are one value
  per cell and calendar month, a step function through the year. Hobday
  et al. pool each day of the year with the days within 5 either side
  (an 11-day window) across the baseline years, and smooth the result
  with a 31-day moving average. On daily data the threshold here
  therefore jumps at month boundaries, and a step near the end of a
  month is judged against the whole month's values.

- **Baseline length.** The published definition asks for at least 30
  years. Nothing here requires it: a short record only warns when the
  percentile rests on too few values.

- **Steps, not days.** `min_steps` and `max_gap` count the record's own
  step. See "Time steps, not days".

- **Gaps.** A step missing from a cell ends its event. The reference
  implementation interpolates short gaps in the temperature series
  first.

The event rule (minimum duration, then joining), the category at the
event's peak, and a fixed baseline follow the published definition.

## Experimental

It departs from Hobday et al. (2016): the climatology and threshold are
monthly step functions rather than a smoothed 11-day day-of-year window,
no minimum baseline length is enforced, and gaps are not interpolated
(see "Departures from Hobday et al." and `docs/audit.md`, item 11). It
has not been checked against the reference implementation.

Improvements are welcome: see
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md).

## References

Hobday AJ, Alexander LV, Perkins SE, Smale DA, Straub SC, Oliver ECJ,
Benthuysen JA, Burrows MT, Donat MG, Feng M, Holbrook NJ, Moore PJ,
Scannell HA, Sen Gupta A, Wernberg T (2016). A hierarchical approach to
defining marine heatwaves. *Progress in Oceanography* **141**, 227-238.
[doi:10.1016/j.pocean.2015.12.014](https://doi.org/10.1016/j.pocean.2015.12.014)

Hobday AJ, Oliver ECJ, Sen Gupta A, Benthuysen JA, Burrows MT, Donat MG,
Holbrook NJ, Moore PJ, Thomsen MS, Wernberg T, Smale DA (2018).
Categorizing and naming marine heatwaves. *Oceanography* **31**(2),
162-173.
[doi:10.5670/oceanog.2018.205](https://doi.org/10.5670/oceanog.2018.205)

## See also

[`cell_anomaly()`](https://camilleross.org/derivoce/reference/cell_anomaly.md),
[`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md)

## Examples

``` r
if (FALSE) { # \dontrun{
env <- marine_heatwave(env, "SST")

# The published event rule, on daily data, against a fixed baseline.
env <- marine_heatwave(env, "SST", min_steps = 5, max_gap = 2,
                       baseline = c(1991, 2020))

# Cold spells instead.
env <- marine_heatwave(env, "SST", direction = "cold")
} # }
```
