# Eddy kinetic energy

The energy returned is the kinetic energy carried by the *departure* of
the flow from its mean:

## Usage

``` r
eke(env_dat, u = "UO", v = "VO", reference = "record", name = "EKE")
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return

- u:

  name of the eastward velocity column, in m/s

- v:

  name of the northward velocity column, in m/s

- reference:

  `"record"`, `"climatology"`, or a positive integer number of time
  steps for a centred rolling mean. The rolling window counts positions
  in the record rather than time. Across a gap it spans more time than
  it does elsewhere. A warning is given when the steps are irregularly
  spaced, and a monthly record on the same day of each month counts as
  regular

- name:

  name for the new column

## Value

`env_dat` with an EKE column added, in m^2/s^2

## Details

\$\$EKE = \tfrac{1}{2}(u'^2 + v'^2), \quad u' = u - \bar{u}\$\$

High EKE marks an energetic, variable region of meanders, rings and
eddies. A strong but steady current is different. It carries high total
kinetic energy but little eddy energy.

## What the anomaly is measured against

EKE is only defined relative to a mean. The choice of mean decides what
counts as an "eddy". That choice is a scientific decision rather than an
implementation detail. It is an argument with no silently-correct
default:

- `"record"`, the default, subtracts the mean over the whole time series
  at each location. That is the textbook definition. Because the
  seasonal cycle of the mean circulation is left in the anomaly, a
  region whose currents merely strengthen every summer will register as
  energetic.

- `"climatology"` subtracts a separate mean for each calendar month. The
  repeatable seasonal cycle is removed, and only departures *from the
  usual conditions for that month* count. This is the reference to use
  when the question is about anomalous years rather than about which
  places are energetic.

- An integer subtracts a centred rolling mean over that many time steps.
  Slow drift in the mean state is removed, and only variability faster
  than the window survives.

Means are computed per location. A spatially varying mean circulation is
removed correctly rather than being smeared into the anomaly.

## When the reference is degenerate

A mean of one value is that value. The anomaly is then zero, and EKE is
exactly zero however energetic the flow. That happens for a cell
observed at one time step under `"record"`, or in one year under
`"climatology"`. A column of zeros looks like a calm ocean. The function
warns, naming how many groups are affected. Two years under
`"climatology"` gives anomalies of plus or minus half the difference
between the years. EKE is then a comparison of two years rather than of
each year against a typical state.

The rolling mean is centred and is clipped at the ends of the record. At
the first and last `window %/% 2` or so steps it is taken over fewer
steps, all on one side. The step itself then carries more weight in it.
Anomalies, and so EKE, are biased toward zero there. A window that holds
only the step itself gives `NA` rather than that exact zero. That
happens at the first step for `reference = 2`, and for a location absent
from the neighbouring steps. Be sure to drop the first and last
half-window of steps when comparing EKE through time.

## Examples

``` r
if (FALSE) { # \dontrun{
env <- eke(env)                             # against the record mean
env <- eke(env, reference = "climatology")  # seasonal cycle removed
env <- eke(env, reference = 12)             # 12-step rolling mean

# If the fetch used Copernicus codes rather than catalog names
env <- eke(env, u = "uo", v = "vo")
} # }
```
