# How often a place is frontal

The frequency returned is the fraction of time steps in which a cell's
own gradient was sharp enough to count as a front. Where
[`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md)
asks how far the nearest front was at one moment, `front_frequency()`
asks how reliably a front sits in this place at all.

## Usage

``` r
front_frequency(
  env_dat,
  var,
  threshold = NULL,
  quantile = 0.9,
  scope = c("record", "step"),
  per = c("km", "m"),
  n = NULL,
  by = NULL,
  name = NULL,
  min_gradient = NULL
)
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return

- var:

  the covariate whose gradient defines a front

- threshold:

  gradient magnitude at or above which a cell is frontal. When it is
  `NULL`, the cutoff is taken from `quantile`

- quantile:

  quantile of the gradient used as the threshold

- scope:

  `"record"` for one cutoff across the series, `"step"` for a cutoff per
  time step

- per:

  distance unit for the gradient, `"km"` or `"m"`

- n:

  length of the trailing window, or `NULL` for the whole record

- by:

  what `n` counts, `"hour"`, `"day"`, `"month"` or `"year"`, as in
  [`rolling_covariate()`](https://camilleross.org/derivoce/reference/rolling_covariate.md).
  Required when `n` is given, and unused otherwise.

- name:

  name for the new column

- min_gradient:

  floor on the frontal cutoff, in units of `var` per `per`. `NULL`, the
  default, uses 1.5 times the median gradient when the cutoff comes from
  `quantile`, and `0` gives the plain quantile rule

## Value

`env_dat` with a frequency column between 0 and 1

## Details

The distinction matters because fronts move. A cell that is frontal in
one step out of twenty happened to catch a passing filament. A cell that
is frontal in fifteen sits on a persistent feature such as a shelf-break
front, a tidal mixing front or the edge of a plume. Those are the cells
that aggregate plankton reliably enough for a predator to learn them. An
instantaneous distance cannot tell the two apart. Averaging distance
over time does not either. A cell can be near a different transient
front in every step.

## Choosing the threshold

The threshold is inherited from
[`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md).
The choice matters more here. With `scope = "record"` one cutoff applies
throughout. Frequency then reflects both how often a front is present
and whether this part of the domain is gradient-rich at all. With
`scope = "step"` each step is cut at its own quantile. A fixed fraction
of cells is then frontal in every step, and frequency becomes purely a
matter of location. The second is usually what persistence is meant to
mean.

The quantile cutoff is raised to the same floor as in
[`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md).
By default that floor is 1.5 times the median gradient over the scope. A
step whose field is a smooth ramp, with no gradient standing out from
the background, then has no frontal cell rather than a fixed fraction of
them. `min_gradient` sets an absolute floor instead. `min_gradient = 0`
gives the plain quantile rule.

## The window

`n = NULL`, the default, uses the whole record and gives a static map of
one value per cell, repeated on every step. That is a description of the
domain rather than a covariate that varies with the observation.

Giving `n` makes the frequency a trailing window in the manner of
[`rolling_covariate()`](https://camilleross.org/derivoce/reference/rolling_covariate.md).
It then varies through the record and can enter a model alongside
conditions at the time. Steps where the cell's gradient is undefined are
left out of the denominator rather than counted as not frontal. Those
are the outermost ring and anywhere the value is missing.

## Experimental

The function shares
[`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md)'s
plain gradient threshold and its default contrast floor of 1.5 times the
median gradient. That floor is a heuristic chosen on synthetic fields
rather than calibrated against an observed front climatology.

Improvements are welcome. See
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md).

## See also

[`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md),
[`rolling_covariate()`](https://camilleross.org/derivoce/reference/rolling_covariate.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# A static map of where thermal fronts persist.
env <- front_frequency(env, "SST", scope = "step")

# How frontal this place has been over the preceding year.
env <- front_frequency(env, "SST", scope = "step", n = 12, by = "month")
} # }
```
