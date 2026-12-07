# Temporal gradient of a covariate

The rate of change since the previous calendar `by` is computed at each
location. That says how fast conditions are shifting, as distinct from
what they currently are. A water mass warming rapidly is a different
habitat from one sitting at the same temperature.

## Usage

``` r
temporal_gradient(env_dat, vars = NULL, by, per = by, suffix = "_tgrad")
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return

- vars:

  covariate columns to differentiate, or `NULL` for all of them

- by:

  the calendar unit to look back by, one of `"hour"`, `"day"`, `"month"`
  and `"year"`. It is required, with no default, for the reasons given
  in
  [`lag_covariate()`](https://camilleross.org/derivoce/reference/lag_covariate.md).

- per:

  time unit the rate is expressed in, one of `"hour"`, `"day"`,
  `"month"` and `"year"`. It defaults to `by`. A monthly lag gives the
  change per month exactly. Between months and years the conversion is
  by whole months. `by = "month", per = "year"` multiplies the monthly
  change by exactly 12. Any other pair divides by the actual elapsed
  days, using a mean month of 30.4375 days and a year of 365.25.

- suffix:

  suffix for the new columns

## Value

`env_dat` with a `<var>_tgrad` column per covariate

## Details

The previous step is the one stamped exactly one `by` earlier, as in
[`lag_covariate()`](https://camilleross.org/derivoce/reference/lag_covariate.md).
A gap gives `NA` rather than a rate that quietly spans two months. A
step with no such predecessor, including the first, is `NA`.

## Examples

``` r
if (FALSE) { # \dontrun{
env <- temporal_gradient(env, "SST", by = "month")                 # per month
env <- temporal_gradient(env, "SST", by = "month", per = "day")    # degrees C per day
} # }
```
