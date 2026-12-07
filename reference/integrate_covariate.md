# Time-integrated covariate

A covariate is accumulated over preceding time steps at each location. A
survey does not sample the food available at that instant so much as the
food that has built up since the season began. That is what the original
pipeline's `int_chl` captured for chlorophyll.

## Usage

``` r
integrate_covariate(
  env_dat,
  vars = NULL,
  window = "year",
  suffix = "_int",
  min_coverage = 1
)
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return

- vars:

  covariate columns to integrate, or `NULL` for all of them

- window:

  `"year"` to accumulate from the start of each calendar year, `"all"`
  to accumulate over the whole record, or a single whole number of at
  least 1 for a rolling window of that many time steps. A fractional
  window is an error.

- suffix:

  suffix for the new columns

- min_coverage:

  the fraction of a window's time steps a location must have a value
  for, greater than 0 and at most 1. Below that fraction the result is
  `NA`, and at or above it the values present are scaled up to the whole
  window. The default, 1, requires every step

## Value

`env_dat` with an integrated column per covariate

## Details

The default `window = "year"` reproduces `int_chl` of Ross et al.
(2023). That integrated chlorophyll from January as a running sum from
January of each year, reset at the year boundary. A numeric window
instead sums over that many trailing time steps. That gives a rolling
total which does not reset.

## Missing values

A location with no value at some step of its window has not been
integrated over that window. A sum of what is left reads as a low total
rather than as a gap. With `min_coverage = 1`, the default, such a
location is `NA` until the window holds a value for every step. For
`window = "year"` that means until the next January. With a lower
`min_coverage`, a window holding at least that fraction of its steps is
filled in as the mean of the values present times the number of steps in
the window. Below that fraction the result is `NA`.

The window is made of the record's own time steps. A record that starts
in June integrates `window = "year"` from June. A step missing from the
whole record is not in any window. Neither case is reported as missing.

## References

Ross C, Runge J, Roberts J, Brady D, Tupper B, Record N (2023).
Estimating North Atlantic right whale prey based on Calanus finmarchicus
thresholds. *Marine Ecology Progress Series* **703**, 1-16.
[doi:10.3354/meps14204](https://doi.org/10.3354/meps14204)

## Examples

``` r
if (FALSE) { # \dontrun{
env <- integrate_covariate(env, "CHL")               # int_chl, Ross et al. 2023
env <- integrate_covariate(env, "CHL", window = 3)   # trailing 3-step total
} # }
```
