# Warn when the mean an EKE anomaly is taken from rests on one value

Warn when the mean an EKE anomaly is taken from rests on one value

## Usage

``` r
warn_degenerate_reference(env_dat, u, v, reference)
```

## Arguments

- env_dat:

  an `sf` POINT object

- u, v:

  velocity column names

- reference:

  `"record"` or `"climatology"`

## Value

invisible `NULL`, called for the warning
