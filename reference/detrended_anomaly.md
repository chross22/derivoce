# Anomaly with the long-term trend removed as well

The same joint fit as
[`decompose_covariate()`](https://camilleross.org/derivoce/reference/decompose_covariate.md)
is used, rather than removing a trend and a climatology one after the
other. In sequence each one absorbs part of the other.

## Usage

``` r
detrended_anomaly(env_dat, values, reference)
```

## Arguments

- env_dat:

  an `sf` POINT object

- values:

  the covariate

- reference:

  `"climatology"` to drop the seasonal cycle too, `"record"` to keep it

## Value

a numeric vector the same length as `values`
