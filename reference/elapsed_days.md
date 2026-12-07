# Days elapsed since the first time step

Real dates are used rather than step positions. A gap in the record then
leaves a gap in the trend rather than compressing it.

## Usage

``` r
elapsed_days(env_dat)
```

## Arguments

- env_dat:

  an `sf` POINT object

## Value

numeric vector of days, one per row
