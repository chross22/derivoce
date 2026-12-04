# Warn when the threshold rests on too few values

Counts the values present in each group, not its rows, and warns on the
thinnest group that has any: a cell whose later years are all `NA` still
has a row for every month, but its threshold rests only on what is left.

## Usage

``` r
warn_thin_threshold(values, groups, percentile)
```

## Arguments

- values:

  the covariate

- groups:

  the climatological grouping

- percentile:

  the requested percentile

## Value

invisible `NULL`
