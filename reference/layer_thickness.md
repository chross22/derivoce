# Thickness of the layer between two levels, per row

Each level is a number shared by every row, or the name of a column of
per-row depths (`docs/audit.md`, item 16). Two numbers are checked by
[`check_depths()`](https://camilleross.org/derivoce/reference/check_depths.md).
With a column, rows with no layer between the levels are `NA` and are
counted in a warning.

## Usage

``` r
layer_thickness(env_dat, depths)
```

## Arguments

- env_dat:

  the data, for depth columns

- depths:

  two levels, numbers or column names, shallower first

## Value

the layer thickness in metres, one per row
