# Read each level of `depths` as a number or a depth column

`c(0, "BOTTOM_DEPTH")` arrives as a character vector, so a level that is
not a column name is read as a number.

## Usage

``` r
resolve_depths(env_dat, depths)
```

## Arguments

- env_dat:

  the data

- depths:

  a length-2 vector or list

## Value

list of `shallow` and `deep`, each a number or a per-row vector,
together with `per_row`, which says whether either came from a column
