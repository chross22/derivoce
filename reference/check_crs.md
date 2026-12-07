# Stop when points carry no coordinate reference system

Gridded derivatives convert cell spacing to distance. That needs to know
whether the coordinates are degrees or metres. With no CRS, terra cannot
tell. The failure surfaced as "missing value where TRUE/FALSE needed".

## Usage

``` r
check_crs(env_dat)
```

## Arguments

- env_dat:

  an `sf` object

## Value

invisibly `NULL`; called for the error
