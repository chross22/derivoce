# Coastline geometry covering the data's extent

Coastline geometry covering the data's extent

## Usage

``` r
shoreline(env_dat, resolution = "medium", margin = 5)
```

## Arguments

- env_dat:

  an `sf` or `sfc` object in longitude-latitude, since `margin` is added
  to its bounding box in degrees

- resolution:

  Natural Earth resolution

- margin:

  degrees of padding around the data

## Value

an `sf` geometry of coastlines
