# Latitude of every cell of a raster

Latitude is read directly on a lon/lat grid. A projected grid's cell
centres are transformed to lon/lat. The hemisphere is not otherwise
known.

## Usage

``` r
cell_latitude(rast)
```

## Arguments

- rast:

  a `SpatRaster`, used for its geometry only

## Value

a one-layer `SpatRaster` of latitude, in degrees
