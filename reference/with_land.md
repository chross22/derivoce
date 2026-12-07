# Add a 0/1 land layer to a velocity raster

Land is wherever either velocity component is `NA`. Over a masked
product that is the coast. Over any product it is a gap in the lattice.

## Usage

``` r
with_land(field)
```

## Arguments

- field:

  a two-layer velocity `SpatRaster`

## Value

`field` with a third layer, `land`, of 1 on land and 0 on water, or
`field` unchanged if it already has one
