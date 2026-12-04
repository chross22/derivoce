# Sample one velocity field bilinearly, with land and the edge as barriers

`terra::extract(method = "bilinear")` interpolates from whichever of the
four surrounding cells are not `NA`, so at the centre of a land cell it
returns the full velocity of the water beside it, and a particle sails
through a one-cell wall of land. A 0/1 land layer is interpolated
alongside the velocity instead: wherever it is above zero, some of the
interpolation weight sits on land, and the velocity there is not known.

## Usage

``` r
sample_field(field, positions)
```

## Arguments

- field:

  a `SpatRaster` from
  [`velocity_fields()`](https://camilleross.org/derivoce/reference/velocity_fields.md),
  or any two-layer velocity raster

- positions:

  two-column matrix of lon/lat

## Value

two-column matrix of eastward and northward velocity, in m/s; `NA` on or
beside land and outside the hull of cell centres

## Details

The raster also extends half a cell beyond the outermost cell centres,
where there is only one row of cells to interpolate from. That margin is
outside the data, and positions in it have no velocity.
