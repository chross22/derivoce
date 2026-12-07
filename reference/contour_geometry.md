# The contour line of a gridded field at one level

The contour is traced by marching squares on the lattice of cell
centres. Along every edge between two neighbouring centres that lie on
opposite sides of `level`, the crossing is placed by linear
interpolation. Within each square of four centres the crossings are
joined into a segment. A square crossed on all four edges is a saddle.
It is resolved by the mean of its corners. That mean decides whether the
two above-level corners are joined through the middle.

## Usage

``` r
contour_geometry(grid, level, crs)
```

## Arguments

- grid:

  a one-layer `SpatRaster`

- level:

  the value being contoured

- crs:

  coordinate reference system for the result, as
  [`sf::st_crs()`](https://r-spatial.github.io/sf/reference/st_crs.html)
  gives it

## Value

a list of `sfc` geometries in `crs`, holding `lines`, a MULTILINESTRING
or `NULL`, and `points`, a MULTIPOINT or `NULL`. The result is `NULL`
altogether when the level is found nowhere.

## Details

Measuring to whole cells either side of the crossing, as was done
before, put the contour up to half a cell too close. Centres whose value
equals `level` exactly are returned as points as well. That is what
locates a level equal to the field's minimum or maximum. No edge crosses
the level there. The extreme cells are on it.

Squares with a missing corner contribute no segment. The field is not
known across them. Their crossed edges still contribute their crossing
points.
