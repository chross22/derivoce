# The contour line of a gridded field at one level

Marching squares on the lattice of cell centres. Along every edge
between two neighbouring centres that lie on opposite sides of `level`,
the crossing is placed by linear interpolation; within each square of
four centres the crossings are joined into a segment. A square crossed
on all four edges (a saddle) is resolved by the mean of its corners,
which decides whether the two above-level corners are joined through the
middle.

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

a list of `sfc` geometries in `crs`: `lines`, a MULTILINESTRING or
`NULL`, and `points`, a MULTIPOINT or `NULL`. `NULL` altogether when the
level is found nowhere.

## Details

Measuring to whole cells either side of the crossing, as was done
before, put the contour up to half a cell too close. Centres whose value
equals `level` exactly are returned as points as well, which is what
locates a level equal to the field's minimum or maximum: no edge crosses
it there, but the extreme cells are on it.

Squares with a missing corner contribute no segment, since the field is
not known across them; their crossed edges still contribute their
crossing points.
