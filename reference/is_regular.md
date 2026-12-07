# Check whether coordinates are evenly spaced

The tolerance has to clear the quantisation in the coordinates
themselves. Copernicus stores longitude and latitude as **float32**,
whose spacing near 67 degrees resolves to about 8e-6. A nominally
uniform 1/12-degree grid arrives with spacings varying by around 1e-4 of
a cell. That is a property of the file format rather than of the grid. A
tolerance tight enough to reject it rejects every real Copernicus
download.

## Usage

``` r
is_regular(values, tolerance = 0.001)
```

## Arguments

- values:

  sorted unique coordinate values

- tolerance:

  tolerance, as a fraction of one cell

## Value

`TRUE` if the values lie on a lattice within tolerance

## Details

A tolerance of 1e-3 of a cell is loose enough for that and still far
tighter than any genuine irregularity. Scattered observations and mesh
nodes sit at positions that are off a whole number of cells by order
one.

A lattice with a missing row or column is still a lattice. The values
only have to sit on whole multiples of one spacing rather than at every
multiple. A gap of two or three cells is accepted. Its cells are left
`NA` by
[`rasterize_step()`](https://camilleross.org/derivoce/reference/rasterize_step.md).
A gap that is not a whole number of cells is rejected.
