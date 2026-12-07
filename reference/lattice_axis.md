# Recover one axis of a lattice from the coordinates present on it

The spacing is first estimated from the smallest positive gap, which on
a lattice with missing columns is still one cell, as the median of the
gaps within half a cell of it. It is then refined to the full extent
divided by the whole number of cells it spans. float32 noise in single
gaps then does not set the spacing for all of them. Each value must then
sit within `tolerance` of a whole number of cells from the first.

## Usage

``` r
lattice_axis(values, tolerance = 0.001)
```

## Arguments

- values:

  sorted unique coordinate values

- tolerance:

  tolerance, as a fraction of one cell

## Value

`NULL` if the values are not on a lattice, and otherwise a list with the
cell `spacing`, the number of cells `n` from first to last value
inclusive, and each value's 0-based `position` along the axis
