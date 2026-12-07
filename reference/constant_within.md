# Is a column constant within every group?

One test lies behind both degeneracy warnings. Grouped by location, a
constant column is static through time. Grouped by time step it is
uniform across space.

## Usage

``` r
constant_within(values, group)
```

## Arguments

- values:

  a covariate column

- group:

  grouping vector of the same length

## Value

`TRUE` if every group holds a single distinct non-`NA` value

## Details

The test is implemented by counting distinct (group, value) pairs rather
than by splitting and looping. It stays O(n) on the full point table.
Comparison is exact, so that two values differing in the last bit count
as different. The check fires only on columns that really are constant,
never on a nearly-flat field.
