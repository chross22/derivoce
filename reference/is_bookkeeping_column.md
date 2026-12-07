# Columns that are bookkeeping rather than data

This function is kept identical to `datamatch::is_bookkeeping_column()`.
It is duplicated rather than imported for the same reason
[`covariate_columns()`](https://camilleross.org/derivoce/reference/covariate_columns.md)
is. This package works on the shape datamatch returns rather than on
datamatch.

## Usage

``` r
is_bookkeeping_column(names)
```

## Arguments

- names:

  column names to inspect

## Value

one per name
