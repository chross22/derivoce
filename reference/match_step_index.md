# Index of each row's time step within the ordered step table

Rows with an `NA` time stamp are given no step. They are `NA` here and
in every column derived from them. See
[`undated_rows()`](https://camilleross.org/derivoce/reference/undated_rows.md).

## Usage

``` r
match_step_index(env_dat, steps)
```

## Arguments

- env_dat:

  an `sf` POINT object

- steps:

  a time-step table from
  [`time_steps()`](https://camilleross.org/derivoce/reference/time_steps.md)

## Value

integer vector, one per row of `env_dat`, and `NA` for undated rows
