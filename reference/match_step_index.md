# Index of each row's time step within the ordered step table

Rows with an `NA` time stamp get no step, so they are `NA` here and in
every column derived from them. See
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

integer vector, one per row of `env_dat`; `NA` for undated rows
