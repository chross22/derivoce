# Rows whose time stamp is incomplete

A row with `NA` in `YEAR`, `MONTH`, `DAY`, or `HOUR` where that column
is present has no time step.
[`time_steps()`](https://camilleross.org/derivoce/reference/time_steps.md)
leaves such rows out of the step table, and
[`match_step_index()`](https://camilleross.org/derivoce/reference/match_step_index.md)
gives them no step. Every derived column is `NA` for them. Before that
policy, an undated row formed a step of its own and was lagged against
itself. That returned its own value as its lag and a temporal gradient
of exactly zero.

## Usage

``` r
undated_rows(env_dat)
```

## Arguments

- env_dat:

  a data frame or `sf` object carrying the time columns

## Value

logical, one per row; `TRUE` where any present time column is `NA`
