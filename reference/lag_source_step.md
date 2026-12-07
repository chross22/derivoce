# Which earlier step each step draws its lagged value from

One index is returned per time step, or `NA` where the lag lands outside
the record. Keeping this apart from
[`lag_covariate()`](https://camilleross.org/derivoce/reference/lag_covariate.md)
holds the calendar arithmetic in one place and lets it be tested on the
step table alone.

## Usage

``` r
lag_source_step(steps, n, by)
```

## Arguments

- steps:

  a time-step table from
  [`time_steps()`](https://camilleross.org/derivoce/reference/time_steps.md)

- n:

  how far back, in `by` units

- by:

  one of `"hour"`, `"day"`, `"month"` and `"year"`

## Value

integer vector of source step indices, and `NA` where there is none
