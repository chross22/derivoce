# Which steps fall in the trailing window ending at a given step

The calendar cases are computed on the same month counter as
[`lag_source_step()`](https://camilleross.org/derivoce/reference/lag_source_step.md).
A window and a lag of the same size then agree about what a month is.

## Usage

``` r
window_steps(steps, i, n, by)
```

## Arguments

- steps:

  a time-step table from
  [`time_steps()`](https://camilleross.org/derivoce/reference/time_steps.md)

- i:

  the step the window ends at

- n:

  window length in `by` units, including step `i`

- by:

  one of `"hour"`, `"day"`, `"month"` and `"year"`

## Value

the indices of the contributing steps
