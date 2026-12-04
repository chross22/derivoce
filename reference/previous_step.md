# The step one record step before each step, in calendar time

The record's step is its smallest spacing: in hours on a sub-daily
record, in days on a daily one, and in months otherwise. Months are
matched on the year and month alone, so monthly means stamped on varying
days of the month still follow one another. The calendar arithmetic is
[`lag_source_step()`](https://camilleross.org/derivoce/reference/lag_source_step.md)'s.

## Usage

``` r
previous_step(steps)
```

## Arguments

- steps:

  a time-step table from
  [`time_steps()`](https://camilleross.org/derivoce/reference/time_steps.md)

## Value

integer vector, one per step: the index of the step one record step
earlier, or `NA` where that step is absent
