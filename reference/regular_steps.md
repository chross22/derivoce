# Whether a record's time steps are evenly spaced

Evenly spaced in time, or in calendar months when every step falls on
the same day and hour of its month: a monthly record is regular though
its months differ in length. Every gap must equal the first:
[`is_regular()`](https://camilleross.org/derivoce/reference/is_regular.md)
would not do, since it accepts a lattice with missing rows, and a
missing step is exactly the irregularity that matters here.

## Usage

``` r
regular_steps(steps)
```

## Arguments

- steps:

  a time-step table from
  [`time_steps()`](https://camilleross.org/derivoce/reference/time_steps.md)

## Value

`TRUE` if the spacing is regular, or there are fewer than three steps
