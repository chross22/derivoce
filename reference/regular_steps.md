# Whether a record's time steps are evenly spaced

Steps count as regular when they are evenly spaced in time, or in
calendar months when every step falls on the same day and hour of its
month, so that a monthly record is regular although its months differ in
length. Every gap must equal the first.
[`is_regular()`](https://camilleross.org/derivoce/reference/is_regular.md)
would not do here. It accepts a lattice with missing rows. A missing
step is exactly the irregularity that matters.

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
