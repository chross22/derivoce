# Warn when the contrast floor removed every front from a step

Warn when the contrast floor removed every front from a step

## Usage

``` r
warn_no_contrast(fn, flat, scope, quantile, outcome)
```

## Arguments

- fn:

  calling function, for the message

- flat:

  logical, one per time step, from
  [`front_cutoffs()`](https://camilleross.org/derivoce/reference/front_cutoffs.md)

- scope:

  `"record"` or `"step"`

- quantile:

  the quantile in use

- outcome:

  what happens to those steps' values, for the message

## Value

invisible `NULL`
