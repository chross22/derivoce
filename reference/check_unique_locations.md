# Stop when a location appears more than once within a time step

Every derivation here assumes one row per location and time step.
Matching by location otherwise keeps an arbitrary one of the duplicates.
[`match()`](https://rdrr.io/r/base/match.html) keeps the first, and
rasterizing keeps the last. The result then depends on row order.
Nothing in the output says so. Long-format data holding several depth
levels is the usual cause. A fetch bound to itself twice is another.

## Usage

``` r
check_unique_locations(env_dat, step_index = NULL, location = NULL)
```

## Arguments

- env_dat:

  an `sf` POINT object

- step_index:

  each row's time step, from
  [`match_step_index()`](https://camilleross.org/derivoce/reference/match_step_index.md);
  `NA` rows are ignored. `NULL` treats all rows as one step.

- location:

  each row's key from
  [`location_key()`](https://camilleross.org/derivoce/reference/location_key.md),
  or `NULL` to compute it

## Value

invisibly `NULL`; called for the error
