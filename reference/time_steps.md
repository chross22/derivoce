# Split environmental data into its time steps

Rows with `NA` in any time column never form a step; see
[`undated_rows()`](https://camilleross.org/derivoce/reference/undated_rows.md).

## Usage

``` r
time_steps(env_dat)
```

## Arguments

- env_dat:

  an `sf` POINT object with `YEAR`/`MONTH`/`DAY` columns

## Value

a data frame of unique time steps, ordered chronologically
