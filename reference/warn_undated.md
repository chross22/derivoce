# Warn once that undated rows will get `NA`

The warning is raised from
[`resolve_vars()`](https://camilleross.org/derivoce/reference/resolve_vars.md)
for temporal and spatial operations. That is where each user-facing call
announces itself once. A function that calls another internally resolves
its own variables with `kind = "any"`, as the degeneracy warnings
already require. The warning is not repeated. It carries the class
`derivoce_undated`, so that a caller can handle it specifically.

## Usage

``` r
warn_undated(env_dat)
```

## Arguments

- env_dat:

  an `sf` POINT object

## Value

invisibly, the number of undated rows
