# Warn once that undated rows will get `NA`

Called from
[`resolve_vars()`](https://camilleross.org/derivoce/reference/resolve_vars.md)
for temporal and spatial operations, which is where each user-facing
call announces itself once. A function that calls another internally
resolves its own variables with `kind = "any"`, as the degeneracy
warnings already require, so the warning is not repeated. The warning
has class `derivoce_undated` so a caller can handle it specifically.

## Usage

``` r
warn_undated(env_dat)
```

## Arguments

- env_dat:

  an `sf` POINT object

## Value

invisibly, the number of undated rows
