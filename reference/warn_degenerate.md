# Warn about covariates a given operation cannot say anything about

These are the cases that run to completion and return a column of
perfectly valid numbers carrying no information. For example, the lag of
a static covariate is the covariate, and the horizontal gradient of a
basin-wide index is zero. Nothing downstream can tell such a column from
a real one. A model handed it will report it as uninformative rather
than as a mistake. The warning is raised at the point where the intent
is still visible.

## Usage

``` r
warn_degenerate(env_dat, vars, kind)
```

## Arguments

- env_dat:

  an `sf` POINT object

- vars:

  resolved covariate names

- kind:

  `"spatial"`, `"temporal"`, or `"any"` to skip the check

## Value

invisibly `NULL`; called for the warning

## Details

A warning is raised rather than an error. The computation is well
defined. The caller may have meant it. `vars = NULL` expanding over an
enriched object is the case the check is really aimed at.
