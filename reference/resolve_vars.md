# Check that requested covariates exist and can be operated on

There are three checks, deliberately of different severities.

## Usage

``` r
resolve_vars(env_dat, vars, kind = c("any", "spatial", "temporal"))
```

## Arguments

- env_dat:

  an `sf` POINT object

- vars:

  requested covariate names, or `NULL` for all of them

- kind:

  the kind of operation the caller is about to perform, so that the
  degeneracy relevant to it can be checked. It is `"temporal"`,
  `"spatial"`, or `"any"`, the default, for operations that are neither,
  such as a column-wise difference

## Value

the resolved covariate names

## Details

A **missing** column is an error. Nothing can be done with it.

A **non-numeric** column is an error when named explicitly. A factor
cannot be differentiated or summed. The request cannot be honoured. It
is skipped silently when `vars = NULL` swept it up. A caller who did not
name `CHL_source` did not mean it. Failing the whole call over a column
they never asked for would make the `NULL` default unusable on any
object that has been through `datamatch::fill_satellite_gaps()`.

A **degenerate** column raises only a warning. Such a column is static
where the operation is temporal, or spatially uniform where it is
spatial. The computation is well defined. The caller may have meant it.
See
[`warn_degenerate()`](https://camilleross.org/derivoce/reference/warn_degenerate.md).
