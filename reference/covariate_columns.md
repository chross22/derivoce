# Covariate column names in an environmental data object

This function is deliberately internal and a deliberate duplicate of
`datamatch::covariate_columns()`, which is identical. Exporting it would
mask datamatch's whenever both packages are attached, for no gain.
Callers who want it have it from datamatch already. It is not imported
from there because datamatch is a suggested rather than a hard
dependency. Everything in this package operates on the *shape*
datamatch's access functions return rather than on datamatch itself. An
object of that shape from any source works. That shape is common to
`accessCopernicus()`, `accessHYCOM()`, `accessCCMP()`, `accessFVCOM()`
and `accessERDDAP()`, and to anything else that produces one row per
location and time step.

## Usage

``` r
covariate_columns(env_dat)
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return

## Value

character vector of covariate column names

## Details

`<var>_source` is included and `<var>_depth` is not, matching
`datamatch::covariate_columns()`. A source tag travels with the variable
it describes and survives resampling as a categorical. A depth is the
model level a derived bottom value was taken from. The mean of two of
those is not the depth any value came from. `.datamatch_source` is
datamatch's internal per-row tag and is never data.
