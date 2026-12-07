# Describe derived columns as EML metadata

The attribute table that Ecological Metadata Language expects is built
for the columns this package added. Derived covariates are the hardest
part of a dataset to document. Their meaning lives in how they were
computed rather than in what was measured. For example, `SST_grad` is
degrees per kilometre by central differences on a longitude-latitude
lattice. Nothing about the column name or its numbers says so. That
knowledge is already in this package. It may as well be emitted in the
form an archive can read.

## Usage

``` r
eml_attributes(env_dat, vars = NULL, units = NULL)
```

## Arguments

- env_dat:

  an `sf` POINT object that has been through this package

- vars:

  columns to describe, or `NULL` for every covariate column

- units:

  named character vector giving the EML unit of source columns, for
  example `c(TEMP_INSITU = "celsius")`. Merged over the defaults for the
  variables datamatch serves, which are already known

## Value

a data frame with one row per column, carrying `attributeName`,
`attributeDefinition`, `measurementScale`, `domain`, `unit` and
`numberType`

## Details

The result is a data frame in the shape `EML::set_attributes()`
consumes. The derivoce package does not depend on the `EML` package and
does not write XML. The table is handed over. The EML package turns it
into a document:

    attributes <- eml_attributes(env)
    EML::set_attributes(attributes, col_classes = eml_col_classes(env))

## Units that cannot be known

A derived unit is usually a function of the source unit. A gradient of
temperature is degrees per kilometre, and a gradient of chlorophyll is
mg/m^3 per kilometre. The source unit has to be known before the derived
one can be.

The variables `datamatch` serves are known already. Those are the
Copernicus physics and biogeochemistry variables, the seafloor terrain
from `attach_bathymetry()` and the climate indices from
`attach_climate_index()`. A workflow built on those needs no `units`
argument. Pass one for anything else, or to override a default.

Anything still unresolved comes back with `unit = NA` and an
`attributeDefinition` that names the gap, rather than with a plausible
guess. An archived dataset with confidently wrong units is worse than
one with an obvious hole in it.

Source columns that this package did not create are described as
`"not derived by derivoce"` for the same reason. They are left for you
to document.

A unit given in `units` under a column's own name is used for that
column before anything this package would say. Some derivoce names, such
as `speed`, `N`, `radius` and `density`, are common words. A column of
your own under one of them is otherwise described as derivoce's.

A temporal gradient (`<var>_tgrad`) is a rate per hour, day, month or
year, set by `per` in
[`temporal_gradient()`](https://camilleross.org/derivoce/reference/temporal_gradient.md).
The column name does not record which. Its unit is `NA` until given, for
example `units = c(SST_tgrad = "celsiusPerMonth")`.

## Measurement scale

A quantity is `"ratio"` unless its zero is arbitrary, in which case it
is `"interval"`. The interval cases are a temperature in Celsius or
Fahrenheit, sea surface height, aspect, sigma-theta, and lags and
trailing means, minima, maxima, medians and sums of these. A difference,
rate or spread of any of them, such as an anomaly, a gradient or a
standard deviation, has a true zero and is ratio. The flags and labels
are `in_eddy`, `polarity`, `mhw_event` and logical columns. Those are
`"nominal"`, and `mhw_category` is `"ordinal"`. They carry a
`textDomain` and no unit. EML gives a unit only to a quantity.

## Custom units

EML validates units against a standard dictionary of 195 entries.
Several of the quantities here are not in it, among them per second, per
second squared, per day and metres squared per second squared. Those
must be declared alongside the attributes or the document will not
validate.
[`eml_custom_units()`](https://camilleross.org/derivoce/reference/eml_custom_units.md)
returns exactly the declarations the attribute table needs. It returns
none if every unit used happened to be standard.

## See also

[`eml_custom_units()`](https://camilleross.org/derivoce/reference/eml_custom_units.md),
[`derived_indices()`](https://camilleross.org/derivoce/reference/derived_indices.md)

## Examples

``` r
if (FALSE) { # \dontrun{
env <- horizontal_gradient(env, "SST")
env <- eke(env)

attributes <- eml_attributes(env, units = c(SST = "celsius"))
custom <- eml_custom_units(attributes)
} # }
```
