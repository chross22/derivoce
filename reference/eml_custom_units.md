# Declarations for the units EML does not know

EML validates against a fixed dictionary. A unit outside it must be
declared as a `customUnit` or the document fails validation. Several
quantities in this package are outside it. The declarations returned
here are those for whichever units an attribute table actually used.

## Usage

``` r
eml_custom_units(attributes)
```

## Arguments

- attributes:

  a table from
  [`eml_attributes()`](https://camilleross.org/derivoce/reference/eml_attributes.md),
  or a character vector of unit names

## Value

a data frame of custom unit declarations, with no rows if every unit
used is standard

## Details

Each row carries what EML requires of a custom unit. That is an `id`
matching the `unit` in the attribute table, the `unitType` it belongs
to, the SI unit it derives from, the multiplier to reach SI and a
description.

A derived unit composed from a source unit and a denominator, such as
`metersPerSecondPerKilometer` for a velocity gradient, is declared too.
Its `unitType`, `parentSI` and `multiplierToSI` are given where the
quotient is a unit EML defines, as a velocity gradient is a frequency.
They are `NA` otherwise. A unit that is neither standard nor known here,
such as one passed in `units` for a column of your own, is warned about.
It must be declared by hand.

## See also

[`eml_attributes()`](https://camilleross.org/derivoce/reference/eml_attributes.md)

## Examples

``` r
if (FALSE) { # \dontrun{
attributes <- eml_attributes(env)
EML::set_unitList(eml_custom_units(attributes))
} # }
```
