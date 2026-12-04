# Declare a composed unit

Builds the custom unit declaration for a unit that is a known unit
divided by one of
[`eml_unit_denominators()`](https://camilleross.org/derivoce/reference/eml_unit_denominators.md),
such as `metersPerSecondPerKilometer` for a velocity gradient or
`milligramsPerCubicMeterPerYear` for a chlorophyll trend. These are not
in EML's dictionary, and the combinations are too many to list in
[`eml_unit_registry()`](https://camilleross.org/derivoce/reference/eml_unit_registry.md).

## Usage

``` r
compose_unit(id)
```

## Arguments

- id:

  the unit id

## Value

a one-row data frame in the shape of
[`eml_unit_registry()`](https://camilleross.org/derivoce/reference/eml_unit_registry.md),
or `NULL` if `id` is not a known unit with a known denominator

## Details

The SI parent and multiplier are given only where the quotient is a unit
the dictionary defines: a speed per length is a frequency, and so is a
dimensionless quantity per hour or day. Otherwise the unit type, parent
and multiplier are `NA`, rather than naming a parent the dictionary
lacks.
