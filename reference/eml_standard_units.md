# The units EML's dictionary defines

The 195 unit ids of the EML 2.1.1 standard dictionary. A unit outside
this list must be declared as a custom unit or the document does not
validate. Hardcoded so that
[`eml_custom_units()`](https://camilleross.org/derivoce/reference/eml_custom_units.md)
needs no suggested package at run time; a test checks it against the
dictionary shipped with `emld`.

## Usage

``` r
eml_standard_units()
```

## Value

a character vector of unit ids
