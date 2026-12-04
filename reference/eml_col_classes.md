# Column classes for EML, in the order the attributes are given

`EML::set_attributes()` wants a `col_classes` vector alongside the
table, one entry per attribute, drawn from "numeric", "character",
"factor" and "Date".

## Usage

``` r
eml_col_classes(env_dat, vars = NULL)
```

## Arguments

- env_dat:

  an `sf` POINT object

- vars:

  columns, or `NULL` for every covariate column

## Value

a character vector

## Details

A flag or category stored as a number, such as `in_eddy` or
`mhw_category`, and a logical column, are labels rather than quantities,
so they are "character" here to agree with their nominal or ordinal
scale in
[`eml_attributes()`](https://camilleross.org/derivoce/reference/eml_attributes.md).

## See also

[`eml_attributes()`](https://camilleross.org/derivoce/reference/eml_attributes.md)

## Examples

``` r
if (FALSE) { # \dontrun{
EML::set_attributes(eml_attributes(env), col_classes = eml_col_classes(env))
} # }
```
