# A derived unit built from a source unit

`NA` is returned when the source unit is unknown, rather than a guess. A
unit stated confidently and wrongly is worse than a unit left blank.

## Usage

``` r
derived_unit(source, units, per = NULL)
```

## Arguments

- source:

  the source column name

- units:

  named vector of source units

- per:

  what the source unit is divided by, as an EML-style suffix

## Value

an EML unit name, or `NA`
