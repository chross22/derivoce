# The denominators a derived unit is composed with

A derived unit is the source unit with one of these appended, as
`celsius` and `PerKilometer` make `celsiusPerKilometer`. `factor`
converts the denominator to its SI unit (metre or second), and is `NA`
for a calendar month or year, whose length varies.

## Usage

``` r
eml_unit_denominators()
```

## Value

a data frame of `suffix`, `word`, `dimension` and `factor`
