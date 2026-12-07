# Warn about cells the two endmembers do not describe

Two counts are reported, each whenever it is non-zero. The first is the
cells whose fraction was clamped to 0 or 1. The second is the cells
farther from the mixing line than the endmembers are from each other. In
the normalised units the line has length \\\sqrt{2}\\. That is the
threshold.

## Usage

``` r
warn_water_mass_fit(projection, distance, labels)
```

## Arguments

- projection:

  unclamped fraction

- distance:

  distance from the mixing line, normalised

- labels:

  the endmember names, for the message

## Value

invisible `NULL`
