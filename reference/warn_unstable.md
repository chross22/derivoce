# Warn when the column is reported as unstable

The warning is raised whenever any cell is unstable and gives their
number and share. Below a fixed share of 10%, which was the threshold
before, a noticeable fraction of inverted cells went unremarked
(`docs/audit.md`, section 4, point 3).

## Usage

``` r
warn_unstable(n2)
```

## Arguments

- n2:

  buoyancy frequency squared

## Value

invisible `NULL`
