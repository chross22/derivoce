# Warn about cells where the growth rate cannot be defined

Counts the cells that had a stratification and a shear but no growth
rate, because the column was not stably stratified or the latitude was
too near the equator. Cells with no stratification or no shear at all
are not counted: they are missing data, not instability, and counting
them would warn on every masked grid. Fires whenever any cell is
affected.

## Usage

``` r
warn_eady_undefined(n2, f, shear)
```

## Arguments

- n2:

  buoyancy frequency squared

- f:

  Coriolis parameter

- shear:

  vertical shear, `NA` where a velocity or the layer is missing

## Value

invisible `NULL`
