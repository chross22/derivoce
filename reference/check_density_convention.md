# Check that two density levels use the same convention

Full density sits near 1025 kg/m^3 and sigma-theta near 25. Within a
real column the two levels differ by a few kg/m^3 at most. A difference
above 100 means one level is on each convention. The resulting N^2 would
be positive and some 300 times too large. No other check would catch it.

## Usage

``` r
check_density_convention(shallow, deep, shallow_name, deep_name)
```

## Arguments

- shallow, deep:

  the two density vectors

- shallow_name, deep_name:

  their column names, for the message

## Value

`NULL`, invisibly. The function stops if the conventions are mixed
