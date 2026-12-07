# The eastern Gulf of Maine box

The box is exposed so that the region behind
[`eastern_gom_salinity()`](https://camilleross.org/derivoce/reference/eastern_gom_salinity.md)
can be inspected or plotted. It is approximate. It is not the exact
footprint of any published index.

## Usage

``` r
eastern_gom_box()
```

## Value

a named list with `xmin`, `xmax`, `ymin`, `ymax`

## Experimental

The box approximates the region of Grodsky et al. (2025) and has not
been checked against their published series.

Improvements are welcome. See
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md).

## Examples

``` r
eastern_gom_box()
#> eastern_gom_box() is experimental: its method is not yet validated, and its
#>   results may change. See the "Experimental" section of ?eastern_gom_box.
#>   Improvements are welcome at https://github.com/chross22/derivoce/issues
#>   Shown once per session; options(derivoce.quiet_experimental = TRUE)
#>   silences it.
#> $xmin
#> [1] -68
#> 
#> $xmax
#> [1] -66
#> 
#> $ymin
#> [1] 43
#> 
#> $ymax
#> [1] 44.5
#> 
```
