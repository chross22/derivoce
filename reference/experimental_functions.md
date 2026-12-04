# Functions whose methods are not yet settled

derivoce has two kinds of function. Most compute a textbook quantity by
a textbook formula — a central-difference gradient, a calendar lag, the
UNESCO equation of state — and are checked against analytic cases. The
functions listed here involve method choices, tuning or simplifications
that have not been validated against a reference, and each has known
limitations recorded in `docs/audit.md`. Their arguments, defaults,
column names and results may change between releases.

## Usage

``` r
experimental_functions()
```

## Value

A character vector of the experimental functions' names.

## Details

Each experimental function says so in its help page, under
"Experimental", with the specific reason. The first call of each in a
session also prints a one-line note;
`options(derivoce.quiet_experimental = TRUE)` silences it.

Improvements are welcome: a validation against a published result or a
reference implementation, a fix for a listed limitation, or a case where
a function gives the wrong answer. Open an issue or a pull request at
<https://github.com/chross22/derivoce/issues>.

## Examples

``` r
experimental_functions()
#>  [1] "decompose_covariate"          "detect_eddies"               
#>  [3] "distance_to_eddy"             "distance_to_front"           
#>  [5] "eady_growth_rate"             "eastern_gom_box"             
#>  [7] "eastern_gom_salinity"         "front_frequency"             
#>  [9] "fsle"                         "ftle"                        
#> [11] "marine_heatwave"              "northeast_channel_inflow"    
#> [13] "northeast_channel_section"    "residence_time"              
#> [15] "scotian_shelf_inflow"         "scotian_shelf_inflow_section"
#> [17] "section_transport"            "water_mass_fraction"         
```
