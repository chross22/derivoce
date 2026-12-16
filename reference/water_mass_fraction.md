# Water-mass fraction from two endmembers

The fraction of each cell that is the first of two named water masses is
estimated by projecting its temperature and salinity onto the mixing
line between the two endmembers in T-S space.

## Usage

``` r
water_mass_fraction(
  env_dat,
  endmembers,
  temperature = "SST",
  salinity = "SSS",
  residual = FALSE,
  name = NULL
)
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return

- endmembers:

  a list of exactly two named `c(temperature, salinity)` vectors. The
  fraction returned is of the **first**. The values may be named,
  `c(temperature = 6, salinity = 34.4)` or after the columns,
  `c(SST = 6, SSS = 34.4)`, and are then read by name in either order.
  Unnamed values are read by position, temperature first. Names that are
  neither, or one endmember named and the other not, are an error.

- temperature:

  name of the temperature column, in degrees C

- salinity:

  name of the salinity column, in PSU

- residual:

  also add the distance from the mixing line, as `<name>_residual`

- name:

  name for the fraction column. `NULL` uses the first endmember's name,
  lowercased, with `_frac`.

## Value

`env_dat` with a fraction column in `[0, 1]`, and optionally a residual
column

## Details

The Gulf of Maine is the standard setting for this calculation. Its deep
water is a mixture of Warm Slope Water and Labrador Slope Water in
proportions that vary episodically. The proportion sets the nutrient
supply. Labrador Slope Water is colder, fresher and nutrient-poor, while
Warm Slope Water is warmer, saltier and nutrient-rich (Townsend et al.
2015). Surface water is instead a mixture of Scotian Shelf Water with
slope water. That is the same calculation with different endmembers.

## How the fraction is computed

A cell's `(T, S)` is projected onto the line joining the two endmembers.
The fraction is where it lands. It is 1 at the first endmember and 0 at
the second.

Temperature and salinity are on different scales. Each axis is
normalised by the endmember separation in that variable before
projecting. Without that step the axis with the larger numerical spread
would dominate the answer for reasons of units rather than of
oceanography.

Values are clamped to `[0, 1]`. A cell beyond an endmember is either a
third water mass or an endmember choice that does not bracket the data.
Reporting a fraction of 1.4 would dress up that problem as a
measurement. Clamping is not silent. A warning gives the number and
share of cells it changed.

## Checking the residual

Projection always returns a fraction, even for water that is not a
mixture of these two masses at all. `residual = TRUE` adds the distance
from the mixing line in the same normalised units. That is the number
that says whether the fraction means anything. Near zero, the cell sits
on the line and the mixture is a good description. Where the distance is
large it is not.

Whether or not the column is asked for, a warning gives the number and
share of cells farther from the mixing line than the two endmembers are
from each other. That is a residual above \\\sqrt{2}\\, the line's own
length in these units. Those cells are not a mixture of the two masses
in any useful sense.

That is why the endmembers are an argument with no default. They vary by
region, season and year. A wrong pair produces confident nonsense.

## Experimental

The two-endmember mixing line, with each axis normalised by the
endmember separation, is this package's own construction and has not
been checked against a published decomposition. The example endmembers
are illustrative values rather than values taken from a cited
characterisation (`docs/audit.md`, item 17).

Improvements are welcome. See
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md).

## References

Townsend DW, Pettigrew NR, Thomas MA, Neary MG, McGillicuddy DJ,
O'Donnell J (2015). Water masses and nutrient sources to the Gulf of
Maine. *Journal of Marine Research* **73**(3), 93-122.
[doi:10.1357/002224015815848811](https://doi.org/10.1357/002224015815848811)

## See also

[`derived_indices()`](https://camilleross.org/derivoce/reference/derived_indices.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Deep water: which slope water is filling the basins?
env <- water_mass_fraction(env, endmembers = list(
  LSW = c(temperature = 6,  salinity = 34.4),
  WSW = c(temperature = 12, salinity = 35.4)
), residual = TRUE)

# Surface water: how much of this is Scotian Shelf Water?
env <- water_mass_fraction(env, endmembers = list(
  SSW   = c(temperature = 2,  salinity = 32.0),
  slope = c(temperature = 10, salinity = 35.0)
))
} # }
```
