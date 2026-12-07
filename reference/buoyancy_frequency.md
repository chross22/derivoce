# Buoyancy frequency between two depths

The buoyancy frequency says how strongly the water column is stratified.
It is the frequency at which a parcel displaced vertically would
oscillate, squared, written \\N^2\\ and equal to
\\-(g/\rho_0)\\\partial\rho/\partial z\\.

## Usage

``` r
buoyancy_frequency(
  env_dat,
  shallow,
  deep,
  depths,
  frequency = FALSE,
  name = NULL
)
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return

- shallow:

  name of the density column for the shallower level, in kg/m^3 or as
  sigma-theta. Both give the same answer, since only the difference
  enters, but both levels must use the same convention. Levels that
  differ by more than 100 kg/m^3 anywhere are an error, since no ocean
  column does and a mixed pair would put about 1000 kg/m^3 into the
  difference

- deep:

  name of the density column for the deeper level

- depths:

  the depths of the two levels in metres, shallower first, positive
  downwards. Each is either a number shared by every row or the name of
  a numeric column giving that level's depth per row, such as the water
  depth for a bottom level, as in `c(0, 100)`, `c(0, "BOTTOM_DEPTH")` or
  `list(0, "BOTTOM_DEPTH")`. Two numbers in the wrong order are an
  error. With a column, rows where the deeper level is not below the
  shallower one, such as a cell shallower than a fixed upper level, are
  `NA`, with a warning giving their number. Where every row is like
  that, the levels are swapped and it is an error. A depth column with
  negative values is an error, since it is likely an elevation

- frequency:

  return \\N\\ in s^-1 instead of \\N^2\\ in s^-2. `N` is `NA` wherever
  the column is unstable, since the root of a negative number is not a
  frequency

- name:

  name for the new column

## Value

`env_dat` with a stratification column

## Details

Stratification decides how much work mixing has to do. It governs a
great deal of what plankton do. A strongly stratified column keeps a
surface bloom in the light and cuts it off from nutrients below, while a
weakly stratified one lets both mix.
[`vertical_gradient()`](https://camilleross.org/derivoce/reference/vertical_gradient.md)
approximates the same idea with a temperature difference. That is a
reasonable proxy only where salinity is uniform. In the Gulf of Maine it
is not. Scotian Shelf inflow is fresh enough to stratify water that is
barely warmer at the surface.

## Getting the two levels

There are two routes, depending on the source.

`datamatch::accessCopernicus()` takes a `depth` argument and returns one
level per call. A second call at a different depth gives the deeper
level. The two are joined as columns on the same points:

    surface <- datamatch::accessCopernicus(vars = c("SST", "SSS"), depth = c(0, 1), ...)
    deep    <- datamatch::accessCopernicus(vars = c("SST", "SSS"), depth = c(90, 100), ...)

`accessHYCOM()` and `accessFVCOM()` instead serve the bottom as named
variables, `BOTT` and `BOTS` beside `SST` and `SSS`. One fetch then
carries both levels. The second depth is the water depth rather than a
chosen one. That makes a surface-to-bottom **density** difference
available. A surface-and-bottom fetch from Copernicus gives a
temperature difference only. Copernicus serves `bottomT` but no bottom
salinity.

The water depth differs from cell to cell. For a bottom level `depths`
takes the name of a column holding each row's depth in metres in place
of a number, as in `depths = c(0.494, "BOTTOM_DEPTH")` or
`list(0.494, "BOTTOM_DEPTH")`. The column is whatever water depth was
joined to the points, ideally from the model's own bathymetry so that it
matches the level the bottom values came from. A single number would
give every cell the same layer thickness. \\N^2\\ would then be off by
the ratio of the true thickness to the assumed one. In 50 m of water
against an assumed 100 m it would come back at twice its value.

Either way, compute a density for each level with
[`potential_density()`](https://camilleross.org/derivoce/reference/potential_density.md)
and pass both here.

## What a two-level estimate describes

The result is a **bulk** stratification over the layer between the two
depths rather than a profile. Where a sharp pycnocline sits between the
levels, the true peak \\N^2\\ at that interface is far larger than the
layer average reported here. The depth of the peak is invisible.

The choice of levels does much of the work. The trap is the mixed layer.
Where the two levels straddle its base, \\N^2\\ is dominated by how much
of the well-mixed layer was included rather than by the stratification
itself. That alone makes it vary through the season. Be sure to compare
the levels against `MLD` before reading a seasonal cycle into the
result.

Negative values are returned rather than suppressed. They mean denser
water sits above lighter water. That is genuine convective instability
in winter. Otherwise it is usually a sign that the two levels are not
the ones intended.

## See also

[`potential_density()`](https://camilleross.org/derivoce/reference/potential_density.md),
[`vertical_gradient()`](https://camilleross.org/derivoce/reference/vertical_gradient.md),
[`eady_growth_rate()`](https://camilleross.org/derivoce/reference/eady_growth_rate.md)

## Examples

``` r
if (FALSE) { # \dontrun{
env <- potential_density(env, "SST", "SSS", name = "rho_surface")
env <- potential_density(env, "SST_deep", "SSS_deep", name = "rho_deep")
env <- buoyancy_frequency(env, "rho_surface", "rho_deep",
                          depths = c(0.494, 92.326))
} # }
```
