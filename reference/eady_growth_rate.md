# Eady growth rate of baroclinic instability

The growth rate says how fast baroclinic instability grows. That is the
rate at which the available potential energy stored in tilted density
surfaces is converted into eddies. It is high where a sheared, weakly
stratified flow can overturn. On this shelf that means the shelf-break
front and the edges of warm-core rings, the places eddies are actually
generated.

## Usage

``` r
eady_growth_rate(
  env_dat,
  shallow = c("UO", "VO"),
  deep,
  depths,
  stratification = "N2",
  per = c("day", "second"),
  name = NULL
)
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return

- shallow:

  length-2 character vector naming the eastward and northward velocity
  columns at the shallower level, in m/s

- deep:

  the same for the deeper level

- depths:

  the depths of the two levels in metres, shallower first, each a number
  or the name of a per-row depth column, as in
  [`buoyancy_frequency()`](https://camilleross.org/derivoce/reference/buoyancy_frequency.md).
  Pass the same as was used for the stratification, so shear and \\N^2\\
  span the same layer

- stratification:

  name of an \\N^2\\ column, in s^-2, as produced by
  [`buoyancy_frequency()`](https://camilleross.org/derivoce/reference/buoyancy_frequency.md)

- per:

  `"day"`, the default, or `"second"`

- name:

  name for the new column. `NULL` gives `eady_growth` per day and
  `eady_growth_per_s` per second. The name then says which unit it
  holds, and
  [`eml_attributes()`](https://camilleross.org/derivoce/reference/eml_attributes.md)
  archives each one under its own. Either name is refused for the other
  unit.

## Value

`env_dat` with a growth rate column, in day^-1 or s^-1

## Details

The rate is computed in the maximum-growth-rate form of Lindzen and
Farrell (1980), \\\sigma = 0.31\\\|f\|\\\|\partial U/\partial z\| / N\\,
for the instability described by Eady (1949).

**Eady is a person rather than a spelling of "eddy".** Eric Eady set out
the model in 1949. The collision is unlucky. The rate named after him is
precisely a predictor of where eddies form. The two words look
interchangeable beside each other and are not.

## What the rate needs

It needs velocities at two depths and a stratification spanning the same
layer. From Copernicus that means two calls at different `depth` ranges
joined as columns. From HYCOM it means `UO` and `VO` beside `UO_BOTTOM`
and `VO_BOTTOM`, which arrive together. See
[`buoyancy_frequency()`](https://camilleross.org/derivoce/reference/buoyancy_frequency.md),
which produces the stratification and explains how to choose the levels.

## What the rate describes

The result is an index of **where and when** instability is favoured
rather than a prediction of growth. The formula assumes
quasi-geostrophic scaling and uniform stratification through the layer,
neither of which holds exactly on a shelf. The 0.31 is the maximum over
wavenumber rather than the rate of any particular disturbance. Read it
as a comparative field.

The rate is undefined where the column is not stably stratified. \\N\\
is then not a frequency. Those cells come back as `NA` rather than as a
very large rate. Dividing by a vanishing \\N\\ would otherwise produce
one. It would look like intense instability in exactly the places where
the assumption has failed. A warning gives the number and share of such
cells whenever there are any. Cells with no stratification at all, which
is land or missing data, are `NA` too but are not counted as unstable.

The Coriolis parameter needs latitude in degrees. Points in a projected
CRS are transformed to longitude-latitude for it. Points with no CRS are
an error. Their second coordinate could be a northing in metres.

## Experimental

Shear and stratification are bulk differences across one layer between
two levels. Where the column is not close to two layers the rate does
not describe it. The quasi-geostrophic, uniform-stratification formula
has not been checked against a resolved instability calculation on this
shelf.

Improvements are welcome. See
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md).

## References

Eady ET (1949). Long waves and cyclone waves. *Tellus* **1**(3), 33-52.
[doi:10.3402/tellusa.v1i3.8507](https://doi.org/10.3402/tellusa.v1i3.8507)

Lindzen RS, Farrell B (1980). A simple approximate result for the
maximum growth rate of baroclinic instabilities. *Journal of the
Atmospheric Sciences* **37**(7), 1648-1654.
[doi:10.1175/1520-0469(1980)037\<1648:ASARFT\>2.0.CO;2](https://doi.org/10.1175/1520-0469%281980%29037%3C1648%3AASARFT%3E2.0.CO%3B2)

## See also

[`buoyancy_frequency()`](https://camilleross.org/derivoce/reference/buoyancy_frequency.md),
[`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md),
[`flow_deformation()`](https://camilleross.org/derivoce/reference/flow_deformation.md)

## Examples

``` r
if (FALSE) { # \dontrun{
env <- buoyancy_frequency(env, "rho_surface", "rho_deep",
                          depths = c(0.494, 92.326))
env <- eady_growth_rate(env,
                        shallow = c("UO", "VO"),
                        deep = c("UO_deep", "VO_deep"),
                        depths = c(0.494, 92.326))
} # }
```
