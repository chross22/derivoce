# Volume transport across a section

The component of the flow normal to a line is integrated. That gives
transport per unit depth in m^2/s. Multiply by a layer thickness for a
volume flux.

## Usage

``` r
section_transport(
  env_dat,
  from,
  to,
  u = "UO",
  v = "VO",
  spacing = NULL,
  min_coverage = 0.5,
  name = "transport"
)
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return, on a regular lon/lat grid, with
  eastward and northward velocity columns

- from, to:

  endpoints of the section, each `c(longitude, latitude)`

- u:

  name of the eastward velocity column, in m/s

- v:

  name of the northward velocity column, in m/s

- spacing:

  sample spacing along the section, in km. `NULL` uses half a grid cell.

- min_coverage:

  fraction of sample points that must carry a velocity for the step to
  return a value

- name:

  name for the new column

## Value

`env_dat` with a transport column added, in m^2/s

## Details

The units match what the moored-array literature reports, although the
quantity does not. Those estimates integrate over the full depth of a
section, where this integrates one model level along its length. Expect
magnitudes an order of magnitude or more apart. Be sure to read the
output as relative variability rather than as a flux to be compared with
a published figure.

Unlike most of this package the result is **one number per time step**,
broadcast to every row. It describes the section rather than the cell,
in the same way a climate index describes a basin. A horizontal gradient
of it is identically zero.
[`horizontal_gradient()`](https://camilleross.org/derivoce/reference/horizontal_gradient.md)
says so.

## Which way is positive

The normal points to the **right of the direction of travel** from
`from` to `to`. Walking the section from `from` to `to`, flow crossing
from left to right counts as positive. Swapping the endpoints reverses
the sign.

A sign error here is invisible in the output. The magnitudes stay
plausible and only the interpretation inverts. Be sure to check the sign
once against a field whose direction you already know.

## Sampling and gaps

The section is divided into equal segments and the flow is sampled
bilinearly at each midpoint. The default spacing is half a grid cell.
The section is then not under-resolved relative to the data it is drawn
on.

Sample points on land or outside the domain have no velocity. They are
dropped rather than counted as zero flow. Zero would understate the
transport while looking like a measurement. The flow over the surviving
points is scaled to the full length of the section. That assumes the
missing part carries what the rest does. Where fewer than `min_coverage`
of the points survive, the step returns `NA`. A transport integrated
over half a section is not that section's transport.

## What the transport describes

A surface-velocity field integrated along a line is a **proxy for** the
depth-integrated transport that a mooring array gives rather than a
measurement of it. Baroclinic structure means the surface can flow one
way while the deep channel flows the other. That is exactly the
situation in the Northeast Channel. Be sure to read the output as an
index of variability rather than as a flux.

## Experimental

Sample points with no velocity are filled by scaling the observed flow
to the whole section. That assumes the missing flow resembles the
observed flow (`docs/audit.md`, item 1). The result is transport per
unit depth at one level rather than a volume flux.

Improvements are welcome. See
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md).

## References

Ramp SR, Schlitz RJ, Wright WR (1985). The deep flow through the
Northeast Channel, Gulf of Maine. *Journal of Physical Oceanography*
**15**(12), 1790-1808.
[doi:10.1175/1520-0485(1985)015\<1790:TDFTTN\>2.0.CO;2](https://doi.org/10.1175/1520-0485%281985%29015%3C1790%3ATDFTTN%3E2.0.CO%3B2)

## See also

[`scotian_shelf_inflow()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow.md),
[`northeast_channel_inflow()`](https://camilleross.org/derivoce/reference/northeast_channel_inflow.md),
[`derived_indices()`](https://camilleross.org/derivoce/reference/derived_indices.md)

## Examples

``` r
if (FALSE) { # \dontrun{
env <- datamatch::accessCopernicus(vars = c("UO", "VO"), ...)

# An arbitrary section
env <- section_transport(env, from = c(-66.5, 43.3), to = c(-65.6, 42.6))

# The named indices, whose geometry is fixed
env <- scotian_shelf_inflow(env)
env <- northeast_channel_inflow(env)
} # }
```
