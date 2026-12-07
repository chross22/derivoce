# Find eddies as objects rather than as a field

[`flow_deformation()`](https://camilleross.org/derivoce/reference/flow_deformation.md)
returns the Okubo-Weiss parameter as a number per cell.
`detect_eddies()` takes the next step. The connected cells where
rotation beats strain are grouped into individual eddies. Each one is
described. A cell then carries not "how eddy-like is the flow here" but
"this point is inside an eddy, it turns this way, and it is this big".

## Usage

``` r
detect_eddies(
  env_dat,
  u = "UO",
  v = "VO",
  threshold = 0.2,
  min_cells = 4L,
  measures = c("in_eddy", "polarity", "radius"),
  per = c("km", "m"),
  suffix = ""
)
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return

- u:

  name of the eastward velocity column, in m/s

- v:

  name of the northward velocity column, in m/s

- threshold:

  multiple of the standard deviation of Okubo-Weiss below which a cell
  counts as rotational. Positive; 0.2 follows the literature

- min_cells:

  smallest connected region kept, in cells

- measures:

  any of `"in_eddy"`, `"polarity"` and `"radius"`

- per:

  distance unit for the radius, `"km"` or `"m"`. The radius column is
  `radius` per km and `radius_m` per metre

- suffix:

  appended to each measure to name its column

## Value

`env_dat` with one column per requested measure. `in_eddy` is 1, 0 or
`NA`; `polarity` and `radius` are `NA` outside an eddy

## Details

That distinction matters ecologically. The two polarities do opposite
things. A cyclonic eddy upwells at its core, lifting nutrients and often
concentrating plankton. An anticyclonic one downwells. Its core is
typically poorer. A covariate that only says "eddy" averages the two
together and can easily find nothing.

## How eddies are identified

The criterion is the Okubo-Weiss criterion of Isern-Fontanet et al.
(2003). A cell belongs to an eddy where \\W \< -\alpha\sigma_W\\, with
\\\sigma_W\\ the standard deviation of \\W\\ over that time step and
\\\alpha\\ the `threshold` argument. The published value is 0.2. It is
the default here. The threshold is a *relative* one, recomputed per
step. A quiet month still yields eddies. The criterion asks which parts
of this flow are most rotational rather than whether the flow is
energetic in absolute terms.

Connected regions are then labelled, and those smaller than `min_cells`
are discarded as noise. On a 1/12-degree product an eddy of
oceanographic interest spans many cells. A two-cell patch is more likely
to be a numerical artefact of the differencing than a feature.

## What each measure is

- **in_eddy** is 1 inside an identified eddy and 0 outside. \*
  **polarity** is +1 for cyclonic rotation and -1 for anticyclonic, from
  the sign of the eddy's mean of vorticity times the sign of latitude.
  Cyclonic is counter-clockwise in the northern hemisphere and clockwise
  in the southern. In both it upwells at the core. A cell on the equator
  contributes nothing to the mean. Rotation there has no cyclonic sense.
  \* **radius** is the equivalent radius of the eddy, \\\sqrt{A/\pi}\\
  for its area \\A\\, in `per` units. Real eddies are not discs. This is
  a size rather than a shape. See below for what it does and does not
  measure.

Cells outside any eddy are given 0 for `in_eddy` and `NA` for the
others. They have no eddy to describe. Cells where there was nothing to
judge are given `NA` for all three. Those are the outermost ring, where
the central difference has no neighbours, and anywhere the velocity
itself is missing. Over a masked product that is land. Having nothing to
judge is not the same as being outside an eddy. `in_eddy` does not
report those cells as 0. A fabricated zero over land is
indistinguishable from a measured one. It would be used as though it
were measured.

## What the radius measures

The threshold is a multiple of \\\sigma_W\\ for the whole time step. It
is one absolute level applied to every eddy in the field at once. A
strong eddy has \\\|W\|\\ far below that level over nearly its whole
core and loses almost nothing to it. A weak one only dips below it near
its centre. The patch that survives is then a fraction of the feature.
Two eddies of the same physical size can report very different radii if
one is spinning faster than the other.

On a field of Gaussian vortices with cores of 25 to 60 km, raising
`threshold` from 0.05 to 1.5 moves the reported radius of the strongest
eddy by 3 percent and that of the weakest by more than half. `radius` is
comparable between eddies of similar strength. Between time steps it is
comparable only where \\\sigma_W\\ is stable. Where the question is size
as such, read it as an index rather than as a measurement. Be sure to
hold `threshold` fixed across everything being compared.

## Detection and identity

Detection runs per time step, with no identity carried between steps.
Nothing here tracks an eddy through its life. There is no age, no
lifespan and no propagation speed. The same physical eddy carries
unrelated labels in consecutive steps. `eddy_id` is deliberately not
returned. It would invite exactly that mistake.

The Okubo-Weiss criterion is also known to be permissive in strongly
strained flow and sensitive to the smoothness of the velocity field. It
finds rotation-dominated regions. That is a good working definition of
an eddy. It is not the same thing as a closed-contour eddy from
altimetry.

## Experimental

The Okubo-Weiss threshold follows Isern-Fontanet et al. (2003). The
patch labelling and the radius are this package's own construction. They
are checked against synthetic Gaussian vortices rather than against a
reference eddy atlas.

Improvements are welcome. See
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md).

## References

Isern-Fontanet J, Garcia-Ladona E, Font J (2003). Identification of
marine eddies from altimetric maps. *Journal of Atmospheric and Oceanic
Technology* **20**(5), 772-778.
[doi:10.1175/1520-0426(2003)20\<772:IOMEFA\>2.0.CO;2](https://doi.org/10.1175/1520-0426%282003%2920%3C772%3AIOMEFA%3E2.0.CO%3B2)

## See also

[`flow_deformation()`](https://camilleross.org/derivoce/reference/flow_deformation.md),
[`distance_to_eddy()`](https://camilleross.org/derivoce/reference/distance_to_eddy.md),
[`eke()`](https://camilleross.org/derivoce/reference/eke.md)

## Examples

``` r
if (FALSE) { # \dontrun{
env <- detect_eddies(env)

# Cyclonic cores upwell, so they are the ones worth separating out.
upwelling <- env$in_eddy == 1 & env$polarity > 0
} # }
```
