# Vorticity, divergence, strain and Okubo-Weiss from velocity gradients

The local structure of a flow is derived from the four horizontal
derivatives of its velocity components. Together these measures say
whether a parcel of water is spinning, converging, being pulled apart,
or some combination of the three.

## Usage

``` r
flow_deformation(
  env_dat,
  u = "UO",
  v = "VO",
  measures = c("vorticity", "divergence", "strain_rate", "okubo_weiss"),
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

- measures:

  which diagnostics to add. Any of `"vorticity"`, `"divergence"`,
  `"normal_strain"`, `"shear_strain"`, `"strain_rate"`, `"okubo_weiss"`
  and `"rossby"`

- suffix:

  appended to each measure to name its column

## Value

`env_dat` with one column per requested measure. Vorticity, divergence
and the strains are in s^-1, Okubo-Weiss in s^-2, and the Rossby number
is dimensionless

## Details

All of them are instantaneous and local. They describe the flow in one
cell at one time step and need no history. That places them between
[`eke()`](https://camilleross.org/derivoce/reference/eke.md), which
needs a series to form an anomaly, and
[`ftle()`](https://camilleross.org/derivoce/reference/ftle.md) and
[`fsle()`](https://camilleross.org/derivoce/reference/fsle.md), which
advect particles through many steps. Where those two answer "how
variable is this place" and "where do trajectories separate", these
answer "what is the flow doing here, right now".

## The measures

Writing the derivatives of eastward `u` and northward `v` with respect
to eastward `x` and northward `y`:

- **vorticity**, \\\zeta = \partial v/\partial x - \partial u/\partial
  y\\, is rotation. Positive is counter-clockwise (cyclonic in the
  northern hemisphere). In an eddy that means upwelling at its core. \*
  **divergence**, \\\partial u/\partial x + \partial v/\partial y\\, is
  spreading. Negative is convergence, where surface water piles up and
  sinks. Buoyant particles and floating material accumulate there. \*
  **normal_strain**, \\\partial u/\partial x - \partial v/\partial y\\,
  and **shear_strain**, \\\partial v/\partial x + \partial u/\partial
  y\\, stretch a parcel along the axes and diagonally. \*
  **strain_rate** is their magnitude, the total rate of deformation. \*
  **okubo_weiss**, \\W = S_n^2 + S_s^2 - \zeta^2\\, compares the two.
  Negative means rotation wins. That is the interior of a coherent eddy.
  Positive means strain wins. That is the filaments between eddies,
  where water is drawn out into long thin structures. \* **rossby** is
  \\\zeta/f\\, vorticity as a fraction of planetary rotation. It is the
  dimensionless version and can be compared between latitudes. Values
  approaching 1 mean the flow is fast enough for the usual geostrophic
  balance to be breaking down.

## Limitations

These are single-time-step quantities. A large value means the flow is
deforming now rather than that it has been or will be. A coherent eddy
that persists for weeks and a momentary filament can carry the same
Okubo-Weiss value. Persistence is what
[`ftle()`](https://camilleross.org/derivoce/reference/ftle.md) and
[`fsle()`](https://camilleross.org/derivoce/reference/fsle.md) measure,
at much greater cost.

The derivatives are central differences. Like every gradient in this
package the outermost ring of cells is `NA`. The values are only as
smooth as the grid. On a coarse product a real eddy smaller than a few
cells will not appear at all.

The derivatives are taken on a local plane at each cell (eastward
distance scaled by the cosine of latitude). The curvature terms of the
spherical forms are omitted. On a sphere of radius \\a\\ at latitude
\\\phi\\, vorticity and shear strain each lack \\+u\tan\phi/a\\, and
divergence and normal strain each lack \\-v\tan\phi/a\\. At 43 degrees N
a 0.5 m/s current gives about \\7 \times 10^{-8}\\ s^-1. That is under 1
percent of the \\10^{-5}\\ s^-1 typical of mesoscale vorticity, and less
at lower latitudes. The omission matters for weak, broad flows at high
latitude. For example, a uniform eastward current returns zero vorticity
here, where on the sphere it has \\u\tan\phi/a\\.
[`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md)
uses the same planar forms.

## References

Okubo A (1970). Horizontal dispersion of floatable particles in the
vicinity of velocity singularities such as convergences. *Deep-Sea
Research and Oceanographic Abstracts* **17**(3), 445-454.
[doi:10.1016/0011-7471(70)90059-8](https://doi.org/10.1016/0011-7471%2870%2990059-8)

Weiss J (1991). The dynamics of enstrophy transfer in two-dimensional
hydrodynamics. *Physica D: Nonlinear Phenomena* **48**(2-3), 273-294.
[doi:10.1016/0167-2789(91)90088-Q](https://doi.org/10.1016/0167-2789%2891%2990088-Q)

Isern-Fontanet J, Garcia-Ladona E, Font J (2003). Identification of
marine eddies from altimetric maps. *Journal of Atmospheric and Oceanic
Technology* **20**(5), 772-778.
[doi:10.1175/1520-0426(2003)20\<772:IOMEFA\>2.0.CO;2](https://doi.org/10.1175/1520-0426%282003%2920%3C772%3AIOMEFA%3E2.0.CO%3B2)

## See also

[`eke()`](https://camilleross.org/derivoce/reference/eke.md),
[`ftle()`](https://camilleross.org/derivoce/reference/ftle.md),
[`fsle()`](https://camilleross.org/derivoce/reference/fsle.md),
[`horizontal_gradient()`](https://camilleross.org/derivoce/reference/horizontal_gradient.md)

## Examples

``` r
if (FALSE) { # \dontrun{
env <- flow_deformation(env)

# Eddy interiors are where rotation beats strain.
eddy_core <- env$okubo_weiss < 0
} # }
```
