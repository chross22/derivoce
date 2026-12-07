# Finite-Time Lyapunov Exponent

The exponent measures how fast two initially neighbouring water parcels
separate over an integration window. Ridges of high FTLE mark Lagrangian
coherent structures, the transport barriers and convergence lines that
organise surface flow.

## Usage

``` r
ftle(
  env_dat,
  u = "UO",
  v = "VO",
  integration_days = 14,
  direction = c("backward", "forward"),
  step_hours = 6,
  name = NULL
)
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return, on a regular lon/lat grid,
  containing eastward and northward velocity columns

- u:

  name of the eastward velocity column, in m/s

- v:

  name of the northward velocity column, in m/s

- integration_days:

  length of the integration window, in days

- direction:

  `"backward"` (attracting structures, the default) or `"forward"`
  (repelling structures)

- step_hours:

  Runge-Kutta step size, in hours. A smaller step is more accurate and
  slower, and the default resolves a particle crossing roughly one grid
  cell per step at typical shelf speeds.

- name:

  name for the new column

## Value

`env_dat` with an FTLE column added, in units of 1/day. Grid-boundary
cells and particles that leave the domain or run aground are `NA`. A
particle runs aground when any of the four cells its velocity is
interpolated from is land (`NA` velocity). A single land cell is a
barrier. Steps whose window runs past either end of the record are `NA`
too, which on a record of a single time step is every step.

## Details

The direction matters. `direction` is an argument rather than a fixed
choice:

- **Backward**, the default, integrates into the past. Ridges are then
  *attracting* structures, the places where water arriving from
  different origins converges. These are where buoyant particles and
  weak swimmers pile up. Backward is usually the direction of interest
  for plankton aggregation.

- **Forward** integrates into the future. Ridges are then *repelling*
  structures, the barriers that neighbouring parcels straddle and are
  pulled apart by. These separate water masses rather than concentrating
  them.

Particles are seeded on the covariate grid at each time step and
advected through the time-varying velocity field with a fourth-order
Runge-Kutta scheme. The resulting flow map is differentiated to give the
Cauchy-Green strain tensor. The FTLE is then

\$\$\sigma = \frac{1}{\|T\|} \ln \sqrt{\lambda\_{max}(C)}\$\$

where \\\lambda\_{max}(C)\\ is the largest eigenvalue of the strain
tensor and \\T\\ the integration time. Units are inverse days.

## Values of zero

\\\lambda\_{max}\\ is clamped to at least 1 before the logarithm. The
FTLE is never negative. \\\lambda\_{max} \< 1\\ means a neighbourhood
was compressed in every direction over the window. A divergence-free
flow cannot do that. A surface flow with convergence can. That is a real
result. It is not an exponential separation rate. It is reported as 0. A
zero means no net separation. It covers both no deformation and net
contraction. Where convergence itself is the question,
[`flow_deformation()`](https://camilleross.org/derivoce/reference/flow_deformation.md)
gives the divergence directly.

## Choosing an integration time

`integration_days` sets the scale of structure the result resolves. Too
short a window accumulates no separation. Too long a window blurs the
ridges as particles wander far from where they started. For mesoscale
ocean features, days to a few weeks is the usual range.

Note that monthly-mean velocity fields have already averaged away the
eddies that generate the sharpest structures. Those are what
`datamatch::accessCopernicus()` returns for a `P1M` product. FTLE
computed from monthly means is a real diagnostic of the mean
circulation. It is not the same quantity as FTLE from daily or hourly
fields. Its ridges are correspondingly smoother. Prefer a daily (`P1D`)
product where the choice exists.

## Experimental

Trajectories are integrated through the gridded velocity with a fixed
`step_hours`, bilinear interpolation, and land and the record ends as
barriers (`docs/audit.md`, items 2 and 50 to 52). Net contraction is
reported as zero (see "Values of zero"). The method is checked against
an analytic strain field rather than against a reference implementation
on real data.

Improvements are welcome. See
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md).

## References

Haller, G. (2015). Lagrangian coherent structures. *Annual Review of
Fluid Mechanics*, 47, 137-162.

## Examples

``` r
if (FALSE) { # \dontrun{
env <- datamatch::accessCopernicus(
  dataset_id = "cmems_mod_glo_phy_my_0.083deg_P1D-m",
  vars = c("UO", "VO"), ...
)
# Where water converges - candidate aggregation sites
env <- ftle(env, integration_days = 14)       # UO and VO are the defaults
# Where water masses are pulled apart - transport barriers
env <- ftle(env, direction = "forward")

# At depth: one model level per fetch
deep <- datamatch::accessCopernicus(vars = c("UO", "VO"), depth = c(100, 100), ...)
deep <- ftle(deep, integration_days = 14)
} # }
```
