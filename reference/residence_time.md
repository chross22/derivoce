# How long water stays in a place

A particle is released at every point inside a box and advected until it
leaves. That gives the time the water starting there remained. Long
residence means a retentive place, such as a gyre, a basin or the lee of
a bank, where anything with a life stage measured in weeks can complete
it without being swept out. Short residence means water is passing
through.

## Usage

``` r
residence_time(
  env_dat,
  box = NULL,
  u = "UO",
  v = "VO",
  max_days = 60,
  step_hours = 6,
  direction = c("forward", "backward"),
  name = NULL
)
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return

- box:

  named list with `xmin`, `xmax`, `ymin`, `ymax`, the region water is
  considered to be residing in. It defaults to the extent of the data.
  That measures retention by the domain itself and is rarely the
  intended region

- u:

  name of the eastward velocity column, in m/s

- v:

  name of the northward velocity column, in m/s

- max_days:

  longest residence measured. Particles still inside at this point are
  censored here

- step_hours:

  integration step

- direction:

  `"forward"` for how long water will stay, `"backward"` for how long it
  has already been there

- name:

  name for the new column. The censoring flag is named after it with
  `_censored` appended

## Value

`env_dat` with two columns added, the residence time in days and its
censoring flag, `<name>_censored`, which is 1 if the particle was still
inside at `max_days` and 0 if it left. Both are `NA` outside the box and
for particles that left the velocity field or ran aground without
leaving the box. A particle runs aground when any cell its velocity is
interpolated from is land, meaning the velocity there is `NA`. A record
of a single time step has no flow to follow. Every particle is then `NA`

## Details

Residence time is the quantity behind a great deal of plankton
distribution that concentration alone cannot explain. *Calanus*
accumulates in the deep basins of the Gulf of Maine partly because the
circulation holds water there long enough. A covariate that says so is
closer to the mechanism than one that says the water is currently cold.

## Censoring

A particle still inside the box when `max_days` runs out has a residence
time of *at least* that rather than equal to it. The column records
`max_days` for those particles. That makes it right-censored data.
Treating it as a measurement biases every summary of it downwards, the
more so the more retentive the site.

A second column, named after the first with `_censored` appended, marks
them. It is 1 where the particle was still inside at `max_days`, 0 where
it left and the residence time is a measured duration, and `NA` wherever
the residence time is `NA`. A value of `max_days` alone cannot say
which. A particle that left at exactly `max_days` reads the same. The
pair is the input a survival model expects, as in
`survival::Surv(time, 1 - censored)`.

The function warns with the fraction censored. Where that fraction is
large, the options are to raise `max_days`, to treat the column as
censored and model it accordingly, or to use it only as an ordering
rather than as a duration. Averaging it is not safe.

## Resolution

Membership is tested once per step. A residence time is the first check
after the particle actually left. That puts it at or above the true
value by less than `step_hours`. That is the resolution of the answer,
and on a short window it is a large share of it. For example, a 6-hour
step resolves a 2-day residence to about one part in eight. Be sure to
shorten the step when the residences being compared are themselves
short.

## Cost

The cost is one particle per point per time step, integrated up to
`max_days` at `step_hours`. That is the same order of work as
[`ftle()`](https://camilleross.org/derivoce/reference/ftle.md) and
rather more of it. The window is usually longer. Start with a short
`max_days` on a small domain.

## Experimental

Trajectories share
[`ftle()`](https://camilleross.org/derivoce/reference/ftle.md)'s scheme.
That is a fixed `step_hours`, bilinear interpolation and land as a
barrier. Exit is detected once per step. A residence time is resolved
only to `step_hours`, as "Resolution" sets out. The method is checked
against analytic crossing times in a steady current rather than against
a reference implementation on real data.

Improvements are welcome. See
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md).

## See also

[`ftle()`](https://camilleross.org/derivoce/reference/ftle.md),
[`fsle()`](https://camilleross.org/derivoce/reference/fsle.md),
[`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Retention in the eastern Gulf of Maine.
env <- residence_time(env, box = eastern_gom_box(), max_days = 60)
} # }
```
