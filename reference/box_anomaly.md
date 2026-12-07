# Anomaly of a covariate averaged over a box

Each cell's departure from its own reference is taken. Those departures
are then averaged over a lon/lat box in each time step. The result is
**one number per time step**, broadcast to every row. It behaves like a
climate index rather than a map.

## Usage

``` r
box_anomaly(
  env_dat,
  var,
  box,
  reference = c("climatology", "record", "none"),
  name = NULL,
  min_coverage = 0.5
)
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return

- var:

  covariate column to average

- box:

  named list with `xmin`, `xmax`, `ymin`, `ymax`, in degrees

- reference:

  `"climatology"`, the default, removes each cell's own mean per
  calendar month, so only departures from the usual conditions for that
  month survive. `"record"` removes each cell's mean over the whole
  series and leaves the seasonal cycle in. `"none"` returns the box mean
  of the values themselves, which does move with coverage. A climatology
  needs several years. A cell's calendar month seen only once is its own
  mean. Its anomaly is then exactly zero. The function warns.

- name:

  name for the new column

- min_coverage:

  the fraction of the box's cells, counting those with a value at any
  step, that must have a value at a step for it to be reported. Below it
  the step is `NA`. A step with no cells at all is always `NA`

## Value

`env_dat` with an anomaly column added, in the units of `var`

## Details

The order matters when cells come and go. Averaging the values first and
subtracting afterwards turns a change in which cells were observed into
a change in the index. For example, a box of a 30 PSU cell and a 34 PSU
cell reads fresh in any month the 34 cell is missing. Averaging
departures does not. A missing cell removes its anomaly from the mean
rather than its level. Steps where too few cells were observed to stand
for the box are `NA`, as `min_coverage` sets out.

`box_anomaly()` is the simplest of the region-scale indices and often
the most robust. It asks whether conditions in a place were unusual,
without needing velocities or endmembers. It survives on products where
the other methods cannot run.

## Limitations

A box mean says that conditions changed rather than that water moved. A
fresh anomaly in the eastern Gulf of Maine is consistent with more
Scotian Shelf inflow. It is equally consistent with local runoff,
rainfall or ice melt. Where a transport across a section measures the
crossing directly, a box anomaly measures its most visible consequence
and leaves the interpretation to you.

## See also

[`eastern_gom_salinity()`](https://camilleross.org/derivoce/reference/eastern_gom_salinity.md),
[`derived_indices()`](https://camilleross.org/derivoce/reference/derived_indices.md)

## Examples

``` r
if (FALSE) { # \dontrun{
env <- box_anomaly(env, "SSS", box = list(
  xmin = -68.5, xmax = -66.5, ymin = 43.0, ymax = 44.5
))
} # }
```
