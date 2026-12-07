# Distance to the nearest front

Fronts are where a covariate changes sharply over a short distance. They
concentrate plankton. The local gradient alone is a blunt predictor of
that. For example, a station sitting in the middle of a smooth patch has
a gradient of zero whether the nearest front is 2 km away or 200 km
away. Those are very different places to be. Distance to the nearest
front separates them.

## Usage

``` r
distance_to_front(
  env_dat,
  var,
  threshold = NULL,
  quantile = 0.9,
  scope = c("record", "step"),
  per = c("km", "m"),
  name = NULL,
  min_gradient = NULL
)
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return

- var:

  covariate whose gradient defines the fronts

- threshold:

  absolute gradient value at or above which a cell is frontal, in units
  of `var` per `per` (so 0.05 with SST in degrees C and the default
  `per = "km"` is 0.05 degrees C per km; with `per = "m"` the same front
  is 5e-5). Takes precedence over `quantile` when given

- quantile:

  fraction of the gradient distribution treated as frontal

- scope:

  `"record"` or `"step"`; see above

- per:

  distance unit for the result: `"km"` (default) or `"m"`. Also the
  distance unit of the gradient that `threshold` is compared against

- name:

  name for the new column. `NULL` gives `<var>_front_dist` per km and
  `<var>_front_dist_m` per metre; either is refused for the other unit

- min_gradient:

  floor on the frontal cutoff, in the units of `threshold`. `NULL` (the
  default) uses 1.5 times the median gradient when the cutoff comes from
  `quantile`, and no floor with `threshold`; `0` gives the plain
  quantile rule. See "Choosing the threshold"

## Value

`env_dat` with a distance-to-front column. Cells on a front are `0`. A
time step containing no front is `NA` throughout. A distance to nothing
has no value. Cells with no gradient are `NA` as well. Those are the
outermost ring, where the central difference has no neighbours, and
anywhere `var` is missing, which over a masked product is land. Whether
those cells are near a front was never judged.

## Details

Fronts are identified by thresholding the covariate's horizontal
gradient. The distance from every cell to the nearest front cell is then
computed with a distance transform.

## Choosing the threshold

`quantile`, the default route, calls a cell frontal if its gradient is
in the top fraction of the distribution. `0.9` means the strongest 10%
of gradients.

`scope` decides what that fraction is taken over. The two answers mean
different things:

- `"record"`, the default, takes one threshold across the whole time
  series. "Front" then means the same physical sharpness in every month.
  Winter months with weak stratification may contain no fronts at all.
  That is a real result rather than a failure.

- `"step"` takes a separate threshold per time step. Every month with
  any gradient contrast then has fronts. This is the scope to use when
  the question is where the sharpest features are *this month*, rather
  than whether this month has sharp features.

A quantile on its own always selects some cells. It finds fronts in a
field that has none. On a smooth ramp it called the steepest tenth of
the field frontal. The quantile cutoff is raised to a floor. With
`min_gradient = NULL`, the default, the floor is 1.5 times the median
gradient over the same scope. On a smooth ramp, whose steepest cells are
within a few percent of its median, nothing reaches that floor. No cell
is frontal. The function warns. A field with real fronts, or even a
smooth random field without them, has a 90th percentile well above 1.5
times its median. Its result is unchanged. A number for `min_gradient`
sets the floor as an absolute gradient instead. `min_gradient = 0` gives
the plain quantile rule. No absolute default is set. The meaningful
value depends on the variable and its units.

Pass `threshold` instead to set an absolute gradient value. That is the
right choice where a physically meaningful cutoff is known. A gradient
of exactly zero is never frontal, whatever the cutoff.

## Experimental

Fronts are a plain gradient threshold, without the contextual filtering
of Belkin and O'Reilly (2009). The default contrast floor of 1.5 times
the median gradient is a heuristic chosen on synthetic fields, not
calibrated against an observed front climatology.

Improvements are welcome. See
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md).

## References

Identifying fronts by thresholding a gradient field follows the standard
approach. Belkin and O'Reilly's is the reference implementation for
satellite SST and chlorophyll. Theirs adds a contextual median filter
that preserves front shape before the gradient is taken. That matters on
noisy satellite retrievals and matters less on a model field that is
already smooth. What is done here is the plain gradient threshold, with
`scope` deciding whether the threshold is one value for the record or
one per time step.

Belkin IM, O'Reilly JE (2009). An algorithm for oceanic front detection
in chlorophyll and SST satellite imagery. *Journal of Marine Systems*
**78**(3), 319-326.
[doi:10.1016/j.jmarsys.2008.11.018](https://doi.org/10.1016/j.jmarsys.2008.11.018)

## Examples

``` r
if (FALSE) { # \dontrun{
# Distance to the sharpest 10% of thermal gradients
env <- distance_to_front(env, "SST")
# A physically defined front: 0.05 degrees C per km. `threshold` is in units
# of `var` per `per`, so in metres the same front is 5e-5 degrees C per m.
env <- distance_to_front(env, "SST", threshold = 0.05)
env <- distance_to_front(env, "SST", threshold = 5e-5, per = "m")
} # }
```
