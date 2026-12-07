# Distance to the nearest eddy

`distance_to_eddy()` is the sibling of
[`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md)
and
[`distance_to_isobath()`](https://camilleross.org/derivoce/reference/distance_to_isobath.md).
Being outside an eddy but close to one is a different place from being
far from any. A binary inside-or-outside flag cannot express that. For
example, a station 5 km from a rotating core and one 300 km away both
score zero.

## Usage

``` r
distance_to_eddy(
  env_dat,
  u = "UO",
  v = "VO",
  threshold = 0.2,
  min_cells = 4L,
  polarity = c("any", "cyclonic", "anticyclonic"),
  per = c("km", "m"),
  name = NULL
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

- polarity:

  `"any"`, `"cyclonic"`, or `"anticyclonic"`

- per:

  distance unit for the radius, `"km"` or `"m"`. The radius column is
  `radius` per km and `radius_m` per metre

- name:

  name for the new column. `NULL` gives `eddy_dist` (or
  `cyclonic_eddy_dist`, `anticyclonic_eddy_dist`) per km, with `_m`
  appended per metre; the km name is refused with `per = "m"` and the
  reverse

## Value

`env_dat` with a distance column, in `per` units. A cell inside a
qualifying eddy has a distance of 0. A step containing no qualifying
eddy returns `NA` rather than a distance to nothing. Cells where there
was nothing to judge are `NA`, as `in_eddy` is in
[`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md).
Those are the outermost ring and anywhere the velocity is missing, which
over a masked product is land

## Details

`polarity` narrows the search to one kind of eddy. Because cyclonic and
anticyclonic eddies do opposite things to the water column, distance to
the nearest *cyclonic* eddy is often the covariate that carries a signal
where distance to the nearest eddy of any sort does not.

## Experimental

Eddies are found by
[`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md),
whose patch labelling is this package's own construction and is checked
against synthetic Gaussian vortices rather than against a reference eddy
atlas.

Improvements are welcome. See
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md).

## See also

[`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md),
[`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md)

## Examples

``` r
if (FALSE) { # \dontrun{
env <- distance_to_eddy(env, polarity = "cyclonic")
} # }
```
