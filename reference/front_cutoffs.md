# The frontal cutoff for each time step

Shared by
[`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md)
and
[`front_frequency()`](https://camilleross.org/derivoce/reference/front_frequency.md).
A cell frontal in one is frontal in the other.

## Usage

``` r
front_cutoffs(
  gradients,
  rows_by_step,
  threshold,
  quantile,
  scope,
  min_gradient
)
```

## Arguments

- gradients:

  numeric vector of gradient magnitudes, one per row

- rows_by_step:

  list of row indices, one element per time step

- threshold:

  explicit cutoff, or `NULL`

- quantile:

  quantile used when `threshold` is `NULL`

- scope:

  `"record"` or `"step"`

- min_gradient:

  absolute floor, or `NULL` for the relative default

## Value

list with `cutoff`, one per step, and `flat`, `TRUE` for each step where
the default floor raised the cutoff above every gradient, so that a
front the quantile alone would have reported was not

## Details

With `threshold`, the cutoff is `threshold`, raised to `min_gradient` if
that is larger. Otherwise it is the `quantile` of the gradient over the
record or the step, raised to a floor. That floor is `min_gradient` when
it is given and otherwise `front_contrast` (1.5) times the median
gradient over the same scope.
