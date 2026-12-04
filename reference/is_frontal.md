# Whether a gradient is frontal under a cutoff

A gradient of exactly zero is never frontal, even when the cutoff is
zero because most of the field is flat.

## Usage

``` r
is_frontal(gradients, cutoff)
```

## Arguments

- gradients:

  numeric vector of gradient magnitudes

- cutoff:

  the cutoff

## Value

logical vector, `NA` where the gradient is
