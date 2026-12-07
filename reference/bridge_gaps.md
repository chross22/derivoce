# Join event runs separated by a short interruption

Join event runs separated by a short interruption

## Usage

``` r
bridge_gaps(flag, adjacent, max_gap)
```

## Arguments

- flag:

  logical vector in time order

- adjacent:

  logical, one shorter than `flag`: whether each element follows the one
  before it without a gap in calendar time

- max_gap:

  longest interruption that may be bridged

## Value

the flag vector with short gaps set `TRUE`
