# FTLE from a flow map

The flow map is differentiated to get the deformation gradient. The
Cauchy-Green strain tensor is formed from it. The exponential separation
rate is returned.

## Usage

``` r
ftle_from_flow_map(seeds, final, integration_days)
```

## Arguments

- seeds:

  two-column matrix of starting lon/lat, on a regular grid

- final:

  two-column matrix of ending lon/lat

- integration_days:

  integration length in days, unsigned

## Value

numeric vector of FTLE values, in 1/day

## Details

Positions are converted to metres on an equirectangular plane about the
grid centre before differentiating. The strain tensor is then computed
in a single consistent metric rather than mixing degrees of longitude
and latitude, which have different physical lengths.
