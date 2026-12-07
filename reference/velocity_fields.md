# Velocity fields for every time step, each with a land layer

The fields are built once per call rather than per Runge-Kutta stage. A
stage samples them thousands of times.

## Usage

``` r
velocity_fields(env_dat, steps, u, v)
```

## Arguments

- env_dat:

  an `sf` POINT object

- steps:

  a time-step table from
  [`time_steps()`](https://camilleross.org/derivoce/reference/time_steps.md)

- u, v:

  names of the velocity columns

## Value

list of three-layer `SpatRaster`s holding `u`, `v` and `land`
