# Warn when velocities look like they are not in m/s

Every flow function assumes m/s. Ocean currents rarely exceed 2.5 m/s,
even in the Gulf Stream core. A field whose 99th percentile speed is
above 5 m/s is almost certainly in another unit. For example, cm/s, as
some ADCP and drifter products serve, would make every rate and distance
100 times too large. A percentile is used rather than the maximum so
that one bad cell does not trigger the warning.

## Usage

``` r
warn_velocity_units(env_dat, u, v)
```

## Arguments

- env_dat:

  the input

- u, v:

  the velocity columns

## Value

`NULL`, invisibly; called for the warning
