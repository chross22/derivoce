# The measurement scale of a quantity on its own level

Interval where the zero is arbitrary: a temperature in Celsius or
Fahrenheit, sea surface height above a chosen datum, and aspect, a
compass bearing whose zero is north by convention. Ratio otherwise. A
difference of any of these, such as an anomaly or a gradient, has a true
zero and is ratio, so this applies only to the column itself and to
derivations that keep its level, such as a lag.

## Usage

``` r
level_scale(name, unit)
```

## Arguments

- name:

  the column name

- unit:

  its EML unit, or `NA`

## Value

`"interval"` or `"ratio"`
