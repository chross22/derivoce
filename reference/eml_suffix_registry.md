# What each suffixed derived column means

Patterns are matched against the end of a column name, longest first, so
that `_front_dist` is not mistaken for a rolling statistic. Each entry
supplies a function giving the unit. Most derived units are built from
the source column's own unit.

## Usage

``` r
eml_suffix_registry()
```

## Value

a list of pattern entries

## Details

An entry with `keeps_level = TRUE` holds values on the source's own
scale, as a lag or a trailing mean does. It takes the source's
measurement scale. For example, a lag of a Celsius temperature is
interval, like the temperature itself. Every other entry is a
difference, rate, distance or fraction. Those have a true zero and are
ratio.
