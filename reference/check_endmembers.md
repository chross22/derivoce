# Validate a pair of T-S endmembers

Values named `temperature` and `salinity`, or named after the two
columns, are put in `c(temperature, salinity)` order by name. Read by
position, a pair written salinity first gave a confident wrong fraction
(`docs/audit.md`, item 17).

## Usage

``` r
check_endmembers(
  endmembers,
  temperature = "temperature",
  salinity = "salinity"
)
```

## Arguments

- endmembers:

  a candidate list of two named numeric pairs

- temperature, salinity:

  the column names, which the values may also be named after

## Value

the endmembers, each `c(temperature, salinity)`, with list names filled
in where they are absent
