# Look a column name up in the registries

Look a column name up in the registries

## Usage

``` r
match_registry(name, units)
```

## Arguments

- name:

  the column name

- units:

  named vector of source units

## Value

a list with `definition`, `unit`, `number`, `scale`, and `fixed`, which
is `TRUE` unless the column was matched by a suffix
