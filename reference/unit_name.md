# Default name for a column whose unit depends on `per`

The EML registry describes a derived column by its name, so a column
holding metres under the name that means kilometres would be archived
wrongly by a factor of 1000. Each unit therefore has its own default
name, and a name the registry holds for the other unit is refused.

## Usage

``` r
unit_name(name, per, defaults, what = "name")
```

## Arguments

- name:

  the name the caller gave, or `NULL` for the default

- per:

  the unit in use, one of `names(defaults)`

- defaults:

  named character vector, unit to default name

- what:

  the argument name, for the message

## Value

the name to use
