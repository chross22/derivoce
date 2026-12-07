# The calendar unit a time function counts in

Every function that looks back in time counts in calendar units, never
in positions in the series. None of them has a default unit. Positions
are what a gap silently corrupts. A default unit would be right for one
cadence and wrong for another. The caller has to say which.

## Usage

``` r
calendar_unit(by, fn)
```

## Arguments

- by:

  the value the caller supplied, or `NULL` if none was given

- fn:

  name of the calling function, for the message

## Value

`"hour"`, `"day"`, `"month"` or `"year"`
