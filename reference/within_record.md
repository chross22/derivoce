# Whether a time lies within the velocity record

The tolerance absorbs floating-point drift in accumulated step times.

## Usage

``` r
within_record(time, times)
```

## Arguments

- time:

  time in days

- times:

  numeric time of each raster, in days

## Value

`TRUE` or `FALSE`
