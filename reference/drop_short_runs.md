# Clear runs of exceeding steps shorter than the minimum duration

Clear runs of exceeding steps shorter than the minimum duration

## Usage

``` r
drop_short_runs(flag, piece, min_steps)
```

## Arguments

- flag:

  logical vector in time order

- piece:

  integer label of each element's unbroken stretch of time

- min_steps:

  shortest run kept

## Value

the flag vector with short runs set `FALSE`
