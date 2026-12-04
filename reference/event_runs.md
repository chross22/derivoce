# Label runs of consecutive exceeding time steps, per cell

Works in calendar time rather than row order or step position: a run is
split wherever two of a cell's steps are not one record step apart,
whether the missing step is absent from that cell or from the whole
record, and `min_steps` applies to each piece.

## Usage

``` r
event_runs(env_dat, exceeds, min_steps = 1L, max_gap = 0L)
```

## Arguments

- env_dat:

  an `sf` POINT object

- exceeds:

  logical, one per row

- min_steps:

  shortest run kept

- max_gap:

  non-exceeding steps that may be bridged

## Value

a list with `id` (0 outside an event) and `duration`

## Details

The order is that of Hobday et al. (2016): runs shorter than `min_steps`
are discarded first, and only then are the surviving runs joined across
gaps of up to `max_gap` steps. Two short runs never make an event
together.
