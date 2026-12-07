# Category of each event, from its peak

Hobday et al. (2018) categorise an event by its peak. The peak is the
step of largest excess over the climatology divided by that step's
threshold margin.

## Usage

``` r
event_category(id, excess, margin)
```

## Arguments

- id:

  event labels, 0 outside an event

- excess:

  departure from the climatology, sign-corrected

- margin:

  the threshold's departure from the climatology, sign-corrected

## Value

an integer vector, 1 to 4 within an event and `NA` outside one
