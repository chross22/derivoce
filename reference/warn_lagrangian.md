# Warn when a Lagrangian diagnostic returns too little

A field that is mostly `NA` is the expected result of asking for a
longer trajectory than the domain can hold, and every individual `NA` is
correct. What is not acceptable is returning that silently: the caller
sees a sparse column and cannot tell an unsuitable domain from a broken
function.

## Usage

``` r
warn_lagrangian(fn, na_fraction, detail, advice, threshold = 0.5)
```

## Arguments

- fn:

  name of the calling function, for the message

- na_fraction:

  fraction of the output that is `NA`

- detail:

  one or more sentences diagnosing the cause

- advice:

  what the caller can change

- threshold:

  warn when the `NA` fraction exceeds this

## Value

invisibly `NULL`

## Details

The warning is given when fewer than half the points have a value.
Losing a margin to the domain edge is normal and does not need saying
every time; on a grid of ordinary size that margin is well under half.
Below half, the result describes a minority of the domain, which is
worth knowing before it enters a model. The message states the usable
fraction, so the caller can judge it rather than only learn that a
threshold was crossed.
