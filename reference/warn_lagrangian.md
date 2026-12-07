# Warn when a Lagrangian diagnostic returns too little

A field that is mostly `NA` is the expected result of asking for a
longer trajectory than the domain can hold. Every individual `NA` is
correct. Returning that silently is not acceptable. The caller sees a
sparse column and cannot tell an unsuitable domain from a broken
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
every time. On a grid of ordinary size that margin is well under half.
Below half, the result describes a minority of the domain rather than
the domain. The message states the usable fraction. The caller can then
judge the result rather than only learn that a threshold was crossed.
