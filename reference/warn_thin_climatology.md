# Warn when there is not enough history to form the requested anomaly

Counts the values present in each group, not its rows, and warns on the
thinnest group that has any: at one value the anomaly is zero, at two it
is plus or minus half their difference. A cell whose second year is all
`NA` has two rows per month and one value, and its anomalies are exactly
zero however well covered its neighbours are. Groups with no values at
all, such as land cells, produce `NA` rather than a misleading number
and are not counted.

## Usage

``` r
warn_thin_climatology(
  values,
  groups,
  reference,
  standardize,
  var = "the covariate",
  zeros = TRUE
)
```

## Arguments

- values:

  the covariate

- groups:

  the grouping vector

- reference:

  `"climatology"` or `"record"`

- standardize:

  whether a standard deviation is also needed

- var:

  the covariate's name, for the message

- zeros:

  whether to check for single-value groups giving zero anomalies.
  `FALSE` when detrending, where the fit decides that instead

## Value

invisible `NULL`, called for the warning
