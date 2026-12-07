# Split a covariate into trend, seasonal cycle and what is left

Each cell's series is separated into the parts it is made of: a
long-term trend, a repeating seasonal cycle and the residual departure
from both. The pieces are additive, so that
`value = mean + trend + seasonal + residual` to numerical precision. Any
one of them can be used on its own.

## Usage

``` r
decompose_covariate(
  env_dat,
  vars = NULL,
  degree = 1,
  components = c("trend", "seasonal", "residual", "slope", "slope_se"),
  suffix = "_"
)
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return

- vars:

  covariate columns, or `NULL` for all numeric ones

- degree:

  polynomial degree of the trend. 1 is a straight line

- components:

  which of `"trend"`, `"seasonal"`, `"residual"`, `"slope"` and
  `"slope_se"` to add

- suffix:

  appended to each covariate name, before the component name

## Value

`env_dat` with one column per covariate per component

## Details

The separation is worth making because the parts answer different
questions and are easy to confuse. In a warming shelf sea, a raw
temperature anomaly that still contains the trend largely encodes *which
year it is*. A model given it will fit the trend and appear to have
learned something about temperature. The residual is the part that says
whether this month was warm *for its year and season*. That is usually
the ecological question.

## What each part is

- **trend** is the fitted long-term component, centred on zero, in the
  units of the covariate. `degree = 1` is a straight line. A higher
  degree follows a trend that curves. A high degree starts absorbing
  variability that is not a trend. \* **seasonal** is the average
  departure for each calendar month, taken after the trend is removed
  and centred on zero. It repeats every year by construction. It cannot
  represent a seasonal cycle that is itself changing. \* **residual** is
  everything else. It is what
  [`cell_anomaly()`](https://camilleross.org/derivoce/reference/cell_anomaly.md)
  with `detrend = TRUE` returns. \* **slope** is the rate of change per
  year, one number per cell, repeated on its rows. Only defined for
  `degree = 1`, where the trend is a line and a single rate describes
  it. \* **slope_se** is the standard error of `slope`, per year, from
  the same least-squares fit. It assumes independent residuals. Monthly
  ocean anomalies are usually autocorrelated, which makes it too small.
  Be sure to read it as a lower bound. It does show a slope from three
  years as less certain than one from thirty. `slope` alone does not.

## What the fit needs

Fitting a trend of `degree` needs at least `degree + 2` values for that
cell, one more value than the trend has parameters, so that something is
left to judge the fit by. A cell with too little history is given `NA`
throughout rather than a line through two points with a residual of
exactly zero. The function warns.

The trend and the seasonal cycle are estimated **together**, in one fit,
rather than one being removed before the other is measured. Taken in
sequence, whichever goes first absorbs part of the other. That happens
in both directions.

A trend removed first picks up part of the seasonal cycle. The trend is
fitted against elapsed days, and calendar months are of unequal length.
A twelve-month cycle sampled on the first of each month is not
orthogonal to a straight line in days. A series containing nothing but a
seasonal cycle comes out with a spurious trend worth a few percent of
its amplitude. A seasonal cycle removed first picks up part of the trend
whenever the record does not contain whole years. For example, in a
series starting in July and warming throughout, the later months carry
more warm years than the earlier ones. The "cycle" then acquires a step
that is really the trend.

Fitting both at once removes each one conditional on the other. Neither
failure then occurs. The cost is that the seasonal term needs enough
observations to afford a parameter per calendar month. It is fitted only
when at least as many residual degrees of freedom remain after it as it
has parameters. With twelve months and a straight line that means two
full years. A seasonal term on one or two residual degrees of freedom
passes almost exactly through the data and leaves the slope to chase
noise. Where it cannot be afforded, it is reported as zero rather than
estimated badly. The function warns.

A calendar month with no values in a cell has no seasonal term to
estimate. `seasonal` and `residual` are `NA` on its rows. `trend` is
still defined there, being a function of time alone.

## Experimental

The seasonal cycle is a fixed monthly step function, and the trend a
polynomial in elapsed days. `slope_se` assumes independent residuals. It
understates the uncertainty of a trend in autocorrelated data. The
method has not been validated against an established decomposition such
as STL.

Improvements are welcome. See
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md).

## See also

[`cell_anomaly()`](https://camilleross.org/derivoce/reference/cell_anomaly.md),
[`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md),
[`index_series()`](https://camilleross.org/derivoce/reference/index_series.md)

## Examples

``` r
if (FALSE) { # \dontrun{
env <- decompose_covariate(env, "SST")
# adds SST_trend, SST_seasonal, SST_residual

# How fast is each cell warming, in degrees per year, and how sure is that?
env <- decompose_covariate(env, "SST", components = c("slope", "slope_se"))
} # }
```
