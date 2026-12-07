# Endpoints of the named sections

The endpoints are exposed so that the geometry behind each index can be
inspected, plotted or adjusted, rather than sitting as a constant inside
a function body. Neither one reproduces a specific published section.

## Usage

``` r
scotian_shelf_inflow_section()

northeast_channel_section()
```

## Value

a list with `from` and `to`, each `c(longitude, latitude)`

## How the sections were placed

They were placed **in-sample** rather than by eye. Both were selected on
GLORYS monthly surface velocities and scored on the same months. Two
diagnostics were used:

- **capture fraction**, `|mean flow . n|` over `|mean flow|`, which is 1
  when the current crosses the section squarely and 0 when it runs along
  it

- **endpoint ratio**, the larger endpoint normal velocity over the peak
  along the section, which is near zero when the section spans the
  current rather than cutting through it

An earlier pair chosen from a map scored 0.65 and 0.27 on capture for
January to April 2010. The Northeast Channel one ran nearly along the
channel axis. Its transport was the difference between two opposing
halves. A search over January to April 2010, keeping only lines with net
transport into the Gulf, gave a pair scoring 0.99 and 0.93 on those four
months, although the Channel line fell to 0.59 over the winters of 2008
to 2012.

The current pair is as follows:

- **Cape Sable** is the line from the 2010 search, kept after a re-check
  over all 60 months of 2008 to 2012, where capture is about 0.72 over
  the 60 months, 0.75 in winter and 0.65 in summer. A line scoring 0.78
  was rejected because its winter transport nearly vanished. The normal
  points about 259 degrees true, west-southwest.

- **Northeast Channel** was re-placed by a search over the 60 months,
  scoring capture, its month-to-month spread and the endpoint ratio. It
  scores 0.80 on capture over the 60 months and 0.84 over the winters,
  with an endpoint ratio of 0.36. Along it, depth runs about 60 m on the
  Browns Bank side, 250 m in the channel and 75 m on Georges Bank. It
  crosses the channel rather than running along it. The normal points
  about 290 degrees true, west-northwest.

Every score above is in-sample. No out-of-sample test or endpoint-jitter
sensitivity band exists (`docs/audit.md`, item 9).

Both normals point into the Gulf. That was verified explicitly rather
than inferred from the endpoint order. A test asserts that each is
mostly westward.

`docs/methods.md` records the derivation.
`docs/section-placement-diagnostics.R` re-runs it on any `uo`/`vo`
extract.

## Experimental

Both sections' endpoints were selected on GLORYS 2010 and 2008 to 2012,
with net inflow into the Gulf among the criteria, in the same period the
indices are judged on. There is no out-of-sample test and no endpoint
sensitivity band (`docs/audit.md`, item 9).

Improvements are welcome. See
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md).

## See also

[`section_transport()`](https://camilleross.org/derivoce/reference/section_transport.md)
for an arbitrary line

## Examples

``` r
scotian_shelf_inflow_section()
#> scotian_shelf_inflow_section() is experimental: its method is not yet validated, and its
#>   results may change. See the "Experimental" section of ?scotian_shelf_inflow_section.
#>   Improvements are welcome at https://github.com/chross22/derivoce/issues
#>   Shown once per session; options(derivoce.quiet_experimental = TRUE)
#>   silences it.
#> $from
#> [1] -66.15  43.54
#> 
#> $to
#> [1] -65.95  42.76
#> 
northeast_channel_section()
#> northeast_channel_section() is experimental: its method is not yet validated, and its
#>   results may change. See the "Experimental" section of ?northeast_channel_section.
#>   Improvements are welcome at https://github.com/chross22/derivoce/issues
#>   Shown once per session; options(derivoce.quiet_experimental = TRUE)
#>   silences it.
#> $from
#> [1] -66.19  42.72
#> 
#> $to
#> [1] -66.61  41.88
#> 
```
