# Scotian Shelf inflow at Cape Sable

The index is the transport of the Nova Scotia Current across a line off
Cape Sable, where cold fresh Scotian Shelf Water rounds the cape and
enters the Gulf of Maine. Positive values are **into the Gulf**.
Informally it is the "Scotian Shelf crossover", the partition of shelf
water between entering the Gulf and continuing past it.

## Usage

``` r
scotian_shelf_inflow(
  env_dat,
  u = "UO",
  v = "VO",
  spacing = NULL,
  min_coverage = 0.5,
  name = "scotian_inflow"
)
```

## Arguments

- env_dat:

  an `sf` POINT object with one row per location and time step, as
  datamatch's access functions return, on a regular lon/lat grid, with
  eastward and northward velocity columns

- u:

  name of the eastward velocity column, in m/s

- v:

  name of the northward velocity column, in m/s

- spacing:

  sample spacing along the section, in km. `NULL` uses half a grid cell.

- min_coverage:

  fraction of sample points that must carry a velocity for the step to
  return a value

- name:

  name for the new column

## Value

`env_dat` with a `scotian_inflow` column, in m^2/s, positive into the
Gulf of Maine

## Details

Scotian Shelf Water supplies more than half of the Gulf of Maine's
freshwater budget. Its inflow drives Gulf salinity at seasonal and
interannual scales (Feng et al. 2016; Wang et al. 2022). The inflow is
also the fresh, cold, nutrient-poor counterpart to the slope water
entering through the Northeast Channel. The two alternate episodically
(Townsend et al. 2015).
[`northeast_channel_inflow()`](https://camilleross.org/derivoce/reference/northeast_channel_inflow.md)
is a separate index rather than a variant of this one.

## Why the section is fixed

An index named for a place is defined by that place. A crossover
computed somewhere else is a different quantity that happens to share a
function. The endpoints are not an argument. Use
[`section_transport()`](https://camilleross.org/derivoce/reference/section_transport.md)
for any other line. Use
[`scotian_shelf_inflow_section()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow_section.md)
to see or plot the geometry used here.

The line runs nearly north to south at about 66 W, from the Nova Scotia
shore off Cape Sable across the passage between the cape and Browns
Bank. It was chosen to cut the current where it rounds the cape rather
than to reproduce a particular published section. No published index is
being replicated here.

## How the section was chosen

The endpoints were selected **in-sample**, on the same model output
their performance is reported on. They were searched for on GLORYS
monthly surface velocities for January to April 2010, scored on how
squarely the mean flow crosses the line and how far the flow has died
away at its ends. The search kept only lines with net transport into the
Gulf. On a re-check over 2008 to 2012 a line scoring higher on capture
was found and rejected because its mean winter transport fell from about
+1,400 to +160 m^2/s, with 45% of winters positive against 75%. That
choice was made on the index's own values over the same five years.

Two things follow from the selection. The index is, by construction,
mostly positive in the winters of 2008 to 2012. Its sign there is not
evidence of anything. The comparison above, also in-sample, shows that a
modest change of orientation moves the winter mean about nine-fold. The
magnitude depends on the exact line. No out-of-sample test and no
endpoint-jitter sensitivity band exist. Both need GLORYS extracts that
were not available (`docs/audit.md`, item 9). Be sure to read the index
as relative variability along this one line. Re-run
`docs/section-placement-diagnostics.R` on the period being modelled.

## Experimental

The section endpoints were selected on GLORYS 2010 and 2008 to 2012 with
positive net inflow as a criterion, in the same period the index is
judged on. There is no out-of-sample test or endpoint sensitivity band.
A modest rotation of the line changes the winter mean about nine-fold
(`docs/audit.md`, item 9). The result is surface transport per unit
depth, not a volume flux.

Improvements are welcome. See
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md).

## References

Feng H, Vandemark D, Wilkin J (2016). Gulf of Maine salinity variation
and its correlation with upstream Scotian Shelf currents at seasonal and
interannual time scales. *Journal of Geophysical Research: Oceans*
**121**.
[doi:10.1002/2016JC012337](https://doi.org/10.1002/2016JC012337)

Wang Z, Li D, Xue H, Thomas AC, Zhang YJ, Chai F (2022). Freshwater
transport in the Scotian Shelf and its impacts on the Gulf of Maine
salinity. *Journal of Geophysical Research: Oceans* **127**(1),
e2021JC017663.
[doi:10.1029/2021JC017663](https://doi.org/10.1029/2021JC017663)

## See also

[`northeast_channel_inflow()`](https://camilleross.org/derivoce/reference/northeast_channel_inflow.md),
[`section_transport()`](https://camilleross.org/derivoce/reference/section_transport.md)

## Examples

``` r
if (FALSE) { # \dontrun{
env <- scotian_shelf_inflow(env)
} # }
```
