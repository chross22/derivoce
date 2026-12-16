# Northeast Channel inflow

Transport across the Northeast Channel, between Georges Bank and Browns
Bank. Positive values are **into the Gulf of Maine**.

## Usage

``` r
northeast_channel_inflow(
  env_dat,
  u = "UO",
  v = "VO",
  spacing = NULL,
  min_coverage = 0.5,
  name = "channel_inflow"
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

`env_dat` with a `channel_inflow` column, in m^2/s, positive into the
Gulf of Maine

## Details

This is a separate index from
[`scotian_shelf_inflow()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow.md)
rather than a variant of it. The Northeast Channel is the deep
connection through which slope water enters the Gulf. It is the Gulf's
main source of dissolved inorganic nutrients (Ramp et al. 1985; Townsend
et al. 2015). Scotian Shelf inflow at Cape Sable is shallow, fresh and
nutrient-poor. The two vary independently and episodically. Combining
them into one number would hide the contrast worth having.

## Depth and this section

Ramp et al. (1985) measured the *deep* flow here, below 75 m, and found
persistent in-channel transport. Surface velocities over the same
section can run the other way. The channel is strongly baroclinic. An
index built from surface currents is not comparable in sign or magnitude
to the moored estimates. It is best read as relative variability. Where
depth-resolved velocities are available, fetch them at channel depth and
pass them here instead.

## How the section was chosen

The endpoints were selected **in-sample**, on the same model output
their performance is reported on. A first line was fitted to GLORYS
monthly surface velocities for January to April 2010, keeping only lines
with net transport into the Gulf. It held up poorly in other winters.
The search was re-run over all 60 months of 2008 to 2012, scored on how
squarely the flow crosses the line, how steadily it does so month to
month, and how far the flow has died away at the ends. The replacement
was preferred also for its larger and more often positive winter
transport (+1,688 against +456 m^2/s; 80% of winters positive against
70%), judged over the same five years.

The reported capture of 0.80 over 2008 to 2012 is a fitted value rather
than a validation. The sign of the index in those winters is partly a
consequence of the selection. No out-of-sample test and no
endpoint-jitter sensitivity band exist. Both need GLORYS extracts that
were not available (`docs/audit.md`, item 9). Be sure to re-run
`docs/section-placement-diagnostics.R` on the period being modelled
before relying on the magnitude.

## The inflow regime is not stationary

Slope water entering here is modulated by Gulf Stream warm-core rings.
Du et al. (2022) found interannual ring activity off the Gulf tracks
bottom salinity in the Northeast Channel, through coastal-trapped waves
excited when a ring meets the shelf edge.

Silver et al. (2023) then showed that the forcing itself changed. Ring
formation nearly doubled after 2000, from about 18 a year to 33.
Salinity-maximum intrusions onto the Northeast Shelf quadrupled, with
72% of observed intrusions coinciding with a ring offshore.

A long record of this index spans two regimes rather than one. A model
fitted across the break may be averaging over a change in the mechanism.
That matters most for anything interannual. Be sure to check whether a
relationship holds before and after 2000 separately, rather than
assuming it is stable.

The change also bears on interpretation. A high value here can mean the
same circulation carrying more slope water because more rings are
present, rather than the circulation itself having strengthened.

## Experimental

The section endpoints were selected on GLORYS 2008 to 2012, in the same
period the index is judged on, with no out-of-sample test or endpoint
sensitivity band (`docs/audit.md`, item 9). The result is surface
transport per unit depth. In this baroclinic channel it can run opposite
to the deep inflow.

Improvements are welcome. See
[`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md).

## References

Ramp SR, Schlitz RJ, Wright WR (1985). The deep flow through the
Northeast Channel, Gulf of Maine. *Journal of Physical Oceanography*
**15**(12), 1790-1808.
[doi:10.1175/1520-0485(1985)015\<1790:TDFTTN\>2.0.CO;2](https://doi.org/10.1175/1520-0485%281985%29015%3C1790%3ATDFTTN%3E2.0.CO%3B2)

Townsend DW, Pettigrew NR, Thomas MA, Neary MG, McGillicuddy DJ,
O'Donnell J (2015). Water masses and nutrient sources to the Gulf of
Maine. *Journal of Marine Research* **73**(3), 93-122.
[doi:10.1357/002224015815848811](https://doi.org/10.1357/002224015815848811)

Du J, Zhang WG, Li Y (2022). Impact of Gulf Stream warm-core rings on
slope water intrusion into the Gulf of Maine. *Journal of Physical
Oceanography* **52**(8).
[doi:10.1175/JPO-D-21-0288.1](https://doi.org/10.1175/JPO-D-21-0288.1)

Silver A, Gangopadhyay A, Gawarkiewicz G, Fratantoni P, Clark J (2023).
Increased Gulf Stream warm core ring formations contributes to an
observed increase in salinity maximum intrusions on the Northeast Shelf.
*Scientific Reports* **13**, 7538.
[doi:10.1038/s41598-023-34494-0](https://doi.org/10.1038/s41598-023-34494-0)

## See also

[`scotian_shelf_inflow()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow.md),
[`section_transport()`](https://camilleross.org/derivoce/reference/section_transport.md)

## Examples

``` r
if (FALSE) { # \dontrun{
env <- northeast_channel_inflow(env)
} # }
```
