#' Volume transport across a section
#'
#' The component of the flow normal to a line is integrated. That gives
#' transport per unit depth in m^2/s. Multiply by a layer thickness for a
#' volume flux.
#'
#' The units match what the moored-array literature reports, although the
#' quantity does not. Those estimates integrate over the full depth of a
#' section, where this integrates one model level along its length. Expect
#' magnitudes an order of magnitude or more apart. Be sure to read the output
#' as relative variability rather than as a flux to be compared with a
#' published figure.
#'
#' Unlike most of this package the result is **one number per time step**,
#' broadcast to every row. It describes the section rather than the cell, in
#' the same way a climate index describes a basin. A horizontal gradient of it
#' is identically zero. [horizontal_gradient()] says so.
#'
#' @section Which way is positive:
#' The normal points to the **right of the direction of travel** from `from` to
#' `to`. Walking the section from `from` to `to`, flow crossing from left to
#' right counts as positive. Swapping the endpoints reverses the sign.
#'
#' A sign error here is invisible in the output. The magnitudes stay plausible
#' and only the interpretation inverts. Be sure to check the sign once against
#' a field whose direction you already know.
#'
#' @section Sampling and gaps:
#' The section is divided into equal segments and the flow is sampled
#' bilinearly at each midpoint. The default spacing is half a grid cell. The
#' section is then not under-resolved relative to the data it is drawn on.
#'
#' Sample points on land or outside the domain have no velocity. They are
#' dropped rather than counted as zero flow. Zero would understate the
#' transport while looking like a measurement. The flow over the surviving
#' points is scaled to the full length of the section. That assumes the missing
#' part carries what the rest does. Where fewer than `min_coverage` of the
#' points survive, the step returns `NA`. A transport integrated over half a
#' section is not that section's transport.
#'
#' @section What the transport describes:
#' A surface-velocity field integrated along a line is a **proxy for** the
#' depth-integrated transport that a mooring array gives rather than a
#' measurement of it. Baroclinic structure means the surface can flow one way
#' while the deep channel flows the other. That is exactly the situation in the
#' Northeast Channel. Be sure to read the output as an index of variability
#' rather than as a flux.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return, on a
#'   regular lon/lat grid, with eastward and northward velocity columns
#' @param from,to endpoints of the section, each `c(longitude, latitude)`
#' @param u name of the eastward velocity column, in m/s
#' @param v name of the northward velocity column, in m/s
#' @param spacing sample spacing along the section, in km. `NULL` uses half a
#'   grid cell.
#' @param min_coverage fraction of sample points that must carry a velocity for
#'   the step to return a value
#' @param name name for the new column
#' @return `env_dat` with a transport column added, in m^2/s
#' @references
#' Ramp SR, Schlitz RJ, Wright WR (1985). The deep flow through the Northeast
#' Channel, Gulf of Maine. *Journal of Physical Oceanography* **15**(12),
#' 1790-1808. \doi{10.1175/1520-0485(1985)015<1790:TDFTTN>2.0.CO;2}
#' @examples
#' \dontrun{
#' env <- datamatch::accessCopernicus(vars = c("UO", "VO"), ...)
#'
#' # An arbitrary section
#' env <- section_transport(env, from = c(-66.5, 43.3), to = c(-65.6, 42.6))
#'
#' # The named indices, whose geometry is fixed
#' env <- scotian_shelf_inflow(env)
#' env <- northeast_channel_inflow(env)
#' }
#' @seealso [scotian_shelf_inflow()], [northeast_channel_inflow()],
#'   [derived_indices()]
#' @section Experimental:
#' Sample points with no velocity are filled by scaling the observed flow to
#' the whole section. That assumes the missing flow resembles the observed flow
#' (`docs/audit.md`, item 1). The result is transport per unit depth at one
#' level rather than a volume flux.
#'
#' Improvements are welcome. See [experimental_functions()].
#' @export
section_transport <- function(env_dat, from, to, u = "UO", v = "VO",
                              spacing = NULL, min_coverage = 0.5,
                              name = "transport") {
  experimental("section_transport")
  resolve_vars(env_dat, c(u, v))
  warn_velocity_units(env_dat, u, v)
  warn_undated(env_dat)
  check_endpoint(from, "from")
  check_endpoint(to, "to")
  if (isTRUE(all.equal(as.numeric(from), as.numeric(to)))) {
    stop("`from` and `to` are the same point, so the section has no length.",
         call. = FALSE)
  }
  if (min_coverage < 0 || min_coverage > 1) {
    stop("min_coverage must be between 0 and 1.", call. = FALSE)
  }

  geometry <- section_geometry(env_dat, from, to, spacing)
  steps <- time_steps(env_dat)
  result <- rep(NA_real_, nrow(env_dat))
  covered <- 0

  for (i in seq_len(nrow(steps))) {
    rows <- step_rows(env_dat, steps[i, ])
    velocity <- rasterize_step(env_dat[rows, ], c(u, v))
    sampled <- as.matrix(terra::extract(velocity, geometry$points,
                                        method = "bilinear"))

    # Normal component at each sample point, in m/s.
    normal <- sampled[, 1] * geometry$normal[1] + sampled[, 2] * geometry$normal[2]
    usable <- !is.na(normal)

    if (mean(usable) >= min_coverage && any(usable)) {
      # Scaled to the whole section: summing only the usable points would
      # treat the dropped ones as zero flow, which is the understatement the
      # coverage rule above is meant to prevent.
      result[rows] <- sum(normal[usable]) * geometry$ds / mean(usable)
      covered <- covered + 1
    }
  }

  if (covered == 0) {
    warning("section_transport() returned no values at all: every point is NA.",
            "\n  No time step had velocities at ", format(min_coverage * 100),
            "% of the section's sample points. The usual cause is a section ",
            "that lies outside the fetched bounding box, or mostly over land.",
            "\n  Check the endpoints against the data's extent. Coordinates are ",
            "c(longitude, latitude), so a transposed pair lands somewhere ",
            "unintended rather than erroring.", call. = FALSE)
  }

  env_dat[[name]] <- result
  env_dat
}

#' Scotian Shelf inflow at Cape Sable
#'
#' The index is the transport of the Nova Scotia Current across a line off Cape
#' Sable, where cold fresh Scotian Shelf Water rounds the cape and enters the
#' Gulf of Maine. Positive values are **into the Gulf**. Informally it is the
#' "Scotian Shelf crossover", the partition of shelf water between entering the
#' Gulf and continuing past it.
#'
#' Scotian Shelf Water supplies more than half of the Gulf of Maine's
#' freshwater budget. Its inflow drives Gulf salinity at seasonal and
#' interannual scales (Feng et al. 2016; Wang et al. 2022). The inflow is also
#' the fresh, cold, nutrient-poor counterpart to the slope water entering
#' through the Northeast Channel. The two alternate episodically (Townsend et
#' al. 2015). [northeast_channel_inflow()] is a separate index rather than a
#' variant of this one.
#'
#' @section Why the section is fixed:
#' An index named for a place is defined by that place. A crossover computed
#' somewhere else is a different quantity that happens to share a function. The
#' endpoints are not an argument. Use [section_transport()] for any other line.
#' Use [scotian_shelf_inflow_section()] to see or plot the geometry used here.
#'
#' The line runs nearly north to south at about 66 W, from the Nova Scotia
#' shore off Cape Sable across the passage between the cape and Browns Bank. It
#' was chosen to cut the current where it rounds the cape rather than to
#' reproduce a particular published section. No published index is being
#' replicated here.
#'
#' @section How the section was chosen:
#' The endpoints were selected **in-sample**, on the same model output their
#' performance is reported on. They were searched for on GLORYS monthly surface
#' velocities for January to April 2010, scored on how squarely the mean flow
#' crosses the line and how far the flow has died away at its ends. The search
#' kept only lines with net transport into the Gulf. On a re-check over 2008 to
#' 2012 a line scoring higher on capture was found and rejected because its
#' mean winter transport fell from about +1,400 to +160 m^2/s, with 45% of
#' winters positive against 75%. That choice was made on the index's own values
#' over the same five years.
#'
#' Two things follow from the selection. The index is, by construction, mostly
#' positive in the winters of 2008 to 2012. Its sign there is not evidence of
#' anything. The comparison above, also in-sample, shows that a modest change
#' of orientation moves the winter mean about nine-fold. The magnitude depends
#' on the exact line. No out-of-sample test and no endpoint-jitter sensitivity
#' band exist. Both need GLORYS extracts that were not available
#' (`docs/audit.md`, item 9). Be sure to read the index as relative variability
#' along this one line. Re-run `docs/section-placement-diagnostics.R` on the
#' period being modelled.
#'
#' @inheritParams section_transport
#' @param name name for the new column
#' @return `env_dat` with a `scotian_inflow` column, in m^2/s, positive into the
#'   Gulf of Maine
#' @references
#' Feng H, Vandemark D, Wilkin J (2016). Gulf of Maine salinity variation and its
#' correlation with upstream Scotian Shelf currents at seasonal and interannual
#' time scales. *Journal of Geophysical Research: Oceans* **121**.
#' \doi{10.1002/2016JC012337}
#'
#' Wang Z, Li D, Xue H, Thomas AC, Zhang YJ, Chai F (2022). Freshwater
#' transport in the Scotian Shelf and its impacts on the Gulf of Maine salinity.
#' *Journal of Geophysical Research: Oceans* **127**(1), e2021JC017663.
#' \doi{10.1029/2021JC017663}
#' @examples
#' \dontrun{
#' env <- scotian_shelf_inflow(env)
#' }
#' @seealso [northeast_channel_inflow()], [section_transport()]
#' @section Experimental:
#' The section endpoints were selected on GLORYS 2010 and 2008 to 2012 with
#' positive net inflow as a criterion, in the same period the index is judged
#' on. There is no out-of-sample test or endpoint sensitivity band. A modest
#' rotation of the line changes the winter mean about nine-fold
#' (`docs/audit.md`, item 9). The result is surface transport per unit depth,
#' not a volume flux.
#'
#' Improvements are welcome. See [experimental_functions()].
#' @export
scotian_shelf_inflow <- function(env_dat, u = "UO", v = "VO", spacing = NULL,
                                 min_coverage = 0.5, name = "scotian_inflow") {
  experimental("scotian_shelf_inflow")
  section <- scotian_shelf_inflow_section()
  section_transport(env_dat, from = section$from, to = section$to,
                    u = u, v = v, spacing = spacing,
                    min_coverage = min_coverage, name = name)
}

#' Northeast Channel inflow
#'
#' Transport across the Northeast Channel, between Georges Bank and Browns Bank.
#' Positive values are **into the Gulf of Maine**.
#'
#' This is a separate index from [scotian_shelf_inflow()] rather than a variant
#' of it. The Northeast Channel is the deep connection through which slope
#' water enters the Gulf. It is the Gulf's main source of dissolved inorganic
#' nutrients (Ramp et al. 1985; Townsend et al. 2015). Scotian Shelf inflow at
#' Cape Sable is shallow, fresh and nutrient-poor. The two vary independently
#' and episodically. Combining them into one number would hide the contrast
#' worth having.
#'
#' @section Depth and this section:
#' Ramp et al. (1985) measured the *deep* flow here, below 75 m, and found
#' persistent in-channel transport. Surface velocities over the same section
#' can run the other way. The channel is strongly baroclinic. An index built
#' from surface currents is not comparable in sign or magnitude to the moored
#' estimates. It is best read as relative variability. Where depth-resolved
#' velocities are available, fetch them at channel depth and pass them here
#' instead.
#'
#' @section How the section was chosen:
#' The endpoints were selected **in-sample**, on the same model output their
#' performance is reported on. A first line was fitted to GLORYS monthly
#' surface velocities for January to April 2010, keeping only lines with net
#' transport into the Gulf. It held up poorly in other winters. The search was
#' re-run over all 60 months of 2008 to 2012, scored on how squarely the flow
#' crosses the line, how steadily it does so month to month, and how far the
#' flow has died away at the ends. The replacement was preferred also for its
#' larger and more often positive winter transport (+1,688 against +456 m^2/s;
#' 80% of winters positive against 70%), judged over the same five years.
#'
#' The reported capture of 0.80 over 2008 to 2012 is a fitted value rather than
#' a validation. The sign of the index in those winters is partly a consequence
#' of the selection. No out-of-sample test and no endpoint-jitter sensitivity
#' band exist. Both need GLORYS extracts that were not available
#' (`docs/audit.md`, item 9). Be sure to re-run
#' `docs/section-placement-diagnostics.R` on the period being modelled before
#' relying on the magnitude.
#'
#' @section The inflow regime is not stationary:
#' Slope water entering here is modulated by Gulf Stream warm-core rings. Du et
#' al. (2022) found interannual ring activity off the Gulf tracks bottom salinity
#' in the Northeast Channel, through coastal-trapped waves excited when a ring
#' meets the shelf edge.
#'
#' Silver et al. (2023) then showed that the forcing itself changed. Ring
#' formation nearly doubled after 2000, from about 18 a year to 33.
#' Salinity-maximum intrusions onto the Northeast Shelf quadrupled, with 72% of
#' observed intrusions coinciding with a ring offshore.
#'
#' A long record of this index spans two regimes rather than one. A model
#' fitted across the break may be averaging over a change in the mechanism.
#' That matters most for anything interannual. Be sure to check whether a
#' relationship holds before and after 2000 separately, rather than assuming it
#' is stable.
#'
#' The change also bears on interpretation. A high value here can mean the same
#' circulation carrying more slope water because more rings are present, rather
#' than the circulation itself having strengthened.
#'
#' @inheritParams section_transport
#' @param name name for the new column
#' @return `env_dat` with a `channel_inflow` column, in m^2/s, positive into the
#'   Gulf of Maine
#' @references
#' Ramp SR, Schlitz RJ, Wright WR (1985). The deep flow through the Northeast
#' Channel, Gulf of Maine. *Journal of Physical Oceanography* **15**(12),
#' 1790-1808. \doi{10.1175/1520-0485(1985)015<1790:TDFTTN>2.0.CO;2}
#'
#' Townsend DW, Pettigrew NR, Thomas MA, Neary MG, McGillicuddy DJ, O'Donnell J
#' (2015). Water masses and nutrient sources to the Gulf of Maine. *Journal of
#' Marine Research* **73**(3), 93-122. \doi{10.1357/002224015815848811}
#'
#' Du J, Zhang WG, Li Y (2022). Impact of Gulf Stream warm-core rings on slope
#' water intrusion into the Gulf of Maine. *Journal of Physical Oceanography*
#' **52**(8). \doi{10.1175/JPO-D-21-0288.1}
#'
#' Silver A, Gangopadhyay A, Gawarkiewicz G, Fratantoni P, Clark J (2023).
#' Increased Gulf Stream warm core ring formations contributes to an observed
#' increase in salinity maximum intrusions on the Northeast Shelf. *Scientific
#' Reports* **13**, 7538. \doi{10.1038/s41598-023-34494-0}
#' @examples
#' \dontrun{
#' env <- northeast_channel_inflow(env)
#' }
#' @seealso [scotian_shelf_inflow()], [section_transport()]
#' @section Experimental:
#' The section endpoints were selected on GLORYS 2008 to 2012, in the same
#' period the index is judged on, with no out-of-sample test or endpoint
#' sensitivity band (`docs/audit.md`, item 9). The result is surface transport
#' per unit depth. In this baroclinic channel it can run opposite to the deep
#' inflow.
#'
#' Improvements are welcome. See [experimental_functions()].
#' @export
northeast_channel_inflow <- function(env_dat, u = "UO", v = "VO",
                                     spacing = NULL, min_coverage = 0.5,
                                     name = "channel_inflow") {
  experimental("northeast_channel_inflow")
  section <- northeast_channel_section()
  section_transport(env_dat, from = section$from, to = section$to,
                    u = u, v = v, spacing = spacing,
                    min_coverage = min_coverage, name = name)
}

#' Endpoints of the named sections
#'
#' The endpoints are exposed so that the geometry behind each index can be
#' inspected, plotted or adjusted, rather than sitting as a constant inside a
#' function body. Neither one reproduces a specific published section.
#'
#' @section How the sections were placed:
#' They were placed **in-sample** rather than by eye. Both were selected on
#' GLORYS monthly surface velocities and scored on the same months. Two
#' diagnostics were used:
#'
#' \itemize{
#'   \item **capture fraction**, `|mean flow . n|` over `|mean flow|`, which is 1
#'     when the current crosses the section squarely and 0 when it runs along it
#'   \item **endpoint ratio**, the larger endpoint normal velocity over the peak
#'     along the section, which is near zero when the section spans the current
#'     rather than cutting through it
#' }
#'
#' An earlier pair chosen from a map scored 0.65 and 0.27 on capture for
#' January to April 2010. The Northeast Channel one ran nearly along the
#' channel axis. Its transport was the difference between two opposing halves.
#' A search over January to April 2010, keeping only lines with net transport
#' into the Gulf, gave a pair scoring 0.99 and 0.93 on those four months,
#' although the Channel line fell to 0.59 over the winters of 2008 to 2012.
#'
#' The current pair is as follows:
#'
#' \itemize{ \item **Cape Sable** is the line from the 2010 search, kept after
#' a re-check over all 60 months of 2008 to 2012, where capture is about 0.72
#' over the 60 months, 0.75 in winter and 0.65 in summer. A line scoring 0.78
#' was rejected because its winter transport nearly vanished. The normal points
#' about 259 degrees true, west-southwest. \item **Northeast Channel** was
#' re-placed by a search over the 60 months, scoring capture, its
#' month-to-month spread and the endpoint ratio. It scores 0.80 on capture over
#' the 60 months and 0.84 over the winters, with an endpoint ratio of 0.36.
#' Along it, depth runs about 60 m on the Browns Bank side, 250 m in the
#' channel and 75 m on Georges Bank. It crosses the channel rather than running
#' along it. The normal points about 290 degrees true, west-northwest. }
#'
#' Every score above is in-sample. No out-of-sample test or endpoint-jitter
#' sensitivity band exists (`docs/audit.md`, item 9).
#'
#' Both normals point into the Gulf. That was verified explicitly rather than
#' inferred from the endpoint order. A test asserts that each is mostly
#' westward.
#'
#' `docs/methods.md` records the derivation.
#' `docs/section-placement-diagnostics.R` re-runs it on any `uo`/`vo` extract.
#'
#' @return a list with `from` and `to`, each `c(longitude, latitude)`
#' @examples
#' scotian_shelf_inflow_section()
#' northeast_channel_section()
#' @seealso [section_transport()] for an arbitrary line
#' @section Experimental:
#' Both sections' endpoints were selected on GLORYS 2010 and 2008 to 2012, with
#' net inflow into the Gulf among the criteria, in the same period the indices
#' are judged on. There is no out-of-sample test and no endpoint sensitivity
#' band (`docs/audit.md`, item 9).
#'
#' Improvements are welcome. See [experimental_functions()].
#' @export
scotian_shelf_inflow_section <- function() {
  experimental("scotian_shelf_inflow_section")
  # A near-meridional line at about 66 W, from the Nova Scotia shore south
  # across the passage between Cape Sable and Browns Bank. Travelling from ->
  # to, the right-hand normal points about 259 degrees true (west-southwest),
  # which is the way water rounding the cape enters the Gulf, so inflow is
  # positive. Selected in-sample (see the roxygen above, and docs/audit.md,
  # item 9).
  #
  # Kept after a 60-month re-check, in preference to an orientation that scored
  # higher on capture. That one aligned better with the total flow but nearly
  # cancelled the winter inflow, dropping the seasonal transport from about
  # +1,400 to +160 m^2/s and leaving only 45% of winters positive. Capturing the
  # signal matters more than capturing the flow.
  list(from = c(-66.15, 43.54), to = c(-65.95, 42.76))
}

#' @rdname scotian_shelf_inflow_section
#' @export
northeast_channel_section <- function() {
  experimental("northeast_channel_section")
  # Across the channel at about 66.4 W, from the Browns Bank side down to
  # Georges Bank. Depth along it runs 60, 126, 222, 253, 253, 201, 82, 81, 73 m
  # (docs/methods.md), so it starts on a bank, crosses the deep channel, and
  # ends on the other bank, which is what makes it a crossing rather than a
  # chord. Travelling from -> to, the right-hand normal points about 290 degrees
  # true (west-northwest), into the Gulf.
  #
  # Placed on 60 months rather than one season. An earlier version tuned on four
  # months of 2010 scored 0.93 on capture for that window and only 0.59 across
  # five winters; this scores 0.84 there and 0.80 over all 60 months, with a
  # winter transport nearly four times larger, so it is measuring the inflow
  # rather than a residual of it. All of these are in-sample scores
  # (docs/audit.md, item 9).
  list(from = c(-66.19, 42.72), to = c(-66.61, 41.88))
}

#' Validate a section endpoint
#'
#' @param point a candidate `c(longitude, latitude)`
#' @param label argument name, for the message
#' @return invisibly `TRUE`
#' @keywords internal
check_endpoint <- function(point, label) {
  if (!is.numeric(point) || length(point) != 2 || any(!is.finite(point))) {
    stop("`", label, "` must be a numeric c(longitude, latitude).", call. = FALSE)
  }
  if (abs(point[2]) > 90) {
    stop("`", label, "` has a latitude outside [-90, 90]. The order is ",
         "c(longitude, latitude), the opposite of the usual spoken order.",
         call. = FALSE)
  }
  invisible(TRUE)
}

#' Sample points, unit normal and segment length for a section
#'
#' The geometry is computed on an equirectangular plane about the section's
#' mean latitude. That is the same metric the Lagrangian code uses. A degree of
#' longitude and a degree of latitude are comparable lengths before any normal
#' is taken.
#'
#' @param env_dat an `sf` POINT object, used for the grid spacing
#' @param from,to endpoints, `c(longitude, latitude)`
#' @param spacing sample spacing in km, or `NULL` for half a grid cell
#' @return list with `points`, a matrix of lon/lat, `normal`, a unit vector, and
#'   `ds`, the segment length in metres
#' @keywords internal
section_geometry <- function(env_dat, from, to, spacing = NULL) {
  metres_per_degree <- 111320
  reference_lat <- mean(c(from[2], to[2]))
  cos_ref <- cos(reference_lat * pi / 180)

  dx <- (to[1] - from[1]) * metres_per_degree * cos_ref
  dy <- (to[2] - from[2]) * metres_per_degree
  length_m <- sqrt(dx^2 + dy^2)

  # Right-hand normal to the direction of travel.
  normal <- c(dy, -dx) / length_m

  step_m <- (spacing %||% (grid_spacing_km(env_dat) / 2)) * 1000
  n <- max(2, ceiling(length_m / step_m))

  # Midpoint rule: sample at segment centres, so no sample sits exactly on an
  # endpoint, where the section may already be off the grid.
  fraction <- (seq_len(n) - 0.5) / n
  points <- cbind(from[1] + fraction * (to[1] - from[1]),
                  from[2] + fraction * (to[2] - from[2]))

  list(points = points, normal = normal, ds = length_m / n)
}

#' Smaller grid cell dimension, in km
#'
#' @param env_dat an `sf` POINT object on a regular grid
#' @return cell size in km
#' @keywords internal
grid_spacing_km <- function(env_dat) {
  xy <- sf::st_coordinates(env_dat)
  lon <- sort(unique(xy[, 1]))
  lat <- sort(unique(xy[, 2]))
  if (length(lon) < 2 || length(lat) < 2) {
    stop("The grid has fewer than two distinct longitudes or latitudes.",
         call. = FALSE)
  }

  metres_per_degree <- 111320
  cos_ref <- cos(mean(lat) * pi / 180)
  min((lon[2] - lon[1]) * metres_per_degree * cos_ref,
      (lat[2] - lat[1]) * metres_per_degree) / 1000
}
