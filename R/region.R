#' Anomaly of a covariate averaged over a box
#'
#' Each cell's departure from its own reference is taken. Those departures are
#' then averaged over a lon/lat box in each time step. The result is **one
#' number per time step**, broadcast to every row. It behaves like a climate
#' index rather than a map.
#'
#' The order matters when cells come and go. Averaging the values first and
#' subtracting afterwards turns a change in which cells were observed into a
#' change in the index. For example, a box of a 30 PSU cell and a 34 PSU cell
#' reads fresh in any month the 34 cell is missing. Averaging departures does
#' not. A missing cell removes its anomaly from the mean rather than its level.
#' Steps where too few cells were observed to stand for the box are `NA`, as
#' `min_coverage` sets out.
#'
#' `box_anomaly()` is the simplest of the region-scale indices and often the
#' most robust. It asks whether conditions in a place were unusual, without
#' needing velocities or endmembers. It survives on products where the other
#' methods cannot run.
#'
#' @section Limitations:
#' A box mean says that conditions changed rather than that water moved. A
#' fresh anomaly in the eastern Gulf of Maine is consistent with more Scotian
#' Shelf inflow. It is equally consistent with local runoff, rainfall or ice
#' melt. Where a transport across a section measures the crossing directly, a
#' box anomaly measures its most visible consequence and leaves the
#' interpretation to you.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param var covariate column to average
#' @param box named list with `xmin`, `xmax`, `ymin`, `ymax`, in degrees
#' @param reference `"climatology"`, the default, removes each cell's own mean
#'   per calendar month, so only departures from the usual conditions for that
#'   month survive. `"record"` removes each cell's mean over the whole series
#'   and leaves the seasonal cycle in. `"none"` returns the box mean of the
#'   values themselves, which does move with coverage. A climatology needs
#'   several years. A cell's calendar month seen only once is its own mean. Its
#'   anomaly is then exactly zero. The function warns.
#' @param name name for the new column
#' @param min_coverage the fraction of the box's cells, counting those with a
#'   value at any step, that must have a value at a step for it to be reported.
#'   Below it the step is `NA`. A step with no cells at all is always `NA`

#' @return `env_dat` with an anomaly column added, in the units of `var`
#' @examples
#' \dontrun{
#' env <- box_anomaly(env, "SSS", box = list(
#'   xmin = -68.5, xmax = -66.5, ymin = 43.0, ymax = 44.5
#' ))
#' }
#' @seealso [eastern_gom_salinity()], [derived_indices()]
#' @export
box_anomaly <- function(env_dat, var, box,
                        reference = c("climatology", "record", "none"),
                        name = NULL, min_coverage = 0.5) {
  reference <- match.arg(reference)
  resolve_vars(env_dat, var)
  warn_undated(env_dat)
  check_unique_locations(env_dat, match_step_index(env_dat, time_steps(env_dat)))
  box <- check_box(box)

  xy <- sf::st_coordinates(env_dat)
  inside <- xy[, 1] >= box$xmin & xy[, 1] <= box$xmax &
    xy[, 2] >= box$ymin & xy[, 2] <= box$ymax

  if (!any(inside)) {
    stop("The box contains no grid points.",
         "\n  box:  x [", box$xmin, ", ", box$xmax, "]  y [",
         box$ymin, ", ", box$ymax, "]",
         "\n  data: x [", signif(min(xy[, 1]), 6), ", ", signif(max(xy[, 1]), 6),
         "]  y [", signif(min(xy[, 2]), 6), ", ", signif(max(xy[, 2]), 6), "]",
         call. = FALSE)
  }

  if (!is.numeric(min_coverage) || length(min_coverage) != 1 ||
      !is.finite(min_coverage) || min_coverage < 0 || min_coverage > 1) {
    stop("`min_coverage` must be a single number between 0 and 1.",
         call. = FALSE)
  }

  steps <- time_steps(env_dat)
  step_index <- match_step_index(env_dat, steps)
  values <- env_dat[[var]]
  cells <- location_key(env_dat)

  # Each cell against its own reference first, so a cell dropping out of a step
  # removes its anomaly from the average rather than its level.
  groups <- anomaly_groups(env_dat, reference)
  departure <- if (reference == "none") {
    values
  } else {
    values - group_stat(values, groups, mean)
  }

  if (reference == "climatology") {
    per_group <- tapply(!is.na(values[inside]), groups[inside], sum)
    per_group <- per_group[per_group > 0]
    if (length(per_group) == 0 || min(per_group) < 2) {
      warning("box_anomaly(): some cells have a single value in a calendar ",
              "month, so their anomaly\n  for that month is exactly zero.",
              "\n  A monthly climatology needs several years: with one year ",
              "there is one value per month to average.",
              "\n  Fetch a longer series, or use reference = \"record\" to ",
              "compare against the whole-series mean instead.", call. = FALSE)
    } else if (min(per_group) == 2) {
      warning("box_anomaly(): some cells have only two values in a calendar ",
              "month, so their anomalies
  for that month are plus or minus ",
              "half the difference between the two.",
              "
  Fetch a longer series for an anomaly against a ",
              "climatology.", call. = FALSE)
    }
  }

  # Coverage is measured against the cells the box ever has a value for, so a
  # land cell inside the box does not count against every step.
  observed <- inside & !is.na(values)
  n_cells <- length(unique(cells[observed]))

  # One mean per time step, over the cells inside the box.
  anomaly <- vapply(seq_len(nrow(steps)), function(i) {
    here <- departure[step_index == i & observed]
    # The tolerance stops 0.3 * 10 = 3.0000000000000004 refusing three cells.
    if (length(here) == 0 || length(here) < min_coverage * n_cells - 1e-9) {
      return(NA_real_)
    }
    mean(here)
  }, numeric(1))

  suffix <- switch(reference, none = "_box", record = "_box_anom",
                   climatology = "_box_anom")
  env_dat[[name %||% paste0(var, suffix)]] <- anomaly[step_index]
  env_dat
}

#' Eastern Gulf of Maine salinity index
#'
#' The index is the surface salinity anomaly over the eastern Gulf of Maine,
#' the region where Scotian Shelf inflow first appears after rounding Cape
#' Sable. Negative values are fresher than usual. That indicates a stronger
#' inflow of cold fresh Scotian Shelf Water.
#'
#' The approach follows Grodsky et al. (2025), who showed that satellite
#' surface salinity in the eastern Gulf tracks winter Scotian Shelf inflow and
#' relates it to the coastal and interior pathways the water then takes. Their
#' index is built from SMAP satellite salinity. This computes the same kind of
#' quantity from whatever gridded salinity field is supplied to it. It is **not
#' a reproduction of their published series** and should not be compared to it
#' value for value.
#'
#' @section Why the index is a seasonal one:
#' The signal is a winter one. Scotian Shelf Water arrives in the upper layers
#' of the Gulf in winter, roughly six months after the late-summer deep influx
#' of warm salty water. A whole-year mean mixes the two regimes together and
#' dilutes the thing being measured. Be sure to restrict the record to winter
#' months at the fetch, or to subset it afterwards, rather than reading an
#' annual value as an inflow index.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param salinity name of the surface salinity column, in PSU
#' @param reference passed to [box_anomaly()]
#' @param name name for the new column
#' @param min_coverage passed to [box_anomaly()]
#' @return `env_dat` with an `egom_salinity` column, in PSU
#' @references
#' Grodsky SA, Vandemark D, Levin J (2025). An eastern Gulf of Maine salinity
#' index for monitoring winter Scotian Shelf inflow and its relation to coastal
#' and interior pathways. *Journal of Geophysical Research: Oceans* **130**(5).
#' \doi{10.1029/2024JC021891}
#' @examples
#' \dontrun{
#' env <- eastern_gom_salinity(env)
#' }
#' @seealso [box_anomaly()], [eastern_gom_box()], [scotian_shelf_inflow()]
#' @section Experimental:
#' The box approximates the region of Grodsky et al. (2025) and the index has
#' not been checked against their published series.
#'
#' Improvements are welcome. See [experimental_functions()].
#' @export
eastern_gom_salinity <- function(env_dat, salinity = "SSS",
                                 reference = c("climatology", "record", "none"),
                                 name = "egom_salinity", min_coverage = 0.5) {
  experimental("eastern_gom_salinity")
  box_anomaly(env_dat, var = salinity, box = eastern_gom_box(),
              reference = match.arg(reference), name = name,
              min_coverage = min_coverage)
}

#' The eastern Gulf of Maine box
#'
#' The box is exposed so that the region behind [eastern_gom_salinity()] can be
#' inspected or plotted. It is approximate. It is not the exact footprint of
#' any published index.
#'
#' @return a named list with `xmin`, `xmax`, `ymin`, `ymax`
#' @examples
#' eastern_gom_box()
#' @section Experimental:
#' The box approximates the region of Grodsky et al. (2025) and has not been
#' checked against their published series.
#'
#' Improvements are welcome. See [experimental_functions()].
#' @export
eastern_gom_box <- function() {
  experimental("eastern_gom_box")
  list(xmin = -68.0, xmax = -66.0, ymin = 43.0, ymax = 44.5)
}

#' Validate a bounding box
#'
#' @param box a candidate named list
#' @return the box, as a plain list
#' @keywords internal
check_box <- function(box) {
  needed <- c("xmin", "xmax", "ymin", "ymax")
  if (!is.list(box) || !all(needed %in% names(box))) {
    stop("`box` must be a list with xmin, xmax, ymin, and ymax.", call. = FALSE)
  }
  box <- lapply(box[needed], as.numeric)
  if (any(!is.finite(unlist(box)))) {
    stop("`box` values must all be finite numbers.", call. = FALSE)
  }
  if (box$xmin >= box$xmax || box$ymin >= box$ymax) {
    stop("`box` is empty: xmin must be below xmax and ymin below ymax.",
         call. = FALSE)
  }
  box
}
