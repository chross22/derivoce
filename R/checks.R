#' Typical flow speed and domain size, for diagnosing empty Lagrangian output
#'
#' FTLE and FSLE both fail the same way: a domain that is small relative to how
#' far the flow carries a parcel leaves nothing to report. The numbers needed to
#' say so are the median speed and the extent, so they are gathered once here.
#'
#' @param env_dat an `sf` POINT object
#' @param u,v velocity column names, in m/s
#' @return list with `speed` (m/s), `width_km`, and `height_km`
#' @keywords internal
flow_scale <- function(env_dat, u, v) {
  speed <- sqrt(env_dat[[u]]^2 + env_dat[[v]]^2)
  xy <- sf::st_coordinates(env_dat)
  metres_per_degree <- 111320
  mean_lat <- mean(range(xy[, 2], na.rm = TRUE))

  list(
    speed = stats::median(speed, na.rm = TRUE),
    width_km = diff(range(xy[, 1], na.rm = TRUE)) * metres_per_degree *
      cos(mean_lat * pi / 180) / 1000,
    height_km = diff(range(xy[, 2], na.rm = TRUE)) * metres_per_degree / 1000
  )
}

#' Displacement a parcel undergoes over a window, in km
#'
#' @param speed speed in m/s
#' @param days window length in days
#' @return distance in km
#' @keywords internal
displacement_km <- function(speed, days) speed * 86400 * days / 1000

#' Warn when a Lagrangian diagnostic returns too little
#'
#' A field that is mostly `NA` is the expected result of asking for a longer
#' trajectory than the domain can hold, and every individual `NA` is correct.
#' What is not acceptable is returning that silently: the caller sees a sparse
#' column and cannot tell an unsuitable domain from a broken function.
#'
#' The warning is given when fewer than half the points have a value. Losing a
#' margin to the domain edge is normal and does not need saying every time; on
#' a grid of ordinary size that margin is well under half. Below half, the
#' result describes a minority of the domain, which is worth knowing before it
#' enters a model. The message states the usable fraction, so the caller can
#' judge it rather than only learn that a threshold was crossed.
#'
#' @param fn name of the calling function, for the message
#' @param na_fraction fraction of the output that is `NA`
#' @param detail one or more sentences diagnosing the cause
#' @param advice what the caller can change
#' @param threshold warn when the `NA` fraction exceeds this
#' @return invisibly `NULL`
#' @keywords internal
warn_lagrangian <- function(fn, na_fraction, detail, advice, threshold = 0.5) {
  if (!is.finite(na_fraction) || na_fraction <= threshold) return(invisible(NULL))

  headline <- if (na_fraction >= 1) {
    paste0(fn, "() returned no values at all: every point is NA.")
  } else {
    paste0(fn, "() returned values for only ",
           format(round(100 * (1 - na_fraction), 1), nsmall = 1),
           "% of points; the rest are NA. This warning is given whenever ",
           "fewer than half the points have a value.")
  }

  warning(headline, "\n  ", detail, "\n  ", advice, call. = FALSE)
  invisible(NULL)
}

#' Is a column constant within every group?
#'
#' The shared test behind both degeneracy warnings: group by location and a
#' constant column is static through time, group by time step and it is uniform
#' across space.
#'
#' Implemented by counting distinct (group, value) pairs rather than by splitting
#' and looping, so it stays O(n) on the full point table. Comparison is exact:
#' two values differing in the last bit count as different, so this only fires on
#' columns that really are constant, never on a nearly-flat field.
#'
#' @param values a covariate column
#' @param group grouping vector of the same length
#' @return `TRUE` if every group holds a single distinct non-`NA` value
#' @keywords internal
constant_within <- function(values, group) {
  keep <- !is.na(values)
  if (!any(keep)) return(FALSE)
  pairs <- !duplicated(data.frame(group = group[keep], value = values[keep]))
  sum(pairs) == length(unique(group[keep]))
}

#' Warn about covariates a given operation cannot say anything about
#'
#' These are the cases that run to completion and return a column of perfectly
#' valid numbers carrying no information: the lag of a static covariate is the
#' covariate, the horizontal gradient of a basin-wide index is zero. Nothing
#' downstream can tell such a column from a real one, and a model handed it will
#' happily report it as uninformative rather than as a mistake — so the warning
#' is at the point where the intent is still visible.
#'
#' A warning rather than an error because the computation is well defined and the
#' caller may have meant it. `vars = NULL` expanding over an enriched object is
#' the case this is really aimed at.
#'
#' @param env_dat an `sf` POINT object
#' @param vars resolved covariate names
#' @param kind `"spatial"`, `"temporal"`, or `"any"` to skip the check
#' @return invisibly `NULL`; called for the warning
#' @keywords internal
warn_degenerate <- function(env_dat, vars, kind) {
  if (identical(kind, "any") || length(vars) == 0) return(invisible(NULL))

  if (identical(kind, "temporal")) {
    # With one time step every column is trivially constant through time, and a
    # temporal operation is already all-NA, so there is nothing to report.
    if (nrow(time_steps(env_dat)) < 2) return(invisible(NULL))

    location <- location_key(env_dat)
    flagged <- vars[vapply(vars, function(v) constant_within(env_dat[[v]], location),
                           logical(1))]
    if (length(flagged) > 0) {
      warning("Static covariate(s) in a temporal operation: ",
              paste(flagged, collapse = ", "), ".\n",
              "  These hold the same value at each location in every time step, ",
              "so a lag reproduces the column, a temporal gradient is zero, and ",
              "an integral is a running multiple of it.\n",
              "  Seafloor terrain from datamatch::attach_bathymetry() (DEPTH, ",
              "SLOPE, ASPECT, TPI) is static in this way. Name the variables you ",
              "meant, rather than letting `vars = NULL` take every column.",
              call. = FALSE)
    }
  }

  if (identical(kind, "spatial")) {
    step_index <- match_step_index(env_dat, time_steps(env_dat))
    flagged <- vars[vapply(vars, function(v) constant_within(env_dat[[v]], step_index),
                           logical(1))]
    if (length(flagged) > 0) {
      warning("Spatially uniform covariate(s) in a spatial operation: ",
              paste(flagged, collapse = ", "), ".\n",
              "  These take one value across the whole grid within each time ",
              "step, so a horizontal gradient is zero everywhere and a distance ",
              "to a contour of them is undefined.\n",
              "  Climate indices from datamatch::attach_climate_index() (NAO, ",
              "AO, AMO, PDO, LCR, AMOC) are uniform in this way: they carry ",
              "information about when, none about where.",
              call. = FALSE)
    }
  }

  invisible(NULL)
}

#' Rows whose time stamp is incomplete
#'
#' A row with `NA` in `YEAR`, `MONTH`, `DAY`, or `HOUR` where present has no
#' time step. [time_steps()] leaves such rows out of the step table and
#' [match_step_index()] gives them no step, so every derived column is `NA` for
#' them. Before that policy, an undated row formed a step of its own and was
#' lagged against itself, which returned its own value as its lag and a temporal
#' gradient of exactly zero.
#'
#' @param env_dat a data frame or `sf` object carrying the time columns
#' @return logical, one per row; `TRUE` where any present time column is `NA`
#' @keywords internal
undated_rows <- function(env_dat) {
  present <- intersect(time_columns(), names(env_dat))
  if (length(present) == 0) return(rep(FALSE, nrow(env_dat)))
  tbl <- if (inherits(env_dat, "sf")) sf::st_drop_geometry(env_dat) else env_dat
  Reduce(`|`, lapply(tbl[present], is.na))
}

#' Warn once that undated rows will get `NA`
#'
#' Called from [resolve_vars()] for temporal and spatial operations, which is
#' where each user-facing call announces itself once. A function that calls
#' another internally resolves its own variables with `kind = "any"`, as the
#' degeneracy warnings already require, so the warning is not repeated. The
#' warning has class `derivoce_undated` so a caller can handle it specifically.
#'
#' @param env_dat an `sf` POINT object
#' @return invisibly, the number of undated rows
#' @keywords internal
warn_undated <- function(env_dat) {
  count <- sum(undated_rows(env_dat))
  if (count > 0) {
    present <- intersect(time_columns(), names(env_dat))
    warning(structure(
      class = c("derivoce_undated", "warning", "condition"),
      list(message = paste0(
        count, " row(s) have a missing time stamp (NA in ",
        paste(present, collapse = ", "), "). They belong to no time step, so ",
        "every column derived here is NA for them."),
        call = NULL)
    ))
  }
  invisible(count)
}

#' Stop when a location appears more than once within a time step
#'
#' Every derivation here assumes one row per location and time step. Matching
#' by location then keeps an arbitrary one of the duplicates -- `match()` keeps
#' the first, and rasterizing keeps the last -- so the result depends on row
#' order and nothing says so. Long-format data holding several depth levels is
#' the usual cause; a fetch bound to itself twice is another.
#'
#' @param env_dat an `sf` POINT object
#' @param step_index each row's time step, from [match_step_index()]; `NA` rows
#'   are ignored. `NULL` treats all rows as one step.
#' @param location each row's key from [location_key()], or `NULL` to compute it
#' @return invisibly `NULL`; called for the error
#' @keywords internal
check_unique_locations <- function(env_dat, step_index = NULL, location = NULL) {
  location <- location %||% location_key(env_dat)
  step_index <- step_index %||% rep(1L, length(location))
  keep <- !is.na(step_index)
  repeated <- duplicated(data.frame(step = step_index[keep],
                                    location = location[keep]))
  if (!any(repeated)) return(invisible(NULL))

  first <- which(keep)[which(repeated)[1]]
  stamp <- sf::st_drop_geometry(env_dat)[first,
                                         intersect(time_columns(), names(env_dat)),
                                         drop = FALSE]
  stop(sum(repeated), " row(s) repeat a location already present in their ",
       "time step: a location appears more than once within a time step.",
       "\n  First: (", location[first], ") at ",
       paste(names(stamp), unlist(stamp), sep = " ", collapse = ", "), ".",
       "\n  Each time step must hold one row per location, or the result ",
       "depends on which duplicate\n  happens to come first. Long-format data ",
       "with several depth levels does this: filter to one depth level\n  ",
       "first. A fetch bound to itself twice does too: remove the duplicate ",
       "rows.", call. = FALSE)
}

#' Stop when points carry no coordinate reference system
#'
#' Gridded derivatives convert cell spacing to distance, which needs to know
#' whether the coordinates are degrees or metres. With no CRS terra cannot say,
#' and the failure surfaced as "missing value where TRUE/FALSE needed".
#'
#' @param env_dat an `sf` object
#' @return invisibly `NULL`; called for the error
#' @keywords internal
check_crs <- function(env_dat) {
  if (is.na(sf::st_crs(env_dat))) {
    stop("The points have no coordinate reference system, so grid spacing ",
         "cannot be converted to distance.",
         "\n  Set one first, e.g. sf::st_crs(env) <- 4326 for lon/lat degrees ",
         "(what datamatch's access functions return).", call. = FALSE)
  }
  invisible(NULL)
}

#' Default name for a column whose unit depends on `per`
#'
#' The EML registry describes a derived column by its name, so a column holding
#' metres under the name that means kilometres would be archived wrongly by a
#' factor of 1000. Each unit therefore has its own default name, and a name the
#' registry holds for the other unit is refused.
#'
#' @param name the name the caller gave, or `NULL` for the default
#' @param per the unit in use, one of `names(defaults)`
#' @param defaults named character vector, unit to default name
#' @param what the argument name, for the message
#' @return the name to use
#' @keywords internal
unit_name <- function(name, per, defaults, what = "name") {
  if (is.null(name)) return(defaults[[per]])
  other <- setdiff(names(defaults), per)
  clash <- other[defaults[other] == name]
  if (length(clash) > 0) {
    stop("`", what, " = \"", name, "\"` is the name for the result per ",
         clash[1], ", but `per = \"", per, "\"`.\n  Use `", what, " = \"",
         defaults[[per]], "\"` or a name of your own.", call. = FALSE)
  }
  name
}

#' Warn when velocities look like they are not in m/s
#'
#' Every flow function assumes m/s. Ocean currents rarely exceed 2.5 m/s, even
#' in the Gulf Stream core, so a field whose 99th percentile speed is above
#' 5 m/s is almost certainly in another unit: cm/s, as some ADCP and drifter
#' products serve, would make every rate and distance 100 times too large. The
#' percentile rather than the maximum keeps one bad cell from triggering it.
#'
#' @param env_dat the input
#' @param u,v the velocity columns
#' @return `NULL`, invisibly; called for the warning
#' @keywords internal
warn_velocity_units <- function(env_dat, u, v) {
  speed <- sqrt(env_dat[[u]]^2 + env_dat[[v]]^2)
  speed <- speed[is.finite(speed)]
  if (length(speed) == 0) return(invisible(NULL))
  high <- stats::quantile(speed, 0.99, names = FALSE)
  if (high > 5) {
    warning("`", u, "` and `", v, "` give speeds of ", signif(high, 3),
            " at the 99th percentile, but derivoce assumes m/s,\n  and ",
            "ocean currents rarely exceed 2.5 m/s. If the velocity is in ",
            "cm/s, divide it by 100 first.", call. = FALSE)
  }
  invisible(NULL)
}

