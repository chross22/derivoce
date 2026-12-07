#' Anomaly of a covariate against each cell's own history
#'
#' The mean of each grid cell is subtracted from every value in that cell. The
#' result is a **map per time step** saying where conditions departed from what
#' that place is usually like, rather than one number per step.
#'
#' `cell_anomaly()` is the cell-wise counterpart of [box_anomaly()]. Where
#' `box_anomaly()` averages a region into an index, `cell_anomaly()` leaves the
#' spatial pattern intact and removes the spatial pattern of the *mean*
#' instead. That is often what makes a covariate usable across a domain with a
#' strong background gradient. For example, 8 degrees is cold for the southern
#' Gulf of Maine and warm for the Scotian Shelf. A model given raw temperature
#' has to learn that geography before it can use the departure. An anomaly
#' hands the departure over directly.
#'
#' @section Standardising:
#' `standardize = TRUE` divides by the cell's standard deviation as well,
#' giving a z-score. Departures are then comparable between places with
#' different variability. A 1 degree anomaly is unremarkable on the shelf and
#' extreme in the deep basin. That is the form needed when a single coefficient
#' has to apply across the whole domain.
#'
#' Standardising also discards the magnitude. Where the question is how much
#' warmer rather than how unusual, leave `standardize` off.
#'
#' @section Detrending:
#' `detrend = TRUE` removes a fitted linear trend as well, which matters in a
#' warming shelf sea. An anomaly that still contains the trend largely encodes
#' *which year it is*. A model given it will fit the trend and appear to have
#' learned something about temperature. What is left after detrending says
#' whether conditions were unusual **for their year**. That is usually the
#' ecological question.
#'
#' The trend and the seasonal cycle are estimated in one fit rather than
#' sequentially, for the reasons set out in [decompose_covariate()]. Removed
#' one after the other, each absorbs part of the other. With `reference =
#' "climatology"` both are taken out and the result is that function's
#' residual. With `reference = "record"` only the mean and the trend are
#' removed. The seasonal cycle stays in.
#'
#' Detrending is not free of assumptions. A linear trend fitted to a short
#' record can absorb genuine low-frequency variability. A decade of a
#' multidecadal oscillation looks like a trend. The residual is a departure
#' from a fitted line rather than from a known baseline.
#'
#' A cell needs at least three values for a line with a residual left over.
#' With fewer than three its detrended anomaly is `NA`. The function warns. The
#' seasonal term additionally needs about two full years of monthly data (see
#' [decompose_covariate()]). Without that the anomaly is detrended but keeps
#' the seasonal cycle. The function warns there too.
#'
#' @section Why several years are needed:
#' With `reference = "climatology"` the mean is taken over the values sharing a
#' calendar month. A cell's January is compared with its other Januaries. Given
#' a single year of data there is exactly one January per cell. The mean is
#' that value, and **every anomaly is identically zero**. The failure is silent
#' in the output. A column of zeroes is a perfectly plausible-looking
#' covariate. The function warns.
#'
#' The check counts values rather than rows and is made per covariate. It warns
#' if **any** cell-month has a single value, even when every other one is well
#' covered. For example, a cell whose second year is all `NA` has two rows per
#' month but one value. It reads zero beside neighbours that do not. With
#' `detrend = TRUE` the same holds for a calendar month seen once, which the
#' seasonal term absorbs exactly. The function warns there too.
#'
#' The same applies to `standardize`. It needs at least two values per group to
#' have a standard deviation at all.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param vars covariate columns, or `NULL` for all numeric ones
#' @param reference `"climatology"` (the default) removes a separate mean per
#'   cell per calendar month, leaving departures from the usual conditions for
#'   the time of year. `"record"` removes one mean per cell over the whole
#'   series, which leaves the seasonal cycle in
#' @param standardize divide by the standard deviation of the same group, giving
#'   a z-score
#' @param detrend also remove a fitted linear trend from each cell, so what is
#'   left is the departure after both the seasonal cycle and the long-term
#'   change are gone
#' @param suffix appended to each covariate name to make the new column. Defaults
#'   to `"_anom"`, or `"_z"` when standardising
#' @return `env_dat` with one anomaly column per covariate, in the units of the
#'   covariate, or dimensionless when standardised
#' @examples
#' \dontrun{
#' # Departures from the usual conditions for the month, cell by cell.
#' env <- cell_anomaly(env, "SST")
#'
#' # Comparable across a domain with very different variability.
#' env <- cell_anomaly(env, "SST", standardize = TRUE)
#' }
#' @seealso [box_anomaly()], [marine_heatwave()], [lag_covariate()]
#' @export
cell_anomaly <- function(env_dat, vars = NULL,
                         reference = c("climatology", "record"),
                         standardize = FALSE, detrend = FALSE, suffix = NULL) {
  reference <- match.arg(reference)
  vars <- resolve_vars(env_dat, vars, kind = "temporal")
  suffix <- suffix %||% if (standardize) "_z" else "_anom"

  groups <- anomaly_groups(env_dat, reference)

  for (v in vars) {
    values <- env_dat[[v]]
    # Per covariate, because each has its own missing values. When detrending,
    # the zero-anomaly case is checked inside the fit, where it can be seen.
    warn_thin_climatology(values, groups, reference, standardize, var = v,
                          zeros = !detrend)
    centred <- if (detrend) {
      detrended_anomaly(env_dat, values, reference)
    } else {
      values - group_stat(values, groups, mean)
    }
    # Within a group the anomaly differs from the values by a constant, so for
    # the undetrended case this is the same divisor as the values would give.
    if (standardize) centred <- centred / group_stat(centred, groups, stats::sd)
    env_dat[[paste0(v, suffix)]] <- centred
  }
  env_dat
}

#' Anomaly with the long-term trend removed as well
#'
#' The same joint fit as [decompose_covariate()] is used, rather than removing
#' a trend and a climatology one after the other. In sequence each one absorbs
#' part of the other.
#'
#' @param env_dat an `sf` POINT object
#' @param values the covariate
#' @param reference `"climatology"` to drop the seasonal cycle too, `"record"`
#'   to keep it
#' @return a numeric vector the same length as `values`
#' @keywords internal
detrended_anomaly <- function(env_dat, values, reference) {
  cells <- location_key(env_dat)
  elapsed <- elapsed_days(env_dat)
  months <- env_dat$MONTH

  out <- rep(NA_real_, length(values))
  short <- 0L
  thin <- 0L
  lone <- 0L
  cell_rows <- split(seq_along(values), cells)

  for (rows in cell_rows) {
    piece <- decompose_one(values[rows], elapsed[rows], months[rows], degree = 1)
    # A cell with any values but too few for a line and a residual: NA, where
    # a line through two points used to give an anomaly of exactly zero.
    if (piece$too_short && any(!is.na(values[rows]))) short <- short + 1L
    thin <- thin + piece$too_thin
    # Where the seasonal term is fitted, a calendar month seen once has a term
    # of its own that absorbs it, and its anomaly is exactly zero.
    seen <- table(months[rows][!is.na(values[rows])])
    if (reference == "climatology" && !piece$too_thin && !piece$too_short &&
        any(seen == 1)) {
      lone <- lone + 1L
    }
    out[rows] <- if (reference == "climatology") {
      piece$residual
    } else {
      # Keep the seasonal cycle, drop only the mean and the trend.
      piece$seasonal + piece$residual
    }
  }

  if (short > 0) {
    warning(
      short, " of ", length(cell_rows), " cell(s) have too few values to fit ",
      "a trend with anything left over\n  (three are needed), so their ",
      "detrended anomaly is NA rather than exactly zero.",
      call. = FALSE
    )
  }
  if (reference == "climatology" && thin > 0) {
    warning(
      thin, " of ", length(cell_rows), " cell(s) cannot support a seasonal ",
      "term, which needs at least two\n  calendar months present, one of ",
      "them seen in more than one year, and two full years of\n  monthly ",
      "data. For those the anomaly is detrended but not deseasonalised, so ",
      "the\n  seasonal cycle is still in it.",
      call. = FALSE
    )
  }
  if (lone > 0) {
    warning(
      lone, " of ", length(cell_rows), " cell(s) have a calendar month with a ",
      "single value, so its anomaly\n  is exactly zero: the month's seasonal ",
      "term is that value. Fetch a longer series, or\n  use reference = ",
      "\"record\" to keep the seasonal cycle in.",
      call. = FALSE
    )
  }
  out
}

#' Grouping used to form an anomaly
#'
#' @param env_dat an `sf` POINT object
#' @param reference `"climatology"` or `"record"`
#' @return a character vector, one group label per row
#' @keywords internal
anomaly_groups <- function(env_dat, reference) {
  cells <- location_key(env_dat)
  if (reference == "record") return(cells)
  paste(cells, env_dat$MONTH, sep = "|")
}

#' Apply a summary within each group and broadcast it back
#'
#' `stats::ave()` would drop rows where the covariate is `NA`. The summary is
#' taken explicitly with `na.rm` and matched back by group.
#'
#' @param values a numeric vector
#' @param groups a grouping vector of the same length
#' @param fun a summary function
#' @return a numeric vector the same length as `values`
#' @keywords internal
group_stat <- function(values, groups, fun) {
  summary <- tapply(values, groups, function(z) {
    z <- z[!is.na(z)]
    if (length(z) == 0) NA_real_ else fun(z)
  })
  as.numeric(summary[match(groups, names(summary))])
}

#' Warn when there is not enough history to form the requested anomaly
#'
#' The values present in each group are counted rather than its rows. The
#' warning is raised on the thinnest group that has any. At one value the
#' anomaly is zero. At two it is plus or minus half their difference. For
#' example, a cell whose second year is all `NA` has two rows per month and one
#' value. Its anomalies are exactly zero however well covered its neighbours
#' are. Groups with no values at all, such as land cells, produce `NA` rather
#' than a misleading number and are not counted.
#'
#' @param values the covariate
#' @param groups the grouping vector
#' @param reference `"climatology"` or `"record"`
#' @param standardize whether a standard deviation is also needed
#' @param var the covariate's name, for the message
#' @param zeros whether to check for single-value groups giving zero anomalies.
#'   `FALSE` when detrending, where the fit decides that instead
#' @return invisible `NULL`, called for the warning
#' @keywords internal
warn_thin_climatology <- function(values, groups, reference, standardize,
                                  var = "the covariate", zeros = TRUE) {
  per_group <- tapply(!is.na(values), groups, sum)
  per_group <- per_group[per_group > 0]
  if (length(per_group) == 0) return(invisible(NULL))
  unit <- if (reference == "climatology") "cell-month" else "cell"

  if (zeros && min(per_group) < 2) {
    thin <- sum(per_group < 2)
    warning(
      var, ": ", thin, " of ", length(per_group), " ", unit, "s ",
      if (thin == 1) "has" else "have",
      " a single value, so the mean is that value and the anomaly is ",
      "exactly zero.",
      if (reference == "climatology")
        "\n  A monthly climatology needs several years: with one year there is "
      else "\n  ",
      if (reference == "climatology")
        "one January per cell to average."
      else "one time step per cell to average.",
      "\n  Fetch a longer series, or use reference = \"record\" to compare ",
      "each cell against\n  its own whole-series mean instead.",
      call. = FALSE
    )
    return(invisible(NULL))
  }

  # Two values have a mean halfway between them, so their anomalies are equal
  # and opposite: plus and minus half the difference, whatever happened. That is
  # a comparison of two years, not a departure from a typical state.
  if (zeros && min(per_group) == 2) {
    thin <- sum(per_group == 2)
    warning(
      var, ": ", thin, " of ", length(per_group), " ", unit, "s ",
      if (thin == 1) "has" else "have",
      " only two values, so each anomaly is plus or minus half their ",
      "difference.",
      "
  A two-year climatology compares the two years with each other ",
      "rather than with a typical state.",
      "
  Fetch a longer series for an anomaly against a climatology.",
      call. = FALSE
    )
  }

  if (standardize && min(per_group) < 2) {
    thin <- sum(per_group < 2)
    warning(
      var, ": standardize = TRUE needs at least two values per group, and ",
      thin,
      " of ", length(per_group), " have one.",
      "\n  Those become NA, because a single value has no standard deviation.",
      call. = FALSE
    )
  }
  invisible(NULL)
}
