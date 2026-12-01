#' Split a covariate into trend, seasonal cycle, and what is left
#'
#' Separates each cell's series into the parts it is made of: a long-term trend,
#' a repeating seasonal cycle, and the residual departure from both. The pieces
#' are additive, so
#' `value = mean + trend + seasonal + residual` to numerical precision, and any
#' of them can be used on its own.
#'
#' The separation is worth making because the parts answer different questions
#' and are easy to confuse. In a warming shelf sea, a raw temperature anomaly
#' that still contains the trend largely encodes *which year it is*: a model
#' given it will fit the trend and appear to have learned something about
#' temperature. The residual is the part that says whether this month was warm
#' *for its year and season*, which is usually the ecological question.
#'
#' @section What each part is:
#' * **trend** is the fitted long-term component, centred on zero, in the units
#'   of the covariate. `degree = 1` is a straight line; raise it where the trend
#'   curves, and be aware that a high degree will start absorbing variability
#'   that is not a trend.
#' * **seasonal** is the average departure for each calendar month, taken after
#'   the trend is removed and centred on zero. It repeats every year by
#'   construction, so it cannot represent a seasonal cycle that is itself
#'   changing.
#' * **residual** is everything else, which is what [cell_anomaly()] with
#'   `detrend = TRUE` returns.
#' * **slope** is the rate of change per year, one number per cell, repeated on
#'   its rows. Only defined for `degree = 1`, where the trend is a line and a
#'   single rate describes it.
#' * **slope_se** is the standard error of `slope`, per year, from the same
#'   least-squares fit. It assumes independent residuals; monthly ocean
#'   anomalies are usually autocorrelated, which makes it too small, so read it
#'   as a lower bound. It does show a slope from three years as less certain
#'   than one from thirty, which `slope` alone does not.
#'
#' @section What it needs, and what it does when it does not have it:
#' Fitting a trend of `degree` needs at least `degree + 2` values for that
#' cell: one more than the trend has parameters, so that something is left to
#' judge the fit by. A cell with too little history gets `NA` throughout rather
#' than a line through two points with a residual of exactly zero, and the
#' function warns.
#'
#' The trend and the seasonal cycle are estimated **together**, in one fit,
#' rather than one being removed before the other is measured. Doing it in sequence
#' lets whichever goes first absorb part of the other, in both directions.
#'
#' A trend removed first picks up part of the seasonal cycle, because the trend
#' is fitted against elapsed days and calendar months are of unequal length: a
#' twelve-month cycle sampled on the first of each month is not orthogonal to a
#' straight line in days, and a series containing nothing but a seasonal cycle
#' comes out with a spurious trend worth a few percent of its amplitude. A
#' seasonal cycle removed first picks up part of the trend whenever the record
#' does not contain whole years — with a series starting in July and warming
#' throughout, the later months carry more warm years than the earlier ones, and
#' the "cycle" acquires a step that is really the trend.
#'
#' Fitting both at once removes each conditional on the other, so neither
#' failure occurs. The cost is that the seasonal term needs enough observations
#' to afford a parameter per calendar month. It is fitted only when, after it,
#' at least as many residual degrees of freedom remain as it has parameters:
#' with twelve months and a straight line, two full years. A seasonal term on
#' one or two residual degrees of freedom passes almost exactly through the data
#' and leaves the slope to chase noise. Where it cannot be afforded, it is
#' reported as zero rather than estimated badly, and the function warns.
#'
#' A calendar month with no values in a cell has no seasonal term to estimate,
#' so `seasonal` and `residual` are `NA` on its rows; `trend` is still defined
#' there, being a function of time alone.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param vars covariate columns, or `NULL` for all numeric ones
#' @param degree polynomial degree of the trend. 1 is a straight line
#' @param components which of `"trend"`, `"seasonal"`, `"residual"`,
#'   `"slope"` and `"slope_se"` to add
#' @param suffix appended to each covariate name, before the component name
#' @return `env_dat` with one column per covariate per component
#' @examples
#' \dontrun{
#' env <- decompose_covariate(env, "SST")
#' # adds SST_trend, SST_seasonal, SST_residual
#'
#' # How fast is each cell warming, in degrees per year, and how sure is that?
#' env <- decompose_covariate(env, "SST", components = c("slope", "slope_se"))
#' }
#' @seealso [cell_anomaly()], [box_anomaly()], [index_series()]
#' @section Experimental:
#' The seasonal cycle is a fixed monthly step function, the trend a polynomial
#' in elapsed days, and `slope_se` assumes independent residuals, so it
#' understates the uncertainty of a trend in autocorrelated data. The method
#' has not been validated against an established decomposition such as STL.
#'
#' Improvements are welcome: see [experimental_functions()].
#' @export
decompose_covariate <- function(env_dat, vars = NULL, degree = 1,
                                components = c("trend", "seasonal", "residual",
                                               "slope", "slope_se"),
                                suffix = "_") {
  experimental("decompose_covariate")
  components <- match.arg(components, several.ok = TRUE)
  vars <- resolve_vars(env_dat, vars, kind = "temporal")

  if (!is.numeric(degree) || length(degree) != 1 || is.na(degree) ||
      degree < 1 || degree != round(degree)) {
    stop("`degree` must be a single whole number of at least 1.", call. = FALSE)
  }
  if (any(c("slope", "slope_se") %in% components) && degree != 1) {
    stop("`slope` and `slope_se` are only defined for degree = 1, where the ",
         "trend is a line and one rate\n  describes it. Drop them from ",
         "`components`, or use degree = 1.", call. = FALSE)
  }

  cells <- location_key(env_dat)
  elapsed <- elapsed_days(env_dat)
  months <- env_dat$MONTH

  short <- 0L
  thin <- 0L
  cell_rows <- split(seq_len(nrow(env_dat)), cells)

  for (v in vars) {
    parts <- lapply(components, function(k) rep(NA_real_, nrow(env_dat)))
    names(parts) <- components

    for (rows in cell_rows) {
      piece <- decompose_one(env_dat[[v]][rows], elapsed[rows], months[rows],
                             degree)
      short <- short + piece$too_short
      thin <- thin + piece$too_thin
      for (k in components) parts[[k]][rows] <- piece[[k]]
    }

    for (k in components) {
      env_dat[[paste0(v, suffix, k)]] <- parts[[k]]
    }
  }

  # Only complain about the seasonal term if it was asked for.
  warn_decompose(short, if ("seasonal" %in% components) thin else 0L,
                 length(cell_rows), degree)
  env_dat
}

#' Decompose a single cell's series
#'
#' @param y the covariate values for one cell
#' @param t elapsed days for those rows
#' @param month calendar month for those rows
#' @param degree polynomial degree of the trend
#' @return a list of components, plus counters for the warnings
#' @keywords internal
decompose_one <- function(y, t, month, degree) {
  empty <- rep(NA_real_, length(y))
  out <- list(trend = empty, seasonal = empty, residual = empty, slope = empty,
              slope_se = empty, too_short = 0L, too_thin = 0L)

  usable <- !is.na(y) & !is.na(t)
  # One more value than the trend has parameters, so that at least one
  # residual degree of freedom is left: a line through two points fits them
  # exactly, with a residual of zero and no standard error.
  if (sum(usable) < degree + 2) {
    out$too_short <- 1L
    return(out)
  }

  per_month <- table(month[usable])
  months_present <- length(per_month)
  # A month factor costs one parameter per month beyond the first, and is only
  # informative once some month has more than one year behind it. It is fitted
  # only when at least as many residual degrees of freedom remain as it costs:
  # with fewer it passes almost exactly through every value, and the slope
  # fitted beside it chases noise (docs/audit.md, item 13).
  seasonal_df <- months_present - 1
  residual_df <- sum(usable) - (degree + 1) - seasonal_df
  afford_seasonal <- months_present > 1 && max(per_month) > 1 &&
    residual_df >= seasonal_df
  if (!afford_seasonal) out$too_thin <- 1L

  frame <- data.frame(y = y, t = t, month = factor(month))
  form <- if (afford_seasonal) {
    y ~ stats::poly(t, degree, raw = TRUE) + month
  } else {
    y ~ stats::poly(t, degree, raw = TRUE)
  }
  fit <- stats::lm(form, data = frame, na.action = stats::na.exclude)

  # A calendar month with no values in this cell has no level in the fit, and
  # predicting on its rows would fail with "new levels". Those rows are given a
  # fitted month to predict through, which leaves the trend term (a function of
  # time alone) correct; their seasonal term is unknown and set NA below.
  unseen <- rep(FALSE, length(y))
  if (afford_seasonal) {
    unseen <- !(as.character(month) %in% fit$xlevels$month)
    frame$month[unseen] <- fit$xlevels$month[1]
  }

  # Trend and seasonal cycle are estimated together rather than one after the
  # other. Fitting the trend first lets the seasonal cycle leak into it: months
  # are of unequal length, so a twelve-month cycle sampled on the first of each
  # month is not orthogonal to a straight line in elapsed days, and a pure
  # seasonal series acquires a spurious trend of a few percent of its own
  # amplitude. Estimated jointly, neither can absorb the other.
  pieces <- stats::predict(fit, newdata = frame, type = "terms")
  labels <- colnames(pieces)
  trend_col <- grep("poly", labels, fixed = TRUE)

  out$trend <- as.numeric(pieces[, trend_col])
  out$seasonal <- if (afford_seasonal) {
    as.numeric(pieces[, setdiff(seq_along(labels), trend_col)])
  } else {
    rep(0, length(y))
  }
  out$residual <- y - as.numeric(stats::predict(fit, newdata = frame))
  out$seasonal[unseen] <- NA_real_
  out$residual[unseen] <- NA_real_

  if (degree == 1) {
    term <- grep("poly", names(stats::coef(fit)), fixed = TRUE)[1]
    slope <- unname(stats::coef(fit)[term])
    # summary.lm() warns on an exact fit, where the standard error is a correct
    # zero; that case is not worth a warning of its own.
    se <- withCallingHandlers(
      sqrt(unname(stats::vcov(fit)[term, term])),
      warning = function(w) {
        if (grepl("perfect fit", conditionMessage(w))) {
          invokeRestart("muffleWarning")
        }
      }
    )
    # Per year rather than per day, which is the unit anyone reads.
    out$slope <- rep(slope * 365.25, length(y))
    out$slope_se <- rep(se * 365.25, length(y))
  }
  out
}

#' Days elapsed since the first time step
#'
#' Real dates rather than step positions, so a gap in the record leaves a gap in
#' the trend rather than compressing it.
#'
#' @param env_dat an `sf` POINT object
#' @return numeric vector of days, one per row
#' @keywords internal
elapsed_days <- function(env_dat) {
  days <- step_time_days(sf::st_drop_geometry(env_dat))
  days - min(days, na.rm = TRUE)
}

#' Warn about cells with too little history to decompose
#'
#' @param short cells with fewer values than the trend needs
#' @param thin cells whose seasonal term rests on one year
#' @param total number of cells
#' @param degree the requested polynomial degree
#' @return invisible `NULL`
#' @keywords internal
warn_decompose <- function(short, thin, total, degree) {
  if (short > 0) {
    warning(
      short, " of ", total, " cell(s) have fewer than ", degree + 2,
      " values, which is the fewest a degree-", degree,
      " trend can be fitted to\n  with anything left over to judge it by.",
      "\n  Those cells are NA throughout rather than carrying a fit through ",
      "as many points as it has\n  parameters.",
      call. = FALSE
    )
  }
  if (thin > 0) {
    warning(
      thin, " of ", total, " cell(s) cannot support a seasonal term, which ",
      "needs at least two calendar\n  months present, one of them observed in ",
      "more than one year, and as many residual\n  degrees of freedom left ",
      "as the term has parameters: two full years of monthly data.",
      "\n  Their seasonal component is reported as zero, and whatever a ",
      "seasonal cycle would have\n  explained stays in the residual. On an ",
      "annual series, or one covering a single year,\n  ask for ",
      "components = \"trend\" instead.",
      call. = FALSE
    )
  }
  invisible(NULL)
}
