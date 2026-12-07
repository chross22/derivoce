#' Current speed from velocity components
#'
#' The speed returned is the magnitude of the horizontal velocity vector,
#' `sqrt(u^2 + v^2)`. It reproduces the `uv` covariate of Ross et al. (2023).
#'
#' Their `uv_grad` is the spatial derivative of *that speed field* rather than
#' of the velocity components. It takes two steps:
#'
#' ```
#' env <- current_speed(env)                    # uv
#' env <- horizontal_gradient(env, "speed")     # uv_grad
#' ```
#'
#' The order matters. Differentiating `u` and `v` separately and combining them
#' afterwards gives a different quantity. Speed is a non-linear function of the
#' components. The gradient of the speed is not the speed of the gradients.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param u name of the eastward velocity column
#' @param v name of the northward velocity column
#' @param name name for the new column
#' @return `env_dat` with a current speed column added, in the units of `u`/`v`
#' @references
#' Ross C, Runge J, Roberts J, Brady D, Tupper B, Record N (2023). Estimating
#' North Atlantic right whale prey based on Calanus finmarchicus thresholds.
#' *Marine Ecology Progress Series* **703**, 1-16. \doi{10.3354/meps14204}
#' @examples
#' \dontrun{
#' # UO and VO are the defaults, so a dictionary fetch needs no column names
#' env <- current_speed(env) |> horizontal_gradient("speed")
#'
#' # If the fetch used Copernicus codes instead
#' env <- current_speed(env, u = "uo", v = "vo")
#' }
#' @export
current_speed <- function(env_dat, u = "UO", v = "VO", name = "speed") {
  resolve_vars(env_dat, c(u, v))
  warn_velocity_units(env_dat, u, v)
  env_dat[[name]] <- sqrt(env_dat[[u]]^2 + env_dat[[v]]^2)
  env_dat
}

#' Eddy kinetic energy
#'
#' The energy returned is the kinetic energy carried by the *departure* of the
#' flow from its mean:
#'
#' \deqn{EKE = \tfrac{1}{2}(u'^2 + v'^2), \quad u' = u - \bar{u}}
#'
#' High EKE marks an energetic, variable region of meanders, rings and eddies.
#' A strong but steady current is different. It carries high total kinetic
#' energy but little eddy energy.
#'
#' @section What the anomaly is measured against:
#' EKE is only defined relative to a mean. The choice of mean decides what
#' counts as an "eddy". That choice is a scientific decision rather than an
#' implementation detail. It is an argument with no silently-correct default:
#'
#' \itemize{ \item `"record"`, the default, subtracts the mean over the whole
#' time series at each location. That is the textbook definition. Because the
#' seasonal cycle of the mean circulation is left in the anomaly, a region
#' whose currents merely strengthen every summer will register as energetic.
#' \item `"climatology"` subtracts a separate mean for each calendar month. The
#' repeatable seasonal cycle is removed, and only departures *from the usual
#' conditions for that month* count. This is the reference to use when the
#' question is about anomalous years rather than about which places are
#' energetic. \item An integer subtracts a centred rolling mean over that many
#' time steps. Slow drift in the mean state is removed, and only variability
#' faster than the window survives. }
#'
#' Means are computed per location. A spatially varying mean circulation is
#' removed correctly rather than being smeared into the anomaly.
#'
#' @section When the reference is degenerate:
#' A mean of one value is that value. The anomaly is then zero, and EKE is
#' exactly zero however energetic the flow. That happens for a cell observed at
#' one time step under `"record"`, or in one year under `"climatology"`. A
#' column of zeros looks like a calm ocean. The function warns, naming how many
#' groups are affected. Two years under `"climatology"` gives anomalies of plus
#' or minus half the difference between the years. EKE is then a comparison of
#' two years rather than of each year against a typical state.
#'
#' The rolling mean is centred and is clipped at the ends of the record. At the
#' first and last `window %/% 2` or so steps it is taken over fewer steps, all
#' on one side. The step itself then carries more weight in it. Anomalies, and
#' so EKE, are biased toward zero there. A window that holds only the step
#' itself gives `NA` rather than that exact zero. That happens at the first
#' step for `reference = 2`, and for a location absent from the neighbouring
#' steps. Be sure to drop the first and last half-window of steps when
#' comparing EKE through time.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param u name of the eastward velocity column, in m/s
#' @param v name of the northward velocity column, in m/s
#' @param reference `"record"`, `"climatology"`, or a positive integer number
#'   of time steps for a centred rolling mean. The rolling window counts
#'   positions in the record rather than time. Across a gap it spans more time
#'   than it does elsewhere. A warning is given when the steps are irregularly
#'   spaced, and a monthly record on the same day of each month counts as
#'   regular
#' @param name name for the new column
#' @return `env_dat` with an EKE column added, in m^2/s^2
#' @examples
#' \dontrun{
#' env <- eke(env)                             # against the record mean
#' env <- eke(env, reference = "climatology")  # seasonal cycle removed
#' env <- eke(env, reference = 12)             # 12-step rolling mean
#'
#' # If the fetch used Copernicus codes rather than catalog names
#' env <- eke(env, u = "uo", v = "vo")
#' }
#' @export
eke <- function(env_dat, u = "UO", v = "VO", reference = "record", name = "EKE") {
  resolve_vars(env_dat, c(u, v))
  warn_velocity_units(env_dat, u, v)
  warn_undated(env_dat)
  check_unique_locations(env_dat, match_step_index(env_dat, time_steps(env_dat)))

  if (is.numeric(reference) && reference < 2) {
    stop("A numeric reference must be at least 2; a rolling mean of one step ",
         "would make every anomaly zero.", call. = FALSE)
  }
  if (is.character(reference) && !(reference %in% c("record", "climatology"))) {
    stop("reference must be \"record\", \"climatology\", or a positive integer.",
         call. = FALSE)
  }

  if (is.numeric(reference) && !regular_steps(time_steps(env_dat))) {
    warning(
      "The record's time steps are irregularly spaced, so a rolling reference ",
      "of ", reference, " steps\n  spans more time across a gap than elsewhere: ",
      "the window counts positions in the record,\n  not time. Anomalies near ",
      "a gap are measured against a longer, slower mean. Fill or split\n  the ",
      "record at its gaps, or use reference = \"record\" or \"climatology\".",
      call. = FALSE)
  }

  if (is.character(reference)) warn_degenerate_reference(env_dat, u, v, reference)

  u_anomaly <- anomaly(env_dat, u, reference)
  v_anomaly <- anomaly(env_dat, v, reference)

  env_dat[[name]] <- 0.5 * (u_anomaly^2 + v_anomaly^2)
  env_dat
}

#' Departure of a covariate from its mean, per location
#'
#' @param env_dat an `sf` POINT object
#' @param var covariate column name
#' @param reference `"record"`, `"climatology"`, or a rolling window length
#' @return numeric vector of anomalies, one per row
#' @keywords internal
anomaly <- function(env_dat, var, reference) {
  values <- env_dat[[var]]
  location <- location_key(env_dat)

  group <- switch(
    as.character(reference)[1],
    record = location,
    # One mean per location AND calendar month, so the seasonal cycle is removed.
    climatology = paste(location, env_dat$MONTH, sep = "|"),
    NULL
  )

  if (!is.null(group)) {
    means <- tapply(values, group, mean, na.rm = TRUE)
    return(values - as.numeric(means[group]))
  }

  rolling_anomaly(env_dat, values, location, window = reference)
}

#' Warn when the mean an EKE anomaly is taken from rests on one value
#'
#' @param env_dat an `sf` POINT object
#' @param u,v velocity column names
#' @param reference `"record"` or `"climatology"`
#' @return invisible `NULL`, called for the warning
#' @keywords internal
warn_degenerate_reference <- function(env_dat, u, v, reference) {
  location <- location_key(env_dat)
  group <- if (reference == "record") location else
    paste(location, env_dat$MONTH, sep = "|")
  present <- !is.na(env_dat[[u]]) & !is.na(env_dat[[v]])
  per_group <- tapply(present, group, sum)
  # A group with no values at all, such as a land cell, is NA, not zero.
  per_group <- per_group[per_group > 0]
  if (length(per_group) == 0 || min(per_group) > 1) return(invisible(NULL))

  lone <- sum(per_group == 1)
  unit <- if (reference == "record") "cell" else "cell-month"
  warning(
    lone, " of ", length(per_group), " ", unit, "s ",
    if (lone == 1) "has" else "have", " a single value, so the ",
    if (reference == "record") "record mean" else "climatology",
    " is that value and EKE is
  exactly zero there, however energetic the ",
    "flow. ",
    if (reference == "record") {
      "Fetch more than one time step."
    } else {
      "A monthly climatology needs several years;
  fetch a longer series, or use reference = \"record\"."
    },
    call. = FALSE
  )
  invisible(NULL)
}

#' Whether a record's time steps are evenly spaced
#'
#' Steps count as regular when they are evenly spaced in time, or in calendar
#' months when every step falls on the same day and hour of its month, so that
#' a monthly record is regular although its months differ in length. Every gap
#' must equal the first. [is_regular()] would not do here. It accepts a lattice
#' with missing rows. A missing step is exactly the irregularity that matters.
#'
#' @param steps a time-step table from [time_steps()]
#' @return `TRUE` if the spacing is regular, or there are fewer than three steps
#' @keywords internal
regular_steps <- function(steps) {
  if (nrow(steps) < 3) return(TRUE)
  evenly_spaced <- function(t) {
    gaps <- diff(t)
    all(abs(gaps - gaps[1]) <= 1e-3 * gaps[1])
  }
  if (evenly_spaced(step_time_days(steps))) return(TRUE)
  same_day <- length(unique(steps$DAY)) == 1 &&
    (!"HOUR" %in% names(steps) || length(unique(steps$HOUR)) == 1)
  same_day && evenly_spaced(steps$YEAR * 12 + steps$MONTH)
}

#' Anomaly against a centred rolling mean
#'
#' @param env_dat an `sf` POINT object
#' @param values the covariate values
#' @param location per-row location key
#' @param window number of time steps in the rolling mean
#' @return numeric vector of anomalies
#' @keywords internal
rolling_anomaly <- function(env_dat, values, location, window) {
  steps <- time_steps(env_dat)
  step_index <- match_step_index(env_dat, steps)
  half <- (window - 1) / 2

  result <- rep(NA_real_, length(values))

  for (i in seq_len(nrow(steps))) {
    current <- which(step_index == i)
    # Centred, and clipped at the ends of the record rather than returning NA
    # there - a shorter window at the edges is more useful than no value,
    # though it is biased toward the step's own value (see ?eke).
    contributing <- seq(max(1, i - ceiling(half)),
                        min(nrow(steps), i + floor(half)))

    total <- rep(0, length(current))
    counted <- rep(0, length(current))
    for (j in contributing) {
      other <- which(step_index == j)
      matched <- values[other][match(location[current], location[other])]
      total <- total + ifelse(is.na(matched), 0, matched)
      counted <- counted + !is.na(matched)
    }
    # A mean of the step alone is the step, and its anomaly an exact zero that
    # measures nothing.
    means <- ifelse(counted > 1, total / counted, NA_real_)
    result[current] <- values[current] - means
  }
  result
}
