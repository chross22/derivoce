#' How often a place is frontal
#'
#' The frequency returned is the fraction of time steps in which a cell's own
#' gradient was sharp enough to count as a front. Where [distance_to_front()]
#' asks how far the nearest front was at one moment, `front_frequency()` asks
#' how reliably a front sits in this place at all.
#'
#' The distinction matters because fronts move. A cell that is frontal in one
#' step out of twenty happened to catch a passing filament. A cell that is
#' frontal in fifteen sits on a persistent feature such as a shelf-break front,
#' a tidal mixing front or the edge of a plume. Those are the cells that
#' aggregate plankton reliably enough for a predator to learn them. An
#' instantaneous distance cannot tell the two apart. Averaging distance over
#' time does not either. A cell can be near a different transient front in
#' every step.
#'
#' @section Choosing the threshold:
#' The threshold is inherited from [distance_to_front()]. The choice matters
#' more here. With `scope = "record"` one cutoff applies throughout. Frequency
#' then reflects both how often a front is present and whether this part of the
#' domain is gradient-rich at all. With `scope = "step"` each step is cut at
#' its own quantile. A fixed fraction of cells is then frontal in every step,
#' and frequency becomes purely a matter of location. The second is usually
#' what persistence is meant to mean.
#'
#' The quantile cutoff is raised to the same floor as in [distance_to_front()].
#' By default that floor is 1.5 times the median gradient over the scope. A
#' step whose field is a smooth ramp, with no gradient standing out from the
#' background, then has no frontal cell rather than a fixed fraction of them.
#' `min_gradient` sets an absolute floor instead. `min_gradient = 0` gives the
#' plain quantile rule.
#'
#' @section The window:
#' `n = NULL`, the default, uses the whole record and gives a static map of one
#' value per cell, repeated on every step. That is a description of the domain
#' rather than a covariate that varies with the observation.
#'
#' Giving `n` makes the frequency a trailing window in the manner of
#' [rolling_covariate()]. It then varies through the record and can enter a
#' model alongside conditions at the time. Steps where the cell's gradient is
#' undefined are left out of the denominator rather than counted as not
#' frontal. Those are the outermost ring and anywhere the value is missing.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param var the covariate whose gradient defines a front
#' @param threshold gradient magnitude at or above which a cell is frontal. When
#'   it is `NULL`, the cutoff is taken from `quantile`
#' @param quantile quantile of the gradient used as the threshold
#' @param scope `"record"` for one cutoff across the series, `"step"` for a
#'   cutoff per time step
#' @param per distance unit for the gradient, `"km"` or `"m"`
#' @param n length of the trailing window, or `NULL` for the whole record
#' @param by what `n` counts, `"hour"`, `"day"`, `"month"` or `"year"`, as in
#'   [rolling_covariate()]. Required when `n` is given, and unused otherwise.
#' @param name name for the new column
#' @param min_gradient floor on the frontal cutoff, in units of `var` per
#'   `per`. `NULL`, the default, uses 1.5 times the median gradient when the
#'   cutoff comes from `quantile`, and `0` gives the plain quantile rule
#' @return `env_dat` with a frequency column between 0 and 1
#' @examples
#' \dontrun{
#' # A static map of where thermal fronts persist.
#' env <- front_frequency(env, "SST", scope = "step")
#'
#' # How frontal this place has been over the preceding year.
#' env <- front_frequency(env, "SST", scope = "step", n = 12, by = "month")
#' }
#' @seealso [distance_to_front()], [rolling_covariate()]
#' @section Experimental:
#' The function shares [distance_to_front()]'s plain gradient threshold and its
#' default contrast floor of 1.5 times the median gradient. That floor is a
#' heuristic chosen on synthetic fields rather than calibrated against an
#' observed front climatology.
#'
#' Improvements are welcome. See [experimental_functions()].
#' @export
front_frequency <- function(env_dat, var, threshold = NULL, quantile = 0.9,
                            scope = c("record", "step"), per = c("km", "m"),
                            n = NULL, by = NULL, name = NULL,
                            min_gradient = NULL) {
  experimental("front_frequency")
  scope <- match.arg(scope)
  per <- match.arg(per)
  resolve_vars(env_dat, var)
  check_min_gradient(min_gradient)

  if (!is.null(threshold) && threshold <= 0) {
    stop("threshold must be positive; a gradient magnitude is never negative.",
         call. = FALSE)
  }
  if (is.null(threshold) && (quantile <= 0 || quantile >= 1)) {
    stop("quantile must be strictly between 0 and 1.", call. = FALSE)
  }
  if (!is.null(n) && (!is.numeric(n) || length(n) != 1 || is.na(n) || n < 1 ||
                      n != round(n))) {
    stop("`n` must be a single whole number of at least 1, or NULL for the ",
         "whole record.", call. = FALSE)
  }

  if (!is.null(n)) by <- calendar_unit(by, "front_frequency")

  frontal <- frontal_indicator(env_dat, var, threshold, quantile, scope, per,
                               min_gradient)

  steps <- time_steps(env_dat)
  location <- location_key(env_dat)
  step_index <- match_step_index(env_dat, steps)
  check_unique_locations(env_dat, step_index, location)

  frequency <- rep(NA_real_, nrow(env_dat))
  for (i in seq_len(nrow(steps))) {
    current <- which(step_index == i)
    if (length(current) == 0) next
    contributing <- if (is.null(n)) seq_len(nrow(steps)) else
      window_steps(steps, i, n, by)

    window <- matrix(NA_real_, nrow = length(current),
                     ncol = length(contributing))
    for (k in seq_along(contributing)) {
      earlier <- which(step_index == contributing[k])
      window[, k] <- frontal[earlier][match(location[current],
                                            location[earlier])]
    }
    # An undefined gradient is not evidence of no front, so it leaves the
    # denominator rather than counting as a zero.
    counted <- rowSums(!is.na(window))
    frequency[current] <- ifelse(counted == 0, NA_real_,
                                 rowSums(window, na.rm = TRUE) / counted)
  }

  env_dat[[name %||% paste0(var, "_front_freq")]] <- frequency
  env_dat
}

#' Whether each row's own cell is frontal
#'
#' The threshold logic is shared with [distance_to_front()]. A cell counted as
#' frontal here is one that would have had a distance of zero there.
#'
#' @param env_dat an `sf` POINT object
#' @param var the covariate whose gradient defines a front
#' @param threshold explicit gradient cutoff, or `NULL`
#' @param quantile quantile used when `threshold` is `NULL`
#' @param scope `"record"` or `"step"`
#' @param per `"km"` or `"m"`
#' @param min_gradient absolute floor on the cutoff, or `NULL` for the
#'   relative default. See [front_cutoffs()]
#' @return numeric vector of 1, 0 and `NA`
#' @keywords internal
frontal_indicator <- function(env_dat, var, threshold, quantile, scope, per,
                              min_gradient = NULL) {
  gradient_column <- paste0(var, "__freq_grad")
  with_gradient <- horizontal_gradient(env_dat, var, per = per,
                                       suffix = "__freq_grad")
  gradients <- with_gradient[[gradient_column]]

  steps <- time_steps(env_dat)
  rows_by_step <- lapply(seq_len(nrow(steps)),
                         function(i) step_rows(env_dat, steps[i, ]))
  cutoffs <- front_cutoffs(gradients, rows_by_step, threshold, quantile, scope,
                           min_gradient)
  warn_no_contrast("front_frequency", cutoffs$flat, scope, quantile,
                   "count as not frontal")

  indicator <- rep(NA_real_, nrow(env_dat))
  for (i in seq_len(nrow(steps))) {
    rows <- rows_by_step[[i]]
    indicator[rows] <- as.numeric(is_frontal(gradients[rows], cutoffs$cutoff[i]))
  }
  indicator
}
