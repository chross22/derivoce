#' How long water stays in a place
#'
#' A particle is released at every point inside a box and advected until it
#' leaves. That gives the time the water starting there remained. Long
#' residence means a retentive place, such as a gyre, a basin or the lee of a
#' bank, where anything with a life stage measured in weeks can complete it
#' without being swept out. Short residence means water is passing through.
#'
#' Residence time is the quantity behind a great deal of plankton distribution
#' that concentration alone cannot explain. *Calanus* accumulates in the deep
#' basins of the Gulf of Maine partly because the circulation holds water there
#' long enough. A covariate that says so is closer to the mechanism than one
#' that says the water is currently cold.
#'
#' @section Censoring:
#' A particle still inside the box when `max_days` runs out has a residence
#' time of *at least* that rather than equal to it. The column records
#' `max_days` for those particles. That makes it right-censored data. Treating
#' it as a measurement biases every summary of it downwards, the more so the
#' more retentive the site.
#'
#' A second column, named after the first with `_censored` appended, marks
#' them. It is 1 where the particle was still inside at `max_days`, 0 where it
#' left and the residence time is a measured duration, and `NA` wherever the
#' residence time is `NA`. A value of `max_days` alone cannot say which. A
#' particle that left at exactly `max_days` reads the same. The pair is the
#' input a survival model expects, as in `survival::Surv(time, 1 - censored)`.
#'
#' The function warns with the fraction censored. Where that fraction is large,
#' the options are to raise `max_days`, to treat the column as censored and
#' model it accordingly, or to use it only as an ordering rather than as a
#' duration. Averaging it is not safe.
#'
#' @section Resolution:
#' Membership is tested once per step. A residence time is the first check
#' after the particle actually left. That puts it at or above the true value by
#' less than `step_hours`. That is the resolution of the answer, and on a short
#' window it is a large share of it. For example, a 6-hour step resolves a
#' 2-day residence to about one part in eight. Be sure to shorten the step when
#' the residences being compared are themselves short.
#'
#' @section Cost:
#' The cost is one particle per point per time step, integrated up to
#' `max_days` at `step_hours`. That is the same order of work as [ftle()] and
#' rather more of it. The window is usually longer. Start with a short
#' `max_days` on a small domain.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param box named list with `xmin`, `xmax`, `ymin`, `ymax`, the region water
#'   is considered to be residing in. It defaults to the extent of the data.
#'   That measures retention by the domain itself and is rarely the intended
#'   region
#' @param u name of the eastward velocity column, in m/s
#' @param v name of the northward velocity column, in m/s
#' @param max_days longest residence measured. Particles still inside at this
#'   point are censored here
#' @param step_hours integration step
#' @param direction `"forward"` for how long water will stay, `"backward"` for
#'   how long it has already been there
#' @param name name for the new column. The censoring flag is named after it
#'   with `_censored` appended
#' @return `env_dat` with two columns added, the residence time in days and its
#'   censoring flag, `<name>_censored`, which is 1 if the particle was still
#'   inside at `max_days` and 0 if it left. Both are `NA` outside the box and
#'   for particles that left the velocity field or ran aground without leaving
#'   the box. A particle runs aground when any cell its velocity is
#'   interpolated from is land, meaning the velocity there is `NA`. A record of
#'   a single time step has no flow to follow. Every particle is then `NA`
#' @examples
#' \dontrun{
#' # Retention in the eastern Gulf of Maine.
#' env <- residence_time(env, box = eastern_gom_box(), max_days = 60)
#' }
#' @seealso [ftle()], [fsle()], [box_anomaly()]
#' @section Experimental:
#' Trajectories share [ftle()]'s scheme. That is a fixed `step_hours`, bilinear
#' interpolation and land as a barrier. Exit is detected once per step. A
#' residence time is resolved only to `step_hours`, as "Resolution" sets out.
#' The method is checked against analytic crossing times in a steady current
#' rather than against a reference implementation on real data.
#'
#' Improvements are welcome. See [experimental_functions()].
#' @export
residence_time <- function(env_dat, box = NULL, u = "UO", v = "VO",
                           max_days = 60, step_hours = 6,
                           direction = c("forward", "backward"), name = NULL) {
  experimental("residence_time")
  direction <- match.arg(direction)
  resolve_vars(env_dat, c(u, v))
  warn_velocity_units(env_dat, u, v)
  warn_undated(env_dat)

  if (max_days <= 0) {
    stop("max_days must be positive; use `direction` to look into the past.",
         call. = FALSE)
  }
  if (step_hours <= 0 || step_hours > max_days * 24) {
    stop("step_hours must be positive and no longer than max_days.",
         call. = FALSE)
  }

  box <- if (is.null(box)) extent_box(env_dat) else check_box(box)

  steps <- time_steps(env_dat)
  step_times <- step_time_days(steps)
  velocity <- velocity_fields(env_dat, steps, u, v)

  sign <- if (direction == "backward") -1 else 1
  step_days <- step_hours / 24
  n_steps <- ceiling(max_days / step_days)

  result <- rep(NA_real_, nrow(env_dat))
  flag <- rep(NA_real_, nrow(env_dat))
  censored <- 0L
  escaped <- 0L
  beyond <- 0L
  released <- 0L
  # Where the fields stop. A particle still inside the box at that point has no
  # flow to follow, which says nothing about whether it would have stayed.
  record_end <- if (sign > 0) max(step_times) else min(step_times)

  for (i in seq_len(nrow(steps))) {
    rows <- step_rows(env_dat, steps[i, ])
    seeds <- sf::st_coordinates(env_dat[rows, ])
    inside_start <- inside_box(seeds, box)
    if (!any(inside_start)) next

    active <- which(inside_start)
    positions <- seeds[active, , drop = FALSE]
    elapsed <- rep(NA_real_, length(active))
    time <- step_times[i]
    released <- released + length(active)

    for (k in seq_len(n_steps)) {
      # One RK4 step, using the same integrator as ftle() rather than a second
      # copy of it, so the two cannot drift apart.
      positions <- advect(positions, start_time = time,
                          duration = sign * step_days, step_days = step_days,
                          velocity = velocity, times = step_times)
      time <- time + sign * step_days

      still_here <- inside_box(positions, box)
      lost <- !stats::complete.cases(positions)
      past_record <- (time - record_end) * sign > 1e-6
      # Out of the box is an answer; out of the velocity field is not.
      done <- which(!still_here & !lost & is.na(elapsed))
      elapsed[done] <- k * step_days
      gone <- which(lost & is.na(elapsed))
      elapsed[gone] <- if (past_record) -1 else -Inf

      if (all(!is.na(elapsed))) break
    }

    escaped <- escaped + sum(is.infinite(elapsed))
    beyond <- beyond + sum(elapsed == -1, na.rm = TRUE)
    still_inside <- is.na(elapsed)
    censored <- censored + sum(still_inside)
    elapsed[still_inside] <- max_days
    unknown <- is.infinite(elapsed) | elapsed == -1
    elapsed[unknown] <- NA_real_

    result[rows[active]] <- elapsed
    # Recorded beside the value rather than left to be inferred from it: a
    # particle that left at exactly max_days also reads max_days.
    flag[rows[active]] <- ifelse(unknown, NA_real_, as.numeric(still_inside))
  }

  warn_residence(released, censored, escaped, max_days, beyond)
  column <- name %||% paste0(direction, "_residence")
  env_dat[[column]] <- result
  env_dat[[paste0(column, "_censored")]] <- flag
  env_dat
}

#' Whether each position lies inside a box
#'
#' @param positions two-column matrix of lon/lat
#' @param box a validated box
#' @return logical vector, and `FALSE` where the position is `NA`
#' @keywords internal
inside_box <- function(positions, box) {
  ok <- stats::complete.cases(positions)
  ok & positions[, 1] >= box$xmin & positions[, 1] <= box$xmax &
    positions[, 2] >= box$ymin & positions[, 2] <= box$ymax
}

#' The bounding box of the data
#'
#' @param env_dat an `sf` POINT object
#' @return a box list
#' @keywords internal
extent_box <- function(env_dat) {
  bbox <- sf::st_bbox(env_dat)
  list(xmin = unname(bbox["xmin"]), xmax = unname(bbox["xmax"]),
       ymin = unname(bbox["ymin"]), ymax = unname(bbox["ymax"]))
}

#' Report how much of the result is censored or unknown
#'
#' @param released particles released
#' @param censored particles still inside when the window ended
#' @param escaped particles that left the velocity field or ran aground without
#'   leaving the box
#' @param max_days the window
#' @param beyond particles still inside the box when the record ended
#' @return invisible `NULL`
#' @keywords internal
warn_residence <- function(released, censored, escaped, max_days, beyond = 0L) {
  if (released == 0) {
    warning("No points fall inside the box, so nothing was released.",
            call. = FALSE)
    return(invisible(NULL))
  }

  fraction <- censored / released
  if (fraction > 0.1) {
    warning(
      format(round(100 * fraction), nsmall = 0), "% of particles (", censored,
      " of ", released, ") were still inside the box after ", max_days,
      " days.",
      "\n  Their residence time is recorded as ", max_days, " but is really ",
      "at least that, so the column is\n  right-censored and its mean is ",
      "biased downwards -- most severely at the most retentive sites,",
      "\n  which is usually the comparison being made. Raise max_days, or ",
      "treat the column as censored\n  rather than as a duration: the ",
      "companion `_censored` column is 1 for these particles.",
      call. = FALSE
    )
  }

  # Like the margin lost to the domain edge, a few steps at the end of the
  # record are expected, so the rule is the one warn_lagrangian() applies to
  # ftle() and fsle(): reported once half the particles are lost to it.
  if (beyond / released >= 0.5) {
    warning(
      beyond, " of ", released, " particles (",
      signif(100 * beyond / released, 2), "%) were still inside the box when ",
      "the record ended, and are NA.",
      "\n  Fields are never held steady past the first or last time step, so a ",
      "particle with no flow\n  left to follow has no residence time. Fetch a ",
      "longer series, or lower max_days.",
      call. = FALSE
    )
  }

  if (escaped > 0) {
    warning(
      escaped, " of ", released, " particles left the velocity field or ran ",
      "aground while still inside the box, and are NA.",
      "\n  That happens where the box reaches the edge of the fetched domain, ",
      "or the coast: the particle\n  went somewhere the data does not cover, ",
      "so whether it was still residing is unknowable.",
      "\n  Fetch a larger bounding box, or move the box inside the domain and ",
      "away from land.",
      call. = FALSE
    )
  }
  invisible(NULL)
}
