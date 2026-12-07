#' Marine heatwaves and cold spells
#'
#' Periods when a cell was unusually warm for the time of year are flagged, or
#' unusually cold ones with `direction = "cold"`. How unusual they were and for
#' how long is measured. The definition followed is that of Hobday et al.
#' (2016). The threshold is set by a high percentile of the cell's own
#' seasonally varying climatology. An event is a run of consecutive steps above
#' it. The intensity is measured from the climatology rather than from the
#' threshold.
#'
#' The Gulf of Maine is one of the fastest-warming shelf seas on record.
#' Whether an animal was there in an ordinary summer or a heatwave summer is
#' often a more useful covariate than the temperature itself.
#'
#' @section What each measure is:
#' * **event** is `TRUE` where the cell is in an event that met `min_steps`. *
#' **intensity** is the departure from the climatological mean, in the units of
#' `var`, and is `NA` outside an event. It is measured from the climatology
#' rather than from the threshold. It is comparable between cells whose
#' thresholds differ. * **category** is 1 to 4, for moderate, strong, severe
#' and extreme. It comes from how many multiples of the threshold's excess over
#' the climatology the event reaches at its peak, as in Hobday et al. (2018).
#' It is a property of the event, repeated on every row belonging to it. A step
#' on an event's shoulder carries the category of the peak. * **duration** is
#' the length of the event in time steps, repeated on every row belonging to
#' it. * **cumulative** is the summed intensity over the whole event. It
#' distinguishes a long mild event from a short violent one. It has the sign of
#' `intensity` and is negative for a cold spell.
#'
#' @section Time steps rather than days:
#' Hobday et al. define an event as five or more consecutive **days**. This
#' function works in whatever step the data is in. datamatch's access functions
#' serve monthly, daily and sub-daily archives alike. On daily data `min_steps
#' = 5` and `max_gap = 2` give the published event rule. Runs of at least five
#' exceeding days are found first. Two such runs separated by two days or fewer
#' are then joined into one event, with the days between included. Two short
#' runs never add up to an event, however close together they are. The
#' threshold they are applied to still differs from the published one, as
#' "Departures from Hobday et al." sets out. On monthly data these settings
#' mean something else. Five consecutive months is a far rarer and larger
#' thing. The defaults here are deliberately permissive. The choice is left to
#' you.
#'
#' Runs are counted in **calendar time** rather than in positions in the data.
#' The record's step is read from the time columns as the smallest spacing
#' between its steps. That is hours on a sub-daily record, days on a daily one
#' and months on a monthly one. Two steps are consecutive only when one falls
#' exactly that far after the other, by the same calendar arithmetic as
#' [lag_covariate()].
#'
#' A missing step splits an event, whether one cell lacks it or the whole
#' record does. Nothing shows that the cell stayed warm through a step with no
#' value. The pieces either side are separate events, each kept if it meets
#' `min_steps`. `max_gap` never bridges a missing step. Duration is always a
#' span of consecutive steps in time.
#'
#' @section Why a long series is needed:
#' A 90th percentile taken over three values is the largest of the three. Every
#' third step will then be a heatwave. The published definition uses a 30-year
#' baseline. The function warns when the groups behind the threshold are too
#' thin for the percentile to mean anything. It cannot say whether a 10-year
#' baseline is short for a particular purpose.
#'
#' By default the climatology is computed from the whole series. A warming
#' trend within it raises the threshold, and later heatwaves are measured
#' against a warmer baseline. That makes events relative to the period as a
#' whole. `baseline` fixes the climatology and threshold to a span of years
#' instead, as Hobday et al. recommend, and applies them to every step. The
#' warning then counts the values in the baseline years only.
#'
#' @section Departures from Hobday et al.:
#' * **Monthly climatology.** The climatology and threshold are one value per
#' cell and calendar month, a step function through the year. Hobday et al.
#' pool each day of the year with the days within 5 either side (an 11-day
#' window) across the baseline years, and smooth the result with a 31-day
#' moving average. On daily data the threshold here jumps at month boundaries.
#' A step near the end of a month is judged against the whole month's values. *
#' **Baseline length.** The published definition asks for at least 30 years.
#' Nothing here requires it. A short record only warns when the percentile
#' rests on too few values. * **Steps rather than days.** `min_steps` and
#' `max_gap` count the record's own step. See "Time steps rather than days". *
#' **Gaps.** A step missing from a cell ends its event. The reference
#' implementation interpolates short gaps in the temperature series first.
#'
#' The event rule (minimum duration, then joining), the category at the event's
#' peak and a fixed baseline all follow the published definition.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param var the covariate to examine, typically sea surface temperature
#' @param percentile threshold percentile, between 0 and 1. Hobday et al. use
#'   0.9 for heatwaves, and the cold-spell equivalent is 0.1, which `direction`
#'   applies on your behalf
#' @param min_steps shortest run of consecutive steps counted as an event. Use
#'   5 on daily data for the published definition
#' @param max_gap runs separated by at most this many non-exceeding steps are
#'   joined into one event. Use 2 on daily data for the published definition
#' @param direction `"warm"` for heatwaves, `"cold"` for cold spells
#' @param measures which of `"event"`, `"intensity"`, `"category"`,
#'   `"duration"` and `"cumulative"` to add
#' @param prefix stem for the new column names. Defaults to `"mhw"`, or `"mcs"`
#'   when `direction = "cold"`
#' @param baseline `NULL` to compute the climatology and threshold from the
#'   whole record, or two years, first and last, to compute them from those
#'   years only (inclusive) and apply them to every step, e.g.
#'   `c(1991, 2020)`
#' @return `env_dat` with one column per requested measure
#' @references
#' Hobday AJ, Alexander LV, Perkins SE, Smale DA, Straub SC, Oliver ECJ,
#' Benthuysen JA, Burrows MT, Donat MG, Feng M, Holbrook NJ, Moore PJ,
#' Scannell HA, Sen Gupta A, Wernberg T (2016). A hierarchical approach to
#' defining marine heatwaves. *Progress in Oceanography* **141**, 227-238.
#' \doi{10.1016/j.pocean.2015.12.014}
#'
#' Hobday AJ, Oliver ECJ, Sen Gupta A, Benthuysen JA, Burrows MT, Donat MG,
#' Holbrook NJ, Moore PJ, Thomsen MS, Wernberg T, Smale DA (2018). Categorizing
#' and naming marine heatwaves. *Oceanography* **31**(2), 162-173.
#' \doi{10.5670/oceanog.2018.205}
#' @examples
#' \dontrun{
#' env <- marine_heatwave(env, "SST")
#'
#' # The published event rule, on daily data, against a fixed baseline.
#' env <- marine_heatwave(env, "SST", min_steps = 5, max_gap = 2,
#'                        baseline = c(1991, 2020))
#'
#' # Cold spells instead.
#' env <- marine_heatwave(env, "SST", direction = "cold")
#' }
#' @seealso [cell_anomaly()], [box_anomaly()]
#' @section Experimental:
#' The implementation departs from Hobday et al. (2016) in three ways. The
#' climatology and threshold are monthly step functions rather than a smoothed
#' 11-day day-of-year window. No minimum baseline length is enforced. Gaps are
#' not interpolated (see "Departures from Hobday et al." and `docs/audit.md`,
#' item 11). It has not been checked against the reference implementation.
#'
#' Improvements are welcome. See [experimental_functions()].
#' @export
marine_heatwave <- function(env_dat, var = "SST", percentile = 0.9,
                            min_steps = 1L, max_gap = 0L,
                            direction = c("warm", "cold"),
                            measures = c("event", "intensity", "category",
                                         "duration", "cumulative"),
                            prefix = NULL, baseline = NULL) {
  experimental("marine_heatwave")
  direction <- match.arg(direction)
  measures <- match.arg(measures, several.ok = TRUE)
  resolve_vars(env_dat, var, kind = "temporal")
  prefix <- prefix %||% if (direction == "warm") "mhw" else "mcs"

  if (!is.numeric(percentile) || length(percentile) != 1 ||
      !is.finite(percentile) || percentile <= 0 || percentile >= 1) {
    stop("`percentile` must be a single number strictly between 0 and 1.",
         call. = FALSE)
  }
  # A cold spell is the same computation on the other tail.
  if (direction == "cold" && percentile > 0.5) percentile <- 1 - percentile

  values <- env_dat[[var]]
  groups <- anomaly_groups(env_dat, "climatology")
  # The climatology and threshold come from the baseline years, and are then
  # applied to every step.
  reference <- values
  reference[!in_baseline(env_dat, baseline)] <- NA
  warn_thin_threshold(reference, groups, percentile)

  climatology <- group_stat(reference, groups, mean)
  threshold <- group_stat(reference, groups,
                          function(z) stats::quantile(z, percentile, names = FALSE))

  # Everything below is written warm-side-up; a cold spell is the mirror image,
  # so the sign is flipped once here and the same code serves both.
  sign <- if (direction == "warm") 1 else -1
  excess <- sign * (values - climatology)
  margin <- sign * (threshold - climatology)
  exceeds <- !is.na(excess) & (excess > margin)

  events <- event_runs(env_dat, exceeds, min_steps = min_steps,
                       max_gap = max_gap)

  in_event <- events$id > 0
  intensity <- ifelse(in_event, sign * excess, NA_real_)

  out <- list(
    event = in_event,
    intensity = intensity,
    category = event_category(events$id, excess, margin),
    duration = ifelse(in_event, events$duration, NA_integer_),
    # Summed on the intensity, so a cold spell's total is negative like its
    # intensity rather than positive like the sign-corrected excess.
    cumulative = ifelse(in_event, event_sum(events$id, intensity), NA_real_)
  )[measures]

  for (m in names(out)) env_dat[[paste0(prefix, "_", m)]] <- out[[m]]
  env_dat
}

#' Hobday category from how far past the threshold a value reached
#'
#' The categories are multiples of the threshold's own excess over the
#' climatology. A place with little variability reaches a high category on a
#' smaller absolute departure than a variable one.
#'
#' @param excess departure from the climatology, sign-corrected
#' @param margin the threshold's departure from the climatology, sign-corrected
#' @return an integer vector, 1 to 4
#' @keywords internal
mhw_category <- function(excess, margin) {
  ratio <- excess / margin
  # A zero margin means the threshold sits on the climatology and the ratio is
  # undefined; anything above it is at least moderate.
  ratio[!is.finite(ratio)] <- 1
  pmin(4L, pmax(1L, as.integer(floor(ratio))))
}

#' Category of each event, from its peak
#'
#' Hobday et al. (2018) categorise an event by its peak. The peak is the step
#' of largest excess over the climatology divided by that step's threshold
#' margin.
#'
#' @param id event labels, 0 outside an event
#' @param excess departure from the climatology, sign-corrected
#' @param margin the threshold's departure from the climatology, sign-corrected
#' @return an integer vector, 1 to 4 within an event and `NA` outside one
#' @keywords internal
event_category <- function(id, excess, margin) {
  out <- rep(NA_integer_, length(id))
  for (rows in split(which(id > 0), id[id > 0])) {
    peak <- rows[which.max(excess[rows])]
    out[rows] <- mhw_category(excess[peak], margin[peak])
  }
  out
}

#' Which rows fall in the baseline years
#'
#' @param env_dat an `sf` POINT object
#' @param baseline `NULL`, or the first and last year of the baseline
#' @return logical, one per row
#' @keywords internal
in_baseline <- function(env_dat, baseline) {
  if (is.null(baseline)) return(rep(TRUE, nrow(env_dat)))
  if (!is.numeric(baseline) || length(baseline) != 2 || anyNA(baseline) ||
      any(baseline != round(baseline)) || baseline[1] > baseline[2]) {
    stop("`baseline` must be two years, first and last, e.g. c(1991, 2020).",
         call. = FALSE)
  }
  inside <- !is.na(env_dat$YEAR) & env_dat$YEAR >= baseline[1] &
    env_dat$YEAR <= baseline[2]
  if (!any(inside)) {
    stop("The baseline ", baseline[1], "-", baseline[2], " has no values in ",
         "the record, which runs ", min(env_dat$YEAR, na.rm = TRUE), "-",
         max(env_dat$YEAR, na.rm = TRUE), ".", call. = FALSE)
  }
  inside
}

#' Label runs of consecutive exceeding time steps, per cell
#'
#' Runs are labelled in calendar time rather than by row order or step
#' position. A run is split wherever two of a cell's steps are not one record
#' step apart, whether the missing step is absent from that cell or from the
#' whole record. `min_steps` applies to each piece.
#'
#' The order follows Hobday et al. (2016). Runs shorter than `min_steps` are
#' discarded first. Only then are the surviving runs joined across gaps of up
#' to `max_gap` steps. Two short runs never make an event together.
#'
#' @param env_dat an `sf` POINT object
#' @param exceeds logical, one per row
#' @param min_steps shortest run kept
#' @param max_gap non-exceeding steps that may be bridged
#' @return a list with `id` (0 outside an event) and `duration`
#' @keywords internal
event_runs <- function(env_dat, exceeds, min_steps = 1L, max_gap = 0L) {
  steps <- time_steps(env_dat)
  step_index <- match_step_index(env_dat, steps)
  cells <- location_key(env_dat)
  # The step one record step earlier than each step, in calendar time.
  previous <- previous_step(steps)

  id <- integer(length(exceeds))
  duration <- integer(length(exceeds))
  next_id <- 0L

  for (cell in unique(cells)) {
    rows <- which(cells == cell)
    order_in_cell <- rows[order(step_index[rows])]
    present <- step_index[order_in_cell]
    # Whether each step follows the one before it in this cell without a gap.
    adjacent <- previous[present[-1]] == present[-length(present)]
    adjacent[is.na(adjacent)] <- FALSE

    flag <- exceeds[order_in_cell]
    # A new piece starts wherever time is broken, so a run that crosses a
    # missing step is split there rather than discarded.
    piece <- cumsum(c(TRUE, !adjacent))

    # Minimum duration first, then joining, as Hobday et al. do: bridging
    # first would let two runs of two and a gap of one make a five-step event.
    flag <- drop_short_runs(flag, piece, min_steps)
    # Bridge short interruptions, but only where the steps either side really
    # are adjacent in time.
    if (max_gap > 0) flag <- bridge_gaps(flag, adjacent, max_gap)

    runs <- rle(paste(flag, piece))
    ends <- cumsum(runs$lengths)
    starts <- ends - runs$lengths + 1L

    for (k in seq_along(runs$values)) {
      span <- starts[k]:ends[k]
      if (!isTRUE(flag[span[1]])) next
      next_id <- next_id + 1L
      id[order_in_cell[span]] <- next_id
      duration[order_in_cell[span]] <- length(span)
    }
  }
  list(id = id, duration = duration)
}

#' The step one record step before each step, in calendar time
#'
#' The record's step is its smallest spacing. That is hours on a sub-daily
#' record, days on a daily one and months otherwise. Months are matched on the
#' year and month alone. Monthly means stamped on varying days of the month
#' still follow one another. The calendar arithmetic is [lag_source_step()]'s.
#'
#' @param steps a time-step table from `time_steps()`
#' @return integer vector, one per step, giving the index of the step one record
#'   step earlier, or `NA` where that step is absent
#' @keywords internal
previous_step <- function(steps) {
  if (nrow(steps) < 2) return(rep(NA_integer_, nrow(steps)))
  spacing <- min(diff(step_time_days(steps)))

  if (spacing < 1) return(lag_source_step(steps, round(spacing * 24), "hour"))
  if (spacing < 28) return(lag_source_step(steps, round(spacing), "day"))

  monthly <- steps
  monthly$DAY <- 1L
  if ("HOUR" %in% names(monthly)) monthly$HOUR <- 0L
  counter <- steps$YEAR * 12 + steps$MONTH
  lag_source_step(monthly, min(diff(counter)), "month")
}

#' Clear runs of exceeding steps shorter than the minimum duration
#'
#' @param flag logical vector in time order
#' @param piece integer label of each element's unbroken stretch of time
#' @param min_steps shortest run kept
#' @return the flag vector with short runs set `FALSE`
#' @keywords internal
drop_short_runs <- function(flag, piece, min_steps) {
  runs <- rle(paste(flag, piece))
  ends <- cumsum(runs$lengths)
  starts <- ends - runs$lengths + 1L
  for (k in seq_along(runs$values)) {
    span <- starts[k]:ends[k]
    if (isTRUE(flag[span[1]]) && length(span) < min_steps) flag[span] <- FALSE
  }
  flag
}

#' Join event runs separated by a short interruption
#'
#' @param flag logical vector in time order
#' @param adjacent logical, one shorter than `flag`: whether each element
#'   follows the one before it without a gap in calendar time
#' @param max_gap longest interruption that may be bridged
#' @return the flag vector with short gaps set `TRUE`
#' @keywords internal
bridge_gaps <- function(flag, adjacent, max_gap) {
  runs <- rle(flag)
  ends <- cumsum(runs$lengths)
  starts <- ends - runs$lengths + 1L

  for (k in seq_along(runs$values)) {
    interior <- k > 1 && k < length(runs$values)
    if (!interior || isTRUE(runs$values[k])) next
    if (runs$lengths[k] > max_gap) next
    span <- starts[k]:ends[k]
    # Only a gap in the values, not a gap in time: every step from the last
    # exceeding one to the next must follow its predecessor.
    if (all(adjacent[(starts[k] - 1L):ends[k]])) {
      flag[span] <- TRUE
    }
  }
  flag
}

#' Sum a value over each labelled event
#'
#' @param id event labels, 0 outside an event
#' @param values a numeric vector
#' @return a numeric vector of the event total, broadcast to its rows
#' @keywords internal
event_sum <- function(id, values) {
  totals <- tapply(values, id, function(z) sum(z, na.rm = TRUE))
  out <- as.numeric(totals[match(id, names(totals))])
  out[id == 0] <- NA_real_
  out
}

#' Warn when the threshold rests on too few values
#'
#' The values present in each group are counted rather than its rows. The
#' warning is raised on the thinnest group that has any. For example, a cell
#' whose later years are all `NA` still has a row for every month, but its
#' threshold rests only on what is left.
#'
#' @param values the covariate
#' @param groups the climatological grouping
#' @param percentile the requested percentile
#' @return invisible `NULL`
#' @keywords internal
warn_thin_threshold <- function(values, groups, percentile) {
  per_group <- tapply(!is.na(values), groups, sum)
  # A group with no values at all forms no threshold and flags nothing.
  per_group <- per_group[per_group > 0]
  if (length(per_group) == 0) return(invisible(NULL))
  # Below this many values the percentile is just the extreme of the sample.
  needed <- max(3, ceiling(1 / min(percentile, 1 - percentile)))

  if (min(per_group) < needed) {
    warning(
      "The ", format(100 * percentile), "th percentile is being taken over as ",
      "few as ", min(per_group), " value(s) per cell-month (",
      sum(per_group < needed), " of ", length(per_group), " cell-months have ",
      "fewer than ", needed, "),\n  so there it is close to ",
      "the extreme of the sample rather than a threshold, and a large ",
      "fraction of steps will be flagged.",
      "\n  Hobday et al. use a 30-year baseline. Fetch a longer series before ",
      "reading anything\n  into the events.",
      call. = FALSE
    )
  }
  invisible(NULL)
}
