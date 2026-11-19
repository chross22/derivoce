#' Marine heatwaves and cold spells
#'
#' Flags periods when a cell was unusually warm — or unusually cold — for the
#' time of year, and measures how unusual and for how long. Follows the
#' definition of Hobday et al. (2016): a threshold set by a high percentile of
#' the cell's own seasonally varying climatology, an event being a run of
#' consecutive steps above it, and an intensity measured from the climatology
#' rather than from the threshold.
#'
#' The Gulf of Maine is one of the fastest-warming shelf seas on record, so
#' whether an animal was there in an ordinary summer or a heatwave summer is
#' often a more useful covariate than the temperature itself.
#'
#' @section What each measure is:
#' * **event** is `TRUE` where the cell is in an event that met `min_steps`.
#' * **intensity** is the departure from the climatological mean, in the units
#'   of `var`, and is `NA` outside an event. Measured from the climatology, not
#'   from the threshold, so it is comparable between cells whose thresholds
#'   differ.
#' * **category** is 1 to 4 — moderate, strong, severe, extreme — from how many
#'   multiples of the threshold's excess over the climatology the value reaches.
#' * **duration** is the length of the event in time steps, repeated on every
#'   row belonging to it.
#' * **cumulative** is the summed intensity over the whole event, which
#'   distinguishes a long mild event from a short violent one.
#'
#' @section Time steps, not days:
#' Hobday et al. define an event as five or more consecutive **days**. This
#' works in whatever step the data is in, because datamatch's access functions
#' serve monthly, daily and sub-daily archives alike. On daily data
#' `min_steps = 5` and `max_gap = 2` reproduce the published definition. On
#' monthly data they do not — five consecutive months is a far rarer and larger
#' thing — so the defaults here are deliberately permissive and the choice is
#' left to you.
#'
#' Runs are counted in **calendar time**, not in positions in the data. The
#' record's step is read from the time columns -- the smallest spacing between
#' its steps, in hours on a sub-daily record, days on a daily one and months on
#' a monthly one -- and two steps are consecutive only when one falls exactly
#' that far after the other, by the same calendar arithmetic as
#' [lag_covariate()].
#'
#' So a missing step splits an event, whether one cell lacks it or the whole
#' record does: nothing shows the cell stayed warm through a step with no value.
#' The pieces either side are separate events, each kept if it meets
#' `min_steps`, and `max_gap` never bridges a missing step. Duration is
#' therefore always a span of consecutive steps in time.
#'
#' @section Why it needs a long series:
#' A 90th percentile taken over three values is the largest of the three, and
#' every third step will then be a heatwave. The published definition uses a
#' 30-year baseline. This warns when the groups behind the threshold are too
#' thin for the percentile to mean anything, but it cannot tell you that a
#' 10-year baseline is short for your purpose.
#'
#' Because the climatology is computed from the data given, a warming trend
#' within the series raises the threshold and later heatwaves are measured
#' against a warmer baseline. That is a choice, not an oversight: it makes
#' events relative to recent conditions. If you want a fixed baseline, compute
#' the threshold on a subset and apply it.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param var the covariate to examine, typically sea surface temperature
#' @param percentile threshold percentile, between 0 and 1. Hobday et al. use
#'   0.9 for heatwaves; the cold-spell equivalent is 0.1, which `direction`
#'   applies for you
#' @param min_steps shortest run of consecutive steps counted as an event. Use
#'   5 on daily data for the published definition
#' @param max_gap runs separated by at most this many non-exceeding steps are
#'   joined into one event. Use 2 on daily data for the published definition
#' @param direction `"warm"` for heatwaves, `"cold"` for cold spells
#' @param measures which of `"event"`, `"intensity"`, `"category"`,
#'   `"duration"` and `"cumulative"` to add
#' @param prefix stem for the new column names. Defaults to `"mhw"`, or `"mcs"`
#'   when `direction = "cold"`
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
#' # The published definition, on daily data.
#' env <- marine_heatwave(env, "SST", min_steps = 5, max_gap = 2)
#'
#' # Cold spells instead.
#' env <- marine_heatwave(env, "SST", direction = "cold")
#' }
#' @seealso [cell_anomaly()], [box_anomaly()]
#' @section Experimental:
#' It departs from Hobday et al. (2016): the climatology and threshold are
#' monthly rather than an 11-day day-of-year window over a fixed 30-year
#' baseline, `max_gap` is applied before `min_steps`, and category is assigned
#' per row rather than at the event's peak (`docs/audit.md`, items 10 and 11).
#'
#' Improvements are welcome: see [experimental_functions()].
#' @export
marine_heatwave <- function(env_dat, var = "SST", percentile = 0.9,
                            min_steps = 1L, max_gap = 0L,
                            direction = c("warm", "cold"),
                            measures = c("event", "intensity", "category",
                                         "duration", "cumulative"),
                            prefix = NULL) {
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
  warn_thin_threshold(values, groups, percentile)

  climatology <- group_stat(values, groups, mean)
  threshold <- group_stat(values, groups,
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
    category = ifelse(in_event, mhw_category(excess, margin), NA_integer_),
    duration = ifelse(in_event, events$duration, NA_integer_),
    cumulative = ifelse(in_event, event_sum(events$id, excess), NA_real_)
  )[measures]

  for (m in names(out)) env_dat[[paste0(prefix, "_", m)]] <- out[[m]]
  env_dat
}

#' Hobday category from how far past the threshold a value reached
#'
#' The categories are multiples of the threshold's own excess over the
#' climatology, so a place with little variability reaches a high category on a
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

#' Label runs of consecutive exceeding time steps, per cell
#'
#' Works in calendar time rather than row order or step position: a run is
#' split wherever two of a cell's steps are not one record step apart, whether
#' the missing step is absent from that cell or from the whole record, and
#' `min_steps` applies to each piece.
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
    # Bridge short interruptions, but only where the steps either side really
    # are adjacent in time.
    if (max_gap > 0) flag <- bridge_gaps(flag, adjacent, max_gap)

    # A new piece starts wherever time is broken, so a run that crosses a
    # missing step is split there rather than discarded.
    piece <- cumsum(c(TRUE, !adjacent))
    runs <- rle(paste(flag, piece))
    ends <- cumsum(runs$lengths)
    starts <- ends - runs$lengths + 1L

    for (k in seq_along(runs$values)) {
      span <- starts[k]:ends[k]
      if (!isTRUE(flag[span[1]]) || length(span) < min_steps) next
      next_id <- next_id + 1L
      id[order_in_cell[span]] <- next_id
      duration[order_in_cell[span]] <- length(span)
    }
  }
  list(id = id, duration = duration)
}

#' The step one record step before each step, in calendar time
#'
#' The record's step is its smallest spacing: in hours on a sub-daily record,
#' in days on a daily one, and in months otherwise. Months are matched on the
#' year and month alone, so monthly means stamped on varying days of the month
#' still follow one another. The calendar arithmetic is [lag_source_step()]'s.
#'
#' @param steps a time-step table from `time_steps()`
#' @return integer vector, one per step: the index of the step one record step
#'   earlier, or `NA` where that step is absent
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
#' Counts the values present in each group, not its rows, and warns on the
#' thinnest group that has any: a cell whose later years are all `NA` still has
#' a row for every month, but its threshold rests only on what is left.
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
