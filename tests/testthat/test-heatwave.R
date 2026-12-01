# Marine heatwaves and cold spells.
#
# The threshold is a percentile of each cell's own climatology for that calendar
# month, so these tests need several years: with one year per month the
# climatology is a single value and nothing can exceed it.
#
# Note that a percentile threshold always has exceedances -- about a tenth of
# steps at the 90th percentile, by construction. An event is a *run* of them, so
# what min_steps does is the substance of the definition, not a detail.
#
# Two things are easy to get wrong and invisible if untested: a run must be
# consecutive in calendar *time*, not merely in row order, so a step missing
# from a cell or from the whole record must split its event; and the cold-spell
# case is the same code with a sign flipped, exactly the reuse that silently
# reports every cold month as a heatwave.

# Deterministic, with a seasonal cycle and enough spread between years that a
# 90th percentile is a real threshold rather than the sample maximum.
baseline <- function(y, m) {
  10 + 2 * sin(2 * pi * m / 12) + 0.1 * ((y * 7 + m * 13) %% 11)
}

wave_field <- function(value_fun = baseline, years = 2000:2011, months = 1:12,
                       lon = c(-70, -69.5), lat = c(43, 43.5)) {
  grid <- expand.grid(x = lon, y = lat)
  frames <- list()
  for (y in years) {
    for (m in months) {
      f <- grid
      f$YEAR <- as.integer(y)
      f$MONTH <- as.integer(m)
      f$DAY <- 1L
      f$SST <- value_fun(y, m)
      frames[[length(frames) + 1]] <- f
    }
  }
  sf::st_as_sf(do.call(rbind, frames), coords = c("x", "y"), crs = 4326)
}

# Baseline everywhere, except the named year/month pairs which get `value`.
spike <- function(year, months, value, drop_to = NULL) {
  function(y, m) {
    if (y == year && m %in% months) value else baseline(y, m)
  }
}


test_that("a constant series has nothing above its own threshold", {
  env <- wave_field(function(y, m) 10)

  expect_warning(result <- marine_heatwave(env, "SST"), "[Ss]tatic")

  expect_false(any(result$mhw_event))
})

test_that("about a tenth of steps sit above the 90th percentile", {
  # Not a heatwave detector on its own: this is what the threshold means, and
  # why min_steps exists.
  env <- wave_field()

  result <- marine_heatwave(env, "SST", percentile = 0.9, min_steps = 1)

  expect_lt(mean(result$mhw_event), 0.25)
  expect_gt(mean(result$mhw_event), 0.02)
})

test_that("an injected extreme is flagged and is the most intense step", {
  env <- wave_field(spike(2011, 7, 30))

  result <- marine_heatwave(env, "SST", min_steps = 1)

  hot <- env$YEAR == 2011 & env$MONTH == 7
  expect_true(all(result$mhw_event[hot]))
  expect_equal(which.max(result$mhw_intensity), which(hot)[1])
})

test_that("intensity is measured from the climatology, not the threshold", {
  env <- wave_field(spike(2011, 7, 30))

  result <- marine_heatwave(env, "SST", min_steps = 1)

  hot <- which(env$YEAR == 2011 & env$MONTH == 7)[1]
  july <- env$MONTH == 7 & sf::st_coordinates(env)[, 1] == -70
  climatology <- mean(env$SST[july])
  expect_equal(result$mhw_intensity[hot], 30 - climatology)
})

test_that("a cold spell is the mirror image, not another heatwave", {
  env <- wave_field(spike(2011, 7, -5))

  result <- marine_heatwave(env, "SST", direction = "cold", min_steps = 1)

  cold <- env$YEAR == 2011 & env$MONTH == 7
  expect_true(all(result$mcs_event[cold]))
  # A departure below the climatology, so negative.
  expect_lt(result$mcs_intensity[which(cold)[1]], 0)
})

test_that("a hot step is not a cold spell", {
  env <- wave_field(spike(2011, 7, 30))
  result <- marine_heatwave(env, "SST", direction = "cold", min_steps = 1)
  hot <- env$YEAR == 2011 & env$MONTH == 7
  expect_false(any(result$mcs_event[hot]))
})

test_that("duration counts consecutive steps and repeats across the event", {
  env <- wave_field(spike(2011, 3:5, 30))

  result <- marine_heatwave(env, "SST", min_steps = 3)

  warm <- env$YEAR == 2011 & env$MONTH %in% 3:5
  expect_true(all(result$mhw_event[warm]))
  expect_gte(min(result$mhw_duration[warm]), 3L)
  # One event, so one duration across all its rows within a cell.
  expect_equal(length(unique(result$mhw_duration[warm])), 1L)
})

test_that("min_steps discards events that are too short", {
  env <- wave_field(spike(2011, 7, 30))

  kept <- marine_heatwave(env, "SST", min_steps = 1)
  dropped <- marine_heatwave(env, "SST", min_steps = 3)

  hot <- env$YEAR == 2011 & env$MONTH == 7
  expect_true(all(kept$mhw_event[hot]))
  expect_false(any(dropped$mhw_event[hot]))
})

test_that("max_gap joins events across a short interruption", {
  # Five warm months, one ordinary, five warm. Each run meets a five-step
  # minimum on its own, so bridging the one-month gap makes one event. The
  # Decembers either side are held cold, so no ordinary exceedance in the
  # baseline extends either run.
  env <- wave_field(function(y, m) {
    if (y == 2011 && m %in% c(1:5, 7:11)) return(30)
    if (y %in% 2010:2011 && m == 12) return(5)
    baseline(y, m)
  })

  split <- marine_heatwave(env, "SST", min_steps = 5, max_gap = 0)
  joined <- marine_heatwave(env, "SST", min_steps = 5, max_gap = 1)

  warm <- env$YEAR == 2011 & env$MONTH %in% c(1:5, 7:11)
  june <- env$YEAR == 2011 & env$MONTH == 6
  expect_true(all(split$mhw_event[warm]))
  expect_false(any(split$mhw_event[june]))
  expect_equal(unique(split$mhw_duration[warm]), 5L)
  # Bridged, they are one event of eleven including the ordinary month between.
  expect_true(all(joined$mhw_event[warm | june]))
  expect_equal(unique(joined$mhw_duration[warm | june]), 11L)
})

test_that("min_steps applies before max_gap joins runs, as in Hobday et al.", {
  # Warm, warm, ordinary, warm, warm (docs/audit.md, item 10). Hobday et al.
  # (2016) keep runs of at least the minimum duration and only then join those
  # separated by a short gap, so two runs of two never make a five-step event.
  # Bridging first used to turn them into one.
  env <- wave_field(spike(2011, c(3, 4, 6, 7), 30))

  result <- marine_heatwave(env, "SST", min_steps = 5, max_gap = 2)

  warm <- env$YEAR == 2011 & env$MONTH %in% 3:7
  expect_false(any(result$mhw_event[warm]))
})

test_that("a cell missing from a step breaks that cell's event", {
  env <- wave_field(spike(2011, c(3, 4, 6), 30))
  xy <- sf::st_coordinates(env)
  # One cell has no value for month 5; the other cells still do.
  env <- env[!(env$YEAR == 2011 & env$MONTH == 5 &
                 xy[, 1] == -70 & xy[, 2] == 43), ]

  result <- marine_heatwave(env, "SST", min_steps = 3)

  # For the gapped cell, months 3, 4 and 6 are adjacent in row order but not in
  # time. For every other cell they are two runs of 2 and 1. Neither reaches 3.
  warm <- env$YEAR == 2011 & env$MONTH %in% c(3, 4, 6)
  expect_false(any(result$mhw_event[warm]))
})

test_that("a cell missing a step splits its run there rather than losing it", {
  # Warm March to September; one cell has no June. That cell cannot be shown to
  # have stayed warm through June, but it plainly was warm either side of it.
  env <- wave_field(spike(2011, 3:9, 30))
  xy <- sf::st_coordinates(env)
  gapped <- xy[, 1] == -70 & xy[, 2] == 43
  env <- env[!(env$YEAR == 2011 & env$MONTH == 6 & gapped), ]
  xy <- sf::st_coordinates(env)
  gapped <- xy[, 1] == -70 & xy[, 2] == 43

  result <- marine_heatwave(env, "SST", min_steps = 3)

  warm <- env$YEAR == 2011 & env$MONTH %in% 3:9
  # Two events of three either side of the gap, not none.
  expect_true(all(result$mhw_event[warm & gapped]))
  expect_equal(unique(result$mhw_duration[warm & gapped]), 3L)
  expect_equal(length(unique(result$mhw_cumulative[warm & gapped])), 2L)
  # The other cells are untouched: one event of seven.
  expect_equal(unique(result$mhw_duration[warm & !gapped]), 7L)
})

test_that("a step missing from the whole record breaks the event", {
  # Adjacency is in calendar time, so dropping May from every cell leaves a
  # one-month hole that no event can run through.
  env <- wave_field(spike(2011, c(3, 4, 6), 30))
  env <- env[!(env$YEAR == 2011 & env$MONTH == 5), ]

  expect_false(any(marine_heatwave(env, "SST", min_steps = 3)$mhw_event))

  result <- marine_heatwave(env, "SST", min_steps = 2)
  expect_true(all(result$mhw_event[env$YEAR == 2011 & env$MONTH %in% 3:4]))
  expect_false(any(result$mhw_event[env$YEAR == 2011 & env$MONTH == 6]))
  expect_equal(unique(result$mhw_duration[env$YEAR == 2011 &
                                            env$MONTH %in% 3:4]), 2L)
})

test_that("max_gap does not bridge a step missing from the record", {
  # Warm March-April, ordinary May, June absent, warm July-August. The May
  # interruption is one step in the data but two months in time.
  env <- wave_field(spike(2011, c(3, 4, 7, 8), 30))
  env <- env[!(env$YEAR == 2011 & env$MONTH == 6), ]

  result <- marine_heatwave(env, "SST", min_steps = 1, max_gap = 2)

  may <- env$YEAR == 2011 & env$MONTH == 5
  expect_false(any(result$mhw_event[may]))
  # July-August is its own event, not the end of one running from March. (The
  # March event may reach further back: ordinary exceedances in the baseline
  # can be bridged to it.)
  summer <- env$YEAR == 2011 & env$MONTH %in% 7:8
  expect_equal(unique(result$mhw_duration[summer]), 2L)
})

test_that("on daily data adjacency is in days", {
  grid <- expand.grid(x = c(-70, -69.5), y = 43)
  days <- seq(as.Date("2000-01-01"), as.Date("2011-03-31"), by = "day")
  days <- days[format(days, "%m") %in% c("01", "02", "03")]
  frames <- lapply(days, function(d) {
    f <- grid
    f$YEAR <- as.integer(format(d, "%Y"))
    f$MONTH <- as.integer(format(d, "%m"))
    f$DAY <- as.integer(format(d, "%d"))
    f$SST <- 10 + 0.1 * ((as.integer(d) * 7) %% 11)
    f
  })
  env <- sf::st_as_sf(do.call(rbind, frames), coords = c("x", "y"), crs = 4326)
  date <- as.Date(paste(env$YEAR, env$MONTH, env$DAY, sep = "-"))
  hot <- date >= as.Date("2011-02-10") & date <= as.Date("2011-02-14")
  env$SST[hot] <- 30
  # The 12th is missing from every cell.
  keep <- date != as.Date("2011-02-12")
  env <- env[keep, ]
  hot <- hot[keep]

  result <- marine_heatwave(env, "SST", min_steps = 2)

  # Two events of two days, not one of four.
  expect_true(all(result$mhw_event[hot]))
  expect_equal(unique(result$mhw_duration[hot]), 2L)
})

test_that("cumulative intensity is the total over the event", {
  env <- wave_field(spike(2011, 3:5, 30))

  result <- marine_heatwave(env, "SST", min_steps = 3)

  # One cell, not one longitude: -70 appears at two latitudes.
  xy <- sf::st_coordinates(env)
  cell <- xy[, 1] == -70 & xy[, 2] == 43
  warm <- env$YEAR == 2011 & env$MONTH %in% 3:5 & cell
  expect_equal(unique(result$mhw_cumulative[warm]),
               sum(result$mhw_intensity[warm]))
})

test_that("a long mild event and a short fierce one differ as expected", {
  mild <- wave_field(spike(2011, 3:8, 15))
  fierce <- wave_field(spike(2011, 3, 40))

  m <- marine_heatwave(mild, "SST", min_steps = 1)
  f <- marine_heatwave(fierce, "SST", min_steps = 1)

  expect_gt(max(m$mhw_duration, na.rm = TRUE), max(f$mhw_duration, na.rm = TRUE))
  expect_gt(max(f$mhw_intensity, na.rm = TRUE), max(m$mhw_intensity, na.rm = TRUE))
})

test_that("categories rise with how far past the threshold a value reaches", {
  env <- wave_field(spike(2011, 7, 40))

  result <- marine_heatwave(env, "SST", min_steps = 1)

  cats <- result$mhw_category[!is.na(result$mhw_category)]
  expect_true(all(cats >= 1L & cats <= 4L))
  hot <- which(env$YEAR == 2011 & env$MONTH == 7)[1]
  expect_equal(result$mhw_category[hot], max(cats))
})

test_that("each cell gets its own threshold", {
  # East runs 10 degrees warmer, and both have the same anomalous month.
  grid <- expand.grid(x = c(-70, -69), y = 43)
  frames <- list()
  for (y in 2000:2011) {
    f <- grid
    f$YEAR <- y
    f$MONTH <- 1L
    f$DAY <- 1L
    f$SST <- ifelse(f$x < -69.5, 5, 15) + 0.1 * ((y * 7) %% 11) +
      ifelse(y == 2011, 20, 0)
    frames[[length(frames) + 1]] <- f
  }
  env <- sf::st_as_sf(do.call(rbind, frames), coords = c("x", "y"), crs = 4326)

  result <- marine_heatwave(env, "SST", min_steps = 1)

  # Both cells flag the same year, despite very different means.
  hot <- env$YEAR == 2011
  expect_true(all(result$mhw_event[hot]))
})

test_that("a short baseline warns that the threshold is just the sample maximum", {
  env <- wave_field(years = 2000:2001, months = 1L)
  expect_warning(marine_heatwave(env, "SST"), "percentile")
})

test_that("the thin-threshold warning counts values, and the thinnest cell", {
  # Twelve years everywhere, but one cell has values in only two of them. Its
  # rows are all there, so a row count would see twelve and stay quiet.
  env <- wave_field()
  xy <- sf::st_coordinates(env)
  env$SST[xy[, 1] == -70 & xy[, 2] == 43 & env$YEAR > 2001] <- NA

  expect_warning(marine_heatwave(env, "SST"), "as few as 2")
})

test_that("only the requested measures are added", {
  env <- wave_field(spike(2011, 7, 30))

  result <- marine_heatwave(env, "SST", measures = c("event", "intensity"))

  expect_true(all(c("mhw_event", "mhw_intensity") %in% names(result)))
  expect_false("mhw_category" %in% names(result))
})

test_that("the prefix can be chosen", {
  env <- wave_field(spike(2011, 7, 30))
  result <- marine_heatwave(env, "SST", prefix = "hot")
  expect_true("hot_event" %in% names(result))
})

test_that("an impossible percentile is rejected", {
  env <- wave_field()
  expect_error(marine_heatwave(env, "SST", percentile = 1), "between 0 and 1")
  expect_error(marine_heatwave(env, "SST", percentile = 0), "between 0 and 1")
})

test_that("a missing covariate is an error", {
  env <- wave_field()
  expect_error(marine_heatwave(env, "NOPE"), "NOPE")
})

test_that("a cold spell's cumulative intensity has the sign of its intensity", {
  # Intensity is a departure below the climatology, so negative; the total of
  # negative departures is negative too (docs/audit.md, item 31).
  env <- wave_field(spike(2011, 3:5, -5))

  result <- marine_heatwave(env, "SST", direction = "cold", min_steps = 3)

  xy <- sf::st_coordinates(env)
  cold <- env$YEAR == 2011 & env$MONTH %in% 3:5 & xy[, 1] == -70 & xy[, 2] == 43
  expect_lt(unique(result$mcs_cumulative[cold]), 0)
  expect_equal(unique(result$mcs_cumulative[cold]),
               sum(result$mcs_intensity[cold]))
})

test_that("category is the event's, from its peak, on every row", {
  # Hobday et al. (2018) categorise an event by its peak intensity. A per-row
  # category gave this event three categories (1, 4, 1), and a bridged ordinary
  # step inside an event a category of its own.
  env <- wave_field(function(y, m) {
    if (y == 2011 && m %in% 3:5) c(13, 14, 12.1)[m - 2] else baseline(y, m)
  })

  result <- marine_heatwave(env, "SST", min_steps = 3)

  xy <- sf::st_coordinates(env)
  cell <- xy[, 1] == -70 & xy[, 2] == 43
  warm <- env$YEAR == 2011 & env$MONTH %in% 3:5 & cell
  expect_true(all(result$mhw_event[warm]))
  expect_length(unique(result$mhw_category[warm]), 1L)

  # The peak, April, decides it, by its own excess over its own margin.
  april <- env$MONTH == 4 & cell
  climatology <- mean(env$SST[april])
  threshold <- stats::quantile(env$SST[april], 0.9, names = FALSE)
  expected <- min(4L, as.integer(floor((14 - climatology) /
                                         (threshold - climatology))))
  expect_equal(unique(result$mhw_category[warm]), expected)
  expect_equal(expected, 4L)
})

test_that("a fixed baseline sets the climatology from those years only", {
  # A warming series: against the whole record the late years are ordinary,
  # against the early years they are warm.
  env <- wave_field(function(y, m) baseline(y, m) + 0.5 * (y - 2000))

  whole <- marine_heatwave(env, "SST", min_steps = 1)
  # Six baseline years per cell-month is thin for a 90th percentile, and the
  # warning counts the baseline, not the record.
  expect_warning(
    fixed <- marine_heatwave(env, "SST", min_steps = 1,
                             baseline = c(2000, 2005)),
    "as few as 6"
  )

  late <- env$YEAR >= 2009
  expect_gt(mean(fixed$mhw_event[late]), mean(whole$mhw_event[late]))
  expect_true(all(fixed$mhw_event[late]))

  # Intensity is measured from the baseline years' mean for that cell-month.
  xy <- sf::st_coordinates(env)
  cell <- xy[, 1] == -70 & xy[, 2] == 43
  row <- which(cell & env$YEAR == 2011 & env$MONTH == 7)
  base <- cell & env$MONTH == 7 & env$YEAR <= 2005
  expect_equal(fixed$mhw_intensity[row], env$SST[row] - mean(env$SST[base]))
})

test_that("an unusable baseline is rejected", {
  env <- wave_field()
  expect_error(marine_heatwave(env, "SST", baseline = 2000), "two years")
  expect_error(marine_heatwave(env, "SST", baseline = c(2005, 2000)), "two years")
  expect_error(marine_heatwave(env, "SST", baseline = c(1950, 1960)),
               "no values")
})
