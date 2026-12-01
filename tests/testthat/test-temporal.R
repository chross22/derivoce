test_that("lag_covariate returns the previous step's value at the same location", {
  env <- make_env(function(lon, lat, year, month) rep(month * 10, length(lon)),
                  months = 1:4)

  result <- lag_covariate(env, "SST", by = "month")

  expect_true("SST_lag1month" %in% names(result))
  expect_true(all(is.na(result$SST_lag1month[result$MONTH == 1])))
  expect_equal(result$SST_lag1month[result$MONTH == 2], rep(10, sum(result$MONTH == 2)))
  expect_equal(result$SST_lag1month[result$MONTH == 4], rep(30, sum(result$MONTH == 4)))
})

test_that("lags of more than one step look further back", {
  env <- make_env(function(lon, lat, year, month) rep(month * 10, length(lon)),
                  months = 1:4)

  result <- lag_covariate(env, "SST", n = 2, by = "month")

  expect_true("SST_lag2month" %in% names(result))
  expect_true(all(is.na(result$SST_lag2month[result$MONTH %in% 1:2])))
  expect_equal(result$SST_lag2month[result$MONTH == 4], rep(20, sum(result$MONTH == 4)))
})

test_that("lagged values follow location, not row order", {
  # A spatially varying field, so a lag that matched by position rather than by
  # coordinate would return the wrong cell's value.
  env <- make_env(function(lon, lat, year, month) lon * 100 + lat + month,
                  months = 1:2)

  # Shuffle the second month's rows.
  second <- which(env$MONTH == 2)
  env[second, ] <- env[sample(second), ]

  result <- lag_covariate(env, "SST", by = "month")
  rows <- which(result$MONTH == 2)

  # Each February value is exactly 1 more than its own January value.
  expect_equal(result$SST[rows] - result$SST_lag1month[rows], rep(1, length(rows)))
})

test_that("lag_covariate rejects a lag below one", {
  expect_error(lag_covariate(make_env(), "SST", n = 0, by = "month"), "at least 1")
})

test_that("integrate_covariate accumulates from the start of each year", {
  # 1 in January, 2 in February, 3 in March. The running total is 1, 3, 6, and
  # resets when the next year starts.
  env <- make_env(function(lon, lat, year, month) rep(month, length(lon)),
                  years = c(2020, 2021), months = 1:3)

  result <- integrate_covariate(env, "SST")

  expect_equal(result$SST_int[result$YEAR == 2020 & result$MONTH == 1][1], 1)
  expect_equal(result$SST_int[result$YEAR == 2020 & result$MONTH == 3][1], 6)
  # The reset is the point of window = "year": 2021 starts over rather than
  # continuing from 6.
  expect_equal(result$SST_int[result$YEAR == 2021 & result$MONTH == 1][1], 1)
  expect_equal(result$SST_int[result$YEAR == 2021 & result$MONTH == 3][1], 6)
})

test_that("a numeric window gives a rolling total that does not reset", {
  env <- make_env(function(lon, lat, year, month) rep(month, length(lon)),
                  years = c(2020, 2021), months = 1:3)

  result <- integrate_covariate(env, "SST", window = 2)

  # Trailing two steps: Feb 2020 is 1 + 2.
  expect_equal(result$SST_int[result$YEAR == 2020 & result$MONTH == 2][1], 3)
  # Jan 2021 sums across the year boundary: Mar 2020 (3) + Jan 2021 (1).
  expect_equal(result$SST_int[result$YEAR == 2021 & result$MONTH == 1][1], 4)
})

test_that("window = all accumulates over the whole record", {
  env <- make_env(function(lon, lat, year, month) rep(month, length(lon)),
                  years = c(2020, 2021), months = 1:3)

  result <- integrate_covariate(env, "SST", window = "all")

  # 1+2+3 in 2020, then 1+2+3 again in 2021, never resetting.
  expect_equal(result$SST_int[result$YEAR == 2021 & result$MONTH == 3][1], 12)
})

test_that("integrate_covariate rejects an unusable window", {
  env <- make_env()

  expect_error(integrate_covariate(env, "SST", window = 0), "at least 1")
  # A fractional window used to give fractional step indices and a total over
  # a number of steps nobody asked for.
  expect_error(integrate_covariate(env, "SST", window = 2.5), "whole number")
  expect_error(integrate_covariate(env, "SST", window = c(2, 3)), "whole number")
  expect_error(integrate_covariate(env, "SST", window = "decade"),
               "must be \"year\", \"all\", or a positive integer")
})

test_that("a location absent from every contributing step is NA, not zero", {
  env <- make_env(function(lon, lat, year, month) rep(month, length(lon)),
                  months = 1:2)
  env$SST[env$MONTH == 1] <- NA
  env$SST[env$MONTH == 2] <- NA

  result <- integrate_covariate(env, "SST")

  # Summing nothing must not look like a genuine total of zero.
  expect_true(all(is.na(result$SST_int)))
})

test_that("a location missing part of its window is NA, not a partial sum", {
  # One cell has no value January to May. Adding what is left gave 6 in June
  # against 21 elsewhere, a total that looks like a poor year rather than a
  # gap (docs/audit.md, item 15).
  env <- make_env(function(lon, lat, year, month) rep(month, length(lon)),
                  months = 1:6)
  xy <- sf::st_coordinates(env)
  gapped <- xy[, 1] == -70 & xy[, 2] == 41
  env$SST[gapped & env$MONTH <= 5] <- NA

  result <- integrate_covariate(env, "SST")

  expect_true(all(is.na(result$SST_int[gapped])))
  expect_equal(unique(result$SST_int[!gapped & env$MONTH == 6]), 21)
})

test_that("min_coverage lets a partly covered window through, scaled up", {
  # With half the window allowed missing, the total is the mean of what is
  # there times the length of the window, so it is not biased low by the gap.
  env <- make_env(function(lon, lat, year, month) rep(month, length(lon)),
                  months = 1:4)
  xy <- sf::st_coordinates(env)
  gapped <- xy[, 1] == -70 & xy[, 2] == 41
  env$SST[gapped & env$MONTH == 2] <- NA

  result <- integrate_covariate(env, "SST", min_coverage = 0.5)

  at <- function(m) result$SST_int[gapped & env$MONTH == m]
  # March: Jan and Mar present (1 + 3), two of three steps, scaled to three.
  expect_equal(at(3), (1 + 3) / 2 * 3)
  expect_equal(at(4), (1 + 3 + 4) / 3 * 4)
  # Complete windows are unchanged.
  expect_equal(unique(result$SST_int[!gapped & env$MONTH == 4]), 1 + 2 + 3 + 4)

  expect_error(integrate_covariate(env, "SST", min_coverage = 0), "min_coverage")
  expect_error(integrate_covariate(env, "SST", min_coverage = 1.5),
               "min_coverage")
})
