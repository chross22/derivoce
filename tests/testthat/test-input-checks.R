# Inputs that used to produce a plausible-looking number where there was none:
# duplicated locations within a time step, rows with no time stamp, a grid
# missing a whole column, and points with no coordinate reference system.

# ---- duplicated locations within a step --------------------------------------

two_depths <- function() {
  # Long-format data holding two depth levels: every location appears twice in
  # every time step, with different values.
  env <- make_env(function(lon, lat, year, month) lon + lat + month,
                  months = 1:3)
  deep <- env
  deep$SST <- deep$SST + 100
  rbind(env, deep)
}

test_that("a location repeated within a time step is an error, not a guess", {
  env <- two_depths()

  expect_error(lag_covariate(env, "SST", n = 1, by = "month"),
               "more than once within a time step")
  expect_error(integrate_covariate(env, "SST"), "more than once")
  expect_error(rolling_covariate(env, "SST", n = 2, by = "month"),
               "more than once")
  expect_error(temporal_gradient(env, "SST", by = "month"), "more than once")
  expect_error(horizontal_gradient(env, "SST"), "more than once")
  expect_error(front_frequency(env, "SST"), "more than once")
})

test_that("the duplicate error says what to do about it", {
  expect_error(lag_covariate(two_depths(), "SST", n = 1, by = "month"),
               "one depth level")
})

test_that("the same location in different time steps is not a duplicate", {
  env <- make_env(function(lon, lat, year, month) lon + lat + month,
                  months = 1:3)
  expect_no_error(lag_covariate(env, "SST", n = 1, by = "month"))
})

# ---- rows with no time stamp -------------------------------------------------

undated <- function() {
  # Two extra rows, first, with no month. They repeat dated locations, which
  # must not count as duplicates either: an undated row is in no step.
  env <- make_env(function(lon, lat, year, month) lon + lat + month,
                  months = 1:3)
  extra <- env[1:2, ]
  extra$MONTH <- NA
  rbind(extra, env)
}

test_that("a row with no date gets NA, never its own value", {
  env <- undated()

  # Its own time step used to be matched against itself, so the lag was the
  # value and the temporal gradient exactly zero.
  expect_warning(lagged <- lag_covariate(env, "SST", n = 1, by = "month"),
                 "2 row")
  expect_true(all(is.na(lagged$SST_lag1month[1:2])))

  expect_warning(grad <- temporal_gradient(env, "SST", by = "month"), "2 row")
  expect_true(all(is.na(grad$SST_tgrad[1:2])))

  # The year total used to give an undated row the whole year's sum.
  expect_warning(int <- integrate_covariate(env, "SST"), "2 row")
  expect_true(all(is.na(int$SST_int[1:2])))

  expect_warning(roll <- rolling_covariate(env, "SST", n = 2, by = "month"),
                 "2 row")
  expect_true(all(is.na(roll$SST_mean2month[1:2])))
})

test_that("an undated row does not disturb the dated ones", {
  env <- undated()
  clean <- make_env(function(lon, lat, year, month) lon + lat + month,
                    months = 1:3)
  lagged <- suppressWarnings(lag_covariate(env, "SST", n = 1, by = "month"))
  reference <- lag_covariate(clean, "SST", n = 1, by = "month")
  expect_equal(lagged$SST_lag1month[-(1:2)], reference$SST_lag1month)
})

test_that("undated rows warn once per call, not once per internal step", {
  env <- undated()
  messages <- character()
  withCallingHandlers(
    temporal_gradient(env, "SST", by = "month"),
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_length(grep("time stamp", messages), 1)
})

test_that("a spatial derivation leaves undated rows NA rather than failing", {
  env <- undated()
  # Used to fail with "fewer than two distinct longitudes", because the
  # undated rows formed a step of their own that matched no rows at all.
  expect_warning(result <- horizontal_gradient(env, "SST"), "2 row")
  expect_true(all(is.na(result$SST_grad[1:2])))
  expect_true(any(is.finite(result$SST_grad[-(1:2)])))
})

test_that("an undated step never enters the step table", {
  steps <- derivoce:::time_steps(undated())
  expect_false(anyNA(steps))
  expect_equal(nrow(steps), 3)
})

# ---- a grid missing a whole column -------------------------------------------

test_that("a lattice missing a column or row is still a lattice", {
  env <- make_env(function(lon, lat, year, month) lat * 2)
  coords <- sf::st_coordinates(env)
  gappy <- env[abs(coords[, 1] - -68) > 1e-9 & abs(coords[, 2] - 42.5) > 1e-9, ]

  result <- horizontal_gradient(gappy, "SST")
  # Cells beside the gap have no neighbour across it, so they are NA; cells
  # with both neighbours present carry the true 2 per degree of latitude.
  finite <- result$SST_grad[is.finite(result$SST_grad)]
  expect_gt(length(finite), 0)
  expect_equal(finite, rep(2 / 111.32, length(finite)), tolerance = 1e-6)
})

test_that("a gap that is not a whole number of cells is still rejected", {
  expect_false(derivoce:::is_regular(c(0, 1, 2, 3.5, 4.5)))
  expect_true(derivoce:::is_regular(c(0, 1, 2, 4, 5)))
})

# ---- no coordinate reference system ------------------------------------------

test_that("points with no CRS are refused with a clear message", {
  env <- make_env()
  sf::st_crs(env) <- NA
  expect_error(horizontal_gradient(env, "SST"), "coordinate reference system")
})

test_that("flow and regional functions also refuse a repeated location", {
  env <- two_depths()
  env$UO <- 0.1
  env$VO <- 0
  box <- list(xmin = -70, xmax = -66, ymin = 40, ymax = 45)

  expect_error(eke(env), "more than once")
  expect_error(box_anomaly(env, "SST", box = box), "more than once")
  expect_error(ftle(env, integration_days = 1), "more than once")
  expect_error(residence_time(env, box = box, max_days = 1), "more than once")
})

# ---- units that are assumed --------------------------------------------------

test_that("velocity in cm/s is caught, and m/s passes", {
  env <- make_env(function(lon, lat, year, month) lon + lat)
  env$UO <- 50
  env$VO <- 20

  expect_warning(current_speed(env), "cm/s")
  env$UO <- 0.5
  env$VO <- 0.2
  expect_no_warning(current_speed(env))
})

