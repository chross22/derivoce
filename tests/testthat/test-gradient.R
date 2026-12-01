test_that("a uniform field has zero gradient, and says so", {
  env <- make_env(function(lon, lat, year, month) rep(10, length(lon)))

  # A field with no spatial variation is exactly the degenerate case the
  # warning exists for, so it has to fire here as well as on a climate index.
  expect_warning(result <- horizontal_gradient(env, "SST"),
                 "Spatially uniform")

  expect_true(all(abs(result$SST_grad[interior(env)]) < 1e-9))
})

test_that("gradient magnitude matches an analytic north-south ramp", {
  # 1 degree C per degree of latitude. A degree of latitude is 111.32 km
  # everywhere, so the answer is 1/111.32 degrees C per km at every point,
  # independent of longitude and latitude.
  env <- make_env(function(lon, lat, year, month) lat)

  result <- horizontal_gradient(env, "SST", components = TRUE)
  rows <- interior(env)

  expect_equal(result$SST_grad[rows], rep(1 / 111.32, length(rows)), tolerance = 1e-4)
  # The ramp is purely northward, so the eastward component must vanish.
  expect_true(all(abs(result$SST_grad_x[rows]) < 1e-9))
  expect_equal(result$SST_grad_y[rows], rep(1 / 111.32, length(rows)), tolerance = 1e-4)
})

test_that("an east-west ramp is scaled by the cosine of latitude", {
  # 1 degree C per degree of longitude. Unlike latitude, the distance in a
  # degree of longitude shrinks toward the pole, so the same temperature change
  # is spread over less distance and the gradient is steeper further north.
  # Ignoring that - the easy mistake - would give a constant here.
  env <- make_env(function(lon, lat, year, month) lon)

  result <- horizontal_gradient(env, "SST")
  coords <- sf::st_coordinates(env)
  rows <- interior(env)

  expected <- 1 / (111.32 * cos(coords[rows, 2] * pi / 180))
  expect_equal(result$SST_grad[rows], expected, tolerance = 1e-3)
  # Concretely: the gradient at 44 N is measurably steeper than at 41 N.
  north <- result$SST_grad[rows][which.max(coords[rows, 2])]
  south <- result$SST_grad[rows][which.min(coords[rows, 2])]
  expect_gt(north, south)
})

test_that("the distance unit changes the magnitude by a factor of 1000", {
  env <- make_env(function(lon, lat, year, month) lat)

  per_km <- horizontal_gradient(env, "SST")$SST_grad
  per_m <- horizontal_gradient(env, "SST", per = "m")$SST_grad
  rows <- interior(env)

  expect_equal(per_km[rows], per_m[rows] * 1000, tolerance = 1e-9)
})

test_that("a missing diagonal neighbour does not remove a cell", {
  # Central differences use the four direct neighbours only. A zero weight on
  # the diagonals still let a diagonal NA through the focal sum, which widened
  # the coastal NA band beyond the outer ring (docs/audit.md, item 29).
  env <- make_env(function(lon, lat, year, month) lat)
  xy <- sf::st_coordinates(env)
  land <- xy[, 1] == -69 & xy[, 2] == 42
  env$SST[land] <- NA

  result <- horizontal_gradient(env, "SST")

  diagonal <- abs(xy[, 1] - (-68.5)) < 1e-9 & abs(xy[, 2] - 42.5) < 1e-9
  direct <- abs(xy[, 1] - (-69)) < 1e-9 & abs(xy[, 2] - 42.5) < 1e-9
  expect_equal(result$SST_grad[diagonal], 1 / 111.32, tolerance = 1e-4)
  # A direct neighbour of the gap, and the gap itself, are still NA.
  expect_true(is.na(result$SST_grad[direct]))
  expect_true(is.na(result$SST_grad[land]))
})

test_that("gradients are computed per time step, not across the whole record", {
  # The field is flat within each month but jumps between months. A gradient
  # that pooled time steps would see that jump as spatial structure.
  env <- make_env(function(lon, lat, year, month) rep(month * 10, length(lon)),
                  months = 1:3)

  # Uniform within each step, so the degeneracy warning is expected. It is
  # grouped by time step, which is what lets it fire on a field that does vary
  # between steps.
  expect_warning(result <- horizontal_gradient(env, "SST"), "Spatially uniform")

  expect_true(all(abs(result$SST_grad[interior(env)]) < 1e-9))
  expect_equal(nrow(result), nrow(env))
})

test_that("scattered points are rejected rather than silently interpolated", {
  env <- make_env()
  # Jitter the coordinates so they no longer form a regular lattice.
  scattered <- sf::st_as_sf(
    data.frame(x = runif(50, -70, -66), y = runif(50, 41, 44), SST = runif(50),
               YEAR = 2020, MONTH = 1, DAY = 1),
    coords = c("x", "y"), crs = 4326
  )

  expect_error(horizontal_gradient(scattered, "SST"), "not on a regular")
})

test_that("an unknown covariate lists the available ones", {
  env <- make_env()

  expect_error(horizontal_gradient(env, "NOPE"), "NOPE")
  expect_error(horizontal_gradient(env, "NOPE"), "Available")
})

test_that("vertical gradient is the surface-minus-bottom difference", {
  env <- make_env()
  env$BOTT <- env$SST - 4

  result <- vertical_gradient(env, "SST", "BOTT")

  expect_equal(result$SST_BOTT_vgrad, rep(4, nrow(env)))
})

test_that("vertical gradient can be expressed per metre of depth", {
  env <- make_env()
  env$BOTT <- env$SST - 4
  env$DEPTH <- 200

  result <- vertical_gradient(env, "SST", "BOTT", depth = "DEPTH")

  expect_equal(result$SST_BOTT_vgrad, rep(4 / 200, nrow(env)))
})

test_that("zero or negative depth yields NA rather than Inf", {
  env <- make_env()
  env$BOTT <- env$SST - 4
  env$DEPTH <- c(0, rep(200, nrow(env) - 1))

  result <- vertical_gradient(env, "SST", "BOTT", depth = "DEPTH")

  expect_true(is.na(result$SST_BOTT_vgrad[1]))
  expect_false(any(is.infinite(result$SST_BOTT_vgrad)))
})

test_that("temporal gradient measures change between consecutive steps", {
  # Warms by 2 degrees a month, everywhere.
  env <- make_env(function(lon, lat, year, month) rep(month * 2, length(lon)),
                  months = 1:4)

  result <- temporal_gradient(env, "SST", by = "month")

  # The first step has no predecessor.
  expect_true(all(is.na(result$SST_tgrad[result$MONTH == 1])))
  expect_equal(result$SST_tgrad[result$MONTH == 2], rep(2, sum(result$MONTH == 2)))
  expect_equal(result$SST_tgrad[result$MONTH == 4], rep(2, sum(result$MONTH == 4)))
})

test_that("temporal gradient can be expressed per day", {
  env <- make_env(function(lon, lat, year, month) rep(month * 31, length(lon)),
                  months = 1:2)

  result <- temporal_gradient(env, "SST", per = "day", by = "month")

  # Jan 1 to Feb 1 is 31 days, and the field rose by 31, so 1 per day.
  expect_equal(result$SST_tgrad[result$MONTH == 2], rep(1, sum(result$MONTH == 2)))
})

test_that("a monthly change is scaled to a year by whole months, not days", {
  # Rises by exactly 1 a month. Dividing by actual days over 365.25 made this
  # anything from 11.78 (a 31-day month) to 13.04 (February) per year; between
  # calendar months and years the conversion is exactly 12.
  env <- make_env(function(lon, lat, year, month) rep(month, length(lon)),
                  months = 1:12)
  result <- temporal_gradient(env, "SST", by = "month", per = "year")
  expect_equal(unique(result$SST_tgrad[result$MONTH > 1]), 12)

  env <- make_env(function(lon, lat, year, month) rep(12 * year, length(lon)),
                  years = 2019:2021, months = 2)
  result <- temporal_gradient(env, "SST", by = "year", per = "month")
  expect_equal(unique(result$SST_tgrad[result$YEAR > 2019]), 1)
})
