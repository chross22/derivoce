# The fixtures here are small grids with two time steps. A backward run has no
# record before the first step, and the outer ring has no central difference,
# so most of each result is NA, which ftle() warns about when fewer than half
# the points have a value. That warning is tested in test-lagrangian-domain.R;
# here it is expected and suppressed, so only the values are under test.

test_that("a motionless field has zero FTLE", {
  # Nothing moves, so nothing separates and the strain tensor is the identity.
  env <- make_flow(function(lon, lat) cbind(rep(0, length(lon)), rep(0, length(lon))))

  result <- suppressWarnings(ftle(env, integration_days = 5, step_hours = 12))
  values <- result$backward_ftle[!is.na(result$backward_ftle)]

  expect_gt(length(values), 0)
  expect_true(all(values < 1e-10))
})

test_that("a constant m/s flow gives a small but real FTLE from meridian convergence", {
  # A constant eastward speed in m/s is NOT a uniform flow in lon/lat: meridians
  # converge toward the pole, so a parcel at 43N sweeps through more longitude
  # per second than one at 42N. That differential is genuine shear, and the
  # resulting small non-zero FTLE is the correct answer, not numerical noise.
  # Across 42-43N the spread is cos(42)/cos(43) - 1, about 1.6%.
  env <- make_flow(function(lon, lat) cbind(rep(0.1, length(lon)), rep(0, length(lon))))

  result <- suppressWarnings(ftle(env, integration_days = 5, step_hours = 12))
  values <- result$backward_ftle[!is.na(result$backward_ftle)]

  expect_true(all(values > 0))
  # Small: orders of magnitude below the strain rates of real ocean fronts,
  # which run 0.01-0.1 per day.
  expect_true(all(values < 1e-3))
})

test_that("a saddle flow recovers its analytic exponent", {
  # A pure strain field u = a*x, v = -a*y separates neighbouring particles at
  # exactly rate `a` along one axis, so the FTLE must equal `a` regardless of
  # integration time. This is the sharpest available check: it pins the
  # numerical value, not just its sign or ordering.
  rate_per_day <- 0.05
  metres_per_degree <- 111320
  centre_lon <- -69
  centre_lat <- 42.5
  cos_ref <- cos(centre_lat * pi / 180)

  # Convert the strain rate from per-day to the m/s field it implies.
  env <- make_flow(function(lon, lat) {
    x <- (lon - centre_lon) * metres_per_degree * cos_ref
    y <- (lat - centre_lat) * metres_per_degree
    cbind(rate_per_day * x / 86400, -rate_per_day * y / 86400)
  })

  result <- suppressWarnings(ftle(env, integration_days = 10, step_hours = 6))
  values <- result$backward_ftle[!is.na(result$backward_ftle)]

  expect_equal(median(values), rate_per_day, tolerance = 0.02)
})

test_that("forward and backward integration both detect a symmetric saddle", {
  # A steady saddle is time-reversible, so its attracting and repelling
  # structures are mirror images and the two directions give the same
  # magnitude. On an unsteady field they would differ.
  rate_per_day <- 0.05
  metres_per_degree <- 111320
  cos_ref <- cos(42.5 * pi / 180)

  env <- make_flow(function(lon, lat) {
    x <- (lon + 69) * metres_per_degree * cos_ref
    y <- (lat - 42.5) * metres_per_degree
    cbind(rate_per_day * x / 86400, -rate_per_day * y / 86400)
  })

  backward <- suppressWarnings(ftle(env, integration_days = 10, direction = "backward"))
  forward <- suppressWarnings(ftle(env, integration_days = 10, direction = "forward"))

  expect_true("backward_ftle" %in% names(backward))
  expect_true("forward_ftle" %in% names(forward))
  expect_equal(median(backward$backward_ftle, na.rm = TRUE),
               median(forward$forward_ftle, na.rm = TRUE),
               tolerance = 0.05)
})

test_that("direction is recorded in the default column name", {
  env <- make_flow(function(lon, lat) cbind(rep(0.05, length(lon)), rep(0, length(lon))))

  suppressWarnings({
    expect_true("backward_ftle" %in% names(ftle(env, integration_days = 2)))
    expect_true("forward_ftle" %in%
                  names(ftle(env, integration_days = 2, direction = "forward")))
    expect_true("lcs" %in% names(ftle(env, integration_days = 2, name = "lcs")))
  })
})

test_that("a stronger strain field gives a larger exponent", {
  metres_per_degree <- 111320
  cos_ref <- cos(42.5 * pi / 180)

  saddle <- function(rate) {
    make_flow(function(lon, lat) {
      x <- (lon + 69) * metres_per_degree * cos_ref
      y <- (lat - 42.5) * metres_per_degree
      cbind(rate * x / 86400, -rate * y / 86400)
    })
  }

  weak <- suppressWarnings(ftle(saddle(0.02), integration_days = 10))
  strong <- suppressWarnings(ftle(saddle(0.08), integration_days = 10))

  expect_lt(median(weak$backward_ftle, na.rm = TRUE),
            median(strong$backward_ftle, na.rm = TRUE))
})

test_that("grid boundary cells are NA", {
  env <- make_flow(function(lon, lat) cbind(rep(0.1, length(lon)), rep(0, length(lon))))

  result <- suppressWarnings(ftle(env, integration_days = 2))
  coords <- sf::st_coordinates(result)
  on_edge <- coords[, 1] == min(coords[, 1]) | coords[, 1] == max(coords[, 1]) |
    coords[, 2] == min(coords[, 2]) | coords[, 2] == max(coords[, 2])

  # Central differences have no interior at the edge, so those cells cannot
  # have a value.
  expect_true(all(is.na(result$backward_ftle[on_edge])))
  expect_false(all(is.na(result$backward_ftle[!on_edge])))
})

test_that("invalid integration settings are rejected", {
  env <- make_flow(function(lon, lat) cbind(rep(0.1, length(lon)), rep(0, length(lon))))

  # Direction is an argument, so a negative duration is a mistake rather than a
  # second way of saying "backward".
  expect_error(ftle(env, integration_days = -5), "must be positive")
  expect_error(ftle(env, integration_days = 5, step_hours = 0), "must be positive")
  expect_error(ftle(env, integration_days = 1, step_hours = 48),
               "no longer than the integration window")
})

test_that("missing velocity columns are reported", {
  env <- make_flow(function(lon, lat) cbind(rep(0.1, length(lon)), rep(0, length(lon))))

  expect_error(ftle(env, u = "missing_u"), "missing_u")
  expect_error(ftle(env, u = "missing_u"), "Available")
})

test_that("a grid too small to differentiate is rejected", {
  env <- make_flow(function(lon, lat) cbind(rep(0.1, length(lon)), rep(0, length(lon))),
                   lon = c(-70, -69.9), lat = c(42, 42.1))

  expect_error(ftle(env, integration_days = 2), "at least three points")
})

# Land. A masked product marks land as NA velocity, and terra's bilinear
# extraction quietly interpolates from whichever of the four neighbours are not
# NA, so without a guard a particle reads water velocity at the centre of a land
# cell and sails through it. The wall here is one cell wide: the narrowest land
# there is, and the one the old behaviour crossed.
wall_flow <- function(months = 1:2) {
  make_flow(function(lon, lat) {
    u <- rep(0.2, length(lon))
    u[abs(lon - -69) < 1e-9] <- NA
    cbind(u, ifelse(is.na(u), NA, 0))
  }, lon = seq(-70, -68, by = 0.05), lat = seq(42, 43, by = 0.05), months = months)
}

test_that("a land cell has no velocity, even at its centre", {
  env <- wall_flow()
  field <- rasterize_step(env[env$MONTH == 1, ], c("UO", "VO"))

  on_land <- sample_velocity(cbind(-69, 42.5), 0, list(field), 0)
  beside_land <- sample_velocity(cbind(-69.02, 42.5), 0, list(field), 0)
  open_water <- sample_velocity(cbind(-69.5, 42.5), 0, list(field), 0)

  expect_true(all(is.na(on_land)))
  # Between a water centre and a land centre, some of the interpolation weight
  # is on land, so the velocity there is not known either.
  expect_true(all(is.na(beside_land)))
  expect_equal(unname(open_water[1, ]), c(0.2, 0))
})

test_that("particles do not cross a one-cell land wall", {
  env <- wall_flow()
  field <- rasterize_step(env[env$MONTH == 1, ], c("UO", "VO"))

  # 0.2 m/s for 3 days is about 70 km, so every seed west of the wall would be
  # carried past it, and through it, if land were water.
  seeds <- cbind(seq(-69.6, -69.1, by = 0.1), 42.5)
  final <- advect(seeds, start_time = 0, duration = 3, step_days = 0.25,
                  velocity = list(field, field), times = c(0, 31))

  crossed <- !is.na(final[, 1]) & final[, 1] > -69
  expect_false(any(crossed))
  expect_true(all(is.na(final[, 1])))
})

test_that("FTLE upstream of a land wall is NA, not a value from across it", {
  env <- wall_flow()
  result <- suppressWarnings(ftle(env, integration_days = 3, step_hours = 6,
                                  direction = "forward"))

  coords <- sf::st_coordinates(result)
  # Seeds whose 3-day forward path (about 52 km, 0.63 degrees of longitude
  # here) reaches the wall.
  upstream <- coords[, 1] > -69.6 & coords[, 1] < -69
  expect_true(any(upstream & result$MONTH == 1))
  expect_true(all(is.na(result$forward_ftle[upstream])))
})

test_that("positions outside the hull of cell centres have no velocity", {
  # The raster extends half a cell beyond the outermost centres. Bilinear
  # sampling there extrapolates from one row of cells, which is not data.
  env <- make_flow(function(lon, lat) cbind(rep(0.1, length(lon)), rep(0, length(lon))))
  field <- rasterize_step(env[env$MONTH == 1, ], c("UO", "VO"))

  outside <- sample_velocity(rbind(c(-70.02, 42.5), c(-69.5, 43.02)), 0,
                             list(field), 0)
  edge <- sample_velocity(rbind(c(-70, 42.5), c(-69.5, 43)), 0, list(field), 0)

  expect_true(all(is.na(outside)))
  expect_false(anyNA(edge))
})

test_that("a single time step is no flow over any window, and says so", {
  # One field has no time extent, so following a particle for any length of
  # time would hold it steady: the frozen-flow answer the record cannot give.
  env <- make_flow(function(lon, lat) cbind(rep(0.01, length(lon)), rep(0, length(lon))),
                   months = 1)
  field <- rasterize_step(env, c("UO", "VO"))

  expect_true(all(is.na(sample_velocity(cbind(-69, 42.5), 1, list(field), 0))))
  expect_false(anyNA(sample_velocity(cbind(-69, 42.5), 0, list(field), 0)))

  message <- tryCatch(ftle(env, integration_days = 2), warning = conditionMessage)
  expect_match(message, "no values at all")
  expect_match(message, "single time step")

  result <- suppressWarnings(ftle(env, integration_days = 2))
  expect_true(all(is.na(result$backward_ftle)))
})

test_that("running past the record is not reported as leaving the field", {
  # Still water: nothing leaves the box, but a 40-day window does not fit
  # inside a 31-day record from any step.
  env <- make_flow(function(lon, lat) cbind(rep(0, length(lon)), rep(0, length(lon))),
                   months = 1:2)

  message <- tryCatch(ftle(env, integration_days = 40, step_hours = 24),
                      warning = conditionMessage)
  expect_match(message, " 0 of [0-9]+ particles left the velocity field")
  expect_match(message, "[0-9]+ ran past the (start|end) of the record")
})
