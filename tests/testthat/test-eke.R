make_velocity <- function(u_fun, v_fun = function(lon, lat, month) 0,
                          months = 1:6) {
  lon <- seq(-70, -69, by = 0.25)
  lat <- seq(42, 43, by = 0.25)
  frames <- list()
  for (m in months) {
    grid <- expand.grid(x = lon, y = lat)
    grid$UO <- u_fun(grid$x, grid$y, m)
    grid$VO <- v_fun(grid$x, grid$y, m)
    grid$YEAR <- 2020
    grid$MONTH <- m
    grid$DAY <- 1L
    frames[[length(frames) + 1]] <- grid
  }
  sf::st_as_sf(do.call(rbind, frames), coords = c("x", "y"), crs = 4326)
}

test_that("current_speed is the magnitude of the velocity vector", {
  env <- make_velocity(function(lon, lat, month) rep(3, length(lon)),
                       function(lon, lat, month) rep(4, length(lon)))

  result <- current_speed(env)

  expect_equal(result$speed, rep(5, nrow(env)))
})

test_that("a steady current has zero eddy kinetic energy", {
  # Strong but unvarying: high total kinetic energy, no eddy energy. A version
  # that forgot to subtract the mean would report 0.5 * 0.5^2 here.
  env <- make_velocity(function(lon, lat, month) rep(0.5, length(lon)))

  result <- eke(env)

  expect_true(all(abs(result$EKE) < 1e-12))
})

test_that("EKE matches the analytic value for a known fluctuation", {
  # Alternates +0.2 and -0.2 about a mean of zero, so every anomaly is 0.2 and
  # EKE is 0.5 * 0.2^2 = 0.02 everywhere.
  env <- make_velocity(function(lon, lat, month) {
    rep(ifelse(month %% 2 == 0, 0.2, -0.2), length(lon))
  })

  result <- eke(env)

  expect_equal(result$EKE, rep(0.02, nrow(env)))
})

test_that("EKE uses both velocity components", {
  env <- make_velocity(
    function(lon, lat, month) rep(ifelse(month %% 2 == 0, 0.3, -0.3), length(lon)),
    function(lon, lat, month) rep(ifelse(month %% 2 == 0, 0.4, -0.4), length(lon))
  )

  result <- eke(env)

  # 0.5 * (0.3^2 + 0.4^2)
  expect_equal(result$EKE, rep(0.125, nrow(env)))
})

test_that("the mean is removed per location, not globally", {
  # Half the domain flows east, half flows west, both steadily. A single
  # domain-wide mean would leave a large spurious anomaly everywhere; a
  # per-location mean correctly gives zero.
  env <- make_velocity(function(lon, lat, month) ifelse(lon > -69.5, 0.5, -0.5))

  result <- eke(env)

  expect_true(all(abs(result$EKE) < 1e-12))
})

test_that("climatology removes a repeating seasonal cycle that record does not", {
  # A pure seasonal cycle, identical every year. Against the record mean it
  # registers as energetic; against a per-month climatology it vanishes, which
  # is the entire distinction between the two references.
  env <- make_velocity(function(lon, lat, month) rep(sin(month / 12 * 2 * pi), length(lon)),
                       months = 1:12)
  env2 <- env
  env2$YEAR <- 2021
  both <- rbind(env, env2)

  against_record <- eke(both)
  against_climatology <- eke(both, reference = "climatology")

  expect_gt(mean(against_record$EKE), 0.1)
  expect_true(all(abs(against_climatology$EKE) < 1e-12))
})

test_that("a rolling reference keeps only variability faster than its window", {
  # A slow linear drift with no fast fluctuation. A short rolling mean tracks
  # the drift and removes it; the record mean cannot, and reports the drift as
  # eddy energy.
  env <- make_velocity(function(lon, lat, month) rep(month * 0.1, length(lon)),
                       months = 1:12)

  against_record <- eke(env)
  against_rolling <- eke(env, reference = 3)

  expect_gt(mean(against_record$EKE), mean(against_rolling$EKE))
})

test_that("a rolling reference warns when the record has gaps", {
  # The window counts positions in the record, so across a gap three steps
  # span more time than three steps elsewhere: here March, July and August.
  gappy <- make_velocity(function(lon, lat, month) rep(month * 0.1, length(lon)),
                         months = c(1:3, 7:9))
  expect_warning(eke(gappy, reference = 3), "irregular")

  # A month apart is regular, though months differ in length.
  monthly <- make_velocity(function(lon, lat, month) rep(month * 0.1, length(lon)),
                           months = 1:12)
  expect_no_warning(eke(monthly, reference = 3))

  # The record and climatology means do not count positions, so do not care.
  # (Two years for the climatology: one would warn for a different reason, a
  # single value per cell-month.)
  expect_no_warning(eke(gappy))
  two_years <- rbind(gappy, transform(gappy, YEAR = 2021))
  expect_no_warning(eke(two_years, reference = "climatology"))
})

test_that("a reference built from one value warns that EKE is exactly zero", {
  # One value per cell-month: the climatology is that value, the anomaly zero,
  # and EKE zero however energetic the flow was (docs/audit.md, item 19).
  one_year <- make_velocity(function(lon, lat, month) {
    rep(ifelse(month %% 2 == 0, 0.5, -0.5), length(lon))
  })
  expect_warning(out <- eke(one_year, reference = "climatology"),
                 "single value")
  expect_true(all(out$EKE == 0))

  # One time step per cell under the record mean.
  one_step <- make_velocity(function(lon, lat, month) rep(0.5, length(lon)),
                            months = 1)
  expect_warning(eke(one_step), "single value")

  # Enough history is quiet.
  expect_no_warning(eke(one_year))
})

test_that("a rolling window holding only the current step is NA, not zero", {
  # A two-step window at the first step has nothing before it, so the mean is
  # the value itself. That zero is not a measurement.
  env <- make_velocity(function(lon, lat, month) {
    rep(ifelse(month %% 2 == 0, 0.5, -0.5), length(lon))
  })

  out <- eke(env, reference = 2)

  expect_true(all(is.na(out$EKE[out$MONTH == 1])))
  expect_true(all(out$EKE[out$MONTH > 1] > 0))
})

test_that("a daily record missing a day is irregular", {
  days <- c(1:5, 7:10)
  frames <- lapply(days, function(d) {
    grid <- expand.grid(x = seq(-70, -69, by = 0.5), y = seq(42, 43, by = 0.5))
    grid$UO <- d * 0.01
    grid$VO <- 0
    grid$YEAR <- 2020
    grid$MONTH <- 1
    grid$DAY <- d
    grid
  })
  env <- sf::st_as_sf(do.call(rbind, frames), coords = c("x", "y"), crs = 4326)

  expect_warning(eke(env, reference = 3), "irregular")
  expect_no_warning(eke(env[env$DAY <= 5, ], reference = 3))
})

test_that("invalid references are rejected", {
  env <- make_velocity(function(lon, lat, month) rep(0.1, length(lon)))

  expect_error(eke(env, reference = 1), "at least 2")
  expect_error(eke(env, reference = "seasonal"),
               "must be \"record\", \"climatology\", or a positive integer")
})

test_that("missing velocity columns are reported", {
  env <- make_velocity(function(lon, lat, month) rep(0.1, length(lon)))

  expect_error(eke(env, u = "nope"), "nope")
  expect_error(current_speed(env, v = "nope"), "Available")
})
