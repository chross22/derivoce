test_that("cells on a front are at zero distance and others increase away from it", {
  # A step change in temperature at -69: a sharp north-south front down the
  # middle of the domain.
  env <- make_env(function(lon, lat, year, month) ifelse(lon > -69, 15, 10),
                  lon = seq(-70, -68, by = 0.1))

  result <- distance_to_front(env, "SST", quantile = 0.9)
  coords <- sf::st_coordinates(result)
  keep <- !is.na(result$SST_front_dist)
  found <- data.frame(lon = coords[keep, 1], distance = result$SST_front_dist[keep])

  expect_equal(min(found$distance), 0)

  # Distance must fall off monotonically with longitude as the front at -69 is
  # approached from the west.
  by_longitude <- aggregate(distance ~ lon, found, mean)
  by_longitude <- by_longitude[by_longitude$lon <= -69, ]
  by_longitude <- by_longitude[order(by_longitude$lon), ]
  expect_true(all(diff(by_longitude$distance) < 0))
})

test_that("distances are in kilometres by default and metres on request", {
  env <- make_env(function(lon, lat, year, month) ifelse(lon > -69, 15, 10),
                  lon = seq(-70, -68, by = 0.1))

  in_km <- distance_to_front(env, "SST")$SST_front_dist
  in_m <- distance_to_front(env, "SST", per = "m")$SST_front_dist

  # Same geometry, different unit. Compared as a ratio on the non-zero cells,
  # since 0 / 0 is not informative.
  nonzero <- which(!is.na(in_km) & in_km > 0)
  expect_equal(in_m[nonzero] / in_km[nonzero], rep(1000, length(nonzero)),
               tolerance = 1e-6)
})

test_that("an absolute threshold overrides the quantile", {
  # A ramp steepening toward the east, so the gradient varies continuously and
  # lowering the threshold genuinely admits more cells as frontal. A step field
  # would not test this: its gradient is zero everywhere except at the step, so
  # no threshold below that peak changes the answer.
  env <- make_env(function(lon, lat, year, month) (lon + 70)^2,
                  lon = seq(-70, -68, by = 0.1))

  strict <- distance_to_front(env, "SST", threshold = 0.03)
  permissive <- distance_to_front(env, "SST", threshold = 0.005)

  # More cells qualify as frontal, so nothing is further from one.
  expect_lt(mean(permissive$SST_front_dist, na.rm = TRUE),
            mean(strict$SST_front_dist, na.rm = TRUE))
})

test_that("a threshold above every gradient leaves no front to measure from", {
  env <- make_env(function(lon, lat, year, month) ifelse(lon > -69, 15, 10),
                  lon = seq(-70, -68, by = 0.1))

  result <- distance_to_front(env, "SST", threshold = 1e6)

  expect_true(all(is.na(result$SST_front_dist)))
})

test_that("record scope keeps one physical threshold across time steps", {
  # January has a sharp front; February is nearly flat. Under "record" the same
  # cutoff applies to both, so February - having no comparably sharp gradient -
  # correctly reports no front rather than inventing one.
  env <- make_env(
    function(lon, lat, year, month) {
      if (month == 1) ifelse(lon > -69, 15, 10) else 10 + (lon + 70) * 0.01
    },
    lon = seq(-70, -68, by = 0.1), months = 1:2
  )

  by_record <- distance_to_front(env, "SST", quantile = 0.95, scope = "record")
  february <- by_record$SST_front_dist[by_record$MONTH == 2]
  expect_true(all(is.na(february)))

  # Under "step" each month is thresholded against itself. February's field is
  # a plain ramp, whose steepest cells are barely steeper than its median, so
  # by default it has no front even so; with the contrast floor removed, its
  # own quantile finds some.
  by_step <- suppressWarnings(
    distance_to_front(env, "SST", quantile = 0.95, scope = "step"))
  expect_true(all(is.na(by_step$SST_front_dist[by_step$MONTH == 2])))
  unfloored <- distance_to_front(env, "SST", quantile = 0.95, scope = "step",
                                 min_gradient = 0)
  expect_false(all(is.na(unfloored$SST_front_dist[unfloored$MONTH == 2])))
})

# A smooth ramp, 2 per degree of longitude and 3 per degree of latitude. Its
# gradient in physical units varies only through cos(latitude), about 2% across
# the grid, so it has no front anywhere. The old quantile rule still called the
# steepest tenth of it frontal.
ramp_env <- function(months = 1) {
  make_env(function(lon, lat, year, month) 3 * lat + 2 * lon,
           lon = seq(-70, -66, by = 0.1), lat = seq(41, 44, by = 0.1),
           months = months)
}

test_that("a field without gradient contrast has no fronts by default", {
  env <- ramp_env()

  expect_warning(result <- distance_to_front(env, "SST"), "no gradient stands out")
  expect_true(all(is.na(result$SST_front_dist)))
})

test_that("min_gradient = 0 restores the plain quantile rule", {
  env <- ramp_env()

  expect_no_warning(result <- distance_to_front(env, "SST", min_gradient = 0))
  frontal <- mean(result$SST_front_dist == 0, na.rm = TRUE)
  expect_gt(frontal, 0.05)
  expect_lt(frontal, 0.15)
})

test_that("an absolute min_gradient removes fronts weaker than it", {
  # The step front is 5 units over 0.1 degrees, far steeper than 1 per km; a
  # floor of 1e3 per km is steeper than anything in the field.
  env <- make_env(function(lon, lat, year, month) ifelse(lon > -69, 15, 10),
                  lon = seq(-70, -68, by = 0.1))

  kept <- distance_to_front(env, "SST", min_gradient = 0.01)
  expect_equal(min(kept$SST_front_dist, na.rm = TRUE), 0)

  removed <- distance_to_front(env, "SST", min_gradient = 1e3)
  expect_true(all(is.na(removed$SST_front_dist)))

  # It also floors an explicit threshold.
  floored <- distance_to_front(env, "SST", threshold = 0.01, min_gradient = 1e3)
  expect_true(all(is.na(floored$SST_front_dist)))
})

test_that("a real front is unaffected by the default contrast floor", {
  env <- make_env(function(lon, lat, year, month) ifelse(lon > -69, 15, 10),
                  lon = seq(-70, -68, by = 0.1))

  expect_equal(distance_to_front(env, "SST")$SST_front_dist,
               distance_to_front(env, "SST", min_gradient = 0)$SST_front_dist)
})

test_that("min_gradient is validated", {
  env <- ramp_env()

  expect_error(distance_to_front(env, "SST", min_gradient = -1), "min_gradient")
  expect_error(distance_to_front(env, "SST", min_gradient = c(1, 2)), "min_gradient")
})

test_that("a time step with no front is NA rather than zero", {
  # A completely uniform field has no gradient anywhere. Reporting 0 would say
  # "you are standing on a front", which is the opposite of the truth.
  env <- make_env(function(lon, lat, year, month) rep(10, length(lon)))

  expect_warning(result <- distance_to_front(env, "SST", threshold = 0.001),
                 "Spatially uniform")

  expect_true(all(is.na(result$SST_front_dist)))
})

test_that("the gradient helper column is not left behind", {
  env <- make_env(function(lon, lat, year, month) ifelse(lon > -69, 15, 10),
                  lon = seq(-70, -68, by = 0.1))

  result <- distance_to_front(env, "SST")

  expect_false(any(grepl("__front_grad", names(result))))
  expect_setequal(setdiff(names(result), names(env)), "SST_front_dist")
})

test_that("invalid thresholds are rejected", {
  env <- make_env()

  expect_error(distance_to_front(env, "SST", threshold = -1), "must be positive")
  expect_error(distance_to_front(env, "SST", quantile = 0), "between 0 and 1")
  expect_error(distance_to_front(env, "SST", quantile = 1), "between 0 and 1")
  expect_error(distance_to_front(env, "NOPE"), "Available")
})

test_that("distance to a contour is zero on it and grows away from it", {
  # Depth increasing linearly offshore, so the 100 m isobath is a straight line.
  env <- make_env(function(lon, lat, year, month) (lon + 70) * 100,
                  lon = seq(-70, -68, by = 0.1), var = "DEPTH")

  result <- distance_to_contour(env, "DEPTH", levels = 100)
  keep <- !is.na(result$DEPTH_dist_100)
  coords <- sf::st_coordinates(result)

  expect_true("DEPTH_dist_100" %in% names(result))
  expect_equal(min(result$DEPTH_dist_100, na.rm = TRUE), 0)

  # Depth = 100 at lon = -69, so distance must grow with separation from there.
  found <- data.frame(lon = coords[keep, 1], distance = result$DEPTH_dist_100[keep])
  by_longitude <- aggregate(distance ~ lon, found, mean)
  west <- by_longitude$distance[by_longitude$lon == min(by_longitude$lon)]
  middle <- by_longitude$distance[which.min(abs(by_longitude$lon + 69))]
  expect_gt(west, middle)
})

test_that("several isobaths produce one column each", {
  env <- make_env(function(lon, lat, year, month) (lon + 70) * 100,
                  lon = seq(-70, -68, by = 0.1), var = "DEPTH")

  result <- distance_to_isobath(env, levels = c(50, 100, 150))

  expect_true(all(c("isobath_dist_50", "isobath_dist_100", "isobath_dist_150")
                  %in% names(result)))
  # Each isobath sits somewhere different, so the distance fields differ.
  expect_false(isTRUE(all.equal(result$isobath_dist_50, result$isobath_dist_150)))
})

test_that("a level outside the covariate's range has no location", {
  env <- make_env(function(lon, lat, year, month) (lon + 70) * 100,
                  lon = seq(-70, -68, by = 0.1), var = "DEPTH")

  # Depth spans 0-200 m here, so there is no 5000 m isobath to measure to.
  result <- distance_to_isobath(env, levels = 5000)

  expect_true(all(is.na(result$isobath_dist_5000)))
})

test_that("the contour is found even when no cell sits exactly on it", {
  # Depth steps 0, 100, 200 with nothing at 150, so an exact-match test would
  # find no contour at all.
  env <- make_env(function(lon, lat, year, month) round((lon + 70) * 100, -2),
                  lon = seq(-70, -68, by = 0.1), var = "DEPTH")

  result <- distance_to_isobath(env, levels = 150)

  expect_false(all(is.na(result$isobath_dist_150)))
  # The 150 m contour runs midway between the 100 m and 200 m centres, so the
  # nearest cell is half a cell (0.05 degrees of longitude) from it: about 4 km
  # at these latitudes, not 0. The cell-marking method this replaced put whole
  # cells on the contour and reported 0 here.
  nearest <- min(result$isobath_dist_150, na.rm = TRUE)
  expect_equal(nearest, 0.05 * 111.2 * cos(44 * pi / 180), tolerance = 0.01)
})

# Great-circle distance from a point to a meridian, in km. The contour of a
# field equal to longitude is a meridian, so this is the exact answer.
distance_to_meridian <- function(lon, lat, meridian) {
  6371.0088 * asin(abs(sin((lon - meridian) * pi / 180)) * cos(lat * pi / 180))
}

test_that("distance is to the interpolated contour line, not to a cell", {
  # SST = longitude on a 0.5 degree grid: the -67.75 contour is the meridian
  # midway between two columns of centres. Marking whole cells either side of
  # the crossing as contour put it up to half a cell too close: about 41 km
  # rather than 61.5 km at -68.5, 42.5N.
  env <- make_env(function(lon, lat, year, month) lon)

  result <- distance_to_contour(env, "SST", levels = -67.75)
  coords <- sf::st_coordinates(result)
  expected <- distance_to_meridian(coords[, 1], coords[, 2], -67.75)

  # Interior rows, where the nearest point of the meridian is within the
  # grid's latitude span rather than past its end.
  inside <- coords[, 2] > 41 & coords[, 2] < 44
  expect_equal(result[["SST_dist_-67.75"]][inside], expected[inside],
               tolerance = 0.005)
  # The worked case: three quarters of a degree of longitude at 42.5N.
  spot <- coords[, 1] == -68.5 & coords[, 2] == 42.5
  expect_gt(result[["SST_dist_-67.75"]][spot], 61)
})

test_that("a level equal to the field's minimum or maximum is located", {
  # The contour then runs exactly through the extreme cells, which are on it.
  env <- make_env(function(lon, lat, year, month) lon)
  coords <- sf::st_coordinates(env)
  inside <- coords[, 2] > 41 & coords[, 2] < 44

  low <- distance_to_contour(env, "SST", levels = -70)[["SST_dist_-70"]]
  high <- distance_to_contour(env, "SST", levels = -66)[["SST_dist_-66"]]

  expect_false(anyNA(low))
  expect_equal(low[coords[, 1] == -70], rep(0, sum(coords[, 1] == -70)))
  expect_equal(low[inside],
               distance_to_meridian(coords[, 1], coords[, 2], -70)[inside],
               tolerance = 0.005)
  expect_equal(high[coords[, 1] == -66], rep(0, sum(coords[, 1] == -66)))
})

test_that("distance to a front is NA where the gradient is", {
  # Land in the middle of the domain, and the outer ring where the central
  # difference has no neighbours: there is no gradient, so whether the cell is
  # near a front was never judged.
  env <- make_env(function(lon, lat, year, month) ifelse(lon > -69, 15, 10),
                  lon = seq(-70, -68, by = 0.1))
  coords <- sf::st_coordinates(env)
  land <- abs(coords[, 1] - -69.5) < 0.15 & abs(coords[, 2] - 42.5) < 0.6
  env$SST[land] <- NA

  result <- suppressWarnings(distance_to_front(env, "SST", quantile = 0.9))
  gradient <- suppressWarnings(horizontal_gradient(env, "SST"))

  undefined <- is.na(gradient$SST_grad)
  expect_true(any(land) && all(undefined[land]))
  expect_true(all(is.na(result$SST_front_dist[undefined])))
  expect_false(anyNA(result$SST_front_dist[!undefined]))
})

test_that("invalid levels are rejected", {
  env <- make_env(var = "DEPTH")

  expect_error(distance_to_contour(env, "DEPTH", levels = numeric(0)), "finite")
  expect_error(distance_to_contour(env, "DEPTH", levels = NA), "finite")
})

test_that("a front distance in metres is named and archived in metres", {
  env <- make_env(function(lon, lat, year, month) ifelse(lon > -68, 20, 10))
  out <- distance_to_front(env, "SST", per = "m", threshold = 1e-3)

  expect_true("SST_front_dist_m" %in% names(out))
  expect_equal(eml_attributes(out, "SST_front_dist_m")$unit, "meter")
  expect_error(distance_to_front(env, "SST", per = "m", threshold = 1e-3,
                                 name = "SST_front_dist"),
               "per km")
})
