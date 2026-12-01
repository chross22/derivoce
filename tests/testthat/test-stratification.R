# Stratification and baroclinic instability.
#
# Both are analytic given the inputs, so these check against hand-computed
# values rather than against themselves. The sign conventions carry the risk:
# N^2 must be positive when denser water lies below, and the depth ordering
# must be enforced rather than quietly sorted, because swapping the levels
# flips the sign and a stably stratified column would be reported as unstable.

strat_field <- function(rho_shallow, rho_deep, u = 0.4, v = 0, u_deep = 0,
                        v_deep = 0, lat = 43, months = 1:2) {
  grid <- expand.grid(x = c(-70, -69.5), y = lat)
  frames <- lapply(months, function(m) {
    f <- grid
    f$YEAR <- 2020L
    f$MONTH <- as.integer(m)
    f$DAY <- 1L
    f$rho_s <- rho_shallow
    f$rho_d <- rho_deep
    f$UO <- u
    f$VO <- v
    f$UO_deep <- u_deep
    f$VO_deep <- v_deep
    f
  })
  sf::st_as_sf(do.call(rbind, frames), coords = c("x", "y"), crs = 4326)
}

# N^2 = (g / rho0) * (rho_deep - rho_shallow) / (z_deep - z_shallow)
expected_n2 <- function(rho_s, rho_d, dz) (9.81 / 1025) * (rho_d - rho_s) / dz


test_that("N2 matches the definition", {
  env <- strat_field(rho_shallow = 24, rho_deep = 26)

  out <- buoyancy_frequency(env, "rho_s", "rho_d", depths = c(0, 100))

  expect_equal(unique(out$N2), expected_n2(24, 26, 100))
})

test_that("denser water below is stable and gives a positive N2", {
  env <- strat_field(rho_shallow = 24, rho_deep = 26)
  expect_true(all(buoyancy_frequency(env, "rho_s", "rho_d",
                                     depths = c(0, 100))$N2 > 0))
})

test_that("denser water above is unstable, reported rather than hidden", {
  env <- strat_field(rho_shallow = 27, rho_deep = 25)

  expect_warning(out <- buoyancy_frequency(env, "rho_s", "rho_d",
                                           depths = c(0, 100)),
                 "denser water above")
  expect_true(all(out$N2 < 0))
})

test_that("stronger stratification over a thinner layer gives a larger N2", {
  weak <- strat_field(rho_shallow = 25.0, rho_deep = 25.2)
  strong <- strat_field(rho_shallow = 24.0, rho_deep = 27.0)

  a <- buoyancy_frequency(weak, "rho_s", "rho_d", depths = c(0, 100))
  b <- buoyancy_frequency(strong, "rho_s", "rho_d", depths = c(0, 100))
  thin <- buoyancy_frequency(strong, "rho_s", "rho_d", depths = c(0, 20))

  expect_gt(unique(b$N2), unique(a$N2))
  expect_gt(unique(thin$N2), unique(b$N2))
})

test_that("only the density difference matters, not its absolute scale", {
  # Sigma-theta and full density differ by 1000 and must give the same answer.
  sigma <- strat_field(rho_shallow = 24, rho_deep = 26)
  full <- strat_field(rho_shallow = 1024, rho_deep = 1026)

  expect_equal(
    buoyancy_frequency(sigma, "rho_s", "rho_d", depths = c(0, 100))$N2,
    buoyancy_frequency(full, "rho_s", "rho_d", depths = c(0, 100))$N2
  )
})

test_that("density levels on different conventions are refused", {
  # One level as sigma-theta and the other as full density would put ~1000
  # kg/m^3 into every layer difference: N^2 positive, large, and no warning.
  mixed <- strat_field(rho_shallow = 24, rho_deep = 1026)
  expect_error(buoyancy_frequency(mixed, "rho_s", "rho_d", depths = c(0, 100)),
               "sigma-theta")

  reversed <- strat_field(rho_shallow = 1024, rho_deep = 26)
  expect_error(buoyancy_frequency(reversed, "rho_s", "rho_d",
                                  depths = c(0, 100)), "sigma-theta")
})

test_that("missing density does not trip the convention check", {
  env <- strat_field(rho_shallow = 24, rho_deep = 26)
  env$rho_s[1] <- NA
  out <- buoyancy_frequency(env, "rho_s", "rho_d", depths = c(0, 100))
  expect_true(is.na(out$N2[1]))
})

test_that("frequency returns N, and drops the unstable cells", {
  stable <- strat_field(rho_shallow = 24, rho_deep = 26)
  unstable <- strat_field(rho_shallow = 27, rho_deep = 25)

  n <- buoyancy_frequency(stable, "rho_s", "rho_d", depths = c(0, 100),
                          frequency = TRUE)
  expect_equal(unique(n$N), sqrt(expected_n2(24, 26, 100)))

  suppressWarnings(
    bad <- buoyancy_frequency(unstable, "rho_s", "rho_d", depths = c(0, 100),
                              frequency = TRUE)
  )
  expect_true(all(is.na(bad$N)))
})

test_that("the depths must be given shallower first", {
  env <- strat_field(rho_shallow = 24, rho_deep = 26)

  expect_error(buoyancy_frequency(env, "rho_s", "rho_d", depths = c(100, 0)),
               "shallower first")
  expect_error(buoyancy_frequency(env, "rho_s", "rho_d", depths = c(50, 50)),
               "no layer between")
  expect_error(buoyancy_frequency(env, "rho_s", "rho_d", depths = 100),
               "two numbers")
})

test_that("the column can be named", {
  env <- strat_field(rho_shallow = 24, rho_deep = 26)
  out <- buoyancy_frequency(env, "rho_s", "rho_d", depths = c(0, 100),
                            name = "strat")
  expect_true("strat" %in% names(out))
})


test_that("the Eady growth rate matches the formula", {
  env <- strat_field(rho_shallow = 24, rho_deep = 26, u = 0.4, u_deep = 0)
  env <- buoyancy_frequency(env, "rho_s", "rho_d", depths = c(0, 100))

  out <- eady_growth_rate(env, shallow = c("UO", "VO"),
                          deep = c("UO_deep", "VO_deep"), depths = c(0, 100))

  shear <- 0.4 / 100
  f <- 2 * 7.2921e-5 * sin(43 * pi / 180)
  brunt <- sqrt(expected_n2(24, 26, 100))
  expect_equal(unique(out$eady_growth), 0.31 * f * shear / brunt * 86400)
})

test_that("per second and per day differ by 86400", {
  env <- strat_field(rho_shallow = 24, rho_deep = 26, u = 0.4)
  env <- buoyancy_frequency(env, "rho_s", "rho_d", depths = c(0, 100))

  day <- eady_growth_rate(env, deep = c("UO_deep", "VO_deep"),
                          depths = c(0, 100))
  sec <- eady_growth_rate(env, deep = c("UO_deep", "VO_deep"),
                          depths = c(0, 100), per = "second")

  # Each unit has its own column, so that the name alone says which it holds.
  expect_equal(day$eady_growth, sec$eady_growth_per_s * 86400)
  expect_false("eady_growth" %in% names(sec))
})

test_that("each Eady unit is archived under its own unit", {
  env <- strat_field(rho_shallow = 24, rho_deep = 26, u = 0.4)
  env <- buoyancy_frequency(env, "rho_s", "rho_d", depths = c(0, 100))
  env <- eady_growth_rate(env, deep = c("UO_deep", "VO_deep"),
                          depths = c(0, 100))
  env <- eady_growth_rate(env, deep = c("UO_deep", "VO_deep"),
                          depths = c(0, 100), per = "second")

  out <- eml_attributes(env, c("eady_growth", "eady_growth_per_s"))

  expect_equal(out$unit[out$attributeName == "eady_growth"], "perDay")
  expect_equal(out$unit[out$attributeName == "eady_growth_per_s"], "perSecond")
})

test_that("a name the registry holds for the other unit is refused", {
  # Otherwise s^-1 values would be archived as day^-1, off by 86400.
  env <- strat_field(rho_shallow = 24, rho_deep = 26, u = 0.4)
  env <- buoyancy_frequency(env, "rho_s", "rho_d", depths = c(0, 100))

  expect_error(eady_growth_rate(env, deep = c("UO_deep", "VO_deep"),
                                depths = c(0, 100), per = "second",
                                name = "eady_growth"), "per day")
  expect_error(eady_growth_rate(env, deep = c("UO_deep", "VO_deep"),
                                depths = c(0, 100),
                                name = "eady_growth_per_s"), "per second")
})

test_that("more shear grows faster and more stratification grows slower", {
  base <- strat_field(rho_shallow = 24, rho_deep = 26, u = 0.2)
  sheared <- strat_field(rho_shallow = 24, rho_deep = 26, u = 0.8)
  stratified <- strat_field(rho_shallow = 20, rho_deep = 30, u = 0.2)

  rate <- function(e) {
    e <- buoyancy_frequency(e, "rho_s", "rho_d", depths = c(0, 100))
    unique(eady_growth_rate(e, deep = c("UO_deep", "VO_deep"),
                            depths = c(0, 100))$eady_growth)
  }

  expect_gt(rate(sheared), rate(base))
  expect_lt(rate(stratified), rate(base))
})

test_that("shear direction does not matter, only its magnitude", {
  east <- strat_field(rho_shallow = 24, rho_deep = 26, u = 0.5, v = 0)
  north <- strat_field(rho_shallow = 24, rho_deep = 26, u = 0, v = 0.5)

  rate <- function(e) {
    e <- buoyancy_frequency(e, "rho_s", "rho_d", depths = c(0, 100))
    unique(eady_growth_rate(e, deep = c("UO_deep", "VO_deep"),
                            depths = c(0, 100))$eady_growth)
  }

  expect_equal(rate(east), rate(north))
})

test_that("no shear means no growth", {
  env <- strat_field(rho_shallow = 24, rho_deep = 26, u = 0.3, u_deep = 0.3)
  env <- buoyancy_frequency(env, "rho_s", "rho_d", depths = c(0, 100))

  out <- eady_growth_rate(env, deep = c("UO_deep", "VO_deep"),
                          depths = c(0, 100))

  expect_equal(unique(out$eady_growth), 0)
})

test_that("an unstable column has no growth rate rather than an enormous one", {
  env <- strat_field(rho_shallow = 27, rho_deep = 25, u = 0.4)
  suppressWarnings(
    env <- buoyancy_frequency(env, "rho_s", "rho_d", depths = c(0, 100))
  )

  expect_warning(out <- eady_growth_rate(env, deep = c("UO_deep", "VO_deep"),
                                         depths = c(0, 100)),
                 "no growth rate")
  expect_true(all(is.na(out$eady_growth)))
})

test_that("the growth rate rises towards the pole through the Coriolis term", {
  rate <- function(lat) {
    e <- strat_field(rho_shallow = 24, rho_deep = 26, u = 0.4, lat = lat)
    e <- buoyancy_frequency(e, "rho_s", "rho_d", depths = c(0, 100))
    unique(eady_growth_rate(e, deep = c("UO_deep", "VO_deep"),
                            depths = c(0, 100))$eady_growth)
  }
  expect_gt(rate(60), rate(30))
})

test_that("velocity columns must be given in pairs", {
  env <- strat_field(rho_shallow = 24, rho_deep = 26)
  env <- buoyancy_frequency(env, "rho_s", "rho_d", depths = c(0, 100))

  expect_error(eady_growth_rate(env, shallow = "UO",
                                deep = c("UO_deep", "VO_deep"),
                                depths = c(0, 100)),
               "two columns")
})

test_that("a missing column is an error naming it", {
  env <- strat_field(rho_shallow = 24, rho_deep = 26)
  expect_error(buoyancy_frequency(env, "rho_s", "NOPE", depths = c(0, 100)),
               "NOPE")
})

# ---- per-cell depth (docs/audit.md, item 16) --------------------------------

# Two cells, one in 50 m of water and one in 100 m, with the same density and
# velocity difference between the surface and the bottom.
bottom_field <- function(rho_shallow = 24, rho_deep = 26, u = 0.4) {
  env <- strat_field(rho_shallow = rho_shallow, rho_deep = rho_deep, u = u)
  coords <- sf::st_coordinates(env)
  env$BOTTOM_DEPTH <- ifelse(coords[, 1] < -69.9, 50, 100)
  env
}

test_that("a depth column gives each cell its own layer thickness", {
  # Two scalars would give both cells the 100 m spacing, so the 50 m cell's N^2
  # would be half what it is.
  env <- bottom_field()

  out <- buoyancy_frequency(env, "rho_s", "rho_d",
                            depths = c(0, "BOTTOM_DEPTH"))

  shallow_cell <- env$BOTTOM_DEPTH == 50
  expect_equal(out$N2[shallow_cell],
               rep(expected_n2(24, 26, 50), sum(shallow_cell)))
  expect_equal(out$N2[!shallow_cell],
               rep(expected_n2(24, 26, 100), sum(!shallow_cell)))

  # A list says the same thing without coercing the number to text.
  listed <- buoyancy_frequency(env, "rho_s", "rho_d",
                               depths = list(0, "BOTTOM_DEPTH"))
  expect_equal(listed$N2, out$N2)
})

test_that("the Eady shear uses each cell's own layer thickness", {
  env <- bottom_field(u = 0.4)
  env <- buoyancy_frequency(env, "rho_s", "rho_d",
                            depths = c(0, "BOTTOM_DEPTH"))

  out <- eady_growth_rate(env, deep = c("UO_deep", "VO_deep"),
                          depths = c(0, "BOTTOM_DEPTH"))

  f <- 2 * 7.2921e-5 * sin(43 * pi / 180)
  expected <- function(dz) {
    0.31 * f * (0.4 / dz) / sqrt(expected_n2(24, 26, dz)) * 86400
  }
  shallow_cell <- env$BOTTOM_DEPTH == 50
  expect_equal(unique(out$eady_growth[shallow_cell]), expected(50))
  expect_equal(unique(out$eady_growth[!shallow_cell]), expected(100))
})

test_that("a cell shallower than the upper level is NA and counted", {
  # A fixed 60 m level over a 50 m cell has no layer between it and the bottom.
  env <- bottom_field()

  expect_warning(
    out <- buoyancy_frequency(env, "rho_s", "rho_d",
                              depths = c(60, "BOTTOM_DEPTH")),
    "2 of 4 rows"
  )
  expect_true(all(is.na(out$N2[env$BOTTOM_DEPTH == 50])))
  expect_equal(unique(out$N2[env$BOTTOM_DEPTH == 100]),
               expected_n2(24, 26, 40))
})

test_that("a depth column that is not a depth is refused", {
  env <- bottom_field()
  env$ELEVATION <- -env$BOTTOM_DEPTH

  expect_error(buoyancy_frequency(env, "rho_s", "rho_d",
                                  depths = c(0, "ELEVATION")),
               "positive downwards")
  expect_error(buoyancy_frequency(env, "rho_s", "rho_d",
                                  depths = c(0, "NOPE")),
               "NOPE")
  # Every row reversed is the levels swapped, not a few shallow cells.
  expect_error(buoyancy_frequency(env, "rho_s", "rho_d",
                                  depths = c("BOTTOM_DEPTH", 0)),
               "shallower first")
})

# ---- latitude for the Coriolis term (docs/audit.md, item 35) ----------------

test_that("the Eady rate uses latitude in degrees whatever the CRS", {
  # In UTM the second coordinate is northing in metres; read as degrees it
  # gives a meaningless but finite Coriolis parameter.
  env <- strat_field(rho_shallow = 24, rho_deep = 26, u = 0.4)
  env <- buoyancy_frequency(env, "rho_s", "rho_d", depths = c(0, 100))
  projected <- sf::st_transform(env, 32619)

  a <- eady_growth_rate(env, deep = c("UO_deep", "VO_deep"),
                        depths = c(0, 100))
  b <- eady_growth_rate(projected, deep = c("UO_deep", "VO_deep"),
                        depths = c(0, 100))

  expect_equal(b$eady_growth, a$eady_growth, tolerance = 1e-9)
  expect_equal(sf::st_crs(b), sf::st_crs(projected))
})

test_that("the Eady rate refuses points with no CRS", {
  env <- strat_field(rho_shallow = 24, rho_deep = 26, u = 0.4)
  env <- buoyancy_frequency(env, "rho_s", "rho_d", depths = c(0, 100))
  sf::st_crs(env) <- NA

  expect_error(eady_growth_rate(env, deep = c("UO_deep", "VO_deep"),
                                depths = c(0, 100)),
               "no coordinate reference system")
})

# ---- warnings report the share however small (docs/audit.md, section 4) -----

many_cells <- function(unstable) {
  env <- make_env(function(lon, lat, year, month) 0,
                  lon = seq(-70, -66, by = 0.5), lat = c(42, 43))
  env$rho_s <- 24
  env$rho_d <- 26
  env$rho_d[seq_len(unstable)] <- 23
  env$UO <- 0.4
  env$VO <- 0
  env$UO_deep <- 0
  env$VO_deep <- 0
  env
}

test_that("a few unstable cells are reported, with their count and share", {
  # 1 of 18 cells, about 6%: below the old 10% threshold, so it was silent.
  env <- many_cells(unstable = 1)

  expect_warning(buoyancy_frequency(env, "rho_s", "rho_d", depths = c(0, 100)),
                 "1 of 18 cells \\(5.6%\\)")
  expect_false(warned(
    buoyancy_frequency(many_cells(0), "rho_s", "rho_d", depths = c(0, 100))
  ))
})

test_that("a few cells with no growth rate are reported, with their share", {
  env <- suppressWarnings(
    buoyancy_frequency(many_cells(unstable = 1), "rho_s", "rho_d",
                       depths = c(0, 100))
  )

  expect_warning(eady_growth_rate(env, deep = c("UO_deep", "VO_deep"),
                                  depths = c(0, 100)),
                 "1 of 18 cells \\(5.6%\\)")
})

test_that("missing stratification is not reported as instability", {
  # Land cells have no density at all. They are NA, but not because the
  # column was unstable, and counting them would warn on every masked grid.
  env <- buoyancy_frequency(many_cells(0), "rho_s", "rho_d", depths = c(0, 100))
  env$N2[1:3] <- NA

  expect_false(warned(eady_growth_rate(env, deep = c("UO_deep", "VO_deep"),
                                       depths = c(0, 100))))
})
