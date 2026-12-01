# Water-mass fraction: the endmember contract and what it says about the
# cells it cannot describe (docs/audit.md, item 17). The arithmetic of the
# projection is tested in test-indices.R.

wm_env <- function(temperature, salinity) {
  env <- make_env(function(lon, lat, year, month) temperature,
                  lon = c(-68, -67.5), lat = c(42, 42.5))
  env$SSS <- salinity
  env
}

test_that("named endmember values are read by name, not by position", {
  # Salinity written first. Read by position, LSW would sit at 34.4 degrees C
  # and 6 PSU, and a cell at LSW's own (6, 34.4) would not come out as LSW.
  by_position <- list(LSW = c(6, 34.4), WSW = c(12, 35.4))
  by_name <- list(LSW = c(salinity = 34.4, temperature = 6),
                  WSW = c(salinity = 35.4, temperature = 12))
  env <- wm_env(7.5, 34.9)

  expect_equal(water_mass_fraction(env, by_name)$lsw_frac,
               water_mass_fraction(env, by_position)$lsw_frac)
  expect_true(all(water_mass_fraction(wm_env(6, 34.4), by_name)$lsw_frac == 1))
})

test_that("endmember values may be named after the columns", {
  env <- wm_env(9, 34.9)
  named <- list(LSW = c(SSS = 34.4, SST = 6), WSW = c(SSS = 35.4, SST = 12))

  expect_equal(water_mass_fraction(env, named)$lsw_frac, rep(0.5, nrow(env)))
})

test_that("endmember names that say neither variable are refused", {
  env <- wm_env(9, 34.9)

  expect_error(water_mass_fraction(env, list(LSW = c(t = 6, s = 34.4),
                                             WSW = c(t = 12, s = 35.4))),
               "temperature.*salinity")
  # One named and one not is ambiguous about the unnamed one.
  expect_error(water_mass_fraction(env, list(LSW = c(salinity = 34.4,
                                                     temperature = 6),
                                             WSW = c(12, 35.4))),
               "named")
})

test_that("clamping is reported with the share of cells it changed", {
  # Two of four cells are colder and fresher than either endmember.
  env <- wm_env(9, 34.9)
  env$SST[1:2] <- 0
  env$SSS[1:2] <- 33

  expect_warning(out <- water_mass_fraction(env, list(LSW = c(6, 34.4),
                                                      WSW = c(12, 35.4))),
                 "2 of 4 cells \\(50%\\)")
  expect_equal(out$lsw_frac[1:2], c(1, 1))
})

test_that("water far off the mixing line is reported even without residual", {
  # Between the endmembers in projection (0.75), so not clamped, but farther
  # from the line than the endmembers are from each other: warm and fresh,
  # which neither slope water is.
  env <- wm_env(9, 34.9)
  env$SST[1] <- 15
  env$SSS[1] <- 33.4

  expect_warning(water_mass_fraction(env, list(LSW = c(6, 34.4),
                                               WSW = c(12, 35.4))),
                 "1 of 4 cells .* off the mixing line")
})

test_that("water on the line between the endmembers raises no warning", {
  env <- wm_env(9, 34.9)
  expect_false(warned(water_mass_fraction(env, list(LSW = c(6, 34.4),
                                                    WSW = c(12, 35.4)))))
})
