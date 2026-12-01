# EML metadata for derived columns.
#
# The value of this is entirely in being right, so the tests are about honesty
# rather than coverage: a unit must be either correct or absent, never guessed;
# a column this package did not create must say so; and any unit outside EML's
# standard dictionary must come back in the custom declarations, because a
# document using an undeclared unit fails validation.

eml_field <- function() {
  # Large enough for a central difference: the spatial functions refuse a grid
  # with fewer than two distinct longitudes or latitudes, and rightly.
  grid <- expand.grid(x = seq(-70, -69, by = 0.25), y = seq(42.5, 43.5, by = 0.25))
  frames <- lapply(1:3, function(m) {
    f <- grid
    f$YEAR <- 2020L
    f$MONTH <- as.integer(m)
    f$DAY <- 1L
    f$SST <- 10 + m + f$x + 0.5 * f$y
    f$UO <- 0.2 + 0.05 * (f$x + 69.5)
    f$VO <- 0.1 - 0.05 * (f$y - 43)
    # Not a variable datamatch serves, so nothing is known about its units.
    f$TEMP_INSITU <- 9 + m + f$x
    f
  })
  sf::st_as_sf(do.call(rbind, frames), coords = c("x", "y"), crs = 4326)
}

# The 195 unit ids EML 2.1.1 recognises, if emld is around to check against.
standard_units <- function() {
  if (!requireNamespace("emld", quietly = TRUE) ||
      !requireNamespace("xml2", quietly = TRUE)) {
    return(NULL)
  }
  f <- system.file("tests/eml-2.1.1/eml-unitDictionary.xml", package = "emld")
  if (!nzchar(f) || !file.exists(f)) return(NULL)
  ids <- xml2::xml_attr(
    xml2::xml_find_all(xml2::read_xml(f), "//*[local-name()='unit']"), "id")
  ids[!is.na(ids)]
}


test_that("the table has the columns EML::set_attributes expects", {
  env <- eml_field()
  out <- eml_attributes(env, "SST")

  expect_true(all(c("attributeName", "attributeDefinition", "measurementScale",
                    "domain", "unit", "numberType") %in% names(out)))
  expect_equal(out$attributeName, "SST")
})

test_that("a derived column is described by what it is, not by its name", {
  env <- eml_field()
  env <- eke(env)

  out <- eml_attributes(env, "EKE")

  expect_match(out$attributeDefinition, "[Ee]ddy kinetic energy")
  expect_equal(out$unit, "metersSquaredPerSecondSquared")
})

test_that("a gradient's unit is built from the source column's unit", {
  env <- eml_field()
  env <- horizontal_gradient(env, "SST")

  out <- eml_attributes(env, "SST_grad", units = c(SST = "celsius"))

  expect_equal(out$unit, "celsiusPerKilometer")
  expect_match(out$attributeDefinition, "SST")
})

test_that("an unknown source unit gives no unit rather than a guess", {
  env <- eml_field()
  env <- horizontal_gradient(env, "TEMP_INSITU")

  out <- eml_attributes(env, "TEMP_INSITU_grad")

  expect_true(is.na(out$unit))
  # But it still says what the quantity is.
  expect_match(out$attributeDefinition, "gradient")
})

test_that("a column this package did not create says so", {
  env <- eml_field()

  out <- eml_attributes(env, "TEMP_INSITU")

  expect_match(out$attributeDefinition, "not derived by derivoce")
  expect_true(is.na(out$unit))
})

test_that("a datamatch column is still not derived here, but its unit is known", {
  # The two are independent: derivoce did not create SST, and yet it knows what
  # SST holds, because datamatch serves it.
  env <- eml_field()

  out <- eml_attributes(env, "SST")

  expect_match(out$attributeDefinition, "not derived by derivoce")
  expect_equal(out$unit, "celsius")
})

test_that("a supplied unit is used for the source column itself", {
  env <- eml_field()
  out <- eml_attributes(env, "SST", units = c(SST = "celsius"))
  expect_equal(out$unit, "celsius")
})

test_that("suffixes are matched longest-first, not greedily", {
  env <- eml_field()
  # The fixture has no frontal contrast, which is not what is tested here.
  env <- distance_to_front(env, "SST", min_gradient = 0)
  env <- rolling_covariate(env, "SST", n = 2, stat = "mean", by = "month")

  front <- eml_attributes(env, "SST_front_dist")
  roll <- eml_attributes(env, "SST_mean2month", units = c(SST = "celsius"))

  expect_equal(front$unit, "kilometer")
  expect_match(front$attributeDefinition, "front")
  expect_equal(roll$unit, "celsius")
  expect_match(roll$attributeDefinition, "trailing window")
})

test_that("a lag keeps the source unit and names its source", {
  env <- eml_field()
  env <- lag_covariate(env, "SST", n = 1, by = "month")

  out <- eml_attributes(env, "SST_lag1month", units = c(SST = "celsius"))

  expect_equal(out$unit, "celsius")
  expect_match(out$attributeDefinition, "lagged")
})

test_that("a z-score is dimensionless whatever its source was", {
  env <- eml_field()
  env <- cell_anomaly(env, "SST", reference = "record", standardize = TRUE)

  out <- eml_attributes(env, "SST_z", units = c(SST = "celsius"))

  expect_equal(out$unit, "dimensionless")
})

test_that("flow diagnostics carry the units they are computed in", {
  env <- eml_field()
  env <- flow_deformation(env, measures = c("vorticity", "okubo_weiss"))

  out <- eml_attributes(env, c("vorticity", "okubo_weiss"))

  expect_equal(out$unit[out$attributeName == "vorticity"], "perSecond")
  expect_equal(out$unit[out$attributeName == "okubo_weiss"], "perSecondSquared")
})

test_that("a water-mass residual is not mistaken for a decomposition residual", {
  env <- eml_field()
  # The field is not a mixture of these endmembers, which the function rightly
  # warns about; only the residual column's description is under test here.
  env <- suppressWarnings(water_mass_fraction(env, endmembers = list(
    LSW = c(temperature = 6, salinity = 34.4),
    WSW = c(temperature = 12, salinity = 35.4)
  ), temperature = "SST", salinity = "SST", residual = TRUE))

  out <- eml_attributes(env, "lsw_frac_residual")

  expect_match(out$attributeDefinition, "mixing line")
  expect_equal(out$unit, "dimensionless")
})

test_that("section transports are archived per unit depth", {
  fixed <- eml_fixed_registry()
  for (column in c("transport", "scotian_inflow", "channel_inflow")) {
    expect_equal(fixed[[column]]$unit, "metersSquaredPerSecond")
    expect_match(fixed[[column]]$definition, "per unit depth")
  }
})

test_that("every column is described when none are named", {
  env <- eml_field()
  env <- current_speed(env)

  out <- eml_attributes(env)

  expect_true(all(c("SST", "UO", "VO", "speed") %in% out$attributeName))
  expect_equal(out$unit[out$attributeName == "speed"], "metersPerSecond")
})


test_that("custom units are returned for exactly the non-standard ones used", {
  env <- eml_field()
  env <- flow_deformation(env, measures = "vorticity")
  env <- current_speed(env)

  attributes <- eml_attributes(env)
  custom <- eml_custom_units(attributes)

  # perSecond is not in EML's dictionary and must be declared.
  expect_true("perSecond" %in% custom$id)
  # metersPerSecond is, so it must not be.
  expect_false("metersPerSecond" %in% custom$id)
})

test_that("no custom units are needed when every unit is standard", {
  env <- eml_field()
  env <- current_speed(env)

  custom <- eml_custom_units(eml_attributes(env, "speed"))

  expect_equal(nrow(custom), 0)
})

test_that("custom declarations carry what EML requires of them", {
  custom <- eml_custom_units("perSecond")

  expect_equal(nrow(custom), 1)
  expect_true(all(c("id", "unitType", "parentSI", "multiplierToSI",
                    "description") %in% names(custom)))
  expect_true(nzchar(custom$description))
})

test_that("every unit used is either standard or declared as custom", {
  # The invariant the whole thing rests on: a document using an undeclared
  # non-standard unit does not validate.
  ids <- standard_units()
  skip_if(is.null(ids), "emld unit dictionary not available")

  declared <- eml_unit_registry()$id
  registry_units <- unlist(lapply(eml_fixed_registry(), function(e) e$unit))
  registry_units <- unique(registry_units[!is.na(registry_units)])

  undeclared <- setdiff(registry_units, c(ids, declared))
  expect_equal(undeclared, character(0))
})

test_that("declared custom units do not duplicate standard ones", {
  ids <- standard_units()
  skip_if(is.null(ids), "emld unit dictionary not available")

  expect_equal(intersect(eml_unit_registry()$id, ids), character(0))
})

test_that("column classes line up with the attributes", {
  env <- eml_field()
  env <- current_speed(env)

  attributes <- eml_attributes(env)
  classes <- eml_col_classes(env)

  expect_equal(length(classes), nrow(attributes))
  expect_true(all(classes %in% c("numeric", "character", "factor", "Date")))
})

test_that("a logical column is a nominal flag, and its class agrees", {
  # TRUE and FALSE are labels, not a quantity on a ratio scale (audit item 37).
  env <- eml_field()
  env$flag <- TRUE

  expect_equal(eml_col_classes(env, "flag"), "character")
  out <- eml_attributes(env, "flag")
  expect_equal(out$measurementScale, "nominal")
  expect_equal(out$domain, "textDomain")
})

test_that("a missing column is an error naming what is available", {
  env <- eml_field()
  expect_error(eml_attributes(env, "NOPE"), "NOPE")
})

# covariate_columns() is kept identical to datamatch's, since the two describe
# the same thing about the same objects and a reader should not have to check
# which package's version they are looking at.

test_that("covariate_columns matches datamatch: source in, depth out", {
  d <- sf::st_as_sf(
    data.frame(x = c(1, 2), y = c(1, 2), SST = c(4, 5),
               SST_source = c("satellite", "model"), BOTS_depth = c(80, 90),
               YEAR = 2010L, MONTH = 6L, DAY = 1L),
    coords = c("x", "y"), crs = 4326)

  cols <- covariate_columns(d)
  # A source tag travels with the variable it describes.
  expect_true("SST_source" %in% cols)
  # A model level is not a measurement, and its mean is not a depth.
  expect_false("BOTS_depth" %in% cols)
  expect_false(".datamatch_source" %in% cols)
})

test_that("DEPTH is a covariate, not provenance", {
  # distance_to_isobath() works off a DEPTH column from attach_bathymetry().
  # The bookkeeping pattern needs the underscore, so this must survive.
  d <- sf::st_as_sf(
    data.frame(x = c(1, 2), y = c(1, 2), DEPTH = c(100, 120),
               YEAR = 2010L, MONTH = 6L, DAY = 1L),
    coords = c("x", "y"), crs = 4326)
  expect_true("DEPTH" %in% covariate_columns(d))
})

test_that("an archive still describes a depth column", {
  # Narrowing covariate_columns() must not narrow what gets deposited:
  # datamatch::write_eml() documents <var>_depth with metres as its unit, and a
  # column in a deposited table with nothing describing it is worse than one
  # that is merely not a covariate.
  d <- sf::st_as_sf(
    data.frame(x = c(1, 2), y = c(1, 2), SST = c(4, 5), BOTS_depth = c(80, 90),
               YEAR = 2010L, MONTH = 6L, DAY = 1L),
    coords = c("x", "y"), crs = 4326)

  expect_true("BOTS_depth" %in% documented_columns(d))
  expect_true("BOTS_depth" %in% eml_attributes(d)$attributeName)
  # col_classes is positional, to line up with the attribute table EML wants,
  # so the check is that it covers the same columns rather than names them.
  expect_length(eml_col_classes(d), length(documented_columns(d)))
  expect_equal(eml_col_classes(d)[match("BOTS_depth", documented_columns(d))],
               "numeric")
})

test_that("a gradient per metre is archived per metre, not per kilometre", {
  env <- horizontal_gradient(eml_field(), "SST", per = "m", components = TRUE)

  expect_true(all(c("SST_grad_per_m", "SST_grad_per_m_x", "SST_grad_per_m_y")
                  %in% names(env)))
  out <- eml_attributes(env, c("SST_grad_per_m", "SST_grad_per_m_x"),
                        units = c(SST = "celsius"))
  expect_equal(out$unit, rep("celsiusPerMeter", 2))
  expect_true("celsiusPerMeter" %in% eml_custom_units(out)$id)
})

test_that("a per-kilometre name is refused for a per-metre result", {
  expect_error(horizontal_gradient(eml_field(), "SST", per = "m",
                                   suffix = "_grad"),
               "per km")
  expect_no_error(horizontal_gradient(eml_field(), "SST", per = "m",
                                      suffix = "_slope"))
})

# Audit items 6, 7, 8 and 37 (docs/audit.md, Section 5).

test_that("a temporal gradient is not archived in the unit of its source", {
  # Audit item 6. SST_tgrad is degrees per month, day or year depending on
  # `per`, and the name does not say which, so the source unit is wrong and no
  # unit can be built from the name alone.
  env <- temporal_gradient(eml_field(), "SST", by = "month")

  out <- eml_attributes(env, "SST_tgrad")
  expect_true(is.na(out$unit))
  expect_match(out$attributeDefinition, "`per`")

  # Said outright, it is used, and declared, since EML does not know it.
  out <- eml_attributes(env, "SST_tgrad",
                        units = c(SST_tgrad = "celsiusPerMonth"))
  expect_equal(out$unit, "celsiusPerMonth")
  expect_true("celsiusPerMonth" %in% eml_custom_units(out)$id)
})

test_that("composed units outside the dictionary are declared", {
  # Audit item 7: a velocity or chlorophyll gradient, and a chlorophyll trend,
  # used units that nothing declared, so the document failed validation.
  env <- eml_field()
  env$CHL <- 0.5 + 0.01 * env$SST
  env <- horizontal_gradient(env, c("UO", "CHL"))

  out <- eml_attributes(env, c("UO_grad", "CHL_grad"))
  expect_equal(out$unit, c("metersPerSecondPerKilometer",
                           "milligramsPerCubicMeterPerKilometer"))

  custom <- eml_custom_units(c(out$unit, "milligramsPerCubicMeterPerYear"))
  expect_setequal(custom$id, c("metersPerSecondPerKilometer",
                               "milligramsPerCubicMeterPerKilometer",
                               "milligramsPerCubicMeterPerYear"))
  expect_true(all(nzchar(custom$description)))

  # A velocity gradient is a frequency, a thousandth of a hertz per km.
  uo <- custom[custom$id == "metersPerSecondPerKilometer", ]
  expect_equal(uo$unitType, "frequency")
  expect_equal(uo$parentSI, "hertz")
  expect_equal(uo$multiplierToSI, 1e-3)
  # A chlorophyll gradient has no SI parent in the dictionary: left missing.
  chl <- custom[custom$id == "milligramsPerCubicMeterPerKilometer", ]
  expect_true(is.na(chl$parentSI) && is.na(chl$multiplierToSI))
})

test_that("every unit a suffixed column can take is standard or declared", {
  # The invariant of the test above, over every source datamatch serves and
  # every suffix this package writes.
  sources <- datamatch_units()
  units <- unique(unlist(lapply(eml_suffix_registry(), function(entry) {
    vapply(names(sources), function(s) entry$unit(s, sources), character(1))
  })))
  units <- units[!is.na(units)]

  declared <- expect_no_warning(eml_custom_units(units))$id
  expect_equal(setdiff(units, c(eml_standard_units(), declared)), character(0))
})

test_that("a unit nobody can declare is warned about", {
  expect_warning(out <- eml_custom_units("furlongsPerFortnight"),
                 "furlongsPerFortnight")
  expect_equal(nrow(out), 0)
})

test_that("the built-in standard unit list is EML's own", {
  ids <- standard_units()
  skip_if(is.null(ids), "emld unit dictionary not available")
  expect_setequal(eml_standard_units(), ids)
})

test_that("a unit given for a fixed-name column is used", {
  # Audit item 8: `speed`, `N`, `radius` and `density` are common names, and a
  # column of the caller's own under one of them used to take derivoce's unit
  # over the one the caller gave.
  env <- eml_field()
  env$speed <- 3
  env$density <- 1.2

  out <- eml_attributes(env, c("speed", "density"),
                        units = c(speed = "knots", density = "gramsPerLiter"))
  expect_equal(out$unit, c("knots", "gramsPerLiter"))
})

test_that("the measurement scale follows the quantity, not the storage type", {
  # Audit item 37: Celsius has no true zero (interval), flags and categories
  # are labels (nominal, ordinal), and only the rest is ratio.
  env <- eml_field()
  env <- cell_anomaly(env, "SST", reference = "record")
  env <- lag_covariate(env, "SST", n = 1, by = "month")
  env <- current_speed(env)
  env$in_eddy <- 1L
  env$mhw_category <- 2L
  env$flag <- TRUE

  vars <- c("SST", "SST_lag1month", "SST_anom", "speed", "in_eddy",
            "mhw_category", "flag")
  out <- eml_attributes(env, vars)

  expect_equal(out$measurementScale, c("interval", "interval", "ratio", "ratio",
                                       "nominal", "ordinal", "nominal"))
  # A label has no unit and no numeric domain.
  labels <- out$attributeName %in% c("in_eddy", "mhw_category", "flag")
  expect_true(all(out$domain[labels] == "textDomain"))
  expect_true(all(is.na(out$unit[labels])))
  expect_equal(eml_col_classes(env, vars)[labels], rep("character", 3))
})

test_that("a slope's standard error is archived in the slope's unit", {
  env <- eml_field()
  env$SST_slope_se <- 0.01

  out <- eml_attributes(env, "SST_slope_se", units = c(SST = "celsius"))

  expect_equal(out$unit, "celsiusPerYear")
  expect_match(out$attributeDefinition, "[Ss]tandard error")
})

test_that("the residence censoring flag is described as a flag", {
  env <- eml_field()
  env$forward_residence_censored <- c(0L, 1L)[(seq_len(nrow(env)) %% 2) + 1]

  out <- eml_attributes(env, "forward_residence_censored")

  expect_match(out$attributeDefinition, "lower bound")
  expect_equal(out$measurementScale, "nominal")
})
