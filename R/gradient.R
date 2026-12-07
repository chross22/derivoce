#' Horizontal spatial gradient of a covariate
#'
#' The magnitude of each covariate's horizontal gradient is added. That is how
#' fast the covariate changes with distance. That is what picks out fronts, the
#' convergence zones where plankton aggregate.
#'
#' The gradient is computed by central differences on the covariate's own grid,
#' in real distance units rather than degrees. For example, a degree of
#' longitude is about 83 km at 42 degrees N but 111 km at the equator. A
#' gradient left in per-degree units is stretched by latitude and is not
#' comparable across a study area.
#'
#' The unit is a deliberate departure from `raster::terrain()`, which the
#' original pipeline of Ross et al. (2023) used for `sst_grad` and `uv_grad`.
#' `terrain()` treats its input as an elevation in the same units as the
#' coordinates and returns a slope angle. That is dimensionally meaningless for
#' a field measured in degrees Celsius. The magnitude here is a rate of change
#' with a real unit.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param vars covariate columns to differentiate, or `NULL` for all of them
#' @param per distance unit for the result, `"km"` by default or `"m"`
#' @param components also add the eastward and northward components, as
#'   `<var>_grad_x` and `<var>_grad_y`
#' @param suffix suffix for the magnitude column. `NULL` gives `_grad` per km
#'   and `_grad_per_m` per metre. The name then says which unit it holds, and
#'   [eml_attributes()] archives each one under its own. Either default is
#'   refused for the other unit.
#' @return `env_dat` with a `<var>_grad` (or `<var>_grad_per_m`) column per
#'   covariate, in covariate units per `per`
#' @references
#' Ross C, Runge J, Roberts J, Brady D, Tupper B, Record N (2023). Estimating
#' North Atlantic right whale prey based on Calanus finmarchicus thresholds.
#' *Marine Ecology Progress Series* **703**, 1-16. \doi{10.3354/meps14204}
#' @examples
#' \dontrun{
#' env <- datamatch::accessCopernicus(vars = c("SST", "SSS"), ...)
#' env <- horizontal_gradient(env, "SST")        # SST_grad, in degrees C per km
#' env <- horizontal_gradient(env, "SST", components = TRUE)
#'
#' # `vars = NULL` does every covariate column, which is right for a plain fetch
#' # and wrong once static or non-numeric columns have been attached.
#' env <- horizontal_gradient(env)
#' }
#' @export
horizontal_gradient <- function(env_dat, vars = NULL, per = c("km", "m"),
                                components = FALSE, suffix = NULL) {
  per <- match.arg(per)
  suffix <- unit_name(suffix, per, c(km = "_grad", m = "_grad_per_m"),
                      "suffix")
  vars <- resolve_vars(env_dat, vars, kind = "spatial")

  per_time_step(env_dat, vars, function(rast) {
    layers <- lapply(vars, function(v) {
      grad <- gradient_layers(rast[[v]], per = per)
      names(grad) <- paste0(v, c(suffix, paste0(suffix, "_x"), paste0(suffix, "_y")))
      if (components) grad else grad[[1]]
    })
    do.call(c, layers)
  })
}

#' Gradient magnitude and components of a single raster layer
#'
#' @param layer a one-layer `SpatRaster`
#' @param per distance unit, `"km"` or `"m"`
#' @return a three-layer `SpatRaster` holding the magnitude, the eastward
#'   component and the northward component
#' @keywords internal
gradient_layers <- function(layer, per = "km") {
  spacing <- cell_size(layer, per = per)

  # Central differences: (right - left) / 2dx and (up - down) / 2dy. The kernels
  # are written east-positive and north-positive, and terra's focal() runs rows
  # top-to-bottom (north first), so the y kernel is flipped relative to the x one.
  # Cells outside the stencil are NA weights, not zeros: terra ignores an NA
  # weight, but multiplies a zero weight by the cell, so an NA there (land on a
  # diagonal) would make the sum NA and remove a cell that has both
  # neighbours. The centre stays a zero weight, so a cell with no value of its
  # own still gets no gradient.
  kernel_x <- matrix(c(NA, NA, NA, -1, 0, 1, NA, NA, NA), nrow = 3, byrow = TRUE)
  kernel_y <- matrix(c(NA, 1, NA, NA, 0, NA, NA, -1, NA), nrow = 3, byrow = TRUE)

  dz_dx <- terra::focal(layer, w = kernel_x, fun = sum, na.rm = FALSE) / (2 * spacing$x)
  dz_dy <- terra::focal(layer, w = kernel_y, fun = sum, na.rm = FALSE) / (2 * spacing$y)

  magnitude <- sqrt(dz_dx^2 + dz_dy^2)
  c(magnitude, dz_dx, dz_dy)
}

#' Cell size in real distance units
#'
#' A lon/lat grid's degree spacing is converted into distance. Longitude
#' spacing shrinks with the cosine of latitude. It is computed per row rather
#' than once for the whole grid. At 45 degrees the error from ignoring that is
#' about 30 percent.
#'
#' A projected raster is already in linear units. Its resolution is used
#' directly.
#'
#' @param layer a `SpatRaster`
#' @param per `"km"` or `"m"`
#' @return `list(x =, y =)`, where `x` is a `SpatRaster` of per-row longitude
#'   spacing and `y` a scalar
#' @keywords internal
cell_size <- function(layer, per = "km") {
  scale <- if (per == "km") 1000 else 1
  resolution <- terra::res(layer)

  if (!terra::is.lonlat(layer)) {
    return(list(x = resolution[1] / scale, y = resolution[2] / scale))
  }

  # The length of a degree on a sphere of the WGS84 equatorial radius,
  # 2 * pi * 6378137 / 360. It is 0.11% longer than on a sphere of the mean
  # radius (111195 m). Against the ellipsoid it is within 0.7% of the
  # meridional degree at any latitude (110574 m at the equator to 111694 m at
  # the poles), and at 43 N about 0.2% long north-south and 0.2% short
  # east-west. The same constant is used by the Lagrangian and transport code,
  # so distances agree across the package.
  metres_per_degree <- 111320
  latitude <- terra::init(layer, "y")

  list(
    x = (resolution[1] * metres_per_degree * cos(latitude * pi / 180)) / scale,
    y = (resolution[2] * metres_per_degree) / scale
  )
}

#' Vertical temperature gradient
#'
#' The difference between surface and bottom temperature in each cell serves as
#' a stratification index. It is large where a warm surface layer sits over cold
#' deep water and near zero where the column is well mixed.
#'
#' Both defaults come from the same Copernicus physics dataset, as `SST` and
#' `BOTT` in the `datamatch` catalog and `thetao` and `bottomT` as Copernicus
#' codes. The usual case needs no extra fetch and is a difference between two
#' columns already present.
#'
#' @section Other levels, and a better measure:
#' The two columns are arguments rather than fixed values. The calculation is
#' not restricted to the surface and the sea floor.
#' `datamatch::accessCopernicus()` takes a `depth` argument and returns one
#' level per call. A second fetch at a chosen depth gives a temperature at that
#' level. The difference between any two levels can be taken the same way.
#'
#' Where the two levels are known, [buoyancy_frequency()] is the better
#' quantity. A temperature difference stands in for stratification only where
#' salinity is uniform. In the Gulf of Maine it is not. Scotian Shelf inflow is
#' fresh enough to stratify water barely warmer at the surface. \eqn{N^2}
#' counts both contributions with the weights the equation of state gives them.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param surface name of the shallower temperature column
#' @param bottom name of the deeper temperature column
#' @param depth optional depth column name. When it is given, the difference is
#'   divided by depth to give a per-metre rate rather than a total difference.
#'   `datamatch::attach_bathymetry()` supplies a `DEPTH` column.
#' @param name name for the new column
#' @return `env_dat` with the vertical gradient column added
#' @examples
#' \dontrun{
#' env <- datamatch::accessCopernicus(vars = c("SST", "BOTT"), ...)
#' env <- vertical_gradient(env)                 # SST and BOTT are the defaults
#'
#' # As a per-metre rate, with depth from datamatch's bathymetry
#' bathy <- datamatch::fetch_bathymetry(bounding_box = bb)
#' env <- datamatch::attach_bathymetry(env, bathy, "DEPTH")
#' env <- vertical_gradient(env, depth = "DEPTH")
#'
#' # Between two chosen levels rather than surface and sea floor
#' deep <- datamatch::accessCopernicus(vars = "SST", depth = c(90, 100), ...)
#' env$SST_90m <- deep$SST
#' env <- vertical_gradient(env, surface = "SST", bottom = "SST_90m")
#' }
#' @seealso [buoyancy_frequency()], [potential_density()]
#' @export
vertical_gradient <- function(env_dat, surface = "SST", bottom = "BOTT",
                              depth = NULL, name = NULL) {
  resolve_vars(env_dat, c(surface, bottom, depth))

  difference <- env_dat[[surface]] - env_dat[[bottom]]

  if (!is.null(depth)) {
    # Guard against dividing by a zero or negative depth, which would produce
    # Inf or a sign flip rather than a missing value.
    divisor <- env_dat[[depth]]
    divisor[!is.na(divisor) & divisor <= 0] <- NA_real_
    difference <- difference / divisor
  }

  env_dat[[name %||% paste0(surface, "_", bottom, "_vgrad")]] <- difference
  env_dat
}

#' Temporal gradient of a covariate
#'
#' The rate of change since the previous calendar `by` is computed at each
#' location. That says how fast conditions are shifting, as distinct from what
#' they currently are. A water mass warming rapidly is a different habitat from
#' one sitting at the same temperature.
#'
#' The previous step is the one stamped exactly one `by` earlier, as in
#' [lag_covariate()]. A gap gives `NA` rather than a rate that quietly spans
#' two months. A step with no such predecessor, including the first, is `NA`.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param vars covariate columns to differentiate, or `NULL` for all of them
#' @param by the calendar unit to look back by, one of `"hour"`, `"day"`,
#'   `"month"` and `"year"`. It is required, with no default, for the reasons
#'   given in [lag_covariate()].
#' @param per time unit the rate is expressed in, one of `"hour"`, `"day"`,
#'   `"month"` and `"year"`. It defaults to `by`. A monthly lag gives the
#'   change per month exactly. Between months and years the conversion is by
#'   whole months. `by = "month", per = "year"` multiplies the monthly change
#'   by exactly 12. Any other pair divides by the actual elapsed days, using a
#'   mean month of 30.4375 days and a year of 365.25.
#' @param suffix suffix for the new columns
#' @return `env_dat` with a `<var>_tgrad` column per covariate
#' @examples
#' \dontrun{
#' env <- temporal_gradient(env, "SST", by = "month")                 # per month
#' env <- temporal_gradient(env, "SST", by = "month", per = "day")    # degrees C per day
#' }
#' @export
temporal_gradient <- function(env_dat, vars = NULL, by, per = by,
                              suffix = "_tgrad") {
  by <- calendar_unit(if (missing(by)) NULL else by, "temporal_gradient")
  per <- calendar_unit(per, "temporal_gradient")
  # No `kind` here on purpose: the lag_covariate() call below resolves the same
  # vars as "temporal" and issues the one warning. Setting it here too would
  # warn twice for a single user-facing call.
  vars <- resolve_vars(env_dat, vars)

  lagged <- lag_covariate(env_dat, vars, n = 1, by = by, suffix = "__prev")
  steps <- time_steps(env_dat)
  elapsed <- elapsed_per(steps, by, per)

  for (v in vars) {
    change <- lagged[[v]] - lagged[[paste0(v, "__prev")]]
    divisor <- elapsed[match_step_index(env_dat, steps)]
    env_dat[[paste0(v, suffix)]] <- change / divisor
  }
  env_dat
}

#' Elapsed time between each step and the one a calendar unit earlier
#'
#' @param steps a time-step table from `time_steps()`
#' @param by the calendar unit one step looks back by
#' @param per the unit the elapsed time is expressed in
#' @return numeric vector, one per step, and `NA` where there is no such step.
#'   It is exactly 1 when `per` equals `by`, and exactly 12 or 1/12 between
#'   months and years.
#' @keywords internal
elapsed_per <- function(steps, by, per) {
  source <- lag_source_step(steps, 1, by)
  if (identical(by, per)) return(ifelse(is.na(source), NA_real_, 1))

  # Between calendar months and years the conversion is exact: a step one month
  # back is 1/12 of a year whether the month had 28 days or 31. Counting days
  # would make a steady +1 a month read anywhere from 11.78 to 13.04 a year.
  calendar <- c("month", "year")
  if (by %in% calendar && per %in% calendar) {
    months <- if (identical(by, "year")) 12 else 1
    return(ifelse(is.na(source), NA_real_,
                  if (identical(per, "year")) months / 12 else months))
  }

  days <- step_time_days(steps)
  unit_days <- c(hour = 1 / 24, day = 1, month = 30.4375, year = 365.25)
  (days - days[source]) / unit_days[[per]]
}

#' Index of each row's time step within the ordered step table
#'
#' Rows with an `NA` time stamp are given no step. They are `NA` here and in
#' every column derived from them. See [undated_rows()].
#'
#' @param env_dat an `sf` POINT object
#' @param steps a time-step table from `time_steps()`
#' @return integer vector, one per row of `env_dat`, and `NA` for undated rows
#' @keywords internal
match_step_index <- function(env_dat, steps) {
  key_cols <- intersect(time_columns(), names(steps))
  key <- function(tbl) {
    keys <- do.call(paste, c(unname(tbl[key_cols]), sep = "-"))
    # paste() turns NA into the string "NA", which would match like any other.
    keys[undated_rows(tbl)] <- NA_character_
    keys
  }
  match(key(sf::st_drop_geometry(env_dat)), key(steps), incomparables = NA)
}
