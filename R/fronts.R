#' Distance to the nearest front
#'
#' Fronts are where a covariate changes sharply over a short distance. They
#' concentrate plankton. The local gradient alone is a blunt predictor of that.
#' For example, a station sitting in the middle of a smooth patch has a
#' gradient of zero whether the nearest front is 2 km away or 200 km away.
#' Those are very different places to be. Distance to the nearest front
#' separates them.
#'
#' Fronts are identified by thresholding the covariate's horizontal gradient.
#' The distance from every cell to the nearest front cell is then computed with
#' a distance transform.
#'
#' @section Choosing the threshold:
#' `quantile`, the default route, calls a cell frontal if its gradient is in
#' the top fraction of the distribution. `0.9` means the strongest 10% of
#' gradients.
#'
#' `scope` decides what that fraction is taken over. The two answers mean
#' different things:
#'
#' \itemize{ \item `"record"`, the default, takes one threshold across the
#' whole time series. "Front" then means the same physical sharpness in every
#' month. Winter months with weak stratification may contain no fronts at all.
#' That is a real result rather than a failure. \item `"step"` takes a separate
#' threshold per time step. Every month with any gradient contrast then has
#' fronts. This is the scope to use when the question is where the sharpest
#' features are *this month*, rather than whether this month has sharp
#' features. }
#'
#' A quantile on its own always selects some cells. It finds fronts in a field
#' that has none. On a smooth ramp it called the steepest tenth of the field
#' frontal. The quantile cutoff is raised to a floor. With `min_gradient =
#' NULL`, the default, the floor is 1.5 times the median gradient over the same
#' scope. On a smooth ramp, whose steepest cells are within a few percent of
#' its median, nothing reaches that floor. No cell is frontal. The function
#' warns. A field with real fronts, or even a smooth random field without them,
#' has a 90th percentile well above 1.5 times its median. Its result is
#' unchanged. A number for `min_gradient` sets the floor as an absolute
#' gradient instead. `min_gradient = 0` gives the plain quantile rule. No
#' absolute default is set. The meaningful value depends on the variable and
#' its units.
#'
#' Pass `threshold` instead to set an absolute gradient value. That is the
#' right choice where a physically meaningful cutoff is known. A gradient of
#' exactly zero is never frontal, whatever the cutoff.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param var covariate whose gradient defines the fronts
#' @param threshold absolute gradient value at or above which a cell is
#'   frontal, in units of `var` per `per` (so 0.05 with SST in degrees C and the
#'   default `per = "km"` is 0.05 degrees C per km; with `per = "m"` the same
#'   front is 5e-5). Takes precedence over `quantile` when given
#' @param quantile fraction of the gradient distribution treated as frontal
#' @param scope `"record"` or `"step"`; see above
#' @param per distance unit for the result: `"km"` (default) or `"m"`. Also the
#'   distance unit of the gradient that `threshold` is compared against
#' @param name name for the new column. `NULL` gives `<var>_front_dist` per km
#'   and `<var>_front_dist_m` per metre; either is refused for the other unit
#' @param min_gradient floor on the frontal cutoff, in the units of
#'   `threshold`. `NULL` (the default) uses 1.5 times the median gradient when
#'   the cutoff comes from `quantile`, and no floor with `threshold`; `0` gives
#'   the plain quantile rule. See "Choosing the threshold"
#' @return `env_dat` with a distance-to-front column. Cells on a front are `0`.
#'   A time step containing no front is `NA` throughout. A distance to nothing
#'   has no value. Cells with no gradient are `NA` as well. Those are the
#'   outermost ring, where the central difference has no neighbours, and
#'   anywhere `var` is missing, which over a masked product is land. Whether
#'   those cells are near a front was never judged.
#' @references Identifying fronts by thresholding a gradient field follows the
#'   standard approach. Belkin and O'Reilly's is the reference implementation
#'   for satellite SST and chlorophyll. Theirs adds a contextual median filter
#'   that preserves front shape before the gradient is taken. That matters on
#'   noisy satellite retrievals and matters less on a model field that is
#'   already smooth. What is done here is the plain gradient threshold, with
#'   `scope` deciding whether the threshold is one value for the record or one
#'   per time step.
#'
#' Belkin IM, O'Reilly JE (2009). An algorithm for oceanic front detection in
#' chlorophyll and SST satellite imagery. *Journal of Marine Systems* **78**(3),
#' 319-326. \doi{10.1016/j.jmarsys.2008.11.018}
#' @examples
#' \dontrun{
#' # Distance to the sharpest 10% of thermal gradients
#' env <- distance_to_front(env, "SST")
#' # A physically defined front: 0.05 degrees C per km. `threshold` is in units
#' # of `var` per `per`, so in metres the same front is 5e-5 degrees C per m.
#' env <- distance_to_front(env, "SST", threshold = 0.05)
#' env <- distance_to_front(env, "SST", threshold = 5e-5, per = "m")
#' }
#' @section Experimental:
#' Fronts are a plain gradient threshold, without the contextual filtering of
#' Belkin and O'Reilly (2009). The default contrast floor of 1.5 times the
#' median gradient is a heuristic chosen on synthetic fields, not calibrated
#' against an observed front climatology.
#'
#' Improvements are welcome. See [experimental_functions()].
#' @export
distance_to_front <- function(env_dat, var, threshold = NULL, quantile = 0.9,
                              scope = c("record", "step"), per = c("km", "m"),
                              name = NULL, min_gradient = NULL) {
  experimental("distance_to_front")
  scope <- match.arg(scope)
  per <- match.arg(per)
  # No `kind` here on purpose: the horizontal_gradient() call below resolves the
  # same var as "spatial" and issues the one warning.
  resolve_vars(env_dat, var)

  if (!is.null(threshold) && threshold <= 0) {
    stop("threshold must be positive; a gradient magnitude is never negative.",
         call. = FALSE)
  }
  if (is.null(threshold) && (quantile <= 0 || quantile >= 1)) {
    stop("quantile must be strictly between 0 and 1.", call. = FALSE)
  }

  check_min_gradient(min_gradient)

  gradient_column <- paste0(var, "__front_grad")
  with_gradient <- horizontal_gradient(env_dat, var, per = per,
                                       suffix = "__front_grad")
  gradients <- with_gradient[[gradient_column]]

  steps <- time_steps(env_dat)
  rows_by_step <- lapply(seq_len(nrow(steps)),
                         function(i) step_rows(env_dat, steps[i, ]))
  cutoffs <- front_cutoffs(gradients, rows_by_step, threshold, quantile, scope,
                           min_gradient)
  warn_no_contrast("distance_to_front", cutoffs$flat, scope, quantile,
                   "are NA")

  result <- rep(NA_real_, nrow(env_dat))
  scale <- if (per == "km") 1000 else 1

  for (i in seq_len(nrow(steps))) {
    rows <- rows_by_step[[i]]
    result[rows] <- step_front_distance(with_gradient[rows, ], gradient_column,
                                        cutoffs$cutoff[i], scale)
  }

  env_dat[[unit_name(name, per, c(km = paste0(var, "_front_dist"),
                                  m = paste0(var, "_front_dist_m")))]] <- result
  env_dat
}

#' Distance to a contour of a covariate
#'
#' The distance is measured from every point to the nearest place where a
#' covariate crosses a given value. Position relative to a contour is often
#' what matters rather than the value itself. For example, plankton
#' distributions track the shelf break. "20 km inshore of the 100 m isobath"
#' locates that far better than "depth = 85 m" does.
#'
#' The contour is the line along which the field, interpolated linearly between
#' neighbouring cell centres, equals `level` (marching squares). It is found
#' even though no cell sits exactly on it. Distances are measured to that line
#' rather than to the nearest cell it passes through. Distances are
#' great-circle, from each point's own position. A level equal to the field's
#' minimum or maximum is located at the cells that take that value.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param var covariate whose contours are wanted
#' @param levels one or more values to contour
#' @param per distance unit for the result: `"km"` (default) or `"m"`
#' @param prefix stem for the new column names; defaults to `var`
#' @return `env_dat` with one distance column per level. A level lying entirely
#'   outside the covariate's range in a time step gives `NA` for that step.
#'   Points where the covariate itself is `NA` still get a distance, since the
#'   contour's position is known even where the field is not.
#' @examples
#' \dontrun{
#' # Distance to the shelf break and two other isobaths
#' env <- distance_to_contour(env, "DEPTH", levels = c(50, 100, 200))
#' # -> DEPTH_dist_50, DEPTH_dist_100, DEPTH_dist_200
#'
#' # Works on any field: distance to the 10 degree isotherm
#' env <- distance_to_contour(env, "SST", levels = 10)
#' }
#' @export
distance_to_contour <- function(env_dat, var, levels, per = c("km", "m"),
                                prefix = NULL) {
  per <- match.arg(per)
  resolve_vars(env_dat, var, kind = "spatial")

  if (length(levels) == 0 || any(!is.finite(levels))) {
    stop("levels must be one or more finite values.", call. = FALSE)
  }

  steps <- time_steps(env_dat)
  scale <- if (per == "km") 1000 else 1
  prefix <- prefix %||% var

  for (level in levels) {
    result <- rep(NA_real_, nrow(env_dat))

    for (i in seq_len(nrow(steps))) {
      rows <- step_rows(env_dat, steps[i, ])
      points <- env_dat[rows, ]
      values <- points[[var]]

      # The contour has to be bracketed by the data; a level outside the range
      # entirely has no location in this time step.
      if (all(is.na(values)) || level < min(values, na.rm = TRUE) ||
          level > max(values, na.rm = TRUE)) {
        next
      }

      grid <- rasterize_step(points, var)
      contour <- contour_geometry(grid, level, sf::st_crs(points))
      if (is.null(contour)) next

      result[rows] <- distance_to_geometry(points, contour) / scale
    }

    env_dat[[paste0(prefix, "_dist_", level)]] <- result
  }
  env_dat
}

#' Distance to isobaths
#'
#' This is a convenience wrapper on [distance_to_contour()] for depth contours.
#' Those are the most common use.
#'
#' @param env_dat an `sf` POINT object carrying a depth column.
#'   `datamatch::attach_bathymetry()` adds one, named `DEPTH`.
#' @param depth name of the depth column, as a positive magnitude
#' @param levels isobaths to measure to, in the units of `depth`
#' @param per distance unit for the result
#' @return `env_dat` with one distance column per isobath
#' @examples
#' \dontrun{
#' bathy <- datamatch::fetch_bathymetry(bounding_box = bb)
#' env <- datamatch::attach_bathymetry(env, bathy, "DEPTH")
#' env <- distance_to_isobath(env, levels = c(50, 100, 200))
#' }
#' @export
distance_to_isobath <- function(env_dat, depth = "DEPTH",
                                levels = c(50, 100, 200), per = c("km", "m")) {
  distance_to_contour(env_dat, depth, levels, per = match.arg(per),
                      prefix = "isobath")
}

#' The contour line of a gridded field at one level
#'
#' The contour is traced by marching squares on the lattice of cell centres.
#' Along every edge between two neighbouring centres that lie on opposite sides
#' of `level`, the crossing is placed by linear interpolation. Within each
#' square of four centres the crossings are joined into a segment. A square
#' crossed on all four edges is a saddle. It is resolved by the mean of its
#' corners. That mean decides whether the two above-level corners are joined
#' through the middle.
#'
#' Measuring to whole cells either side of the crossing, as was done before,
#' put the contour up to half a cell too close. Centres whose value equals
#' `level` exactly are returned as points as well. That is what locates a level
#' equal to the field's minimum or maximum. No edge crosses the level there.
#' The extreme cells are on it.
#'
#' Squares with a missing corner contribute no segment. The field is not known
#' across them. Their crossed edges still contribute their crossing points.
#'
#' @param grid a one-layer `SpatRaster`
#' @param level the value being contoured
#' @param crs coordinate reference system for the result, as `sf::st_crs()`
#'   gives it
#' @return a list of `sfc` geometries in `crs`, holding `lines`, a
#'   MULTILINESTRING or `NULL`, and `points`, a MULTIPOINT or `NULL`. The
#'   result is `NULL` altogether when the level is found nowhere.
#' @keywords internal
contour_geometry <- function(grid, level, crs) {
  z <- terra::as.matrix(grid, wide = TRUE)
  ny <- nrow(z)
  nx <- ncol(z)
  x <- terra::xFromCol(grid, seq_len(nx))
  y <- terra::yFromRow(grid, seq_len(ny))
  above <- z >= level

  # Crossing points on each edge, as fractions along it. NA where the edge is
  # not crossed, including where either end is missing.
  crossing <- function(a, b, above_a, above_b) {
    t <- (level - a) / (b - a)
    t[!(above_a != above_b) | is.na(above_a != above_b)] <- NA_real_
    t
  }
  # Horizontal edges join (r, c) to (r, c + 1); vertical ones (r, c) to (r + 1, c).
  th <- crossing(z[, -nx, drop = FALSE], z[, -1, drop = FALSE],
                 above[, -nx, drop = FALSE], above[, -1, drop = FALSE])
  tv <- crossing(z[-ny, , drop = FALSE], z[-1, , drop = FALSE],
                 above[-ny, , drop = FALSE], above[-1, , drop = FALSE])

  # `0 * t` carries the NA of an uncrossed edge into the coordinate that does
  # not vary along it.
  hx <- matrix(x[-nx], ny, nx - 1, byrow = TRUE) + th * diff(x)[1]
  hy <- matrix(y, ny, nx - 1) + 0 * th
  vx <- matrix(x, ny - 1, nx, byrow = TRUE) + 0 * tv
  vy <- matrix(y[-ny], ny - 1, nx) + tv * diff(y)[1]

  crossed <- rbind(cbind(hx[!is.na(th)], hy[!is.na(th)]),
                   cbind(vx[!is.na(tv)], vy[!is.na(tv)]))
  exact <- which(z == level, arr.ind = TRUE)
  on_level <- rbind(crossed, cbind(x[exact[, 2]], y[exact[, 1]]))

  # Segments, one square at a time but vectorised over squares. Each square's
  # four edges, in the order top, right, bottom, left, with r the northern row.
  r <- rep(seq_len(ny - 1), times = nx - 1)
  c <- rep(seq_len(nx - 1), each = ny - 1)
  ex <- cbind(hx[cbind(r, c)], vx[cbind(r, c + 1)], hx[cbind(r + 1, c)], vx[cbind(r, c)])
  ey <- cbind(hy[cbind(r, c)], vy[cbind(r, c + 1)], hy[cbind(r + 1, c)], vy[cbind(r, c)])
  corners <- cbind(z[cbind(r, c)], z[cbind(r, c + 1)], z[cbind(r + 1, c + 1)],
                   z[cbind(r + 1, c)])
  hit <- !is.na(ex)
  count <- rowSums(hit)
  complete <- stats::complete.cases(corners)

  segments <- list()
  pairs <- which(count == 2 & complete)
  if (length(pairs) > 0) {
    from <- cbind(pairs, max.col(hit[pairs, , drop = FALSE], ties.method = "first"))
    to <- cbind(pairs, max.col(hit[pairs, , drop = FALSE], ties.method = "last"))
    segments <- lapply(seq_along(pairs), function(k) {
      rbind(c(ex[from][k], ey[from][k]), c(ex[to][k], ey[to][k]))
    })
  }

  # Saddles. Corners are ordered top-left, top-right, bottom-right,
  # bottom-left, so corner k sits between edges k and k - 1 (mod 4). Each
  # corner on the other side of the level from the square's mean is cut off
  # by a segment across its two edges.
  for (s in which(count == 4 & complete)) {
    centre_above <- mean(corners[s, ]) >= level
    for (k in which((corners[s, ] >= level) != centre_above)) {
      edges <- c(k, (k + 2) %% 4 + 1)
      segments[[length(segments) + 1]] <- cbind(ex[s, edges], ey[s, edges])
    }
  }

  # A segment whose two crossings coincide at a centre equal to the level has
  # no length, and that centre is already among the points.
  segments <- Filter(function(m) any(m[1, ] != m[2, ]), segments)

  if (nrow(on_level) == 0) return(NULL)
  list(
    lines = if (length(segments) > 0) {
      sf::st_sfc(sf::st_multilinestring(segments), crs = crs)
    },
    points = sf::st_sfc(sf::st_multipoint(on_level), crs = crs)
  )
}

#' Distance from points to a contour's geometry
#'
#' @param points an `sf` POINT object
#' @param contour a list from [contour_geometry()]
#' @return numeric vector of distances, in metres
#' @keywords internal
distance_to_geometry <- function(points, contour) {
  distance <- as.numeric(sf::st_distance(points, contour$points))
  if (!is.null(contour$lines)) {
    distance <- pmin(distance, as.numeric(sf::st_distance(points, contour$lines)))
  }
  distance
}

#' Distance to the nearest frontal cell within one time step
#'
#' @param points an `sf` POINT object for a single time step, carrying a
#'   gradient column
#' @param gradient_column name of the gradient column
#' @param cutoff gradient value at or above which a cell is frontal
#' @param scale divisor converting metres to the requested unit
#' @return numeric vector of distances, one per point
#' @keywords internal
step_front_distance <- function(points, gradient_column, cutoff, scale) {
  gradients <- points[[gradient_column]]
  if (is.na(cutoff) || !any(is_frontal(gradients, cutoff), na.rm = TRUE)) {
    return(rep(NA_real_, nrow(points)))
  }

  grid <- rasterize_step(points, gradient_column)
  # terra::distance() measures from NA cells to the nearest non-NA cell, so the
  # fronts are what must be left non-NA.
  fronts <- terra::ifel(grid >= cutoff & grid > 0, 1, NA)

  distances <- terra::distance(fronts)
  # terra::distance() fills every NA cell, including those with no gradient at
  # all, so they are put back: a distance from land or from the undifferentiable
  # outer ring would read as a measurement.
  distances <- terra::mask(distances, grid)
  terra::extract(distances, sf::st_coordinates(points))[, 1] / scale
}

# How far the frontal cutoff must stand above the median gradient by default.
#
# A quantile always selects some cells, so on its own it finds fronts in a field
# that has none. On a smooth ramp the 90th percentile of the gradient is within
# a few percent of the median; in a smooth random field with no front it is
# about 1.8 times the median (a Rayleigh-distributed magnitude); a field with
# real fronts has a heavier tail still. 1.5 rejects the first and leaves the
# other two as they were.
front_contrast <- 1.5

#' Whether a gradient is frontal under a cutoff
#'
#' A gradient of exactly zero is never frontal, even when the cutoff is zero
#' because most of the field is flat.
#'
#' @param gradients numeric vector of gradient magnitudes
#' @param cutoff the cutoff
#' @return logical vector, `NA` where the gradient is
#' @keywords internal
is_frontal <- function(gradients, cutoff) gradients >= cutoff & gradients > 0

#' Validate `min_gradient`
#'
#' @param min_gradient `NULL` or a single non-negative number
#' @return invisible `NULL`
#' @keywords internal
check_min_gradient <- function(min_gradient) {
  if (!is.null(min_gradient) &&
      (!is.numeric(min_gradient) || length(min_gradient) != 1 ||
       !is.finite(min_gradient) || min_gradient < 0)) {
    stop("`min_gradient` must be NULL or a single non-negative number, in ",
         "units of `var` per `per`.", call. = FALSE)
  }
  invisible(NULL)
}

#' The frontal cutoff for each time step
#'
#' Shared by [distance_to_front()] and [front_frequency()]. A cell frontal in
#' one is frontal in the other.
#'
#' With `threshold`, the cutoff is `threshold`, raised to `min_gradient` if
#' that is larger. Otherwise it is the `quantile` of the gradient over the
#' record or the step, raised to a floor. That floor is `min_gradient` when it
#' is given and otherwise `front_contrast` (1.5) times the median gradient over
#' the same scope.
#'
#' @param gradients numeric vector of gradient magnitudes, one per row
#' @param rows_by_step list of row indices, one element per time step
#' @param threshold explicit cutoff, or `NULL`
#' @param quantile quantile used when `threshold` is `NULL`
#' @param scope `"record"` or `"step"`
#' @param min_gradient absolute floor, or `NULL` for the relative default
#' @return list with `cutoff`, one per step, and `flat`, `TRUE` for each step
#'   where the default floor raised the cutoff above every gradient, so that a
#'   front the quantile alone would have reported was not
#' @keywords internal
front_cutoffs <- function(gradients, rows_by_step, threshold, quantile, scope,
                          min_gradient) {
  cutoff_for <- function(values) {
    if (all(is.na(values))) return(c(NA_real_, 0))
    if (!is.null(threshold)) return(c(max(threshold, min_gradient %||% 0), 0))
    q <- stats::quantile(values, quantile, na.rm = TRUE, names = FALSE)
    floor <- min_gradient %||% (front_contrast * stats::median(values, na.rm = TRUE))
    c(max(q, floor), is.null(min_gradient) && floor > q)
  }

  n <- length(rows_by_step)
  if (!is.null(threshold) || scope == "record") {
    one <- cutoff_for(gradients)
    cutoff <- rep(one[1], n)
    raised <- rep(one[2] == 1, n)
  } else {
    each <- vapply(rows_by_step, function(rows) cutoff_for(gradients[rows]),
                   numeric(2))
    cutoff <- each[1, ]
    raised <- each[2, ] == 1
  }

  found <- vapply(seq_len(n), function(i) {
    any(is_frontal(gradients[rows_by_step[[i]]], cutoff[i]), na.rm = TRUE)
  }, logical(1))

  list(cutoff = cutoff, flat = raised & !found)
}

#' Warn when the contrast floor removed every front from a step
#'
#' @param fn calling function, for the message
#' @param flat logical, one per time step, from [front_cutoffs()]
#' @param scope `"record"` or `"step"`
#' @param quantile the quantile in use
#' @param outcome what happens to those steps' values, for the message
#' @return invisible `NULL`
#' @keywords internal
warn_no_contrast <- function(fn, flat, scope, quantile, outcome) {
  if (!any(flat)) return(invisible(NULL))
  where <- if (scope == "record") "over the record" else
    paste0("in ", sum(flat), " of ", length(flat), " time steps")
  warning(
    fn, "(): no gradient stands out from the background ", where, ". The ",
    100 * quantile, "% quantile of the gradient is less than ", front_contrast,
    " times its median,\n  as on a smooth ramp, and no cell reaches that ",
    "level, so no cell is frontal and those steps ", outcome, ".\n  Pass ",
    "`min_gradient` to set the floor as an absolute gradient, or ",
    "`min_gradient = 0` for the plain quantile rule.",
    call. = FALSE
  )
  invisible(NULL)
}
