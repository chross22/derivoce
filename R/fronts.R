#' Distance to the nearest front
#'
#' Fronts are where a covariate changes sharply over a short distance, and they
#' concentrate plankton. But the local gradient alone is a blunt predictor of
#' that: a station sitting in the middle of a smooth patch has a gradient of zero
#' whether the nearest front is 2 km away or 200 km away, and those are very
#' different places to be. Distance to the nearest front separates them.
#'
#' Fronts are identified by thresholding the covariate's horizontal gradient, then
#' the distance from every cell to the nearest front cell is computed with a
#' distance transform.
#'
#' @section Choosing the threshold:
#' `quantile` (the default route) calls a cell frontal if its gradient is in the
#' top fraction of the distribution — `0.9` means the strongest 10% of gradients.
#'
#' `scope` decides what that fraction is taken over, and the two answers mean
#' different things:
#'
#' \itemize{
#'   \item `"record"` (the default) takes one threshold across the whole time
#'     series, so "front" means the same physical sharpness in every month. Winter
#'     months with weak stratification may then contain no fronts at all — which is
#'     a real result, not a failure.
#'   \item `"step"` takes a separate threshold per time step, so every month has
#'     fronts by construction. Use this when the question is where the sharpest
#'     features are *this month*, and not whether this month has sharp features.
#' }
#'
#' Pass `threshold` instead to set an absolute gradient value, which is the right
#' choice when a physically meaningful cutoff is known.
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
#' @return `env_dat` with a distance-to-front column. Cells on a front are `0`. A
#'   time step containing no front is `NA` throughout, since "distance to nothing"
#'   has no value. Cells with no gradient are `NA` too: the outermost ring,
#'   where the central difference has no neighbours, and anywhere `var` is
#'   missing, which over a masked product is land. Whether those are near a
#'   front was never judged.
#' @references
#' Identifying fronts by thresholding a gradient field follows the standard
#' approach, of which Belkin and O'Reilly's is the reference implementation for
#' satellite SST and chlorophyll. Theirs adds a contextual median filter that
#' preserves front shape before the gradient is taken, which matters on noisy
#' satellite retrievals and less on a model field that is already smooth. What is
#' done here is the plain gradient threshold, with `scope` deciding whether the
#' threshold is one value for the record or one per time step.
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
#' With the default quantile threshold every field has fronts: a field of
#' uniform gradient scores about 9% of cells as frontal (`docs/audit.md`, item
#' 22). A physical `threshold` avoids this.
#'
#' Improvements are welcome: see [experimental_functions()].
#' @export
distance_to_front <- function(env_dat, var, threshold = NULL, quantile = 0.9,
                              scope = c("record", "step"), per = c("km", "m"),
                              name = NULL) {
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

  gradient_column <- paste0(var, "__front_grad")
  with_gradient <- horizontal_gradient(env_dat, var, per = per,
                                       suffix = "__front_grad")
  gradients <- with_gradient[[gradient_column]]

  record_threshold <- threshold %||% stats::quantile(gradients, quantile,
                                                      na.rm = TRUE, names = FALSE)

  steps <- time_steps(env_dat)
  result <- rep(NA_real_, nrow(env_dat))
  scale <- if (per == "km") 1000 else 1

  for (i in seq_len(nrow(steps))) {
    rows <- step_rows(env_dat, steps[i, ])
    step_gradients <- gradients[rows]

    cutoff <- if (!is.null(threshold) || scope == "record") {
      record_threshold
    } else {
      stats::quantile(step_gradients, quantile, na.rm = TRUE, names = FALSE)
    }

    result[rows] <- step_front_distance(with_gradient[rows, ], gradient_column,
                                        cutoff, scale)
  }

  env_dat[[unit_name(name, per, c(km = paste0(var, "_front_dist"),
                                  m = paste0(var, "_front_dist_m")))]] <- result
  env_dat
}

#' Distance to a contour of a covariate
#'
#' Distance from every point to the nearest place where a covariate crosses a
#' given value. Position relative to a contour is often what matters rather than
#' the value itself — plankton distributions track the shelf break, and "20 km
#' inshore of the 100 m isobath" locates that far better than "depth = 85 m" does.
#'
#' The contour is the line along which the field, interpolated linearly between
#' neighbouring cell centres, equals `level` (marching squares), so it is found
#' even though no cell sits exactly on it, and distances are measured to that
#' line rather than to the nearest cell it passes through. Distances are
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
#' Convenience wrapper on [distance_to_contour()] for depth contours, the most
#' common use.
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
#' Marching squares on the lattice of cell centres. Along every edge between
#' two neighbouring centres that lie on opposite sides of `level`, the crossing
#' is placed by linear interpolation; within each square of four centres the
#' crossings are joined into a segment. A square crossed on all four edges (a
#' saddle) is resolved by the mean of its corners, which decides whether the
#' two above-level corners are joined through the middle.
#'
#' Measuring to whole cells either side of the crossing, as was done before,
#' put the contour up to half a cell too close. Centres whose value equals
#' `level` exactly are returned as points as well, which is what locates a level
#' equal to the field's minimum or maximum: no edge crosses it there, but the
#' extreme cells are on it.
#'
#' Squares with a missing corner contribute no segment, since the field is not
#' known across them; their crossed edges still contribute their crossing
#' points.
#'
#' @param grid a one-layer `SpatRaster`
#' @param level the value being contoured
#' @param crs coordinate reference system for the result, as `sf::st_crs()`
#'   gives it
#' @return a list of `sfc` geometries in `crs`: `lines`, a
#'   MULTILINESTRING or `NULL`, and `points`, a MULTIPOINT or `NULL`. `NULL`
#'   altogether when the level is found nowhere.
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
  if (all(is.na(gradients)) || !any(gradients >= cutoff, na.rm = TRUE)) {
    return(rep(NA_real_, nrow(points)))
  }

  grid <- rasterize_step(points, gradient_column)
  # terra::distance() measures from NA cells to the nearest non-NA cell, so the
  # fronts are what must be left non-NA.
  fronts <- terra::ifel(grid >= cutoff, 1, NA)

  distances <- terra::distance(fronts)
  # terra::distance() fills every NA cell, including those with no gradient at
  # all, so they are put back: a distance from land or from the undifferentiable
  # outer ring would read as a measurement.
  distances <- terra::mask(distances, grid)
  terra::extract(distances, sf::st_coordinates(points))[, 1] / scale
}
