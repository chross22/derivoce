#' @keywords internal
"_PACKAGE"

#' Time-step columns that are not covariates
#'
#' @keywords internal
time_columns <- function() c("YEAR", "MONTH", "DAY", "HOUR")

#' Numeric time of each step, in days, including the hour when there is one
#'
#' `HOUR` arrives with sub-daily fetches, such as `accessCCMP(frequency =
#' "6hourly")` and `accessHYCOM(frequency = "3hourly")`. It is absent
#' otherwise. Every place that turns the time columns into a number goes
#' through here, so that hourly steps are distinct instants rather than
#' duplicates of their day. Duplicate times would collapse steps. In the
#' Lagrangian functions they would corrupt the interpolation between velocity
#' fields.
#'
#' @param tbl a data frame carrying the time columns
#' @return numeric days, with an hour fraction when `HOUR` is present
#' @keywords internal
step_time_days <- function(tbl) {
  days <- as.numeric(as.Date(paste(tbl$YEAR, tbl$MONTH, tbl$DAY, sep = "-")))
  if ("HOUR" %in% names(tbl)) days + tbl$HOUR / 24 else days
}

#' Covariate column names in an environmental data object
#'
#' This function is deliberately internal and a deliberate duplicate of
#' `datamatch::covariate_columns()`, which is identical. Exporting it would
#' mask datamatch's whenever both packages are attached, for no gain. Callers
#' who want it have it from datamatch already. It is not imported from there
#' because datamatch is a suggested rather than a hard dependency. Everything
#' in this package operates on the *shape* datamatch's access functions return
#' rather than on datamatch itself. An object of that shape from any source
#' works. That shape is common to `accessCopernicus()`, `accessHYCOM()`,
#' `accessCCMP()`, `accessFVCOM()` and `accessERDDAP()`, and to anything else
#' that produces one row per location and time step.
#'
#' `<var>_source` is included and `<var>_depth` is not, matching
#' `datamatch::covariate_columns()`. A source tag travels with the variable it
#' describes and survives resampling as a categorical. A depth is the model
#' level a derived bottom value was taken from. The mean of two of those is not
#' the depth any value came from. `.datamatch_source` is datamatch's internal
#' per-row tag and is never data.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @return character vector of covariate column names
#' @keywords internal
covariate_columns <- function(env_dat) {
  candidates <- setdiff(names(env_dat),
                        c(time_columns(), attr(env_dat, "sf_column")))
  candidates[!is_bookkeeping_column(candidates)]
}

#' Columns that are bookkeeping rather than data
#'
#' This function is kept identical to `datamatch::is_bookkeeping_column()`. It
#' is duplicated rather than imported for the same reason `covariate_columns()`
#' is. This package works on the shape datamatch returns rather than on
#' datamatch.
#'
#' @param names <char> column names to inspect
#' @return <logical> one per name
#' @keywords internal
is_bookkeeping_column <- function(names) {
  grepl("_depth$", names) | names == ".datamatch_source"
}

#' Every column a deposited table should describe
#'
#' This set is wider than [covariate_columns()], and deliberately so.
#' `<var>_depth` must not be derived from or resampled as though it were a
#' measurement. An archive still has to say what it is.
#' `datamatch::write_eml()` documents it with metres as its unit rather than
#' leaving a column in the deposited table with nothing describing it. Only
#' datamatch's internal per-row tag is left out. It does not survive
#' `matchData()` to reach a deposit at all.
#'
#' @param env_dat an `sf` POINT object
#' @return character vector of column names
#' @keywords internal
documented_columns <- function(env_dat) {
  candidates <- setdiff(names(env_dat),
                        c(time_columns(), attr(env_dat, "sf_column")))
  candidates[candidates != ".datamatch_source"]
}

#' Split environmental data into its time steps
#'
#' Rows with `NA` in any time column never form a step. See [undated_rows()].
#'
#' @param env_dat an `sf` POINT object with `YEAR`/`MONTH`/`DAY` columns
#' @return a data frame of unique time steps, ordered chronologically
#' @keywords internal
time_steps <- function(env_dat) {
  present <- intersect(time_columns(), names(env_dat))
  dated <- !undated_rows(env_dat)
  steps <- unique(sf::st_drop_geometry(env_dat)[dated, present, drop = FALSE])
  steps <- steps[do.call(order, steps[present]), , drop = FALSE]
  rownames(steps) <- NULL
  steps
}

#' Row indices belonging to one time step
#'
#' @param env_dat an `sf` POINT object
#' @param step a one-row data frame with `YEAR`/`MONTH`/`DAY`
#' @return integer vector of row indices
#' @keywords internal
step_rows <- function(env_dat, step) {
  match_all <- env_dat$YEAR == step$YEAR & env_dat$MONTH == step$MONTH &
    env_dat$DAY == step$DAY
  if ("HOUR" %in% names(step)) match_all <- match_all & env_dat$HOUR == step$HOUR
  which(match_all)
}

#' Rasterize one time step's points onto their own grid
#'
#' Spatial derivatives are only defined on a grid. The points have to be put
#' back onto one. Gridded ocean products come as a regular lon/lat lattice.
#' datamatch's access functions flatten that lattice to points without moving
#' them. The grid can be recovered exactly from the unique coordinates.
#' Copernicus, HYCOM, CCMP and most ERDDAP grids are of that kind.
#'
#' An unstructured mesh is not. `datamatch::accessFVCOM()` returns one row per
#' mesh node. Those nodes are irregularly spaced by design. That is the point
#' of a mesh, since resolution follows the coastline rather than a lattice.
#'
#' Irregular points are rejected rather than interpolated, whether they come
#' from a mesh or from scattered observations. Silently gridding them would
#' produce a gradient field that looks plausible and is mostly interpolation
#' artifact. The derivations that need no lattice work on a mesh unchanged.
#' Those are every temporal one, together with [distance_to_shore()] and
#' [box_anomaly()].
#'
#' A lattice missing whole columns or rows in a step, as a land mask or a
#' cropped fetch leaves it, is still a lattice. The missing cells are left
#' `NA`. See [lattice_axis()]. Points with no CRS are an error. So is a
#' location appearing twice in the step.
#'
#' @param points an `sf` POINT object for a single time step
#' @param vars covariate columns to include as layers
#' @return a `terra::SpatRaster` with one layer per variable
#' @keywords internal
rasterize_step <- function(points, vars) {
  check_crs(points)
  # Two rows at one location would both be written to the same cell, and the
  # last would win without a word.
  check_unique_locations(points)

  coords <- sf::st_coordinates(points)
  lon <- sort(unique(coords[, 1]))
  lat <- sort(unique(coords[, 2]))

  if (length(lon) < 2 || length(lat) < 2) {
    stop("A time step has fewer than two distinct longitudes or latitudes, ",
         "so no spatial gradient can be computed from it.", call. = FALSE)
  }
  lon_axis <- lattice_axis(lon)
  lat_axis <- lattice_axis(lat)
  if (is.null(lon_axis) || is.null(lat_axis)) {
    stop("Points are not on a regular lon/lat grid, so spatial derivatives are ",
         "not well defined.",
         "\n  Regular products -- Copernicus, HYCOM, CCMP, most ERDDAP grids -- ",
         "satisfy this. An unstructured\n  mesh does not: datamatch's ",
         "accessFVCOM() returns one row per mesh node, and the nodes are ",
         "spaced\n  irregularly by design. Scattered observations do not ",
         "either.",
         "\n  Regrid first with datamatch::upscale_grid() or downscale_grid(), ",
         "or use the derivations that\n  need no lattice: every temporal one ",
         "works here, as do distance_to_shore() and box_anomaly().",
         call. = FALSE)
  }

  # The raster is built from the lattice's dimensions rather than handed the raw
  # coordinates, because terra::rast(type = "xyz") runs its own regularity check
  # and rejects the same float32 quantisation that lattice_axis() has just
  # decided to tolerate. Constructing the grid explicitly puts the two in
  # agreement. A column or row absent from this step is a gap in the lattice,
  # not an irregularity: its cells are left NA.
  nx <- lon_axis$n
  ny <- lat_axis$n
  dx <- lon_axis$spacing
  dy <- lat_axis$spacing

  grid <- terra::rast(
    nrows = ny, ncols = nx,
    xmin = min(lon) - dx / 2, xmax = min(lon) + (nx - 1) * dx + dx / 2,
    ymin = min(lat) - dy / 2, ymax = min(lat) + (ny - 1) * dy + dy / 2,
    crs = sf::st_crs(points)$wkt, nlyrs = length(vars)
  )

  # terra numbers rows from the top, so the northernmost latitude is row 1.
  column <- lon_axis$position[match(coords[, 1], lon)] + 1
  row <- ny - lat_axis$position[match(coords[, 2], lat)]
  cell <- (row - 1) * nx + column

  values <- sf::st_drop_geometry(points)[vars]
  for (i in seq_along(vars)) {
    layer <- rep(NA_real_, nx * ny)
    layer[cell] <- as.numeric(values[[vars[i]]])
    grid[[i]] <- layer
  }
  names(grid) <- vars
  grid
}

#' Check whether coordinates are evenly spaced
#'
#' The tolerance has to clear the quantisation in the coordinates themselves.
#' Copernicus stores longitude and latitude as **float32**, whose spacing near
#' 67 degrees resolves to about 8e-6. A nominally uniform 1/12-degree grid
#' arrives with spacings varying by around 1e-4 of a cell. That is a property
#' of the file format rather than of the grid. A tolerance tight enough to
#' reject it rejects every real Copernicus download.
#'
#' A tolerance of 1e-3 of a cell is loose enough for that and still far tighter
#' than any genuine irregularity. Scattered observations and mesh nodes sit at
#' positions that are off a whole number of cells by order one.
#'
#' A lattice with a missing row or column is still a lattice. The values only
#' have to sit on whole multiples of one spacing rather than at every multiple.
#' A gap of two or three cells is accepted. Its cells are left `NA` by
#' [rasterize_step()]. A gap that is not a whole number of cells is rejected.
#'
#' @param values sorted unique coordinate values
#' @param tolerance tolerance, as a fraction of one cell
#' @return `TRUE` if the values lie on a lattice within tolerance
#' @keywords internal
is_regular <- function(values, tolerance = 1e-3) {
  !is.null(lattice_axis(values, tolerance))
}

#' Recover one axis of a lattice from the coordinates present on it
#'
#' The spacing is first estimated from the smallest positive gap, which on a
#' lattice with missing columns is still one cell, as the median of the gaps
#' within half a cell of it. It is then refined to the full extent divided by
#' the whole number of cells it spans. float32 noise in single gaps then does
#' not set the spacing for all of them. Each value must then sit within
#' `tolerance` of a whole number of cells from the first.
#'
#' @param values sorted unique coordinate values
#' @param tolerance tolerance, as a fraction of one cell
#' @return `NULL` if the values are not on a lattice, and otherwise a list with
#'   the cell `spacing`, the number of cells `n` from first to last value
#'   inclusive, and each value's 0-based `position` along the axis
#' @keywords internal
lattice_axis <- function(values, tolerance = 1e-3) {
  if (length(values) < 2) return(NULL)
  gaps <- diff(values)
  smallest <- min(gaps)
  if (!is.finite(smallest) || smallest <= 0) return(NULL)
  one_cell <- stats::median(gaps[gaps < 1.5 * smallest])

  span <- values[length(values)] - values[1]
  cells <- round(span / one_cell)
  # More cells than a gridded product could plausibly hold means the smallest
  # gap is not a cell at all: two scattered points happened to lie close.
  if (cells > 100 * length(values)) return(NULL)
  spacing <- span / cells

  offset <- (values - values[1]) / spacing
  if (max(abs(offset - round(offset))) > tolerance) return(NULL)
  list(spacing = spacing, n = cells + 1, position = round(offset))
}

#' Apply a raster-valued function to every time step
#'
#' The split, rasterize, compute and join cycle that each spatial derivative
#' shares is handled here. Those functions then only have to say what to do to
#' one raster.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param vars covariate columns the function needs
#' @param fun a function taking a `SpatRaster` and returning a `SpatRaster`
#'   whose layer names become the new columns
#' @return `env_dat` with the returned layers added as columns
#' @keywords internal
per_time_step <- function(env_dat, vars, fun) {
  steps <- time_steps(env_dat)
  new_columns <- NULL

  for (i in seq_len(nrow(steps))) {
    rows <- step_rows(env_dat, steps[i, ])
    points <- env_dat[rows, ]

    # Forced before `fun` sees it: passed as a promise, a rasterize_step()
    # failure surfaces from inside terra as "error in evaluating the argument
    # 'x'", which buries the explanation of what was actually wrong with the
    # input.
    grid <- rasterize_step(points, vars)
    derived <- fun(grid)
    sampled <- terra::extract(derived, sf::st_coordinates(points))

    if (is.null(new_columns)) {
      new_columns <- matrix(NA_real_, nrow = nrow(env_dat), ncol = ncol(sampled),
                            dimnames = list(NULL, names(sampled)))
    }
    new_columns[rows, ] <- as.matrix(sampled)
  }

  for (column in colnames(new_columns)) {
    env_dat[[column]] <- new_columns[, column]
  }
  env_dat
}

#' Check that requested covariates exist and can be operated on
#'
#' There are three checks, deliberately of different severities.
#'
#' A **missing** column is an error. Nothing can be done with it.
#'
#' A **non-numeric** column is an error when named explicitly. A factor cannot
#' be differentiated or summed. The request cannot be honoured. It is skipped
#' silently when `vars = NULL` swept it up. A caller who did not name
#' `CHL_source` did not mean it. Failing the whole call over a column they
#' never asked for would make the `NULL` default unusable on any object that
#' has been through `datamatch::fill_satellite_gaps()`.
#'
#' A **degenerate** column raises only a warning. Such a column is static where
#' the operation is temporal, or spatially uniform where it is spatial. The
#' computation is well defined. The caller may have meant it. See
#' [warn_degenerate()].
#'
#' @param env_dat an `sf` POINT object
#' @param vars requested covariate names, or `NULL` for all of them
#' @param kind the kind of operation the caller is about to perform, so that the
#'   degeneracy relevant to it can be checked. It is `"temporal"`, `"spatial"`,
#'   or `"any"`, the default, for operations that are neither, such as a
#'   column-wise difference
#' @return the resolved covariate names
#' @keywords internal
resolve_vars <- function(env_dat, vars, kind = c("any", "spatial", "temporal")) {
  kind <- match.arg(kind)
  available <- covariate_columns(env_dat)

  # Operations that work step by step announce undated rows here, once per
  # user-facing call, and a temporal one checks that locations can be matched
  # across steps unambiguously. A spatial one makes the same check per step in
  # rasterize_step().
  if (!identical(kind, "any")) warn_undated(env_dat)
  if (identical(kind, "temporal")) {
    check_unique_locations(env_dat, match_step_index(env_dat, time_steps(env_dat)))
  }
  is_numeric_column <- function(v) is.numeric(env_dat[[v]])

  if (is.null(vars)) {
    vars <- available[vapply(available, is_numeric_column, logical(1))]
    if (length(vars) == 0) {
      stop("No numeric covariate columns to work on.",
           "\nColumns present: ", paste(available, collapse = ", "),
           call. = FALSE)
    }
  } else {
    missing <- setdiff(vars, available)
    if (length(missing) > 0) {
      stop("Covariate(s) not present: ", paste(missing, collapse = ", "),
           "\nAvailable: ", paste(available, collapse = ", "), call. = FALSE)
    }
    non_numeric <- vars[!vapply(vars, is_numeric_column, logical(1))]
    if (length(non_numeric) > 0) {
      stop("Covariate(s) not numeric: ", paste(non_numeric, collapse = ", "),
           "\nThese cannot be differentiated, lagged, or summed. ",
           "datamatch::fill_satellite_gaps() adds a `<var>_source` factor of ",
           "this kind, recording where each value came from.", call. = FALSE)
    }
  }

  warn_degenerate(env_dat, vars, kind)
  vars
}
