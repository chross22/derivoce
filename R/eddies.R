#' Find eddies as objects rather than as a field
#'
#' [flow_deformation()] returns the Okubo-Weiss parameter as a number per cell.
#' `detect_eddies()` takes the next step. The connected cells where rotation
#' beats strain are grouped into individual eddies. Each one is described. A
#' cell then carries not "how eddy-like is the flow here" but "this point is
#' inside an eddy, it turns this way, and it is this big".
#'
#' That distinction matters ecologically. The two polarities do opposite
#' things. A cyclonic eddy upwells at its core, lifting nutrients and often
#' concentrating plankton. An anticyclonic one downwells. Its core is typically
#' poorer. A covariate that only says "eddy" averages the two together and can
#' easily find nothing.
#'
#' @section How eddies are identified:
#' The criterion is the Okubo-Weiss criterion of Isern-Fontanet et al. (2003).
#' A cell belongs to an eddy where \eqn{W < -\alpha\sigma_W}, with
#' \eqn{\sigma_W} the standard deviation of \eqn{W} over that time step and
#' \eqn{\alpha} the `threshold` argument. The published value is 0.2. It is the
#' default here. The threshold is a *relative* one, recomputed per step. A
#' quiet month still yields eddies. The criterion asks which parts of this flow
#' are most rotational rather than whether the flow is energetic in absolute
#' terms.
#'
#' Connected regions are then labelled, and those smaller than `min_cells` are
#' discarded as noise. On a 1/12-degree product an eddy of oceanographic
#' interest spans many cells. A two-cell patch is more likely to be a numerical
#' artefact of the differencing than a feature.
#'
#' @section What each measure is:
#' * **in_eddy** is 1 inside an identified eddy and 0 outside. * **polarity**
#' is +1 for cyclonic rotation and -1 for anticyclonic, from the sign of the
#' eddy's mean of vorticity times the sign of latitude. Cyclonic is
#' counter-clockwise in the northern hemisphere and clockwise in the southern.
#' In both it upwells at the core. A cell on the equator contributes nothing to
#' the mean. Rotation there has no cyclonic sense. * **radius** is the
#' equivalent radius of the eddy, \eqn{\sqrt{A/\pi}} for its area \eqn{A}, in
#' `per` units. Real eddies are not discs. This is a size rather than a shape.
#' See below for what it does and does not measure.
#'
#' Cells outside any eddy are given 0 for `in_eddy` and `NA` for the others.
#' They have no eddy to describe. Cells where there was nothing to judge are
#' given `NA` for all three. Those are the outermost ring, where the central
#' difference has no neighbours, and anywhere the velocity itself is missing.
#' Over a masked product that is land. Having nothing to judge is not the same
#' as being outside an eddy. `in_eddy` does not report those cells as 0. A
#' fabricated zero over land is indistinguishable from a measured one. It would
#' be used as though it were measured.
#'
#' @section What the radius measures:
#' The threshold is a multiple of \eqn{\sigma_W} for the whole time step. It is
#' one absolute level applied to every eddy in the field at once. A strong eddy
#' has \eqn{|W|} far below that level over nearly its whole core and loses
#' almost nothing to it. A weak one only dips below it near its centre. The
#' patch that survives is then a fraction of the feature. Two eddies of the
#' same physical size can report very different radii if one is spinning faster
#' than the other.
#'
#' On a field of Gaussian vortices with cores of 25 to 60 km, raising
#' `threshold` from 0.05 to 1.5 moves the reported radius of the strongest eddy
#' by 3 percent and that of the weakest by more than half. `radius` is
#' comparable between eddies of similar strength. Between time steps it is
#' comparable only where \eqn{\sigma_W} is stable. Where the question is size
#' as such, read it as an index rather than as a measurement. Be sure to hold
#' `threshold` fixed across everything being compared.
#'
#' @section Detection and identity:
#' Detection runs per time step, with no identity carried between steps.
#' Nothing here tracks an eddy through its life. There is no age, no lifespan
#' and no propagation speed. The same physical eddy carries unrelated labels in
#' consecutive steps. `eddy_id` is deliberately not returned. It would invite
#' exactly that mistake.
#'
#' The Okubo-Weiss criterion is also known to be permissive in strongly
#' strained flow and sensitive to the smoothness of the velocity field. It
#' finds rotation-dominated regions. That is a good working definition of an
#' eddy. It is not the same thing as a closed-contour eddy from altimetry.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param u name of the eastward velocity column, in m/s
#' @param v name of the northward velocity column, in m/s
#' @param threshold multiple of the standard deviation of Okubo-Weiss below
#'   which a cell counts as rotational. Positive; 0.2 follows the literature
#' @param min_cells smallest connected region kept, in cells
#' @param measures any of `"in_eddy"`, `"polarity"` and `"radius"`
#' @param per distance unit for the radius, `"km"` or `"m"`. The radius column
#'   is `radius` per km and `radius_m` per metre
#' @param suffix appended to each measure to name its column
#' @return `env_dat` with one column per requested measure. `in_eddy` is 1, 0
#'   or `NA`; `polarity` and `radius` are `NA` outside an eddy
#' @references
#' Isern-Fontanet J, Garcia-Ladona E, Font J (2003). Identification of marine
#' eddies from altimetric maps. *Journal of Atmospheric and Oceanic Technology*
#' **20**(5), 772-778.
#' \doi{10.1175/1520-0426(2003)20<772:IOMEFA>2.0.CO;2}
#' @examples
#' \dontrun{
#' env <- detect_eddies(env)
#'
#' # Cyclonic cores upwell, so they are the ones worth separating out.
#' upwelling <- env$in_eddy == 1 & env$polarity > 0
#' }
#' @seealso [flow_deformation()], [distance_to_eddy()], [eke()]
#' @section Experimental:
#' The Okubo-Weiss threshold follows Isern-Fontanet et al. (2003). The patch
#' labelling and the radius are this package's own construction. They are
#' checked against synthetic Gaussian vortices rather than against a reference
#' eddy atlas.
#'
#' Improvements are welcome. See [experimental_functions()].
#' @export
detect_eddies <- function(env_dat, u = "UO", v = "VO", threshold = 0.2,
                          min_cells = 4L,
                          measures = c("in_eddy", "polarity", "radius"),
                          per = c("km", "m"), suffix = "") {
  experimental("detect_eddies")
  per <- match.arg(per)
  measures <- match.arg(measures, several.ok = TRUE)
  resolve_vars(env_dat, c(u, v), kind = "spatial")
  warn_velocity_units(env_dat, u, v)
  check_eddy_args(threshold, min_cells)
  # The radius is named by its unit, so the archive can tell kilometres from
  # metres; the other measures have none.
  column_names <- measures
  radius_names <- c(km = "radius", m = "radius_m")
  column_names[measures == "radius"] <- unit_name(NULL, per, radius_names)

  per_time_step(env_dat, c(u, v), function(rast) {
    found <- eddy_patches(rast, u, v, threshold, min_cells, per)

    layers <- list(
      # `defined` is 1 or NA, so multiplying carries the missingness through:
      # NA where there was nothing to judge, 0 where there was and it is not an
      # eddy, 1 where it is.
      in_eddy = found$defined * terra::ifel(is.na(found$patches), 0, 1),
      polarity = found$polarity,
      radius = found$radius
    )[measures]

    out <- do.call(c, unname(layers))
    names(out) <- paste0(column_names, suffix)
    out
  })
}

#' Distance to the nearest eddy
#'
#' `distance_to_eddy()` is the sibling of [distance_to_front()] and
#' [distance_to_isobath()]. Being outside an eddy but close to one is a
#' different place from being far from any. A binary inside-or-outside flag
#' cannot express that. For example, a station 5 km from a rotating core and
#' one 300 km away both score zero.
#'
#' `polarity` narrows the search to one kind of eddy. Because cyclonic and
#' anticyclonic eddies do opposite things to the water column, distance to the
#' nearest *cyclonic* eddy is often the covariate that carries a signal where
#' distance to the nearest eddy of any sort does not.
#'
#' @inheritParams detect_eddies
#' @param polarity `"any"`, `"cyclonic"`, or `"anticyclonic"`
#' @param name name for the new column. `NULL` gives `eddy_dist` (or
#'   `cyclonic_eddy_dist`, `anticyclonic_eddy_dist`) per km, with `_m` appended
#'   per metre; the km name is refused with `per = "m"` and the reverse
#' @return `env_dat` with a distance column, in `per` units. A cell inside a
#'   qualifying eddy has a distance of 0. A step containing no qualifying eddy
#'   returns `NA` rather than a distance to nothing. Cells where there was
#'   nothing to judge are `NA`, as `in_eddy` is in [detect_eddies()]. Those are
#'   the outermost ring and anywhere the velocity is missing, which over a
#'   masked product is land
#' @examples
#' \dontrun{
#' env <- distance_to_eddy(env, polarity = "cyclonic")
#' }
#' @seealso [detect_eddies()], [distance_to_front()]
#' @section Experimental:
#' Eddies are found by [detect_eddies()], whose patch labelling is this
#' package's own construction and is checked against synthetic Gaussian
#' vortices rather than against a reference eddy atlas.
#'
#' Improvements are welcome. See [experimental_functions()].
#' @export
distance_to_eddy <- function(env_dat, u = "UO", v = "VO", threshold = 0.2,
                             min_cells = 4L,
                             polarity = c("any", "cyclonic", "anticyclonic"),
                             per = c("km", "m"), name = NULL) {
  experimental("distance_to_eddy")
  polarity <- match.arg(polarity)
  per <- match.arg(per)
  resolve_vars(env_dat, c(u, v), kind = "spatial")
  warn_velocity_units(env_dat, u, v)
  check_eddy_args(threshold, min_cells)

  wanted <- switch(polarity, any = 0, cyclonic = 1, anticyclonic = -1)
  scale <- if (per == "km") 1000 else 1

  result <- per_time_step(env_dat, c(u, v), function(rast) {
    found <- eddy_patches(rast, u, v, threshold, min_cells, per)

    cores <- if (wanted == 0) {
      terra::ifel(is.na(found$patches), NA, 1)
    } else {
      terra::ifel(found$polarity == wanted, 1, NA)
    }

    # An empty mask has nothing to measure from, and terra::distance() would
    # return the distance to the edge of the raster rather than say so.
    if (all(is.na(terra::values(cores)))) {
      out <- terra::ifel(is.na(cores), NA, NA)
    } else {
      # terra::distance() fills every NA cell, including those where there was
      # nothing to judge. `defined` is 1 or NA, so multiplying puts those back,
      # as detect_eddies() does for in_eddy.
      out <- found$defined * terra::distance(cores) / scale
    }
    names(out) <- "eddy_distance__tmp"
    out
  })

  stem <- switch(polarity,
                 any = "eddy_dist",
                 cyclonic = "cyclonic_eddy_dist",
                 anticyclonic = "anticyclonic_eddy_dist")
  target <- unit_name(name, per, c(km = stem, m = paste0(stem, "_m")))
  result[[target]] <- result[["eddy_distance__tmp"]]
  result[["eddy_distance__tmp"]] <- NULL
  result
}

#' Label rotation-dominated patches within one time step
#'
#' @param rast a `SpatRaster` carrying the velocity components
#' @param u,v names of the velocity layers
#' @param threshold multiple of sd(W) below which a cell is rotational
#' @param min_cells smallest patch kept
#' @param per `"km"` or `"m"`, for the radius
#' @return a list of `SpatRaster`s holding `patches`, `polarity`, `radius` and
#'   `defined`, the last of which is 1 where Okubo-Weiss has a value and `NA`
#'   where it does not
#' @keywords internal
eddy_patches <- function(rast, u, v, threshold, min_cells, per = "km") {
  du <- gradient_layers(rast[[u]], per = "m")
  dv <- gradient_layers(rast[[v]], per = "m")
  vorticity <- dv[[2]] - du[[3]]
  normal <- du[[2]] - dv[[3]]
  shear <- dv[[2]] + du[[3]]
  okubo <- normal^2 + shear^2 - vorticity^2

  # Which cells there is any answer for at all. Okubo-Weiss is NA wherever the
  # central difference had nothing to work with: the outer ring of the grid,
  # and anywhere the velocity itself is missing, which over a masked product is
  # land. Carried alongside the patches so detect_eddies() can tell "measured,
  # and not an eddy" from "nothing was measured here".
  defined <- terra::ifel(is.na(okubo), NA, 1)

  blank <- terra::ifel(is.na(okubo), NA, NA)
  empty <- list(patches = blank, polarity = blank, radius = blank,
                defined = defined)

  spread <- terra::global(okubo, "sd", na.rm = TRUE)[1, 1]
  if (!is.finite(spread) || spread == 0) return(empty)

  rotational <- terra::ifel(okubo < -threshold * spread, 1, NA)
  if (all(is.na(terra::values(rotational)))) return(empty)

  patches <- terra::patches(rotational, directions = 8, allowGaps = FALSE)

  counts <- terra::freq(patches)
  if (!any(counts$count >= min_cells)) return(empty)
  # `%in%` on a SpatRaster gives a plain logical vector rather than a raster,
  # so small patches are removed by substituting their ids away instead.
  small <- counts$value[counts$count < min_cells]
  if (length(small) > 0) {
    patches <- terra::subst(patches, from = small, to = NA)
  }

  # Mean vorticity gives the sense of rotation; total area gives the size.
  # Cyclonic is counter-clockwise (positive vorticity) in the northern
  # hemisphere and clockwise in the southern, so vorticity is multiplied by the
  # sign of latitude, cell by cell, before averaging. Without it every southern
  # eddy is labelled with the wrong polarity.
  cyclonic <- vorticity * sign(cell_latitude(vorticity))
  spin <- terra::zonal(cyclonic, patches, "mean", na.rm = TRUE)
  area <- terra::zonal(terra::cellSize(patches, unit = per), patches, "sum",
                       na.rm = TRUE)
  ids <- spin[[1]]

  list(
    patches = patches,
    polarity = terra::subst(patches, from = ids, to = sign(spin[[2]])),
    radius = terra::subst(patches, from = ids, to = sqrt(area[[2]] / pi)),
    defined = defined
  )
}

#' Latitude of every cell of a raster
#'
#' Latitude is read directly on a lon/lat grid. A projected grid's cell centres
#' are transformed to lon/lat. The hemisphere is not otherwise known.
#'
#' @param rast a `SpatRaster`, used for its geometry only
#' @return a one-layer `SpatRaster` of latitude, in degrees
#' @keywords internal
cell_latitude <- function(rast) {
  if (terra::is.lonlat(rast)) return(terra::init(rast[[1]], "y"))

  if (terra::crs(rast) == "") {
    stop("Eddy polarity depends on the hemisphere, and this grid has no CRS ",
         "to find latitude from. Set one with sf::st_set_crs().", call. = FALSE)
  }
  centres <- terra::xyFromCell(rast, seq_len(terra::ncell(rast)))
  lonlat <- terra::project(centres, from = terra::crs(rast), to = "EPSG:4326")
  latitude <- rast[[1]]
  terra::values(latitude) <- lonlat[, 2]
  latitude
}

#' Validate the arguments shared by the eddy functions
#'
#' @param threshold multiple of sd(W)
#' @param min_cells smallest patch kept
#' @return invisible `NULL`
#' @keywords internal
check_eddy_args <- function(threshold, min_cells) {
  if (!is.numeric(threshold) || length(threshold) != 1 ||
      !is.finite(threshold) || threshold <= 0) {
    stop("`threshold` must be a single positive number, a multiple of the ",
         "standard deviation of\n  Okubo-Weiss. The sign is applied for you: ",
         "0.2 means W < -0.2 sigma.", call. = FALSE)
  }
  if (!is.numeric(min_cells) || length(min_cells) != 1 || is.na(min_cells) ||
      min_cells < 1 || min_cells != round(min_cells)) {
    stop("`min_cells` must be a single whole number of at least 1.",
         call. = FALSE)
  }
  invisible(NULL)
}
