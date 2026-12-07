#' Buoyancy frequency between two depths
#'
#' The buoyancy frequency says how strongly the water column is stratified. It
#' is the frequency at which a parcel displaced vertically would oscillate,
#' squared, written \eqn{N^2} and equal to
#' \eqn{-(g/\rho_0)\,\partial\rho/\partial z}.
#'
#' Stratification decides how much work mixing has to do. It governs a great
#' deal of what plankton do. A strongly stratified column keeps a surface bloom
#' in the light and cuts it off from nutrients below, while a weakly stratified
#' one lets both mix. `vertical_gradient()` approximates the same idea with a
#' temperature difference. That is a reasonable proxy only where salinity is
#' uniform. In the Gulf of Maine it is not. Scotian Shelf inflow is fresh
#' enough to stratify water that is barely warmer at the surface.
#'
#' @section Getting the two levels:
#' There are two routes, depending on the source.
#'
#' `datamatch::accessCopernicus()` takes a `depth` argument and returns one
#' level per call. A second call at a different depth gives the deeper level.
#' The two are joined as columns on the same points:
#'
#' ```r
#' surface <- datamatch::accessCopernicus(vars = c("SST", "SSS"), depth = c(0, 1), ...)
#' deep    <- datamatch::accessCopernicus(vars = c("SST", "SSS"), depth = c(90, 100), ...)
#' ```
#'
#' `accessHYCOM()` and `accessFVCOM()` instead serve the bottom as named
#' variables, `BOTT` and `BOTS` beside `SST` and `SSS`. One fetch then carries
#' both levels. The second depth is the water depth rather than a chosen one.
#' That makes a surface-to-bottom **density** difference available. A
#' surface-and-bottom fetch from Copernicus gives a temperature difference
#' only. Copernicus serves `bottomT` but no bottom salinity.
#'
#' The water depth differs from cell to cell. For a bottom level `depths` takes
#' the name of a column holding each row's depth in metres in place of a
#' number, as in `depths = c(0.494, "BOTTOM_DEPTH")` or `list(0.494,
#' "BOTTOM_DEPTH")`. The column is whatever water depth was joined to the
#' points, ideally from the model's own bathymetry so that it matches the level
#' the bottom values came from. A single number would give every cell the same
#' layer thickness. \eqn{N^2} would then be off by the ratio of the true
#' thickness to the assumed one. In 50 m of water against an assumed 100 m it
#' would come back at twice its value.
#'
#' Either way, compute a density for each level with [potential_density()] and
#' pass both here.
#'
#' @section What a two-level estimate describes:
#' The result is a **bulk** stratification over the layer between the two
#' depths rather than a profile. Where a sharp pycnocline sits between the
#' levels, the true peak \eqn{N^2} at that interface is far larger than the
#' layer average reported here. The depth of the peak is invisible.
#'
#' The choice of levels does much of the work. The trap is the mixed layer.
#' Where the two levels straddle its base, \eqn{N^2} is dominated by how much
#' of the well-mixed layer was included rather than by the stratification
#' itself. That alone makes it vary through the season. Be sure to compare the
#' levels against `MLD` before reading a seasonal cycle into the result.
#'
#' Negative values are returned rather than suppressed. They mean denser water
#' sits above lighter water. That is genuine convective instability in winter.
#' Otherwise it is usually a sign that the two levels are not the ones
#' intended.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param shallow name of the density column for the shallower level, in kg/m^3
#'   or as sigma-theta. Both give the same answer, since only the difference
#'   enters, but both levels must use the same convention. Levels that differ
#'   by more than 100 kg/m^3 anywhere are an error, since no ocean column does
#'   and a mixed pair would put about 1000 kg/m^3 into the difference
#' @param deep name of the density column for the deeper level
#' @param depths the depths of the two levels in metres, shallower first,
#'   positive downwards. Each is either a number shared by every row or the name
#'   of a numeric column giving that level's depth per row, such as the water
#'   depth for a bottom level, as in `c(0, 100)`, `c(0, "BOTTOM_DEPTH")` or
#'   `list(0, "BOTTOM_DEPTH")`. Two numbers in the wrong order are an error.
#'   With a column, rows where the deeper level is not below the shallower one,
#'   such as a cell shallower than a fixed upper level, are `NA`, with a warning
#'   giving their number. Where every row is like that, the levels are swapped
#'   and it is an error. A depth column with negative values is an error, since
#'   it is likely an elevation
#' @param frequency return \eqn{N} in s^-1 instead of \eqn{N^2} in s^-2. `N` is
#'   `NA` wherever the column is unstable, since the root of a negative number
#'   is not a frequency
#' @param name name for the new column
#' @return `env_dat` with a stratification column
#' @examples
#' \dontrun{
#' env <- potential_density(env, "SST", "SSS", name = "rho_surface")
#' env <- potential_density(env, "SST_deep", "SSS_deep", name = "rho_deep")
#' env <- buoyancy_frequency(env, "rho_surface", "rho_deep",
#'                           depths = c(0.494, 92.326))
#' }
#' @seealso [potential_density()], [vertical_gradient()], [eady_growth_rate()]
#' @export
buoyancy_frequency <- function(env_dat, shallow, deep, depths,
                               frequency = FALSE, name = NULL) {
  resolve_vars(env_dat, c(shallow, deep))
  spacing <- layer_thickness(env_dat, depths)
  check_density_convention(env_dat[[shallow]], env_dat[[deep]], shallow, deep)

  # Gravity, and a reference density for the Boussinesq approximation. Using a
  # constant rather than the local density changes the answer by well under a
  # percent and keeps the quantity comparable between places.
  gravity <- 9.81
  reference <- 1025

  # z is positive upwards and depth positive downwards, so the two sign flips
  # cancel: stable stratification, denser below, gives a positive N^2. The
  # spacing is per row, NA where a row has no layer.
  n2 <- (gravity / reference) * (env_dat[[deep]] - env_dat[[shallow]]) / spacing

  warn_unstable(n2)
  env_dat[[name %||% if (frequency) "N" else "N2"]] <-
    if (frequency) sqrt(ifelse(n2 > 0, n2, NA_real_)) else n2
  env_dat
}

#' Eady growth rate of baroclinic instability
#'
#' The growth rate says how fast baroclinic instability grows. That is the rate
#' at which the available potential energy stored in tilted density surfaces is
#' converted into eddies. It is high where a sheared, weakly stratified flow
#' can overturn. On this shelf that means the shelf-break front and the edges
#' of warm-core rings, the places eddies are actually generated.
#'
#' The rate is computed in the maximum-growth-rate form of Lindzen and Farrell
#' (1980), \eqn{\sigma = 0.31\,|f|\,|\partial U/\partial z| / N}, for the
#' instability described by Eady (1949).
#'
#' **Eady is a person rather than a spelling of "eddy".** Eric Eady set out the
#' model in 1949. The collision is unlucky. The rate named after him is
#' precisely a predictor of where eddies form. The two words look
#' interchangeable beside each other and are not.
#'
#' @section What the rate needs:
#' It needs velocities at two depths and a stratification spanning the same
#' layer. From Copernicus that means two calls at different `depth` ranges
#' joined as columns. From HYCOM it means `UO` and `VO` beside `UO_BOTTOM` and
#' `VO_BOTTOM`, which arrive together. See [buoyancy_frequency()], which
#' produces the stratification and explains how to choose the levels.
#'
#' @section What the rate describes:
#' The result is an index of **where and when** instability is favoured rather
#' than a prediction of growth. The formula assumes quasi-geostrophic scaling
#' and uniform stratification through the layer, neither of which holds exactly
#' on a shelf. The 0.31 is the maximum over wavenumber rather than the rate of
#' any particular disturbance. Read it as a comparative field.
#'
#' The rate is undefined where the column is not stably stratified. \eqn{N} is
#' then not a frequency. Those cells come back as `NA` rather than as a very
#' large rate. Dividing by a vanishing \eqn{N} would otherwise produce one. It
#' would look like intense instability in exactly the places where the
#' assumption has failed. A warning gives the number and share of such cells
#' whenever there are any. Cells with no stratification at all, which is land
#' or missing data, are `NA` too but are not counted as unstable.
#'
#' The Coriolis parameter needs latitude in degrees. Points in a projected CRS
#' are transformed to longitude-latitude for it. Points with no CRS are an
#' error. Their second coordinate could be a northing in metres.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param shallow length-2 character vector naming the eastward and northward
#'   velocity columns at the shallower level, in m/s
#' @param deep the same for the deeper level
#' @param depths the depths of the two levels in metres, shallower first, each a
#'   number or the name of a per-row depth column, as in [buoyancy_frequency()].
#'   Pass the same as was used for the stratification, so shear and \eqn{N^2}
#'   span the same layer
#' @param stratification name of an \eqn{N^2} column, in s^-2, as produced by
#'   [buoyancy_frequency()]
#' @param per `"day"`, the default, or `"second"`
#' @param name name for the new column. `NULL` gives `eady_growth` per day and
#'   `eady_growth_per_s` per second. The name then says which unit it holds,
#'   and [eml_attributes()] archives each one under its own. Either name is
#'   refused for the other unit.
#' @return `env_dat` with a growth rate column, in day^-1 or s^-1
#' @references
#' Eady ET (1949). Long waves and cyclone waves. *Tellus* **1**(3), 33-52.
#' \doi{10.3402/tellusa.v1i3.8507}
#'
#' Lindzen RS, Farrell B (1980). A simple approximate result for the maximum
#' growth rate of baroclinic instabilities. *Journal of the Atmospheric
#' Sciences* **37**(7), 1648-1654.
#' \doi{10.1175/1520-0469(1980)037<1648:ASARFT>2.0.CO;2}
#' @examples
#' \dontrun{
#' env <- buoyancy_frequency(env, "rho_surface", "rho_deep",
#'                           depths = c(0.494, 92.326))
#' env <- eady_growth_rate(env,
#'                         shallow = c("UO", "VO"),
#'                         deep = c("UO_deep", "VO_deep"),
#'                         depths = c(0.494, 92.326))
#' }
#' @seealso [buoyancy_frequency()], [detect_eddies()], [flow_deformation()]
#' @section Experimental:
#' Shear and stratification are bulk differences across one layer between two
#' levels. Where the column is not close to two layers the rate does not
#' describe it. The quasi-geostrophic, uniform-stratification formula has not
#' been checked against a resolved instability calculation on this shelf.
#'
#' Improvements are welcome. See [experimental_functions()].
#' @export
eady_growth_rate <- function(env_dat, shallow = c("UO", "VO"), deep,
                             depths, stratification = "N2",
                             per = c("day", "second"), name = NULL) {
  experimental("eady_growth_rate")
  per <- match.arg(per)
  # The registry describes these two names by unit, so writing one unit under
  # the other's name would archive it wrongly by a factor of 86400.
  default_name <- c(day = "eady_growth", second = "eady_growth_per_s")
  name <- name %||% default_name[[per]]
  other <- setdiff(names(default_name), per)
  if (name == default_name[[other]]) {
    stop("`", name, "` is the name for the growth rate per ", other,
         ", but `per = \"", per, "\"`.\n  Use `name = \"",
         default_name[[per]], "\"` or a name of your own.", call. = FALSE)
  }
  if (length(shallow) != 2 || length(deep) != 2) {
    stop("`shallow` and `deep` must each name two columns, the eastward and ",
         "northward velocity at that level.", call. = FALSE)
  }
  resolve_vars(env_dat, c(shallow, deep, stratification))
  spacing <- layer_thickness(env_dat, depths)

  du <- (env_dat[[shallow[1]]] - env_dat[[deep[1]]]) / spacing
  dv <- (env_dat[[shallow[2]]] - env_dat[[deep[2]]]) / spacing
  shear <- sqrt(du^2 + dv^2)

  f <- abs(coriolis_parameter(latitude_degrees(env_dat)))

  n2 <- env_dat[[stratification]]
  # N is only a frequency where the column is stably stratified.
  brunt <- sqrt(ifelse(n2 > 0, n2, NA_real_))

  rate <- 0.31 * f * shear / brunt
  if (per == "day") rate <- rate * 86400

  warn_eady_undefined(n2, f, shear)
  env_dat[[name]] <- rate
  env_dat
}

#' Check that two density levels use the same convention
#'
#' Full density sits near 1025 kg/m^3 and sigma-theta near 25. Within a real
#' column the two levels differ by a few kg/m^3 at most. A difference above 100
#' means one level is on each convention. The resulting N^2 would be positive
#' and some 300 times too large. No other check would catch it.
#'
#' @param shallow,deep the two density vectors
#' @param shallow_name,deep_name their column names, for the message
#' @return `NULL`, invisibly. The function stops if the conventions are mixed
#' @keywords internal
check_density_convention <- function(shallow, deep, shallow_name, deep_name) {
  gap <- abs(deep - shallow)
  if (any(gap > 100, na.rm = TRUE)) {
    stop("`", shallow_name, "` and `", deep_name, "` differ by up to ",
         round(max(gap, na.rm = TRUE)), " kg/m^3, which no ocean column ",
         "does.\n  One is likely sigma-theta and the other full density; ",
         "compute both the same way\n  with potential_density().",
         call. = FALSE)
  }
  invisible(NULL)
}

#' Coriolis parameter from latitude
#'
#' @param latitude degrees north
#' @return `f` in s^-1, and `NA` within two degrees of the equator, where it
#'   vanishes and anything divided by it stops meaning anything
#' @keywords internal
coriolis_parameter <- function(latitude) {
  omega <- 7.2921e-5
  f <- 2 * omega * sin(latitude * pi / 180)
  ifelse(abs(latitude) < 2, NA_real_, f)
}

#' Latitude in degrees, whatever the CRS
#'
#' @param env_dat an `sf` object
#' @return latitude of each row, in degrees north
#' @keywords internal
latitude_degrees <- function(env_dat) {
  check_crs(env_dat)
  points <- sf::st_geometry(env_dat)
  if (!isTRUE(sf::st_is_longlat(points))) {
    points <- sf::st_transform(points, 4326)
  }
  sf::st_coordinates(points)[, 2]
}

#' Thickness of the layer between two levels, per row
#'
#' Each level is a number shared by every row, or the name of a column of
#' per-row depths (`docs/audit.md`, item 16). Two numbers are checked by
#' [check_depths()]. With a column, rows with no layer between the levels are
#' `NA` and are counted in a warning.
#'
#' @param env_dat the data, for depth columns
#' @param depths two levels, numbers or column names, shallower first
#' @return the layer thickness in metres, one per row
#' @keywords internal
layer_thickness <- function(env_dat, depths) {
  levels <- resolve_depths(env_dat, depths)
  if (!levels$per_row) {
    check_depths(c(levels$shallow, levels$deep))
    return(rep(levels$deep - levels$shallow, nrow(env_dat)))
  }

  thickness <- levels$deep - levels$shallow
  thickness <- rep_len(thickness, nrow(env_dat))
  known <- !is.na(thickness)
  empty <- known & thickness <= 0
  if (any(known) && all(empty[known])) {
    stop("In every row the deeper level is at or above the shallower one, so ",
         "`depths` must be\n  shallower first. Swapping them silently would ",
         "flip the sign of the stratification.", call. = FALSE)
  }
  if (any(empty)) {
    warning(
      sum(empty), " of ", length(empty), " rows have the deeper level at or ",
      "above the shallower one, so\n  there is no layer between them; those ",
      "are NA. This is usually a cell whose water is\n  shallower than a fixed ",
      "upper level.", call. = FALSE
    )
    thickness[empty] <- NA_real_
  }
  thickness
}

#' Read each level of `depths` as a number or a depth column
#'
#' `c(0, "BOTTOM_DEPTH")` arrives as a character vector, so a level that is not
#' a column name is read as a number.
#'
#' @param env_dat the data
#' @param depths a length-2 vector or list
#' @return list of `shallow` and `deep`, each a number or a per-row vector,
#'   together with `per_row`, which says whether either came from a column
#' @keywords internal
resolve_depths <- function(env_dat, depths) {
  usage <- paste0("`depths` must be two levels: two numbers, the depth of each ",
                  "level in metres, or\n  a number and the name of a depth ",
                  "column.")
  if (!(is.numeric(depths) || is.character(depths) || is.list(depths)) ||
      length(depths) != 2) {
    stop(usage, call. = FALSE)
  }
  columns <- setdiff(names(env_dat), attr(env_dat, "sf_column"))

  level <- function(d) {
    if (length(d) != 1 || is.na(d)) stop(usage, call. = FALSE)
    if (is.character(d) && d %in% columns) {
      values <- env_dat[[d]]
      if (!is.numeric(values)) {
        stop("Depth column `", d, "` is not numeric.", call. = FALSE)
      }
      if (any(values < 0, na.rm = TRUE)) {
        stop("Depth column `", d, "` has negative values, but depths are ",
             "positive downwards.\n  If it is an elevation, pass its negative ",
             "as a new column.", call. = FALSE)
      }
      return(list(value = as.numeric(values), column = TRUE))
    }
    number <- if (is.numeric(d)) d else suppressWarnings(as.numeric(d))
    if (is.na(number)) {
      stop("`depths` level \"", d, "\" is neither a number nor a column.",
           "\n  Columns present: ", paste(columns, collapse = ", "),
           call. = FALSE)
    }
    list(value = number, column = FALSE)
  }

  shallow <- level(depths[[1]])
  deep <- level(depths[[2]])
  list(shallow = shallow$value, deep = deep$value,
       per_row = shallow$column || deep$column)
}

#' Validate a pair of depths
#'
#' @param depths two depths in metres
#' @return the depths, sorted shallow first
#' @keywords internal
check_depths <- function(depths) {
  if (!is.numeric(depths) || length(depths) != 2 || anyNA(depths)) {
    stop("`depths` must be two numbers, the depth of each level in metres.",
         call. = FALSE)
  }
  if (depths[1] == depths[2]) {
    stop("The two depths are the same, so there is no layer between them and ",
         "no vertical difference\n  to take.", call. = FALSE)
  }
  if (depths[1] > depths[2]) {
    stop("`depths` must be shallower first. Got ", depths[1], " then ",
         depths[2], ".\n  Swapping them silently would flip the sign of the ",
         "stratification.", call. = FALSE)
  }
  depths
}

#' Count and share of cells, for a warning
#'
#' @param n cells affected
#' @param total cells considered
#' @return text such as `"1 of 18 cells (5.6%)"`
#' @keywords internal
cell_share <- function(n, total) {
  paste0(n, " of ", total, " cells (", signif(100 * n / total, 2), "%)")
}

#' Warn when the column is reported as unstable
#'
#' The warning is raised whenever any cell is unstable and gives their number
#' and share. Below a fixed share of 10%, which was the threshold before, a
#' noticeable fraction of inverted cells went unremarked (`docs/audit.md`,
#' section 4, point 3).
#'
#' @param n2 buoyancy frequency squared
#' @return invisible `NULL`
#' @keywords internal
warn_unstable <- function(n2) {
  usable <- !is.na(n2)
  unstable <- sum(n2[usable] < 0)
  if (unstable > 0) {
    warning(
      cell_share(unstable, sum(usable)), " have denser water above lighter, ",
      "so N^2 is negative there.",
      "\n  That is real in winter convection, and otherwise usually means the ",
      "two levels are not\n  what they are taken to be -- check that the ",
      "shallower column really is the shallower\n  level, and that `depths` ",
      "matches the levels actually fetched.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Warn about cells where the growth rate cannot be defined
#'
#' The cells counted are those that had a stratification and a shear but no
#' growth rate. Either the column was not stably stratified or the latitude was
#' too near the equator. Cells with no stratification or no shear at all are
#' not counted. They are missing data rather than instability, and counting
#' them would warn on every masked grid. The warning is raised whenever any
#' cell is affected.
#'
#' @param n2 buoyancy frequency squared
#' @param f Coriolis parameter
#' @param shear vertical shear, `NA` where a velocity or the layer is missing
#' @return invisible `NULL`
#' @keywords internal
warn_eady_undefined <- function(n2, f, shear) {
  considered <- !is.na(n2) & !is.na(shear)
  lost <- sum(considered & (n2 <= 0 | is.na(f)))
  if (lost > 0) {
    warning(
      cell_share(lost, sum(considered)), " have no growth rate, because the ",
      "column is not stably\n  stratified there or the latitude is too near ",
      "the equator for the Coriolis parameter to be usable.",
      "\n  Those are NA rather than a very large rate, which is what dividing ",
      "by a vanishing N would\n  give and which would look like intense ",
      "instability exactly where the assumption failed.",
      call. = FALSE
    )
  }
  invisible(NULL)
}
