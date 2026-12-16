#' Water-mass fraction from two endmembers
#'
#' The fraction of each cell that is the first of two named water masses is
#' estimated by projecting its temperature and salinity onto the mixing line
#' between the two endmembers in T-S space.
#'
#' The Gulf of Maine is the standard setting for this calculation. Its deep
#' water is a mixture of Warm Slope Water and Labrador Slope Water in
#' proportions that vary episodically. The proportion sets the nutrient supply.
#' Labrador Slope Water is colder, fresher and nutrient-poor, while Warm Slope
#' Water is warmer, saltier and nutrient-rich (Townsend et al. 2015). Surface
#' water is instead a mixture of Scotian Shelf Water with slope water. That is
#' the same calculation with different endmembers.
#'
#' @section How the fraction is computed:
#' A cell's `(T, S)` is projected onto the line joining the two endmembers. The
#' fraction is where it lands. It is 1 at the first endmember and 0 at the
#' second.
#'
#' Temperature and salinity are on different scales. Each axis is normalised by
#' the endmember separation in that variable before projecting. Without that
#' step the axis with the larger numerical spread would dominate the answer for
#' reasons of units rather than of oceanography.
#'
#' Values are clamped to `[0, 1]`. A cell beyond an endmember is either a third
#' water mass or an endmember choice that does not bracket the data. Reporting
#' a fraction of 1.4 would dress up that problem as a measurement. Clamping is
#' not silent. A warning gives the number and share of cells it changed.
#'
#' @section Checking the residual:
#' Projection always returns a fraction, even for water that is not a mixture
#' of these two masses at all. `residual = TRUE` adds the distance from the
#' mixing line in the same normalised units. That is the number that says
#' whether the fraction means anything. Near zero, the cell sits on the line
#' and the mixture is a good description. Where the distance is large it is
#' not.
#'
#' Whether or not the column is asked for, a warning gives the number and share
#' of cells farther from the mixing line than the two endmembers are from each
#' other. That is a residual above \eqn{\sqrt{2}}, the line's own length in
#' these units. Those cells are not a mixture of the two masses in any useful
#' sense.
#'
#' That is why the endmembers are an argument with no default. They vary by
#' region, season and year. A wrong pair produces confident nonsense.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return
#' @param endmembers a list of exactly two named `c(temperature, salinity)`
#'   vectors. The fraction returned is of the **first**. The values may be
#'   named, `c(temperature = 6, salinity = 34.4)` or after the columns,
#'   `c(SST = 6, SSS = 34.4)`, and are then read by name in either order.
#'   Unnamed values are read by position, temperature first. Names that are
#'   neither, or one endmember named and the other not, are an error.
#' @param temperature name of the temperature column, in degrees C
#' @param salinity name of the salinity column, in PSU
#' @param residual also add the distance from the mixing line, as
#'   `<name>_residual`
#' @param name name for the fraction column. `NULL` uses the first endmember's
#'   name, lowercased, with `_frac`.
#' @return `env_dat` with a fraction column in `[0, 1]`, and optionally a
#'   residual column
#' @references
#' Townsend DW, Pettigrew NR, Thomas MA, Neary MG, McGillicuddy DJ, O'Donnell J
#' (2015). Water masses and nutrient sources to the Gulf of Maine. *Journal of
#' Marine Research* **73**(3), 93-122. \doi{10.1357/002224015815848811}
#' @examples
#' \dontrun{
#' # Deep water: which slope water is filling the basins?
#' env <- water_mass_fraction(env, endmembers = list(
#'   LSW = c(temperature = 6,  salinity = 34.4),
#'   WSW = c(temperature = 12, salinity = 35.4)
#' ), residual = TRUE)
#'
#' # Surface water: how much of this is Scotian Shelf Water?
#' env <- water_mass_fraction(env, endmembers = list(
#'   SSW   = c(temperature = 2,  salinity = 32.0),
#'   slope = c(temperature = 10, salinity = 35.0)
#' ))
#' }
#' @seealso [derived_indices()]
#' @section Experimental:
#' The two-endmember mixing line, with each axis normalised by the endmember
#' separation, is this package's own construction and has not been checked
#' against a published decomposition. The example endmembers are illustrative
#' values rather than values taken from a cited characterisation
#' (`docs/audit.md`, item 17).
#'
#' Improvements are welcome. See [experimental_functions()].
#' @export
water_mass_fraction <- function(env_dat, endmembers, temperature = "SST",
                                salinity = "SSS", residual = FALSE,
                                name = NULL) {
  experimental("water_mass_fraction")
  resolve_vars(env_dat, c(temperature, salinity))
  endmembers <- check_endmembers(endmembers, temperature, salinity)

  first <- endmembers[[1]]
  second <- endmembers[[2]]

  # Normalise each axis by the endmember separation, so temperature and salinity
  # contribute on comparable footing rather than in proportion to their units.
  scale_t <- abs(first[1] - second[1])
  scale_s <- abs(first[2] - second[2])

  observed_t <- (env_dat[[temperature]] - second[1]) / scale_t
  observed_s <- (env_dat[[salinity]] - second[2]) / scale_s
  axis_t <- (first[1] - second[1]) / scale_t
  axis_s <- (first[2] - second[2]) / scale_s

  projection <- (observed_t * axis_t + observed_s * axis_s) /
    (axis_t^2 + axis_s^2)

  # Perpendicular distance from the mixing line, before clamping. Water that
  # is not a mixture of these two masses still gets a fraction; this is what
  # reveals it.
  distance <- sqrt((observed_t - projection * axis_t)^2 +
                     (observed_s - projection * axis_s)^2)

  column <- name %||% paste0(tolower(names(endmembers)[1]), "_frac")
  env_dat[[column]] <- pmin(pmax(projection, 0), 1)
  if (residual) env_dat[[paste0(column, "_residual")]] <- distance

  warn_water_mass_fit(projection, distance, names(endmembers))
  env_dat
}

#' Warn about cells the two endmembers do not describe
#'
#' Two counts are reported, each whenever it is non-zero. The first is the
#' cells whose fraction was clamped to 0 or 1. The second is the cells farther
#' from the mixing line than the endmembers are from each other. In the
#' normalised units the line has length \eqn{\sqrt{2}}. That is the threshold.
#'
#' @param projection unclamped fraction
#' @param distance distance from the mixing line, normalised
#' @param labels the endmember names, for the message
#' @return invisible `NULL`
#' @keywords internal
warn_water_mass_fit <- function(projection, distance, labels) {
  known <- !is.na(projection)
  total <- sum(known)
  if (total == 0) return(invisible(NULL))
  share <- function(n) {
    paste0(n, " of ", total, " cells (", signif(100 * n / total, 2), "%)")
  }

  clamped <- sum(projection[known] < 0 | projection[known] > 1)
  if (clamped > 0) {
    warning(
      share(clamped), " lie beyond an endmember, so their fraction was ",
      "clamped to 0 or 1.\n  They are either a third water mass or a sign that ",
      labels[1], " and ", labels[2], " do not bracket the data.",
      call. = FALSE
    )
  }
  off_line <- sum(distance[known] > sqrt(2))
  if (off_line > 0) {
    warning(
      share(off_line), " lie off the mixing line by more than the distance ",
      "between the\n  endmembers, so they are not a mixture of ", labels[1],
      " and ", labels[2], " and their fraction\n  describes nothing. ",
      "`residual = TRUE` gives the distance per cell.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Validate a pair of T-S endmembers
#'
#' Values named `temperature` and `salinity`, or named after the two columns,
#' are put in `c(temperature, salinity)` order by name. Read by position, a pair
#' written salinity first gave a confident wrong fraction (`docs/audit.md`,
#' item 17).
#'
#' @param endmembers a candidate list of two named numeric pairs
#' @param temperature,salinity the column names, which the values may also be
#'   named after
#' @return the endmembers, each `c(temperature, salinity)`, with list names
#'   filled in where they are absent
#' @keywords internal
check_endmembers <- function(endmembers, temperature = "temperature",
                             salinity = "salinity") {
  if (!is.list(endmembers) || length(endmembers) != 2) {
    stop("`endmembers` must be a list of exactly two c(temperature, salinity) ",
         "vectors. Mixing more than two water masses needs a different method ",
         "than projection onto a line.", call. = FALSE)
  }

  ok <- vapply(endmembers, function(e) {
    is.numeric(e) && length(e) == 2 && all(is.finite(e))
  }, logical(1))
  if (!all(ok)) {
    stop("Each endmember must be a numeric c(temperature, salinity).",
         call. = FALSE)
  }

  if (is.null(names(endmembers)) || any(!nzchar(names(endmembers)))) {
    names(endmembers) <- c("first", "second")
  }

  named <- vapply(endmembers, function(e) !is.null(names(e)), logical(1))
  if (any(named) && !all(named)) {
    stop("One endmember's values are named and the other's are not, so the ",
         "unnamed one's order is a guess.\n  Name both, e.g. c(temperature = 6, ",
         "salinity = 34.4), or neither (temperature first).", call. = FALSE)
  }
  if (all(named)) {
    endmembers <- lapply(endmembers, function(e) {
      keys <- names(e)
      t_key <- intersect(c("temperature", temperature), keys)
      s_key <- intersect(c("salinity", salinity), keys)
      if (length(t_key) != 1 || length(s_key) != 1 || t_key == s_key) {
        stop("Endmember values are named ", paste(keys, collapse = " and "),
             ", which do not say which is temperature and which salinity.",
             "\n  Name them `temperature` and `salinity`, or `", temperature,
             "` and `", salinity, "` after the columns.", call. = FALSE)
      }
      unname(c(e[[t_key]], e[[s_key]]))
    })
  }

  first <- endmembers[[1]]
  second <- endmembers[[2]]
  if (isTRUE(all.equal(first[1], second[1])) &&
      isTRUE(all.equal(first[2], second[2]))) {
    stop("The two endmembers are identical, so there is no mixing line.",
         call. = FALSE)
  }
  if (isTRUE(all.equal(first[1], second[1]))) {
    stop("The endmembers have the same temperature, so temperature carries no ",
         "information here. Use a salinity threshold instead, or pick ",
         "endmembers that differ in both.", call. = FALSE)
  }
  if (isTRUE(all.equal(first[2], second[2]))) {
    stop("The endmembers have the same salinity, so salinity carries no ",
         "information here. Use a temperature threshold instead, or pick ",
         "endmembers that differ in both.", call. = FALSE)
  }

  endmembers
}
