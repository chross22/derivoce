#' Functions whose methods are not yet settled
#'
#' derivoce has two kinds of function. Most compute a textbook quantity by a
#' textbook formula — a central-difference gradient, a calendar lag, the UNESCO
#' equation of state — and are checked against analytic cases. The functions
#' listed here involve method choices, tuning or simplifications that have not
#' been validated against a reference, and each has known limitations recorded
#' in `docs/audit.md`. Their arguments, defaults, column names and results may
#' change between releases.
#'
#' Each experimental function says so in its help page, under "Experimental",
#' with the specific reason. The first call of each in a session also prints a
#' one-line note; `options(derivoce.quiet_experimental = TRUE)` silences it.
#'
#' Improvements are welcome: a validation against a published result or a
#' reference implementation, a fix for a listed limitation, or a case where a
#' function gives the wrong answer. Open an issue or a pull request at
#' <https://github.com/chross22/derivoce/issues>.
#'
#' @return A character vector of the experimental functions' names.
#' @examples
#' experimental_functions()
#' @export
experimental_functions <- function() {
  c("decompose_covariate", "detect_eddies", "distance_to_eddy",
    "distance_to_front", "eady_growth_rate", "eastern_gom_box",
    "eastern_gom_salinity", "front_frequency", "fsle", "ftle",
    "marine_heatwave", "northeast_channel_inflow", "northeast_channel_section",
    "residence_time", "scotian_shelf_inflow", "scotian_shelf_inflow_section",
    "section_transport", "water_mass_fraction")
}

# Which experimental functions have already been announced this session.
experimental_noted <- new.env(parent = emptyenv())

#' Note, once per session, that a function is experimental
#'
#' Called first thing in each experimental function. Only the call the user
#' made is announced: an experimental function used inside another, as
#' [scotian_shelf_inflow()] uses [section_transport()], adds nothing to the
#' note its caller already gave.
#'
#' @param name the function's name
#' @return `NULL`, invisibly; signals a message of class
#'   `derivoce_experimental` the first time per session
#' @keywords internal
experimental <- function(name) {
  if (isTRUE(getOption("derivoce.quiet_experimental"))) return(invisible(NULL))
  if (identical(topenv(parent.frame(2)), topenv())) return(invisible(NULL))
  if (isTRUE(experimental_noted[[name]])) return(invisible(NULL))
  experimental_noted[[name]] <- TRUE

  message(structure(
    class = c("derivoce_experimental", "message", "condition"),
    list(message = paste0(
      name, "() is experimental: its method is not yet validated, and its\n",
      "  results may change. See the \"Experimental\" section of ?", name, ".\n",
      "  Improvements are welcome at https://github.com/chross22/derivoce/issues\n",
      "  Shown once per session; options(derivoce.quiet_experimental = TRUE)\n",
      "  silences it.\n"),
      call = NULL)
  ))
  invisible(NULL)
}
