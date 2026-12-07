#' Describe derived columns as EML metadata
#'
#' The attribute table that Ecological Metadata Language expects is built for
#' the columns this package added. Derived covariates are the hardest part of a
#' dataset to document. Their meaning lives in how they were computed rather
#' than in what was measured. For example, `SST_grad` is degrees per kilometre
#' by central differences on a longitude-latitude lattice. Nothing about the
#' column name or its numbers says so. That knowledge is already in this
#' package. It may as well be emitted in the form an archive can read.
#'
#' The result is a data frame in the shape `EML::set_attributes()` consumes.
#' The derivoce package does not depend on the `EML` package and does not write
#' XML. The table is handed over. The EML package turns it into a document:
#'
#' ```r
#' attributes <- eml_attributes(env)
#' EML::set_attributes(attributes, col_classes = eml_col_classes(env))
#' ```
#'
#' @section Units that cannot be known:
#' A derived unit is usually a function of the source unit. A gradient of
#' temperature is degrees per kilometre, and a gradient of chlorophyll is
#' mg/m^3 per kilometre. The source unit has to be known before the derived one
#' can be.
#'
#' The variables `datamatch` serves are known already. Those are the Copernicus
#' physics and biogeochemistry variables, the seafloor terrain from
#' `attach_bathymetry()` and the climate indices from `attach_climate_index()`.
#' A workflow built on those needs no `units` argument. Pass one for anything
#' else, or to override a default.
#'
#' Anything still unresolved comes back with `unit = NA` and an
#' `attributeDefinition` that names the gap, rather than with a plausible
#' guess. An archived dataset with confidently wrong units is worse than one
#' with an obvious hole in it.
#'
#' Source columns that this package did not create are described as `"not
#' derived by derivoce"` for the same reason. They are left for you to
#' document.
#'
#' A unit given in `units` under a column's own name is used for that column
#' before anything this package would say. Some derivoce names, such as
#' `speed`, `N`, `radius` and `density`, are common words. A column of your own
#' under one of them is otherwise described as derivoce's.
#'
#' A temporal gradient (`<var>_tgrad`) is a rate per hour, day, month or year,
#' set by `per` in [temporal_gradient()]. The column name does not record
#' which. Its unit is `NA` until given, for example `units = c(SST_tgrad =
#' "celsiusPerMonth")`.
#'
#' @section Measurement scale:
#' A quantity is `"ratio"` unless its zero is arbitrary, in which case it is
#' `"interval"`. The interval cases are a temperature in Celsius or Fahrenheit,
#' sea surface height, aspect, sigma-theta, and lags and trailing means,
#' minima, maxima, medians and sums of these. A difference, rate or spread of
#' any of them, such as an anomaly, a gradient or a standard deviation, has a
#' true zero and is ratio. The flags and labels are `in_eddy`, `polarity`,
#' `mhw_event` and logical columns. Those are `"nominal"`, and `mhw_category`
#' is `"ordinal"`. They carry a `textDomain` and no unit. EML gives a unit only
#' to a quantity.
#'
#' @section Custom units:
#' EML validates units against a standard dictionary of 195 entries. Several of
#' the quantities here are not in it, among them per second, per second
#' squared, per day and metres squared per second squared. Those must be
#' declared alongside the attributes or the document will not validate.
#' [eml_custom_units()] returns exactly the declarations the attribute table
#' needs. It returns none if every unit used happened to be standard.
#'
#' @param env_dat an `sf` POINT object that has been through this package
#' @param vars columns to describe, or `NULL` for every covariate column
#' @param units named character vector giving the EML unit of source columns,
#'   for example `c(TEMP_INSITU = "celsius")`. Merged over the defaults for the
#'   variables datamatch serves, which are already known
#' @return a data frame with one row per column, carrying `attributeName`,
#'   `attributeDefinition`, `measurementScale`, `domain`, `unit` and
#'   `numberType`
#' @examples
#' \dontrun{
#' env <- horizontal_gradient(env, "SST")
#' env <- eke(env)
#'
#' attributes <- eml_attributes(env, units = c(SST = "celsius"))
#' custom <- eml_custom_units(attributes)
#' }
#' @seealso [eml_custom_units()], [derived_indices()]
#' @export
eml_attributes <- function(env_dat, vars = NULL, units = NULL) {
  available <- documented_columns(env_dat)
  vars <- vars %||% available

  missing <- setdiff(vars, available)
  if (length(missing) > 0) {
    stop("Column(s) not present: ", paste(missing, collapse = ", "),
         "\nAvailable: ", paste(available, collapse = ", "), call. = FALSE)
  }

  # datamatch's own variables are known, so a normal workflow needs no `units`
  # at all; anything passed overrides the defaults for the columns it names.
  known <- datamatch_units()
  units <- c(units, known[setdiff(names(known), names(units))])

  rows <- lapply(vars, function(v) describe_column(v, env_dat[[v]], units))
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Declarations for the units EML does not know
#'
#' EML validates against a fixed dictionary. A unit outside it must be declared
#' as a `customUnit` or the document fails validation. Several quantities in
#' this package are outside it. The declarations returned here are those for
#' whichever units an attribute table actually used.
#'
#' Each row carries what EML requires of a custom unit. That is an `id`
#' matching the `unit` in the attribute table, the `unitType` it belongs to,
#' the SI unit it derives from, the multiplier to reach SI and a description.
#'
#' A derived unit composed from a source unit and a denominator, such as
#' `metersPerSecondPerKilometer` for a velocity gradient, is declared too. Its
#' `unitType`, `parentSI` and `multiplierToSI` are given where the quotient is
#' a unit EML defines, as a velocity gradient is a frequency. They are `NA`
#' otherwise. A unit that is neither standard nor known here, such as one
#' passed in `units` for a column of your own, is warned about. It must be
#' declared by hand.
#'
#' @param attributes a table from [eml_attributes()], or a character vector of
#'   unit names
#' @return a data frame of custom unit declarations, with no rows if every unit
#'   used is standard
#' @examples
#' \dontrun{
#' attributes <- eml_attributes(env)
#' EML::set_unitList(eml_custom_units(attributes))
#' }
#' @seealso [eml_attributes()]
#' @export
eml_custom_units <- function(attributes) {
  used <- if (is.data.frame(attributes)) attributes$unit else attributes
  used <- unique(used[!is.na(used)])

  custom <- eml_unit_registry()
  listed <- custom[custom$id %in% used, , drop = FALSE]

  # A derived unit is the source unit with a denominator appended, so
  # `UO_grad` is metersPerSecondPerKilometer: declared here rather than listed,
  # since every source unit times every denominator is too many to list.
  rest <- setdiff(used, c(custom$id, eml_standard_units()))
  composed <- lapply(rest, compose_unit)
  unknown <- rest[vapply(composed, is.null, logical(1))]
  if (length(unknown) > 0) {
    warning("Unit(s) neither in EML's dictionary nor known to derivoce: ",
            paste(unknown, collapse = ", "), ". Declare them in the unitList ",
            "yourself, or the document will not validate.", call. = FALSE)
  }

  out <- do.call(rbind, c(list(listed), composed))
  rownames(out) <- NULL
  out
}

#' Column classes for EML, in the order the attributes are given
#'
#' `EML::set_attributes()` expects a `col_classes` vector alongside the table,
#' one entry per attribute, drawn from "numeric", "character", "factor" and
#' "Date".
#'
#' A flag or category stored as a number, such as `in_eddy` or `mhw_category`,
#' and a logical column are labels rather than quantities. They are "character"
#' here, to agree with their nominal or ordinal scale in [eml_attributes()].
#'
#' @param env_dat an `sf` POINT object
#' @param vars columns, or `NULL` for every covariate column
#' @return a character vector
#' @examples
#' \dontrun{
#' EML::set_attributes(eml_attributes(env), col_classes = eml_col_classes(env))
#' }
#' @seealso [eml_attributes()]
#' @export
eml_col_classes <- function(env_dat, vars = NULL) {
  vars <- vars %||% documented_columns(env_dat)
  vapply(vars, function(v) {
    value <- env_dat[[v]]
    # The nominal and ordinal scales do not depend on units, so none are needed.
    if (is.logical(value) ||
        (is.numeric(value) && is_label(match_derived(v, NULL)$scale))) {
      "character"
    }
    else if (is.numeric(value)) "numeric"
    else if (is.factor(value)) "factor"
    else if (inherits(value, "Date")) "Date"
    else "character"
  }, character(1), USE.NAMES = FALSE)
}

#' Describe one column
#'
#' @param name the column name
#' @param value the column
#' @param units named vector of source units
#' @return a one-row data frame
#' @keywords internal
describe_column <- function(name, value, units) {
  spec <- match_derived(name, units)

  # A logical is a flag whatever its name, and text is a label. Only a ratio or
  # interval quantity has a numeric domain, a unit and a number type.
  scale <- if (is.logical(value) || !is.numeric(value)) "nominal" else spec$scale
  quantity <- !is_label(scale)
  data.frame(
    attributeName = name,
    attributeDefinition = spec$definition,
    measurementScale = scale,
    domain = if (quantity) "numericDomain" else "textDomain",
    unit = if (quantity) spec$unit else NA_character_,
    numberType = if (quantity) spec$number else NA_character_,
    stringsAsFactors = FALSE
  )
}

#' Whether a measurement scale is a label rather than a quantity
#'
#' @param scale an EML measurement scale
#' @return `TRUE` for `"nominal"` and `"ordinal"`
#' @keywords internal
is_label <- function(scale) {
  scale %in% c("nominal", "ordinal")
}

#' The measurement scale of a quantity on its own level
#'
#' The scale is interval where the zero is arbitrary, as it is for a
#' temperature in Celsius or Fahrenheit, for sea surface height above a chosen
#' datum, and for aspect, a compass bearing whose zero is north by convention.
#' It is ratio otherwise. A difference of any of these, such as an anomaly or a
#' gradient, has a true zero and is ratio. The rule applies only to the column
#' itself and to derivations that keep its level, such as a lag.
#'
#' @param name the column name
#' @param unit its EML unit, or `NA`
#' @return `"interval"` or `"ratio"`
#' @keywords internal
level_scale <- function(name, unit) {
  interval <- unit %in% c("celsius", "fahrenheit") ||
    name %in% c("SSH", "ASPECT")
  if (interval) "interval" else "ratio"
}

#' Match a column name against what this package produces
#'
#' Derived columns are named by convention rather than registered. The name is
#' what identifies them. Fixed names are matched outright. Suffixes are matched
#' against the stem, which also yields the source column whose unit the derived
#' unit is built from.
#'
#' A unit given in `units` under the column's own name is used before anything
#' the registry says. Fixed names such as `speed`, `N`, `radius` and `density`
#' are common words. A column of the caller's own under one of them must not
#' take derivoce's unit over the one the caller gave.
#'
#' @param name the column name
#' @param units named vector of source units
#' @return a list with `definition`, `unit`, `number` and `scale`
#' @keywords internal
match_derived <- function(name, units) {
  spec <- match_registry(name, units)
  given <- source_unit(name, units)
  if (!is.na(given)) {
    spec$unit <- given
    # The unit given may put a fixed-name column on another scale; a derived
    # difference or rate keeps its ratio scale whatever its unit.
    if (spec$fixed && !is_label(spec$scale)) {
      spec$scale <- level_scale(name, given)
    }
  }
  spec$fixed <- NULL
  spec
}

#' Look a column name up in the registries
#'
#' @param name the column name
#' @param units named vector of source units
#' @return a list with `definition`, `unit`, `number`, `scale`, and `fixed`,
#'   which is `TRUE` unless the column was matched by a suffix
#' @keywords internal
match_registry <- function(name, units) {
  fixed <- eml_fixed_registry()
  if (name %in% names(fixed)) {
    entry <- fixed[[name]]
    return(list(definition = entry$definition, unit = entry$unit,
                number = entry$number %||% "real",
                scale = entry$scale %||% "ratio", fixed = TRUE))
  }

  for (entry in eml_suffix_registry()) {
    hit <- regmatches(name, regexpr(entry$pattern, name))
    if (length(hit) == 0 || hit[1] != substring(name, nchar(name) -
                                                nchar(hit[1]) + 1)) next
    source <- substring(name, 1, nchar(name) - nchar(hit[1]))
    if (!nzchar(source)) next
    return(list(
      definition = paste0(entry$definition, " Derived by derivoce from `",
                          source, "`."),
      unit = entry$unit(source, units),
      number = entry$number %||% "real",
      scale = if (isTRUE(entry$keeps_level)) {
        level_scale(source, source_unit(source, units))
      } else entry$scale %||% "ratio",
      fixed = FALSE
    ))
  }

  unit <- source_unit(name, units)
  list(definition = paste0("`", name, "`: not derived by derivoce, so its ",
                           "meaning and units are not known here and should ",
                           "be described by the data author."),
       unit = unit, number = "real", scale = level_scale(name, unit),
       fixed = TRUE)
}

#' Unit of a source column, if the caller supplied one
#'
#' @param name the source column
#' @param units named vector of source units
#' @return an EML unit name, or `NA`
#' @keywords internal
source_unit <- function(name, units) {
  if (is.null(units) || !name %in% names(units)) return(NA_character_)
  unname(units[[name]])
}

#' A derived unit built from a source unit
#'
#' `NA` is returned when the source unit is unknown, rather than a guess. A
#' unit stated confidently and wrongly is worse than a unit left blank.
#'
#' @param source the source column name
#' @param units named vector of source units
#' @param per what the source unit is divided by, as an EML-style suffix
#' @return an EML unit name, or `NA`
#' @keywords internal
derived_unit <- function(source, units, per = NULL) {
  base <- source_unit(source, units)
  if (is.na(base)) return(NA_character_)
  if (is.null(per)) return(base)
  paste0(base, per)
}
