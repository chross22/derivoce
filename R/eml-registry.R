#' What each fixed-name derived column means
#'
#' These are the columns this package creates under a name of its own, rather
#' than by suffixing a source column. The registry is kept beside the suffix
#' registry so that adding a derivation and forgetting to describe it is one
#' obvious omission rather than a silent one.
#'
#' An entry may also carry `scale`, the EML measurement scale, where that is
#' not `"ratio"`. It is `"nominal"` for a flag or label, `"ordinal"` for a
#' ranked category and `"interval"` for a quantity with an arbitrary zero.
#'
#' @return a named list of `definition`, `unit`, and optionally `number` and
#'   `scale`
#' @keywords internal
eml_fixed_registry <- function() {
  list(
    speed = list(
      definition = "Current speed, the magnitude of the horizontal velocity vector, sqrt(u^2 + v^2), as `current_speed()` names it.",
      unit = "metersPerSecond"),
    EKE = list(
      definition = "Eddy kinetic energy, 0.5 * (u'^2 + v'^2), where the anomalies are departures from a mean whose definition is set by the `reference` argument.",
      unit = "metersSquaredPerSecondSquared"),
    shore_dist = list(
      definition = "Great-circle distance to the nearest coastline, from Natural Earth.",
      unit = "kilometer"),
    transport = list(
      definition = "Volume transport per unit depth across a section, the velocity normal to the section integrated along it, positive in the direction of the section normal. Multiply by a layer thickness for a volume flux.",
      unit = "metersSquaredPerSecond"),
    scotian_inflow = list(
      definition = "Volume transport per unit depth of Scotian Shelf Water across the Cape Sable section into the Gulf of Maine. Multiply by a layer thickness for a volume flux.",
      unit = "metersSquaredPerSecond"),
    channel_inflow = list(
      definition = "Volume transport per unit depth across the Northeast Channel section. Multiply by a layer thickness for a volume flux.",
      unit = "metersSquaredPerSecond"),
    egom_salinity = list(
      definition = "Eastern Gulf of Maine surface salinity anomaly, an index of winter Scotian Shelf inflow after Grodsky et al. (2025).",
      unit = "practicalSalinityUnit"),
    sigma_theta = list(
      definition = "Potential density anomaly (sigma-theta): density at one atmosphere from the UNESCO (1983) equation of state, minus 1000.",
      unit = "kilogramPerCubicMeter",
      # The zero is the subtracted 1000, not an absence of mass.
      scale = "interval"),
    density = list(
      definition = "Potential density at one atmosphere, from the UNESCO (1983) equation of state, as `potential_density()` names it.",
      unit = "kilogramPerCubicMeter"),
    N2 = list(
      definition = "Buoyancy frequency squared, -(g/rho0) * d(rho)/dz, between two depths. Positive where the column is stably stratified.",
      unit = "perSecondSquared"),
    N = list(
      definition = "Buoyancy frequency between two depths, as `buoyancy_frequency()` names it.",
      unit = "perSecond"),
    eady_growth = list(
      definition = "Eady growth rate of baroclinic instability, 0.31 * |f| * |dU/dz| / N, in the maximum-growth form of Lindzen and Farrell (1980) for the instability of Eady (1949).",
      unit = "perDay"),
    eady_growth_per_s = list(
      definition = "Eady growth rate of baroclinic instability, 0.31 * |f| * |dU/dz| / N, in the maximum-growth form of Lindzen and Farrell (1980) for the instability of Eady (1949). Per second rather than per day.",
      unit = "perSecond"),
    vorticity = list(
      definition = "Relative vorticity, dv/dx - du/dy. Positive is counter-clockwise.",
      unit = "perSecond"),
    divergence = list(
      definition = "Horizontal divergence, du/dx + dv/dy. Negative is convergence.",
      unit = "perSecond"),
    normal_strain = list(
      definition = "Normal component of strain, du/dx - dv/dy.",
      unit = "perSecond"),
    shear_strain = list(
      definition = "Shear component of strain, dv/dx + du/dy.",
      unit = "perSecond"),
    strain_rate = list(
      definition = "Total strain rate, the magnitude of the two strain components.",
      unit = "perSecond"),
    okubo_weiss = list(
      definition = "Okubo-Weiss parameter, Sn^2 + Ss^2 - zeta^2. Negative where rotation dominates, which is the interior of a coherent eddy.",
      unit = "perSecondSquared"),
    rossby = list(
      definition = "Rossby number, relative vorticity divided by the Coriolis parameter.",
      unit = "dimensionless"),
    in_eddy = list(
      definition = "Whether the cell lies inside an identified eddy: 1 inside, 0 outside, missing where Okubo-Weiss could not be computed.",
      unit = "dimensionless", number = "integer", scale = "nominal"),
    polarity = list(
      definition = "Sense of rotation of the eddy containing this cell: +1 cyclonic, -1 anticyclonic.",
      unit = "dimensionless", number = "integer", scale = "nominal"),
    radius = list(
      definition = "Equivalent radius of the eddy containing this cell, sqrt(area/pi), as `detect_eddies()` names it.",
      unit = "kilometer"),
    radius_m = list(
      definition = "Equivalent radius of the eddy containing this cell, sqrt(area/pi).",
      unit = "meter"),
    eddy_dist = list(
      definition = "Distance to the nearest identified eddy, zero inside one.",
      unit = "kilometer"),
    eddy_dist_m = list(
      definition = "Distance to the nearest identified eddy, zero inside one.",
      unit = "meter"),
    cyclonic_eddy_dist = list(
      definition = "Distance to the nearest cyclonic eddy, zero inside one.",
      unit = "kilometer"),
    cyclonic_eddy_dist_m = list(
      definition = "Distance to the nearest cyclonic eddy, zero inside one.",
      unit = "meter"),
    anticyclonic_eddy_dist = list(
      definition = "Distance to the nearest anticyclonic eddy, zero inside one.",
      unit = "kilometer"),
    anticyclonic_eddy_dist_m = list(
      definition = "Distance to the nearest anticyclonic eddy, zero inside one.",
      unit = "meter"),
    forward_ftle = list(
      definition = "Forward finite-time Lyapunov exponent, marking repelling structures and transport barriers.",
      unit = "perDay"),
    backward_ftle = list(
      definition = "Backward finite-time Lyapunov exponent, marking attracting structures where material accumulates.",
      unit = "perDay"),
    forward_fsle = list(
      definition = "Forward finite-size Lyapunov exponent.",
      unit = "perDay"),
    backward_fsle = list(
      definition = "Backward finite-size Lyapunov exponent.",
      unit = "perDay"),
    forward_residence = list(
      definition = "Time water starting in this cell remains inside the region before leaving. Right-censored at the tracking limit.",
      unit = "nominalDay"),
    backward_residence = list(
      definition = "Time water arriving in this cell had already spent inside the region. Right-censored at the tracking limit.",
      unit = "nominalDay"),
    mhw_event = list(
      definition = "Whether the cell is within a marine heatwave or cold spell, after Hobday et al. (2016): 1 within, 0 outside.",
      unit = "dimensionless", number = "integer", scale = "nominal"),
    mhw_category = list(
      definition = "Marine heatwave category after Hobday et al. (2018): 1 moderate, 2 strong, 3 severe, 4 extreme.",
      unit = "dimensionless", number = "integer", scale = "ordinal"),
    mhw_duration = list(
      definition = "Length of the marine heatwave containing this cell, in time steps of the input series.",
      unit = "number", number = "whole")
  )
}

#' What each suffixed derived column means
#'
#' Patterns are matched against the end of a column name, longest first, so
#' that `_front_dist` is not mistaken for a rolling statistic. Each entry
#' supplies a function giving the unit. Most derived units are built from the
#' source column's own unit.
#'
#' An entry with `keeps_level = TRUE` holds values on the source's own scale,
#' as a lag or a trailing mean does. It takes the source's measurement scale.
#' For example, a lag of a Celsius temperature is interval, like the
#' temperature itself. Every other entry is a difference, rate, distance or
#' fraction. Those have a true zero and are ratio.
#'
#' @return a list of pattern entries
#' @keywords internal
eml_suffix_registry <- function() {
  list(
    list(pattern = "_front_dist_m$",
         definition = "Distance to the nearest front, found by thresholding the horizontal gradient after Belkin and O'Reilly (2009).",
         unit = function(source, units) "meter"),
    list(pattern = "_front_dist$",
         definition = "Distance to the nearest front, found by thresholding the horizontal gradient after Belkin and O'Reilly (2009).",
         unit = function(source, units) "kilometer"),
    list(pattern = "_front_freq$",
         definition = "Fraction of time steps in which this cell was itself frontal.",
         unit = function(source, units) "dimensionless"),
    list(pattern = "_box_anom$",
         definition = "Departure of the box mean from its reference, one value per time step broadcast to every row.",
         unit = function(source, units) derived_unit(source, units)),
    # Before the per-kilometre patterns, which would not match these anyway,
    # but a reader looking for the metre forms finds them beside their kin.
    list(pattern = "_grad_per_m_x$",
         definition = "Eastward component of the horizontal gradient, by central differences.",
         unit = function(source, units) derived_unit(source, units, "PerMeter")),
    list(pattern = "_grad_per_m_y$",
         definition = "Northward component of the horizontal gradient, by central differences.",
         unit = function(source, units) derived_unit(source, units, "PerMeter")),
    list(pattern = "_grad_per_m$",
         definition = "Magnitude of the horizontal gradient, by central differences on the lon/lat lattice, per unit distance rather than per degree.",
         unit = function(source, units) derived_unit(source, units, "PerMeter")),
    list(pattern = "_grad_x$",
         definition = "Eastward component of the horizontal gradient, by central differences.",
         unit = function(source, units) derived_unit(source, units, "PerKilometer")),
    list(pattern = "_grad_y$",
         definition = "Northward component of the horizontal gradient, by central differences.",
         unit = function(source, units) derived_unit(source, units, "PerKilometer")),
    list(pattern = "_grad$",
         definition = "Magnitude of the horizontal gradient, by central differences on the lon/lat lattice, per unit distance rather than per degree.",
         unit = function(source, units) derived_unit(source, units, "PerKilometer")),
    list(pattern = "_vgrad$",
         definition = "Vertical difference between two levels, a stratification index.",
         unit = function(source, units) NA_character_),
    # The time unit of the rate is `per` in temporal_gradient(), which the
    # column name does not record, so no unit can be built from the name. The
    # source unit would be wrong by the missing denominator (audit item 6,
    # docs/audit.md, Section 5.1).
    list(pattern = "_tgrad$",
         definition = "Rate of change since the step one calendar unit earlier, per the time unit set by `per` in temporal_gradient(). The column name does not record that time unit, so the unit must be given in `units`, for example `celsiusPerMonth`.",
         unit = function(source, units) NA_character_),
    list(pattern = "_int$",
         definition = "Covariate accumulated over preceding time steps.",
         unit = function(source, units) derived_unit(source, units),
         keeps_level = TRUE),
    # Before `_residual$`: water_mass_fraction() names its residual
    # `<name>_frac_residual`, which is a distance in T-S space and not a
    # remainder of the decomposition.
    list(pattern = "_frac_residual$",
         definition = "Perpendicular distance in temperature-salinity space from the mixing line joining the two endmembers, with each axis divided by the endmember separation in that variable. Near zero where the water is a mixture of the two endmembers; large where it is not, and the paired fraction then means little.",
         unit = function(source, units) "dimensionless"),
    list(pattern = "_seasonal$",
         definition = "Repeating seasonal component, estimated jointly with the trend and centred on zero.",
         unit = function(source, units) derived_unit(source, units)),
    list(pattern = "_residual$",
         definition = "What remains once the mean, the trend and the seasonal cycle are removed.",
         unit = function(source, units) derived_unit(source, units)),
    list(pattern = "_trend$",
         definition = "Fitted long-term component, centred on zero.",
         unit = function(source, units) derived_unit(source, units)),
    # residence_time() names its flag `<name>_censored`, whatever `name` is.
    list(pattern = "_censored$",
         definition = "1 where the particle was still inside the box at max_days, so the paired residence time is a lower bound; 0 where it left and the residence time is a measured duration.",
         unit = function(source, units) "dimensionless",
         number = "integer", scale = "nominal"),
    list(pattern = "_slope_se$",
         definition = "Standard error of the rate of long-term change, from the joint fit of trend and seasonal cycle, assuming independent residuals; too small where they are autocorrelated.",
         unit = function(source, units) derived_unit(source, units, "PerYear")),
    list(pattern = "_slope$",
         definition = "Rate of long-term change, one value per cell.",
         unit = function(source, units) derived_unit(source, units, "PerYear")),
    list(pattern = "_anom$",
         definition = "Departure from this cell's own mean, over the whole record or within calendar month.",
         unit = function(source, units) derived_unit(source, units)),
    list(pattern = "_z$",
         definition = "Departure from this cell's own mean, divided by that cell's standard deviation.",
         unit = function(source, units) "dimensionless"),
    list(pattern = "_frac$",
         definition = "Fraction of the water present originating from the named endmember, by temperature-salinity mixing.",
         unit = function(source, units) "dimensionless"),
    list(pattern = "_lag[0-9]+(step|hour|day|month|year)?$",
         definition = "Covariate lagged by a fixed number of positions or of calendar units.",
         unit = function(source, units) derived_unit(source, units),
         keeps_level = TRUE),
    list(pattern = "_(mean|min|max|sum|median)[0-9]+(hour|day|month|year)?$",
         definition = "Summary of a trailing window ending at, and including, the current time step.",
         unit = function(source, units) derived_unit(source, units),
         keeps_level = TRUE),
    # A spread is a difference, so it has a true zero whatever the source's is.
    list(pattern = "_(sd|range)[0-9]+(hour|day|month|year)?$",
         definition = "Summary of a trailing window ending at, and including, the current time step.",
         unit = function(source, units) derived_unit(source, units))
  )
}

#' Declarations for units outside the EML dictionary
#'
#' EML validates against a fixed dictionary of 195 units. These are the units
#' this package produces that are not in it, in the shape a `unitList`
#' needs.
#'
#' @return a data frame of custom unit declarations
#' @keywords internal
eml_unit_registry <- function() {
  data.frame(
    id = c("perSecond", "perSecondSquared", "perDay",
           "metersSquaredPerSecondSquared", "practicalSalinityUnit",
           "celsiusPerKilometer", "celsiusPerMeter", "celsiusPerYear", "sverdrup",
           "millimolesPerCubicMeter", "milligramsPerSquareMeterPerDay",
           "milligramsPerCubicMeterPerDay", "wattsPerSquareMeter"),
    unitType = c("frequency", "unknown", "frequency", "unknown", "dimensionless",
                 "unknown", "unknown", "unknown", "volumetricRate", "amountOfSubstance",
                 "unknown", "unknown", "powerPerArea"),
    parentSI = c("hertz", NA, "hertz", NA, NA, NA, NA, NA,
                 "cubicMetersPerSecond", "molePerCubicMeter", NA, NA, "watt"),
    multiplierToSI = c(1, NA, 1 / 86400, NA, NA, NA, NA, NA,
                       1e6, 0.001, NA, NA, 1),
    description = c(
      "Reciprocal seconds, as for vorticity, divergence, strain rate and buoyancy frequency.",
      "Reciprocal seconds squared, as for the Okubo-Weiss parameter and the square of the buoyancy frequency.",
      "Reciprocal days, as for Lyapunov exponents and the Eady growth rate.",
      "Metres squared per second squared, the unit of kinetic energy per unit mass.",
      "Practical Salinity Unit, dimensionless on the Practical Salinity Scale 1978.",
      "Degrees Celsius per kilometre, as for a horizontal temperature gradient.",
      "Degrees Celsius per metre, as for a horizontal temperature gradient with `per = \"m\"`.",
      "Degrees Celsius per year, as for a fitted temperature trend.",
      "Sverdrup, 10^6 cubic metres per second, the conventional unit of ocean volume transport.",
      "Millimoles per cubic metre, as datamatch serves nitrate, phosphate and dissolved oxygen.",
      "Milligrams per square metre per day, as datamatch serves satellite primary production.",
      "Milligrams per cubic metre per day, as datamatch serves modelled net primary production.",
      "Watts per square metre, as FVCOM serves shortwave radiation and net surface heat flux."
    ),
    stringsAsFactors = FALSE
  )
}

#' The units EML's dictionary defines
#'
#' These are the 195 unit ids of the EML 2.1.1 standard dictionary. A unit
#' outside this list must be declared as a custom unit or the document does not
#' validate. The list is hardcoded so that [eml_custom_units()] needs no
#' suggested package at run time. A test checks it against the dictionary
#' shipped with `emld`.
#'
#' @return a character vector of unit ids
#' @keywords internal
eml_standard_units <- function() {
  c(
    "dimensionless", "second", "meter", "kilogram", "kelvin", "coulomb",
    "ampere", "mole", "candela", "number", "cubicMeter", "nominalMinute",
    "nominalHour", "nominalDay", "nominalWeek", "nominalYear",
    "nominalLeapYear", "nanogram", "microgram", "milligram", "centigram",
    "decigram", "gram", "dekagram", "hectogram", "megagram", "tonne",
    "pound", "ton", "celsius", "fahrenheit", "nanometer", "micrometer",
    "micron", "millimeter", "centimeter", "decimeter", "dekameter",
    "hectometer", "kilometer", "megameter", "angstrom", "inch",
    "Foot_US", "foot", "Foot_Gold_Coast", "fathom", "nauticalMile",
    "yard", "Yard_Indian", "Link_Clarke", "Yard_Sears", "mile",
    "nanosecond", "microsecond", "millisecond", "centisecond",
    "decisecond", "dekasecond", "hectosecond", "kilosecond",
    "megasecond", "minute", "hour", "kiloliter", "microliter",
    "milliliter", "liter", "gallon", "quart", "bushel", "cubicInch",
    "pint", "radian", "degree", "grad", "megahertz", "kilohertz",
    "hertz", "millihertz", "newton", "joule", "calorie",
    "britishThermalUnit", "footPound", "lumen", "lux", "becquerel",
    "gray", "sievert", "katal", "henry", "megawatt", "kilowatt", "watt",
    "milliwatt", "megavolt", "kilovolt", "volt", "millivolt", "farad",
    "ohm", "ohmMeter", "siemen", "weber", "tesla", "pascal",
    "megapascal", "kilopascal", "atmosphere", "bar", "millibar",
    "kilogramsPerSquareMeter", "gramsPerSquareMeter",
    "milligramsPerSquareMeter", "kilogramsPerHectare", "tonnePerHectare",
    "poundsPerSquareInch", "kilogramPerCubicMeter",
    "milliGramsPerMilliLiter", "gramsPerLiter",
    "milligramsPerCubicMeter", "microgramsPerLiter",
    "milligramsPerLiter", "gramsPerCubicCentimeter",
    "gramsPerMilliliter", "gramsPerLiterPerDay", "litersPerSecond",
    "cubicMetersPerSecond", "cubicFeetPerSecond", "squareMeter", "are",
    "hectare", "squareKilometers", "squareMillimeters",
    "squareCentimeters", "acre", "squareFoot", "squareYard",
    "squareMile", "litersPerSquareMeter", "bushelsPerAcre",
    "litersPerHectare", "squareMeterPerKilogram", "metersPerSecond",
    "metersPerDay", "feetPerDay", "feetPerSecond", "feetPerHour",
    "yardsPerSecond", "milesPerHour", "milesPerSecond", "milesPerMinute",
    "centimetersPerSecond", "millimetersPerSecond", "centimeterPerYear",
    "knots", "kilometersPerHour", "metersPerSecondSquared", "waveNumber",
    "cubicMeterPerKilogram", "cubicMicrometersPerGram",
    "amperePerSquareMeter", "amperePerMeter", "molePerCubicMeter",
    "molarity", "molality", "candelaPerSquareMeter",
    "metersSquaredPerSecond", "metersSquaredPerDay", "feetSquaredPerDay",
    "kilogramsPerMeterSquaredPerSecond",
    "gramsPerCentimeterSquaredPerSecond", "gramsPerMeterSquaredPerYear",
    "gramsPerHectarePerDay", "kilogramsPerHectarePerYear",
    "kilogramsPerMeterSquaredPerYear", "molesPerKilogram",
    "molesPerGram", "millimolesPerGram", "molesPerKilogramPerSecond",
    "nanomolesPerGramPerSecond", "kilogramsPerSecond", "tonnesPerYear",
    "gramsPerYear", "numberPerMeterSquared", "numberPerKilometerSquared",
    "numberPerMeterCubed", "numberPerLiter", "numberPerMilliliter",
    "metersPerGram", "numberPerGram", "gramsPerGram",
    "microgramsPerGram", "cubicCentimetersPerCubicCentimeters"
  )
}

#' The denominators a derived unit is composed with
#'
#' A derived unit is the source unit with one of these appended, as `celsius`
#' and `PerKilometer` make `celsiusPerKilometer`. `factor` converts the
#' denominator to its SI unit, a metre or a second. It is `NA` for a calendar
#' month or year, whose length varies.
#'
#' @return a data frame of `suffix`, `word`, `dimension` and `factor`
#' @keywords internal
eml_unit_denominators <- function() {
  data.frame(
    suffix = c("PerKilometer", "PerMeter", "PerHour", "PerDay", "PerMonth",
               "PerYear"),
    word = c("kilometre", "metre", "hour", "day", "month", "year"),
    dimension = c("length", "length", "time", "time", "time", "time"),
    factor = c(1e-3, 1, 1 / 3600, 1 / 86400, NA, NA),
    stringsAsFactors = FALSE
  )
}

#' Declare a composed unit
#'
#' The custom unit declaration is built for a unit that is a known unit divided
#' by one of [eml_unit_denominators()], such as `metersPerSecondPerKilometer`
#' for a velocity gradient or `milligramsPerCubicMeterPerYear` for a
#' chlorophyll trend. These are not in EML's dictionary. The combinations are
#' too many to list in [eml_unit_registry()].
#'
#' The SI parent and multiplier are given only where the quotient is a unit the
#' dictionary defines. A speed per length is a frequency, and so is a
#' dimensionless quantity per hour or day. Otherwise the unit type, parent and
#' multiplier are `NA`. Naming a parent the dictionary lacks would be worse.
#'
#' @param id the unit id
#' @return a one-row data frame in the shape of [eml_unit_registry()], or
#'   `NULL` if `id` is not a known unit with a known denominator
#' @keywords internal
compose_unit <- function(id) {
  known <- c(eml_standard_units(), eml_unit_registry()$id)
  per <- eml_unit_denominators()
  for (i in seq_len(nrow(per))) {
    suffix <- per$suffix[i]
    if (!endsWith(id, suffix)) next
    stem <- substring(id, 1, nchar(id) - nchar(suffix))
    if (!stem %in% known) next

    frequency <- !is.na(per$factor[i]) &&
      ((stem == "metersPerSecond" && per$dimension[i] == "length") ||
         (stem == "dimensionless" && per$dimension[i] == "time"))
    return(data.frame(
      id = id,
      unitType = if (frequency) "frequency" else NA_character_,
      parentSI = if (frequency) "hertz" else NA_character_,
      multiplierToSI = if (frequency) per$factor[i] else NA_real_,
      description = paste0("`", stem, "` per ", per$word[i],
                           ", the unit of a column derived by derivoce."),
      stringsAsFactors = FALSE
    ))
  }
  NULL
}

#' EML units for the variables datamatch serves
#'
#' This table translates datamatch's own unit strings into EML unit ids, so
#' that [eml_attributes()] can resolve the source columns of a normal workflow
#' without being told what each one holds. Derived units are built on top of
#' these. A temperature gradient becomes degrees per kilometre without the
#' caller naming either part.
#'
#' The table is hardcoded rather than read from datamatch at runtime. datamatch
#' is deliberately not a dependency of this package. The cost is that the table
#' can fall behind. A test checks it against the live catalogue whenever
#' datamatch is installed. It reports any variable this table has not been told
#' about.
#'
#' @return a named character vector, variable name to EML unit id
#' @keywords internal
datamatch_units <- function() {
  c(
    # Copernicus physics
    SST = "celsius", BOTT = "celsius",
    SSS = "practicalSalinityUnit", BOTS = "practicalSalinityUnit",
    UO = "metersPerSecond", VO = "metersPerSecond",
    SSH = "meter", MLD = "meter", SIC = "dimensionless",
    # Surface forcing. Wind stress is N/m^2, which is a pascal exactly.
    WSPD = "metersPerSecond", UWND = "metersPerSecond",
    VWND = "metersPerSecond",
    TAUX = "pascal", TAUY = "pascal", TAU = "pascal",
    # Copernicus biogeochemistry
    CHL = "milligramsPerCubicMeter", CHL_MODEL = "milligramsPerCubicMeter",
    DIATO = "milligramsPerCubicMeter", DINO = "milligramsPerCubicMeter",
    PP = "milligramsPerSquareMeterPerDay",
    NPP_MODEL = "milligramsPerCubicMeterPerDay",
    NO3 = "millimolesPerCubicMeter", PO4 = "millimolesPerCubicMeter",
    O2 = "millimolesPerCubicMeter", PH = "dimensionless",
    # Seafloor terrain, from attach_bathymetry()
    DEPTH = "meter", SLOPE = "degree", ASPECT = "degree", TPI = "meter",
    # Climate indices, from attach_climate_index(). The oscillation indices are
    # standardized anomalies; AMOC is a transport in Sverdrups.
    NAO = "dimensionless", AO = "dimensionless", AMO = "dimensionless",
    PDO = "dimensionless", LCR = "dimensionless", AMOC = "sverdrup",
    # Satellite wind observation counts, from accessCCMP()
    NOBS = "number",
    # HYCOM adds bottom velocities beside the bottom temperature and salinity
    UO_BOTTOM = "metersPerSecond", VO_BOTTOM = "metersPerSecond",
    # FVCOM adds depth-averaged velocities and surface fluxes
    UBAR = "metersPerSecond", VBAR = "metersPerSecond",
    SWRAD = "wattsPerSquareMeter", NHF = "wattsPerSquareMeter",
    # The built-in ERDDAP datasets add a satellite SST uncertainty and an
    # ice fraction beside variables already named above
    SST_ERROR = "celsius", ICE = "dimensionless"
  )
}
