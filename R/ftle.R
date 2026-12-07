#' Finite-Time Lyapunov Exponent
#'
#' The exponent measures how fast two initially neighbouring water parcels
#' separate over an integration window. Ridges of high FTLE mark Lagrangian
#' coherent structures, the transport barriers and convergence lines that
#' organise surface flow.
#'
#' The direction matters. `direction` is an argument rather than a fixed
#' choice:
#'
#' \itemize{ \item **Backward**, the default, integrates into the past. Ridges
#' are then *attracting* structures, the places where water arriving from
#' different origins converges. These are where buoyant particles and weak
#' swimmers pile up. Backward is usually the direction of interest for plankton
#' aggregation. \item **Forward** integrates into the future. Ridges are then
#' *repelling* structures, the barriers that neighbouring parcels straddle and
#' are pulled apart by. These separate water masses rather than concentrating
#' them. }
#'
#' Particles are seeded on the covariate grid at each time step and advected
#' through the time-varying velocity field with a fourth-order Runge-Kutta
#' scheme. The resulting flow map is differentiated to give the Cauchy-Green
#' strain tensor. The FTLE is then
#'
#' \deqn{\sigma = \frac{1}{|T|} \ln \sqrt{\lambda_{max}(C)}}
#'
#' where \eqn{\lambda_{max}(C)} is the largest eigenvalue of the strain tensor and
#' \eqn{T} the integration time. Units are inverse days.
#'
#' @section Values of zero:
#' \eqn{\lambda_{max}} is clamped to at least 1 before the logarithm. The FTLE
#' is never negative. \eqn{\lambda_{max} < 1} means a neighbourhood was
#' compressed in every direction over the window. A divergence-free flow cannot
#' do that. A surface flow with convergence can. That is a real result. It is
#' not an exponential separation rate. It is reported as 0. A zero means no net
#' separation. It covers both no deformation and net contraction. Where
#' convergence itself is the question, [flow_deformation()] gives the
#' divergence directly.
#'
#' @section Choosing an integration time:
#' `integration_days` sets the scale of structure the result resolves. Too
#' short a window accumulates no separation. Too long a window blurs the ridges
#' as particles wander far from where they started. For mesoscale ocean
#' features, days to a few weeks is the usual range.
#'
#' Note that monthly-mean velocity fields have already averaged away the eddies
#' that generate the sharpest structures. Those are what
#' `datamatch::accessCopernicus()` returns for a `P1M` product. FTLE computed
#' from monthly means is a real diagnostic of the mean circulation. It is not
#' the same quantity as FTLE from daily or hourly fields. Its ridges are
#' correspondingly smoother. Prefer a daily (`P1D`) product where the choice
#' exists.
#'
#' @param env_dat an `sf` POINT object with one row per location and time step,
#'   as datamatch's access functions return, on a
#'   regular lon/lat grid, containing eastward and northward velocity columns
#' @param u name of the eastward velocity column, in m/s
#' @param v name of the northward velocity column, in m/s
#' @param integration_days length of the integration window, in days
#' @param direction `"backward"` (attracting structures, the default) or
#'   `"forward"` (repelling structures)
#' @param step_hours Runge-Kutta step size, in hours. A smaller step is more
#'   accurate and slower, and the default resolves a particle crossing roughly
#'   one grid cell per step at typical shelf speeds.
#' @param name name for the new column
#' @return `env_dat` with an FTLE column added, in units of 1/day.
#'   Grid-boundary cells and particles that leave the domain or run aground are
#'   `NA`. A particle runs aground when any of the four cells its velocity is
#'   interpolated from is land (`NA` velocity). A single land cell is a
#'   barrier. Steps whose window runs past either end of the record are `NA`
#'   too, which on a record of a single time step is every step.
#' @examples
#' \dontrun{
#' env <- datamatch::accessCopernicus(
#'   dataset_id = "cmems_mod_glo_phy_my_0.083deg_P1D-m",
#'   vars = c("UO", "VO"), ...
#' )
#' # Where water converges - candidate aggregation sites
#' env <- ftle(env, integration_days = 14)       # UO and VO are the defaults
#' # Where water masses are pulled apart - transport barriers
#' env <- ftle(env, direction = "forward")
#'
#' # At depth: one model level per fetch
#' deep <- datamatch::accessCopernicus(vars = c("UO", "VO"), depth = c(100, 100), ...)
#' deep <- ftle(deep, integration_days = 14)
#' }
#' @references
#' Haller, G. (2015). Lagrangian coherent structures. *Annual Review of Fluid
#' Mechanics*, 47, 137-162.
#' @section Experimental:
#' Trajectories are integrated through the gridded velocity with a fixed
#' `step_hours`, bilinear interpolation, and land and the record ends as
#' barriers (`docs/audit.md`, items 2 and 50 to 52). Net contraction is
#' reported as zero (see "Values of zero"). The method is checked against an
#' analytic strain field rather than against a reference implementation on real
#' data.
#'
#' Improvements are welcome. See [experimental_functions()].
#' @export
ftle <- function(env_dat, u = "UO", v = "VO", integration_days = 14,
                 direction = c("backward", "forward"), step_hours = 6,
                 name = NULL) {
  experimental("ftle")
  direction <- match.arg(direction)
  resolve_vars(env_dat, c(u, v))
  warn_velocity_units(env_dat, u, v)
  warn_undated(env_dat)

  if (integration_days <= 0) {
    stop("integration_days must be positive; use `direction` to integrate ",
         "into the past.", call. = FALSE)
  }
  if (step_hours <= 0 || step_hours > integration_days * 24) {
    stop("step_hours must be positive and no longer than the integration window.",
         call. = FALSE)
  }

  steps <- time_steps(env_dat)
  step_times <- step_time_days(steps)
  velocity <- velocity_fields(env_dat, steps, u, v)

  sign <- if (direction == "backward") -1 else 1
  result <- rep(NA_real_, nrow(env_dat))
  left_domain <- 0
  past_record <- 0
  particles <- 0

  for (i in seq_len(nrow(steps))) {
    rows <- step_rows(env_dat, steps[i, ])
    seeds <- sf::st_coordinates(env_dat[rows, ])

    final <- advect(seeds, start_time = step_times[i],
                    duration = sign * integration_days,
                    step_days = step_hours / 24,
                    velocity = velocity, times = step_times)

    # A particle whose trajectory ran outside the velocity field comes back NA,
    # and poisons the central differences of its neighbours too. Counting them
    # is what lets an empty result be explained rather than just returned. The
    # two reasons are counted apart because they call for different fixes: a
    # larger box for one, a longer series for the other.
    lost <- !stats::complete.cases(final)
    ran_out <- attr(final, "past_record")
    left_domain <- left_domain + sum(lost & !ran_out)
    past_record <- past_record + sum(ran_out)
    particles <- particles + nrow(final)

    result[rows] <- ftle_from_flow_map(seeds, final, integration_days)
  }

  scale <- flow_scale(env_dat, u, v)
  reach <- displacement_km(scale$speed, integration_days)
  edge <- if (direction == "backward") "upstream" else "downstream"
  record_edge <- if (direction == "backward") "start" else "end"

  warn_lagrangian(
    "ftle", mean(is.na(result)),
    detail = paste0(
      if (nrow(steps) == 1) paste0(
        "The record has a single time step, so there is no flow to follow over ",
        "any window: one field has no time extent, and it is never held steady. "),
      "A ", integration_days, "-day integration at this field's median speed (",
      signif(scale$speed, 2), " m/s) carries a parcel about ", signif(reach, 2),
      " km, and the domain is ", signif(scale$width_km, 2), " by ",
      signif(scale$height_km, 2), " km. ", left_domain, " of ", particles,
      " particles left the velocity field or ran aground before the window was ",
      "up, and ", past_record, " ran past the ", record_edge, " of the record."),
    advice = if (past_record > left_domain) {
      paste0(
        "Most ran out of record: a step within integration_days of the ",
        record_edge, " of the series has no flow to follow, and fields are ",
        "never held steady past it. Fetch a longer series, or shorten ",
        "integration_days.")
    } else {
      paste0(
        "Shorten integration_days, or fetch a larger bounding box. Either way a ",
        "margin of roughly speed x integration_days is lost along the ", edge,
        " edge, so the usable area is always smaller than the area fetched. ",
        "Time steps within integration_days of the ", record_edge,
        " of the series are NA too: no flow is held steady past the record.")
    }
  )

  env_dat[[name %||% paste0(direction, "_ftle")]] <- result
  env_dat
}

#' Advect particles through a time-varying velocity field
#'
#' The scheme is fourth-order Runge-Kutta in lon/lat, with velocities converted
#' from m/s to degrees per day at each evaluation point.
#'
#' @param positions two-column matrix of starting lon/lat
#' @param start_time start time, in days
#' @param duration signed integration length in days; negative runs backwards
#' @param step_days step size in days
#' @param velocity list of two-layer `SpatRaster`s, one per time step
#' @param times numeric time of each raster, in days
#' @return two-column matrix of final lon/lat, and `NA` for particles that left
#'   the domain, ran aground, or ran past the record. The attribute
#'   `past_record` is a logical vector marking the last of those.
#' @keywords internal
advect <- function(positions, start_time, duration, step_days, velocity, times) {
  n_steps <- max(1, ceiling(abs(duration) / step_days))
  dt <- duration / n_steps
  time <- start_time
  past_record <- rep(FALSE, nrow(positions))

  for (step in seq_len(n_steps)) {
    alive <- stats::complete.cases(positions)

    k1 <- velocity_at(positions, time, velocity, times)
    k2 <- velocity_at(positions + 0.5 * dt * k1, time + 0.5 * dt, velocity, times)
    k3 <- velocity_at(positions + 0.5 * dt * k2, time + 0.5 * dt, velocity, times)
    k4 <- velocity_at(positions + dt * k3, time + dt, velocity, times)

    positions <- positions + (dt / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
    time <- time + dt

    # A step that needs flow from beyond the record loses every particle still
    # alive, whether or not it was about to leave the domain as well; that is a
    # shortage of record, and is reported as one.
    if (!within_record(time, times)) past_record <- past_record | alive
  }
  attr(positions, "past_record") <- past_record
  positions
}

#' Whether a time lies within the velocity record
#'
#' The tolerance absorbs floating-point drift in accumulated step times.
#'
#' @param time time in days
#' @param times numeric time of each raster, in days
#' @return `TRUE` or `FALSE`
#' @keywords internal
within_record <- function(time, times) {
  tolerance <- 1e-6
  time >= min(times) - tolerance && time <= max(times) + tolerance
}

#' Velocity in degrees per day at arbitrary positions and time
#'
#' Interpolation is bilinear in space and linear in time between the two
#' bracketing fields. Sampling the two bracketing rasters at the particle
#' positions and blending the values is equivalent to blending the rasters
#' first. It is also much cheaper.
#'
#' @param positions two-column matrix of lon/lat
#' @param time time in days
#' @param velocity list of two-layer `SpatRaster`s
#' @param times numeric time of each raster, in days
#' @return two-column matrix of dlon/dt and dlat/dt, in degrees per day
#' @keywords internal
velocity_at <- function(positions, time, velocity, times) {
  blended <- sample_velocity(positions, time, velocity, times)

  # m/s -> degrees/day. Longitude degrees shrink with the cosine of latitude, so
  # the same eastward speed moves a particle through more longitude near the pole.
  seconds_per_day <- 86400
  metres_per_degree <- 111320
  latitude <- positions[, 2]
  cos_lat <- cos(latitude * pi / 180)
  # Guard the pole, where the conversion diverges.
  cos_lat[abs(latitude) > 89.9] <- NA_real_

  cbind(
    blended[, 1] * seconds_per_day / (metres_per_degree * cos_lat),
    blended[, 2] * seconds_per_day / metres_per_degree
  )
}

#' Sample the velocity field at positions and a time
#'
#' Times outside the record return `NA` rather than the nearest field held
#' steady. A particle that runs past either end is lost. A record of one time
#' step has no extent at all. Only its own instant can be sampled.
#'
#' @inheritParams velocity_at
#' @return two-column matrix of eastward and northward velocity, in m/s
#' @keywords internal
sample_velocity <- function(positions, time, velocity, times) {
  # Outside the record there is no flow to sample. Holding the first or last
  # field steady would return finite values that look like measurements but are
  # steady-flow results, and nothing downstream could tell them apart, so the
  # particle has no velocity and is lost like one that left the domain. A
  # single field is the extreme case: every time but its own is outside.
  if (!within_record(time, times)) {
    return(matrix(NA_real_, nrow(positions), 2))
  }
  if (length(times) == 1) return(sample_field(velocity[[1]], positions))

  time <- min(max(time, min(times)), max(times))
  upper <- findInterval(time, times, all.inside = TRUE) + 1
  lower <- upper - 1

  span <- times[upper] - times[lower]
  weight <- if (span > 0) (time - times[lower]) / span else 0

  before <- sample_field(velocity[[lower]], positions)
  after <- sample_field(velocity[[upper]], positions)
  (1 - weight) * before + weight * after
}

#' Sample one velocity field bilinearly, with land and the edge as barriers
#'
#' `terra::extract(method = "bilinear")` interpolates from whichever of the
#' four surrounding cells are not `NA`. At the centre of a land cell it returns
#' the full velocity of the water beside it. A particle sails through a
#' one-cell wall of land. A 0/1 land layer is interpolated alongside the
#' velocity instead. Wherever that layer is above zero, some of the
#' interpolation weight sits on land. The velocity there is not known.
#'
#' The raster also extends half a cell beyond the outermost cell centres, where
#' there is only one row of cells to interpolate from. That margin is outside
#' the data. Positions in it have no velocity.
#'
#' @param field a `SpatRaster` from [velocity_fields()], or any two-layer
#'   velocity raster
#' @param positions two-column matrix of lon/lat
#' @return two-column matrix of eastward and northward velocity, in m/s, and
#'   `NA` on or beside land and outside the hull of cell centres
#' @keywords internal
sample_field <- function(field, positions) {
  field <- with_land(field)
  sampled <- as.matrix(terra::extract(field, positions, method = "bilinear"))
  velocity <- sampled[, 1:2, drop = FALSE]

  bounds <- as.vector(terra::ext(field))
  half <- terra::res(field) / 2
  slack <- 1e-9 * half
  inside <- positions[, 1] >= bounds[1] + half[1] - slack[1] &
    positions[, 1] <= bounds[2] - half[1] + slack[1] &
    positions[, 2] >= bounds[3] + half[2] - slack[2] &
    positions[, 2] <= bounds[4] - half[2] + slack[2]
  # A small allowance rather than exactly zero, so floating-point residue in
  # the interpolation weights does not ground a particle sitting on the centre
  # line next to a land cell.
  water <- !is.na(sampled[, 3]) & sampled[, 3] < 1e-6

  usable <- inside & water
  velocity[!(usable %in% TRUE), ] <- NA_real_
  velocity
}

#' Velocity fields for every time step, each with a land layer
#'
#' The fields are built once per call rather than per Runge-Kutta stage. A
#' stage samples them thousands of times.
#'
#' @param env_dat an `sf` POINT object
#' @param steps a time-step table from [time_steps()]
#' @param u,v names of the velocity columns
#' @return list of three-layer `SpatRaster`s holding `u`, `v` and `land`
#' @keywords internal
velocity_fields <- function(env_dat, steps, u, v) {
  lapply(seq_len(nrow(steps)), function(i) {
    with_land(rasterize_step(env_dat[step_rows(env_dat, steps[i, ]), ], c(u, v)))
  })
}

#' Add a 0/1 land layer to a velocity raster
#'
#' Land is wherever either velocity component is `NA`. Over a masked product
#' that is the coast. Over any product it is a gap in the lattice.
#'
#' @param field a two-layer velocity `SpatRaster`
#' @return `field` with a third layer, `land`, of 1 on land and 0 on water, or
#'   `field` unchanged if it already has one
#' @keywords internal
with_land <- function(field) {
  if (terra::nlyr(field) >= 3) return(field)
  land <- (is.na(field[[1]]) | is.na(field[[2]])) * 1
  names(land) <- "land"
  c(field, land)
}

#' FTLE from a flow map
#'
#' The flow map is differentiated to get the deformation gradient. The
#' Cauchy-Green strain tensor is formed from it. The exponential separation
#' rate is returned.
#'
#' Positions are converted to metres on an equirectangular plane about the grid
#' centre before differentiating. The strain tensor is then computed in a
#' single consistent metric rather than mixing degrees of longitude and
#' latitude, which have different physical lengths.
#'
#' @param seeds two-column matrix of starting lon/lat, on a regular grid
#' @param final two-column matrix of ending lon/lat
#' @param integration_days integration length in days, unsigned
#' @return numeric vector of FTLE values, in 1/day
#' @keywords internal
ftle_from_flow_map <- function(seeds, final, integration_days) {
  lon <- sort(unique(seeds[, 1]))
  lat <- sort(unique(seeds[, 2]))
  nx <- length(lon)
  ny <- length(lat)

  if (nx < 3 || ny < 3) {
    stop("An FTLE grid needs at least three points in each direction; central ",
         "differences have no interior otherwise.", call. = FALSE)
  }

  metres_per_degree <- 111320
  reference_lat <- mean(lat)
  cos_ref <- cos(reference_lat * pi / 180)

  to_x <- function(longitude) longitude * metres_per_degree * cos_ref
  to_y <- function(latitude) latitude * metres_per_degree

  # Lay the flow map out on the seed lattice so neighbours can be differenced.
  col <- match(seeds[, 1], lon)
  row <- match(seeds[, 2], lat)
  index <- cbind(col, row)

  final_x <- matrix(NA_real_, nx, ny)
  final_y <- matrix(NA_real_, nx, ny)
  final_x[index] <- to_x(final[, 1])
  final_y[index] <- to_y(final[, 2])

  dx <- (lon[2] - lon[1]) * metres_per_degree * cos_ref
  dy <- (lat[2] - lat[1]) * metres_per_degree

  interior_x <- 2:(nx - 1)
  interior_y <- 2:(ny - 1)

  # Deformation gradient by central differences on the seed grid.
  f11 <- (final_x[interior_x + 1, interior_y] - final_x[interior_x - 1, interior_y]) / (2 * dx)
  f12 <- (final_x[interior_x, interior_y + 1] - final_x[interior_x, interior_y - 1]) / (2 * dy)
  f21 <- (final_y[interior_x + 1, interior_y] - final_y[interior_x - 1, interior_y]) / (2 * dx)
  f22 <- (final_y[interior_x, interior_y + 1] - final_y[interior_x, interior_y - 1]) / (2 * dy)

  # Cauchy-Green strain tensor C = F'F, and its largest eigenvalue. For a
  # symmetric 2x2 the eigenvalues are closed-form, so no per-cell eigen() call.
  c11 <- f11^2 + f21^2
  c12 <- f11 * f12 + f21 * f22
  c22 <- f12^2 + f22^2

  trace <- c11 + c22
  gap <- sqrt(pmax((c11 - c22)^2 + 4 * c12^2, 0))
  lambda_max <- (trace + gap) / 2

  # lambda < 1 means net convergence over the window, which is a real result but
  # not an exponential separation rate; clamp so the FTLE is never negative.
  # Documented under "Values of zero" in ?ftle.
  values <- matrix(NA_real_, nx, ny)
  values[interior_x, interior_y] <- log(sqrt(pmax(lambda_max, 1))) / integration_days

  values[index]
}
