# The note that a function is experimental: once per function per session, only
# for the call the user made, and silenced by an option.

loud <- function(code) {
  old <- options(derivoce.quiet_experimental = FALSE)
  noted <- derivoce:::experimental_noted
  rm(list = ls(noted), envir = noted)
  on.exit({
    options(old)
    rm(list = ls(noted), envir = noted)
  })
  force(code)
}

notes <- function(expr) {
  seen <- character()
  withCallingHandlers(expr, derivoce_experimental = function(m) {
    seen <<- c(seen, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  seen
}

test_that("every listed function is exported and announces itself", {
  listed <- experimental_functions()
  expect_true(all(listed %in% getNamespaceExports("derivoce")))
  for (name in listed) {
    body_text <- paste(deparse(body(get(name, asNamespace("derivoce")))),
                       collapse = "\n")
    expect_match(body_text, paste0("experimental(\"", name, "\")"),
                 fixed = TRUE, info = name)
  }
})

test_that("the note is shown once per session and names the function", {
  loud({
    first <- notes(eastern_gom_box())
    second <- notes(eastern_gom_box())
  })
  expect_length(first, 1)
  expect_match(first, "eastern_gom_box() is experimental", fixed = TRUE)
  expect_match(first, "github.com/chross22/derivoce/issues", fixed = TRUE)
  expect_length(second, 0)
})

test_that("an experimental function used inside another adds no note", {
  env <- make_env(function(lon, lat, year, month) 32 + month,
                  lon = seq(-68, -66, by = 0.25), lat = seq(43, 44.5, by = 0.25),
                  years = 2020:2022, months = 1:3)
  env$SSS <- env$SST

  seen <- loud(notes(eastern_gom_salinity(env)))
  expect_length(seen, 1)
  expect_match(seen, "eastern_gom_salinity()", fixed = TRUE)
})

test_that("the option silences the note", {
  seen <- loud({
    options(derivoce.quiet_experimental = TRUE)
    notes(eastern_gom_box())
  })
  expect_length(seen, 0)
})

test_that("stable functions say nothing", {
  env <- make_env(function(lon, lat, year, month) lon + lat)
  expect_length(loud(notes(horizontal_gradient(env, "SST"))), 0)
})
