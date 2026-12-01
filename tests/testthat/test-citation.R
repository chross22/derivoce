# The package's own citation.
#
# Offline and cheap, so it belongs here rather than in the scheduled citation
# check: it wants to run on every push, not quarterly.
#
# Three failure modes, all silent:
#   * no inst/CITATION, so citation("derivoce") falls back to an auto-generated
#     entry with no author and no URL;
#   * a version hard-coded in inst/CITATION, which goes stale the moment
#     DESCRIPTION is bumped and then disagrees between machines;
#   * a README that never tells anyone how to cite the package.

pkg_root <- function() {
  for (p in c(".", "..", "../..", "../../..")) {
    if (file.exists(file.path(p, "DESCRIPTION"))) return(p)
  }
  NA_character_
}

test_that("inst/CITATION exists and parses", {
  root <- pkg_root()
  skip_if(is.na(root), "package root not found")

  cit <- file.path(root, "inst", "CITATION")
  expect_true(file.exists(cit))

  ver <- read.dcf(file.path(root, "DESCRIPTION"), fields = "Version")[1, 1]
  parsed <- utils::readCitationFile(
    cit, meta = list(Package = "derivoce", Version = ver)
  )
  expect_gte(length(parsed), 1)
})

test_that("inst/CITATION does not hard-code a version", {
  root <- pkg_root()
  skip_if(is.na(root), "package root not found")
  cit <- file.path(root, "inst", "CITATION")
  skip_if_not(file.exists(cit))

  ver <- read.dcf(file.path(root, "DESCRIPTION"), fields = "Version")[1, 1]
  txt <- paste(readLines(cit, warn = FALSE), collapse = " ")
  hard <- unique(unlist(regmatches(
    txt, gregexpr("[0-9]+[.][0-9]+[.][0-9]+([.][0-9]+)?", txt)
  )))
  # meta$Version is the only acceptable source, so nothing but the current
  # version should ever appear literally.
  expect_setequal(setdiff(hard, ver), character(0))
})

test_that("the citation year comes from the package, not the clock", {
  # The year was format(Sys.Date(), "%Y"), so the same installed version cited
  # itself as 2026 this year and 2027 the next (docs/audit.md, item 36).
  root <- pkg_root()
  skip_if(is.na(root), "package root not found")
  cit <- file.path(root, "inst", "CITATION")
  skip_if_not(file.exists(cit))

  year_of <- function(meta) {
    parsed <- utils::readCitationFile(
      cit, meta = c(list(Package = "derivoce", Version = "0.2.0"), meta)
    )
    unclass(parsed)[[1]]$year
  }

  expect_equal(year_of(list(Date = "2019-03-01")), "2019")
  expect_equal(year_of(list(`Date/Publication` = "2021-06-30 12:00:00 UTC")),
               "2021")
  expect_equal(year_of(list(Packaged = "2022-01-05 10:00:00 UTC; builder")),
               "2022")
  # The release date outranks the build date.
  expect_equal(year_of(list(Date = "2019-03-01",
                            Packaged = "2022-01-05 10:00:00 UTC; builder")),
               "2019")
  # No date in the metadata: no year, rather than today's.
  expect_null(year_of(list()))
})

test_that("the README says how to cite the package", {
  root <- pkg_root()
  skip_if(is.na(root), "package root not found")
  rd <- file.path(root, "README.md")
  skip_if_not(file.exists(rd))

  txt <- paste(readLines(rd, warn = FALSE), collapse = "\n")
  expect_match(txt, "(?im)^#+\\s*(how to )?cit(e|ing|ation)", perl = TRUE, all = FALSE)
  expect_match(txt, "derivoce", fixed = TRUE)
})
