# A function assigned twice at the top level of R/ is loaded as its last
# definition, and the tests pass or fail on that copy alone. A block of a file
# pasted or merged in twice looks exactly like this.

.topLevelFunctionNames <- function(file) {
  exprs <- parse(file, keep.source = FALSE)
  unlist(lapply(exprs, function(e) {
    assigns <- is.call(e) && length(e) == 3L && as.character(e[[1L]])[[1L]] %in% c("<-", "=") && is.name(e[[2L]])
    if (assigns && is.call(e[[3L]]) && identical(e[[3L]][[1L]], as.name("function"))) as.character(e[[2L]])
  }))
}

test_that("no function is defined twice in the package source", {
  dir <- file.path(.sourceTreeRoot(), "R")
  # An installed package has an R/ directory too, holding the lazy-load
  # database and no source, so the gate is a source file, not the directory.
  .skipIfNoSourceTree(file.path(dir, "modeldb.R"), "package source")
  files <- list.files(dir, pattern = "[.]R$", full.names = TRUE)
  expect_gt(length(files), 10L)
  defined <- lapply(files, .topLevelFunctionNames)
  where <- rep(basename(files), lengths(defined))
  names <- unlist(defined)
  twice <- unique(names[duplicated(names)])
  expect_identical(
    vapply(twice, function(n) paste0(n, " (", paste(where[names == n], collapse = ", "), ")"), character(1)),
    stats::setNames(character(), character())
  )
})

test_that("the scan for repeated definitions finds one", {
  file <- withr::local_tempfile(fileext = ".R")
  writeLines(c("f <- function(x) x", "k <- 1", "k <- k + 1", "g = function() 2", "f <- function(x) x + 1"), file)
  expect_identical(.topLevelFunctionNames(file), c("f", "g", "f"))
  writeLines("k <- 1", file)
  expect_null(.topLevelFunctionNames(file))
})
