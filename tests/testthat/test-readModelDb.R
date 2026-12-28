test_that("readModelDb", {
  expect_error(
    readModelDb("foo"),
    regexp = "'name' not in database"
  )
  expect_true(is.function(readModelDb("PK_1cmt")))
  expect_message(
    readModelDb("oncology_xenograft_simeoni_2004"),
    "You can modify the number of damaged cell compartments"
  )
})

# Writes a one-model registry to `path` and gives it the modification time
# `mtime`, so a test controls whether the file looks changed. Uncompressed, so
# two registries whose model names have the same length have the same size.
.writeRegistry <- function(path, name, mtime) {
  saveRDS(data.frame(name = name, filename = paste0(name, ".R")), path, compress = FALSE)
  Sys.setFileTime(path, mtime)
}

test_that("the registry index is read once while the file is unchanged", {
  path <- withr::local_tempfile(fileext = ".rds")
  mtime <- as.POSIXct("2026-01-01 00:00:00", tz = "UTC")
  .writeRegistry(path, "model_a", mtime)
  expect_identical(.modelDbIndex(path), list(name = "model_a", filename = "model_a.R"))
  # Unreadable content of the same size and time: only a cached index survives it.
  writeBin(raw(file.size(path)), path)
  Sys.setFileTime(path, mtime)
  expect_identical(.modelDbIndex(path), list(name = "model_a", filename = "model_a.R"))
})

test_that("a rewritten registry is read again", {
  path <- withr::local_tempfile(fileext = ".rds")
  mtime <- as.POSIXct("2026-01-01 00:00:00", tz = "UTC")
  .writeRegistry(path, "model_a", mtime)
  expect_identical(.modelDbIndex(path)$name, "model_a")
  .writeRegistry(path, "model_b", mtime + 60)
  expect_identical(.modelDbIndex(path)$name, "model_b")
})

test_that("a registry at another path is not served from the cache", {
  mtime <- as.POSIXct("2026-01-01 00:00:00", tz = "UTC")
  pathA <- withr::local_tempfile(fileext = ".rds")
  pathB <- withr::local_tempfile(fileext = ".rds")
  .writeRegistry(pathA, "model_a", mtime)
  .writeRegistry(pathB, "model_b", mtime)
  expect_identical(file.size(pathA), file.size(pathB))
  expect_identical(.modelDbIndex(pathA)$name, "model_a")
  expect_identical(.modelDbIndex(pathB)$name, "model_b")
})

test_that("a missing or unreadable registry is an error and leaves nothing cached", {
  path <- withr::local_tempfile(fileext = ".rds")
  expect_error(suppressWarnings(.modelDbIndex(path)), "cannot open")
  writeBin(raw(64), path)
  expect_error(.modelDbIndex(path))
  expect_error(.modelDbIndex(path))
})

test_that("a registry without the lookup columns is an error that names them", {
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(data.frame(name = "model_a"), path)
  expect_error(.modelDbIndex(path), "has no column 'filename'", fixed = TRUE)
  saveRDS(data.frame(description = "a"), path)
  expect_error(.modelDbIndex(path), "has no column 'name', 'filename'", fixed = TRUE)
})
