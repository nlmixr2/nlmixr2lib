test_that("modeldb is correctly generated", {
  expect_true("PK_3cmt" %in% modeldb$name)
})

# Fixture model files for the build tests. The clean ones are the shipped PK
# templates, or PK_1cmt under another name; each broken one differs from a
# clean one in a single way, so it fails for exactly one reason.
.templateModelLines <- function(name) {
  readLines(system.file("modeldb", paste0(name, ".R"), package = "nlmixr2lib"))
}

# PK_1cmt with its function renamed to `newName`; `dropDescription` removes the
# required `description`, an error-severity convention issue.
.renamedTemplate <- function(newName, dropDescription = FALSE) {
  x <- sub("^PK_1cmt <- function", paste0(newName, " <- function"), .templateModelLines("PK_1cmt"))
  if (dropDescription) {
    x <- x[!grepl("^\\s*description <- ", x)]
  }
  x
}

# Five files in C-collation order: three clean, one with a convention error
# and one that cannot load (its function name does not match its file name).
.buildFixtureFiles <- function() {
  list(
    "PK_1cmt.R" = .templateModelLines("PK_1cmt"),
    "PK_2cmt.R" = .templateModelLines("PK_2cmt"),
    "sub/Fixture_2026_clean.R" = .renamedTemplate("Fixture_2026_clean"),
    "sub/Fixture_2026_mismatch.R" = .renamedTemplate("Other_2026_name"),
    "sub/Fixture_2026_nodesc.R" = .renamedTemplate("Fixture_2026_nodesc", dropDescription = TRUE)
  )
}

.writeModelFixtures <- function(dir, files) {
  for (nm in names(files)) {
    path <- file.path(dir, nm)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    writeLines(files[[nm]], path)
  }
  invisible(dir)
}

# A minimal package tree that buildModelDb() can build: it finds the root by
# its DESCRIPTION and hashes R/modeldb.R into the cache signature.
.fixturePackage <- function(root, files = .buildFixtureFiles()) {
  # Pin the cache inside the fixture tree: by default it lands in the shared
  # per-user cache directory, which would make these tests write to the
  # developer's real cache and read each other's entries.
  withr::local_envvar(
    NLMIXR2LIB_MODELDB_CACHE_DIR = file.path(root, "data-raw"),
    .local_envir = parent.frame()
  )
  writeLines("Package: fixture", file.path(root, "DESCRIPTION"))
  dir.create(file.path(root, "R"))
  writeLines("# fixture", file.path(root, "R", "modeldb.R"))
  dir.create(file.path(root, "data"))
  .writeModelFixtures(file.path(root, "inst", "modeldb"), files)
  invisible(root)
}

# Spies installed with local_mocked_bindings(). Each records into an
# environment and delegates to the real function stored there by the test.
.modeldbSpy <- new.env(parent = emptyenv())

.spyFileRow <- function(dir, file) {
  .modeldbSpy$files <- c(.modeldbSpy$files, file)
  .modeldbSpy$fileRow(dir = dir, file = file)
}

.spyBuildCovariateAliasMap <- function(conv) {
  .modeldbSpy$aliasBuilds <- .modeldbSpy$aliasBuilds + 1L
  .modeldbSpy$buildCovariateAliasMap(conv)
}

.spyCheckModelConventions <- function(model, verbose = TRUE) {
  .modeldbSpy$checkedNames <- c(.modeldbSpy$checkedNames, model$modelName)
  res <- .modeldbSpy$checkModelConventions(model, verbose = verbose)
  .modeldbSpy$issues <- rbind(.modeldbSpy$issues, res)
  res
}

.noCallr <- function() {
  FALSE
}

.conventionErrorState <- function() {
  env <- nlmixr2lib:::.conventionErrorEnv
  list(byModel = env$byModel, failures = env$failures)
}

test_that("a build that stops on errors caches the models that loaded cleanly", {
  skip_on_cran()
  pkg <- withr::local_tempdir("modeldb-pkg")
  .fixturePackage(pkg)
  withr::local_dir(pkg)
  withr::defer(nlmixr2lib:::.conventionErrorsReset())
  # The spy goes in before the first build: the cache file is named for the
  # code that extracts a row, which a stand-in for it changes.
  .modeldbSpy$files <- character()
  .modeldbSpy$fileRow <- nlmixr2lib:::.modeldbFileRow
  testthat::local_mocked_bindings(.modeldbFileRow = .spyFileRow, .package = "nlmixr2lib")
  cachePath <- nlmixr2lib:::.modeldbCachePath(pkg, nlmixr2lib:::.modeldbGlobalSig(pkg))
  # dirname() writes forward slashes on Windows and the fixture path does not.
  expect_identical(
    normalizePath(dirname(cachePath), winslash = "/", mustWork = FALSE),
    normalizePath(file.path(pkg, "data-raw"), winslash = "/", mustWork = FALSE)
  )

  err <- tryCatch(suppressMessages(nlmixr2lib:::buildModelDb(workers = 1L)), error = identity)
  expect_s3_class(err, "error")
  msg <- conditionMessage(err)
  # Both kinds of error are reported, each naming its model or file.
  expect_match(msg, "buildModelDb(): 1 model file(s) could not be loaded.", fixed = TRUE)
  expect_match(
    msg,
    paste0(
      file.path(normalizePath(pkg, winslash = "/"), "inst/modeldb", "sub/Fixture_2026_mismatch.R"),
      ": Loading model failed due to filename/modelName mismatch"
    ),
    fixed = TRUE
  )
  expect_match(msg, "buildModelDb(): 1 convention error(s) in 1 model(s).", fixed = TRUE)
  expect_match(msg, "Fixture_2026_nodesc: description (file_metadata)", fixed = TRUE)
  # Nothing is published, but the three clean models are cached and the two
  # that failed are not.
  expect_false(file.exists(file.path(pkg, "data", "modeldb.rda")))
  expect_true(file.exists(cachePath))
  cache <- readRDS(cachePath)
  expect_identical(names(cache$entries), c("PK_1cmt.R", "PK_2cmt.R", "sub/Fixture_2026_clean.R"))

  # Fix the two broken models: the rebuild parses only those two.
  .writeModelFixtures(
    file.path(pkg, "inst", "modeldb"),
    list(
      "sub/Fixture_2026_mismatch.R" = .renamedTemplate("Fixture_2026_mismatch"),
      "sub/Fixture_2026_nodesc.R" = .renamedTemplate("Fixture_2026_nodesc")
    )
  )
  .modeldbSpy$files <- character()
  doc <- suppressMessages(nlmixr2lib:::buildModelDb(workers = 1L))
  expect_type(doc, "character")
  expect_identical(.modeldbSpy$files, c("sub/Fixture_2026_mismatch.R", "sub/Fixture_2026_nodesc.R"))
  built <- readRDS(file.path(pkg, "inst", "modeldb.rds"))
  expect_identical(
    built$name,
    c("PK_1cmt", "PK_2cmt", "Fixture_2026_clean", "Fixture_2026_mismatch", "Fixture_2026_nodesc")
  )
  expect_identical(
    names(readRDS(cachePath)$entries),
    c(
      "PK_1cmt.R",
      "PK_2cmt.R",
      "sub/Fixture_2026_clean.R",
      "sub/Fixture_2026_mismatch.R",
      "sub/Fixture_2026_nodesc.R"
    )
  )
})

test_that("editing a register re-checks every model only when a recheck is asked for", {
  # A cached model is not re-checked, so its cached convention verdict is only
  # as current as the registers it was checked against. Since the registers left
  # the global signature (so one cache can be shared between worktrees), a
  # register edit no longer re-checks the models it did not change: an
  # extraction checks what it added, and the consolidation merge sets
  # NLMIXR2LIB_MODELDB_RECHECK_ALL to re-check the rest.
  skip_on_cran()
  # The session may have been started with a re-check asked for, as the
  # consolidation merge's is.
  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = NA, NLMIXR2LIB_MODELDB_RECHECK_NAMES = NA)
  pkg <- withr::local_tempdir("modeldb-pkg")
  .fixturePackage(pkg, files = .buildFixtureFiles()[c("PK_1cmt.R", "PK_2cmt.R")])
  # Only the file's hash is read, so its content need not be a register.
  register <- file.path(pkg, "data", "fixtureRegister.rda")
  dir.create(dirname(register), showWarnings = FALSE)
  writeLines("one", register)
  withr::local_dir(pkg)
  withr::defer(nlmixr2lib:::.conventionErrorsReset())
  .modeldbSpy$files <- character()
  .modeldbSpy$fileRow <- nlmixr2lib:::.modeldbFileRow
  testthat::local_mocked_bindings(.modeldbFileRow = .spyFileRow, .package = "nlmixr2lib")

  suppressMessages(nlmixr2lib:::buildModelDb(workers = 1L))
  expect_identical(.modeldbSpy$files, c("PK_1cmt.R", "PK_2cmt.R"))
  # Unchanged register: every model is a cache hit.
  suppressMessages(nlmixr2lib:::buildModelDb(workers = 1L))
  expect_identical(.modeldbSpy$files, c("PK_1cmt.R", "PK_2cmt.R"))

  # A register edit alone: the models it did not change keep their verdict.
  cat("two\n", file = register, append = TRUE)
  suppressMessages(nlmixr2lib:::buildModelDb(workers = 1L))
  expect_identical(.modeldbSpy$files, c("PK_1cmt.R", "PK_2cmt.R"))

  # Asking for the full re-check does re-check them against the edited register,
  # from their cached facts: only the naming checks read a register, so no model
  # is built again.
  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = "1")
  expect_message(
    nlmixr2lib:::buildModelDb(workers = 1L),
    "re-checked the names of 2 cached model(s) against the registers without building them; 0 with an error",
    fixed = TRUE
  )
  expect_identical(.modeldbSpy$files, c("PK_1cmt.R", "PK_2cmt.R"))
  # Once re-checked the verdict is current, and the next build only reads the cache.
  expect_no_message(
    nlmixr2lib:::buildModelDb(workers = 1L),
    message = "re-checked the names"
  )

  # A change to the checker can change any verdict, so then every model is built.
  writeLines("# an edited checker", file.path(pkg, "R", "conventions.R"))
  suppressMessages(nlmixr2lib:::buildModelDb(workers = 1L))
  expect_identical(.modeldbSpy$files, rep(c("PK_1cmt.R", "PK_2cmt.R"), 2L))
})

test_that("a duplicate model name stops the walk with every error gathered so far", {
  skip_on_cran()
  dir <- withr::local_tempdir("modeldb-fixture")
  files <- .buildFixtureFiles()
  files[["sub/PK_1cmt.R"]] <- .templateModelLines("PK_1cmt")
  .writeModelFixtures(dir, files)
  nlmixr2lib:::.conventionErrorsReset()
  withr::defer(nlmixr2lib:::.conventionErrorsReset())
  acc <- new.env(parent = emptyenv())

  err <- tryCatch(
    suppressMessages(nlmixr2lib:::.addDirToModelDbCached(dir, list(), acc = acc)),
    error = identity
  )
  expect_s3_class(err, "error")
  msg <- conditionMessage(err)
  expect_match(
    msg,
    paste0(
      "buildModelDb(): 1 duplicated model name(s).\n  PK_1cmt: ",
      file.path(dir, "PK_1cmt.R"),
      ", ",
      file.path(dir, "sub/PK_1cmt.R")
    ),
    fixed = TRUE
  )
  expect_match(msg, "buildModelDb(): 1 model file(s) could not be loaded.", fixed = TRUE)
  expect_match(msg, "buildModelDb(): 1 convention error(s) in 1 model(s).", fixed = TRUE)
  # What a stopped buildModelDb() saves on exit: every model that loaded
  # cleanly, both copies of the duplicate included.
  expect_identical(
    names(acc$entries),
    c("PK_1cmt.R", "PK_2cmt.R", "sub/Fixture_2026_clean.R", "sub/PK_1cmt.R")
  )
})

test_that("a build reads the registers from package data and builds the alias map once", {
  skip_on_cran()
  dir <- withr::local_tempdir("modeldb-fixture")
  files <- .buildFixtureFiles()[c("PK_1cmt.R", "PK_2cmt.R", "sub/Fixture_2026_clean.R")]
  .writeModelFixtures(dir, files)
  .modeldbSpy$aliasBuilds <- 0L
  .modeldbSpy$buildCovariateAliasMap <- nlmixr2lib:::.buildCovariateAliasMap
  testthat::local_mocked_bindings(
    .buildCovariateAliasMap = .spyBuildCovariateAliasMap,
    .package = "nlmixr2lib"
  )

  cold <- suppressMessages(nlmixr2lib:::.addDirToModelDbCached(dir, list(), reloadRegisters = TRUE))
  expect_identical(cold$modeldb$name, c("PK_1cmt", "PK_2cmt", "Fixture_2026_clean"))
  # Three models are checked, and every check asks for the alias map.
  expect_identical(.modeldbSpy$aliasBuilds, 1L)

  warm <- suppressMessages(nlmixr2lib:::.addDirToModelDbCached(dir, cold$entries, reloadRegisters = TRUE))
  expect_identical(warm$modeldb, cold$modeldb)

  # A worker is seeded with the build's parse instead of parsing its own, and
  # rebuilds the alias map from it.
  nlmixr2lib:::.modeldbSeedRegisters(nlmixr2lib:::.modeldbRegisterSnapshot())
  expect_null(nlmixr2lib:::.covariateRegisterCache$aliasMap)
  nlmixr2lib:::.nlmixr2libCovariateAliasMap()
  expect_identical(.modeldbSpy$aliasBuilds, 2L)
})

test_that("the build checks a model under its own name, so its specific-scope covariates are allowed", {
  # CTROUGH is registered `Scope: specific`, and Chen_2021_lorlatinib_teae_grade3
  # is one of the models its entry lists. The model used to be checked under
  # the name rxode2 gave it, "eval(parsedFile)", which no entry lists.
  src <- system.file("modeldb", "specificDrugs", "Chen_2021_lorlatinib_teae_grade3.R", package = "nlmixr2lib")
  skip_if_not(nzchar(src), "Chen_2021_lorlatinib_teae_grade3 is not in the library")
  dir <- withr::local_tempdir("modeldb-fixture")
  lines <- readLines(src)
  writeLines(lines, file.path(dir, "Chen_2021_lorlatinib_teae_grade3.R"))
  # The same model under a name the CTROUGH entry does not list.
  writeLines(
    sub("^Chen_2021_lorlatinib_teae_grade3 <- function", "Fixture_2026_ctrough <- function", lines),
    file.path(dir, "Fixture_2026_ctrough.R")
  )
  .modeldbSpy$checkedNames <- character()
  .modeldbSpy$issues <- NULL
  .modeldbSpy$checkModelConventions <- nlmixr2lib::checkModelConventions
  testthat::local_mocked_bindings(checkModelConventions = .spyCheckModelConventions, .package = "nlmixr2lib")

  suppressMessages(nlmixr2lib:::.addDirToModelDbCached(dir, list()))
  expect_identical(.modeldbSpy$checkedNames, c("Chen_2021_lorlatinib_teae_grade3", "Fixture_2026_ctrough"))
  scope <- .modeldbSpy$issues[grepl("scoped 'specific'", .modeldbSpy$issues$message, fixed = TRUE), , drop = FALSE]
  expect_false("Chen_2021_lorlatinib_teae_grade3" %in% scope$model)
  expect_identical(scope$model[scope$name == "CTROUGH"], "Fixture_2026_ctrough")
})

# A checker that raises an error for the model named in `.modeldbSpy$throwFor`
# and otherwise runs the real one.
.throwingCheckModelConventions <- function(model, verbose = TRUE) {
  if (identical(model$modelName, .modeldbSpy$throwFor)) {
    stop("boom: the checker hit something it cannot read", call. = FALSE)
  }
  .modeldbSpy$checkModelConventions(model, verbose = verbose)
}

test_that("an error raised by the convention checker is not read as a clean model", {
  skip_on_cran()
  dir <- withr::local_tempdir("modeldb-fixture")
  .writeModelFixtures(dir, list("Fixture_2026_clean.R" = .renamedTemplate("Fixture_2026_clean")))
  .modeldbSpy$checkModelConventions <- nlmixr2lib::checkModelConventions
  .modeldbSpy$throwFor <- "Fixture_2026_clean"
  testthat::local_mocked_bindings(checkModelConventions = .throwingCheckModelConventions, .package = "nlmixr2lib")

  err <- tryCatch(
    suppressMessages(suppressPackageStartupMessages(nlmixr2lib:::.modeldbFileRow(dir, "Fixture_2026_clean.R"))),
    error = identity
  )
  expect_s3_class(err, "error")
  expect_identical(
    conditionMessage(err),
    "checkModelConventions() raised an error for Fixture_2026_clean: boom: the checker hit something it cannot read"
  )
})

test_that("a model whose convention check raises an error is recorded as a failure and left out of the cache", {
  skip_on_cran()
  dir <- withr::local_tempdir("modeldb-fixture")
  .writeModelFixtures(
    dir,
    list(
      "Fixture_2026_a.R" = .renamedTemplate("Fixture_2026_a"),
      "Fixture_2026_b.R" = .renamedTemplate("Fixture_2026_b")
    )
  )
  .modeldbSpy$checkModelConventions <- nlmixr2lib::checkModelConventions
  .modeldbSpy$throwFor <- "Fixture_2026_a"
  testthat::local_mocked_bindings(checkModelConventions = .throwingCheckModelConventions, .package = "nlmixr2lib")
  nlmixr2lib:::.conventionErrorsReset()
  withr::defer(nlmixr2lib:::.conventionErrorsReset())
  acc <- new.env(parent = emptyenv())

  err <- tryCatch(
    {
      suppressMessages(nlmixr2lib:::.addDirToModelDbCached(dir, list(), acc = acc))
      suppressMessages(nlmixr2lib:::.conventionErrorsStopIfAny())
    },
    error = identity
  )
  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "buildModelDb(): 1 model file(s) could not be loaded.", fixed = TRUE)
  expect_match(
    conditionMessage(err),
    paste0(
      file.path(dir, "Fixture_2026_a.R"),
      ": checkModelConventions() raised an error for Fixture_2026_a: boom"
    ),
    fixed = TRUE
  )
  # The model that checked cleanly is cached; the one whose check failed is not.
  expect_identical(names(acc$entries), "Fixture_2026_b.R")
})

test_that("a build whose convention checker raises an error stops and caches no row for that model", {
  skip_on_cran()
  pkg <- withr::local_tempdir("modeldb-pkg")
  .fixturePackage(
    pkg,
    files = list(
      "Fixture_2026_a.R" = .renamedTemplate("Fixture_2026_a"),
      "Fixture_2026_b.R" = .renamedTemplate("Fixture_2026_b")
    )
  )
  withr::local_dir(pkg)
  withr::defer(nlmixr2lib:::.conventionErrorsReset())
  .modeldbSpy$checkModelConventions <- nlmixr2lib::checkModelConventions
  .modeldbSpy$throwFor <- "Fixture_2026_b"
  testthat::local_mocked_bindings(checkModelConventions = .throwingCheckModelConventions, .package = "nlmixr2lib")

  err <- tryCatch(suppressMessages(nlmixr2lib:::buildModelDb(workers = 1L)), error = identity)
  expect_s3_class(err, "error")
  expect_match(
    conditionMessage(err),
    "Fixture_2026_b.R: checkModelConventions() raised an error for Fixture_2026_b: boom",
    fixed = TRUE
  )
  # Nothing is published, and the next build re-checks the model whose check failed.
  expect_false(file.exists(file.path(pkg, "data", "modeldb.rda")))
  cachePath <- nlmixr2lib:::.modeldbCachePath(pkg, nlmixr2lib:::.modeldbGlobalSig(pkg))
  expect_identical(names(readRDS(cachePath)$entries), "Fixture_2026_a.R")
})

test_that("a parallel build gives the same rows, cache and errors as a serial one", {
  skip_on_cran()
  skip_if_not_installed("callr")
  dir <- withr::local_tempdir("modeldb-fixture")
  .writeModelFixtures(dir, .buildFixtureFiles())
  withr::defer(nlmixr2lib:::.conventionErrorsReset())

  nlmixr2lib:::.conventionErrorsReset()
  serial <- suppressMessages(nlmixr2lib:::.addDirToModelDbCached(dir, list(), workers = 1L))
  serialErrors <- .conventionErrorState()

  # Chunks of two over five misses: three worker processes, at most two at a
  # time, so a finished worker is replaced while another is still running.
  nlmixr2lib:::.conventionErrorsReset()
  parallelRun <- suppressMessages(
    nlmixr2lib:::.addDirToModelDbCached(dir, list(), workers = 2L, chunkSize = 2L)
  )
  parallelErrors <- .conventionErrorState()

  expect_identical(parallelRun$modeldb, serial$modeldb)
  expect_identical(parallelRun$entries, serial$entries)
  expect_identical(parallelErrors, serialErrors)
  # The comparison covers clean rows, a convention error and a load failure.
  expect_identical(serial$modeldb$name, c("PK_1cmt", "PK_2cmt", "Fixture_2026_clean", "Fixture_2026_nodesc"))
  expect_identical(names(serial$entries), c("PK_1cmt.R", "PK_2cmt.R", "sub/Fixture_2026_clean.R"))
  expect_named(serialErrors$byModel, "Fixture_2026_nodesc")
  expect_named(serialErrors$failures, file.path(dir, "sub/Fixture_2026_mismatch.R"))
})

test_that("a parallel re-check of names gives the same cache and errors as a serial one", {
  skip_on_cran()
  skip_if_not_installed("callr")
  dir <- withr::local_tempdir("modeldb-fixture")
  .writeModelFixtures(dir, .buildFixtureFiles())
  withr::defer(nlmixr2lib:::.conventionErrorsReset())
  sigA <- list(checkerHash = c(checker = "a"), registerHash = c(reg = "1"))
  sigB <- list(checkerHash = c(checker = "a"), registerHash = c(reg = "2"))
  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = NA, NLMIXR2LIB_MODELDB_RECHECK_NAMES = NA)
  nlmixr2lib:::.conventionErrorsReset()
  built <- suppressMessages(nlmixr2lib:::.addDirToModelDbCached(dir, list(), conventionSig = sigA))
  clean <- c("PK_1cmt.R", "PK_2cmt.R", "sub/Fixture_2026_clean.R")
  expect_identical(names(built$entries), clean)
  # As if a register edit had retired the name one cached model's parameter uses.
  entries <- built$entries
  ini <- entries[["PK_2cmt.R"]]$facts$iniDf
  ini$name[ini$name == "lcl"] <- "lzznotaregisteredname"
  entries[["PK_2cmt.R"]]$facts$iniDf <- ini

  # Only the cached models are compared: the two fixtures that never built are
  # built again by either run, which the test above covers.
  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = "1")
  nlmixr2lib:::.conventionErrorsReset()
  serial <- suppressMessages(nlmixr2lib:::.modeldbRunNames(dir, clean, lapply(entries[clean], `[[`, "facts"), 1L))
  parallelRun <- suppressMessages(
    nlmixr2lib:::.modeldbRunNames(dir, clean, lapply(entries[clean], `[[`, "facts"), 2L, chunkSize = 1L)
  )
  expect_identical(parallelRun, serial)
  expect_identical(vapply(serial, `[[`, "", "file"), clean)
  expect_identical(vapply(serial, function(r) is.null(r$errors), NA), c(TRUE, FALSE, TRUE))
  expect_true("lzznotaregisteredname" %in% serial[[2]]$errors$name)

  nlmixr2lib:::.conventionErrorsReset()
  viaBuild <- suppressMessages(
    nlmixr2lib:::.addDirToModelDbCached(dir, entries, workers = 2L, chunkSize = 1L, conventionSig = sigB)
  )
  expect_named(.conventionErrorState()$byModel, c("PK_2cmt", "Fixture_2026_nodesc"), ignore.order = TRUE)
  expect_identical(viaBuild$entries[["PK_1cmt.R"]]$conventionSig, sigB)
  expect_false("PK_2cmt.R" %in% names(viaBuild$entries))
})

test_that("a worker that is killed fails every file of its chunk, by name", {
  # The crash path: the process dies (a segfault, the DLL limit, the OOM
  # killer) and leaves no result, only its exit.
  skip_on_cran()
  skip_if_not_installed("callr")
  dir <- withr::local_tempdir("modeldb-fixture")
  files <- c("PK_1cmt.R", "PK_2cmt.R")
  .writeModelFixtures(dir, .buildFixtureFiles()[files])
  w <- nlmixr2lib:::.modeldbStartWorker(
    nlmixr2lib:::.modeldbWorkerMain,
    list(
      loader = nlmixr2lib:::.modeldbWorkerLoader(),
      registers = nlmixr2lib:::.modeldbRegisterSnapshot(),
      task = ".modeldbProcessFiles",
      args = list(dir = dir, files = files, hashes = c("h1", "h2"))
    ),
    files = files,
    hashes = c("h1", "h2")
  )
  w$proc$kill()
  expect_false(w$proc$is_alive())
  res <- suppressMessages(nlmixr2lib:::.modeldbCollectWorker(w))
  expect_identical(vapply(res, `[[`, "", "file"), files)
  expect_identical(vapply(res, `[[`, "", "hash"), c("h1", "h2"))
  expect_true(all(startsWith(vapply(res, `[[`, "", "failure"), "worker process failed: ")))
  expect_false(file.exists(w$log))
})

test_that("a worker that cannot load the package fails every file of its chunk, by name", {
  skip_on_cran()
  skip_if_not_installed("callr")
  w <- nlmixr2lib:::.modeldbStartWorker(
    nlmixr2lib:::.modeldbWorkerMain,
    list(
      loader = list(type = "installed", path = file.path(tempdir(), "no-such-lib", "nlmixr2lib")),
      registers = list(),
      task = ".modeldbProcessFiles",
      args = list(dir = tempdir(), files = c("a/One_2026_x.R", "Two_2026_y.R"), hashes = c("h1", "h2"))
    ),
    files = c("a/One_2026_x.R", "Two_2026_y.R"),
    hashes = c("h1", "h2")
  )
  w$proc$wait(timeout = 60000)
  res <- suppressMessages(nlmixr2lib:::.modeldbCollectWorker(w))
  expect_identical(vapply(res, `[[`, "", "file"), c("a/One_2026_x.R", "Two_2026_y.R"))
  expect_identical(vapply(res, `[[`, "", "hash"), c("h1", "h2"))
  expect_true(all(startsWith(vapply(res, `[[`, "", "failure"), "worker process failed: ")))
  expect_false(file.exists(w$log))
})

test_that("workers load the code this session runs, or the build stays in this session", {
  ns <- asNamespace("nlmixr2lib")
  # Code sourced into a plain environment, as roxygen2::load_source() does: no
  # other process can load it.
  sourced <- nlmixr2lib:::.modeldbWorkerLoader(codeEnv = new.env(), haveCallr = TRUE)
  expect_null(sourced$type)
  expect_match(sourced$serialReason, "not a loaded nlmixr2lib namespace", fixed = TRUE)
  # A pkgload development namespace: workers run load_all() on its tree.
  expect_identical(
    nlmixr2lib:::.modeldbWorkerLoader(codeEnv = ns, isDev = TRUE, path = "/src/nlmixr2lib", haveCallr = TRUE),
    list(type = "source", path = "/src/nlmixr2lib")
  )
  # An installed namespace: workers load the copy this session loaded, only
  # while it is still installed.
  inst <- file.path(withr::local_tempdir("lib"), "nlmixr2lib")
  dir.create(file.path(inst, "Meta"), recursive = TRUE)
  file.create(file.path(inst, "Meta", "package.rds"))
  expect_identical(
    nlmixr2lib:::.modeldbWorkerLoader(codeEnv = ns, isDev = FALSE, path = inst, haveCallr = TRUE),
    list(type = "installed", path = inst)
  )
  unlink(file.path(inst, "Meta"), recursive = TRUE)
  gone <- nlmixr2lib:::.modeldbWorkerLoader(codeEnv = ns, isDev = FALSE, path = inst, haveCallr = TRUE)
  expect_null(gone$type)
  expect_identical(gone$serialReason, paste0("the installed nlmixr2lib this session loaded is no longer at ", inst))
  expect_identical(
    nlmixr2lib:::.modeldbWorkerLoader(codeEnv = ns, haveCallr = FALSE),
    list(serialReason = "the 'callr' package is not installed")
  )
})

test_that("under a development load, workers re-run load_all() on the same tree", {
  skip_if_not_installed("callr")
  skip_if_not(nlmixr2lib:::.modeldbIsDevNamespace(), "nlmixr2lib is installed here, not a pkgload load")
  loader <- nlmixr2lib:::.modeldbWorkerLoader()
  expect_identical(loader, list(type = "source", path = getNamespaceInfo("nlmixr2lib", "path")))
  expect_true(file.exists(file.path(loader$path, "DESCRIPTION")))
})

test_that("under an installed package, workers load the copy this session loaded", {
  # The branch R CMD check takes; the parallel test above then runs its
  # workers from the installed copy.
  skip_if_not_installed("callr")
  skip_if(nlmixr2lib:::.modeldbIsDevNamespace(), "nlmixr2lib is a pkgload load here, not installed")
  loader <- nlmixr2lib:::.modeldbWorkerLoader()
  expect_identical(loader, list(type = "installed", path = getNamespaceInfo("nlmixr2lib", "path")))
  expect_true(file.exists(file.path(loader$path, "Meta", "package.rds")))
})

test_that("a build that cannot start workers parses in this session and says why", {
  skip_on_cran()
  dir <- withr::local_tempdir("modeldb-fixture")
  .writeModelFixtures(dir, .buildFixtureFiles()[c("PK_1cmt.R", "PK_2cmt.R")])
  serial <- suppressMessages(nlmixr2lib:::.addDirToModelDbCached(dir, list()))
  testthat::local_mocked_bindings(.modeldbHaveCallr = .noCallr, .package = "nlmixr2lib")
  suppressMessages(
    expect_message(
      fallback <- nlmixr2lib:::.addDirToModelDbCached(dir, list(), workers = 2L, chunkSize = 1L),
      "modeldb: parsing 2 model(s) in this session: the 'callr' package is not installed",
      fixed = TRUE
    )
  )
  expect_identical(fallback, serial)
})

test_that("misses are split into bounded chunks, and a few stay in this session", {
  plan <- nlmixr2lib:::.modeldbChunkPlan(20L, 8L)
  expect_identical(plan$workers, 1L)
  plan <- nlmixr2lib:::.modeldbChunkPlan(21L, 8L)
  expect_identical(plan$chunk, rep(1:2, c(20L, 1L)))
  expect_identical(plan$workers, 2L)
  plan <- nlmixr2lib:::.modeldbChunkPlan(4662L, 8L)
  expect_identical(max(plan$chunk), 24L)
  expect_identical(max(tabulate(plan$chunk)), 200L)
  expect_identical(plan$workers, 8L)
  plan <- nlmixr2lib:::.modeldbChunkPlan(5L, 2L, chunkSize = 2L)
  expect_identical(plan$chunk, c(1L, 1L, 2L, 2L, 3L))
  expect_identical(plan$workers, 2L)
  plan <- nlmixr2lib:::.modeldbChunkPlan(0L, 8L)
  expect_identical(plan$chunk, integer())
  expect_identical(plan$workers, 0L)
})

test_that("the default worker count is half of rxode2's threads, from 1 to 8", {
  expect_identical(nlmixr2lib:::.modeldbDefaultWorkers(1L), 1L)
  expect_identical(nlmixr2lib:::.modeldbDefaultWorkers(2L), 1L)
  expect_identical(nlmixr2lib:::.modeldbDefaultWorkers(5L), 2L)
  expect_identical(nlmixr2lib:::.modeldbDefaultWorkers(16L), 8L)
  expect_identical(nlmixr2lib:::.modeldbDefaultWorkers(64L), 8L)
  expect_identical(
    nlmixr2lib:::.modeldbDefaultWorkers(),
    min(8L, max(1L, as.integer(rxode2::getRxThreads()) %/% 2L))
  )
})

test_that("a worker count must be one positive whole number", {
  expect_identical(nlmixr2lib:::.modeldbCheckWorkers(3), 3L)
  expect_identical(nlmixr2lib:::.modeldbCheckWorkers(1L), 1L)
  bad <- list(0, -1L, NA, NA_integer_, 2.5, c(2L, 3L), integer(), "4", TRUE, Inf, NULL)
  for (b in bad) {
    expect_error(
      nlmixr2lib:::.modeldbCheckWorkers(b),
      "workers (or option nlmixr2lib.buildModelDb.workers)",
      fixed = TRUE
    )
  }
  # The option is validated the same way, before the build touches any file.
  withr::local_options(nlmixr2lib.buildModelDb.workers = 0)
  expect_error(nlmixr2lib:::buildModelDb(), "nlmixr2lib.buildModelDb.workers", fixed = TRUE)
})

test_that(".modelDosingCmts reads `dosing` metadata, else falls back to depot and central", {
  # Declared metadata is returned as written, even when it names neither
  # depot nor central.
  expect_identical(.dtDosingCmts(.dtStomachDosedModel), "stomach")
  expect_identical(.dtDosingCmts(.dtTwoDepotModel), c("depot", "depot2"))
  # A declared empty vector stays empty, so the registry records "" (nothing
  # is dosed) rather than NA (nothing was said).
  expect_identical(.dtDosingCmts(.dtEmptyDosingModel), character(0))
  # Without metadata: depot before central, and only the ones that exist.
  expect_identical(.dtDosingCmts(.dtStomachModel), "central")
  expect_null(.dtDosingCmts(.dtNoFallbackModel))
})

test_that("the fallback leaves out a central that depot feeds, unless central is a route", {
  # depot feeds central directly, through a transit compartment, or inside a
  # linCmt() solution: central is where the oral dose arrives.
  expect_identical(.dtDosingCmts(.dtFallbackDepotModel), "depot")
  expect_identical(.dtDosingCmts(.dtTransitFallbackModel), "depot")
  expect_identical(.dtDosingCmts(.dtLinCmtDepotModel), "depot")
  # central with a dose property of its own, or whose dose history the model
  # reads, is a route.
  expect_identical(.dtDosingCmts(.dtInfusedCentralModel), c("depot", "central"))
  expect_identical(.dtDosingCmts(.dtCentralTimingModel), c("depot", "central"))
  # depot that does not reach central leaves central the only way in.
  expect_identical(.dtDosingCmts(.dtSeparateDepotModel), c("depot", "central"))
  # Nor does a depot that appears in d/dt(central) only in a term that
  # removes from it.
  expect_identical(.dtDosingCmts(.dtLossOnlyModel), c("depot", "central"))
})

test_that("every dose property and dose-history read on central makes it a route", {
  # The base fixture alone, and with the same statements on depot: depot.
  expect_identical(nlmixr2lib:::.modelDosingCmts(.dtFallbackVariant("tchk <- 1")), "depot")
  for (prop in nlmixr2lib:::.doseProperties) {
    expect_identical(
      nlmixr2lib:::.modelDosingCmts(.dtFallbackVariant(paste0(prop, "(central) <- 0.5"))),
      c("depot", "central"),
      info = prop
    )
    expect_identical(
      nlmixr2lib:::.modelDosingCmts(.dtFallbackVariant(paste0(prop, "(depot) <- 0.5"))),
      "depot",
      info = prop
    )
  }
  for (fn in nlmixr2lib:::.doseTimingFunctions) {
    expect_identical(
      nlmixr2lib:::.modelDosingCmts(.dtFallbackVariant(paste0("tchk <- ", fn, "(central)"))),
      c("depot", "central"),
      info = fn
    )
    expect_identical(
      nlmixr2lib:::.modelDosingCmts(.dtFallbackVariant(paste0("tchk <- ", fn, "(depot)"))),
      "depot",
      info = fn
    )
  }
})

test_that("a feed through a variable is followed only when the variable is assigned once", {
  expect_identical(.dtDosingCmts(.dtAliasFeedModel), "depot")
  # Assigned in each branch of an if/else, the variable is not followed, and
  # central stays in the fallback.
  expect_identical(.dtDosingCmts(.dtIfElseAliasFeedModel), c("depot", "central"))
  # A d/dt(central) assigned in each branch is read in both.
  expect_identical(.dtDosingCmts(.dtIfElseFeedModel), "depot")
})

test_that("an unreadable model keeps central in the fallback", {
  ui <- new.env()
  ui$props <- list(linCmt = FALSE, cmtProp = NULL)
  makeActiveBinding("lstExpr", .dtUnreadableModelBlock, ui)
  # No compiled equations: depot cannot be shown to reach central.
  expect_false(nlmixr2lib:::.depotFeedsCentral(ui))
  # No model() block: central's dose history cannot be ruled out.
  expect_true(nlmixr2lib:::.centralIsDosed(ui))
})
