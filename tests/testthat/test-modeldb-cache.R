test_that(".modeldbCacheRead returns NULL for missing and corrupt files", {
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  expect_null(nlmixr2lib:::.modeldbCacheRead(tmp))

  writeBin(as.raw(c(0x00, 0x01, 0x02, 0x03, 0x04)), tmp)
  expect_null(nlmixr2lib:::.modeldbCacheRead(tmp))

  saveRDS(list(foo = 1), file = tmp)
  expect_null(nlmixr2lib:::.modeldbCacheRead(tmp))
})

test_that(".modeldbCacheWrite round-trips through .modeldbCacheRead", {
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  payload <- list(
    globalSig = list(a = 1L, b = "x"),
    entries = list(
      "foo.R" = list(hash = "abc", row = data.frame(name = "foo"))
    )
  )
  nlmixr2lib:::.modeldbCacheWrite(tmp, payload)
  expect_identical(nlmixr2lib:::.modeldbCacheRead(tmp), payload)
})

test_that(".modeldbCacheWrite warns instead of erroring on a write failure", {
  # Pointing at a path whose parent is an existing regular file forces
  # dir.create() to fail silently, then saveRDS() to error on open.
  blocker <- tempfile()
  file.create(blocker)
  on.exit(unlink(blocker), add = TRUE)
  badPath <- file.path(blocker, "cache.rds")
  expect_warning(
    nlmixr2lib:::.modeldbCacheWrite(badPath, list(globalSig = list(), entries = list())),
    "Could not write modeldb cache"
  )
  expect_false(file.exists(badPath))
})

test_that(".modeldbCacheWrite leaves only the cache behind, whether or not it succeeds", {
  dir <- withr::local_tempdir("modeldb-cache")
  path <- file.path(dir, "modeldb-cache.rds")
  payload <- list(globalSig = list(a = 1L), entries = list())
  nlmixr2lib:::.modeldbCacheWrite(path, payload)
  nlmixr2lib:::.modeldbCacheWrite(path, payload)
  expect_identical(list.files(dir, all.files = TRUE, no.. = TRUE), "modeldb-cache.rds")

  # The rename fails when the target is a non-empty directory; the temporary
  # file written beside it must not be left over.
  unlink(path)
  dir.create(file.path(path, "occupied"), recursive = TRUE)
  expect_warning(nlmixr2lib:::.modeldbCacheWrite(path, payload), "Could not write modeldb cache")
  expect_identical(list.files(dir, all.files = TRUE, no.. = TRUE), "modeldb-cache.rds")
  expect_true(dir.exists(path))
})

# A package tree with the files both signatures read: the build code, the two
# convention-checker files and two registers.
.modeldbCacheSigFixture <- function() {
  pkgDir <- tempfile("pkg")
  dir.create(file.path(pkgDir, "R"), recursive = TRUE)
  writeLines("fake", file.path(pkgDir, "R/modeldb.R"))
  writeLines("checker", file.path(pkgDir, "R/checkModelConventions.R"))
  writeLines("conventions", file.path(pkgDir, "R/conventions.R"))
  dir.create(file.path(pkgDir, "data"), recursive = TRUE)
  writeLines("b", file.path(pkgDir, "data/bRegister.rda"))
  writeLines("a", file.path(pkgDir, "data/aRegister.rda"))
  pkgDir
}

test_that(".modeldbGlobalSig covers the row-extraction code and nothing else of the build", {
  pkgDir <- .modeldbCacheSigFixture()
  on.exit(unlink(pkgDir, recursive = TRUE), add = TRUE)

  sig <- nlmixr2lib:::.modeldbGlobalSig(pkgDir)
  expect_named(
    sig,
    c("cacheVersion", "rVersion", "nlmixr2", "nlmixr2est", "rxode2", "rowCodeHash"),
    ignore.order = TRUE
  )
  expect_identical(sig$cacheVersion, 5L)
  expect_identical(sig$rVersion, R.version.string)
  expect_equal(nchar(sig$rowCodeHash), 32L)
  expect_identical(nlmixr2lib:::.modeldbGlobalSig(pkgDir), sig)

  # The checker, the registers and the rest of the build code are deliberately
  # NOT in the global signature: none of them changes a cached row or its
  # facts. The checker and the registers live in the per-entry convention
  # signature instead.
  expect_false(any(c("checkerHash", "registerHash", "modeldbRhash") %in% names(sig)))
  for (f in c("R/modeldb.R", "R/checkModelConventions.R", "R/conventions.R", "data/bRegister.rda")) {
    cat("edit\n", file = file.path(pkgDir, f), append = TRUE)
    expect_identical(nlmixr2lib:::.modeldbGlobalSig(pkgDir), sig, info = f)
  }

  # A change to a function that decides what an entry holds does change it.
  testthat::local_mocked_bindings(.parseModelLabel = function(filename) "changed", .package = "nlmixr2lib")
  expect_false(identical(nlmixr2lib:::.modeldbGlobalSig(pkgDir)$rowCodeHash, sig$rowCodeHash))
})

test_that("the row-code hash follows calls and constants, and stops at the checker", {
  closure <- nlmixr2lib:::.modeldbCodeClosure()
  # Helpers two and three calls below the row function, and constants they read.
  reached <- c(
    ".modeldbFileRow",
    ".modelNamingFacts",
    ".namingFactsVersion",
    ".namingMetaFields",
    ".modelDosingCmts",
    ".depotFeedsCentral",
    ".compiledOdeDefinitions",
    ".odeDefinitions",
    ".signedAdditiveTerms",
    ".centralIsDosed",
    ".doseTimingCalls",
    ".doseProperties",
    ".doseTimingFunctions",
    ".packageDirOfModelFile"
  )
  expect_identical(setdiff(reached, closure), character())
  # The checker decides the verdict, not the row: it is named as the boundary
  # and nothing is reached through it.
  expect_identical(
    intersect(c("checkModelConventions", ".checkOneModel", ".checkParameterNames"), closure),
    character()
  )
  expect_identical(closure, nlmixr2lib:::.collateSort(closure))

  ns <- new.env()
  ns$root <- function(x) helper(x) + check(x)
  ns$helper <- function(x, by = step) x * by
  ns$step <- 2
  ns$check <- function(x) verdict(x)
  ns$verdict <- function(x) 0
  ns$unused <- function(x) x
  ns$memo <- new.env()
  expect_identical(nlmixr2lib:::.modeldbCodeClosure("root", "check", ns), c("helper", "root", "step"))
  before <- nlmixr2lib:::.modeldbRowCodeHash("root", "check", ns)
  ns$unused <- function(x) x + 1
  ns$verdict <- function(x) 1
  ns$check <- function(x) verdict(x) + 1
  expect_identical(nlmixr2lib:::.modeldbRowCodeHash("root", "check", ns), before)
  ns$step <- 3
  afterConstant <- nlmixr2lib:::.modeldbRowCodeHash("root", "check", ns)
  expect_false(identical(afterConstant, before))
  ns$helper <- function(x, by = step) x / by
  expect_false(identical(nlmixr2lib:::.modeldbRowCodeHash("root", "check", ns), afterConstant))
  # An object nothing calls has no code to hash, and a name that is not an
  # object of the package is a mistake in the roots.
  expect_identical(nlmixr2lib:::.modeldbCodeClosure("memo", "check", ns), "memo")
  expect_match(nlmixr2lib:::.modeldbRowCodeHash("memo", "check", ns), "^[0-9a-f]{32}$")
  expect_error(
    nlmixr2lib:::.modeldbCodeClosure("absent", "check", ns),
    "not an object of the package: absent",
    fixed = TRUE
  )
})

test_that("each global signature has its own cache file, and retired ones are pruned", {
  shared <- tempfile("modeldb-shared-")
  withr::local_envvar(NLMIXR2LIB_MODELDB_CACHE_DIR = shared)
  sigA <- list(cacheVersion = 5L, rxode2 = "5.1.8")
  sigB <- list(cacheVersion = 5L, rxode2 = "5.1.9")
  pathA <- nlmixr2lib:::.modeldbCachePath("pkgdir", sigA)
  pathB <- nlmixr2lib:::.modeldbCachePath("pkgdir", sigB)
  expect_match(basename(pathA), "^modeldb-cache-[0-9a-f]{12}[.]rds$")
  expect_false(identical(pathA, pathB))
  expect_identical(nlmixr2lib:::.modeldbCachePath("pkgdir", sigA), pathA)
  # dirname() writes forward slashes on Windows and tempfile() does not.
  expect_identical(
    normalizePath(dirname(pathA), winslash = "/"),
    normalizePath(shared, winslash = "/")
  )

  # Seven caches, written a second apart in name order; the newest six stay,
  # counting the one in use.
  files <- file.path(shared, sprintf("modeldb-cache-%012x.rds", 1:7))
  for (i in seq_along(files)) {
    writeLines("cache", files[[i]])
    Sys.setFileTime(files[[i]], as.POSIXct("2026-01-01", tz = "UTC") + i)
  }
  writeLines("not a cache", file.path(shared, "notes.txt"))
  removed <- nlmixr2lib:::.modeldbCachePrune(files[[7]], keep = 6L)
  expect_identical(basename(removed), basename(files[[1]]))
  expect_identical(sort(list.files(shared)), sort(c(basename(files[2:7]), "notes.txt")))
  expect_identical(nlmixr2lib:::.modeldbCachePrune(files[[7]], keep = 6L), character())

  # The cache in use is recognised however its path is spelled, so it is not
  # counted among the others: with six others present, the oldest goes.
  writeLines("cache", files[[1]])
  Sys.setFileTime(files[[1]], as.POSIXct("2026-01-01", tz = "UTC"))
  respelled <- paste0(shared, "//", basename(files[[7]]))
  expect_identical(basename(nlmixr2lib:::.modeldbCachePrune(respelled, keep = 6L)), basename(files[[1]]))
  expect_identical(sort(list.files(shared)), sort(c(basename(files[2:7]), "notes.txt")))

  # keep = 1 keeps the cache in use alone.
  expect_identical(
    sort(basename(nlmixr2lib:::.modeldbCachePrune(files[[7]], keep = 1L))),
    basename(files[2:6])
  )
  expect_identical(sort(list.files(shared)), sort(c(basename(files[[7]]), "notes.txt")))
})

test_that(".modeldbConventionSig covers every checker file and register", {
  pkgDir <- .modeldbCacheSigFixture()
  on.exit(unlink(pkgDir, recursive = TRUE), add = TRUE)

  sig <- nlmixr2lib:::.modeldbConventionSig(pkgDir)
  expect_named(sig, c("checkerHash", "registerHash"), ignore.order = TRUE)
  expect_named(sig$checkerHash, c("checkModelConventions.R", "conventions.R"))
  expect_identical(nchar(unname(sig$checkerHash)), c(32L, 32L))
  # Registers in C-collation order, whatever order they were written in.
  expect_named(sig$registerHash, c("aRegister.rda", "bRegister.rda"))
  expect_identical(nchar(unname(sig$registerHash)), c(32L, 32L))

  # Each checker file and each register is part of it.
  for (f in c("R/checkModelConventions.R", "R/conventions.R", "data/bRegister.rda")) {
    before <- nlmixr2lib:::.modeldbConventionSig(pkgDir)
    cat("edit\n", file = file.path(pkgDir, f), append = TRUE)
    expect_false(identical(nlmixr2lib:::.modeldbConventionSig(pkgDir), before), label = f)
  }
  # A register added or removed changes it too.
  before <- nlmixr2lib:::.modeldbConventionSig(pkgDir)
  writeLines("c", file.path(pkgDir, "data/cRegister.rda"))
  expect_named(
    nlmixr2lib:::.modeldbConventionSig(pkgDir)$registerHash,
    c("aRegister.rda", "bRegister.rda", "cRegister.rda")
  )
  unlink(file.path(pkgDir, "data/cRegister.rda"))
  expect_identical(nlmixr2lib:::.modeldbConventionSig(pkgDir), before)
})

test_that(".modeldbCachePath prefers a shared directory and falls back to the tree", {
  shared <- file.path(tempfile("modeldb-shared-"), "nested")
  withr::local_envvar(NLMIXR2LIB_MODELDB_CACHE_DIR = shared)
  expect_identical(
    nlmixr2lib:::.modeldbCachePath("/no/such/package"),
    file.path(shared, "modeldb-cache.rds")
  )
  expect_true(dir.exists(shared))

  # An unusable directory is skipped rather than used: the build must not stop
  # because a cache location is not writable. A regular file cannot be the
  # parent of a directory on any platform, so it blocks both candidates and the
  # fall-back to the package tree is exact. `/proc` only blocks on Linux: on
  # Windows "/proc/cannot/create/here" is a creatable path on the current
  # drive, dir.create() succeeds, and the shared directory is used after all.
  blocked <- tempfile("modeldb-blocked-")
  writeLines("not a directory", blocked)
  on.exit(unlink(blocked), add = TRUE)
  withr::local_envvar(
    NLMIXR2LIB_MODELDB_CACHE_DIR = file.path(blocked, "shared"),
    # tools::R_user_dir() reads this on every platform.
    R_USER_CACHE_DIR = file.path(blocked, "user")
  )
  expect_identical(
    nlmixr2lib:::.modeldbCachePath("pkgdir"),
    file.path("pkgdir", "data-raw/modeldb-cache.rds")
  )
})

test_that(".modeldbRecheckAll is off by default and reads the option and the env var", {
  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = NA)
  withr::local_options(nlmixr2lib.modeldb.recheckAll = NULL)
  expect_false(nlmixr2lib:::.modeldbRecheckAll())

  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = "1")
  expect_true(nlmixr2lib:::.modeldbRecheckAll())
  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = "0")
  expect_false(nlmixr2lib:::.modeldbRecheckAll())
  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = "false")
  expect_false(nlmixr2lib:::.modeldbRecheckAll())

  # The option wins over the environment, so a build can force either way.
  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = "1")
  withr::local_options(nlmixr2lib.modeldb.recheckAll = FALSE)
  expect_false(nlmixr2lib:::.modeldbRecheckAll())
})

# Counts calls to the per-file loader, delegating to the real one.
.cacheSpy <- new.env(parent = emptyenv())

.countingFileRow <- function(dir, file) {
  .cacheSpy$count <- .cacheSpy$count + 1L
  .cacheSpy$fileRow(dir = dir, file = file)
}

test_that(".addDirToModelDbCached parses on cold run and reuses cache on warm run", {
  skip_if_not_installed("nlmixr2est")

  fixtureDir <- tempfile("modeldb-fixture")
  dir.create(fixtureDir, recursive = TRUE)
  on.exit(unlink(fixtureDir, recursive = TRUE), add = TRUE)

  srcFile <- system.file("modeldb/PK_1cmt.R", package = "nlmixr2lib")
  if (!nzchar(srcFile)) {
    skip("PK_1cmt fixture not installed")
  }
  file.copy(srcFile, file.path(fixtureDir, "PK_1cmt.R"))

  # Spy on the per-file loader so we can assert cache hits avoid re-parsing.
  .cacheSpy$count <- 0L
  .cacheSpy$fileRow <- nlmixr2lib:::.modeldbFileRow
  testthat::local_mocked_bindings(.modeldbFileRow = .countingFileRow, .package = "nlmixr2lib")

  cold <- nlmixr2lib:::.addDirToModelDbCached(fixtureDir, entries = list())
  expect_equal(.cacheSpy$count, 1L)
  expect_equal(nrow(cold$modeldb), 1L)
  expect_identical(cold$modeldb$name, "PK_1cmt")
  expect_named(cold$entries, "PK_1cmt.R")
  expect_equal(nchar(cold$entries[["PK_1cmt.R"]]$hash), 32L)

  warm <- nlmixr2lib:::.addDirToModelDbCached(fixtureDir, entries = cold$entries)
  expect_equal(.cacheSpy$count, 1L) # unchanged — no re-parse on cache hit
  expect_equal(warm$modeldb, cold$modeldb)
  expect_identical(warm$entries, cold$entries)
})

test_that(".addDirToModelDbCached re-parses a file whose content changes", {
  skip_if_not_installed("nlmixr2est")

  fixtureDir <- tempfile("modeldb-fixture")
  dir.create(fixtureDir, recursive = TRUE)
  on.exit(unlink(fixtureDir, recursive = TRUE), add = TRUE)

  srcFile <- system.file("modeldb/PK_1cmt.R", package = "nlmixr2lib")
  if (!nzchar(srcFile)) {
    skip("PK_1cmt fixture not installed")
  }
  fixturePath <- file.path(fixtureDir, "PK_1cmt.R")
  file.copy(srcFile, fixturePath)

  cold <- nlmixr2lib:::.addDirToModelDbCached(fixtureDir, entries = list())
  oldHash <- cold$entries[["PK_1cmt.R"]]$hash

  cat("\n", file = fixturePath, append = TRUE)
  warm <- nlmixr2lib:::.addDirToModelDbCached(fixtureDir, entries = cold$entries)
  expect_false(identical(warm$entries[["PK_1cmt.R"]]$hash, oldHash))
  expect_identical(warm$modeldb$name, cold$modeldb$name)
})

test_that(".addDirToModelDbCached drops stale entries for files not on disk", {
  skip_if_not_installed("nlmixr2est")

  fixtureDir <- tempfile("modeldb-fixture")
  dir.create(fixtureDir, recursive = TRUE)
  on.exit(unlink(fixtureDir, recursive = TRUE), add = TRUE)

  srcFile <- system.file("modeldb/PK_1cmt.R", package = "nlmixr2lib")
  if (!nzchar(srcFile)) {
    skip("PK_1cmt fixture not installed")
  }
  file.copy(srcFile, file.path(fixtureDir, "PK_1cmt.R"))

  staleEntries <- list(
    "ghost.R" = list(hash = "deadbeef", row = data.frame(name = "ghost"))
  )
  result <- nlmixr2lib:::.addDirToModelDbCached(fixtureDir, entries = staleEntries)
  expect_named(result$entries, "PK_1cmt.R")
})

test_that(".addDirToModelDbCached reuses a stale convention verdict unless a recheck is asked for", {
  skip_if_not_installed("nlmixr2est")

  fixtureDir <- tempfile("modeldb-fixture")
  dir.create(fixtureDir, recursive = TRUE)
  on.exit(unlink(fixtureDir, recursive = TRUE), add = TRUE)
  srcFile <- system.file("modeldb/PK_1cmt.R", package = "nlmixr2lib")
  if (!nzchar(srcFile)) {
    skip("PK_1cmt fixture not installed")
  }
  file.copy(srcFile, file.path(fixtureDir, "PK_1cmt.R"))

  .cacheSpy$count <- 0L
  .cacheSpy$fileRow <- nlmixr2lib:::.modeldbFileRow
  testthat::local_mocked_bindings(.modeldbFileRow = .countingFileRow, .package = "nlmixr2lib")

  sigA <- list(checkerHash = c(checker = "a"), registerHash = c(reg = "1"))
  sigB <- list(checkerHash = c(checker = "a"), registerHash = c(reg = "2")) # a register edit

  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = NA)
  cold <- nlmixr2lib:::.addDirToModelDbCached(
    fixtureDir,
    entries = list(),
    conventionSig = sigA
  )
  expect_equal(.cacheSpy$count, 1L)
  expect_identical(cold$entries[["PK_1cmt.R"]]$conventionSig, sigA)

  # A register edit alone must not re-check a model whose own file is unchanged:
  # this is what lets a one-paper extraction check only the model it added,
  # instead of all of them. The entry keeps the signature it was checked
  # against, so the staleness stays visible rather than being papered over.
  warm <- nlmixr2lib:::.addDirToModelDbCached(
    fixtureDir,
    entries = cold$entries,
    conventionSig = sigB
  )
  expect_equal(.cacheSpy$count, 1L)
  expect_identical(warm$entries[["PK_1cmt.R"]]$conventionSig, sigA)
  expect_equal(warm$modeldb, cold$modeldb)

  # The consolidation merge asks for the full re-check. Only a register changed,
  # and only the naming checks read the registers, so they are re-run from the
  # cached facts and the model is not built again.
  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = "1")
  expect_message(
    recheck <- nlmixr2lib:::.addDirToModelDbCached(fixtureDir, entries = cold$entries, conventionSig = sigB),
    "re-checked the names of 1 cached model(s) against the registers without building them; 0 with an error",
    fixed = TRUE
  )
  expect_equal(.cacheSpy$count, 1L)
  expect_identical(recheck$entries[["PK_1cmt.R"]]$conventionSig, sigB)
  expect_equal(recheck$modeldb, cold$modeldb)

  # A change to the checker can change any verdict, so the full re-check builds.
  sigC <- list(checkerHash = c(checker = "b"), registerHash = c(reg = "1"))
  rebuilt <- nlmixr2lib:::.addDirToModelDbCached(fixtureDir, entries = cold$entries, conventionSig = sigC)
  expect_equal(.cacheSpy$count, 2L)
  expect_identical(rebuilt$entries[["PK_1cmt.R"]]$conventionSig, sigC)

  # Asked only for the names, a checker change re-runs the naming checks from
  # the facts and builds nothing.
  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = NA, NLMIXR2LIB_MODELDB_RECHECK_NAMES = "1")
  expect_message(
    namesOnly <- nlmixr2lib:::.addDirToModelDbCached(fixtureDir, entries = cold$entries, conventionSig = sigC),
    "re-checked the names of 1 cached model(s)",
    fixed = TRUE
  )
  expect_equal(.cacheSpy$count, 2L)
  # Only the names were checked against the new checker, and the entry says so:
  # its own signature keeps the checker its other checks ran under.
  expect_identical(namesOnly$entries[["PK_1cmt.R"]]$conventionSig, sigA)
  expect_identical(namesOnly$entries[["PK_1cmt.R"]]$namesSig, sigC)

  # The names are not checked a second time against the same checker and
  # registers.
  expect_no_message(
    again <- nlmixr2lib:::.addDirToModelDbCached(fixtureDir, entries = namesOnly$entries, conventionSig = sigC),
    message = "re-checked the names"
  )
  expect_equal(.cacheSpy$count, 2L)
  expect_identical(again$entries[["PK_1cmt.R"]]$namesSig, sigC)

  # A full re-check afterwards still builds the model, whose other checks have
  # not run under the new checker.
  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = "1", NLMIXR2LIB_MODELDB_RECHECK_NAMES = NA)
  full <- nlmixr2lib:::.addDirToModelDbCached(fixtureDir, entries = namesOnly$entries, conventionSig = sigC)
  expect_equal(.cacheSpy$count, 3L)
  expect_identical(full$entries[["PK_1cmt.R"]]$conventionSig, sigC)

  # An entry without facts cannot have its names re-checked; the build says so
  # instead of passing it as checked.
  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = NA, NLMIXR2LIB_MODELDB_RECHECK_NAMES = "1")
  noFacts <- cold$entries
  noFacts[["PK_1cmt.R"]]$facts <- NULL
  expect_warning(
    kept <- nlmixr2lib:::.addDirToModelDbCached(fixtureDir, entries = noFacts, conventionSig = sigB),
    "1 cached model(s) have no naming facts, so their names were not re-checked: PK_1cmt.R",
    fixed = TRUE
  )
  expect_equal(.cacheSpy$count, 3L)
  expect_identical(kept$entries[["PK_1cmt.R"]]$conventionSig, sigA)
})

test_that("a names-only re-check moves an entry's signature only under its own checker", {
  stamp <- nlmixr2lib:::.modeldbStampNamesChecked
  action <- nlmixr2lib:::.modeldbCachedAction
  facts <- list(version = nlmixr2lib:::.namingFactsVersion)
  checkerA1 <- list(checkerHash = c(checker = "a"), registerHash = c(reg = "1"))
  checkerA2 <- list(checkerHash = c(checker = "a"), registerHash = c(reg = "2"))
  checkerB2 <- list(checkerHash = c(checker = "b"), registerHash = c(reg = "2"))
  entry <- list(conventionSig = checkerA1, facts = facts)
  # The same checker: every check has now run against the new registers.
  expect_identical(stamp(entry, checkerA2), list(conventionSig = checkerA2, facts = facts, namesSig = checkerA2))
  # Another checker: only the names have, so the entry keeps what all of its
  # checks ran against. Back under its own checker, with the registers the
  # other checker saw, it is re-checked, not used.
  other <- stamp(entry, checkerB2)
  expect_identical(other, list(conventionSig = checkerA1, facts = facts, namesSig = checkerB2))
  expect_identical(action(other, checkerA2, recheckAll = TRUE, recheckNames = FALSE), "names")
  expect_identical(action(other, checkerB2, recheckAll = TRUE, recheckNames = FALSE), "build")
  expect_identical(action(other, checkerB2, recheckAll = FALSE, recheckNames = TRUE), "use")
  # An entry written before signatures were recorded has none to compare.
  expect_identical(stamp(list(facts = facts), checkerA2)$conventionSig, NULL)
})

test_that("what a cached model needs depends on what changed and what was asked for", {
  action <- nlmixr2lib:::.modeldbCachedAction
  facts <- list(version = nlmixr2lib:::.namingFactsVersion)
  sigA <- list(checkerHash = c(checker = "a"), registerHash = c(reg = "1"))
  register <- list(checkerHash = c(checker = "a"), registerHash = c(reg = "2"))
  checker <- list(checkerHash = c(checker = "b"), registerHash = c(reg = "1"))
  cached <- list(conventionSig = sigA, facts = facts)
  # Current, or stale and nothing asked for.
  expect_identical(action(cached, sigA, recheckAll = TRUE, recheckNames = TRUE), "use")
  expect_identical(action(cached, register, recheckAll = FALSE, recheckNames = FALSE), "use")
  expect_identical(action(cached, checker, recheckAll = FALSE, recheckNames = FALSE), "use")
  # A register edit never needs a build.
  expect_identical(action(cached, register, recheckAll = TRUE, recheckNames = FALSE), "names")
  expect_identical(action(cached, register, recheckAll = FALSE, recheckNames = TRUE), "names")
  # A checker edit does, unless only the names were asked for.
  expect_identical(action(cached, checker, recheckAll = TRUE, recheckNames = FALSE), "build")
  expect_identical(action(cached, checker, recheckAll = TRUE, recheckNames = TRUE), "build")
  expect_identical(action(cached, checker, recheckAll = FALSE, recheckNames = TRUE), "names")
  # An entry with no facts, or facts of another shape, cannot be re-checked
  # without the model.
  old <- list(conventionSig = sigA)
  expect_identical(action(old, register, recheckAll = TRUE, recheckNames = FALSE), "build")
  expect_identical(action(old, register, recheckAll = FALSE, recheckNames = TRUE), "unchecked")
  stale <- list(conventionSig = sigA, facts = list(version = -1L))
  expect_identical(action(stale, register, recheckAll = TRUE, recheckNames = FALSE), "build")
  # Names already checked against this checker and these registers are not
  # checked again, and the entry is still built by a full re-check.
  namesDone <- list(conventionSig = sigA, namesSig = checker, facts = facts)
  expect_identical(action(namesDone, checker, recheckAll = FALSE, recheckNames = TRUE), "use")
  expect_identical(action(namesDone, checker, recheckAll = TRUE, recheckNames = FALSE), "build")
  expect_identical(action(namesDone, checker, recheckAll = TRUE, recheckNames = TRUE), "build")
  bothEdited <- list(checkerHash = c(checker = "b"), registerHash = c(reg = "2"))
  expect_identical(action(namesDone, bothEdited, recheckAll = FALSE, recheckNames = TRUE), "names")
})

test_that("a naming error found from cached facts stops the build and drops the entry", {
  skip_if_not_installed("nlmixr2est")
  fixtureDir <- tempfile("modeldb-fixture")
  dir.create(fixtureDir, recursive = TRUE)
  on.exit(unlink(fixtureDir, recursive = TRUE), add = TRUE)
  srcFile <- system.file("modeldb/PK_1cmt.R", package = "nlmixr2lib")
  if (!nzchar(srcFile)) {
    skip("PK_1cmt fixture not installed")
  }
  file.copy(srcFile, file.path(fixtureDir, "PK_1cmt.R"))
  sigA <- list(checkerHash = c(checker = "a"), registerHash = c(reg = "1"))
  sigB <- list(checkerHash = c(checker = "a"), registerHash = c(reg = "2"))
  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = NA, NLMIXR2LIB_MODELDB_RECHECK_NAMES = NA)
  cold <- nlmixr2lib:::.addDirToModelDbCached(fixtureDir, entries = list(), conventionSig = sigA)
  facts <- cold$entries[["PK_1cmt.R"]]$facts
  expect_s3_class(facts, "nlmixr2libNamingFacts")
  expect_identical(facts$modelName, "PK_1cmt")
  # What rxode2 worked out is cached; the equations and the long text are not.
  expect_named(
    facts,
    c("version", "modelName", "iniDf", "meta", "predDf", "covariates", "props"),
    ignore.order = TRUE
  )
  expect_false(any(c("description", "reference") %in% names(facts$meta)))
  expect_identical(nrow(nlmixr2lib:::.namingIssuesFromFacts(facts, file.path(fixtureDir, "PK_1cmt.R"))), 0L)

  # As if a register edit had retired the name this model's parameter uses.
  entries <- cold$entries
  entries[["PK_1cmt.R"]]$facts$iniDf$name[entries[["PK_1cmt.R"]]$facts$iniDf$name == "lcl"] <- "lzznotaregisteredname"
  nlmixr2lib:::.conventionErrorsReset()
  on.exit(nlmixr2lib:::.conventionErrorsReset(), add = TRUE)
  withr::local_envvar(NLMIXR2LIB_MODELDB_RECHECK_ALL = "1")
  expect_message(
    res <- nlmixr2lib:::.addDirToModelDbCached(fixtureDir, entries = entries, conventionSig = sigB),
    "1 with an error",
    fixed = TRUE
  )
  errors <- get(".conventionErrorEnv", envir = asNamespace("nlmixr2lib"))$byModel
  expect_named(errors, "PK_1cmt")
  expect_identical(unique(errors$PK_1cmt$name), "lzznotaregisteredname")
  expect_true(all(errors$PK_1cmt$severity == "error"))
  expect_false("PK_1cmt.R" %in% names(res$entries))
  expect_error(nlmixr2lib:::.conventionErrorsStopIfAny(), "convention error(s) in 1 model(s)", fixed = TRUE)
})

test_that("the facts hold what the naming checks read, and no check is unlisted", {
  expect_true(all(nlmixr2lib:::.namingCheckNames %in% nlmixr2lib:::.conventionCheckNames))
  expect_identical(anyDuplicated(nlmixr2lib:::.conventionCheckNames), 0L)
  for (ck in nlmixr2lib:::.conventionCheckNames) {
    expect_false(
      identical(
        tryCatch(nlmixr2lib:::.runConventionCheck(ck, NULL, NULL, "m"), error = conditionMessage),
        paste("unknown convention check:", ck)
      ),
      info = ck
    )
  }
  expect_error(nlmixr2lib:::.runConventionCheck("noSuchCheck", NULL, NULL, "m"), "unknown convention check")
  # That the two answers agree is asserted for every model of the library by
  # the convention shards (helper-conventionShard.R); here, for one model whose
  # covariate reference is read from its equations.
  skip_on_cran()
  skip_if_not_installed("nlmixr2est")
  withRef <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    covariateData <- list(WT = list(description = "Body weight", units = "kg", type = "continuous"))
    ini({
      lcl <- 1; label("Clearance (L/day)")
      lvc <- 1; label("Volume (L)")
      cov_wt_cl <- 0.75; label("Exponent of body weight on clearance (unitless)")
      propSd <- 0.1; label("Proportional error (fraction)")
    })
    model({
      cl <- exp(lcl) * (WT / 70)^cov_wt_cl
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(central) <- -kel * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  parts <- suppressWarnings(nlmixr2lib:::.checkOneModelParts(withRef))
  facts <- nlmixr2lib:::.modelNamingFacts(parts$ui, parts$name)
  file <- withr::local_tempfile(fileext = ".R")
  writeLines(c("withRef <-", deparse(withRef)), file)
  expect_identical(
    suppressWarnings(nlmixr2lib:::.namingIssuesFromFacts(facts, file)),
    nlmixr2lib:::.bindIssues(parts$byCheck[nlmixr2lib:::.namingCheckNames])
  )
  # The equations parsed from the file are the model block rxode2 holds, and the
  # covariate reference read from them is the one read from the built model.
  expect_identical(unname(nlmixr2lib:::.modelFileEquations(file)), unname(as.list(parts$ui$lstExpr)))
  facts$lstExpr <- nlmixr2lib:::.modelFileEquations(file)
  expect_identical(
    nlmixr2lib:::.covRefFromUi(facts, "WT"),
    nlmixr2lib:::.covRefFromUi(parts$ui, "WT")
  )
  # A file with no model block has no equations.
  writeLines("x <- function() 1", file)
  expect_identical(nlmixr2lib:::.modelFileEquations(file), list())
})
