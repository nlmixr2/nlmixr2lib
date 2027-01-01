# Sharding for the whole-database convention sweep.
#
# Checking every model in one test_that() block put the entire suite behind a
# single ~1100s serial call: testthat parallelises across FILES, so one block
# cannot be shared between workers no matter how many are free.  The sweep is
# split across several files instead, and together they still cover every
# model, so the enumerating contract is unchanged.
#
# Shards are interleaved (every nth name) rather than grouped by modeldb
# subdirectory, because the subdirectories are wildly uneven -- specificDrugs
# holds most of the library -- and grouping by them would leave one shard
# carrying nearly all the work, which is the problem being solved.

.conventionShardCount <- 8L

.conventionShardModels <- function(shard) {
  checkmate::assertInt(shard, lower = 1L, upper = .conventionShardCount)
  nms <- get0("modeldb", envir = asNamespace("nlmixr2lib"))$name
  if (is.null(nms)) {
    return(character(0))
  }
  # method = "radix" sorts in the C locale. Plain sort() uses the collation
  # locale, and en_US.UTF-8 and C disagree about these names: 215 of shard 7's
  # 364 models move between the two. The union still covers every model either
  # way, but a failure would land in a different shard on a developer's machine
  # than in CI, which makes it unreproducible exactly when someone needs to
  # reproduce it.
  nms <- sort(nms, method = "radix")
  nms[seq_along(nms) %% .conventionShardCount == (shard - 1L)]
}

# Models of the shard whose naming checks answer differently from their cached
# facts than from the built model, gathered while the shard is checked.
.conventionShardAcc <- new.env(parent = emptyenv())

# One model: every finding, as .checkOneModel() returns them. On the way, the
# naming checks are run a second time from .modelNamingFacts() and the
# equations parsed from the model file, which is how buildModelDb() re-checks
# names without building the model; the two answers must be the same for every
# model, not for a sample. rxode2 normalises some expressions it keeps
# (`expit(x)` becomes `expit(x, 0, 1)`), so this is also what shows that no
# naming check depends on that.
.conventionShardCheckOne <- function(nm, conv) {
  parts <- suppressMessages(suppressWarnings(nlmixr2lib:::.checkOneModelParts(nm)))
  fromModel <- nlmixr2lib:::.bindIssues(parts$byCheck[nlmixr2lib:::.namingCheckNames])
  facts <- nlmixr2lib:::.modelNamingFacts(parts$ui, parts$name)
  file <- nlmixr2lib:::.modelDbFile(nm)
  fromFacts <- suppressMessages(suppressWarnings(nlmixr2lib:::.namingIssuesFromFacts(facts, file, conv)))
  if (!identical(fromFacts, fromModel)) {
    .conventionShardAcc$factsMismatch <- c(.conventionShardAcc$factsMismatch, nm)
  }
  issues <- nlmixr2lib:::.bindIssues(parts$byCheck)
  data.frame(model = rep(parts$name, nrow(issues)), issues, stringsAsFactors = FALSE)
}

.conventionShardCheck <- function(shard) {
  nms <- .conventionShardModels(shard)
  skip_if(length(nms) == 0L, "modeldb is not available")
  .conventionShardAcc$factsMismatch <- character(0)
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  # suppressMessages() as well as suppressWarnings(), inside the per-model call:
  # readModelDb() reports each model's full description through
  # cli_alert_info(), and a shard walks 1,300 of them. Left alone that is the
  # overwhelming majority of this package's CI log on a *successful* run, which
  # buries anything worth reading. Nothing here is diagnosed from the message
  # stream -- a violation is reported by the assertion, which names the model
  # itself.
  res <- do.call(rbind, lapply(nms, .conventionShardCheckOne, conv = conv))
  attr(res, "factsMismatch") <- .conventionShardAcc$factsMismatch
  res
}

# Stand-in for .checkOneModel() used to test the no-argument iteration in
# checkModelConventions() without rebuilding the whole library. The visited
# names accumulate in an environment rather than through `<<-`, so the
# assignment target is named at the assignment site.
.conventionStubAcc <- new.env(parent = emptyenv())
.conventionStubAcc$seen <- character(0)

.conventionStubCheckOneModel <- function(model, verbose) {
  .conventionStubAcc$seen <- c(.conventionStubAcc$seen, model)
  data.frame(
    model = model,
    category = "stub",
    severity = "info",
    name = "n",
    message = "m",
    suggestion = "s",
    stringsAsFactors = FALSE
  )
}
