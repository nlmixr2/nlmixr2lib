# data-raw/rename-names.R renames parameters, states and covariates in model
# files. Its proof that a rewritten file is the old one with the names
# substituted is what every bulk rename rests on, so the proof itself is tested
# here with known answers: a pure rename must pass and anything else must not.

.renameTool <- function() {
  script <- file.path(.sourceTreeRoot(), "data-raw", "rename-names.R")
  .skipIfNoSourceTree(script, "data-raw/rename-names.R")
  env <- new.env()
  sys.source(script, envir = env)
  env
}

.renameFixtureModel <- c(
  "Fixture_2020_drug <- function() {",
  "  description <- \"One compartment; lvd is the volume\"",
  "  covariateData <- list(WT = list(description = \"Body weight\", units = \"kg\"))",
  "  ini({",
  "    lcl <- 1; label(\"Clearance (L/h)\")",
  "    lvd <- 2; label(\"Volume of distribution vd (L)\")",
  "    lvd_female <- 2.1",
  "    cov_wt_vd <- 1",
  "    lvdx <- 0",
  "    etalvd ~ 0.1",
  "    propSd <- 0.1",
  "  })",
  "  model({",
  "    cl <- exp(lcl)",
  "    vd <- exp(lvd + etalvd + lvdx) * (WT / 70)^cov_wt_vd",
  "    d/dt(central) <- -cl / vd * central",
  "    Cc <- central / vd",
  "    Cc ~ prop(propSd)",
  "  })",
  "}"
)

.renameFixture <- function(model = .renameFixtureModel, env = parent.frame()) {
  root <- withr::local_tempdir(.local_envir = env)
  dir.create(file.path(root, "inst", "modeldb", "specificDrugs"), recursive = TRUE)
  dir.create(file.path(root, "vignettes", "articles"), recursive = TRUE)
  dir.create(file.path(root, "tests", "testthat"), recursive = TRUE)
  writeLines(model, file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R"))
  writeLines(
    c("mod <- readModelDb(\"Fixture_2020_drug\")", "sim$vd; ini(mod, lvd = 3)", "Other text with lvdx and vdose."),
    file.path(root, "vignettes", "articles", "Fixture_2020_drug.Rmd")
  )
  writeLines(
    c("Compare `Fixture_2020_drug`.", "Here lvd is this model's own volume."),
    file.path(root, "vignettes", "articles", "Unrelated_2021_other.Rmd")
  )
  root
}

test_that("a mapped name takes its derived spellings with it and nothing else", {
  tool <- .renameTool()
  symbols <- c("lvd", "vd", "etalvd", "cov_wt_vd", "lvdx", "lvd_female", "lcl", "propSd", "Cc")
  pairs <- tool$derivedPairs("lvd", "lvc", symbols)
  expect_identical(
    pairs[order(pairs$old), ],
    data.frame(
      old = c("cov_wt_vd", "etalvd", "lvd", "vd"),
      new = c("cov_wt_vc", "etalvc", "lvc", "vc"),
      stringsAsFactors = FALSE
    ),
    ignore_attr = "row.names"
  )
  # `lvd_female` contains the renamed name and is reported, not guessed at;
  # `lvdx` merely starts with the same letters and is neither.
  expect_identical(tool$relatedSymbols(pairs, symbols), "lvd_female")
})

test_that("a covariate effect on the log spelling follows it too", {
  tool <- .renameTool()
  pairs <- tool$derivedPairs("lklag", "lk_transit2_central", c("lklag", "klag", "cov_form_sol_lklag", "cov_wt_klag"))
  expect_setequal(
    pairs$new,
    c("lk_transit2_central", "k_transit2_central", "cov_form_sol_lk_transit2_central", "cov_wt_k_transit2_central")
  )
})

test_that("a residual error follows the output it is named for", {
  tool <- .renameTool()
  pairs <- tool$derivedPairs("Cfree", "Cc_unbound", c("Cfree", "propSd_Cfree", "addSd_Cfree_iv", "propSd"))
  expect_setequal(pairs$new, c("Cc_unbound", "propSd_Cc_unbound", "addSd_Cc_unbound_iv"))
})

test_that("the rewritten model is the old one with the names substituted", {
  tool <- .renameTool()
  root <- .renameFixture()
  map <- data.frame(model = "Fixture_2020_drug", from = "lvd", to = "lvc", stringsAsFactors = FALSE)
  res <- tool$renameNames(map, write = TRUE, root = root)
  model <- readLines(file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R"))
  expect_identical(model[[2]], "  description <- \"One compartment; lvc is the volume\"")
  expect_identical(model[[6]], "    lvc <- 2; label(\"Volume of distribution vc (L)\")")
  expect_identical(model[[7]], "    lvd_female <- 2.1")
  expect_identical(model[[15]], "    vc <- exp(lvc + etalvc + lvdx) * (WT / 70)^cov_wt_vc")
  expect_identical(model[[17]], "    Cc <- central / vc")
  # The model's own article follows; another model's article does not, and
  # neither do words that only contain the name.
  article <- readLines(file.path(root, "vignettes", "articles", "Fixture_2020_drug.Rmd"))
  expect_identical(article[[2]], "sim$vc; ini(mod, lvc = 3)")
  expect_identical(article[[3]], "Other text with lvdx and vdose.")
  other <- file.path(root, "vignettes", "articles", "Unrelated_2021_other.Rmd")
  expect_identical(readLines(other)[[2]], "Here lvd is this model's own volume.")
  expect_identical(basename(res$mentions), "Unrelated_2021_other.Rmd")
  expect_identical(res$skipped, character(0))
  expect_length(res$changed, 2L)
  expect_identical(res$plans$Fixture_2020_drug$related, "lvd_female")
  expect_false(res$plans$Fixture_2020_drug$linCmt)
})

test_that("an article shared with a model that keeps the name is not rewritten", {
  tool <- .renameTool()
  root <- .renameFixture()
  db <- file.path(root, "inst", "modeldb", "specificDrugs")
  writeLines(
    sub("Fixture_2020_drug", "Fixture_2020_metabolite", .renameFixtureModel),
    file.path(db, "Fixture_2020_metabolite.R")
  )
  dir.create(file.path(root, "data"))
  modeldb <- data.frame(
    name = c("Fixture_2020_drug", "Fixture_2020_metabolite"),
    vignette = "Fixture_2020_drug",
    stringsAsFactors = FALSE
  )
  save(modeldb, file = file.path(root, "data", "modeldb.rda"))
  article <- file.path(root, "vignettes", "articles", "Fixture_2020_drug.Rmd")
  before <- readLines(article)
  one <- data.frame(model = "Fixture_2020_drug", from = "lvd", to = "lvc", stringsAsFactors = FALSE)
  res <- tool$renameNames(one, write = FALSE, root = root)
  expect_identical(basename(res$skipped), "Fixture_2020_drug.Rmd")
  # Renamed alike in both models, the shared article follows them.
  both <- data.frame(model = "*", from = "lvd", to = "lvc", stringsAsFactors = FALSE)
  res <- tool$renameNames(both, write = TRUE, root = root)
  expect_identical(res$skipped, character(0))
  expect_identical(readLines(article)[[2]], "sim$vc; ini(mod, lvc = 3)")
  expect_identical(readLines(article)[-2], before[-2])
})

test_that("an article that also loads a model keeping the name is not rewritten", {
  tool <- .renameTool()
  root <- .renameFixture()
  db <- file.path(root, "inst", "modeldb", "specificDrugs")
  writeLines(sub("Fixture_2020_drug", "Other_2021_drug", .renameFixtureModel), file.path(db, "Other_2021_drug.R"))
  article <- file.path(root, "vignettes", "articles", "Fixture_2020_drug.Rmd")
  cat("ref <- readModelDb(\"Other_2021_drug\")\n", file = article, append = TRUE)
  before <- readLines(article)
  one <- data.frame(model = "Fixture_2020_drug", from = "lvd", to = "lvc", stringsAsFactors = FALSE)
  res <- tool$renameNames(one, write = TRUE, root = root)
  expect_identical(basename(res$skipped), "Fixture_2020_drug.Rmd")
  expect_identical(readLines(article), before)
})

test_that("--check writes nothing", {
  tool <- .renameTool()
  root <- .renameFixture()
  file <- file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R")
  map <- data.frame(model = "*", from = "lvd", to = "lvc", stringsAsFactors = FALSE)
  res <- tool$renameNames(map, write = FALSE, root = root)
  expect_identical(readLines(file), .renameFixtureModel)
  expect_named(res$plans, "Fixture_2020_drug")
})

test_that("a rename onto a name the model already uses is refused", {
  tool <- .renameTool()
  root <- .renameFixture()
  file <- file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R")
  # `cl` is the back-transform of `lcl`, so `lvd` -> `lcl` would merge two
  # parameters; `lvd` -> `lwt` is free but `vd` -> `cl` via a second row is not.
  for (to in c("lcl", "lvdx")) {
    map <- data.frame(model = "Fixture_2020_drug", from = "lvd", to = to, stringsAsFactors = FALSE)
    expect_error(tool$renameNames(map, root = root), "cannot be renamed as mapped; nothing was written")
  }
  plan <- tool$planModel(file, data.frame(from = "lvd", to = "lcl", stringsAsFactors = FALSE))
  expect_match(plan$problems, "already a symbol of the model: lcl, cl", fixed = TRUE)
  expect_identical(readLines(file), .renameFixtureModel)
})

test_that("a name the model does not use, and an unknown model, are errors", {
  tool <- .renameTool()
  root <- .renameFixture()
  file <- file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R")
  plan <- tool$planModel(file, data.frame(from = "lka", to = "lka_depot", stringsAsFactors = FALSE))
  expect_identical(plan$problems, "not a symbol of the model: lka")
  map <- data.frame(model = "Ghost_1999_none", from = "lvd", to = "lvc", stringsAsFactors = FALSE)
  expect_error(tool$renameNames(map, root = root), "no such model: Ghost_1999_none")
})

test_that("the proof rejects a rewrite that is more than a rename", {
  tool <- .renameTool()
  pairs <- data.frame(old = "lvd", new = "lvc", stringsAsFactors = FALSE)
  old <- parse(text = "f <- function() { lvd <- 2; label(\"lvd (L)\"); x <- lvd * 2 }", keep.source = FALSE)
  renamed <- parse(text = "f <- function() { lvc <- 2; label(\"lvc (L)\"); x <- lvc * 2 }", keep.source = FALSE)
  altered <- parse(text = "f <- function() { lvc <- 2; label(\"lvc (L)\"); x <- lvc * 3 }", keep.source = FALSE)
  expect_identical(as.list(tool$substituteNames(old, pairs)), as.list(renamed))
  expect_false(identical(as.list(tool$substituteNames(old, pairs)), as.list(altered)))
})

test_that("a model that calls linCmt() is flagged, because names carry meaning there", {
  tool <- .renameTool()
  model <- sub("d/dt(central) <- -cl / vd * central", "Cc <- linCmt()", .renameFixtureModel, fixed = TRUE)
  model <- model[model != "    Cc <- central / vd"]
  root <- .renameFixture(model)
  file <- file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R")
  plan <- tool$planModel(file, data.frame(from = "lvd", to = "lvc", stringsAsFactors = FALSE))
  expect_true(plan$linCmt)
  expect_identical(plan$problems, character(0))
})

test_that("a malformed map is refused before any file is read", {
  tool <- .renameTool()
  write <- function(lines) {
    f <- withr::local_tempfile(.local_envir = parent.frame())
    writeLines(lines, f)
    f
  }
  expect_error(tool$readRenameMap(write(c("model\tfrom", "*\tlvd"))), "no column(s) to", fixed = TRUE)
  expect_error(tool$readRenameMap(write("model\tfrom\tto")), "no rename rows")
  expect_error(tool$readRenameMap(write(c("model\tfrom\tto", "*\tlvd\tlv d"))), "not a name")
  expect_error(tool$readRenameMap(write(c("model\tfrom\tto", "*\tlvd\tlvd"))), "renamed to itself: lvd")
  expect_error(
    tool$readRenameMap(write(c("model\tfrom\tto", "*\tlvd\tlvc", "*\tlvd\tlv"))),
    "two targets for one name: * lvd",
    fixed = TRUE
  )
  map <- tool$readRenameMap(write(c("model\tfrom\tto", "*\tlvd\tlvc", "*\tlvd\tlvc")))
  expect_identical(nrow(map), 1L)
})
