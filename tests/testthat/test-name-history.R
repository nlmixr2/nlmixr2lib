# data-raw/name-history/ records every name a clean-up of the registers changed,
# and data-raw/name-history.R copies that record into the register entries as
# `former_names`. The record is what a later reader has to rely on, so its shape
# and its agreement with the registers are pinned here.

.historyTool <- function() {
  script <- file.path(.sourceTreeRoot(), "data-raw", "name-history.R")
  .skipIfNoSourceTree(script, "data-raw/name-history.R")
  env <- new.env()
  # The tool reads data-raw/name-tools.R by its path from the package root.
  withr::with_dir(.sourceTreeRoot(), sys.source(script, envir = env))
  env
}

.historyModel <- c(
  "Fixture_2020_drug <- function() {",
  "  covariateData <- list(",
  "    WT = list(description = \"Body weight\")",
  "  )",
  "  ini({",
  "    lbeta <- 1",
  "    etalbeta ~ 0.1",
  "    addSd <- 0.2",
  "  })",
  "  model({",
  "    beta <- exp(lbeta + etalbeta)",
  "    d/dt(infected) <- beta * target - infected",
  "    virus <- infected * WT",
  "    virus ~ add(addSd)",
  "  })",
  "}"
)

test_that("a renamed name is classed by the block that binds it", {
  tool <- .historyTool()
  text <- paste(.historyModel, collapse = "\n")
  expect_identical(tool$kindOf(text, "lbeta"), "parameter")
  expect_identical(tool$kindOf(text, "etalbeta"), "random effect")
  expect_identical(tool$kindOf(text, "infected"), "state")
  expect_identical(tool$kindOf(text, "virus"), "output")
  expect_identical(tool$kindOf(text, "WT"), "covariate")
  expect_identical(tool$kindOf(text, "beta"), "model variable")
})

test_that("a name is counted only where it is a whole token", {
  tool <- .historyTool()
  text <- "beta <- exp(lbeta); x <- beta * beta_t + rate.beta"
  expect_identical(tool$tokenCount(text, "beta"), 2L)
  expect_identical(tool$tokenCount(text, "lbeta"), 1L)
  expect_identical(tool$tokenCount(text, "gamma"), 0L)
})

test_that("the entry that owns a name is the one listing it, else its longest stem", {
  tool <- .historyTool()
  entries <- list(
    exact = c(lkinfect_fast = "exact.yaml", kdeath = "kdeath.yaml", kdeath_infected = "infected.yaml"),
    stems = c(kdeath = "kdeath.yaml", kdeath_infected = "infected.yaml", kinfect = "kinfect.yaml")
  )
  expect_identical(tool$ownerOf("lkinfect_fast", entries), "exact.yaml")
  expect_identical(tool$ownerOf("lkinfect", entries), "kinfect.yaml")
  expect_identical(tool$ownerOf("logitkinfect_tcell", entries), "kinfect.yaml")
  expect_identical(tool$ownerOf("lkdeath_infected_lung", entries), "infected.yaml")
  expect_identical(tool$ownerOf("kdeath_tumor", entries), "kdeath.yaml")
  expect_identical(tool$ownerOf("sf_transit", entries), NA_character_)
})

test_that("an entry's former names are replaced as a block and nothing else moves", {
  tool <- .historyTool()
  entry <- c("names:", "- kinfect", "role: Infection rate constant.", "gloss: infection rate", "section: Mechanistic")
  block <- c("former_names:", "- name: beta", "  now: kinfect", "  models: 3", "  step: greek-letters")
  with <- tool$withFormerNames(entry, block)
  expect_identical(with, c(entry[1:3], block, entry[4:5]))
  # Writing the same block again changes nothing; an empty block removes it.
  expect_identical(tool$withFormerNames(with, block), with)
  expect_identical(tool$withFormerNames(with, character()), entry)
  # An entry with no gloss takes the block at its end.
  expect_identical(tool$withFormerNames(entry[1:3], block), c(entry[1:3], block))
})

test_that("a name renamed again by a later step is listed under the spelling in use", {
  tool <- .historyTool()
  ledger <- data.frame(
    step = c("first", "first", "second", "third", "second"),
    model = c("A_2020_drug", "B_2021_drug", "A_2020_drug", "A_2020_drug", "C_2022_drug"),
    from = c("llambda", "llambda", "llam_haz", "lhaz_scale", "llam_haz"),
    to = c("llam_haz", "llam_haz", "lhaz_scale", "lhaz_rate", "lhaz_rate"),
    stringsAsFactors = FALSE
  )
  now <- tool$currentNames(ledger, c("first", "second", "third"))
  # Model A: three renames in a row all end at the last spelling. Model B was
  # renamed once and keeps that spelling; another model's later rename of the
  # same name does not move it.
  expect_identical(now, c("lhaz_rate", "llam_haz", "lhaz_rate", "lhaz_rate", "lhaz_rate"))
  # The order of the rows does not matter, only the order of the steps.
  expect_identical(tool$currentNames(ledger[c(3, 1), ], c("first", "second", "third")), c("lhaz_scale", "lhaz_scale"))
})

test_that("a name renamed away and back ends at itself, and an unknown step is an error", {
  tool <- .historyTool()
  ledger <- data.frame(
    step = c("first", "second"),
    model = c("A_2020_drug", "A_2020_drug"),
    from = c("lka", "lkrel"),
    to = c("lkrel", "lka"),
    stringsAsFactors = FALSE
  )
  # The first row ends where it began, which formerNames() drops; the second
  # keeps `lkrel` as a former name of `lka`.
  expect_identical(tool$currentNames(ledger, c("first", "second")), c("lka", "lka"))
  expect_error(
    tool$currentNames(ledger, "first"),
    "the ledger names step(s) that steps.tsv does not list: second",
    fixed = TRUE
  )
})

test_that("the ledger is well formed", {
  tool <- .historyTool()
  root <- .sourceTreeRoot()
  .skipIfNoSourceTree(file.path(root, "data-raw/name-history"), "data-raw/name-history/")
  steps <- tool$readTsv(file.path(root, "data-raw/name-history/steps.tsv"))
  ledger <- tool$readTsv(file.path(root, "data-raw/name-history/renames.tsv"))
  expect_identical(names(steps), c("step", "date", "title", "rule"))
  expect_identical(names(ledger), c("step", "commit", "model", "kind", "from", "to", "reason"))
  expect_identical(anyDuplicated(steps$step), 0L)
  expect_true(all(nzchar(steps$rule)))
  expect_identical(setdiff(unique(ledger$step), steps$step), character())
  expect_identical(
    setdiff(unique(ledger$kind), c("parameter", "state", "output", "random effect", "covariate", "model variable")),
    character()
  )
  expect_true(all(nzchar(ledger$model) & nzchar(ledger$from) & nzchar(ledger$to)))
  expect_identical(sum(ledger$from == ledger$to), 0L)
  expect_identical(anyDuplicated(ledger[c("step", "model", "from", "to")]), 0L)
})

test_that("every register entry carries the former names the ledger gives it", {
  tool <- .historyTool()
  root <- .sourceTreeRoot()
  .skipIfNoSourceTree(file.path(root, "data-raw/registers"), "data-raw/registers/")
  outOfDate <- suppressMessages(tool$formerNames(write = FALSE, root = root))
  expect_identical(basename(outOfDate), character())
})

test_that("a former name that YAML would read as a logical or a number is quoted", {
  tool <- .historyTool()
  rows <- data.frame(
    from = c("n", "lbeta", "yes"),
    to = c("pow_tumor_capacity", "y", "lkinfect"),
    models = c(2L, 1L, 3L),
    step = "one-meaning",
    stringsAsFactors = FALSE
  )
  lines <- tool$formerNameLines(rows)
  expect_identical(
    lines,
    c(
      "former_names:",
      "- name: \"n\"",
      "  now: pow_tumor_capacity",
      "  models: 2",
      "  step: one-meaning",
      "- name: lbeta",
      "  now: \"y\"",
      "  models: 1",
      "  step: one-meaning",
      "- name: \"yes\"",
      "  now: lkinfect",
      "  models: 3",
      "  step: one-meaning"
    )
  )
  read <- yaml::yaml.load(paste(lines, collapse = "\n"))$former_names
  expect_identical(vapply(read, `[[`, "", "name"), rows$from)
  expect_identical(vapply(read, `[[`, "", "now"), rows$to)
  expect_identical(tool$formerNameLines(rows[0L, ]), "former_names:")
})

.historyGit <- function(root, ...) {
  system2("git", c("-C", shQuote(root), ...), stdout = FALSE, stderr = FALSE)
}

# A package root under git with one committed model, for what the ledger reads
# from HEAD.
.historyRepo <- function(env = parent.frame()) {
  skip_if(!nzchar(Sys.which("git")), "git is not available")
  root <- withr::local_tempdir(.local_envir = env)
  dir.create(file.path(root, "inst", "modeldb", "specificDrugs"), recursive = TRUE)
  dir.create(file.path(root, "data-raw", "name-history"), recursive = TRUE)
  writeLines(.historyModel, file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R"))
  writeLines(
    c("step\tdate\ttitle\trule", "one-meaning\t2026-12-29\tOne meaning\tA rule."),
    file.path(root, "data-raw", "name-history", "steps.tsv")
  )
  writeLines("step\tcommit\tmodel\tkind\tfrom\tto\treason", file.path(root, "data-raw", "name-history", "renames.tsv"))
  .historyGit(root, "init", "-q")
  .historyGit(root, "add", "-A")
  status <- .historyGit(
    root,
    "-c",
    "user.name=fixture",
    "-c",
    "user.email=fixture@example.org",
    "commit",
    "-q",
    "-m",
    "fixture"
  )
  skip_if(status != 0L, "git could not commit the fixture")
  root
}

test_that("--record writes the renames the working tree shows, from any root", {
  tool <- .historyTool()
  root <- .historyRepo()
  file <- file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R")
  writeLines(gsub("\\bbeta\\b", "kinfect", gsub("lbeta", "lkinfect", .historyModel)), file)
  untracked <- file.path(root, "inst", "modeldb", "specificDrugs", "New_2021_drug.R")
  writeLines(sub("Fixture_2020_drug", "New_2021_drug", .historyModel), untracked)
  map <- file.path(root, "map.tsv")
  writeLines(
    c(
      "model\tfrom\tto\treason",
      "*\tlbeta\tlkinfect\tinfection rate",
      "Fixture_2020_drug\tinfected\tinfected_cells\tnot applied",
      "Ghost_1999_drug\tlbeta\tlkinfect\tno such model"
    ),
    map
  )
  expect_identical(tool$changedModels(root), c("Fixture_2020_drug", "New_2021_drug"))
  expect_message(
    new <- tool$recordRenames("one-meaning", map, root = root),
    "1 rename(s) recorded for step `one-meaning`; 3 not applied and not recorded",
    fixed = TRUE
  )
  expect_identical(
    unlist(new[1L, ], use.names = FALSE),
    c("one-meaning", "", "Fixture_2020_drug", "parameter", "lbeta", "lkinfect", "infection rate")
  )
  ledger <- tool$readTsv(file.path(root, "data-raw", "name-history", "renames.tsv"))
  expect_identical(ledger$from, "lbeta")
  # A second run records nothing twice.
  again <- suppressMessages(tool$recordRenames("one-meaning", map, root = root))
  expect_identical(nrow(again), 0L)
  expect_identical(nrow(tool$readTsv(file.path(root, "data-raw", "name-history", "renames.tsv"))), 1L)
  expect_error(tool$recordRenames("no-such-step", map, root = root), "is not a step of", fixed = TRUE)
  expect_true(is.na(tool$headText(untracked, root)))
})

test_that("a `*` row reaches every changed model that has no row of its own", {
  tool <- .historyTool()
  map <- data.frame(
    model = c("*", "*", "A_2020_x"),
    from = c("lbeta", "lgamma", "lbeta"),
    to = c("lkinfect", "lhill", "lkgrow"),
    reason = "",
    stringsAsFactors = FALSE
  )
  out <- tool$expandEveryModel(map, c("A_2020_x", "B_2021_y"))
  expect_identical(
    paste(out$model, out$from, out$to),
    c("A_2020_x lbeta lkgrow", "A_2020_x lgamma lhill", "B_2021_y lbeta lkinfect", "B_2021_y lgamma lhill")
  )
  expect_identical(nrow(tool$expandEveryModel(map, character())), 1L)
})

test_that("changed models and HEAD text are read from a clean, a relative and an edited root", {
  tool <- .historyTool()
  root <- .historyRepo()
  expect_identical(tool$changedModels(root), character())
  file <- file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R")
  relative <- withr::with_dir(dirname(root), {
    rel <- basename(root)
    tool$headText(file.path(rel, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R"), rel)
  })
  expect_identical(relative, paste(.historyModel, collapse = "\n"))
  # A model deleted since HEAD is not a changed model.
  unlink(file)
  expect_identical(tool$changedModels(root), character())
  notARepo <- withr::local_tempdir()
  expect_error(
    tool$gitLines(notARepo, c("diff", "--name-only", "HEAD")),
    "git diff --name-only HEAD failed",
    fixed = TRUE
  )
})

test_that("the entry files of a register are its yaml files without the underscore ones, in one order", {
  tool <- .historyTool()
  root <- withr::local_tempdir()
  dir <- file.path(root, "data-raw", "registers", "parameters")
  dir.create(dir, recursive = TRUE)
  for (f in c("b.yaml", "_schema.yaml", "a.yaml", "B.yaml", "notes.md")) {
    writeLines("names:\n- x", file.path(dir, f))
  }
  expect_identical(basename(tool$entryFiles("parameters", root)), c("B.yaml", "a.yaml", "b.yaml"))
  expect_identical(tool$entryFiles("compartments", root), character())
})
