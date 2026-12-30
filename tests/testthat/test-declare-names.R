# data-raw/declare-names.R adds a renamed parameter to a model's
# `paper_specific_parameters`. It edits model metadata in bulk, so the edit is
# pinned here: the declaration gains the names and nothing else changes.

.declareTool <- function() {
  script <- file.path(.sourceTreeRoot(), "data-raw", "declare-names.R")
  .skipIfNoSourceTree(script, "data-raw/declare-names.R")
  env <- new.env()
  sys.source(script, envir = env)
  env
}

.declareFixture <- function(declaration = NULL, env = parent.frame()) {
  file <- withr::local_tempfile(fileext = ".R", .local_envir = env)
  writeLines(
    c(
      "Fixture_2020_drug <- function() {",
      "  description <- \"A model\"",
      declaration,
      "  ini({",
      "    lk_depot_gut <- 1",
      "  })",
      "  model({",
      "    d/dt(depot) <- -exp(lk_depot_gut) * depot",
      "  })",
      "}"
    ),
    file
  )
  file
}

test_that("a model with no declaration gains one before ini()", {
  tool <- .declareTool()
  out <- tool$addDeclarations(.declareFixture(), "lk_depot_gut")
  expect_identical(out[3:5], c("  paper_specific_parameters <- c(\"lk_depot_gut\")", "", "  ini({"))
  expect_identical(tool$declaredNames(tool$bodyStatements(parse(text = out))), "lk_depot_gut")
})

test_that("an existing declaration keeps its names and gains the new ones", {
  tool <- .declareTool()
  one <- .declareFixture("  paper_specific_parameters <- \"inter\"")
  expect_identical(
    tool$addDeclarations(one, c("lk_depot_gut", "inter"))[[3]],
    "  paper_specific_parameters <- c(\"inter\", \"lk_depot_gut\")"
  )
  many <- .declareFixture(c("  paper_specific_parameters <- c(", "    \"inter\",", "    \"lgam_haz\"", "  )"))
  out <- tool$addDeclarations(many, "lk_depot_gut")
  expect_identical(out[[3]], "  paper_specific_parameters <- c(\"inter\", \"lgam_haz\", \"lk_depot_gut\")")
  expect_identical(out[[4]], "  ini({")
})

test_that("a name leaves the declaration, and an emptied declaration leaves the file", {
  tool <- .declareTool()
  two <- .declareFixture("  paper_specific_parameters <- c(\"inter\", \"lgam_haz\")")
  expect_identical(
    tool$addDeclarations(two, character(), drop = "inter")[[3]],
    "  paper_specific_parameters <- c(\"lgam_haz\")"
  )
  plain <- readLines(.declareFixture())
  one <- .declareFixture(c("  paper_specific_parameters <- \"inter\"", ""))
  expect_identical(tool$addDeclarations(one, character(), drop = "inter"), plain)
  expect_identical(tool$addDeclarations(.declareFixture(), character(), drop = "inter"), plain)
})

test_that("states and outputs are declared in paper_specific_compartments, beside the parameters", {
  tool <- .declareTool()
  one <- .declareFixture("  paper_specific_parameters <- \"inter\"")
  out <- tool$addDeclarations(one, c("zz_state", "zz_score"), target = "paper_specific_compartments")
  expect_identical(
    out[3:5],
    c("  paper_specific_parameters <- \"inter\"", "  paper_specific_compartments <- c(\"zz_state\", \"zz_score\")", "")
  )
  # An existing declaration gains the name; the parameters are untouched.
  both <- .declareFixture(c(
    "  paper_specific_compartments <- c(\"zz_state\")",
    "  paper_specific_parameters <- \"inter\""
  ))
  out <- tool$addDeclarations(both, "zz_score", target = "paper_specific_compartments")
  expect_identical(
    out[3:4],
    c("  paper_specific_compartments <- c(\"zz_state\", \"zz_score\")", "  paper_specific_parameters <- \"inter\"")
  )
  expect_error(tool$declareCompartments(data.frame(model = "m")), "columns `model` and `name`")
})

test_that("--prune drops a declared name the register covers and keeps one that only resembles a lineage name", {
  tool <- .declareTool()
  ns <- asNamespace("nlmixr2lib")
  conv <- ns$.nlmixr2libConventions()
  stems <- ns$.registeredParameterStems()
  # A name of one model lineage is registered in its exact spelling only: its
  # log form is still a name of the paper that uses it.
  logForm <- paste0("l", stems$exact)
  logForm <- logForm[
    !vapply(logForm, ns$.isRegisteredParameterName, logical(1), conv = conv, stems = stems) &
      is.na(vapply(logForm, ns$.parameterNearMiss, character(1), conv = conv, stems = stems))
  ]
  expect_gt(length(logForm), 0L)
  kept <- logForm[[1L]]
  file <- withr::local_tempfile(fileext = ".R")
  writeLines(
    c(
      "Fixture_2020_drug <- function() {",
      sprintf("  paper_specific_parameters <- c(\"%s\", \"lcl\")", kept),
      "  ini({",
      sprintf("    %s <- 1", kept),
      "    lcl <- 1",
      "  })",
      "  model({",
      sprintf("    d/dt(central) <- -exp(lcl) * exp(%s) * central", kept),
      "  })",
      "}"
    ),
    file
  )
  res <- tool$classifyModel(file, ns, conv, stems)
  expect_identical(res$redundant, "lcl")
  expect_identical(res$need, character(0))
  expect_identical(res$collide, character(0))
})

test_that("a long declaration is written one name to a line", {
  tool <- .declareTool()
  add <- paste0("lk_compartment_number_", 1:6, "_to_compartment_number_", 2:7)
  out <- tool$addDeclarations(.declareFixture(), add)
  expect_identical(out[[3]], "  paper_specific_parameters <- c(")
  expect_identical(out[[4]], paste0("    \"", add[[1]], "\","))
  expect_identical(out[[9]], paste0("    \"", add[[6]], "\""))
  expect_identical(out[[10]], "  )")
  expect_identical(tool$declaredNames(tool$bodyStatements(parse(text = out))), add)
})

test_that("a declaration that is not a literal, or carries a comment, is left to a person", {
  tool <- .declareTool()
  computed <- .declareFixture("  paper_specific_parameters <- paste0(\"k\", 1:3)")
  expect_error(tool$addDeclarations(computed, "lk_depot_gut"), "not a literal character vector")
  commented <- .declareFixture("  paper_specific_parameters <- c(\"inter\") # Table 2")
  expect_error(tool$addDeclarations(commented, "lk_depot_gut"), "carries a comment")
})
