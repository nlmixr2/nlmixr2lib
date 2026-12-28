# The compact register page and the per-entry detail it leaves to the website:
# .registerAsMarkdown(), .registerDetail() and .writeRegisterDetails() in
# R/registers.R, and the script that shows a detail on request
# (pkgdown/assets/register-details.js).

.registerDetailsFixture <- function() {
  sex <- list(
    names = c("SEXF", "SEXM"),
    type = "binary",
    type_qualifier = "indicator",
    scope = "general",
    scope_qualifier = "all",
    reference_category = "0 (male)",
    titre = FALSE,
    gloss = "canonical for sex",
    section = "Demographics"
  )
  list(
    entries = list(
      WT = list(
        names = "WT",
        type = "continuous",
        units = "kg",
        description = "Body weight.",
        source_aliases = list(
          list(alias = "WEIG", note = "`WEIG` -- Wang 2012 <abbr>."),
          list(alias = "BW", note = "`BW` -- many.")
        ),
        example_models = c("Able_2020_drugone.R", "Gone_1999_x.R"),
        notes = "Use `WT` & 70 kg.",
        gloss = "canonical for body weight",
        section = "Demographics"
      ),
      SEXF = sex,
      SEXM = sex,
      CYP_S2 = list(names = "CYP_S2", gloss = "canonical for CYP*2 carrier", section = "Genes")
    ),
    order = c("WT", "SEXF", "SEXM", "CYP_S2")
  )
}

.registerDetailsLabels <- c(
  description = "Description",
  units = "Units",
  scope = "Scope",
  reference_category = "Reference category",
  titre = "Titre"
)

test_that(".registerStems() gives one name per entry, in listing order", {
  expect_identical(nlmixr2lib:::.registerStems(.registerDetailsFixture()), c("WT", "SEXF", "CYP_S2"))
  expect_identical(nlmixr2lib:::.registerStems(list(entries = list(), order = character())), character(0))
})

test_that(".registerAsMarkdown(detail = FALSE) keeps the essentials and anchors each entry", {
  md <- nlmixr2lib:::.registerAsMarkdown(
    .registerDetailsFixture(),
    .registerDetailsLabels,
    detail = FALSE,
    idPrefix = "cov-"
  )
  expect_identical(
    md,
    c(
      "",
      "## Demographics",
      "",
      "### WT (**canonical for body weight**) {#cov-WT}",
      "- **Type:** continuous",
      "- **Description:** Body weight.",
      "- **Units:** kg",
      "- **Source aliases:** `WEIG`, `BW`",
      "",
      # A multi-name entry is anchored by its first name, the name of its file.
      "### SEXF, SEXM (**canonical for sex**) {#cov-SEXF}",
      "- **Type:** binary (indicator)",
      "- **Scope:** general (all)",
      "- **Reference category:** 0 (male)",
      "- **Titre:** no",
      "",
      "",
      "## Genes",
      "",
      # The star is escaped, or pandoc ends the emphasis there and prints the id.
      "### CYP_S2 (**canonical for CYP\\*2 carrier**) {#cov-CYP_S2}",
      ""
    )
  )
})

test_that(".registerAsMarkdown() writes the whole entry by default", {
  md <- nlmixr2lib:::.registerAsMarkdown(.registerDetailsFixture(), .registerDetailsLabels)
  expect_identical(
    md[4:13],
    c(
      "### WT (**canonical for body weight**)",
      "- **Type:** continuous",
      "- **Description:** Body weight.",
      "- **Units:** kg",
      "- **Source aliases:**",
      "  - `WEIG` -- Wang 2012 <abbr>.",
      "  - `BW` -- many.",
      "- **Example models:** `Able_2020_drugone.R`, `Gone_1999_x.R`",
      "- **Notes:** Use `WT` & 70 kg.",
      ""
    )
  )
  expect_error(
    nlmixr2lib:::.registerAsMarkdown(.registerDetailsFixture(), .registerDetailsLabels, detail = NA),
    "detail"
  )
  expect_identical(
    nlmixr2lib:::.registerAsMarkdown(list(entries = list(), order = character()), .registerDetailsLabels),
    character(0)
  )
})

test_that(".registerDetail() holds what the compact page leaves out", {
  reg <- .registerDetailsFixture()
  expect_identical(
    nlmixr2lib:::.registerDetail(reg$entries$WT, c(Able_2020_drugone = "Able_2020_article")),
    list(
      names = I("WT"),
      notes = "Use `WT` & 70 kg.",
      aliases = I(c("`WEIG` -- Wang 2012 <abbr>.", "`BW` -- many.")),
      # A model without an article is named but not linked.
      models = list(list(n = "Able_2020_drugone", v = "Able_2020_article"), list(n = "Gone_1999_x"))
    )
  )
  expect_identical(nlmixr2lib:::.registerDetail(reg$entries$SEXF), list(names = I(c("SEXF", "SEXM"))))
  # An alias recorded without a note is still listed.
  expect_identical(
    nlmixr2lib:::.registerDetail(list(names = "X", source_aliases = list(list(alias = "XX")))),
    list(names = I("X"), aliases = I("XX"))
  )
})

test_that(".writeRegisterDetails() writes one file per entry", {
  site <- withr::local_tempdir()
  dir.create(file.path(site, "register", "covariates"), recursive = TRUE)
  # The file of an entry that has since left the register must not survive.
  writeLines("{}", file.path(site, "register", "covariates", "GONE.json"))
  expect_message(
    files <- nlmixr2lib:::.writeRegisterDetails(
      site,
      .registerDetailsFixture(),
      modeldb = .modelSearchFixtureModeldb()
    ),
    "Register details: 3 entries written"
  )
  expect_identical(basename(files), c("WT.json", "SEXF.json", "CYP_S2.json"))
  expect_identical(
    .collateListFiles(file.path(site, "register", "covariates")),
    c("CYP_S2.json", "SEXF.json", "WT.json")
  )
  expect_identical(
    readLines(files[[1]]),
    paste0(
      '{"names":["WT"],"notes":"Use `WT` & 70 kg.",',
      '"aliases":["`WEIG` -- Wang 2012 <abbr>.","`BW` -- many."],',
      '"models":[{"n":"Able_2020_drugone","v":"Able_2020_drugone"},{"n":"Gone_1999_x"}]}'
    )
  )
  expect_identical(readLines(files[[2]]), '{"names":["SEXF","SEXM"]}')
  expect_identical(readLines(files[[3]]), '{"names":["CYP_S2"]}')
})

test_that(".writeRegisterDetails() fails on a register it cannot write", {
  site <- withr::local_tempdir()
  reg <- .registerDetailsFixture()
  expect_error(nlmixr2lib:::.writeRegisterDetails(file.path(site, "absent"), reg), "exist")
  expect_error(
    nlmixr2lib:::.writeRegisterDetails(site, list(entries = list(), order = character())),
    "no entries to write"
  )
  expect_error(nlmixr2lib:::.writeRegisterDetails(site, reg, name = "../x"), "name")
  clash <- reg
  clash$entries$wt <- list(names = "wt")
  clash$order <- c(clash$order, "wt")
  expect_error(
    nlmixr2lib:::.writeRegisterDetails(site, clash, modeldb = .modelSearchFixtureModeldb()),
    "differ only by case: WT, wt"
  )
})

# The shipped covariate register: every entry has an anchor on the page and a
# detail file under the same name, which is how the page finds the file.
test_that("every shipped covariate has an anchor and a detail file", {
  reg <- nlmixr2lib:::.registerData("covariateRegister")
  stems <- nlmixr2lib:::.registerStems(reg)
  expect_gt(length(stems), 0L)
  md <- nlmixr2lib:::.registerAsMarkdown(reg, .registerDetailsLabels, detail = FALSE, idPrefix = "cov-")
  headings <- md[startsWith(md, "### ")]
  expect_identical(sub("^.* [{]#cov-([A-Za-z0-9_]+)[}]$", "\\1", headings), stems)
  expect_false(any(grepl("^- \\*\\*(Notes|Example models):\\*\\*", md)))
  # The page must stay well short of the full register it replaces.
  full <- nlmixr2lib:::.registerAsMarkdown(reg, .registerDetailsLabels)
  expect_lt(sum(nchar(md)), 0.6 * sum(nchar(full)))

  site <- withr::local_tempdir()
  files <- suppressMessages(nlmixr2lib:::.writeRegisterDetails(site))
  expect_identical(basename(files), paste0(stems, ".json"))
  expect_true(all(file.size(files) > 0))
})

test_that("every shipped covariate entry is the YAML file the page links on failure", {
  dir <- file.path(.sourceTreeRoot(), "data-raw", "registers", "covariates")
  .skipIfNoSourceTree(dir, "data-raw/registers/covariates")
  stems <- nlmixr2lib:::.registerStems(nlmixr2lib:::.registerData("covariateRegister"))
  expect_identical(stems[!file.exists(file.path(dir, paste0(stems, ".yaml")))], character(0))
})

test_that("register-details.js renders and loads an entry's detail", {
  script <- file.path(.sourceTreeRoot(), "pkgdown", "assets", "register-details.js")
  .skipIfNoSourceTree(script)
  node <- Sys.which("node")
  if (!nzchar(node) && !nzchar(Sys.getenv("NLMIXR2LIB_REQUIRE_SOURCE_TREE"))) {
    skip("node is not installed")
  }
  site <- withr::local_tempdir()
  suppressMessages(
    nlmixr2lib:::.writeRegisterDetails(site, .registerDetailsFixture(), modeldb = .modelSearchFixtureModeldb())
  )
  out <- suppressWarnings(system2(
    node,
    c(
      shQuote(test_path("registerDetails", "check.js")),
      shQuote(script),
      shQuote(file.path(site, "register", "covariates"))
    ),
    stdout = TRUE,
    stderr = TRUE
  ))
  expect_identical(attr(out, "status"), NULL, info = paste(out, collapse = "\n"))
  expect_identical(out[length(out)], "register-details.js: all checks passed")
})
