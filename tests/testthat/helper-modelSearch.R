# A four-model library for the model search index tests (test-modelSearchIndex.R):
# two models of one paper sharing an article, one model with its own article
# and one template without an article, with registers small enough to state
# every expected facet value by hand.

.modelSearchFixtureFiles <- list(
  "specificDrugs/Able_2020_drugone.R" = c(
    "Able_2020_drugone <- function() {",
    '  description <- "One-compartment model for drugone in adults"',
    '  reference <- paste("Able A, Zed Z.", "Drugone PK.", "J Test. 2020.")',
    "  covariateData <- list(",
    '    WT = list(description = "Body weight", units = "kg"),',
    '    XCOV = list(description = "A covariate no register describes")',
    "  )",
    "  compartmentData <- list(",
    '    depot = list(analyte = "drugone", specimen = "administration site"),',
    '    central = list(analyte = "drugone", specimen = "plasma"),',
    '    central_m1 = list(analyte = "metabolite one", specimen = "plasma")',
    "  )",
    '  population <- list(species = "Human", disease_state = "healthy <adults>", n_subjects = 40 / 2)',
    "  ini({",
    "    lcl <- 1",
    "  })",
    "  model({",
    "    cl <- exp(lcl)",
    "  })",
    "}"
  ),
  "specificDrugs/Able_2020_drugone_child.R" = c(
    "Able_2020_drugone_child <- function() {",
    '  description <- "One-compartment model for drugone in children"',
    '  reference <- "Able A, Zed Z. Drugone PK. J Test. 2020."',
    '  covariateData <- list(WT = list(description = "Body weight"))',
    '  compartmentData <- list(central = list(analyte = "drugone", specimen = "plasma"))',
    '  population <- list(species = "human", disease_state = "children")',
    "  ini({",
    "    lcl <- 1",
    "  })",
    "}"
  ),
  "specificDrugs/Baker_2021_drugtwo.R" = c(
    "Baker_2021_drugtwo <- function() {",
    '  description <- "Saturable-elimination model for drugtwo"',
    '  reference <- "Baker B. Drugtwo PK. J Test. 2021."',
    '  compartmentData <- list(central = list(analyte = "drugtwo", specimen = "whole blood"))',
    '  population <- list(species = "Rat (Sprague-Dawley, male)", disease_state = "none")',
    "  ini({",
    "    lvmax <- 1",
    "  })",
    "}"
  ),
  "PK_test.R" = c(
    "PK_test <- function() {",
    '  description <- "A template"',
    '  reference <- ""',
    "  ini({",
    "    lcl <- 1",
    "  })",
    "}"
  )
)

.modelSearchFixtureModeldb <- function() {
  data.frame(
    name = c("PK_test", "Baker_2021_drugtwo", "Able_2020_drugone_child", "Able_2020_drugone"),
    description = c(
      "A template",
      "Saturable-elimination model for drugtwo",
      "One-compartment model for drugone in children",
      "One-compartment model for drugone in adults"
    ),
    parameters = c("cl,vc", "vmax,km,vc,kfn", "cl,vc,cl_child", "ka,cl,vc,f(depot)"),
    DV = c("Cc", "Cc", "Cc", "Cc,Cc_m1"),
    vignette = c(NA, "Baker_2021_drugtwo", "Able_2020_drugone", "Able_2020_drugone"),
    label = c("PK test", "Drugtwo (Baker 2021)", "Drugone child (Able 2020)", "Drugone (Able 2020)"),
    category = c("other", "specificDrugs", "specificDrugs", "specificDrugs"),
    filename = c(
      "PK_test.R",
      "specificDrugs/Baker_2021_drugtwo.R",
      "specificDrugs/Able_2020_drugone_child.R",
      "specificDrugs/Able_2020_drugone.R"
    ),
    stringsAsFactors = FALSE
  )
}

.modelSearchFixtureRegisters <- function() {
  list(
    cov = list(
      entries = list(
        WT = list(
          names = "WT",
          gloss = "canonical for body weight",
          section = "Demographics",
          source_aliases = list(list(alias = "WEIG"), list(alias = "WT"))
        )
      )
    ),
    par = list(
      entries = list(
        lcl = list(names = "lcl", gloss = "canonical log-transformed clearance", section = "PK"),
        vmax = list(names = c("vmax", "km"), name_notes = list(vmax = "maximum elimination rate"), gloss = "MM family"),
        lkfn = list(
          names = c("lkfn", "lksf"),
          name_notes = list(lkfn = "formation rate of the metabolite"),
          gloss = "canonical metabolite-kinetics family"
        )
      )
    ),
    cmt = list(entries = list(central = list(names = "central", role = "Central compartment.", section = "Core"))),
    lvl = list(
      entries = list(
        child = list(names = c("child", "adult"), gloss = "age-band stratum levels"),
        adult = list(names = c("child", "adult"), gloss = "age-band stratum levels")
      )
    ),
    met = list(entries = list(m1 = list(names = "m1", gloss = "canonical first metabolite suffix")))
  )
}

# Write the fixture library under `dir` as a package source tree: the model
# files in inst/modeldb and an article per `vignette` in vignettes/articles.
.modelSearchFixtureTree <- function(dir) {
  for (f in names(.modelSearchFixtureFiles)) {
    path <- file.path(dir, "inst", "modeldb", f)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    writeLines(.modelSearchFixtureFiles[[f]], path)
  }
  articles <- file.path(dir, "vignettes", "articles")
  dir.create(articles, recursive = TRUE)
  file.create(file.path(articles, c("Able_2020_drugone.Rmd", "Baker_2021_drugtwo.Rmd", "model-search.Rmd")))
  invisible(dir)
}
