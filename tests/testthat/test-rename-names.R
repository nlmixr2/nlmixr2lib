# data-raw/rename-names.R renames parameters, states and covariates in model
# files. Its proof that a rewritten file is the old one with the names
# substituted is what every bulk rename rests on, so the proof itself is tested
# here with known answers: a pure rename must pass and anything else must not.

.renameTool <- function() {
  script <- file.path(.sourceTreeRoot(), "data-raw", "rename-names.R")
  .skipIfNoSourceTree(script, "data-raw/rename-names.R")
  env <- new.env()
  # The tool reads data-raw/name-tools.R by its path from the package root.
  withr::with_dir(.sourceTreeRoot(), sys.source(script, envir = env))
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
    c(
      "The volume `lvd` is lvd in prose, beside lvdx and vdose.",
      "```{r}",
      "mod <- readModelDb(\"Fixture_2020_drug\")",
      "sim$vd; ini(mod, lvd = 3) # lvd, as the paper calls it",
      "```",
      "```",
      "lvd in a block that is not R",
      "```"
    ),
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

test_that("only a token that is the name changes: never a comment, a label or a unit", {
  tool <- .renameTool()
  # `lkg` back-transforms to `kg`, which is also a unit in a label and a comment.
  pairs <- data.frame(old = c("lkg", "kg"), new = c("lkgrow", "kgrow"), stringsAsFactors = FALSE)
  code <- c(
    "paper_specific_parameters <- c(\"lkg\", \"lkg is prose\")",
    "lkg <- 1; label(\"Growth rate kg, per kg body weight (1/h/kg)\") # Table 2: kg = 2.7",
    "kg <- exp(lkg) * WT # 48 kg adult",
    "x <- list(kg = kg, other = \"kg\")"
  )
  expect_identical(
    tool$renameRCode(code, pairs),
    c(
      "paper_specific_parameters <- c(\"lkgrow\", \"lkg is prose\")",
      "lkgrow <- 1; label(\"Growth rate kg, per kg body weight (1/h/kg)\") # Table 2: kg = 2.7",
      "kgrow <- exp(lkgrow) * WT # 48 kg adult",
      "x <- list(kgrow = kgrow, other = \"kgrow\")"
    )
  )
  expect_identical(
    as.list(parse(text = tool$renameRCode(code, pairs), keep.source = FALSE)),
    as.list(tool$substituteNames(parse(text = code, keep.source = FALSE), pairs))
  )
})

test_that("an article whose R chunk does not parse is left untouched", {
  tool <- .renameTool()
  pairs <- data.frame(old = "lvd", new = "lvc", stringsAsFactors = FALSE)
  text <- paste(c("`lvd`", "```{r}", "x <- lvd +", "```", "```{r}", "y <- lvd", "```"), collapse = "\n")
  res <- tool$renameRmd(text, pairs)
  expect_identical(res$unparsed, 1L)
  expect_identical(strsplit(res$text, "\n")[[1]][c(1, 3, 6)], c("`lvc`", "x <- lvd +", "y <- lvc"))
})

test_that("inline R in an article's prose is renamed as code", {
  tool <- .renameTool()
  pairs <- data.frame(old = "total_target", new = "target_total", stringsAsFactors = FALSE)
  text <- paste(
    c(
      "The peak of total_target is `r round(max(sim$total_target), 2)` and `r nrow(sim)` rows.",
      "A span that is not R, `r max(`, is left as written."
    ),
    collapse = "\n"
  )
  expect_identical(
    strsplit(tool$renameRmd(text, pairs)$text, "\n")[[1]],
    c(
      "The peak of total_target is `r round(max(sim$target_total), 2)` and `r nrow(sim)` rows.",
      "A span that is not R, `r max(`, is left as written."
    )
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
  # Prose keeps the paper's own symbols: a description and a label are not code.
  expect_identical(model[[2]], "  description <- \"One compartment; lvd is the volume\"")
  expect_identical(model[[6]], "    lvc <- 2; label(\"Volume of distribution vd (L)\")")
  expect_identical(model[[7]], "    lvd_female <- 2.1")
  expect_identical(model[[15]], "    vc <- exp(lvc + etalvc + lvdx) * (WT / 70)^cov_wt_vc")
  expect_identical(model[[17]], "    Cc <- central / vc")
  # The model's own article follows; another model's article does not, and
  # neither do words that only contain the name.
  article <- readLines(file.path(root, "vignettes", "articles", "Fixture_2020_drug.Rmd"))
  expect_identical(article[[1]], "The volume `lvc` is lvd in prose, beside lvdx and vdose.")
  expect_identical(article[[4]], "sim$vc; ini(mod, lvc = 3) # lvd, as the paper calls it")
  expect_identical(article[[7]], "lvd in a block that is not R")
  other <- file.path(root, "vignettes", "articles", "Unrelated_2021_other.Rmd")
  expect_identical(readLines(other)[[2]], "Here lvd is this model's own volume.")
  expect_identical(basename(res$mentions), "Unrelated_2021_other.Rmd")
  expect_identical(res$skipped, character(0))
  expect_length(res$changed, 2L)
  expect_identical(res$plans$Fixture_2020_drug$related, "lvd_female")
  expect_false(res$plans$Fixture_2020_drug$linCmt)
})

test_that("a name spelled log10_ is not read as a log-prefixed name", {
  tool <- .renameTool()
  expect_identical(tool$bareName("log10_kp_octanol_water"), c(prefix = "", bare = "log10_kp_octanol_water"))
  expect_identical(tool$bareName("lvd"), c(prefix = "l", bare = "vd"))
  # `kow` is not the bare name of a rename that ends on a `log10_` spelling, so
  # it is left for its own row of the map.
  pairs <- tool$derivedPairs("lkow", "log10_kp_octanol_water", c("lkow", "kow"))
  expect_identical(pairs, data.frame(old = "lkow", new = "log10_kp_octanol_water", stringsAsFactors = FALSE))
})

test_that("a model the registry does not list yet takes its article from its own file", {
  tool <- .renameTool()
  root <- tempfile("rename-articles-")
  db <- file.path(root, "inst", "modeldb", "specificDrugs")
  dir.create(db, recursive = TRUE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  writeLines(
    c("New_2021_drug_adult <- function() {", "  vignette <- \"New_2021_drug\"", "  ini({})", "}"),
    file.path(db, "New_2021_drug_adult.R")
  )
  writeLines(c("Bare_2022_drug <- function() {", "  ini({})", "}"), file.path(db, "Bare_2022_drug.R"))
  # No registry at all: the file is the only source, and a model naming no
  # article has none.
  expect_identical(tool$modelArticles(root), c(New_2021_drug_adult = "New_2021_drug"))
  # A registry that lists another model keeps its entry and gains the new one.
  dir.create(file.path(root, "data"))
  modeldb <- data.frame(name = "Old_2019_drug", vignette = "Old_2019_drug", stringsAsFactors = FALSE)
  save(modeldb, file = file.path(root, "data", "modeldb.rda"))
  expect_identical(
    tool$modelArticles(root),
    c(Old_2019_drug = "Old_2019_drug", New_2021_drug_adult = "New_2021_drug")
  )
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
  expect_identical(readLines(article)[[4]], "sim$vc; ini(mod, lvc = 3) # lvd, as the paper calls it")
  expect_identical(readLines(article)[-c(1, 4)], before[-c(1, 4)])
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

test_that("an analysis column in an article is not taken for the parameter", {
  tool <- .renameTool()
  # `ltmax` back-transforms to `tmax`, which is also the PKNCA parameter the
  # article's own NCA asks for.
  model <- gsub("vd", "tmax", .renameFixtureModel, fixed = TRUE)
  root <- .renameFixture(model)
  article <- file.path(root, "vignettes", "articles", "Fixture_2020_drug.Rmd")
  writeLines(
    c("```{r}", "intervals <- data.frame(start = 0, end = Inf, tmax = TRUE)", "ini(mod, ltmax = 3)", "```"),
    article
  )
  one <- data.frame(model = "Fixture_2020_drug", from = "ltmax", to = "ltime_cl_max", stringsAsFactors = FALSE)
  res <- tool$renameNames(one, write = TRUE, root = root)
  expect_identical(
    readLines(article)[2:3],
    c("intervals <- data.frame(start = 0, end = Inf, tmax = TRUE)", "ini(mod, ltime_cl_max = 3)")
  )
  expect_identical(basename(res$held), "Fixture_2020_drug.Rmd")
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

test_that("a call that shares a parameter's back-transformed name is never renamed", {
  tool <- .renameTool()
  # rxode2 reads `f(depot)` by the name of the call. `logitf` back-transforms
  # to `f` in spelling only: here `f` is never a variable, so nothing follows.
  model <- c(
    "Fixture_2020_drug <- function() {",
    "  ini({",
    "    logitf <- 0",
    "  })",
    "  model({",
    "    f_oral <- expit(logitf)",
    "    d/dt(depot) <- -depot",
    "    f(depot) <- f_oral",
    "  })",
    "}"
  )
  root <- .renameFixture(model)
  file <- file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R")
  plan <- tool$planModel(file, data.frame(from = "logitf", to = "logitfdepot", stringsAsFactors = FALSE))
  expect_identical(plan$pairs$old, "logitf")
  expect_identical(plan$problems, character(0))
  expect_identical(strsplit(plan$text, "\n")[[1]][[8L]], "    f(depot) <- f_oral")
  # Where the same name is both a variable and a call, the text cannot be
  # rewritten for one and not the other, so the rename is refused.
  both <- sub("f_oral <- expit(logitf)", "f <- expit(logitf)", model, fixed = TRUE)
  both <- sub("f(depot) <- f_oral", "f(depot) <- f", both, fixed = TRUE)
  writeLines(both, file)
  plan <- tool$planModel(file, data.frame(from = "logitf", to = "logitfdepot", stringsAsFactors = FALSE))
  expect_identical(plan$problems, "also the name of a call: f")
})

test_that("a variable called c is renamed and every c() call is left alone", {
  tool <- .renameTool()
  # Viral-dynamics papers call the clearance of free virus `c`; `c()` also
  # builds the bounds in ini() and the metadata vectors.
  model <- c(
    "Fixture_2020_drug <- function() {",
    "  paper_specific_parameters <- c(\"lp\", \"lc\")",
    "  ini({",
    "    lc <- c(-3, 1, 5)",
    "    lp <- 2",
    "  })",
    "  model({",
    "    c <- exp(lc)",
    "    d/dt(virus) <- exp(lp) - c * virus",
    "  })",
    "}"
  )
  root <- .renameFixture(model)
  file <- file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R")
  plan <- tool$planModel(file, data.frame(from = "lc", to = "lkel_virus", stringsAsFactors = FALSE))
  expect_identical(plan$problems, character(0))
  expect_identical(sort(plan$pairs$old), c("c", "lc"))
  expect_identical(
    strsplit(plan$text, "\n")[[1]][c(2, 4, 8, 9)],
    c(
      "  paper_specific_parameters <- c(\"lp\", \"lkel_virus\")",
      "    lkel_virus <- c(-3, 1, 5)",
      "    kel_virus <- exp(lkel_virus)",
      "    d/dt(virus) <- exp(lp) - kel_virus * virus"
    )
  )
})

test_that("a name written in backticks is renamed", {
  tool <- .renameTool()
  pairs <- data.frame(old = c("lc", "c"), new = c("lkel_virus", "kel_virus"), stringsAsFactors = FALSE)
  expect_identical(
    tool$renameRCode("r0 <- with(sim[1, ], beta * p / (`c` * delta)); x <- c(1, 2)", pairs),
    "r0 <- with(sim[1, ], beta * p / (kel_virus * delta)); x <- c(1, 2)"
  )
  # Backticks around another name, and an empty pair of them, are left alone.
  expect_identical(tool$renameRCode("`my col` + `cc`", pairs), "`my col` + `cc`")
})

test_that("the d of d/dt() survives a rename of a variable called d", {
  tool <- .renameTool()
  # `ld` back-transforms to `d`, which is also how every derivative is written.
  model <- c(
    "Fixture_2020_drug <- function() {",
    "  description <- \"d/dt(virus) = p * infected - c * virus; d is the loss rate\"",
    "  ini({",
    "    ld <- 1",
    "  })",
    "  model({",
    "    d <- exp(ld)",
    "    d/dt(infected) <- -d * infected",
    "    d / dt(virus) <- infected - d*virus",
    "  })",
    "}"
  )
  root <- .renameFixture(model)
  file <- file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R")
  plan <- tool$planModel(file, data.frame(from = "ld", to = "ldelta", stringsAsFactors = FALSE))
  expect_identical(plan$problems, character(0))
  out <- strsplit(plan$text, "\n")[[1]]
  expect_identical(out[[2]], model[[2]])
  expect_identical(
    out[7:9],
    c(
      "    delta <- exp(ldelta)",
      "    d/dt(infected) <- -delta * infected",
      "    d / dt(virus) <- infected - delta*virus"
    )
  )
})

test_that("a name rxode2 reserves is never renamed", {
  tool <- .renameTool()
  model <- sub("lvd", "lt", .renameFixtureModel, fixed = TRUE)
  model <- gsub("\\bvd\\b", "t", model)
  root <- .renameFixture(model)
  file <- file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R")
  plan <- tool$planModel(file, data.frame(from = "lt", to = "ltime_scale", stringsAsFactors = FALSE))
  expect_identical(plan$problems, "a name rxode2 reserves: t")
})

test_that("the initial condition of a state follows a rename of the state", {
  tool <- .renameTool()
  # `state(0)` is written as a call, but its head is the state.
  model <- c(
    "Fixture_2020_drug <- function() {",
    "  ini({",
    "    lkel <- 1",
    "  })",
    "  model({",
    "    target_free(0) <- 10",
    "    d/dt(target_free) <- -exp(lkel) * target_free",
    "    f(target_free) <- 1",
    "  })",
    "}"
  )
  root <- .renameFixture(model)
  file <- file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R")
  plan <- tool$planModel(file, data.frame(from = "target_free", to = "target_unbound", stringsAsFactors = FALSE))
  expect_identical(plan$problems, character(0))
  expect_identical(
    strsplit(plan$text, "\n")[[1]][6:8],
    c(
      "    target_unbound(0) <- 10",
      "    d/dt(target_unbound) <- -exp(lkel) * target_unbound",
      "    f(target_unbound) <- 1"
    )
  )
})

test_that("a state rename leaves the covariate effect of a computed volume of that place", {
  tool <- .renameTool()
  model <- c(
    "Fixture_2020_drug <- function() {",
    "  ini({",
    "    lcl <- 1",
    "    cov_wt_v_csf <- 0.75",
    "    cov_wt_cl <- 0.75",
    "  })",
    "  model({",
    "    cl <- exp(lcl) * (WT / 70)^cov_wt_cl",
    "    v_csf <- 0.15 * (WT / 70)^cov_wt_v_csf",
    "    d/dt(csf) <- -cl / v_csf * csf",
    "  })",
    "}"
  )
  root <- .renameFixture(model)
  file <- file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R")
  state <- tool$planModel(file, data.frame(from = "csf", to = "csf_total", stringsAsFactors = FALSE))
  expect_identical(state$problems, character(0))
  expect_identical(state$pairs$old, "csf")
  # A parameter still takes its effect.
  parameter <- tool$planModel(file, data.frame(from = "lcl", to = "lcl_renal", stringsAsFactors = FALSE))
  expect_identical(sort(parameter$pairs$old), c("cl", "cov_wt_cl", "lcl"))
})

test_that("a residual error follows the output with the longer name", {
  tool <- .renameTool()
  # `addSd_Cfree_m1` could be the error of `Cfree` at level `m1` or of the
  # output `Cfree_m1`; the output that exists under the longer name owns it.
  model <- c(
    "Fixture_2020_drug <- function() {",
    "  ini({",
    "    lkel <- 1",
    "    addSd_Cfree <- 0.1",
    "    addSd_Cfree_m1 <- 0.2",
    "  })",
    "  model({",
    "    d/dt(central) <- -exp(lkel) * central",
    "    Cfree <- central",
    "    Cfree_m1 <- central / 2",
    "    Cfree ~ add(addSd_Cfree)",
    "    Cfree_m1 ~ add(addSd_Cfree_m1)",
    "  })",
    "}"
  )
  root <- .renameFixture(model)
  file <- file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R")
  rows <- data.frame(
    from = c("Cfree", "Cfree_m1"),
    to = c("Cc_unbound", "Cc_metabolite_unbound"),
    stringsAsFactors = FALSE
  )
  plan <- tool$planModel(file, rows)
  expect_identical(plan$problems, character(0))
  expect_identical(
    plan$pairs[order(plan$pairs$old), ],
    data.frame(
      old = c("Cfree", "Cfree_m1", "addSd_Cfree", "addSd_Cfree_m1"),
      new = c("Cc_unbound", "Cc_metabolite_unbound", "addSd_Cc_unbound", "addSd_Cc_metabolite_unbound"),
      stringsAsFactors = FALSE
    )[order(c("Cfree", "Cfree_m1", "addSd_Cfree", "addSd_Cfree_m1")), ],
    ignore_attr = TRUE
  )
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
  renamed <- parse(text = "f <- function() { lvc <- 2; label(\"lvd (L)\"); x <- lvc * 2 }", keep.source = FALSE)
  altered <- parse(text = "f <- function() { lvc <- 2; label(\"lvd (L)\"); x <- lvc * 3 }", keep.source = FALSE)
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

test_that("a numbered per-occasion random effect follows its parameter", {
  tool <- .renameTool()
  symbols <- c("lclg", "clg", "etalclg", "etaiov_clg_1", "etaiov_clg_2", "iov_clg", "etaiov_clg_fed", "etaiov_clgx_1")
  pairs <- tool$derivedPairs("lclg", "lcl_glucose", symbols)
  expect_identical(
    pairs[order(pairs$old), ],
    data.frame(
      old = c("clg", "etaiov_clg_1", "etaiov_clg_2", "etalclg", "iov_clg", "lclg"),
      new = c(
        "cl_glucose",
        "etaiov_cl_glucose_1",
        "etaiov_cl_glucose_2",
        "etalcl_glucose",
        "iov_cl_glucose",
        "lcl_glucose"
      ),
      stringsAsFactors = FALSE
    ),
    ignore_attr = "row.names"
  )
  # `etalcl_1` beside a parameter `lcl_1` is that parameter's own effect.
  own <- tool$derivedPairs("lcl", "lcl_total", c("lcl", "cl", "lcl_1", "etalcl", "etalcl_1"))
  expect_identical(sort(own$old), c("cl", "etalcl", "lcl"))
})

test_that("a derived spelling that belongs to a longer name of the model is left alone", {
  tool <- .renameTool()
  # The error of the output `Cc_unbound`, and an effect on `v_central`.
  residual <- tool$derivedPairs("Cc", "Cplasma", c("Cc", "Cc_unbound", "propSd_Cc", "propSd_Cc_unbound", "addSd_Cc_iv"))
  expect_identical(sort(residual$old), c("Cc", "addSd_Cc_iv", "propSd_Cc"))
  expect_identical(residual$new[residual$old == "addSd_Cc_iv"], "addSd_Cplasma_iv")
  effect <- tool$derivedPairs(
    "central",
    "plasma",
    c("central", "lv_central", "v_central", "cov_wt_v_central", "cov_wt_central")
  )
  expect_identical(sort(effect$old), c("central", "cov_wt_central"))
  expect_identical(effect$new[effect$old == "cov_wt_central"], "cov_wt_plasma")
  # A state takes no covariate effect, so one that ends in its name is left to
  # the computed variable it belongs to, which nothing declares.
  state <- tool$derivedPairs("csf", "csf_total", c("csf", "v_csf", "cov_wt_v_csf"), takesEffects = FALSE)
  expect_identical(state$old, "csf")
  # No name to derive from is no pair, not an error.
  expect_identical(nrow(tool$derivedPairs("lka", "lktr", character())), 0L)
})

test_that("a map that swaps two names swaps them in an article's prose as in its code", {
  tool <- .renameTool()
  pairs <- data.frame(old = c("lka", "lktr"), new = c("lktr", "lka"), stringsAsFactors = FALSE)
  res <- tool$renameRmd(
    paste(c("Here `lka` and `lktr`, but not `lkax` or lka.", "```{r}", "x <- lka + lktr", "```"), collapse = "\n"),
    pairs
  )
  expect_identical(
    strsplit(res$text, "\n", fixed = TRUE)[[1L]],
    c("Here `lktr` and `lka`, but not `lkax` or lka.", "```{r}", "x <- lktr + lka", "```")
  )
  expect_identical(res$unparsed, 0L)
})

test_that("empty code, a blank chunk and an empty map are left as written", {
  tool <- .renameTool()
  pairs <- data.frame(old = "lka", new = "lktr", stringsAsFactors = FALSE)
  none <- pairs[0L, ]
  expect_identical(tool$renameRText("", pairs), "")
  expect_identical(tool$renameRCode(c("", "  "), pairs), c("", "  "))
  blank <- paste(c("`lka`", "```{r}", "", "```", "```{r}", "lka", "```"), collapse = "\n")
  res <- tool$renameRmd(blank, pairs)
  expect_identical(res$unparsed, 0L)
  expect_identical(res$text, paste(c("`lktr`", "```{r}", "", "```", "```{r}", "lktr", "```"), collapse = "\n"))
  expect_identical(tool$renameRmd(blank, none), list(text = blank, unparsed = 0L))
  expect_identical(tool$renameRText("x <- lka", none), "x <- lka")
})

test_that("an analysis column in a model's test file is not taken for the parameter", {
  tool <- .renameTool()
  model <- c(
    "Fixture_2020_drug <- function() {",
    "  ini({",
    "    ltmax <- 1",
    "    lcl <- 1",
    "  })",
    "  model({",
    "    tmax <- exp(ltmax)",
    "    cl <- exp(lcl)",
    "    d/dt(central) <- -cl * central / tmax",
    "  })",
    "}"
  )
  root <- .renameFixture(model)
  test <- file.path(root, "tests", "testthat", "test-Fixture_2020_drug.R")
  writeLines(
    c("nca <- PKNCA::PKNCAdata(conc, dose, intervals = data.frame(tmax = TRUE))", "ini(mod, ltmax = 2, lcl = 3)"),
    test
  )
  map <- data.frame(
    model = "Fixture_2020_drug",
    from = c("ltmax", "lcl"),
    to = c("ltime_peak", "lcl_total"),
    stringsAsFactors = FALSE
  )
  res <- suppressMessages(tool$renameNames(map, root = root))
  expect_identical(
    readLines(test),
    c(
      "nca <- PKNCA::PKNCAdata(conc, dose, intervals = data.frame(tmax = TRUE))",
      "ini(mod, ltime_peak = 2, lcl_total = 3)"
    )
  )
  expect_identical(res$held, test)
})

test_that("a factor a model computes from an effect does not claim the effect", {
  tool <- .renameTool()
  model <- c(
    "Fixture_2020_drug <- function() {",
    "  covariateData <- list(WT = list(description = \"Body weight\", units = \"kg\"))",
    "  ini({",
    "    lcl <- 1",
    "    lv_central <- 2",
    "    cov_wt_cl <- 0.75",
    "    cov_wt_v_central <- 1",
    "  })",
    "  model({",
    "    wt_cl <- (WT / 70)^cov_wt_cl",
    "    cl <- exp(lcl) * wt_cl",
    "    v_central <- exp(lv_central) * (WT / 70)^cov_wt_v_central",
    "    d/dt(central) <- -cl / v_central * central",
    "  })",
    "}"
  )
  root <- .renameFixture(model)
  file <- file.path(root, "inst", "modeldb", "specificDrugs", "Fixture_2020_drug.R")
  # `wt_cl` is only computed, so `cov_wt_cl` is the effect on `cl` and follows.
  plan <- tool$planModel(file, data.frame(from = "lcl", to = "lcl_total", stringsAsFactors = FALSE))
  expect_identical(plan$problems, character(0))
  expect_identical(sort(plan$pairs$old), c("cl", "cov_wt_cl", "lcl"))
  expect_identical(plan$pairs$new[plan$pairs$old == "cov_wt_cl"], "cov_wt_cl_total")
  # `v_central` is a parameter (`lv_central`), so its effect does not follow
  # a rename of the state `central`.
  state <- tool$planModel(file, data.frame(from = "central", to = "plasma", stringsAsFactors = FALSE))
  expect_identical(state$problems, character(0))
  expect_identical(state$pairs$old, "central")
  expect_identical(state$related, c("lv_central", "cov_wt_v_central", "v_central"))
  text <- paste(model, collapse = "\n")
  expect_identical(
    vapply(c("lcl", "wt_cl", "v_central", "central", "WT", "absent"), tool$isOwnName, NA, text = text),
    c(lcl = TRUE, wt_cl = FALSE, v_central = FALSE, central = TRUE, WT = FALSE, absent = FALSE)
  )
})

test_that("a companion file is rewritten, left alone or refused, and analysis names are set aside", {
  tool <- .renameTool()
  pairs <- data.frame(old = c("lka", "tmax"), new = c("lktr", "time_peak"), stringsAsFactors = FALSE)
  safe <- tool$analysisSafePairs(pairs, c("tmax", "cmax"), "x <- tmax + lka")
  expect_identical(safe$pairs$old, "lka")
  expect_true(safe$held)
  none <- tool$analysisSafePairs(pairs, c("tmax", "cmax"), "x <- lka")
  expect_false(none$held)
  expect_identical(tool$analysisSafePairs(pairs[0L, ], "tmax", "tmax"), list(pairs = pairs[0L, ], held = FALSE))

  dir <- withr::local_tempdir()
  test <- file.path(dir, "test-x.R")
  writeLines("ini(mod, lka = 1)", test)
  expect_identical(tool$rewriteCompanion(test, safe$pairs, write = FALSE), "changed")
  expect_identical(readLines(test), "ini(mod, lka = 1)")
  expect_identical(tool$rewriteCompanion(test, safe$pairs, write = TRUE), "changed")
  expect_identical(readLines(test), "ini(mod, lktr = 1)")
  expect_identical(tool$rewriteCompanion(test, safe$pairs, write = TRUE), "same")
  article <- file.path(dir, "x.Rmd")
  writeLines(c("```{r}", "lka <- (", "```"), article)
  expect_identical(tool$rewriteCompanion(article, safe$pairs, write = TRUE), "unparsed")
  expect_identical(readLines(article), c("```{r}", "lka <- (", "```"))
})
