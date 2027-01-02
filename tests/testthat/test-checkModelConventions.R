# Model fixtures below use the canonical rxode2/nlmixr2 DSL inside ini() and
# model() blocks, which relies on idioms that lintr flags as style warnings:
#   - ini() uses `param <- value; label("...")` on one line (semicolon_linter)
#   - model() uses `d/dt(cmt)` without spaces around `/` (infix_spaces_linter)
# Both are intentional — do not rewrite them.
# nolint start: semicolon_linter, infix_spaces_linter

test_that("checkModelConventions returns a data.frame with the expected columns", {
  res <- suppressWarnings(checkModelConventions("PK_1cmt", verbose = FALSE))
  expect_s3_class(res, "data.frame")
  expect_named(
    res,
    c("model", "category", "severity", "name", "message", "suggestion"),
    ignore.order = TRUE
  )
  expect_true(all(res$severity %in% c("error", "warning", "info")))
})

test_that("conventional parameter names produce no naming issues", {
  good <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    compartmentData <- list(
      depot = list(analyte = "drug", units = "mg", specimen = "administration site", verified = TRUE),
      central = list(analyte = "drug", units = "mg", specimen = "plasma", verified = TRUE)
    )
    ini({
      lka <- 0.1; label("Absorption rate (ka, 1/day)")
      lcl <- 1;   label("Clearance (CL, L/day)")
      lvc <- 1;   label("Central volume (Vc, L)")
      etalcl ~ 0.09
      etalvc ~ 0.09
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      ka <- exp(lka)
      cl <- exp(lcl + etalcl)
      vc <- exp(lvc + etalvc)
      kel <- cl / vc
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - kel * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(good, verbose = FALSE))
  naming <- res[res$category == "parameter_naming", ]
  expect_equal(nrow(naming), 0)
})

# A Hill coefficient sits in ini() on the scale its paper estimated it on
# (maintainers' ruling 2026-12-01): bare `hill` by default, `lhill` only for a
# log-scale estimate. Neither form may draw a naming issue, so a register edit
# that typed `hill` as bare-pk ("should be log-transformed") would fail here.
test_that("a Hill coefficient is accepted bare or log-transformed, with IIV", {
  bareHill <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "h", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("Clearance (CL, L/h)")
      lvc <- 1; label("Central volume (Vc, L)")
      lec50 <- 0; label("Concentration at half-maximal effect (EC50, mg/L)")
      hill <- 2.1; label("Hill coefficient (unitless)")
      etahill ~ 0.09
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      ec50 <- exp(lec50)
      hill_i <- hill * exp(etahill)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      eff <- Cc^hill_i / (ec50^hill_i + Cc^hill_i)
      Cc ~ prop(propSd)
    })
  }
  logHill <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "h", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("Clearance (CL, L/h)")
      lvc <- 1; label("Central volume (Vc, L)")
      lec50 <- 0; label("Concentration at half-maximal effect (EC50, mg/L)")
      lhill <- 0.74; label("Hill coefficient (log scale, unitless)")
      etalhill ~ 0.09
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      ec50 <- exp(lec50)
      hill <- exp(lhill + etalhill)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      eff <- Cc^hill / (ec50^hill + Cc^hill)
      Cc ~ prop(propSd)
    })
  }
  for (fn in list(bareHill, logHill)) {
    res <- suppressWarnings(checkModelConventions(fn, verbose = FALSE))
    expect_equal(nrow(res[res$category == "parameter_naming", ]), 0)
    expect_false(any(grepl("hill", res$name) & grepl("log-transformed", res$message)))
  }
})

test_that("etacl on lcl is flagged with etalcl suggestion", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lka <- 0.1; label("a (1/day)")
      lcl <- 1;   label("b (L/day)")
      lvc <- 1;   label("c (L)")
      etacl ~ 0.09
      propSd <- 0.1; label("d")
    })
    model({
      ka <- exp(lka)
      cl <- exp(lcl + etacl)
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - kel * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  naming <- res[res$category == "parameter_naming" & res$name == "etacl", ]
  expect_equal(nrow(naming), 1)
  expect_match(naming$message, "etalcl")
})

test_that("deprecated residual error names are flagged", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lka <- 0.1; label("a")
      lcl <- 1;   label("b")
      lvc <- 1;   label("c")
      prop.err <- 0.1; label("d")
      add.err <- 0.01; label("e")
    })
    model({
      ka <- exp(lka)
      cl <- exp(lcl)
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - kel * central
      Cc <- central / vc
      Cc ~ add(add.err) + prop(prop.err)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  dep <- res[res$category == "deprecated_names", ]
  expect_true("prop.err" %in% dep$name)
  expect_true("add.err" %in% dep$name)
})

test_that("missing units$concentration is flagged as an error when residual error exists", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg")
    ini({
      lka <- 0.1; label("a")
      lcl <- 1;   label("b")
      lvc <- 1;   label("c")
      propSd <- 0.1; label("d")
    })
    model({
      ka <- exp(lka)
      cl <- exp(lcl)
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - kel * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  u <- res[res$category == "units" & res$name == "concentration", ]
  expect_equal(nrow(u), 1)
  expect_equal(u$severity, "error")
})

test_that("a covariate used but not in covariateData is an error", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("a")
      lvc <- 1; label("b")
      propSd <- 0.1; label("d")
    })
    model({
      cl <- exp(lcl) * (WT / 70)^0.75
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(central) <- -kel * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  cov <- res[res$category == "covariates" & res$name == "WT", ]
  expect_true(any(cov$severity == "error"))
})

test_that("a template that reads a symbol it never defines is an error, even when depends lists it", {
  # `ic50` where the template estimates `ec50`: the defect that `depends` hid
  # in indirect_1cpt_stim_kin until the template check existed.
  tmpl <- function() {
    description <- "A"
    reference <- "nlmixr2lib template"
    depends <- c("ic50")
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lvc <- 1; label("b")
      lkel <- 0; label("c")
      lec50 <- 0; label("e")
      propSd <- 0.1; label("d")
    })
    model({
      vc <- exp(lvc)
      kel <- exp(lkel)
      ec50 <- exp(lec50)
      d/dt(central) <- -kel * central
      Cc <- central / vc
      effect <- Cc / (Cc + ic50)
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(tmpl, verbose = FALSE))
  hit <- res[res$category == "template_symbols", ]
  expect_identical(hit$name, "ic50")
  expect_identical(hit$severity, "error")
  expect_identical(
    hit$message,
    "Template reads 'ic50', which it never defines: it is not assigned in model(), not a state and not an ini() parameter."
  )

  # The same model with a literature reference: there `depends` names an input
  # an upstream model supplies, and the template check does not apply.
  lit <- function() {
    description <- "A"
    reference <- "R"
    depends <- c("ic50")
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lvc <- 1; label("b")
      lkel <- 0; label("c")
      lec50 <- 0; label("e")
      propSd <- 0.1; label("d")
    })
    model({
      vc <- exp(lvc)
      kel <- exp(lkel)
      ec50 <- exp(lec50)
      d/dt(central) <- -kel * central
      Cc <- central / vc
      effect <- Cc / (Cc + ic50)
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(lit, verbose = FALSE))
  expect_identical(nrow(res[res$category == "template_symbols", ]), 0L)

  res <- suppressWarnings(checkModelConventions("indirect_1cpt_stim_kin", verbose = FALSE))
  expect_identical(nrow(res[res$category == "template_symbols", ]), 0L)
})

test_that("no template in the library reads a symbol it never defines", {
  # Every template, found by its reference line rather than listed by hand,
  # so a template added later is checked too. The registry does not record
  # references, and parsing all of it would take minutes, so the files are
  # scanned as text and only the templates are parsed.
  skip_on_cran()
  ln <- .modelLines()
  templates <- unique(ln$model[grepl('^\\s*reference\\s*<-\\s*"nlmixr2lib template"', ln$text)])
  # A template whose reference line is written another way (single quotes,
  # `=`, a line break) would fail the pattern and drop out of the loop below
  # unnoticed, so every file that names the reference must have matched it.
  mentions <- unique(ln$model[grepl("nlmixr2lib template", ln$text, fixed = TRUE)])
  expect_identical(setdiff(mentions, templates), character(0))
  # Update this count when a template is added or removed.
  expect_identical(length(templates), 44L)
  for (nm in templates) {
    ui <- suppressMessages(rxode2::as.rxUi(readModelDb(nm)))
    meta <- as.list(ui$meta)
    expect_identical(meta$reference, "nlmixr2lib template", label = paste(nm, "reference"))
    undeclared <- .checkTemplateUndeclaredSymbols(ui, NULL, nm)$name
    expect_identical(undeclared, character(0), label = paste(nm, "undeclared symbols"))
    # The check ignores `depends` for a template, so one declared there would
    # be dead metadata that reads as if it supplied a symbol.
    expect_null(meta$depends, label = paste(nm, "depends"))
  }
})

test_that("an ini() random-effect nesting column counts as a used covariate", {
  # `eta ~ var | OCC` reads OCC from the data without naming it in model(),
  # so ui$covariates omits it; it must still satisfy covariateData.
  iov <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    covariateData <- list(
      OCC = list(description = "occasion", units = "(count)", type = "categorical")
    )
    ini({
      lcl <- 1; label("a")
      lvc <- 1; label("b")
      etalcl ~ 0.1
      etaiov_lcl ~ 0.05 | OCC
      propSd <- 0.1; label("d")
    })
    model({
      cl <- exp(lcl + etalcl + etaiov_lcl)
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(central) <- -kel * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(iov, verbose = FALSE))
  expect_equal(nrow(res[res$category == "covariates" & res$name == "OCC", ]), 0L)
  # Residual rows carry the endpoint in `condition`; only eta rows are read.
  expect_equal(.etaNestingColumns(rxode2::rxode2(iov)), "OCC")

  # Without covariateData the nesting column is an undeclared covariate.
  undeclared <- iov
  body(undeclared)[[5]] <- NULL
  res2 <- suppressWarnings(checkModelConventions(undeclared, verbose = FALSE))
  expect_true(any(res2$category == "covariates" & res2$name == "OCC" & res2$severity == "error"))
})

test_that("DV read by an ll() likelihood is not treated as a covariate", {
  # A custom likelihood must read the observation, so rxode2 lists DV among
  # ui$covariates; it is a reserved data item, not a covariate.
  clean <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("a")
      lvc <- 1; label("b")
      propSd <- 0.1; label("d")
      logitp <- 0; label("e")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(central) <- -kel * central
      Cc <- central / vc
      p <- expit(logitp)
      Cc ~ prop(propSd)
      ll(resp) ~ DV * log(p) + (1 - DV) * log(1 - p)
    })
  }
  res <- suppressWarnings(checkModelConventions(clean, verbose = FALSE))
  expect_equal(nrow(res[res$name == "DV", ]), 0L)
  expect_equal(
    nrow(res[res$category == "file_metadata" & grepl("covariateData", res$message), ]),
    0L
  )

  # The exemption is for DV only: a real covariate in the same model still errors.
  with_wt <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("a")
      lvc <- 1; label("b")
      propSd <- 0.1; label("d")
      logitp <- 0; label("e")
    })
    model({
      cl <- exp(lcl) * (WT / 70)^0.75
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(central) <- -kel * central
      Cc <- central / vc
      p <- expit(logitp)
      Cc ~ prop(propSd)
      ll(resp) ~ DV * log(p) + (1 - DV) * log(1 - p)
    })
  }
  res_wt <- suppressWarnings(checkModelConventions(with_wt, verbose = FALSE))
  expect_equal(nrow(res_wt[res_wt$name == "DV", ]), 0L)
  wt_rows <- res_wt[res_wt$name == "WT", ]
  expect_equal(nrow(wt_rows), 1L)
  expect_equal(wt_rows$category, "covariates")
  expect_equal(wt_rows$severity, "error")
  expect_equal(
    wt_rows$message,
    "Covariate 'WT' is used in model() but has no entry in covariateData."
  )
})

test_that("a covariate alias without declared source_name produces a warning", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    covariateData <- list(
      ADA = list(description = "Anti-drug antibody", units = "(binary)", type = "binary")
    )
    ini({
      lcl <- 1; label("a")
      lvc <- 1; label("b")
      cov_ada_cl <- 0.5; label("c")
      propSd <- 0.1; label("d")
    })
    model({
      cl <- exp(lcl) * exp(cov_ada_cl * ADA)
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(central) <- -kel * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  cov <- res[res$category == "covariates" & res$name == "ADA" & grepl("alias", res$message), ]
  expect_equal(nrow(cov), 1)
  expect_equal(cov$severity, "warning")
})

test_that("declared alias via source_name produces no alias warning", {
  good <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    covariateData <- list(
      ADA_POS = list(description = "ADA-positive", units = "(binary)", type = "binary", source_name = "ADA")
    )
    ini({
      lcl <- 1; label("a")
      lvc <- 1; label("b")
      cov_ada_cl <- 0.5; label("c")
      propSd <- 0.1; label("d")
    })
    model({
      cl <- exp(lcl) * exp(cov_ada_cl * ADA_POS)
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(central) <- -kel * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(good, verbose = FALSE))
  cov <- res[res$category == "covariates", ]
  expect_equal(nrow(cov), 0)
})

test_that("non-canonical compartment is flagged as a warning", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lka <- 0.1; label("a")
      lcl <- 1; label("b")
      lvc <- 1; label("c")
      propSd <- 0.1; label("d")
    })
    model({
      ka <- exp(lka)
      cl <- exp(lcl)
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(absorption) <- -ka * absorption
      d/dt(central) <- ka * absorption - kel * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  cmt <- res[res$category == "compartments" & res$name == "absorption", ]
  expect_equal(nrow(cmt), 1)
  expect_equal(cmt$severity, "warning")
})

test_that("warning is emitted when issues exist and suppressed when clean", {
  good <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lka <- 0.1; label("a (1/day)")
      lcl <- 1; label("b (L/day)")
      lvc <- 1; label("c (L)")
      propSd <- 0.1; label("d (fraction)")
    })
    model({
      ka <- exp(lka)
      cl <- exp(lcl)
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - kel * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  # Asserted on the naming categories rather than "no warning at all": when
  # several fixtures in this file share identical model equations, rxode2 can
  # return a cached ui whose $meta predates the fixture's metadata block, so a
  # metadata-driven check (compartmentData) intermittently fires here. That is
  # a test-harness artifact of reusing equations across fixtures -- models read
  # from a file resolve their metadata correctly -- and it is orthogonal to
  # what this test is about.
  namingIssues <- suppressWarnings(checkModelConventions(good, verbose = FALSE))
  namingIssues <- namingIssues[
    namingIssues$severity %in%
      c("error", "warning") &
      namingIssues$category %in%
        c(
          "parameter_names",
          "parameter_labels",
          "parameter_units",
          "deprecated_names",
          "fixed_label_disagreement",
          "compartments",
          "observation",
          "units",
          "covariates"
        ),
    ,
    drop = FALSE
  ]
  expect_equal(nrow(namingIssues), 0L)

  bad <- function() {
    ini({
      lcl <- 1
      propSd <- 0.1
    })
    model({
      cl <- exp(lcl)
      d/dt(central) <- -cl * central
      Cc <- central
      Cc ~ prop(propSd)
    })
  }
  expect_warning(
    checkModelConventions(bad, verbose = FALSE),
    "convention issue"
  )
})

# The whole-database sweep this block used to do now lives in
# test-modeldb-conventions-01.R .. -08.R, which cover the same models split
# across files so testthat's workers can share them. Running all 2912 models
# in this one block put the entire suite behind a single ~1100s serial call.
# What is left here is the no-argument wrapper's own job -- walk every name in
# the database and stack the per-model results -- with the per-model check
# stubbed, so the iteration is tested without rebuilding the library.
test_that("iterating with no argument returns stacked data.frame with model column", {
  .conventionStubAcc$seen <- character(0)
  testthat::local_mocked_bindings(
    .checkOneModel = .conventionStubCheckOneModel,
    .package = "nlmixr2lib"
  )

  res <- suppressWarnings(checkModelConventions(verbose = FALSE))
  expect_s3_class(res, "data.frame")
  expect_true("model" %in% names(res))
  expect_gt(length(unique(res$model)), 1)
  # every model in the database was visited, not just the first
  expect_setequal(
    .conventionStubAcc$seen,
    get0("modeldb", envir = asNamespace("nlmixr2lib"))$name
  )
})

test_that("the canonical covariates carry the ratified names and source aliases", {
  canon <- nlmixr2lib:::.loadCanonicalCovariates()
  expect_true(length(canon) > 30)
  expect_true(all(
    c(
      "WT",
      "SEXF",
      "ADA_POS",
      "RACE_BLACK",
      "RACE_BLACK_OTH",
      "CREAT",
      "ALB",
      "CRP",
      "CRCL",
      "EOS",
      "PRIOR_GAST",
      "ADA_TITER"
    ) %in%
      names(canon)
  ))
  expect_true("SEXM" %in% canon$SEXF$aliases)
  expect_true("ADA" %in% canon$ADA_POS$aliases)
  expect_true("BLACK_OTH" %in% canon$RACE_BLACK_OTH$aliases)
  # ALB picked up the BALB (baseline-albumin) alias via Zhou 2021 belimumab.
  expect_true("BALB" %in% canon$ALB$aliases)
  # 2026-04-20 mergers: hsCRP + BLCRP + standard-CRP -> CRP; eGFR + CRCL_BSA -> CRCL;
  # ADA_TITRE + ADA_TITER -> ADA_TITER. BEOS renamed to EOS; GAST renamed to PRIOR_GAST.
  expect_false("hsCRP" %in% names(canon))
  expect_false("BLCRP" %in% names(canon))
  expect_false("eGFR" %in% names(canon))
  expect_false("CRCL_BSA" %in% names(canon))
  expect_false("BEOS" %in% names(canon))
  expect_false("GAST" %in% names(canon))
  expect_false("ADA_TITRE" %in% names(canon))
  expect_true(all(c("hsCRP", "CRPHS", "BLCRP") %in% canon$CRP$aliases))
  expect_true(all(c("eGFR", "CRCL_BSA") %in% canon$CRCL$aliases))
  expect_true("BEOS" %in% canon$EOS$aliases)
  expect_true("GAST" %in% canon$PRIOR_GAST$aliases)
  expect_true(all(c("ADA_TITRE", "ADAT") %in% canon$ADA_TITER$aliases))
  # Scope field is populated for every registered entry.
  expect_equal(canon$WT$scope, "general")
  expect_equal(canon$CRP$scope, "general")
  expect_equal(canon$CRCL$scope, "general")
  expect_equal(canon$EOS$scope, "general")
  expect_equal(canon$PRIOR_GAST$scope, "general")
  expect_equal(canon$ADA_TITER$scope, "general")
  expect_equal(canon$FORM_SAR_DP2$scope, "specific")
  expect_equal(canon$TUMTP_HODGKIN_CLASSICAL$scope, "specific")
  expect_equal(canon$OOC1$scope, "specific")
  expect_equal(canon$CONMED_EOX$scope, "specific")
  expect_equal(canon$DOSE_70MG$scope, "specific")
  expect_true("Xu_2019_sarilumab" %in% canon$FORM_SAR_DP2$example_models)
  expect_true("Cirincione_2017_exenatide" %in% canon$STUDY1$example_models)
})

# An alias claimed by two canonicals belongs to whichever entry the register is
# read LAST, and 284 covariate spellings are claimed more than once. The order
# is computed from the entries -- category by size, then the readable form --
# so the answer is deterministic, but it is deterministic rather than decided:
# which canonical OWNS a contested spelling is still an open question about the
# register, and these three are pinned because they are the ones a model has
# actually been resolved through.
test_that("covariate alias map resolves last-writes-win over the register order", {
  map <- nlmixr2lib:::.nlmixr2libCovariateAliasMap()
  expect_equal(map[["BLACK_OTH"]], "RACE_BLACK_OTH")
  expect_equal(map[["SEXM"]], "SEXF")
  expect_equal(map[["ADA"]], "ADA_POS")
})

test_that("a scope-general canonical covariate produces no scope warning in any model", {
  good <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    covariateData <- list(
      CRP = list(description = "C-reactive protein", units = "mg/L", type = "continuous")
    )
    ini({
      lcl <- 1; label("a")
      lvc <- 1; label("b")
      cov_crp_cl <- 0.05; label("c")
      propSd <- 0.1; label("d")
    })
    model({
      cl <- exp(lcl) * (CRP / 5)^cov_crp_cl
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(central) <- -kel * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(good, verbose = FALSE))
  scoped <- res[
    res$category == "covariates" &
      grepl("scoped 'specific'", res$message),
  ]
  expect_equal(nrow(scoped), 0)
})

test_that("a scope-specific canonical covariate in an unapproved model raises a warning", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    covariateData <- list(
      FORM_DP2 = list(description = "Drug-product 2 indicator", units = "(binary)", type = "binary")
    )
    ini({
      lcl <- 1; label("a")
      lvc <- 1; label("b")
      cov_dp2_cl <- 1.3; label("c")
      propSd <- 0.1; label("d")
    })
    model({
      cl <- exp(lcl) * cov_dp2_cl^FORM_DP2
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(central) <- -kel * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  scoped <- res[res$category == "covariates" & res$name == "FORM_DP2" & grepl("scoped 'specific'", res$message), ]
  expect_equal(nrow(scoped), 1)
  expect_equal(scoped$severity, "warning")
  expect_match(scoped$message, "Xu_2019_sarilumab")
})

test_that("a scope-specific canonical covariate in its listed model produces no scope warning", {
  # Xu_2019_sarilumab is in FORM_DP2's example_models list and uses FORM_DP2.
  res <- suppressWarnings(
    checkModelConventions("Xu_2019_sarilumab", verbose = FALSE)
  )
  scoped <- res[res$category == "covariates" & res$name == "FORM_DP2" & grepl("scoped 'specific'", res$message), ]
  expect_equal(nrow(scoped), 0)
})

test_that("an rxUi object is accepted directly", {
  good <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lka <- 0.1; label("a (1/day)")
      lcl <- 1; label("b (L/day)")
      lvc <- 1; label("c (L)")
      propSd <- 0.1; label("d")
    })
    model({
      ka <- exp(lka)
      cl <- exp(lcl)
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - kel * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  ui <- nlmixr2est::nlmixr(good)
  res <- suppressWarnings(checkModelConventions(ui, verbose = FALSE))
  expect_s3_class(res, "data.frame")
})

test_that("metabolite-suffixed parameters and compartments are accepted", {
  good <- function() {
    description <- "ADC parent + MMAE payload"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
    ini({
      lcl <- 1;       label("Parent CL (L/day)")
      lvc <- 1;       label("Parent Vc (L)")
      lcl_mmae <- 1;  label("MMAE CL (L/day)")
      lvc_mmae <- 1;  label("MMAE Vc (L)")
      etalcl ~ 0.09
      propSd <- 0.1;          label("Parent prop residual (fraction)")
      propSd_mmae <- 0.1;     label("MMAE prop residual (fraction)")
    })
    model({
      cl <- exp(lcl + etalcl)
      vc <- exp(lvc)
      cl_mmae <- exp(lcl_mmae)
      vc_mmae <- exp(lvc_mmae)
      d/dt(central) <- -cl / vc * central
      d/dt(central_mmae) <- cl / vc * central - cl_mmae / vc_mmae * central_mmae
      Cc <- central / vc
      Cc_mmae <- central_mmae / vc_mmae
      Cc ~ prop(propSd)
      Cc_mmae ~ prop(propSd_mmae)
    })
  }
  res <- suppressWarnings(checkModelConventions(good, verbose = FALSE))
  naming <- res[res$category == "parameter_naming", ]
  cmts <- res[res$category == "compartments", ]
  obs <- res[res$category == "observation", ]
  expect_equal(nrow(naming), 0)
  expect_equal(nrow(cmts), 0)
  expect_equal(nrow(obs), 0)
})

test_that("DAR-numbered compartments are accepted", {
  good <- function() {
    description <- "DAR-mechanistic ADC"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
    ini({
      lcl <- 1; label("CL (L/day)")
      lvc <- 1; label("Vc (L)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      d/dt(dar0_central) <- -cl / vc * dar0_central
      d/dt(dar1_central) <- -cl / vc * dar1_central
      Cc <- (dar0_central + dar1_central) / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(good, verbose = FALSE))
  cmts <- res[res$category == "compartments", ]
  expect_equal(nrow(cmts), 0)
})

test_that("numbered precursor/lat chains are accepted", {
  good <- function() {
    description <- "Precursor maturation chain"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
    ini({
      lcl <- 1; label("CL (L/day)")
      lvc <- 1; label("Vc (L)")
      lkmat <- log(0.1); label("Maturation rate (1/day)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      kmat <- exp(lkmat)
      d/dt(central) <- -cl / vc * central - kmat * central
      d/dt(precursor1) <- kmat * central - kmat * precursor1
      d/dt(precursor2) <- kmat * precursor1 - kmat * precursor2
      d/dt(precursor3) <- kmat * precursor2 - kmat * precursor3
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(good, verbose = FALSE))
  cmts <- res[res$category == "compartments", ]
  expect_equal(nrow(cmts), 0)
})

test_that("every blessed chain prefix accepts numbered members and the register documents the same regex", {
  # `compartmentRegex` is the ONLY thing that clears the "Compartment 'x1' is
  # not a canonical name" warning for a numbered chain -- a data-raw/registers/compartments/
  # entry alone does nothing. Ratifying a chain canonical is therefore two edits
  # (the regex in R, the documentation in the register) and they silently drift.
  # This test enumerates the prefixes out of the regex itself, so a newly
  # blessed prefix is covered the moment it is added, and it pins the R constant
  # to the string the register advertises.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  # Take everything between the leading `^(` and the `)` that closes the prefix
  # alternation, so an optional trailing qualifier group -- currently
  # `(_slow|_fast)?` -- does not leak into the prefix list. Anchoring on
  # `)[0-9]+$` instead silently produced garbage prefixes the day the
  # qualifier was added, and every assertion below then failed on the junk
  # rather than on the thing it was written to check.
  prefixes <- strsplit(
    sub("\\).*$", "", sub("^\\^\\(", "", conv$compartmentRegex)),
    "|",
    fixed = TRUE
  )[[1]]
  expect_true(length(prefixes) >= 9L)
  expect_true(all(grepl("^[a-z_]+$", prefixes)))
  # Every ratified chain prefix accepts its numbered members ...
  for (p in prefixes) {
    expect_true(nlmixr2lib:::.matchesCompartment(paste0(p, "1"), conv), info = p)
    expect_true(nlmixr2lib:::.matchesCompartment(paste0(p, "12"), conv), info = p)
  }
  # ... and an unblessed stem is still rejected, so the check can go red.
  expect_false(nlmixr2lib:::.matchesCompartment("necrotic1", conv))
  expect_false(nlmixr2lib:::.matchesCompartment("granuloma3", conv))

  # The optional dual-rate qualifier is part of the contract too: it was
  # added by one branch while another dropped two prefixes, and only the
  # enumeration above caught the loss. Pin both directions.
  expect_true(nlmixr2lib:::.matchesCompartment("effect_slow1", conv))
  expect_true(nlmixr2lib:::.matchesCompartment("effect_fast12", conv))
  expect_true(nlmixr2lib:::.matchesCompartment("transit_slow3", conv))
  expect_false(nlmixr2lib:::.matchesCompartment("effect_medium1", conv))
  expect_false(nlmixr2lib:::.matchesCompartment("effect_slow", conv))

  # The register's documented regex must be byte-identical to the R constant.
  md <- nlmixr2lib:::.registerData("compartmentRegister")$preamble
  bullet <- grep("^- `compartmentRegex = ", md, value = TRUE)
  expect_length(bullet, 1L)
  documented <- sub("^- `compartmentRegex = \"(.*?)\"`.*$", "\\1", bullet, perl = TRUE)
  expect_equal(documented, conv$compartmentRegex)
  # Each prefix is also named in that bullet's prose, so the reader-facing
  # description cannot fall behind the pattern.
  for (p in prefixes) {
    expect_true(grepl(paste0("`", p, "1`"), bullet, fixed = TRUE), info = p)
  }
})

test_that("vessel-branching generation pools are accepted and bounded", {
  # `<organ>_vas_gen<n>` / `<organ>_ec_gen<n>` index the generations of a
  # bifurcating vascular tree (Glass 2022 branched model). The `gen` token
  # and one of the two pool suffixes are both required, so a bare numbered
  # organ pool still fails.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  expect_true(nlmixr2lib:::.matchesCompartment("lung_vas_gen1", conv))
  expect_true(nlmixr2lib:::.matchesCompartment("liver_ec_gen32", conv))
  expect_true(nlmixr2lib:::.matchesCompartment("small_intestine_vas_gen7", conv))
  expect_false(nlmixr2lib:::.matchesCompartment("lung_vas1", conv))
  expect_false(nlmixr2lib:::.matchesCompartment("lung_ec1", conv))
  expect_false(nlmixr2lib:::.matchesCompartment("lung_gen1", conv))
  expect_false(nlmixr2lib:::.matchesCompartment("lung_vas_gen", conv))
  # The single-pool `ec` suffix composes with a bare organ like `vas` does.
  expect_true(nlmixr2lib:::.matchesCompartment("lung_ec", conv))

  md <- nlmixr2lib:::.registerData("compartmentRegister")$preamble
  bullet <- grep("^- `vascularGenerationRegex = ", md, value = TRUE)
  expect_length(bullet, 1L)
  documented <- sub(
    "^- `vascularGenerationRegex = \"(.*?)\"`.*$",
    "\\1",
    bullet,
    perl = TRUE
  )
  expect_equal(documented, conv$vascularGenerationRegex)
})

test_that("the caseum<n> TB granuloma chain is accepted", {
  # Ratified 2026-08-24 with Karakitsios_2025_bedaquiline_mouse_pbpk.R; before
  # ratification the mouse and human models needed the
  # `paper_specific_compartments` escape hatch for these six states.
  good <- function() {
    description <- "Caseous-granuloma catenary chain"
    reference <- "R"
    units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
    ini({
      lcl <- 1; label("CL (L/h)")
      lvc <- 1; label("Vc (L)")
      lkcas <- log(0.01); label("Caseum diffusion rate (1/h)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      kcas <- exp(lkcas)
      d/dt(central) <- -cl / vc * central
      d/dt(lesion) <- kcas * (central / vc - lesion)
      d/dt(caseum1) <- kcas * (lesion - caseum1) - kcas * caseum1 + kcas * caseum2
      d/dt(caseum2) <- kcas * caseum1 - kcas * caseum2
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(good, verbose = FALSE))
  cmts <- res[res$category == "compartments", ]
  expect_equal(nrow(cmts), 0)
})

test_that("proper-lumped states and a second organ deep pool are canonical", {
  # Pan_2019_fentanyl_lumped_a / _b carry lumped<n> aggregate states, and
  # Pan_2019_fentanyl_pbpk a three-compartment gut (gut, gut_deep, gut_deep2).
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  expect_true(nlmixr2lib:::.matchesCompartment("lumped", conv))
  expect_true(nlmixr2lib:::.matchesCompartment("lumped1", conv))
  expect_true(nlmixr2lib:::.matchesCompartment("lumped3", conv))
  expect_true(nlmixr2lib:::.matchesCompartment("gut_deep2", conv))
  expect_true(nlmixr2lib:::.matchesCompartment("liver_deep2", conv))
  expect_false(nlmixr2lib:::.matchesCompartment("lumpedx", conv))
  expect_false(nlmixr2lib:::.matchesCompartment("gut_deep3", conv))
})

test_that("shared-exponent covariate effects (cov_<cov>_<param1>_<param2>) are accepted", {
  good <- function() {
    description <- "Shared allometric exponent"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
    covariateData <- list(
      WT = list(description = "Body weight", units = "kg", type = "continuous")
    )
    ini({
      lcl <- 1; label("CL (L/day)")
      lvc <- 1; label("Vc (L)")
      lq  <- 1; label("Q  (L/day)")
      lvp <- 1; label("Vp (L)")
      cov_wt_cl_q  <- 0.75; label("Shared WT exponent on CL and Q (unitless)")
      cov_wt_vc_vp <- 1.0;  label("Shared WT exponent on Vc and Vp (unitless)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) * (WT / 70)^cov_wt_cl_q
      vc <- exp(lvc) * (WT / 70)^cov_wt_vc_vp
      q  <- exp(lq)  * (WT / 70)^cov_wt_cl_q
      vp <- exp(lvp) * (WT / 70)^cov_wt_vc_vp
      kel <- cl / vc
      k12 <- q  / vc
      k21 <- q  / vp
      d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
      d/dt(peripheral1) <- k12 * central - k21 * peripheral1
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(good, verbose = FALSE))
  dep <- res[res$category == "deprecated_names", ]
  naming <- res[res$category == "parameter_naming", ]
  expect_equal(nrow(dep), 0)
  expect_equal(nrow(naming), 0)
})

test_that("multi-component CL covariate effects (cov_<cov>_cl_ss, cov_<cov>_cl_time) are accepted", {
  good <- function() {
    description <- "Time-varying CL"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
    covariateData <- list(
      WT = list(description = "Body weight", units = "kg", type = "continuous")
    )
    ini({
      lcl_ss <- 1;   label("Steady-state CL (L/day)")
      lcl_time <- 1; label("Time-varying CL (L/day)")
      lvc <- 1;      label("Vc (L)")
      cov_wt_cl_ss   <- 0.75; label("WT exponent on CL_ss (unitless)")
      cov_wt_cl_time <- 0.5;  label("WT exponent on CL_time (unitless)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl_ss   <- exp(lcl_ss)   * (WT / 70)^cov_wt_cl_ss
      cl_time <- exp(lcl_time) * (WT / 70)^cov_wt_cl_time
      vc <- exp(lvc)
      d/dt(central) <- -(cl_ss + cl_time * exp(-0.1 * t)) / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(good, verbose = FALSE))
  dep <- res[res$category == "deprecated_names", ]
  naming <- res[res$category == "parameter_naming", ]
  expect_equal(nrow(dep), 0)
  expect_equal(nrow(naming), 0)
})

test_that("deprecated lv1 / lv2 / lv structural names are flagged", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("a (L/day)")
      lv1 <- 1; label("b (L)")
      lv2 <- 1; label("c (L)")
      propSd <- 0.1; label("d (fraction)")
    })
    model({
      cl <- exp(lcl)
      v1 <- exp(lv1)
      v2 <- exp(lv2)
      d/dt(central) <- -cl / v1 * central
      Cc <- central / v1
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  dep <- res[res$category == "deprecated_names", ]
  expect_true("lv1" %in% dep$name)
  expect_true("lv2" %in% dep$name)
  expect_match(dep$message[dep$name == "lv1"], "deprecated")
  expect_match(dep$suggestion[dep$name == "lv1"], "lvc")
})

test_that("deprecated lvm / vm Michaelis-Menten names are flagged", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("a (L/day)")
      lvc <- 1; label("b (L)")
      lvm <- 1; label("c (mg/day)")
      propSd <- 0.1; label("d (fraction)")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      vm <- exp(lvm)
      d/dt(central) <- -cl * central / vc - vm * central / (1 + central)
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  dep <- res[res$category == "deprecated_names", ]
  expect_true("lvm" %in% dep$name)
  expect_match(dep$suggestion[dep$name == "lvm"], "lvmax")
})

test_that("deprecated parent _adc suffix is flagged", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
    ini({
      lcl_adc <- 1; label("a (L/day)")
      lvc_adc <- 1; label("b (L)")
      propSd <- 0.1; label("c (fraction)")
    })
    model({
      cl_adc <- exp(lcl_adc)
      vc_adc <- exp(lvc_adc)
      d/dt(central) <- -cl_adc / vc_adc * central
      Cc <- central / vc_adc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  dep <- res[res$category == "deprecated_names", ]
  expect_true("lcl_adc" %in% dep$name)
  expect_match(dep$suggestion[dep$name == "lcl_adc"], "lcl")
})

test_that("deprecated covariate-effect suffixes are flagged with rename suggestions", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    covariateData <- list(
      WT = list(description = "Body weight", units = "kg", type = "continuous")
    )
    ini({
      lcl <- 1; label("a (L/day)")
      lvc <- 1; label("b (L)")
      cov_wt_v   <- 1.0; label("c1 (unitless)")
      cov_wt_clq <- 0.75; label("c2 (unitless)")
      cov_wt_vss <- 1.0; label("c3 (unitless)")
      propSd <- 0.1; label("d (fraction)")
    })
    model({
      cl <- exp(lcl) * (WT / 70)^cov_wt_clq
      vc <- exp(lvc) * (WT / 70)^cov_wt_v * (WT / 70)^cov_wt_vss
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  dep <- res[res$category == "deprecated_names", ]
  expect_true("cov_wt_v" %in% dep$name)
  expect_true("cov_wt_clq" %in% dep$name)
  expect_true("cov_wt_vss" %in% dep$name)
  expect_match(dep$suggestion[dep$name == "cov_wt_v"], "vc")
  expect_match(dep$suggestion[dep$name == "cov_wt_clq"], "cl_q")
  expect_match(dep$suggestion[dep$name == "cov_wt_vss"], "vc_vp")
})

test_that("reversed-order covariate effects (cov_<param>_<cov>) are flagged", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    covariateData <- list(
      WT = list(description = "Body weight", units = "kg", type = "continuous")
    )
    ini({
      lcl <- 1; label("a (L/day)")
      lvc <- 1; label("b (L)")
      cov_cl_wt <- 0.75; label("c (unitless)")
      propSd <- 0.1; label("d (fraction)")
    })
    model({
      cl <- exp(lcl) * (WT / 70)^cov_cl_wt
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  dep <- res[res$category == "deprecated_names" & res$name == "cov_cl_wt", ]
  expect_equal(nrow(dep), 1)
  expect_match(dep$message, "reversed-order")
})

test_that("deprecated C<metab> output naming is flagged in multi-output models", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
    ini({
      lcl <- 1;       label("a (L/day)")
      lvc <- 1;       label("b (L)")
      lcl_mmae <- 1;  label("c (L/day)")
      lvc_mmae <- 1;  label("d (L)")
      CcpropSd     <- 0.1; label("e (fraction)")
      CmmaepropSd <- 0.1;  label("f (fraction)")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      cl_mmae <- exp(lcl_mmae)
      vc_mmae <- exp(lvc_mmae)
      d/dt(central) <- -cl / vc * central
      d/dt(central_mmae) <- cl / vc * central - cl_mmae / vc_mmae * central_mmae
      Cc <- central / vc
      Cmmae <- central_mmae / vc_mmae
      Cc ~ prop(CcpropSd)
      Cmmae ~ prop(CmmaepropSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  obs <- res[res$category == "observation" & res$name == "Cmmae", ]
  expect_equal(nrow(obs), 1)
  expect_match(obs$suggestion, "Cc_mmae")
})

test_that("csf and isf are accepted as canonical physiologic compartments", {
  good <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
    ini({
      lcl  <- 1; label("clearance (CL, L/day)")
      lvc  <- 1; label("central volume (Vc, L)")
      lqcsf <- 0.1; label("CSF distribution clearance (L/day)")
      lvcsf <- 0.1; label("CSF volume (L)")
      lqisf <- 0.1; label("ISF distribution clearance (L/day)")
      lvisf <- 0.1; label("ISF volume (L)")
      propSd <- 0.1; label("g (fraction)")
    })
    model({
      cl  <- exp(lcl)
      vc  <- exp(lvc)
      qcsf <- exp(lqcsf)
      vcsf <- exp(lvcsf)
      qisf <- exp(lqisf)
      visf <- exp(lvisf)
      d/dt(central) <- -cl/vc*central - qcsf/vc*central + qcsf/vcsf*csf
      d/dt(csf)     <-  qcsf/vc*central - qcsf/vcsf*csf - qisf/vcsf*csf + qisf/visf*isf
      d/dt(isf)     <-  qisf/vcsf*csf - qisf/visf*isf
      Cc <- central/vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(good, verbose = FALSE))
  comps <- res[res$category == "compartments", ]
  expect_equal(nrow(comps), 0)
})

test_that("target/complex with csf/isf location suffix are accepted", {
  good <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
    ini({
      lcl   <- 1;     label("a (L/day)")
      lvc   <- 1;     label("b (L)")
      lkon  <- 0;     label("c (L/mg/day)")
      lkoff <- 0;     label("d (1/day)")
      lkint <- -1;    label("e (1/day)")
      lr0   <- 0;     label("f (mg/L)")
      propSd <- 0.1;  label("g (fraction)")
    })
    model({
      cl   <- exp(lcl)
      vc   <- exp(lvc)
      kon  <- exp(lkon)
      koff <- exp(lkoff)
      kint <- exp(lkint)
      R0   <- exp(lr0)
      Cc <- central/vc
      d/dt(central)     <- -cl/vc*central - kon*target*central + koff*complex*vc
      d/dt(target)      <-  R0 - kon*target*Cc + koff*complex
      d/dt(complex)     <-  kon*target*Cc - (koff + kint)*complex
      d/dt(target_csf)  <- -kon*target_csf*Cc + koff*complex_csf
      d/dt(complex_csf) <-  kon*target_csf*Cc - (koff + kint)*complex_csf
      d/dt(target_isf)  <- -kon*target_isf*Cc + koff*complex_isf
      d/dt(complex_isf) <-  kon*target_isf*Cc - (koff + kint)*complex_isf
      target(0)      <- R0
      target_csf(0)  <- R0
      target_isf(0)  <- R0
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(good, verbose = FALSE))
  comps <- res[res$category == "compartments", ]
  expect_equal(nrow(comps), 0)
})

test_that("expSd is accepted as a canonical residual error name for lnorm", {
  good <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
    ini({
      lka <- 0.1; label("ka (1/day)")
      lcl <- 1;   label("CL (L/day)")
      lvc <- 1;   label("Vc (L)")
      expSd <- 0.4; label("Log-scale residual SD")
    })
    model({
      ka <- exp(lka)
      cl <- exp(lcl)
      vc <- exp(lvc)
      kel <- cl/vc
      d/dt(depot)   <- -ka*depot
      d/dt(central) <-  ka*depot - kel*central
      Cc <- central/vc
      Cc ~ lnorm(expSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(good, verbose = FALSE))
  naming <- res[res$category == "parameter_naming" & res$name == "expSd", ]
  expect_equal(nrow(naming), 0)
})

test_that("capitalized compartments get a specific 'uppercase letter' warning", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
    ini({
      lcl <- 1; label("CL (L/day)")
      lvc <- 1; label("Vc (L)")
      propSd <- 0.1; label("g (fraction)")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      d/dt(central) <- -cl/vc*central
      d/dt(Cbrain)  <- 0.1*(0.5*central/vc - Cbrain)
      Cc <- central/vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  comps <- res[res$category == "compartments" & res$name == "Cbrain", ]
  expect_equal(nrow(comps), 1)
  expect_match(comps$message, "uppercase")
})

test_that("parallel-absorption depot/depot2 passes (already permitted by depot<n> regex)", {
  good <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
    ini({
      lka1 <- 0.1; label("ka1 (1/day)")
      lka2 <- 0.1; label("ka2 (1/day)")
      lcl  <- 1;   label("CL (L/day)")
      lvc  <- 1;   label("Vc (L)")
      propSd <- 0.1; label("g (fraction)")
    })
    model({
      ka1 <- exp(lka1)
      ka2 <- exp(lka2)
      cl  <- exp(lcl)
      vc  <- exp(lvc)
      kel <- cl/vc
      d/dt(depot)   <- -ka1*depot
      d/dt(depot2)  <- -ka2*depot2
      d/dt(central) <-  ka1*depot + ka2*depot2 - kel*central
      Cc <- central/vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(good, verbose = FALSE))
  comps <- res[res$category == "compartments", ]
  expect_equal(nrow(comps), 0)
})


# ---- Issue #474: retired parameter names -------------------------------------

test_that("retired parameter names are flagged as errors with the replacement", {
  retired <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1;   label("Clearance (CL, L/day)")
      lvc <- 1;   label("Central volume (Vc, L)")
      allo_cl <- fixed(0.75); label("Allometric exponent on CL (unitless)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) * (WT / 70)^allo_cl
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(retired, verbose = FALSE))
  hit <- res[res$name == "allo_cl" & res$category == "deprecated_names", ]
  expect_equal(nrow(hit), 1L)
  expect_equal(hit$severity, "error")
  expect_match(hit$suggestion, "cov_wt_cl", fixed = TRUE)
})

test_that("every renamedParameters entry maps to a different, non-empty name", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  map <- conv$renamedParameters
  expect_true(length(map) > 0L)
  expect_true(all(nzchar(names(map))))
  expect_true(all(nzchar(unlist(map))))
  expect_true(all(names(map) != unlist(map)))
})

test_that("no model in the database uses a retired parameter name", {
  # Enumerating the map rather than spot-checking, so a newly retired name
  # fails here until every model is migrated (see CLAUDE.md: a contract that
  # quantifies over "every case" needs an enumerating test).
  retired <- names(nlmixr2lib:::.nlmixr2libConventions()$renamedParameters)
  used <- .modelAssignedNames(retired)
  expect_identical(paste0(used$model, ": ", used$name, recycle0 = TRUE), character(0))
})

# ---- Issue #479: label claims "fixed" while the parameter is estimable -------

test_that("a label claiming a value is fixed while fix is FALSE is flagged", {
  claims <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1;   label("Clearance (CL, L/day)")
      lvc <- 1;   label("Central volume (Vc, L)")
      cov_wt_cl <- 0.75; label("Allometric exponent on CL (unitless; FIXED)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) * (WT / 70)^cov_wt_cl
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(claims, verbose = FALSE))
  hit <- res[res$category == "fixed_label_disagreement", ]
  expect_equal(nrow(hit), 1L)
  expect_equal(hit$name, "cov_wt_cl")
  expect_equal(hit$severity, "error")
})

test_that("wrapping the same parameter in fixed() clears the disagreement", {
  ok <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1;   label("Clearance (CL, L/day)")
      lvc <- 1;   label("Central volume (Vc, L)")
      cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL (unitless; FIXED)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) * (WT / 70)^cov_wt_cl
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(ok, verbose = FALSE))
  expect_equal(sum(res$category == "fixed_label_disagreement"), 0L)
})

test_that("a plain label on an estimated parameter is not flagged", {
  # Guards against the pattern matching ordinary prose such as "transferred".
  plain <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1;   label("Clearance (CL, L/day)")
      lvc <- 1;   label("Central volume (Vc, L)")
      cov_wt_cl <- 0.75; label("Allometric exponent on CL (unitless)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) * (WT / 70)^cov_wt_cl
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(plain, verbose = FALSE))
  expect_equal(sum(res$category == "fixed_label_disagreement"), 0L)
})


test_that("the fixed-claim pattern only matches claims about the parameter itself", {
  # Each FALSE case is a real label from the database where the "fixed" clause
  # describes a DIFFERENT parameter. Matching them was the rule's main source
  # of false positives; see data-raw/fixed-provenance-followup.md.
  pat <- nlmixr2lib:::.fixedClaimPattern
  claims <- c(
    "Allometric exponent on CL/F (unitless; fixed)",
    "Max fractional decrease in UA production by febuxostat (fixed in source)",
    "Vascular reflection coefficient for tight tissues (unitless; fixed at 0.95 in Cao 2013)",
    "Proportional residual error (fraction) - ASSUMED from assay validation",
    "Additive residual error (nmol cystine / mg protein; assumed; paper does not specify)"
  )
  notClaims <- c(
    "IC50 for inhibition of precursor synthesis (Imax fixed to 1) (mg/L)",
    "Apparent DHA metabolite clearance CL/F_DHA (L/h/kg); F_DHA fixed to 1",
    "Apparent DM4 clearance CL_DM4 (L/day; V_DM4 fixed to 1 L)",
    "Scaling factor K relating eta_V/F to eta_CL/F (correlation fixed to 1)",
    "CMS nonrenal clearance CL_NRCMS (L/h); CL_RCMS structurally fixed at 0",
    "Passive plasma -> CSF_CM clearance (mL/min) - P-gp components fixed to 0",
    "Absorption lag time for Group 1 (h; Group 2 lag is fixed at 0)",
    "Clearance (CL, L/day)"
  )
  for (lbl in claims) {
    expect_true(grepl(pat, lbl, ignore.case = TRUE, perl = TRUE), info = lbl)
  }
  for (lbl in notClaims) {
    expect_false(grepl(pat, lbl, ignore.case = TRUE, perl = TRUE), info = lbl)
  }
})

test_that("variance terms are exempt from the fixed-label check", {
  # Labels on eta terms routinely note that the corresponding typical value
  # was fixed while the variance itself was estimated.
  withEta <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lka <- 0.1; label("Absorption rate (ka, 1/day)")
      lcl <- 1;   label("Clearance (CL, L/day)")
      lvc <- 1;   label("Central volume (Vc, L)")
      etalka ~ 1.41; label("Table IV omega_Ka (Ka pop is fixed but IIV is estimated)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      ka <- exp(lka + etalka)
      cl <- exp(lcl)
      vc <- exp(lvc)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(withEta, verbose = FALSE))
  expect_equal(sum(res$category == "fixed_label_disagreement"), 0L)
})


# ---- Issue #481: time-varying clearance naming --------------------------------

test_that("a time-dependent clearance using non-canonical names is flagged", {
  oldStyle <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("Clearance (CL, L/day)")
      lvc <- 1; label("Central volume (Vc, L)")
      emax <- -0.3; label("Maximal fractional change in CL (unitless)")
      hill <- 2.5; label("Sigmoidicity (unitless)")
      t50 <- 50;   label("Time of half-maximal change (day)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) * exp(emax * t^hill / (t50^hill + t^hill))
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(oldStyle, verbose = FALSE))
  hit <- res[res$category == "time_varying_clearance", ]
  expect_equal(nrow(hit), 1L)
  expect_match(hit$suggestion, "cl_time_max", fixed = TRUE)
})

test_that("the canonical time-varying clearance stems are accepted", {
  newStyle <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("Clearance (CL, L/day)")
      lvc <- 1; label("Central volume (Vc, L)")
      cl_time_max <- -0.3;  label("Maximum fractional change in CL over time (unitless)")
      cl_time_hill <- 2.5; label("Sigmoidicity of the time effect on CL (unitless)")
      cl_t50 <- 50;    label("Time of half-maximal change in CL (day)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) *
        exp(cl_time_max * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(newStyle, verbose = FALSE))
  expect_equal(sum(res$category == "time_varying_clearance"), 0L)
})

# Maintainers' ruling 2026-12-01: the magnitude of a sigmoidal-in-time
# clearance change sits in ini() on the scale its source estimated it on --
# bare and signed as `cl_time_max`, or as the log of the positive magnitude
# `lcl_time_emax` -- and so does the time Hill coefficient (`cl_time_hill` or
# `lcl_time_hill`). None of these may draw a naming issue; a register edit
# that typed `cl_time_max` or `cl_time_hill` as bare-pk again would bring back
# "should be log-transformed" for the usually negative magnitude.
test_that("a signed bare cl_time_max and a bare cl_time_hill draw no naming issue", {
  bareTv <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("Clearance (CL, L/day)")
      lvc <- 1; label("Central volume (Vc, L)")
      cl_time_max <- -0.3; label("Maximal change in log-CL over time (unitless)")
      lcl_t50 <- log(50); label("Time of half-maximal change in CL (day)")
      cl_time_hill <- 2.5; label("Sigmoidicity of the time effect on CL (unitless)")
      etacl_time_max ~ 0.05
      etacl_time_hill ~ 0.1
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl_time_max_i <- cl_time_max * exp(etacl_time_max)
      cl_time_hill_i <- cl_time_hill * exp(etacl_time_hill)
      cl_t50 <- exp(lcl_t50)
      cl <- exp(lcl) *
        exp(cl_time_max_i * t^cl_time_hill_i / (cl_t50^cl_time_hill_i + t^cl_time_hill_i))
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bareTv, verbose = FALSE))
  expect_equal(nrow(res[res$category %in% c("parameter_naming", "deprecated_names", "time_varying_clearance"), ]), 0L)
  expect_false(any(grepl("log-transformed", res$message)))
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  expect_equal(nlmixr2lib:::.classifyParam("cl_time_max", conv), "other")
  expect_equal(nlmixr2lib:::.classifyParam("cl_time_hill", conv), "other")
})

test_that("a log-scale lcl_time_emax and lcl_time_hill draw no naming issue", {
  logTv <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("Clearance (CL, L/day)")
      lvc <- 1; label("Central volume (Vc, L)")
      lcl_time_emax <- -1.54; label("Log of the magnitude of the change in CL over time (unitless)")
      lcl_t50 <- log(67.4); label("Time of half-maximal change in CL (day)")
      lcl_time_hill <- log(5); label("Sigmoidicity of the time effect on CL (unitless)")
      etalcl_time_emax ~ 0.5
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl_time_max_i <- -exp(lcl_time_emax + etalcl_time_emax)
      cl_t50 <- exp(lcl_t50)
      cl_time_hill <- exp(lcl_time_hill)
      cl <- exp(lcl) *
        (1 + cl_time_max_i * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(logTv, verbose = FALSE))
  expect_equal(nrow(res[res$category %in% c("parameter_naming", "deprecated_names", "time_varying_clearance"), ]), 0L)
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  expect_true("lcl_time_emax" %in% conv$pkParams)
  expect_true(grepl(nlmixr2lib:::.timeVaryingClearanceAcceptPattern, "exp(lcl_time_emax)"))
})

# Maintainers' ruling 2026-12-02: an ADA-mediated clearance arm with a logistic
# onset in time is the `lcl_ada` family (`lcl_ada`, `lcl_ada_t50`,
# `lcl_ada_kslope`), and the `_exp_` family's transition may be given by its
# half-life `lcl_exp_thalf`. Both must stay registered log-scale PK names, and
# the ADA arm's onset midpoint must mark its clearance line as a registered
# time-varying form, or Yoshida 2024 draws a time_varying_clearance warning.
test_that("an ADA-mediated logistic-onset clearance arm draws no naming issue", {
  adaArm <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("Clearance (CL, L/day)")
      lvc <- 1; label("Central volume (Vc, L)")
      lcl_ada <- log(3.39); label("Maximum ADA-mediated clearance (L/day)")
      lcl_ada_t50 <- log(46.6); label("Time of half-maximum ADA-mediated clearance (day)")
      lcl_ada_kslope <- log(0.195); label("Rate of the logistic ADA onset (1/day)")
      etalcl_ada ~ 5.21
      etalcl_ada_t50 ~ 0.155
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      cl_ada_max <- exp(lcl_ada + etalcl_ada)
      cl_ada_t50 <- exp(lcl_ada_t50 + etalcl_ada_t50)
      cl_ada_kslope <- exp(lcl_ada_kslope)
      cl_ada <- ADA_POS * cl_ada_max / (1 + exp(-cl_ada_kslope * (time - cl_ada_t50)))
      d/dt(central) <- -(cl + cl_ada) / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(adaArm, verbose = FALSE))
  expect_equal(nrow(res[res$category %in% c("parameter_naming", "deprecated_names", "time_varying_clearance"), ]), 0L)
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  expect_true(all(c("lcl_ada", "lcl_ada_t50", "lcl_ada_kslope", "lcl_exp_thalf") %in% conv$pkParams))
  expect_true(grepl(nlmixr2lib:::.timeVaryingClearanceAcceptPattern, "exp(-k * (time - cl_ada_t50))"))
  # A clearance line using time with none of the ADA family's names still warns.
  expect_false(grepl(nlmixr2lib:::.timeVaryingClearanceAcceptPattern, "exp(-k_ada * (time - t50_ada))"))
})

test_that("no model carries the retired lcl_time_max spelling", {
  # Retired 2026-12-01 in favour of `cl_time_max` (signed, bare) or
  # `lcl_time_emax` (log of the positive magnitude). Enumerates the model
  # sources so a new extraction that copies the old spelling fails here.
  ln <- .modelLinesWith("lcl_time_max")
  hit <- grepl("(^|[^A-Za-z0-9._])(eta)?lcl_time_max([^A-Za-z0-9._]|$)", ln$text)
  expect_equal(unique(ln$model[hit]), character(0))
})

test_that("the retired lcl_time_max is an error that names both replacements", {
  retired <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("Clearance (CL, L/day)")
      lvc <- 1; label("Central volume (Vc, L)")
      lcl_time_max <- log(0.3); label("Log of the magnitude of the change in CL over time (unitless)")
      lcl_t50 <- log(50); label("Time of half-maximal change in CL (day)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl_t50 <- exp(lcl_t50)
      cl <- exp(lcl) * exp(-exp(lcl_time_max) * t / (cl_t50 + t))
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(retired, verbose = FALSE))
  hit <- res[res$name == "lcl_time_max" & res$category == "deprecated_names", ]
  expect_equal(nrow(hit), 1L)
  expect_equal(hit$severity, "error")
  expect_match(hit$suggestion, "cl_time_max (source estimated the signed magnitude)", fixed = TRUE)
  expect_match(hit$suggestion, "lcl_time_emax", fixed = TRUE)
})

test_that("the piecewise-constant (step) time-varying clearance form is accepted", {
  # The step form is named asymmetrically: the early arm keeps the plain `cl`,
  # so no `cl_*` stem appears on the left of the switch. `tclchange` is what
  # identifies the structure. Founding example: Park_2025_efineptakin_alfa.
  stepStyle <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1;         label("Clearance before the breakpoint (CL, L/day)")
      lcl_late <- 2;    label("Clearance after the breakpoint (CL, L/day)")
      ltclchange <- 3;  label("Time at which clearance steps up (day)")
      lvc <- 1;         label("Central volume (Vc, L)")
      propSd <- 0.1;    label("Proportional residual error (fraction)")
    })
    model({
      tclchange <- exp(ltclchange)
      cl <- exp(lcl) * (t < tclchange) + exp(lcl_late) * (t >= tclchange)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(stepStyle, verbose = FALSE))
  expect_equal(sum(res$category == "time_varying_clearance"), 0L)
})

test_that("a step clearance without the tclchange breakpoint name is still flagged", {
  # The accept rule must be the canonical name, not merely "the expression
  # contains a comparison against t" -- otherwise any ad-hoc breakpoint symbol
  # would slip through and the structure would stop being greppable.
  adHocStep <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1;      label("Clearance before the breakpoint (CL, L/day)")
      lcl2 <- 2;     label("Clearance after the breakpoint (CL, L/day)")
      tswitch <- 14; label("Time at which clearance steps up (day)")
      lvc <- 1;      label("Central volume (Vc, L)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) * (t < tswitch) + exp(lcl2) * (t >= tswitch)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(adHocStep, verbose = FALSE))
  hit <- res[res$category == "time_varying_clearance", ]
  expect_equal(nrow(hit), 1L)
  expect_match(hit$suggestion, "tclchange", fixed = TRUE)
})

test_that("the linear-in-time clearance form is accepted with cl_time_slope", {
  # Founding example: Cloesmeijer_2020_clonidine, CL = CL0 * (1 + slope * t).
  linearStyle <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "h", dosing = "ug", concentration = "ug/L")
    ini({
      lcl <- 1;               label("Clearance at the start of treatment (CL, L/h)")
      lvc <- 1;               label("Central volume (Vc, L)")
      cl_time_slope <- 0.002; label("Fractional increase in CL per hour (1/h)")
      propSd <- 0.1;          label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) * (1 + cl_time_slope * t)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(linearStyle, verbose = FALSE))
  expect_equal(sum(res$category == "time_varying_clearance"), 0L)
})

test_that("the per-dosing-day compounded clearance form is accepted with cl_time_fday", {
  # Founding example: Chang_2023_rifapentine_mouse,
  # CL(day n) = CL(day 1) * (1 + Ind_Factor)^(n - 1).
  dailyStyle <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")
    ini({
      lcl <- 1;              label("Clearance on dosing day 1 (CL, L/h/kg)")
      lvc <- 1;              label("Central volume (Vc, L/kg)")
      cl_time_fday <- 0.011; label("Fractional increase in CL per dosing day (fraction)")
      propSd <- 0.1;         label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) * (1 + cl_time_fday)^floor(t / 24)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(dailyStyle, verbose = FALSE))
  expect_equal(sum(res$category == "time_varying_clearance"), 0L)
})

test_that("the hyperbolic time-decline clearance form is accepted with cl_time_hyp", {
  # Founding example: Liu_2026_sunitinib, CL/F = CL0/F / (1 + beta * week).
  hypStyle <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
    ini({
      lcl <- 1;             label("Clearance at the first dose (CL, L/h)")
      lvc <- 1;             label("Central volume (Vc, L)")
      cl_time_hyp <- 2e-5;  label("Rate of the hyperbolic decline of CL with time (1/h)")
      propSd <- 0.1;        label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) / (1 + cl_time_hyp * t)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(hypStyle, verbose = FALSE))
  expect_equal(sum(res$category == "time_varying_clearance"), 0L)
})

test_that("a hyperbolic time-decline clearance with a paper-style name is flagged", {
  # The paper's `beta` hides the time-varying structure; the suggestion must
  # name `cl_time_hyp`.
  paperStyle <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
    ini({
      lcl <- 1;         label("Clearance at the first dose (CL, L/h)")
      lvc <- 1;         label("Central volume (Vc, L)")
      betacl <- 2e-5;   label("Rate of the hyperbolic decline of CL with time (1/h)")
      propSd <- 0.1;    label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) / (1 + betacl * t)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(paperStyle, verbose = FALSE))
  hit <- res[res$category == "time_varying_clearance", ]
  expect_equal(nrow(hit), 1L)
  expect_equal(hit$name, "cl")
  expect_match(hit$suggestion, "cl_time_hyp", fixed = TRUE)
})

test_that("a per-dosing-day compounded clearance with a paper-style name is flagged", {
  # The paper's own `Ind_factor` hides the time-varying structure; the
  # suggestion must point at `cl_time_fday`.
  paperStyle <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")
    ini({
      lcl <- 1;            label("Clearance on dosing day 1 (CL, L/h/kg)")
      lvc <- 1;            label("Central volume (Vc, L/kg)")
      indfactor <- 0.011;  label("Fractional increase in CL per dosing day (fraction)")
      propSd <- 0.1;       label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) * (1 + indfactor)^floor(t / 24)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(paperStyle, verbose = FALSE))
  hit <- res[res$category == "time_varying_clearance", ]
  expect_equal(nrow(hit), 1L)
  expect_equal(hit$name, "cl")
  expect_match(hit$suggestion, "cl_time_fday", fixed = TRUE)
})

test_that("a linear-in-time clearance with a covariate-style slope name is flagged", {
  # `cov_t_cl` reads as a covariate effect of a column named `t`; the linear form
  # must use `cl_time_slope` so it can be found by name.
  covariateStyle <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "h", dosing = "ug", concentration = "ug/L")
    ini({
      lcl <- 1;        label("Clearance at the start of treatment (CL, L/h)")
      lvc <- 1;        label("Central volume (Vc, L)")
      cov_t_cl <- 0.002; label("Fractional increase in CL per hour (1/h)")
      propSd <- 0.1;   label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) * (1 + cov_t_cl * t)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(covariateStyle, verbose = FALSE))
  hit <- res[res$category == "time_varying_clearance", ]
  expect_equal(nrow(hit), 1L)
  expect_equal(hit$name, "cl")
  expect_match(hit$suggestion, "cl_time_slope", fixed = TRUE)
})

test_that("no model in the database still uses a pre-#481 time-varying clearance name", {
  # Enumerating rather than spot-checking: a newly added model that reuses the
  # old spellings fails here until it is migrated.
  ln <- .modelLinesWith(c("cl", "<-"))
  i <- grep(nlmixr2lib:::.clearanceLhsPattern, ln$text)
  start <- .modelBlockStart("model")[ln$model[i]]
  i <- i[!is.na(start) & ln$line[i] >= start]
  rhs <- sub("#.*$", "", sub("^[^<]*<-", "", ln$text[i]))
  rhs <- gsub('"[^"]*"', "", rhs)
  # Same constant the checker uses, NOT a copy of its literal: when these
  # were two literals, ratifying a new canonical updated one and left this
  # test flagging the model that founded it.
  hit <- grepl(nlmixr2lib:::.bareTimePattern, rhs, perl = TRUE) &
    !grepl(nlmixr2lib:::.timeVaryingClearanceAcceptPattern, rhs)
  offenders <- ln$model[i][hit]
  # The deliberate exclusions are a different structure (diurnal cosine,
  # circadian clock offset, a lag state). The two lag-state files share
  # `clag_p_b_co2 <- lagState(t, ...)`, the delayed brain-CO2 lookup of the
  # Mann 2022 central chemoreflex.
  allowed <- c(
    "Bienczak_2016_nevirapine",
    "Chakravartula_2024_fentanyl_pediatric",
    "Hayashi_1998_epoetinBeta",
    "Mann_2022_respiratory_physiology"
  )
  expect_equal(sort(unique(setdiff(offenders, allowed))), character(0))
})

# ---- Issue #482: compartmentData ----------------------------------------------

test_that("compartmentData must cover every ODE state and use the vocabulary", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  expect_true(length(conv$specimenVocabulary) > 0L)
  expect_true(all(
    c("analyte", "units", "specimen", "verified") %in%
      conv$compartmentDataFields
  ))
  # The two non-matrix categories must exist, or every latent/PD state would be
  # forced into a false specimen.
  expect_true(all(
    c("administration site", "not applicable") %in%
      conv$specimenVocabulary
  ))
})

test_that("the worked compartmentData examples validate", {
  for (nm in c("PerezRuixo_2025_posdinemab", "HuttonSmith_2018_ranibizumab", "Le_2015_lampalizumab_cyno")) {
    res <- suppressWarnings(checkModelConventions(nm, verbose = FALSE))
    expect_equal(sum(res$category == "compartment_data"), 0L, info = nm)
  }
})


test_that("a label repeating what fixed() already states is flagged", {
  redundant <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    compartmentData <- list(
      central = list(analyte = "drug", units = "mg", specimen = "plasma", verified = TRUE)
    )
    ini({
      lcl <- 1; label("Clearance (CL, L/day)")
      lvc <- 1; label("Central volume (Vc, L)")
      cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL (unitless; fixed)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) * (WT / 70)^cov_wt_cl
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(redundant, verbose = FALSE))
  hit <- res[res$category == "fixed_label_redundant", ]
  expect_equal(nrow(hit), 1L)
  expect_equal(hit$name, "cov_wt_cl")
  expect_equal(hit$severity, "error")
})

test_that("provenance kept alongside fixed() is not flagged as redundant", {
  # `fixed()` says the value was not estimated; it cannot say where the value
  # came from, so that part of the label must survive.
  keeps <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    compartmentData <- list(
      central = list(analyte = "drug", units = "mg", specimen = "plasma", verified = TRUE)
    )
    ini({
      lcl <- fixed(1); label("Maternal apparent clearance, from Rizk 2015 (CL, L/day)")
      lvc <- 1; label("Central volume (Vc, L)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(keeps, verbose = FALSE))
  expect_equal(sum(res$category == "fixed_label_redundant"), 0L)
})

test_that("no model in the database repeats fixed() in its label", {
  # Enumerating: the database was cleaned in one pass, so any hit is new.
  pat <- paste0("<-\\s*fixed\\(.*\\)\\s*;\\s*label\\(\"[^\"]*", "\\bfixed(?![- ](?:effects?|dose|dosing))\\b")
  ln <- .modelLinesWith("<-")
  hit <- grepl(pat, ln$text, perl = TRUE, ignore.case = TRUE)
  expect_equal(unique(ln$model[hit]), character(0))
})


test_that("the extraction skill never teaches a name the rules reject", {
  # The checks below only fire once a model exists. This one fires on the
  # INSTRUCTIONS, so a retired name cannot survive in the guidance that new
  # models are written from -- which is how `allo_cl`, `logitfr`, `Km` and
  # `Vmax` were still being taught after the models themselves were migrated.
  skillDir <- file.path(.sourceTreeRoot(), ".claude", "skills", "extract-literature-model")
  .skipIfNoSourceTree(skillDir, "extraction skill")
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  docs <- list.files(skillDir, pattern = "[.]md$", recursive = TRUE, full.names = TRUE)
  expect_true(length(docs) > 0L)
  offenders <- character(0)
  for (f in docs) {
    src <- paste(readLines(f, warn = FALSE), collapse = "\n")
    for (nm in names(conv$renamedParameters)) {
      if (grepl(paste0("(^|[^A-Za-z0-9._])", nm, "([^A-Za-z0-9._]|$)"), src)) {
        offenders <- c(offenders, paste0(basename(f), ": ", nm))
      }
    }
  }
  expect_equal(sort(unique(offenders)), character(0))
})

test_that("the extraction skill never shows fixed() repeated in a label", {
  skillDir <- file.path(.sourceTreeRoot(), ".claude", "skills", "extract-literature-model")
  .skipIfNoSourceTree(skillDir, "extraction skill")
  pat <- paste0("<-\\s*fixed\\(.*\\)\\s*;\\s*label\\(\"[^\"]*", "\\bfixed(?![- ](?:effects?|dose|dosing))\\b")
  offenders <- character(0)
  for (f in list.files(skillDir, pattern = "[.]md$", recursive = TRUE, full.names = TRUE)) {
    src <- readLines(f, warn = FALSE)
    # skip the "Not this" column of the guidance table, which shows the
    # anti-pattern on purpose
    src <- src[!grepl("Not this|^\\|", src)]
    if (any(grepl(pat, src, perl = TRUE, ignore.case = TRUE))) {
      offenders <- c(offenders, basename(f))
    }
  }
  expect_equal(sort(unique(offenders)), character(0))
})


# ---- Unit spellings ----------------------------------------------------------

test_that("non-canonical time and dose spellings are flagged", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  chk <- function(tu, du) {
    ui <- list(meta = list(units = list(time = tu, dosing = du, concentration = "mg/L")))
    nlmixr2lib:::.checkUnitSpellings(ui, conv)
  }
  expect_equal(nrow(chk("hour", "mg")), 1L)
  expect_equal(nrow(chk("hr", "mg")), 1L)
  expect_equal(nrow(chk("h", "microgram")), 1L)
  expect_equal(chk("hour", "mg")$severity, "error")
})

test_that("canonical spellings and distinct units are accepted", {
  # "min" and "h" are BOTH canonical. Normalising between them would misstate
  # every value in the model, so the check must never conflate them.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  chk <- function(tu, du) {
    ui <- list(meta = list(units = list(time = tu, dosing = du, concentration = "mg/L")))
    nlmixr2lib:::.checkUnitSpellings(ui, conv)
  }
  for (tu in c("h", "min", "day", "week", "month", "year", "s")) {
    expect_equal(nrow(chk(tu, "mg")), 0L, info = tu)
  }
  for (du in c("mg", "ug", "ng", "g", "nmol", "umol", "IU")) {
    expect_equal(nrow(chk("h", du)), 0L, info = du)
  }
})

test_that("generic models' placeholder units are exempt", {
  # PK_1cmt and friends are dimensionless by design; Beal_2001_iv1cmt_bql
  # expresses time in half-lives. Those are correct, not unnormalised.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  chk <- function(tu, du) {
    ui <- list(meta = list(units = list(time = tu, dosing = du, concentration = "c")))
    nlmixr2lib:::.checkUnitSpellings(ui, conv)
  }
  expect_equal(nrow(chk("time_unit", "dose_unit")), 0L)
  expect_equal(nrow(chk("half_life", "dose_unit")), 0L)
})

test_that("no model in the database uses a non-canonical unit spelling", {
  # Enumerating: a newly added model with time = "hour" fails here.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  bad <- character(0)
  for (fld in c("time", "dosing")) {
    ln <- .modelLinesWith(c(fld, "="))
    map <- if (fld == "time") conv$timeUnitSpellings else conv$doseUnitSpellings
    m <- regexpr(sprintf('%s\\s*=\\s*"[^"]*"', fld), ln$text)
    model <- ln$model[m > 0L]
    val <- sub('.*"([^"]*)".*', "\\1", regmatches(ln$text, m))
    # The first in each file is the one in `units`.
    hit <- !duplicated(model) & tolower(val) %in% names(map)
    bad <- c(bad, paste0(model[hit], ": ", fld, "=", val[hit], recycle0 = TRUE))
  }
  expect_equal(sort(unique(bad)), character(0))
})

test_that("no ini() line carries a quoted trailing comment rxode2 would promote into a broken label", {
  # Enumerating: a newly added model whose ini() line ends in a comment that
  # quotes the source paper fails here.
  #
  # rxode2 promotes a trailing comment on an ini() line into `label("<comment>")`
  # when the function is parsed with source refs kept. A double quote inside
  # that comment terminates the generated string early and the re-parse fails
  # inside rxode2:::.rxReplaceCommentWithLabel(), with no indication of which
  # model or line is responsible. ANY embedded double quote breaks it, not just
  # an unbalanced one, because the generated label is itself double-quoted.
  #
  # This is invisible to buildModelDb(), which resolves without source refs and
  # so never runs the promotion -- the build goes green while the test suite
  # fails. Moein_2024_apitolisib_human.R hit this on an eta line quoting the
  # Online Resource text. Fix by using single quotes inside the comment.
  expect_equal(.promotedQuoteLines(.modelLines()), character(0))
})

test_that("the quoted-trailing-comment sweep finds the comment rxode2 would promote", {
  text <- c(
    "f <- function() {",
    'x <- 1 # says "before ini"',
    "  ini({",
    '    # a whole-line comment says "this"',
    '    lcl <- 1 # Table 1 says "typical"',
    '    lvc <- 1; label("Volume (L)") # Table 1 says "typical"',
    '    lka <- 1 # Table 1',
    '    s <- "# not a comment" # but this "is"',
    '    q <- "a # b"',
    "  })",
    "  model({",
    '    cl <- exp(lcl) # says "after ini"',
    "  })",
    "}"
  )
  ln <- list(text = text, model = rep("M", length(text)), line = seq_along(text))
  expect_identical(.promotedQuoteLines(ln), c("M:5", "M:8"))
})

# Within-subject random-effect levels. `etaiov_<param>_<occ>` (inter-occasion)
# and `etabvv_<param>_<visit>` (between-visit) both pair with the log-scale
# fixed effect `l<param>` rather than with a same-named fixed effect, so
# .isIOVEtaSuffix must accept both prefixes. Abdelgawad_2024_linezolid fits
# five-occasion IOV on ka/mtt alongside a two-visit BVV on vmax; before the
# bvv_ prefix was recognised, every etabvv_ slot raised a spurious "no
# matching fixed-effect parameter" warning.
test_that("iov_ and bvv_ level etas pair with their l<param> fixed effect", {
  levels_model <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "h", dosing = "mg", concentration = "mg/L")
    compartmentData <- list(
      central = list(analyte = "drug", units = "mg", specimen = "plasma", verified = TRUE)
    )
    covariateData <- list(
      OCC = list(
        description = "Occasion index",
        units = "(count)",
        type = "categorical",
        reference_category = NULL,
        notes = "n",
        source_name = "OCC"
      )
    )
    ini({
      lvmax <- 5; label("Maximum elimination rate (Vmax, mg/h)")
      lkm <- 3;   label("Michaelis-Menten constant (km, mg/L)")
      lvc <- 1;   label("Central volume (Vc, L)")
      etalvmax ~ 0.01
      etabvv_vmax_1 ~ 0.04
      etabvv_vmax_2 ~ fix(0.04)
      etaiov_vc_1 ~ 0.09
      etaiov_vc_2 ~ fix(0.09)
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      oc1 <- (OCC == 1)
      oc2 <- (OCC == 2)
      bvv <- oc1 * etabvv_vmax_1 + oc2 * etabvv_vmax_2
      iov <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2
      vmax <- exp(lvmax + etalvmax + bvv)
      km <- exp(lkm)
      vc <- exp(lvc + iov)
      Cc <- central / vc
      d/dt(central) <- -vmax * Cc / (km + Cc)
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(levels_model, verbose = FALSE))
  naming <- res[res$category == "parameter_naming", ]
  expect_equal(nrow(naming), 0)
})

test_that("a bvv_ eta whose parameter has no fixed effect is still flagged", {
  bad_bvv <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "h", dosing = "mg", concentration = "mg/L")
    compartmentData <- list(
      central = list(analyte = "drug", units = "mg", specimen = "plasma", verified = TRUE)
    )
    ini({
      lcl <- 1; label("Clearance (CL, L/h)")
      lvc <- 1; label("Central volume (Vc, L)")
      etabvv_nosuch_1 ~ 0.04
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl + etabvv_nosuch_1)
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(central) <- -kel * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad_bvv, verbose = FALSE))
  expect_true(any(grepl("etabvv_nosuch_1", res$name, fixed = TRUE)))
})

# MBMA trial-level random effects. `eta_study_<param>` (between-study) and
# `eta_arm_<param>` (between-treatment-arm within study) both pair with the
# fixed effect `<param>`; Vaskeikina_2026_systemicSclerosis_mbma carries both
# levels additively on a signed Emax.
test_that("eta_study_ and eta_arm_ etas pair with their fixed effect", {
  mbma_model <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "week", dosing = "none", concentration = "points")
    covariateData <- list(
      N_ARM = list(
        description = "Arm size",
        units = "participants",
        type = "count",
        reference_category = NULL,
        notes = "n",
        source_name = "N"
      )
    )
    ini({
      emax <- -5; label("Maximum change from baseline (points)")
      let50 <- log(27); label("Time to 50% of maximum (log week)")
      eta_study_emax ~ 20
      eta_arm_emax ~ 100
      addSd <- 4; label("Residual SD for an arm of one participant (points)")
    })
    model({
      emaxArm <- emax + eta_study_emax + eta_arm_emax / sqrt(N_ARM)
      y <- emaxArm * time / (exp(let50) + time)
      sdArm <- addSd / sqrt(N_ARM)
      y ~ add(sdArm)
    })
  }
  res <- suppressWarnings(checkModelConventions(mbma_model, verbose = FALSE))
  expect_false(any(res$name %in% c("eta_study_emax", "eta_arm_emax")))
})

test_that("an eta_arm_ eta whose parameter has no fixed effect is still flagged", {
  bad_arm <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "week", dosing = "none", concentration = "points")
    ini({
      emax <- -5; label("Maximum change from baseline (points)")
      eta_arm_nosuch ~ 100
      addSd <- 4; label("Residual SD (points)")
    })
    model({
      y <- (emax + eta_arm_nosuch) * time / (27 + time)
      y ~ add(addSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad_arm, verbose = FALSE))
  expect_true(any(res$name == "eta_arm_nosuch"))
})


# nolint end

# Fraction-metabolised pathway family (`fm_<pathway>`). `fm` was registered
# but its pathway suffixes were not, so nothing consumed the fact that
# `fm_other` / `fm_others` and `fm_h4` / `fm_H4` were each in the tree twice
# under two spellings. The register heading is the enumeration; these tests
# check that the heading is actually load-bearing.

# `.checkFmFamily()` needs only the bound names, so stub the two fields it
# reads rather than paying for a full nlmixr2() parse per case.
.fmStubUi <- function(ini = character(0), model = character(0)) {
  list(
    iniDf = if (length(ini)) {
      data.frame(name = ini, stringsAsFactors = FALSE)
    } else {
      NULL
    },
    lstExpr = lapply(model, function(s) parse(text = s)[[1]])
  )
}

test_that("every registered fm_<pathway> member is accepted", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  registered <- grep("^fm_", conv$paperNamedParams, value = TRUE)
  # Guard against a vacuous gate: if a register edit broke the heading, the
  # parse would yield nothing and every test below would pass for free.
  expect_gte(length(registered), 7L)
  expect_true(all(
    c("fm_cyp3a4", "fm_cyp3a5", "fm_h4", "fm_ko516_frac", "fm_m3g", "fm_m6g", "fm_other") %in% registered
  ))
  issues <- nlmixr2lib:::.checkFmFamily(.fmStubUi(ini = registered), conv)
  expect_equal(nrow(issues), 0L)
})

test_that("the two spellings this family exists to stop are not registered", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  registered <- grep("^fm_", conv$paperNamedParams, value = TRUE)
  # Plural residual route, and the capitalised clopidogrel H4 pathway.
  expect_false("fm_others" %in% registered)
  expect_false("fm_H4" %in% registered)
})

test_that("a plural residual route is an error naming the singular", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  issues <- nlmixr2lib:::.checkFmFamily(.fmStubUi(ini = "fm_others"), conv)
  expect_equal(nrow(issues), 1L)
  expect_equal(issues$severity, "error")
  expect_equal(issues$category, "fm_family")
  expect_equal(issues$name, "fm_others")
  expect_true(grepl("Rename to 'fm_other'", issues$suggestion, fixed = TRUE))
})

test_that("a capitalised pathway token is an error naming the lowercase form", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  issues <- nlmixr2lib:::.checkFmFamily(.fmStubUi(ini = "fm_H4"), conv)
  expect_equal(nrow(issues), 1L)
  expect_equal(issues$severity, "error")
  expect_equal(issues$name, "fm_H4")
  expect_true(grepl("Rename to 'fm_h4'", issues$suggestion, fixed = TRUE))
})

test_that("an unregistered pathway is an error pointing at the register", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  # A pathway token no model will ever register (fm_ugt1a1, the previous
  # fixture, was registered by the Ezuruike 2018 ethinylestradiol extraction).
  issues <- nlmixr2lib:::.checkFmFamily(.fmStubUi(ini = "fm_notapathway"), conv)
  expect_equal(nrow(issues), 1L)
  expect_equal(issues$severity, "error")
  expect_equal(issues$name, "fm_notapathway")
  expect_true(grepl("data-raw/registers/parameters/", issues$suggestion, fixed = TRUE))
  # No near-miss exists, so it must not invent one.
  expect_false(grepl("Rename to", issues$suggestion, fixed = TRUE))
})

test_that("model() locals are in scope, not just ini() parameters", {
  # Mitra_2026_ziftomenib.R binds `fm_ko516_frac` inside model(), never in
  # ini(); an ini-only check would not see it.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  expect_equal(
    nrow(nlmixr2lib:::.checkFmFamily(
      .fmStubUi(model = "fm_ko516_frac <- 0.5"),
      conv
    )),
    0L
  )
  bad <- nlmixr2lib:::.checkFmFamily(
    .fmStubUi(model = "fm_ko516frac <- 0.5"),
    conv
  )
  expect_equal(nrow(bad), 1L)
  expect_equal(bad$name, "fm_ko516frac")
})

test_that("a name bound inside an if() branch is still in scope", {
  # rxode2 permits branching in model(); a flat scan of the top-level
  # statements would let a respelling hide one level down.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  issues <- nlmixr2lib:::.checkFmFamily(
    .fmStubUi(model = "if (COV > 0) { fm_others <- 0.1 } else { fm_others <- 0.2 }"),
    conv
  )
  expect_equal(nrow(issues), 1L)
  expect_equal(issues$name, "fm_others")
  expect_true(grepl("Rename to 'fm_other'", issues$suggestion, fixed = TRUE))
})

test_that("source-paper notation in prose is out of scope", {
  # Both of these are correct as written and must never be flagged:
  #   * Svensson_2013_bedaquiline.R quotes the paper's `fm_M2` inside a
  #     label() string, beside the `CL_M2` / `V_M2` symbols it belongs with.
  #   * Robarge_2017_efavirenz.R's `fm_range` is FAT MASS in kg -- the
  #     canonical `FM` covariate -- sitting in population metadata next to
  #     `ffm_range`, not a fraction metabolised at all.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  ui <- .fmStubUi(
    ini = "lcl_m2",
    model = c(
      'lab <- "Apparent M2 metabolite clearance CL_M2/(F*fm_M2)"',
      'population <- list(ffm_range = "35.6-75.1", fm_range = "6.3-42.7")'
    )
  )
  expect_equal(nrow(nlmixr2lib:::.checkFmFamily(ui, conv)), 0L)
})

test_that("no model in the database binds an unregistered fm_ parameter", {
  # Enumerating: a newly added model using a new or respelled pathway fails
  # here. The candidate set is derived from the tree rather than listed, so a
  # new model file is picked up without editing this test.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  ln <- .modelLines()
  candidates <- unique(ln$model[grepl("\\bfm_[A-Za-z0-9_]+", ln$text, perl = TRUE)])
  # If this drops to zero the test has stopped testing anything.
  expect_gte(length(candidates), 1L)
  bad <- character(0)
  for (nm in candidates) {
    ui <- suppressMessages(suppressWarnings(
      nlmixr2est::nlmixr(readModelDb(nm))
    ))
    issues <- nlmixr2lib:::.checkFmFamily(ui, conv)
    if (nrow(issues)) bad <- c(bad, paste0(nm, ": ", issues$name))
  }
  expect_equal(sort(bad), character(0))
})

# nolint start: semicolon_linter, infix_spaces_linter
# Logit back-transform agreement --------------------------------------------
#
# The point of these is that the check can go RED. A rule that only ever passes
# manufactures confidence; each of the three wrong shapes below is a real bug
# class -- exp() alone (odds), the wrong sign, and a plain arithmetic slip.

test_that(".labelDocumentedProportions tolerates a missing or empty label", {
  expect_length(nlmixr2lib:::.labelDocumentedProportions(NA_character_), 0L)
  expect_length(nlmixr2lib:::.labelDocumentedProportions(""), 0L)
})

test_that("a label rounding expit(2.40) = 0.9168 to 0.917 still matches", {
  expect_equal(nlmixr2lib:::.labelDocumentedProportions("Logit max suppression = 0.917"), 0.917)
  expect_lt(abs(nlmixr2lib:::.expit(2.40) - 0.917), 0.005)
})

test_that(".labelDocumentedProportions only reads explicitly marked proportions", {
  # explicit markers are read
  expect_equal(nlmixr2lib:::.labelDocumentedProportions("F = 0.825"), 0.825)
  expect_equal(nlmixr2lib:::.labelDocumentedProportions("bioavailability (0.712)"), 0.712)
  # percentages are deliberately NOT read: in this library they always state
  # a threshold ("an over-50% reduction"), never the parameter's value.
  expect_length(nlmixr2lib:::.labelDocumentedProportions("over-50% reduction"), 0L)
  # bare numbers, units and counts are NOT read as proportions
  expect_length(nlmixr2lib:::.labelDocumentedProportions("Clearance (L/h)"), 0L)
  expect_length(nlmixr2lib:::.labelDocumentedProportions("3 transit compartments"), 0L)
  # out-of-range values are not proportions
  expect_length(nlmixr2lib:::.labelDocumentedProportions("reference weight = 70"), 0L)
})

test_that("expit helper is the inverse of logit", {
  for (p in c(0.01, 0.25, 0.483, 0.5, 0.917, 0.99)) {
    expect_equal(nlmixr2lib:::.expit(log(p / (1 - p))), p, tolerance = 1e-12)
  }
})

test_that("a correct logit back-transform raises no issue", {
  mod <- function() {
    ini({
      logitfdepot <- 1.5613; label("Oral bioavailability on the logit scale (F = 0.826)")
      lka <- 0.1
      lcl <- 1
      lvc <- 3
      addSd <- 1
    })
    model({
      fdepot <- expit(logitfdepot)
      ka <- exp(lka); cl <- exp(lcl); vc <- exp(lvc)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - cl / vc * central
      Cc <- central / vc
      Cc ~ add(addSd)
    })
  }
  ui <- nlmixr2est::nlmixr(mod)
  iss <- nlmixr2lib:::.checkLogitBackTransform(ui, nlmixr2lib:::.nlmixr2libConventions())
  expect_equal(nrow(iss), 0L)
})

test_that("the negative-logit convention is accepted when the label matches it", {
  # Choy 2016 / Duong 2016 / Bonate 2004 parameterise p = 1/(1+exp(x)),
  # i.e. expit(-x). expit(-1.1) = 0.2497.
  mod <- function() {
    ini({
      is0_logit <- 1.1; label("Baseline insulin sensitivity, logit scale = 0.25")
      lcl <- 1
      lvc <- 3
      addSd <- 1
    })
    model({
      is0 <- 1 / (1 + exp(is0_logit))
      cl <- exp(lcl); vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central * is0
      Cc <- central / vc
      Cc ~ add(addSd)
    })
  }
  ui <- nlmixr2est::nlmixr(mod)
  iss <- nlmixr2lib:::.checkLogitBackTransform(ui, nlmixr2lib:::.nlmixr2libConventions())
  expect_equal(nrow(iss), 0L)
})

test_that("a label that disagrees with BOTH expit conventions is an error", {
  # expit(1.5613) = 0.826 and expit(-1.5613) = 0.174; the label claims 0.30,
  # which is the kind of number a wrong back-transform produces.
  mod <- function() {
    ini({
      logitfdepot <- 1.5613; label("Oral bioavailability on the logit scale (F = 0.30)")
      lka <- 0.1
      lcl <- 1
      lvc <- 3
      addSd <- 1
    })
    model({
      fdepot <- exp(logitfdepot)          # BUG: odds, not a probability
      ka <- exp(lka); cl <- exp(lcl); vc <- exp(lvc)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - cl / vc * central
      Cc <- central / vc
      Cc ~ add(addSd)
    })
  }
  ui <- nlmixr2est::nlmixr(mod)
  iss <- nlmixr2lib:::.checkLogitBackTransform(ui, nlmixr2lib:::.nlmixr2libConventions())
  expect_equal(nrow(iss), 1L)
  expect_equal(iss$category[[1]], "logit_backtransform_disagreement")
  expect_equal(iss$severity[[1]], "error")
  expect_true(grepl("expit", iss$suggestion[[1]], fixed = TRUE))
})

test_that("eta variance terms on a logit parameter are out of scope", {
  mod <- function() {
    ini({
      logitfdepot <- 1.5613; label("Oral bioavailability on the logit scale (F = 0.826)")
      etalogitfdepot ~ 0.09
      lcl <- 1
      lvc <- 3
      addSd <- 1
    })
    model({
      fdepot <- expit(logitfdepot + etalogitfdepot)
      cl <- exp(lcl); vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central * fdepot
      Cc <- central / vc
      Cc ~ add(addSd)
    })
  }
  ui <- nlmixr2est::nlmixr(mod)
  iss <- nlmixr2lib:::.checkLogitBackTransform(ui, nlmixr2lib:::.nlmixr2libConventions())
  expect_equal(nrow(iss), 0L)
})

test_that("no shipped model disagrees with its own logit back-transform", {
  # Enumerating over the source text, like the retired-name and
  # time-varying-clearance tests above, rather than instantiating all ~2500
  # models: reading the files takes seconds, `nlmixr2est::nlmixr()` on each
  # takes a quarter of an hour, and the per-model path is already exercised by
  # `buildModelDb()`, which runs `checkModelConventions()` over the whole
  # registry on every rebuild.
  #
  # Deliberately no skip_on_cran(): a check that silently skips is worse than
  # no check, because it reports green over an unexamined library.
  bodies <- lapply(.modelExprs(), nlmixr2lib:::.modelFileBlock, block = "ini")
  expect_gt(length(bodies), 100L) # the sweep must actually have inputs
  offenders <- lapply(bodies, .logitLabelOffenders)
  expect_identical(offenders[lengths(offenders) > 0L], stats::setNames(list(), character(0)))
})

test_that("the logit back-transform sweep goes red on a label the estimate contradicts", {
  # 1.56 back-transforms to 0.826, and -1.56 to 0.174.
  found <- .logitLabelOffenders(quote({
    logitfdepot <- 1.56; label("Bioavailability F = 0.826 (unitless)")
    logitfa <- 1.56
    label("Fraction absorbed F = 0.5 (unitless)")
    logitfb <- logit(0.3); label("Fraction F = 0.3 (unitless)")
    logitfc <- logit(0.3); label("Fraction F = 0.9 (unitless)")
    logitfd <- 1.56; label("Fraction F = 0.174 (unitless)")
    etalogitfa ~ 0.1
    lcl <- 1.56; label("Clearance, F = 0.5 (L/h)")
  }))
  expect_match(found, "^logit(fa|fc) = ")
  expect_length(found, 2L)
})

# Hand-written inverse logit -------------------------------------------------
#
# The point of this block is the NEGATIVE cases. A rule that only flags
# `exp(x)/(1+exp(x))` is easy; one that leaves a softmax, an odds two-step and a
# logistic divisor alone is what makes it safe to run over the whole library.

test_that("the four hand-written inverse-logit spellings are detected", {
  f <- nlmixr2lib:::.handWrittenInverseLogit
  for (txt in c(
    "1/(1 + exp(-x))",
    "1/(1 + exp(x))",
    "exp(x)/(1 + exp(x))",
    "exp(x)/(exp(x) + 1)",
    "exp(a + b)/(1 + exp(a + b))"
  )) {
    expect_false(is.na(f(str2lang(txt))), info = txt)
  }
})

test_that("shapes that merely resemble an inverse logit are NOT detected", {
  f <- nlmixr2lib:::.handWrittenInverseLogit
  cases <- c(
    # Ibrahim's two-step and Chan's odds-ratio IIV: numerator is a symbol
    "odds/(1 + odds)",
    # vandenBerg / Pejcic softmax: denominator carries extra terms
    "exp(k)/(1 + exp(j) + exp(k))",
    "exp(x)/tsum",
    # a typical value over a logistic factor -- SchaedeliStark 2024 balovaptan
    # divides CL exactly this way; the exp() arguments differ
    "exp(a)/(1 + exp(b))",
    "exp(lcl + etalcl)/(1 + exp(cov_age_cl * (age50_cl - AGE)))",
    # ordinary division
    "exp(x)/vc",
    "central/vc"
  )
  for (txt in cases) {
    expect_true(is.na(f(str2lang(txt))), info = txt)
  }
})

test_that("a model using expit() raises no issue", {
  ok <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      logitfdepot <- 1.5613; label("Bioavailability on the logit scale")
      lcl <- 1;   label("Clearance (CL, L/day)")
      lvc <- 1;   label("Central volume (Vc, L)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      fdepot <- expit(logitfdepot)
      cl <- exp(lcl)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central * fdepot
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(ok, verbose = FALSE))
  expect_equal(nrow(res[res$category == "hand_written_inverse_logit", ]), 0L)
})

test_that("a model spelling the inverse logit by hand is an error", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      logitfdepot <- 1.5613; label("Bioavailability on the logit scale")
      lcl <- 1;   label("Clearance (CL, L/day)")
      lvc <- 1;   label("Central volume (Vc, L)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      fdepot <- exp(logitfdepot) / (1 + exp(logitfdepot))
      cl <- exp(lcl)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central * fdepot
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  hit <- res[res$category == "hand_written_inverse_logit", ]
  expect_equal(nrow(hit), 1L)
  expect_equal(hit$severity[[1]], "error")
  expect_true(grepl("expit", hit$suggestion[[1]], fixed = TRUE))
})

test_that("a logistic DIVISOR is left alone even though it looks similar", {
  # SchaedeliStark 2024 balovaptan: CL/F divided by a logistic age factor. The
  # two exp() arguments differ, so this is not an inverse logit and rewriting
  # it to expit() would be a bug.
  divisor <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1;   label("Clearance (CL, L/day)")
      lvc <- 1;   label("Central volume (Vc, L)")
      cov_age_cl <- 0.1; label("Logistic age slope on CL (per year)")
      age50_cl <- 40;  label("Age at half the CL effect (year)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) / (1 + exp(cov_age_cl * (age50_cl - AGE)))
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(divisor, verbose = FALSE))
  expect_equal(nrow(res[res$category == "hand_written_inverse_logit", ]), 0L)
})

test_that("no shipped model spells an inverse logit by hand", {
  # Enumerating over the source text, like the sibling register sweeps.
  # Deliberately no skip_on_cran(): a check that silently skips reports green
  # over an unexamined library.
  bodies <- Filter(Negate(is.null), .modelBlocks())
  expect_gt(length(bodies), 100L)
  offenders <- character(0)
  for (nm in names(bodies)) {
    hits <- nlmixr2lib:::.inverseLogitOffenders(bodies[[nm]])
    if (length(hits)) {
      offenders <- c(offenders, paste0(nm, ": ", unique(hits)))
    }
  }
  expect_equal(offenders, character(0))
})

# Covariate exponent with a numeric offset ----------------------------------
#
# `cov_<cov>_<param>` must be the exponent on the parameter itself. The negative
# cases matter as much as the positive ones: the Redhi form
# `WT * (WT / ref)^(e - 1)` equals `ref * (WT / ref)^e`, and a covariate effect
# used as a BASE, `cov_sexm_cl^(1 - SEXF)`, is not an exponent at all.

.offsetExponentParams <- function(txt) {
  vapply(nlmixr2lib:::.offsetExponentOffenders(str2lang(txt)), function(h) h$param, character(1))
}

test_that("offset exponents on a covariate effect are detected", {
  cases <- c(
    "cl <- exp(lcl) * (WT / 65)^(1 + cov_wt_cl)" = "cov_wt_cl",
    "cl <- exp(lcl) * (WT / 65)^(cov_wt_cl + 1)" = "cov_wt_cl",
    "cl <- exp(lcl) * (WT / 65)^(1 - cov_wt_cl)" = "cov_wt_cl",
    "cl <- exp(lcl) * (WT / 65)^(0.75 + cov_wt_cl)" = "cov_wt_cl",
    "cl <- exp(lcl) * (WT / 65)^(-1 + cov_wt_cl)" = "cov_wt_cl",
    "cl <- exp(lcl) * (WT / 65)^((1 + cov_wt_cl))" = "cov_wt_cl",
    "cl <- exp(lcl) * (WT / 65)**(1 + cov_wt_cl)" = "cov_wt_cl",
    "vc <- (WT / 65)^(1 + cov_wt_vc)" = "cov_wt_vc",
    # the -1 form WITHOUT the compensating covariate factor
    "cl <- exp(lcl) * (WT / 72.4)^(cov_wt_cl - 1)" = "cov_wt_cl",
    # a different covariate as the factor does not cancel the offset
    "cl <- exp(lcl) * AGE * (WT / 72.4)^(cov_wt_cl - 1)" = "cov_wt_cl",
    # the +1 form is not cancelled by a covariate factor
    "cl <- exp(lcl) * WT * (WT / 72.4)^(cov_wt_cl + 1)" = "cov_wt_cl",
    # nested inside another call
    "cl <- exp(lcl + etalcl) * exp(log(WT / 65) * 1) * ((WT / 65)^(1 + cov_wt_cl))" = "cov_wt_cl"
  )
  for (txt in names(cases)) {
    expect_equal(.offsetExponentParams(txt), cases[[txt]], info = txt)
  }
})

test_that("covariate power terms that are not offset exponents are NOT detected", {
  cases <- c(
    # ordinary power on the parameter
    "cl <- exp(lcl) * (WT / 65)^cov_wt_cl",
    # Redhi 2026 berzosertib: WT * (WT / ref)^(e - 1) == ref * (WT / ref)^e
    "cl <- exp(lcl + etalcl) * WT * (WT / 72.4)^(cov_wt_cl - 1)",
    "cl <- WT * (WT / 72.4)^(cov_wt_cl - 1) * exp(lcl + etalcl)",
    "cl <- exp(lcl) * (WT * (WT / 72.4)^(cov_wt_cl - 1))",
    "cl <- exp(lcl) * WT * (WT / 72.4)^(-1 + cov_wt_cl)",
    # a covariate effect as the BASE of a power (Gibiansky 2022, Yao 2018)
    "cl <- exp(lcl) * cov_sexm_cl^(1 - SEXF)",
    "cl <- exp(lcl) * cov_race_cl^(1 - RACE_WHITE)",
    # an offset on something that is not a covariate effect
    "x <- (WT / 65)^(1 + hill)",
    "x <- 1.2^(1 - alpha)",
    # an exponent that is a sum of two effects, or a slope on a covariate
    "cl <- exp(lcl) * (WT / 65)^(cov_wt_cl + cov_wt_cl_ped)",
    "cl <- exp(lcl) * (WT / 65)^(1 + cov_wt_cl * PED)"
  )
  for (txt in cases) {
    expect_equal(.offsetExponentParams(txt), character(0), info = txt)
  }
})

test_that("a model with an offset covariate exponent is an error", {
  bad <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1;   label("Clearance (CL, L/day)")
      lvc <- 1;   label("Central volume (Vc, L)")
      cov_wt_cl <- -0.313; label("Power exponent of body weight on per-kg CL (unitless)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) * (WT / 65)^(1 + cov_wt_cl)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  hit <- res[res$category == "offset_covariate_exponent", ]
  expect_equal(nrow(hit), 1L)
  expect_equal(hit$severity[[1]], "error")
  expect_equal(hit$name[[1]], "cov_wt_cl")
  expect_true(grepl("(WT/65)^(1 + cov_wt_cl)", hit$message[[1]], fixed = TRUE))
  expect_true(grepl("cov_wt_cl <- 1 + (-0.313)", hit$suggestion[[1]], fixed = TRUE))
})

test_that("the Redhi form and a plain exponent raise no offset issue", {
  ok <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1;   label("Clearance (CL, L/day)")
      lvc <- 1;   label("Central volume (Vc, L)")
      cov_wt_cl <- 0.75; label("Power exponent of body weight on CL (unitless)")
      cov_wt_vc <- 1 + (-0.233); label("Power exponent of body weight on Vc (unitless)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) * WT * (WT / 72.4)^(cov_wt_cl - 1)
      vc <- exp(lvc) * (WT / 65)^cov_wt_vc
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(ok, verbose = FALSE))
  expect_equal(nrow(res[res$category == "offset_covariate_exponent", ]), 0L)
})

test_that("no shipped model offsets a covariate exponent", {
  bodies <- Filter(Negate(is.null), .modelBlocks())
  expect_gt(length(bodies), 100L)
  # The Redhi form must be in the walked set, or the negative case above is
  # not what keeps it out of the offenders.
  expect_true("Redhi_2026_berzosertib_human" %in% names(bodies))
  offenders <- character(0)
  for (nm in names(bodies)) {
    for (h in nlmixr2lib:::.offsetExponentOffenders(bodies[[nm]])) {
      offenders <- c(offenders, paste0(nm, ": ", h$expr))
    }
  }
  expect_equal(offenders, character(0))
})

# nolint end

test_that(".checkCentralConcentrationName fires in BOTH directions", {
  # A one-sided check passes on exactly the swap that motivated this one:
  # `Venisse_2008_caspofungin` had `Cc <- log(candida + 1)` (a fungal burden)
  # and `cc <- central / vc` (the drug), distinguishable only by letter case.
  # Checking only "is a central/vc named Cc?" misses it, because `cc` is not
  # `Cc`; checking only "is Cc a concentration?" misses a plain rename. So both
  # directions are asserted here, and so is each legitimate exemption.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  run <- function(lines) {
    ui <- list(lstExpr = lapply(lines, function(x) str2lang(x)))
    nlmixr2lib:::.checkCentralConcentrationName(ui, conv)
  }

  # (1) plain central/vc under another name, with Cc unused -> error
  r <- run(c("Cp <- central / vc", "Cp ~ prop(propSd)"))
  expect_equal(nrow(r), 1L)
  expect_equal(r$name, "Cp")
  expect_equal(r$severity, "error")

  # (2) `Cc` that is not a central concentration at all -> error
  r <- run(c("cc <- central / vc", "Cc <- log(candida + 1)"))
  expect_true("Cc" %in% r$name[r$severity == "error"])
  # ...and the drug concentration is reported too: `cc` is not `Cc`.
  expect_true("cc" %in% r$name)

  # (3) the canonical arrangement -> clean
  expect_equal(nrow(run(c("Cc <- central / vc", "Cc ~ prop(propSd)"))), 0L)

  # (4) EXEMPTION: a second central quantity beside a defined `Cc` keeps its
  #     own name (Duke_2024_cefazolin: unbound beside total).
  expect_equal(nrow(run(c("Cunbound <- central / vc", "Cc <- (complex + central) / vc"))), 0L)

  # (5) EXEMPTION: a SCALED derivation is a different quantity, not a rename.
  expect_equal(nrow(run(c("Cc <- central / vc", "Cu <- central / vc * fu"))), 0L)

  # (6) multi-analyte: the suffix follows the state.
  expect_equal(nrow(run(c("Cc_rtv <- central_rtv / vc_rtv"))), 0L)
  expect_true("crtv" %in% run(c("crtv <- central_rtv / vc_rtv"))$name)

  # (7) `Cc` reached through an alias still counts as a concentration.
  expect_equal(nrow(run(c("ctot <- central / vc", "Cc <- ctot"))), 0L)

  # (8) a linCmt() solved model satisfies the rule.
  expect_equal(nrow(run(c("Cc <- linCmt()"))), 0L)
})

# ---------------------------------------------------------------------------
# prob_<endpoint> landmark exposure-response probability outputs
#
# Operator ruling 2026-09-11: the `prob_<endpoint>` SHAPE is canonical, so a
# landmark ER model with no ODE state and no concentration output no longer
# needs its endpoint hand-added to data-raw/registers/compartments/.
# These tests pin the shape, and -- just as importantly -- pin that the check
# was NOT blanket-weakened for outputs that are genuinely non-canonical.
# ---------------------------------------------------------------------------

# Build a no-PK-layer logistic ER model whose single output is `out`, shaped
# after Chen_2025_hemoporfin_patient_rating (exposure enters as a covariate
# column; the residual is a placeholder because the source likelihood is
# Bernoulli).
.erProbModel <- function(out) {
  body <- sprintf(
    "{
      description <- 'Landmark exposure-response'
      reference <- 'R'
      units <- list(time = 'h', dosing = 'mg', concentration = 'mg/L')
      ini({
        logit_ref <- -12.9; label('Logit intercept (unitless logit)')
        cov_auc_hemo_logit <- 0.981; label('Log-odds per unit exposure (mL/(ug*h))')
        addSd_%s <- fixed(0.001); label('Placeholder additive residual SD')
      })
      model({
        logit_ep <- logit_ref + cov_auc_hemo_logit * AUC_HEMO
        %s <- expit(logit_ep)
        %s ~ add(addSd_%s)
      })
    }",
    out,
    out,
    out,
    out
  )
  eval(parse(text = paste0("function() ", body)))
}

.erObsIssues <- function(out) {
  res <- suppressWarnings(
    checkModelConventions(.erProbModel(out), verbose = FALSE)
  )
  res[res$category == "observation", ]
}

test_that("a prob_<endpoint> single output raises no observation issue", {
  # Registered endpoint (has its own H3 entry) and, more importantly,
  # endpoints that are NOT registered -- those are what the shape rule buys.
  for (nm in c("prob_roc", "prob_patient_rating", "prob_almost_cured", "prob_aeg35", "prob_significant_improvement")) {
    expect_equal(nrow(.erObsIssues(nm)), 0L, info = nm)
  }
})

test_that("the shape accepts a brand-new endpoint with no register entry", {
  # The whole point of the ruling: a future ER extraction must pass without a
  # register edit. Guard with a name deliberately absent from the register.
  expect_false(
    "prob_brand_new_endpoint42" %in%
      nlmixr2lib:::.nlmixr2libConventions()$compartments
  )
  expect_equal(nrow(.erObsIssues("prob_brand_new_endpoint42")), 0L)
})

test_that("a non-canonical single output still warns (check not weakened)", {
  # Regression guard: accepting prob_* must not accept anything else.
  for (nm in c("probability", "pRob_roc", "myEndpoint", "response_rate")) {
    iss <- .erObsIssues(nm)
    expect_equal(nrow(iss), 1L, info = nm)
    expect_equal(iss$severity[[1]], "warning", info = nm)
    expect_match(iss$message[[1]], "is not canonical", info = nm)
  }
})

.paperSpecificObsModel <- function(declare = NULL, pattern = NULL) {
  decl <- ""
  if (!is.null(declare)) {
    decl <- sprintf("paper_specific_compartments <- %s", deparse(declare))
  }
  pat <- ""
  if (!is.null(pattern)) {
    pat <- sprintf("paper_specific_compartment_pattern <- %s", deparse(pattern))
  }
  body <- sprintf(
    "{
      description <- 'Algebraic MBMA effect-size output'
      reference <- 'R'
      units <- list(time = 'week', dosing = 'MET-min/week', concentration = 'SD/SD')
      %s
      %s
      paper_specific_parameters <- 'beta1_exercise'
      covariateData <- list(
        DOSE_EXERCISE_METMINWK = list(
          description = 'Weekly exercise dose', units = 'MET-min/week',
          type = 'continuous', reference_category = NULL, notes = 'n',
          source_name = 'dose'
        )
      )
      ini({
        beta1_exercise <- 0.002; label('Linear dose-response coefficient (week/min)')
        addSd_bdnf_smd <- fixed(0.001); label('Additive residual SD (unitless)')
      })
      model({
        bdnf_smd <- beta1_exercise * DOSE_EXERCISE_METMINWK
        bdnf_smd ~ add(addSd_bdnf_smd)
      })
    }",
    decl,
    pat
  )
  eval(parse(text = paste0("function() ", body)))
}

.paperSpecificObsIssues <- function(...) {
  res <- suppressWarnings(
    checkModelConventions(.paperSpecificObsModel(...), verbose = FALSE)
  )
  res[res$category == "observation", ]
}

test_that("a single output declared paper-specific raises no observation issue", {
  expect_equal(nrow(.paperSpecificObsIssues(declare = "bdnf_smd")), 0L)
  expect_equal(nrow(.paperSpecificObsIssues(pattern = "_smd$")), 0L)
})

test_that("an undeclared non-canonical single output still warns", {
  # Without the declaration (or with a declaration naming something else) the
  # observation check is unchanged.
  for (decl in list(NULL, "depression_smd")) {
    iss <- .paperSpecificObsIssues(declare = decl)
    expect_equal(nrow(iss), 1L)
    expect_equal(iss$name[[1]], "bdnf_smd")
    expect_equal(iss$severity[[1]], "warning")
    expect_match(iss$message[[1]], "is not canonical")
  }
  iss <- .paperSpecificObsIssues(pattern = "^smd_")
  expect_equal(nrow(iss), 1L)
})

test_that("malformed prob_ spellings are still flagged", {
  # Trailing underscore, doubled underscore and a capitalised endpoint token
  # are NOT canonical -- probOutputRegex requires underscore-separated
  # non-empty lowercase tokens.
  for (nm in c("prob_roc_", "prob__roc", "prob_ROC", "prob_Roc")) {
    expect_equal(nrow(.erObsIssues(nm)), 1L, info = nm)
  }
})

test_that("probOutputRegex accepts every prob_ output shipped in the library", {
  # Enumerating test: a newly-added prob_ output that violates the shape
  # fails here rather than silently shipping a convention warning.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  text <- .modelLines()$text
  used <- regmatches(text, regexpr("^\\s+prob_[A-Za-z0-9_]+(?= ~)", text, perl = TRUE))
  used <- sort(unique(trimws(used)))
  expect_gt(length(used), 30L)
  expect_true(
    all(grepl(conv$probOutputRegex, used)),
    info = paste(used[!grepl(conv$probOutputRegex, used)], collapse = ", ")
  )
})

test_that("the prob_ family is an observation form, not a compartment name", {
  # Scoped deliberately: these models carry no ODE state, so the shape must
  # not start licensing `d/dt(prob_x)`.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  expect_false(nlmixr2lib:::.matchesCompartment("prob_brand_new_endpoint42", conv))
  expect_true(nlmixr2lib:::.matchesProbOutput("prob_brand_new_endpoint42", conv))
})

test_that("the model column names the model by how it was supplied", {
  anon <- function() {
    ini({
      lcl <- 1
      propSd <- 0.1
    })
    model({
      cl <- exp(lcl)
      d/dt(central) <- -cl * central
      Cc <- central
      Cc ~ prop(propSd)
    })
  }
  # a bare function carries no name in its closure
  res <- suppressWarnings(checkModelConventions(anon, verbose = FALSE))
  expect_equal(unique(res$model), "<function>")
  # a readModelDb() function carries the model name in its closure
  res <- suppressWarnings(checkModelConventions(readModelDb("PK_1cmt"), verbose = FALSE))
  expect_equal(unique(res$model), "PK_1cmt")
  # an rxUi is named by rxode2; an anonymous one has a NULL modelName
  res <- suppressWarnings(checkModelConventions(nlmixr2est::nlmixr(anon), verbose = FALSE))
  expect_equal(unique(res$model), "anon")
  ui <- rxode2::rxode2(function() {
    ini({
      lcl <- 1
      propSd <- 0.1
    })
    model({
      cl <- exp(lcl)
      d/dt(central) <- -cl * central
      Cc <- central
      Cc ~ prop(propSd)
    })
  })
  expect_null(ui$modelName)
  res <- suppressWarnings(checkModelConventions(ui, verbose = FALSE))
  expect_equal(unique(res$model), "<rxUi>")
})

# Bare expression statements -------------------------------------------------
#
# A continuation line that starts with an operator is its own statement to R
# but part of the equation above to rxode2. The fixture models are in
# helper-bareStatementModels.R.

test_that(".isBareStatement() tells a value from a statement", {
  expect_true(nlmixr2lib:::.isBareStatement(quote(+k21 * peripheral1)))
  expect_true(nlmixr2lib:::.isBareStatement(quote(-6.1 * rmp80 - 2.4 * rmp90)))
  expect_true(nlmixr2lib:::.isBareStatement(quote(x)))
  expect_true(nlmixr2lib:::.isBareStatement(5))
  expect_true(nlmixr2lib:::.isBareStatement("a"))
  expect_true(nlmixr2lib:::.isBareStatement(TRUE))
  expect_true(nlmixr2lib:::.isBareStatement(NULL))
  expect_false(nlmixr2lib:::.isBareStatement(quote(x <- 1)))
  expect_false(nlmixr2lib:::.isBareStatement(quote(Cc ~ prop(propSd))))
  expect_false(nlmixr2lib:::.isBareStatement(quote(if (a > 1) b <- 2)))
  # rxode2 declarations are statements.
  expect_false(nlmixr2lib:::.isBareStatement(quote(linear(INS))))
  expect_false(nlmixr2lib:::.isBareStatement(quote(cmt(depot))))
})

test_that("an operator-led continuation line is an error", {
  res <- suppressWarnings(checkModelConventions(.bsContinuationModel, verbose = FALSE))
  hit <- res[res$category == "bare_statement", , drop = FALSE]
  expect_identical(nrow(hit), 1L)
  expect_identical(hit$severity, "error")
  expect_identical(hit$name, "+q/vc * central")
  expect_true(startsWith(hit$message, "`+q/vc * central` is a statement of its own in model(): a value,"))
})

test_that(".bareStatementsIn() looks inside braces, if/else, for and while bodies", {
  # Built from text: the mix of braced and unbraced bodies is the point, and
  # the style linter would reject it as code.
  stmts <- as.list(str2lang(paste(
    "{",
    "a <- 1",
    "if (x > 1) { b <- 2; +c } else if (x > 0) -d else { e <- 3 }",
    "for (i in 1:2) { f }",
    "while (FALSE) g <- 1",
    "{ 7 }",
    "}",
    sep = "\n"
  )))[-1]
  found <- vapply(nlmixr2lib:::.bareStatementsIn(stmts), deparse, character(1))
  expect_identical(found, c("+c", "-d", "f", "7"))
})

test_that("an operator-led continuation line inside an if block is an error", {
  res <- suppressWarnings(checkModelConventions(.bsIfBlockModel, verbose = FALSE))
  hit <- res[res$category == "bare_statement", , drop = FALSE]
  expect_identical(nrow(hit), 1L)
  expect_identical(hit$name, "+0.01")
})

test_that("the operator at the end of the line above passes, and compiles the same", {
  res <- suppressWarnings(checkModelConventions(.bsJoinedModel, verbose = FALSE))
  expect_identical(sum(res$category == "bare_statement"), 0L)
  norm <- function(m) rxode2::rxModelVars(suppressMessages(nlmixr2est::nlmixr(m)))$model[["normModel"]]
  expect_identical(norm(.bsContinuationModel), norm(.bsJoinedModel))
})

# Dose-history compartments -------------------------------------------------
#
# `tad(cmt)`, `podo(cmt)` and their siblings read the doses given into `cmt`.
# When the registry's dosing compartments leave `cmt` out, nothing doses it,
# the function is NA for every subject and every derivative that uses it is
# NaN. The fixture models are in helper-doseTimingModels.R.

.dtCategory <- function(model) {
  res <- suppressWarnings(checkModelConventions(model, verbose = FALSE))
  res[res$category == "dose_timing_compartment", , drop = FALSE]
}

test_that("every dose-history function takes a compartment in the installed rxode2", {
  # The list is rxode2's syntax table, not something rxode2 exports. Parsing
  # each one with a compartment argument fails as soon as rxode2 drops or
  # renames one, and the dosenum() control shows the parser does refuse a
  # compartment where the function takes none. The parser's message for that
  # refusal depends on what it parsed before in the session, as in the test
  # below.
  for (fn in nlmixr2lib:::.doseTimingFunctions) {
    mv <- tryCatch(
      suppressMessages(rxode2::rxModelVars(paste0("d/dt(depot) <- -depot; x <- ", fn, "(depot)"))),
      error = function(e) e
    )
    expect_false(inherits(mv, "error"), info = fn)
  }
  expect_error(
    suppressMessages(utils::capture.output(
      rxode2::rxModelVars("d/dt(depot) <- -depot; x <- dosenum(depot)")
    )),
    "syntax error|string segment too long"
  )
})

test_that(".doseTimingCalls collects named-compartment calls at any depth", {
  e <- quote({
    a <- podo(stomach) * exp(-k * tad(stomach))
    if (tafd("depot2") > 1) b <- tad() else b <- tlast0(central)
    x[, 1] <- dosenum()
  })
  hits <- nlmixr2lib:::.doseTimingCalls(e)
  expect_equal(
    vapply(hits, paste, character(1), collapse = ":"),
    c("podo:stomach", "tad:stomach", "tafd:depot2", "tlast0:central")
  )
  expect_equal(nlmixr2lib:::.doseTimingCalls(quote(tad())), list())
  expect_equal(nlmixr2lib:::.doseTimingCalls(quote(central)), list())
})

test_that(".doseTimingCalls reads a list of statements, such as ui$lstExpr, in order", {
  stmts <- list(
    quote(a <- tad(depot2)),
    quote(b <- 1),
    quote(if (podo(stomach) > 0) c <- tlast(central))
  )
  expected <- c("tad:depot2", "podo:stomach", "tlast:central")
  hits <- nlmixr2lib:::.doseTimingCalls(stmts)
  expect_identical(vapply(hits, paste, character(1), collapse = ":"), expected)
  # An expression vector is read the same way.
  hits <- nlmixr2lib:::.doseTimingCalls(as.expression(stmts))
  expect_identical(vapply(hits, paste, character(1), collapse = ":"), expected)
  expect_identical(nlmixr2lib:::.doseTimingCalls(list()), list())
  expect_identical(nlmixr2lib:::.doseTimingCalls(NULL), list())
})

test_that(".doseTimingCalls skips an empty first argument and a namespaced call", {
  expect_equal(nlmixr2lib:::.doseTimingCalls(quote(tad(, depot))), list())
  expect_equal(nlmixr2lib:::.doseTimingCalls(quote(rxode2::tad(depot))), list())
  # rxode2 rejects all three spellings in a model, so a model-level fixture
  # cannot carry them; the walker is pinned on bare expressions above. The
  # parser's message depends on what it parsed before in the session:
  # "syntax error" on its own, "string segment too long in rc_dup_str" after
  # some earlier parses. Either way the model is refused.
  for (code in c("x <- rxode2::tad(depot)", "x <- tad(\"depot\")")) {
    expect_error(
      suppressMessages(utils::capture.output(rxode2::rxModelVars(paste0("d/dt(depot) <- -depot; ", code)))),
      "syntax error|string segment too long",
      info = code
    )
  }
  expect_error(
    suppressMessages(utils::capture.output(rxode2::rxModelVars("d/dt(depot) <- -depot; x <- tad(, depot)")))
  )
})

test_that("a model() block that cannot be read is reported, not passed", {
  ui <- new.env()
  makeActiveBinding("lstExpr", function() stop("unparseable"), ui)
  hit <- nlmixr2lib:::.checkDoseTimingCompartments(ui, NULL)
  expect_identical(nrow(hit), 1L)
  expect_identical(hit$category, "dose_timing_compartment")
  expect_identical(hit$severity, "error")
  expect_identical(
    hit$message,
    "The model() block could not be read to check dose-history compartments: unparseable"
  )
})

test_that("a timing read inside an if/else is checked like any other", {
  hit <- .dtCategory(.dtIfElseModel)
  expect_identical(hit$name, "stomach")
  expect_identical(
    hit$message,
    paste0(
      "`tad(stomach)` reads the doses given into 'stomach', which is not a ",
      "dosing compartment (`dosing` declares: depot)."
    )
  )
})

test_that("variables named tad or dose are not dose-history reads", {
  expect_identical(nrow(.dtCategory(.dtShadowNamesModel)), 0L)
})

test_that("a timing read of an undosed compartment is an error (fallback case)", {
  hit <- .dtCategory(.dtStomachModel)
  expect_equal(nrow(hit), 1L)
  expect_equal(hit$severity, "error")
  expect_equal(hit$name, "stomach")
  expect_equal(
    hit$message,
    paste0(
      "`podo(stomach)`, `tad(stomach)` read the doses given into 'stomach', ",
      "which is not a dosing compartment (no `dosing` metadata, so the ",
      "depot/central fallback gives: central)."
    )
  )
  expect_true(grepl("dosing <- c(\"stomach\"", hit$suggestion, fixed = TRUE))
})

test_that("declaring the read compartment in `dosing` clears the error", {
  expect_equal(nrow(.dtCategory(.dtStomachDosedModel)), 0L)
})

test_that("a timing read of depot is covered by the depot/central fallback", {
  ui <- suppressMessages(nlmixr2est::nlmixr(.dtFallbackDepotModel))
  expect_null(ui$meta$dosing)
  expect_equal(nrow(.dtCategory(.dtFallbackDepotModel)), 0L)
})

test_that("bare tad() and podo() name no compartment and are not flagged", {
  expect_equal(nrow(.dtCategory(.dtBareTimingModel)), 0L)
})

test_that("with several dosing compartments only the undeclared one is flagged", {
  hit <- .dtCategory(.dtTwoDepotModel)
  expect_equal(nrow(hit), 1L)
  expect_equal(hit$name, "depot3")
  expect_equal(
    hit$message,
    paste0(
      "`tafd(depot3)` reads the doses given into 'depot3', which is not a ",
      "dosing compartment (`dosing` declares: depot, depot2)."
    )
  )
})

test_that("the message says when `dosing` is empty or there is no fallback", {
  hit <- .dtCategory(.dtEmptyDosingModel)
  expect_equal(hit$name, "stomach")
  expect_true(grepl("(`dosing` is declared empty)", hit$message, fixed = TRUE))

  hit2 <- .dtCategory(.dtNoFallbackModel)
  expect_equal(hit2$name, "stomach")
  expect_true(grepl("no depot or central compartment to fall back to", hit2$message, fixed = TRUE))
})

# Expression walkers ---------------------------------------------------------
#
# An empty argument, as in `x[, 1]`, is a name whose text is "". Bound to a
# variable it errors as soon as the variable is read, so every walker must test
# `e[[i]]` in place. rxode2 model blocks do not carry one today; the walkers
# also run on expressions built outside a model.

test_that("the expression walkers handle an empty argument such as x[, 1]", {
  e <- quote({
    y <- 1 / (1 + exp(-x[, 1]))
    z <- (x[, 1])
  })
  expect_identical(nlmixr2lib:::.assignedNamesIn(e), c("y", "z"))
  expect_identical(nlmixr2lib:::.inverseLogitOffenders(e), "1/(1 + exp(-x[, 1]))")
  # The empty argument is not a symbol.
  expect_identical(nlmixr2lib:::.symbolsIn(quote(x[, 1] + y)), c("+", "[", "x", "y"))
  expect_identical(nlmixr2lib:::.stripParens(quote((x[, 1]))), quote(x[, 1]))
  expect_identical(nlmixr2lib:::.stripParens(quote(f((a), x[, 1]))), quote(f(a, x[, 1])))
})

# Dead states ---------------------------------------------------------------
#
# An ODE state with no input term, no initial condition and no `dosing` entry
# stays at 0 in every simulation. The fixture models are in
# helper-deadStateModels.R.

.dsCategory <- function(model) {
  res <- suppressWarnings(checkModelConventions(model, verbose = FALSE))
  res[res$category == "dead_state", , drop = FALSE]
}

test_that(".additiveTerms and .hasStateFactor split and classify d/dt() terms", {
  terms <- nlmixr2lib:::.additiveTerms(quote(-ka * depot + kin * (1 + e) - (k * (a - depot))))
  expect_identical(terms, list(quote(-ka * depot), quote(kin * (1 + e)), quote(k * (a - depot))))
  expect_true(nlmixr2lib:::.hasStateFactor(quote(-ka * depot), "depot"))
  expect_true(nlmixr2lib:::.hasStateFactor(quote(vmax * depot / (km + depot)), "depot"))
  expect_true(nlmixr2lib:::.hasStateFactor(quote(depot), "depot"))
  # The state inside a difference is not a factor: other - depot can be
  # non-zero when depot is 0.
  expect_false(nlmixr2lib:::.hasStateFactor(quote(k * (other - depot)), "depot"))
  expect_false(nlmixr2lib:::.hasStateFactor(quote(km / depot), "depot"))
  expect_false(nlmixr2lib:::.isInputTerm(quote(-ka * depot), "depot"))
  expect_false(nlmixr2lib:::.isInputTerm(0, "depot"))
  expect_true(nlmixr2lib:::.isInputTerm(quote(ka * other), "depot"))
})

# The signs .signedAdditiveTerms() gives the terms of `e`, in order.
.termSigns <- function(e, aliases = list()) {
  vapply(nlmixr2lib:::.signedAdditiveTerms(e, aliases = aliases), `[[`, integer(1), "sign")
}

test_that(".signedAdditiveTerms gives each term the sign it enters with", {
  # Binary and unary minus down the sum.
  expect_identical(.termSigns(quote(a - b + c)), c(1L, -1L, 1L))
  expect_identical(.termSigns(quote(-(a - b))), c(-1L, 1L))
  # A negated factor inside a product: -ka * depot parses as (-ka) * depot.
  expect_identical(.termSigns(quote(-ka * depot - cl / vc * central)), c(-1L, -1L))
  expect_identical(.termSigns(quote(x + ka * depot * -1)), c(1L, -1L))
  expect_identical(.termSigns(quote(x - ka * depot / (-v))), c(1L, 1L))
  expect_identical(.termSigns(quote(-2 * -ka * depot)), 1L)
  # A sum inside a product shows no sign.
  expect_identical(.termSigns(quote(ka * (a - b))), 1L)
  # A variable assigned once is followed.
  expect_identical(.termSigns(quote(x + loss), list(loss = quote(-ka * depot))), c(1L, -1L))
  expect_identical(
    nlmixr2lib:::.signedAdditiveTerms(quote(a - b))[[2]],
    list(term = quote(b), sign = -1L)
  )
})

test_that("an undeclared second depot of a split dose is a dead state", {
  hit <- .dsCategory(.dsSplitDoseModel)
  expect_identical(hit$name, "depot2")
  expect_identical(hit$severity, "warning")
  expect_identical(
    hit$message,
    paste0(
      "State 'depot2' can never leave 0: every term of its d/dt() vanishes ",
      "when it is 0, it has no non-zero initial condition, and it is not a dosing compartment."
    )
  )
  expect_identical(nrow(.dsCategory(.dsSplitDoseDeclaredModel)), 0L)
})

test_that("an initial condition, an inflow or a production term keeps a state alive", {
  expect_identical(nrow(.dsCategory(.dsAliveModel)), 0L)
})

test_that("an operator-led continuation line counts, as rxode2 compiles it", {
  # R parses `+ q / vc * central` as its own statement; rxode2 joins it to
  # d/dt(peripheral1), which is then fed.
  expect_identical(nrow(.dsCategory(.dsContinuationModel)), 0L)
})

test_that("a constant state that is never dosed is dead", {
  hit <- .dsCategory(.dsConstantZeroModel)
  expect_identical(hit$name, "c2")
})

test_that("powers, zero-at-zero functions, aliases and a zero start do not feed a state", {
  hit <- .dsCategory(.dsFactorFormsModel)
  expect_identical(sort(hit$name), c("aux_alias", "aux_pow", "aux_sqrt", "aux_zero"))
})

test_that(".hasStateFactor() reads powers, zero-at-zero functions and aliases", {
  expect_true(nlmixr2lib:::.hasStateFactor(quote(-ka * aux^2), "aux"))
  expect_true(nlmixr2lib:::.hasStateFactor(quote(aux^gam), "aux"))
  # 0^0 is 1 and 0^-1 is infinite: not factors.
  expect_false(nlmixr2lib:::.hasStateFactor(quote(aux^0), "aux"))
  expect_false(nlmixr2lib:::.hasStateFactor(quote(aux^-1), "aux"))
  for (fn in c("sqrt", "abs", "sin", "tan", "sinh", "tanh", "asin", "atan", "asinh", "atanh", "log1p", "expm1")) {
    expect_true(nlmixr2lib:::.hasStateFactor(call(fn, quote(k * aux)), "aux"), info = fn)
  }
  expect_false(nlmixr2lib:::.hasStateFactor(quote(exp(aux)), "aux"))
  expect_false(nlmixr2lib:::.hasStateFactor(quote(cos(aux)), "aux"))
  aliases <- list(cc2 = quote(ka * aux), cc3 = quote(2 * cc2), other = quote(ka * b))
  expect_true(nlmixr2lib:::.hasStateFactor(quote(-cc2), "aux", aliases))
  expect_true(nlmixr2lib:::.hasStateFactor(quote(cc3), "aux", aliases))
  expect_false(nlmixr2lib:::.hasStateFactor(quote(other), "aux", aliases))
  # Without the alias table the variable is an input.
  expect_false(nlmixr2lib:::.hasStateFactor(quote(-cc2), "aux"))
})

test_that("a model with no compiled equations is reported by the dead-state check", {
  ui <- new.env()
  local_mocked_bindings(rxModelVars = function(...) list(model = c(normModel = "")), .package = "rxode2")
  hit <- nlmixr2lib:::.checkDeadStates(ui, NULL)
  expect_identical(hit$severity, "error")
  expect_identical(
    hit$message,
    "The model could not be read to check for dead states: rxode2 returned no compiled equations"
  )
})

test_that("a model that cannot be read is reported by the dead-state check", {
  hit <- nlmixr2lib:::.checkDeadStates(new.env(), NULL)
  expect_identical(nrow(hit), 1L)
  expect_identical(hit$category, "dead_state")
  expect_identical(hit$severity, "error")
  expect_true(startsWith(hit$message, "The model could not be read to check for dead states: "))
})

# A one-compartment model whose clearance is `clLine`, with an ADA_TITER entry
# carrying `negativeValue` (NULL omits the field).
.crCheckModel <- function(clLine, negativeValue, extraIni = NULL, extraModel = NULL) {
  ada <- list(description = "ADA titre", units = "(reciprocal dilution)", type = "continuous")
  if (!is.null(negativeValue)) {
    ada$negative_value <- negativeValue
  }
  iniLines <- c(
    list(quote(lcl <- 1), quote(lvc <- 3), quote(cov_ada_cl <- 0.03)),
    extraIni,
    list(quote(etalcl ~ 0.1), quote(propSd <- 0.1))
  )
  modelLines <- c(
    extraModel,
    list(
      clLine,
      quote(vc <- exp(lvc)),
      quote(d / dt(central) <- -cl / vc * central),
      quote(Cc <- central / vc),
      quote(Cc ~ prop(propSd))
    )
  )
  fbody <- call(
    "{",
    quote(description <- "test"),
    quote(reference <- "test"),
    quote(units <- list(time = "day", dosing = "mg", concentration = "mg/L")),
    call("<-", as.name("covariateData"), call("list", ADA_TITER = as.call(c(as.name("list"), ada)))),
    call("ini", as.call(c(as.name("{"), iniLines))),
    call("model", as.call(c(as.name("{"), modelLines)))
  )
  eval(call("function", as.pairlist(alist()), fbody))
}

.crRefIssues <- function(f) {
  res <- suppressWarnings(checkModelConventions(f, verbose = FALSE))
  res[res$category == "covariate-reference", , drop = FALSE]
}

test_that("a titre effect must be neutral at its negative_value", {
  logForm <- quote(cl <- exp(lcl + etalcl) * (1 + cov_ada_cl * log(ADA_TITER)))
  expect_equal(nrow(.crRefIssues(.crCheckModel(logForm, 1))), 0L)

  wrong <- .crRefIssues(.crCheckModel(logForm, 0))
  expect_equal(nrow(wrong), 1L)
  expect_equal(wrong$severity, "error")
  expect_match(wrong$message, "not neutral at its negative_value 0")

  missing <- .crRefIssues(.crCheckModel(logForm, NULL))
  expect_equal(nrow(missing), 1L)
  expect_match(missing$message, "no numeric `negative_value`")

  threshold <- quote(cl <- exp(lcl + etalcl) * (1 + cov_ada_cl * (ADA_TITER >= 128)))
  expect_equal(nrow(.crRefIssues(.crCheckModel(threshold, 0))), 0L)
  expect_equal(nrow(.crRefIssues(.crCheckModel(threshold, 256))), 1L)
})

test_that("a titre effect switched off by a gate passes at negative_value", {
  # The rate constant is centred at a titre of 4 but only acts through a pool
  # that the ADA_TITER > 3 gate empties.
  gated <- .crCheckModel(
    quote(cl <- exp(lcl + etalcl) * (1 + pool * koff)),
    0,
    extraIni = list(quote(lkdec <- -1)),
    extraModel = list(
      quote(adaOn <- (ADA_TITER > 3)),
      quote(pool <- adaOn * (3^ADA_TITER / 81)^cov_ada_cl),
      quote(koff <- exp(-exp(lkdec) * (ADA_TITER - 4)))
    )
  )
  expect_equal(nrow(.crRefIssues(gated)), 0L)
})

test_that("an effect whose reference cannot be read is an error", {
  f <- .crCheckModel(quote(cl <- exp(lcl + etalcl) * lgamma(ADA_TITER) * cov_ada_cl), 0)
  res <- .crRefIssues(f)
  expect_true(any(res$severity == "error" & grepl("cannot be read from the equation", res$message)))
})

# ---- covariateData units hold the unit alone ----------------------------------

test_that(".covariateUnitsProblem() accepts units and tokens and rejects prose", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  f <- function(x, register = FALSE) {
    nlmixr2lib:::.covariateUnitsProblem(x, conv, register = register)
  }
  # Controls: a unit alone, or a registered token, is left alone. These are
  # the shapes the library really carries, including the awkward ones a
  # looser rule would break: a space inside the unit, a range-like hyphen
  # inside a chemical formula or an exponent, grouping parentheses, `per`.
  accepted <- c(
    "kg",
    "mL/min/1.73 m^2",
    "10^9 cells/L",
    "ng*h/mL",
    "%",
    "% predicted",
    "10^-3/day",
    "10^-2/day/(mol*day/10^6 cells)",
    "g MgSO4-7H2O",
    "mg/(ng/mL)",
    "log(parasites/uL)",
    "L/h per 70 kg",
    "(binary)",
    "(categorical)",
    "(count)",
    "(score)",
    "(ratio)",
    "(fraction)",
    "(reciprocal dilution)",
    "(unitless)",
    "(not stated)"
  )
  for (u in accepted) {
    expect_identical(f(u), NA_character_, info = u)
  }
  # Strings the library carried before the units were cleaned, each with the
  # reason the rule gives for it.
  rejected <- c(
    "mm (0-100 VAS)" = "a parenthetical after the unit",
    "(count, 0/1/2)" = "parenthesised text that is not a registered token",
    "(SCORE_MMSE units, 0-30 score)" = "parenthesised text that is not a registered token",
    "g/dL as reported by Jang 2019 Table 1 (register canonical unit is g/L)" = "a parenthetical after the unit",
    "reciprocal dilution titre" = "the word 'titre'",
    "titer" = "the word 'titer'",
    "unitless" = "the word 'unitless'",
    "count" = "the word 'count'",
    "points" = "the word 'points'",
    "thoracic segment number" = "the word 'number'",
    "count 0-28" = "a numeric range",
    "mg/dL; see notes" = "punctuation that marks prose",
    "umol/L = uM" = "punctuation that marks prose",
    "mg." = "punctuation that marks prose",
    "mL/min as labelled" = "the word 'as'",
    "1/day in founding models" = "the word 'in'",
    "assay-specific arbitrary scale on the founding assay" = "more than four words",
    " kg" = "leading or trailing whitespace"
  )
  for (u in names(rejected)) {
    expect_identical(f(u), rejected[[u]], info = u)
  }
  expect_identical(f(""), "empty")
  expect_identical(f(NA_character_), "not a single string")
  expect_identical(f(c("kg", "mg")), "not a single string")
  expect_identical(f(70), "not a single string")
  expect_identical(f(NULL), "not a single string")
  # `(model-specific)` is for register entries only: a model knows its unit.
  expect_identical(f("(model-specific)"), "parenthesised text that is not a registered token")
  expect_identical(f("(model-specific)", register = TRUE), NA_character_)
})

test_that("a covariate whose units carry prose is an error, and the bare unit clears it", {
  mk <- function(u) {
    body <- substitute(
      {
        description <- "A"
        reference <- "R"
        units <- list(time = "day", dosing = "mg", concentration = "mg/L")
        covariateData <- list(
          PAIN = list(description = "Pain score", units = U, type = "continuous")
        )
        ini({
          lcl <- 1
          label("Clearance (CL, L/day)")
          lvc <- 1
          label("Volume (V, L)")
          cov_pain_cl <- 0.1
          label("Effect of pain on CL (unitless)")
          propSd <- 0.1
          label("Proportional residual error (fraction)")
        })
        model({
          cl <- exp(lcl) * (PAIN / 50)^cov_pain_cl
          vc <- exp(lvc)
          kel <- cl / vc
          d / dt(central) <- -kel * central
          Cc <- central / vc
          Cc ~ prop(propSd)
        })
      },
      list(U = u)
    )
    f <- function() NULL
    body(f) <- body
    f
  }
  unitsIssues <- function(u) {
    res <- suppressWarnings(checkModelConventions(mk(u), verbose = FALSE))
    res[res$category == "covariates" & res$name == "PAIN" & grepl("not a unit alone", res$message), ]
  }
  bad <- unitsIssues("mm (0-100 VAS)")
  expect_equal(nrow(bad), 1L)
  expect_equal(bad$severity, "error")
  expect_match(bad$message, "a parenthetical after the unit", fixed = TRUE)
  expect_equal(nrow(unitsIssues("mm")), 0L)
  expect_equal(nrow(unitsIssues("(score)")), 0L)
  # NA passed the old "is units missing" test, because nzchar(NA) is TRUE.
  expect_equal(nrow(unitsIssues(NA_character_)), 1L)
})

# nolint start: semicolon_linter, infix_spaces_linter
.stratifiedFixture <- function(extraIni, errorLine) {
  # A sex- and route-stratified one-compartment model; `extraIni` (lines of
  # ini()) and `errorLine` supply the residual-error parameters under test.
  txt <- c(
    "function() {",
    "  description <- 'A'",
    "  reference <- 'R'",
    "  units <- list(time = 'day', dosing = 'mg', concentration = 'mg/L')",
    "  covariateData <- list(",
    "    ROUTE_IV = list(description = '1 = IV, 0 = SC', units = '(binary)', type = 'binary'),",
    "    SEXF = list(description = '1 = female', units = '(binary)', type = 'binary')",
    "  )",
    "  ini({",
    "    lcl_female <- 1; label('Clearance, females (L/day)')",
    "    lcl_male <- 1.2; label('Clearance, males (L/day)')",
    "    lvc_iv <- 1; label('Central volume, IV (L)')",
    "    lvc_sc <- 1.1; label('Central volume, SC (L)')",
    "    etalcl_female ~ 0.09",
    paste0("    ", extraIni),
    "  })",
    "  model({",
    "    cl <- exp(lcl_female * SEXF + lcl_male * (1 - SEXF) + etalcl_female)",
    "    vc <- exp(lvc_iv * ROUTE_IV + lvc_sc * (1 - ROUTE_IV))",
    "    d/dt(central) <- -cl / vc * central",
    "    Cc <- central / vc",
    paste0("    ", errorLine),
    "  })",
    "}"
  )
  eval(parse(text = txt))
}

test_that("stratum-suffixed fixed effects are classified as stratified", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  expect_equal(nlmixr2lib:::.classifyParam("lcl_female", conv), "stratified")
  expect_equal(nlmixr2lib:::.classifyParam("lvc_iv", conv), "stratified")
  expect_equal(nlmixr2lib:::.classifyParam("cl_time_max_mono", conv), "stratified")
  expect_equal(nlmixr2lib:::.classifyParam("lcl_xyz", conv), "log_transformed")
  expect_equal(nlmixr2lib:::.classifyParam("lcl", conv), "canonical_pk")
})

test_that("a stratum-suffixed residual error with a registered level passes", {
  # Both forms: an `err` row used directly, and fixed effects that model()
  # switches into the canonical bare name.
  direct <- .stratifiedFixture(
    "propSd_Cc_iv <- 0.1; label('Proportional SD, IV (fraction)')",
    "Cc ~ prop(propSd_Cc_iv)"
  )
  res <- suppressWarnings(checkModelConventions(direct, verbose = FALSE))
  expect_equal(nrow(res[res$category == "parameter_naming", ]), 0L)

  switched <- .stratifiedFixture(
    c(
      "propSd_Cc_iv <- 0.1; label('Proportional SD (fraction)')",
      "propSd_Cc_sc <- 0.1; label('Proportional SD (fraction)')"
    ),
    c("propSd <- propSd_Cc_iv * ROUTE_IV + propSd_Cc_sc * (1 - ROUTE_IV)", "Cc ~ prop(propSd)")
  )
  res <- suppressWarnings(checkModelConventions(switched, verbose = FALSE))
  expect_equal(nrow(res[res$category == "parameter_naming", ]), 0L)
})

test_that("switched residual SDs pass for every ratified stratifier", {
  # One level pair per stratifier, each switched into the canonical bare SD;
  # a stratifier whose vocabulary stops loading turns its pair into an
  # info-level report.
  pairs <- list(
    sex = c("female", "male"),
    ada = c("ada_pos", "ada_neg"),
    regimen = c("mono", "combo"),
    route = c("iv", "sc"),
    tumour = c("nsclc_squam", "nsclc_nonsquam"),
    study = c("phase1", "phase3"),
    population = c("hv", "patient"),
    assay = c("immuno", "lcms"),
    sampling = c("intensive", "sparse"),
    window = c("early", "late"),
    mixture = c("mix1", "mix2"),
    cycle = c("cycle1", "cycle2")
  )
  for (nm in names(pairs)) {
    p <- paste0("propSd_Cc_", pairs[[nm]])
    fn <- .stratifiedFixture(
      paste0(p, " <- 0.1; label('Proportional SD (fraction)')"),
      c(paste0("propSd <- ", p[1], " * SEXF + ", p[2], " * (1 - SEXF)"), "Cc ~ prop(propSd)")
    )
    res <- suppressWarnings(checkModelConventions(fn, verbose = FALSE))
    expect_equal(res$name[res$category == "parameter_naming"], character(), label = nm)
  }
  # The unratified spelling of a ratified stratifier is still reported.
  fn <- .stratifiedFixture(
    "propSd_Cc_healthy <- 0.1; label('Proportional SD (fraction)')",
    c("propSd <- propSd_Cc_healthy", "Cc ~ prop(propSd)")
  )
  res <- suppressWarnings(checkModelConventions(fn, verbose = FALSE))
  expect_equal(res$severity[res$category == "parameter_naming"], "info")
})

test_that("a residual error with an unregistered level is reported", {
  # As an err row it is a non-canonical residual name (warning); as a
  # switched fixed effect it is reported at severity info.
  direct <- .stratifiedFixture(
    "propSd_Cc_xyz <- 0.1; label('Proportional SD (fraction)')",
    "Cc ~ prop(propSd_Cc_xyz)"
  )
  res <- suppressWarnings(checkModelConventions(direct, verbose = FALSE))
  hit <- res[res$category == "parameter_naming", ]
  expect_equal(hit$name, "propSd_Cc_xyz")
  expect_equal(hit$severity, "warning")

  switched <- .stratifiedFixture(
    c(
      "propSd_Cc_xyz <- 0.1; label('Proportional SD (fraction)')"
    ),
    c("propSd <- propSd_Cc_xyz", "Cc ~ prop(propSd)")
  )
  res <- suppressWarnings(checkModelConventions(switched, verbose = FALSE))
  hit <- res[res$category == "parameter_naming", ]
  expect_equal(hit$name, "propSd_Cc_xyz")
  expect_equal(hit$severity, "info")
  expect_match(hit$message, "registered level", fixed = TRUE)

  # The output token must be one of the model's outputs.
  wrongOutput <- .stratifiedFixture(
    c(
      "propSd_m1_iv <- 0.1; label('Proportional SD (fraction)')"
    ),
    c("propSd <- propSd_m1_iv", "Cc ~ prop(propSd)")
  )
  res <- suppressWarnings(checkModelConventions(wrongOutput, verbose = FALSE))
  expect_equal(res$name[res$category == "parameter_naming"], "propSd_m1_iv")
})

# ---- Parameter registration ---------------------------------------------------

# Every ini() fixed effect must be registered in data-raw/registers/parameters/, by name or
# by a registered stem, or declared by the model as its own. Anything else is
# an error, so a new stem cannot reach the library unregistered.
.registrationFixture <- function(extra) {
  f <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1;   label("Clearance (CL, L/day)")
      lvc <- 1;   label("Central volume (Vc, L)")
      EXTRA <- 0.5; label("Extra parameter under test (unitless)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl) * exp(EXTRA - EXTRA)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  body(f) <- do.call(substitute, list(body(f), list(EXTRA = as.name(extra))))
  f
}

.registrationIssues <- function(extra) {
  res <- suppressWarnings(checkModelConventions(.registrationFixture(extra), verbose = FALSE))
  # Both categories are registration findings: `parameter_collision` is the one
  # a name gets when it is a differently-spelled version of a registered
  # concept, `unregistered_parameter` the one it gets otherwise. A helper that
  # saw only the second reported no issue at all for every colliding name.
  res[res$category %in% c("unregistered_parameter", "parameter_collision"), , drop = FALSE]
}

test_that("registered names and members of registered families pass the registration check", {
  # An exact name, a family member of each kind, a placeholder-heading member,
  # a covariate effect and a stratum-suffixed name.
  for (nm in c(
    "lkkill",
    "lkkill_docetaxel",
    "lhaz_base_os",
    "lhaz_rate",
    "lk0_elimination",
    "lrbase_vegf",
    "lauc50_pbtk",
    "lhaz_time",
    "lkkill_max",
    "lkdeath_lung",
    "lkin_cd4t_pre",
    "lemax_bmax",
    "lhaz_base_measurable",
    "lhaz_base_nonmeasurable",
    "lrbase_target_cd3_bonemarrow",
    "rpg0_os",
    "lcl_liver_influx",
    "cov_wt_cl",
    "lcl_female"
  )) {
    expect_equal(nrow(.registrationIssues(nm)), 0L, info = nm)
  }
})

test_that("an unregistered name is an error", {
  hit <- .registrationIssues("lzqx_rate")
  expect_equal(hit$name, "lzqx_rate")
  expect_equal(hit$severity, "error")
  expect_match(hit$suggestion, "data-raw/registers/parameters/", fixed = TRUE)
})

test_that("a deprecated legacy stem is an error once no model uses it", {
  # `lbl` was migrated to `lrbase`.
  hit <- .registrationIssues("lbl")
  expect_equal(hit$severity, "error")
  # `lkkillmax` was unified to `lkkill_max`; the run-together spelling is not
  # a member of the `lkkill` family, so it is unregistered.
  hit <- .registrationIssues("lkkillmax")
  expect_equal(hit$severity, "error")
})

test_that("a model-family name is registered exactly, never as a stem", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  stems <- nlmixr2lib:::.registeredParameterStems()
  expect_true("k_t1_act" %in% stems$exact)
  expect_true(nlmixr2lib:::.isRegisteredParameterName("k_t1_act", conv, stems))
  expect_false(nlmixr2lib:::.isRegisteredParameterName("k_t1_act_zqx", conv, stems))
  # Another paper's spelling is not compared with a lineage's private name.
  expect_identical(nlmixr2lib:::.parameterNearMiss("kt1act", conv, stems), NA_character_)
  # The two kinds of entry never hold the same name.
  expect_identical(intersect(stems$exact, stems$names), character())
})

test_that("an abbreviated place or a numbered depot is spelled out by the check", {
  spelled <- c(
    vbc = "v_blood or v_brain",
    qbr = "q_brain",
    lka2 = "lka_depot2",
    lka2_sulfadiazine = "lka_depot2_sulfadiazine",
    QKC = "q_kidney",
    vbrain = "v_brain",
    lvliverc = "lv_liver",
    kp_bm = "kp_bone_marrow",
    lkpu_li = "lkpu_liver or lkpu_large_intestine",
    fvki = "fvol_kidney",
    pliv = "kp_liver",
    k_liv_spl = "k_liver_spleen",
    lcl_nonren = "lcl_nonrenal"
  )
  expect_identical(
    vapply(names(spelled), nlmixr2lib:::.spelledOutParameterName, character(1)),
    spelled
  )
})

test_that("a conforming name, or another short form, is not taken for an abbreviated place", {
  # Conforming spellings, accepted short forms, registered numbered names, and
  # the short forms that stand for something other than a place.
  ok <- c(
    "v_blood",
    "lkp_bone_marrow",
    "fvol_kidney",
    "fq_brain",
    "lka_depot2",
    "v_csf",
    "ps_bbb",
    "kp_rbc",
    "v_isf",
    "lcl",
    "lvc",
    "lvp2",
    "lq2",
    "ld1",
    "qgut",
    "psi_max",
    "pbc",
    "k_int",
    "lcl_int",
    "lcl_col",
    "lcl_tfv",
    "k_mu_at2",
    "k_recovery_te",
    "kmu",
    "propSd",
    "cov_wt_cl"
  )
  expect_identical(
    vapply(ok, nlmixr2lib:::.spelledOutParameterName, character(1), USE.NAMES = FALSE),
    rep(NA_character_, length(ok))
  )
})

test_that("every spelled-out form the check proposes passes the check", {
  # Both vocabularies in full, so that an entry added later cannot propose a
  # name that the check then rejects.
  proposals <- vapply(
    c(
      paste0("v_", names(nlmixr2lib:::.abbreviatedPlaces)),
      paste0("v", names(nlmixr2lib:::.abbreviatedPlaceLetters), "c")
    ),
    nlmixr2lib:::.spelledOutParameterName,
    character(1)
  )
  expect_false(anyNA(proposals))
  each <- unlist(strsplit(proposals, " or ", fixed = TRUE), use.names = FALSE)
  expect_identical(
    vapply(each, nlmixr2lib:::.spelledOutParameterName, character(1), USE.NAMES = FALSE),
    rep(NA_character_, length(each))
  )
})

test_that("a new abbreviated name is an error that a declaration does not lift", {
  abbreviated <- function(f) {
    res <- suppressWarnings(checkModelConventions(f, verbose = FALSE))
    res[res$category == "abbreviated_parameter", , drop = FALSE]
  }
  for (nm in c("vbc", "qbr", "lka2_zqx", "kp_bm")) {
    hit <- abbreviated(.registrationFixture(nm))
    expect_identical(hit$name, nm)
    expect_identical(hit$severity, "error")
    expect_match(hit$message, nlmixr2lib:::.spelledOutParameterName(nm), fixed = TRUE)
  }
  declared <- .registrationFixture("vbc")
  body(declared) <- as.call(append(
    as.list(body(declared)),
    quote(paper_specific_parameters <- "vbc"),
    after = 1L
  ))
  expect_identical(abbreviated(declared)$severity, "error")
  expect_identical(nrow(abbreviated(.registrationFixture("v_blood"))), 0L)
})

.issuesOfCategory <- function(f, category) {
  res <- suppressWarnings(checkModelConventions(f, verbose = FALSE))
  res[res$category == category, , drop = FALSE]
}

test_that("a name that leads with a Greek letter is an error that a declaration does not lift", {
  for (nm in c("lam_zqx", "lgam_zqx", "phimax", "alphapop", "lmu12ex", "logiteps_zqx", "rho_zqx")) {
    hit <- .issuesOfCategory(.registrationFixture(nm), "greek_parameter")
    expect_identical(hit$name, nm)
    expect_identical(hit$severity, "error")
  }
  declared <- .registrationFixture("lam_zqx")
  body(declared) <- as.call(append(
    as.list(body(declared)),
    quote(paper_specific_parameters <- "lam_zqx"),
    after = 1L
  ))
  expect_identical(.issuesOfCategory(declared, "greek_parameter")$severity, "error")
  # A registered name is the register's to decide, and a word that only begins
  # like a letter is not one.
  for (nm in c("lalpha", "lamp", "lmtt", "taus_zqx", "muscle_zqx")) {
    expect_identical(nrow(.issuesOfCategory(.registrationFixture(nm), "greek_parameter")), 0L, info = nm)
  }
})

test_that("the letter a name leads with is read with and without its transform prefix", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  expect_identical(
    vapply(
      c("lam_x", "lambda", "lgam_nefa", "logiteps", "probittheta1", "phi1max", "rhomin", "zeta10pop", "ldelta_k"),
      nlmixr2lib:::.greekLedName,
      character(1),
      conv = conv,
      USE.NAMES = FALSE
    ),
    c("lam", "lambda", "gam", "eps", "theta", "phi", "rho", "zeta", "delta")
  )
  expect_identical(
    vapply(
      c("lamp", "lcl", "l", "", "epsx", "gamble_zqx", "alpha_secretase_total", "lbeta_secretase_total", "mux"),
      nlmixr2lib:::.greekLedName,
      character(1),
      conv = conv,
      USE.NAMES = FALSE
    ),
    rep(NA_character_, 9L)
  )
  # Before a capital, an abbreviation is a letter too; fused to lower case, only
  # a letter written in full is.
  expect_identical(
    vapply(
      c(
        "betaAT",
        "lamCD8",
        "epsIFN",
        "llambdap",
        "gammaent",
        "lthetamicf",
        "omegarpop",
        "log10_beta",
        "Omega",
        "Delta_SO2"
      ),
      nlmixr2lib:::.greekLedName,
      character(1),
      conv = conv,
      USE.NAMES = FALSE
    ),
    c("beta", "lam", "eps", "lambda", "gamma", "theta", "omega", "beta", "omega", "delta")
  )
  # Every token is found as itself, so a token added to the list is checked.
  expect_identical(
    vapply(conv$greekLetterTokens, nlmixr2lib:::.greekLedName, character(1), conv = conv, USE.NAMES = FALSE),
    conv$greekLetterTokens
  )
})

test_that("a name biology writes with a Greek letter is not a symbol", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  expect_identical(
    vapply(
      c("beta_cell_mass", "lbeta_cells", "mu_opioid_occupancy", "alpha1_acid_glycoprotein", "kappa_light"),
      nlmixr2lib:::.greekLedName,
      character(1),
      conv = conv,
      USE.NAMES = FALSE
    ),
    rep(NA_character_, 5L)
  )
  # The listed name ends at `_`: a longer word that begins with it is not it.
  expect_identical(nlmixr2lib:::.greekLedName("beta_cellularity", conv), "beta")
  expect_identical(nlmixr2lib:::.greekLedName("mu_opioids_zqx", conv), NA_character_)
  # A drug or analyte whose name begins like a letter, listed or registered.
  expect_identical(nlmixr2lib:::.greekLedName("lbetaine_zqx", conv), NA_character_)
  expect_identical(nlmixr2lib:::.greekLedName("deltamethrin", conv), NA_character_)
  word <- grep("^(alpha|beta|gamma|delta)[a-z]", conv$registeredMetabolites, value = TRUE)[[1L]]
  expect_identical(nlmixr2lib:::.greekLedName(paste0(word, "_zqx"), conv), NA_character_)
  expect_identical(nlmixr2lib:::.greekLedName("betazqx", conv), "beta")
})

.randomEffectFixture <- function(eta) {
  f <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("Clearance (CL, L/day)")
      lvc <- 1; label("Central volume (Vc, L)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
      ETA ~ 0.1
    })
    model({
      cl <- exp(lcl + ETA)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  body(f) <- do.call(substitute, list(body(f), list(ETA = as.name(eta))))
  f
}

test_that("a random effect named for a symbol that no parameter owns is an error", {
  for (nm in c("etaalpha", "etaepsA", "etaldelta", "etaiov_zeta_1")) {
    hit <- .issuesOfCategory(.randomEffectFixture(nm), "greek_parameter")
    expect_identical(hit$name, nm)
    expect_identical(hit$severity, "error")
  }
  expect_identical(nrow(.issuesOfCategory(.randomEffectFixture("etalcl"), "greek_parameter")), 0L)
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  # Read through its parameter: on the `ini()` name, on the back-transformed
  # name, and shared by the stratum values of one.
  expect_identical(nlmixr2lib:::.greekLedRandomEffect("etalalpha", "lalpha", conv), NA_character_)
  expect_identical(nlmixr2lib:::.greekLedRandomEffect("etaalpha", "lalpha", conv), NA_character_)
  expect_identical(
    nlmixr2lib:::.greekLedRandomEffect("etalalpha", c("lalpha_fed", "lalpha_fasted"), conv),
    NA_character_
  )
  expect_identical(nlmixr2lib:::.greekLedRandomEffect("etalalpha", "lcl", conv), "alpha")
  # The level of a between-study or between-occasion effect is not its stem.
  expect_identical(nlmixr2lib:::.greekLedRandomEffect("eta_study_llambda", "lhaz_time", conv), "lambda")
  expect_identical(nlmixr2lib:::.greekLedRandomEffect("eta_isv_alpha", "lkdecay", conv), "alpha")
  expect_identical(nlmixr2lib:::.greekLedRandomEffect("eta_study_lalpha", "lalpha", conv), NA_character_)
  expect_identical(nlmixr2lib:::.greekLedRandomEffect("etaiov_lalpha_1", "lalpha", conv), NA_character_)
  expect_identical(nlmixr2lib:::.greekLedRandomEffect("etalbeta_2", "lbeta", conv), NA_character_)
  expect_identical(nlmixr2lib:::.greekLedRandomEffect("eta", "lcl", conv), NA_character_)
})

test_that("the RECIST measurability levels are registered stratum levels", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  expect_identical(
    unname(conv$stratumLevels[c("measurable", "nonmeasurable")]),
    c("measurability", "measurability")
  )
})

test_that("an unregistered name that is a source alias names the canonical", {
  # `keo` is a source alias of `ke0` / `lke0`; `lkeo` is its log form.
  hit <- .registrationIssues("lkeo")
  expect_equal(hit$severity, "error")
  expect_match(hit$message, "the registered 'ke0' spelled differently", fixed = TRUE)
})

test_that("thetas rxode2 generates for a likelihood are not checked for registration", {
  # A `~ binom()` endpoint adds a theta named `rx.<endpoint>.binom` to iniDf.
  res <- suppressWarnings(checkModelConventions("Riggs_2012_albinterferon_svr_gt1", verbose = FALSE))
  hit <- res[res$category == "unregistered_parameter", , drop = FALSE]
  expect_false(any(startsWith(hit$name, "rx.")))
  expect_false(any(hit$severity == "error"))
})

test_that("placeholder headings register exactly the members they admit", {
  pat <- nlmixr2lib:::.parameterPlaceholderPattern
  expect_true(grepl(pat("rpg0_<sub>"), "rpg0_os"))
  expect_false(grepl(pat("rpg0_<sub>"), "rpg0"))
  expect_true(grepl(pat("kpu<n>"), "kpu12"))
  expect_false(grepl(pat("kpu<n>"), "kpux"))
  expect_true(grepl(pat("lk_<organ>_central"), "lk_liver_central"))
  expect_false(grepl(pat("lk_<organ>_central"), "lk_central"))
  # A placeholder glued to letters would admit nearly anything; it registers nothing.
  expect_identical(pat("f<analyte>"), NA_character_)
  expect_identical(pat("fdar0 ... fdar8"), NA_character_)
  expect_identical(pat("lcl"), NA_character_)
})

test_that("no model file abbreviates a place in a parameter name", {
  # Reads every model file, so it stays out of CRAN runs.
  skip_on_cran()
  used <- unique(.modelIniNames()$name)
  spelled <- vapply(
    used,
    nlmixr2lib:::.spelledOutParameterName,
    character(1),
    stems = nlmixr2lib:::.registeredParameterStems()
  )
  expect_identical(spelled[!is.na(spelled)], stats::setNames(character(0), character(0)))
})

test_that("every unregistered name a model file uses is declared by that model", {
  # Reads every model file, so it stays out of CRAN runs.
  skip_on_cran()
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  stems <- nlmixr2lib:::.registeredParameterStems()
  onDisk <- .modelIniNames()
  used <- unique(onDisk$name)
  unregistered <- used[!vapply(used, nlmixr2lib:::.isRegisteredParameterName, logical(1), conv = conv, stems = stems)]
  unregistered <- setdiff(unregistered, names(conv$renamedParameters))
  # A model declares a name as its own mechanism's, which the check accepts at
  # info severity. Declarations are per model, so this works on
  # (model, name) pairs: a name declared by one model is still a finding when
  # another uses it bare.
  decl <- nlmixr2lib:::.paperSpecificDeclarations(.modelExprs())
  declared <- paste(decl$names$model, decl$names$name, sep = "\r")
  pairs <- onDisk[onDisk$name %in% unregistered, , drop = FALSE]
  pairs <- pairs[!(paste(pairs$model, pairs$name, sep = "\r") %in% declared), , drop = FALSE]
  if (nrow(decl$patterns) && nrow(pairs)) {
    byModel <- split(decl$patterns$pattern, decl$patterns$model)
    keep <- !vapply(
      seq_len(nrow(pairs)),
      function(i) {
        pats <- byModel[[pairs$model[[i]]]]
        length(pats) > 0L && any(vapply(pats, function(p) grepl(p, pairs$name[[i]]), logical(1)))
      },
      logical(1)
    )
    pairs <- pairs[keep, , drop = FALSE]
  }
  # Unregistered and undeclared: register the stem, declare it in the model,
  # or rename it.
  newNames <- sort(unique(pairs$name))
  expect_identical(
    newNames,
    character(0),
    info = paste(
      "Unregistered:",
      paste(unique(pairs$model[pairs$name %in% newNames]), collapse = ", ")
    )
  )
})
# nolint end

test_that("a model may cite several sources", {
  # A model whose analysis is reported twice -- a journal paper and the FDA
  # review of the same fit -- carries both citations, each its own element.
  two_refs <- function() {
    description <- "A"
    reference <- c("Author A. Paper. J Pharmacokinet 2020;1:1-9.", "FDA. Review of NDA 000000.")
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("Clearance (L/day)")
      lvc <- 1; label("Central volume (L)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      d/dt(central) <- -(cl / vc) * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  ui <- rxode2::rxode2(two_refs)
  # rxode2 keeps the vector whole: an article renders every citation it holds.
  expect_equal(
    as.list(ui$meta)$reference,
    c("Author A. Paper. J Pharmacokinet 2020;1:1-9.", "FDA. Review of NDA 000000.")
  )
  res <- suppressWarnings(checkModelConventions(two_refs, verbose = FALSE))
  expect_equal(nrow(res[res$name == "reference", ]), 0L)
  expect_false(any(res$severity == "error"))

  # NA is how a citation a script could not look up arrives; `nzchar(NA)` is
  # TRUE, so it would otherwise pass as a filled-in citation.
  for (bad in list(NA_character_, c("Author A. Paper. J Pharmacokinet 2020;1:1-9.", NA_character_), character(0))) {
    probe <- two_refs
    body(probe)[[3]] <- bquote(reference <- .(bad))
    rows <- suppressWarnings(checkModelConventions(probe, verbose = FALSE))
    rows <- rows[rows$name == "reference", ]
    expect_equal(nrow(rows), 1L)
    expect_equal(rows$severity, "error")
    expect_match(rows$message, "missing or empty")
  }

  # An empty element is a citation that was never filled in.
  one_blank <- function() {
    description <- "A"
    reference <- c("Author A. Paper. J Pharmacokinet 2020;1:1-9.", "")
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("Clearance (L/day)")
      lvc <- 1; label("Central volume (L)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      d/dt(central) <- -(cl / vc) * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  blank_rows <- suppressWarnings(checkModelConventions(one_blank, verbose = FALSE))
  blank_rows <- blank_rows[blank_rows$name == "reference", ]
  expect_equal(nrow(blank_rows), 1L)
  expect_equal(blank_rows$severity, "error")
  expect_match(blank_rows$message, "missing or empty")

  # The same source listed twice is a copy-paste, not a second source.
  same_twice <- function() {
    description <- "A"
    reference <- c("Author A. Paper. J Pharmacokinet 2020;1:1-9.", "Author A. Paper. J Pharmacokinet 2020;1:1-9.")
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("Clearance (L/day)")
      lvc <- 1; label("Central volume (L)")
      propSd <- 0.1; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      d/dt(central) <- -(cl / vc) * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  dup_rows <- suppressWarnings(checkModelConventions(same_twice, verbose = FALSE))
  dup_rows <- dup_rows[dup_rows$name == "reference", ]
  expect_equal(nrow(dup_rows), 1L)
  expect_equal(dup_rows$severity, "error")
  expect_match(dup_rows$message, "same citation twice")
})

# A one-compartment model whose clearance is `clLine`, with one covariateData
# entry `entry` for covariate `cov`.
.crEntryModel <- function(clLine, cov, entry, extraIni = list(quote(cov_eff <- 0.5))) {
  iniLines <- c(list(quote(lcl <- 1), quote(lvc <- 3)), extraIni, list(quote(etalcl ~ 0.1), quote(propSd <- 0.1)))
  modelLines <- list(
    clLine,
    quote(vc <- exp(lvc)),
    quote(d / dt(central) <- -cl / vc * central),
    quote(Cc <- central / vc),
    quote(Cc ~ prop(propSd))
  )
  cd <- call("list")
  cd[[cov]] <- as.call(c(as.name("list"), entry))
  fbody <- call(
    "{",
    quote(description <- "test"),
    quote(reference <- "test"),
    quote(units <- list(time = "day", dosing = "mg", concentration = "mg/L")),
    call("<-", as.name("covariateData"), cd),
    call("ini", as.call(c(as.name("{"), iniLines))),
    call("model", as.call(c(as.name("{"), modelLines)))
  )
  eval(call("function", as.pairlist(alist()), fbody))
}

.crWt <- list(description = "Body weight", units = "kg", type = "continuous")

test_that("an unreadable effect passes only with a no_reference reason, and a readable one must not carry it", {
  odd <- quote(cl <- exp(lcl + etalcl) * lgamma(WT) * cov_eff)
  expect_equal(nrow(.crRefIssues(.crEntryModel(odd, "WT", .crWt))), 1L)
  declared <- c(.crWt, list(no_reference = "Physiological input with no reference."))
  expect_equal(nrow(.crRefIssues(.crEntryModel(odd, "WT", declared))), 0L)

  readable <- quote(cl <- exp(lcl + etalcl) * (WT / 70)^cov_eff)
  expect_equal(nrow(.crRefIssues(.crEntryModel(readable, "WT", .crWt))), 0L)
  stale <- .crRefIssues(.crEntryModel(readable, "WT", declared))
  expect_equal(nrow(stale), 1L)
  expect_match(stale$message, "declares `no_reference`, but every effect")

  empty <- .crRefIssues(.crEntryModel(odd, "WT", c(.crWt, list(no_reference = " "))))
  expect_true(any(grepl("non-empty reason string", empty$message)))
})

test_that("covariateData entries hold only known fields and no stored continuous reference", {
  readable <- quote(cl <- exp(lcl + etalcl) * (WT / 70)^cov_eff)
  legacy <- .crRefIssues(.crEntryModel(readable, "WT", c(.crWt, list(reference_value = 70))))
  expect_equal(nrow(legacy), 1L)
  expect_match(legacy$message, "unknown field `reference_value`")
  expect_match(legacy$suggestion, "default_value")

  refcat <- .crRefIssues(.crEntryModel(readable, "WT", c(.crWt, list(reference_category = "70 kg"))))
  expect_equal(nrow(refcat), 1L)
  expect_match(refcat$message, "has a `reference_category`")

  expect_equal(nrow(.crRefIssues(.crEntryModel(readable, "WT", c(.crWt, list(default_value = 70))))), 0L)
  badDefault <- .crRefIssues(.crEntryModel(readable, "WT", c(.crWt, list(default_value = "70 kg"))))
  expect_match(badDefault$message, "default_value must be one finite number")

  notTitre <- .crRefIssues(.crEntryModel(readable, "WT", c(.crWt, list(negative_value = 0))))
  expect_match(notTitre$message, "is not a titre covariate")
})

test_that("a covariate that is neither canonical nor an alias does not break the reference check", {
  f <- .crEntryModel(
    quote(cl <- exp(lcl + etalcl) * (ZZ_NOT_REGISTERED / 70)^cov_eff),
    "ZZ_NOT_REGISTERED",
    list(description = "Unregistered", units = "kg", type = "continuous")
  )
  expect_no_error(res <- .crRefIssues(f))
  expect_equal(nrow(res), 0L)
})

test_that("the retired covariate-effect prefix is an error that names the replacement", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  retired <- c(
    e_wt_cl = "cov_wt_cl",
    le_wt_cl = "lcov_wt_cl",
    etae_wt_cl = "etacov_wt_cl",
    etaiov_e_wt_cl_1 = "etaiov_cov_wt_cl_1",
    etale_wt_cl = "etalcov_wt_cl",
    e_sexf = "cov_sexf",
    e_drug_emax = "cov_drug_emax"
  )
  for (nm in names(retired)) {
    iss <- nlmixr2lib:::.checkRetiredCovEffectPrefix(nm, conv)
    expect_equal(iss$severity, "error", info = nm)
    expect_equal(
      iss$suggestion,
      sprintf(
        "Rename to '%s'. If it is not a covariate effect, use a name that does not start with 'e_'.",
        retired[[nm]]
      ),
      info = nm
    )
  }
  for (nm in c("cov_wt_cl", "lcov_wt_cl", "le0", "emax", "e0", "lec50", "e_kill", "le_renal", "etale_renal")) {
    expect_equal(nrow(nlmixr2lib:::.checkRetiredCovEffectPrefix(nm, conv)), 0L, info = nm)
  }
})

test_that("piping recognises a new covariate effect as an estimated parameter", {
  mod <- function() {
    ini({
      lcl <- 1
      lvc <- 3
      propSd <- 0.3
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  ui <- suppressMessages(rxode2::rxode2(mod))
  piped <- suppressMessages(rxode2::model(ui, cl <- exp(lcl) * (WT / 70)^cov_wt_cl))
  expect_true("cov_wt_cl" %in% piped$iniDf$name)
  expect_equal(piped$allCovs, "WT")
})

.logScaleResidualIssues <- function(mod) {
  nlmixr2lib:::.checkLogScaleResidual(
    nlmixr2est::nlmixr(mod),
    nlmixr2lib:::.nlmixr2libConventions()
  )
}

test_that("a residual SD labelled as log-scale is an error in prop()", {
  mod <- function() {
    ini({
      lcl <- 1
      lvc <- 3
      propSd <- 0.3; label("Residual SD, additive on log-transformed concentrations (unitless)")
    })
    model({
      cl <- exp(lcl); vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  iss <- .logScaleResidualIssues(mod)
  expect_equal(iss$name, "propSd")
  expect_equal(iss$category, "log_scale_residual")
  expect_equal(iss$severity, "error")
})

test_that("a log-scale residual SD is accepted in lnorm() and propT()", {
  mod <- function() {
    ini({
      lcl <- 1
      lvc <- 3
      expSd <- 0.3; label("Residual SD on the log scale (unitless)")
      propSd <- 0.1; label("Residual SD proportional to the log-transformed prediction (unitless)")
    })
    model({
      cl <- exp(lcl); vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ lnorm(expSd) + propT(propSd)
    })
  }
  expect_equal(nrow(.logScaleResidualIssues(mod)), 0L)
})

test_that("the log-scale residual check copes with a sum of thousands of terms", {
  sum5000 <- str2lang(paste(c("total <- 0", rep("x", 5000)), collapse = " + "))
  ui <- list(
    iniDf = data.frame(name = "propSd", label = "Residual SD on the log scale (unitless)"),
    lstExpr = list(sum5000, quote(total ~ prop(propSd)))
  )
  iss <- nlmixr2lib:::.checkLogScaleResidual(ui, nlmixr2lib:::.nlmixr2libConventions())
  expect_equal(iss$name, "propSd")
  expect_equal(iss$category, "log_scale_residual")
})

test_that("a model with a sum of hundreds of terms is checked at a low nesting limit", {
  mod <- function() {
    ini({
      lcl <- 1; label("Clearance (L/hr)")
      lvc <- 3; label("Central volume (L)")
      propSd <- 0.3; label("Proportional residual error (fraction)")
    })
    model({
      cl <- exp(lcl); vc <- exp(lvc)
      total <- TERMS
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  terms <- str2lang(paste(rep("vc", 600), collapse = " + "))
  body(mod) <- do.call(substitute, list(body(mod), list(TERMS = terms)))
  ui <- suppressMessages(nlmixr2est::nlmixr(mod))
  old <- options(expressions = 1000)
  on.exit(options(old))
  expect_s3_class(suppressWarnings(checkModelConventions(ui, verbose = FALSE)), "data.frame")
  expect_equal(getOption("expressions"), 1000L)
})

test_that("prop() beside lnorm() is part of the log-scale SD", {
  mod <- function() {
    ini({
      lcl <- 1
      lvc <- 3
      expSd <- 0.3; label("Residual SD on the log scale (unitless)")
      propSd <- 0.1; label("Residual SD on the log scale per unit concentration (L/mg)")
    })
    model({
      cl <- exp(lcl); vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ lnorm(expSd) + prop(propSd)
    })
  }
  expect_equal(nrow(.logScaleResidualIssues(mod)), 0L)
})

test_that("a plain proportional residual SD, labelled or not, is not reported", {
  mod <- function() {
    ini({
      lcl <- 1
      lvc <- 3
      propSd <- 0.3; label("Proportional residual error (fraction)")
      propSd_m1 <- 0.2
    })
    model({
      cl <- exp(lcl); vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc_m1 <- 0.5 * Cc
      Cc ~ prop(propSd)
      Cc_m1 ~ prop(propSd_m1)
    })
  }
  expect_equal(nrow(.logScaleResidualIssues(mod)), 0L)
})

test_that("a log-scale residual SD is found behind the variable that selects it", {
  mod <- function() {
    ini({
      lcl <- 1
      lvc <- 3
      propSd_Cc_hv <- 0.3; label("Residual SD, additive on the log scale, healthy (unitless)")
      propSd_Cc_patient <- 0.4; label("Proportional residual error, patients (fraction)")
    })
    model({
      cl <- exp(lcl); vc <- exp(lvc)
      propSd_i <- propSd_Cc_hv * DIS_HEALTHY + propSd_Cc_patient * (1 - DIS_HEALTHY)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd_i)
    })
  }
  iss <- .logScaleResidualIssues(mod)
  expect_equal(iss$name, "propSd_Cc_hv")
  expect_equal(iss$severity, "error")
})

test_that("the log-scale wording is matched, and its negations are not", {
  hit <- function(x) {
    grepl(nlmixr2lib:::.logScaleResidualPattern, x, ignore.case = TRUE, perl = TRUE)
  }
  expect_equal(
    hit(c(
      "SD on the log scale",
      "log-additive error",
      "additive on ln-transformed data",
      "SD on a logarithmic scale",
      "logarithmically transformed data",
      "log-normal residual error",
      "lognormal error",
      "LTBS"
    )),
    rep(TRUE, 8)
  )
  expect_equal(
    hit(c(
      "Proportional residual error",
      "data not log-transformed",
      "37% CV, log-normal convention",
      "logit-scale residual"
    )),
    rep(FALSE, 4)
  )
})

# Covariates with no register entry --------------------------------------------
#
# One paper's column needs no register entry: its covariateData entry is its
# definition. These pin what still makes such a column a finding.

test_that("a single-paper covariate with a complete covariateData entry is not a finding", {
  entry <- list(description = "Assay batch", units = "(binary)", type = "binary")
  usage <- list(ASSAY_BATCH2 = c("Smith_2020_drug", "Smith_2020_drug_pd"))
  res <- nlmixr2lib:::.unregisteredCovariateIssues("ASSAY_BATCH2", entry, "Smith_2020_drug", usage)
  expect_identical(nrow(res), 0L)
  # A model the library does not hold yet has no usage at all.
  res <- nlmixr2lib:::.unregisteredCovariateIssues("ASSAY_BATCH2", entry, "Smith_2020_drug", list())
  expect_identical(nrow(res), 0L)
})

test_that("an unregistered covariate that another paper uses must be registered", {
  entry <- list(description = "Assay batch", units = "(binary)", type = "binary")
  usage <- list(ASSAY_BATCH2 = c("Smith_2020_drug", "Jones_2021_other"))
  res <- nlmixr2lib:::.unregisteredCovariateIssues("ASSAY_BATCH2", entry, "Smith_2020_drug", usage)
  expect_identical(res$severity, "warning")
  expect_identical(res$category, "covariates")
  expect_match(res$message, "1 model(s) of another paper use the name (Jones_2021_other)", fixed = TRUE)
  # A model function that is not in the library is another paper to everyone.
  res <- nlmixr2lib:::.unregisteredCovariateIssues("ASSAY_BATCH2", entry, "<function>", usage)
  expect_match(res$message, "2 model(s) of another paper", fixed = TRUE)
})

test_that("an unregistered covariate must be upper case and defined by its covariateData entry", {
  entry <- list(description = "Assay batch", units = "(binary)", type = "binary")
  res <- nlmixr2lib:::.unregisteredCovariateIssues("assayBatch", entry, "Smith_2020_drug", list())
  expect_match(res$message, "is not an upper-case column name", fixed = TRUE)
  res <- nlmixr2lib:::.unregisteredCovariateIssues(
    "ASSAY_BATCH2",
    list(description = "Assay batch", units = ""),
    "Smith_2020_drug",
    list()
  )
  expect_match(res$message, "lacks `units`, `type`", fixed = TRUE)
  res <- nlmixr2lib:::.unregisteredCovariateIssues("ASSAY_BATCH2", "Assay batch", "Smith_2020_drug", list())
  expect_match(res$message, "lacks `description`, `units`, `type`", fixed = TRUE)
})

test_that("covariate usage is read from literal covariateData lists only", {
  exprs <- list(
    Smith_2020_drug = parse(
      text = c(
        "Smith_2020_drug <- function() {",
        "  covariateData <- list(WT = list(description = 'w'), ASSAY_BATCH2 = list(description = 'b'))",
        "  ini({lcl <- 1})",
        "  model({cl <- exp(lcl) * WT})",
        "}"
      ),
      keep.source = FALSE
    ),
    Jones_2021_other = parse(
      text = c(
        "Jones_2021_other <- function() {",
        "  covariateData <- stats::setNames(lapply(1:2, list), c('WT', 'AGE'))",
        "  ini({lcl <- 1})",
        "  model({cl <- exp(lcl) * WT})",
        "}"
      ),
      keep.source = FALSE
    ),
    Lee_2022_third = parse(
      text = c("Lee_2022_third <- function() {", "  covariateData <- list(WT = list(description = 'w'))", "}"),
      keep.source = FALSE
    )
  )
  expect_identical(
    nlmixr2lib:::.covariateUsageFromSource(exprs),
    list(WT = c("Smith_2020_drug", "Lee_2022_third"), ASSAY_BATCH2 = "Smith_2020_drug")
  )
  expect_identical(nlmixr2lib:::.paperOfModel("Smith_2020_drug_pd"), "Smith_2020")
  expect_identical(nlmixr2lib:::.paperOfModel("Smith_2020b_drug"), "Smith_2020b")
  expect_identical(nlmixr2lib:::.paperOfModel("PK_1cmt"), "PK_1cmt")
})

test_that("the library's covariate usage is parsed once per session, not once per name", {
  cache <- get(".covariateRegisterCache", envir = asNamespace("nlmixr2lib"))
  before <- cache$covariateUsage
  withr::defer(assign("covariateUsage", before, envir = cache))
  parses <- new.env(parent = emptyenv())
  parses$n <- 0L
  testthat::local_mocked_bindings(
    .parseModelFiles = function(root) {
      parses$n <- parses$n + 1L
      list()
    },
    .package = "nlmixr2lib"
  )
  cache$covariateUsage <- NULL
  entry <- list(description = "Assay batch", units = "(binary)", type = "binary")
  for (nm in c("ASSAY_BATCH2", "ASSAY_BATCH3", "ASSAY_BATCH4")) {
    nlmixr2lib:::.unregisteredCovariateIssues(nm, entry, "Smith_2020_drug")
  }
  expect_identical(parses$n, 1L)
  # A finding that needs no other model is settled without reading the library.
  cache$covariateUsage <- NULL
  parses$n <- 0L
  nlmixr2lib:::.unregisteredCovariateIssues("assayBatch", entry, "Smith_2020_drug")
  nlmixr2lib:::.unregisteredCovariateIssues("ASSAY_BATCH2", list(description = "x"), "Smith_2020_drug")
  expect_identical(parses$n, 0L)
  # A package without its model library cannot say that no other paper uses a
  # column, which an empty result would.
  expect_error(
    nlmixr2lib:::.covariateUsage(force = TRUE, root = ""),
    "the package has no model library",
    fixed = TRUE
  )
  expect_identical(parses$n, 0L)
  # buildModelDb() hands its workers what the parent read.
  nlmixr2lib:::.modeldbSeedRegisters(c(
    nlmixr2lib:::.modeldbRegisterSnapshot()[c("canonical", "parameters", "compartments")],
    list(covariateUsage = list(ASSAY_BATCH2 = "Jones_2021_other"))
  ))
  parses$n <- 0L
  res <- nlmixr2lib:::.unregisteredCovariateIssues("ASSAY_BATCH2", entry, "Smith_2020_drug")
  expect_identical(parses$n, 0L)
  expect_match(res$message, "Jones_2021_other", fixed = TRUE)
})

test_that("a model's own family column gives its stratum level; a registered meaning wins", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  taken <- names(conv$stratumLevels)[[1L]]
  with <- nlmixr2lib:::.withModelStratumLevels(conv, c("TUMTP_ZZONLYHERE", paste0("TUMTP_", toupper(taken)), "WT"))
  expect_identical(with[["zzonlyhere"]], "tumour")
  expect_identical(with[[taken]], conv$stratumLevels[[taken]])
  expect_identical(length(with), length(conv$stratumLevels) + 1L)
  # A model with no covariateData has no names at all.
  expect_identical(nlmixr2lib:::.withModelStratumLevels(conv, NULL), conv$stratumLevels)
})

test_that("checkModelConventions() accepts a covariate only this model uses", {
  skip_on_cran()
  one <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    covariateData <- list(
      ZZ_ONLY_THIS_MODEL = list(description = "A flag no other model has", units = "(binary)", type = "binary")
    )
    ini({
      lcl <- 1; label("Clearance (L/day)")
      lvc <- 1; label("Volume (L)")
      cov_zz_only_this_model_cl <- 0.1; label("Effect of the flag on clearance (unitless)")
      propSd <- 0.1; label("Proportional error (fraction)")
    })
    model({
      cl <- exp(lcl + cov_zz_only_this_model_cl * ZZ_ONLY_THIS_MODEL)
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(central) <- -kel * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(one, verbose = FALSE))
  expect_identical(nrow(res[res$category == "covariates" & res$name == "ZZ_ONLY_THIS_MODEL", ]), 0L)
})

test_that("an output the model declares as its own is not a finding", {
  skip_on_cran()
  one <- function() {
    description <- "A"
    reference <- "R"
    units <- list(time = "day", dosing = "mg", concentration = "mg/L")
    ini({
      lcl <- 1; label("Clearance (L/day)")
      lvc <- 1; label("Volume (L)")
      propSd <- 0.1; label("Proportional error (fraction)")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      kel <- cl / vc
      d/dt(central) <- -kel * central
      zz_score_only_here <- central / vc
      zz_score_only_here ~ prop(propSd)
    })
  }
  res <- suppressWarnings(checkModelConventions(one, verbose = FALSE))
  expect_identical(sum(res$category == "observation" & res$name == "zz_score_only_here"), 1L)
  declared <- one
  body(declared) <- as.call(append(
    as.list(body(one)),
    list(quote(paper_specific_compartments <- "zz_score_only_here")),
    after = 1L
  ))
  res <- suppressWarnings(checkModelConventions(declared, verbose = FALSE))
  expect_identical(sum(res$category == "observation"), 0L)
  # By pattern too, and a state is declared the same way.
  expect_true(nlmixr2lib:::.isPaperSpecificCompartment(
    "zz_state",
    list(meta = list(paper_specific_compartment_pattern = "^zz_"))
  ))
  expect_true(nlmixr2lib:::.isPaperSpecificCompartment(
    "zz_state",
    list(meta = list(paper_specific_compartments = c("a", "zz_state")))
  ))
  expect_false(nlmixr2lib:::.isPaperSpecificCompartment("zz_state", list(meta = list())))
})
