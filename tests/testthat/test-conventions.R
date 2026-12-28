# Tests for the `- **Type:**` field of the inst/references/*.md registers.
#
# Four places in the package read that one field and they used to disagree
# about a trailing parenthetical qualifier. Only
# checkNamingRegisters.R::.parseRegister() split it off; the three others kept
# it, so `WHO_PS` -- written `continuous (semantically ordinal but treated as
# continuous in the covariate model)` -- stored that whole sentence as its
# routing tag where every other covariate stored a bare token. Nothing
# branched on a covariate's type at the time, which is exactly why it went
# unnoticed: the first code to filter covariates by type would have silently
# dropped that entry.
#
# The tag is matched with identical() wherever it IS consumed
# (.namesByType(), and the `name \r type` duplicate key in
# checkModelConventions.R), so a qualifier left on it drops an entry out of
# the canonical lists with no warning anywhere. These tests are the mechanical
# gate that keeps all four readers splitting the field the same way.

test_that(".splitRegisterType splits a tag from its qualifier", {
  f <- nlmixr2lib:::.splitRegisterType
  expect_equal(f("continuous"), list(type = "continuous", qualifier = ""))
  expect_equal(f("  metabolite-suffix  "), list(type = "metabolite-suffix", qualifier = ""))
  expect_equal(f("binary (only ever 0 or 1)"), list(type = "binary", qualifier = "only ever 0 or 1"))
  # Greedy to the LAST close paren, so a nested parenthetical stays whole.
  expect_equal(
    f("count (integer sum of items (see Notes))"),
    list(type = "count", qualifier = "integer sum of items (see Notes)")
  )
  # A missing Type line reaches this as NA and must stay NA rather than
  # becoming the empty string, which .parseRegister() treats as "declared".
  expect_equal(f(NA_character_), list(type = NA_character_, qualifier = ""))
  expect_equal(f(character()), list(type = NA_character_, qualifier = ""))
})

test_that("every covariate entry's type is a bare routing token", {
  canon <- nlmixr2lib:::.loadCanonicalCovariates()
  expect_gt(length(canon), 1000)
  types <- vapply(canon, function(e) e$type %||% "", character(1))
  # A bare token is lower-case letters and internal hyphens, nothing else --
  # no whitespace, no parentheses. An empty type is legitimate only for a
  # DEPRECATED tombstone, which carries no `Type:` line at all.
  offenders <- names(canon)[
    nzchar(types) &
      !grepl("^[a-z]+(-[a-z]+)*$", types)
  ]
  expect_equal(offenders, character())
})

test_that("covariate types stay inside the register's documented vocabulary", {
  canon <- nlmixr2lib:::.loadCanonicalCovariates()
  types <- unique(vapply(canon, function(e) e$type %||% "", character(1)))
  # .knownTypes is a closed set precisely so a new value has to be ratified
  # rather than minted in passing. Every covariate type must now be in it --
  # no allowance list, so there is nothing here to rot.
  #
  # test-checkNamingRegisters.R has a stronger per-file version of this via
  # .schemaTypes(), but it reads the register through .parseRegister() only.
  # This one reads it through .parseCovariateColumns(), which is the parser
  # that actually feeds conventions$canonicalCovariates -- so the two cover
  # the same register through different readers, which is the whole point
  # given those two readers once disagreed.
  expect_equal(setdiff(types, nlmixr2lib:::.knownTypes), character())
})

test_that("the covariate and register parsers agree on every shared type", {
  path <- system.file("references", "covariate-columns.md", package = "nlmixr2lib")
  expect_true(nzchar(path))

  regEntries <- nlmixr2lib:::.parseRegister(path)
  regType <- character()
  for (e in regEntries) {
    for (nm in e$names) {
      if (nzchar(nm)) {
        regType[[nm]] <- if (is.na(e$type)) "" else e$type
      }
    }
  }
  covEntries <- nlmixr2lib:::.parseCovariateColumns(path)
  covType <- vapply(covEntries, function(e) e$type %||% "", character(1))

  shared <- intersect(names(covType), names(regType))
  # An enumerating check, not a hand-picked example: every canonical the two
  # parsers both see must get the same routing token from both. Before the
  # split this reported WHO_PS out of 1736 shared names.
  expect_gt(length(shared), 1000)
  expect_equal(unname(covType[shared]), unname(regType[shared]))
})

test_that("a Type parenthetical is split into type and typeQualifier", {
  canon <- nlmixr2lib:::.loadCanonicalCovariates()
  expect_equal(canon$WHO_PS$type, "continuous")
  expect_equal(
    canon$WHO_PS$typeQualifier,
    "semantically ordinal but treated as continuous in the covariate model"
  )
  # A type with no parenthetical gets an empty qualifier, not NULL.
  expect_equal(canon$WT$type, "continuous")
  expect_equal(canon$WT$typeQualifier, "")
  hasScalarQualifier <- function(e) {
    is.character(e$typeQualifier) && length(e$typeQualifier) == 1L
  }
  expect_true(all(vapply(canon, hasScalarQualifier, logical(1))))
})

test_that("the parenthetical split is driven by the file, not by WHO_PS", {
  tmp <- tempfile(fileext = ".md")
  on.exit(unlink(tmp), add = TRUE)
  writeLines(
    c(
      "### PLAIN (**canonical for a plain thing**)",
      "- **Units:** kg",
      "- **Type:** continuous",
      "- **Scope:** general",
      "",
      "### QUALIFIED (**canonical for a qualified thing**)",
      "- **Units:** none",
      "- **Type:** binary (only ever 0 or 1 in the founding model)",
      "- **Scope:** specific",
      "",
      "### NESTED (**canonical for a nested parenthetical**)",
      "- **Type:** count (integer sum of per-domain items (see Notes))",
      "- **Scope:** general"
    ),
    tmp
  )
  e <- nlmixr2lib:::.parseCovariateColumns(tmp)

  expect_equal(e$PLAIN$type, "continuous")
  expect_equal(e$PLAIN$typeQualifier, "")
  expect_equal(e$QUALIFIED$type, "binary")
  expect_equal(e$QUALIFIED$typeQualifier, "only ever 0 or 1 in the founding model")
  # A nested parenthetical keeps the inner parentheses in the qualifier and
  # still yields a bare leading token.
  expect_equal(e$NESTED$type, "count")
  expect_equal(e$NESTED$typeQualifier, "integer sum of per-domain items (see Notes)")
})

# Every register, every reader ------------------------------------------------

test_that("no parser stores a parenthetical in the routing tag", {
  paths <- list.files(system.file("references", package = "nlmixr2lib"), pattern = "\\.md$", full.names = TRUE)
  # Several files under references/ are follow-up notes rather than registers
  # and carry no `Type:` field; discovering the registers by content rather
  # than by name means a NEW register is covered the day it is added.
  hasType <- function(path) {
    any(grepl("^- \\*\\*Type:\\*\\*", readLines(path, warn = FALSE)))
  }
  registers <- Filter(hasType, paths)
  expect_gte(length(registers), 3L)
  for (path in registers) {
    # .parseRegister() reads every register; .parseTypedNamesMd() reads the
    # compartment and parameter ones; .parseCovariateColumns() the covariate
    # one. Run all three over each -- a parser that owns a different file
    # still parses the shared `### name` / `- **Type:**` shape, so all three
    # readings of every register get checked.
    got <- c(
      lapply(nlmixr2lib:::.parseRegister(path), `[[`, "type"),
      lapply(nlmixr2lib:::.parseTypedNamesMd(path), `[[`, "type"),
      lapply(nlmixr2lib:::.parseCovariateColumns(path), `[[`, "type")
    )
    got <- as.character(unlist(got[!vapply(got, is.null, logical(1))]))
    got <- got[!is.na(got) & nzchar(got)]
    expect_gt(length(got), 0L)
    bad <- as.character(unique(got[!grepl("^[a-z]+(-[a-z]+)*$", got)]))
    expect_equal(bad, character(), info = paste("parenthetical left on a routing tag in", basename(path)))
  }
})

test_that("registered metabolite suffixes are all bare tokens", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  # .namesByType() matches with identical(), so any compartment entry whose
  # Type still carried a qualifier would be missing from these vectors
  # entirely rather than merely misspelled.
  expect_gt(length(conv$registeredMetabolites), 200L)
  expect_gt(length(conv$compartments), 500L)
  expect_true(all(nzchar(conv$registeredMetabolites)))
  # The Zurlinden paracetamol suffixes were migrated to the Cook 2016 forms
  # before 0.3.2 shipped, so only the canonical spellings exist now.
  expect_true(all(c("apaps", "apapg") %in% conv$registeredMetabolites))
  expect_false(any(c("as", "ag") %in% conv$registeredMetabolites))
})

test_that("the removed deprecation tombstones are gone from the registers", {
  # `as`, `ag` and `DIAL` were deprecated and replaced entirely within the
  # 0.3.2.9000 development cycle, so no released version ever carried them and
  # a tombstone pointing at the replacement had no audience. `DIAL` survives
  # where it is actually useful -- as a source alias recording what the source
  # papers called the column.
  expect_false(any(
    c("as", "ag") %in%
      vapply(nlmixr2lib:::.loadCanonicalCompartments(), `[[`, character(1), "name")
  ))
  canon <- nlmixr2lib:::.loadCanonicalCovariates()
  expect_false("DIAL" %in% names(canon))
  expect_true("DIAL" %in% canon$RRT_HEMODIAL_ACTIVE$aliases)
  expect_true("DIAL" %in% canon$RRT_HEMODIAL_STATUS$aliases)
})

test_that(".classifyCovEffect assigns every third-token category", {
  # Each category of the classifier gets a representative name, so a
  # category whose helper stops matching (or a new token that shadows an
  # existing one) changes one of these exact values.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  f <- function(nm) nlmixr2lib:::.classifyCovEffect(nm, conv)
  expect_equal(f("cov_wt_cl"), "two_token")
  expect_equal(f("cov_wt_cl_mmae"), "metabolite")
  expect_equal(f("cov_wt_cl_renal"), "component")
  expect_equal(f("cov_wt_cl_q"), "shared")
  expect_equal(f("cov_wt_cl_bdecoef"), "bde")
  expect_equal(f("cov_wt_cl_bdeexp"), "bde")
  expect_equal(f("cov_wt_cl_notatoken"), "unknown")
  # Not covariate-effect names at all.
  expect_equal(f("lcl"), NA_character_)
  expect_equal(f("cov_wt"), NA_character_)
})

test_that("BDE shape tokens are disjoint from the other third-token sets", {
  # The classifier checks metabolites, CL components and bare PK parameters
  # by suffix; a BDE token that collided with any of them would be
  # classified as that category instead.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  expect_equal(conv$bdeShapeTokens, c("bdecoef", "bdeexp"))
  expect_length(
    intersect(
      conv$bdeShapeTokens,
      c(conv$registeredMetabolites, conv$clComponents, conv$pkBareParams)
    ),
    0
  )
})

test_that("the memoised covariate alias map equals one built alias by alias", {
  # Reference semantics: walk the register in order and let a later canonical
  # overwrite an alias an earlier one claimed, keeping the alias's position.
  conv <- nlmixr2lib:::.loadCanonicalCovariates()
  ref <- character()
  for (canon in names(conv)) {
    for (a in conv[[canon]]$aliases) {
      ref[a] <- canon
    }
  }
  expect_gt(length(ref), 1000)
  expect_identical(nlmixr2lib:::.nlmixr2libCovariateAliasMap(), ref)
  # Memoised beside the register, and dropped when the register is re-parsed.
  expect_identical(nlmixr2lib:::.covariateRegisterCache$aliasMap, ref)
  nlmixr2lib:::.loadCanonicalCovariates(force = TRUE)
  expect_null(nlmixr2lib:::.covariateRegisterCache$aliasMap)
  expect_identical(nlmixr2lib:::.nlmixr2libCovariateAliasMap(), ref)
})

test_that("an alias claimed twice maps to the later canonical, at its first position", {
  conv <- list(
    A = list(aliases = c("x", "y")),
    B = list(aliases = character()),
    C = list(aliases = c("y", "z"))
  )
  expect_identical(nlmixr2lib:::.buildCovariateAliasMap(conv), c(x = "A", y = "C", z = "C"))
  expect_identical(nlmixr2lib:::.buildCovariateAliasMap(list()), character())
  expect_identical(nlmixr2lib:::.buildCovariateAliasMap(conv["B"]), character())
})

# ---- The Units convention of covariate-columns.md ------------------------------

test_that("the register documents exactly the units tokens the checker accepts", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  lines <- readLines(nlmixr2lib:::.covariateColumnsPath(), warn = FALSE)
  start <- which(lines == "## Units")
  expect_length(start, 1L)
  end <- start + which(startsWith(lines[(start + 1):length(lines)], "---"))[1]
  section <- lines[start:end]
  documented <- sub("^- `(\\([^`]+\\))`.*$", "\\1", grep("^- `\\([^`]+\\)`", section, value = TRUE))
  expect_identical(sort(documented), sort(conv$covariateUnitTokens))
  # The register-only token is described in the section's prose.
  for (tok in conv$covariateUnitRegisterOnlyTokens) {
    expect_true(any(grepl(paste0("`", tok, "`"), section, fixed = TRUE)), info = tok)
  }
})

test_that("every Units field in the covariate register is a unit alone or a token", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  canon <- nlmixr2lib:::.loadCanonicalCovariates()
  expect_gt(length(canon), 1000)
  units <- vapply(canon, function(e) e$units %||% "", character(1))
  why <- vapply(
    units,
    nlmixr2lib:::.covariateUnitsProblem,
    character(1),
    conv = conv,
    register = TRUE
  )
  # Compared as text so a failure names the entry, its Units and the reason.
  offenders <- paste0(names(units), ": '", units, "' (", why, ")")[!is.na(why)]
  expect_identical(offenders, character(0))
})

test_that(".parseStratifiedName reads every stratifier's levels", {
  # One name per stratifier and per source of its vocabulary (register
  # entry, covariate family, pattern), so a vocabulary that stops loading
  # changes one of these exact values.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  f <- function(nm) {
    p <- nlmixr2lib:::.parseStratifiedName(nm, conv)
    if (is.null(p)) {
      return(NULL)
    }
    unlist(p[c("kind", "stem", "output", "level", "stratifier")])
  }
  expect_equal(f("lcl_female"), c(kind = "parameter", stem = "lcl", output = NA, level = "female", stratifier = "sex"))
  expect_equal(f("lvc_male")[["level"]], "male")
  expect_equal(
    f("lcl_ada_pos")[c("stem", "level", "stratifier")],
    c(stem = "lcl", level = "ada_pos", stratifier = "ADA status")
  )
  expect_equal(f("lcl_ada_neg")[["level"]], "ada_neg")
  expect_equal(
    f("cl_time_max_mono")[c("stem", "level", "stratifier")],
    c(stem = "cl_time_max", level = "mono", stratifier = "regimen")
  )
  expect_equal(f("cl_time_hill_combo")[["stem"]], "cl_time_hill")
  # route: register entry (im) and covariate family (ROUTE_IV -> iv)
  expect_equal(f("lvc_iv")[c("level", "stratifier")], c(level = "iv", stratifier = "route"))
  expect_equal(f("lka_im")[c("level", "stratifier")], c(level = "im", stratifier = "route"))
  # tumour: covariate family (TUMTP_NSCLC_SQUAM) and register entry
  expect_equal(
    f("lcl_nsclc_squam")[c("stem", "level", "stratifier")],
    c(stem = "lcl", level = "nsclc_squam", stratifier = "tumour")
  )
  expect_equal(f("lvc_nsclc_nonsquam")[["stratifier"]], "tumour")
  # longest stem wins
  expect_equal(f("lcl_time_hill_mcc")[c("stem", "level")], c(stem = "lcl_time_hill", level = "mcc"))
  # study: covariate family, paper-local index, pooled phase
  expect_equal(
    f("lfdepot_micp220")[c("stem", "level", "stratifier")],
    c(stem = "lfdepot", level = "micp220", stratifier = "study")
  )
  expect_equal(f("lcl_study2b")[["stratifier"]], "study")
  expect_equal(f("lcl_phase12")[["stratifier"]], "study")
  # covariate effect as stem
  expect_equal(f("cov_wt_cl_iv")[c("stem", "level")], c(stem = "cov_wt_cl", level = "iv"))
  # residual error
  expect_equal(
    f("propSd_Cc_iv"),
    c(kind = "residual", stem = "propSd", output = "Cc", level = "iv", stratifier = "route")
  )
  expect_equal(f("expSd_tumor_vol_phase3")[c("output", "level")], c(output = "tumor_vol", level = "phase3"))
  expect_equal(f("addSd_Cc_ada_pos")[["level"]], "ada_pos")
  # comedication: covariate family (CONMED_AZITHROMYCIN -> azithromycin)
  expect_equal(
    f("propSd_Cc_azithromycin"),
    c(kind = "residual", stem = "propSd", output = "Cc", level = "azithromycin", stratifier = "comedication")
  )
  # population, assay, sampling design, time window (register entries) and
  # mixture class (pattern)
  expect_equal(
    f("propSd_Cc_hv"),
    c(kind = "residual", stem = "propSd", output = "Cc", level = "hv", stratifier = "population")
  )
  expect_equal(
    f("expSd_e2_patient")[c("output", "level", "stratifier")],
    c(output = "e2", level = "patient", stratifier = "population")
  )
  expect_equal(f("addSd_Cc_lcms")[c("level", "stratifier")], c(level = "lcms", stratifier = "assay"))
  expect_equal(f("expSd_Cc_eclia")[["stratifier"]], "assay")
  # assay LOQ era: same assay, two quantification limits
  expect_equal(
    f("addSd_Cc_loq5"),
    c(kind = "residual", stem = "addSd", output = "Cc", level = "loq5", stratifier = "assay LOQ era")
  )
  expect_equal(f("propSd_Cc_loq05")[c("level", "stratifier")], c(level = "loq05", stratifier = "assay LOQ era"))
  expect_equal(
    f("expSd_acp_intensive")[c("output", "level", "stratifier")],
    c(output = "acp", level = "intensive", stratifier = "sampling design")
  )
  expect_equal(f("propSd_Cc_sparse")[["stratifier"]], "sampling design")
  expect_equal(f("propSd_Cc_early")[c("level", "stratifier")], c(level = "early", stratifier = "time window"))
  expect_equal(f("addSd_Cc_late")[["stratifier"]], "time window")
  expect_equal(f("expSd_Cc_mix1")[c("level", "stratifier")], c(level = "mix1", stratifier = "mixture"))
  expect_equal(f("lcl_mix2")[c("stem", "level", "stratifier")], c(stem = "lcl", level = "mix2", stratifier = "mixture"))
  expect_equal(
    f("propSd_kidney_cycle2"),
    c(kind = "residual", stem = "propSd", output = "kidney", level = "cycle2", stratifier = "cycle")
  )
})

test_that(".parseStratifiedName rejects unregistered levels and registered names", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  f <- function(nm) nlmixr2lib:::.parseStratifiedName(nm, conv)
  expect_null(f("lcl_xyz"))
  expect_null(f("lcl_po")) # the route level is `oral`
  expect_null(f("lcl_f")) # the sex level is `female`
  expect_null(f("propSd_Cc_xyz"))
  expect_null(f("propSd_iv")) # no output token
  expect_null(f("notastem_female"))
  # A registered name is never read as stratified, even when its suffix is a
  # level: lka_brain is nose-to-brain absorption (TUMTP_BRAIN gives `brain`).
  expect_true("brain" %in% names(conv$stratumLevels))
  expect_null(f("lka_brain"))
  expect_null(f("lcl"))
  # Unratified stratifiers and spellings stay unparsed.
  expect_null(f("propSd_Cc_healthy")) # the population level is `hv`
  expect_null(f("propSd_Cc_pt")) # ... and `patient`
  expect_null(f("expSd_Cc_mix")) # a mixture level carries its class index
  expect_null(f("propSd_Cc_cycle")) # ... and a treatment cycle its number
  expect_null(f("propSd_Cc_occ1")) # the cycle level is `cycle<n>`, not `occ<n>`
  expect_null(f("expSd_Cc_p1"))
  expect_null(f("propSd_Cc_venous")) # sampling site is not ratified
  expect_null(f("propSd_Cc_plasma")) # `plasma` is an output suffix, not a level
  expect_null(f("lka_tab")) # `tab` is a metabolite suffix, not a formulation level
  # Registered names built on a level-like token are not stratified.
  expect_null(f("lvc_wtslope"))
  expect_null(f("thalf_age_cl"))
  # A dose level requires its unit token (bare `dose<N>` collides with `dose50`).
  expect_null(f("lfdepot_dose40"))
  expect_null(f("lfdepot_dose50"))
  expect_null(f("lfdepot_dose10p5"))
})

test_that("stratum levels are disjoint from metabolite suffixes and CL components", {
  # A level shadowing one of these would be read as a subgroup where the
  # name means a second analyte or a clearance arm.
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  expect_length(
    intersect(names(conv$stratumLevels), c(conv$registeredMetabolites, conv$clComponents, conv$bdeShapeTokens)),
    0
  )
  expect_true(all(grepl("^[a-z][a-z0-9_]*$", names(conv$stratumLevels))))
  expect_equal(
    unname(conv$stratumLevels[c(
      "female",
      "male",
      "ada_pos",
      "ada_neg",
      "mono",
      "combo",
      "iv",
      "sc",
      "im",
      "oral",
      "nsclc_nonsquam",
      "hv",
      "patient",
      "elisa",
      "eclia",
      "lcms",
      "immuno",
      "ria",
      "cmia",
      "emit",
      "dbs",
      "loq05",
      "loq5",
      "intensive",
      "sparse",
      "early",
      "late",
      "tablet",
      "capsule"
    )]),
    c(
      "sex",
      "sex",
      "ADA status",
      "ADA status",
      "regimen",
      "regimen",
      "route",
      "route",
      "route",
      "route",
      "tumour",
      "population",
      "population",
      rep("assay", 8),
      "assay LOQ era",
      "assay LOQ era",
      "sampling design",
      "sampling design",
      "time window",
      "time window",
      "formulation",
      "formulation"
    )
  )
  # A level and a pattern-based stratifier never overlap a registered level.
  expect_false(any(grepl(conv$stratumLevelPatterns[["mixture"]], names(conv$stratumLevels))))
  expect_false(any(grepl(conv$stratumLevelPatterns[["cycle"]], names(conv$stratumLevels))))
})

test_that(".classifyCovEffect classifies a stratum-suffixed effect", {
  conv <- nlmixr2lib:::.nlmixr2libConventions()
  expect_equal(nlmixr2lib:::.classifyCovEffect("cov_wt_cl_female", conv), "stratum")
  expect_equal(nlmixr2lib:::.classifyCovEffect("cov_wt_cl_xyz", conv), "unknown")
})

test_that("the covariate register's pattern entries are compiled and matched", {
  conv <- .nlmixr2libConventions()

  # The covariate register carries pattern entries at all. Before these were
  # added it carried none, and nothing consumed them.
  expect_gte(length(conv$covariatePlaceholderPatterns), 8L)

  # A member of a patterned family is accepted without its own register entry.
  # These are the spellings extractions actually proposed.
  for (nm in c(
    "STUDY_MT103_205_211",
    "AUC_FILGOTINIB_EFF",
    "DOSE_ENTECAVIR_UG",
    "CP_ZILEUTON_UGML",
    "CONC_BAZ",
    "TRT_FOO",
    "FORM_BAR",
    "DIS_NEUTROPENIA"
  )) {
    expect_true(
      .covariateMatchesPlaceholder(nm, conv),
      info = paste(nm, "should match a registered covariate pattern")
    )
  }

  # The pattern is anchored: an unrelated prefix is not swept in, and a bare
  # canonical is not matched by a family pattern.
  expect_false(.covariateMatchesPlaceholder("NOTAFAMILY_X", conv))
  expect_false(.covariateMatchesPlaceholder("WT", conv))
  expect_false(.covariateMatchesPlaceholder("STUDYX", conv))

  # A name that merely contains a family prefix is not a member of it.
  expect_false(.covariateMatchesPlaceholder("PRESTUDY_A", conv))
})

test_that("a patterned covariate does not warn as unregistered", {
  conv <- .nlmixr2libConventions()
  # STUDY_MT103_205_211 is not an enumerated entry ...
  expect_false("STUDY_MT103_205_211" %in% names(conv$canonicalCovariates))
  # ... but it is covered, so the checker has nothing to report about its name.
  expect_true(.covariateMatchesPlaceholder("STUDY_MT103_205_211", conv))
})

test_that("the parameter patterns added for label families compile", {
  pats <- .parameterPlaceholderPatterns()
  expect_true(any(grepl("^\\^lrmax_", pats)))
  expect_true(any(grepl("^\\^slope_", pats)))
})
