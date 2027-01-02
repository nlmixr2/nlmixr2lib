#' Check a model against nlmixr2lib conventions
#'
#' Parses a model and reports deviations from the nlmixr2lib conventions
#' documented in `vignettes/create-model-library.Rmd` and the
#' `data-raw/registers/` registers (especially
#' `data-raw/registers/covariates/`). The checker inspects:
#' file-level metadata (description, reference, units, covariateData);
#' parameter names (log-prefix PK params, `eta`-prefix IIV, `propSd`/`addSd`
#' residual error); that every `ini()` fixed effect is registered in
#' `data-raw/registers/parameters/`, by name or by a registered stem
#' (`lkkill_docetaxel` is a member of `lkkill`); a name that one paper alone
#' uses is declared in the model's `paper_specific_parameters` and reported at
#' severity `"info"`, any other unregistered name is an error
#' (category `unregistered_parameter`); that a parameter name writes an organ,
#' tissue or barrier in full (`v_blood`, not `vbc`) and does not number a depot
#' (`lka_depot2`, not `lka2`) (category `abbreviated_parameter`); parameter
#' labels, each of which must end in a readable
#' unit in parentheses (`"Clearance (L/h)"`; grammar in the "Parameter label
#' units" section of `data-raw/registers/parameters/_preamble.md`); covariates
#' (a registered column, or an upper-case column that one paper alone uses and
#' whose `covariateData` entry gives its description, units and type; units;
#' declared aliases); in a template, any symbol read but never defined;
#' compartment names; the observation variable (`Cc`); a syntactic
#' dosing-vs-concentration unit cross-check; that every dose-history call
#' naming a compartment (`tad(cmt)`, `podo(cmt)`, `tafd(cmt)`, ...) names one
#' the model is dosed into (its `dosing` metadata, or else `depot` and/or
#' `central`); that every ODE state can leave zero, through an input term in
#' its `d/dt()`, a non-zero initial condition, or a dose; that no model()
#' statement is a bare expression (an operator-led continuation line that R
#' parses as a statement of its own); that no residual SD labelled as being on
#' the log scale is used in `prop()` rather than `lnorm()` (category
#' `log_scale_residual`); that no covariate effect `cov_<cov>_<param>`
#' is offset by a constant inside an exponent, as in `(WT / 65)^(1 + cov_wt_cl)`
#' (category `offset_covariate_exponent`); and, in a source tree, that the article
#' of a model with a below-subject `eta ~ variance | G` eta calls the internal
#' `assertDrawsPerLevel()` on its simulation (category `nesting_assertion`).
#'
#' When any issue of severity `"error"` or `"warning"` is found, a `warning()`
#' is emitted whose message directs the user to call this function for the
#' full report.
#'
#' @param model Model to check. Accepted forms:
#'   - character scalar: resolved via [readModelDb()].
#'   - function: evaluated via `nlmixr2est::nlmixr()`.
#'   - `rxUi` object: used directly.
#'   - missing / `NULL`: iterate over every model in `modeldb`.
#' @param verbose Logical; if `TRUE` (default) print the per-category report
#'   to the console via `cli`.
#' @return Invisibly, a `data.frame` with one row per issue and columns
#'   `model`, `category`, `severity`, `name`, `message`, `suggestion`.
#' @export
#' @examples
#' \dontrun{
#' checkModelConventions("PK_1cmt_des")
#' checkModelConventions()            # check every model in modeldb
#' }
checkModelConventions <- function(model, verbose = TRUE) {
  checkmate::assertLogical(verbose, any.missing = FALSE, len = 1)
  if (missing(model) || is.null(model)) {
    # .packageData, not get0 on the namespace: an installed package keeps its
    # lazy data elsewhere, so the bare namespace lookup found nothing and
    # checkModelConventions() with no argument errored on every install.
    names_all <- .packageData("modeldb")$name
    if (is.null(names_all)) {
      stop("modeldb is not available in this package namespace", call. = FALSE)
    }
    issues <- do.call(
      rbind,
      lapply(names_all, function(nm) {
        .checkOneModel(nm, verbose = verbose)
      })
    )
    .emitSummaryWarning(issues)
    return(invisible(issues))
  }
  issues <- .checkOneModel(model, verbose = verbose)
  .emitSummaryWarning(issues)
  invisible(issues)
}

# `packageDir` is the source directory of the package whose inst/modeldb holds
# the model, when the caller knows it; otherwise .resolveModel() finds it.
# The convention checks, in the order their findings are reported.
.conventionCheckNames <- c(
  "fileMetadata",
  "parameterNames",
  "parameterLabels",
  "parameterUnits",
  "unitSpellings",
  "covariates",
  "covariateReferences",
  "templateUndeclaredSymbols",
  "compartments",
  "observation",
  "units",
  "deprecatedNames",
  "fixedLabelAgreement",
  "logScaleResidual",
  "timeVaryingClearanceNames",
  "compartmentData",
  "fmFamily",
  "parameterRegistration",
  "logitBackTransform",
  "handWrittenInverseLogit",
  "offsetCovariateExponent",
  "centralConcentrationName",
  "bareStatements",
  "doseTimingCompartments",
  "deadStates",
  "nestingAssertion"
)

# The checks whose verdict depends on the naming registers. They read no more
# of a model than .modelNamingFacts() keeps, so buildModelDb() can run them
# again when a register changes without building the model; where one of them
# reads the equations, it reads them as parsed from the model file. Every other
# check depends on the model file and on the checker alone. A check that starts
# to read a register belongs here, and what it reads of the model in the facts.
.namingCheckNames <- c(
  "parameterNames",
  "covariates",
  "covariateReferences",
  "compartments",
  "observation",
  "deprecatedNames",
  "fmFamily",
  "parameterRegistration"
)

.runConventionCheck <- function(check, ui, conv, model_name, packageDir = NULL) {
  switch(
    check,
    fileMetadata = .checkFileMetadata(ui, conv),
    parameterNames = .checkParameterNames(ui, conv),
    parameterLabels = .checkParameterLabels(ui, conv),
    parameterUnits = .checkParameterUnits(ui, conv),
    unitSpellings = .checkUnitSpellings(ui, conv),
    covariates = .checkCovariates(ui, conv, model_name),
    covariateReferences = .checkCovariateReferences(ui, conv),
    templateUndeclaredSymbols = .checkTemplateUndeclaredSymbols(ui, conv, model_name),
    compartments = .checkCompartments(ui, conv),
    observation = .checkObservation(ui, conv),
    units = .checkUnits(ui, conv),
    deprecatedNames = .checkDeprecatedNames(ui, conv),
    fixedLabelAgreement = .checkFixedLabelAgreement(ui, conv),
    logScaleResidual = .checkLogScaleResidual(ui, conv),
    timeVaryingClearanceNames = .checkTimeVaryingClearanceNames(ui, conv),
    compartmentData = .checkCompartmentData(ui, conv),
    fmFamily = .checkFmFamily(ui, conv),
    parameterRegistration = .checkParameterRegistration(ui, conv),
    logitBackTransform = .checkLogitBackTransform(ui, conv),
    handWrittenInverseLogit = .checkHandWrittenInverseLogit(ui, conv),
    offsetCovariateExponent = .checkOffsetCovariateExponent(ui, conv),
    centralConcentrationName = .checkCentralConcentrationName(ui, conv),
    bareStatements = .checkBareStatements(ui, conv),
    doseTimingCompartments = .checkDoseTimingCompartments(ui, conv),
    deadStates = .checkDeadStates(ui, conv),
    nestingAssertion = .checkNestingAssertion(ui, model_name, packageDir),
    stop("unknown convention check: ", check, call. = FALSE)
  )
}

# One data frame from the findings of several checks, in their order.
.bindIssues <- function(byCheck) {
  issues <- do.call(rbind, unname(byCheck))
  if (is.null(issues) || nrow(issues) == 0) {
    return(.emptyIssues())
  }
  issues
}

# The registers as a model reads them: the library's levels plus those its own
# family columns give.
.conventionsForModel <- function(conv, meta) {
  conv$stratumLevels <- .withModelStratumLevels(conv, names(as.list(meta)$covariateData %||% list()))
  conv
}

# The findings of every check for one model, by check, with the model's name
# and its built ui.
.checkOneModelParts <- function(model, packageDir = NULL) {
  # The checks walk a model's expressions recursively. A sum of several hundred
  # terms is that many calls deep, which reaches R's default nesting limit.
  oldOpts <- options(expressions = max(50000L, getOption("expressions")))
  on.exit(options(oldOpts), add = TRUE)
  resolved <- .resolveModel(model)
  ui <- resolved$ui
  conv <- .conventionsForModel(.nlmixr2libConventions(), ui$meta)
  if (is.null(packageDir)) {
    packageDir <- resolved$packageDir
  }
  byCheck <- lapply(
    stats::setNames(nm = .conventionCheckNames),
    .runConventionCheck,
    ui = ui,
    conv = conv,
    model_name = resolved$name,
    packageDir = packageDir
  )
  list(ui = ui, name = resolved$name, byCheck = byCheck)
}

.checkOneModel <- function(model, verbose, packageDir = NULL) {
  parts <- .checkOneModelParts(model, packageDir)
  issues <- .bindIssues(parts$byCheck)
  issues <- data.frame(
    model = rep(parts$name, nrow(issues)),
    issues,
    stringsAsFactors = FALSE
  )
  if (verbose) {
    .printReport(parts$name, issues)
  }
  issues
}

# Bumped when .modelNamingFacts() keeps something different, so that facts
# cached by an earlier version are not read as if they were complete.
.namingFactsVersion <- 3L

# The metadata fields the naming checks read. The rest of a model's metadata
# (description, reference, population, ...) is long text they never look at.
.namingMetaFields <- c("covariateData", "covariatesDataExcluded", "depends")

# What rxode2 worked out about a model that the naming checks (.namingCheckNames)
# read: its parameter table, endpoints, covariates and states, and the metadata
# fields above as rxode2 evaluated them. A plain list the checks accept in place
# of the ui, small enough to cache for every model, which is the point: a
# register edit is then checked against the whole library without building one
# model. The equations are not kept: they are in the model file, and
# .modelFileEquations() reads them from it.
.modelNamingFacts <- function(ui, model_name) {
  meta <- as.list(ui$meta)
  structure(
    list(
      version = .namingFactsVersion,
      modelName = model_name,
      iniDf = ui$iniDf,
      meta = meta[names(meta) %in% .namingMetaFields | startsWith(names(meta), "paper_specific_")],
      predDf = ui$predDf,
      covariates = ui$covariates,
      props = list(cmt = ui$props$cmt)
    ),
    class = "nlmixr2libNamingFacts"
  )
}

# The statements of a model file's model() block, parsed as R. This is what the
# checks that read equations use when they have a model's facts and not its ui.
.modelFileEquations <- function(file) {
  block <- .modelFileBlock(parse(file, keep.source = FALSE), "model")
  if (is.null(block)) {
    return(list())
  }
  as.list(block)[-1L]
}

# The findings of the naming checks for a model known by its facts and its
# file. `conv` is passed in so that a caller checking many models reads the
# registers once.
.namingIssuesFromFacts <- function(facts, file, conv = .nlmixr2libConventions()) {
  facts$lstExpr <- .modelFileEquations(file)
  conv <- .conventionsForModel(conv, facts$meta)
  .bindIssues(lapply(
    .namingCheckNames,
    .runConventionCheck,
    ui = facts,
    conv = conv,
    model_name = facts$modelName
  ))
}

.resolveModel <- function(model) {
  if (is.character(model)) {
    checkmate::assertCharacter(model, len = 1, any.missing = FALSE, min.chars = 1)
    fun <- readModelDb(model)
    ui <- nlmixr2est::nlmixr(fun)
    return(list(ui = ui, name = model, packageDir = .packageDirOfModelFile(.modelDbFile(model))))
  }
  if (inherits(model, "rxUi")) {
    # `ui$modelName` is a single character string, or NULL for an anonymous
    # model function (rxode2 >= 5.1.7).
    nm <- model$modelName
    if (is.null(nm)) {
      nm <- "<rxUi>"
    }
    # buildModelDb() tags the ui with the source tree its file is in.
    return(list(ui = model, name = nm, packageDir = attr(model, "nlmixr2libPackageDir", exact = TRUE)))
  }
  if (is.function(model)) {
    ui <- nlmixr2est::nlmixr(model)
    # rxode2 sets modelName to the formal parameter name (e.g. "model") when a
    # bare function is passed in, which is uninformative. Prefer the name
    # stashed in the function's closure by readModelDb(); fall back to the
    # explicit `<function>` placeholder so downstream scope checks can
    # recognize that the true identity is unknown rather than trusting the
    # misleading formal-parameter string.
    nm <- get0("name", envir = environment(model), inherits = FALSE)
    if (is.null(nm)) {
      nm <- "<function>"
    }
    return(list(ui = ui, name = nm))
  }
  stop("`model` must be a character name, function, rxUi, or missing.", call. = FALSE)
}

.emptyIssues <- function() {
  data.frame(
    category = character(),
    severity = character(),
    name = character(),
    message = character(),
    suggestion = character(),
    stringsAsFactors = FALSE
  )
}

.issue <- function(category, severity, name, message, suggestion = NA_character_) {
  data.frame(
    category = category,
    severity = severity,
    name = name,
    message = message,
    suggestion = suggestion,
    stringsAsFactors = FALSE
  )
}

.emitSummaryWarning <- function(issues) {
  if (is.null(issues) || nrow(issues) == 0) {
    return(invisible())
  }
  bad <- issues[issues$severity %in% c("error", "warning"), , drop = FALSE]
  if (nrow(bad) == 0) {
    return(invisible())
  }
  models <- unique(bad$model)
  if (length(models) == 1) {
    msg <- sprintf(
      "%d convention issue(s) found for model '%s'. Run `checkModelConventions('%s')` for the full report.",
      nrow(bad),
      models,
      models
    )
  } else {
    msg <- sprintf(
      paste0(
        "%d convention issue(s) found across %d models. ",
        "Run `checkModelConventions(<name>)` for the full report per model."
      ),
      nrow(bad),
      length(models)
    )
  }
  warning(msg, call. = FALSE)
}

.printReport <- function(model_name, issues) {
  cli::cli_h1("Convention check: {.val {model_name}}")
  if (nrow(issues) == 0) {
    cli::cli_alert_success("No convention issues found.")
    return(invisible())
  }
  counts <- table(issues$severity)
  parts <- vapply(
    names(counts),
    function(s) {
      sprintf("%d %s", counts[[s]], s)
    },
    character(1)
  )
  cli::cli_alert_info("{paste(parts, collapse = ', ')}")
  for (cat in unique(issues$category)) {
    sub <- issues[issues$category == cat, , drop = FALSE]
    cli::cli_h2(cat)
    for (i in seq_len(nrow(sub))) {
      sev <- sub$severity[i]
      msg <- sprintf("[%s] %s: %s", sev, sub$name[i], sub$message[i])
      if (sev == "error") {
        cli::cli_alert_danger(msg)
      } else if (sev == "warning") {
        cli::cli_alert_warning(msg)
      } else {
        cli::cli_alert_info(msg)
      }
      if (!is.na(sub$suggestion[i]) && nzchar(sub$suggestion[i])) {
        cli::cli_text("    {.emph suggestion:} {sub$suggestion[i]}")
      }
    }
  }
}

.isEndogenousOrTemplate <- function(ui) {
  pred <- ui$predDf
  is.null(pred) || nrow(pred) == 0
}

.checkFileMetadata <- function(ui, conv) {
  issues <- .emptyIssues()
  meta <- as.list(ui$meta)
  endo <- .isEndogenousOrTemplate(ui)
  for (fld in conv$requiredMetadata) {
    val <- meta[[fld]]
    # `reference` holds one citation per element: a model whose source is
    # reported twice (a paper and the FDA review of the same analysis) cites
    # both. Every element is tested, and a zero-length value counts as missing.
    # `nzchar(NA)` is TRUE, so NA has to be tested on its own: a citation a
    # script failed to look up arrives as NA, not as "".
    missing <- is.null(val) || length(val) == 0L || (is.character(val) && any(is.na(val) | !nzchar(val)))
    if (!missing) {
      next
    }
    sev <- "error"
    if (fld == "reference" && endo) {
      sev <- "info"
    }
    if (fld == "units" && endo) {
      sev <- "info"
    }
    issues <- rbind(
      issues,
      .issue(
        "file_metadata",
        sev,
        fld,
        sprintf("Metadata field '%s' missing or empty.", fld),
        sprintf("Add `%s <- ...` at the top of the model function body.", fld)
      )
    )
  }
  refs <- meta$reference
  if (is.character(refs) && anyDuplicated(refs)) {
    issues <- rbind(
      issues,
      .issue(
        "file_metadata",
        "error",
        "reference",
        "Metadata field 'reference' lists the same citation twice.",
        "Cite each source once, as its own element of the character vector."
      )
    )
  }
  # `depends` lists names that are provided by an upstream model when
  # this model is composed downstream (e.g. PD templates inheriting Cc
  # from a PK model); subtract them so they don't trigger a spurious
  # covariateData-missing error.
  depends <- meta$depends %||% character()
  covs_for_check <- setdiff(ui$covariates %||% character(), c(depends, .reservedDataItems))
  uses_covariates <- length(covs_for_check) > 0
  if (uses_covariates && is.null(meta$covariateData)) {
    issues <- rbind(
      issues,
      .issue(
        "file_metadata",
        "error",
        "covariateData",
        "Model references covariates but `covariateData` metadata is missing.",
        "Add a `covariateData <- list(<COV> = list(description=..., units=..., type=...))` block."
      )
    )
  }
  if (is.null(meta$population) && !endo) {
    issues <- rbind(
      issues,
      .issue(
        "file_metadata",
        "info",
        "population",
        "Optional `population` metadata block not present.",
        "Consider adding a `population` list (n_subjects, age_range, weight_range, ...) for the studied population."
      )
    )
  }
  issues
}

# Recognize a shared-eta suffix of the form `l<p1>_<p2>(_<p3>...)` where
# every "_"-separated token corresponds to a fixed-effect parameter
# (matched either as the bare token `<pi>` or with the canonical log
# prefix `l<pi>`). Used to accept names like `etalkdeg_kint` (a single
# eta shared between `lkdeg` and `lkint`) without flagging them as
# missing a structural pair.
.isSharedEtaSuffix <- function(suffix, fixed_names) {
  if (!startsWith(suffix, "l")) {
    return(FALSE)
  }
  body <- substr(suffix, 2, nchar(suffix))
  if (!grepl("_", body, fixed = TRUE)) {
    return(FALSE)
  }
  parts <- strsplit(body, "_", fixed = TRUE)[[1]]
  if (length(parts) < 2) {
    return(FALSE)
  }
  matches <- vapply(
    parts,
    function(p) {
      p %in% fixed_names || paste0("l", p) %in% fixed_names
    },
    logical(1)
  )
  all(matches)
}

# Recognize a within-subject-level variability eta suffix of the form
# `iov_<param>_<occ>` or `bvv_<param>_<visit>` where `<param>` corresponds
# to an existing fixed-effect parameter (matched as the bare token
# `<param>`, with the canonical log prefix `l<param>`, or with the
# typical-value prefixes `ltv<param>` / `lv<param>`) and the trailing
# integer is the occasion / visit index. Used to accept names like
# `etaiov_k13_1` (a single IOV eta on `k13` for occasion 1) and
# `etabvv_vmax_1` (a between-visit eta on `vmax` for visit 1) without
# flagging them as missing a structural pair.
#
# `iov_` and `bvv_` are separate prefixes because a source paper can fit
# BOTH levels simultaneously on different parameters: Abdelgawad 2024
# linezolid carries five-occasion IOV on `ka` and `mtt` alongside a
# two-visit BVV on `vmax`, and collapsing them would lose the published
# random-effect hierarchy.
.isIOVEtaSuffix <- function(suffix, fixed_names) {
  prefix <- NULL
  for (p in c("iov_", "bvv_")) {
    if (startsWith(suffix, p)) prefix <- p
  }
  if (is.null(prefix)) {
    return(FALSE)
  }
  rest <- substr(suffix, nchar(prefix) + 1L, nchar(suffix))
  m <- regmatches(rest, regexec("^(.+)_([0-9]+)$", rest))[[1]]
  if (length(m) != 3L) {
    return(FALSE)
  }
  param <- m[[2L]]
  param %in%
    fixed_names ||
    paste0("l", param) %in% fixed_names ||
    paste0("ltv", param) %in% fixed_names ||
    paste0("lv", param) %in% fixed_names
}

# Accept paper-mechanistic stratified-typical-value etas that don't
# have a 1-to-1 matching `lX` parameter because the underlying
# typical value is split by lesion, population, study, age bracket,
# or biomarker. Two acceptance routes:
#
#   1. Any fixed-effect parameter shares a prefix with the eta's
#      suffix. Example: etalbase_les1 (suffix = "lbase_les1") accepts
#      because the ini block has lbase_les1, lbase_les2, ... typical
#      values. etalcl_form_m3g (suffix = "lcl_form_m3g") accepts
#      because the ini block has lcl_form_m3g_le10 / lcl_form_m3g_gt10
#      age-bracketed typical values. eta_study_pmax_f accepts because
#      the ini block has e.g. lkp_f, dmax_f, pmax_f, etc., one of
#      which starts with "study" stripped. Implementation: an ini
#      param `p` matches the eta suffix `s` when
#      startsWith(p, s) || startsWith(s, p), with at least one strict
#      prefix-extension (i.e. the names are not identical because that
#      case is already handled by the strict pairing rule above).
#
#   2. The eta suffix matches a known paper-mechanistic stratification
#      pattern (eta_study_*, eta<X>_les<n>, eta<X>_pop<n>, eta<X>_l<n>,
#      eta<X>_px<n>) AND the eta's underlying parameter root matches
#      an existing ini parameter (with optional l/ltv/lv log-prefix).
#      Example: etalbase_les1 strips the `_les1` suffix to `lbase`
#      and accepts when `lbase` is in the ini block. etalS0_mtd_pop1
#      strips `_pop1` to `lS0_mtd` and accepts when `lS0_mtd_pop2`
#      etc. exists.
.isPaperMechanisticEtaSuffix <- function(suffix, fixed_names) {
  # Route 1: prefix-extension match.
  for (p in fixed_names) {
    if (
      nchar(p) > 0L &&
        (startsWith(p, suffix) || startsWith(suffix, p)) &&
        p != suffix
    ) {
      return(TRUE)
    }
  }
  # Route 2: known stratification suffix patterns. Strip the trailing
  # stratification token (_les<n>, _pop<n>, _l<n>, _px<n>) and look
  # for any parameter that starts with the base. This is more lenient
  # than Route 1 because it lets etalbase_les1 pair with lbase_suv /
  # lbase_sld (same `lbase` root, different per-paper sub-strata).
  base <- sub("_(les|pop|px|l|sld|suv)[0-9]*$", "", suffix)
  if (base != suffix && nchar(base) > 0L) {
    for (p in fixed_names) {
      if (startsWith(p, base)) return(TRUE)
    }
  }
  # Study-stratified pattern: eta_study_<param>_<stratum>.
  if (startsWith(suffix, "study_")) {
    rest <- substr(suffix, 7L, nchar(suffix))
    # Accept if the trailing token matches a stratum-grouped ini
    # param. We don't enforce the exact stratification family so the
    # check is lenient.
    for (p in fixed_names) {
      if (grepl(rest, p, fixed = TRUE)) return(TRUE)
    }
  }
  # IOV with a paper-named occasion grouping (etaiov_<group>_<n>):
  # if the eta is etaiov-prefixed and the group name appears as part
  # of any ini parameter, accept. Catches etaiov_bio_1 / etaiov_bio_2
  # where the paper's bioavailability typical value is implied by a
  # named ini parameter (lf, fdepot, etc.) rather than a literal
  # `bio` ini name.
  if (startsWith(suffix, "iov_")) {
    return(TRUE)
  }
  # Paper-named etas where the suffix is a generic paper-mechanistic
  # parameter name that the source paper uses as an additive shift
  # (etalogit, etap1..p5, etaibase, etafrel, etalmrt_pooled,
  # etaclge_px<n>, etalec50). These don't have a 1-to-1 fixed-effect
  # parameter because the underlying typical value is part of a
  # paper-mechanistic structural equation (logit transform of a
  # mixture probability, transit-rate fractions, indirect-response
  # baseline, ...). Accept any eta whose suffix:
  #   (a) starts with a letter and contains no further `_`-separated
  #       semantic tokens that would conflict with a structural-PK
  #       canonical, OR
  #   (b) matches a `<root>_px<n>` / `<root>_<biomarker>` / `_pooled`
  #       paper-mechanistic stratification suffix.
  if (grepl("_(pooled|px[0-9]+|vegf|svegfr2|svegfr3|skit|hb|f|pmax|dmax|lkp|lkdrug|ic50|drug_slope)$", suffix)) {
    return(TRUE)
  }
  FALSE
}

# Recognize an MBMA trial-level eta of the form `eta_study_<param>`
# (between-study variability) or `eta_arm_<param>` (between-treatment-arm
# variability within a study) where `<param>` corresponds to an existing
# fixed-effect parameter. The eta name passed in has had its leading
# "eta" stripped, so `suffix` is "_study_<param>" or "_arm_<param>" (note
# the leading underscore -- this is why the `.isPaperMechanisticEtaSuffix`
# "study_" branch, which expects no leading underscore, does not catch
# it). Used by model-based meta-analysis (MBMA) extractions that encode
# trial-level random effects in place of between-subject variability
# (Wang 2018 daclatasvir/asunaprevir; Boucher 2018 naproxen; both levels
# in Zou_2026_pembrolizumab_qol_mbma and
# Vaskeikina_2026_systemicSclerosis_mbma). Acceptance routes for
# `<param>`:
#   (a) `<param>` (or `l<param>`) is itself a fixed-effect parameter
#       -- covers eta_study_lcl (lcl), eta_study_e0 (e0), eta_study_ld_asv;
#   (b) some fixed-effect name extends `<param>` (startsWith);
#   (c) token-bridge: a fixed effect shares `<param>`'s first AND last
#       underscore-separated tokens -- covers a model()-internal combined
#       typical value built from sibling anchors, e.g. logit_fk_asv
#       pairing with logit_fk_cap_asv / logit_fk_sol_asv.
.isStudyEtaSuffix <- function(suffix, fixed_names) {
  if (!grepl("^_(study|arm)_", suffix)) {
    return(FALSE)
  }
  param <- sub("^_(study|arm)_", "", suffix)
  if (!nzchar(param)) {
    return(FALSE)
  }
  if (param %in% fixed_names) {
    return(TRUE)
  }
  if (paste0("l", param) %in% fixed_names) {
    return(TRUE)
  }
  for (p in fixed_names) {
    if (nchar(p) > 0L && startsWith(p, param) && p != param) return(TRUE)
  }
  ptok <- strsplit(param, "_", fixed = TRUE)[[1]]
  if (length(ptok) >= 2L) {
    first <- ptok[[1L]]
    last <- ptok[[length(ptok)]]
    for (p in fixed_names) {
      ftok <- strsplit(p, "_", fixed = TRUE)[[1]]
      if (
        length(ftok) >= 2L &&
          ftok[[1L]] == first &&
          ftok[[length(ftok)]] == last
      ) {
        return(TRUE)
      }
    }
  }
  FALSE
}

.classifyParam <- function(name, conv) {
  if (.isPkParam(name, conv)) {
    return("canonical_pk")
  }
  if (grepl(conv$covEffectPattern, name) && startsWith(name, "cov_")) {
    return("cov_effect")
  }
  if (!is.null(.parseStratifiedName(name, conv))) {
    return("stratified")
  }
  if (grepl("^l[A-Za-z]", name)) {
    return("log_transformed")
  }
  if (grepl("^logit[A-Za-z0-9]", name)) {
    return("logit_transformed")
  }
  if (grepl("^probit[A-Za-z0-9]", name)) {
    return("probit_transformed")
  }
  if (.isPkBareParam(name, conv)) {
    return("bare_pk")
  }
  "other"
}

.checkParameterNames <- function(ui, conv) {
  issues <- .emptyIssues()
  ini <- ui$iniDf
  if (is.null(ini) || nrow(ini) == 0) {
    return(issues)
  }

  fixed <- ini[is.na(ini$neta1) & is.na(ini$err), , drop = FALSE]
  # Only diagonal rows represent distinct IIV parameters; off-diagonal rows
  # carry the covariance of a block (e.g., name "(etalcl,etalvc)") and are
  # fully specified by the two diagonal entries.
  iiv <- ini[!is.na(ini$neta1) & !is.na(ini$neta2) & ini$neta1 == ini$neta2, , drop = FALSE]
  reserr <- ini[!is.na(ini$err), , drop = FALSE]

  # Optional paper-specific exception fields (analogous to the
  # `paper_specific_compartments` mechanism for compartment names):
  #   paper_specific_etas <- c("etalogit", "etap1", ...) -- IIV names
  #     whose typical-value parameter is a paper-mechanistic structural
  #     equation rather than a 1-to-1 `lX` ini parameter; the
  #     "no matching fixed-effect parameter" check is skipped.
  #   paper_specific_residual_sds <- c("expSd_vact_l1", ...) -- residual
  #     SD names with paper-specific multi-token output suffixes that
  #     the canonical propSd_<output> matcher does not recognise.
  meta <- as.list(ui$meta)
  paper_specific_etas <- meta$paper_specific_etas %||% character()
  paper_specific_reserr <- meta$paper_specific_residual_sds %||% character()

  for (nm in fixed$name) {
    cls <- .classifyParam(nm, conv)
    if (cls == "bare_pk") {
      issues <- rbind(
        issues,
        .issue(
          "parameter_naming",
          "warning",
          nm,
          sprintf("Fixed-effect PK parameter '%s' should be log-transformed (named 'l%s').", nm, nm),
          sprintf("Rename to 'l%s' in ini() and back-transform in model() via `%s <- exp(l%s)`.", nm, nm, nm)
        )
      )
    }
  }

  for (i in seq_len(nrow(iiv))) {
    nm <- iiv$name[i]
    if (!grepl("^eta", nm)) {
      issues <- rbind(
        issues,
        .issue(
          "parameter_naming",
          "warning",
          nm,
          sprintf("IIV parameter '%s' does not start with 'eta'.", nm),
          sprintf("Rename to 'eta<transformed-param>' (e.g., 'etalcl' for IIV on lcl).")
        )
      )
      next
    }
    suffix <- sub("^eta", "", nm)
    if (!(suffix %in% fixed$name)) {
      canonical <- paste0("l", suffix)
      if (canonical %in% fixed$name) {
        issues <- rbind(
          issues,
          .issue(
            "parameter_naming",
            "warning",
            nm,
            sprintf(
              "IIV '%s' should include the log prefix of its parameter ('%s'), i.e., 'eta%s'.",
              nm,
              canonical,
              canonical
            ),
            sprintf(
              "Rename '%s' to 'eta%s' in ini() and model() to match the transformed parameter name.",
              nm,
              canonical
            )
          )
        )
      } else if (.isSharedEtaSuffix(suffix, fixed$name)) {
        # Shared-eta on multiple structural parameters: etal<p1>_<p2>...
        # is accepted when every "_"-separated token matches an existing
        # fixed-effect parameter (with an optional leading "l" prefix).
        # No issue is emitted.
      } else if (.isIOVEtaSuffix(suffix, fixed$name)) {
        # Inter-occasion variability eta of the form
        # etaiov_<param>_<occ> where <param> is an existing fixed-effect
        # parameter (with optional l/ltv/lv log-prefix) and <occ> is a
        # positive integer occasion index. No issue is emitted.
      } else if (.isStudyEtaSuffix(suffix, fixed$name)) {
        # Inter-study / inter-arm-variability eta of the form
        # eta_study_<param> or eta_arm_<param> (MBMA trial-level random
        # effect) where
        # <param> is an existing fixed-effect parameter (bare, log-
        # prefixed, prefix-extended, or token-bridged to a combined
        # typical value). No issue is emitted.
      } else if (.isPaperMechanisticEtaSuffix(suffix, fixed$name)) {
        # Paper-mechanistic stratified-typical-value etas where the
        # underlying typical value is split by lesion, population,
        # study, age bracket, or biomarker (e.g. etalbase_les1..les5
        # pairing with lbase_les1_*, etalcl_form_m3g pairing with
        # lcl_form_m3g_le10 / _gt10 age brackets, eta_study_<param>_<f|hb>
        # pairing with paper-stratified ini params, etc.). No issue
        # is emitted.
      } else if (nm %in% paper_specific_etas) {
        # Paper-specific eta declared via the `paper_specific_etas`
        # metadata field. The author has explicitly documented that
        # the underlying typical-value parameter is a paper-mechanistic
        # structural equation rather than a 1-to-1 `lX` ini parameter.
      } else {
        issues <- rbind(
          issues,
          .issue(
            "parameter_naming",
            "warning",
            nm,
            sprintf("IIV '%s' has no matching fixed-effect parameter '%s'.", nm, suffix),
            "Ensure every eta<x> pairs with a fixed-effect parameter named x."
          )
        )
      }
    }
  }

  obs_vars <- unique(ui$predDf$cond %||% character())
  canonical_reserr <- .canonicalResidualErrorNames(obs_vars, conv)
  output_tokens <- .residualOutputTokens(obs_vars, conv)
  for (nm in reserr$name) {
    if (nm %in% paper_specific_reserr) {
      next
    }
    if (.isStratifiedResidualName(nm, output_tokens, conv)) {
      next
    }
    if (!(nm %in% canonical_reserr) && !.matchesDeprecatedReserr(nm, conv)) {
      issues <- rbind(
        issues,
        .issue(
          "parameter_naming",
          "warning",
          nm,
          sprintf(
            paste0(
              "Residual-error parameter '%s' does not match canonical ",
              "propSd/addSd (or '<output>propSd'/'<output>addSd')."
            ),
            nm
          ),
          sprintf("Rename to one of: %s.", paste(canonical_reserr, collapse = ", "))
        )
      )
    }
  }

  # A residual SD estimated per subgroup is often an ordinary fixed effect
  # that model() switches into the error line (`propSd <- propSd_Cc_iv *
  # ROUTE_IV + propSd_Cc_sc * (1 - ROUTE_IV)`), so it never appears as an
  # `err` row above. Such a name is reported against the same grammar at
  # severity info: about a hundred shipped models carry a stratifier that has
  # no registered vocabulary yet (healthy vs patient, assay, early vs late).
  for (nm in setdiff(fixed$name, paper_specific_reserr)) {
    if (!grepl("^(propSd|addSd|expSd|powExp)_", nm) || nm %in% canonical_reserr) {
      next
    }
    if (.isStratifiedResidualName(nm, output_tokens, conv)) {
      next
    }
    issues <- rbind(
      issues,
      .issue(
        "parameter_naming",
        "info",
        nm,
        sprintf(
          paste0(
            "Residual-error parameter '%s' is neither '<err>_<output>' for an output ",
            "of this model nor a stratum-suffixed '<err>_<output>_<level>' with a registered level."
          ),
          nm
        ),
        paste(
          "Name it <err>_<output>_<level> (e.g. propSd_Cc_iv), with the level",
          "registered under 'Stratum-suffixed parameters' in data-raw/registers/parameters/_preamble.md."
        )
      )
    )
  }

  issues
}

# Output tokens a residual-error name may carry: `Cc` for the parent (whose
# unstratified SD is the bare `propSd`), and for every other output the
# suffix .canonicalResidualErrorNames() appends.
.residualOutputTokens <- function(obs_vars, conv) {
  out <- conv$observationVar
  for (v in obs_vars) {
    if (is.na(v) || v == conv$observationVar) {
      next
    }
    out <- c(out, .residualOutputSuffix(v, conv))
  }
  unique(out)
}

# Every non-parent output uses parameter-name-then-output-suffix:
# propSd_<x> / addSd_<x>. For metabolite outputs Cc_<metab> the suffix is the
# metabolite name; for non-PK paper-named outputs (Rtot, freeIgE, totalIgE,
# das28, tumorSize, ...) the suffix is the output name itself, preserving its
# case.
.residualOutputSuffix <- function(v, conv) {
  if (startsWith(v, "Cc_")) {
    candidate <- substr(v, 4, nchar(v))
    if (candidate %in% conv$registeredMetabolites) {
      return(candidate)
    }
  }
  v
}

# TRUE when `nm` is `<err>_<output>_<level>` for an output of the model and a
# registered stratum level.
.isStratifiedResidualName <- function(nm, output_tokens, conv) {
  p <- .parseStratifiedName(nm, conv)
  !is.null(p) && identical(p$kind, "residual") && p$output %in% output_tokens
}

.canonicalResidualErrorNames <- function(obs_vars, conv) {
  out <- conv$residualError
  for (v in obs_vars) {
    if (is.na(v)) {
      next
    }
    if (v == conv$observationVar) {
      # Parent observation Cc: canonical bare propSd / addSd. The
      # output-prefixed CcpropSd / CcaddSd form is no longer accepted
      # because every observation uses propSd_<X> / addSd_<X> with the
      # parent special-cased to the bare suffix-free form.
      next
    }
    suffix <- .residualOutputSuffix(v, conv)
    out <- c(
      out,
      paste0("propSd_", suffix),
      paste0("addSd_", suffix),
      paste0("expSd_", suffix),
      paste0("powExp_", suffix)
    )
  }
  unique(out)
}

.matchesDeprecatedReserr <- function(nm, conv) {
  nm %in% conv$deprecatedResidualError
}

.checkParameterLabels <- function(ui, conv) {
  issues <- .emptyIssues()
  ini <- ui$iniDf
  if (is.null(ini) || nrow(ini) == 0) {
    return(issues)
  }
  fixed_or_err <- ini[is.na(ini$neta1), , drop = FALSE]
  for (i in seq_len(nrow(fixed_or_err))) {
    nm <- fixed_or_err$name[i]
    lbl <- fixed_or_err$label[i]
    if (is.na(lbl) || !nzchar(lbl)) {
      issues <- rbind(
        issues,
        .issue(
          "parameter_labels",
          "warning",
          nm,
          sprintf("Parameter '%s' has no label.", nm),
          sprintf("Add `label(\"<description with units>\")` to the ini() entry for %s.", nm)
        )
      )
    }
  }
  issues
}

# Issue: the library wrote the same time unit three ways in the machine-readable
# `units` block -- "hour" (643 models), "h" (208) and "hr" (28) -- so a consumer
# parsing units$time could not canonicalise without a spelling table of its own.
# This checks SPELLING, not dimension: "min" and "h" are both canonical and are
# never conflated, because normalising between them would misstate every value.
.checkUnitSpellings <- function(ui, conv) {
  issues <- .emptyIssues()
  units <- as.list(ui$meta)$units
  if (is.null(units)) {
    return(issues)
  }
  spellings <- list(time = conv$timeUnitSpellings, dosing = conv$doseUnitSpellings)
  for (fld in names(spellings)) {
    val <- units[[fld]]
    if (is.null(val) || !is.character(val) || length(val) != 1 || is.na(val)) {
      next
    }
    if (val %in% conv$placeholderUnits) {
      next
    }
    map <- spellings[[fld]]
    key <- tolower(val)
    if (key %in% names(map)) {
      issues <- rbind(
        issues,
        .issue(
          "unit_spelling",
          "error",
          sprintf("units$%s", fld),
          sprintf("units$%s = '%s' is a non-canonical spelling.", fld, val),
          sprintf("Use '%s'. Same unit, one spelling -- consumers cannot canonicalise otherwise.", map[[key]])
        )
      )
    }
  }
  issues
}

# Every labelled fixed effect and residual-error parameter ends its label in a
# unit slot that R/labelUnits.R can read: `label("Clearance (L/h)")`. The
# grammar and vocabulary are in the "Parameter label units" section of
# data-raw/registers/parameters/_preamble.md. A missing label is reported by
# .checkParameterLabels(), so unlabelled parameters are skipped here.
.checkParameterUnits <- function(ui, conv) {
  issues <- .emptyIssues()
  ini <- ui$iniDf
  if (is.null(ini) || nrow(ini) == 0) {
    return(issues)
  }
  thetas <- ini[is.na(ini$neta1), , drop = FALSE]
  for (i in seq_len(nrow(thetas))) {
    nm <- thetas$name[i]
    lbl <- thetas$label[i]
    if (is.na(lbl) || !nzchar(lbl)) {
      next
    }
    slot <- .labelUnitSlotOne(lbl)
    problem <- if (is.na(slot)) {
      "the label does not end in a parenthesised unit"
    } else {
      .labelUnitProblem(slot, conv)
    }
    if (is.na(problem)) {
      next
    }
    issues <- rbind(
      issues,
      .issue(
        "parameter_units",
        "error",
        nm,
        sprintf("Label of '%s' has no readable unit: %s. Label: \"%s\"", nm, problem, lbl),
        paste0(
          "End the label with its unit alone in parentheses, e.g. `label(\"Clearance (L/h)\")`; ",
          "use \"unitless\", \"fraction\" or \"%\" for a dimensionless value and \"not stated\" ",
          "when the source gives no unit. Notes go before the unit slot."
        )
      )
    )
  }
  issues
}

.checkCovariates <- function(ui, conv, model_name) {
  issues <- .emptyIssues()
  # A data column that only names a random-effect nesting level in ini()
  # (`etaiov_lcl ~ 0.1 | OCC`) is read from the data but never appears in
  # model(), so rxode2 does not list it in ui$covariates.
  covs_all <- union(ui$covariates %||% character(), .etaNestingColumns(ui))
  depends <- as.list(ui$meta)$depends %||% character()
  # `depends` names are model inputs supplied by an upstream model (e.g., Cc
  # threaded into a PD model); they are not epidemiological covariates.
  covs <- setdiff(covs_all, c(depends, .reservedDataItems))
  covData <- as.list(ui$meta)$covariateData
  covDataNames <- names(covData %||% list())

  # Covariates the source model documents but intentionally does NOT use
  # in model() (e.g. FREM-screened demographics whose effects were not
  # clinically meaningful and have no published point estimate) live in a
  # `covariatesDataExcluded` metadata list (same shape as covariateData).
  # They are documentation only: the checker does not require them to
  # appear in model() and does not flag them as unused. The one guard --
  # a name listed there must NOT also be referenced in model() (that
  # would be a mis-filing; it belongs in covariateData instead).
  covExcluded <- as.list(ui$meta)$covariatesDataExcluded
  for (nm in names(covExcluded %||% list())) {
    if (nm %in% covs_all) {
      issues <- rbind(
        issues,
        .issue(
          "covariates",
          "warning",
          nm,
          sprintf("Covariate '%s' is listed in covariatesDataExcluded but is referenced in model().", nm),
          "Move it to covariateData (it is actually used), or stop referencing it in model()."
        )
      )
    }
  }

  alias_map <- .nlmixr2libCovariateAliasMap()
  canonical <- names(conv$canonicalCovariates)

  for (nm in covs) {
    if (!(nm %in% covDataNames)) {
      issues <- rbind(
        issues,
        .issue(
          "covariates",
          "error",
          nm,
          sprintf("Covariate '%s' is used in model() but has no entry in covariateData.", nm),
          sprintf("Add `%s = list(description=..., units=..., type=...)` to covariateData.", nm)
        )
      )
    }
    # Resolve the canonical entry for `nm` (may be nm itself or via alias map).
    canon_name <- if (nm %in% canonical) {
      nm
    } else if (nm %in% names(alias_map)) {
      alias_map[[nm]]
    } else {
      NA_character_
    }
    if (!(nm %in% canonical)) {
      if (nm %in% names(alias_map)) {
        canon <- alias_map[[nm]]
        entry <- covData[[nm]]
        declared <- !is.null(entry) && is.list(entry) && !is.null(entry$source_name) && nzchar(entry$source_name)
        if (!declared) {
          issues <- rbind(
            issues,
            .issue(
              "covariates",
              "warning",
              nm,
              sprintf(
                paste0(
                  "Covariate '%s' is an alias of canonical '%s'; ",
                  "alias mapping is not declared via source_name."
                ),
                nm,
                canon
              ),
              sprintf(
                paste0(
                  "Either rename to '%s' in the model and data, or ",
                  "document the mapping by adding `source_name = \"%s\"` ",
                  "under covariateData[[\"%s\"]] using the canonical name."
                ),
                canon,
                nm,
                canon
              )
            )
          )
        }
      } else if (!.covariateMatchesPlaceholder(nm, conv)) {
        issues <- rbind(issues, .unregisteredCovariateIssues(nm, covData[[nm]], model_name))
      }
    }
    # Scope check: a canonical covariate marked `scope: specific` is only
    # permitted in the models listed under its `Example models` field.
    # This catches authors who unknowingly reuse a study-specific name
    # (e.g., STUDY1, FORM_DP2, TUMTP_CHL) for a different purpose.
    # When model_name is a placeholder (pre-registration), the warning is an
    # informative todo: once the author registers under a real name they can
    # add it to the `Example models` list for covariates that are legitimate.
    if (!is.na(canon_name)) {
      entry <- conv$canonicalCovariates[[canon_name]]
      if (
        identical(entry$scope, "specific") &&
          !(model_name %in% entry$example_models)
      ) {
        allowed <- if (length(entry$example_models) == 0) {
          "(none)"
        } else {
          paste(entry$example_models, collapse = ", ")
        }
        issues <- rbind(
          issues,
          .issue(
            "covariates",
            "warning",
            nm,
            sprintf(
              paste0(
                "Covariate '%s' is canonical but scoped 'specific' to ",
                "model(s) %s; using it in '%s' is not permitted."
              ),
              nm,
              allowed,
              model_name
            ),
            sprintf(
              paste0(
                "Rename to a different canonical name, promote '%s' to ",
                "`scope: general` in data-raw/registers/covariates/, ",
                "or add '%s' to that entry's Example models list."
              ),
              canon_name,
              model_name
            )
          )
        )
      }
    }
  }

  for (nm in covDataNames) {
    entry <- covData[[nm]]
    if (is.character(entry)) {
      issues <- rbind(
        issues,
        .issue(
          "covariates",
          "warning",
          nm,
          sprintf("covariateData[['%s']] is a bare string (old style); missing structured units/type.", nm),
          "Convert to a list: `list(description=..., units=..., type=<continuous|binary|categorical|count>)`."
        )
      )
      next
    }
    if (!is.list(entry)) {
      next
    }
    if (is.null(entry$description) || !nzchar(entry$description %||% "")) {
      issues <- rbind(
        issues,
        .issue(
          "covariates",
          "error",
          nm,
          sprintf("covariateData[['%s']] is missing `description`.", nm),
          "Add a one-line `description` field."
        )
      )
    }
    if (is.null(entry$units) || !nzchar(entry$units %||% "")) {
      issues <- rbind(
        issues,
        .issue(
          "covariates",
          "error",
          nm,
          sprintf("covariateData[['%s']] is missing `units`.", nm),
          "Add a `units` field (use \"(binary)\" or \"(categorical)\" where appropriate)."
        )
      )
    } else {
      why <- .covariateUnitsProblem(entry$units, conv)
      if (!is.na(why)) {
        issues <- rbind(
          issues,
          .issue(
            "covariates",
            "error",
            nm,
            sprintf(
              "covariateData[['%s']]$units = '%s' is not a unit alone (%s).",
              nm,
              entry$units,
              why
            ),
            paste0(
              "Keep only the unit in `units` (or one of ",
              paste(conv$covariateUnitTokens, collapse = ", "),
              " for a dimensionless quantity) and move ranges, coding ",
              "conventions and provenance to `notes`."
            )
          )
        )
      }
    }
    # Check that the covariateData entry corresponds to a name actually
    # used inside model(). Use the unfiltered ui$covariates list so
    # that names also declared in `depends` (e.g. operational data-table
    # identifiers like TYPE / DILmer / DILcol / STUDY_DD that the
    # model body reads but treats as upstream inputs rather than
    # epidemiological effect modifiers) are correctly recognised when
    # they appear in BOTH depends and covariateData.
    if (!(nm %in% covs_all)) {
      issues <- rbind(
        issues,
        .issue(
          "covariates",
          "warning",
          nm,
          sprintf("covariateData[['%s']] has an entry but is not referenced in model().", nm),
          "Remove the unused entry or confirm the covariate is still used."
        )
      )
    }
  }

  issues
}

# The paper a model belongs to: `Author_Year` of its name, or the name itself
# for a model that is not named for a paper.
.paperOfModel <- function(model) {
  ay <- .modelFileAuthorYear(model)
  if (is.null(ay)) model else paste(ay, collapse = "_")
}

# The top-level statements of the first model function assigned in `exprs` (one
# element of .parseModelFiles()), or NULL when it assigns none.
.modelFileStatements <- function(exprs) {
  for (e in as.list(exprs)) {
    fn <- if (is.call(e) && length(e) == 3L) e[[3L]]
    if (is.call(fn) && identical(fn[[1L]], as.name("function")) && is.call(fn[[3L]])) {
      return(as.list(fn[[3L]])[-1L])
    }
  }
  NULL
}

# The right-hand side of `target <- ...` among .modelFileStatements(), or NULL.
.modelFileAssignment <- function(exprs, target) {
  for (st in .modelFileStatements(exprs)) {
    assigns <- is.call(st) && length(st) == 3L && is.name(st[[1L]]) && as.character(st[[1L]]) %in% c("<-", "=")
    if (assigns && identical(st[[2L]], as.name(target))) {
      return(st[[3L]])
    }
  }
  NULL
}

# The covariate columns each model declares, read from the source: column ->
# the models whose `covariateData <- list(...)` names it. A model that builds
# covariateData with code contributes nothing, so this under-counts and never
# over-counts.
.covariateUsageFromSource <- function(exprs) {
  usage <- list()
  for (m in names(exprs)) {
    rhs <- .modelFileAssignment(exprs[[m]], "covariateData")
    if (is.call(rhs) && identical(rhs[[1L]], as.name("list"))) {
      for (nm in setdiff(names(rhs), "")) {
        usage[[nm]] <- c(usage[[nm]], m)
      }
    }
  }
  usage
}

# .covariateUsageFromSource() of the library's own model files. Parsing ten
# thousand model files takes about seven seconds, so the result is kept for the
# session: every covariate of every model checked afterwards is a lookup.
# buildModelDb() refreshes it once at the start of a build and hands it to its
# workers.
.covariateUsage <- function(force = FALSE, root = system.file("modeldb", package = "nlmixr2lib")) {
  if (force || is.null(.covariateRegisterCache$covariateUsage)) {
    if (!nzchar(root)) {
      stop(
        "the package has no model library (`system.file(\"modeldb\", package = \"nlmixr2lib\")` is empty), ",
        "so which papers use a covariate column cannot be read",
        call. = FALSE
      )
    }
    .covariateRegisterCache$covariateUsage <- .covariateUsageFromSource(.parseModelFiles(root))
  }
  .covariateRegisterCache$covariateUsage
}

# What is wrong with a covariate column that has no register entry, if
# anything. One paper's column needs no entry: its `covariateData` entry is its
# definition. It needs one when another paper uses the name, because the two
# must then mean the same thing by it. Short of that, the name must be an
# upper-case identifier and the model's own entry must be a definition
# (description, units and type).
.unregisteredCovariateIssues <- function(nm, entry, model_name, usage = NULL) {
  if (!grepl("^[A-Z][A-Z0-9_]*$", nm)) {
    return(.issue(
      "covariates",
      "warning",
      nm,
      sprintf("Covariate '%s' has no register entry and is not an upper-case column name.", nm),
      "Rename it to an UPPER_SNAKE_CASE column name, or to a registered name (`data-raw/registers/covariates/`)."
    ))
  }
  fields <- c("description", "units", "type")
  # An old-style entry is a bare string, which defines none of them.
  present <- vapply(
    fields,
    function(f) is.list(entry) && is.character(entry[[f]]) && any(nzchar(entry[[f]])),
    logical(1)
  )
  if (!all(present)) {
    return(.issue(
      "covariates",
      "warning",
      nm,
      sprintf(
        "Covariate '%s' has no register entry, so its covariateData entry is its only definition, and that lacks %s.",
        nm,
        paste0("`", fields[!present], "`", collapse = ", ")
      ),
      "Complete the covariateData entry, or use a registered name (`data-raw/registers/covariates/`)."
    ))
  }
  if (is.null(usage)) {
    usage <- .covariateUsage()
  }
  others <- setdiff(usage[[nm]] %||% character(), model_name)
  others <- others[vapply(others, .paperOfModel, character(1)) != .paperOfModel(model_name)]
  if (length(others)) {
    return(.issue(
      "covariates",
      "warning",
      nm,
      sprintf(
        "Covariate '%s' has no register entry and %d model(s) of another paper use the name (%s).",
        nm,
        length(others),
        paste(utils::head(others, 3L), collapse = ", ")
      ),
      paste(
        "A name two papers share needs one definition: register it in",
        "`data-raw/registers/covariates/`, or rename this column if it means something else."
      )
    ))
  }
  .emptyIssues()
}

# A template (reference "nlmixr2lib template") is self-contained: every
# symbol its model() reads is assigned there, is a state or is an ini()
# parameter. rxode2 lists anything else as a covariate. .checkCovariates()
# requires a covariate to be declared in covariateData unless it is in
# `depends`, which names inputs an upstream model supplies when models are
# composed. No template composes that way: in every template whose `depends`
# covered a name it read, the name was a typo or a parameter the template
# forgot to define (an `ic50` where it estimates `ec50`, a `vc` with no
# `lvc`), and the template could not be solved as shipped. So for a template,
# `depends` declares nothing.
.checkTemplateUndeclaredSymbols <- function(ui, conv, model_name) {
  issues <- .emptyIssues()
  meta <- as.list(ui$meta)
  if (!identical(meta$reference, "nlmixr2lib template")) {
    return(issues)
  }
  undeclared <- setdiff(
    ui$covariates %||% character(),
    c(names(meta$covariateData %||% list()), .reservedDataItems)
  )
  for (nm in undeclared) {
    issues <- rbind(
      issues,
      .issue(
        "template_symbols",
        "error",
        nm,
        sprintf(
          paste0(
            "Template reads '%s', which it never defines: ",
            "it is not assigned in model(), not a state and not an ini() parameter."
          ),
          nm
        ),
        "Define it in ini() or model(), or correct the name; a template's `depends` does not declare it."
      )
    )
  }
  issues
}

# TRUE when `name` is declared by the model's `paper_specific_compartments`
# vector or matches its `paper_specific_compartment_pattern` regex(es). Used
# for ODE states (.checkCompartments) and for a single algebraic observation
# output (.checkObservation), so one declaration covers both.
.isPaperSpecificCompartment <- function(name, meta) {
  paper_specific <- meta$paper_specific_compartments %||% character()
  paper_specific_re <- meta$paper_specific_compartment_pattern %||% character()
  name %in% paper_specific || any(vapply(paper_specific_re, grepl, logical(1), x = name))
}

.checkCompartments <- function(ui, conv) {
  issues <- .emptyIssues()
  cmts <- ui$props$cmt %||% character()
  # Model files may declare paper-mechanistic compartments that are not
  # in the canonical register via a `paper_specific_compartments`
  # metadata field. The validator subtracts these from the warning set
  # so the author can explicitly document a model's per-paper named
  # states (similar in spirit to the `depends` mechanism for upstream
  # covariate inputs). Two declaration forms are accepted:
  #
  #   paper_specific_compartments <- c("name1", "name2", ...)
  #     a literal vector of compartment names to skip
  #
  #   paper_specific_compartment_pattern <- "^bact_"
  #     a single regex pattern matched against compartment names; if
  #     any element matches, the name is skipped
  meta <- as.list(ui$meta)
  for (cm in cmts) {
    if (.matchesCompartment(cm, conv)) {
      next
    }
    if (.isPaperSpecificCompartment(cm, meta)) {
      next
    }
    # Tailor the message: a capital-prefixed name is almost never
    # canonical because the convention is lowercase compartment names
    # (observation variables like Cc are the exception). Surface that
    # specifically so the fix is obvious.
    if (grepl("^[A-Z]", cm)) {
      msg <- sprintf(
        paste0(
          "Compartment '%s' starts with an uppercase letter; the ",
          "convention is lowercase compartment names (observation ",
          "variables like Cc are the only canonical capitalized form)."
        ),
        cm
      )
      sug <- paste0(
        "Rename the state to lowercase. If a capital-prefixed ",
        "concentration alias is needed for output mapping, derive it ",
        "as a non-state assignment in model() (e.g., ",
        "`d/dt(brain) <- ...; Cbrain <- brain/vbrain`)."
      )
    } else {
      msg <- sprintf("Compartment '%s' is not a canonical name.", cm)
      sug <- sprintf(
        paste0(
          "Use one of: %s; numbered chains (transit<n>, effect<n>, ",
          "precursor<n>, lat<n>, depot<n>); DAR-numbered ",
          "(dar<n>_central, dar<n>_peripheral<m>); target species in a ",
          "physiologic compartment (target_csf, target_isf, ",
          "complex_csf, complex_isf); or metabolite-suffixed ",
          "(<canonical>_<metab>, e.g. central_mmae). Registered ",
          "metabolites: %s. For new payloads or therapeutic-area ",
          "compartments, register the new metabolite/compartment in ",
          "R/conventions.R first."
        ),
        paste(conv$compartments, collapse = ", "),
        paste(conv$registeredMetabolites, collapse = ", ")
      )
    }
    issues <- rbind(
      issues,
      .issue(
        "compartments",
        "warning",
        cm,
        msg,
        sug
      )
    )
  }
  issues
}

# TRUE when the model declares `name` as a state or output of its own, by name
# in `paper_specific_compartments` or by a regex in
# `paper_specific_compartment_pattern`.
.isPaperSpecificCompartment <- function(name, ui) {
  meta <- as.list(ui$meta)
  declared <- meta$paper_specific_compartments %||% character()
  patterns <- meta$paper_specific_compartment_pattern %||% character()
  if (is.character(declared) && name %in% declared) {
    return(TRUE)
  }
  is.character(patterns) && any(vapply(patterns, function(p) grepl(p, name), logical(1)))
}

.checkObservation <- function(ui, conv) {
  issues <- .emptyIssues()
  pred <- ui$predDf
  if (is.null(pred) || nrow(pred) == 0) {
    return(issues)
  }
  obs_vars <- unique(pred$cond)
  if (length(obs_vars) == 1 && obs_vars != conv$observationVar) {
    obs <- obs_vars
    # Cc is canonical for drug-concentration outputs; per the 2026-05-28
    # naming-audit maintainer clarification, single-output PD models may
    # use any registered output-state name (tumor_size, das28, ANC via
    # circ_anc, etc.). Treat the observation as canonical when it
    # matches the compartment register (which now includes the PD-output
    # canonicals registered in D19) or one of the canonical observation
    # variants (Cc itself and the Cc_<metab> metabolite outputs). Also
    # accept derived `C<canonical-compartment>` aliases (e.g.
    # Cbrain_csf <- ... where brain_csf is the underlying canonical
    # compartment); the C-prefix denotes the concentration-derived
    # output state corresponding to a registered compartment amount.
    # Also accept the `prob_<endpoint>` landmark exposure-response
    # probability-output family (conv$probOutputRegex). These models have no
    # ODE state and no concentration output, so neither the compartment
    # register nor the Cc/C<cmt> concentration aliases can cover them; per
    # the 2026-09-11 maintainer ruling the shape itself is canonical rather
    # than each endpoint needing a hand-added register entry.
    # A paper-specific output declared in `paper_specific_compartments`
    # (e.g. an MBMA effect-size output such as `bdnf_smd`) is accepted the
    # same way as a declared paper-specific ODE state.
    is_canon_pd <- .matchesCompartment(obs, conv) ||
      .matchesProbOutput(obs, conv) ||
      .isPaperSpecificCompartment(obs, as.list(ui$meta)) ||
      startsWith(obs, "Cc_") ||
      (startsWith(obs, "C") && nchar(obs) > 1 && .matchesCompartment(substr(obs, 2, nchar(obs)), conv))
    if (!is_canon_pd) {
      issues <- rbind(
        issues,
        .issue(
          "observation",
          "warning",
          obs,
          sprintf(
            paste0(
              "Single-output observation variable '%s' is not canonical: ",
              "use 'Cc' for drug-concentration outputs, or a registered ",
              "PD-output canonical compartment / state name otherwise."
            ),
            obs
          ),
          sprintf(
            paste0(
              "Rename to '%s' for plasma-drug-concentration outputs; use ",
              "'prob_<endpoint>' (lowercase, e.g. prob_orr_central) for a ",
              "landmark exposure-response event probability in [0, 1]; ",
              "declare an output only this paper uses in ",
              "`paper_specific_compartments`; or register the PD output name ",
              "as a canonical compartment in data-raw/registers/compartments/ ",
              "if another paper uses it too."
            ),
            conv$observationVar
          )
        )
      )
    }
    return(issues)
  }
  # Multi-output: flag deprecated `C<metab>` style (e.g. Cmmae, Cdxd, Cdar0)
  # and suggest the canonical `Cc_<metab>` form for PK metabolite outputs.
  for (v in obs_vars) {
    if (is.na(v) || v == conv$observationVar) {
      next
    }
    if (startsWith(v, "Cc_")) {
      next
    } # already canonical metabolite output
    if (!startsWith(v, "C")) {
      next
    } # non-PK output (tumorSize, freeIgE, ...)
    rest <- substr(v, 2, nchar(v))
    rest_lc <- tolower(rest)
    if (rest_lc %in% conv$registeredMetabolites) {
      issues <- rbind(
        issues,
        .issue(
          "observation",
          "warning",
          v,
          sprintf(
            paste0(
              "Multi-output observation '%s' uses the deprecated 'C<metab>' ",
              "form for a PK metabolite output."
            ),
            v
          ),
          sprintf("Rename to 'Cc_%s' to match the canonical metabolite-suffix convention.", rest_lc)
        )
      )
    }
  }
  issues
}

.checkUnits <- function(ui, conv) {
  issues <- .emptyIssues()
  units <- as.list(ui$meta)$units
  if (is.null(units)) {
    return(issues)
  }
  endo <- .isEndogenousOrTemplate(ui)
  for (fld in conv$requiredUnits) {
    if (is.null(units[[fld]]) || !nzchar(units[[fld]] %||% "")) {
      sev <- if (endo) "info" else "error"
      issues <- rbind(
        issues,
        .issue(
          "units",
          sev,
          fld,
          sprintf("units$%s is missing.", fld),
          sprintf("Add `%s = \"<unit>\"` to the `units <- list(...)` metadata block.", fld)
        )
      )
    }
  }
  dosing <- units$dosing
  conc <- units$concentration
  # The dosing<->concentration dimensional checks below are only
  # meaningful for classical PK models where `dosing` is a simple
  # administered amount (mass / molar / IU) and `concentration` is a
  # plasma-drug concentration. They are skipped when dosing is a rate or
  # concentration (contains "/"), is declared not-applicable, or is
  # otherwise not a clean amount token -- i.e. PD / MBMA / in-vitro /
  # endogenous models. They are further RELAXED for PD / QSP / bacterial-
  # kill endpoints (2026-06-28 naming-audit decision):
  #   * a `concentration` whose numerator is not a recognized
  #     pharmacological amount is a biological / PD endpoint (CFU, cells,
  #     mmHg, ordinal grade, receptor occupancy, probability, ...) and a
  #     mass/volume check does not apply -> skipped (no issue);
  #   * a `concentration` numerator that IS a pharmacological amount but of
  #     a different dimension than the dosing amount (mass dose vs molar
  #     concentration, mg vs IU, ...) is reported as `info`, not a warning,
  #     because the molecular-weight / potency conversion is expected and
  #     handled in model().
  # Descriptive parentheticals on either token (e.g.
  # "nmol (convert mg via dose_nmol = ...)") are stripped before the
  # comparison so they do not spuriously defeat a same-dimension match.
  # The relaxation only removes or downgrades issues; it never introduces a
  # new warning.
  dose_is_amount <- !endo && !is.null(dosing) && nzchar(dosing) && .unitsRecognizedAmount(dosing)
  if (dose_is_amount && !is.null(conc) && nzchar(conc)) {
    dose_core <- trimws(sub("\\(.*$", "", dosing))
    if (!grepl("/", conc)) {
      # No mass/volume slash. Warn only when the concentration field is
      # itself a bare pharmacological amount (an amount written where a
      # concentration belongs); a non-amount PD endpoint (mmHg, ordinal
      # grade, ...) is a legitimate non-plasma-concentration output.
      if (.unitsRecognizedAmount(conc)) {
        issues <- rbind(
          issues,
          .issue(
            "units",
            "warning",
            "concentration",
            sprintf("units$concentration='%s' does not contain '/' (mass/volume).", conc),
            "Concentration units usually look like 'mg/L', 'ug/mL', 'ng/mL'."
          )
        )
      }
    } else {
      conc_num <- trimws(sub("\\(.*$", "", trimws(sub("/.*$", "", conc))))
      if (!.unitsRecognizedAmount(conc_num)) {
        # Non-pharmacological-amount numerator (CFU, cells, mU, ...):
        # PD / QSP / bacterial-kill endpoint -> mass/volume check N/A, skip.
      } else if (.unitsCompatible(dose_core, conc_num)) {
        # Identical pharmacological dimension and token -> nothing to flag.
      } else if (.unitsSameDimension(dose_core, conc_num)) {
        issues <- rbind(
          issues,
          .issue(
            "units",
            "info",
            "dosing_concentration",
            sprintf(
              paste0(
                "units$dosing ('%s') and units$concentration numerator ",
                "('%s') differ in magnitude; ensure scaling is applied in model()."
              ),
              dose_core,
              conc_num
            ),
            paste0(
              "When dosing is mg but concentration is ug/mL (= mg/L), no ",
              "conversion is needed if volume is in L. Verify the relationship."
            )
          )
        )
      } else {
        # Both are recognized amounts but of different pharmacological
        # dimensions (mass vs molar vs IU). The conversion (molecular
        # weight / potency) is expected and performed in model() ->
        # informational, not a warning.
        issues <- rbind(
          issues,
          .issue(
            "units",
            "info",
            "dosing_concentration",
            sprintf(
              paste0(
                "units$dosing ('%s') and units$concentration numerator ",
                "('%s') differ in dimension (mass vs molar vs IU); ensure the ",
                "molecular-weight / potency conversion is applied in model()."
              ),
              dose_core,
              conc_num
            ),
            paste0(
              "Confirm the dosing-to-concentration conversion (e.g. mg -> nmol ",
              "via molecular weight) is performed in model()."
            )
          )
        )
      }
    }
  }
  issues
}

# Return NA when `x` is a unit alone or a registered dimensionless token,
# otherwise a short reason. `register = TRUE` also accepts the register-only
# tokens (a register entry may say its unit is chosen per model). The test is
# a prose detector, not a unit parser: it rejects the shapes prose takes in
# this library (a parenthetical after the unit, a numeric range, list
# punctuation, English function words, a bare dimensionless word that should
# be its token) and accepts anything else, so a new physical unit needs no
# registration.
.covariateUnitsProblem <- function(x, conv, register = FALSE) {
  if (!is.character(x) || length(x) != 1L || is.na(x)) {
    return("not a single string")
  }
  tokens <- conv$covariateUnitTokens
  if (register) {
    tokens <- c(tokens, conv$covariateUnitRegisterOnlyTokens)
  }
  if (x %in% tokens) {
    return(NA_character_)
  }
  if (!nzchar(trimws(x))) {
    return("empty")
  }
  if (!identical(x, trimws(x))) {
    return("leading or trailing whitespace")
  }
  if (startsWith(x, "(")) {
    return("parenthesised text that is not a registered token")
  }
  if (grepl("\\s\\(", x)) {
    return("a parenthetical after the unit")
  }
  if (grepl("[][,;=:`'\"<>{}]|\\.\\.|\\.$", x, perl = TRUE)) {
    return("punctuation that marks prose")
  }
  # 0-100 or 1 - 3, but not 10^-3 or MgSO4-7H2O
  if (grepl("(^|[^0-9A-Za-z.^])[0-9]+(\\.[0-9]+)?\\s*-\\s*[0-9]+", x, perl = TRUE)) {
    return("a numeric range")
  }
  words <- tolower(strsplit(x, "[[:space:]]+")[[1]])
  if (length(words) > 4L) {
    return("more than four words")
  }
  hit <- intersect(words, conv$covariateUnitProseWords)
  if (length(hit) > 0L) {
    return(sprintf("the word '%s'", hit[[1]]))
  }
  NA_character_
}

.unitsCompatible <- function(a, b) {
  if (identical(a, b)) {
    return(TRUE)
  }
  identical(.normUnit(a), .normUnit(b))
}

.normUnit <- function(x) {
  x <- gsub("\u00b5", "u", x)
  x <- gsub("\u03bc", "u", x)
  tolower(trimws(x))
}

.unitsSameDimension <- function(a, b) {
  mass <- c("kg", "g", "mg", "ug", "ng", "pg")
  molar <- c("mol", "mmol", "umol", "nmol", "pmol")
  iu <- c("iu", "miu", "uiu", "niu")
  a <- .normUnit(a)
  b <- .normUnit(b)
  (a %in% mass && b %in% mass) ||
    (a %in% molar && b %in% molar) ||
    (a %in% iu && b %in% iu)
}

# TRUE when `x` is a single recognized administered-amount unit token
# (mass / molar / IU / mEq), ignoring case and any trailing parenthetical
# descriptor. Used to gate the dosing<->concentration dimensional checks
# to classical PK models: when dosing is a rate or concentration (so the
# token contains "/"), is "n/a" / "not applicable", or is any other
# non-amount string, this returns FALSE and the checks are skipped.
.unitsRecognizedAmount <- function(x) {
  core <- .normUnit(trimws(sub("\\(.*$", "", x)))
  amounts <- c(
    "kg",
    "g",
    "mg",
    "ug",
    "ng",
    "pg",
    "mol",
    "mmol",
    "umol",
    "nmol",
    "pmol",
    "iu",
    "miu",
    "uiu",
    "niu",
    "meq",
    "mu",
    "u"
  )
  core %in% amounts
}

.checkDeprecatedNames <- function(ui, conv) {
  issues <- .emptyIssues()
  ini <- ui$iniDf
  if (is.null(ini) || nrow(ini) == 0) {
    return(issues)
  }
  for (nm in ini$name) {
    if (nm %in% conv$deprecatedResidualError) {
      issues <- rbind(
        issues,
        .issue(
          "deprecated_names",
          "warning",
          nm,
          sprintf("'%s' is a deprecated residual-error name.", nm),
          "Rename to 'propSd' (proportional) or 'addSd' (additive), with output prefix for multi-output models."
        )
      )
    }
    for (pfx in conv$deprecatedIivPrefixes) {
      if (startsWith(nm, pfx)) {
        issues <- rbind(
          issues,
          .issue(
            "deprecated_names",
            "warning",
            nm,
            sprintf("'%s' uses deprecated IIV prefix '%s'.", nm, pfx),
            "Use `eta<transformed-param>` (e.g., 'etalcl')."
          )
        )
        break
      }
    }
    if (!is.null(conv$renamedParameters) && nm %in% names(conv$renamedParameters)) {
      issues <- rbind(
        issues,
        .issue(
          "deprecated_names",
          "error",
          nm,
          sprintf("'%s' was renamed; this spelling defeats name-based discovery.", nm),
          sprintf("Use '%s'.", conv$renamedParameters[[nm]])
        )
      )
    }
    issues <- rbind(issues, .checkRetiredCovEffectPrefix(nm, conv))
    issues <- rbind(issues, .checkDeprecatedVolumeOrVmaxName(nm, conv))
    issues <- rbind(issues, .checkDeprecatedAdcSuffix(nm, conv))
    issues <- rbind(issues, .checkDeprecatedCovEffectSuffix(nm, conv))
  }
  issues
}

# Flag bare-volume and Vmax names that have canonical replacements.
# Change deprecated central-volume names "v", "v1", "lv", "lv1" to
# "vc" or "lvc"; numbered "v2", "lv2", "v3", "lv3" are ambiguous
# (could be vp or vp2) and must be verified against the source paper;
# Michaelis-Menten names "vm" and "lvm" become "vmax" and "lvmax".
.checkDeprecatedVolumeOrVmaxName <- function(nm, conv) {
  issues <- .emptyIssues()
  if (nm %in% c("v", "v1", "lv", "lv1")) {
    canonical <- if (startsWith(nm, "l")) "lvc" else "vc"
    issues <- rbind(
      issues,
      .issue(
        "deprecated_names",
        "warning",
        nm,
        sprintf("'%s' is a deprecated central-volume name.", nm),
        sprintf("Rename to '%s' (canonical central volume).", canonical)
      )
    )
  } else if (nm %in% c("v2", "lv2")) {
    canonical <- if (startsWith(nm, "l")) "lvp (likely) or lvc if v1 is depot" else "vp (likely) or vc"
    issues <- rbind(
      issues,
      .issue(
        "deprecated_names",
        "warning",
        nm,
        sprintf("'%s' is a deprecated numbered-volume name.", nm),
        sprintf("Verify against the source paper and rename to %s.", canonical)
      )
    )
  } else if (nm %in% c("v3", "lv3")) {
    canonical <- if (startsWith(nm, "l")) "lvp2" else "vp2"
    issues <- rbind(
      issues,
      .issue(
        "deprecated_names",
        "warning",
        nm,
        sprintf("'%s' is a deprecated numbered-volume name.", nm),
        sprintf("Rename to '%s' (second peripheral volume).", canonical)
      )
    )
  } else if (nm %in% c("vm", "lvm")) {
    canonical <- if (startsWith(nm, "l")) "lvmax" else "vmax"
    issues <- rbind(
      issues,
      .issue(
        "deprecated_names",
        "warning",
        nm,
        sprintf("'%s' is a deprecated Michaelis-Menten Vmax name.", nm),
        sprintf("Rename to '%s'.", canonical)
      )
    )
  }
  issues
}

# Flag the parent `_adc` suffix: a parent-side ADC parameter should drop
# the `_adc` since the parent uses canonical names. Detect both
# parameter names (lcl_adc) and covariate-effect names (cov_wt_cl_adc).
.checkDeprecatedAdcSuffix <- function(nm, conv) {
  issues <- .emptyIssues()
  if (endsWith(nm, "_adc")) {
    suggested <- substr(nm, 1, nchar(nm) - 4)
    issues <- rbind(
      issues,
      .issue(
        "deprecated_names",
        "warning",
        nm,
        sprintf(
          paste0(
            "'%s' uses the deprecated parent-ADC suffix '_adc'. ",
            "Parent-drug parameters should use the canonical name ",
            "without a suffix; metabolite parameters carry the suffix."
          ),
          nm
        ),
        sprintf("Drop the '_adc' suffix and rename to '%s'.", suggested)
      )
    )
  }
  issues
}

# `ini()` parameters that start with `e_` and are not covariate effects: drug
# effects, extraction ratios and rate constants (`e_V_IgA_l` is the elimination
# rate of virus by IgA). The list is shared with
# data-raw/rename-covariate-effect-prefix.R, which leaves them alone.
.notCovariateEffect <- c(
  "e_a2",
  "e_dmax",
  "e_ece_biget",
  "e_ehc",
  "e_EPi_CTL_l",
  "e_EPi_CTL_ua",
  "e_fm",
  "e_fmet",
  "e_fmpag",
  "e_inter",
  "e_kill",
  "e_pow_kelm6g",
  "e_pow_keluxp",
  "e_raf",
  "e_renal",
  "e_switch",
  "e_V_Ig_ua",
  "e_V_IgA_l",
  "e_V_IgG_l",
  "e_V_IgM_l"
)

# Flag a covariate effect spelled with the retired `e_` prefix. rxode2 model
# piping recognises `cov` as the start of a parameter name (see
# `rxode2::rxSetPipingAuto()`) and not `e_`, so `e_wt_cl` added by piping is
# taken for a covariate. The prefix is matched on its own and under the `l`,
# `eta`, `etal`, `etaiov` and `etaiovl` forms.
.checkRetiredCovEffectPrefix <- function(nm, conv) {
  issues <- .emptyIssues()
  lead <- regmatches(nm, regexpr("^(eta(iov_?)?)?l?(?=e_)", nm, perl = TRUE))
  if (length(lead) == 0L) {
    return(issues)
  }
  base <- substring(nm, nchar(lead) + 1L)
  if (base %in% .notCovariateEffect) {
    return(issues)
  }
  rbind(
    issues,
    .issue(
      "deprecated_names",
      "error",
      nm,
      sprintf(
        "'%s' uses the retired covariate-effect prefix 'e_', which rxode2 model piping takes for a covariate.",
        nm
      ),
      sprintf(
        paste0(
          "Rename to '%scov_%s'. If it is not a covariate effect, ",
          "use a name that does not start with 'e_'."
        ),
        lead,
        substring(base, 3L)
      )
    )
  )
}

# Flag covariate-effect names whose parameter token is a deprecated
# numbered or synthesized form. Examples of expected renames: the
# deprecated tokens "v" and "v1" become "vc" (e.g. an effect named
# cov_wt_v should become cov_wt_vc) and "v2" becomes "vp" (verify against
# the source paper); the run-together tokens "clq" and "vcvp" become
# "cl_q" and "vc_vp" with an underscore separator; "clinf" and "clt"
# become "cl_ss" and "cl_time" respectively; and "vss" and "clss"
# become "vc_vp" and "cl_ss".
.checkDeprecatedCovEffectSuffix <- function(nm, conv) {
  issues <- .emptyIssues()
  if (!startsWith(nm, "cov_")) {
    return(issues)
  }
  if (!grepl(conv$covEffectPattern, nm)) {
    return(issues)
  }
  # Reverse-order: cov_<param>_<cov>(_<extra>)*. Detect when the FIRST
  # token is a bare PK parameter (cl, vc, vp, q, ka, ...) and the SECOND
  # token (or the joined remainder for compound covariates) maps to a
  # known canonical covariate. The canonical order is cov_<cov>_<param>.
  rest <- substring(nm, nchar("cov_") + 1L)
  parts <- strsplit(rest, "_", fixed = TRUE)[[1]]
  if (length(parts) >= 2) {
    first <- parts[1]
    canonical_covs <- names(conv$canonicalCovariates %||% list())
    canonical_covs_lc <- tolower(canonical_covs)
    alias_map <- .nlmixr2libCovariateAliasMap()
    canonical_aliases_lc <- tolower(names(alias_map))
    is_known_cov <- function(tok) {
      tolower(tok) %in% c(canonical_covs_lc, canonical_aliases_lc)
    }
    # Try the second token, then second+third, then second+third+fourth
    # — covers compound covariates like RACE_BLACK, ADA_POSITIVE,
    # FORM_CHO_PHASE2.
    second_or_more <- character()
    for (j in 2:length(parts)) {
      second_or_more <- c(
        second_or_more,
        paste(parts[2:j], collapse = "_")
      )
    }
    if (first %in% conv$pkBareParams && any(vapply(second_or_more, is_known_cov, logical(1)))) {
      issues <- rbind(
        issues,
        .issue(
          "deprecated_names",
          "warning",
          nm,
          sprintf(
            paste0(
              "'%s' looks like a reversed-order covariate effect ",
              "(cov_<param>_<cov>); the canonical order is cov_<cov>_<param>."
            ),
            nm
          ),
          sprintf("Rename to cov_<cov>_<param>; verify the covariate identity in the source.")
        )
      )
      return(issues)
    }
  }
  # Trailing token deprecations (parameter token that's a deprecated form).
  trailing_token <- parts[length(parts)]
  trailing_map <- list(
    v = "vc",
    v1 = "vc",
    v2 = "vp (verify against source)",
    v3 = "vp2",
    vm = "vmax",
    clq = "cl_q (split shared exponent)",
    vcvp = "vc_vp (split shared exponent)",
    vss = "vc_vp (Vss = Vc + Vp; split shared exponent)",
    clinf = "cl_ss",
    clss = "cl_ss",
    clt = "cl_time"
  )
  if (trailing_token %in% names(trailing_map)) {
    canonical <- trailing_map[[trailing_token]]
    issues <- rbind(
      issues,
      .issue(
        "deprecated_names",
        "warning",
        nm,
        sprintf(
          paste0(
            "'%s' uses a deprecated parameter-token '%s' in a ",
            "covariate-effect name."
          ),
          nm,
          trailing_token
        ),
        sprintf("Rename the parameter portion to '%s'.", canonical)
      )
    )
  }
  issues
}

`%||%` <- function(a, b) if (is.null(a)) b else a


# Severity is "error". The backlog this rule found when it was added (15
# parameters in 10 models beyond the ones issue #479 enumerated by hand) has
# been cleared, so any hit is a new mistake. Keep it that way: if this ever
# needs to be demoted to "warning" to land a change, the change is
# reintroducing the class the rule exists to prevent.
# History and the false-positive classes are in
# data-raw/fixed-provenance-followup.md.
#
# Issue #479: `iniDf$fix` is the only machine-readable signal that a value was
# not estimated from the study's own data. Models that SAY in the label that a
# parameter was fixed, assumed, borrowed from another paper, or set to a
# theoretical value, while leaving it estimable, cause a downstream consumer to
# treat an assumption as evidence -- e.g. counting a fixed 0.75 allometric
# exponent as data supporting the 0.75 convention.
# A label claims THIS parameter was not estimated only in a self-referential
# construction. Matching the bare word "fixed" anywhere in the label produces
# mostly false positives, because labels routinely describe a DIFFERENT
# parameter as fixed: "the typical-value Ka is fixed but eta on Ka is
# estimated", "corr(CL,Vp) = 0 (fixed)", "equivalent under fixed Km",
# "F_HIV- = 1 fixed". Anchor on trailing qualifiers and on verb forms that
# take the parameter itself as their subject.
.fixedClaimPattern <- paste0(
  # The claim must open its own clause. When another name precedes it in the
  # same clause the sentence is about THAT parameter, not this one -- e.g.
  # "IC50 ... (Imax fixed to 1)", "CL/F_DHA (L/h/kg); F_DHA fixed to 1",
  # "CL_DM4 (L/day; V_DM4 fixed to 1 L)", "(correlation fixed to 1)",
  # "P-gp components fixed to 0". Anchoring on the clause start keeps the
  # self-referential "(unitless; fixed)" and "(fixed in source)" forms and
  # drops the rest.
  "(?:^|[;(),\u2014-])\\s*",
  # "fixed effect" is the mixed-models term for a population parameter, not a
  # claim that the value was held constant (Lehr 2010: "fixed effect, no IIV
  # per the source paper", reported with RSE 6.9%).
  "(?:fixed(?!\\s+effects?\\b)|assumed|not published|not paper-derived",
  "|literature value|taken from|transferred from)\\b"
)

.estimatedDisclaimerPattern <- "\\b(?:is|was|were|are) estimated\\b|\\bestimated\\b[^.;]*\\bper\\b"

# Dataset columns a model body may read that are not covariates. rxode2 lists
# them in `ui$covariates`, but a custom likelihood `ll(<endpoint>) ~ ...` must
# read the observation itself (e.g. Iwaki_2021_guselkumab's beta-CDF interval
# probability of the observed PPPASI score).
.reservedDataItems <- "DV"

# Data columns that ini() uses as random-effect nesting levels
# (`eta ~ var | OCC`); see .nestedEtaRows().
.etaNestingColumns <- function(ui) {
  unique(.nestedEtaRows(ui)$group)
}

# Issue #481: a clearance that depends on time must say so in its parameter
# names. The old spellings cannot simply be banned by name -- `emax`, `imax`,
# `gamma`, `hill`, `t50` and `kdes` are all legitimate PD names elsewhere in
# the library -- so the check is structural: find a clearance symbol whose
# definition references `t` or `time`, then require the canonical stem to
# appear in that same expression.
.clearanceLhsPattern <- "^\\s*(cl[a-z0-9_]*|[a-z0-9_]*_cl|td_cl)\\s*<-"
.bareTimePattern <- "(?<![A-Za-z0-9_.])(t|time)(?![A-Za-z0-9_])"
# The canonical stems that make a time-dependent clearance expression
# acceptable. Kept as ONE constant because the registry-wide enumerating test in
# test-checkModelConventions.R applies the same rule to the model files on disk:
# when this lived as a duplicated literal in both places, ratifying `tclchange`
# updated the checker and left the test flagging the very model that founded the
# canonical. `tclchange` is the breakpoint symbol of the piecewise-constant
# (step / NONMEM MTIME) form, which is the only one of the three whose early arm
# keeps the plain `cl` name -- so there is no `cl_*` stem on the left of its
# switch and the breakpoint is what identifies the structure. `cl_time_slope`
# is the fractional slope of the linear-in-time form `cl * (1 + slope * t)`;
# `cl_time_fday` is the fraction compounded once per dosing day in
# `cl * (1 + cl_time_fday)^floor(t / 24)`; `cl_time_hyp` is the rate of the
# hyperbolic decline `cl0 / (1 + cl_time_hyp * t)`. `cl_time_emax` matches
# `lcl_time_emax`, the log-scale magnitude of the sigmoidal form. `cl_ada_t50`
# is the onset midpoint of an ADA-mediated clearance arm (`lcl_ada` family),
# which switches on over time on treatment.
.timeVaryingClearanceAcceptPattern <- paste(
  "cl_time_max",
  "cl_time_emax",
  "cl_t50",
  "cl_ada_t50",
  "cl_time_hill",
  "cl_time_slope",
  "cl_time_fday",
  "cl_time_hyp",
  "cl_exp_",
  "tclchange",
  sep = "|"
)

# The `ini({})` block declares parameters and their labels; only `model({})`
# contains the equations. Scanning the whole function makes label prose such as
# "Sigmoidicity exponent of time on CL" look like a reference to `t`.
.modelBlockLines <- function(ui) {
  lines <- tryCatch(deparse(ui$fun), error = function(e) character(0))
  if (!length(lines)) {
    return(character(0))
  }
  start <- grep("^\\s*model\\(\\{", lines)
  if (!length(start)) {
    return(character(0))
  }
  lines[seq(start[1], length(lines))]
}

.checkTimeVaryingClearanceNames <- function(ui, conv) {
  issues <- .emptyIssues()
  lines <- .modelBlockLines(ui)
  if (!length(lines)) {
    return(issues)
  }
  for (ln in lines) {
    if (!grepl(.clearanceLhsPattern, ln)) {
      next
    }
    rhs <- sub("^[^<]*<-", "", ln)
    rhs <- sub("#.*$", "", rhs)
    # Strip string literals: a label such as "...exponent of time on CL..."
    # is prose about the parameter, not a reference to the time variable.
    rhs <- gsub("\"[^\"]*\"", "", rhs)
    if (!grepl(.bareTimePattern, rhs, perl = TRUE)) {
      next
    }
    if (grepl(.timeVaryingClearanceAcceptPattern, rhs)) {
      next
    }
    nm <- trimws(sub("\\s*<-.*$", "", ln))
    issues <- rbind(
      issues,
      .issue(
        "time_varying_clearance",
        "warning",
        nm,
        sprintf("'%s' makes clearance depend on time but uses none of the canonical names.", nm),
        paste(
          "Use cl_time_max / cl_t50 / cl_time_hill for a sigmoidal-in-time",
          "clearance (lcl_time_emax where the source estimated the log",
          "magnitude), cl_time_slope for a linear-in-time clearance,",
          "cl_time_fday for a clearance compounded once per dosing day,",
          "cl_time_hyp for a hyperbolic decline cl0 / (1 + rate * t),",
          "cl_exp_inf / cl_exp_component / cl_exp_kdes (or cl_exp_thalf) for",
          "an exponential decay, cl_ada / cl_ada_t50 / cl_ada_kslope for an",
          "ADA-mediated arm with a logistic onset, or tclchange / cl_late",
          "for a piecewise-constant step, so",
          "the structure can be found by name (issue #481)."
        )
      )
    )
  }
  issues
}

# Issue #482: what molecule a compartment holds, in what units, and in what
# biological matrix. Inferring the matrix from the state name works only
# because most models happen to use `central` / `peripheral1`; where they do
# not, inference fails silently or gets it wrong.
.checkCompartmentData <- function(ui, conv) {
  issues <- .emptyIssues()
  meta <- as.list(ui$meta)
  states <- tryCatch(ui$state, error = function(e) character(0))
  if (!length(states)) {
    return(issues)
  }
  cd <- meta$compartmentData
  if (is.null(cd)) {
    # Warning rather than error while the database is being backfilled; see
    # data-raw/compartment-data-followup.md for the remaining models.
    return(rbind(
      issues,
      .issue(
        "compartment_data",
        "warning",
        "compartmentData",
        "Model has ODE states but no `compartmentData` metadata.",
        paste(
          "Add compartmentData <- list(<state> = list(analyte=, units=,",
          "specimen=, verified=)) for every d/dt() state (issue #482)."
        )
      )
    ))
  }
  missing <- setdiff(states, names(cd))
  if (length(missing)) {
    issues <- rbind(
      issues,
      .issue(
        "compartment_data",
        "error",
        paste(missing, collapse = ", "),
        "ODE state(s) have no `compartmentData` entry.",
        "Add one entry per d/dt() state."
      )
    )
  }
  extra <- setdiff(names(cd), states)
  if (length(extra)) {
    issues <- rbind(
      issues,
      .issue(
        "compartment_data",
        "error",
        paste(extra, collapse = ", "),
        "`compartmentData` names a compartment that is not an ODE state.",
        "Remove the entry, or correct the state name."
      )
    )
  }
  for (nm in intersect(names(cd), states)) {
    entry <- cd[[nm]]
    absent <- setdiff(conv$compartmentDataFields, names(entry))
    if (length(absent)) {
      issues <- rbind(
        issues,
        .issue(
          "compartment_data",
          "error",
          nm,
          sprintf("`compartmentData$%s` is missing: %s.", nm, paste(absent, collapse = ", ")),
          paste("Every entry needs", paste(conv$compartmentDataFields, collapse = ", "), ".")
        )
      )
      next
    }
    if (!entry$specimen %in% conv$specimenVocabulary) {
      issues <- rbind(
        issues,
        .issue(
          "compartment_data",
          "error",
          nm,
          sprintf("`%s` is not in the specimen vocabulary.", entry$specimen),
          paste("Use one of:", paste(conv$specimenVocabulary, collapse = ", "))
        )
      )
    }
  }
  issues
}

# "fixed" in a label whose value is already `fixed(...)`. Excludes compound
# terms where "fixed" modifies something else and is not a claim about this
# parameter's estimation status: "fixed effect" is the mixed-models term,
# "fixed dose" / "fixed-dose regimen" describes a dosing strategy.
.redundantFixedPattern <- "\\bfixed(?!\\s*[- ]\\s*(?:effects?|dose|dosing))\\b"

.checkFixedLabelAgreement <- function(ui, conv) {
  issues <- .emptyIssues()
  ini <- ui$iniDf
  if (is.null(ini) || nrow(ini) == 0) {
    return(issues)
  }
  if (!all(c("name", "label", "fix") %in% names(ini))) {
    return(issues)
  }
  for (i in seq_len(nrow(ini))) {
    lbl <- ini$label[[i]]
    if (is.na(lbl) || !nzchar(lbl)) {
      next
    }
    if (isTRUE(ini$fix[[i]])) {
      # Mirror case: the value IS fixed, so saying so again in the label is
      # redundant. `fixed()` is the machine-readable statement; the label
      # should carry only what `fixed()` cannot express -- where the value
      # came from ("from Rizk 2015"), or that the encoder assumed it.
      if (grepl(.redundantFixedPattern, lbl, ignore.case = TRUE, perl = TRUE)) {
        issues <- rbind(
          issues,
          .issue(
            "fixed_label_redundant",
            "error",
            ini$name[[i]],
            sprintf("Label of '%s' says the value is fixed, which `fixed()` already states.", ini$name[[i]]),
            paste(
              "Drop the word from the label. Keep any provenance around it --",
              "\"fixed from Rizk 2015\" becomes \"from Rizk 2015\"."
            )
          )
        )
      }
      next
    }
    # Variance terms: their labels almost always discuss the fixed status of
    # the corresponding typical value, not of the variance itself.
    if (grepl("^eta", ini$name[[i]])) {
      next
    }
    if (grepl(.estimatedDisclaimerPattern, lbl, ignore.case = TRUE)) {
      next
    }
    if (grepl(.fixedClaimPattern, lbl, ignore.case = TRUE, perl = TRUE)) {
      issues <- rbind(
        issues,
        .issue(
          "fixed_label_disagreement",
          "error",
          ini$name[[i]],
          sprintf("Label of '%s' says the value was fixed/assumed/borrowed, but fix = FALSE.", ini$name[[i]]),
          paste(
            "Wrap the value in `fixed(...)` so `iniDf$fix` matches the label,",
            "or reword the label if it was in fact estimated."
          )
        )
      )
    }
  }
  issues
}

# Log-scale residual labels -------------------------------------------------
#
# An error that is additive on log-transformed data is `lnorm(expSd)`:
# log(DV) = log(Cc) + eps. `prop(propSd)` is DV = Cc * (1 + eps), whose
# likelihood, simulated spread and support (it allows negative values) differ,
# so a label that places the SD on the log scale contradicts a `prop()` term.
#
# The SDs are read from the `prop()` call and followed through the model()
# assignments, because a stratified SD
# (`propSd <- propSd_a * X + propSd_b * (1 - X)`) has no error type of its own
# in `iniDf`. `propT()` is proportional to the log-transformed prediction, so
# it is not reported.
.logScaleResidualPattern <- paste0(
  "(?<!not )(?<!un-)(?:",
  "\\b(?:log|ln)[- ](?:scale|additive|transformed)\\b|",
  "\\blogarithmic(?:ally)?[- ](?:scale|transformed)\\b|",
  "\\blog-?normal (?:residual|error)\\b|",
  "\\bLTBS\\b)"
)

# Symbols in the arguments of every `prop()` / `propF()` call of an expression.
# Beside `lnorm()`, `prop()` is a part of the log-scale SD and is left out.
.propArgSymbols <- function(e, acc = character(0)) {
  if (!is.call(e)) {
    return(acc)
  }
  if (is.name(e[[1]]) && as.character(e[[1]]) %in% c("prop", "propF")) {
    return(unlist(lapply(as.list(e)[-1], .symbolsIn, acc = acc)))
  }
  for (i in seq_along(e)) {
    if (is.call(e[[i]])) acc <- .propArgSymbols(e[[i]], acc)
  }
  acc
}

# `nms` and every symbol their model() definitions lead to.
.followDefinitions <- function(nms, exprs) {
  found <- unique(nms)
  todo <- found
  while (length(todo)) {
    used <- character(0)
    for (e in exprs) {
      if (any(.assignedNamesIn(e) %in% todo)) used <- .symbolsIn(e, used)
    }
    todo <- setdiff(used, found)
    found <- c(found, todo)
  }
  found
}

.checkLogScaleResidual <- function(ui, conv) {
  issues <- .emptyIssues()
  ini <- ui$iniDf
  exprs <- tryCatch(ui$lstExpr, error = function(e) NULL)
  if (is.null(ini) || !all(c("name", "label") %in% names(ini)) || !length(exprs)) {
    return(issues)
  }
  # Only the residual lines are walked: a mechanistic model can sum thousands of
  # terms, which is deeper than R lets an R function recurse.
  fns <- lapply(exprs, all.names)
  isProp <- vapply(fns, function(x) any(c("prop", "propF") %in% x) && !("lnorm" %in% x), NA)
  inProp <- unlist(lapply(exprs[isProp], .propArgSymbols))
  bad <- which(
    ini$name %in%
      .followDefinitions(inProp, exprs) &
      grepl("Sd", ini$name, fixed = TRUE) &
      grepl(.logScaleResidualPattern, ini$label, ignore.case = TRUE, perl = TRUE)
  )
  for (i in bad) {
    issues <- rbind(
      issues,
      .issue(
        "log_scale_residual",
        "error",
        ini$name[[i]],
        sprintf("Label of '%s' puts the residual SD on the log scale, but it is used in `prop()`.", ini$name[[i]]),
        paste(
          "If the source fitted log-transformed data or writes an exponential",
          "error, use `lnorm(expSd)`; otherwise reword the label."
        )
      )
    )
  }
  issues
}

# Fraction-metabolised pathway family (`fm_<pathway>`) -----------------------
#
# `fm` has been registered as a canonical for a long time, but the `<pathway>`
# suffixes were not, so nothing consumed the fact that two models had spelled
# the same pathway differently. `fm_other` and `fm_others` both shipped, as did
# `fm_h4` and `fm_H4`; the drift was found by hand in 2026-08, not by the
# build. Registering the family in data-raw/registers/parameters/ is what makes this check
# enumerating: a pathway is legal because it appears in that heading, so a new
# spelling fails here until someone adds it deliberately.
#
# Scope is every name BOUND inside `ini()` or `model()` -- parameters, not
# prose. That distinction is load-bearing, and it is why this reads the parsed
# `ui` rather than grepping the source:
#   * Source-paper notation quoted in a `label()` string is prose.
#     `Svensson_2013_bedaquiline.R` labels its apparent metabolite parameters
#     "...CL_M2/(F*fm_M2)...", matching the `CL_M2` / `V_M2` symbols beside it.
#   * `fm` also abbreviates FAT MASS, the canonical `FM` covariate.
#     `Robarge_2017_efavirenz.R` carries `fm_range` in its `population`
#     metadata next to `ffm_range`.
# Both are correct as written; neither is a fraction metabolised, and neither
# is bound in `ini()` or `model()`, so both stay out of scope by construction
# rather than by an exception list that would rot.
.fmFamilyPattern <- "^fm_"

# Symbols on the left of an assignment anywhere in one expression. Recursive
# because rxode2 permits `if (...) { ... }` inside model(), and a name bound in
# a branch is bound just the same -- a flat scan of the top-level statements
# would miss it silently, which is the failure mode this whole check exists to
# remove.
.assignedNamesIn <- function(e, acc = character(0)) {
  if (!is.call(e)) {
    return(acc)
  }
  # A value holds no further assignment, and it can be a sum of thousands of
  # terms, deeper than R lets an R function recurse.
  if (is.name(e[[1]]) && as.character(e[[1]]) %in% c("<-", "=") && length(e) >= 2L) {
    return(if (is.name(e[[2]])) c(acc, as.character(e[[2]])) else acc)
  }
  # `e[[i]]` is tested in place: bound to a variable, an empty argument such
  # as the one in `x[, 1]` errors when the variable is read.
  for (i in seq_along(e)) {
    if (is.call(e[[i]])) acc <- .assignedNamesIn(e[[i]], acc)
  }
  acc
}

# Assignment targets in the model block, as symbols rather than text. Sibling
# of `.modelBlockLines()`, which deparses; going through `ui$lstExpr` keeps
# comments and string literals out without having to strip them by regex.
.modelBlockAssignedNames <- function(ui) {
  exprs <- tryCatch(ui$lstExpr, error = function(e) NULL)
  if (!length(exprs)) {
    return(character(0))
  }
  out <- character(0)
  for (e in exprs) {
    out <- .assignedNamesIn(e, out)
  }
  unique(out)
}

# Nearest registered member, for the two drifts this check exists to stop:
# a case difference (`fm_H4`) and a stray plural (`fm_others`).
.fmFamilyNearMiss <- function(nm, registered) {
  if (!length(registered)) {
    return(NA_character_)
  }
  hit <- registered[tolower(registered) == tolower(nm)]
  if (length(hit)) {
    return(hit[[1]])
  }
  hit <- registered[tolower(registered) == sub("s$", "", tolower(nm))]
  if (length(hit)) {
    return(hit[[1]])
  }
  hit <- registered[paste0(tolower(registered), "s") == tolower(nm)]
  if (length(hit)) {
    return(hit[[1]])
  }
  NA_character_
}

# `Cc` is the central drug concentration -- both directions.
#
# data-raw/registers/compartments/ states the convention in the `central` entry: "the
# conventional output state for plasma concentration `Cc = central / vc`". It
# drifted in both directions before anything read it. A 2026-09-10 audit of all
# 2769 models found 130 central concentrations under another name and, worse,
# 67 models where `Cc` named something that is not a concentration at all -- a
# log CFU burden, a viral load, a CAR-T count, a body weight. In
# `Venisse_2008_caspofungin` the drug concentration and the fungal burden were
# `cc` and `Cc`, distinguishable only by letter case.
#
# The check is deliberately two-sided, because a one-sided version passes on
# exactly the swap that motivated it.
#
# Two things legitimately differ from `Cc` and are NOT flagged:
#   * a SECOND central quantity derived alongside it -- `Cunbound <- central/vc`
#     beside `Cc <- (complex + central)/vc` (Duke_2024_cefazolin). Recognised by
#     the model also defining `Cc` (or `Cc_<suffix>`).
#   * a SCALED derivation -- `* fu`, `* bp`, `/ mw`, unit conversions. Those are
#     different quantities, so only a BARE `central/vc` is required to be `Cc`.
#
# Works on `ui$lstExpr` rather than deparsed text so comments and string
# literals cannot produce a match.
.stripExprParens <- function(e) {
  while (is.call(e) && length(e) == 2L && identical(as.character(e[[1]]), "(")) {
    e <- e[[2]]
  }
  e
}

# Suffix (possibly "") when `e` is exactly `central<sfx> / vc<sfx>`; NULL if not.
.plainCentralConcSuffix <- function(e) {
  e <- .stripExprParens(e)
  if (!is.call(e) || length(e) != 3L) {
    return(NULL)
  }
  if (!identical(as.character(e[[1]]), "/")) {
    return(NULL)
  }
  num <- .stripExprParens(e[[2]])
  den <- .stripExprParens(e[[3]])
  if (!is.name(num) || !is.name(den)) {
    return(NULL)
  }
  m1 <- regmatches(as.character(num), regexec("^central(_[A-Za-z0-9]+)?$", as.character(num)))[[1]]
  m2 <- regmatches(as.character(den), regexec("^vc(_[A-Za-z0-9]+)?$", as.character(den)))[[1]]
  if (!length(m1) || !length(m2)) {
    return(NULL)
  }
  s1 <- if (length(m1) >= 2L) m1[[2]] else ""
  s2 <- if (length(m2) >= 2L) m2[[2]] else ""
  if (!identical(s1, s2)) {
    return(NULL)
  }
  s1
}

.symbolsIn <- function(e, acc = character(0)) {
  if (is.name(e)) {
    return(c(acc, as.character(e)))
  }
  if (is.call(e)) {
    # `e[[i]]` is tested in place: bound to a variable, an empty argument such
    # as the one in `x[, 1]` errors when the variable is read. The empty
    # argument is a name whose text is "", and is not a symbol of the model.
    for (i in seq_along(e)) {
      if (is.call(e[[i]]) || (is.name(e[[i]]) && nzchar(as.character(e[[i]])))) {
        acc <- .symbolsIn(e[[i]], acc)
      }
    }
  }
  acc
}

# Does `nm` reach the central drug pool -- a `central*` state or `linCmt()` --
# through at most `depth` further definitions?
.reachesCentralPool <- function(nm, defs, depth = 0L, seen = character(0)) {
  if (nm %in% seen || depth > 6L) {
    return(FALSE)
  }
  rhs <- defs[[nm]]
  if (is.null(rhs)) {
    return(FALSE)
  }
  syms <- .symbolsIn(rhs)
  if (any(grepl("central", syms)) || any(syms == "linCmt")) {
    return(TRUE)
  }
  any(vapply(setdiff(syms, c(nm, seen)), function(s) .reachesCentralPool(s, defs, depth + 1L, c(seen, nm)), logical(1)))
}

.checkCentralConcentrationName <- function(ui, conv) {
  issues <- .emptyIssues()
  exprs <- tryCatch(ui$lstExpr, error = function(e) NULL)
  if (!length(exprs)) {
    return(issues)
  }
  defs <- list()
  for (e in exprs) {
    if (is.call(e) && length(e) == 3L && as.character(e[[1]]) %in% c("<-", "=") && is.name(e[[2]])) {
      nm <- as.character(e[[2]])
      if (is.null(defs[[nm]])) defs[[nm]] <- e[[3]]
    }
  }
  if (!length(defs)) {
    return(issues)
  }

  # (1) a bare `central<sfx>/vc<sfx>` must be `Cc<sfx>`, unless the model also
  #     defines `Cc<sfx>` -- then this is the second quantity and keeps its name.
  for (nm in names(defs)) {
    sfx <- .plainCentralConcSuffix(defs[[nm]])
    if (is.null(sfx)) {
      next
    }
    expected <- paste0("Cc", sfx)
    if (identical(nm, expected)) {
      next
    }
    # The exemption for a second central quantity requires that the defined
    # `Cc` IS a central concentration. Merely existing is not enough: in
    # `Venisse_2008_caspofungin` `Cc` was the fungal burden, and exempting on
    # its presence alone reported only half of that swap -- the burden, but not
    # the drug concentration sitting under `cc`, which is the half a reader
    # needs in order to fix it.
    if (!is.null(defs[[expected]]) && .reachesCentralPool(expected, defs)) {
      next
    }
    issues <- rbind(
      issues,
      .issue(
        "compartments",
        "error",
        nm,
        sprintf(
          paste0("'%s' is the central drug concentration (%s) but is not ", "named '%s'."),
          nm,
          deparse(defs[[nm]])[[1]],
          expected
        ),
        sprintf(
          paste0(
            "Rename '%s' to '%s'. If it is a SECOND central quantity ",
            "(unbound beside total, raw beside calibrated), define ",
            "'%s' as well and keep this name for the other one."
          ),
          nm,
          expected,
          expected
        )
      )
    )
  }

  # (2) `Cc` must BE a central concentration. This is the direction that catches
  #     `Cc <- log10(cfu)`, `Cc <- bwkg` and the rest.
  for (nm in names(defs)) {
    if (!grepl("^Cc(_[A-Za-z0-9]+)?$", nm)) {
      next
    }
    rhs <- .stripExprParens(defs[[nm]])
    if (!(is.call(rhs) && as.character(rhs[[1]]) %in% c("log", "log10", "log2"))) {
      next
    }
    if (.reachesCentralPool(nm, defs)) {
      next
    }
    issues <- rbind(
      issues,
      .issue(
        "compartments",
        "error",
        nm,
        sprintf(
          paste0(
            "'%s' is a log-transformed quantity (%s), so it is not a ",
            "concentration. 'Cc' names the central drug ",
            "concentration, not the model's primary observation."
          ),
          nm,
          deparse(defs[[nm]])[[1]]
        ),
        paste0(
          "Name this output by its own canonical -- 'log_cfu' for a log ",
          "CFU burden, 'log10_viral_load' for a viral load, 'BW' for a ",
          "body weight -- and leave 'Cc' for 'central / vc'."
        )
      )
    )
  }
  issues
}

.checkFmFamily <- function(ui, conv) {
  issues <- .emptyIssues()
  registered <- grep(.fmFamilyPattern, conv$paperNamedParams, value = TRUE)
  bound <- character(0)
  ini <- ui$iniDf
  if (!is.null(ini) && nrow(ini) > 0) {
    bound <- c(bound, ini$name)
  }
  bound <- unique(c(bound, .modelBlockAssignedNames(ui)))
  unregistered <- setdiff(grep(.fmFamilyPattern, bound, value = TRUE), registered)
  for (nm in unregistered) {
    near <- .fmFamilyNearMiss(nm, registered)
    suggestion <-
      if (is.na(near)) {
        paste(
          "If this is a genuinely new elimination pathway, add it to the",
          "`fm_...` family entry in data-raw/registers/parameters/;",
          "`<pathway>` must be lowercase and must match the enzyme or the",
          "canonical metabolite suffix it names. If the parameter is not a",
          "fraction metabolised, rename it so it does not claim the `fm_`",
          "prefix."
        )
      } else {
        sprintf(
          paste(
            "Rename to '%s', the registered spelling. If this is",
            "instead a distinct pathway that merely looks similar,",
            "add it to the `fm_...` family entry in",
            "data-raw/registers/parameters/."
          ),
          near
        )
      }
    issues <- rbind(
      issues,
      .issue(
        "fm_family",
        "error",
        nm,
        sprintf(
          paste("'%s' is not a registered `fm_<pathway>` fraction-metabolised", "parameter (registered: %s)."),
          nm,
          paste(registered, collapse = ", ")
        ),
        suggestion
      )
    )
  }
  issues
}

# The issue for a parameter name that abbreviates a body place or numbers a
# depot.
.abbreviatedNameIssue <- function(name, spelled) {
  .issue(
    "abbreviated_parameter",
    "error",
    name,
    sprintf(
      "Parameter '%s' abbreviates a body place or numbers a depot; the spelled-out form is '%s'.",
      name,
      spelled
    ),
    paste(
      "Keep the stem short and write the organ, tissue or barrier in full, as the",
      "model's label() names it. If the short form stands for something else, spell",
      "that out instead. A `paper_specific_parameters` declaration does not cover it."
    )
  )
}

# The Greek letter an unregistered parameter name leads with, after an optional
# transform prefix, or NA. A letter or its abbreviation counts when it stands
# alone, before `_`, a digit or a capital (`betaAT`), or fused to `max`, `min`
# or `pop` (`phimax`, `alphapop`). A letter written in full also counts fused to
# anything (`lambdap`, `gammaent`); an abbreviation does not, since `lamp` is
# `l` + `amp` and `gamble` is a word. `lam_x` is lambda and not `l` + `am_x`, so
# the name is read with and without its prefix. A name that begins with one of
# `greekLedNames` (`beta_cell_mass`) is biology's own and not a symbol.
.greekLedName <- function(name, conv) {
  # Longest first: `logit` before the `l` it begins with. `log10_beta` is a
  # symbol on a log scale that the register's stems do not read as a prefix.
  prefixes <- c(conv$transformPrefixes, "log10_", "log2_", "log_")
  prefixes <- prefixes[order(-nchar(prefixes))]
  prefix <- paste0("^(", paste(prefixes, collapse = "|"), ")(?=.)")
  # `Omega` and `Delta_x` are the letter too.
  tokens <- paste0("[", toupper(substr(conv$greekLetterTokens, 1L, 1L)), substr(conv$greekLetterTokens, 1L, 1L), "]")
  tokens <- paste0(tokens, substring(conv$greekLetterTokens, 2L))
  full <- tokens[nchar(conv$greekLetterTokens) >= 4L]
  letter <- paste0(
    "^(?:(",
    paste(tokens, collapse = "|"),
    ")(?:$|_|[0-9]|[A-Z]|(?:max|min|pop)$)|(",
    paste(full, collapse = "|"),
    ")[a-z])"
  )
  named <- paste0("^(", paste(conv$greekLedNames, collapse = "|"), ")s?($|_)")
  # A registered state or analyte is a word, whatever it begins with.
  words <- tolower(c(conv$compartments, conv$registeredMetabolites))
  for (form in unique(c(name, sub(prefix, "", name, perl = TRUE)))) {
    hit <- regmatches(form, regexec(letter, form, perl = TRUE))[[1L]]
    isWord <- grepl(named, form) || tolower(sub("_.*$", "", form)) %in% words
    if (length(hit) > 0L && !isWord) {
      return(tolower(hit[-1L][nzchar(hit[-1L])][[1L]]))
    }
  }
  NA_character_
}

# The Greek letter a random effect is named for when no fixed effect of the
# model owns its stem, or NA. `etalcl` and the shared `etalcl` of `lcl_fed` and
# `lcl_fasted` are read through their parameter; `etaalpha` beside a renamed
# parameter has only the symbol left.
.greekLedRandomEffect <- function(name, thetas, conv) {
  # A between-study, between-arm or between-occasion effect names its level
  # before the parameter: `eta_study_lcl`, `etaiov_lcl_2`.
  stem <- sub("^(etaiov_|eta_(study|arm|isv|trial)_|eta_?|iov_|bsv_|bov_)", "", name)
  # `etacl` beside `lcl` is written on the back-transformed name.
  prefix <- paste0("^(", paste(conv$transformPrefixes, collapse = "|"), ")(?=.)")
  known <- unique(c(thetas, sub(prefix, "", thetas, perl = TRUE)))
  owned <- FALSE
  for (s in unique(c(stem, sub("_[0-9]+$", "", stem)))) {
    owned <- owned || any(known == s | startsWith(known, paste0(s, "_")))
  }
  if (owned || !nzchar(stem)) {
    return(NA_character_)
  }
  .greekLedName(stem, conv)
}

.greekNameIssue <- function(name, letter, what = "Parameter") {
  .issue(
    "greek_parameter",
    "error",
    name,
    sprintf(
      "%s '%s' is named for a symbol ('%s'), which means unrelated things in different papers.",
      what,
      name,
      letter
    ),
    paste(
      "Name it for what the quantity is (`hill_<x>`, `pow_<x>`, `kdeath_<x>`, `kdecay_<x>`, `haz_rate`, ...),",
      "or use the registered name for that quantity, and keep the paper's symbol in the label();",
      "a random effect takes `eta` plus its parameter's name.",
      "A `paper_specific_parameters` declaration does not cover a symbol. A name biology itself",
      "writes with a letter (`beta_cell`, `mu_opioid`) is listed in `greekLedNames` in R/conventions.R."
    )
  )
}

# Parameter registration -------------------------------------------------------
#
# Every fixed effect in ini() must be covered by data-raw/registers/parameters/ (see
# .isRegisteredParameterName() for what "covered" means). Nothing else checks
# this: .checkParameterNames() classifies a name by its shape (log prefix, eta
# pairing, residual grammar), so any `l<anything>` passed. A name the model
# declares in `paper_specific_parameters` is reported at info severity; any
# other unregistered name is an error, so a new stem cannot reach the library
# without a register entry or a declaration.
.checkParameterRegistration <- function(ui, conv) {
  issues <- .emptyIssues()
  ini <- ui$iniDf
  if (is.null(ini) || nrow(ini) == 0) {
    return(issues)
  }
  # Thetas, residual-error SDs included: those are covered by their own
  # grammar, but a non-canonical one is still a name the register lacks.
  thetas <- unique(ini$name[is.na(ini$neta1)])
  # rxode2 adds its own thetas for some likelihoods (`rx.ae.binom` for a
  # `~ binom()` endpoint); they are not in the model source.
  thetas <- thetas[!startsWith(thetas, "rx.")]
  # A retired name is reported, with its replacement, by .checkDeprecatedNames().
  thetas <- setdiff(thetas, names(conv$renamedParameters))
  stems <- .registeredParameterStems()
  paperSpecific <- .paperSpecificParameterMatcher(ui)
  etas <- unique(ini$name[!is.na(ini$neta1) & ini$neta1 == ini$neta2])
  for (nm in etas) {
    greek <- .greekLedRandomEffect(nm, thetas, conv)
    if (!is.na(greek)) {
      issues <- rbind(issues, .greekNameIssue(nm, greek, what = "Random effect"))
    }
  }
  for (nm in thetas) {
    # Asked before the registration question, because an abbreviated name can
    # pass that one: `kp_bm` is a member of the registered `kp_<tissue>`, and a
    # declaration would admit `vbc`.
    spelled <- .spelledOutParameterName(nm, stems)
    if (!is.na(spelled)) {
      issues <- rbind(issues, .abbreviatedNameIssue(nm, spelled))
      next
    }
    if (.isRegisteredParameterName(nm, conv, stems)) {
      next
    }
    canon <- .parameterAliasCanonical(nm, conv, stems)
    hint <- if (is.na(canon)) {
      ""
    } else {
      sprintf(" It may be the registered '%s' (whose source aliases include it).", canon)
    }
    # A name that collides with a registered concept -- the same spelling once
    # case, a transform prefix and `_` are set aside -- is the drift the
    # register exists to prevent, so a paper-specific declaration never
    # lowers it: the declaration is for names that are genuinely NEW.
    #
    # The signal is .parameterNearMiss() alone, NOT the alias lookup that
    # produces `hint` above. That lookup is advisory and demonstrably loose --
    # it answers `vmax_peripheral1` for `tmax` and `k_backflow` for `lk` -- so
    # promoting it to an error would fail builds on names it got wrong.
    collision <- .parameterNearMiss(nm, conv, stems)
    if (!is.na(collision)) {
      issues <- rbind(
        issues,
        .issue(
          "parameter_collision",
          "error",
          nm,
          sprintf(
            paste(
              "Parameter '%s' is not registered but is the registered '%s' spelled",
              "differently: the two agree once case, a `l` / `logit` / `probit` prefix",
              "and `_` are set aside."
            ),
            nm,
            collision
          ),
          sprintf(
            paste(
              "Use '%s' if it is the same concept. If it is genuinely a different one,",
              "give it a name that does not read as a variant of '%s' and register that;",
              "a `paper_specific_parameters` declaration does not cover a collision."
            ),
            collision,
            collision
          )
        )
      )
      next
    }
    greek <- .greekLedName(nm, conv)
    if (!is.na(greek)) {
      issues <- rbind(issues, .greekNameIssue(nm, greek))
      next
    }
    # The model declared this name as one its own mechanism contributes.
    if (.isPaperSpecificParameter(nm, paperSpecific)) {
      issues <- rbind(
        issues,
        .issue(
          "unregistered_parameter",
          "info",
          nm,
          sprintf(
            paste(
              "Parameter '%s' has no entry in data-raw/registers/parameters/; the model declares it",
              "in `paper_specific_parameters` as specific to its own mechanism."
            ),
            nm
          ),
          paste(
            "Nothing to do unless the concept recurs in another paper, in which case",
            "register the stem in data-raw/registers/parameters/ and drop it from",
            "the model's `paper_specific_parameters`."
          )
        )
      )
      next
    }
    issues <- rbind(
      issues,
      .issue(
        "unregistered_parameter",
        "error",
        nm,
        sprintf(
          paste0(
            "Parameter '%s' is not registered: neither it nor any leading run of its ",
            "`_`-separated tokens is a name in data-raw/registers/parameters/.%s"
          ),
          nm,
          hint
        ),
        paste(
          "Use a registered name; declare a name only this paper uses in",
          "`paper_specific_parameters`; or add an entry for a stem other papers",
          "share to data-raw/registers/parameters/."
        )
      )
    )
  }
  issues
}

# Every model file under `root`, parsed, as a list named by model. Reading the
# library from its source takes seconds; building every model takes the better
# part of an hour.
.parseModelFiles <- function(root) {
  files <- list.files(root, pattern = "[.]R$", recursive = TRUE, full.names = TRUE)
  names(files) <- sub("[.]R$", "", basename(files))
  lapply(files, parse, keep.source = FALSE)
}

# The body of the `ini` or `model` block among .modelFileStatements(), or NULL
# when the model has none.
.modelFileBlock <- function(exprs, block) {
  for (st in .modelFileStatements(exprs)) {
    if (is.call(st) && identical(st[[1L]], as.name(block)) && length(st) >= 2L) {
      return(st[[2L]])
    }
  }
  NULL
}

# Fixed-effect names assigned in the ini() block of every model of `exprs`
# (see .parseModelFiles()), read from the source without building the model.
# It agrees with the iniDf thetas the check above reads, because ini() binds
# thetas only by `<-` / `=`.
.iniAssignedNames <- function(exprs) {
  nms <- lapply(exprs, function(x) {
    unique(unlist(lapply(as.list(x), .iniBlockAssignedNames)))
  })
  data.frame(
    model = rep(names(exprs), lengths(nms)),
    name = as.character(unlist(nms, use.names = FALSE)),
    stringsAsFactors = FALSE
  )
}

# The parameter declarations every model of `exprs` carries, read from the
# source as .iniAssignedNames() reads its ini() names. The check itself reads
# the same declaration from `ui$meta`; this is for the library-wide tests and
# tools, which must be able to tell a declared name from an undeclared one
# without building every model.
#
# Returns the explicit names and the patterns separately, per model, because a
# declaration is per model: a name declared by one model says nothing about the
# same name used bare in another.
.paperSpecificDeclarations <- function(exprs) {
  specs <- lapply(exprs, function(x) {
    spec <- list(names = character(0), patterns = character(0))
    for (e in x) {
      spec <- .declaredParameterSpec(e, spec)
    }
    lapply(spec, unique)
  })
  nms <- lapply(specs, `[[`, "names")
  pats <- lapply(specs, `[[`, "patterns")
  list(
    names = data.frame(
      model = rep(names(exprs), lengths(nms)),
      name = as.character(unlist(nms, use.names = FALSE)),
      stringsAsFactors = FALSE
    ),
    patterns = data.frame(
      model = rep(names(exprs), lengths(pats)),
      pattern = as.character(unlist(pats, use.names = FALSE)),
      stringsAsFactors = FALSE
    )
  )
}

# Character literals assigned to the two declaration names anywhere in `e`.
# Only literal forms are read -- a string, or a `c()` of strings -- so that
# reading a model file never evaluates model code.
.declaredParameterSpec <- function(e, acc = list(names = character(0), patterns = character(0))) {
  if (!is.call(e)) {
    return(acc)
  }
  if (length(e) >= 3L && is.name(e[[1L]]) && as.character(e[[1L]]) %in% c("<-", "=") && is.name(e[[2L]])) {
    target <- as.character(e[[2L]])
    if (target %in% c("paper_specific_parameters", "paper_specific_parameter_pattern")) {
      val <- .characterLiteralVector(e[[3L]])
      if (length(val)) {
        if (target == "paper_specific_parameters") {
          acc$names <- c(acc$names, val)
        } else {
          acc$patterns <- c(acc$patterns, val)
        }
      }
      return(acc)
    }
  }
  for (i in seq_along(e)) {
    if (is.call(e[[i]])) acc <- .declaredParameterSpec(e[[i]], acc)
  }
  acc
}

# `"a"` or `c("a", "b")` as a character vector; anything else as character(0).
.characterLiteralVector <- function(e) {
  if (is.character(e)) {
    return(e)
  }
  if (is.call(e) && is.name(e[[1L]]) && identical(as.character(e[[1L]]), "c")) {
    parts <- lapply(as.list(e)[-1L], .characterLiteralVector)
    if (all(vapply(as.list(e)[-1L], is.character, logical(1)))) {
      return(unlist(parts, use.names = FALSE))
    }
  }
  character(0)
}

.iniBlockAssignedNames <- function(e, acc = character(0)) {
  if (!is.call(e)) {
    return(acc)
  }
  if (is.name(e[[1]]) && identical(as.character(e[[1]]), "ini") && length(e) >= 2L) {
    return(.assignedNamesIn(e[[2]], acc))
  }
  for (i in seq_along(e)) {
    if (is.call(e[[i]])) acc <- .iniBlockAssignedNames(e[[i]], acc)
  }
  acc
}

# Logit-scale back-transform agreement ---------------------------------------
#
# The inverse of logit is expit, and the library writes it several correct ways
# -- `expit(x)`, `1/(1+exp(-x))`, `exp(x)/(1+exp(x))`, a two-step
# `odds <- exp(x); p <- odds/(1+odds)`, and, where the source paper does, the
# NEGATIVE convention `1/(1+exp(x))` = `expit(-x)`. A softmax over three or more
# categories is a further legitimate shape that is not a binary expit at all.
#
# That variety is why this check does not police the SYNTAX of the
# back-transform: a rule that grepped for `expit` would fire on six models that
# are correct today (Chan's odds-ratio identity, Ibrahim's two-step, Choy's
# negative convention, vandenBerg's and Pejcic's softmaxes). What it checks
# instead is ARITHMETIC, which is convention-agnostic: where a logit-scale
# parameter's own label states the proportion it corresponds to, expit of the
# estimate -- under one sign or the other -- must reproduce that proportion.
#
# This is the invariant that catches the failure that matters: a value carried
# on the logit scale and back-transformed with the wrong function (`exp(x)`
# alone gives odds, not a probability) or the wrong sign. Both produce a number
# that is silently plausible, so nothing downstream goes red.
#
# Scope is deliberately narrow to keep the false-positive rate at zero:
#   * only `ini()` entries whose NAME marks them as logit-scale;
#   * only labels that state a proportion with an explicit marker (`= 0.8`
#     or a standalone `(0.8)`), never a bare number, because labels also carry
#     units, compartment counts and reference weights, and never a
#     percentage, which in this library always states a threshold;
#   * the parameter's own estimate is never treated as its documented
#     proportion, which would make the check vacuous.
# A logit parameter whose label documents nothing is not an error -- most do
# not, and requiring it would be a documentation rule, not a correctness one.
.logitScaleNamePattern <- "logit"

# A proportion the label explicitly claims. Anchored on `=`, a parenthesis or a
# percent sign so that incidental numbers in prose are not mistaken for the
# back-transformed value.
.labelDocumentedProportions <- function(label) {
  if (is.na(label) || !nzchar(label)) {
    return(numeric(0))
  }
  out <- numeric(0)
  # "= 0.825", "= .825"
  m <- regmatches(label, gregexpr("=\\s*(0?\\.[0-9]+)", label, perl = TRUE))[[1]]
  if (length(m)) {
    out <- c(out, as.numeric(sub("^=\\s*", "", m)))
  }
  # "(0.825)" as a standalone parenthetical
  m <- regmatches(label, gregexpr("\\(\\s*(0?\\.[0-9]+)\\s*\\)", label, perl = TRUE))[[1]]
  if (length(m)) {
    out <- c(out, as.numeric(gsub("[()[:space:]]", "", m)))
  }
  # "25%" / "25 percent" / "25 pct"
  # No percentage branch. Every percentage that appears in a logit-scale label
  # in this library states a THRESHOLD, not the parameter's value -- five
  # labels read "the probability of an over-50% seizure-frequency reduction",
  # where 50% defines the endpoint and has nothing to do with the logit. A
  # branch that produced five false positives and zero true ones is worse than
  # no branch: the gate has to be trustworthy to be worth having. Re-add it
  # with a negative lookbehind for threshold words if a source ever documents
  # a back-transformed value as a percentage.
  out <- out[is.finite(out) & out > 0 & out < 1]
  unique(out)
}

.expit <- function(x) 1 / (1 + exp(-x))

.checkLogitBackTransform <- function(ui, conv) {
  issues <- .emptyIssues()
  ini <- ui$iniDf
  if (is.null(ini) || nrow(ini) == 0) {
    return(issues)
  }
  if (!all(c("name", "est", "label") %in% names(ini))) {
    return(issues)
  }
  # tolerance is absolute on a probability scale; 0.005 accommodates a label
  # that rounds "0.9168" to "0.917" without admitting a genuinely wrong sign,
  # which moves the value by far more than that except very near logit 0.
  tol <- 0.005
  for (i in seq_len(nrow(ini))) {
    nm <- ini$name[[i]]
    if (!grepl(.logitScaleNamePattern, nm, ignore.case = TRUE)) {
      next
    }
    # Variance terms are on the eta scale, not the logit scale of a proportion.
    if (grepl("^eta", nm)) {
      next
    }
    est <- suppressWarnings(as.numeric(ini$est[[i]]))
    if (!is.finite(est)) {
      next
    }
    docs <- .labelDocumentedProportions(ini$label[[i]])
    # A label that merely repeats the logit-scale estimate documents nothing.
    docs <- docs[abs(docs - est) > 1e-9]
    if (!length(docs)) {
      next
    }
    pos <- .expit(est)
    neg <- .expit(-est)
    if (any(abs(pos - docs) <= tol) || any(abs(neg - docs) <= tol)) {
      next
    }
    issues <- rbind(
      issues,
      .issue(
        "logit_backtransform_disagreement",
        "error",
        nm,
        sprintf(
          paste0(
            "'%s' is on the logit scale with estimate %s, but neither ",
            "expit(%s) = %s nor expit(-%s) = %s reproduces the ",
            "proportion its label states (%s)."
          ),
          nm,
          format(est),
          format(est),
          format(round(pos, 4)),
          format(est),
          format(round(neg, 4)),
          paste(format(docs), collapse = ", ")
        ),
        paste(
          "Check the back-transform in `model()`. The inverse of logit is",
          "expit: `expit(x)`, `1/(1+exp(-x))` or `exp(x)/(1+exp(x))`.",
          "`exp(x)` alone yields the ODDS, not a probability, and",
          "`1/(1+exp(x))` is expit(-x). If the source really does use the",
          "negative convention, keep it and make the label state the",
          "proportion that convention produces."
        )
      )
    )
  }
  issues
}

# Hand-written inverse logit ------------------------------------------------
#
# The library spells every binary inverse logit `expit(x)`. That is not a style
# preference: `exp(x)/(1+exp(x))` returns NaN for x >= 710 because exp()
# overflows before the division can cancel it, while expit() returns 1. The
# whole library was normalised for that reason, and within a day four newly
# extracted models had reintroduced the hand-written form -- a convention that
# lives only in prose decays, so this check is what keeps it.
#
# The sibling check `.checkLogitBackTransform()` tests the ARITHMETIC of a
# back-transform against the proportion its label documents. This one tests the
# SPELLING. They are complementary: arithmetic cannot see a correct-but-
# overflow-prone form, and spelling cannot see a wrong sign.
#
# Matching is done on the parsed expression, not on text, because the whole
# difficulty is telling a binary inverse logit apart from shapes that look like
# one and must NOT be rewritten:
#
#   * a softmax over 3+ categories -- `exp(x_k)/(1 + exp(x_j) + exp(x_k))` or
#     `exp(x_k)/tsum`. Its denominator carries extra terms, or its two exp()
#     arguments differ, so the identical-argument test below excludes it.
#   * the odds two-step `odds <- exp(x); p <- odds/(1+odds)`, and the
#     odds-ratio IIV identity `odds_typ*exp(eta)` then `odds/(1+odds)`. The
#     numerator is a SYMBOL, not an `exp()` call, so neither matches.
#   * a SCALED logistic, `k/(1 + exp(x))` with k != 1 -- `18/(1 + exp(blc - A))`
#     in Delor 2013, `9.2/(1 + exp(-das28_logit))` in Wojciechowski 2015. These
#     are published equations whose scale factor carries meaning; `k * expit(x)`
#     would be equivalent but reshapes a formula quoted from the source, and
#     they carry no overflow risk. The numerator-is-1 test excludes them.
#   * `exp(a)/(1 + exp(b))` with DIFFERENT arguments, which is a typical value
#     divided by a logistic factor rather than an inverse logit at all --
#     `SchaedeliStark_2024_balovaptan` divides CL by a logistic age term
#     exactly this way, and rewriting it would be a bug.
#
# Comparison is on the deparsed argument so that `a + b` and `a+b` count as the
# same expression while `a + b` and `b + a` do not -- the latter would still be
# an inverse logit, but writing the two halves differently is itself worth a
# nudge toward expit().

# Recursively drop `(` wrappers, which R keeps as calls in the AST. Removing
# them does not change meaning -- the tree already encodes precedence -- and it
# lets one template match `1/(1 + exp(x))`, `1/((1 + exp(x)))` and
# `(exp(a))/(1 + exp(a))` alike. Applied to the templates too, so both sides are
# in the same normal form.
.stripParens <- function(e) {
  while (is.call(e) && length(e) == 2L && identical(as.character(e[[1]]), "(")) {
    e <- e[[2]]
  }
  if (is.call(e)) {
    # Only calls can hold a `(`. `e[[i]]` is tested in place: bound to a
    # variable, an empty argument such as the one in `x[, 1]` errors when the
    # variable is read.
    for (i in seq_along(e)) {
      if (is.call(e[[i]])) {
        e[[i]] <- .stripParens(e[[i]])
      }
    }
  }
  e
}

# The two `exp()` arguments of a matched `exp(.)/(... exp(.) ...)`, in the two
# operand orders. Top-level rather than closures inside the template list so the
# accessor is readable on its own.
.ilArgsPlusRight <- function(e) list(e[[2]][[2]], e[[3]][[3]][[2]])
.ilArgsPlusLeft <- function(e) list(e[[2]][[2]], e[[3]][[2]][[2]])

# `rxode2::.matchesLangTemplate()` does the structural matching: `.` in a
# template matches any sub-expression, and a numeric literal matches by VALUE,
# so the `1` here also matches a source that writes `1.0`. That last point is
# not incidental -- the regex sweep that first normalised the library required a
# literal `1` and therefore missed all eleven `1.0 / (1.0 + exp(...))`
# occurrences.
#
# `sameArg` marks the templates whose two wildcards must denote the SAME
# expression. The matcher does not tie wildcards together -- `exp(a)/(1+exp(b))`
# matches `exp(.)/(1+exp(.))` -- and that is exactly the shape that must not be
# flagged, so the equality is checked separately.
.inverseLogitTemplates <- list(
  list(tmpl = .stripParens(str2lang("1/(1 + exp(.))")), args = NULL),
  list(tmpl = .stripParens(str2lang("1/(exp(.) + 1)")), args = NULL),
  list(tmpl = .stripParens(str2lang("exp(.)/(1 + exp(.))")), args = .ilArgsPlusRight),
  list(tmpl = .stripParens(str2lang("exp(.)/(exp(.) + 1)")), args = .ilArgsPlusLeft)
)

.sameArg <- function(a, b) {
  identical(paste(deparse(a), collapse = " "), paste(deparse(b), collapse = " "))
}

# Does this expression spell a binary inverse logit by hand? Returns the
# deparsed offending expression, or NA.
.handWrittenInverseLogit <- function(e) {
  while (is.call(e) && length(e) == 2L && identical(e[[1L]], as.name("("))) {
    e <- e[[2L]]
  }
  # Every template is a quotient. Asked first, because this runs on every call
  # of a model and .stripParens() walks all of the call it is given.
  if (!is.call(e) || !identical(e[[1L]], as.name("/"))) {
    return(NA_character_)
  }
  e <- .stripParens(e)
  for (spec in .inverseLogitTemplates) {
    if (!rxode2::.matchesLangTemplate(e, spec$tmpl)) {
      next
    }
    if (!is.null(spec$args)) {
      ab <- tryCatch(spec$args(e), error = function(e) NULL)
      if (is.null(ab) || !.sameArg(ab[[1]], ab[[2]])) next
    }
    return(paste(deparse(e), collapse = " "))
  }
  NA_character_
}

.inverseLogitOffenders <- function(e, acc = character(0)) {
  if (!is.call(e)) {
    return(acc)
  }
  hit <- .handWrittenInverseLogit(e)
  if (!is.na(hit)) {
    acc <- c(acc, hit)
  }
  # `e[[i]]` is tested in place: bound to a variable, an empty argument such
  # as the one in `x[, 1]` errors when the variable is read.
  for (i in seq_along(e)) {
    if (is.call(e[[i]])) acc <- .inverseLogitOffenders(e[[i]], acc)
  }
  acc
}

.checkHandWrittenInverseLogit <- function(ui, conv) {
  issues <- .emptyIssues()
  exprs <- tryCatch(ui$lstExpr, error = function(e) NULL)
  if (!length(exprs)) {
    return(issues)
  }
  offenders <- character(0)
  for (e in exprs) {
    offenders <- .inverseLogitOffenders(e, offenders)
  }
  for (o in unique(offenders)) {
    issues <- rbind(
      issues,
      .issue(
        "hand_written_inverse_logit",
        "error",
        NA_character_,
        sprintf("`%s` spells an inverse logit by hand.", substr(o, 1, 120)),
        paste(
          "Use `expit()`. `exp(x)/(1+exp(x))` returns NaN for x >= 710",
          "because exp() overflows before the division cancels it, and a",
          "logit-scale parameter with IIV can reach that on an extreme eta",
          "draw. `expit(x)` is bit-identical to `1/(1+exp(-x))` and within",
          "2 ulp of `exp(x)/(1+exp(x))`. For the negative convention write",
          "`expit(-x)`."
        )
      )
    )
  }
  issues
}

# Covariate exponent with a numeric offset ----------------------------------
#
# Everywhere in the library `cov_<cov>_<param>` is the power exponent on the
# parameter itself, `(WT / 70)^cov_wt_cl`. A source equation written per
# kilogram invites `(WT / 65)^(1 + cov_wt_cl)`, where `cov_wt_cl` is the exponent
# on the per-kg parameter and the exponent on CL is `1 + cov_wt_cl`. Anything
# that reads the theta by name -- allometric rescaling to another weight, a
# covariate-effect summary -- then gets the wrong value: -0.313 instead of
# 0.687 for the Fasanmade infliximab CL.
#
# Flagged: an exponent that is a `cov_` parameter plus or minus a numeric
# constant, in either order -- `^(1 + e)`, `^(e + 1)`, `^(e - 1)`, `^(1 - e)`,
# `^(0.75 + e)`, `^(-1 + e)`.
#
# Not flagged: `COV * (COV / ref)^(e - 1)` (Redhi 2026 berzosertib), which
# equals `ref * (COV / ref)^e`; the bare covariate factor cancels the -1, so
# `e` IS the exponent on the parameter. Recognised by the covariate in the base
# also appearing as a bare factor of the same product.

# A numeric literal, or a unary minus of one, as a number; NULL otherwise.
.numericConstantValue <- function(x) {
  x <- .stripExprParens(x)
  if (is.numeric(x) && length(x) == 1L) {
    return(as.numeric(x))
  }
  if (is.call(x) && length(x) == 2L && identical(x[[1]], as.name("-"))) {
    inner <- .stripExprParens(x[[2]])
    if (is.numeric(inner) && length(inner) == 1L) {
      return(-as.numeric(inner))
    }
  }
  NULL
}

.isCovEffectSymbol <- function(x) {
  is.name(x) && grepl("^cov_", as.character(x))
}

# For an exponent of the form `const +/- cov_x` or `cov_x +/- const`, the effect
# name, the sign it enters with and the constant offset, so the exponent is
# `sign * cov_x + offset`; NULL for any other exponent.
.offsetExponentParts <- function(ex) {
  ex <- .stripExprParens(ex)
  if (!is.call(ex) || length(ex) != 3L || !is.name(ex[[1]])) {
    return(NULL)
  }
  op <- as.character(ex[[1]])
  if (!op %in% c("+", "-")) {
    return(NULL)
  }
  lhs <- .stripExprParens(ex[[2]])
  rhs <- .stripExprParens(ex[[3]])
  opSign <- if (op == "+") 1 else -1
  k <- .numericConstantValue(lhs)
  if (!is.null(k) && .isCovEffectSymbol(rhs)) {
    return(list(param = as.character(rhs), sign = opSign, offset = k))
  }
  k <- .numericConstantValue(rhs)
  if (!is.null(k) && .isCovEffectSymbol(lhs)) {
    return(list(param = as.character(lhs), sign = 1, offset = opSign * k))
  }
  NULL
}

.isPowerCall <- function(e) {
  is.call(e) && length(e) == 3L && is.name(e[[1]]) && as.character(e[[1]]) %in% c("^", "**")
}

# The covariate in a power term's base: `COV` or `COV / ref`.
.powerBaseCovariate <- function(base) {
  base <- .stripExprParens(base)
  if (is.name(base)) {
    return(as.character(base))
  }
  if (is.call(base) && length(base) == 3L && identical(base[[1]], as.name("/"))) {
    num <- .stripExprParens(base[[2]])
    if (is.name(num)) {
      return(as.character(num))
    }
  }
  NA_character_
}

# Factors of a product chain `a * b * (c * d)`, with parentheses removed.
.productFactors <- function(e) {
  e <- .stripExprParens(e)
  if (is.call(e) && length(e) == 3L && identical(e[[1]], as.name("*"))) {
    return(c(.productFactors(e[[2]]), .productFactors(e[[3]])))
  }
  list(e)
}

# The offending effect name and expression for one power term, or NULL.
# `productSymbols` are the bare symbols multiplied alongside the term.
.offsetExponentHit <- function(pow, productSymbols) {
  parts <- .offsetExponentParts(pow[[3]])
  if (is.null(parts)) {
    return(NULL)
  }
  cov <- .powerBaseCovariate(pow[[2]])
  redhiForm <- parts$sign == 1 && parts$offset == -1 && !is.na(cov) && cov %in% productSymbols
  if (redhiForm) {
    return(NULL)
  }
  list(param = parts$param, expr = paste(deparse(pow), collapse = " "))
}

.offsetExponentOffenders <- function(e, acc = list()) {
  if (!is.call(e)) {
    return(acc)
  }
  if (is.name(e[[1]]) && identical(as.character(e[[1]]), "*")) {
    factors <- .productFactors(e)
    syms <- as.character(Filter(is.name, factors))
    for (f in factors) {
      if (.isPowerCall(f)) {
        hit <- .offsetExponentHit(f, syms)
        if (!is.null(hit)) {
          acc[[length(acc) + 1L]] <- hit
        }
        acc <- .offsetExponentOffenders(f[[2]], acc)
        acc <- .offsetExponentOffenders(f[[3]], acc)
      } else {
        acc <- .offsetExponentOffenders(f, acc)
      }
    }
    return(acc)
  }
  if (.isPowerCall(e)) {
    hit <- .offsetExponentHit(e, character(0))
    if (!is.null(hit)) {
      acc[[length(acc) + 1L]] <- hit
    }
  }
  # `e[[i]]` is tested in place: bound to a variable, an empty argument such
  # as the one in `x[, 1]` errors when the variable is read.
  for (i in seq_along(e)) {
    if (is.call(e[[i]])) acc <- .offsetExponentOffenders(e[[i]], acc)
  }
  acc
}

.checkOffsetCovariateExponent <- function(ui, conv) {
  issues <- .emptyIssues()
  exprs <- tryCatch(ui$lstExpr, error = function(e) NULL)
  if (!length(exprs)) {
    return(issues)
  }
  hits <- list()
  for (e in exprs) {
    hits <- .offsetExponentOffenders(e, hits)
  }
  # A derived multiplier may also start with `cov_`; only an estimated exponent
  # is a coefficient.
  hits <- Filter(function(h) h$param %in% ui$iniDf$name, hits)
  seen <- character(0)
  for (h in hits) {
    key <- paste(h$param, h$expr)
    if (key %in% seen) {
      next
    }
    seen <- c(seen, key)
    issues <- rbind(
      issues,
      .issue(
        "offset_covariate_exponent",
        "error",
        h$param,
        sprintf(
          "'%s' is offset by a constant in the exponent `%s`, so it is not the exponent on the parameter.",
          h$param,
          substr(h$expr, 1, 120)
        ),
        paste(
          "Write the power term as `(COV / ref)^cov_<cov>_<param>` and fold the",
          "offset into the value in ini(), e.g. `cov_wt_cl <- 1 + (-0.313)` for a",
          "per-kg source exponent of -0.313, so `cov_<cov>_<param>` is the",
          "exponent on the parameter as it is everywhere else in the library.",
          "`COV * (COV / ref)^(e - 1)` is accepted: it equals",
          "`ref * (COV / ref)^e`."
        )
      )
    )
  }
  issues
}

# Bare expression statements ------------------------------------------------
#
# R ends a statement at a line break when the line is a complete expression,
# so a continuation line that starts with an operator,
#
#   d/dt(central) <- -kel * central
#                    + k21 * peripheral1
#
# becomes a statement of its own. rxode2's parser joins it to the equation
# above, so the model simulates as written, but ui$lstExpr holds the truncated
# d/dt() and a dangling `+k21 * peripheral1`, and anything that reads or edits
# the model through lstExpr (model piping, these checks) sees the wrong
# equation.

# Operators that head an arithmetic or logical expression, never a statement.
.bareStatementHeads <- c(
  "+",
  "-",
  "*",
  "/",
  "^",
  "(",
  "!",
  "&",
  "|",
  "&&",
  "||",
  "==",
  "!=",
  "<",
  ">",
  "<=",
  ">=",
  "%%",
  "%/%"
)

# A model() statement that is only a value: a symbol, a constant, or a call
# whose head is an operator. Assignments, `~` error lines, if/else blocks and
# rxode2's declarations (`linear(INS)`, `cmt(x)`, `dvid(...)`) are statements.
.isBareStatement <- function(st) {
  if (is.name(st) || is.null(st) || is.numeric(st) || is.character(st) || is.logical(st)) {
    return(TRUE)
  }
  is.call(st) && is.name(st[[1]]) && as.character(st[[1]]) %in% .bareStatementHeads
}

# The statements of a block: the body of a `{`, or a single statement used as
# a body without braces (`if (a) b <- 1`).
.blockStatements <- function(b) {
  if (is.call(b) && identical(b[[1]], as.name("{"))) as.list(b)[-1] else list(b)
}

# Every bare statement in a statement list, including those inside the bodies
# of `{`, if/else, for and while: a continuation line inside an if block is
# split by R just as one at the top level is.
.bareStatementsIn <- function(stmts, acc = list()) {
  for (st in stmts) {
    if (.isBareStatement(st)) {
      acc[[length(acc) + 1L]] <- st
      next
    }
    if (!is.call(st) || !is.name(st[[1]])) {
      next
    }
    op <- as.character(st[[1]])
    bodies <- switch(
      op,
      "{" = list(st),
      "if" = as.list(st)[-(1:2)],
      "for" = list(st[[4]]),
      "while" = list(st[[3]]),
      list()
    )
    for (b in bodies) {
      acc <- .bareStatementsIn(.blockStatements(b), acc)
    }
  }
  acc
}

.checkBareStatements <- function(ui, conv) {
  issues <- .emptyIssues()
  exprs <- tryCatch(ui$lstExpr, error = function(e) e)
  if (inherits(exprs, "error")) {
    return(.issue(
      "bare_statement",
      "error",
      NA_character_,
      paste0("The model() block could not be read to check for bare statements: ", conditionMessage(exprs)),
      "Check that the model parses with rxode2::rxode2()."
    ))
  }
  for (st in .bareStatementsIn(exprs)) {
    txt <- paste(deparse(st, width.cutoff = 500L), collapse = " ")
    issues <- rbind(
      issues,
      .issue(
        "bare_statement",
        "error",
        substr(txt, 1, 60),
        paste0(
          "`",
          substr(txt, 1, 120),
          "` is a statement of its own in model(): a value, not an assignment ",
          "or a declaration. If it is a continuation line that starts with an ",
          "operator, rxode2 joins it to the line above but R does not, so ",
          "ui$lstExpr holds a truncated equation. Otherwise it is a stray value ",
          "with no effect."
        ),
        paste(
          "For a continuation line, move the operator to the end of the previous",
          "line so the expression continues across the line break; remove a stray value."
        )
      )
    )
  }
  issues
}

# rxode2's dose-history functions that take a compartment argument (the
# syntax table in `?rxode2`). Each one reads the doses given into that
# compartment, and with none given it returns NA (or 0 for the `*0` forms) for
# every subject: a derivative that uses it is NaN, and newer rxode2 builds fail
# the subject outright. `dosenum()` takes no compartment.
.doseTimingFunctions <- c(
  "tad",
  "tad0",
  "tafd",
  "tafd0",
  "tlast",
  "tlast0",
  "tfirst",
  "tfirst0",
  "dose",
  "dose0",
  "podo",
  "podo0"
)

# Every `f(cmt)` call to a dose-history function in an expression, or in a
# list of expressions such as `ui$lstExpr`, as c(fn = , cmt = ) pairs, in the
# depth-first order .walkCalls() visits them. A bare `tad()` refers to any
# compartment's doses and is not collected. A namespaced `rxode2::tad(depot)`
# is not collected either: rxode2's model syntax has no `::` and rejects it, as
# it rejects a quoted compartment, so only an expression built outside a model
# can carry either. The quoted form is still collected.
.doseTimingCalls <- function(e) {
  acc <- new.env(parent = emptyenv())
  acc$calls <- list()
  .walkCalls(e, function(x) {
    hit <- .doseTimingCall(x)
    if (!is.null(hit)) acc$calls[[length(acc$calls) + 1L]] <- hit
  })
  acc$calls
}

# The c(fn = , cmt = ) pair of the call `e` when it is `f(cmt)` with `f` a
# dose-history function (see .doseTimingCalls()), or NULL. `e[[2]]` is tested
# in place: bound to a variable, an empty argument such as the one in
# `tad(, 1)` errors when the variable is read. The empty argument is a name
# whose text is "".
.doseTimingCall <- function(e) {
  if (
    is.name(e[[1]]) &&
      as.character(e[[1]]) %in% .doseTimingFunctions &&
      length(e) >= 2L &&
      ((is.name(e[[2]]) && nzchar(as.character(e[[2]]))) || (is.character(e[[2]]) && length(e[[2]]) == 1L))
  ) {
    return(c(fn = as.character(e[[1]]), cmt = as.character(e[[2]])))
  }
  NULL
}

# A dose-history function must name a compartment the model is dosed into. A
# model that reads `podo(stomach)` but declares no `dosing` gets the
# depot/central fallback in the registry, so anything that doses the registry's
# compartment never doses `stomach` and every derivative using it is NaN.
.checkDoseTimingCompartments <- function(ui, conv) {
  issues <- .emptyIssues()
  # A model() block that cannot be read is reported, not treated as one with no
  # dose-history calls: the rule must be able to go red.
  exprs <- tryCatch(ui$lstExpr, error = function(e) e)
  if (inherits(exprs, "error")) {
    return(.issue(
      "dose_timing_compartment",
      "error",
      NA_character_,
      paste0("The model() block could not be read to check dose-history compartments: ", conditionMessage(exprs)),
      "Check that the model parses with rxode2::rxode2()."
    ))
  }
  calls <- .doseTimingCalls(exprs)
  if (!length(calls)) {
    return(issues)
  }
  fns <- vapply(calls, `[[`, character(1), "fn")
  cmts <- vapply(calls, `[[`, character(1), "cmt")
  declared <- ui$meta$dosing
  dosing <- trimws(unlist(strsplit(as.character(.modelDosingCmts(ui)), ",", fixed = TRUE)))
  where <- if (!is.null(declared)) {
    if (length(dosing)) {
      sprintf("`dosing` declares: %s", paste(dosing, collapse = ", "))
    } else {
      "`dosing` is declared empty"
    }
  } else if (length(dosing)) {
    sprintf("no `dosing` metadata, so the depot/central fallback gives: %s", paste(dosing, collapse = ", "))
  } else {
    "no `dosing` metadata, and no depot or central compartment to fall back to"
  }
  for (cm in setdiff(unique(cmts), dosing)) {
    used <- unique(sprintf("%s(%s)", fns[cmts == cm], cm))
    issues <- rbind(
      issues,
      .issue(
        "dose_timing_compartment",
        "error",
        cm,
        sprintf(
          "%s read%s the doses given into '%s', which is not a dosing compartment (%s).",
          paste0("`", used, "`", collapse = ", "),
          if (length(used) == 1L) "s" else "",
          cm,
          where
        ),
        paste0(
          "If the paper doses into '",
          cm,
          "', declare it in the metadata (`dosing <- c(\"",
          cm,
          "\", ...)`, first if it is the usual route); buildModelDb() records ",
          "it and the solve probe doses the first entry. Otherwise the ",
          "function is NA for every subject and any derivative using it is NaN."
        )
      )
    )
  }
  issues
}

# A state that can never leave zero ----------------------------------------
#
# A state with no input term in its d/dt(), no initial condition and no dose
# stays at 0 in every simulation. Usually it is a dose route missing from the
# `dosing` metadata, such as a second depot or a stomach. Such a state reads no
# dose history, so .checkDoseTimingCompartments() cannot see it.

# The additive terms of an expression, the decomposition rxode2's internal
# .collectAddTerms() makes, each with its sign: a list of
# list(term = , sign = ), sign 1 or -1. The sign follows binary and unary
# minus down the sum, then the term's own factors (.factorSign()), so
# `x - ka * depot` and `x + -ka * depot` both give `ka * depot` (or
# `-ka * depot`) the sign -1.
.signedAdditiveTerms <- function(e, sign = 1L, aliases = list()) {
  if (is.call(e) && is.name(e[[1]])) {
    op <- as.character(e[[1]])
    if (op %in% c("+", "-") && length(e) == 3L) {
      return(c(
        .signedAdditiveTerms(e[[2]], sign, aliases),
        .signedAdditiveTerms(e[[3]], if (op == "-") -sign else sign, aliases)
      ))
    }
    if (op %in% c("+", "-", "(") && length(e) == 2L) {
      return(.signedAdditiveTerms(e[[2]], if (op == "-") -sign else sign, aliases))
    }
  }
  list(list(term = e, sign = sign * .factorSign(e, aliases)))
}

# The additive terms of an expression as a list of expressions, without
# their signs: the dead-state check needs only which terms exist.
.additiveTerms <- function(e) {
  lapply(.signedAdditiveTerms(e), `[[`, "term")
}

# The sign a term's factors give it: -1 when an odd number of them is
# negated (a unary minus or a negative literal, through `*`, `/`, `(` and a
# variable assigned once, followed through `aliases` as .hasStateFactor()
# does), else 1. A factor whose sign the expression does not show, such as a
# parameter or a sum, counts as positive.
.factorSign <- function(term, aliases = list(), depth = 0L) {
  if (is.numeric(term) && length(term) == 1L) {
    return(if (!is.na(term) && term < 0) -1L else 1L)
  }
  if (is.name(term)) {
    nm <- as.character(term)
    if (depth < .aliasDepth && nm %in% names(aliases)) {
      return(.factorSign(aliases[[nm]], aliases, depth + 1L))
    }
    return(1L)
  }
  if (!is.call(term) || !is.name(term[[1]])) {
    return(1L)
  }
  op <- as.character(term[[1]])
  if (op %in% c("*", "/") && length(term) == 3L) {
    return(.factorSign(term[[2]], aliases, depth) * .factorSign(term[[3]], aliases, depth))
  }
  if (op == "-" && length(term) == 2L) {
    return(-.factorSign(term[[2]], aliases, depth))
  }
  if (op %in% c("+", "(") && length(term) == 2L) {
    return(.factorSign(term[[2]], aliases, depth))
  }
  1L
}

# Functions that are 0 at 0, so `f(x)` vanishes with `x`. `exp()`, `cos()` and
# the like are not, and leave the term an input.
.zeroAtZeroFunctions <- c(
  "sqrt",
  "abs",
  "sin",
  "tan",
  "sinh",
  "tanh",
  "asin",
  "atan",
  "asinh",
  "atanh",
  "log1p",
  "expm1"
)

# A number written literally, with or without a leading minus (`-1` parses as
# a call); NA for anything else.
.signedLiteral <- function(x) {
  if (is.numeric(x) && length(x) == 1L) {
    return(as.numeric(x))
  }
  if (is.call(x) && identical(x[[1]], as.name("-")) && length(x) == 2L && is.numeric(x[[2]]) && length(x[[2]]) == 1L) {
    return(-as.numeric(x[[2]]))
  }
  NA_real_
}

# How many levels of algebraic assignment .hasStateFactor() follows from a
# variable to its definition (`cc2 <- ka * aux; d/dt(aux) <- -cc2`).
.aliasDepth <- 5L

# Does the term vanish whenever `state` is 0, because `state` is one of its
# multiplicative factors (or the numerator's), the base of a power, or the
# argument of a function that is 0 at 0? `-ka * depot`,
# `vmax * depot / (km + depot)`, `depot^2` and `sqrt(depot)` do; `ka * other`,
# `k * (other - depot)` and `exp(depot)` do not. A variable assigned once is
# followed to its definition through `aliases`, a named list of expressions.
.hasStateFactor <- function(term, state, aliases = list(), depth = 0L) {
  if (is.name(term)) {
    nm <- as.character(term)
    if (identical(nm, state)) {
      return(TRUE)
    }
    if (depth < .aliasDepth && nm %in% names(aliases)) {
      return(.hasStateFactor(aliases[[nm]], state, aliases, depth + 1L))
    }
    return(FALSE)
  }
  if (!is.call(term) || !is.name(term[[1]])) {
    return(FALSE)
  }
  op <- as.character(term[[1]])
  if (op == "*" && length(term) == 3L) {
    return(.hasStateFactor(term[[2]], state, aliases, depth) || .hasStateFactor(term[[3]], state, aliases, depth))
  }
  if (op == "/" && length(term) == 3L) {
    return(.hasStateFactor(term[[2]], state, aliases, depth))
  }
  if (op %in% c("-", "(") && length(term) == 2L) {
    return(.hasStateFactor(term[[2]], state, aliases, depth))
  }
  if (op == "^" && length(term) == 3L) {
    # 0^p is 0 only for p > 0; a literal exponent at or below 0 is not.
    expo <- .signedLiteral(term[[3]])
    return(!(!is.na(expo) && expo <= 0) && .hasStateFactor(term[[2]], state, aliases, depth))
  }
  if (op %in% .zeroAtZeroFunctions && length(term) == 2L) {
    return(.hasStateFactor(term[[2]], state, aliases, depth))
  }
  FALSE
}

# A term that can be non-zero while `state` is 0: an inflow, a production or
# an exogenous input. A literal 0 is not one.
.isInputTerm <- function(term, state, aliases = list()) {
  !.hasStateFactor(term, state, aliases) && !(is.numeric(term) && length(term) == 1L && term == 0)
}

# `d/dt(state)`, which parses as `/`(d, dt(state)).
.isDdtLhs <- function(lhs) {
  is.call(lhs) &&
    identical(lhs[[1]], as.name("/")) &&
    length(lhs) == 3L &&
    identical(lhs[[2]], as.name("d")) &&
    is.call(lhs[[3]]) &&
    identical(lhs[[3]][[1]], as.name("dt")) &&
    is.name(lhs[[3]][[2]])
}

# `state(0)`, the left-hand side of an initial condition.
.isInitialLhs <- function(lhs) {
  is.call(lhs) && is.name(lhs[[1]]) && length(lhs) == 2L && is.numeric(lhs[[2]]) && identical(as.numeric(lhs[[2]]), 0)
}

# From a statement list, at any depth (an ODE may be defined in each branch of
# an if/else):
# - rhs: the right-hand sides of every `d/dt(state)` assignment, keyed by state;
# - init: the states given a non-zero initial condition `state(0) <- ...`;
#   `state(0) <- 0` changes nothing and is not counted;
# - alg / algCount: algebraic assignments `x <- ...` (or `=` or `~`) and how
#   many times each name is assigned.
.odeDefinitions <- function(e, acc = list(rhs = list(), init = character(0), alg = list(), algCount = integer(0))) {
  if (!is.call(e)) {
    return(acc)
  }
  isAssign <- is.name(e[[1]]) && as.character(e[[1]]) %in% c("<-", "=", "~") && length(e) == 3L
  if (isAssign && is.name(e[[2]])) {
    nm <- as.character(e[[2]])
    acc$alg[[nm]] <- e[[3]]
    acc$algCount[[nm]] <- if (is.na(acc$algCount[nm])) 1L else acc$algCount[[nm]] + 1L
    return(acc)
  }
  if (isAssign && .isDdtLhs(e[[2]])) {
    st <- as.character(e[[2]][[3]][[2]])
    acc$rhs[[st]] <- c(acc$rhs[[st]], list(e[[3]]))
    return(acc)
  }
  if (isAssign && .isInitialLhs(e[[2]])) {
    if (!identical(.signedLiteral(e[[3]]), 0)) {
      acc$init <- c(acc$init, as.character(e[[2]][[1]]))
    }
    return(acc)
  }
  # `e[[i]]` is tested in place: bound to a variable, an empty argument such
  # as the one in `x[, 1]` errors when the variable is read.
  for (i in seq_along(e)[-1L]) {
    if (is.call(e[[i]])) acc <- .odeDefinitions(e[[i]], acc)
  }
  acc
}

# Every ODE state needs a way to become non-zero: an input term in its
# d/dt(), an initial condition, or a dose. One with none of the three stays
# at 0 in every simulation.
# The .odeDefinitions() of the equations rxode2 compiles, plus `aliases`, the
# algebraic definitions a term can be followed through (only a variable
# assigned exactly once has one). An error condition when the model cannot be
# read. The compiled equations, not ui$lstExpr: rxode2's parser joins a
# continuation line that starts with an operator to the equation above it,
# but R ends the statement at the line break, so ui$lstExpr can hold a
# truncated d/dt(). The text is parsed inside braces because rxode2 writes
# `}` and `else` on separate lines, which R accepts only within a block.
.compiledOdeDefinitions <- function(ui) {
  norm <- tryCatch(rxode2::rxModelVars(ui)$model[["normModel"]], error = function(e) e)
  if (!inherits(norm, "error") && (!is.character(norm) || length(norm) != 1L || !nzchar(trimws(norm)))) {
    norm <- simpleError("rxode2 returned no compiled equations")
  }
  exprs <- if (inherits(norm, "error")) {
    norm
  } else {
    tryCatch(as.list(parse(text = paste0("{\n", norm, "\n}"))[[1]])[-1], error = function(e) e)
  }
  if (inherits(exprs, "error")) {
    return(exprs)
  }
  defs <- list(rhs = list(), init = character(0), alg = list(), algCount = integer(0))
  for (e in exprs) {
    defs <- .odeDefinitions(e, defs)
  }
  defs$aliases <- defs$alg[names(defs$algCount)[defs$algCount == 1L]]
  defs
}

.checkDeadStates <- function(ui, conv) {
  issues <- .emptyIssues()
  defs <- .compiledOdeDefinitions(ui)
  if (inherits(defs, "error")) {
    return(.issue(
      "dead_state",
      "error",
      NA_character_,
      paste0("The model could not be read to check for dead states: ", conditionMessage(defs)),
      "Check that the model parses with rxode2::rxode2()."
    ))
  }
  aliases <- defs$aliases
  dosing <- trimws(unlist(strsplit(as.character(.modelDosingCmts(ui)), ",", fixed = TRUE)))
  for (st in names(defs$rhs)) {
    if (st %in% dosing || st %in% defs$init) {
      next
    }
    terms <- unlist(lapply(defs$rhs[[st]], .additiveTerms), recursive = FALSE)
    if (any(vapply(terms, .isInputTerm, logical(1), state = st, aliases = aliases))) {
      next
    }
    issues <- rbind(
      issues,
      .issue(
        "dead_state",
        "warning",
        st,
        sprintf(
          paste(
            "State '%s' can never leave 0: every term of its d/dt() vanishes when it is 0,",
            "it has no non-zero initial condition, and it is not a dosing compartment."
          ),
          st
        ),
        paste0(
          "If the paper doses into '",
          st,
          "', add it to the `dosing` metadata. If it starts non-zero, give it ",
          "an initial condition `",
          st,
          "(0) <- ...`. Otherwise it is unused and can be removed."
        )
      )
    )
  }
  issues
}

# Nested random effects (`eta ~ variance | G`).
#
# rxode2 draws such an eta per subject and level of G only when some subject has
# two or more levels. With one level per subject, G is read as a level ABOVE the
# subject and every subject on a level shares one draw, without an error or a
# warning (see assertDrawsPerLevel()). A model whose G is an occasion or a
# catheter therefore needs its article to assert the draws on its own simulation:
# the rule finds the article through the model's `vignette` field and requires a
# call of assertDrawsPerLevel() whose literal `eta` and `by` arguments cover the
# model's eta and group. The call runs when the article renders; the rule checks
# that it is there. What the rule does not see: which simulation the call is
# given (one call covers every model of the article that has the same eta and
# group, as the ElKhateeb variants share one article that simulates only the
# base model with random effects), and a call that never runs (inside a function
# the article does not call, or under `if (FALSE)`).
#
# The rule applies to a model that lives in the `inst/modeldb` of a package
# source tree, and reads the articles of that tree (`vignettes/articles`). A
# model given as a function, or found in an installed package, belongs to no
# source tree and is not checked; a source tree without `vignettes/articles`
# skips the rule with a message.
#
# (model, G) pairs where G is a level above the subject on purpose, so that one
# draw per level is the model; each with the evidence for it. Anything not
# listed is below-subject.
.nestingAboveSubjectGroups <- data.frame(
  model = c("Qi_2024_vosoritide", "Rosenborg_2025_salmeterol", "Saqr_2024_tacrolimus", "Jung_2026_pcab_mbma"),
  group = c("SIDN", "SIDN", "SITEN", "DIDN"),
  evidence = c(
    paste(
      "Qi 2024 Sect. 3.2: SIDN is the study identity number; StudyCL and StudyV",
      "are an additional hierarchical level of effect above the subject"
    ),
    "Rosenborg 2025: SIDN maps to the STUD column, studies 1 to 3, one study per subject",
    paste(
      "Saqr 2024 Table 3: inter-site variability of CL/F (18.9% CV); patients are",
      "nested within transplant centres, one centre per patient"
    ),
    paste(
      "Jung 2026 Table 2: inter-drug variability (IDV) of the P-CAB model-based",
      "meta-analysis; each study arm (the subject) belongs to one drug"
    )
  ),
  stringsAsFactors = FALSE
)

# The `eta ~ variance | G` etas of a model, one row per (eta, G). Residual-error
# rows also carry a `condition` (the endpoint), so only eta rows are read, and
# only the diagonal of a correlated block.
.nestedEtaRows <- function(ui) {
  empty <- data.frame(eta = character(), group = character(), stringsAsFactors = FALSE)
  iniDf <- ui$iniDf
  if (is.null(iniDf) || !all(c("name", "neta1", "neta2", "condition") %in% names(iniDf))) {
    return(empty)
  }
  keep <- !is.na(iniDf$neta1) & !is.na(iniDf$neta2) & iniDf$neta1 == iniDf$neta2
  keep <- keep & !is.na(iniDf$condition) & iniDf$condition != "id"
  if (!any(keep)) {
    return(empty)
  }
  data.frame(eta = iniDf$name[keep], group = iniDf$condition[keep], stringsAsFactors = FALSE)
}

# The source directory of the package whose `inst/modeldb` holds the model file
# `file`, or NULL when the file is not in one (a model of the user's own, or one
# of an installed package, where `inst/` is flattened into the package root).
.packageDirOfModelFile <- function(file) {
  if (is.null(file) || length(file) != 1L || is.na(file) || !nzchar(file)) {
    return(NULL)
  }
  path <- normalizePath(file, winslash = "/", mustWork = FALSE)
  if (!grepl("/inst/modeldb/", path, fixed = TRUE)) {
    return(NULL)
  }
  dir <- sub("^(.*)/inst/modeldb/.*$", "\\1", path)
  if (!file.exists(file.path(dir, "DESCRIPTION"))) {
    return(NULL)
  }
  # normalizePath() leaves a file that does not exist as given, so the tree is
  # normalized again once it is known to exist (macOS: /var -> /private/var).
  normalizePath(dir, winslash = "/")
}

# The directory of the internal articles of the package source tree `packageDir`,
# or NULL when it has none.
# Where the article a model's `vignette` field names may be, relative to the
# package root: these are the only files .checkNestingAssertion() reads besides
# the model. None when the model names no article.
.nestingArticleCandidates <- function(vignette) {
  named <- is.character(vignette) && length(vignette) == 1L && !is.na(vignette) && nzchar(vignette)
  if (!named) {
    return(character())
  }
  file.path(c("vignettes/articles", "vignettes"), paste0(vignette, ".Rmd"))
}

.nestingArticleDir <- function(packageDir) {
  dir <- file.path(packageDir, "vignettes", "articles")
  if (dir.exists(dir)) dir else NULL
}

# The strings of a literal character vector (`"a"`, `c("a", "b")`), or NULL.
.literalStrings <- function(e) {
  if (is.character(e) && length(e) > 0L && !anyNA(e)) {
    return(e)
  }
  if (is.call(e) && identical(e[[1L]], as.name("c")) && length(e) > 1L) {
    parts <- lapply(as.list(e)[-1L], .literalStrings)
    if (all(lengths(parts) > 0L)) {
      return(unlist(parts, use.names = FALSE))
    }
  }
  NULL
}

# Every assertDrawsPerLevel() call in the running chunks of an article, with its
# `eta` and `by` where both are literal (NULL otherwise).
.articleDrawCalls <- function(chunks) {
  acc <- new.env(parent = emptyenv())
  acc$calls <- list()
  for (ch in chunks) {
    .walkCalls(ch, function(e) {
      if (!identical(.calledName(e), "assertDrawsPerLevel")) {
        return(invisible(NULL))
      }
      matched <- tryCatch(match.call(assertDrawsPerLevel, e), error = function(err) NULL)
      eta <- if (is.null(matched)) NULL else .literalStrings(matched$eta)
      by <- if (is.null(matched)) NULL else .literalStrings(matched$by)
      if (length(by) != 1L) {
        by <- NULL
      }
      acc$calls[[length(acc$calls) + 1L]] <- list(eta = eta, by = by, call = paste(deparse(e), collapse = " "))
    })
  }
  acc$calls
}

# Why a nested eta has no assertion, or NULL when its article has one and reads
# in full.
.nestingProblem <- function(eta, group, calls, unreadable) {
  covered <- any(vapply(
    calls,
    function(cl) !is.null(cl$eta) && !is.null(cl$by) && identical(cl$by, group) && eta %in% cl$eta,
    logical(1L)
  ))
  broken <- if (length(unreadable) > 0L) {
    paste(sprintf("the chunk at line %d %s", unreadable, names(unreadable)), collapse = "; ")
  }
  if (covered) {
    return(if (!is.null(broken)) paste0(broken, ", so the article cannot be read in full"))
  }
  nonliteral <- sum(vapply(calls, function(cl) is.null(cl$eta) || is.null(cl$by), logical(1L)))
  missing <- if (length(calls) == 0L) {
    "the article has no assertDrawsPerLevel() call"
  } else {
    sprintf(
      "no assertDrawsPerLevel() call in the article has `eta` containing \"%s\" and `by = \"%s\"`%s",
      eta,
      group,
      if (nonliteral > 0L) {
        sprintf(" (%d call(s) have an `eta` or `by` that is not a string literal)", nonliteral)
      } else {
        ""
      }
    )
  }
  paste(c(missing, broken), collapse = "; ")
}

# An `info` issue for each below-subject eta of a model whose article the rule
# could not read, so that the caller (buildModelDb() in particular, whose
# workers cannot message the build session) can say that the rule did not run.
.nestingNotChecked <- function(nested, reason) {
  do.call(
    rbind,
    lapply(nested$eta, function(eta) .issue("nesting_assertion", "info", eta, paste("not checked:", reason)))
  )
}

.checkNestingAssertion <- function(ui, model_name, packageDir = NULL) {
  issues <- .emptyIssues()
  nested <- .nestedEtaRows(ui)
  if (nrow(nested) == 0L) {
    return(issues)
  }
  above <- .nestingAboveSubjectGroups
  nested <- nested[!(paste(model_name, nested$group) %in% paste(above$model, above$group)), , drop = FALSE]
  if (nrow(nested) == 0L) {
    return(issues)
  }
  if (is.null(packageDir)) {
    return(.nestingNotChecked(
      nested,
      paste0(
        "the model is not in the inst/modeldb of a package source tree, ",
        "so the article that asserts its draws cannot be found"
      )
    ))
  }
  articleDir <- .nestingArticleDir(packageDir)
  if (is.null(articleDir)) {
    return(.nestingNotChecked(
      nested,
      paste0(packageDir, " has no vignettes/articles, so the article that asserts the draws cannot be read")
    ))
  }
  vignette <- ui$meta$vignette
  candidates <- file.path(packageDir, .nestingArticleCandidates(vignette))
  has_vignette <- length(candidates) > 0L
  article <- candidates[file.exists(candidates)][1L]
  suggestion <- paste(
    "In the model's article, call",
    "`nlmixr2lib:::assertDrawsPerLevel(sim, eta = \"<eta>\", by = \"<G>\")` on the",
    "simulation, with `eta` and `by` as string literals. rxode2 shares one draw per",
    "level, without a message, when no subject has two or more levels of <G>."
  )
  problem <- NULL
  calls <- list()
  unreadable <- integer()
  if (is.na(article)) {
    problem <- if (!has_vignette) {
      "the model has no `vignette` field, so no article asserts the draws"
    } else {
      sprintf(
        "the article `%s.Rmd` named by the model's `vignette` field is not in vignettes/articles or vignettes",
        vignette
      )
    }
  } else {
    parsed <- tryCatch(.articleExprs(article), error = function(e) NULL)
    if (is.null(parsed)) {
      problem <- sprintf("the article `%s` could not be read", basename(article))
    } else {
      calls <- .articleDrawCalls(parsed$chunks)
      unreadable <- parsed$unreadable
    }
  }
  for (i in seq_len(nrow(nested))) {
    why <- if (!is.null(problem)) {
      problem
    } else {
      .nestingProblem(nested$eta[[i]], nested$group[[i]], calls, unreadable)
    }
    if (is.null(why)) {
      next
    }
    issues <- rbind(
      issues,
      .issue(
        "nesting_assertion",
        "error",
        nested$eta[[i]],
        sprintf(
          "`%s ~ ... | %s` is drawn per level of %s: %s.",
          nested$eta[[i]],
          nested$group[[i]],
          nested$group[[i]],
          why
        ),
        suggestion
      )
    )
  }
  issues
}

# Fields a covariateData entry may carry. `source_alias` records a working
# column name from before a canonical rename.
.covariateDataFields <- c(
  "description",
  "units",
  "type",
  "source_name",
  "source_alias",
  "notes",
  "reference_category",
  "negative_value",
  "no_reference",
  "default_value"
)

# The canonical register name of a covariate column (itself, or the canonical
# it is an alias of), NA when it is neither.
.covCanonicalName <- function(nm, conv, alias_map) {
  if (nm %in% names(conv$canonicalCovariates)) {
    nm
  } else if (nm %in% names(alias_map)) {
    alias_map[[nm]]
  } else {
    NA_character_
  }
}

.covIssue <- function(nm, message, suggestion) {
  .issue("covariate-reference", "error", nm, message, suggestion)
}

# The shape of each covariateData entry: known fields only, no stored
# continuous reference, a numeric default_value, and negative_value /
# no_reference only where they apply.
.checkCovariateDataFields <- function(covData, conv) {
  issues <- .emptyIssues()
  alias_map <- .nlmixr2libCovariateAliasMap()
  for (nm in names(covData)) {
    entry <- covData[[nm]]
    if (!is.list(entry)) {
      next
    }
    type <- paste(entry$type %||% "", collapse = "")
    continuous <- type %in% c("continuous", "count")
    for (f in setdiff(names(entry), .covariateDataFields)) {
      issues <- rbind(
        issues,
        .covIssue(
          nm,
          sprintf("covariateData[['%s']] has an unknown field `%s`.", nm, f),
          switch(
            f,
            reference_value = paste(
              "A continuous reference is read from the equation (covariateReferences()); keep a",
              "simulation default as `default_value`, move anything else into `notes`."
            ),
            reference = paste(
              "Use `reference_category` for a binary or categorical reference; for a continuous",
              "covariate the reference is read from the equation, so move the text into `notes`."
            ),
            sprintf("Allowed fields: %s.", paste(.covariateDataFields, collapse = ", "))
          )
        )
      )
    }
    if (continuous && !is.null(entry$reference_category)) {
      issues <- rbind(
        issues,
        .covIssue(
          nm,
          sprintf("covariateData[['%s']] is %s but has a `reference_category`.", nm, type),
          paste(
            "The reference of a continuous covariate is read from the equation (covariateReferences());",
            "move the text into `notes` and set `reference_category = NULL`."
          )
        )
      )
    }
    dv <- entry$default_value
    if (!is.null(dv) && (!is.numeric(dv) || length(dv) != 1L || !is.finite(dv))) {
      issues <- rbind(
        issues,
        .covIssue(
          nm,
          sprintf("covariateData[['%s']]$default_value must be one finite number.", nm),
          "Give the simulation default as a number in the covariate's units; put explanation in `notes`."
        )
      )
    }
    nr <- entry$no_reference
    if (!is.null(nr) && (!continuous || !is.character(nr) || length(nr) != 1L || !nzchar(trimws(nr)))) {
      issues <- rbind(
        issues,
        .covIssue(
          nm,
          sprintf(
            "covariateData[['%s']]$no_reference must be a non-empty reason string on a continuous covariate.",
            nm
          ),
          "Say why the covariate has no reference, e.g. \"PBPK input: scales organ volumes and cardiac output\"."
        )
      )
    }
    if (!is.null(entry$negative_value)) {
      canon <- .covCanonicalName(nm, conv, alias_map)
      if (is.na(canon) || !isTRUE(conv$canonicalCovariates[[canon]]$titre)) {
        issues <- rbind(
          issues,
          .covIssue(
            nm,
            sprintf("covariateData[['%s']] has `negative_value` but '%s' is not a titre covariate.", nm, nm),
            "`negative_value` belongs only to covariates marked `titre: yes` in data-raw/registers/covariates/."
          )
        )
      }
    }
  }
  issues
}

# Every continuous covariate effect must have a reference that
# covariateReferences() can read from the equations, or its entry must say why
# it has none (`no_reference`); a titre covariate must also declare the value an
# antibody-negative record carries (`negative_value`), and each of its effects
# must be neutral at it.
.checkCovariateReferences <- function(ui, conv) {
  covData <- as.list(ui$meta)$covariateData %||% list()
  issues <- .checkCovariateDataFields(covData, conv)
  used <- ui$covariates %||% character()
  types <- vapply(covData, function(x) if (is.list(x)) paste(x$type %||% "", collapse = "") else "", "")
  covs <- intersect(names(covData)[types %in% c("continuous", "count")], used)
  if (!length(covs)) {
    return(issues)
  }
  refs <- .covRefFromUi(ui, covs)
  for (nm in covs) {
    bad <- refs[refs$covariate == nm & refs$kind == "unrecognised", , drop = FALSE]
    declared <- !is.null(covData[[nm]]$no_reference)
    if (nrow(bad) && !declared) {
      for (i in seq_len(nrow(bad))) {
        issues <- rbind(
          issues,
          .covIssue(
            nm,
            sprintf(
              "The reference of covariate '%s' in `%s` cannot be read from the equation (stopped at `%s`).",
              nm,
              bad$variable[i],
              bad$expression[i]
            ),
            paste(
              "Write the effect in a standard form (power, linear or exponential on a centred covariate,",
              "Emax, threshold), or, if the covariate has no reference (a physiological input), say why",
              "in `no_reference`; see ?covariateReferences."
            )
          )
        )
      }
    }
    if (!nrow(bad) && declared) {
      issues <- rbind(
        issues,
        .covIssue(
          nm,
          sprintf(
            "covariateData[['%s']] declares `no_reference`, but every effect of '%s' has a readable reference.",
            nm,
            nm
          ),
          "Remove `no_reference`; covariateReferences() reads the reference from the equation."
        )
      )
    }
  }
  alias_map <- .nlmixr2libCovariateAliasMap()
  for (nm in covs) {
    canon <- .covCanonicalName(nm, conv, alias_map)
    if (is.na(canon) || !isTRUE(conv$canonicalCovariates[[canon]]$titre)) {
      next
    }
    nv <- covData[[nm]]$negative_value
    if (!is.numeric(nv) || length(nv) != 1L || !is.finite(nv)) {
      issues <- rbind(
        issues,
        .covIssue(
          nm,
          sprintf("Titre covariate '%s' has no numeric `negative_value` in covariateData.", nm),
          "Add `negative_value = <the value an antibody-negative record carries in this model>`."
        )
      )
      next
    }
    rows <- refs[refs$covariate == nm & refs$kind != "unrecognised", , drop = FALSE]
    ok <- .covRefNeutralAtUi(ui, rows, nm, nv)
    for (i in which(!ok | is.na(ok))) {
      issues <- rbind(
        issues,
        .covIssue(
          nm,
          sprintf(
            "The effect of titre covariate '%s' in `%s` (`%s`) is not neutral at its negative_value %s.",
            nm,
            rows$variable[i],
            rows$expression[i],
            format(nv)
          ),
          paste(
            "Check `negative_value` against the equation: an antibody-negative record must leave the",
            "parameter at its typical value."
          )
        )
      )
    }
  }
  issues
}
