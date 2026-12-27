# The naming registers, compiled from data-raw/registers/<register>/*.yaml by
# buildYamlDb() when the documentation is rebuilt. The YAML is the authoring
# format and does not ship; these objects are what the package reads.
#
# One reader shape for every register. The four hand-written Markdown readers
# these replace had drifted apart on the one field they all parsed, which is
# why `type` and its qualifier are now separate fields rather than one string
# four regexes had to split.

#' Canonical parameter-name register
#'
#' One entry per canonical parameter name, keyed by every name the entry
#' registers. Built from `data-raw/registers/parameters/`.
#'
#' @format A list with `entries` (keyed by name), `patterns` (placeholder
#'   shapes such as `lkp_<tissue>`, keyed by file stem), `order` (the names in
#'   file order) and `schema`.
"parameterRegister"

#' Canonical stratum-level register
#'
#' Level tokens that name a subgroup a parameter or residual error is
#' estimated separately for, with `type_qualifier` giving the stratifier.
#' Built from `data-raw/registers/stratum-levels/`.
#'
#' @format As [parameterRegister].
"stratumLevelRegister"

#' Canonical compartment-name register
#'
#' One entry per canonical compartment name. Built from
#' `data-raw/registers/compartments/`.
#'
#' @format As [parameterRegister].
"compartmentRegister"

#' Canonical metabolite-suffix register
#'
#' Suffix tokens naming a metabolite or sibling drug. Held apart from
#' [compartmentRegister] because eleven tokens are registered as both, which
#' one entry per name cannot express. Built from
#' `data-raw/registers/metabolite-suffixes/`.
#'
#' @format As [parameterRegister].
"metaboliteSuffixRegister"

#' Canonical covariate-column register
#'
#' One entry per canonical covariate column name. Built from
#' `data-raw/registers/covariates/`.
#'
#' @format As [parameterRegister], with covariate fields (`units`, `scope`,
#'   `reference_category`) on each entry.
"covariateRegister"

utils::globalVariables(c(
  "parameterRegister",
  "stratumLevelRegister",
  "compartmentRegister",
  "metaboliteSuffixRegister",
  "covariateRegister"
))

.registerData <- function(objName) {
  out <- get0(objName, envir = asNamespace("nlmixr2lib"))
  if (is.null(out)) {
    stop(
      objName,
      " is not available in this package namespace. Rebuild it with ",
      "data-raw/build-registers.R.",
      call. = FALSE
    )
  }
  out
}

# `[[` rather than `$` throughout: `$` on a list falls back to partial
# matching, so `e$type` silently returns `e$type_qualifier` on the registers
# whose directory implies the type and which therefore carry no `type` field.
.entryAliases <- function(e) {
  al <- e[["source_aliases"]]
  if (is.null(al)) {
    return(character())
  }
  vapply(al, function(a) a[["alias"]], character(1), USE.NAMES = FALSE)
}

# The rest of the package names a model by its function name, without the
# `.R` the register stores.
.entryExampleModels <- function(e) {
  sub("\\.R$", "", as.character(e[["example_models"]] %||% character()))
}

# One element per NAME, in register order: the shape .parseTypedNamesMd()
# returned, so every caller that routes by `type` is unchanged. `type` is
# supplied by the caller for a register whose directory implies it.
.typedRegisterEntries <- function(reg, type = NULL) {
  lapply(reg$order, function(nm) {
    e <- reg$entries[[nm]]
    list(
      name = nm,
      type = type %||% e[["type"]],
      typeQualifier = e[["type_qualifier"]] %||% "",
      aliases = .entryAliases(e),
      example_models = .entryExampleModels(e)
    )
  })
}

.covariateRegisterEntries <- function(reg) {
  out <- list()
  for (nm in reg$order) {
    e <- reg$entries[[nm]]
    out[[nm]] <- list(
      units = e[["units"]] %||% "",
      type = e[["type"]] %||% "",
      typeQualifier = e[["type_qualifier"]] %||% "",
      scope = e[["scope"]] %||% NA_character_,
      aliases = .entryAliases(e),
      example_models = .entryExampleModels(e),
      titre = isTRUE(e[["titre"]])
    )
  }
  out
}

# Placeholder shapes of the parameter registers as regexes.
.registerPlaceholderPatterns <- function(regs) {
  toks <- unique(unlist(lapply(regs, function(r) unlist(r$patterns, use.names = FALSE))))
  pats <- vapply(toks, .parameterPlaceholderPattern, character(1), USE.NAMES = FALSE)
  unique(pats[!is.na(pats)])
}
