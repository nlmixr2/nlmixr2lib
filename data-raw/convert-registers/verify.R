# Equivalence proof: the structures the package's four markdown readers build
# from inst/references/, against the same structures rebuilt from the YAML.
#
# Run from the package root:  Rscript data-raw/convert-registers/verify.R

suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("data-raw/convert-registers/parse-markdown.R")
`%||%` <- function(a, b) if (is.null(a)) b else a

reg <- lapply(
  c("parameters", "stratum-levels", "compartments", "metabolite-suffixes", "covariates"),
  function(d) nlmixr2lib:::buildYamlDb(file.path("data-raw/registers", d))
)
names(reg) <- c("parameters", "stratumLevels", "compartments", "metaboliteSuffixes", "covariates")

aliasesOf <- function(e) vapply(e[["source_aliases"]] %||% list(), function(a) a$alias, character(1))
modelsOf <- function(e) sub("\\.R$", "", e[["example_models"]] %||% character())

# One element per NAME, in file order, as .parseTypedNamesMd returns.
typedFromYaml <- function(r, type = NULL) {
  out <- list()
  for (nm in r$order) {
    e <- r$entries[[nm]]
    out[[length(out) + 1L]] <- list(
      name = nm,
      type = type %||% e[["type"]],
      typeQualifier = e[["type_qualifier"]] %||% "",
      aliases = unname(aliasesOf(e)),
      example_models = unname(modelsOf(e))
    )
  }
  out
}

covFromYaml <- function(r) {
  out <- list()
  for (nm in r$order) {
    e <- r$entries[[nm]]
    out[[nm]] <- list(
      units = e[["units"]] %||% "",
      type = e[["type"]] %||% "",
      typeQualifier = e[["type_qualifier"]] %||% "",
      scope = e[["scope"]] %||% NA_character_,
      aliases = unname(aliasesOf(e)),
      example_models = unname(modelsOf(e)),
      titre = isTRUE(e[["titre"]])
    )
  }
  out
}

report <- function(label, mdVal, yVal) {
  same <- setequal(mdVal, yVal)
  cat(sprintf(
    "%-34s md=%-5d yaml=%-5d %s\n",
    label,
    length(mdVal),
    length(yVal),
    if (same) "SET-IDENTICAL" else sprintf("DIFF  +%d -%d", length(setdiff(yVal, mdVal)), length(setdiff(mdVal, yVal)))
  ))
  list(added = setdiff(yVal, mdVal), dropped = setdiff(mdVal, yVal))
}

cat("=== canonical name sets, per consumer-visible class ===\n")
mdParam <- nlmixr2lib:::.parseTypedNamesMd("inst/references/parameter-names.md")
mdComp <- nlmixr2lib:::.parseTypedNamesMd("inst/references/compartment-names.md")
mdCov <- nlmixr2lib:::.parseCovariateColumns("inst/references/covariate-columns.md")

yParam <- c(typedFromYaml(reg$parameters), typedFromYaml(reg$stratumLevels, "stratum-level"))
yComp <- c(typedFromYaml(reg$compartments, "compartment"), typedFromYaml(reg$metaboliteSuffixes, "metabolite-suffix"))
yCov <- covFromYaml(reg$covariates)

nmByType <- function(entries, ty) {
  unlist(lapply(entries, function(e) if (identical(e[["type"]], ty)) e$name else NULL))
}
deltas <- list()
for (ty in c("log-transformed-pk", "bare-pk", "paper-named-param", "model-family-param", "stratum-level")) {
  deltas[[ty]] <- report(ty, nmByType(mdParam, ty), nmByType(yParam, ty))
}
for (ty in c("compartment", "metabolite-suffix")) {
  deltas[[ty]] <- report(ty, nmByType(mdComp, ty), nmByType(yComp, ty))
}
deltas[["covariates"]] <- report("covariate canonicals", names(mdCov), names(yCov))

cat("\n=== per-entry field equivalence (covariates) ===\n")
fieldDiff <- list()
for (nm in intersect(names(mdCov), names(yCov))) {
  a <- mdCov[[nm]]
  b <- yCov[[nm]]
  for (f in c("units", "type", "typeQualifier", "scope", "titre")) {
    if (!identical(a[[f]], b[[f]])) {
      fieldDiff[[f]] <- c(fieldDiff[[f]], nm)
    }
  }
  if (!setequal(a$aliases, b$aliases)) {
    fieldDiff$aliases <- c(fieldDiff$aliases, nm)
  }
  if (!setequal(a$example_models, b$example_models)) {
    fieldDiff$example_models <- c(fieldDiff$example_models, nm)
  }
}
for (f in names(fieldDiff)) {
  cat(sprintf(
    "  %-16s differs on %4d entries   e.g. %s\n",
    f,
    length(fieldDiff[[f]]),
    paste(head(fieldDiff[[f]], 3), collapse = ", ")
  ))
}
if (!length(fieldDiff)) {
  cat("  every field identical on every shared entry\n")
}

cat("\n=== alias ownership: spellings claimed by more than one entry ===\n")
allAl <- list()
for (r in reg) {
  for (nm in unique(r$order)) {
    for (a in aliasesOf(r$entries[[nm]])) {
      allAl[[a]] <- unique(c(allAl[[a]], nm))
    }
  }
}
contested <- Filter(function(x) length(x) > 1L, allAl)
cat(sprintf("  %d aliases claimed by 2+ entries (last writer wins today)\n", length(contested)))
for (a in head(names(contested), 8)) {
  cat(sprintf("    %-22s claimed by: %s\n", a, paste(contested[[a]], collapse = ", ")))
}

saveRDS(
  list(deltas = deltas, fieldDiff = fieldDiff, contested = contested),
  "data-raw/convert-registers/verify-report.rds"
)
