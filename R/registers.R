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

#' Canonical qualifier-word register
#'
#' Words that follow a quantity or a place in a parameter or state name and
#' are not a place, a species or a stratum level: processes, directions,
#' elimination pathways, binding states and sub-places, with `type_qualifier`
#' giving the slot. Built from `data-raw/registers/qualifiers/`.
#'
#' @format As [parameterRegister].
"qualifierRegister"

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
  "qualifierRegister",
  "covariateRegister"
))

# An INSTALLED package keeps its lazy data in the namespace's `lazydata`
# environment, not in the namespace itself: `get0(nm, envir = asNamespace(pkg))`
# returns NULL there for every data object, `modeldb` included. A pkgload load
# puts them in the namespace, so both have to be tried -- the convention check
# runs in callr workers against the installed copy, and those tests are skipped
# under a pkgload load, so only R CMD check exercises this path.
.packageData <- function(objName) {
  ns <- asNamespace("nlmixr2lib")
  out <- get0(objName, envir = ns, inherits = FALSE)
  if (is.null(out)) {
    lazy <- getNamespaceInfo(ns, "lazydata")
    if (!is.null(lazy)) {
      out <- get0(objName, envir = lazy, inherits = FALSE)
    }
  }
  out
}

.registerData <- function(objName) {
  out <- .packageData(objName)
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

# One element per NAME, in register order: the shape every
# caller that routes by `type` reads. `type` is supplied by the caller for a register whose directory implies it.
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

# The order a register is read and listed in: category by how many entries it
# holds, largest first, then entry by the words a person reads rather than by
# the identifier.
#
# Computed from the entries rather than stored, so there is no order file to
# keep in step with them. `.collateSort`-style radix ordering, i.e. C
# collation, because an order that followed LC_COLLATE would make the compiled
# register depend on the locale of whoever rebuilt it.
#
# Order still settles one thing: an alias claimed by two canonicals belongs to
# whichever entry is read last. That is a defect of the register, not of the
# order -- 216 spellings are claimed more than once -- and no ordering makes an
# ambiguous claim unambiguous.

# The gloss with its boilerplate removed, so "canonical for body weight" sorts
# under body weight, which is the point of sorting by the readable form.
.registerHumanForm <- function(e) {
  g <- e[["gloss"]] %||% e[["role"]] %||% e[["description"]]
  if (is.null(g)) {
    g <- as.character(e[["names"]] %||% e[["pattern"]])[[1]]
  }
  tolower(trimws(sub("^canonical( for)? ", "", g)))
}

.registerDisplayOrder <- function(byStem) {
  if (!length(byStem)) {
    return(character())
  }
  stems <- names(byStem)
  section <- vapply(byStem, function(e) e[["section"]] %||% "", character(1))
  counts <- table(section)
  stems[order(
    -as.integer(counts[section]),
    section,
    vapply(byStem, .registerHumanForm, character(1)),
    stems,
    method = "radix"
  )]
}

# A register rendered as markdown, for the listing vignette. Reading the
# compiled object rather than `cat`-ing data-raw/registers/covariates/
# is what lets the markdown stop shipping: the page no longer depends on an
# 7.66 MB file being installed beside the package.
#
# `detail = FALSE` leaves out what is long and rarely read -- the notes, where
# each source alias came from, and the example models -- and lists the alias
# spellings on one line. Those three are most of a register's text, and the
# website serves them per entry instead (.writeRegisterDetails()). `idPrefix`
# gives each entry's heading the id `<idPrefix><first name>`, which is how the
# page's script, and a link from elsewhere, finds an entry.
.registerAsMarkdown <- function(reg, labels, detail = TRUE, idPrefix = NULL) {
  checkmate::assertFlag(detail)
  checkmate::assertString(idPrefix, null.ok = TRUE)
  out <- character()
  section <- NA_character_
  for (stem in .registerStems(reg)) {
    e <- reg$entries[[stem]]
    sec <- e[["section"]] %||% NA_character_
    if (!identical(sec, section) && !is.na(sec)) {
      out <- c(out, "", paste0("## ", sec), "")
      section <- sec
    }
    heading <- paste(as.character(e[["names"]]), collapse = ", ")
    if (!is.null(e[["gloss"]])) {
      # A star in the gloss (the allele `CYP2C19*2`) would end the emphasis
      # early, and pandoc then reads the id below as text.
      heading <- sprintf("%s (**%s**)", heading, gsub("*", "\\*", e[["gloss"]], fixed = TRUE))
    }
    if (!is.null(idPrefix)) {
      heading <- sprintf("%s {#%s%s}", heading, idPrefix, stem)
    }
    out <- c(out, paste0("### ", heading))
    if (!is.null(e[["type"]])) {
      out <- c(
        out,
        sprintf(
          "- **Type:** %s",
          if (!is.null(e[["type_qualifier"]])) {
            sprintf("%s (%s)", e[["type"]], e[["type_qualifier"]])
          } else {
            e[["type"]]
          }
        )
      )
    }
    for (fld in names(labels)) {
      v <- e[[fld]]
      if (is.null(v)) {
        next
      }
      if (identical(fld, "scope") && !is.null(e[["scope_qualifier"]])) {
        v <- sprintf("%s (%s)", v, e[["scope_qualifier"]])
      }
      if (is.logical(v)) {
        v <- if (isTRUE(v)) "yes" else "no"
      }
      out <- c(out, sprintf("- **%s:** %s", labels[[fld]], v))
    }
    al <- e[["source_aliases"]]
    if (length(al) && detail) {
      out <- c(out, "- **Source aliases:**")
      for (a in al) {
        out <- c(out, paste0("  - ", a[["note"]]))
      }
    } else if (length(al)) {
      spellings <- unique(.entryAliases(e))
      out <- c(out, paste0("- **Source aliases:** ", paste(sprintf("`%s`", spellings), collapse = ", ")))
    }
    if (length(e[["example_models"]]) && detail) {
      out <- c(
        out,
        paste0(
          "- **Example models:** ",
          paste(sprintf("`%s`", as.character(e[["example_models"]])), collapse = ", ")
        )
      )
    }
    if (!is.null(e[["notes"]]) && detail) {
      out <- c(out, paste0("- **Notes:** ", e[["notes"]]))
    }
    out <- c(out, "")
  }
  out
}

# The first name of each entry of a register, in listing order: one per YAML
# file, since buildYamlDb() requires a file to be named for its first name.
.registerStems <- function(reg) {
  unique(vapply(
    reg$order,
    function(nm) as.character(reg$entries[[nm]][["names"]])[[1]],
    character(1)
  ))
}

# What .registerAsMarkdown(detail = FALSE) leaves out of an entry, in the shape
# the website's register page reads (pkgdown/assets/register-details.js).
# `articles` maps a model name to its article, for the example models that
# have one.
.registerDetail <- function(entry, articles = character()) {
  out <- list(names = I(as.character(entry[["names"]])))
  if (!is.null(entry[["notes"]])) {
    out$notes <- entry[["notes"]]
  }
  notes <- vapply(entry[["source_aliases"]] %||% list(), function(a) a[["note"]] %||% a[["alias"]], character(1))
  if (length(notes) > 0L) {
    out$aliases <- I(notes)
  }
  models <- .entryExampleModels(entry)
  if (length(models) > 0L) {
    out$models <- lapply(models, function(m) {
      article <- articles[m]
      if (is.na(article)) list(n = m) else list(n = m, v = unname(article))
    })
  }
  out
}

# Write one JSON file per entry of a register into a built site, under
# register/<name>/, holding the entry's notes, source aliases and example
# models. The register page fetches an entry's file when a reader asks for it.
.writeRegisterDetails <- function(
  siteDir,
  reg = .registerData("covariateRegister"),
  name = "covariates",
  modeldb = .packageData("modeldb")
) {
  checkmate::assertDirectoryExists(siteDir)
  checkmate::assertString(name, pattern = "^[a-z-]+$")
  stems <- .registerStems(reg)
  if (length(stems) == 0L) {
    stop("the register has no entries to write", call. = FALSE)
  }
  # A file per entry needs names that stay distinct on a file system that
  # ignores case.
  clash <- stems[duplicated(tolower(stems)) | duplicated(tolower(stems), fromLast = TRUE)]
  if (length(clash) > 0L) {
    stop("register entries differ only by case: ", paste(clash, collapse = ", "), call. = FALSE)
  }
  hasArticle <- !is.na(modeldb$vignette)
  articles <- stats::setNames(modeldb$vignette[hasArticle], modeldb$name[hasArticle])
  outDir <- file.path(siteDir, "register", name)
  dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
  unlink(list.files(outDir, pattern = "[.]json$", full.names = TRUE))
  for (stem in stems) {
    .searchJsonWrite(
      .searchJson(.registerDetail(reg$entries[[stem]], articles)),
      file.path(outDir, paste0(stem, ".json"))
    )
  }
  message("Register details: ", length(stems), " entries written to ", outDir)
  invisible(file.path(outDir, paste0(stems, ".json")))
}
