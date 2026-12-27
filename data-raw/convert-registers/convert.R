# Driver: markdown registers -> data-raw/registers/<register>/<name>.yaml
#
# Run from the package root:  Rscript data-raw/convert-registers/convert.R
#
# Five output registers, not three. `Type` in the markdown is doing two
# different jobs: in covariates it is a property of the thing (binary,
# continuous), but in compartment-names.md it says WHICH REGISTER the entry
# belongs to -- and 11 tokens are registered once as a compartment and again as
# a metabolite suffix, which one file per name cannot express. Splitting on
# that axis resolves every collision and lets the field go, because the
# directory already says it.

source("data-raw/convert-registers/parse-markdown.R")
source("data-raw/convert-registers/to-yaml.R")

`%||%` <- function(a, b) if (is.null(a)) b else a

PROSE <- c("role", "description", "notes", "reference_category", "units", "scale", "short_name_kept", "titre")

# source markdown -> the register a given Type routes to. The split type stops
# being a field, because the directory carries it.
ROUTING <- list(
  parameters = list(split = "stratum-level", to = "stratum-levels", keepType = TRUE),
  compartments = list(split = "metabolite-suffix", to = "metabolite-suffixes", keepType = FALSE),
  covariates = list(split = NA_character_, to = NA_character_, keepType = TRUE)
)

classifyHeading <- function(h, ident) {
  toks <- trimws(strsplit(h, ",")[[1]])
  if (any(grepl(ident, toks))) {
    return("canonical")
  }
  bare <- gsub("`", "", toks)
  if (all(grepl(ident, bare)) && !grepl("[<>]|\\.\\.\\.", h)) {
    return("backticked")
  }
  if (grepl("[<>]", h)) {
    return("pattern")
  }
  if (grepl("\\.\\.\\.", h)) {
    return("enumeration")
  }
  "policy"
}

mergeProse <- function(vals, field, name, report) {
  vals <- unique(vals)
  if (length(vals) == 1L) {
    return(list(value = vals, report = report))
  }
  ord <- vals[order(nchar(vals), decreasing = TRUE)]
  superset <- all(vapply(ord[-1], function(v) grepl(v, ord[[1]], fixed = TRUE), logical(1)))
  out <- if (superset) ord[[1]] else paste(vals, collapse = " ")
  report[[length(report) + 1L]] <- list(
    name = name,
    field = field,
    resolution = if (superset) "kept the superset" else "joined, texts differ",
    values = vals
  )
  list(value = out, report = report)
}

buildEntries <- function(rg, refDir = "inst/references") {
  spec <- REGISTERS[[rg]]
  route <- ROUTING[[rg]]
  parsed <- mdParseRegister(file.path(refDir, spec$md))
  out <- list()
  report <- list()
  for (e in parsed$entries) {
    kind <- classifyHeading(e$headingBare, spec$ident)
    y <- entryToYaml(e, spec)
    gloss <- y$.gloss
    section <- y$.section
    orphans <- y$.orphanBullets
    unmapped <- y$.unmappedFields
    y <- y[!startsWith(names(y), ".")]

    if (kind %in% c("canonical", "backticked")) {
      nms <- if (kind == "backticked") {
        gsub("`", "", trimws(strsplit(e$headingBare, ",")[[1]]))
      } else {
        as.character(y$names)
      }
      y$names <- as.list(nms)
    } else {
      y$names <- NULL
      y$kind <- kind
      y$pattern <- trimws(gsub("`", "", e$headingBare))
    }
    label <- (y$names %||% list(y$pattern))[[1]]

    if (length(orphans)) {
      extra <- parseAliases(list(text = "none", children = as.list(orphans)), spec$ident)
      y$source_aliases <- c(y$source_aliases, extra)
      report[[length(report) + 1L]] <- list(
        name = label,
        field = "source_aliases",
        resolution = sprintf("reattached %d stranded alias bullet(s)", length(extra)),
        values = unlist(orphans)
      )
    }
    for (fld in intersect(names(y), PROSE)) {
      if (length(y[[fld]]) > 1L) {
        m <- mergeProse(y[[fld]], fld, label, report)
        y[[fld]] <- m$value
        report <- m$report
      }
    }
    if (length(unmapped)) {
      report[[length(report) + 1L]] <- list(
        name = label,
        field = "unmapped",
        resolution = "field label not in the register's map; folded into notes",
        values = paste0(names(unmapped), ": ", unlist(unmapped))
      )
      y$notes <- paste(c(y$notes, paste0("**", names(unmapped), ":** ", unlist(unmapped))), collapse = " ")
    }
    if (!is.na(gloss)) {
      y$gloss <- gloss
    }
    if (!is.na(section)) {
      y$section <- section
    }
    if (isTRUE(e$deprecated)) {
      y$deprecated <- TRUE
    }
    if (!is.null(y$titre)) {
      y$titre <- grepl("^yes\\b", tolower(y$titre))
    }

    # Scope is `general` or `specific` followed, in 55 entries, by a rationale
    # written as `(...)` or `-- ...`. The markdown reader demands an exact
    # match and silently dropped every one of them to NA. Splitting on a
    # trailing parenthetical is not enough either: a rationale often continues
    # past the closing bracket, and cutting at `(` loses that remainder. Take
    # the leading word as the scope and ALL of the rest as the qualifier.
    if (!is.null(y$scopeRaw)) {
      raw <- trimws(y$scopeRaw)
      m <- regmatches(raw, regexec("^(?i)(general|specific)\\b[.:]?\\s*(.*)$", raw, perl = TRUE))[[1]]
      if (length(m) == 3L) {
        y$scope <- tolower(m[[2]])
        qual <- trimws(m[[3]])
        qual <- sub("^\\((.*)\\)$", "\\1", qual)
        qual <- trimws(sub("^(--|\\()\\s*", "", qual))
        if (nzchar(qual)) y$scope_qualifier <- qual else y$scope_qualifier <- NULL
      } else {
        y$scope <- NULL
      }
      y$scopeRaw <- NULL
    }

    # `Reference category` is doing two jobs. For a binary or categorical
    # covariate it is the reference LEVEL, which is what the field means. For a
    # continuous or count one there is no category: 1,486 entries pad it with
    # the filler `n/a --` and then document the reference values papers used.
    # checkModelConventions() already states the rule for the model-side field
    # ("for a continuous covariate the reference is read from the equation, so
    # move the text into `notes`"), so the register follows it and the field
    # goes rather than being replaced by a second one.
    if (!is.null(y$reference_category) && !is.null(y$type) && y$type %in% c("continuous", "count")) {
      rv <- trimws(sub("^n/a[[:space:].]*(--)?[[:space:]]*", "", y$reference_category, ignore.case = TRUE))
      y$reference_category <- NULL
      if (nzchar(rv)) {
        y$notes <- trimws(paste(c(paste0("Reference: ", rv), y$notes), collapse = " "))
      }
    }

    target <- rg
    if (!is.na(route$split) && identical(y$type, route$split)) {
      target <- route$to
      y$type <- NULL
    } else if (!route$keepType) {
      y$type <- NULL
    }
    out[[length(out) + 1L]] <- list(target = target, y = y, line = e$line, kind = kind)
  }
  list(entries = out, report = report)
}

writeRegisters <- function(outRoot = "data-raw/registers") {
  built <- lapply(names(REGISTERS), buildEntries)
  names(built) <- names(REGISTERS)
  all <- do.call(c, lapply(built, function(b) b$entries))
  report <- do.call(c, lapply(built, function(b) b$report))
  targets <- unique(vapply(all, function(x) x$target, character(1)))
  summary <- list()
  for (tg in targets) {
    outDir <- file.path(outRoot, tg)
    dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
    for (f in list.files(outDir, pattern = "[.]yaml$", full.names = TRUE)) {
      if (!startsWith(basename(f), "_")) file.remove(f)
    }
    mine <- Filter(function(x) identical(x$target, tg), all)
    # A policy note states a rule ABOUT the register; it registers no spelling
    # and no shape. Markdown had nowhere to put it but a `###` heading, which
    # is why every reader had to special-case it. `_policies.yaml` is outside
    # the entry namespace, so the reader skips it by the same rule as the
    # schema and nothing needs a special case.
    pol <- Filter(function(x) identical(x$y$kind, "policy"), mine)
    mine <- Filter(function(x) !identical(x$y$kind, "policy"), mine)
    if (length(pol)) {
      yaml::write_yaml(
        lapply(pol, function(x) {
          y <- x$y
          y$kind <- NULL
          Filter(function(v) length(v) > 0L, y)
        }),
        file.path(outDir, "_policies.yaml")
      )
    }
    seen <- character()
    ord <- c(
      "names",
      "kind",
      "pattern",
      "type",
      "type_qualifier",
      "scope",
      "scope_qualifier",
      "units",
      "titre",
      "role",
      "description",
      "reference_category",
      "scale",
      "short_name_kept",
      "name_notes",
      "source_aliases",
      "example_models",
      "notes",
      "gloss",
      "section",
      "deprecated"
    )
    n <- 0L
    for (x in mine) {
      y <- x$y
      stem <- (y$names %||% list(gsub("[^A-Za-z0-9_]+", "_", y$pattern)))[[1]]
      if (stem %in% seen) {
        report[[length(report) + 1L]] <- list(
          name = stem,
          field = "file",
          resolution = sprintf("STILL COLLIDING in %s -- second copy skipped", tg),
          values = sprintf("markdown line %d", x$line)
        )
        next
      }
      seen <- c(seen, stem)
      y <- Filter(function(v) length(v) > 0L, y)
      y <- y[c(intersect(ord, names(y)), setdiff(names(y), ord))]
      yaml::write_yaml(y, file.path(outDir, paste0(stem, ".yaml")))
      n <- n + 1L
    }
    summary[[tg]] <- n
  }
  list(summary = summary, report = report, total = length(all))
}

res <- writeRegisters()
cat(sprintf("\n%d markdown entries -> %d yaml files\n", res$total, sum(unlist(res$summary))))
for (tg in names(res$summary)) {
  cat(sprintf("  %-22s %5d\n", tg, res$summary[[tg]]))
}
cat(sprintf("\nresolutions reported: %d\n", length(res$report)))
coll <- Filter(function(r) identical(r$field, "file"), res$report)
cat(sprintf("remaining name collisions: %d\n", length(coll)))
for (r in coll) {
  cat(sprintf("   %s: %s\n", r$name, r$resolution))
}
saveRDS(res, "data-raw/convert-registers/conversion-report.rds")
