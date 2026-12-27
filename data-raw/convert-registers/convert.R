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

# The `## Case convention` section of covariate-columns.md lists the canonicals
# exempt from the ALL-CAPS rule, and checkNamingRegisters() reads that prose to
# decide whether a lower-case canonical is an error. A list of names kept in a
# prose section is data in the wrong place: it belongs on the entry it exempts,
# which is also the only form that survives the markdown being deleted.
caseExemptNames <- function(preamble) {
  start <- grep("^## Case convention[[:space:]]*$", preamble)
  if (!length(start)) {
    return(character())
  }
  rest <- preamble[(start[[1]] + 1L):length(preamble)]
  stop_at <- grep("^## ", rest)
  if (length(stop_at)) {
    rest <- rest[seq_len(stop_at[[1]] - 1L)]
  }
  toks <- regmatches(rest, gregexpr("`[^`]+`", rest))
  toks <- gsub("`", "", unlist(toks, use.names = FALSE))
  unique(toks[grepl("^[A-Za-z_][A-Za-z0-9_]*$", toks)])
}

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
  exempt <- caseExemptNames(parsed$preamble)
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

    # A heading's placeholder tokens are a shape the register reserves, and two
    # canonical headings carry both (`lkdeg_<organ>, kdeg_blood`). Dropping the
    # shape because the entry also names a spelling loses a registration.
    toks <- trimws(gsub("`", "", strsplit(e$headingBare, ",")[[1]]))
    shapes <- toks[grepl("<[A-Za-z]+>", toks)]
    if (kind %in% c("canonical", "backticked")) {
      nms <- if (kind == "backticked") {
        gsub("`", "", trimws(strsplit(e$headingBare, ",")[[1]]))
      } else {
        as.character(y$names)
      }
      y$names <- as.list(nms)
      if (length(shapes)) y$pattern <- as.list(shapes)
    } else {
      y$names <- NULL
      y$kind <- kind
      y$pattern <- as.list(if (length(shapes)) shapes else trimws(gsub("`", "", e$headingBare)))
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

    if (length(intersect(as.character(y$names), exempt))) {
      y$case_exempt <- TRUE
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
  list(entries = out, report = report, preamble = parsed$preamble)
}

# Every entry, grouped by the register it belongs to, without writing
# anything. Separated from writeRegisters() so a test can convert the markdown
# in memory and compare against the committed YAML: while branches are still in
# flight the markdown is the authored form, so committed YAML that is behind it
# would be silently ignored by the readers.
ENTRY_ORDER <- c(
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

collectRegisters <- function(refDir = "inst/references") {
  built <- lapply(names(REGISTERS), buildEntries, refDir = refDir)
  names(built) <- names(REGISTERS)
  all <- do.call(c, lapply(built, function(b) b$entries))
  report <- do.call(c, lapply(built, function(b) b$report))
  byTarget <- list()
  policies <- list()
  preambles <- lapply(built, function(b) b$preamble)
  for (tg in unique(vapply(all, function(x) x$target, character(1)))) {
    mine <- Filter(function(x) identical(x$target, tg), all)
    pol <- Filter(function(x) identical(x$y$kind, "policy"), mine)
    mine <- Filter(function(x) !identical(x$y$kind, "policy"), mine)
    if (length(pol)) {
      policies[[tg]] <- lapply(pol, function(x) {
        y <- x$y
        y$kind <- NULL
        Filter(function(v) length(v) > 0L, y)
      })
    }
    seen <- character()
    out <- list()
    for (x in mine) {
      y <- x$y
      stem <- if (!is.null(y$names)) {
        as.character(y$names)[[1]]
      } else {
        gsub("^_+|_+$", "", gsub("[^A-Za-z0-9_]+", "_", as.character(y$pattern)[[1]]))
      }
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
      out[[stem]] <- y[c(intersect(ENTRY_ORDER, names(y)), setdiff(names(y), ENTRY_ORDER))]
    }
    byTarget[[tg]] <- out
  }
  list(
    byTarget = byTarget,
    policies = policies,
    report = report,
    preambles = preambles,
    total = length(all)
  )
}

writeRegisters <- function(outRoot = "data-raw/registers", refDir = "inst/references") {
  res <- collectRegisters(refDir)
  summary <- list()
  for (tg in names(res$byTarget)) {
    outDir <- file.path(outRoot, tg)
    dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
    for (f in list.files(outDir, pattern = "[.]yaml$", full.names = TRUE)) {
      if (!startsWith(basename(f), "_")) file.remove(f)
    }
    for (stem in names(res$byTarget[[tg]])) {
      yaml::write_yaml(res$byTarget[[tg]][[stem]], file.path(outDir, paste0(stem, ".yaml")))
    }
    if (!is.null(res$policies[[tg]])) {
      yaml::write_yaml(res$policies[[tg]], file.path(outDir, "_policies.yaml"))
    }
    # Transitional. An alias claimed by two canonicals belongs to whichever the
    # register writes LAST, so the order entries are read in decides who owns
    # 216 contested spellings. The markdown is still the authored form, so the
    # conversion must not change that answer: alphabetical file order would
    # hand `ADA` to CONC_ADA_NGML rather than ADA_POS. One file per register,
    # so the churn of a markdown edit does not touch 6,741 entry files.
    # Retires with inst/references/*.md, along with the ordering it preserves.
    yaml::write_yaml(as.list(names(res$byTarget[[tg]])), file.path(outDir, "_order.yaml"))
    # The register's own prose -- how to use it, the scope and case rules --
    # kept verbatim so the conversion loses nothing and the listing vignette
    # can still show it once the markdown is gone.
    src <- if (tg %in% names(res$preambles)) {
      tg
    } else {
      names(REGISTERS)[
        vapply(names(REGISTERS), function(r) identical(ROUTING[[r]]$to, tg), logical(1))
      ]
    }
    if (length(src) == 1L && !is.null(res$preambles[[src]])) {
      writeLines(res$preambles[[src]], file.path(outDir, "_preamble.md"), useBytes = TRUE)
    }
    summary[[tg]] <- length(res$byTarget[[tg]])
  }
  list(summary = summary, report = res$report, total = res$total)
}

if (sys.nframe() == 0L) {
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
}
