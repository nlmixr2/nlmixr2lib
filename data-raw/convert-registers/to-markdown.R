# YAML registers -> markdown, so the conversion can be checked by re-reading
# the regenerated file with the package's own markdown parsers. The markdown is
# an output of the proof, not an artefact the package keeps.

`%||%` <- function(a, b) if (is.null(a)) b else a

# `type` is implied by the directory for the registers that were split out of a
# shared markdown file, so emitting their markdown has to put it back.
IMPLIED_TYPE <- c(
  compartments = "compartment",
  `metabolite-suffixes` = "metabolite-suffix",
  `stratum-levels` = "stratum-level"
)

emitEntry <- function(e, register, labels) {
  out <- character()
  heading <- paste(as.character(e[["names"]] %||% e[["pattern"]]), collapse = ", ")
  if (!is.null(e[["gloss"]])) {
    heading <- sprintf("%s (**%s**)", heading, e[["gloss"]])
  }
  out <- c(out, paste0("### ", heading))

  ty <- e[["type"]] %||% unname(IMPLIED_TYPE[register])
  if (!is.na(ty) && !is.null(ty)) {
    out <- c(
      out,
      sprintf(
        "- **Type:** %s",
        if (!is.null(e[["type_qualifier"]])) {
          sprintf("%s (%s)", ty, e[["type_qualifier"]])
        } else {
          ty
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
  if (length(e[["name_notes"]])) {
    out <- c(out, "- **Names:**")
    for (nm in names(e[["name_notes"]])) {
      out <- c(out, sprintf("  - `%s` -- %s", nm, e[["name_notes"]][[nm]]))
    }
  }
  al <- e[["source_aliases"]] %||% list()
  hdr <- Filter(function(a) identical(a$from, "header"), al)
  bul <- Filter(function(a) !identical(a$from, "header"), al)
  if (length(hdr)) {
    out <- c(out, paste0("- **Source aliases:** ", hdr[[1L]]$note))
  } else if (length(bul)) {
    out <- c(out, "- **Source aliases:**")
  }
  for (a in bul) {
    out <- c(out, paste0("  - ", a$note))
  }
  if (length(e[["example_models"]])) {
    out <- c(
      out,
      paste0(
        "- **Example models:** ",
        paste(sprintf("`%s`", as.character(e[["example_models"]])), collapse = ", ")
      )
    )
  }
  if (!is.null(e[["notes"]])) {
    out <- c(out, paste0("- **Notes:** ", e[["notes"]]))
  }
  c(out, "")
}

emitRegister <- function(dirs, path, title, labels) {
  entries <- list()
  for (d in dirs) {
    files <- list.files(file.path("data-raw/registers", d), pattern = "[.]yaml$", full.names = TRUE)
    files <- files[!startsWith(basename(files), "_")]
    for (f in files) {
      y <- yaml::read_yaml(f)
      entries[[length(entries) + 1L]] <- list(e = y, register = d)
    }
  }
  secs <- vapply(entries, function(x) x$e[["section"]] %||% "Unsectioned", character(1))
  out <- c(paste0("# ", title), "")
  for (s in unique(secs)) {
    out <- c(out, paste0("## ", s), "")
    for (x in entries[secs == s]) {
      out <- c(out, emitEntry(x$e, x$register, labels))
    }
  }
  writeLines(out, path, useBytes = TRUE)
  length(entries)
}

TYPED_LABELS <- c(role = "Role", scale = "Scale", short_name_kept = "Short name kept")
COV_LABELS <- c(
  description = "Description",
  units = "Units",
  scope = "Scope",
  reference_category = "Reference category",
  titre = "Titre"
)
