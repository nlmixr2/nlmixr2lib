# A register is a directory of YAML files, one per entry, validated against a
# schema that lives in the directory. The package data built from it is what the
# package uses; the YAML is the authoring format and does not ship.
#
# One reader for every register, because the four hand-written Markdown readers
# this replaces had drifted apart on the one field they shared.

# Files beginning `_` are the directory's own metadata, never entries. A
# category rule rather than a reserved name: entry files are named for
# identifiers, so `_` cannot collide with one.
.yamlDbEntryFiles <- function(dir) {
  files <- list.files(dir, pattern = "[.]ya?ml$", full.names = TRUE)
  files[!startsWith(basename(files), "_")]
}

# Entry files in the order `_order.yaml` gives, when a register has one.
#
# Order is not cosmetic. An alias claimed by two canonicals belongs to
# whichever entry is read LAST, so the reading order decides the owner of every
# contested spelling. While inst/references/*.md is still the authored form the
# converter records its document order and this reads it back, so the compiled
# register answers exactly as the markdown did; plain file order would hand
# `ADA` to CONC_ADA_NGML rather than ADA_POS. Entries the order file does not
# name follow the ones it does, in file order. Retires with the markdown.
.yamlDbOrderedEntryFiles <- function(dir) {
  files <- .yamlDbEntryFiles(dir)
  orderPath <- file.path(dir, "_order.yaml")
  if (!file.exists(orderPath)) {
    return(files)
  }
  wanted <- as.character(unlist(yaml::read_yaml(orderPath), use.names = FALSE))
  stems <- tools::file_path_sans_ext(basename(files))
  idx <- match(wanted, stems)
  idx <- idx[!is.na(idx)]
  c(files[idx], files[setdiff(seq_along(files), idx)])
}

.yamlDbRequireYaml <- function() {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop(
      "Reading a YAML register needs the 'yaml' package. It is in Suggests ",
      "because registers are read when the package data is built, not when the ",
      "package is used.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

# The schema, with any `extends:` resolved. Fields merge shallowly, the
# register's own definition winning, so a register may narrow a common field
# (adding `choices`) but the common file still supplies the rest.
.yamlDbSchema <- function(dir) {
  .yamlDbRequireYaml()
  path <- file.path(dir, "_schema.yaml")
  if (!file.exists(path)) {
    stop(
      "No _schema.yaml in ",
      dir,
      ": a register validates against a schema ",
      "that lives beside its entries.",
      call. = FALSE
    )
  }
  schema <- yaml::read_yaml(path)
  if (!is.null(schema$extends)) {
    base <- yaml::read_yaml(normalizePath(file.path(dir, schema$extends), mustWork = TRUE))
    for (nm in names(base$fields)) {
      schema$fields[[nm]] <- utils::modifyList(base$fields[[nm]], schema$fields[[nm]] %||% list())
    }
  }
  checkmate::assert_character(schema$required, min.len = 1L, .var.name = paste0(path, ": required"))
  checkmate::assert_character(schema$permitted, min.len = 1L, .var.name = paste0(path, ": permitted"))
  checkmate::assert_string(schema$data_object, .var.name = paste0(path, ": data_object"))
  if (!all(schema$required %in% schema$permitted)) {
    stop(
      path,
      ": every required field must also be permitted; missing: ",
      paste(setdiff(schema$required, schema$permitted), collapse = ", "),
      call. = FALSE
    )
  }
  schema
}

# One field of one entry, against its schema definition.
.yamlDbCheckField <- function(value, def, where) {
  if (is.null(def)) {
    return(invisible(NULL))
  }
  if (identical(def$type, "character")) {
    checkmate::assert_character(
      unlist(value, use.names = FALSE),
      any.missing = FALSE,
      min.len = def$min_len %||% 0L,
      len = def$len,
      pattern = def$pattern,
      .var.name = where
    )
    if (!is.null(def$choices)) {
      checkmate::assert_subset(
        unlist(value, use.names = FALSE),
        def$choices,
        .var.name = where
      )
    }
  } else if (identical(def$type, "list")) {
    checkmate::assert_list(value, .var.name = where)
  } else if (identical(def$type, "logical")) {
    checkmate::assert_logical(
      unlist(value, use.names = FALSE),
      any.missing = FALSE,
      len = def$len,
      .var.name = where
    )
  }
  invisible(NULL)
}

# `when:` / `then_absent:` -- the conditional the covariate register needs, where a
# continuous or count covariate must not carry a reference_category.
.yamlDbCheckRules <- function(entry, schema, where) {
  for (rule in schema$rules %||% list()) {
    cond <- rule$when
    matched <- length(cond) > 0L &&
      all(vapply(
        names(cond),
        function(k) any(as.character(entry[[k]]) %in% as.character(cond[[k]])),
        logical(1)
      ))
    if (!matched) {
      next
    }
    present <- intersect(rule$then_absent %||% character(), names(entry))
    if (length(present)) {
      stop(
        where,
        ": field(s) ",
        paste(sprintf("`%s`", present), collapse = ", "),
        " must be absent when ",
        paste(
          sprintf("%s is %s", names(cond), vapply(cond, function(v) paste(v, collapse = "/"), character(1))),
          collapse = " and "
        ),
        ".",
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

.yamlDbCheckEntry <- function(entry, schema, path) {
  where <- basename(path)
  checkmate::assert_list(entry, names = "unique", .var.name = where)
  checkmate::assert_names(
    names(entry),
    subset.of = schema$permitted,
    must.include = schema$required,
    .var.name = paste0(where, ": fields")
  )
  if (is.null(entry[["names"]]) && is.null(entry[["pattern"]])) {
    stop(
      where,
      ": an entry registers spellings with `names`, a shape with `pattern`, or ",
      "both; this one registers nothing.",
      call. = FALSE
    )
  }
  for (nm in names(entry)) {
    .yamlDbCheckField(entry[[nm]], schema$fields[[nm]], paste0(where, ": ", nm))
  }
  if (!is.null(entry$name_notes)) {
    extra <- setdiff(names(entry$name_notes), as.character(entry$names))
    if (length(extra)) {
      stop(where, ": name_notes has entries that are not in `names`: ", paste(extra, collapse = ", "), call. = FALSE)
    }
  }
  .yamlDbCheckRules(entry, schema, where)
  invisible(entry)
}

#' Build a register's package data from a directory of YAML entries
#'
#' Reads every entry file in `dir`, validates each against the `_schema.yaml`
#' beside them, and returns the register as a list keyed by canonical name. One
#' entry may declare several names; each maps to the same entry.
#'
#' @param dir Directory holding the entry files and `_schema.yaml`.
#' @param write When `TRUE`, also save the object to `data/<data_object>.rda`.
#' @param packageDirectory Package root, used when `write` is `TRUE`.
#' @return A list with `entries` (keyed by name), `patterns` (the placeholder
#'   shapes each entry registers, keyed by file stem), `order` (file order) and
#'   `schema`.
#' @keywords internal
#' @noRd
buildYamlDb <- function(dir, write = FALSE, packageDirectory = ".") {
  .yamlDbRequireYaml()
  checkmate::assert_directory_exists(dir)
  schema <- .yamlDbSchema(dir)
  files <- .yamlDbOrderedEntryFiles(dir)
  entries <- list()
  patterns <- list()
  order <- character()
  for (path in files) {
    entry <- yaml::read_yaml(path)
    .yamlDbCheckEntry(entry, schema, path)
    stem <- tools::file_path_sans_ext(basename(path))
    if (!is.null(entry[["pattern"]])) {
      patterns[[stem]] <- as.character(entry[["pattern"]])
    }
    if (is.null(entry[["names"]])) {
      next
    }
    nms <- as.character(entry[["names"]])
    if (!identical(stem, nms[[1L]])) {
      stop(
        basename(path),
        ": the file is named for `",
        stem,
        "` but its first name is `",
        nms[[1L]],
        "`; an entry file is named for its first name.",
        call. = FALSE
      )
    }
    dup <- intersect(nms, names(entries))
    if (length(dup)) {
      stop(basename(path), ": name(s) already registered by another file: ", paste(dup, collapse = ", "), call. = FALSE)
    }
    for (nm in nms) {
      entries[[nm]] <- entry
    }
    order <- c(order, nms)
  }
  out <- list(entries = entries, patterns = patterns, order = order, schema = schema)
  if (write) {
    objName <- schema$data_object
    assign(objName, out)
    save(
      list = objName,
      file = file.path(packageDirectory, "data", paste0(objName, ".rda")),
      compress = "bzip2",
      version = 2
    )
  }
  out
}
