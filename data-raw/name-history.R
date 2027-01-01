# The record of every name the library has changed, and its copy in the registers.
#
#   Rscript data-raw/name-history.R --record <step> <map.tsv>
#   Rscript data-raw/name-history.R --former-names [--check]
#
# Run from the package root.
#
# data-raw/name-history/renames.tsv has one row per renamed name per model:
# `step`, `commit`, `model`, `kind`, `from`, `to`, `reason`. `step` is a row of
# steps.tsv, which states the rule the step applied. `commit` is filled for the
# steps that were imported after the fact; where it is empty the commit is the
# one that added the row.
#
# `--record` appends the renames of a map that data-raw/rename-names.R has just
# applied and that are not committed yet. `<map.tsv>` has the columns `model`,
# `from`, `to` and optionally `reason`; a `model` of `*` stands for every model
# whose file differs from HEAD. A row is recorded only when the working tree
# shows it: the model file at HEAD holds `from`, and the file now holds `to`
# and fewer of `from`. `kind` is read from the file at HEAD.
#
# `--former-names` writes, into each register entry that a renamed parameter,
# state or output now belongs to, a `former_names` list of the names that were
# renamed to it: `name` (the old spelling), `now` (the spelling in use),
# `models` (how many models were renamed) and `step`. A name that a later step
# renamed again is listed under the spelling in use, so an entry shows every
# earlier spelling of its names. The lists are generated; edit renames.tsv, not
# the entries. `--check` writes nothing and fails when an entry's list differs
# from the ledger.

source("data-raw/name-tools.R", local = TRUE)

historyDir <- "data-raw/name-history"

# The register a kind of name is recorded in; other kinds have no entry to hold
# a former name.
registerOfKind <- c(parameter = "parameters", state = "compartments", output = "compartments")

readTsv <- function(path) {
  utils::read.delim(
    path,
    sep = "\t",
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    colClasses = "character",
    na.strings = character()
  )
}

tokenCount <- function(text, name) {
  sum(gregexpr(tokenRegex(name), text, perl = TRUE)[[1]] > 0L)
}

# What `name` is in a model file: the block that binds it decides.
kindOf <- function(text, name) {
  quoted <- gsub(".", "[.]", name, fixed = TRUE)
  if (grepl(paste0("d/dt\\(\\s*", quoted, "\\s*\\)"), text, perl = TRUE)) {
    return("state")
  }
  if (grepl(paste0("(?m)^\\s*", quoted, "\\s*~"), text, perl = TRUE)) {
    if (grepl("^(eta|iov|kappa|bsv|bov)", name)) {
      return("random effect")
    }
    return("output")
  }
  modelStart <- regexpr("\\bmodel\\(\\{", text, perl = TRUE)
  head <- if (modelStart > 0L) substring(text, 1L, modelStart - 1L) else text
  iniStart <- regexpr("\\bini\\(\\{", head, perl = TRUE)
  if (iniStart > 0L && grepl(paste0("(?m)^\\s*", quoted, "\\s*(<-|=)"), substring(head, iniStart), perl = TRUE)) {
    return("parameter")
  }
  if (grepl(paste0("(?m)^\\s*", quoted, "\\s*=\\s*list\\("), head, perl = TRUE)) {
    return("covariate")
  }
  "model variable"
}

# The text of a model file at HEAD, or NA when HEAD has no such file. `path`
# is the file as modelFiles() names it under `root`.
headText <- function(path, root = ".") {
  inRoot <- substring(path, nchar(root) + 2L)
  out <- suppressWarnings(system2(
    "git",
    c("-C", shQuote(root), "show", shQuote(paste0("HEAD:./", inRoot))),
    stdout = TRUE,
    stderr = FALSE
  ))
  if (!is.null(attr(out, "status"))) {
    return(NA_character_)
  }
  paste(out, collapse = "\n")
}

# The rows of a rename map with each `*` row repeated for every model in
# `models` that has no row of its own for that name.
expandEveryModel <- function(map, models) {
  every <- map[map$model == "*", , drop = FALSE]
  named <- map[map$model != "*", , drop = FALSE]
  for (m in models) {
    part <- every[!every$from %in% named$from[named$model == m], , drop = FALSE]
    if (nrow(part)) {
      part$model <- m
      named <- rbind(named, part)
    }
  }
  named
}

recordRenames <- function(step, mapPath, root = ".") {
  root <- sub("/+$", "", root)
  steps <- readTsv(file.path(root, historyDir, "steps.tsv"))
  if (!step %in% steps$step) {
    stop("`", step, "` is not a step of ", historyDir, "/steps.tsv; add its row first.", call. = FALSE)
  }
  map <- readTsv(mapPath)
  if (!all(c("model", "from", "to") %in% names(map))) {
    stop(mapPath, " needs the columns `model`, `from` and `to`.", call. = FALSE)
  }
  if (is.null(map$reason)) {
    map$reason <- ""
  }
  paths <- modelFiles(file.path(root, "inst", "modeldb"))
  if (any(map$model == "*")) {
    map <- expandEveryModel(map, intersect(changedModels(root), names(paths)))
  }
  rows <- list()
  skipped <- character()
  for (model in unique(map$model)) {
    if (!model %in% names(paths)) {
      skipped <- c(skipped, paste0(model, ": no such model"))
      next
    }
    path <- paths[[model]]
    before <- headText(path, root)
    if (is.na(before)) {
      skipped <- c(skipped, paste0(model, ": no file at HEAD"))
      next
    }
    after <- paste(readLines(path, warn = FALSE), collapse = "\n")
    part <- map[map$model == model, , drop = FALSE]
    for (i in seq_len(nrow(part))) {
      from <- part$from[[i]]
      to <- part$to[[i]]
      applied <- tokenCount(before, from) > tokenCount(after, from) && tokenCount(after, to) > tokenCount(before, to)
      if (!applied) {
        skipped <- c(skipped, paste0(model, ": ", from, " -> ", to))
        next
      }
      rows[[length(rows) + 1L]] <- data.frame(
        step = step,
        commit = "",
        model = model,
        kind = kindOf(before, from),
        from = from,
        to = to,
        reason = gsub("[\t\r\n]+", " ", part$reason[[i]]),
        stringsAsFactors = FALSE
      )
    }
  }
  ledgerPath <- file.path(root, historyDir, "renames.tsv")
  ledger <- readTsv(ledgerPath)
  new <- do.call(rbind, rows)
  if (!is.null(new)) {
    done <- paste(ledger$step, ledger$model, ledger$from, ledger$to)
    new <- new[!paste(new$step, new$model, new$from, new$to) %in% done, , drop = FALSE]
    utils::write.table(rbind(ledger, new), ledgerPath, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  }
  message(NROW(new), " rename(s) recorded for step `", step, "`; ", length(skipped), " not applied and not recorded")
  if (length(skipped)) {
    message(paste0("  ", utils::head(skipped, 40L), collapse = "\n"))
  }
  invisible(new)
}

# The entry files of a register; a file whose name starts with `_` is its
# schema or its policies.
entryFiles <- function(register, root = ".") {
  files <- list.files(file.path(root, "data-raw/registers", register), pattern = "[.]yaml$", full.names = TRUE)
  sort(files[!startsWith(basename(files), "_")], method = "radix")
}

# Entry files of a register, with the names each registers and whether those
# names are stems (they also cover `<name>_<qualifier>` and the transformed
# forms) or exact spellings.
registerEntries <- function(register, root = ".") {
  files <- entryFiles(register, root)
  stemTypes <- c("log-transformed-pk", "bare-pk", "paper-named-param")
  exact <- character()
  stems <- character()
  for (f in files) {
    entry <- yaml::read_yaml(f)
    nms <- as.character(entry[["names"]])
    exact[nms] <- f
    if (identical(register, "parameters") && isTRUE(entry$type %in% stemTypes)) {
      stems[nms] <- f
    }
  }
  list(exact = exact, stems = stems)
}

# The entry file that registers `name`: the one that lists it, else the one
# whose stem is its longest leading run of tokens. NA when the name is declared
# by its model and has no entry.
ownerOf <- function(name, entries) {
  candidates <- unique(c(name, bareName(name)[["bare"]]))
  for (cand in candidates) {
    if (cand %in% names(entries$exact)) {
      return(entries$exact[[cand]])
    }
  }
  for (cand in candidates) {
    toks <- strsplit(cand, "_", fixed = TRUE)[[1]]
    for (k in rev(seq_along(toks))) {
      stem <- paste(toks[seq_len(k)], collapse = "_")
      if (stem %in% names(entries$stems)) {
        return(entries$stems[[stem]])
      }
    }
  }
  NA_character_
}

# A name as a YAML scalar that reads back as that string: `n`, `yes` and `1e3`
# are a logical and a number unless quoted.
yamlName <- function(name) {
  if (identical(yaml::yaml.load(name), name)) name else paste0("\"", name, "\"")
}

formerNameLines <- function(rows) {
  out <- "former_names:"
  for (i in seq_len(nrow(rows))) {
    out <- c(
      out,
      paste0("- name: ", yamlName(rows$from[[i]])),
      paste0("  now: ", yamlName(rows$to[[i]])),
      paste0("  models: ", rows$models[[i]]),
      paste0("  step: ", rows$step[[i]])
    )
  }
  out
}

# The lines of an entry file with its `former_names` block replaced by `block`
# (dropped when `block` is empty). The block goes before `gloss:`, which closes
# every entry that has one, else at the end.
withFormerNames <- function(lines, block) {
  start <- which(lines == "former_names:")
  if (length(start)) {
    topLevel <- which(grepl("^[A-Za-z_]+:", lines))
    end <- c(topLevel[topLevel > start[[1L]]], length(lines) + 1L)[[1L]] - 1L
    lines <- lines[-seq.int(start[[1L]], end)]
  }
  if (!length(block)) {
    return(lines)
  }
  at <- which(grepl("^gloss:", lines))
  if (length(at)) {
    return(append(lines, block, after = at[[1L]] - 1L))
  }
  c(lines, block)
}

# The spelling each ledger row's name has now: its `to`, followed through the
# renames that later steps made to the same name in the same model.
currentNames <- function(ledger, stepOrder) {
  stepIndex <- match(ledger$step, stepOrder)
  if (anyNA(stepIndex)) {
    stop(
      "the ledger names step(s) that steps.tsv does not list: ",
      paste(unique(ledger$step[is.na(stepIndex)]), collapse = ", "),
      call. = FALSE
    )
  }
  key <- paste(ledger$model, ledger$from, sep = "\r")
  rowsOfKey <- split(seq_len(nrow(ledger)), key)
  now <- ledger$to
  at <- stepIndex
  # A name is renamed at most once per step, so a chain is no longer than the
  # number of steps.
  for (hop in seq_along(stepOrder)) {
    moved <- FALSE
    candidates <- rowsOfKey[paste(ledger$model, now, sep = "\r")]
    for (i in which(!vapply(candidates, is.null, logical(1)))) {
      later <- candidates[[i]][stepIndex[candidates[[i]]] > at[[i]]]
      if (length(later)) {
        nextRow <- later[[which.min(stepIndex[later])]]
        now[[i]] <- ledger$to[[nextRow]]
        at[[i]] <- stepIndex[[nextRow]]
        moved <- TRUE
      }
    }
    if (!moved) {
      break
    }
  }
  now
}

formerNames <- function(write = TRUE, root = ".") {
  ledger <- readTsv(file.path(root, historyDir, "renames.tsv"))
  stepOrder <- readTsv(file.path(root, historyDir, "steps.tsv"))$step
  ledger$to <- currentNames(ledger, stepOrder)
  # A name renamed away and later back is in use again, not a former name.
  ledger <- ledger[ledger$from != ledger$to, , drop = FALSE]
  ledger <- ledger[ledger$kind %in% names(registerOfKind), , drop = FALSE]
  ledger$register <- unname(registerOfKind[ledger$kind])
  blocks <- list()
  for (register in unique(registerOfKind)) {
    entries <- registerEntries(register, root)
    part <- ledger[ledger$register == register, , drop = FALSE]
    part$owner <- vapply(part$to, ownerOf, character(1), entries = entries)
    part <- part[!is.na(part$owner), , drop = FALSE]
    if (!nrow(part)) {
      next
    }
    counts <- stats::aggregate(model ~ owner + from + to + step, data = part, FUN = function(m) length(unique(m)))
    names(counts)[names(counts) == "model"] <- "models"
    # Radix order, so the lists do not depend on the locale they were written in.
    counts <- counts[
      order(counts$owner, match(counts$step, stepOrder), counts$from, counts$to, method = "radix"),
      ,
      drop = FALSE
    ]
    for (owner in unique(counts$owner)) {
      blocks[[owner]] <- formerNameLines(counts[counts$owner == owner, , drop = FALSE])
    }
  }
  allFiles <- unlist(lapply(unique(registerOfKind), entryFiles, root = root))
  changed <- character()
  for (f in allFiles) {
    old <- readLines(f, warn = FALSE)
    new <- withFormerNames(old, blocks[[f]] %||% character())
    if (!identical(old, new)) {
      changed <- c(changed, f)
      if (write) {
        writeLines(new, f)
      }
    }
  }
  message(
    length(blocks),
    " entry file(s) carry former names; ",
    length(changed),
    if (write) " rewritten" else " out of date"
  )
  invisible(changed)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 3L && identical(args[[1L]], "--record")) {
    recordRenames(args[[2L]], args[[3L]])
  } else if (length(args) >= 1L && identical(args[[1L]], "--former-names")) {
    changed <- formerNames(write = !"--check" %in% args)
    if ("--check" %in% args && length(changed)) {
      quit(status = 1L)
    }
  } else {
    stop("usage: name-history.R --record <step> <map.tsv> | --former-names [--check]", call. = FALSE)
  }
}
