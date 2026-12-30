# Declare the unregistered parameters of model files as paper-specific, and
# drop names nobody uses any more from the grandfathered list.
#
#   Rscript data-raw/declare-names.R [--check] <model> [<model> ...]
#   Rscript data-raw/declare-names.R [--check] [--prune] --changed
#   Rscript data-raw/declare-names.R [--check] --compartments <pairs.tsv>
#   Rscript data-raw/declare-names.R [--check] --retire
#
# Run from the package root after data-raw/rename-names.R. `--changed` takes
# the model files that differ from HEAD. `--check` reports and writes nothing.
# `--prune` also removes from a declaration the names the register holds.
#
# A renamed parameter keeps its meaning but not its standing: the old spelling
# may have been on inst/references/unregistered-parameter-names.txt, which
# admits only names that shipped before the registration rule, and the new one
# is on no list. A name that one paper uses belongs in that model's
# `paper_specific_parameters`, so this adds it there. A name that reads as a
# registered concept spelled differently cannot be declared away; those are
# reported and stop the run, because the name itself has to change.
#
# `--compartments` takes a tab-separated file with columns `model` and `name`
# and adds each name to that model's `paper_specific_compartments`: the states
# and outputs one paper alone uses, which have no register entry.
#
# `--retire` moves names off the grandfathered list into the models: a listed
# name that one paper alone uses, and that is neither a registered name spelled
# differently nor an abbreviated place, is declared in each model that uses it
# and leaves the list. What stays on the list is what still has to be renamed
# or registered.

modelFile <- function(model, root = ".") {
  hit <- list.files(
    file.path(root, "inst", "modeldb"),
    pattern = paste0("^", model, "[.]R$"),
    recursive = TRUE,
    full.names = TRUE
  )
  if (length(hit) != 1L) {
    stop("expected one file for model ", model, ", found ", length(hit))
  }
  hit
}

# Top-level statements of the model function's body.
bodyStatements <- function(exprs) {
  for (e in as.list(exprs)) {
    fn <- if (is.call(e) && length(e) == 3L) e[[3L]]
    if (is.call(fn) && identical(fn[[1L]], as.name("function")) && is.call(fn[[3L]])) {
      return(as.list(fn[[3L]])[-1L])
    }
  }
  stop("no model function found")
}

# `target` is the declaration a function reads or writes:
# `paper_specific_parameters` or `paper_specific_compartments`.
isDeclaration <- function(st, target = "paper_specific_parameters") {
  is.call(st) &&
    length(st) == 3L &&
    as.character(st[[1L]])[[1L]] %in% c("<-", "=") &&
    identical(st[[2L]], as.name(target))
}

declaredNames <- function(statements, target = "paper_specific_parameters") {
  decl <- Filter(function(st) isDeclaration(st, target), statements)
  if (!length(decl)) {
    return(character())
  }
  value <- decl[[1L]][[3L]]
  literal <- is.character(value) ||
    (is.call(value) && identical(value[[1L]], as.name("c")) && all(vapply(as.list(value)[-1L], is.character, NA)))
  if (!literal) {
    stop("`", target, "` is not a literal character vector")
  }
  as.character(eval(value, baseenv()))
}

declarationText <- function(names, indent, width = 120L, target = "paper_specific_parameters") {
  quoted <- paste0("\"", names, "\"")
  one <- paste0(indent, target, " <- c(", paste(quoted, collapse = ", "), ")")
  if (nchar(one) <= width) {
    return(one)
  }
  c(
    paste0(indent, target, " <- c("),
    paste0(indent, "  ", quoted, c(rep(",", length(quoted) - 1L), "")),
    paste0(indent, ")")
  )
}

# The lines of `file` with `add` declared and `drop` no longer declared. An
# existing declaration is rewritten in place, or removed when no name is left;
# a new one goes on the line before `ini(`.
addDeclarations <- function(file, add, drop = character(), target = "paper_specific_parameters") {
  lines <- readLines(file, warn = FALSE, encoding = "UTF-8")
  exprs <- parse(text = lines, keep.source = TRUE)
  statements <- bodyStatements(exprs)
  old <- declaredNames(statements, target)
  all <- setdiff(unique(c(old, add)), drop)
  pd <- utils::getParseData(exprs)
  start <- pd$line1[pd$token == "SYMBOL" & pd$text == target]
  if (length(old) || length(start)) {
    if (length(start) != 1L) {
      stop(file, ": `", target, "` appears ", length(start), " times")
    }
    # The assignment is the smallest expression that starts on that line and
    # holds the whole right-hand side.
    expr <- pd[pd$token == "expr" & pd$line1 == start, ]
    end <- max(expr$line2)
    if (any(grepl("#", lines[start:end], fixed = TRUE))) {
      stop(file, ": the declaration carries a comment; edit it by hand")
    }
    indent <- sub("^([ \t]*).*$", "\\1", lines[[start]])
    rest <- lines[-seq_len(end)]
    if (!length(all) && length(rest) && !nzchar(trimws(rest[[1L]]))) {
      rest <- rest[-1L]
    }
    out <- c(lines[seq_len(start - 1L)], if (length(all)) declarationText(all, indent, target = target), rest)
  } else if (!length(all)) {
    out <- lines
  } else {
    ini <- grep("^[ \t]*ini\\(", lines)
    if (length(ini) != 1L) {
      stop(file, ": expected one `ini(` line, found ", length(ini))
    }
    indent <- sub("^([ \t]*).*$", "\\1", lines[[ini]])
    out <- c(lines[seq_len(ini - 1L)], declarationText(all, indent, target = target), "", lines[-seq_len(ini - 1L)])
  }
  # Nothing but the declaration may differ.
  after <- bodyStatements(parse(text = out, keep.source = FALSE))
  before <- bodyStatements(parse(text = lines, keep.source = FALSE))
  others <- function(st) !isDeclaration(st, target)
  if (!identical(Filter(others, after), Filter(others, before))) {
    stop(file, ": adding the declaration changed another statement")
  }
  if (!setequal(declaredNames(after, target), all)) {
    stop(file, ": the rewritten declaration does not hold the expected names")
  }
  out
}

# What each ini() parameter of a model needs, by the package's own rules.
classifyModel <- function(file, ns, conv, stems, grandfathered) {
  exprs <- parse(file, keep.source = FALSE)
  declared <- ns$.paperSpecificDeclarations(list(m = exprs))
  thetas <- unique(ns$.iniAssignedNames(list(m = exprs))$name)
  thetas <- thetas[!startsWith(thetas, "rx.")]
  matcher <- list(names = declared$names$name, patterns = declared$patterns$pattern)
  need <- character()
  collide <- character()
  for (nm in thetas) {
    if (ns$.isRegisteredParameterName(nm, conv, stems)) {
      next
    }
    hit <- ns$.parameterNearMiss(nm, conv, stems)
    if (!is.na(hit)) {
      if (!nm %in% grandfathered) {
        collide <- c(collide, paste0(nm, " (reads as ", hit, ")"))
      }
      next
    }
    if (!ns$.isPaperSpecificParameter(nm, matcher) && !nm %in% grandfathered) {
      need <- c(need, nm)
    }
  }
  # A declared name the register now holds is registered, not paper-specific.
  registered <- names(getExportedValue("nlmixr2lib", "parameterRegister")$entries)
  stated <- matcher$names
  redundant <- stated[stated %in% registered | sub("^(l|logit|probit)", "", stated) %in% registered]
  list(need = need, collide = collide, thetas = thetas, redundant = redundant)
}

# Of `names`, those every use of which is in one paper. `ini` has one row per
# (model, name); `paperOf` maps a model name to its paper.
singlePaperNames <- function(names, ini, paperOf) {
  ini <- ini[ini$name %in% names, , drop = FALSE]
  if (!nrow(ini)) {
    return(character())
  }
  papers <- tapply(vapply(ini$model, paperOf, ""), ini$name, function(p) length(unique(p)))
  names(papers)[papers == 1L]
}

# The listed names `--retire` moves into the models, with the models that use
# them.
retiringNames <- function(grandfathered, ns, conv, stems, root) {
  ini <- ns$.iniAssignedNames(ns$.parseModelFiles(file.path(root, "inst", "modeldb")))
  plain <- grandfathered[vapply(
    grandfathered,
    function(nm) {
      is.na(ns$.spelledOutParameterName(nm, stems)) &&
        !ns$.isRegisteredParameterName(nm, conv, stems) &&
        is.na(ns$.parameterNearMiss(nm, conv, stems))
    },
    logical(1)
  )]
  names <- singlePaperNames(plain, ini, ns$.paperOfModel)
  list(names = names, models = unique(ini$model[ini$name %in% names]))
}

# `prune` also takes out of a declaration the names the register holds.
# `retire` declares the single-paper names of the grandfathered list in every
# model that uses them, whatever `models` is.
declareNames <- function(models, write = TRUE, root = ".", prune = FALSE, retire = FALSE) {
  suppressMessages(pkgload::load_all(root, quiet = TRUE, export_all = TRUE, helpers = FALSE))
  ns <- asNamespace("nlmixr2lib")
  conv <- ns$.nlmixr2libConventions()
  stems <- ns$.registeredParameterStems(force = TRUE)
  listFile <- file.path(root, "inst", "references", "unregistered-parameter-names.txt")
  listLines <- readLines(listFile, warn = FALSE)
  grandfathered <- ns$.readUnregisteredParameterNames(listFile)
  retired <- character()
  if (retire) {
    retiring <- retiringNames(grandfathered, ns, conv, stems, root)
    retired <- retiring$names
    models <- retiring$models
    grandfathered <- setdiff(grandfathered, retired)
  }
  collisions <- list()
  declaredIn <- character()
  for (m in models) {
    file <- modelFile(m, root)
    res <- classifyModel(file, ns, conv, stems, grandfathered)
    if (length(res$collide)) {
      collisions[[m]] <- res$collide
    }
    if (!prune) {
      res$redundant <- character()
    }
    if (length(res$need) || length(res$redundant)) {
      out <- addDeclarations(file, res$need, drop = res$redundant)
      if (write) {
        writeLines(out, file, useBytes = TRUE)
      }
      declaredIn <- c(declaredIn, m)
      if (length(res$need) && !retire) {
        message(m, ": declared ", paste(res$need, collapse = ", "))
      }
      if (length(res$redundant)) {
        message(m, ": no longer declared, registered: ", paste(res$redundant, collapse = ", "))
      }
    }
  }
  for (m in names(collisions)) {
    message(m, ": NOT declarable, reads as a registered name: ", paste(collisions[[m]], collapse = "; "))
  }
  # A grandfathered name that no model's ini() uses any more leaves the list.
  used <- unique(ns$.iniAssignedNames(ns$.parseModelFiles(file.path(root, "inst", "modeldb")))$name)
  stale <- c(setdiff(grandfathered, used), retired)
  if (length(retired)) {
    message(length(retired), " listed name(s) declared in ", length(declaredIn), " model(s)")
  }
  if (length(stale)) {
    keep <- !(trimws(sub("#.*$", "", listLines)) %in% stale)
    if (write) {
      writeLines(listLines[keep], listFile)
    }
    message(
      length(stale),
      " name(s) leave the grandfathered list: ",
      paste(utils::head(stale, 12L), collapse = ", "),
      if (length(stale) > 12L) " ..."
    )
  }
  invisible(list(declared = declaredIn, collisions = collisions, stale = stale))
}

# Add each `name` of `pairs` to its model's `paper_specific_compartments`.
declareCompartments <- function(pairs, write = TRUE, root = ".") {
  if (!all(c("model", "name") %in% names(pairs))) {
    stop("the pairs need the columns `model` and `name`")
  }
  for (m in unique(pairs$model)) {
    file <- modelFile(m, root)
    out <- addDeclarations(file, pairs$name[pairs$model == m], target = "paper_specific_compartments")
    if (write) {
      writeLines(out, file, useBytes = TRUE)
    }
  }
  message(length(unique(pairs$model)), " model(s), ", nrow(pairs), " state or output name(s) declared")
  invisible(unique(pairs$model))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  write <- !"--check" %in% args
  if ("--compartments" %in% args) {
    pairsFile <- args[[match("--compartments", args) + 1L]]
    declareCompartments(utils::read.delim(pairsFile, stringsAsFactors = FALSE), write = write)
    quit(status = 0L)
  }
  retire <- "--retire" %in% args
  models <- setdiff(args, c("--check", "--changed", "--prune", "--retire"))
  if ("--changed" %in% args) {
    changed <- system2("git", c("diff", "--name-only", "HEAD", "--", "inst/modeldb"), stdout = TRUE)
    models <- c(models, sub("[.]R$", "", basename(changed[endsWith(changed, ".R")])))
  }
  if (!length(models) && !retire) {
    stop("usage: Rscript data-raw/declare-names.R [--check] [--prune] --changed | --retire | <model> ...")
  }
  res <- declareNames(unique(models), write = write, prune = "--prune" %in% args, retire = retire)
  message(length(res$declared), " model(s) declared, ", length(res$collisions), " with a collision")
  if (length(res$collisions)) {
    quit(status = 1L)
  }
}
