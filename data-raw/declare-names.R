# Declare the unregistered parameters of model files as paper-specific, and
# drop names nobody uses any more from the grandfathered list.
#
#   Rscript data-raw/declare-names.R [--check] <model> [<model> ...]
#   Rscript data-raw/declare-names.R [--check] --changed
#
# Run from the package root after data-raw/rename-names.R. `--changed` takes
# the model files that differ from HEAD. `--check` reports and writes nothing.
#
# A renamed parameter keeps its meaning but not its standing: the old spelling
# may have been on inst/references/unregistered-parameter-names.txt, which
# admits only names that shipped before the registration rule, and the new one
# is on no list. A name that one paper uses belongs in that model's
# `paper_specific_parameters`, so this adds it there. A name that reads as a
# registered concept spelled differently cannot be declared away; those are
# reported and stop the run, because the name itself has to change.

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

isDeclaration <- function(st) {
  is.call(st) &&
    length(st) == 3L &&
    as.character(st[[1L]])[[1L]] %in% c("<-", "=") &&
    identical(st[[2L]], as.name("paper_specific_parameters"))
}

declaredNames <- function(statements) {
  decl <- Filter(isDeclaration, statements)
  if (!length(decl)) {
    return(character())
  }
  value <- decl[[1L]][[3L]]
  literal <- is.character(value) ||
    (is.call(value) && identical(value[[1L]], as.name("c")) && all(vapply(as.list(value)[-1L], is.character, NA)))
  if (!literal) {
    stop("`paper_specific_parameters` is not a literal character vector")
  }
  as.character(eval(value, baseenv()))
}

declarationText <- function(names, indent, width = 120L) {
  quoted <- paste0("\"", names, "\"")
  one <- paste0(indent, "paper_specific_parameters <- c(", paste(quoted, collapse = ", "), ")")
  if (nchar(one) <= width) {
    return(one)
  }
  c(
    paste0(indent, "paper_specific_parameters <- c("),
    paste0(indent, "  ", quoted, c(rep(",", length(quoted) - 1L), "")),
    paste0(indent, ")")
  )
}

# The lines of `file` with `add` declared. An existing declaration is rewritten
# in place; a new one goes on the line before `ini(`.
addDeclarations <- function(file, add) {
  lines <- readLines(file, warn = FALSE, encoding = "UTF-8")
  exprs <- parse(text = lines, keep.source = TRUE)
  statements <- bodyStatements(exprs)
  old <- declaredNames(statements)
  all <- unique(c(old, add))
  pd <- utils::getParseData(exprs)
  start <- pd$line1[pd$token == "SYMBOL" & pd$text == "paper_specific_parameters"]
  if (length(old) || length(start)) {
    if (length(start) != 1L) {
      stop(file, ": `paper_specific_parameters` appears ", length(start), " times")
    }
    # The assignment is the smallest expression that starts on that line and
    # holds the whole right-hand side.
    expr <- pd[pd$token == "expr" & pd$line1 == start, ]
    end <- max(expr$line2)
    if (any(grepl("#", lines[start:end], fixed = TRUE))) {
      stop(file, ": the declaration carries a comment; edit it by hand")
    }
    indent <- sub("^([ \t]*).*$", "\\1", lines[[start]])
    out <- c(lines[seq_len(start - 1L)], declarationText(all, indent), lines[-seq_len(end)])
  } else {
    ini <- grep("^[ \t]*ini\\(", lines)
    if (length(ini) != 1L) {
      stop(file, ": expected one `ini(` line, found ", length(ini))
    }
    indent <- sub("^([ \t]*).*$", "\\1", lines[[ini]])
    out <- c(lines[seq_len(ini - 1L)], declarationText(all, indent), "", lines[-seq_len(ini - 1L)])
  }
  # Nothing but the declaration may differ.
  after <- bodyStatements(parse(text = out, keep.source = FALSE))
  before <- bodyStatements(parse(text = lines, keep.source = FALSE))
  if (!identical(Filter(Negate(isDeclaration), after), Filter(Negate(isDeclaration), before))) {
    stop(file, ": adding the declaration changed another statement")
  }
  if (!setequal(declaredNames(after), all)) {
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
  list(need = need, collide = collide, thetas = thetas)
}

declareNames <- function(models, write = TRUE, root = ".") {
  suppressMessages(pkgload::load_all(root, quiet = TRUE, export_all = TRUE, helpers = FALSE))
  ns <- asNamespace("nlmixr2lib")
  conv <- ns$.nlmixr2libConventions()
  stems <- ns$.registeredParameterStems(force = TRUE)
  listFile <- file.path(root, "inst", "references", "unregistered-parameter-names.txt")
  listLines <- readLines(listFile, warn = FALSE)
  grandfathered <- ns$.readUnregisteredParameterNames(listFile)
  collisions <- list()
  declaredIn <- character()
  for (m in models) {
    file <- modelFile(m, root)
    res <- classifyModel(file, ns, conv, stems, grandfathered)
    if (length(res$collide)) {
      collisions[[m]] <- res$collide
    }
    if (length(res$need)) {
      out <- addDeclarations(file, res$need)
      if (write) {
        writeLines(out, file, useBytes = TRUE)
      }
      declaredIn <- c(declaredIn, m)
      message(m, ": declared ", paste(res$need, collapse = ", "))
    }
  }
  for (m in names(collisions)) {
    message(m, ": NOT declarable, reads as a registered name: ", paste(collisions[[m]], collapse = "; "))
  }
  # A grandfathered name that no model's ini() uses any more leaves the list.
  used <- unique(ns$.iniAssignedNames(ns$.parseModelFiles(file.path(root, "inst", "modeldb")))$name)
  stale <- setdiff(grandfathered, used)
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

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  write <- !"--check" %in% args
  models <- setdiff(args, c("--check", "--changed"))
  if ("--changed" %in% args) {
    changed <- system2("git", c("diff", "--name-only", "HEAD", "--", "inst/modeldb"), stdout = TRUE)
    models <- c(models, sub("[.]R$", "", basename(changed[endsWith(changed, ".R")])))
  }
  if (!length(models)) {
    stop("usage: Rscript data-raw/declare-names.R [--check] --changed | <model> ...")
  }
  res <- declareNames(unique(models), write = write)
  message(length(res$declared), " model(s) declared, ", length(res$collisions), " with a collision")
  if (length(res$collisions)) {
    quit(status = 1L)
  }
}
