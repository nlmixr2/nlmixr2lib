# The compartments an article doses, read from its code without running it.
#
# An article's running R chunks are read with .articleExprs()
# (R/articleReader.R), which also rewrites magrittr pipes into nested calls,
# the form the native pipe already parses to, and its calls are visited with
# .walkCalls(). A call is a dose record when it has an `evid` of 1 or 4
# (a dose, or a reset and dose), or else an `amt` that is not a literal 0 or
# NA. Its compartment is its own `cmt` argument or, when it has none, the
# `cmt` of the call piped into it (`crossing(cmt = c("depot", "depot2")) |>
# mutate(amt = dose, evid = 1)`).
#
# A `cmt` argument names compartments through the string literals in it
# (`"depot"`, `ifelse(oral, "depot", "central")`) and through every variable
# it reads, which stands for every string ever assigned to that variable:
# `cmt <- if (iv) "venous" else "stomach"` anywhere in the article, a
# `for (cmt in c(...))` loop, or a `function(cmt = "depot")` default. Where
# `cmt` and `evid` (or `amt`) are literal vectors of one length, only the
# dose positions count. A numeric `cmt` is returned as "#<n>".
#
# What is not seen: a compartment passed positionally into a helper function,
# or built some other way, and the code of a chunk .articleExprs() cannot
# read (articleDoseGaps() reports those chunks). The result is a lower bound.

# The R code of an article, parsed, with magrittr pipes nested, as one list
# of top-level expressions in the order the chunks run; the chunks
# .articleExprs() cannot take at face value are the attribute "unreadable".
.articleDoseExprs <- function(rmd) {
  read <- .articleExprs(rmd)
  structure(c(list(), unlist(read$chunks, recursive = FALSE)), unreadable = read$unreadable)
}

# Every string literal in an expression.
.stringsIn <- function(e) {
  if (is.character(e)) {
    return(e)
  }
  acc <- new.env(parent = emptyenv())
  acc$out <- character(0)
  .walkCalls(e, function(x) acc$out <- c(acc$out, .stringArgs(x)))
  acc$out
}

# The string literals among the arguments of call `x`. `x[[i]]` is tested in
# place: bound to a variable, an empty argument such as the one in `x[, 1]`
# errors when the variable is read.
.stringArgs <- function(x) {
  out <- character(0)
  for (i in seq_along(x)[-1]) {
    if (is.character(x[[i]])) out <- c(out, x[[i]])
  }
  out
}

# The compartments an expression can evaluate to: its string literals, and
# its whole-number literals as "#<n>". The conditions of `if`, ifelse() and
# if_else(), comparisons, sequences, pasted strings and subscripts are
# skipped: `if (route == "iv") "central" else "depot"` names central and
# depot, not "iv", and `d["cmt"]` names nothing. It recurses by hand rather
# than through .walkCalls(), which visits every call and so cannot skip the
# calls below a condition or a subscript.
.cmtLiteralsIn <- function(e) {
  if (is.character(e)) {
    return(e)
  }
  if (is.numeric(e)) {
    return(if (length(e) == 1L && !is.na(e) && e >= 1 && e == round(e)) paste0("#", e) else character(0))
  }
  skipCalls <- c("==", "!=", "<", ">", "<=", ">=", "%in%", ":", "seq", "seq_len", "paste", "paste0", "sprintf")
  if (!is.call(e) || .isCallTo(e, skipCalls)) {
    return(character(0))
  }
  skip <- if (identical(e[[1]], as.name("if")) || .isCallTo(e, c("ifelse", "if_else"))) {
    2L
  } else if (.isCallTo(e, c("[", "[["))) {
    seq_along(e)[-(1:2)]
  } else {
    integer(0)
  }
  out <- character(0)
  for (i in setdiff(seq_along(e)[-1], skip)) {
    if (is.call(e[[i]]) || is.character(e[[i]]) || is.numeric(e[[i]])) out <- c(out, .cmtLiteralsIn(e[[i]]))
  }
  out
}

# Every symbol an expression reads, including the names of the functions it
# calls (an article's own helper functions are variables too).
.symbolsRead <- function(e) {
  if (is.name(e)) {
    return(as.character(e))
  }
  acc <- new.env(parent = emptyenv())
  acc$out <- character(0)
  .walkCalls(e, function(x) acc$out <- c(acc$out, .symbolArgs(x)))
  acc$out
}

# The symbols call `x` reads directly: the function it calls, when named, and
# the arguments that are symbols. `x$name` and `x@name` read `x`, not a
# variable called `name`; their third element is never a call, so the walk
# below them adds nothing either. `pkg::f` and `pkg:::f` name a package and
# one of its functions, never an article variable, and read nothing.
.symbolArgs <- function(x) {
  if (identical(x[[1]], as.name("::")) || identical(x[[1]], as.name(":::"))) {
    return(character(0))
  }
  out <- if (is.name(x[[1]])) as.character(x[[1]]) else character(0)
  idx <- seq_along(x)[-1]
  if (identical(x[[1]], as.name("$")) || identical(x[[1]], as.name("@"))) {
    idx <- 2L
  }
  # `x[[i]]` is tested in place: an empty argument is a symbol whose text is "".
  for (i in idx) {
    if (is.name(x[[i]]) && nzchar(as.character(x[[i]]))) out <- c(out, as.character(x[[i]]))
  }
  out
}

# Adds `strings` to `vars[[name]]`.
.addVar <- function(vars, name, strings) {
  if (length(strings)) {
    vars[[name]] <- unique(c(vars[[name]], strings))
  }
  vars
}

# The compartments a value assigned to a variable can name: its strings, and
# its numbers only when it is a literal or a choice between literals (`6L`,
# `c(1, 2)`, `ifelse(iv, 6L, 1L)`), since numbers elsewhere are rarely
# compartments.
.assignedCmts <- function(rhs) {
  choice <- is.numeric(rhs) ||
    .isCallTo(rhs, c("c", "ifelse", "if_else", "switch")) ||
    is.call(rhs) && identical(rhs[[1]], as.name("if"))
  found <- .cmtLiteralsIn(rhs)
  if (choice) found else found[!startsWith(found, "#")]
}

# The compartments assigned to each variable anywhere in an expression (see
# .assignedCmts()), in the order written: by `<-` or `=` (with the strings of
# the variables the value reads), as a `for` loop's values, or as a function
# argument's default.
.stringVarsIn <- function(e, vars = list()) {
  acc <- new.env(parent = emptyenv())
  acc$vars <- vars
  .walkCalls(e, function(x) acc$vars <- .stringVarsOf(x, acc$vars))
  acc$vars
}

# Adds to `vars` what the call `e` itself assigns (see .stringVarsIn()).
.stringVarsOf <- function(e, vars) {
  head <- e[[1]]
  isAssign <- identical(head, as.name("<-")) || identical(head, as.name("="))
  if (isAssign && length(e) == 3L && is.name(e[[2]])) {
    # A row or column taken from a table (`row <- arms[i, ]`) can name what
    # the table names.
    inherited <- as.character(unlist(vars[intersect(.symbolsRead(e[[3]]), names(vars))], use.names = FALSE))
    inherited <- inherited[!startsWith(inherited, "#")]
    vars <- .addVar(vars, as.character(e[[2]]), c(.assignedCmts(e[[3]]), inherited))
  } else if (identical(head, as.name("for"))) {
    vars <- .addVar(vars, as.character(e[[2]]), .assignedCmts(e[[3]]))
  } else if (identical(head, as.name("function"))) {
    fm <- e[[2]]
    for (nm in names(fm)) {
      if (is.call(fm[[nm]]) || is.character(fm[[nm]]) || is.numeric(fm[[nm]])) {
        vars <- .addVar(vars, nm, .assignedCmts(fm[[nm]]))
      }
    }
  }
  vars
}

.isLiteralScalar <- function(x) {
  is.atomic(x) && length(x) == 1L
}

# Is `x` a call to one of `fns`, with or without a `pkg::` or `pkg:::` prefix?
.isCallTo <- function(x, fns) {
  .calledName(x) %in% fns
}

# One element of a column: a literal scalar, `rep(<literal>, n)`, or an
# optional element `if (cond) <literal> else numeric(0)`; NULL when it is
# anything else.
.segmentValue <- function(x) {
  if (.isLiteralScalar(x)) {
    return(x)
  }
  if (.isCallTo(x, c("rep", "rep_len")) && length(x) >= 2L && .isLiteralScalar(x[[2]])) {
    return(x[[2]])
  }
  isOptional <- is.call(x) &&
    identical(x[[1]], as.name("if")) &&
    length(x) == 4L &&
    .isCallTo(x[[4]], c("numeric", "integer", "character", "logical")) &&
    length(x[[4]]) == 2L
  if (isOptional && .isLiteralScalar(x[[3]])) {
    return(x[[3]])
  }
  NULL
}

# One element of a `c()` column as a list of segments: `rep(x, k)` with a
# small literal `k` is k copies of `x`, so `c(rep("depot", 3), "central")`
# lines up with `c(1, 1, 1, 0)`.
.expandRep <- function(x) {
  isRep <- .isCallTo(x, "rep") && length(x) == 3L && .argNames(as.list(x))[3] %in% c("", "times")
  k <- if (isRep) x[[3]]
  if (is.numeric(k) && length(k) == 1L && k >= 1 && k <= 50 && k == round(k)) {
    return(rep(list(x[[2]]), k))
  }
  list(x)
}

# A record column as a list of segments (`values`, with the expressions they
# came from in `exprs`), with a key that says how the segments line up with
# another column's:
# - a literal or `rep(<literal>, n)`: one segment, key "1";
# - `c(...)`, or `rep(c(...), n)`: one segment per argument, key "c<n>";
# - `ifelse(cond, a, b)`, `if_else()` or `if (cond) a else b`: two segments,
#   keyed by the condition.
# A segment that is not literal is NULL. Returns NULL for any other form.
.segments <- function(x) {
  v <- .segmentValue(x)
  if (!is.null(v)) {
    return(list(values = list(v), exprs = list(x), key = "1"))
  }
  if (.isCallTo(x, c("rep", "rep_len")) && length(x) >= 2L && .isCallTo(x[[2]], "c")) {
    x <- x[[2]]
  }
  if (.isCallTo(x, "c") && length(x) > 1L) {
    ex <- unlist(lapply(as.list(x)[-1], .expandRep), recursive = FALSE)
    return(list(values = lapply(ex, .segmentValue), exprs = ex, key = paste0("c", length(ex))))
  }
  isIf <- is.call(x) && identical(x[[1]], as.name("if")) && length(x) == 4L
  if (isIf || .isCallTo(x, c("ifelse", "if_else")) && length(x) == 4L) {
    ex <- list(x[[3]], x[[4]])
    return(list(values = lapply(ex, .segmentValue), exprs = ex, key = paste(deparse(x[[2]]), collapse = "")))
  }
  NULL
}

# Can an `evid` segment be a dose (1 or 4)? A segment that is not literal can.
.evidSegmentIsDose <- function(v) {
  is.null(v) || isTRUE(v %in% c(1, 4))
}

# Can an `amt` segment be a dose (not 0 or NA)? A segment that is not literal can.
.amtSegmentIsDose <- function(v) {
  is.null(v) || !(is.na(v) || isTRUE(v == 0))
}

# Which segments of a record can be doses: the `evid` or `amt` column's
# segments (see .segments()) with a logical `mask`; NULL when the record has
# neither column in a form .segments() reads. Where both columns are read, a
# segment is a dose only if both allow it; when their segments do not line
# up, and neither is a single segment, `evid` decides.
.doseSegments <- function(e) {
  ev <- if ("evid" %in% names(e)) .segments(e[["evid"]])
  am <- if ("amt" %in% names(e)) .segments(e[["amt"]])
  if (is.null(am) && .isEtDose(e)) {
    am <- .segments(e[["dose"]])
  }
  if (!is.null(ev)) {
    ev$mask <- vapply(ev$values, .evidSegmentIsDose, logical(1))
  }
  if (!is.null(am)) {
    am$mask <- vapply(am$values, .amtSegmentIsDose, logical(1))
  }
  if (is.null(ev) || is.null(am)) {
    return(if (is.null(ev)) am else ev)
  }
  if (identical(ev$key, am$key) || length(am$mask) == 1L) {
    ev$mask <- ev$mask & am$mask
    return(ev)
  }
  if (length(ev$mask) == 1L) {
    am$mask <- am$mask & ev$mask
    return(am)
  }
  ev
}

# Does an event-table call give its amount as `dose =`, which et() and
# add.dosing() take for `amt`?
.isEtDose <- function(e) {
  "dose" %in% names(e) && !("amt" %in% names(e)) && .isCallTo(e, c("et", "add.dosing"))
}

# Is a call a dose record? It has an `evid` or `amt` column (or an event
# table's `dose`), and no segment of it is ruled out as a dose by literal
# values.
.isDoseCall <- function(e) {
  nms <- names(e)
  if (is.null(nms) || !any(c("evid", "amt") %in% nms) && !.isEtDose(e)) {
    return(FALSE)
  }
  ds <- .doseSegments(e)
  is.null(ds) || any(ds$mask)
}

# The `cmt` argument of a call, or of the first call piped into it. The walk
# stops at an event table (`et()`): its records carry their own `amt`, so a
# `cmt` there without one belongs to observations.
.recordCmt <- function(e) {
  if ("cmt" %in% names(e)) {
    return(e[["cmt"]])
  }
  while (length(e) >= 2L && is.call(e[[2]])) {
    e <- e[[2]]
    if (.isCallTo(e, "et")) {
      return(NULL)
    }
    if ("cmt" %in% names(e)) {
      return(e[["cmt"]])
    }
  }
  NULL
}

# The compartments one dose record names, with how each was read: "literal"
# (a string or number in the record's `cmt`) or "variable" (a string assigned
# to a variable the `cmt` reads).
.recordCmts <- function(e, vars) {
  cm <- .recordCmt(e)
  if (is.null(cm)) {
    return(NULL)
  }
  seg <- .segments(cm)
  ds <- .doseSegments(e)
  parts <- list(cm)
  lead <- .leadingDoses(ds)
  if (!is.null(seg) && !is.null(ds) && identical(seg$key, ds$key)) {
    parts <- seg$exprs[ds$mask]
  } else if (!is.null(seg) && startsWith(seg$key, "c") && lead > 0L && length(seg$exprs) > lead) {
    # Dose rows first, then observation rows whose segments the columns
    # split differently: `amt = c(d, rep(NA, 2 * n))` with
    # `cmt = c("depot", rep("a", n), rep("b", n))`.
    parts <- seg$exprs[seq_len(lead)]
  } else if (!is.null(seg) && all(!vapply(seg$values, is.null, logical(1)))) {
    parts <- seg$exprs
  }
  out <- lapply(parts, .cmtsOfExpr, vars = vars)
  do.call(rbind, c(list(data.frame(cmt = character(0), via = character(0))), out))
}

# How many leading segments of a `c()` record are doses, when the record is
# those doses followed only by non-doses; 0 otherwise.
.leadingDoses <- function(ds) {
  if (is.null(ds) || !startsWith(ds$key, "c")) {
    return(0L)
  }
  k <- match(FALSE, ds$mask) - 1L
  if (is.na(k) || k == 0L || any(ds$mask[-seq_len(k)])) 0L else k
}

# The compartments one `cmt` expression names: its literals ("literal"), and
# the values of the variables it reads ("variable").
.cmtsOfExpr <- function(x, vars) {
  lit <- .cmtLiteralsIn(x)
  viaVar <- unlist(vars[intersect(.symbolsRead(x), names(vars))], use.names = FALSE)
  data.frame(
    cmt = c(lit, viaVar),
    via = rep(c("literal", "variable"), c(length(lit), length(viaVar)))
  )
}

# Is an argument a tribble column header (`~name`)?
.isColumnHeader <- function(a) {
  is.call(a) && identical(a[[1]], as.name("~")) && length(a) == 2L && is.name(a[[2]])
}

# The rows of a `tribble(~a, ~b, 1, 2, ...)` call, each as a
# `data.frame(a = 1, b = 2)` call; an empty list for any other call.
.tribbleRows <- function(e) {
  if (!.isCallTo(e, c("tribble", "frame_data"))) {
    return(list())
  }
  args <- as.list(e)[-1]
  nCol <- match(FALSE, vapply(args, .isColumnHeader, logical(1))) - 1L
  if (is.na(nCol) || nCol == 0L || (length(args) - nCol) %% nCol != 0L) {
    return(list())
  }
  cols <- vapply(args[seq_len(nCol)], all.vars, character(1))
  vals <- args[-seq_len(nCol)]
  rows <- list()
  for (r in seq_len(length(vals) / nCol)) {
    cells <- vals[(r - 1L) * nCol + seq_len(nCol)]
    names(cells) <- cols
    rows[[r]] <- as.call(c(as.name("data.frame"), cells))
  }
  rows
}

# Every dose record in an expression: its compartments, how each was read,
# and the record's code.
.doseRecordsIn <- function(e, vars, acc = list()) {
  out <- new.env(parent = emptyenv())
  out$recs <- acc
  .walkCalls(e, function(x) .addDoseRecords(x, vars, out))
  out$recs
}

# Adds to `out$recs` the dose record the call `e` is, and those its rows are
# when it is a tribble (see .tribbleRows()). A row's cells are the tribble's
# own arguments, which the walk visits anyway.
.addDoseRecords <- function(e, vars, out) {
  for (x in c(.tribbleRows(e), list(e))) {
    if (.isDoseCall(x)) {
      rc <- .recordCmts(x, vars)
      if (NROW(rc)) {
        rc$record <- paste(deparse(x, width.cutoff = 500L, nlines = 1L), collapse = "")
        out$recs[[length(out$recs) + 1L]] <- rc
      }
    }
  }
}

# The names of a call's arguments, "" for an unnamed one.
.argNames <- function(args) {
  nms <- names(args)
  if (is.null(nms)) rep("", length(args)) else nms
}

# The argument a call passes for parameter `param` of a function with
# arguments `formals`: by exact name, or else by position among the
# parameters not named in the call and before any `...`. NULL if not passed.
.argFor <- function(e, formals, param) {
  args <- as.list(e)[-1]
  nms <- .argNames(args)
  if (param %in% nms) {
    return(args[[param]])
  }
  free <- setdiff(names(formals), nms)
  if ("..." %in% free) {
    free <- free[seq_len(match("...", free) - 1L)]
  }
  k <- match(param, free)
  positional <- args[!nzchar(nms)]
  if (!is.na(k) && k <= length(positional)) positional[[k]]
}

# The variable a dose record's `cmt` names directly (`cmt = x`, `cmt = x[i]`
# or `cmt = x[[i]]`), or NULL.
.recordCmtVariable <- function(r) {
  cm <- .recordCmt(r)
  if (is.call(cm) && (identical(cm[[1]], as.name("[")) || identical(cm[[1]], as.name("[[")))) {
    cm <- cm[[2]]
  }
  if (is.name(cm)) as.character(cm)
}

# The column a `V$col <- x` or `V[["col"]] <- x` statement assigns, as
# list(var, col), or NULL.
.columnAssignment <- function(st) {
  isAssign <- is.call(st) && (identical(st[[1]], as.name("<-")) || identical(st[[1]], as.name("=")))
  if (!isAssign || length(st) != 3L || !is.call(st[[2]])) {
    return(NULL)
  }
  tgt <- st[[2]]
  ok <- length(tgt) == 3L &&
    is.name(tgt[[2]]) &&
    (identical(tgt[[1]], as.name("$")) &&
      is.name(tgt[[3]]) ||
      identical(tgt[[1]], as.name("[[")) && is.character(tgt[[3]]))
  if (ok) list(var = as.character(tgt[[2]]), col = as.character(tgt[[3]]))
}

# Dose records assembled column by column in a sequence of statements:
# `d <- data.frame(time = 0, amt = dose); d$cmt <- "depot"`. For each
# variable given an `amt`, `evid` or `cmt` column this way, the columns of the
# call that created it and those assigned after are put together into one
# data.frame() call, emitted when the variable is assigned anew or the
# statements end. Returns a list of list(at, record), `at` being the
# statement that assigned the last of those columns.
.assembleColumns <- function(stmts) {
  cols <- list()
  at <- integer(0)
  recs <- list()
  for (k in seq_along(stmts)) {
    st <- stmts[[k]]
    ca <- .columnAssignment(st)
    lhs <- .assignedName(st)
    if (!is.null(ca)) {
      if (!is.list(cols[[ca$var]])) {
        cols[[ca$var]] <- list()
      }
      cols[[ca$var]][[ca$col]] <- st[[3]]
      if (ca$col %in% c("amt", "evid", "cmt")) at[[ca$var]] <- k
    } else if (!is.null(lhs)) {
      if (lhs %in% names(at)) {
        recs[[length(recs) + 1L]] <- list(at = at[[lhs]], record = as.call(c(as.name("data.frame"), cols[[lhs]])))
        at <- at[names(at) != lhs]
      }
      named <- if (is.call(st[[3]])) as.list(st[[3]])[-1] else list()
      cols[lhs] <- list(named[nzchar(.argNames(named))])
    }
  }
  for (v in names(at)) {
    recs[[length(recs) + 1L]] <- list(at = at[[v]], record = as.call(c(as.name("data.frame"), cols[[v]])))
  }
  recs
}

# Column-by-column dose records in the `{` blocks inside one statement.
.nestedColumnRecords <- function(e) {
  out <- new.env(parent = emptyenv())
  out$recs <- list()
  .walkCalls(e, function(x) {
    if (identical(x[[1]], as.name("{"))) {
      out$recs <- c(out$recs, lapply(.assembleColumns(as.list(x)[-1]), `[[`, "record"))
    }
  })
  out$recs
}

# The article's own functions that build dose records from an argument: a
# top-level `F <- function(...)` with a dose record whose `cmt` is one of F's
# arguments (or an element of it). Returns, per function, its argument list
# and those arguments' names.
.doseFunctions <- function(exprs, vars) {
  out <- list()
  for (e in exprs) {
    lhs <- .assignedName(e)
    fn <- if (!is.null(lhs)) e[[3]]
    if (!is.call(fn) || !identical(fn[[1]], as.name("function"))) {
      next
    }
    recs <- .doseCallsIn(fn[[3]])
    used <- unique(unlist(lapply(recs, .recordCmtVariable)))
    params <- intersect(names(fn[[2]]), used)
    if (length(params)) out[[lhs]] <- list(formals = fn[[2]], params = params)
  }
  out
}

# Every dose record call in an expression.
.doseCallsIn <- function(e) {
  out <- new.env(parent = emptyenv())
  out$calls <- list()
  .walkCalls(e, function(x) {
    if (.isDoseCall(x) && !is.null(.recordCmt(x))) {
      out$calls[[length(out$calls) + 1L]] <- x
    }
  })
  out$calls
}

# Dose records made by calling the article's own dose functions: a call
# `F(..., cmt = "depot")` doses what it passes for F's dose argument. Adds
# .recordCmts() rows, with the call as the record, to `acc`.
.doseFunctionCallsIn <- function(e, doseFns, vars, acc = list()) {
  out <- new.env(parent = emptyenv())
  out$recs <- acc
  .walkCalls(e, function(x) .addDoseFunctionCall(x, doseFns, vars, out))
  out$recs
}

# Adds to `out$recs` the doses the call `e` makes when it calls one of the
# article's dose functions by name (see .doseFunctionCallsIn()).
.addDoseFunctionCall <- function(e, doseFns, vars, out) {
  f <- if (is.name(e[[1]])) as.character(e[[1]])
  if (is.null(f) || !f %in% names(doseFns)) {
    return(invisible(NULL))
  }
  for (p in doseFns[[f]]$params) {
    arg <- .argFor(e, doseFns[[f]]$formals, p)
    rc <- if (!is.null(arg)) .recordCmts(call("data.frame", amt = quote(dose), cmt = arg), vars)
    if (NROW(rc)) {
      rc$record <- paste(deparse(e, width.cutoff = 500L, nlines = 1L), collapse = "")
      out$recs[[length(out$recs) + 1L]] <- rc
    }
  }
}

# The models an expression refers to: by a model name written as a string,
# or through a variable that holds one (`mod_rat <- readModelDb("...")`).
# `read` is the symbols it reads (see .symbolsRead()) and `calls` its calls.
.modelsReferencedIn <- function(e, models, modelVars, read, calls) {
  viaVars <- unlist(modelVars[intersect(read, names(modelVars))], use.names = FALSE)
  intersect(unique(c(.stringsIn(if (is.call(e)) calls else e), viaVars)), models)
}

# Does an expression call `fn` anywhere?
.hasCallTo <- function(e, fn) {
  acc <- new.env(parent = emptyenv())
  acc$found <- FALSE
  .walkCalls(e, function(x) {
    if (.isCallTo(x, fn)) acc$found <- TRUE
  })
  acc$found
}

# Does a top-level expression define a model in the article itself
# (`ref <- rxode2::rxode2({ ... })`, or a model function: no arguments, with
# `ini()` and `model()` blocks)? Doses after it, until a registry model is
# referred to again, are for that model.
.definesInlineModel <- function(e) {
  isAssign <- is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("=")))
  if (!isAssign || length(e) != 3L) {
    return(FALSE)
  }
  rhs <- e[[3]]
  if (
    .isCallTo(rhs, c("rxode2", "rxode", "RxODE")) &&
      length(rhs) >= 2L &&
      is.call(rhs[[2]]) &&
      identical(rhs[[2]][[1]], as.name("{"))
  ) {
    return(TRUE)
  }
  is.call(rhs) &&
    identical(rhs[[1]], as.name("function")) &&
    !length(rhs[[2]]) &&
    .hasCallTo(rhs[[3]], "ini") &&
    .hasCallTo(rhs[[3]], "model")
}

# Updates the variable-to-model map with a top-level assignment whose
# right-hand side refers to models.
.recordModelVar <- function(e, refs, modelVars) {
  isAssign <- is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("=")))
  if (isAssign && length(e) == 3L && is.name(e[[2]]) && length(refs)) {
    modelVars[[as.character(e[[2]])]] <- refs
  }
  modelVars
}

# The variable a top-level assignment binds, or NULL.
.assignedName <- function(e) {
  isAssign <- is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("=")))
  if (isAssign && length(e) == 3L && is.name(e[[2]])) as.character(e[[2]])
}

# For each top-level expression, whose calls are `calls` (see .callsIn()): the
# registry models it refers to (`refs`),
# whether it defines or reads a model the article defines itself (`inline`),
# the variable it assigns (`lhs`) and the symbols it reads (`symbols`).
.articleModelRefs <- function(exprs, models, calls = lapply(exprs, .callsIn)) {
  modelVars <- list()
  inlineVars <- character(0)
  out <- vector("list", length(exprs))
  for (i in seq_along(exprs)) {
    e <- exprs[[i]]
    lhs <- .assignedName(e)
    # An inline model's own variables (`ntr <- mtt * ktr - 1`) can share a
    # name with an article variable that holds registry models.
    defines <- .definesInlineModel(e)
    read <- if (is.call(e)) .symbolsRead(calls[[i]]) else .symbolsRead(e)
    refs <- if (defines) character(0) else .modelsReferencedIn(e, models, modelVars, read, calls[[i]])
    modelVars <- .recordModelVar(e, refs, modelVars)
    # An assignment reads its operator and the variable it assigns first; the
    # rest is what its value reads.
    symbols <- unique(if (is.null(lhs)) read else read[-(1:2)])
    out[[i]] <- list(
      refs = refs,
      lhs = lhs,
      symbols = symbols,
      inline = defines || any(symbols %in% inlineVars),
      defines = defines
    )
    if (defines) inlineVars <- c(inlineVars, lhs)
  }
  out
}

# The models referred to by the expressions after `i` that read the variable
# expression `i` assigns, directly or through variables assigned from it
# (`cohort <- function() design_events(...)`). A reading expression that
# refers to no registry model but reads an inline model is a solve of that
# model and adds none. NULL when no reading expression refers to a model.
.modelUses <- function(info, i) {
  reach <- info[[i]]$lhs
  if (is.null(reach) || i == length(info)) {
    return(NULL)
  }
  found <- NULL
  for (j in seq(i + 1L, length(info))) {
    if (!any(reach %in% info[[j]]$symbols)) {
      next
    }
    if (info[[j]]$inline) {
      found <- c(found, character(0))
    } else if (length(info[[j]]$refs)) {
      found <- unique(c(found, info[[j]]$refs))
    } else {
      reach <- c(reach, info[[j]]$lhs)
    }
  }
  found
}

# Which models the dose records of expression `i` are for, and how that was
# decided; `current` is the models referred to most recently before it
# (character(0) after an inline model, NULL before any).
.doseOwners <- function(info, i, current, models) {
  if (length(info[[i]]$refs)) {
    return(list(owner = "referenced", models = info[[i]]$refs))
  }
  used <- .modelUses(info, i)
  if (!is.null(used)) {
    return(list(owner = "used", models = used))
  }
  if (!is.null(current)) {
    return(list(owner = "recent", models = current))
  }
  list(owner = "all", models = models)
}

#' Compartments an article doses, and the models it doses them in
#'
#' Each dose record is credited to the models its top-level expression refers
#' to ("referenced"); or, when that expression assigns a variable, to the
#' models referred to by the later expressions that read the variable
#' ("used"; none, when those solve a model the article defines itself); or
#' else to the models the article referred to most recently before
#' it ("recent"; none, after a model the article defines itself); or, before
#' any, to every model the article covers ("all").
#'
#' @param rmd Path to the article (.Rmd).
#' @param models The registry models the article covers.
#' @return A data frame with one row per credited compartment and dose
#'   record: `model`, `cmt` (a numeric `cmt` is "#<n>"), `via` ("literal" or
#'   "variable"), `owner` ("referenced", "used", "recent" or "all") and
#'   `record`, the record's code. Its attribute "unreadable" holds the
#'   chunks .articleExprs() cannot take at face value (the line each opens on,
#'   named by the reason), whose doses may be missing.
#' @noRd
articleDoseCmts <- function(rmd, models) {
  exprs <- .articleDoseExprs(rmd)
  calls <- lapply(exprs, .callsIn)
  vars <- .stringVarsIn(calls)
  info <- .articleModelRefs(exprs, models, calls)
  doseFns <- .doseFunctions(exprs, vars)
  topColumns <- .assembleColumns(exprs)
  current <- NULL
  rows <- list()
  for (i in seq_along(exprs)) {
    rec <- .doseRecordsIn(calls[[i]], vars)
    for (b in .nestedColumnRecords(calls[[i]])) {
      rec <- .doseRecordsIn(b, vars, rec)
    }
    for (tc in topColumns) {
      if (tc$at == i) rec <- .doseRecordsIn(tc$record, vars, rec)
    }
    rec <- .doseFunctionCallsIn(calls[[i]], doseFns, vars, rec)
    if (length(rec)) {
      rec <- unique(do.call(rbind, rec))
      own <- .doseOwners(info, i, current, models)
      idx <- expand.grid(m = seq_along(own$models), r = seq_len(nrow(rec)))
      if (nrow(idx)) {
        rows[[length(rows) + 1L]] <- data.frame(
          model = own$models[idx$m],
          rec[idx$r, , drop = FALSE],
          owner = own$owner,
          row.names = NULL
        )
      }
    }
    if (length(info[[i]]$refs)) {
      current <- info[[i]]$refs
    }
    if (info[[i]]$defines) current <- character(0)
  }
  out <- if (length(rows)) {
    unique(do.call(rbind, rows))
  } else {
    data.frame(
      model = character(0),
      cmt = character(0),
      via = character(0),
      record = character(0),
      owner = character(0)
    )
  }
  structure(out, unreadable = attr(exprs, "unreadable"))
}

# The ODE states a model({}) body declares with `d/dt()`, in order, then
# the compartments of a `linCmt()` solution, which rxode2 names depot and
# central (depot only when the solution has an absorption rate; an article
# that doses a depot the model lacks fails to render, so listing it here
# changes no result).
.declaredStates <- function(mb) {
  st <- character(0)
  for (i in seq_along(mb)[-1]) {
    x <- mb[[i]]
    if (is.call(x) && length(x) == 3L && .probeIsDdt(x[[2]])) st <- c(st, .ddtStateName(x[[2]]))
  }
  if ("linCmt" %in% all.names(mb)) {
    st <- c(st, "depot", "central")
  }
  unique(st)
}

# The model state each credited dose names, NA where it names none: a name
# must be one of the model's states (see .declaredStates()), and "#<n>" is
# the model's n-th state in rxode2's order.
.articleDoseStates <- function(d, blocks) {
  out <- rep(NA_character_, nrow(d))
  for (m in unique(d$model)) {
    i <- d$model == m
    states <- .declaredStates(blocks[[m]])
    out[i & d$cmt %in% states] <- d$cmt[i & d$cmt %in% states]
    num <- i & !is.na(d$cmt) & startsWith(d$cmt, "#")
    if (any(num)) {
      order <- suppressWarnings(suppressMessages(rxode2::rxModelVars(readModelDb(m))$state))
      k <- as.integer(substring(d$cmt[num], 2L))
      # A number past the last state names none.
      out[num] <- order[match(k, seq_along(order))]
    }
  }
  out
}

# Is `state` one of the comma-separated `dosing` entries?
.inDosing <- function(state, dosing) {
  !is.na(dosing) && state %in% strsplit(dosing, ",", fixed = TRUE)[[1]]
}

# The path of an article, in the first of `dirs` that holds it; NA for an
# article in none of them.
.articlePath <- function(article, dirs) {
  p <- file.path(dirs, paste0(article, ".Rmd"))
  if (any(file.exists(p))) p[file.exists(p)][1] else NA_character_
}

.articlePaths <- function(articles, dirs) {
  vapply(articles, .articlePath, character(1), dirs = dirs, USE.NAMES = FALSE)
}

#' Article doses missing from their models' `dosing`
#'
#' Reads the article each registry model names in its `vignette` (see
#' articleDoseCmts()), from `articleDir` or the vignettes directory above it,
#' and returns each model state an article doses that the model's `dosing`
#' lacks. A model whose `vignette` is NA has no article.
#'
#' @param articleDir The articles directory.
#' @param db The model registry.
#' @param exempt A data frame with columns `model` and `state`: doses that
#'   are not dose targets of that model.
#' @param noArticle Models whose `vignette` names an article that does not
#'   exist. Any other such model is an error, and so is a listed model whose
#'   article exists.
#' @return A list: `gaps`, a data frame with one row per missing model and
#'   state (`article`, `model`, `state`, and one `record` that doses it);
#'   `exempted`, the `exempt` rows the articles do dose; and `unknown`, one
#'   row per article and compartment name written in a dose record that is a
#'   state of no registry model (`article`, `cmt`, `record`), such as a typo
#'   or an observable; and `unreadable`, one row per chunk the reader cannot
#'   take at face value (`article`, `line`, `reason`; see .articleExprs()),
#'   whose doses may be missing from `gaps`.
#' @noRd
articleDoseGaps <- function(articleDir, db, exempt, noArticle = character(0)) {
  blocks <- .modelBlocks()
  named <- db[!is.na(db$vignette), c("name", "vignette")]
  articles <- unique(named$vignette)
  rmds <- .articlePaths(articles, c(articleDir, dirname(articleDir)))
  absent <- named$name[named$vignette %in% articles[is.na(rmds)]]
  if (length(setdiff(absent, noArticle))) {
    stop(
      "model(s) whose `vignette` names no article in ",
      articleDir,
      " or the directory above it: ",
      paste(setdiff(absent, noArticle), collapse = ", "),
      call. = FALSE
    )
  }
  if (length(setdiff(noArticle, absent))) {
    stop(
      "model(s) listed as having no article that are not in the registry or whose article exists: ",
      paste(setdiff(noArticle, absent), collapse = ", "),
      call. = FALSE
    )
  }
  rows <- list()
  unknown <- list()
  unreadable <- list()
  for (j in which(!is.na(rmds))) {
    a <- articles[j]
    d <- articleDoseCmts(rmds[j], named$name[named$vignette == a])
    ur <- attr(d, "unreadable")
    if (length(ur)) {
      unreadable[[a]] <- data.frame(article = a, line = unname(ur), reason = names(ur))
    }
    if (!nrow(d)) {
      next
    }
    d$state <- .articleDoseStates(d, blocks)
    # A name written in the record that the credited model lacks; most are
    # states of another model the article solves, and are dropped below.
    lit <- is.na(d$state) & d$via == "literal" & !is.na(d$cmt) & !startsWith(d$cmt, "#")
    if (any(lit)) {
      unknown[[a]] <- data.frame(article = a, d[lit, c("cmt", "record")])
    }
    d <- d[!is.na(d$state), ]
    missing <- !mapply(.inDosing, d$state, db$dosing[match(d$model, db$name)], USE.NAMES = FALSE)
    if (any(missing)) rows[[a]] <- data.frame(article = a, d[missing, c("model", "state", "record")])
  }
  all <- do.call(
    rbind,
    c(list(data.frame(article = character(0), model = character(0), state = character(0), record = character(0))), rows)
  )
  all <- all[!duplicated(all[, c("model", "state")]), ]
  unknown <- do.call(
    rbind,
    c(list(data.frame(article = character(0), cmt = character(0), record = character(0))), unknown)
  )
  if (nrow(unknown)) {
    unknown <- unknown[!unknown$cmt %in% unlist(lapply(blocks, .declaredStates)), ]
  }
  unknown <- unknown[!duplicated(unknown[, c("article", "cmt")]), ]
  isExempt <- paste(all$model, all$state) %in% paste(exempt$model, exempt$state)
  list(
    gaps = all[!isExempt, ],
    exempted = exempt[paste(exempt$model, exempt$state) %in% paste(all$model, all$state), ],
    unknown = unknown,
    unreadable = do.call(
      rbind,
      c(list(data.frame(article = character(0), line = integer(0), reason = character(0))), unreadable)
    )
  )
}
