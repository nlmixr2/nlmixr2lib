# The model library as the tests that sweep it read it: each file read and
# parsed once per test process, however many tests ask.
#
# A question about names, assignments or calls is asked of the parsed code
# (.modelExprs(), .modelBlocks()). A question about how a file is written --
# its comments, or the layout of a line -- is asked of .modelLines(), all the
# lines of the library in one vector: a regex over that vector takes a second
# or two, and the same regex called once per line takes minutes.

.modelSourceCache <- new.env(parent = emptyenv())

.modelDbRoot <- function() {
  root <- system.file("modeldb", package = "nlmixr2lib")
  if (!nzchar(root) || !dir.exists(root)) {
    stop("the modeldb sources of nlmixr2lib are not installed", call. = FALSE)
  }
  root
}

# Every model file, parsed, named by model (see .parseModelFiles()).
.modelExprs <- function() {
  if (is.null(.modelSourceCache$exprs)) {
    .modelSourceCache$exprs <- .parseModelFiles(.modelDbRoot())
  }
  .modelSourceCache$exprs
}

# The model({}) body of every model, named by model.
.modelBlocks <- function() {
  if (is.null(.modelSourceCache$blocks)) {
    ex <- .modelExprs()
    .modelSourceCache$blocks <- lapply(stats::setNames(names(ex), names(ex)), function(nm) {
      .modelFileBlock(ex[[nm]], "model")
    })
  }
  .modelSourceCache$blocks
}

# The fixed effects every model assigns in ini(), one row per model and name.
.modelIniNames <- function() {
  if (is.null(.modelSourceCache$iniNames)) {
    .modelSourceCache$iniNames <- .iniAssignedNames(.modelExprs())
  }
  .modelSourceCache$iniNames
}

# Every line of every model file: `text`, with the `model` it is from and its
# `line` number there, as parallel vectors.
.modelLines <- function() {
  if (is.null(.modelSourceCache$lines)) {
    files <- list.files(.modelDbRoot(), pattern = "[.]R$", recursive = TRUE, full.names = TRUE)
    lines <- lapply(files, readLines, warn = FALSE)
    .modelSourceCache$lines <- list(
      text = unlist(lines, use.names = FALSE),
      model = rep(sub("[.]R$", "", basename(files)), lengths(lines)),
      line = sequence(lengths(lines))
    )
  }
  .modelSourceCache$lines
}

# The lines of .modelLines() that hold every one of `strings`, in the same
# form. A fixed-string search costs a small part of what a regex does, so a
# sweep narrows the library with it before matching its pattern.
.modelLinesWith <- function(strings) {
  ln <- .modelLines()
  i <- seq_along(ln$text)
  for (s in strings) {
    i <- i[grepl(s, ln$text[i], fixed = TRUE)]
  }
  lapply(ln, `[`, i)
}

# The line that opens the block `block` in each model, named by model.
.modelBlockStart <- function(block) {
  ln <- .modelLines()
  i <- grep(paste0("^\\s*", block, "\\(\\{"), ln$text, perl = TRUE)
  i <- i[!duplicated(ln$model[i])]
  stats::setNames(ln$line[i], ln$model[i])
}

# Which of `names` each model assigns in ini() or model(), one row per model
# and name. all.names() rules out the models that never write one of them, so
# only the few left are walked.
.modelAssignedNames <- function(names, exprs = .modelExprs()) {
  ex <- Filter(function(x) any(names %in% all.names(x)), exprs)
  found <- lapply(ex, function(x) {
    assigned <- lapply(c("ini", "model"), function(b) .assignedNamesIn(.modelFileBlock(x, b)))
    intersect(names, unlist(assigned))
  })
  data.frame(
    model = rep(as.character(base::names(ex)), lengths(found)),
    name = as.character(unlist(found, use.names = FALSE))
  )
}

# The lines of `ln` (see .modelLines()), as "<model>:<line>", whose trailing
# comment rxode2 would promote into a label it cannot parse: inside ini(), not
# a whole-line comment, no label() of its own, and a double quote after the
# first `#` that is not inside a string.
.promotedQuoteLines <- function(ln) {
  i <- grep('^[^"#]*(?:"[^"]*"[^"#]*)*+#.*"', ln$text, perl = TRUE)
  i <- i[!grepl("^\\s*#", ln$text[i]) & !grepl("label(", ln$text[i], fixed = TRUE)]
  opens <- grep("^\\s*(ini|model)\\(\\{", ln$text)
  isIni <- grepl("^\\s*ini", ln$text[opens])
  last <- findInterval(i, opens)
  inIni <- last > 0L & opens[pmax(last, 1L)] != i
  inIni[inIni] <- isIni[last[inIni]] & ln$model[opens[last[inIni]]] == ln$model[i[inIni]]
  paste0(ln$model[i[inIni]], ":", ln$line[i[inIni]], recycle0 = TRUE)
}

# A literal number, with or without a minus sign, or NA.
.literalNumber <- function(e) {
  if (is.call(e) && length(e) == 2L && identical(e[[1L]], as.name("-"))) {
    return(if (is.numeric(e[[2L]])) -e[[2L]] else NA_real_)
  }
  if (is.numeric(e)) e else NA_real_
}

# The estimate a literal logit-scale initial value states -- a number, or
# logit() of one inside (0, 1) -- or NA.
.logitLiteral <- function(x) {
  if (is.call(x) && identical(x[[1L]], as.name("logit")) && length(x) == 2L) {
    p <- .literalNumber(x[[2L]])
    return(if (is.na(p) || p <= 0 || p >= 1) NA_real_ else stats::qlogis(p))
  }
  .literalNumber(x)
}

# The logit-scale parameters of an ini({}) body whose label states a
# proportion that neither the estimate nor its negative back-transforms to.
.logitLabelOffenders <- function(ini) {
  st <- as.list(ini)
  out <- character(0)
  for (i in seq_along(st)[-1L]) {
    e <- st[[i]]
    isAssign <- is.call(e) && identical(e[[1L]], as.name("<-")) && is.name(e[[2L]])
    nm <- if (isAssign) as.character(e[[2L]]) else ""
    if (!grepl("logit", nm, ignore.case = TRUE) || startsWith(nm, "eta") || i == length(st)) {
      next
    }
    est <- .logitLiteral(e[[3L]])
    lab <- st[[i + 1L]]
    if (is.na(est) || !is.call(lab) || !identical(lab[[1L]], as.name("label"))) {
      next
    }
    docs <- .labelDocumentedProportions(lab[[2L]])
    docs <- docs[abs(docs - est) > 1e-9]
    back <- c(.expit(est), .expit(-est))
    if (length(docs) && !any(abs(outer(back, docs, `-`)) <= 0.005)) {
      out <- c(out, sprintf("%s = %g -> expit %.4f / %.4f, label says %s", nm, est, back[1], back[2], toString(docs)))
    }
  }
  out
}
