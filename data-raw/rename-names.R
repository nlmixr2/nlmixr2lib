# Rename parameters, states, outputs and covariates in model files, by model.
#
#   Rscript data-raw/rename-names.R <map.tsv> [--check]
#
# Run from the package root. `<map.tsv>` is tab-separated with the columns
# `model`, `from` and `to`; `model` is a model name or `*` for every model that
# uses `from`. `--check` reports what would change and writes nothing.
#
# A rename is per model because a short name means different things in
# different papers: `lklag` is a bacterial growth lag in one model and a gut
# transfer rate in another. The map names the `ini()` spelling (`lvd`); the
# spellings that follow from it in that model -- the back-transformed `vd`, the
# random effect `etalvd`, a covariate effect `cov_wt_vd`, a residual error
# `propSd_<output>` -- are found in the model's own symbols and renamed with it.
#
# Only code changes. A name is rewritten where a token IS the name: a symbol, an
# argument name, or a string holding nothing else. Comments, labels and prose
# keep the paper's own symbols, and a unit such as "kg" is never mistaken for a
# parameter.
#
# Every rewritten model file is proved to be the old file with the names
# substituted and nothing else: the old parse tree, with the substitution
# applied to its symbols, argument names and whole-name strings, must be
# identical to the new one, and no new name may already be a different symbol
# of that model. That shows a pure
# renaming. It does not show that rxode2 reads the two files alike where a name
# carries meaning (`linCmt()` reads `cl`, `vc`, `ka` by name), so a model that
# calls `linCmt()` is reported and must be solved before and after.

source("data-raw/name-tools.R", local = TRUE)

randomEffectPrefixes <- c("etaiov_", "etaiov", "eta_", "eta", "iov_", "iov", "kappa_", "bsv_", "bov_")

residualStems <- c("propSd", "addSd", "expSd", "lnormSd", "powSd", "pow", "logitSd", "probitSd", "tbsLambda")

# Names rxode2 gives a meaning of its own. Renaming one, or the back-transform
# of a parameter that happens to share its spelling, changes the model.
reservedNames <- c("t", "time", "tad", "tafd", "tlast", "tfirst", "dosenum", "podo", "newind", "NEWIND", "pi", "linCmt")

isDerivative <- function(x) {
  is.call(x) &&
    length(x) == 3L &&
    identical(x[[1L]], as.name("/")) &&
    identical(x[[2L]], as.name("d")) &&
    is.call(x[[3L]]) &&
    identical(x[[3L]][[1L]], as.name("dt"))
}

readRenameMap <- function(file) {
  map <- utils::read.delim(file, quote = "", stringsAsFactors = FALSE, strip.white = TRUE)
  missing <- setdiff(c("model", "from", "to"), names(map))
  if (length(missing)) {
    stop(file, ": no column(s) ", paste(missing, collapse = ", "))
  }
  map <- unique(map[, c("model", "from", "to")])
  if (nrow(map) == 0L) {
    stop(file, ": no rename rows")
  }
  bad <- !grepl("^[A-Za-z][A-Za-z0-9_.]*$", map$from) | !grepl("^[A-Za-z][A-Za-z0-9_.]*$", map$to)
  if (any(bad)) {
    stop(file, ": not a name: ", paste(unique(c(map$from[bad], map$to[bad])), collapse = ", "))
  }
  if (any(map$from == map$to)) {
    stop(file, ": renamed to itself: ", paste(unique(map$from[map$from == map$to]), collapse = ", "))
  }
  twice <- duplicated(map[, c("model", "from")])
  if (any(twice)) {
    stop(file, ": two targets for one name: ", paste(unique(paste(map$model, map$from)[twice]), collapse = ", "))
  }
  map
}

# Every symbol of a parsed file, calls included.
allSymbols <- function(exprs) {
  unique(unlist(lapply(as.list(exprs), all.names), use.names = FALSE))
}

# `central(0)`: the initial condition of a state. It is written as a call, but
# its head is the state's name and follows a rename of the state.
isInitialCondition <- function(x) {
  is.call(x) && length(x) == 2L && is.name(x[[1L]]) && is.numeric(x[[2L]]) && identical(as.numeric(x[[2L]]), 0)
}

# Calls that only build a vector (`ini()` bounds, a metadata field). A model
# variable of the same spelling, such as a viral clearance `c`, has nothing to do
# with them, and a rename leaves every call head but `state(0)` as written.
vectorCalls <- "c"

# Names used as the head of a call: `f` in `f(depot) <- 0.5`, `exp` in `exp(lcl)`.
callHeads <- function(x) {
  if (is.expression(x) || is.list(x)) {
    return(unique(unlist(lapply(as.list(x), callHeads), use.names = FALSE)))
  }
  if (!is.call(x) || isInitialCondition(x)) {
    return(character())
  }
  head <- if (is.name(x[[1L]])) as.character(x[[1L]]) else callHeads(x[[1L]])
  args <- lapply(as.list(x)[-1L], function(a) if (missing(a)) character() else callHeads(a))
  unique(c(head, unlist(args, use.names = FALSE)))
}

callsLinCmt <- function(exprs) {
  "linCmt" %in% allSymbols(exprs)
}

# Whether a model with `symbols` has a name of its own that is `stem` with some
# of `more` joined to it, on any scale. `more` holds the `_`-separated tokens
# that stand next to the stem in a longer symbol, nearest first, and `side` says
# on which side. `propSd_Cc_unbound` is then the error of the output
# `Cc_unbound`, not of `Cc` in a stratum `unbound`, and `cov_wt_v_central` is an
# effect on `v_central`, not on `central`. `isOwn` says whether a symbol is a
# name in its own right (a parameter, a state, an output): the factor
# `wt_cl <- (WT / 70)^cov_wt_cl` is not, and does not claim `cov_wt_cl`.
ownsLongerName <- function(stem, more, side, symbols, isOwn) {
  for (k in seq_along(more)) {
    joined <- if (side == "after") {
      paste(c(stem, more[seq_len(k)]), collapse = "_")
    } else {
      paste(c(rev(more[seq_len(k)]), stem), collapse = "_")
    }
    forms <- unique(c(joined, bareName(joined)[["bare"]]))
    present <- intersect(c(forms, outer(transformPrefixes, forms, paste0)), symbols)
    if (any(vapply(present, isOwn, NA))) {
      return(TRUE)
    }
  }
  FALSE
}

underscoreTokens <- function(x) {
  strsplit(x, "_", fixed = TRUE)[[1L]]
}

isAnySymbol <- function(name) {
  TRUE
}

# The token pairs one map row implies in a model whose symbols are `symbols`.
# `isOwn` is ownsLongerName()'s; by default every symbol counts. `takesEffects`
# is FALSE for a state or an output, which no covariate effect is written on:
# `cov_wt_v_csf` beside the state `csf` belongs to the computed volume `v_csf`.
derivedPairs <- function(from, to, symbols, isOwn = isAnySymbol, takesEffects = TRUE) {
  old <- bareName(from)
  new <- bareName(to)
  stems <- list(c(from, to))
  if (old[["prefix"]] == new[["prefix"]] && nzchar(old[["prefix"]])) {
    stems <- c(stems, list(c(old[["bare"]], new[["bare"]])))
  }
  pairs <- list()
  for (st in stems) {
    if (st[[1L]] %in% symbols) {
      pairs <- c(pairs, list(st))
    }
    # A random effect, and one per occasion: `etaiov_cl_1`, `etaiov_cl_2`.
    for (p in randomEffectPrefixes) {
      lead <- paste0(p, st[[1L]])
      hit <- symbols[symbols == lead | (startsWith(symbols, paste0(lead, "_")) & grepl("_[0-9]+$", symbols))]
      for (h in hit) {
        rest <- substring(h, nchar(lead) + 1L)
        numbered <- grepl("^_[0-9]+$", rest)
        if (!nzchar(rest) || (numbered && !ownsLongerName(st[[1L]], substring(rest, 2L), "after", symbols, isOwn))) {
          pairs <- c(pairs, list(c(h, paste0(p, st[[2L]], rest))))
        }
      }
    }
    for (r in residualStems) {
      lead <- paste0(r, "_", st[[1L]])
      for (h in symbols[symbols == lead | startsWith(symbols, paste0(lead, "_"))]) {
        rest <- substring(h, nchar(lead) + 1L)
        if (
          !nzchar(rest) || !ownsLongerName(st[[1L]], underscoreTokens(substring(rest, 2L)), "after", symbols, isOwn)
        ) {
          pairs <- c(pairs, list(c(h, paste0(r, "_", st[[2L]], rest))))
        }
      }
    }
  }
  # A covariate effect is written on the back-transformed name (`cov_wt_vd`) or,
  # for an additive shift of the log, on the `ini()` spelling (`cov_form_sol_lvd`).
  for (st in stems[takesEffects]) {
    for (e in grep(paste0("^(eta)?l?cov_.+_", gsub(".", "[.]", st[[1L]], fixed = TRUE), "$"), symbols, value = TRUE)) {
      lead <- substring(e, 1L, nchar(e) - nchar(st[[1L]]))
      before <- underscoreTokens(sub("^(eta)?l?cov_", "", sub("_$", "", lead)))
      if (!ownsLongerName(st[[1L]], rev(before), "before", symbols, isOwn)) {
        pairs <- c(pairs, list(c(e, paste0(lead, st[[2L]]))))
      }
    }
  }
  out <- unique(do.call(rbind, pairs))
  if (is.null(out)) {
    return(data.frame(old = character(), new = character(), stringsAsFactors = FALSE))
  }
  data.frame(old = out[, 1L], new = out[, 2L], stringsAsFactors = FALSE)
}

# One target per old name. Where two map rows reach the same symbol, the row with
# the longer name owns it: `addSd_Cfree_m1` is the error of the output `Cfree_m1`,
# not the error of `Cfree` at a level `m1`. `pairs` carries the row's name in
# `source`; a tie between different targets is left in for the caller to refuse.
mostSpecificPairs <- function(pairs) {
  pairs <- unique(pairs)
  longest <- ave(nchar(pairs$source), pairs$old, FUN = max)
  unique(pairs[nchar(pairs$source) == longest, c("old", "new")])
}

# Symbols that contain a renamed name as a whole `_`-separated run and are not
# themselves renamed: `lvd_female` beside `lvd`. They are reported, not guessed.
relatedSymbols <- function(pairs, symbols) {
  left <- setdiff(symbols, pairs$old)
  hit <- vapply(
    left,
    function(s) any(vapply(pairs$old, function(o) grepl(paste0("(^|_)", o, "(_|$)"), s), NA)),
    NA
  )
  left[hit]
}

# A name for a name: `x` where it is exactly an old name, unchanged otherwise.
renameWhole <- function(x, pairs) {
  hit <- match(x, pairs$old)
  ifelse(is.na(hit), x, pairs$new[hit])
}

# Lines of R code with the pairs applied to its name tokens.
#
# Only a token that IS the name changes: a symbol, an argument or list-element
# name, or a string that holds nothing but the name (`cmt = "depot"`,
# `c("lklag")`). A comment, a label, a description and any other prose are left
# alone, because a short name is also a word there: `lkg` back-transforms to
# `kg`, and the unit in "(L/kg)" is not that parameter. The paper's own symbol
# in a label or a table comment is provenance and stays as the paper wrote it.
renameRCode <- function(lines, pairs) {
  pd <- utils::getParseData(parse(text = lines, keep.source = TRUE))
  # Nothing but blank lines: no token to rename.
  if (is.null(pd) || nrow(pd) == 0L) {
    return(lines)
  }
  pd <- pd[pd$terminal, ]
  pd <- pd[order(pd$line1, pd$col1), ]
  isName <- pd$token %in% c("SYMBOL", "SYMBOL_SUB", "SYMBOL_FORMALS")
  following <- c(pd$text[-1L], "")
  afterThat <- c(following[-1L], "")
  derivative <- isName & pd$text == "d" & following == "/" & afterThat == "dt"
  isString <- pd$token == "STR_CONST" & pd$line1 == pd$line2
  # The head of `state(0)` is the state.
  third <- c(afterThat[-1L], "")
  initial <- pd$token == "SYMBOL_FUNCTION_CALL" & following == "(" & afterThat == "0" & third == ")"
  isName <- isName | initial
  target <- ifelse(isName & !derivative, pd$text, NA_character_)
  # A name written in backticks (`c`, to reach a column that shares the name of
  # a function) is that name; the new one is written without them.
  quoted <- !is.na(target) & nchar(target) > 2L & startsWith(target, "`") & endsWith(target, "`")
  target[quoted] <- substring(target[quoted], 2L, nchar(target[quoted]) - 1L)
  target[isString] <- substring(pd$text[isString], 2L, nchar(pd$text[isString]) - 1L)
  hit <- match(target, pairs$old)
  # Right to left, so that a replacement does not move the tokens before it.
  for (i in rev(which(!is.na(hit)))) {
    line <- pd$line1[[i]]
    if (substring(lines[[line]], pd$col1[[i]], pd$col2[[i]]) != pd$text[[i]]) {
      stop("line ", line, ": the parser's columns do not locate `", pd$text[[i]], "` (a tab or a non-ASCII character?)")
    }
    new <- pairs$new[[hit[[i]]]]
    if (isString[[i]]) {
      quote <- substring(pd$text[[i]], 1L, 1L)
      new <- paste0(quote, new, quote)
    }
    lines[[line]] <- paste0(
      substring(lines[[line]], 1L, pd$col1[[i]] - 1L),
      new,
      substring(lines[[line]], pd$col2[[i]] + 1L)
    )
  }
  lines
}

splitLines <- function(text) {
  lines <- strsplit(text, "\n", fixed = TRUE)[[1L]]
  if (endsWith(text, "\n")) c(lines, "") else lines
}

renameRText <- function(text, pairs) {
  paste(renameRCode(splitLines(text), pairs), collapse = "\n")
}

# Inline R in prose (`r expr`), renamed as code. A span that does not parse is
# left as written.
renameInline <- function(line, pairs) {
  at <- gregexpr("`r [^`]+`", line)
  spans <- regmatches(line, at)[[1L]]
  for (k in seq_along(spans)) {
    code <- substring(spans[[k]], 4L, nchar(spans[[k]]) - 1L)
    renamed <- tryCatch(renameRCode(code, pairs), error = function(e) code)
    spans[[k]] <- paste0("`r ", renamed, "`")
  }
  regmatches(line, at) <- list(spans)
  line
}

# A prose line with each inline code span that holds nothing but an old name
# renamed. `pattern` (spanPattern()) finds them all in one pass, so a map that
# swaps two names swaps them here too.
renameSpans <- function(line, pairs, pattern) {
  at <- gregexpr(pattern, line)
  spans <- regmatches(line, at)[[1L]]
  if (!length(spans)) {
    return(line)
  }
  regmatches(line, at) <- list(paste0("`", renameWhole(substring(spans, 2L, nchar(spans) - 1L), pairs), "`"))
  line
}

# NULL when there is nothing to look for.
spanPattern <- function(pairs) {
  if (!nrow(pairs)) {
    return(NULL)
  }
  paste0("`(", paste(gsub(".", "[.]", pairs$old, fixed = TRUE), collapse = "|"), ")`")
}

# An article with the pairs applied to its R chunks, token by token as for a
# model file, and to inline code spans that hold nothing but a name. Running
# prose and fenced blocks that are not R chunks are left alone. `unparsed`
# counts the R chunks that could not be parsed and were therefore not touched.
renameRmd <- function(text, pairs) {
  lines <- splitLines(text)
  fence <- grepl("^[ \t]*```", lines)
  opensR <- grepl("^[ \t]*```+[ \t]*\\{r[ ,}]", lines)
  unparsed <- 0L
  inside <- "prose"
  start <- 0L
  pattern <- spanPattern(pairs)
  for (i in seq_along(lines)) {
    if (inside == "prose") {
      if (opensR[[i]]) {
        inside <- "r"
        start <- i + 1L
      } else if (fence[[i]]) {
        inside <- "other"
      } else if (!is.null(pattern)) {
        lines[[i]] <- renameInline(renameSpans(lines[[i]], pairs, pattern), pairs)
      }
    } else if (fence[[i]]) {
      if (inside == "r" && i > start) {
        chunk <- seq.int(start, i - 1L)
        renamed <- tryCatch(renameRCode(lines[chunk], pairs), error = function(e) NULL)
        if (is.null(renamed)) {
          unparsed <- unparsed + 1L
        } else {
          lines[chunk] <- renamed
        }
      }
      inside <- "prose"
    }
  }
  list(text = paste(lines, collapse = "\n"), unparsed = unparsed)
}

# `x` with the pairs applied to its symbols, to its argument names and to the
# strings that hold nothing but a name: what renameRCode() does to the text.
substituteNames <- function(x, pairs) {
  if (is.name(x)) {
    hit <- match(as.character(x), pairs$old)
    return(if (is.na(hit)) x else as.name(pairs$new[[hit]]))
  }
  if (is.character(x)) {
    out <- renameWhole(x, pairs)
    attributes(out) <- attributes(x)
    if (!is.null(names(x))) {
      names(out) <- renameWhole(names(x), pairs)
    }
    return(out)
  }
  if (isDerivative(x)) {
    return(as.call(list(x[[1L]], x[[2L]], substituteNames(x[[3L]], pairs))))
  }
  if (isInitialCondition(x)) {
    return(as.call(list(substituteNames(x[[1L]], pairs), x[[2L]])))
  }
  if (is.call(x) || is.pairlist(x) || is.list(x) || is.expression(x)) {
    out <- lapply(as.list(x), function(e) if (missing(e)) quote(expr = ) else substituteNames(e, pairs))
    if (!is.null(names(x))) {
      names(out) <- renameWhole(names(x), pairs)
    }
    if (is.call(x)) {
      # The head of a call is not a variable: renameRCode() leaves it as
      # written, apart from `state(0)` above.
      if (is.name(x[[1L]])) {
        out[[1L]] <- x[[1L]]
      }
      return(as.call(out))
    }
    if (is.pairlist(x)) {
      return(as.pairlist(out))
    }
    if (is.expression(x)) {
      return(as.expression(out))
    }
    return(out)
  }
  x
}

writeText <- function(text, file) {
  con <- file(file, "wb")
  on.exit(close(con))
  writeBin(charToRaw(enc2utf8(text)), con)
}

# Whether `name` is bound by the model file as a parameter, a random effect, a
# state or an output, and not only as a variable its equations compute.
isOwnName <- function(text, name) {
  !kindOf(text, name) %in% c("model variable", "covariate")
}

# The rename of one model: the pairs, the rewritten text, and why it may not be
# applied. `problems` empty means the rewritten file is the old one renamed.
planModel <- function(file, rows) {
  text <- readText(file)
  exprs <- parse(text = text, keep.source = FALSE)
  symbols <- allSymbols(exprs)
  absent <- setdiff(rows$from, symbols)
  # A derived spelling is looked for among the variables only. rxode2 reads
  # `f(depot)`, `alag(depot)`, `rate(depot)` and `dur(depot)` by the name of the
  # call, so renaming `logitf` must not take the call `f(...)` with it.
  called <- callHeads(exprs)
  variables <- unique(unlist(lapply(as.list(exprs), all.vars), use.names = FALSE))
  pairs <- mostSpecificPairs(do.call(
    rbind,
    Map(
      function(from, to) {
        derived <- derivedPairs(
          from,
          to,
          union(variables, rows$from),
          isOwn = function(name) isOwnName(text, name),
          takesEffects = !kindOf(text, from) %in% c("state", "output")
        )
        cbind(derived, source = rep(from, nrow(derived)), stringsAsFactors = FALSE)
      },
      rows$from,
      rows$to
    )
  ))
  problems <- character()
  reserved <- intersect(pairs$old, reservedNames)
  if (length(reserved)) {
    problems <- c(problems, paste("a name rxode2 reserves:", paste(reserved, collapse = ", ")))
  }
  renamedCalls <- setdiff(intersect(pairs$old, called), vectorCalls)
  if (length(renamedCalls)) {
    problems <- c(problems, paste("also the name of a call:", paste(renamedCalls, collapse = ", ")))
  }
  if (length(absent)) {
    problems <- c(problems, paste("not a symbol of the model:", paste(absent, collapse = ", ")))
  }
  if (anyDuplicated(pairs$old)) {
    problems <- c(problems, paste("two targets for:", paste(unique(pairs$old[duplicated(pairs$old)]), collapse = ", ")))
  }
  clash <- intersect(pairs$new, setdiff(symbols, pairs$old))
  if (length(clash)) {
    problems <- c(problems, paste("already a symbol of the model:", paste(clash, collapse = ", ")))
  }
  if (anyDuplicated(pairs$new)) {
    problems <- c(
      problems,
      paste("two names become:", paste(unique(pairs$new[duplicated(pairs$new)]), collapse = ", "))
    )
  }
  newText <- renameRText(text, pairs)
  if (!length(problems)) {
    renamed <- parse(text = newText, keep.source = FALSE)
    if (!identical(as.list(renamed), as.list(substituteNames(exprs, pairs)))) {
      problems <- c(problems, "the rewritten file is not the old file with the names substituted")
    }
  }
  list(
    file = file,
    pairs = pairs,
    text = newText,
    problems = problems,
    related = relatedSymbols(pairs, symbols),
    linCmt = callsLinCmt(exprs)
  )
}

# Names that mean something of their own in an article's analysis code: the
# columns of an event table and of rxSolve() output, and the parameters PKNCA
# computes (`tmax`, `cmax`, `half.life`). A model parameter that back-transforms
# to one of these spellings is renamed in the model, but the same token in the
# article is the analysis name far more often than the parameter, so it is left
# alone there, and in the model's test file, and the file is reported for a
# look.
articleProtectedNames <- function() {
  pknca <- if (requireNamespace("PKNCA", quietly = TRUE)) names(PKNCA::get.interval.cols()) else character()
  unique(c(
    pknca,
    c("tmax", "cmax", "cmin", "tlast", "auclast", "aucinf", "cav", "ctrough", "start", "end"),
    c(
      "id",
      "time",
      "amt",
      "evid",
      "cmt",
      "dv",
      "DV",
      "dose",
      "addl",
      "ii",
      "ss",
      "rate",
      "dur",
      "tad",
      "sim",
      "ipred",
      "pred"
    ),
    # What `$` reads from an rxode2 model: `mod$theta` is its estimates, not a
    # parameter called `theta`.
    c("theta", "omega", "sigma", "state", "lhs", "params")
  ))
}

# The article each model is documented in, from the model registry, which is
# the only record of an article shared by several models. A model the registry
# does not know (or a tree without one) has the article that carries its name.
# The `vignette` a model file names, NA when it names none.
modelFileArticle <- function(file) {
  text <- readText(file)
  hit <- regmatches(text, regexpr("(?m)^\\s*vignette\\s*<-\\s*[\"'][^\"']+[\"']", text, perl = TRUE))
  if (!length(hit)) {
    return(NA_character_)
  }
  sub("^.*[\"']([^\"']+)[\"']$", "\\1", hit)
}

# The article of each model: from the registry, and from the model file for a
# model the registry does not list yet (one merged or added since it was built).
modelArticles <- function(root) {
  rda <- file.path(root, "data", "modeldb.rda")
  known <- character()
  if (file.exists(rda)) {
    env <- new.env()
    load(rda, envir = env)
    db <- env$modeldb
    known <- stats::setNames(db$vignette, db$name)[!is.na(db$vignette)]
  }
  files <- modelFiles(file.path(root, "inst", "modeldb"))
  unlisted <- files[setdiff(names(files), names(known))]
  fromFiles <- vapply(unlisted, modelFileArticle, character(1))
  c(known, fromFiles[!is.na(fromFiles)])
}

ownArticle <- function(model, articleOf) {
  if (model %in% names(articleOf)) articleOf[[model]] else model
}

# Apply `pairs` to an article or a test file. "changed", "same", or "unparsed"
# for an article with an R chunk that does not parse: rewriting its other
# chunks alone would leave it inconsistent.
rewriteCompanion <- function(file, pairs, write) {
  old <- readText(file)
  if (endsWith(file, ".Rmd")) {
    res <- renameRmd(old, pairs)
    if (res$unparsed > 0L) {
      return("unparsed")
    }
    new <- res$text
  } else {
    new <- renameRText(old, pairs)
  }
  if (identical(old, new)) {
    return("same")
  }
  if (write) {
    writeText(new, file)
  }
  "changed"
}

# `pairs` without the names that mean something of their own in analysis code
# (`protected`), and whether `text` uses one of those as a token, which is then
# left for a person to look at.
analysisSafePairs <- function(pairs, protected, text) {
  ambiguous <- pairs$old %in% protected
  list(
    pairs = pairs[!ambiguous, , drop = FALSE],
    held = any(vapply(pairs$old[ambiguous], function(o) grepl(tokenRegex(o), text, perl = TRUE), NA))
  )
}

# Rewrite the files that belong to the planned models and to nothing else.
#
# An article is rewritten only when it is the planned model's own, and, where
# several models share it, only when every one of them that uses a renamed name
# is renamed the same way: otherwise a name in the article would mean two
# things. An article that merely mentions a planned model is never rewritten,
# because a name in its text belongs to its own model; such files are returned
# so that a person can look.
renameCompanions <- function(plans, root, write) {
  articleOf <- modelArticles(root)
  files <- modelFiles(file.path(root, "inst", "modeldb"))
  articles <- list.files(file.path(root, "vignettes"), pattern = "[.]Rmd$", recursive = TRUE, full.names = TRUE)
  names(articles) <- sub("[.]Rmd$", "", basename(articles))
  tests <- file.path(root, "tests", "testthat", paste0("test-", names(plans), ".R"))
  names(tests) <- names(plans)
  changed <- character()
  skipped <- character()
  held <- character()
  protected <- articleProtectedNames()
  planned <- vapply(names(plans), ownArticle, "", articleOf = articleOf)
  for (a in intersect(unique(planned), names(articles))) {
    owners <- union(names(planned)[planned == a], names(articleOf)[articleOf == a])
    pairs <- unique(do.call(rbind, lapply(plans[intersect(owners, names(plans))], `[[`, "pairs")))
    # Besides the models the registry files under this article, any model the
    # article names in quotes (`readModelDb("Other_2020_drug")`) may be solved
    # in it, and a name of that model in the article's code must not change.
    text <- readText(articles[[a]])
    quoted <- unique(unlist(regmatches(text, gregexpr("(?<=[\"'])[A-Za-z][A-Za-z0-9_.]*(?=[\"'])", text, perl = TRUE))))
    others <- setdiff(intersect(union(owners, quoted), names(files)), names(plans))
    shared <- vapply(
      others,
      function(m) any(pairs$old %in% allSymbols(parse(files[[m]], keep.source = FALSE))),
      NA
    )
    if (anyDuplicated(pairs$old) || any(shared)) {
      skipped <- c(skipped, articles[[a]])
    } else {
      safe <- analysisSafePairs(pairs, protected, text)
      if (safe$held) {
        held <- c(held, articles[[a]])
      }
      status <- rewriteCompanion(articles[[a]], safe$pairs, write)
      if (status == "changed") {
        changed <- c(changed, articles[[a]])
      } else if (status == "unparsed") {
        skipped <- c(skipped, articles[[a]])
      }
    }
  }
  for (m in names(plans)[file.exists(tests)]) {
    safe <- analysisSafePairs(plans[[m]]$pairs, protected, readText(tests[[m]]))
    if (safe$held) {
      held <- c(held, tests[[m]])
    }
    if (rewriteCompanion(tests[[m]], safe$pairs, write) == "changed") {
      changed <- c(changed, tests[[m]])
    }
  }
  old <- unique(unlist(lapply(plans, function(p) p$pairs$old)))
  mentions <- setdiff(articles, c(changed, skipped))
  mentions <- mentions[vapply(
    mentions,
    function(f) {
      text <- readText(f)
      any(vapply(names(plans), function(m) grepl(tokenRegex(m), text, perl = TRUE), NA)) &&
        any(vapply(old, function(o) grepl(tokenRegex(o), text, perl = TRUE), NA))
    },
    NA
  )]
  list(changed = changed, skipped = skipped, held = unique(held), mentions = unname(mentions))
}

renameNames <- function(map, write = TRUE, root = ".") {
  files <- modelFiles(file.path(root, "inst", "modeldb"))
  every <- map[map$model == "*", , drop = FALSE]
  named <- map[map$model != "*", , drop = FALSE]
  unknown <- setdiff(named$model, names(files))
  if (length(unknown)) {
    stop("no such model: ", paste(unknown, collapse = ", "))
  }
  if (nrow(every)) {
    for (m in names(files)) {
      symbols <- allSymbols(parse(files[[m]], keep.source = FALSE))
      hit <- every[every$from %in% symbols & !every$from %in% named$from[named$model == m], , drop = FALSE]
      if (nrow(hit)) {
        named <- rbind(named, data.frame(model = m, from = hit$from, to = hit$to, stringsAsFactors = FALSE))
      }
    }
  }
  plans <- lapply(split(named, named$model), function(rows) planModel(files[[rows$model[[1L]]]], rows))
  failed <- Filter(function(p) length(p$problems) > 0L, plans)
  for (m in names(failed)) {
    message(m, ": ", paste(failed[[m]]$problems, collapse = "; "))
  }
  if (length(failed)) {
    stop(length(failed), " model(s) cannot be renamed as mapped; nothing was written")
  }
  for (m in names(plans)) {
    p <- plans[[m]]
    if (write) {
      writeText(p$text, p$file)
    }
    message(
      m,
      ": ",
      paste(paste(p$pairs$old, p$pairs$new, sep = " -> "), collapse = ", "),
      if (length(p$related)) paste0(" | related, not renamed: ", paste(p$related, collapse = ", ")),
      if (p$linCmt) " | calls linCmt(): solve before and after"
    )
  }
  companions <- renameCompanions(plans, root, write)
  for (f in companions$skipped) {
    message("not rewritten (shared with a model that keeps the name, or a chunk does not parse): ", f)
  }
  for (f in companions$held) {
    message("an analysis-column name was left alone in the article or test; check whether it meant the parameter: ", f)
  }
  for (f in companions$mentions) {
    message("mentions a renamed model and an old name, left alone: ", f)
  }
  invisible(c(
    list(plans = plans, changed = unique(c(vapply(plans, `[[`, "", "file"), companions$changed))),
    companions[c("skipped", "held", "mentions")]
  ))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  mapFile <- setdiff(args, "--check")
  if (length(mapFile) != 1L) {
    stop("usage: Rscript data-raw/rename-names.R <map.tsv> [--check]")
  }
  res <- renameNames(readRenameMap(mapFile), write = !"--check" %in% args)
  message(length(res$plans), " model(s), ", length(res$changed), " file(s)", if ("--check" %in% args) " would change")
}
