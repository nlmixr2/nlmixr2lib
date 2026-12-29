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
# Every rewritten model file is proved to be the old file with the names
# substituted and nothing else: the old parse tree, with the substitution
# applied to its symbols and strings, must be identical to the new one, and no
# new name may already be a different symbol of that model. That shows a pure
# renaming. It does not show that rxode2 reads the two files alike where a name
# carries meaning (`linCmt()` reads `cl`, `vc`, `ka` by name), so a model that
# calls `linCmt()` is reported and must be solved before and after.

transformPrefixes <- c("logit", "probit", "l")

randomEffectPrefixes <- c("etaiov_", "etaiov", "eta_", "eta", "iov_", "iov", "kappa_", "bsv_", "bov_")

residualStems <- c("propSd", "addSd", "expSd", "lnormSd", "powSd", "pow", "logitSd", "probitSd", "tbsLambda")

tokenRegex <- function(name) {
  paste0("(?<![A-Za-z0-9_.])", gsub(".", "[.]", name, fixed = TRUE), "(?![A-Za-z0-9_])")
}

# `vd` of `lvd`, or the name itself when it carries no transform prefix.
bareName <- function(name) {
  for (p in transformPrefixes) {
    if (startsWith(name, p) && nchar(name) > nchar(p)) {
      return(c(prefix = p, bare = substring(name, nchar(p) + 1L)))
    }
  }
  c(prefix = "", bare = name)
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

modelFiles <- function(root = "inst/modeldb") {
  files <- list.files(root, pattern = "[.]R$", recursive = TRUE, full.names = TRUE)
  stats::setNames(files, sub("[.]R$", "", basename(files)))
}

# Every symbol of a parsed file, calls included.
allSymbols <- function(exprs) {
  unique(unlist(lapply(as.list(exprs), all.names), use.names = FALSE))
}

callsLinCmt <- function(exprs) {
  "linCmt" %in% allSymbols(exprs)
}

# The token pairs one map row implies in a model whose symbols are `symbols`.
derivedPairs <- function(from, to, symbols) {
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
    for (p in randomEffectPrefixes) {
      if (paste0(p, st[[1L]]) %in% symbols) {
        pairs <- c(pairs, list(paste0(p, st)))
      }
    }
    for (r in residualStems) {
      hit <- symbols[startsWith(symbols, paste0(r, "_", st[[1L]], "_")) | symbols == paste0(r, "_", st[[1L]])]
      for (h in hit) {
        pairs <- c(pairs, list(c(h, paste0(r, "_", st[[2L]], substring(h, nchar(r) + nchar(st[[1L]]) + 2L)))))
      }
    }
  }
  # A covariate effect is written on the back-transformed name (`cov_wt_vd`) or,
  # for an additive shift of the log, on the `ini()` spelling (`cov_form_sol_lvd`).
  for (st in stems) {
    for (e in grep(paste0("^(eta)?l?cov_.+_", st[[1L]], "$"), symbols, value = TRUE)) {
      pairs <- c(pairs, list(c(e, paste0(substring(e, 1L, nchar(e) - nchar(st[[1L]])), st[[2L]]))))
    }
  }
  out <- unique(do.call(rbind, pairs))
  if (is.null(out)) {
    return(data.frame(old = character(), new = character(), stringsAsFactors = FALSE))
  }
  data.frame(old = out[, 1L], new = out[, 2L], stringsAsFactors = FALSE)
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

renameText <- function(text, pairs) {
  # Longest first, so that `etalvd` is rewritten before `lvd` could match
  # inside nothing it should not: the token boundaries already prevent that,
  # and the order makes the result independent of the map's row order.
  pairs <- pairs[order(nchar(pairs$old), decreasing = TRUE), ]
  for (i in seq_len(nrow(pairs))) {
    text <- gsub(tokenRegex(pairs$old[[i]]), pairs$new[[i]], text, perl = TRUE)
  }
  text
}

# `x` with the pairs applied to its symbols and to the text of its strings.
substituteNames <- function(x, pairs) {
  if (is.name(x)) {
    hit <- match(as.character(x), pairs$old)
    return(if (is.na(hit)) x else as.name(pairs$new[[hit]]))
  }
  if (is.character(x)) {
    out <- renameText(x, pairs)
    attributes(out) <- attributes(x)
    if (!is.null(names(x))) {
      names(out) <- renameText(names(x), pairs)
    }
    return(out)
  }
  if (is.call(x) || is.pairlist(x) || is.list(x) || is.expression(x)) {
    out <- lapply(as.list(x), function(e) if (missing(e)) quote(expr = ) else substituteNames(e, pairs))
    if (!is.null(names(x))) {
      names(out) <- renameText(names(x), pairs)
    }
    if (is.call(x)) {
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

readText <- function(file) {
  text <- readChar(file, file.size(file), useBytes = TRUE)
  Encoding(text) <- "UTF-8"
  text
}

writeText <- function(text, file) {
  con <- file(file, "wb")
  on.exit(close(con))
  writeBin(charToRaw(enc2utf8(text)), con)
}

# The rename of one model: the pairs, the rewritten text, and why it may not be
# applied. `problems` empty means the rewritten file is the old one renamed.
planModel <- function(file, rows) {
  text <- readText(file)
  exprs <- parse(text = text, keep.source = FALSE)
  symbols <- allSymbols(exprs)
  absent <- setdiff(rows$from, symbols)
  pairs <- unique(do.call(rbind, Map(derivedPairs, rows$from, rows$to, MoreArgs = list(symbols = symbols))))
  problems <- character()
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
  newText <- renameText(text, pairs)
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

# The article each model is documented in, from the model registry, which is
# the only record of an article shared by several models. A model the registry
# does not know (or a tree without one) has the article that carries its name.
modelArticles <- function(root) {
  rda <- file.path(root, "data", "modeldb.rda")
  if (!file.exists(rda)) {
    return(character())
  }
  env <- new.env()
  load(rda, envir = env)
  db <- env$modeldb
  stats::setNames(db$vignette, db$name)[!is.na(db$vignette)]
}

ownArticle <- function(model, articleOf) {
  if (model %in% names(articleOf)) articleOf[[model]] else model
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
  apply <- function(file, pairs) {
    old <- readText(file)
    new <- renameText(old, pairs)
    if (identical(old, new)) {
      return(FALSE)
    }
    if (write) {
      writeText(new, file)
    }
    TRUE
  }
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
    } else if (apply(articles[[a]], pairs)) {
      changed <- c(changed, articles[[a]])
    }
  }
  for (m in names(plans)[file.exists(tests)]) {
    if (apply(tests[[m]], plans[[m]]$pairs)) {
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
  list(changed = changed, skipped = skipped, mentions = unname(mentions))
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
    message("not rewritten, shared with a model that keeps the name: ", f)
  }
  for (f in companions$mentions) {
    message("mentions a renamed model and an old name, left alone: ", f)
  }
  invisible(c(
    list(plans = plans, changed = unique(c(vapply(plans, `[[`, "", "file"), companions$changed))),
    companions[c("skipped", "mentions")]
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
