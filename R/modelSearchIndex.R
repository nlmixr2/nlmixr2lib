# Model search index ----------------------------------------------------------
#
# The website's model search page (vignettes/articles/model-search.Rmd, driven
# by pkgdown/assets/model-search.js) reads a static index that
# .writeModelSearchIndex() writes into the built site:
#
#   model-search/index.json   one record per article, the facet dictionaries,
#                             and the list of text shards. Loaded when the
#                             page opens.
#   model-search/text-<i>.json  the long text of each record (citation, full
#                             descriptions, population), loaded in the
#                             background.
#
# A record is one article, because an article often validates several models of
# one paper; a model without an article is a record of its own.
#
# A facet is a searchable concept: a covariate, a parameter, a compartment, a
# stratum level, a metabolite, a specimen or a species. The values a model
# carries come from the model file; what a value means (its gloss, section and
# source aliases) comes from the naming registers, so `cov:weight` finds `WT`
# and a paper's `WEIG`.
#
# The same function keeps pkgdown's own search index small (search.json, read
# whole by the navbar search box): the build leaves the model articles out of
# it and this adds one short record per article instead. pkgdown indexes every
# section of every page, which for the model articles is more than the 100 MB
# GitHub accepts in one file.

# Facet types, in the order the page lists them. `key` is the name in the index.
.modelSearchFacetTypes <- c("cov", "par", "cmt", "lvl", "met", "spm", "sp")

# Model metadata is read from the source without building the model, by
# evaluating each assignment where only these functions exist. They build
# strings, vectors and lists and do arithmetic; none reads a file, a variable
# of the session or the network, so no model code runs.
.modelSearchLiteralFns <- c(
  "list",
  "c",
  "paste",
  "paste0",
  "sprintf",
  "character",
  "round",
  "(",
  "-",
  "+",
  "*",
  "/",
  "^",
  ":"
)

.modelSearchLiteralEnv <- function() {
  env <- new.env(parent = emptyenv())
  for (f in .modelSearchLiteralFns) {
    assign(f, get(f, envir = baseenv()), envir = env)
  }
  env
}

# The metadata fields the index reads from a model file. A model's description
# comes from the registry, which holds it already.
.modelSearchMetaFields <- c("reference", "covariateData", "compartmentData", "population")

.isMetaAssignment <- function(s) {
  is.call(s) &&
    length(s) == 3L &&
    is.name(s[[1L]]) &&
    as.character(s[[1L]]) %in% c("<-", "=") &&
    is.name(s[[2L]]) &&
    as.character(s[[2L]]) %in% .modelSearchMetaFields
}

# The metadata assignments at the top level of the model function in `file`,
# as a named list. A field whose value needs anything beyond
# .modelSearchLiteralFns is listed in the `unread` attribute and left out.
.modelFileMetadata <- function(file, env = .modelSearchLiteralEnv()) {
  checkmate::assertFileExists(file)
  exprs <- parse(file, keep.source = FALSE, encoding = "UTF-8")
  if (length(exprs) == 0L || !is.call(exprs[[1L]]) || length(exprs[[1L]]) < 3L) {
    stop("no model function found in ", file, call. = FALSE)
  }
  fn <- exprs[[1L]][[3L]]
  if (!is.call(fn) || !identical(fn[[1L]], as.name("function"))) {
    stop("the first expression of ", file, " does not assign a function", call. = FALSE)
  }
  out <- list()
  unread <- character(0)
  for (s in as.list(fn[[3L]])[-1L]) {
    if (.isMetaAssignment(s)) {
      nm <- as.character(s[[2L]])
      val <- tryCatch(eval(s[[3L]], env), error = function(e) NULL)
      if (is.null(val)) {
        unread <- c(unread, nm)
      } else {
        out[[nm]] <- val
      }
    }
  }
  attr(out, "unread") <- unread
  out
}

# Names of the entries of a list-valued metadata field, character(0) when the
# model does not carry the field.
.modelSearchListNames <- function(meta, field) {
  x <- meta[[field]]
  if (!is.list(x) || is.null(names(x))) {
    return(character(0))
  }
  names(x)[nzchar(names(x))]
}

# One character value per sub-entry of a list-valued field (the `specimen` of
# every compartment, say), dropping entries that lack it.
.modelSearchSubfield <- function(meta, field, sub) {
  x <- meta[[field]]
  if (!is.list(x)) {
    return(character(0))
  }
  vals <- lapply(x, .modelSearchScalarField, name = sub)
  unique(unlist(vals, use.names = FALSE))
}

# `x[[name]]` as one string, character(0) when `x` is not a list or the field
# is absent, empty or not text.
.modelSearchScalarField <- function(x, name) {
  if (!is.list(x)) {
    return(character(0))
  }
  v <- x[[name]]
  if (!is.character(v) || length(v) == 0L) {
    return(character(0))
  }
  v <- paste(v[!is.na(v)], collapse = " ")
  if (nzchar(v)) v else character(0)
}

# A source's species description without its strain, sex or preparation:
# "Rat (Sprague-Dawley, male)" -> "rat", "in vitro (E. coli culture)" ->
# "in vitro". A model with no species ("none", "not applicable") has none.
.modelSearchSpecies <- function(species) {
  if (length(species) == 0L) {
    return(character(0))
  }
  s <- tolower(trimws(sub("[(,;:].*$", "", species[[1L]])))
  if (!nzchar(s) || nchar(s) > 40L || grepl("^(none|not |n/a|na$|todo)", s)) {
    return(character(0))
  }
  s
}

# For each of `names`, the `suffixes` it ends in after an underscore
# (`central_m1` -> `m1`), as a list named by `names`.
.modelSearchSuffixMap <- function(names, suffixes) {
  out <- rep(list(character(0)), length(names))
  names(out) <- names
  for (s in suffixes) {
    hit <- endsWith(names, paste0("_", s))
    if (any(hit)) {
      out[hit] <- lapply(out[hit], c, s)
    }
  }
  out
}

.modelSearchMapped <- function(x, map) {
  unique(unlist(map[x], use.names = FALSE))
}

.modelSearchSplitNames <- function(x) {
  if (is.na(x) || !nzchar(x)) {
    return(character(0))
  }
  nms <- strsplit(x, ",", fixed = TRUE)[[1L]]
  nms[grepl("^[A-Za-z][A-Za-z0-9_.]*$", nms)]
}

.modelSearchUnion <- function(ix, x) {
  unique(unlist(x[ix], use.names = FALSE))
}

.modelSearchFirst <- function(x) {
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0L) "" else x[[1L]]
}

.modelSearchTruncate <- function(x, n) {
  if (nchar(x) <= n) x else paste0(substr(x, 1L, n - 3L), "...")
}

# The registers a facet type is described by. A parameter is registered under
# its estimated name (`lcl`) while the registry lists the back-transformed one
# (`cl`), so both are tried.
.modelSearchRegisters <- function() {
  list(
    cov = .registerData("covariateRegister"),
    par = .registerData("parameterRegister"),
    cmt = .registerData("compartmentRegister"),
    lvl = .registerData("stratumLevelRegister"),
    met = .registerData("metaboliteSuffixRegister")
  )
}

.modelSearchRegisterName <- function(key, type, registers) {
  known <- names(registers[[type]]$entries)
  if (key %in% known) {
    return(key)
  }
  if (type == "par" && paste0("l", key) %in% known) {
    return(paste0("l", key))
  }
  NA_character_
}

# One facet value as the index stores it: `k` the name a model uses, `n` the
# number of records carrying it, and from the register `l` (what it means),
# `s` (its section) and `a` (spellings sources use for it).
.modelSearchFacetValue <- function(key, n, type, registers) {
  out <- list(k = key, n = n)
  name <- .modelSearchRegisterName(key, type, registers)
  if (is.na(name)) {
    return(out)
  }
  e <- registers[[type]]$entries[[name]]
  note <- e[["name_notes"]][[name]]
  label <- if (is.character(note) && length(note) == 1L) note else .registerHumanForm(e)
  out$l <- .modelSearchTruncate(label, 140L)
  section <- e[["section"]]
  if (is.character(section) && length(section) == 1L) {
    out$s <- section
  }
  aliases <- .entryAliases(e)
  aliases <- aliases[nchar(aliases) <= 40L & !duplicated(tolower(aliases)) & tolower(aliases) != tolower(key)]
  if (length(aliases) > 0L) {
    out$a <- I(utils::head(aliases, 12L))
  }
  out
}

# The dictionary of one facet type and each record's values as 0-based ids
# into it. A parameter or compartment name is kept when it is registered or
# when more than one record uses it: the rest, most of the names in the
# library, each belong to a single paper and would treble the index.
.modelSearchFacet <- function(recTerms, type, registers) {
  counts <- table(unlist(recTerms, use.names = FALSE))
  keys <- names(counts) %||% character(0)
  n <- as.integer(counts)
  if (type %in% c("par", "cmt")) {
    registered <- names(registers[[type]]$entries)
    known <- keys %in% registered | (type == "par" & paste0("l", keys) %in% registered)
    keys <- keys[known | n > 1L]
    n <- n[known | n > 1L]
  }
  ord <- .collateOrder(keys)
  keys <- keys[ord]
  n <- n[ord]
  values <- unname(Map(.modelSearchFacetValue, keys, n, MoreArgs = list(type = type, registers = registers)))
  ids <- lapply(recTerms, function(x) sort(match(x, keys, nomatch = 0L)) - 1L)
  ids <- lapply(ids, function(x) x[x >= 0L])
  list(values = values, ids = ids)
}

# Build the search index from the model registry, the model files and the
# registers. Returns `index` (the content of index.json, less its `text`
# entry), `text` (one element per record) and `unread` (the model metadata that
# could not be read without running code). A model with unread metadata is
# still indexed, without what that field would have given it; the test "the
# citation of every shipped model is a literal" is what keeps `reference`
# readable, in the checks a model's own branch runs.
.modelSearchIndex <- function(
  modeldb = .packageData("modeldb"),
  modelDir = system.file("modeldb", package = "nlmixr2lib"),
  registers = .modelSearchRegisters()
) {
  checkmate::assertDataFrame(modeldb, min.rows = 1L)
  checkmate::assertNames(
    names(modeldb),
    must.include = c("name", "description", "parameters", "DV", "vignette", "label", "category", "filename")
  )
  checkmate::assertDirectoryExists(modelDir)
  files <- file.path(modelDir, modeldb$filename)
  if (!all(file.exists(files))) {
    stop(
      "model file(s) listed in modeldb not found under ",
      modelDir,
      ": ",
      paste(utils::head(modeldb$filename[!file.exists(files)], 5L), collapse = ", "),
      call. = FALSE
    )
  }

  env <- .modelSearchLiteralEnv()
  meta <- lapply(files, .modelFileMetadata, env = env)
  unreadFields <- lapply(meta, attr, "unread")
  unread <- data.frame(
    model = rep(modeldb$name, lengths(unreadFields)),
    field = unlist(unreadFields, use.names = FALSE) %||% character(0),
    stringsAsFactors = FALSE
  )
  # What each model carries, per facet type.
  pars <- lapply(modeldb$parameters, .modelSearchSplitNames)
  cmts <- lapply(meta, .modelSearchListNames, field = "compartmentData")
  outputs <- lapply(modeldb$DV, .modelSearchSplitNames)
  levelMap <- .modelSearchSuffixMap(unique(unlist(pars)), names(registers$lvl$entries))
  stateNames <- Map(c, cmts, outputs)
  metabMap <- .modelSearchSuffixMap(unique(unlist(stateNames)), names(registers$met$entries))
  species <- lapply(lapply(meta, `[[`, "population"), .modelSearchScalarField, name = "species")
  terms <- list(
    cov = lapply(meta, .modelSearchListNames, field = "covariateData"),
    par = pars,
    cmt = cmts,
    lvl = lapply(pars, .modelSearchMapped, map = levelMap),
    met = lapply(stateNames, .modelSearchMapped, map = metabMap),
    spm = lapply(
      lapply(meta, .modelSearchSubfield, field = "compartmentData", sub = "specimen"),
      setdiff,
      "not applicable"
    ),
    sp = lapply(species, .modelSearchSpecies)
  )

  # Group the models into records, in label order.
  key <- ifelse(is.na(modeldb$vignette), paste0("model:", modeldb$name), modeldb$vignette)
  ord <- .collateOrder(tolower(modeldb$label), modeldb$name)
  recKeys <- unique(key[ord])
  members <- unname(split(ord, factor(key[ord], levels = recKeys)))

  facets <- list()
  recIds <- list()
  for (type in .modelSearchFacetTypes) {
    f <- .modelSearchFacet(lapply(members, .modelSearchUnion, x = terms[[type]]), type, registers)
    facets[[type]] <- f$values
    recIds[[type]] <- f$ids
  }

  authorYear <- vapply(
    modeldb$filename,
    function(f) .modelFileAuthorYear(f) %||% c(author = "", year = ""),
    character(2),
    USE.NAMES = FALSE
  )
  drug <- sub(" \\([^()]*\\)$", "", modeldb$label)
  reference <- vapply(meta, function(m) paste(as.character(m[["reference"]]), collapse = " "), character(1))
  disease <- lapply(lapply(meta, `[[`, "population"), .modelSearchScalarField, name = "disease_state")
  analytes <- lapply(meta, .modelSearchSubfield, field = "compartmentData", sub = "analyte")
  # How each model words its own covariates ("creatinine clearance by
  # Cockcroft-Gault"), which the register's one gloss per covariate cannot hold.
  covariateText <- lapply(meta, .modelSearchSubfield, field = "covariateData", sub = "description")

  records <- vector("list", length(members))
  text <- vector("list", length(members))
  for (i in seq_along(members)) {
    ix <- members[[i]]
    rec <- list(
      v = .modelSearchFirst(modeldb$vignette[ix]),
      c = .modelSearchFirst(modeldb$category[ix]),
      a = .modelSearchFirst(authorYear[1L, ix]),
      y = .modelSearchFirst(authorYear[2L, ix]),
      d = I(unique(drug[ix])),
      n = I(modeldb$name[ix]),
      s = .modelSearchTruncate(.modelSearchFirst(modeldb$description[ix]), 240L)
    )
    f <- list()
    for (type in .modelSearchFacetTypes) {
      ids <- recIds[[type]][[i]]
      if (length(ids) > 0L) {
        f[[type]] <- I(ids)
      }
    }
    if (length(f) > 0L) {
      rec$f <- f
    }
    records[[i]] <- rec
    descriptions <- unique(modeldb$description[ix])
    text[[i]] <- list(
      r = paste(unique(reference[ix][nzchar(reference[ix])]), collapse = " "),
      s = paste(descriptions[!is.na(descriptions)], collapse = "\n"),
      x = paste(
        unique(c(
          .modelSearchUnion(ix, disease),
          .modelSearchUnion(ix, species),
          .modelSearchUnion(ix, analytes),
          .modelSearchUnion(ix, covariateText)
        )),
        collapse = "; "
      )
    )
  }

  list(
    index = list(version = 1L, count = length(records), facets = facets, records = records),
    text = text,
    unread = unread
  )
}

# JSON ------------------------------------------------------------------------
#
# The package depends on no JSON writer, and the index needs only strings,
# whole numbers, arrays and objects. An atomic vector of length one is written
# as a scalar unless it is wrapped in I(), the convention jsonlite uses with
# `auto_unbox = TRUE`. A list with names is an object, one without is an array.

.searchJsonString <- function(x) {
  x <- enc2utf8(as.character(x))
  x <- gsub("\\", "\\\\", x, fixed = TRUE)
  x <- gsub('"', '\\"', x, fixed = TRUE)
  x <- gsub("\n", "\\n", x, fixed = TRUE)
  x <- gsub("\r", "\\r", x, fixed = TRUE)
  x <- gsub("\t", "\\t", x, fixed = TRUE)
  x <- gsub("[\\x01-\\x1f\\x7f]", " ", x, perl = TRUE)
  paste0('"', x, '"')
}

.searchJsonAtoms <- function(x) {
  if (length(x) == 0L) {
    return(character(0))
  }
  if (is.character(x)) {
    out <- .searchJsonString(x)
  } else if (is.logical(x)) {
    out <- ifelse(x, "true", "false")
  } else if (is.numeric(x)) {
    if (any(!is.finite(x) & !is.na(x))) {
      stop("JSON cannot represent a non-finite number", call. = FALSE)
    }
    out <- format(unclass(x), scientific = FALSE, trim = TRUE, digits = 15L)
  } else {
    stop("cannot write an object of class ", class(x)[[1L]], " as JSON", call. = FALSE)
  }
  out[is.na(x)] <- "null"
  out
}

.searchJson <- function(x) {
  if (is.null(x)) {
    return("null")
  }
  if (is.list(x) && !is.data.frame(x)) {
    items <- vapply(x, .searchJson, character(1), USE.NAMES = FALSE)
    if (is.null(names(x))) {
      return(paste0("[", paste(items, collapse = ","), "]"))
    }
    if (length(x) == 0L) {
      return("{}")
    }
    if (any(!nzchar(names(x))) || anyDuplicated(names(x))) {
      stop("a JSON object needs unique, non-empty names", call. = FALSE)
    }
    return(paste0("{", paste0(.searchJsonString(names(x)), ":", items, collapse = ","), "}"))
  }
  atoms <- .searchJsonAtoms(x)
  if (length(x) == 1L && !inherits(x, "AsIs")) {
    return(atoms)
  }
  paste0("[", paste(atoms, collapse = ","), "]")
}

.searchJsonWrite <- function(json, path) {
  con <- file(path, open = "wb")
  on.exit(close(con))
  writeLines(enc2utf8(json), con, sep = "\n", useBytes = TRUE)
  invisible(path)
}

# Add `items` (JSON texts) to the end of the JSON array stored in `path`.
.searchJsonAppend <- function(path, items) {
  if (length(items) == 0L) {
    return(invisible(path))
  }
  txt <- trimws(paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n"))
  if (!startsWith(txt, "[") || !endsWith(txt, "]")) {
    stop(path, " does not hold a JSON array", call. = FALSE)
  }
  head <- trimws(substr(txt, 1L, nchar(txt) - 1L))
  sep <- if (identical(head, "[")) "" else ","
  .searchJsonWrite(paste0(head, sep, paste(items, collapse = ","), "]"), path)
}

# Site assembly ---------------------------------------------------------------

# The pages pkgdown's own search index leaves out: every article under
# vignettes/articles/ (the model articles; each gets one record from
# .modelSearchPkgdownRecords() instead) and the two generated tables, which
# are megabytes of register and registry text.
.modelSearchExcludedPaths <- function(packageDirectory = ".") {
  articleDir <- file.path(packageDirectory, "vignettes", "articles")
  checkmate::assertDirectoryExists(articleDir)
  articles <- tools::file_path_sans_ext(.collateListFiles(articleDir, pattern = "\\.Rmd$"))
  sprintf("articles/%s.html", .collateSort(unique(c(articles, "covariate-columns", "list-of-models"))))
}

# One record per article in the shape pkgdown's search box reads (pkgdown.js:
# `what`, `text` and `code` are searched; `dir`, `title` and `what` are shown;
# `path` is followed).
.modelSearchPkgdownRecords <- function(index, url, paths) {
  base <- sub("/*$", "/", url)
  out <- list()
  for (rec in index$records) {
    path <- sprintf("articles/%s.html", rec$v)
    if (nzchar(rec$v) && path %in% paths) {
      cite <- trimws(paste(rec$a, rec$y))
      title <- paste(utils::head(rec$d, 6L), collapse = ", ")
      if (nzchar(cite)) {
        title <- sprintf("%s (%s)", title, cite)
      }
      out[[length(out) + 1L]] <- list(
        path = paste0(base, path),
        id = "",
        dir = "Models",
        previous_headings = "",
        what = title,
        title = title,
        text = rec$s,
        code = paste(rec$n, collapse = " ")
      )
    }
  }
  out
}

# Split `sizes` (bytes per record, in order) into consecutive runs of at most
# `limit` bytes; a record larger than the limit is a run of its own. Returns
# the run number of each record.
.modelSearchShards <- function(sizes, limit) {
  shard <- integer(length(sizes))
  current <- 1L
  used <- 0
  for (i in seq_along(sizes)) {
    if (used > 0 && used + sizes[[i]] > limit) {
      current <- current + 1L
      used <- 0
    }
    shard[[i]] <- current
    used <- used + sizes[[i]]
  }
  shard
}

# The site address in a package's _pkgdown.yml, which pkgdown prefixes to every
# path of its search index.
.pkgdownSiteUrl <- function(packageDirectory) {
  yml <- file.path(packageDirectory, "_pkgdown.yml")
  checkmate::assertFileExists(yml)
  lines <- readLines(yml, encoding = "UTF-8", warn = FALSE)
  url <- sub("^url:[[:space:]]*", "", grep("^url:[[:space:]]*[^[:space:]]", lines, value = TRUE))
  if (length(url) != 1L) {
    stop("expected one top-level `url:` in ", yml, ", found ", length(url), call. = FALSE)
  }
  trimws(gsub("[\"']", "", url))
}

# An identifier of `json` (a character vector) that changes whenever it does.
.searchContentId <- function(json) {
  tmp <- tempfile(fileext = ".json")
  on.exit(unlink(tmp))
  .searchJsonWrite(json, tmp)
  unname(tools::md5sum(tmp))
}

# Write the model search index into a built site, and add the model articles
# to pkgdown's search.json. Called by .github/scripts/pkgdown-parallel-build.R
# after pkgdown has built the site; to see the search page work in a site built
# by hand, run
#   nlmixr2lib:::.writeModelSearchIndex("docs", ".")
#
# `siteDir` is the built site, `packageDirectory` the package source tree
# (model files are read from it when it has them, else from the installed
# package) and `url` the site address pkgdown's search records are given.
# `shardBytes` bounds one text shard. `pkgdownIndex = FALSE` leaves search.json
# alone, to refresh model-search/ in a site whose search.json already has the
# model records.
#
# index.json and every shard carry the same `id`, so a browser holding one
# build's index never attaches another build's text to it.
.writeModelSearchIndex <- function(
  siteDir,
  packageDirectory = ".",
  url = .pkgdownSiteUrl(packageDirectory),
  modeldb = .packageData("modeldb"),
  registers = .modelSearchRegisters(),
  shardBytes = 2e6,
  pkgdownIndex = TRUE
) {
  checkmate::assertDirectoryExists(siteDir)
  checkmate::assertNumber(shardBytes, lower = 1)
  checkmate::assertFlag(pkgdownIndex)
  modelDir <- file.path(packageDirectory, "inst", "modeldb")
  if (!dir.exists(modelDir)) {
    modelDir <- system.file("modeldb", package = "nlmixr2lib")
  }
  built <- .modelSearchIndex(modeldb = modeldb, modelDir = modelDir, registers = registers)

  outDir <- file.path(siteDir, "model-search")
  dir.create(outDir, showWarnings = FALSE)
  unlink(list.files(outDir, pattern = "^text-[0-9]+[.]json$", full.names = TRUE))

  textJson <- vapply(built$text, .searchJson, character(1))
  index <- built$index
  index$id <- .searchContentId(c(.searchJson(index), textJson))
  shard <- .modelSearchShards(nchar(textJson, type = "bytes"), shardBytes)
  shards <- list()
  for (s in unique(shard)) {
    ix <- which(shard == s)
    file <- sprintf("text-%d.json", s)
    path <- file.path(outDir, file)
    .searchJsonWrite(
      sprintf(
        '{"id":"%s","from":%d,"count":%d,"text":[%s]}',
        index$id,
        ix[[1L]] - 1L,
        length(ix),
        paste(textJson[ix], collapse = ",\n")
      ),
      path
    )
    shards[[length(shards) + 1L]] <- list(file = file, from = ix[[1L]] - 1L, count = length(ix))
  }
  index$text <- shards
  indexPath <- file.path(outDir, "index.json")
  .searchJsonWrite(.searchJson(index), indexPath)

  # pkgdown's own index, when the site has one.
  searchJson <- file.path(siteDir, "search.json")
  added <- 0L
  if (pkgdownIndex && file.exists(searchJson)) {
    if (any(grepl('"dir":"Models"', readLines(searchJson, warn = FALSE), fixed = TRUE))) {
      stop(
        searchJson,
        " already holds model records. Rebuild it (pkgdown::build_search()) before adding them again, ",
        "or pass pkgdownIndex = FALSE to refresh only model-search/.",
        call. = FALSE
      )
    }
    recs <- .modelSearchPkgdownRecords(index, url, .modelSearchExcludedPaths(packageDirectory))
    .searchJsonAppend(searchJson, vapply(recs, .searchJson, character(1)))
    added <- length(recs)
  }

  files <- c(indexPath, file.path(outDir, vapply(shards, `[[`, character(1), "file")))
  message(
    "Model search index: ",
    index$count,
    " records in ",
    length(files),
    " files, ",
    round(sum(file.size(files)) / 1e6, 1),
    " MB (index.json ",
    round(file.size(indexPath) / 1e6, 1),
    " MB); ",
    added,
    " records added to search.json; ",
    nrow(built$unread),
    " metadata field(s) not readable as literals"
  )
  invisible(list(files = files, index = index, unread = built$unread, pkgdownRecords = added))
}

# Every file of a built site with its size in megabytes, largest first.
.siteFileSizes <- function(siteDir) {
  checkmate::assertDirectoryExists(siteDir)
  files <- .collateListFiles(siteDir, recursive = TRUE)
  if (length(files) == 0L) {
    stop("no files found in the built site at ", siteDir, call. = FALSE)
  }
  mb <- file.size(file.path(siteDir, files)) / 1e6
  ord <- .collateOrder(-mb, files)
  data.frame(file = files[ord], mb = mb[ord], stringsAsFactors = FALSE)
}

# Stop when a file of the built site is too large to publish. GitHub refuses a
# push holding a file over 100 MB, and it does so after the site has been built
# and committed, so the deploy step is the first to notice; this names the file
# before that. `limits` maps a path relative to `siteDir` to its own ceiling in
# megabytes, for a file a browser downloads whole: search.json, and the two
# pages that grow with the library, with a row per model and an entry per
# covariate.
.assertSiteFileSizes <- function(
  siteDir,
  maxMb = 95,
  limits = c("search.json" = 20, "articles/list-of-models.html" = 8, "articles/covariate-columns.html" = 8)
) {
  checkmate::assertNumber(maxMb, lower = 0)
  checkmate::assertNumeric(limits, lower = 0, names = "unique", any.missing = FALSE)
  sizes <- .siteFileSizes(siteDir)
  ceiling <- rep(maxMb, nrow(sizes))
  own <- match(sizes$file, names(limits))
  ceiling[!is.na(own)] <- limits[own[!is.na(own)]]
  over <- sizes$mb > ceiling
  if (any(over)) {
    stop(
      "file(s) of the built site are over their size limit:\n",
      paste0(
        sprintf("  %s: %.1f MB (limit %g MB)", sizes$file[over], sizes$mb[over], ceiling[over]),
        collapse = "\n"
      ),
      call. = FALSE
    )
  }
  invisible(sum(sizes$mb))
}
