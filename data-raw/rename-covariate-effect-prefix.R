# Rename covariate-effect parameters from the retired `e_` prefix to `cov_`.
#
#   Rscript data-raw/rename-covariate-effect-prefix.R [--check]
#
# Run from the package root. Safe to run again, so it also brings a branch that
# was started before the rename up to date: merge main, run it, then rebuild the
# registry. `--check` reports what would change and writes nothing.
#
# The names to rename are read from the parsed `ini()` blocks, because `e_` is
# not reserved: `model()` also holds drug effects and extraction ratios
# (`e_drug`, `e_liver`), which keep their names. A token elsewhere (comments,
# articles, registers) is renamed when it is one of those names, extends one
# (`e_wt_cl_i`), or abbreviates one (`e_wt_`, `e_<cov>_<param>`).

# The names `checkModelConventions()` accepts with the `e_` prefix, read from the
# source so that the script does not depend on the installed package.
readNotCovariateEffect <- function(file = "R/checkModelConventions.R") {
  for (e in as.list(parse(file, keep.source = FALSE))) {
    if (is.call(e) && identical(e[[2]], as.name(".notCovariateEffect"))) {
      return(eval(e[[3]], baseenv()))
    }
  }
  stop(".notCovariateEffect was not found in ", file)
}

notCovariateEffect <- readNotCovariateEffect()

assignedNames <- function(x) {
  if (!is.call(x)) {
    return(character())
  }
  here <- character()
  if (length(x) == 3L && as.character(x[[1]])[1] %in% c("<-", "=", "~")) {
    here <- all.vars(x[[2]])
  }
  c(here, unlist(lapply(as.list(x), assignedNames), use.names = FALSE))
}

blockNames <- function(x, block) {
  if (!is.call(x)) {
    return(character())
  }
  if (identical(as.character(x[[1]])[1], block)) {
    return(assignedNames(x))
  }
  unlist(lapply(as.list(x), blockNames, block = block), use.names = FALSE)
}

modelNames <- function(file) {
  exprs <- as.list(parse(file, keep.source = FALSE))
  lapply(
    c(ini = "ini", model = "model"),
    function(block) unique(unlist(lapply(exprs, blockNames, block = block), use.names = FALSE))
  )
}

# `e_wt_cl` from `e_wt_cl`, `le_wt_cl`, `etae_wt_cl`, `etale_wt_cl` or
# `etaiov_e_wt_cl`.
effectBase <- function(x) {
  x <- grep("^(eta(iov_?)?)?l?e_", x, value = TRUE)
  setdiff(sub("^(eta(iov_?)?)?l?e_", "e_", x), notCovariateEffect)
}

allPrefixes <- function(x) {
  unique(unlist(lapply(strsplit(x, "_", fixed = TRUE), function(tok) {
    vapply(seq_along(tok), function(i) paste(tok[seq_len(i)], collapse = "_"), "")
  })))
}

tokenPattern <- "(?<![A-Za-z0-9_])(?:eta(?:iov_?)?)?l?e_[A-Za-z0-9_]*"

# The new spelling of each token; `following` is the character after it.
renamedToken <- function(tok, following, effects, prefixes) {
  lead <- sub("^((?:eta(?:iov_?)?)?l?)e_.*$", "\\1", tok, perl = TRUE)
  base <- substring(tok, nchar(lead) + 1L)
  stem <- sub("_+$", "", base)
  parts <- lapply(stem, allPrefixes)
  known <- vapply(
    relist(unlist(parts) %in% effects, parts),
    any,
    NA
  )
  bare <- base == "e_" & grepl("^[][<*{`\"'.)(\\\\]", following)
  # `e_wt_` or `e_pdl1_orr_pd1`; a bare `e_age` may be any local variable.
  abbreviated <- stem %in% prefixes & (endsWith(base, "_") | lengths(parts) > 2L)
  ifelse(known | bare | abbreviated, paste0(lead, "cov_", substring(base, 3L)), tok)
}

renameTokens <- function(text, effects, prefixes) {
  hit <- grep(tokenPattern, text, perl = TRUE)
  if (length(hit) == 0L) {
    return(text)
  }
  m <- gregexpr(tokenPattern, text[hit], perl = TRUE)
  tok <- regmatches(text[hit], m)
  end <- lapply(m, function(i) i + attr(i, "match.length"))
  following <- Map(function(line, at) substring(line, at, at), text[hit], end)
  new <- renamedToken(unlist(tok), unlist(following, use.names = FALSE), effects, prefixes)
  regmatches(text[hit], m) <- relist(new, tok)
  text
}

# In a model, a derived multiplier may already use the name its coefficient is
# about to take (`cov_wt_cl <- (WT / 70)^e_wt_cl`). The multiplier moves aside.
moveMultipliers <- function(text, clashing) {
  for (nm in clashing) {
    text <- gsub(
      paste0("(?<![A-Za-z0-9_])", nm, "(?![A-Za-z0-9_])"),
      sub("^cov_", "mult_", nm),
      text,
      perl = TRUE
    )
  }
  text
}

# Reads and writes bytes, so line endings and a missing final newline survive.
readText <- function(file) {
  text <- readChar(file, file.size(file), useBytes = TRUE)
  Encoding(text) <- "UTF-8"
  lines <- strsplit(text, "\n", fixed = TRUE)[[1]]
  if (endsWith(text, "\n")) c(lines, "") else lines
}

writeText <- function(lines, file) {
  con <- file(file, "wb")
  on.exit(close(con))
  writeBin(charToRaw(enc2utf8(paste(lines, collapse = "\n"))), con)
}

modelClashes <- function(names, effects) {
  own <- intersect(effectBase(names$ini), effects)
  intersect(sub("^e_", "cov_", own), names$model)
}

# An article may refer to a multiplier of a model it documents: the one that
# shares its name, or one it names in its text.
clashesOf <- function(file, text, clashes) {
  used <- names(clashes) == sub("[.](R|Rmd)$", "", basename(file))
  if (endsWith(file, ".Rmd")) {
    words <- unique(unlist(strsplit(text, "[^A-Za-z0-9_]+")))
    used <- used | names(clashes) %in% words
  }
  unique(unlist(clashes[used]))
}

renameFile <- function(file, effects, prefixes, clashes, write) {
  old <- readText(file)
  new <- renameTokens(moveMultipliers(old, clashesOf(file, old, clashes)), effects, prefixes)
  if (identical(old, new)) {
    return(FALSE)
  }
  if (write) {
    writeText(new, file)
  }
  TRUE
}

# Files that spell the retired prefix on purpose: this script, the code that
# recognises the prefix, and the tests of that code.
namesRetiredPrefix <- c(
  "data-raw/rename-covariate-effect-prefix.R",
  "R/checkModelConventions.R",
  "R/checkNamingRegisters.R",
  "tests/testthat/test-checkModelConventions.R",
  "tests/testthat/test-registers-frozen.R"
)

trackedFiles <- function() {
  files <- system2("git", c("ls-files", "-co", "--exclude-standard"), stdout = TRUE)
  keep <- grepl("[.](R|Rmd|md|yaml|yml)$", files) &
    grepl("^(R|tests|vignettes|inst|data-raw|[.]claude/skills)/", files) &
    !(files %in% namesRetiredPrefix) &
    # Generated from data-raw/registers.
    !startsWith(files, "inst/references/")
  files[keep & file.exists(files)]
}

stopOnFailure <- function(results, files, what) {
  failed <- vapply(results, function(x) is.null(x) || inherits(x, "try-error"), NA)
  if (any(failed)) {
    stop("could not ", what, ": ", paste(files[failed], collapse = ", "))
  }
}

# Forked workers do not exist on Windows.
defaultCores <- function() if (.Platform$OS.type == "windows") 1L else 4L

renameAll <- function(write = TRUE, cores = defaultCores()) {
  files <- trackedFiles()
  models <- files[startsWith(files, "inst/modeldb/") & endsWith(files, ".R")]
  named <- parallel::mclapply(models, modelNames, mc.cores = cores)
  stopOnFailure(named, models, "read")
  iniNames <- lapply(named, `[[`, "ini")
  # After the first run the names exist only in their new spelling; they are
  # still needed for a branch that carries articles or registers in the old one.
  newNames <- grep("^(eta)?l?cov_", unlist(iniNames), value = TRUE)
  effects <- unique(c(
    effectBase(unlist(iniNames)),
    sub("^(eta)?l?cov_", "e_", newNames)
  ))
  prefixes <- setdiff(allPrefixes(effects), "e")
  clashes <- lapply(named, modelClashes, effects = effects)
  names(clashes) <- sub("[.]R$", "", basename(models))
  clashes <- clashes[lengths(clashes) > 0L]
  registers <- grep("^data-raw/registers/.*/(eta)?l?e_[^/]*[.]yaml$", files, value = TRUE)
  registers <- registers[lengths(lapply(sub("[.]yaml$", "", basename(registers)), effectBase)) > 0L]
  renamed <- file.path(dirname(registers), sub("^((eta)?l?)e_", "\\1cov_", basename(registers)))
  if (any(file.exists(renamed))) {
    stop("both spellings exist; merge into one file first: ", paste(renamed[file.exists(renamed)], collapse = ", "))
  }
  results <- parallel::mclapply(
    files,
    renameFile,
    effects = effects,
    prefixes = prefixes,
    clashes = clashes,
    write = write,
    mc.cores = cores
  )
  stopOnFailure(results, files, "rename in")
  changed <- unlist(results)
  if (write) {
    file.rename(registers, renamed)
  }
  message(
    sum(changed),
    " file(s) changed, ",
    length(registers),
    " register(s) renamed, ",
    length(effects),
    " effect names"
  )
  invisible(list(effects = effects, clashes = clashes, changed = files[changed]))
}

if (sys.nframe() == 0L) {
  renameAll(write = !"--check" %in% commandArgs(TRUE))
}
