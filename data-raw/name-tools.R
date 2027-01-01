# What data-raw/rename-names.R, declare-names.R and name-history.R share. Each
# of them reads this file by its path from the package root, which is where they
# are run from.

transformPrefixes <- c("logit", "probit", "l")

# `vd` of `lvd`, or the name itself when it carries no transform prefix. A
# name spelled `log10_x`, `log2_x` or `log_x` says its scale in words: the `l`
# is not a prefix there, and `og10_x` is not its bare name.
bareName <- function(name) {
  if (grepl("^log(10|2)?_", name)) {
    return(c(prefix = "", bare = name))
  }
  for (p in transformPrefixes) {
    if (startsWith(name, p) && nchar(name) > nchar(p)) {
      return(c(prefix = p, bare = substring(name, nchar(p) + 1L)))
    }
  }
  c(prefix = "", bare = name)
}

# A whole token, and never the `d` of `d/dt(state)`: a model may bind a
# variable `d` and still write its derivatives with it.
tokenRegex <- function(name) {
  paste0(
    "(?<![A-Za-z0-9_.])",
    gsub(".", "[.]", name, fixed = TRUE),
    "(?![A-Za-z0-9_])(?![ \t]*/[ \t]*dt[ \t]*\\()"
  )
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

# The model files under `dir`, at any depth, named by model. Two files for one
# model name would make every lookup by name a guess.
modelFiles <- function(dir = "inst/modeldb") {
  files <- sort(list.files(dir, pattern = "[.]R$", recursive = TRUE, full.names = TRUE), method = "radix")
  names(files) <- sub("[.]R$", "", basename(files))
  twice <- unique(names(files)[duplicated(names(files))])
  if (length(twice)) {
    stop("more than one file for model(s): ", paste(twice, collapse = ", "))
  }
  files
}

# The file of one model; an unknown model is an error.
modelFile <- function(model, files) {
  if (!model %in% names(files)) {
    stop("no such model: ", model)
  }
  files[[model]]
}

readText <- function(file) {
  text <- readChar(file, file.size(file), useBytes = TRUE)
  Encoding(text) <- "UTF-8"
  text
}

# `git` run in `root`; its output lines, or an error that quotes what it was
# asked when it fails.
gitLines <- function(root, args) {
  out <- suppressWarnings(system2("git", c("-C", shQuote(root), args), stdout = TRUE, stderr = FALSE))
  if (!is.null(attr(out, "status"))) {
    stop("git ", paste(args, collapse = " "), " failed in ", root)
  }
  out
}

# The models whose file differs from HEAD or is not tracked yet. A file deleted
# since HEAD is no longer a model.
changedModels <- function(root = ".") {
  changed <- c(
    gitLines(root, c("diff", "--name-only", "--diff-filter=d", "HEAD", "--", "inst/modeldb")),
    gitLines(root, c("ls-files", "--others", "--exclude-standard", "--", "inst/modeldb"))
  )
  unique(sub("[.]R$", "", basename(changed[endsWith(changed, ".R")])))
}
