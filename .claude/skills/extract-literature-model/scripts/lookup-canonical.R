#!/usr/bin/env Rscript
# lookup-canonical.R <term> [covariate|parameter|compartment|metabolite|stratum]
#
# Return the canonical-register entries matching <term> (matched against the
# entry's names, pattern, source aliases and description) WITHOUT loading a
# whole register into the agent's context.
#
# The registers are per-entry YAML under data-raw/registers/<register>/. One
# entry is one small file, so a match returns that file and nothing else.
# `inst/references/*.md` is a frozen snapshot of the registers as they stood at
# the migration: nothing reads it and it does not carry anything added since,
# so this script must never read it.
#
# Run from the repo root (the agent's worktree CWD). Exit 0 = match(es) printed;
# exit 0 with a "no match" note = likely a NEW canonical (follow the
# stop-and-ask rule in SKILL.md). Exit 2 = usage error. Exit 3 = the register
# directory is missing, which means the CWD is not the repo root.
#
# Usage:  Rscript .../scripts/lookup-canonical.R WT covariate
#         Rscript .../scripts/lookup-canonical.R vc parameter

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  cat("usage: lookup-canonical.R <term> [covariate|parameter|compartment|metabolite|stratum]\n")
  quit(status = 2L)
}
term <- args[[1L]]
kind <- if (length(args) >= 2L) tolower(args[[2L]]) else "all"

# Register directory per kind. The singular CLI word is kept from the Markdown
# era so existing instructions and habits still work.
dirs <- c(
  covariate   = "data-raw/registers/covariates",
  parameter   = "data-raw/registers/parameters",
  compartment = "data-raw/registers/compartments",
  metabolite  = "data-raw/registers/metabolite-suffixes",
  stratum     = "data-raw/registers/stratum-levels"
)
if (kind != "all") {
  if (!kind %in% names(dirs)) {
    cat(sprintf("unknown kind '%s' (use %s)\n", kind, paste(names(dirs), collapse = "|")))
    quit(status = 2L)
  }
  dirs <- dirs[kind]
}

missing <- dirs[!dir.exists(dirs)]
if (length(missing) == length(dirs)) {
  cat(sprintf("No register directory found (looked for %s). Run from the repository root.\n",
              paste(dirs, collapse = ", ")))
  quit(status = 3L)
}

# Whole-word, case-insensitive (so "WT" hits `names: [WT]` but not BWT/WTKG).
# \Q...\E quotes the term literally, so regex metacharacters in it are harmless.
wb <- paste0("\\b\\Q", term, "\\E\\b")
wmatch <- function(x) any(grepl(wb, x, ignore.case = TRUE, perl = TRUE))

# A file beginning `_` is the directory's own metadata (`_schema.yaml`,
# `_preamble.md`, `_policies.yaml`); buildYamlDb() skips those, so so do we.
entryFiles <- function(d) {
  f <- list.files(d, pattern = "\\.yaml$", full.names = TRUE)
  f[!startsWith(basename(f), "_")]
}

# The identity lines of an entry: its `names:` list items and its `pattern:`.
# A hit there answers "is there a canonical called X?"; a hit anywhere else is
# an alias or a passing mention in prose.
identityLines <- function(lines) {
  out <- character()
  inNames <- FALSE
  for (ln in lines) {
    if (grepl("^names:\\s*$", ln)) { inNames <- TRUE; next }
    if (inNames) {
      if (grepl("^\\s*-\\s", ln)) { out <- c(out, sub("^\\s*-\\s*", "", ln)); next }
      inNames <- FALSE
    }
    if (grepl("^names:\\s*\\[", ln)) out <- c(out, ln)
    if (grepl("^pattern:", ln)) out <- c(out, sub("^pattern:\\s*", "", ln))
  }
  trimws(out)
}

entries <- list()
for (k in names(dirs)) {
  d <- dirs[[k]]
  if (!dir.exists(d)) next
  for (f in entryFiles(d)) {
    lines <- readLines(f, warn = FALSE)
    idMatch <- wmatch(identityLines(lines))
    if (!idMatch && !wmatch(lines)) next
    entries[[length(entries) + 1L]] <-
      list(k = k, f = f, name = sub("\\.yaml$", "", basename(f)),
           blk = lines, hmatch = idMatch)
  }
}

# An identity match is what "is there a canonical named X?" wants; if any exist,
# drop the alias/description mentions. Cap entries and per-entry lines.
hm <- Filter(function(e) e$hmatch, entries)
use <- if (length(hm) > 0L) hm else entries
cap_entries <- 8L
dropped <- max(0L, length(use) - cap_entries)
use <- utils::head(use, cap_entries)

if (length(use) == 0L) {
  cat(sprintf("No %s register entry matches '%s'. If the concept is genuinely absent, this is a NEW canonical -> follow the stop-and-ask rule before adding it.\n",
              if (kind == "all") "" else kind, term))
} else {
  for (e in use) {
    tag <- if (e$hmatch) "" else " [body/alias match]"
    cat(sprintf("=== [%s] %s%s  (%s)\n", e$k, e$name, tag, e$f))
    blk2 <- if (length(e$blk) > 40L) c(e$blk[seq_len(40L)], "...[entry truncated]") else e$blk
    cat(blk2, sep = "\n"); cat("\n\n")
  }
  if (dropped > 0L)
    cat(sprintf("...[%d more matching entries omitted; refine the term]\n", dropped))
}
