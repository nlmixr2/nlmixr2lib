# Convert ONE BRANCH's markdown register edits into YAML, instead of merging
# them.
#
#   Rscript data-raw/convert-registers/convert-branch.R origin/claude/<task-id>
#
# The markdown registers are frozen (tests/testthat/test-registers-frozen.R).
# A branch cut before the migration still edits them, and merging that edit is
# what used to revert whatever the base had accumulated in the same region. So
# the branch's markdown is read, never merged: the entries it ADDED or CHANGED
# are written as YAML, one file each, and the frozen markdown stays as it is.
#
# This is a three-way comparison, not a copy. An entry the branch changed that
# has ALSO been edited in YAML since the freeze is a real conflict and is
# reported for a human rather than overwritten -- that is the case the old
# markdown pipeline resolved silently and wrongly.

source("data-raw/convert-registers/parse-markdown.R")
source("data-raw/convert-registers/to-yaml.R")
source("data-raw/convert-registers/convert.R")

# The branch's copy of the register files, extracted into a temporary tree.
.branchRefDir <- function(ref, files) {
  dir <- file.path(tempdir(), paste0("branch-refs-", gsub("[^A-Za-z0-9]+", "-", ref)))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (f in files) {
    out <- system2(
      "git",
      c("show", shQuote(paste0(ref, ":inst/references/", f))),
      stdout = TRUE,
      stderr = FALSE
    )
    if (!is.null(attr(out, "status")) && attr(out, "status") != 0L) {
      next
    }
    writeLines(out, file.path(dir, f), useBytes = TRUE)
  }
  dir
}

convertBranchRegisters <- function(ref, refDir = "inst/references", outRoot = "data-raw/registers", apply = FALSE) {
  mdFiles <- vapply(REGISTERS, function(s) s$md, character(1))
  branchDir <- .branchRefDir(ref, mdFiles)
  have <- mdFiles[file.exists(file.path(branchDir, mdFiles))]
  if (!length(have)) {
    message(sprintf("%s touches none of the markdown registers.", ref))
    return(invisible(list(added = character(), changed = character(), conflicts = character())))
  }
  # The baseline is the branch's OWN merge-base, not the frozen markdown. A
  # branch is older than the tip, so entries that LATER branches changed differ
  # between it and the frozen file although this branch never touched them --
  # comparing against the frozen copy reported 686 such entries as edits.
  mb <- system2("git", c("merge-base", shQuote(ref), "HEAD"), stdout = TRUE)
  baseDir <- .branchRefDir(mb[[1L]], mdFiles)
  frozen <- collectRegisters(baseDir)$byTarget
  branch <- collectRegisters(branchDir)$byTarget

  added <- changed <- conflicts <- character()
  writes <- list()
  for (tg in names(branch)) {
    for (stem in names(branch[[tg]])) {
      new <- branch[[tg]][[stem]]
      old <- frozen[[tg]][[stem]]
      if (is.null(old)) {
        added <- c(added, sprintf("%s/%s", tg, stem))
        writes[[length(writes) + 1L]] <- list(tg = tg, stem = stem, entry = new)
        next
      }
      if (identical(old, new)) {
        next
      }
      # The branch changed this entry. Has the YAML moved since the freeze?
      path <- file.path(outRoot, tg, paste0(stem, ".yaml"))
      onDisk <- if (file.exists(path)) yaml::read_yaml(path) else NULL
      # "Has the YAML moved since the freeze?" is asked against the FROZEN
      # markdown, which is what the YAML was generated from, not against this
      # branch's merge-base.
      frozenEntry <- collectRegisters(refDir)$byTarget[[tg]][[stem]]
      frozenAsYaml <- if (is.null(frozenEntry)) NULL else yaml::yaml.load(yaml::as.yaml(frozenEntry))
      if (!is.null(onDisk) && !identical(onDisk, frozenAsYaml)) {
        conflicts <- c(conflicts, sprintf("%s/%s", tg, stem))
        next
      }
      changed <- c(changed, sprintf("%s/%s", tg, stem))
      writes[[length(writes) + 1L]] <- list(tg = tg, stem = stem, entry = new)
    }
  }

  cat(sprintf("\n%s\n", ref))
  cat(sprintf("  registers it edits : %s\n", paste(have, collapse = ", ")))
  cat(sprintf("  entries added      : %d\n", length(added)))
  cat(sprintf("  entries changed    : %d\n", length(changed)))
  cat(sprintf("  CONFLICTS          : %d\n", length(conflicts)))
  for (x in conflicts) {
    cat(sprintf("     %s -- the branch and the YAML both changed it; resolve by hand\n", x))
  }
  if (apply) {
    for (w in writes) {
      dir.create(file.path(outRoot, w$tg), recursive = TRUE, showWarnings = FALSE)
      yaml::write_yaml(w$entry, file.path(outRoot, w$tg, paste0(w$stem, ".yaml")))
    }
    cat(sprintf("  written            : %d entry file(s)\n", length(writes)))
    cat(
      "  now rebuild: Rscript -e 'devtools::load_all(\".\"); source(\"data-raw/build-registers.R\"); buildAllRegisters()'\n"
    )
  } else {
    cat("  (dry run; pass apply = TRUE to write)\n")
  }
  invisible(list(added = added, changed = changed, conflicts = conflicts))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args)) {
    stop("usage: convert-branch.R <ref> [--apply]", call. = FALSE)
  }
  convertBranchRegisters(args[[1]], apply = "--apply" %in% args)
}
