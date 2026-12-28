#!/usr/bin/env Rscript

# Known-answer tests for lookup-canonical.R.
#
# Usage (from the repository root):
#   Rscript .claude/skills/extract-literature-model/scripts/test-lookup-canonical.R
#
# Exit status 0 when every check passes, 1 otherwise (each failed check is
# listed on stderr).
#
# The script resolves names against the per-entry YAML registers under
# data-raw/registers/. These tests pin the behaviour that matters to an agent:
# a canonical resolves to its own entry file, an unknown name is reported as a
# candidate NEW canonical rather than silently returning nothing, a bad kind is
# a usage error, and -- the regression that prompted the rewrite -- the answer
# comes from the YAML and not from the frozen `inst/references/*.md` snapshot.

results <- new.env(parent = emptyenv())
results$failures <- character()
results$checks <- 0L

check <- function(cond, what) {
  results$checks <- results$checks + 1L
  if (!isTRUE(cond)) results$failures <- c(results$failures, what)
  invisible(NULL)
}

scriptPath <- file.path(".claude", "skills", "extract-literature-model",
                        "scripts", "lookup-canonical.R")

# system2() goes through a shell, so an unquoted term containing a glob
# metacharacter would be expanded by the shell before the script sees it.
run <- function(...) {
  out <- suppressWarnings(system2("Rscript", shQuote(c(scriptPath, ...)),
                                  stdout = TRUE, stderr = TRUE))
  list(out = paste(out, collapse = "\n"),
       status = if (is.null(attr(out, "status"))) 0L else attr(out, "status"))
}

main <- function() {
  if (!file.exists(scriptPath)) {
    message("FAIL: run from the repository root; ", scriptPath, " not found")
    return(1L)
  }
  if (!dir.exists("data-raw/registers/covariates")) {
    message("FAIL: data-raw/registers/covariates is missing")
    return(1L)
  }

  # A canonical in each register resolves to its own entry file.
  for (probe in list(c("WT", "covariate", "covariates"),
                     c("vc", "parameter", "parameters"),
                     c("central", "compartment", "compartments"))) {
    r <- run(probe[[1]], probe[[2]])
    check(r$status == 0L, sprintf("%s %s: exit 0", probe[[1]], probe[[2]]))
    check(grepl(sprintf("=== [%s] %s", probe[[2]], probe[[1]]), r$out, fixed = TRUE),
          sprintf("%s %s: reports an identity match", probe[[1]], probe[[2]]))
    check(grepl(sprintf("data-raw/registers/%s/%s.yaml", probe[[3]], probe[[1]]),
                r$out, fixed = TRUE),
          sprintf("%s %s: cites its YAML entry file", probe[[1]], probe[[2]]))
  }

  # The answer must come from the YAML, never from the frozen snapshot.
  r <- run("WT", "covariate")
  check(!grepl("inst/references", r$out, fixed = TRUE),
        "a hit never cites inst/references (the frozen snapshot)")

  # An absent name is reported as a candidate new canonical, not as silence.
  r <- run("ZZNOSUCHCANONICAL", "covariate")
  check(r$status == 0L, "absent name: exit 0")
  check(grepl("NEW canonical", r$out, fixed = TRUE),
        "absent name: names the stop-and-ask rule")

  # Usage errors are distinguishable from "no match".
  check(run("WT", "nosuchkind")$status == 2L, "unknown kind: exit 2")
  check(run()$status == 2L, "no arguments: exit 2")

  # A regex metacharacter in the term is quoted, not interpreted.
  r <- run(".*", "covariate")
  check(r$status == 0L, "regex metacharacter term: exit 0")
  check(grepl("No covariate register entry matches", r$out, fixed = TRUE),
        "regex metacharacter term is matched literally, not as a wildcard")

  # Every register kind the script advertises is reachable.
  for (k in c("covariate", "parameter", "compartment", "metabolite", "stratum")) {
    check(run("ZZNOSUCHCANONICAL", k)$status == 0L,
          sprintf("kind %s is accepted", k))
  }

  nFail <- length(results$failures)
  message(sprintf("%d checks, %d failed", results$checks, nFail))
  if (nFail > 0L) message(paste0("FAIL: ", results$failures, collapse = "\n"))
  as.integer(nFail > 0L)
}

quit(status = main())
