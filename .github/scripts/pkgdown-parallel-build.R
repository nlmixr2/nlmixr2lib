#!/usr/bin/env Rscript
# Parallel pkgdown site build for nlmixr2lib's GitHub Actions workflow.
#
# Temporary workaround until pkgdown gains native worker support upstream.
# When that PR lands and is released, this script can be deleted and the
# pkgdown.yaml workflow reverted to a single build_site_github_pages() call.
#
# Strategy: render every vignette in parallel via a hand-rolled scheduler over
# parallel::mcparallel + mccollect (Linux fork), with FAIL-FAST cancellation
# on the first vignette failure (sends SIGTERM to all in-flight siblings).
# PKGDOWN_KEEP_GOING (non-empty), or a run started by a PR comment, renders
# every article instead and stops at the end, listing all failures. Either way
# a failed article's objects are written out by dump_failure_state() below.
# Each worker also fails its article when rxSolve() could not solve a subject
# (nlmixr2lib:::.installSolveFailureGate(), in R/solveFailureGate.R).
# After the parallel pass, call pkgdown::build_site_github_pages(lazy = TRUE,
# clean = FALSE) so pkgdown handles the non-article sections (reference, news,
# search, ...) and skips already-rendered articles via its mtime lazy check.
# The model search index is then written into the site and the size of every
# file checked against what GitHub will accept.
#
# The PKGDOWN_WORKERS env var is the single managed knob. Blank => use
# parallel::detectCores(); a positive integer overrides (e.g. to cap memory).
#
# SHARDING (PKGDOWN_SHARDS / PKGDOWN_SHARD). A GitHub-hosted runner gives 4
# vCPUs, so one job renders at 4-way concurrency and no faster. With ~1500
# articles that is a ~5 h job against a 6 h hard limit. Setting PKGDOWN_SHARDS
# to N and PKGDOWN_SHARD to 1..N makes this script render only its slice and
# SKIP the wrap-up site build, so N runner jobs can render in parallel and a
# final job assembles the site from their combined docs/ output.
#
# The slice is INTERLEAVED (articles[seq(shard, n, by = nshards)]), not
# contiguous. Article cost varies widely, but interleaving over thousands of
# articles distributes the expensive ones evenly across shards without needing
# a cost table -- there is nothing to keep up to date and nothing to go stale.
#
# Measured, and it holds: over the 5,209 articles of run 52104914721 the six
# slices came to 22,185-24,573 runner-seconds of work each, equal within +-5%,
# once each shard's wall time is divided by that shard's own runner speed. The
# 104-187 min spread those shards showed is the runners, not the split -- see
# the PKGDOWN_SHARDS comment in .github/workflows/pkgdown.yaml. Do not replace
# this with a cost-table or longest-processing-time split: there is no
# imbalance here left for one to remove.

env <- Sys.getenv("PKGDOWN_WORKERS", "")
ncores <- if (nzchar(env)) as.integer(env) else parallel::detectCores()
stopifnot(is.finite(ncores), ncores >= 1L)
Sys.setenv(PKGDOWN_WORKERS = ncores)

# Shard selection. Both unset (or PKGDOWN_SHARDS = 1) => whole-site build,
# byte-identical to the pre-sharding behaviour.
.int_env <- function(nm, default) {
  v <- Sys.getenv(nm, "")
  if (!nzchar(v)) return(default)
  n <- suppressWarnings(as.integer(v))
  if (is.na(n)) stop(sprintf("%s must be an integer, got '%s'", nm, v))
  n
}
nshards <- .int_env("PKGDOWN_SHARDS", 1L)
shard <- .int_env("PKGDOWN_SHARD", 1L)
stopifnot(
  "PKGDOWN_SHARDS must be >= 1" = nshards >= 1L,
  "PKGDOWN_SHARD must be in 1..PKGDOWN_SHARDS" = shard >= 1L && shard <= nshards
)
sharded <- nshards > 1L

# Assemble mode: the shards already rendered every article and the workflow has
# restored them into docs/articles, so this run must build ONLY the non-article
# sections. Without it the assemble job re-renders all ~1500 articles itself --
# the unsharded path below renders unconditionally -- which silently costs the
# entire benefit of sharding and still exits 0. Observed 2026-08-22: the
# assemble job was still re-rendering an hour in.
assemble_only <- nzchar(Sys.getenv("PKGDOWN_ASSEMBLE", ""))
# A /ci run is an issue_comment event, and GitHub runs it from the default
# branch's copy of the workflow, so a PR cannot set PKGDOWN_KEEP_GOING for its
# own /ci run; the script, which comes from the PR's checkout, can decide.
keep_going <- nzchar(Sys.getenv("PKGDOWN_KEEP_GOING", "")) ||
  identical(Sys.getenv("GITHUB_EVENT_NAME"), "issue_comment")
failure_dir <- "pkgdown-failure-state"
if (assemble_only && sharded) {
  stop("PKGDOWN_ASSEMBLE and PKGDOWN_SHARDS>1 are mutually exclusive")
}

# Single-syscall logger; writes < PIPE_BUF (4 KB) are atomic on Linux, so
# concurrent workers will not interleave mid-line.
log_line <- function(...) {
  cat(sprintf("[%s] %s\n",
              format(Sys.time(), "%H:%M:%S"),
              paste0(...)),
      file = stderr())
}

log_line("PKGDOWN_WORKERS = ", ncores,
         "  (detectCores() = ", parallel::detectCores(), ")")

pkg <- pkgdown::as_pkgdown(".")

# init_site() copies assets/CSS into docs/. Required because the wrap-up
# build_site_github_pages(lazy = TRUE) call skips init_site when lazy.
pkgdown::init_site(pkg)

articles <- pkg$vignettes$name[pkg$vignettes$type == "rmd"]
n_all <- length(articles)
if (sharded) {
  # Interleaved, so consecutive (and therefore similarly-named / similarly
  # structured) articles land on different shards.
  # seq(shard, n_all, by = nshards) errors with "wrong sign in 'by'" when
  # shard > n_all (more shards than articles), so take the empty slice
  # explicitly rather than letting the build fail on a degenerate split.
  idx <- if (shard > n_all) integer(0) else seq(shard, n_all, by = nshards)
  articles <- articles[idx]
  log_line("SHARD ", shard, "/", nshards, ": rendering ",
           length(articles), " of ", n_all, " articles")
} else if (assemble_only) {
  log_line("ASSEMBLE: skipping the article render; building non-article ",
           "sections over the ", length(articles), " restored article(s)")
  articles <- character(0)
} else {
  log_line("Rendering ", length(articles), " articles in parallel...")
}
t0 <- Sys.time()

# What a failed article left in the global environment, where pkgdown renders
# it (pkgdown:::rmarkdown_render_with_seed() passes envir = globalenv()), so a
# check that fails only on the runner can be read off its values. Vectors of
# up to 20 elements and data frames of up to 20 rows (6000 characters at most
# each) go to the log; every
# non-function object up to 50 MB goes to <failure_dir>/<article>.rds, which
# the workflow uploads. `before` is the global environment's names before the
# render.
dump_failure_state <- function(name, before) {
  env <- globalenv()
  new <- setdiff(ls(env, all.names = TRUE), before)
  objs <- mget(new, envir = env)
  objs <- objs[!vapply(objs, is.function, logical(1))]
  for (nm in names(objs)) {
    x <- objs[[nm]]
    small <- (is.atomic(x) && length(x) <= 20L) ||
      (is.data.frame(x) && nrow(x) <= 20L)
    if (small) {
      # 15 digits: the checks that fail only on the runner compare at 1e-8.
      txt <- paste(utils::capture.output(print(x, digits = 15)), collapse = "\n")
      cat(sprintf("STATE %s $ %s\n%s\n", name, nm, substr(txt, 1L, 6000L)),
          file = stderr())
    }
  }
  sizes <- vapply(objs, function(x) as.numeric(utils::object.size(x)), numeric(1))
  dir.create(failure_dir, showWarnings = FALSE)
  saveRDS(objs[sizes <= 50e6], file.path(failure_dir, paste0(basename(name), ".rds")))
  cat(sprintf("STATE %s: %d object(s) saved, %d over 50 MB left out\n",
              name, sum(sizes <= 50e6), sum(sizes > 50e6)),
      file = stderr())
}

# Spawn a forked worker rendering one article. Returns the mcparallel job.
launch_one <- function(name) {
  parallel::mcparallel({
    # Per-fork rmarkdown tempfile prefix.
    #
    # rmarkdown::render() writes pandoc include files (header / before-body /
    # after-body) via as_tmpfile() into tempdir() using the package-global
    # prefix `tmpfile_pattern` ("rmarkdown-str"), and after each render
    # calls clean_tmpfiles() which unlinks every file in tempdir() matching
    # ^rmarkdown-str[0-9a-f]+\.html$.
    #
    # All forks inherit the parent's tempdir() path AND the same default
    # prefix, so worker B's clean_tmpfiles() can wipe worker A's include
    # files mid-pandoc -- surfaces as
    #   "pandoc: /tmp/RtmpXXX/rmarkdown-strYYY.html: withBinaryFile: does not exist"
    # Giving each fork a pid-scoped prefix scopes both the writes and the
    # cleanup to that fork, eliminating the race. The cleanup regex still
    # matches because the suffix is still [0-9a-f]+\.html.
    try(assignInNamespace(
      "tmpfile_pattern",
      paste0("rmarkdown-str-", Sys.getpid(), "-"),
      ns = "rmarkdown"
    ), silent = TRUE)

    # Per-fork pkgdown:::copy_article_images.
    #
    # pkgdown:::copy_article_images writes a fixed-name tempfile at
    #   <path_dir(input_path)>/--find-assets.html
    # (it has to live next to the Rmd so rmarkdown::find_external_resources
    # can resolve the HTML's relative paths -- tempdir() wouldn't work),
    # then calls find_external_resources on it, then unlinks it via
    # withr::defer. The filename is hard-coded, so two forks rendering
    # articles in the same source directory (vignettes/articles/) collide
    # on creation/deletion -- surfaces as
    #   "[EEXIST] Failed to copy ... to .../vignettes/articles/--find-assets.html"
    #   "[ENOENT] Failed to remove .../vignettes/articles/--find-assets.html"
    # Patch the function in this fork's pkgdown namespace copy to use a
    # pid-scoped filename. Same logic as the rmarkdown patch above.
    try(assignInNamespace(
      "copy_article_images",
      function(built_path, input_path, output_path) {
        ext_src <- rmarkdown::find_external_resources(input_path)
        tempfile <- fs::path(
          fs::path_dir(input_path),
          paste0("--find-assets-", Sys.getpid(), ".html")
        )
        withr::defer(try(fs::file_delete(tempfile), silent = TRUE))
        fs::file_copy(built_path, tempfile)
        ext_post <- rmarkdown::find_external_resources(tempfile)
        ext <- rbind(ext_src, ext_post)
        ext <- ext[!duplicated(ext$path), ]
        is_child <- fs::path_has_parent(ext$path, ".")
        ext_path <- ext$path[(ext$web | ext$explicit) & is_child]
        src <- fs::path(fs::path_dir(input_path), ext_path)
        dst <- fs::path(fs::path_dir(output_path), ext_path)
        fs::dir_create(unique(fs::path_dir(dst)))
        fs::file_copy(src, dst, overwrite = TRUE)
      },
      ns = "pkgdown"
    ), silent = TRUE)

    # Fail the article when rxode2 could not solve a subject. rxode2 replaces
    # such a subject's output with NA and only warns, and knitr captures the
    # warning, so an article that filters NA rows would render as if nothing
    # failed. The gate traces the exit of rxode2:::rxSolve.default in this
    # fork and stops the solve; an article whose failures are expected sets
    # options(nlmixr2lib.expectFailedSubjects = TRUE) around it. See
    # R/solveFailureGate.R.
    nlmixr2lib:::.installSolveFailureGate(name)

    t_start <- Sys.time()
    before <- ls(globalenv(), all.names = TRUE)
    tryCatch({
      pkgdown::build_article(name = name, pkg = pkg,
                             new_process = FALSE, quiet = TRUE)
      # The article may have caught the gate's error (try(), tryCatch(), a
      # chunk with error = TRUE) and rendered on.
      fired <- nlmixr2lib:::.solveFailureGateFired()
      if (length(fired) > 0L) stop(fired[[1L]], call. = FALSE)
      list(ok = TRUE, name = name,
           secs = as.numeric(difftime(Sys.time(), t_start, units = "secs")))
    }, error = function(e) {
      out <- pkg$vignettes$file_out[match(name, pkg$vignettes$name)]
      try(unlink(file.path(pkg$dst_path, out)), silent = TRUE)
      try(dump_failure_state(name, before), silent = TRUE)
      # pkgdown wraps a chunk error in "Failed to render ..."; lead with the
      # gate's own message, which names the failed subjects.
      fired <- nlmixr2lib:::.solveFailureGateFired()
      err <- conditionMessage(e)
      if (length(fired) > 0L && !identical(fired[[1L]], err)) {
        err <- paste0(fired[[1L]], "\n", err)
      }
      list(ok = FALSE, name = name, err = err)
    })
  }, name = name)
}

pending <- articles
# running: vignette name -> mcparallel job descriptor.
# Keyed by vignette name because mccollect() returns its result list keyed by
# the job's 'name' argument (which we set to the vignette name); keying running
# the same way lets us simply do `running[[result_name]] <- NULL` to deregister
# a finished worker.
running <- list()
# Failures recorded under PKGDOWN_KEEP_GOING: article name -> message.
failures <- list()

# Kill all in-flight workers and stop the script with a clear error.
abort_with <- function(failed_name, err) {
  if (length(running) > 0) {
    log_line("Killing ", length(running), " in-flight worker(s) and aborting")
    for (other_name in names(running)) {
      try(tools::pskill(running[[other_name]]$pid, tools::SIGTERM),
          silent = TRUE)
    }
    try(parallel::mccollect(unname(running), wait = TRUE), silent = TRUE)
  }
  stop("Vignette build failed: ", failed_name, " -- ", err, call. = FALSE)
}

while (length(running) < ncores && length(pending) > 0) {
  nm <- pending[1]
  pending <- pending[-1]
  job <- launch_one(nm)
  log_line("START ", nm, "  (pid ", job$pid, ")")
  running[[nm]] <- job
}

while (length(running) > 0) {
  res <- parallel::mccollect(unname(running), wait = FALSE, timeout = 0.5)
  if (is.null(res)) next
  for (article_name in names(res)) {
    r <- res[[article_name]]
    running[[article_name]] <- NULL
    failed <- is.null(r) ||
              inherits(r, "try-error") ||
              (is.list(r) && isFALSE(r$ok))
    if (failed) {
      err <- if (inherits(r, "try-error")) attr(r, "condition")$message
             else if (is.list(r) && !is.null(r$err)) r$err
             else "(silent crash)"
      log_line("FAIL  ", article_name, "  -- ", err)
      if (!keep_going) {
        abort_with(article_name, err)
      }
      failures[[article_name]] <- err
      next
    }
    log_line("DONE  ", article_name, "  (", sprintf("%.1fs", r$secs), ")")
  }
  while (length(running) < ncores && length(pending) > 0) {
    nm <- pending[1]
    pending <- pending[-1]
    job <- launch_one(nm)
    log_line("START ", nm, "  (pid ", job$pid, ")")
    running[[nm]] <- job
  }
}

log_line("Parallel article render finished in ", format(Sys.time() - t0))
if (length(failures) > 0) {
  stop(length(failures), " article(s) failed to build:\n",
       paste0("  ", names(failures), " -- ", unlist(failures), collapse = "\n"),
       call. = FALSE)
}

# Build remaining sections (reference, home, news, sitemap, search, navbar,
# GitHub-pages metadata). lazy = TRUE makes build_articles() short-circuit on
# articles whose HTML is newer than their Rmd; clean = FALSE preserves the
# articles we just rendered.
if (sharded) {
  # A shard renders articles and nothing else. The assemble job runs this
  # script with PKGDOWN_SHARDS unset, over the combined docs/ from every
  # shard, and pkgdown's lazy check skips the articles already present.
  log_line("SHARD ", shard, "/", nshards,
           " done; skipping wrap-up (the assemble job builds the site)")
  quit(save = "no", status = 0L)
}

log_line("Building non-article sections (reference, news, sitemap, ...)")
t1 <- Sys.time()
# pkgdown's search index (search.json) is one file, which the navbar search box
# downloads whole and GitHub refuses over 100 MB. pkgdown indexes every section
# of every page, and the model articles alone are more than that, so they are
# left out here; .writeModelSearchIndex() then adds one short record per
# article, and writes the index the model search page reads
# (docs/model-search/).
pkgdown::build_site_github_pages(
  new_process = FALSE,
  install     = FALSE,
  clean       = FALSE,
  lazy        = TRUE,
  override    = list(search = list(exclude = nlmixr2lib:::.modelSearchExcludedPaths(".")))
)
nlmixr2lib:::.writeModelSearchIndex(pkg$dst_path, ".", url = pkg$meta$url)
# What the covariate-columns page leaves out of each entry, one file per entry,
# fetched when a reader opens it (docs/register/covariates/).
nlmixr2lib:::.writeRegisterDetails(pkg$dst_path)
site_mb <- nlmixr2lib:::.assertSiteFileSizes(pkg$dst_path)
log_line("Site size: ", round(site_mb), " MB")
# The pages a reader waits longest for. An article far above the rest is
# usually one chunk printing a warning per simulated subject.
pages <- nlmixr2lib:::.siteFileSizes(pkg$dst_path)
pages <- utils::head(pages[grepl("[.]html$", pages$file), ], 20L)
log_line("Largest pages:\n", paste0(sprintf("  %6.2f MB  %s", pages$mb, pages$file), collapse = "\n"))
log_line("Wrap-up build finished in ", format(Sys.time() - t1))
log_line("Total pkgdown build time: ", format(Sys.time() - t0))
