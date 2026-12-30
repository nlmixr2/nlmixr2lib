# assertDrawsPerLevel() and the `nesting_assertion` convention rule.
#
# An `eta ~ variance | G` eta is drawn per subject and level of G only when some
# subject has two or more levels of G; otherwise rxode2 shares one draw per level
# without a message. The helper asserts the draws on a simulation, and the rule
# requires the article of every model with a below-subject eta to call it.

# One row per (subject, level, time), with one draw per (subject, level) pair
# unless `shared`, which gives every subject on a level the level's draw.
.drawsSim <- function(levels = list(`1` = 1:3, `2` = 4:6), shared = FALSE, times = c(1, 2)) {
  rows <- lapply(names(levels), function(lev) {
    ids <- levels[[lev]]
    draw <- if (shared) rep(as.numeric(lev) / 10, length(ids)) else as.numeric(lev) + ids / 100
    data.frame(
      id = rep(ids, each = length(times)),
      time = rep(times, length(ids)),
      OCC = as.integer(lev),
      etaiov = rep(draw, each = length(times))
    )
  })
  do.call(rbind, rows)
}

test_that("a draw per subject and level passes and the simulation comes back", {
  sim <- .drawsSim()
  expect_identical(assertDrawsPerLevel(sim, eta = "etaiov", by = "OCC"), sim)
  expect_invisible(assertDrawsPerLevel(sim, eta = "etaiov", by = "OCC"))
})

test_that("factor columns, with levels that do not occur, are read by the levels that do", {
  sim <- .drawsSim()
  sim$OCC <- factor(sim$OCC, levels = 1:4)
  sim$id <- factor(sim$id)
  expect_silent(assertDrawsPerLevel(sim, eta = "etaiov", by = "OCC", n = 3L))
  expect_silent(assertDrawsPerLevel(sim, eta = "etaiov", by = "OCC"))
  shared <- .drawsSim(shared = TRUE)
  shared$OCC <- factor(shared$OCC, levels = 1:4)
  expect_error(
    assertDrawsPerLevel(shared, eta = "etaiov", by = "OCC"),
    "level 1: 1 distinct of 3 subject(s); level 2: 1 distinct of 3 subject(s)",
    fixed = TRUE,
    class = "nlmixr2lib_drawsPerLevel"
  )
})

test_that("a draw shared by the subjects of a level is an error naming the counts", {
  sim <- .drawsSim(shared = TRUE)
  expect_error(
    assertDrawsPerLevel(sim, eta = "etaiov", by = "OCC"),
    paste0(
      "`etaiov` is shared: 6 (subject, `OCC`) pairs carry 2 distinct draws; ",
      "level 1: 1 distinct of 3 subject(s); level 2: 1 distinct of 3 subject(s)"
    ),
    fixed = TRUE,
    class = "nlmixr2lib_drawsPerLevel"
  )
})

test_that("a single level is checked the same way", {
  one <- list(`1` = 1:5)
  expect_silent(assertDrawsPerLevel(.drawsSim(one), eta = "etaiov", by = "OCC"))
  expect_error(
    assertDrawsPerLevel(.drawsSim(one, shared = TRUE), eta = "etaiov", by = "OCC"),
    "level 1: 1 distinct of 5 subject(s)",
    fixed = TRUE,
    class = "nlmixr2lib_drawsPerLevel"
  )
})

test_that("a subject that carries the same draw on two levels shares it", {
  sim <- .drawsSim(list(`1` = 1:3, `2` = 1:3))
  sim$etaiov <- sim$id / 10
  expect_error(
    assertDrawsPerLevel(sim, eta = "etaiov", by = "OCC"),
    "6 (subject, `OCC`) pairs carry 3 distinct draws",
    fixed = TRUE,
    class = "nlmixr2lib_drawsPerLevel"
  )
})

test_that("every named eta is checked and the shared one is named", {
  sim <- .drawsSim()
  sim$etaother <- 1
  expect_error(
    assertDrawsPerLevel(sim, eta = c("etaiov", "etaother"), by = "OCC"),
    "`etaother` is shared",
    class = "nlmixr2lib_drawsPerLevel"
  )
  sim$etaother <- sim$etaiov * 2
  expect_silent(assertDrawsPerLevel(sim, eta = c("etaiov", "etaother"), by = "OCC"))
})

test_that("a draw that changes within a subject and level is an error", {
  sim <- .drawsSim()
  sim$etaiov[1L] <- 99
  expect_error(
    assertDrawsPerLevel(sim, eta = "etaiov", by = "OCC"),
    "`etaiov` takes more than one value within 1 (subject, `OCC`) pair(s)",
    fixed = TRUE,
    class = "nlmixr2lib_drawsPerLevel"
  )
})

test_that("draws are compared exactly, so an eta of tiny variance is not read as shared", {
  # Independent draws near 1e-12 differ in the 13th digit and no earlier one.
  tiny <- .drawsSim()
  tiny$etaiov <- 1e-12 * (1 + as.numeric(tiny$OCC) / 10 + tiny$id / 1000)
  expect_silent(assertDrawsPerLevel(tiny, eta = "etaiov", by = "OCC"))
  expect_silent(assertDrawsPerLevel(tiny, eta = "etaiov", by = "OCC", n = 3L))
  # Draws shared by the subjects of a level are bit-identical and still caught.
  shared <- .drawsSim()
  shared$etaiov <- 1e-12 * as.numeric(shared$OCC)
  expect_error(
    assertDrawsPerLevel(shared, eta = "etaiov", by = "OCC"),
    "is shared",
    class = "nlmixr2lib_drawsPerLevel"
  )
  # Two draws one ulp apart are two draws.
  ulp <- .drawsSim(levels = list(`1` = 1:2, `2` = 3:4))
  ulp$etaiov <- rep(c(0.5, 0.5 + 2^-53, 0.25, 0.25 - 2^-54), each = 2)
  expect_silent(assertDrawsPerLevel(ulp, eta = "etaiov", by = "OCC"))
})

test_that("n requires exactly that many distinct draws on every level", {
  sim <- .drawsSim()
  expect_silent(assertDrawsPerLevel(sim, eta = "etaiov", by = "OCC", n = 3L))
  expect_error(
    assertDrawsPerLevel(sim, eta = "etaiov", by = "OCC", n = 4L),
    "`etaiov` should have 4 distinct draws on each `OCC` level: level 1: 3 distinct of 3 subject(s)",
    fixed = TRUE,
    class = "nlmixr2lib_drawsPerLevel"
  )
  expect_error(
    assertDrawsPerLevel(.drawsSim(shared = TRUE), eta = "etaiov", by = "OCC", n = 3L),
    "should have 3 distinct draws",
    class = "nlmixr2lib_drawsPerLevel"
  )
})

test_that("NA, a missing column and a non-numeric eta are typed errors", {
  sim <- .drawsSim()
  na_eta <- sim
  na_eta$etaiov[2L] <- NA
  expect_error(assertDrawsPerLevel(na_eta, "etaiov", "OCC"), "1 NA value", class = "nlmixr2lib_drawsPerLevel")
  na_level <- sim
  na_level$OCC[2L] <- NA
  expect_error(assertDrawsPerLevel(na_level, "etaiov", "OCC"), "has NA values", class = "nlmixr2lib_drawsPerLevel")
  na_id <- sim
  na_id$id[2L] <- NA
  expect_error(assertDrawsPerLevel(na_id, "etaiov", "OCC"), "has NA values", class = "nlmixr2lib_drawsPerLevel")
  expect_error(
    assertDrawsPerLevel(sim, c("etaiov", "etanone"), "OCC"),
    "no column `etanone`",
    class = "nlmixr2lib_drawsPerLevel"
  )
  expect_error(assertDrawsPerLevel(sim, "etaiov", "NOLEVEL"), "no column `NOLEVEL`", class = "nlmixr2lib_drawsPerLevel")
  chr <- sim
  chr$etaiov <- as.character(chr$etaiov)
  expect_error(assertDrawsPerLevel(chr, "etaiov", "OCC"), "is not numeric", class = "nlmixr2lib_drawsPerLevel")
})

test_that("a degenerate call is an error, not a pass", {
  sim <- .drawsSim()
  expect_error(assertDrawsPerLevel(sim[0L, ], "etaiov", "OCC"), "rows")
  expect_error(assertDrawsPerLevel(sim, character(), "OCC"), "length")
  expect_error(assertDrawsPerLevel(sim, "etaiov", c("OCC", "id")), "length 1")
  expect_error(assertDrawsPerLevel(sim, c("etaiov", "etaiov"), "OCC"), "duplicated")
  expect_error(assertDrawsPerLevel(sim, "etaiov", "OCC", n = 0L), "n")
  expect_error(assertDrawsPerLevel(list(a = 1), "etaiov", "OCC"), "data.frame")
})

test_that("the subject is `id`, `sim.id`, both, or the column given", {
  sim <- .drawsSim()
  names(sim)[names(sim) == "id"] <- "sim.id"
  expect_silent(assertDrawsPerLevel(sim, "etaiov", "OCC"))
  expect_error(
    assertDrawsPerLevel(sim, "etaiov", "OCC", id = "id"),
    "no column `id`",
    class = "nlmixr2lib_drawsPerLevel"
  )
  none <- .drawsSim()
  names(none)[names(none) == "id"] <- "who"
  expect_error(
    assertDrawsPerLevel(none, "etaiov", "OCC"),
    "no `id` or `sim.id` column",
    class = "nlmixr2lib_drawsPerLevel"
  )
  expect_silent(assertDrawsPerLevel(none, "etaiov", "OCC", id = "who"))
  # Two replicates of one subject table: the same subject number is a different
  # subject in each, so its draws may differ between them.
  two <- rbind(transform(.drawsSim(), sim.id = 1L), transform(.drawsSim(), sim.id = 2L, etaiov = etaiov + 0.5))
  expect_silent(assertDrawsPerLevel(two, "etaiov", "OCC"))
})

test_that("rxode2 shares the draw when every subject has one level, and the helper says so", {
  skip_on_cran()
  fun <- function() {
    ini({
      lcl <- log(5)
      etacl ~ 0.09
      etaiov ~ 0.25 | OCC
    })
    model({
      cl <- exp(lcl + etacl + etaiov)
      cp <- 100 / cl
    })
  }
  mod <- suppressWarnings(suppressMessages(rxode2::rxode2(fun)))
  events <- data.frame(
    id = rep(1:6, each = 2L),
    time = rep(c(1, 2), 6L),
    evid = 0L,
    OCC = rep(1:2, each = 6L)
  )
  rxode2::rxSetSeed(20260101)
  shared <- as.data.frame(rxode2::rxSolve(mod, events))
  expect_error(
    assertDrawsPerLevel(shared, "etaiov", "OCC"),
    "level 1: 1 distinct of 3 subject(s); level 2: 1 distinct of 3 subject(s)",
    fixed = TRUE,
    class = "nlmixr2lib_drawsPerLevel"
  )
  # One record that gives subject 1 a third level makes rxode2 draw per subject
  # and level.
  # Built from literals: CRAN rxode2 5.1.8 turns `events$OCC` into a factor in
  # place during the solve above, so an rbind() onto `events` would read the
  # new level 3 as NA.
  extra <- data.frame(
    id = c(rep(1:6, each = 2L), 1L),
    time = c(rep(c(1, 2), 6L), 3),
    evid = c(rep(0L, 12L), 2L),
    OCC = c(rep(1:2, each = 6L), 3L)
  )
  extra <- extra[order(extra$id, extra$time), ]
  per_level <- as.data.frame(rxode2::rxSolve(mod, extra))
  expect_silent(assertDrawsPerLevel(per_level, "etaiov", "OCC"))
})

# --- the rule -----------------------------------------------------------------

# A model function whose ini() has `eta ~ 0.25 | group` and the `extra` ini()
# lines, as an rxUi; every eta they declare is used in model(). `vignette` NULL
# leaves the field out.
.nestFixtureUi <- function(group = "OCC", eta = "etaiov", vignette = "Fixture_article", extra = character()) {
  extra_etas <- trimws(unlist(strsplit(sub("~.*$", "", extra[grepl("~", extra, fixed = TRUE)]), "+", fixed = TRUE)))
  text <- c(
    "function() {",
    if (!is.null(vignette)) sprintf("  vignette <- \"%s\"", vignette),
    "  ini({",
    "    lcl <- log(5)",
    "    etacl ~ 0.09",
    sprintf("    %s ~ 0.25 | %s", eta, group),
    paste0("    ", extra),
    "    addSd <- 0.1",
    "  })",
    "  model({",
    sprintf("    cl <- exp(%s)", paste(c("lcl", "etacl", eta, extra_etas), collapse = " + ")),
    "    cp <- 100 / cl",
    "    cp ~ add(addSd)",
    "  })",
    "}"
  )
  suppressWarnings(suppressMessages(nlmixr2est::nlmixr(eval(parse(text = paste(text, collapse = "\n"))))))
}

# A package source directory whose vignettes/articles holds `Fixture_article.Rmd`
# with `code` in one chunk.
.nestFixtureArticles <- function(code, header = "```{r sim}", name = "Fixture_article", env = parent.frame()) {
  pkg <- file.path(withr::local_tempdir(.local_envir = env), "pkg")
  dir.create(file.path(pkg, "vignettes", "articles"), recursive = TRUE)
  writeLines(c("# Title", "", header, code, "```"), file.path(pkg, "vignettes", "articles", paste0(name, ".Rmd")))
  pkg
}

.nestRuleIssues <- function(ui, pkg, model = "Fixture_occ") {
  .checkNestingAssertion(ui, model, packageDir = pkg)
}

.callOk <- "nlmixr2lib:::assertDrawsPerLevel(sim, eta = \"etaiov\", by = \"OCC\")"

test_that("a nested eta with the helper called on its eta and group in the article is clean", {
  skip_if_not_installed("nlmixr2est")
  ui <- .nestFixtureUi()
  cases <- list(
    full = .callOk,
    bare = "assertDrawsPerLevel(sim, eta = \"etaiov\", by = \"OCC\")",
    positional = "assertDrawsPerLevel(sim, \"etaiov\", \"OCC\")",
    reordered = "assertDrawsPerLevel(by = \"OCC\", sim = sim, eta = \"etaiov\", n = 3L)",
    exported = "nlmixr2lib::assertDrawsPerLevel(sim, eta = \"etaiov\", by = \"OCC\")",
    piped = "sim |> nlmixr2lib:::assertDrawsPerLevel(eta = \"etaiov\", by = \"OCC\")",
    magrittr = "sim %>% nlmixr2lib:::assertDrawsPerLevel(eta = \"etaiov\", by = \"OCC\")",
    magrittr_bare = "sim %>% assertDrawsPerLevel(\"etaiov\", \"OCC\")",
    several = "assertDrawsPerLevel(sim, eta = c(\"other\", \"etaiov\"), by = \"OCC\")"
  )
  for (nm in names(cases)) {
    dir <- .nestFixtureArticles(c("sim <- run()", cases[[nm]]))
    expect_equal(nrow(.nestRuleIssues(ui, dir)), 0L, label = nm)
  }
})

test_that("a nested eta without a matching call is an error naming the eta and the group", {
  skip_if_not_installed("nlmixr2est")
  ui <- .nestFixtureUi()
  none <- .nestRuleIssues(ui, .nestFixtureArticles("sim <- run()"))
  expect_equal(nrow(none), 1L)
  expect_identical(none$category, "nesting_assertion")
  expect_identical(none$severity, "error")
  expect_identical(none$name, "etaiov")
  expect_match(
    none$message,
    "`etaiov ~ ... | OCC` is drawn per level of OCC: the article has no assertDrawsPerLevel() call",
    fixed = TRUE
  )
  expect_match(none$suggestion, "assertDrawsPerLevel(sim, eta = ", fixed = TRUE)

  wrong <- list(
    group = "assertDrawsPerLevel(sim, eta = \"etaiov\", by = \"STUDY\")",
    eta = "assertDrawsPerLevel(sim, eta = \"etacl\", by = \"OCC\")",
    twogroups = "assertDrawsPerLevel(sim, eta = \"etaiov\", by = c(\"OCC\", \"id\"))"
  )
  for (nm in names(wrong)) {
    v <- .nestRuleIssues(ui, .nestFixtureArticles(wrong[[nm]]))
    expect_equal(nrow(v), 1L, label = nm)
    expect_match(
      v$message,
      "no assertDrawsPerLevel() call in the article has `eta` containing \"etaiov\" and `by = \"OCC\"`",
      fixed = TRUE
    )
  }
  not_literal <- .nestRuleIssues(
    ui,
    .nestFixtureArticles(c("nm <- \"etaiov\"", "assertDrawsPerLevel(sim, eta = nm, by = \"OCC\")"))
  )
  expect_match(not_literal$message, "1 call(s) have an `eta` or `by` that is not a string literal", fixed = TRUE)
})

test_that("a call in a chunk that does not run does not count, however eval is written", {
  skip_if_not_installed("nlmixr2est")
  ui <- .nestFixtureUi()
  headers <- c("```{r sim, eval = FALSE}", "```{r sim, eval=F}")
  for (h in headers) {
    expect_equal(nrow(.nestRuleIssues(ui, .nestFixtureArticles(.callOk, header = h))), 1L, label = h)
  }
  # Every YAML spelling of FALSE that knitr reads, and R's own spellings.
  falsy <- c(paste("#| eval:", .yamlFalse), "#| eval = FALSE", "#| eval = F")
  for (opt in falsy) {
    expect_equal(nrow(.nestRuleIssues(ui, .nestFixtureArticles(c(opt, .callOk)))), 1L, label = opt)
  }
  for (opt in c("#| eval: true", "#| eval: yes", "#| eval: on", "#| eval: y", "#| echo: false")) {
    expect_equal(nrow(.nestRuleIssues(ui, .nestFixtureArticles(c(opt, .callOk)))), 0L, label = opt)
  }
  expect_equal(nrow(.nestRuleIssues(ui, .nestFixtureArticles(.callOk, header = "```{r sim, eval = TRUE}"))), 0L)
})

test_that("a chunk fenced with four backticks is read, and is closed by four", {
  skip_if_not_installed("nlmixr2est")
  ui <- .nestFixtureUi()
  base <- withr::local_tempdir()
  four <- function(code, header = "````{r sim}", close = "````") {
    pkg <- tempfile("pkg", tmpdir = base)
    dir.create(file.path(pkg, "vignettes", "articles"), recursive = TRUE)
    writeLines(
      c("# Title", "", header, code, close),
      file.path(pkg, "vignettes", "articles", "Fixture_article.Rmd")
    )
    pkg
  }
  expect_equal(nrow(.nestRuleIssues(ui, four(.callOk))), 0L)
  # A three-backtick line inside the chunk does not close it, so the call after it counts.
  expect_equal(nrow(.nestRuleIssues(ui, four(c("x <- '", "```", "'", .callOk)))), 0L)
  expect_equal(nrow(.nestRuleIssues(ui, four(.callOk, header = "````{r sim, eval = FALSE}"))), 1L)
})

test_that("a call in a verbatim fenced block that merely shows a chunk does not count", {
  skip_if_not_installed("nlmixr2est")
  ui <- .nestFixtureUi()
  pkg <- file.path(withr::local_tempdir(), "pkg")
  dir.create(file.path(pkg, "vignettes", "articles"), recursive = TRUE)
  writeLines(
    c("# Title", "", "````markdown", "```{r}", .callOk, "```", "````"),
    file.path(pkg, "vignettes", "articles", "Fixture_article.Rmd")
  )
  expect_equal(nrow(.nestRuleIssues(ui, pkg)), 1L)
})

test_that("a chunk that is never closed is an error, not a missing call", {
  skip_if_not_installed("nlmixr2est")
  ui <- .nestFixtureUi()
  pkg <- file.path(withr::local_tempdir(), "pkg")
  dir.create(file.path(pkg, "vignettes", "articles"), recursive = TRUE)
  writeLines(
    c("# Title", "", "```{r sim}", .callOk, "```", "", "```{r tail}", "x <- 1"),
    file.path(pkg, "vignettes", "articles", "Fixture_article.Rmd")
  )
  v <- .nestRuleIssues(ui, pkg)
  expect_equal(nrow(v), 1L)
  expect_match(v$message, "the chunk at line 7 is never closed, so the article cannot be read in full", fixed = TRUE)
  # An unclosed chunk that does not run is not code.
  writeLines(
    c("# Title", "", "```{r sim}", .callOk, "```", "", "```{r tail, eval = FALSE}", "x <- 1"),
    file.path(pkg, "vignettes", "articles", "Fixture_article.Rmd")
  )
  expect_equal(nrow(.nestRuleIssues(ui, pkg)), 0L)
})

test_that("an article that cannot be read, or has a chunk that does not parse, is an error", {
  skip_if_not_installed("nlmixr2est")
  ui <- .nestFixtureUi()
  empty <- .nestFixtureArticles("1")
  expect_match(.nestRuleIssues(.nestFixtureUi(vignette = NULL), empty)$message, "has no `vignette` field", fixed = TRUE)
  expect_match(
    .nestRuleIssues(.nestFixtureUi(vignette = "Missing_article"), empty)$message,
    "the article `Missing_article.Rmd` named by the model's `vignette` field is not in vignettes/articles or vignettes",
    fixed = TRUE
  )
  broken <- .nestFixtureArticles(c(.callOk, "x <- (1 +"))
  v <- .nestRuleIssues(ui, broken)
  expect_equal(nrow(v), 1L)
  expect_match(
    v$message,
    "the article has no assertDrawsPerLevel() call; the chunk at line 3 does not parse",
    fixed = TRUE
  )
  # The call is in a chunk that parses and a later chunk does not.
  later <- .nestFixtureArticles(c(.callOk, "```", "", "```{r later}", "x <- (1 +"))
  v <- .nestRuleIssues(ui, later)
  expect_equal(nrow(v), 1L)
  expect_match(
    v$message,
    "the chunk at line 7 does not parse, so the article cannot be read in full",
    fixed = TRUE
  )
})

test_that("an article whose chunks the reader cannot take at face value fails the rule, with the call present", {
  skip_if_not_installed("nlmixr2est")
  ui <- .nestFixtureUi()
  # What runs after the call is unknown once eval is set for the whole article.
  setter <- .nestFixtureArticles(c(.callOk, "```", "", "```{r later}", "knitr::opts_chunk$set(eval = FALSE)"))
  v <- .nestRuleIssues(ui, setter)
  expect_equal(nrow(v), 1L)
  expect_match(
    v$message,
    paste0(
      "the chunk at line 7 sets the knitr chunk option `eval` for the chunks after it, ",
      "so which chunks run is unknown, so the article cannot be read in full"
    ),
    fixed = TRUE
  )
  # A pipe into a form that is not rewritten may hide the call.
  piped <- .nestFixtureArticles(c(
    .callOk,
    "```",
    "",
    "```{r later}",
    "res <- sim %>% {assertDrawsPerLevel(., eta = \"x\", by = \"OCC\")}"
  ))
  v <- .nestRuleIssues(ui, piped)
  expect_equal(nrow(v), 1L)
  expect_match(
    v$message,
    "the chunk at line 7 pipes into a `{`, `(` or `pkg::f` form that the reader does not rewrite",
    fixed = TRUE
  )
  # A pipe that is rewritten is read in full.
  fine <- .nestFixtureArticles(c(.callOk, "```", "", "```{r later}", "res <- sim %>% invisible()"))
  expect_equal(nrow(.nestRuleIssues(ui, fine)), 0L)
})

test_that("an article in vignettes/ beside articles/ is found", {
  skip_if_not_installed("nlmixr2est")
  pkg <- .nestFixtureArticles("1")
  writeLines(c("```{r}", .callOk, "```"), file.path(pkg, "vignettes", "Fixture_top.Rmd"))
  expect_equal(nrow(.nestRuleIssues(.nestFixtureUi(vignette = "Fixture_top"), pkg)), 0L)
})

test_that("the rule is silent outside a source tree, without a nested eta, or for an evidenced above-subject group", {
  skip_if_not_installed("nlmixr2est")
  outside <- .nestRuleIssues(.nestFixtureUi(), NULL)
  expect_identical(outside$severity, "info")
  expect_match(outside$message, "^not checked: the model is not in the inst/modeldb of a package source tree")
  plain <- suppressWarnings(suppressMessages(nlmixr2est::nlmixr(function() {
    ini({
      lcl <- log(5)
      etacl ~ 0.09
      addSd <- 0.1
    })
    model({
      cl <- exp(lcl + etacl)
      cp <- 100 / cl
      cp ~ add(addSd)
    })
  })))
  expect_equal(nrow(.nestRuleIssues(plain, .nestFixtureArticles("1"))), 0L)
  study <- .nestFixtureUi(group = "SIDN", eta = "etalcl_study", vignette = NULL)
  expect_equal(nrow(.nestRuleIssues(study, .nestFixtureArticles("1"), model = "Qi_2024_vosoritide")), 0L)
  expect_equal(nrow(.nestRuleIssues(study, .nestFixtureArticles("1"), model = "Other_2030_model")), 1L)
  # The allowlist is per group: a below-subject eta of an allowlisted model is checked.
  mixed <- .nestFixtureUi(extra = "etalcl_study ~ 0.04 | SIDN")
  v <- .nestRuleIssues(mixed, .nestFixtureArticles("1"), model = "Qi_2024_vosoritide")
  expect_identical(v$name, "etaiov")
})

test_that("each uncovered eta of a model is reported, and a correlated block yields both etas", {
  skip_if_not_installed("nlmixr2est")
  ui <- .nestFixtureUi(extra = c("etaiov2 + etaiov3 ~ c(0.1, 0.01, 0.1) | OCC", "etaother ~ 0.2 | MD_CATHETER"))
  expect_identical(
    .nestedEtaRows(ui),
    data.frame(
      eta = c("etaiov", "etaiov2", "etaiov3", "etaother"),
      group = c("OCC", "OCC", "OCC", "MD_CATHETER"),
      stringsAsFactors = FALSE
    )
  )
  code <- c(
    "assertDrawsPerLevel(sim, eta = c(\"etaiov\", \"etaiov3\"), by = \"OCC\")",
    "assertDrawsPerLevel(sim, eta = \"etaother\", by = \"MD_CATHETER\")"
  )
  v <- .nestRuleIssues(ui, .nestFixtureArticles(code))
  expect_identical(v$name, "etaiov2")
})

test_that(".checkOneModel() runs the rule on a model of a source tree, not on a model given as a function", {
  skip_if_not_installed("nlmixr2est")
  ui <- .nestFixtureUi(vignette = "No_such_article_in_the_source_tree")
  pkg <- .nestFixtureArticles("1")
  res <- suppressWarnings(suppressMessages(.checkOneModel(ui, verbose = FALSE, packageDir = pkg)))
  hit <- res[res$category == "nesting_assertion", ]
  expect_equal(nrow(hit), 1L)
  expect_identical(hit$severity, "error")
  # A model of the user's own, given as a function, belongs to no source tree.
  alone <- suppressWarnings(suppressMessages(.checkOneModel(ui, verbose = FALSE)))
  expect_equal(sum(alone$category == "nesting_assertion" & alone$severity == "error"), 0L)
  expect_equal(sum(alone$category == "nesting_assertion" & alone$severity == "info"), 1L)
})

test_that("checkModelConventions() reads the source tree from the tag buildModelDb() puts on a model", {
  skip_if_not_installed("nlmixr2est")
  ui <- .nestFixtureUi(vignette = "No_such_article_in_the_source_tree")
  expect_null(.resolveModel(ui)$packageDir)
  pkg <- .nestFixtureArticles("1")
  attr(ui, "nlmixr2libPackageDir") <- pkg
  expect_identical(.resolveModel(ui)$packageDir, pkg)
  res <- suppressWarnings(suppressMessages(checkModelConventions(ui, verbose = FALSE)))
  expect_equal(sum(res$category == "nesting_assertion"), 1L)
})

test_that("a registered model is checked against the source tree its file is in", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2est")
  path <- .modelDbFile("Lindauer_2025_risperidone_oral")
  src <- .packageDirOfModelFile(path)
  skip_if(is.null(src), "the model library is not in a source tree (installed package)")
  expect_true(dir.exists(file.path(src, "vignettes", "articles")))
  res <- suppressWarnings(suppressMessages(.checkOneModel("Lindauer_2025_risperidone_oral", verbose = FALSE)))
  expect_equal(sum(res$category == "nesting_assertion"), 0L)
})

# A package source tree on disk: DESCRIPTION, inst/modeldb/<model>.R holding the
# fixture model, and vignettes/articles/Fixture_article.Rmd holding `code` (the
# articles directory is left out when `code` is NULL).
.nestFixtureTree <- function(code, model = "Fixture_occ_model", env = parent.frame()) {
  pkg <- file.path(withr::local_tempdir(.local_envir = env), "src", "pkg")
  dir.create(file.path(pkg, "inst", "modeldb"), recursive = TRUE)
  writeLines(c("Package: fixture", "Version: 0.0.1"), file.path(pkg, "DESCRIPTION"))
  writeLines(
    c(
      paste0(model, " <- function() {"),
      "  description <- \"Fixture\"",
      "  vignette <- \"Fixture_article\"",
      "  ini({",
      "    lcl <- log(5)",
      "    etacl ~ 0.09",
      "    etaiov ~ 0.25 | OCC",
      "    addSd <- 0.1",
      "  })",
      "  model({",
      "    cl <- exp(lcl + etacl + etaiov)",
      "    cp <- 100 / cl",
      "    cp ~ add(addSd)",
      "  })",
      "}"
    ),
    file.path(pkg, "inst", "modeldb", paste0(model, ".R"))
  )
  if (!is.null(code)) {
    dir.create(file.path(pkg, "vignettes", "articles"), recursive = TRUE)
    writeLines(
      c("```{r sim}", code, "```"),
      file.path(pkg, "vignettes", "articles", "Fixture_article.Rmd")
    )
  }
  pkg
}

test_that(".packageDirOfModelFile() names the tree whose inst/modeldb holds the file", {
  pkg <- .nestFixtureTree(.callOk)
  file <- file.path(pkg, "inst", "modeldb", "Fixture_occ_model.R")
  expect_identical(.packageDirOfModelFile(file), normalizePath(pkg, winslash = "/"))
  # A file in a category folder of inst/modeldb.
  dir.create(file.path(pkg, "inst", "modeldb", "specificDrugs"))
  expect_identical(
    .packageDirOfModelFile(file.path(pkg, "inst", "modeldb", "specificDrugs", "M.R")),
    normalizePath(pkg, winslash = "/")
  )
  # Not in inst/modeldb, no DESCRIPTION at the root, or not a path.
  expect_null(.packageDirOfModelFile(file.path(pkg, "R", "M.R")))
  installed <- file.path(withr::local_tempdir(), "lib", "pkg", "modeldb", "M.R")
  expect_null(.packageDirOfModelFile(installed))
  bare <- file.path(withr::local_tempdir(), "inst", "modeldb", "M.R")
  expect_null(.packageDirOfModelFile(bare))
  for (bad in list(NULL, NA_character_, "", c(file, file))) {
    expect_null(.packageDirOfModelFile(bad))
  }
})

test_that("a model file of a source tree is checked against that tree's articles, whichever package runs the build", {
  skip_if_not_installed("nlmixr2est")
  # The tree is not the loaded package: its articles, and only its, decide.
  good <- .nestFixtureTree(.callOk)
  bad <- .nestFixtureTree("sim <- run()")
  for (case in list(list(pkg = good, n = 0L), list(pkg = bad, n = 1L))) {
    dir <- file.path(case$pkg, "inst", "modeldb")
    res <- suppressWarnings(suppressMessages(.modeldbFileRow(dir, "Fixture_occ_model.R")))
    n <- if (is.null(res$errors)) 0L else sum(res$errors$category == "nesting_assertion")
    expect_equal(n, case$n)
    # The article the verdict depended on is recorded with its hash, and the
    # place it was not found as absent.
    article <- file.path(case$pkg, "vignettes", "articles", "Fixture_article.Rmd")
    expect_identical(
      res$articles,
      c(
        "vignettes/articles/Fixture_article.Rmd" = unname(tools::md5sum(article)),
        "vignettes/Fixture_article.Rmd" = NA_character_
      )
    )
  }
})

test_that("a source tree without vignettes/articles skips the rule, says so in an info issue, and checks nothing", {
  skip_if_not_installed("nlmixr2est")
  ui <- .nestFixtureUi()
  # Normalized as .packageDirOfModelFile() returns it, so the note of the
  # direct call and of the file-row path name the same directory.
  pkg <- normalizePath(.nestFixtureTree(NULL), winslash = "/")
  res <- .checkNestingAssertion(ui, "Fixture_occ_model", packageDir = pkg)
  expect_equal(nrow(res), length(.nestedEtaRows(ui)$eta))
  expect_identical(unique(res$category), "nesting_assertion")
  expect_identical(unique(res$severity), "info")
  expect_identical(sort(res$name), sort(.nestedEtaRows(ui)$eta))
  expect_identical(
    unique(res$message),
    paste0(
      "not checked: ",
      pkg,
      " has no vignettes/articles, so the article that asserts the draws cannot be read"
    )
  )
  row <- suppressWarnings(suppressMessages(.modeldbFileRow(file.path(pkg, "inst", "modeldb"), "Fixture_occ_model.R")))
  expect_equal(sum(row$errors$category == "nesting_assertion"), 0L)
  # One note for the model, whatever the number of its nested etas.
  expect_identical(row$notes, unique(res$message))
})

test_that("a model outside a source tree is not checked, and its info issue says why", {
  skip_if_not_installed("nlmixr2est")
  ui <- .nestFixtureUi()
  res <- .checkNestingAssertion(ui, "Fixture_occ_model", packageDir = NULL)
  expect_identical(unique(res$severity), "info")
  expect_identical(
    unique(res$message),
    paste0(
      "not checked: the model is not in the inst/modeldb of a package source tree, ",
      "so the article that asserts its draws cannot be found"
    )
  )
  # A model whose group is above the subject on purpose has nothing to check or to say.
  study <- .nestFixtureUi(group = "SIDN", eta = "etalcl_study", vignette = NULL)
  expect_equal(nrow(.checkNestingAssertion(study, "Qi_2024_vosoritide", packageDir = NULL)), 0L)
})

test_that("the build session prints one summary line per reason a rule did not run", {
  expect_silent(.modeldbNotesSummary(character()))
  expect_silent(.modeldbNotesSummary(NULL))
  msgs <- testthat::capture_messages(
    .modeldbNotesSummary(c("not checked: a", "not checked: b", "not checked: a"))
  )
  expect_identical(
    msgs,
    c("nesting_assertion not checked: a (2 model(s))\n", "nesting_assertion not checked: b (1 model(s))\n")
  )
})

test_that("a directory walk over a tree without articles says once that the rule did not run", {
  skip_if_not_installed("nlmixr2est")
  pkg <- .nestFixtureTree(NULL)
  withr::defer(.conventionErrorsReset())
  msgs <- testthat::capture_messages(
    suppressWarnings(suppressPackageStartupMessages(
      .addDirToModelDbCached(file.path(pkg, "inst", "modeldb"), list())
    ))
  )
  line <- grep("^nesting_assertion not checked", msgs, value = TRUE)
  expect_length(line, 1L)
  expect_match(line, "has no vignettes/articles", fixed = TRUE)
  expect_match(line, "(1 model(s))", fixed = TRUE)
})

test_that("the above-subject allowlist names only nested groups that still exist, with evidence", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2est")
  above <- .nestingAboveSubjectGroups
  expect_true(all(nzchar(above$evidence)))
  for (i in seq_len(nrow(above))) {
    ui <- suppressWarnings(suppressMessages(nlmixr2est::nlmixr(readModelDb(above$model[[i]]))))
    expect_true(above$group[[i]] %in% .nestedEtaRows(ui)$group, label = above$model[[i]])
  }
})

# The models of the library that have a below-subject `| G` eta, with their
# articles' calls, and the proof that the rule goes red when the call is removed.
.nestedLibraryModels <- c(
  "Bindellini_2025_cefazolin",
  "ElKhateeb_2023_tacrolimus",
  "ElKhateeb_2023_tacrolimus_ckdstage",
  "ElKhateeb_2023_tacrolimus_egfr",
  "Lindauer_2025_risperidone_oral"
)

test_that("the library's below-subject models have their draws asserted, and lose that when the call goes", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2est")
  src <- .packageDirOfModelFile(.modelDbFile(.nestedLibraryModels[[1L]]))
  skip_if(is.null(src), "the model library is not in a source tree (installed package)")
  articles <- .nestingArticleDir(src)
  expect_false(is.null(articles))
  scratch <- file.path(withr::local_tempdir(), "pkg")
  dir.create(file.path(scratch, "vignettes", "articles"), recursive = TRUE)
  for (m in .nestedLibraryModels) {
    ui <- suppressWarnings(suppressMessages(nlmixr2est::nlmixr(readModelDb(m))))
    expect_gt(nrow(.nestedEtaRows(ui)), 0L, label = m)
    expect_equal(nrow(.checkNestingAssertion(ui, m, packageDir = src)), 0L, label = m)
    # The same article with the call disarmed: assertDrawsPerLevel( -> invisible(.
    path <- file.path(articles, paste0(ui$meta$vignette, ".Rmd"))
    txt <- readLines(path, warn = FALSE)
    expect_true(any(grepl("assertDrawsPerLevel(", txt, fixed = TRUE)), label = m)
    writeLines(
      gsub("assertDrawsPerLevel(", "invisible(", txt, fixed = TRUE),
      file.path(scratch, "vignettes", "articles", basename(path))
    )
    red <- .checkNestingAssertion(ui, m, packageDir = scratch)
    expect_equal(sort(red$name), sort(.nestedEtaRows(ui)$eta), label = m)
    expect_true(all(red$severity == "error"), label = m)
  }
})

# Counts calls to the per-file loader, delegating to the real one.
.nestBuildSpy <- new.env(parent = emptyenv())

.nestCountingFileRow <- function(dir, file) {
  .nestBuildSpy$count <- .nestBuildSpy$count + 1L
  .nestBuildSpy$fileRow(dir = dir, file = file)
}

test_that("a model with a nested eta is cached with its article and built again only when either changes", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2est")
  # A library model that passes every check, in a tree of its own with its article.
  model <- "Lindauer_2025_risperidone_oral"
  src <- .sourceTreeRoot()
  srcArticle <- file.path(src, "vignettes", "articles", "Lindauer_2025_risperidone.Rmd")
  .skipIfNoSourceTree(srcArticle, "the Lindauer 2025 article")
  pkg <- file.path(withr::local_tempdir(), "src", "pkg")
  dir <- file.path(pkg, "inst", "modeldb")
  dir.create(dir, recursive = TRUE)
  dir.create(file.path(pkg, "vignettes", "articles"), recursive = TRUE)
  writeLines(c("Package: fixture", "Version: 0.0.1"), file.path(pkg, "DESCRIPTION"))
  file.copy(file.path(src, "inst", "modeldb", "specificDrugs", paste0(model, ".R")), dir)
  article <- file.path(pkg, "vignettes", "articles", basename(srcArticle))
  file.copy(srcArticle, article)
  file <- paste0(model, ".R")
  .nestBuildSpy$count <- 0L
  .nestBuildSpy$fileRow <- nlmixr2lib:::.modeldbFileRow
  testthat::local_mocked_bindings(.modeldbFileRow = .nestCountingFileRow, .package = "nlmixr2lib")
  withr::defer(nlmixr2lib:::.conventionErrorsReset())

  cold <- suppressMessages(suppressWarnings(nlmixr2lib:::.addDirToModelDbCached(dir, entries = list())))
  expect_identical(.nestBuildSpy$count, 1L)
  expect_named(cold$entries, file)
  expect_identical(
    cold$entries[[file]]$articles,
    c(
      "vignettes/articles/Lindauer_2025_risperidone.Rmd" = unname(tools::md5sum(article)),
      "vignettes/Lindauer_2025_risperidone.Rmd" = NA_character_
    )
  )

  # Nothing changed: the cached row is used and the model is not built.
  warm <- suppressMessages(suppressWarnings(nlmixr2lib:::.addDirToModelDbCached(dir, entries = cold$entries)))
  expect_identical(.nestBuildSpy$count, 1L)
  expect_identical(warm$entries, cold$entries)

  # The article no longer asserts the draws: the model is built again, the
  # error is found, and the entry is dropped.
  writeLines(c("```{r}", "sim <- run()", "```"), article)
  nlmixr2lib:::.conventionErrorsReset()
  changed <- suppressMessages(suppressWarnings(nlmixr2lib:::.addDirToModelDbCached(dir, entries = cold$entries)))
  expect_identical(.nestBuildSpy$count, 2L)
  errors <- get(".conventionErrorEnv", envir = asNamespace("nlmixr2lib"))$byModel
  expect_identical(unique(errors[[model]]$category), "nesting_assertion")
  expect_length(changed$entries, 0L)

  # An article that appears where there was none is a change as well.
  expect_identical(
    nlmixr2lib:::.modeldbArticleHashes(
      pkg,
      c("vignettes/none.Rmd", "vignettes/articles/Lindauer_2025_risperidone.Rmd")
    ),
    c(
      "vignettes/none.Rmd" = NA_character_,
      "vignettes/articles/Lindauer_2025_risperidone.Rmd" = unname(tools::md5sum(article))
    )
  )
  expect_null(nlmixr2lib:::.modeldbArticleHashes(NULL, "vignettes/none.Rmd"))
  expect_null(nlmixr2lib:::.modeldbArticleHashes(pkg, character()))
  expect_identical(nlmixr2lib:::.nestingArticleCandidates(NULL), character())
  expect_identical(nlmixr2lib:::.nestingArticleCandidates(NA_character_), character())
})
