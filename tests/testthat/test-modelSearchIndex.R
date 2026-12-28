# The model search index (R/modelSearchIndex.R) and the script that searches it
# in the browser (pkgdown/assets/model-search.js). The fixture library is in
# helper-modelSearch.R.

.modelSearchFixtureIndex <- function(dir) {
  .modelSearchFixtureTree(dir)
  nlmixr2lib:::.modelSearchIndex(
    modeldb = .modelSearchFixtureModeldb(),
    modelDir = file.path(dir, "inst", "modeldb"),
    registers = .modelSearchFixtureRegisters()
  )
}

# The number of records of `index` carrying value `key` of facet `type`,
# counted without the browser script.
.modelSearchRecordsWith <- function(index, type, key) {
  id <- which(vapply(index$facets[[type]], `[[`, character(1), "k") == key) - 1L
  stopifnot(length(id) == 1L)
  sum(vapply(index$records, function(r) id %in% r$f[[type]], logical(1)))
}

test_that(".modelFileMetadata() reads literal metadata and runs no model code", {
  dir <- withr::local_tempdir()
  # Forward slashes, because the path is written into R source below.
  sentinel <- normalizePath(file.path(dir, "ran"), winslash = "/", mustWork = FALSE)
  file <- file.path(dir, "m.R")
  writeLines(
    c(
      "m <- function() {",
      '  description <- paste0("a", "b")',
      '  reference <- c("x", "y")',
      sprintf('  covariateData <- list(WT = list(units = "kg", note = file.create("%s")))', sentinel),
      "  population <- list(n = 10 / 2, species = NULL)",
      "  compartmentData <- helper()",
      '  vignette <- "not a search field"',
      "  ini({",
      "    lcl <- 1",
      "  })",
      "}"
    ),
    file
  )
  meta <- nlmixr2lib:::.modelFileMetadata(file)
  expect_identical(meta$reference, c("x", "y"))
  expect_identical(meta$population, list(n = 5, species = NULL))
  # `description` and `vignette` are not read from the file at all.
  expect_identical(names(meta), c("reference", "population"))
  # A value that needs any other function is reported, not evaluated.
  expect_identical(attr(meta, "unread"), c("covariateData", "compartmentData"))
  expect_false(file.exists(sentinel))
})

test_that(".modelFileMetadata() rejects a file that holds no model function", {
  dir <- withr::local_tempdir()
  empty <- file.path(dir, "empty.R")
  file.create(empty)
  expect_error(nlmixr2lib:::.modelFileMetadata(empty), "no model function found")
  notFn <- file.path(dir, "notfn.R")
  writeLines("x <- 1", notFn)
  expect_error(nlmixr2lib:::.modelFileMetadata(notFn), "does not assign a function")
  expect_error(nlmixr2lib:::.modelFileMetadata(file.path(dir, "absent.R")), "does not exist")
})

test_that(".modelSearchSpecies() drops strain and sex and knows a non-species", {
  expect_identical(nlmixr2lib:::.modelSearchSpecies("Rat (Sprague-Dawley, male)"), "rat")
  expect_identical(nlmixr2lib:::.modelSearchSpecies("Cynomolgus monkey, female"), "cynomolgus monkey")
  expect_identical(nlmixr2lib:::.modelSearchSpecies("in vitro (Escherichia coli MG1655 culture)"), "in vitro")
  expect_identical(nlmixr2lib:::.modelSearchSpecies("human"), "human")
  for (none in list(character(0), "", "none", "Not applicable (simulation)", "TODO: from source paper", "NA")) {
    expect_identical(nlmixr2lib:::.modelSearchSpecies(none), character(0))
  }
})

test_that(".modelSearchSuffixMap() matches a suffix only after an underscore", {
  expect_identical(
    nlmixr2lib:::.modelSearchSuffixMap(
      c("central_m1", "central_m11", "m1", "cl_m1_child", "vc"),
      c("m1", "child", "m11")
    ),
    list(central_m1 = "m1", central_m11 = "m11", m1 = character(0), cl_m1_child = "child", vc = character(0))
  )
  expect_identical(nlmixr2lib:::.modelSearchSuffixMap(character(0), "m1"), structure(list(), names = character(0)))
})

test_that(".modelSearchShards() packs records into runs under the byte limit", {
  expect_identical(nlmixr2lib:::.modelSearchShards(c(5, 5, 5), 10), c(1L, 1L, 2L))
  expect_identical(nlmixr2lib:::.modelSearchShards(c(5, 5, 5), 100), c(1L, 1L, 1L))
  # A record over the limit is a run of its own rather than an error.
  expect_identical(nlmixr2lib:::.modelSearchShards(c(3, 50, 3, 3), 10), c(1L, 2L, 3L, 3L))
  expect_identical(nlmixr2lib:::.modelSearchShards(numeric(0), 10), integer(0))
  expect_identical(nlmixr2lib:::.modelSearchShards(7, 10), 1L)
})

test_that(".searchJson() writes strings, numbers, arrays and objects", {
  json <- nlmixr2lib:::.searchJson
  expect_identical(json("a"), '"a"')
  expect_identical(json(I("a")), '["a"]')
  expect_identical(json(c("a", "b")), '["a","b"]')
  expect_identical(json(character(0)), "[]")
  expect_identical(json(I(integer(0))), "[]")
  expect_identical(json(3L), "3")
  expect_identical(json(I(0:2)), "[0,1,2]")
  expect_identical(json(100000L), "100000")
  expect_identical(json(TRUE), "true")
  expect_identical(json(NULL), "null")
  expect_identical(json(NA_character_), "null")
  expect_identical(json(c(1L, NA)), "[1,null]")
  expect_identical(json(list()), "[]")
  expect_identical(json(structure(list(), names = character(0))), "{}")
  expect_identical(json(list("a", 1L)), '["a",1]')
  expect_identical(
    json(list(k = "WT", n = 2L, a = I("WEIG"), f = list(cov = I(0L)))),
    '{"k":"WT","n":2,"a":["WEIG"],"f":{"cov":[0]}}'
  )
  expect_identical(json('say "hi"\\now\n\ttab\001'), '"say \\"hi\\"\\\\now\\n\\ttab "')
  expect_identical(json("caf\u00e9 \u03bcg"), "\"caf\u00e9 \u03bcg\"")
  expect_error(json(Inf), "non-finite")
  expect_error(json(Sys.Date()), "cannot write an object of class Date")
  expect_error(json(list(a = 1, a = 2)), "unique, non-empty names")
  expect_error(json(list(a = 1, 2)), "unique, non-empty names")
})

test_that(".searchJsonAppend() adds items to a JSON array file", {
  dir <- withr::local_tempdir()
  path <- file.path(dir, "a.json")
  writeLines("[]", path)
  nlmixr2lib:::.searchJsonAppend(path, c('{"a":1}', '{"a":2}'))
  expect_identical(readLines(path), '[{"a":1},{"a":2}]')
  nlmixr2lib:::.searchJsonAppend(path, '{"a":3}')
  expect_identical(readLines(path), '[{"a":1},{"a":2},{"a":3}]')
  nlmixr2lib:::.searchJsonAppend(path, character(0))
  expect_identical(readLines(path), '[{"a":1},{"a":2},{"a":3}]')
  writeLines('{"a":1}', path)
  expect_error(nlmixr2lib:::.searchJsonAppend(path, '{"a":2}'), "does not hold a JSON array")
})

test_that(".modelSearchIndex() groups models by article and describes facets from the registers", {
  built <- .modelSearchFixtureIndex(withr::local_tempdir())
  index <- built$index
  expect_identical(index$version, 1L)
  expect_identical(index$count, 3L)
  expect_identical(names(index$facets), c("cov", "par", "cmt", "lvl", "met", "spm", "sp"))

  expect_equal(
    index$facets$cov,
    list(
      list(k = "WT", n = 1L, l = "body weight", s = "Demographics", a = I("WEIG")),
      list(k = "XCOV", n = 1L)
    )
  )
  # `cl` and `kfn` are registered through their estimated names `lcl` and
  # `lkfn`, and `kfn` has its own note in a family entry; `vc` is unregistered
  # but shared by every record; `ka`, `km` and `cl_child` belong to one record
  # and no register, so they are left out.
  expect_equal(
    index$facets$par,
    list(
      list(k = "cl", n = 2L, l = "log-transformed clearance", s = "PK"),
      list(k = "kfn", n = 1L, l = "formation rate of the metabolite"),
      list(k = "vc", n = 3L),
      list(k = "vmax", n = 1L, l = "maximum elimination rate")
    )
  )
  expect_equal(index$facets$cmt, list(list(k = "central", n = 2L, l = "central compartment.", s = "Core")))
  expect_equal(index$facets$lvl, list(list(k = "child", n = 1L, l = "age-band stratum levels")))
  expect_equal(index$facets$met, list(list(k = "m1", n = 1L, l = "first metabolite suffix")))
  expect_equal(
    index$facets$spm,
    list(list(k = "administration site", n = 1L), list(k = "plasma", n = 1L), list(k = "whole blood", n = 1L))
  )
  expect_equal(index$facets$sp, list(list(k = "human", n = 1L), list(k = "rat", n = 1L)))

  expect_equal(
    index$records,
    list(
      list(
        v = "Able_2020_drugone",
        c = "specificDrugs",
        a = "Able",
        y = "2020",
        d = I(c("Drugone", "Drugone child")),
        n = I(c("Able_2020_drugone", "Able_2020_drugone_child")),
        s = "One-compartment model for drugone in adults",
        f = list(cov = I(0:1), par = I(c(0L, 2L)), cmt = I(0L), lvl = I(0L), met = I(0L), spm = I(0:1), sp = I(0L))
      ),
      list(
        v = "Baker_2021_drugtwo",
        c = "specificDrugs",
        a = "Baker",
        y = "2021",
        d = I("Drugtwo"),
        n = I("Baker_2021_drugtwo"),
        s = "Saturable-elimination model for drugtwo",
        f = list(par = I(1:3), cmt = I(0L), spm = I(2L), sp = I(1L))
      ),
      list(
        v = "",
        c = "other",
        a = "",
        y = "",
        d = I("PK test"),
        n = I("PK_test"),
        s = "A template",
        f = list(par = I(c(0L, 2L)))
      )
    )
  )
  expect_identical(
    built$text,
    list(
      list(
        r = "Able A, Zed Z. Drugone PK. J Test. 2020.",
        s = "One-compartment model for drugone in adults\nOne-compartment model for drugone in children",
        x = paste0(
          "healthy <adults>; children; Human; human; drugone; metabolite one; ",
          "Body weight; A covariate no register describes"
        )
      ),
      list(
        r = "Baker B. Drugtwo PK. J Test. 2021.",
        s = "Saturable-elimination model for drugtwo",
        x = "none; Rat (Sprague-Dawley, male); drugtwo"
      ),
      list(r = "", s = "A template", x = "")
    )
  )
  expect_identical(built$unread, data.frame(model = character(0), field = character(0), stringsAsFactors = FALSE))
})

test_that(".modelSearchIndex() is the same in any collation locale", {
  res <- .collateBothLocales(function() {
    nlmixr2lib:::.searchJson(.modelSearchFixtureIndex(withr::local_tempdir())$index)
  })
  expect_identical(res$other, res$C, info = res$locale)
})

test_that(".modelSearchIndex() fails on input it cannot index", {
  dir <- withr::local_tempdir()
  .modelSearchFixtureTree(dir)
  modelDir <- file.path(dir, "inst", "modeldb")
  db <- .modelSearchFixtureModeldb()
  regs <- .modelSearchFixtureRegisters()
  expect_error(nlmixr2lib:::.modelSearchIndex(db[0, ], modelDir, regs), "at least 1 row")
  expect_error(nlmixr2lib:::.modelSearchIndex(db[, c("name", "label")], modelDir, regs), "must.include|missing")
  expect_error(nlmixr2lib:::.modelSearchIndex(db, file.path(dir, "absent"), regs), "exist")
  gone <- db
  gone$filename[[1]] <- "specificDrugs/Gone_2020_x.R"
  expect_error(nlmixr2lib:::.modelSearchIndex(gone, modelDir, regs), "not found under .*Gone_2020_x")
})

test_that(".modelSearchIndex() reports metadata it could not read", {
  dir <- withr::local_tempdir()
  .modelSearchFixtureTree(dir)
  modelDir <- file.path(dir, "inst", "modeldb")
  writeLines(
    c(
      "PK_test <- function() {",
      '  description <- "A template"',
      "  reference <- lookup()",
      "  covariateData <- makeCovariates()",
      "}"
    ),
    file.path(modelDir, "PK_test.R")
  )
  built <- nlmixr2lib:::.modelSearchIndex(.modelSearchFixtureModeldb(), modelDir, .modelSearchFixtureRegisters())
  expect_identical(
    built$unread,
    data.frame(model = c("PK_test", "PK_test"), field = c("reference", "covariateData"), stringsAsFactors = FALSE)
  )
  # The model is still indexed, by what the registry knows of it.
  expect_identical(built$index$records[[3]]$n, I("PK_test"))
  expect_identical(built$text[[3]], list(r = "", s = "A template", x = ""))
})

# A citation built by code (a helper call, a variable) cannot be read for the
# search index, and nothing else would notice: the model builds and checks
# clean. This runs wherever the tests do, so a model's own branch sees it.
test_that("the citation of every shipped model is a literal", {
  skip_on_cran()
  modelDir <- system.file("modeldb", package = "nlmixr2lib")
  files <- file.path(modelDir, nlmixr2lib::modeldb$filename)
  expect_gt(length(files), 0L)
  env <- nlmixr2lib:::.modelSearchLiteralEnv()
  unread <- vapply(
    files,
    function(f) "reference" %in% attr(nlmixr2lib:::.modelFileMetadata(f, env), "unread"),
    logical(1)
  )
  expect_identical(nlmixr2lib::modeldb$name[unread], character(0))
})

test_that(".modelSearchExcludedPaths() lists the model articles and the generated tables", {
  dir <- withr::local_tempdir()
  .modelSearchFixtureTree(dir)
  expect_identical(
    nlmixr2lib:::.modelSearchExcludedPaths(dir),
    c(
      "articles/Able_2020_drugone.html",
      "articles/Baker_2021_drugtwo.html",
      "articles/covariate-columns.html",
      "articles/list-of-models.html",
      "articles/model-search.html"
    )
  )
  expect_error(nlmixr2lib:::.modelSearchExcludedPaths(file.path(dir, "absent")), "exist")
})

test_that(".modelSearchPkgdownRecords() gives one search-box record per excluded article", {
  index <- .modelSearchFixtureIndex(withr::local_tempdir())$index
  recs <- nlmixr2lib:::.modelSearchPkgdownRecords(
    index,
    url = "https://example.org/pkg",
    paths = c("articles/Able_2020_drugone.html", "articles/other.html")
  )
  # Baker's article is not excluded from pkgdown's index, so pkgdown indexes it
  # itself; the template has no article to point at.
  expect_identical(
    recs,
    list(
      list(
        path = "https://example.org/pkg/articles/Able_2020_drugone.html",
        id = "",
        dir = "Models",
        previous_headings = "",
        what = "Drugone, Drugone child (Able 2020)",
        title = "Drugone, Drugone child (Able 2020)",
        text = "One-compartment model for drugone in adults",
        code = "Able_2020_drugone Able_2020_drugone_child"
      )
    )
  )
  expect_identical(nlmixr2lib:::.modelSearchPkgdownRecords(index, "https://example.org/pkg/", character(0)), list())
})

test_that(".writeModelSearchIndex() writes the index, its text shards and the search-box records", {
  dir <- withr::local_tempdir()
  .modelSearchFixtureTree(dir)
  site <- file.path(dir, "docs")
  dir.create(file.path(site, "model-search"), recursive = TRUE)
  writeLines('[{"path":"reference/x.html"}]', file.path(site, "search.json"))
  # A shard left by an earlier, larger build must not survive.
  writeLines("stale", file.path(site, "model-search", "text-9.json"))

  expect_message(
    res <- nlmixr2lib:::.writeModelSearchIndex(
      site,
      dir,
      url = "https://example.org/pkg/",
      modeldb = .modelSearchFixtureModeldb(),
      registers = .modelSearchFixtureRegisters(),
      shardBytes = 250
    ),
    "Model search index: 3 records in 3 files.* 2 records added to search.json; 0 metadata field"
  )
  expect_identical(basename(res$files), c("index.json", "text-1.json", "text-2.json"))
  expect_identical(.collateListFiles(file.path(site, "model-search")), c("index.json", "text-1.json", "text-2.json"))
  expect_identical(res$pkgdownRecords, 2L)

  # One id for the whole build, on the index and on every shard.
  id <- res$index$id
  expect_match(id, "^[0-9a-f]{32}$")
  shard1 <- readLines(file.path(site, "model-search", "text-1.json"))
  expect_identical(
    shard1[[1]],
    paste0(
      '{"id":"',
      id,
      '","from":0,"count":1,"text":[{"r":"Able A, Zed Z. Drugone PK. J Test. 2020.",',
      '"s":"One-compartment model for drugone in adults\\nOne-compartment model for drugone in children",',
      '"x":"healthy <adults>; children; Human; human; drugone; metabolite one; ',
      'Body weight; A covariate no register describes"}]}'
    )
  )
  shard2 <- readLines(file.path(site, "model-search", "text-2.json"))
  expect_true(startsWith(shard2[[1]], paste0('{"id":"', id, '","from":1,"count":2,"text":[{"r":"Baker B.')))

  index <- paste(readLines(file.path(site, "model-search", "index.json")), collapse = "\n")
  expect_true(endsWith(
    index,
    paste0(
      '"id":"',
      id,
      '","text":[{"file":"text-1.json","from":0,"count":1},{"file":"text-2.json","from":1,"count":2}]}'
    )
  ))
  expect_true(startsWith(index, '{"version":1,"count":3,"facets":{"cov":[{"k":"WT","n":1,'))

  search <- readLines(file.path(site, "search.json"))
  expect_true(startsWith(
    search,
    '[{"path":"reference/x.html"},{"path":"https://example.org/pkg/articles/Able_2020_drugone.html",'
  ))
  expect_true(grepl('"path":"https://example.org/pkg/articles/Baker_2021_drugtwo.html"', search, fixed = TRUE))

  # A second run must not add the model records twice.
  expect_error(
    nlmixr2lib:::.writeModelSearchIndex(
      site,
      dir,
      url = "https://example.org/pkg/",
      modeldb = .modelSearchFixtureModeldb(),
      registers = .modelSearchFixtureRegisters()
    ),
    "already holds model records"
  )
  again <- suppressMessages(
    nlmixr2lib:::.writeModelSearchIndex(
      site,
      dir,
      modeldb = .modelSearchFixtureModeldb(),
      registers = .modelSearchFixtureRegisters(),
      pkgdownIndex = FALSE
    )
  )
  expect_identical(again$pkgdownRecords, 0L)
  expect_identical(readLines(file.path(site, "search.json")), search)
  # The same content has the same id, so an unchanged site is not re-fetched.
  expect_identical(again$index$id, id)
})

test_that(".writeModelSearchIndex() gives a changed library a new id", {
  dir <- withr::local_tempdir()
  .modelSearchFixtureTree(dir)
  site <- file.path(dir, "docs")
  dir.create(site)
  first <- suppressMessages(
    nlmixr2lib:::.writeModelSearchIndex(
      site,
      dir,
      modeldb = .modelSearchFixtureModeldb(),
      registers = .modelSearchFixtureRegisters()
    )
  )
  db <- .modelSearchFixtureModeldb()
  db$description[[1]] <- "A different template"
  second <- suppressMessages(
    nlmixr2lib:::.writeModelSearchIndex(site, dir, modeldb = db, registers = .modelSearchFixtureRegisters())
  )
  expect_false(identical(first$index$id, second$index$id))
})

test_that(".pkgdownSiteUrl() reads the one site address", {
  dir <- withr::local_tempdir()
  expect_error(nlmixr2lib:::.pkgdownSiteUrl(dir), "does not exist")
  yml <- file.path(dir, "_pkgdown.yml")
  writeLines(c("url: https://example.org/pkg/", "", "navbar:", "  url: nested"), yml)
  expect_identical(nlmixr2lib:::.pkgdownSiteUrl(dir), "https://example.org/pkg/")
  writeLines('url: "https://example.org/quoted"  ', yml)
  expect_identical(nlmixr2lib:::.pkgdownSiteUrl(dir), "https://example.org/quoted")
  writeLines(c("template:", "  bootstrap: 5"), yml)
  expect_error(nlmixr2lib:::.pkgdownSiteUrl(dir), "expected one top-level `url:`.* found 0")
  writeLines(c("url: a", "url: b"), yml)
  expect_error(nlmixr2lib:::.pkgdownSiteUrl(dir), "found 2")
})

test_that(".modelFileAuthorYear() reads Author_Year_drug names only", {
  expect_identical(
    nlmixr2lib:::.modelFileAuthorYear("specificDrugs/Able_2020_drugone.R"),
    c(author = "Able", year = "2020")
  )
  expect_identical(
    nlmixr2lib:::.modelFileAuthorYear("Comisar_2025b_rimegepant_adult.R"),
    c(author = "Comisar", year = "2025b")
  )
  for (other in c("PK_1cmt.R", "NA_NA_lidocaine.R", "Able_2020.R", "igg_kim_2006.R", "Able_20_x.R")) {
    expect_null(nlmixr2lib:::.modelFileAuthorYear(other), info = other)
  }
})

test_that(".writeModelSearchIndex() needs a built site and writes no search.json of its own", {
  dir <- withr::local_tempdir()
  .modelSearchFixtureTree(dir)
  expect_error(
    nlmixr2lib:::.writeModelSearchIndex(
      file.path(dir, "docs"),
      dir,
      modeldb = .modelSearchFixtureModeldb(),
      registers = .modelSearchFixtureRegisters()
    ),
    "exist"
  )
  site <- file.path(dir, "docs")
  dir.create(site)
  res <- suppressMessages(
    nlmixr2lib:::.writeModelSearchIndex(
      site,
      dir,
      modeldb = .modelSearchFixtureModeldb(),
      registers = .modelSearchFixtureRegisters()
    )
  )
  expect_identical(res$pkgdownRecords, 0L)
  expect_false(file.exists(file.path(site, "search.json")))
  expect_identical(basename(res$files), c("index.json", "text-1.json"))
})

test_that(".assertSiteFileSizes() names a file over its limit", {
  dir <- withr::local_tempdir()
  dir.create(file.path(dir, "articles"))
  writeBin(raw(1000), file.path(dir, "index.html"))
  writeBin(raw(3000), file.path(dir, "search.json"))
  writeBin(raw(5000), file.path(dir, "articles", "big.html"))
  expect_equal(nlmixr2lib:::.assertSiteFileSizes(dir, maxMb = 1, limits = c("search.json" = 1)), 0.009)
  expect_error(
    nlmixr2lib:::.assertSiteFileSizes(dir, maxMb = 0.004, limits = c("search.json" = 1)),
    "articles/big.html: 0.0 MB \\(limit 0.004 MB\\)"
  )
  # search.json answers to its own limit, not the general one.
  expect_error(
    nlmixr2lib:::.assertSiteFileSizes(dir, maxMb = 1, limits = c("search.json" = 0.002)),
    "search.json: 0.0 MB \\(limit 0.002 MB\\)"
  )
  expect_error(nlmixr2lib:::.assertSiteFileSizes(withr::local_tempdir()), "no files found in the built site")
  expect_error(nlmixr2lib:::.assertSiteFileSizes(file.path(dir, "absent")), "exist")
  # The two pages that grow with the library have ceilings of their own.
  expect_identical(
    formals(nlmixr2lib:::.assertSiteFileSizes)$limits,
    quote(c(search.json = 20, `articles/list-of-models.html` = 8, `articles/covariate-columns.html` = 8))
  )
})

test_that(".siteFileSizes() lists every file, largest first", {
  dir <- withr::local_tempdir()
  dir.create(file.path(dir, "articles"))
  writeBin(raw(1000), file.path(dir, "index.html"))
  writeBin(raw(5000), file.path(dir, "articles", "big.html"))
  writeBin(raw(1000), file.path(dir, "a.json"))
  expect_identical(
    nlmixr2lib:::.siteFileSizes(dir),
    data.frame(file = c("articles/big.html", "a.json", "index.html"), mb = c(0.005, 0.001, 0.001))
  )
  expect_error(nlmixr2lib:::.siteFileSizes(withr::local_tempdir()), "no files found in the built site")
  expect_error(nlmixr2lib:::.siteFileSizes(file.path(dir, "absent")), "exist")
})

# The browser script, run under node against the fixture index: each query has
# a known answer (tests/testthat/modelSearch/check.js).
test_that("model-search.js answers known queries on the fixture index", {
  script <- file.path(.sourceTreeRoot(), "pkgdown", "assets", "model-search.js")
  .skipIfNoSourceTree(script)
  node <- Sys.which("node")
  if (!nzchar(node) && !nzchar(Sys.getenv("NLMIXR2LIB_REQUIRE_SOURCE_TREE"))) {
    skip("node is not installed")
  }
  dir <- withr::local_tempdir()
  .modelSearchFixtureTree(dir)
  site <- file.path(dir, "docs")
  dir.create(site)
  suppressMessages(
    nlmixr2lib:::.writeModelSearchIndex(
      site,
      dir,
      modeldb = .modelSearchFixtureModeldb(),
      registers = .modelSearchFixtureRegisters(),
      shardBytes = 250
    )
  )
  out <- suppressWarnings(system2(
    node,
    c(shQuote(test_path("modelSearch", "check.js")), shQuote(script), shQuote(file.path(site, "model-search"))),
    stdout = TRUE,
    stderr = TRUE
  ))
  expect_identical(attr(out, "status"), NULL, info = paste(out, collapse = "\n"))
  expect_identical(out[length(out)], "model-search.js: all checks passed")

  # The page wiring, through a stand-in for the DOM (modelSearch/page.js).
  out <- suppressWarnings(system2(
    node,
    c(shQuote(test_path("modelSearch", "page.js")), shQuote(script), shQuote(file.path(site, "model-search"))),
    stdout = TRUE,
    stderr = TRUE
  ))
  expect_identical(attr(out, "status"), NULL, info = paste(out, collapse = "\n"))
  expect_identical(out[length(out)], "model-search.js page wiring: all checks passed")
})

# The index of the real library: every model is in exactly one record, the
# files stay small enough to load in a browser, and the script's answer to a
# facet query agrees with a count made here in R.
test_that("the index of the shipped library is complete and small", {
  root <- .sourceTreeRoot()
  script <- file.path(root, "pkgdown", "assets", "model-search.js")
  .skipIfNoSourceTree(script)
  .skipIfNoSourceTree(file.path(root, "vignettes", "articles"), "vignettes/articles")
  node <- Sys.which("node")
  if (!nzchar(node) && !nzchar(Sys.getenv("NLMIXR2LIB_REQUIRE_SOURCE_TREE"))) {
    skip("node is not installed")
  }
  site <- withr::local_tempdir()
  writeLines("[]", file.path(site, "search.json"))
  res <- suppressMessages(nlmixr2lib:::.writeModelSearchIndex(site, root, url = "https://example.org/"))

  names <- unlist(lapply(res$index$records, `[[`, "n"))
  expect_identical(sort(names), sort(nlmixr2lib::modeldb$name))
  articles <- vapply(res$index$records, `[[`, character(1), "v")
  expect_identical(anyDuplicated(articles[nzchar(articles)]), 0L)
  expect_setequal(articles[nzchar(articles)], stats::na.omit(nlmixr2lib::modeldb$vignette))
  # Unreadable metadata costs that model its facets. A few models build theirs
  # with helper code; a jump means a new idiom the reader should learn.
  expect_lt(nrow(res$unread), 0.01 * nrow(nlmixr2lib::modeldb))

  # What a browser downloads: the index when the page opens (GitHub Pages
  # compresses it about fourfold), each text shard in the background, and
  # search.json when the navbar search box is first used.
  mb <- file.size(res$files) / 1e6
  expect_lt(mb[[1]], 8)
  expect_true(all(mb[-1] < 2.5))
  expect_lt(file.size(file.path(site, "search.json")) / 1e6, 10)

  queries <- c("cov:wt", "param:vmax", "cmt:transit1", "specimen:csf")
  out <- suppressWarnings(system2(
    node,
    c(
      shQuote(test_path("modelSearch", "count.js")),
      shQuote(script),
      shQuote(file.path(site, "model-search")),
      shQuote(queries)
    ),
    stdout = TRUE,
    stderr = TRUE
  ))
  expect_identical(attr(out, "status"), NULL, info = paste(out, collapse = "\n"))
  expected <- c(
    .modelSearchRecordsWith(res$index, "cov", "WT"),
    .modelSearchRecordsWith(res$index, "par", "vmax"),
    .modelSearchRecordsWith(res$index, "cmt", "transit1"),
    .modelSearchRecordsWith(res$index, "spm", "CSF")
  )
  expect_true(all(expected > 0L))
  expect_identical(as.integer(out), as.integer(expected))
})
