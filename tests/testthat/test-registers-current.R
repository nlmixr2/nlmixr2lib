# While task branches are still in flight they edit inst/references/*.md, but
# the package reads the registers compiled from data-raw/registers/*.yaml. A
# markdown edit that is not converted is therefore SILENTLY IGNORED: the new
# canonical never registers, and checkModelConventions() then rejects the very
# model the branch added it for. This gate is what makes that impossible --
# the conversion step cannot be forgotten, because forgetting it goes red.
#
# It retires with the markdown. When inst/references/*.md are deleted and the
# YAML becomes the authored form, delete this file with them.

# The source tree, which an installed package does not have: data-raw is
# Rbuildignored, so the gate skips rather than fails there -- the same way
# checkNamingRegisters() returns clean when its directories are absent.
.registerSourceRoot <- function() {
  d <- normalizePath(test_path(".."), winslash = "/", mustWork = FALSE)
  for (i in seq_len(6L)) {
    if (
      file.exists(file.path(d, "DESCRIPTION")) &&
        dir.exists(file.path(d, "data-raw", "convert-registers"))
    ) {
      return(d)
    }
    parent <- dirname(d)
    if (identical(parent, d)) {
      break
    }
    d <- parent
  }
  NA_character_
}

test_that("the committed YAML registers are current with the markdown they convert from", {
  skip_if_not_installed("yaml")
  root <- .registerSourceRoot()
  skip_if(is.na(root), "package source tree not available (data-raw is Rbuildignored)")

  env <- new.env(parent = globalenv())
  withr::with_dir(root, {
    sys.source(file.path(root, "data-raw/convert-registers/parse-markdown.R"), envir = env)
    sys.source(file.path(root, "data-raw/convert-registers/to-yaml.R"), envir = env)
    sys.source(file.path(root, "data-raw/convert-registers/convert.R"), envir = env)
    fresh <- env$collectRegisters()
  })

  # Through as.yaml and back, so the in-memory entry is normalised exactly as
  # writing it to a file and reading it again would normalise it.
  roundTrip <- function(x) yaml::yaml.load(yaml::as.yaml(x))

  for (tg in names(fresh$byTarget)) {
    dir <- file.path(root, "data-raw/registers", tg)
    expect_true(dir.exists(dir), info = tg)
    committed <- setdiff(
      tools::file_path_sans_ext(list.files(dir, pattern = "[.]yaml$")),
      "_schema"
    )
    committed <- committed[!startsWith(committed, "_")]
    expected <- names(fresh$byTarget[[tg]])

    expect_identical(
      sort(setdiff(expected, committed)),
      character(0),
      info = sprintf("%s: the markdown has entries with no committed YAML file", tg)
    )
    expect_identical(
      sort(setdiff(committed, expected)),
      character(0),
      info = sprintf("%s: committed YAML files the markdown no longer has", tg)
    )

    for (stem in intersect(expected, committed)) {
      expect_identical(
        yaml::read_yaml(file.path(dir, paste0(stem, ".yaml"))),
        roundTrip(fresh$byTarget[[tg]][[stem]]),
        info = sprintf("%s/%s.yaml is behind inst/references/", tg, stem)
      )
    }
  }
})

test_that("every register directory has a schema and every entry validates", {
  skip_if_not_installed("yaml")
  root <- .registerSourceRoot()
  skip_if(is.na(root), "package source tree not available (data-raw is Rbuildignored)")
  dirs <- list.dirs(file.path(root, "data-raw/registers"), recursive = FALSE)
  expect_gt(length(dirs), 0L)
  for (d in dirs) {
    expect_true(file.exists(file.path(d, "_schema.yaml")), info = basename(d))
    expect_no_error(nlmixr2lib:::buildYamlDb(d))
  }
})
