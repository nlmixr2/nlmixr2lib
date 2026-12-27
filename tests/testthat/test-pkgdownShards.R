test_that("the pkgdown render matrix matches PKGDOWN_SHARDS", {
  # PKGDOWN_SHARDS tells .github/scripts/pkgdown-parallel-build.R how many
  # slices to cut the article list into; matrix.shard decides how many jobs
  # claim one. GitHub cannot compute the matrix from the env expression, so the
  # two are kept in step by hand -- and by hand they drift. A matrix shorter
  # than PKGDOWN_SHARDS silently DROPS the articles of every unclaimed slice,
  # and the assemble job's "Verify every article arrived" step is the only
  # thing that would catch it, one failed run later.
  path <- file.path(.sourceTreeRoot(), ".github", "workflows", "pkgdown.yaml")
  .skipIfNoSourceTree(path, "pkgdown.yaml")
  lines <- readLines(path, warn = FALSE)

  # The assemble job also sets PKGDOWN_SHARDS, to "", which has no digits.
  declared <- grep('^\\s*PKGDOWN_SHARDS:\\s*"[0-9]+"\\s*$', lines, value = TRUE)
  expect_length(declared, 1L)
  nshards <- as.integer(sub('^[^"]*"([0-9]+)".*$', "\\1", declared))
  expect_gte(nshards, 1L)

  matrixLine <- grep("^\\s*shard:\\s*\\[[0-9, ]+\\]\\s*$", lines, value = TRUE)
  expect_length(matrixLine, 1L)
  shards <- as.integer(strsplit(
    gsub("[^0-9,]", "", sub("^[^\\[]*\\[", "", matrixLine)),
    ","
  )[[1]])

  expect_identical(shards, seq_len(nshards))
})
