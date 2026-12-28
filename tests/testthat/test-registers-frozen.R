# The markdown registers are FROZEN. Nothing merges them any more.
#
# A markdown register is one contiguous document, so two branches editing
# neighbouring entries conflict and the consolidation resolves every conflict
# in the incoming branch's favour, which silently reverts what the base had
# accumulated. That cost a full session of hand repair per fold. The YAML under
# data-raw/registers/ is one file per entry, so two branches adding entries
# create two files and git merges them without a conflict.
#
# A branch cut before the migration still edits the markdown. Its changes are
# NOT merged: `data-raw/convert-registers/convert-branch.R` converts the
# entries it added into YAML, and the markdown stays as it is here.
#
# These hashes are of the lines joined with "\n", not of the file's bytes: the
# repository checks out with core.autocrlf=true on some machines, so a byte
# hash would depend on the platform rather than on the content. md5 through
# `tools`, not `digest`, so the test adds no dependency to declare.
.frozenHash <- function(path) {
  tmp <- tempfile()
  on.exit(unlink(tmp), add = TRUE)
  writeLines(paste(readLines(path, warn = FALSE), collapse = "\n"), tmp, useBytes = TRUE)
  unname(tools::md5sum(tmp))
}
FROZEN_REGISTERS <- c(
  `compartment-names.md` = "b302e061c5d3ca792185a3f40e94fb9d",
  `covariate-columns.md` = "4ab68cb1e703dfca6d6638433b5c3dd7",
  `parameter-names.md` = "54f807c8fe8742c2d057f7ab06c19296"
)

test_that("the markdown registers are unchanged: their content moved to YAML", {
  dir <- file.path(.sourceTreeRoot(), "inst", "references")
  .skipIfNoSourceTree(dir, "inst/references")
  for (nm in names(FROZEN_REGISTERS)) {
    path <- file.path(dir, nm)
    expect_true(file.exists(path), info = nm)
    if (!file.exists(path)) {
      next
    }
    expect_identical(
      .frozenHash(path),
      unname(FROZEN_REGISTERS[[nm]]),
      info = paste0(
        nm,
        " changed. The markdown registers are frozen and are not merged: ",
        "convert the branch's entries with ",
        "data-raw/convert-registers/convert-branch.R and restore this file."
      )
    )
  }
})

test_that("every markdown entry still has a YAML entry, so nothing was stranded", {
  skip_if_not_installed("yaml")
  root <- .sourceTreeRoot()
  .skipIfNoSourceTree(file.path(root, "data-raw", "registers"), "data-raw/registers")
  registered <- unlist(lapply(
    list.dirs(file.path(root, "data-raw", "registers"), recursive = FALSE),
    function(d) {
      f <- list.files(d, pattern = "[.]yaml$")
      tools::file_path_sans_ext(f[!startsWith(f, "_")])
    }
  ))
  for (md in names(FROZEN_REGISTERS)) {
    path <- file.path(root, "inst", "references", md)
    if (!file.exists(path)) {
      next
    }
    heads <- grep("^### ", readLines(path, warn = FALSE), value = TRUE)
    first <- vapply(
      heads,
      function(h) {
        h <- sub("\\s*\\(\\*\\*.*\\*\\*\\)\\s*$", "", sub("^###\\s+", "", h))
        gsub("`", "", trimws(strsplit(h, ",")[[1]])[[1]])
      },
      character(1),
      USE.NAMES = FALSE
    )
    first <- first[grepl("^[A-Za-z0-9_][A-Za-z0-9_]*$", first)]
    # The frozen markdown still spells covariate effects `cov_<cov>_<param>`.
    first <- sub("^((eta)?l?)cov_", "\\1cov_", first)
    expect_identical(
      sort(setdiff(first, registered)),
      character(0),
      info = paste(md, "has entries with no YAML file; they were never converted")
    )
  }
})
