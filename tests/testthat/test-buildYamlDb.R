# The point of these is that the reader can go RED. A register whose schema only
# ever passes manufactures confidence; each case below is a real defect class the
# Markdown registers carried -- a narrowed multi-name heading, a field invented in
# one entry, a value with prose appended, a duplicate canonical, and a continuous
# covariate holding a reference_category.

skip_if_not_installed("yaml")
skip_if_not_installed("withr")

# A register directory with the given entry files written into it.
.testRegister <- function(entries, schema) {
  dir <- withr::local_tempdir(.local_envir = parent.frame())
  writeLines(schema, file.path(dir, "_schema.yaml"))
  for (nm in names(entries)) {
    writeLines(entries[[nm]], file.path(dir, nm))
  }
  dir
}

.paramSchema <- c(
  "register: parameters",
  "data_object: parameterRegister",
  "required: [names, type, role]",
  "permitted: [names, name_notes, type, role, example_models, notes]",
  "fields:",
  "  names: {type: character, min_len: 1, pattern: '^[A-Za-z][A-Za-z0-9_]*$'}",
  "  name_notes: {type: list}",
  "  role: {type: character, len: 1}",
  "  example_models: {type: character, pattern: '[.]R$'}",
  "  notes: {type: character, len: 1}",
  "  type:",
  "    type: character",
  "    len: 1",
  "    choices: [paper-named-param, bare-pk]"
)

test_that("a multi-name entry keys every one of its names to the one entry", {
  dir <- .testRegister(
    list(
      "konset.yaml" = c(
        "names: [konset, koffset, lkonset]",
        "type: paper-named-param",
        "role: Onset and offset rate constants.",
        "example_models: [Martini_2012_example.R]"
      )
    ),
    .paramSchema
  )
  reg <- buildYamlDb(dir)
  expect_identical(reg$order, c("konset", "koffset", "lkonset"))
  expect_length(reg$entries, 3L)
  expect_identical(reg$entries[["lkonset"]]$role, "Onset and offset rate constants.")
  # Every name resolves to the same object, which is what a comma-separated
  # heading could not guarantee.
  expect_identical(reg$entries[["konset"]], reg$entries[["koffset"]])
})

test_that("a file beginning `_` is schema, not an entry", {
  dir <- .testRegister(
    list(
      "konset.yaml" = c("names: [konset]", "type: bare-pk", "role: A role."),
      "_notes.yaml" = c("names: [notanentry]", "type: bare-pk", "role: x")
    ),
    .paramSchema
  )
  expect_identical(buildYamlDb(dir)$order, "konset")
})

test_that("an unknown field is refused", {
  dir <- .testRegister(
    list(
      "konset.yaml" = c("names: [konset]", "type: bare-pk", "role: A role.", "further_example: Rathi_2021_belantamab.R")
    ),
    .paramSchema
  )
  expect_error(buildYamlDb(dir), "further_example")
})

test_that("a missing required field is refused", {
  dir <- .testRegister(
    list("konset.yaml" = c("names: [konset]", "type: bare-pk")),
    .paramSchema
  )
  expect_error(buildYamlDb(dir), "role")
})

test_that("a type outside the register's vocabulary is refused", {
  dir <- .testRegister(
    list("konset.yaml" = c("names: [konset]", "type: stratum-level", "role: A role.")),
    .paramSchema
  )
  expect_error(buildYamlDb(dir), "stratum-level")
})

test_that("two files registering one name are refused", {
  dir <- .testRegister(
    list(
      "konset.yaml" = c("names: [konset]", "type: bare-pk", "role: One."),
      "koffset.yaml" = c("names: [koffset, konset]", "type: bare-pk", "role: Two.")
    ),
    .paramSchema
  )
  expect_error(buildYamlDb(dir), "already registered")
})

test_that("entry files that differ only by letter case are refused", {
  # Checked on the paths, since a case-insensitive file system cannot hold the
  # pair this guards against.
  expect_error(
    .yamlDbCheckFileCase(c("reg/ANC.yaml", "reg/MBL.yaml", "reg/mbl.yaml", "reg/Psa.yaml", "reg/psa.yaml")),
    "entry files that differ only by letter case: MBL.yaml, Psa.yaml, mbl.yaml, psa.yaml; put their names in one file",
    fixed = TRUE
  )
  files <- c("reg/ANC.yaml", "reg/anc_count.yaml")
  expect_identical(.yamlDbCheckFileCase(files), files)
  expect_identical(.yamlDbCheckFileCase(character()), character())
})

test_that("a file not named for its first name is refused", {
  dir <- .testRegister(
    list("wrongname.yaml" = c("names: [konset]", "type: bare-pk", "role: A role.")),
    .paramSchema
  )
  expect_error(buildYamlDb(dir), "named for")
})

test_that("an example model that is not a .R file is refused", {
  dir <- .testRegister(
    list(
      "konset.yaml" = c("names: [konset]", "type: bare-pk", "role: A role.", "example_models: [Martini_2012_example]")
    ),
    .paramSchema
  )
  expect_error(buildYamlDb(dir))
})

test_that("name_notes may only gloss names the entry declares", {
  dir <- .testRegister(
    list(
      "konset.yaml" = c(
        "names: [konset]",
        "type: bare-pk",
        "role: A role.",
        "name_notes:",
        "  koffset: not a name of this entry"
      )
    ),
    .paramSchema
  )
  expect_error(buildYamlDb(dir), "name_notes")
})

test_that("a continuous covariate carrying a reference_category is refused", {
  covSchema <- c(
    "register: covariates",
    "data_object: covariateRegister",
    "required: [names, type, description]",
    "permitted: [names, type, description, units, reference_category]",
    "fields:",
    "  names: {type: character, min_len: 1}",
    "  description: {type: character, len: 1}",
    "  units: {type: character, len: 1}",
    "  reference_category: {type: character, len: 1}",
    "  type: {type: character, len: 1, choices: [binary, continuous, count]}",
    "rules:",
    "  - when: {type: [continuous, count]}",
    "    then_absent: [reference_category]"
  )
  bad <- .testRegister(
    list(
      "CRCL.yaml" = c(
        "names: [CRCL]",
        "type: continuous",
        "description: Creatinine clearance.",
        "reference_category: 'n/a'"
      )
    ),
    covSchema
  )
  expect_error(buildYamlDb(bad), "reference_category")

  # The same field is legitimate on a binary covariate.
  ok <- .testRegister(
    list(
      "SEXF.yaml" = c("names: [SEXF]", "type: binary", "description: Female sex indicator.", "reference_category: male")
    ),
    covSchema
  )
  expect_identical(buildYamlDb(ok)$order, "SEXF")
})

test_that("a register with no schema beside its entries is refused", {
  dir <- withr::local_tempdir()
  writeLines(c("names: [konset]", "type: bare-pk", "role: x"), file.path(dir, "konset.yaml"))
  expect_error(buildYamlDb(dir), "_schema.yaml")
})
