test_that("the naming registers are structurally clean", {
  # The gate on the shipped registers. checkModelConventions() checks the names
  # a MODEL uses; this checks the REGISTERS that define them.
  #
  # If this fails, read the `detail` column: each row names the register, the
  # entry file and the entry.
  root <- .sourceTreeRoot()
  .skipIfNoSourceTree(file.path(root, "data-raw", "registers"), "registers")
  issues <- checkNamingRegisters(root)
  expect_equal(
    nrow(issues),
    0L,
    info = paste0(
      "\n",
      paste(utils::capture.output(print(issues)), collapse = "\n")
    )
  )
})

# A source tree holding one model file and the registers of `entries`, a list
# of register -> entry file -> fields. The schemas are the shipped ones, so a
# fixture cannot drift from the vocabulary the real registers are held to.
.registerFixture <- function(entries, model, env = parent.frame()) {
  schemas <- file.path(.sourceTreeRoot(), "data-raw", "registers")
  .skipIfNoSourceTree(schemas, "registers")
  tmp <- withr::local_tempdir(.local_envir = env)
  registers <- file.path(tmp, "data-raw", "registers")
  dir.create(registers, recursive = TRUE)
  dir.create(file.path(tmp, "inst", "modeldb"), recursive = TRUE)
  writeLines(model, file.path(tmp, "inst", "modeldb", "Real_2020_drug.R"))
  file.copy(file.path(schemas, "_schema-common.yaml"), registers)
  for (register in names(entries)) {
    dir <- file.path(registers, register)
    dir.create(dir)
    file.copy(file.path(schemas, register, "_schema.yaml"), dir)
    for (f in names(entries[[register]])) {
      entry <- entries[[register]][[f]]
      # `names` and `pattern` are lists in an entry file; yaml writes a
      # length-one character vector as a scalar.
      for (field in intersect(c("names", "pattern"), names(entry))) {
        entry[[field]] <- as.list(entry[[field]])
      }
      yaml::write_yaml(entry, file.path(dir, f))
    }
  }
  tmp
}

.real <- "Real_2020_drug.R"

test_that("checkNamingRegisters detects each defect class it claims to", {
  # A gate that cannot go red is worse than no gate, so prove each check fires
  # on exactly the entry that contains its defect.
  tmp <- .registerFixture(
    list(
      covariates = list(
        "CLEAN.yaml" = list(names = "CLEAN", type = "binary", example_models = .real),
        "DUP.yaml" = list(names = c("DUP", "CLEAN"), type = "binary", example_models = .real),
        "ORPHAN.yaml" = list(names = "ORPHAN", type = "binary", example_models = "Nonexistent_1999_ghost.R"),
        "UNUSED.yaml" = list(names = "UNUSED", type = "binary", example_models = .real),
        "BARE.yaml" = list(names = "BARE", type = "binary"),
        "XREF.yaml" = list(names = "XREF", type = "binary", example_models = .real, notes = "see [[does_not_exist]]."),
        "NOTYPE.yaml" = list(names = "NOTYPE", example_models = .real),
        "BADTYPE.yaml" = list(names = "BADTYPE", type = "wibble", example_models = .real),
        "OLD.yaml" = list(names = "OLD", deprecated = TRUE, notes = "superseded"),
        "CITE.yaml" = list(
          names = "CITE",
          type = "binary",
          example_models = .real,
          notes = "not `Ghost_1996_digoxin.R`."
        ),
        "SHAPE.yaml" = list(
          kind = "pattern",
          pattern = "SHAPE_<x>",
          type = "binary",
          example_models = "Ghost_2001_shape.R"
        )
      )
    ),
    model = "x <- CLEAN + DUP + ORPHAN + BARE + XREF + NOTYPE + BADTYPE + CITE + SCALAR"
  )
  covariates <- file.path(tmp, "data-raw", "registers", "covariates")
  writeLines(c("names: SCALAR", "type: binary", paste("example_models:", .real)), file.path(covariates, "SCALAR.yaml"))
  writeLines(c("kind: pattern", "pattern:", "- '<x>_STRAY'", "type: binary"), file.path(covariates, "_x__STRAY.yaml"))
  issues <- checkNamingRegisters(tmp)
  expect_named(issues, c("register", "file", "check", "name", "detail"))
  issues <- issues[order(issues$check, issues$name), ]
  expect_identical(
    paste(issues$check, issues$name, issues$file),
    c(
      "broken-xref XREF XREF.yaml",
      "duplicate-canonical CLEAN CLEAN.yaml",
      "ignored-entry-file _x__STRAY.yaml _x__STRAY.yaml",
      "no-example-model BARE BARE.yaml",
      "no-type NOTYPE NOTYPE.yaml",
      "orphan-example-model ORPHAN ORPHAN.yaml",
      "orphan-example-model SHAPE_<x> SHAPE.yaml",
      "orphan-model-citation CITE CITE.yaml",
      "registered-but-unused UNUSED UNUSED.yaml",
      "scalar-list-field SCALAR SCALAR.yaml",
      "unknown-type BADTYPE BADTYPE.yaml"
    )
  )
  expect_identical(issues$detail[issues$name == "CITE"], "cites absent file(s): Ghost_1996_digoxin.R")
  expect_identical(issues$detail[issues$check == "duplicate-canonical"], "also in DUP.yaml")
})

test_that("a name YAML reads as a logical or a number is reported", {
  tmp <- .registerFixture(
    list(covariates = list("CLEAN.yaml" = list(names = "CLEAN", type = "binary", example_models = .real))),
    model = "x <- CLEAN + POWN"
  )
  covariates <- file.path(tmp, "data-raw", "registers", "covariates")
  writeLines(
    c(
      "names:",
      "- POWN",
      "- yes",
      "type: binary",
      "former_names:",
      "- name: n",
      "  now: POWN",
      "  models: 2",
      "  step: one-meaning",
      "- name: \"y\"",
      "  now: 12",
      "  models: 1",
      "  step: one-meaning",
      paste("example_models:", "[", .real, "]")
    ),
    file.path(covariates, "POWN.yaml")
  )
  issues <- checkNamingRegisters(tmp)
  issues <- issues[issues$check == "name-not-text", ]
  expect_identical(issues$file, rep("POWN.yaml", 3L))
  expect_identical(
    issues$detail,
    c(
      "`names` holds a name YAML read as TRUE; quote it",
      "`former_names: name` holds a name YAML read as FALSE; quote it",
      "`former_names: now` holds a name YAML read as 12; quote it"
    )
  )
})

.entryHead <- function(name) {
  c("names:", paste("-", name), "type: binary", paste("example_models:", "[", .real, "]"))
}

test_that("a `former_names` that is not a list of name and now items is reported, not a crash", {
  tmp <- .registerFixture(
    list(covariates = list("CLEAN.yaml" = list(names = "CLEAN", type = "binary", example_models = .real))),
    model = "x <- CLEAN + SCALARF + ITEMF + NONOW"
  )
  covariates <- file.path(tmp, "data-raw", "registers", "covariates")
  writeLines(c(.entryHead("SCALARF"), "former_names: OLDNAME"), file.path(covariates, "SCALARF.yaml"))
  writeLines(c(.entryHead("ITEMF"), "former_names:", "- OLDNAME"), file.path(covariates, "ITEMF.yaml"))
  writeLines(
    c(.entryHead("NONOW"), "former_names:", "- name: OLDNAME", "  models: 1"),
    file.path(covariates, "NONOW.yaml")
  )
  issues <- checkNamingRegisters(tmp)
  expect_identical(
    paste(issues$check, issues$file),
    c(
      "former-names-malformed ITEMF.yaml",
      "former-names-malformed NONOW.yaml",
      "former-names-malformed SCALARF.yaml"
    )
  )
})

test_that("a register with no `type` field is not asked for one", {
  # The qualifier schema gives choices for `type_qualifier` and has no `type`.
  # `$type` would partial-match `type_qualifier`; the check reads `[["type"]]`.
  tmp <- .registerFixture(
    list(
      qualifiers = list(
        "uptake.yaml" = list(names = "uptake", type_qualifier = "process", role = "r", example_models = .real)
      )
    ),
    model = "x <- lcl_liver_uptake"
  )
  issues <- checkNamingRegisters(tmp)
  expect_identical(issues$check, character(0))
})

test_that("checkNamingRegisters reads the citations of the preamble and the policy notes", {
  tmp <- .registerFixture(list(compartments = list()), model = "x <- 1")
  dir <- file.path(tmp, "data-raw", "registers", "compartments")
  # A suffix fragment, an elision, a package source cited with its directory
  # and an unbackticked prose mention are not citations of a model file.
  writeLines(
    "Siblings end in `_cm.R`, see `..._eucast.R`, `R/conventions.R`, C.E.R.A. and `Ghost_1.R`.",
    file.path(
      dir,
      "_preamble.md"
    )
  )
  yaml::write_yaml(list(note = list(notes = "see `Ghost_2.R`")), file.path(dir, "_policies.yaml"))
  issues <- checkNamingRegisters(tmp)
  expect_identical(issues$check, "orphan-model-citation")
  expect_identical(issues$detail, "cites absent file(s): Ghost_1.R, Ghost_2.R")
})

test_that("checkNamingRegisters does not flag legitimate register patterns", {
  tmp <- .registerFixture(
    list(
      compartments = list(
        "igg.yaml" = list(names = "igg", role = "bare", example_models = .real)
      ),
      "metabolite-suffixes" = list(
        # One token may be both a bare compartment and a suffix.
        "igg.yaml" = list(names = "igg", role = "suffix", example_models = .real),
        # A suffix appears in source only inside a compound token, at its end
        # (`central_dox`) or, naming a conversion rate constant, in its middle
        # (`lkmet_ntp_peripheral1`).
        "dox.yaml" = list(names = "dox", role = "suffix", example_models = .real),
        "ntp.yaml" = list(names = "ntp", role = "suffix", example_models = .real)
      )
    ),
    model = c("d/dt(central_dox) <- -k * central_dox", "d/dt(igg) <- -kel * igg", "kmet <- exp(lkmet_ntp_peripheral1)")
  )
  expect_identical(nrow(checkNamingRegisters(tmp)), 0L)
})

test_that("checkNamingRegisters reports a parameter canonical that abbreviates a place", {
  # Registering an abbreviation would otherwise admit it to every model,
  # because the model check never reports a registered name.
  entry <- list(type = "paper-named-param", role = "a parameter", example_models = .real)
  tmp <- .registerFixture(
    list(
      parameters = list(
        "vbc.yaml" = c(names = "vbc", entry),
        "qgut.yaml" = c(names = "qgut", entry, short_name_kept = "not the blood flow of the gut."),
        "v_blood.yaml" = c(names = "v_blood", entry),
        "lvp2.yaml" = c(names = "lvp2", entry)
      )
    ),
    model = "vbc <- qgut + v_blood + lvp2"
  )
  issues <- checkNamingRegisters(tmp)
  expect_identical(issues$check, "abbreviated-name")
  expect_identical(issues$name, "vbc")
  expect_match(issues$detail, "v_blood or v_brain", fixed = TRUE)
})

test_that("checkNamingRegisters enforces the covariate ALL-CAPS convention in both directions", {
  entry <- list(type = "binary", example_models = .real)
  tmp <- .registerFixture(
    list(
      covariates = list(
        "UPPER.yaml" = c(names = "UPPER", entry),
        "LOW_pM.yaml" = c(names = "LOW_pM", entry, case_exempt = TRUE),
        "mixedCase.yaml" = c(names = "mixedCase", entry),
        # An exemption that exempts nothing is reported too.
        "STALE.yaml" = c(names = "STALE", entry, case_exempt = TRUE),
        # A deprecated entry records history, so its case is not a choice.
        "old_lower.yaml" = list(names = "old_lower", deprecated = TRUE)
      )
    ),
    model = "x <- UPPER + LOW_pM + mixedCase + STALE"
  )
  issues <- checkNamingRegisters(tmp)
  issues <- issues[order(issues$check), ]
  expect_identical(issues$check, c("case-convention", "stale-case-exemption"))
  expect_identical(issues$name, c("mixedCase", "STALE"))
})

test_that("checkNamingRegisters fails on a root it cannot check", {
  # Empty because nothing was found is not the same answer as clean.
  tmp <- withr::local_tempdir()
  expect_error(checkNamingRegisters(tmp), "No model library at", fixed = TRUE)
  dir.create(file.path(tmp, "inst", "modeldb"), recursive = TRUE)
  expect_error(checkNamingRegisters(tmp), "No registers under", fixed = TRUE)
})

test_that("the registers of the installed package are read from its data", {
  registers <- nlmixr2lib:::.registersFromPackage()
  expect_identical(
    names(registers),
    c("covariates", "parameters", "stratum-levels", "compartments", "metabolite-suffixes", "qualifiers")
  )
  for (nm in names(registers)) {
    reg <- registers[[nm]]
    # One element per entry, not one per name the entry registers.
    first <- vapply(reg$entries, function(e) as.character(e$names)[[1L]], character(1))
    expect_identical(anyDuplicated(first), 0L, info = nm)
    expect_identical(names(reg$entries), unname(paste0(first, ".yaml")), info = nm)
    expect_true(length(reg$prose) > 0L, info = nm)
  }
})

test_that("each type a register's schema allows is used by an entry", {
  # The build refuses a type outside the schema's choices; this is the other
  # direction, a choice that stays documented after its last entry has gone.
  for (register in c("covariateRegister", "parameterRegister")) {
    reg <- nlmixr2lib:::.registerData(register)
    used <- unique(unlist(lapply(reg$entries, `[[`, "type"), use.names = FALSE))
    expect_setequal(used, reg$schema$fields$type$choices)
  }
})
