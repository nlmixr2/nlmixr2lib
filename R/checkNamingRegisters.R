# Structural checks on the naming registers themselves.
#
# checkModelConventions() validates the names a MODEL uses. This validates the
# REGISTERS that define them: a different failure surface, and one that had
# never been checked. An audit on 2026-09-01 found 8 duplicate canonicals, 12
# canonicals no model used, and 86 citations of model files that did not exist
# (42 distinct, 22 of which had never existed at any commit, i.e. filenames an
# extraction invented rather than the file it actually wrote).
#
# Ported from a standalone audit script so the invariants run in package CI
# instead of by hand.

# Canonicals that legitimately carry no `example_models`. The structural
# PK parameters are universal: every model uses them, so listing examples would
# be noise rather than provenance. Kept as an explicit list (maintainer ruling
# 2026-09-01) so that a NEW example-less entry still fails the check.
.exampleExempt <- c(
  "lka",
  "lcl",
  "lvc",
  "lvp",
  "lvp2",
  "lq",
  "lq2",
  "lkel",
  "lvss",
  "lf",
  "lalag",
  "ka",
  "cl",
  "vc",
  "vp",
  "vp2",
  "q",
  "q2",
  "kel",
  "vss",
  "f",
  "alag",
  "propSd",
  "addSd",
  "lnSd",
  "logitSd",
  "probitSd",
  # Registered ahead of use: the un-anchored sibling of two columns models read,
  # and the suffix paired with a bare compartment one model has.
  "MEAN_ARTERIAL_PRESSURE",
  "dap"
)

.allMatches <- function(x, pat) {
  m <- gregexpr(pat, x, perl = TRUE)
  hits <- regmatches(x, m)[[1]]
  if (!length(hits)) {
    return(character())
  }
  sub(pat, "\\1", hits, perl = TRUE)
}

# A model file cited by name: a backticked bare `Name.R`. The leading letter
# or digit skips suffix fragments such as `_cm.R` and elisions such as
# `..._eucast.R`; package sources are cited with their directory
# (`R/conventions.R`), which the backtick-anchored token cannot match.
.modelCitationPattern <- "`([A-Za-z0-9][A-Za-z0-9_.-]*[.]R)`"

# Every string of an entry or a policy file, however deeply nested.
.registerText <- function(x) {
  out <- unlist(x, use.names = FALSE)
  as.character(out[!is.na(out)])
}

# Defects of the entry FILES, which the parsed entries cannot show: yaml reads
# `names: AGE` and a one-item list alike, and the build skips a file whose name
# starts with `_`, so it does not read a shape entry named for its leading
# placeholder (`_tissue__slab_n_.yaml`).
.registerLayoutIssues <- function(dir) {
  files <- .collateListFiles(dir, pattern = "[.]ya?ml$")
  out <- list()
  for (f in setdiff(files[startsWith(files, "_")], c("_schema.yaml", "_policies.yaml"))) {
    out[[f]] <- list(.registerIssue(
      "ignored-entry-file",
      f,
      "a file whose name starts with `_` is not read as an entry"
    ))
  }
  for (f in files[!startsWith(files, "_")]) {
    scalar <- grep("^(names|pattern): *[^ []", readLines(file.path(dir, f), warn = FALSE), value = TRUE)
    if (length(scalar)) {
      field <- sub(":.*$", "", scalar[[1L]])
      out[[f]] <- list(.registerIssue(
        "scalar-list-field",
        tools::file_path_sans_ext(f),
        paste0("`", field, "` is written as a scalar; write it as a list")
      ))
    }
  }
  out
}

# The registers of a source tree, read from their YAML so that an entry the
# build refuses (an unknown type, a name two files register) is reported here
# beside every other defect rather than stopping at the first.
.registersFromSource <- function(root) {
  .yamlDbRequireYaml()
  dirs <- list.dirs(file.path(root, "data-raw", "registers"), recursive = FALSE)
  out <- lapply(dirs, function(d) {
    files <- .yamlDbEntryFiles(d)
    preamble <- file.path(d, "_preamble.md")
    policies <- file.path(d, "_policies.yaml")
    list(
      entries = stats::setNames(lapply(files, yaml::read_yaml), basename(files)),
      schema = .yamlDbSchema(d),
      layout = .registerLayoutIssues(d),
      prose = c(
        if (file.exists(preamble)) readLines(preamble, warn = FALSE),
        if (file.exists(policies)) .registerText(yaml::read_yaml(policies))
      )
    )
  })
  stats::setNames(out, basename(dirs))
}

# The registers of the installed package. The YAML does not ship, so these are
# the compiled objects, which hold each entry once per name it registers and of
# a pattern entry only its shape.
.registersFromPackage <- function() {
  objects <- c(
    "covariateRegister",
    "parameterRegister",
    "stratumLevelRegister",
    "compartmentRegister",
    "metaboliteSuffixRegister",
    "qualifierRegister"
  )
  out <- lapply(objects, function(nm) {
    reg <- .registerData(nm)
    first <- vapply(reg$entries, function(e) as.character(e[["names"]])[[1L]], character(1))
    stems <- unique(unname(first))
    list(
      entries = stats::setNames(reg$entries[stems], paste0(stems, ".yaml")),
      schema = reg$schema,
      prose = reg$preamble
    )
  })
  stats::setNames(out, vapply(out, function(r) r$schema$register, character(1)))
}

.registerIssue <- function(check, name, detail) {
  data.frame(check = check, name = name, detail = detail, stringsAsFactors = FALSE)
}

.absentFiles <- function(files) {
  paste("cites absent file(s):", paste(unique(files), collapse = ", "))
}

# The names model source uses, as every run of `_`-separated parts of its
# tokens. A suffix register holds the SUFFIX (`dox`), which appears in source
# only inside a compound token (`auc_dox`): at its end, its start or its
# middle, where a metabolite suffix naming a conversion rate constant lands by
# construction (`gs443902` appears only as `lkmet_gs443902_peripheral1`).
.usedNames <- function(srcTokens) {
  used <- character()
  tails <- unique(srcTokens)
  while (length(tails)) {
    runs <- tails
    while (length(runs)) {
      used <- unique(c(used, runs))
      runs <- unique(sub("_[^_]*$", "", grep("_", runs, fixed = TRUE, value = TRUE)))
    }
    tails <- unique(sub("^[^_]*_", "", grep("_", tails, fixed = TRUE, value = TRUE)))
  }
  used
}

# Covariate canonicals are ALL CAPS unless the entry says its case is
# load-bearing (`case_exempt`). Checked in both directions, so an exemption
# that no longer exempts anything is reported too.
.registerCaseIssues <- function(entry, nms) {
  mixed <- nms[nms != toupper(nms)]
  if (isTRUE(entry[["case_exempt"]])) {
    if (!length(mixed)) {
      return(list(.registerIssue("stale-case-exemption", nms[[1L]], "`case_exempt` is set but every name is ALL CAPS")))
    }
    return(list())
  }
  lapply(mixed, function(nm) {
    .registerIssue("case-convention", nm, "not ALL CAPS and the entry does not set `case_exempt`")
  })
}

# A parameter canonical that abbreviates a body place or numbers a depot.
.registerAbbreviationIssues <- function(entry, nms) {
  if (!is.null(entry[["short_name_kept"]])) {
    return(list())
  }
  spelled <- vapply(nms, .spelledOutParameterName, character(1), registered = TRUE)
  lapply(which(!is.na(spelled)), function(i) {
    .registerIssue(
      "abbreviated-name",
      nms[[i]],
      paste0("spell it out (", spelled[[i]], "), or say why not in `short_name_kept`")
    )
  })
}

.registerTypeIssues <- function(entry, name, choices) {
  type <- entry[["type"]]
  if (is.null(choices)) {
    return(list())
  }
  if (is.null(type)) {
    return(list(.registerIssue("no-type", name, "no `type`")))
  }
  if (!all(type %in% choices)) {
    return(list(.registerIssue(
      "unknown-type",
      name,
      paste0("type `", paste(type, collapse = ", "), "` is not one of: ", paste(choices, collapse = ", "))
    )))
  }
  list()
}

# Names that YAML did not read as text: unquoted, `n` and `yes` are logicals and
# `12` is a number, and the build would register what they print as. A
# `former_names` that is not a list of `name` / `now` items is reported as such.
.registerNameTextIssues <- function(entry, name) {
  fields <- list(names = as.list(entry[["names"]]))
  former <- entry[["former_names"]]
  out <- list()
  wellFormed <- is.list(former) &&
    all(vapply(former, function(item) is.list(item) && all(c("name", "now") %in% names(item)), logical(1)))
  if (!is.null(former) && !wellFormed) {
    out <- list(.registerIssue(
      "former-names-malformed",
      name,
      "`former_names` is not a list of items that each have `name` and `now`"
    ))
  } else {
    for (key in c("name", "now")) {
      fields[[paste0("former_names: ", key)]] <- lapply(former, `[[`, key)
    }
  }
  for (field in names(fields)) {
    isText <- vapply(fields[[field]], function(v) is.character(v) && length(v) == 1L, logical(1))
    if (!all(isText)) {
      read <- vapply(fields[[field]][!isText], function(v) paste(format(v), collapse = " "), character(1))
      out <- c(
        out,
        list(.registerIssue(
          "name-not-text",
          name,
          paste0("`", field, "` holds a name YAML read as ", paste(read, collapse = ", "), "; quote it")
        ))
      )
    }
  }
  out
}

# `[[name]]` links that no register resolves. Prose placeholders such as
# [[<name>]] or [[...]] are not links.
.registerXrefIssues <- function(text, name, canon) {
  links <- .allMatches(text, "\\[\\[([^]]+)\\]\\]")
  links <- gsub("^[\"']+|[\"']+$", "", trimws(unique(links)))
  links <- links[nzchar(links) & !grepl("[<.]", links)]
  lapply(setdiff(links, canon), function(x) {
    .registerIssue("broken-xref", name, paste0("[[", x, "]] has no entry"))
  })
}

# Defects of one entry. A deprecated entry is a pointer to the canonical that
# replaced it: it has no example, no use and no type by design, and its case is
# history rather than a choice.
.registerEntryIssues <- function(entry, register, choices, canon, onDisk, used) {
  nms <- as.character(entry[["names"]])
  name <- if (length(nms)) nms[[1L]] else as.character(entry[["pattern"]])[[1L]]
  examples <- as.character(entry[["example_models"]])
  missing <- setdiff(examples, onDisk)
  text <- paste(.registerText(entry[setdiff(names(entry), "example_models")]), collapse = "\n")
  cited <- setdiff(.allMatches(text, .modelCitationPattern), onDisk)
  out <- c(
    if (length(missing)) list(.registerIssue("orphan-example-model", name, .absentFiles(missing))),
    if (length(cited)) list(.registerIssue("orphan-model-citation", name, .absentFiles(cited))),
    .registerXrefIssues(text, name, canon),
    .registerNameTextIssues(entry, name)
  )
  if (!length(nms) || isTRUE(entry[["deprecated"]])) {
    return(out)
  }
  c(
    out,
    .registerTypeIssues(entry, name, choices),
    if (identical(register, "covariates")) .registerCaseIssues(entry, nms),
    if (identical(register, "parameters")) .registerAbbreviationIssues(entry, nms),
    if (nchar(name) >= 3L && !(name %in% used)) {
      list(.registerIssue("registered-but-unused", name, "no model on disk uses it"))
    },
    if (!length(examples) && !(name %in% .exampleExempt)) {
      list(.registerIssue("no-example-model", name, "no `example_models`"))
    }
  )
}

.registerIssueRows <- function(issues, register, file) {
  if (!length(issues)) {
    return(NULL)
  }
  data.frame(register = register, file = file, do.call(rbind, issues), stringsAsFactors = FALSE)
}

# A name registered by more than one file of a register.
.registerDuplicateRows <- function(entries, register) {
  nms <- lapply(entries, function(e) as.character(e[["names"]]))
  long <- data.frame(file = rep(names(nms), lengths(nms)), name = as.character(unlist(nms)), stringsAsFactors = FALSE)
  do.call(
    rbind,
    lapply(unique(long$name[duplicated(long$name)]), function(nm) {
      files <- long$file[long$name == nm]
      .registerIssueRows(
        list(.registerIssue("duplicate-canonical", nm, paste("also in", paste(files[-1L], collapse = ", ")))),
        register,
        files[[1L]]
      )
    })
  )
}

#' Check the naming registers for structural defects
#'
#' Validates the registers that define canonical covariate, parameter,
#' stratum-level, compartment and metabolite-suffix names, rather than the
#' models that use them. Complements [checkModelConventions()], which checks
#' the reverse direction.
#'
#' Checks performed:
#' \itemize{
#'   \item a name registered by two files of one register. A token may be both
#'     a bare compartment and a metabolite suffix, which are two registers;
#'   \item citations of model files that do not exist on disk, both in
#'     `example_models` and anywhere else (`notes`, `source_aliases`, a policy
#'     note, the register's preamble). A citation is a backticked bare file
#'     name such as `Zhou_2010_digoxin.R`; a suffix fragment such as `_cm.R`
#'     is not one;
#'   \item canonicals that no model uses;
#'   \item `[[cross-references]]` that no register has an entry for;
#'   \item entries with no `example_models`, outside an explicit exemption
#'     list of universal PK parameters;
#'   \item covariate and parameter entries with no `type`, or whose `type` is
#'     outside the choices in the register's `_schema.yaml`. An entry without
#'     one drops out of the canonical name list [checkModelConventions()]
#'     builds;
#'   \item parameter canonicals that abbreviate a body place or number a depot
#'     (`v_bm`, `vbc`, `ka2`), unless the entry says why in `short_name_kept`;
#'   \item covariate canonicals that are not ALL CAPS and whose entry does not
#'     set `case_exempt`, and exemptions that no longer exempt anything;
#'   \item a name, or a former name, that YAML read as a logical or a number
#'     because it is not quoted (`n`, `yes`);
#'   \item when `root` is given, an entry file that writes `names` or
#'     `pattern` as a scalar instead of a list, and an entry file whose name
#'     starts with `_`, which the build does not read.
#' }
#'
#' @param root Package root to check, whose registers are read from
#'   `data-raw/registers/` (which needs the `yaml` package). `NULL` (default)
#'   checks the registers of the installed package.
#' @return A data.frame with one row per issue and columns `register`,
#'   `file` (the entry file), `check`, `name` and `detail`. Zero rows means
#'   clean.
#' @export
checkNamingRegisters <- function(root = NULL) {
  modeldbDir <- if (is.null(root)) {
    system.file("modeldb", package = "nlmixr2lib")
  } else {
    file.path(root, "inst", "modeldb")
  }
  if (!dir.exists(modeldbDir)) {
    stop("No model library at '", modeldbDir, "'.", call. = FALSE)
  }
  registers <- if (is.null(root)) .registersFromPackage() else .registersFromSource(root)
  if (!length(registers)) {
    stop("No registers under '", file.path(root, "data-raw", "registers"), "'.", call. = FALSE)
  }
  modelFiles <- list.files(modeldbDir, pattern = "[.]R$", recursive = TRUE)
  onDisk <- basename(modelFiles)
  srcTokens <- unique(unlist(lapply(file.path(modeldbDir, modelFiles), function(f) {
    .allMatches(paste(readLines(f, warn = FALSE), collapse = "\n"), "([A-Za-z_][A-Za-z0-9_.]*)")
  })))
  canon <- unique(unlist(lapply(registers, function(reg) {
    lapply(reg$entries, function(e) as.character(e[["names"]]))
  })))
  used <- intersect(canon, .usedNames(srcTokens))

  rows <- lapply(names(registers), function(register) {
    reg <- registers[[register]]
    # `[[`, not `$`: partial matching would read the choices of `type_qualifier`
    # as the choices of `type` in a register whose schema has no `type` field.
    choices <- reg$schema$fields[["type"]]$choices
    prose <- setdiff(unlist(lapply(reg$prose, .allMatches, pat = .modelCitationPattern)), onDisk)
    c(
      list(.registerDuplicateRows(reg$entries, register)),
      lapply(names(reg$entries), function(f) {
        .registerIssueRows(
          .registerEntryIssues(reg$entries[[f]], register, choices, canon, onDisk, used),
          register,
          f
        )
      }),
      lapply(names(reg$layout), function(f) .registerIssueRows(reg$layout[[f]], register, f)),
      list(.registerIssueRows(
        if (length(prose)) list(.registerIssue("orphan-model-citation", NA_character_, .absentFiles(prose))),
        register,
        "_preamble.md"
      ))
    )
  })
  res <- do.call(rbind, unlist(rows, recursive = FALSE))
  if (is.null(res)) {
    return(data.frame(
      register = character(),
      file = character(),
      check = character(),
      name = character(),
      detail = character(),
      stringsAsFactors = FALSE
    ))
  }
  rownames(res) <- NULL
  res
}
