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

.registerFiles <- function() {
  c("covariate-columns.md", "parameter-names.md", "compartment-names.md")
}

# Canonicals that legitimately carry no `Example models:` line. The structural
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
  "probitSd"
)

# Covariate canonicals are ALL CAPS. The exemption list is NOT kept here: it
# lives in the `## Case convention` section of covariate-columns.md, so the
# register documents its own exceptions and this check enforces exactly what a
# reader is told. Keeping it in code instead would have reproduced the very
# drift that prompted the check -- the prose claimed two non-all-caps
# canonicals when the file held ten. Nested (indented) bullets carry the
# names; parent bullets carry the prose, which is why only indented lines are
# read.
.caseExemptions <- function(path) {
  lines <- readLines(path, warn = FALSE)
  start <- grep("^## Case convention[[:space:]]*$", lines)
  if (!length(start)) {
    return(character())
  }
  rest <- lines[seq(start[[1]] + 1L, length(lines))]
  nextSection <- grep("^## ", rest)
  if (length(nextSection)) {
    rest <- rest[seq_len(nextSection[[1]] - 1L)]
  }
  nested <- rest[grepl("^[[:space:]]+- ", rest)]
  unique(unlist(lapply(nested, .allMatches, pat = "`([^`]+)`")))
}

# The `- **Type:**` vocabulary. An entry whose Type is absent drops silently out
# of the canonical name list that checkModelConventions() builds from these
# files, so the model-facing check stops recognising it -- that is how `depot`
# and `central` were briefly lost during a merge, with every other register
# check still green. Kept as a closed set so a typo is caught rather than
# silently minting a new type; a genuinely new type is one edit here.
.knownTypes <- c(
  "compartment",
  "continuous",
  "binary",
  "categorical",
  "count",
  "metabolite-suffix",
  "paper-named-param",
  "model-family-param",
  "log-transformed-pk",
  "bare-pk",
  "stratum-level"
)

# The other side of `.knownTypes`. That vector is the UNION over all three
# registers, so it can only say a bad type is not one of nine spanning files
# it does not belong to; each register additionally documents its OWN, much
# narrower vocabulary in the `type:` line of its `## Entry schema` block.
# Until it was machine-read that line was prose, and prose drifts: `ordinal`
# shipped on two covariate entries even though `continuous | binary |
# categorical | count` names no such type. Read here so the documented list is
# checked against the entries in both directions -- exactly why the
# `## Case convention` exemptions were moved out of prose and into
# `.caseExemptions()`.
.schemaTypes <- function(path) {
  lines <- readLines(path, warn = FALSE)
  start <- grep("^## Entry schema[[:space:]]*$", lines)
  if (!length(start)) {
    return(character())
  }
  rest <- lines[seq(start[[1]] + 1L, length(lines))]
  nextSection <- grep("^## ", rest)
  if (length(nextSection)) {
    rest <- rest[seq_len(nextSection[[1]] - 1L)]
  }
  # Only the schema block's own `type:` field; the prose below it discusses
  # `Type:` in backticked capitalised form and must not be read as a list.
  decl <- grep("^[[:space:]]*type:[[:space:]]*[^[:space:]]", rest, value = TRUE)
  if (!length(decl)) {
    return(character())
  }
  spec <- sub("^[[:space:]]*type:[[:space:]]*", "", decl[[1]])
  vals <- trimws(strsplit(spec, "|", fixed = TRUE)[[1]])
  unique(vals[nzchar(vals)])
}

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

.parseRegister <- function(path) {
  lines <- readLines(path, warn = FALSE)
  out <- list()
  sec <- NA_character_
  cur <- NULL
  for (i in seq_along(lines)) {
    ln <- lines[[i]]
    if (grepl("^## [^#]", ln)) {
      if (!is.null(cur)) {
        out <- c(out, list(cur))
      }
      cur <- NULL
      sec <- trimws(sub("^## ", "", ln))
    } else if (startsWith(ln, "### ")) {
      if (!is.null(cur)) {
        out <- c(out, list(cur))
      }
      head <- trimws(sub(" \\(.*$", "", sub("^### ", "", ln)))
      nms <- trimws(strsplit(head, ",")[[1]])
      nms <- nms[nzchar(nms)]
      if (!length(nms)) {
        nms <- ""
      }
      # `###` is also used for policy notes and for PATTERNS such as
      # `<tissue>_slab<n>`. Those are not canonicals: they have no example
      # models and no source token, so they would fake up two issue classes.
      pseudo <- grepl("[*<`]", head) || grepl(" -- ", head) || grepl("[[:space:]]", nms[[1]])
      # A DEPRECATED entry is a tombstone pointing at the canonical that
      # replaced it. It has no example models and no current use BY DESIGN,
      # so it is exempt from those two checks but still has to parse and
      # still has to resolve its cross-references.
      deprecated <- grepl("DEPRECATED", ln, fixed = TRUE)
      cur <- list(
        name = nms[[1]],
        names = nms,
        section = sec,
        line = i,
        pseudo = pseudo,
        deprecated = deprecated,
        examples = character(),
        xrefs = character(),
        hasExampleField = FALSE,
        inEx = FALSE,
        hasTypeField = FALSE,
        shortNameKept = FALSE,
        type = NA_character_,
        exLines = integer()
      )
    } else if (!is.null(cur)) {
      st <- trimws(ln)
      if (startsWith(st, "- **Type:**")) {
        cur$hasTypeField <- TRUE
        # Trailing parentheticals qualify the type; the leading token is the
        # type itself. Shared with the three other readers of this field --
        # see conventions.R::.splitRegisterType().
        cur$type <-
          .splitRegisterType(sub("^- \\*\\*Type:\\*\\*\\s*", "", st))$type
      }
      if (startsWith(st, "- **Short name kept:**")) {
        cur$shortNameKept <- TRUE
      }
      if (grepl("Example models", st)) {
        cur$hasExampleField <- TRUE
        cur$inEx <- TRUE
      } else if (startsWith(st, "- **")) {
        cur$inEx <- FALSE
      }
      if (isTRUE(cur$inEx)) {
        # The list often continues onto following lines; reading only the header
        # line reports a populated entry as example-less.
        cur$examples <- c(cur$examples, .allMatches(ln, "`([A-Za-z0-9_.-]+[.]R)`"))
        cur$exLines <- c(cur$exLines, i)
      }
      cur$xrefs <- c(cur$xrefs, .allMatches(ln, "\\[\\[([^]]+)\\]\\]"))
    }
  }
  if (!is.null(cur)) {
    out <- c(out, list(cur))
  }
  out
}

# nolint start: cyclocomp_linter. Long-standing complexity; refactor separately.
#' Check the naming registers for structural defects
#'
#' Validates `inst/references/*.md`, the registers that define canonical
#' covariate, parameter and compartment names, rather than the models that use
#' them. Complements [checkModelConventions()], which checks the reverse
#' direction.
#'
#' Checks performed:
#' \itemize{
#'   \item duplicate canonical entries (globally for covariates; per section
#'     for compartments, where a token may legitimately be both a bare
#'     compartment and a suffix);
#'   \item citations of model files that do not exist on disk, both in
#'     `Example models:` lines and anywhere else in a register (a `Notes:` or
#'     `Source aliases:` line, a policy note). A citation is a backticked bare
#'     file name such as `Zhou_2010_digoxin.R`; a suffix fragment such as
#'     `_cm.R` is not one;
#'   \item canonicals that no model uses;
#'   \item `[[cross-references]]` with no matching entry;
#'   \item entries with no `Example models:` line, outside an explicit
#'     exemption list of universal parameters;
#'   \item entries with no `Type:` line, or whose `Type:` is outside the
#'     known vocabulary. A missing `Type:` is the quietest defect of the set:
#'     the entry drops out of the canonical name list
#'     [checkModelConventions()] builds, so the model-facing check stops
#'     recognising the name while every other register check stays green.
#'   \item parameter canonicals that abbreviate a body place or number a depot
#'     (`v_bm`, `vbc`, `ka2`), unless the entry has a `Short name kept:` line
#'     that says why;
#'   \item covariate canonicals that are not ALL CAPS and are not listed under
#'     `## Case convention` in `covariate-columns.md`, and names listed there
#'     that no longer have an entry. Checked for that register only:
#'     parameter canonicals are deliberately lower case (`lka`, `lcl`).
#' }
#'
#' @param root Package root to check. `NULL` (default) uses the installed
#'   package.
#' @return A data.frame with one row per issue and columns `register`,
#'   `check`, `name`, `line`, `detail`. Zero rows means clean.
#' @export
checkNamingRegisters <- function(root = NULL) {
  if (is.null(root)) {
    modeldbDir <- system.file("modeldb", package = "nlmixr2lib")
    refDir <- system.file("references", package = "nlmixr2lib")
  } else {
    modeldbDir <- file.path(root, "inst", "modeldb")
    refDir <- file.path(root, "inst", "references")
  }
  empty <- data.frame(
    register = character(),
    check = character(),
    name = character(),
    line = integer(),
    detail = character(),
    stringsAsFactors = FALSE
  )
  if (!dir.exists(modeldbDir) || !dir.exists(refDir)) {
    return(empty)
  }
  modelFiles <- list.files(modeldbDir, pattern = "[.]R$", recursive = TRUE)
  onDisk <- basename(modelFiles)
  srcTokens <- unique(unlist(lapply(file.path(modeldbDir, modelFiles), function(f) {
    .allMatches(paste(readLines(f, warn = FALSE), collapse = "\n"), "([A-Za-z_][A-Za-z0-9_.]*)")
  })))

  # Accumulate into an explicit environment rather than using `<<-` from the
  # inner add() closure: environments have reference semantics, so a plain
  # `<-` into `acc` mutates the shared accumulator, and the assignment target
  # is named at the assignment site. Matches `.parseCovariateColumns()`;
  # lintr's assignment_linter rejects `<<-`.
  acc <- new.env(parent = emptyenv())
  acc$iss <- list()
  add <- function(register, check, name, line, detail) {
    acc$iss[[length(acc$iss) + 1L]] <- data.frame(
      register = register,
      check = check,
      name = name,
      line = line,
      detail = detail,
      stringsAsFactors = FALSE
    )
  }

  for (f in .registerFiles()) {
    path <- file.path(refDir, f)
    if (!file.exists(path)) {
      next
    }
    ents <- .parseRegister(path)
    real <- Filter(function(e) !isTRUE(e$pseudo), ents)
    if (!length(real)) {
      next
    }
    canon <- unique(unlist(lapply(ents, `[[`, "names")))

    # Covariate canonicals are globally unique. A COMPARTMENT token may
    # legitimately be both a bare compartment and a suffix (`igg`, `plasma`,
    # `anc`), so those are checked for uniqueness per `##` section only; a
    # global check reports 10 false positives on compartment-names.md.
    glob <- identical(f, "covariate-columns.md")
    keys <- unlist(lapply(real, function(e) {
      if (glob) e$names else paste0(e$section, "\r", e$names)
    }))
    lns <- unlist(lapply(real, function(e) rep(e$line, length(e$names))))
    nms <- unlist(lapply(real, `[[`, "names"))
    for (k in unique(keys[duplicated(keys)])) {
      sel <- which(keys == k)
      add(
        f,
        "duplicate-canonical",
        nms[sel][[1]],
        lns[sel][[1]],
        paste("also at line", paste(lns[sel][-1], collapse = ", "))
      )
    }

    # Case convention, covariate register only: parameter canonicals are
    # deliberately lower case (`lka`, `lcl`) and compartment canonicals mixed.
    # Checked in BOTH directions -- an undocumented non-all-caps canonical, and
    # a documented exemption whose entry is gone -- because the failure that
    # prompted this was the second kind quietly turning the first kind's
    # documentation into a lie.
    if (glob) {
      exempt <- .caseExemptions(path)
      for (e in real) {
        # A DEPRECATED tombstone records a name that WAS used, so its case is
        # history rather than a choice; flagging it would push authors to
        # delete deprecation records to get the check green.
        if (isTRUE(e$deprecated)) {
          next
        }
        for (nm in e$names) {
          if (nzchar(nm) && nm != toupper(nm) && !(nm %in% exempt)) {
            add(f, "case-convention", nm, e$line, "not ALL CAPS and not listed under `## Case convention`")
          }
        }
      }
      for (nm in setdiff(exempt, nms)) {
        add(f, "stale-case-exemption", nm, NA_integer_, "listed under `## Case convention` but has no `###` entry")
      }
    }

    for (e in real) {
      miss <- setdiff(e$examples, onDisk)
      if (length(miss)) {
        add(f, "orphan-example-model", e$name, e$line, paste("cites absent file(s):", paste(miss, collapse = ", ")))
      }
      tok <- e$name
      # Suffix sections register the SUFFIX (`dox`), which appears in model
      # source only inside a compound token (`auc_dox`), so match that too --
      # at the end, the start, or the MIDDLE. The middle case is not exotic: a
      # metabolite suffix naming a conversion rate constant lands there by
      # construction, e.g. `gs443902` appears only as
      # `lkmet_gs443902_peripheral1`, and matching just the ends reported it
      # as registered-but-unused while two models were using it.
      used <- tok %in%
        srcTokens ||
        # The markdown registers are frozen with covariate effects spelled
        # `cov_<cov>_<param>`; the models spell them `cov_<cov>_<param>`.
        sub("^((eta)?l?)cov_", "\\1cov_", tok) %in% srcTokens ||
        any(endsWith(srcTokens, paste0("_", tok))) ||
        any(startsWith(srcTokens, paste0(tok, "_"))) ||
        any(grepl(paste0("_", tok, "_"), srcTokens, fixed = TRUE))
      if (identical(f, "parameter-names.md") && !isTRUE(e$shortNameKept) && !isTRUE(e$deprecated)) {
        for (nm in e$names) {
          spelled <- .spelledOutParameterName(nm, registered = TRUE)
          if (!is.na(spelled)) {
            add(
              f,
              "abbreviated-name",
              nm,
              e$line,
              paste0("spell it out (", spelled, "), or say why not in a `Short name kept:` line")
            )
          }
        }
      }
      if (nchar(tok) >= 3L && !used && !isTRUE(e$deprecated)) {
        add(f, "registered-but-unused", tok, e$line, "no model on disk uses it")
      }
      if (!isTRUE(e$hasExampleField) && !(tok %in% .exampleExempt) && !isTRUE(e$deprecated)) {
        add(f, "no-example-model", tok, e$line, "no `Example models:` line")
      }
      # A DEPRECATED tombstone is exempt: it is a pointer to the replacement
      # canonical, not a declaration of a name that is still in use.
      if (!isTRUE(e$hasTypeField) && !isTRUE(e$deprecated)) {
        add(f, "no-type", tok, e$line, "no `Type:` line")
      } else if (!is.na(e$type) && nzchar(e$type) && !(e$type %in% .knownTypes)) {
        add(
          f,
          "unknown-type",
          tok,
          e$line,
          paste0("Type `", e$type, "` is not one of: ", paste(.knownTypes, collapse = ", "))
        )
      }
      for (x in unique(e$xrefs)) {
        t <- gsub('^["\']+|["\']+$', "", trimws(x))
        # Prose placeholders such as [[<name>]] or [[...]] are not links.
        if (!nzchar(t) || grepl("[<.]", t)) {
          next
        }
        if (!(t %in% canon)) {
          add(f, "broken-xref", e$name, e$line, paste0("[[", t, "]] has no entry"))
        }
      }
    }

    # A model file cited anywhere else -- a `Notes:` or `Source aliases:`
    # line, a policy note, the preamble -- has to exist too. `Example models:`
    # lines of real entries are skipped because orphan-example-model above
    # already reports them, so a dangling example is reported once.
    exLines <- unlist(lapply(real, `[[`, "exLines"))
    entryLines <- vapply(ents, `[[`, integer(1), "line")
    entryNames <- vapply(ents, `[[`, character(1), "name")
    lines <- readLines(path, warn = FALSE)
    for (i in setdiff(seq_along(lines), exLines)) {
      miss <- setdiff(.allMatches(lines[[i]], .modelCitationPattern), onDisk)
      if (length(miss)) {
        owner <- entryNames[entryLines <= i]
        add(
          f,
          "orphan-model-citation",
          if (length(owner)) owner[[length(owner)]] else NA_character_,
          i,
          paste("cites absent file(s):", paste(unique(miss), collapse = ", "))
        )
      }
    }
  }
  if (!length(acc$iss)) {
    return(empty)
  }
  res <- do.call(rbind, acc$iss)
  rownames(res) <- NULL
  res
}
# nolint end
