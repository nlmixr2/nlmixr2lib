# Markdown register -> one YAML file per entry.
#
# Reservation semantics are reproduced exactly as the markdown readers apply
# them today, because the conversion has to be provably identity-preserving:
# on a `- **Source aliases:**` HEADER line every backticked identifier is
# reserved, but on a sub-bullet only the FIRST is. The rest of a sub-bullet
# stays in the alias note, where it is documentation and not a reservation.
# Promoting them would silently reserve 2,456 further spellings, many of them
# cross-references to other canonicals rather than alias spellings.

# Covariates reject a leading digit in an identifier; the typed registers allow
# one. Keeping the difference keeps the conversion faithful.
IDENT_COVARIATE <- "^[A-Za-z_][A-Za-z0-9_]*$"
IDENT_TYPED <- "^[A-Za-z_0-9][A-Za-z0-9_]*$"
MODEL_FILE <- "^[A-Za-z_][A-Za-z0-9_-]*\\.R$"

REGISTERS <- list(
  parameters = list(
    md = "parameter-names.md",
    ident = IDENT_TYPED,
    scalar = c(Type = "type", Role = "role", Notes = "notes", Scale = "scale", `Short name kept` = "short_name_kept")
  ),
  compartments = list(
    md = "compartment-names.md",
    ident = IDENT_TYPED,
    scalar = c(Type = "type", Role = "role", Notes = "notes")
  ),
  covariates = list(
    md = "covariate-columns.md",
    ident = IDENT_COVARIATE,
    scalar = c(
      Type = "type",
      Description = "description",
      Units = "units",
      Scope = "scope",
      `Reference category` = "reference_category",
      Notes = "notes",
      Titre = "titre"
    )
  )
)

backticked <- function(text) {
  toks <- regmatches(text, gregexpr("`[^`]+`", text))[[1]]
  gsub("`", "", toks)
}

# `X (qualifier)` -> list(value, qualifier); the same split the four markdown
# readers share, so the converted value routes identically.
splitQualified <- function(x) {
  raw <- trimws(x)
  m <- regmatches(raw, regexec("\\((.*)\\)\\s*$", raw))[[1]]
  list(
    value = trimws(sub("\\s*\\(.*$", "", raw)),
    qualifier = if (length(m) == 2L) trimws(m[[2]]) else ""
  )
}

parseAliases <- function(block, ident) {
  out <- list()
  after <- block$text
  if (!grepl("^none\\b", after, ignore.case = TRUE)) {
    # The header line's em-dash cut: written with ASCII `--` throughout, so it
    # never fires today. Reproduced rather than corrected, so the conversion
    # changes nothing; see the plan's note on the dead em-dash split.
    head1 <- strsplit(after, "\\s+\u2014\\s+", perl = TRUE)[[1]][1]
    for (tok in backticked(head1)) {
      if (grepl(ident, tok)) {
        out[[length(out) + 1L]] <- list(alias = tok, note = trimws(after), from = "header")
      }
    }
  }
  for (kid in unlist(block$children)) {
    m <- regmatches(kid, regexec("^\\s*-\\s*`([^`]+)`", kid))[[1]]
    if (length(m) == 2L && grepl(ident, m[[2]])) {
      out[[length(out) + 1L]] <- list(
        alias = m[[2]],
        note = trimws(sub("^\\s*-\\s*", "", kid)),
        from = "bullet"
      )
    }
  }
  out
}

parseExampleModels <- function(block) {
  texts <- c(block$text, unlist(block$children))
  out <- character()
  for (text in texts) {
    for (tok in backticked(text)) {
      if (grepl(MODEL_FILE, tok)) {
        out <- c(out, tok)
      }
    }
  }
  unique(out)
}

parseNameNotes <- function(block) {
  out <- list()
  for (kid in unlist(block$children)) {
    m <- regmatches(kid, regexec("^\\s*-\\s*`([^`]+)`\\s*(?:--)?\\s*(.*)$", kid))[[1]]
    if (length(m) == 3L) {
      out[[m[[2]]]] <- trimws(m[[3]])
    }
  }
  out
}

# One entry -> the list a YAML file holds. Duplicate fields are kept as a list
# under the field name so nothing is lost; resolveDuplicates() settles them.
entryToYaml <- function(entry, spec) {
  nms <- trimws(strsplit(entry$headingBare, ",")[[1]])
  nms <- nms[grepl(spec$ident, nms)]
  out <- list(names = as.list(nms))
  dups <- character()
  for (b in entry$blocks) {
    if (!identical(b$kind, "field")) {
      next
    }
    key <- unname(spec$scalar[b$label])
    if (!is.na(key)) {
      val <- trimws(b$text)
      if (identical(key, "scope")) {
        # Kept raw; convert.R splits it, because the leading word and the
        # rationale after it are two different things and the rationale does
        # not always sit inside brackets.
        if (!is.null(out$scopeRaw)) {
          dups <- c(dups, key)
        }
        out$scopeRaw <- val
      } else if (identical(key, "type")) {
        sp <- splitQualified(val)
        qual <- paste0(key, "_qualifier")
        if (!is.null(out[[key]])) {
          dups <- c(dups, key)
        }
        out[[key]] <- sp$value
        if (nzchar(sp$qualifier)) out[[qual]] <- sp$qualifier
      } else {
        if (!is.null(out[[key]])) {
          dups <- c(dups, key)
        }
        out[[key]] <- if (is.null(out[[key]])) val else c(out[[key]], val)
      }
      # A scalar field carrying alias-shaped sub-bullets means another field
      # was interjected into the alias list; keep them so the repair can see.
      if (length(b$children) && any(grepl("^\\s*-\\s*`", unlist(b$children)))) {
        out$.orphanBullets <- c(out$.orphanBullets, unlist(b$children))
      }
    } else if (identical(b$label, "Source aliases")) {
      out$source_aliases <- c(out$source_aliases, parseAliases(b, spec$ident))
      if (length(out$source_aliases) && sum(mdFieldLabels(entry) == "Source aliases") > 1L) {
        dups <- c(dups, "source_aliases")
      }
    } else if (identical(b$label, "Example models")) {
      if (!is.null(out$example_models)) {
        dups <- c(dups, "example_models")
      }
      out$example_models <- unique(c(out$example_models, parseExampleModels(b)))
    } else if (identical(b$label, "Names")) {
      out$name_notes <- c(out$name_notes, parseNameNotes(b))
    } else {
      out$.unmappedFields <- c(out$.unmappedFields, stats::setNames(list(b$text), b$label))
    }
  }
  out$.gloss <- entry$gloss
  out$.section <- entry$section
  out$.line <- entry$line
  out$.duplicates <- unique(dups)
  out
}
