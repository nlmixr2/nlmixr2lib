# A complete reader for the markdown registers, used only to convert them to
# YAML. Unlike the four consumer parsers it keeps every field, every
# sub-bullet and the order they appear in, so the conversion can be shown to
# lose nothing.

# One entry's lines, split into blocks. A block is a `- **Label:** text` field
# with its continuation lines, a `---` rule, or a run of blank lines. Keeping
# the order and the raw text is what makes the markdown reproducible.
mdParseRegister <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  acc <- new.env(parent = emptyenv())
  acc$entries <- list()
  acc$preamble <- character()
  cur <- NULL
  section <- NA_character_
  sectionLine <- NA_character_

  flush <- function() {
    if (!is.null(cur)) {
      acc$entries[[length(acc$entries) + 1L]] <- cur
    }
  }

  addBlock <- function(block) {
    cur$blocks[[length(cur$blocks) + 1L]] <<- block
  }

  for (i in seq_along(lines)) {
    ln <- lines[[i]]
    if (startsWith(ln, "## ") && !startsWith(ln, "### ")) {
      flush()
      # Before the first entry these headings are part of the register's own
      # prose, and one of them -- `## Case convention` -- delimits a list the
      # checker reads. Dropping it made that list unreachable.
      if (!length(acc$entries)) {
        acc$preamble <- c(acc$preamble, ln)
      }
      cur <- NULL
      section <- trimws(sub("^##\\s+", "", ln))
      sectionLine <- ln
      next
    }
    if (startsWith(ln, "### ")) {
      flush()
      heading <- sub("^###\\s+", "", ln)
      gloss <- NA_character_
      m <- regmatches(heading, regexec("\\s*\\(\\*\\*(.*)\\*\\*\\)\\s*$", heading))[[1]]
      if (length(m) == 2L) {
        gloss <- m[[2]]
      }
      bare <- sub("\\s*\\(\\*\\*.*\\*\\*\\)\\s*$", "", heading)
      cur <- list(
        line = i,
        section = section,
        sectionLine = sectionLine,
        headingRaw = ln,
        headingBare = bare,
        gloss = gloss,
        deprecated = grepl("DEPRECATED", ln, fixed = TRUE),
        blocks = list()
      )
      next
    }
    if (is.null(cur)) {
      acc$preamble <- c(acc$preamble, ln)
      next
    }
    if (identical(trimws(ln), "---")) {
      addBlock(list(kind = "rule", raw = ln))
      next
    }
    if (!nzchar(trimws(ln))) {
      addBlock(list(kind = "blank", raw = ln))
      next
    }
    m <- regmatches(ln, regexec("^- \\*\\*([^*]+?):\\*\\*\\s?(.*)$", ln))[[1]]
    if (length(m) == 3L) {
      addBlock(list(kind = "field", label = m[[2]], text = m[[3]], raw = ln, children = list()))
      next
    }
    # Anything else continues the block above it: a sub-bullet of a list field
    # or a wrapped prose line. Both are kept verbatim with their indent.
    n <- length(cur$blocks)
    if (n > 0L && identical(cur$blocks[[n]]$kind, "field")) {
      cur$blocks[[n]]$children <- c(cur$blocks[[n]]$children, list(ln))
    } else {
      addBlock(list(kind = "loose", raw = ln))
    }
  }
  flush()
  list(entries = acc$entries, preamble = acc$preamble)
}

# Field labels of an entry, in order, with repeats kept.
mdFieldLabels <- function(entry) {
  vapply(
    Filter(function(b) identical(b$kind, "field"), entry$blocks),
    function(b) b$label,
    character(1)
  )
}

mdField <- function(entry, label) {
  for (b in entry$blocks) {
    if (identical(b$kind, "field") && identical(b$label, label)) {
      return(b)
    }
  }
  NULL
}
