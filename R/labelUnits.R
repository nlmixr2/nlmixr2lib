# Machine-readable units in ini() labels.
#
# Every fixed-effect parameter's label ends in one parenthesised slot that
# holds its unit and nothing else: `label("Clearance (L/h)")`. The slot is the
# final balanced parenthesised group of the label. The grammar it must follow
# is small enough to read without the `units` package and is written so that
# what it accepts is also what udunits-2 parses (see the "Parameter label
# units" section of data-raw/registers/parameters/_preamble.md):
#
#   slot     := "not stated" | logunit | expr
#   logunit  := ("log10" | "ln") " " expr
#   expr     := factor (("*" | "/") factor)*
#   factor   := (number | symbol | "(" expr ")") ["^" exponent]
#               | number " " factor          (a scale: "10^9 cells", "1.73 m^2")
#   symbol   := [prefix] prefixable | unprefixable | entity | dimensionless
#   exponent := ["-"] digits ["." digits] | "(" ["-"] digits ["." digits] ")"
#
# The vocabularies are in .nlmixr2libConventionsStatic (labelUnit*).

# The final balanced parenthesised group of a label, or NA when the label does
# not end in one. The group must be preceded by a space: "Residual SD of
# ln(mOS)" ends in an expression, not a unit slot. A trailing ")" with no
# matching "(" is also NA.
.labelUnitSlot <- function(label) {
  vapply(label, .labelUnitSlotOne, character(1), USE.NAMES = FALSE)
}

.labelUnitSlotOne <- function(label) {
  if (is.na(label)) {
    return(NA_character_)
  }
  s <- sub("\\s+$", "", label)
  if (!endsWith(s, ")")) {
    return(NA_character_)
  }
  ch <- strsplit(s, "", fixed = TRUE)[[1]]
  depth <- 0L
  for (i in rev(seq_along(ch))) {
    if (ch[i] == ")") {
      depth <- depth + 1L
    } else if (ch[i] == "(") {
      depth <- depth - 1L
      if (depth == 0L) {
        # the whole label is one parenthesised group (no description), or the
        # group is glued to a word ("ln(mOS)") and so is an expression
        if (i == 1L || !grepl("\\s", ch[i - 1L])) {
          return(NA_character_)
        }
        return(paste(ch[seq.int(i + 1L, length.out = length(ch) - i - 1L)], collapse = ""))
      }
    }
  }
  NA_character_
}

# Split a unit string into tokens: numbers, symbols, operators, parentheses
# and the spaces that separate a scale from what it scales. Returns NULL when
# a character outside the grammar appears.
.labelUnitTokens <- function(s) {
  re <- paste0(
    "^(?:",
    "(?<num>[0-9]+(?:\\.[0-9]+)?(?:[eE]-?[0-9]+)?)",
    "|(?<sym>[A-Za-z%][A-Za-z0-9_]*)",
    "|(?<op>[*/^()-])",
    "|(?<sp> +)",
    ")"
  )
  out <- list()
  rest <- s
  while (nzchar(rest)) {
    m <- regexpr(re, rest, perl = TRUE)
    if (m == -1L) {
      return(NULL)
    }
    starts <- attr(m, "capture.start")
    lens <- attr(m, "capture.length")
    kind <- colnames(starts)[lens > 0][1]
    val <- substr(rest, 1L, attr(m, "match.length"))
    out[[length(out) + 1L]] <- list(kind = kind, val = val)
    rest <- substr(rest, attr(m, "match.length") + 1L, nchar(rest))
  }
  out
}

# TRUE when `sym` is a unit symbol of the label grammar.
.labelUnitSymbolOk <- function(sym, conv) {
  if (sym %in% c(conv$labelUnitUnprefixable, conv$labelUnitEntities, conv$labelUnitDimensionless)) {
    return(TRUE)
  }
  # generic structural models (PK_1cmt, ...) are dimensionless by design and
  # write their labels in the same placeholders as their `units` block
  if (sym %in% setdiff(conv$placeholderUnits, "none")) {
    return(TRUE)
  }
  if (sym %in% conv$labelUnitPrefixable) {
    return(TRUE)
  }
  for (p in conv$labelUnitPrefixes) {
    if (startsWith(sym, p) && substring(sym, nchar(p) + 1L) %in% conv$labelUnitPrefixable) {
      return(TRUE)
    }
  }
  FALSE
}

# Validate one unit string (the content of a label's unit slot).
#
# Returns `NA_character_` when the string is a readable unit and otherwise a
# one-line reason it is not.
.labelUnitProblem <- function(unit, conv = .nlmixr2libConventions()) {
  if (is.na(unit) || !nzchar(trimws(unit))) {
    return("the unit slot is empty")
  }
  if (!identical(unit, trimws(unit))) {
    return("the unit slot has leading or trailing spaces")
  }
  if (unit %in% c(conv$labelUnitNotStated, conv$labelUnitDimensionless)) {
    return(NA_character_)
  }
  if (grepl("[;,]", unit)) {
    return("the unit slot holds a note as well as a unit; move the note before the slot")
  }
  body <- unit
  m <- regmatches(unit, regexec("^(log10|ln) (.+)$", unit))[[1]]
  if (length(m) == 3L) {
    body <- m[[3]]
  }
  toks <- .labelUnitTokens(body)
  if (is.null(toks)) {
    return("the unit slot contains a character outside the unit grammar")
  }
  if (!any(vapply(toks, function(t) t$kind == "sym", logical(1)))) {
    return("the unit slot holds a number but no unit; write \"unitless\" for a dimensionless value")
  }
  if (grepl("/\\s*\\(?[0-9.]+ kg\\b", body)) {
    return(paste0(
      "a reference body weight is not part of a unit (\"L/h/70 kg\"); write the unit of the ",
      "value at the reference and name the reference weight in the description"
    ))
  }
  st <- new.env(parent = emptyenv())
  st$toks <- toks
  st$i <- 1L
  st$problem <- NA_character_
  .labelUnitExpr(st, conv)
  if (is.na(st$problem) && st$i <= length(st$toks)) {
    st$problem <- if (st$toks[[st$i]]$kind == "sp") {
      "a space may only separate a numeric scale from its unit; write products with '*' and move words before the slot"
    } else {
      sprintf("unexpected '%s'", st$toks[[st$i]]$val)
    }
  }
  st$problem
}

.labelUnitPeek <- function(st) {
  if (st$i > length(st$toks)) {
    return(list(kind = "end", val = ""))
  }
  st$toks[[st$i]]
}

.labelUnitFail <- function(st, msg) {
  if (is.na(st$problem)) {
    st$problem <- msg
  }
  invisible(FALSE)
}

.labelUnitExpr <- function(st, conv) {
  if (!.labelUnitFactor(st, conv)) {
    return(FALSE)
  }
  repeat {
    tk <- .labelUnitPeek(st)
    if (tk$kind == "op" && tk$val %in% c("*", "/")) {
      st$i <- st$i + 1L
      if (!.labelUnitFactor(st, conv)) {
        return(FALSE)
      }
    } else {
      return(TRUE)
    }
  }
}

.labelUnitFactor <- function(st, conv) {
  tk <- .labelUnitPeek(st)
  if (tk$kind == "num") {
    st$i <- st$i + 1L
    if (!.labelUnitExponent(st)) {
      return(FALSE)
    }
    # a scale followed by a space and the unit it scales
    if (.labelUnitPeek(st)$kind == "sp") {
      st$i <- st$i + 1L
      return(.labelUnitFactor(st, conv))
    }
    return(TRUE)
  }
  if (tk$kind == "sym") {
    if (!.labelUnitSymbolOk(tk$val, conv)) {
      spell <- c(conv$timeUnitSpellings, conv$doseUnitSpellings)
      key <- tolower(tk$val)
      if (key %in% names(spell)) {
        return(.labelUnitFail(st, sprintf("'%s' is a non-canonical spelling of '%s'", tk$val, spell[[key]])))
      }
      return(.labelUnitFail(st, sprintf("'%s' is not a recognised unit symbol", tk$val)))
    }
    st$i <- st$i + 1L
    return(.labelUnitExponent(st))
  }
  if (tk$kind == "op" && tk$val == "(") {
    st$i <- st$i + 1L
    if (!.labelUnitExpr(st, conv)) {
      return(FALSE)
    }
    if (!identical(.labelUnitPeek(st)$val, ")")) {
      return(.labelUnitFail(st, "unbalanced parentheses"))
    }
    st$i <- st$i + 1L
    return(.labelUnitExponent(st))
  }
  if (tk$kind == "end") {
    return(.labelUnitFail(st, "the unit ends with an operator"))
  }
  if (tk$kind == "sp") {
    return(.labelUnitFail(st, "a space may only separate a numeric scale from its unit; write products with '*'"))
  }
  .labelUnitFail(st, sprintf("unexpected '%s'", tk$val))
}

# An optional `^exponent` after a factor.
.labelUnitExponent <- function(st) {
  if (!identical(.labelUnitPeek(st)$val, "^")) {
    return(TRUE)
  }
  st$i <- st$i + 1L
  paren <- identical(.labelUnitPeek(st)$val, "(")
  if (paren) {
    st$i <- st$i + 1L
  }
  if (identical(.labelUnitPeek(st)$val, "-")) {
    st$i <- st$i + 1L
  }
  if (.labelUnitPeek(st)$kind != "num") {
    return(.labelUnitFail(st, "an exponent must be a number"))
  }
  st$i <- st$i + 1L
  if (paren) {
    if (!identical(.labelUnitPeek(st)$val, ")")) {
      return(.labelUnitFail(st, "unbalanced parentheses"))
    }
    st$i <- st$i + 1L
  }
  TRUE
}
