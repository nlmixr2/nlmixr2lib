#' Covariate references derived from a model's equations
#'
#' Reads each effect of a continuous covariate in `model()` and returns the
#' covariate value at which that effect is neutral: the value at which a
#' multiplicative factor equals 1 or an additive term equals 0. For a centred
#' effect such as `(WT / 70)^e_wt_cl` or `exp(e_age_cl * (AGE - 40))` this is
#' the reference subject's value (70, 40). The reference is read from the
#' equations rather than stored as metadata, so it cannot drift from them.
#'
#' The value is in the covariate's input units (the `units` of its
#' `covariateData` entry): an inline unit conversion is inverted along with the
#' centring, so `(TBILI / 17.1) / 0.4` on a umol/L input gives 6.84.
#'
#' @details
#' The `kind` column classifies each effect:
#' \describe{
#'   \item{`centred`}{The equation centres the covariate on a reference;
#'     `reference` is that value.}
#'   \item{`uncentred`}{The effect is written without centring and vanishes at
#'     0 (e.g. `1 + e * CRCL`, `exp(e * AGE)`, an Emax on an exposure) or at 1
#'     (a bare `log(COV)` or `COV^e`); `reference` is that value.}
#'   \item{`proportional`}{The parameter is proportional to the covariate
#'     (`cl <- exp(lcl) * WT`); `reference` is 1, the value at which the
#'     parameter equals its coefficient.}
#'   \item{`threshold`}{The covariate enters through a comparison
#'     (`ADA_TITER >= 128`) or a hinge (`max(X, h)`); `reference` is `NA` and
#'     `expression` holds the comparison, which is neutral where it evaluates
#'     to `target`.}
#'   \item{`saturating`}{A maturation or saturation function that reaches its
#'     neutral value only asymptotically (`PMA^h / (tm50^h + PMA^h)`).}
#'   \item{`data_dependent`}{The covariate is centred on another data column
#'     (`WT - WT_BASE`), so the reference varies by record.}
#'   \item{`derived`}{The covariate is an input to a formula of covariates
#'     and constants with no estimated parameter (Cockcroft-Gault creatinine
#'     clearance, body surface area); the reference belongs to the derived
#'     quantity's own effect.}
#'   \item{`structural`}{The covariate defines the parameter outright with no
#'     estimated coefficient (a PBPK organ volume as a fraction of body weight).}
#'   \item{`unrecognised`}{The form could not be read; `expression` shows the
#'     sub-expression that stopped the analysis.}
#' }
#'
#' `checkModelConventions()` reports an `unrecognised` effect as an error unless
#' the covariate's `covariateData` entry says why it has no reference in
#' `no_reference` (a physiological input, an input to a quantity computed inside
#' `model()`, a clock time). A reference that holds only when another covariate
#' is at its reference level (an oedema-corrected weight) is read at that
#' level, 0 for an indicator.
#'
#' @param model A model name in the library, a model function, or an rxode2
#'   ui.
#' @param covariates Covariate names to analyse. The default is every
#'   `covariateData` entry of type `"continuous"` or `"count"`.
#' @return A data frame with one row per distinct effect: `covariate`,
#'   `variable` (the `model()` variable whose assignment contains the
#'   covariate), `kind`, `reference` (numeric, in the covariate's input units),
#'   `target` (the value the expression must take to be neutral) and
#'   `expression` (the sub-expression the reference was read from).
#' @examples
#' \donttest{
#' covariateReferences("PK_2cmt_mAb_Davda_2014")
#' }
#' @export
covariateReferences <- function(model, covariates = NULL) {
  ui <- .resolveModel(model)$ui
  if (is.null(covariates)) {
    covData <- as.list(ui$meta)$covariateData %||% list()
    types <- vapply(covData, function(x) if (is.list(x)) paste(x$type %||% "", collapse = "") else "", "")
    covariates <- names(covData)[types %in% c("continuous", "count")]
  }
  checkmate::assertCharacter(covariates, any.missing = FALSE)
  .covRefFromUi(ui, covariates)
}

# Builds the inputs of the analysis from an rxode2 ui.
.covRefFromUi <- function(ui, covariates) {
  iniDf <- ui$iniDf
  th <- iniDf[!is.na(iniDf$ntheta), , drop = FALSE]
  thetaVals <- stats::setNames(th$est, th$name)
  etaNames <- iniDf$name[is.na(iniDf$ntheta) & !is.na(iniDf$neta1) & iniDf$neta1 == iniDf$neta2]
  allCovs <- unique(c(ui$covariates %||% character(), covariates))
  covData <- as.list(ui$meta)$covariateData %||% list()
  types <- vapply(covData, function(x) if (is.list(x)) paste(x$type %||% "", collapse = "") else "", "")
  binCovs <- names(covData)[types %in% c("binary", "categorical")]
  .covRefCore(ui$lstExpr, thetaVals, etaNames, allCovs, covariates, binCovs)
}

.covRefEmpty <- function() {
  data.frame(
    covariate = character(),
    variable = character(),
    kind = character(),
    reference = numeric(),
    target = character(),
    expression = character(),
    stringsAsFactors = FALSE
  )
}

# Targets carried down the expression tree.
#   top   - the root of a parameter's definition: factors of a product must
#           be 1, terms of a sum 0
#   id0   - the sub-expression must vanish (a term of a sum, an exponent)
#   id1   - the sub-expression must equal 1 (a factor of a product)
#   exact - the sub-expression must equal `value` (inside centring arithmetic)
#   kind  - the analysis has already classified the effect (threshold, ...)
# `expr` is the sub-expression a row reports and `tval` the value that
# sub-expression takes when the effect is neutral.
.crTarget <- function(type, value = NA_real_, kind = NA_character_, expr = NULL, tval = NA_real_) {
  list(type = type, value = value, kind = kind, expr = expr, tval = tval)
}

# `from` is the incoming target: inside centring arithmetic the expression of
# the outermost exact step is kept, so a row shows `WT/75` rather than `WT`.
.crExact <- function(v, from = NULL, node = NULL) {
  if (!is.null(from) && identical(from$type, "exact")) {
    expr <- from$expr
    et <- from$tval
  } else {
    expr <- node
    et <- if (is.null(from)) NA_real_ else .crThresholdValue(from)
  }
  if (is.infinite(v)) {
    # Neutral only as the covariate grows without bound (a maturation curve
    # written as 1 / (1 + (PMA / tm50)^-h)).
    .crTarget("kind", kind = "saturating", expr = expr)
  } else if (!is.finite(v)) {
    .crTarget("kind", kind = "unrecognised", expr = expr)
  } else {
    .crTarget("exact", v, expr = expr, tval = et)
  }
}

.crTargetLabel <- function(tgt) {
  switch(tgt$type, top = "1", id1 = "1", id0 = "0", exact = format(signif(tgt$value, 10)), NA_character_)
}

.crLinkFns <- c("expit", "probitInv", "pnorm", "plogis", "invlogit")

.crCompareFns <- c(">", "<", ">=", "<=", "==", "!=", "&", "|", "!", "&&", "||")

# Collects the statements of model(): assignments (to a name or a call such
# as d/dt(x), f(depot), x(0)), observation formulas and if() conditions.
# `cond` carries the symbols of enclosing if() conditions, so a variable
# assigned inside a branch depends on the condition.
.crCollect <- function(e, acc, cond = NULL) {
  if (!is.call(e)) {
    return(invisible())
  }
  fn <- as.character(e[[1]])[1]
  if (fn == "{") {
    for (i in seq_along(e)[-1]) {
      .crCollect(e[[i]], acc, cond)
    }
  } else if (fn == "if") {
    acc$conds[[length(acc$conds) + 1L]] <- list(cond = e[[2]], body = e[-c(1, 2)])
    inner <- c(cond, list(e[[2]]))
    for (i in seq_along(e)[-c(1, 2)]) {
      .crCollect(e[[i]], acc, inner)
    }
  } else if (fn %in% c("<-", "=")) {
    lhs <- e[[2]]
    acc$stmts[[length(acc$stmts) + 1L]] <- list(
      lhs = if (is.name(lhs)) as.character(lhs) else NA_character_,
      label = paste(deparse(lhs), collapse = ""),
      rhs = e[[3]],
      cond = cond
    )
  } else if (fn == "~") {
    acc$stmts[[length(acc$stmts) + 1L]] <- list(
      lhs = NA_character_,
      label = paste(deparse(e[[2]]), collapse = ""),
      rhs = e[[3]],
      cond = cond
    )
  }
  invisible()
}

# Names observed with `~` (their right-hand-side uses are error models).
.crEndpoints <- function(e) {
  if (!is.call(e)) {
    return(character(0))
  }
  fn <- as.character(e[[1]])[1]
  if (fn == "~" && is.name(e[[2]])) {
    return(as.character(e[[2]]))
  }
  if (fn %in% c("{", "if")) {
    return(unlist(lapply(as.list(e)[-1], .crEndpoints)))
  }
  character(0)
}

.crContains <- function(e, sym) {
  sym %in% all.names(e)
}

# Value classes of model() variables: "literal" (numbers only), "theta"
# (thetas, typical values), "eta" (individual values), "other" (covariates,
# states, time, anything data-dependent). Values are computed with etas at 0
# so a variable's typical value can be used in centring arithmetic.
.crClassify <- function(stmts, thetaVals, etaNames, allCovs) {
  vals <- c(as.list(thetaVals), stats::setNames(as.list(rep(0, length(etaNames))), etaNames))
  cls <- c(
    stats::setNames(rep("theta", length(thetaVals)), names(thetaVals)),
    stats::setNames(rep("eta", length(etaNames)), etaNames)
  )
  lhs <- vapply(stmts, `[[`, "", "lhs")
  multi <- unique(lhs[duplicated(lhs) & !is.na(lhs)])
  rank <- c(literal = 1L, theta = 2L, eta = 3L, other = 4L)
  for (s in stmts) {
    nm <- s$lhs
    if (is.na(nm)) {
      next
    }
    syms <- all.vars(s$rhs)
    if (nm %in% multi || length(s$cond) || any(syms %in% allCovs)) {
      cls[[nm]] <- "other"
      next
    }
    symCls <- vapply(syms, function(v) if (v %in% names(cls)) cls[[v]] else "other", "")
    c1 <- if (length(symCls)) names(rank)[max(rank[symCls])] else "literal"
    cls[[nm]] <- c1
    if (c1 != "other") {
      v <- .crEvalIn(s$rhs, vals)
      if (!is.na(v)) vals[[nm]] <- v
    }
  }
  list(cls = cls, vals = vals)
}

.crEvalIn <- function(e, vals) {
  v <- tryCatch(eval(e, vals, baseenv()), error = function(err) NA_real_)
  if (is.logical(v)) {
    v <- as.numeric(v)
  }
  if (is.numeric(v) && length(v) == 1L && is.finite(v)) v else NA_real_
}

# Class of an expression that does not contain the leaf being traced.
.crExprClass <- function(e, info) {
  syms <- all.vars(e)
  if (!length(syms)) {
    return("literal")
  }
  rank <- c(literal = 1L, theta = 2L, eta = 3L, other = 4L)
  symCls <- vapply(syms, function(v) if (v %in% names(info$cls)) info$cls[[v]] else "other", "")
  names(rank)[max(rank[symCls])]
}

.crEval <- function(e, info) {
  .crEvalIn(e, info$vals)
}

# Evaluates with every other covariate at 0, the reference level of an
# indicator; NA if anything else (a state, time) is unknown.
.crEvalCov0 <- function(e, info) {
  covs <- intersect(all.vars(e), info$binCovs)
  .crEvalIn(e, c(info$vals, stats::setNames(as.list(rep(0, length(covs))), covs)))
}

.crStrip <- function(e) {
  while (is.call(e) && identical(e[[1]], as.name("(")) && length(e) == 2L) {
    e <- e[[2]]
  }
  e
}

# Flattens nested +/- (through parentheses) into terms with signs.
# Parenthesised sub-sums stay whole, so `g * A + (1 - g)` keeps its `(1 - g)`.
.crFlattenSum <- function(e, sign = 1, acc = list(), top = TRUE) {
  if (top) {
    e <- .crStrip(e)
  }
  if (is.call(e) && as.character(e[[1]])[1] %in% c("+", "-")) {
    fn <- as.character(e[[1]])[1]
    if (length(e) == 2L) {
      return(.crFlattenSum(e[[2]], if (fn == "-") -sign else sign, acc, FALSE))
    }
    acc <- .crFlattenSum(e[[2]], sign, acc, FALSE)
    return(.crFlattenSum(e[[3]], if (fn == "-") -sign else sign, acc, FALSE))
  }
  c(acc, list(list(e = .crStrip(e), s = sign)))
}

# Flattens nested * and / (through parentheses) into factors with powers +1/-1.
.crFlattenProd <- function(e, sign = 1, acc = list()) {
  e <- .crStrip(e)
  if (is.call(e) && as.character(e[[1]])[1] %in% c("*", "/") && length(e) == 3L) {
    fn <- as.character(e[[1]])[1]
    acc <- .crFlattenProd(e[[2]], sign, acc)
    return(.crFlattenProd(e[[3]], if (fn == "/") -sign else sign, acc))
  }
  c(acc, list(list(e = e, s = sign)))
}

.crEmit <- function(acc, tgt, node) {
  if (tgt$type != "kind" && is.null(tgt$expr)) {
    tgt$expr <- node
    tgt$tval <- .crThresholdValue(tgt)
  }
  acc$out[[length(acc$out) + 1L]] <- tgt
  invisible()
}

.crKind <- function(kind, node) {
  .crTarget("kind", kind = kind, expr = node)
}
# A mixture: value, probability, value, ... Every value branch is an alternative
# form of the same parameter, so each sees the same target. A probability that
# carries the covariate is a different effect and is not read as one; rxode2
# accepts only a bare parameter name there, so that arm is a guard rather than a
# shape a parsed model can reach.
.crDescendMix <- function(node, tgt, leaf, info, acc) {
  values <- seq(2L, length(node), by = 2L)
  for (i in seq_along(node)[-1]) {
    if (i %in% values) {
      .crDescend(node[[i]], tgt, leaf, info, acc)
    } else if (.crContains(node[[i]], leaf)) {
      .crEmit(acc, .crKind("unrecognised", node[[i]]), node[[i]])
    }
  }
  invisible(NULL)
}


# Walks `node` towards every occurrence of `leaf`, refining the target, and
# records the target that reaches each occurrence.
.crDescend <- function(node, tgt, leaf, info, acc) {
  if (!.crContains(node, leaf)) {
    return(invisible())
  }
  if (is.null(tgt$expr)) {
    tgt$expr <- node
    tgt$tval <- .crThresholdValue(tgt)
  }
  if (is.name(node)) {
    .crEmit(acc, tgt, node)
    return(invisible())
  }
  if (tgt$type == "kind") {
    .crEmit(acc, tgt, node)
    return(invisible())
  }
  if (!is.call(node)) {
    return(invisible())
  }
  fn <- as.character(node[[1]])[1]
  # A comparison over the leaf and literals only is evaluated as a unit, so a
  # window such as (X >= 5) * (X < 15) is judged as a whole.
  others <- setdiff(all.vars(node), leaf)
  closed <- all(vapply(others, function(v) identical(unname(info$cls[v]), "literal"), logical(1)))
  if (closed && any(all.names(node) %in% .crCompareFns)) {
    .crEmit(acc, .crTarget("kind", kind = "threshold", expr = node, value = .crThresholdValue(tgt)), node)
    return(invisible())
  }
  if (fn == "(") {
    .crDescend(node[[2]], tgt, leaf, info, acc)
  } else if (fn %in% c("+", "-")) {
    .crDescendSum(node, tgt, leaf, info, acc)
  } else if (fn %in% c("*", "/")) {
    .crDescendProd(node, tgt, leaf, info, acc)
  } else if (fn %in% c("^", "**")) {
    .crDescendPow(node, tgt, leaf, info, acc)
  } else if (fn == "exp") {
    # exp() reaches 0 only as its argument falls without bound: an exponential
    # maturation `1 - exp(-k * AGE)` is saturating.
    if ((tgt$type == "exact" && tgt$value == 0) || tgt$type == "id0") {
      .crEmit(acc, .crKind("saturating", node), node)
      return(invisible())
    }
    sub <- switch(
      tgt$type,
      top = ,
      id1 = .crTarget("id0"),
      exact = if (tgt$value > 0) .crExact(log(tgt$value), tgt, node) else .crKind("unrecognised", node),
      .crKind("unrecognised", node)
    )
    .crDescend(node[[2]], sub, leaf, info, acc)
  } else if (fn == "tanh") {
    sub <- switch(
      tgt$type,
      id0 = .crTarget("id0"),
      exact = if (abs(tgt$value) < 1) .crExact(atanh(tgt$value), tgt, node) else .crKind("unrecognised", node),
      .crKind("unrecognised", node)
    )
    .crDescend(node[[2]], sub, leaf, info, acc)
  } else if (fn %in% c("log", "log10", "log2", "log1p")) {
    .crDescendLog(node, tgt, leaf, info, acc)
  } else if (fn == "sqrt") {
    sub <- switch(
      tgt$type,
      top = ,
      id1 = .crExact(1, tgt, node),
      id0 = .crTarget("id0"),
      exact = .crExact(tgt$value^2, tgt, node)
    )
    .crDescend(node[[2]], sub, leaf, info, acc)
  } else if (fn %in% .crLinkFns) {
    # A link function: the linear predictor inside is neutral where the
    # covariate terms vanish.
    sub <- if (tgt$type == "exact") .crKind("unrecognised", node) else .crTarget("id0")
    .crDescend(node[[2]], sub, leaf, info, acc)
  } else if (fn == "ifelse" && length(node) == 4L) {
    if (.crContains(node[[2]], leaf)) {
      .crEmit(acc, .crKind("threshold", node[[2]]), node[[2]])
    }
    .crDescend(node[[3]], tgt, leaf, info, acc)
    .crDescend(node[[4]], tgt, leaf, info, acc)
  } else if (fn == "mix" && length(node) >= 4L) {
    .crDescendMix(node, tgt, leaf, info, acc)
  } else if (fn %in% c("min", "max") && length(node) > 2L) {
    # A hinge or a cap: the effect is constant on one side of the other
    # argument.
    .crEmit(acc, .crKind("threshold", node), node)
  } else if (fn %in% c("abs", "min", "max")) {
    for (i in seq_along(node)[-1]) {
      .crDescend(node[[i]], tgt, leaf, info, acc)
    }
  } else if (fn %in% .crCompareFns) {
    .crEmit(acc, .crKind("threshold", node), node)
  } else {
    .crEmit(acc, .crKind("unrecognised", node), node)
  }
  invisible()
}

.crThresholdValue <- function(tgt) {
  switch(tgt$type, top = , id1 = 1, id0 = 0, exact = tgt$value, NA_real_)
}

.crDescendLog <- function(node, tgt, leaf, info, acc) {
  fn <- as.character(node[[1]])[1]
  base <- switch(fn, log10 = 10, log2 = 2, log = if (length(node) == 3L) .crEval(node[[3]], info) else exp(1), NA_real_)
  if (fn == "log" && length(node) == 3L && .crContains(node[[3]], leaf)) {
    .crEmit(acc, .crKind("unrecognised", node), node)
    return(invisible())
  }
  # `lcl_i <- log(tvcl + e * (AGE - 37))` defines a parameter on the log scale:
  # its argument is the parameter itself.
  if (tgt$type == "top" && fn != "log1p") {
    .crDescend(node[[2]], tgt, leaf, info, acc)
    return(invisible())
  }
  v <- switch(tgt$type, top = , id0 = 0, id1 = 1, exact = tgt$value)
  sub <- if (fn == "log1p") .crExact(exp(v) - 1, tgt, node) else .crExact(base^v, tgt, node)
  .crDescend(node[[2]], sub, leaf, info, acc)
}

.crDescendPow <- function(node, tgt, leaf, info, acc) {
  b <- node[[2]]
  p <- node[[3]]
  inB <- .crContains(b, leaf)
  inP <- .crContains(p, leaf)
  if (inB && inP) {
    # `(AGE / bp)^(e * (AGE < bp))`: a hockey stick, constant on one side.
    kind <- if (any(all.names(p) %in% .crCompareFns)) "threshold" else "unrecognised"
    .crEmit(acc, .crKind(kind, node), node)
    return(invisible())
  }
  if (inB) {
    sub <- switch(tgt$type, top = , id1 = .crExact(1, tgt, node), id0 = .crExact(0, tgt, node), exact = {
      pv <- .crEval(p, info)
      if (is.na(pv) || pv == 0) .crKind("unrecognised", node) else .crExact(tgt$value^(1 / pv), tgt, node)
    })
    .crDescend(b, sub, leaf, info, acc)
  } else {
    sub <- switch(tgt$type, top = , id1 = .crTarget("id0"), id0 = .crKind("unrecognised", node), exact = {
      bv <- .crEval(b, info)
      if (!is.na(bv) && bv > 1 && tgt$value == 0) {
        # `10^((ec50 - X) * hill)` reaches 0 only as the exponent falls
        # without bound: a sigmoid.
        .crKind("saturating", node)
      } else if (is.na(bv) || bv <= 0 || bv == 1 || tgt$value <= 0) {
        .crKind("unrecognised", node)
      } else {
        .crExact(log(tgt$value) / log(bv), tgt, node)
      }
    })
    .crDescend(p, sub, leaf, info, acc)
  }
  invisible()
}

# A term that is a data column alone (`WT_BASE`, `2 * DOSE`) -- centring on it
# makes the reference vary by record.
.crIsDataTerm <- function(e, info) {
  syms <- all.vars(e)
  length(syms) > 0L &&
    any(syms %in% info$covs) &&
    all(syms %in% info$covs | vapply(syms, function(v) identical(unname(info$cls[v]), "literal"), logical(1)))
}

# The neutral value of a factor in its own right: a power or exponential of
# the covariate is a ratio-type factor (neutral at 1); anything else is a
# shift (neutral at 0). Used where a product is a term of a sum, so that
# `clnr + clr * (CRCL / 100)^e` is read as centred on 100 rather than as the
# renal term vanishing.
.crNatural <- function(e, leaf, info = NULL) {
  e <- .crStrip(e)
  # An intermediate variable takes the form of its own definition.
  if (is.name(e) && !is.null(info) && length(info$defs[[as.character(e)]]) == 1L) {
    e <- .crStrip(info$defs[[as.character(e)]][[1]])
    leaf <- all.vars(e)
  }
  if (is.call(e)) {
    fn <- as.character(e[[1]])[1]
    # A power is ratio-type (`(CRCL / 100)^e`, `WT^e`, `theta^ind`) except a
    # polynomial term, a bare covariate to a positive literal power (`EGA^2`),
    # which vanishes at 0.
    if (fn %in% c("^", "**")) {
      pexp <- .crStrip(e[[3]])
      polyTerm <- is.name(.crStrip(e[[2]])) && as.character(.crStrip(e[[2]])) %in% leaf && is.numeric(pexp) && pexp > 0
      return(.crTarget(if (polyTerm) "id0" else "id1"))
    }
    if (fn == "exp") {
      return(.crTarget("id1"))
    }
    if (fn %in% c("*", "/") && !is.null(info)) {
      # A product of ratio-type factors (`(ALB / 4.4)^e * (1 + e2 * (X - c))`).
      fs <- Filter(function(f) any(leaf %in% all.vars(f$e)), .crFlattenProd(e))
      if (
        length(fs) &&
          all(vapply(
            fs,
            function(f) {
              g <- .crStrip(f$e)
              is.call(g) && (as.character(g[[1]])[1] %in% c("^", "**", "exp") || .crIsUnitSum(g, info))
            },
            logical(1)
          ))
      ) {
        return(.crTarget("id1"))
      }
    }
  }
  .crTarget("id0")
}

.crRebuildProd <- function(fs) {
  if (!length(fs)) {
    return(1)
  }
  out <- NULL
  for (f in fs) {
    out <- if (is.null(out)) {
      if (f$s > 0) f$e else call("/", 1, f$e)
    } else {
      call(if (f$s > 0) "*" else "/", out, f$e)
    }
  }
  out
}

.crRebuildSum <- function(terms) {
  out <- NULL
  for (t in terms) {
    out <- if (is.null(out)) {
      if (t$s > 0) t$e else call("-", t$e)
    } else {
      call(if (t$s > 0) "+" else "-", out, t$e)
    }
  }
  out
}

.crIsOneMinus <- function(e, g) {
  e <- .crStrip(e)
  if (!is.call(e) || !identical(as.character(e[[1]])[1], "-") || length(e) != 3L) {
    return(FALSE)
  }
  isTRUE(all.equal(.crStrip(e[[2]]), 1)) && identical(.crStrip(e[[3]]), as.name(g))
}

# A switch between two branches on an indicator, `g * A + (1 - g) * B`:
# returns the two branches, or NULL.
.crSwitch <- function(terms, leaf) {
  if (length(terms) != 2L || any(vapply(terms, `[[`, numeric(1), "s") < 0)) {
    return(NULL)
  }
  for (i in 1:2) {
    fa <- .crFlattenProd(terms[[i]]$e)
    fb <- .crFlattenProd(terms[[3L - i]]$e)
    for (k in seq_along(fa)) {
      g <- .crStrip(fa[[k]]$e)
      if (!is.name(g) || fa[[k]]$s < 0) {
        next
      }
      j <- which(vapply(fb, function(f) f$s > 0 && .crIsOneMinus(f$e, as.character(g)), logical(1)))
      if (length(j)) {
        return(list(branches = list(.crRebuildProd(fa[-k]), .crRebuildProd(fb[-j[1]])), gate = as.character(g)))
      }
    }
  }
  NULL
}

# A sum term in which the covariate appears only inside a comparison:
# `cap * (CRCL > cap)`.
.crCapPiece <- function(t, leaf) {
  fs <- .crFlattenProd(t$e)
  hit <- Filter(function(f) .crContains(f$e, leaf), fs)
  length(hit) > 0L && all(vapply(hit, function(f) any(all.names(f$e) %in% .crCompareFns), logical(1)))
}

# A term of the covariate and literals only.
.crIsPureTerm <- function(t, leaf, info) {
  all(vapply(setdiff(all.vars(t$e), leaf), function(v) identical(unname(info$cls[v]), "literal"), logical(1)))
}

.crDescendSum <- function(node, tgt, leaf, info, acc) {
  terms <- .crFlattenSum(node)
  hasLeaf <- vapply(terms, function(t) .crContains(t$e, leaf), logical(1))
  tl <- terms[hasLeaf]
  cs <- terms[!hasLeaf]
  if (.crSumSpecial(node, tgt, leaf, info, acc, terms, tl, cs)) {
    return(invisible())
  }
  type <- tgt$type
  if (type == "exact") {
    type <- .crSumExact(node, tgt, leaf, info, acc, tl, cs)
    if (is.null(type)) {
      return(invisible())
    }
  }
  .crSumIdentity(node, type, tgt, leaf, info, acc, tl, cs)
}

# Sums with a fixed reading, whatever the target: a switch on an indicator, a
# cap written with indicators, a polynomial in the covariate alone. TRUE when
# handled.
.crSumSpecial <- function(node, tgt, leaf, info, acc, terms, tl, cs) {
  sw <- .crSwitch(terms, leaf)
  if (!is.null(sw) && identical(sw$gate, leaf)) {
    # The traced variable is the switch's indicator (`crclFlag` in
    # `(1 - crclFlag) * CRCL + crclFlag * 150`): its effect is a threshold.
    .crEmit(acc, .crKind("threshold", node), node)
    return(TRUE)
  }
  if (!is.null(sw)) {
    for (b in sw$branches) {
      sub <- if (tgt$type == "id0") .crNatural(b, leaf, info) else tgt
      # Each branch reports itself: the switch as a whole is not neutral when
      # its indicator depends on the covariate.
      sub["expr"] <- list(NULL)
      .crDescend(b, sub, leaf, info, acc)
    }
    return(TRUE)
  }
  if (length(tl) < 2L) {
    return(FALSE)
  }
  if (
    all(vapply(tl, function(t) any(all.names(t$e) %in% .crCompareFns), logical(1))) &&
      any(vapply(tl, .crCapPiece, logical(1), leaf = leaf))
  ) {
    # `CRCL * (CRCL <= cap) + cap * (CRCL > cap)`: a cap written with indicators.
    .crEmit(acc, .crKind("threshold", node), node)
    return(TRUE)
  }
  if (
    all(vapply(tl, .crIsPureTerm, logical(1), leaf = leaf, info = info)) &&
      all(vapply(cs, function(t) .crExprClass(t$e, info) == "literal", logical(1)))
  ) {
    # A polynomial in the covariate alone (`39.1 - 0.0544 * EGA - 0.0021 *
    # EGA^2`) equals its intercept where every covariate term vanishes.
    for (t in tl) {
      .crDescend(t$e, .crTarget("id0"), leaf, info, acc)
    }
    return(TRUE)
  }
  FALSE
}

# An exact target on a sum: solve for the covariate term. Returns NULL when
# handled, or the identity target ("id0"/"id1") to continue with.
.crSumExact <- function(node, tgt, leaf, info, acc, tl, cs) {
  cv <- vapply(cs, function(t) t$s * .crEval(t$e, info), numeric(1))
  if (length(tl) == 1L && !anyNA(cv)) {
    .crDescend(tl[[1]]$e, .crExact((tgt$value - sum(cv)) / tl[[1]]$s, tgt, node), leaf, info, acc)
    return(NULL)
  }
  if (
    length(tl) > 1L &&
      all(vapply(tl, .crIsPureTerm, logical(1), leaf = leaf, info = info)) &&
      !anyNA(cv) &&
      isTRUE(all.equal(tgt$value - sum(cv), 0))
  ) {
    # The target is the polynomial's intercept: every covariate term vanishes.
    for (t in tl) {
      .crDescend(t$e, .crTarget("id0"), leaf, info, acc)
    }
    return(NULL)
  }
  if (tgt$value %in% c(0, 1)) {
    return(if (tgt$value == 0) "id0" else "id1")
  }
  .crEmit(acc, .crKind("unrecognised", node), node)
  NULL
}

# The terms of a sum that are centring arithmetic, their signed total, and
# whether the covariate is centred on another data column (`WT - WT_BASE`).
.crSumNormalisers <- function(cs, tl, unitFactor, pureChain, leafIsCov, info) {
  norm <- 0
  terms <- list()
  for (t in cs) {
    cl <- .crExprClass(t$e, info)
    if (
      (unitFactor && (cl == "literal" || (cl == "theta" && t$s < 0))) ||
        (pureChain && t$s != tl[[1]]$s && cl %in% c("literal", "theta"))
    ) {
      norm <- norm + t$s * .crEval(t$e, info)
      terms <- c(terms, list(t))
    } else if (leafIsCov && t$s < 0 && .crIsDataTerm(t$e, info)) {
      return(list(dataDependent = TRUE))
    }
  }
  list(dataDependent = FALSE, norm = norm, terms = terms)
}

# Identity targets: a term carrying a typical value (a theta added, an eta,
# another covariate's effect) is the baseline and drops out. A literal or
# theta of the opposite sign is centring arithmetic when the covariate term is
# a pure chain of the covariate (`WT - 70`, `log(WT) - log(70)`,
# `age50 - AGE`); literals are also centring when they make up the `1` of a
# factor (`1 - fr + fr * CRCL / 120`). An added literal is otherwise a fixed
# additive component (`clr + 2`).
.crSumIdentity <- function(node, type, tgt, leaf, info, acc, tl, cs) {
  leafIsCov <- leaf %in% info$covs
  pureChain <- length(tl) == 1L && .crIsPureTerm(tl[[1]], leaf, info)
  litSum <- sum(vapply(
    cs,
    function(t) if (.crExprClass(t$e, info) == "literal") t$s * .crEval(t$e, info) else 0,
    numeric(1)
  ))
  unitFactor <- type == "id1" && isTRUE(all.equal(litSum, 1))
  nt <- .crSumNormalisers(cs, tl, unitFactor, pureChain, leafIsCov, info)
  if (nt$dataDependent) {
    .crEmit(acc, .crKind("data_dependent", node), node)
    return(invisible())
  }
  norm <- nt$norm
  normTerms <- nt$terms
  if (is.na(norm)) {
    .crEmit(acc, .crKind("unrecognised", node), node)
    return(invisible())
  }
  if (!length(normTerms)) {
    for (t in tl) {
      .crDescend(t$e, if (pureChain) .crTarget("id0") else .crNatural(t$e, leaf, info), leaf, info, acc)
    }
    return(invisible())
  }
  if (length(tl) != 1L) {
    # A polynomial inside a unit factor (`1 + a * GA - b * GA^2`) is neutral
    # where every covariate term vanishes.
    if (
      (unitFactor && isTRUE(all.equal(norm, 1))) || all(vapply(tl, .crIsPureTerm, logical(1), leaf = leaf, info = info))
    ) {
      for (t in tl) {
        .crDescend(t$e, .crTarget("id0"), leaf, info, acc)
      }
    } else {
      .crEmit(acc, .crKind("unrecognised", node), node)
    }
    return(invisible())
  }
  v <- (if (type == "id1") 1 else 0) - norm
  from <- if (type == "top") {
    .crTarget("id0")
  } else if (type == tgt$type) {
    tgt
  } else {
    .crTarget(type)
  }
  .crDescend(tl[[1]]$e, .crExact(v / tl[[1]]$s, from, .crRebuildSum(c(tl, normTerms))), leaf, info, acc)
  invisible()
}

.crDescendProd <- function(node, tgt, leaf, info, acc) {
  fs <- .crFlattenProd(node)
  hasLeaf <- vapply(fs, function(f) .crContains(f$e, leaf), logical(1))
  ds <- fs[hasLeaf]
  fo <- fs[!hasLeaf]
  dsSign <- vapply(ds, `[[`, numeric(1), "s")
  type <- tgt$type
  # Multiplied by a compartment amount (`q / VP_INDIV * peripheral1`), the
  # covariate is part of the kinetics, not an effect on a parameter.
  if (any(vapply(fo, function(f) any(all.vars(f$e) %in% info$states), logical(1)))) {
    .crEmit(acc, .crKind("structural", node), node)
    return(invisible())
  }
  if (type == "exact" && tgt$value == 0) {
    type <- "id0"
  }
  if (any(dsSign > 0) && any(dsSign < 0)) {
    # The covariate in numerator and denominator: a saturating function such as
    # X / (k + X). It vanishes where the numerator does.
    if (type == "id0") {
      for (d in ds[dsSign > 0]) {
        .crDescend(d$e, .crTarget("id0"), leaf, info, acc)
      }
    } else {
      .crEmit(acc, .crKind("saturating", node), node)
    }
    return(invisible())
  }
  if (type == "id0") {
    if (all(dsSign < 0)) {
      # `tm50 / PAGE` vanishes only as the covariate grows without bound.
      .crEmit(acc, .crKind("saturating", node), node)
    } else {
      for (d in ds) {
        .crDescend(d$e, .crNatural(d$e, leaf, info), leaf, info, acc)
      }
    }
    return(invisible())
  }
  if (type == "exact") {
    type <- .crProdExact(node, tgt, leaf, info, acc, ds, fo)
    if (is.null(type)) {
      return(invisible())
    }
  }
  .crProdIdentity(node, type, tgt, leaf, info, acc, fs, hasLeaf, ds, fo)
}

# An exact target on a product: divide out the other factors. Returns NULL
# when handled, or "id1" to continue with the identity rule.
.crProdExact <- function(node, tgt, leaf, info, acc, ds, fo) {
  fv <- vapply(fo, function(f) .crEval(f$e, info)^f$s, numeric(1))
  if (anyNA(fv)) {
    # Another covariate in the factor (`WT * (1 + e * DIS_EDEMA)`): read the
    # reference at that covariate's reference level, 0.
    fv <- vapply(fo, function(f) .crEvalCov0(f$e, info)^f$s, numeric(1))
  }
  if (length(ds) == 1L && (anyNA(fv) || any(fv == 0)) && !.crIsDerivedFormula(node, info)) {
    bad <- is.na(fv) | fv == 0
    ratioType <- vapply(fo[bad], function(f) .crIsPureRatio(f$e, info), logical(1))
    if (all(ratioType)) {
      # A ratio-type factor that cannot be evaluated (a trajectory
      # `exp(k * f(time))`) is taken at its neutral value, 1.
      fv[bad] <- 1
    } else if (ds[[1]]$s > 0) {
      # A covariate factor carries the magnitude (`DOSE * (WT / 60)^e`): the
      # traced factor is neutral at its own natural value.
      .crDescend(ds[[1]]$e, .crNatural(ds[[1]]$e, leaf, info), leaf, info, acc)
      return(NULL)
    }
  }
  if (length(ds) == 1L && !anyNA(fv) && all(fv != 0)) {
    v <- tgt$value / prod(fv)
    if (ds[[1]]$s < 0) {
      v <- 1 / v
    }
    .crDescend(ds[[1]]$e, .crExact(v, tgt, node), leaf, info, acc)
    return(NULL)
  }
  if (tgt$value != 1) {
    .crEmit(acc, .crKind("unrecognised", node), node)
    return(NULL)
  }
  "id1"
}

# Identity-1 or top: factors are each neutral at 1. A bare covariate divided
# by literals or thetas (`WT / 70`, `CRCL / crcl_ref`) is centred on their
# product; other multipliers are the typical value and drop out.
.crProdIdentity <- function(node, type, tgt, leaf, info, acc, fs, hasLeaf, ds, fo) {
  dsSign <- vapply(ds, `[[`, numeric(1), "s")
  if (!(length(ds) == 1L && all(dsSign > 0) && is.name(.crStrip(ds[[1]]$e)))) {
    for (d in ds) {
      .crDescend(d$e, .crTarget("id1"), leaf, info, acc)
    }
    return(invisible())
  }
  leafIsCov <- leaf %in% info$covs
  # A parameter defined as the covariate times constants only
  # (`gfr_lh <- CRCL * 60 / 1000`) is a unit conversion, not a centred effect.
  allLiteral <- all(vapply(fo, function(f) .crExprClass(f$e, info) == "literal", logical(1)))
  if (type == "top" && allLiteral && leafIsCov) {
    .crEmit(acc, .crKind("structural", node), node)
    return(invisible())
  }
  if (leafIsCov) {
    divs <- .crOwnDivisors(fs, hasLeaf, info)
    if (any(vapply(divs, function(f) .crIsDataTerm(f$e, info), logical(1)))) {
      .crEmit(acc, .crKind("data_dependent", node), node)
      return(invisible())
    }
    divCls <- vapply(divs, function(f) .crExprClass(f$e, info), "")
    keep <- divs[divCls %in% c("literal", "theta")]
    if (length(keep)) {
      dv <- prod(vapply(keep, function(f) .crEval(f$e, info), numeric(1)))
      from <- if (type == tgt$type) tgt else .crTarget(type)
      .crDescend(ds[[1]]$e, .crExact(dv, from, .crRebuildProd(c(ds, keep))), leaf, info, acc)
      return(invisible())
    }
  }
  .crDescend(ds[[1]]$e, .crTarget("id1", expr = node), leaf, info, acc)
  invisible()
}

# The divisors that belong to the traced covariate: a divisor belongs to the
# covariate factor it follows, so in `(CRCL / 119.3) * (HT / 69)` HT is
# centred on 69, not 119.3 * 69.
.crOwnDivisors <- function(fs, hasLeaf, info) {
  owner <- 0L
  owned <- logical(length(fs))
  for (i in seq_along(fs)) {
    if (any(all.vars(fs[[i]]$e) %in% info$covs) || hasLeaf[i]) {
      owner <- i
    } else if (fs[[i]]$s < 0) {
      owned[i] <- owner == 0L || hasLeaf[owner]
    }
  }
  fs[!hasLeaf & owned]
}

# Does a variable's definition add an estimated typical value (`tvcl + e *
# (AGE - 37)`)? Then it is a parameter, not an additive effect.
.crCarriesBaseline <- function(nm, defs, info) {
  any(vapply(defs[[nm]], .crHasThetaTerm, logical(1), info = info))
}

# An exp() or a power (directly or as a variable's only definition): neutral
# at 1. A coefficient times one (`64.2 * exp(k * (AGE - 30))`) is a magnitude.
.crIsPureRatio <- function(e, info) {
  e <- .crStrip(e)
  if (is.name(e) && length(info$defs[[as.character(e)]]) == 1L) {
    e <- .crStrip(info$defs[[as.character(e)]][[1]])
  }
  if (!is.call(e)) {
    return(FALSE)
  }
  fn <- as.character(e[[1]])[1]
  # `HT^0.725` is a magnitude: only a power of a ratio or a parameter is
  # neutral at 1.
  fn == "exp" || (fn %in% c("^", "**") && !(is.name(.crStrip(e[[2]])) && as.character(.crStrip(e[[2]])) %in% info$covs))
}

.crIsUnitSum <- function(e, info) {
  e <- .crStrip(e)
  if (!is.call(e) || !(as.character(e[[1]])[1] %in% c("+", "-")) || length(e) != 3L) {
    return(FALSE)
  }
  terms <- .crFlattenSum(e)
  lit <- vapply(
    terms,
    function(t) if (.crExprClass(t$e, info) == "literal") t$s * .crEval(t$e, info) else 0,
    numeric(1)
  )
  # `1 + e * (X - c)` carries an estimated coefficient; an indicator's
  # complement `1 - g` does not.
  thetas <- names(info$cls)[info$cls == "theta"]
  hasCoef <- any(vapply(
    terms,
    function(t) .crExprClass(t$e, info) != "literal" && any(all.vars(t$e) %in% thetas),
    logical(1)
  ))
  isTRUE(all.equal(sum(lit), 1)) && hasCoef
}

.crHasThetaTerm <- function(e, info) {
  e <- .crStrip(e)
  if (!is.call(e)) {
    return(FALSE)
  }
  fn <- as.character(e[[1]])[1]
  if (fn %in% c("+", "-") && length(e) == 3L) {
    terms <- .crFlattenSum(e)
    if (
      any(vapply(
        terms,
        function(t) t$s > 0 && length(all.vars(t$e)) > 0L && .crExprClass(t$e, info) == "theta",
        logical(1)
      ))
    ) {
      return(TRUE)
    }
  }
  if (fn %in% c("*", "/") && length(e) == 3L) {
    # A typical value times a ratio-type covariate factor (`exp(lcl) *
    # (WT / 70)^e`); a coefficient times a shift (`e * (AGE - 40)`) is not one.
    fs <- .crFlattenProd(e)
    hasTheta <- any(vapply(
      fs,
      function(f) f$s > 0 && length(all.vars(f$e)) > 0L && .crExprClass(f$e, info) == "theta",
      logical(1)
    ))
    # A unit factor `1 + e * (X - c)` is ratio-type as well.
    ratio <- any(vapply(
      fs,
      function(f) {
        dep <- all.vars(f$e)[
          all.vars(f$e) %in%
            info$covs |
            vapply(all.vars(f$e), function(v) identical(unname(info$cls[v]), "other"), logical(1))
        ]
        length(dep) > 0L &&
          (identical(.crNatural(f$e, dep, info)$type, "id1") || .crIsUnitSum(f$e, info))
      },
      logical(1)
    ))
    if (hasTheta && ratio) {
      return(TRUE)
    }
  }
  any(vapply(as.list(e)[-1], .crHasThetaTerm, logical(1), info = info))
}

# Does a variable's definition carry an eta (an individual parameter)?
.crHasEta <- function(nm, defs, info, seen = character(0)) {
  if (nm %in% seen || is.null(defs[[nm]])) {
    return(FALSE)
  }
  syms <- unique(unlist(lapply(defs[[nm]], all.vars)))
  if (any(syms %in% info$etas)) {
    return(TRUE)
  }
  any(vapply(intersect(syms, names(defs)), function(s) .crHasEta(s, defs, info, c(seen, nm)), logical(1)))
}

# Targets that the uses of variable `nm` place on its definition. A variable
# is a parameter -- its own definition is read with the `top` rule -- when it
# carries an eta, is used in an ODE, an initial condition, a dosing modifier
# or an observation, or is not used again.
.crTargetsOfVar <- function(nm, stmts, defs, info, depth = 0L, seen = character(0)) {
  if (!is.null(info$memo[[nm]])) {
    return(info$memo[[nm]])
  }
  top <- list(.crTarget("top"))
  if (depth > 12L || nm %in% seen || .crHasEta(nm, defs, info) || .crCarriesBaseline(nm, defs, info)) {
    return(top)
  }
  uses <- Filter(function(s) !identical(s$lhs, nm) && .crContains(s$rhs, nm), stmts)
  condUse <- any(vapply(info$conds, function(cd) .crContains(cd$cond, nm), logical(1)))
  # A variable combined with a compartment amount (`muscle / v_muscle`) is a
  # model parameter in its own right, as is one used in an ODE or observation.
  stateUse <- any(vapply(uses, function(s) any(all.vars(s$rhs) %in% info$states), logical(1)))
  if (
    !length(uses) ||
      condUse ||
      stateUse ||
      nm %in% info$endpoints ||
      any(vapply(uses, function(s) is.na(s$lhs), logical(1)))
  ) {
    assign(nm, top, envir = info$memo)
    return(top)
  }
  out <- list()
  for (u in uses) {
    for (tu in .crTargetsOfVar(u$lhs, stmts, defs, info, depth + 1L, c(seen, nm))) {
      acc <- new.env(parent = emptyenv())
      acc$out <- list()
      .crDescend(u$rhs, tu, nm, info, acc)
      out <- c(out, acc$out)
    }
  }
  out <- lapply(out, function(t) {
    if (t$type != "kind") {
      t$expr <- NULL
    }
    t
  })
  out <- if (!length(out)) top else .crUniqueTargets(out)
  assign(nm, out, envir = info$memo)
  out
}

.crUniqueTargets <- function(tl) {
  key <- vapply(tl, function(t) paste(t$type, signif(t$value, 10), t$kind, paste(deparse(t$expr), collapse = "")), "")
  tl[!duplicated(key)]
}

# A formula of two or more covariates and literals, with no estimated
# parameter: a derived covariate (Cockcroft-Gault CRCL, BSA, lean body mass)
# whose own effect carries the reference.
.crIsDerivedFormula <- function(rhs, info) {
  syms <- all.vars(rhs)
  cls <- vapply(
    syms,
    function(v) {
      if (v %in% info$covs) {
        "covariate"
      } else if (v %in% names(info$cls)) {
        unname(info$cls[v])
      } else {
        "other"
      }
    },
    ""
  )
  # Variables computed from covariates (`ht_m <- HT / 100`) count as inputs.
  inputs <- syms[cls %in% c("covariate", "other") & !(syms %in% info$states)]
  any(syms %in% info$covs) &&
    length(inputs) >= 2L &&
    all(cls %in% c("covariate", "other", "literal")) &&
    !any(syms %in% info$states)
}

.crRow <- function(cov, variable, t, node) {
  expr <- t$expr %||% node
  exprTxt <- paste(trimws(deparse(expr, width.cutoff = 500L)), collapse = " ")
  if (t$type == "kind") {
    return(data.frame(
      covariate = cov,
      variable = variable,
      kind = t$kind,
      reference = NA_real_,
      target = if (identical(t$kind, "threshold") && !is.na(t$value)) format(t$value) else NA_character_,
      expression = exprTxt,
      stringsAsFactors = FALSE
    ))
  }
  ref <- switch(t$type, top = NA_real_, id1 = 1, id0 = 0, exact = t$value)
  kind <- if (t$type == "top") {
    "structural"
  } else if (t$type == "id1") {
    "proportional"
  } else if (isTRUE(all.equal(ref, 0)) || isTRUE(all.equal(ref, 1))) {
    "uncentred"
  } else {
    "centred"
  }
  data.frame(
    covariate = cov,
    variable = variable,
    kind = kind,
    reference = ref,
    target = if (is.na(t$tval)) .crTargetLabel(t) else format(signif(t$tval, 10)),
    expression = exprTxt,
    stringsAsFactors = FALSE
  )
}

# The analysis itself, on plain inputs so it can run on parsed source as well
# as on a ui.
.covRefCore <- function(lstExpr, thetaVals, etaNames, allCovs, covariates, binCovs = character(0)) {
  acc <- new.env(parent = emptyenv())
  acc$stmts <- list()
  acc$conds <- list()
  for (e in lstExpr) {
    .crCollect(e, acc)
  }
  stmts <- acc$stmts
  info <- .crClassify(stmts, thetaVals, etaNames, allCovs)
  info$conds <- acc$conds
  info$etas <- etaNames
  info$covs <- allCovs
  info$binCovs <- binCovs
  defs <- list()
  for (s in stmts) {
    if (!is.na(s$lhs)) defs[[s$lhs]] <- c(defs[[s$lhs]], list(s$rhs))
  }
  info$defs <- defs
  info$states <- unique(sub(
    "^d/dt\\((.*)\\)$",
    "\\1",
    grep("^d/dt\\(", vapply(stmts, `[[`, "", "label"), value = TRUE)
  ))
  info$memo <- new.env(parent = emptyenv())
  info$endpoints <- unique(unlist(lapply(lstExpr, .crEndpoints)))
  rows <- list()
  for (cov in covariates) {
    for (s in stmts) {
      if (!.crContains(s$rhs, cov)) {
        next
      }
      tgts <- if (is.na(s$lhs)) list(.crTarget("top")) else .crTargetsOfVar(s$lhs, stmts, defs, info)
      for (t in tgts) {
        out <- new.env(parent = emptyenv())
        out$out <- list()
        .crDescend(s$rhs, t, cov, info, out)
        derived <- .crIsDerivedFormula(s$rhs, info)
        for (o in out$out) {
          if (derived && identical(o$kind, "unrecognised")) {
            o$kind <- "derived"
            o$expr <- s$rhs
          }
          rows[[length(rows) + 1L]] <- .crRow(cov, s$label, o, s$rhs)
        }
      }
    }
    for (cd in acc$conds) {
      if (.crContains(cd$cond, cov)) {
        assigned <- unique(.assignedNamesIn(as.call(c(as.name("{"), as.list(cd$body)))))
        rows[[length(rows) + 1L]] <- data.frame(
          covariate = cov,
          variable = paste(assigned, collapse = ","),
          kind = "threshold",
          reference = NA_real_,
          target = "FALSE",
          expression = paste(trimws(deparse(cd$cond, width.cutoff = 500L)), collapse = " "),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(rows)) {
    return(.covRefEmpty())
  }
  res <- do.call(rbind, rows)
  res <- res[!duplicated(res[, c("covariate", "variable", "kind", "target", "expression")]), , drop = FALSE]
  rownames(res) <- NULL
  res
}

# rxode2 functions that model() may call and base R lacks.
.crRxFns <- list(
  expit = function(x, low = 0, high = 1) low + (high - low) / (1 + exp(-x)),
  logit = function(x, low = 0, high = 1) log((x - low) / (high - x)),
  probitInv = function(x, low = 0, high = 1) low + (high - low) * stats::pnorm(x),
  probit = function(x, low = 0, high = 1) stats::qnorm((x - low) / (high - low))
)

# Runs the name-assignments and if() blocks of model() in R, with `cov` set to
# `value`, thetas at their estimates, etas at 0 and every other input (other
# covariates, states, time) at `other`. A statement R cannot run leaves its
# variable unset.
.crExecute <- function(lstExpr, thetaVals, etaNames, cov, value, other) {
  env <- new.env(parent = baseenv())
  for (nm in names(.crRxFns)) {
    assign(nm, .crRxFns[[nm]], envir = env)
  }
  syms <- unique(unlist(lapply(lstExpr, all.vars)))
  for (s in setdiff(syms, c(names(thetaVals), etaNames, cov))) {
    assign(s, other, envir = env)
  }
  for (nm in names(thetaVals)) {
    assign(nm, thetaVals[[nm]], envir = env)
  }
  for (nm in etaNames) {
    assign(nm, 0, envir = env)
  }
  assign(cov, value, envir = env)
  for (e in lstExpr) {
    .crExecuteOne(e, env)
  }
  env
}

.crExecuteOne <- function(e, env) {
  if (!is.call(e)) {
    return(invisible())
  }
  fn <- as.character(e[[1]])[1]
  if (fn == "{") {
    for (i in seq_along(e)[-1]) {
      .crExecuteOne(e[[i]], env)
    }
  } else if (fn == "if") {
    cond <- tryCatch(as.logical(eval(e[[2]], env)), error = function(err) NA)
    if (isTRUE(cond)) {
      .crExecuteOne(e[[3]], env)
    } else if (isFALSE(cond) && length(e) == 4L) {
      .crExecuteOne(e[[4]], env)
    }
  } else if (fn %in% c("<-", "=") && is.name(e[[2]])) {
    v <- tryCatch(eval(e[[3]], env), error = function(err) NULL)
    if (is.numeric(v) || is.logical(v)) assign(as.character(e[[2]]), as.numeric(v), envir = env)
  }
  invisible()
}

# Is each effect in `rows` (output of .covRefCore() for one covariate) neutral
# when the covariate equals `value`? Evaluates each row's expression and
# compares it with the row's target, twice, with every other input at two
# different values, so an effect that is neutral only for some values of
# another covariate is not. NA where the expression cannot be evaluated.
.crNeutralAt <- function(rows, lstExpr, thetaVals, etaNames, cov, value) {
  envs <- lapply(c(0.6180339887, 1.3247179572), function(o) .crExecute(lstExpr, thetaVals, etaNames, cov, value, o))
  vapply(seq_len(nrow(rows)), function(i) .crRowNeutral(rows[i, ], envs), logical(1))
}

.crRowNeutral <- function(row, envs) {
  ex <- tryCatch(str2lang(row$expression), error = function(err) NULL)
  if (is.null(ex) || is.na(row$target)) {
    return(NA)
  }
  ok <- vapply(
    envs,
    function(env) {
      v <- tryCatch(eval(ex, env), error = function(err) NA)
      if (!(is.numeric(v) || is.logical(v)) || length(v) != 1L || is.na(v)) {
        return(NA)
      }
      if (identical(row$target, "FALSE")) {
        return(isFALSE(as.logical(v)))
      }
      tg <- as.numeric(row$target)
      isTRUE(abs(as.numeric(v) - tg) <= 1e-6 * max(1, abs(tg)))
    },
    logical(1)
  )
  if (anyNA(ok)) NA else all(ok)
}

# TRUE for a `threshold` row that is a `min()` / `max()` clamp which does not
# bind at `value`: `max(ADA_TITER, 1)` returns the titre itself at a titre of 1,
# so the clamp cannot make the effect non-neutral there. Such a row carries no
# target of its own, so .crRowNeutral() can only answer NA for it, which would
# otherwise be reported as "not neutral".
.crHingeInert <- function(rows, lstExpr, thetaVals, etaNames, cov, value) {
  envs <- lapply(c(0.6180339887, 1.3247179572),
                 function(o) .crExecute(lstExpr, thetaVals, etaNames, cov, value, o))
  vapply(
    seq_len(nrow(rows)),
    function(i) {
      ex <- tryCatch(str2lang(rows$expression[i]), error = function(err) NULL)
      if (is.null(ex) || !is.call(ex) || !(as.character(ex[[1]]) %in% c("min", "max"))) {
        return(FALSE)
      }
      all(vapply(
        envs,
        function(env) {
          v <- tryCatch(eval(ex, env), error = function(err) NA_real_)
          is.numeric(v) && length(v) == 1L && !is.na(v) &&
            isTRUE(abs(v - value) <= 1e-6 * max(1, abs(value)))
        },
        logical(1)
      ))
    },
    logical(1)
  )
}

# .crNeutralAt() for rows of one covariate of a ui. A `proportional` effect is
# neutral where the covariate is 1; `saturating`, `data_dependent` and
# `structural` effects have no neutral value and are reported as not neutral.
.covRefNeutralAtUi <- function(ui, rows, cov, value) {
  if (!nrow(rows)) {
    return(logical(0))
  }
  iniDf <- ui$iniDf
  th <- iniDf[!is.na(iniDf$ntheta), , drop = FALSE]
  thetaVals <- stats::setNames(th$est, th$name)
  etaNames <- iniDf$name[is.na(iniDf$ntheta) & !is.na(iniDf$neta1) & iniDf$neta1 == iniDf$neta2]
  out <- .crNeutralAt(rows, ui$lstExpr, thetaVals, etaNames, cov, value)
  inert <- .crHingeInert(rows, ui$lstExpr, thetaVals, etaNames, cov, value)
  out[rows$kind == "threshold" & inert] <- TRUE
  out[rows$kind == "proportional"] <- isTRUE(all.equal(value, 1))
  out[rows$kind %in% c("saturating", "data_dependent", "structural")] <- FALSE
  if (any(!out | is.na(out))) {
    off <- .crSwitchedOff(ui$lstExpr, thetaVals, etaNames, cov, value)
    out[(!out | is.na(out)) & rows$variable %in% off] <- TRUE
  }
  out
}

# Variables that cannot reach the model when `cov` equals `value`: every term
# that uses them is multiplied by something that is zero there. Zero things
# are variables that evaluate to exactly 0 (an `ADA_TITER > 3` gate, a pool
# multiplied by it) and states that have input terms, all multiplied by one
# (a drug-ADA complex that nothing forms). This is how a gated mechanism, such
# as the ADA binding model of Li 2025, is neutral for an ADA-negative record
# although its individual rate constants are centred elsewhere.
.crSwitchedOff <- function(lstExpr, thetaVals, etaNames, cov, value) {
  acc <- new.env(parent = emptyenv())
  acc$stmts <- list()
  acc$conds <- list()
  for (e in lstExpr) {
    .crCollect(e, acc)
  }
  stmts <- acc$stmts
  # A variable is zero only if it is zero whatever the other inputs are.
  envs <- lapply(c(0.6180339887, 1.3247179572), function(o) .crExecute(lstExpr, thetaVals, etaNames, cov, value, o))
  lhs <- unique(stats::na.omit(vapply(stmts, `[[`, "", "lhs")))
  zero <- lhs[vapply(
    lhs,
    function(v) {
      all(vapply(
        envs,
        function(env) {
          x <- get0(v, envir = env, inherits = FALSE)
          is.numeric(x) && length(x) == 1L && !is.na(x) && x == 0
        },
        logical(1)
      ))
    },
    logical(1)
  )]
  ddt <- Filter(function(s) grepl("^d/dt\\(", s$label), stmts)
  ddtState <- vapply(ddt, function(s) sub("^d/dt\\((.*)\\)$", "\\1", s$label), "")
  initialised <- vapply(
    stmts,
    function(s) {
      grepl("^[A-Za-z_.][A-Za-z0-9_.]*\\(0\\)$", s$label) && !isTRUE(all.equal(.crStrip(s$rhs), 0))
    },
    logical(1)
  )
  initStates <- sub("\\(0\\)$", "", vapply(stmts[initialised], `[[`, "", "label"))
  repeat {
    added <- FALSE
    for (i in seq_along(ddt)) {
      st <- ddtState[i]
      if (st %in% zero || st %in% initStates) {
        next
      }
      # A state with no input terms is filled by doses, which the model does
      # not show; only a state whose inputs are all switched off stays empty.
      terms <- .crFlattenSum(ddt[[i]]$rhs)
      inputs <- Filter(function(t) !.crTermHasFactor(t$e, st), terms)
      if (length(inputs) && all(vapply(inputs, function(t) .crTermHasFactor(t$e, zero), logical(1)))) {
        zero <- c(zero, st)
        added <- TRUE
      }
    }
    if (!added) break
  }
  candidates <- setdiff(lhs, zero)
  off <- zero
  for (v in candidates) {
    uses <- Filter(function(s) !identical(s$lhs, v) && .crContains(s$rhs, v), stmts)
    ok <- length(uses) > 0L && all(vapply(uses, function(s) .crGated(s$rhs, v, zero), logical(1)))
    if (ok) off <- c(off, v)
  }
  off
}

# Is every occurrence of `v` in `e` inside a product with a factor in `zero`?
.crGated <- function(e, v, zero) {
  e <- .crStrip(e)
  if (!.crContains(e, v)) {
    return(TRUE)
  }
  if (is.name(e) || !is.call(e)) {
    return(FALSE)
  }
  fn <- as.character(e[[1]])[1]
  if (fn %in% c("*", "/")) {
    fs <- .crFlattenProd(e)
    if (any(vapply(fs, function(f) f$s > 0 && is.name(f$e) && as.character(f$e) %in% zero, logical(1)))) {
      return(TRUE)
    }
    return(all(vapply(fs, function(f) .crGated(f$e, v, zero), logical(1))))
  }
  all(vapply(as.list(e)[-1], function(a) .crGated(a, v, zero), logical(1)))
}

.crTermHasFactor <- function(e, syms) {
  fs <- .crFlattenProd(e)
  any(vapply(fs, function(f) f$s > 0 && is.name(.crStrip(f$e)) && as.character(.crStrip(f$e)) %in% syms, logical(1)))
}
