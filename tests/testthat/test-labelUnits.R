conv <- .nlmixr2libConventionsStatic

test_that(".labelUnitSlot() returns the final balanced parenthesised group", {
  expect_equal(.labelUnitSlot("Clearance (L/h)"), "L/h")
  expect_equal(.labelUnitSlot("Clearance (L/h)  "), "L/h")
  expect_equal(.labelUnitSlot("Rate (from Table 2) (1/(nM*h))"), "1/(nM*h)")
  expect_equal(
    .labelUnitSlot(c("a (L)", "b (mL/min/1.73 m^2)", NA)),
    c("L", "mL/min/1.73 m^2", NA_character_)
  )
})

test_that(".labelUnitSlot() is NA when the label does not end in a unit slot", {
  # no parentheses, a trailing note after the slot, a bracket, a group glued to
  # a word (an expression), the whole label in parentheses, unbalanced
  expect_equal(
    .labelUnitSlot(c(
      "Clearance",
      "Clearance (L/h); from Table 2",
      "Clearance [L/h]",
      "Residual SD of ln(mOS)",
      "(L/h)",
      "Clearance L/h)"
    )),
    rep(NA_character_, 6)
  )
})

test_that(".labelUnitProblem() accepts every vocabulary symbol and prefix", {
  # the vocabulary is a contract over every member, so enumerate it
  syms <- c(
    conv$labelUnitPrefixable,
    conv$labelUnitUnprefixable,
    conv$labelUnitEntities,
    setdiff(conv$placeholderUnits, "none"),
    as.vector(outer(conv$labelUnitPrefixes, conv$labelUnitPrefixable, paste0))
  )
  bad <- syms[!is.na(vapply(syms, .labelUnitProblem, character(1), conv = conv))]
  expect_equal(bad, character(0))
  for (d in c(conv$labelUnitDimensionless, conv$labelUnitNotStated)) {
    expect_true(is.na(.labelUnitProblem(d, conv)), info = d)
  }
})

test_that(".labelUnitProblem() accepts compound, scaled and logarithmic units", {
  ok <- c(
    "L/h",
    "1/(nM*h)",
    "ug*h/mL",
    "L/h/kg^0.75",
    "h^-1",
    "kg^(0.25)",
    "1/(ng/mL)",
    "mL/min/1.73 m^2",
    "mL/min/(1.73 m^2)",
    "10^9 cells/L",
    "1e-3/min",
    "1e-6 cm/s",
    "log10 CFU/mL",
    "ln mg/L",
    "molecules/cell",
    "virions/(cell*day)",
    "(copies/mL)^-1*day^-1",
    "%/h",
    "1/time_unit",
    "vol_unit/time_unit",
    "mEq/L",
    "beats/min",
    "mmHg",
    "dm^2/(count*day)",
    "IU/mL",
    "pmol/min/mg",
    "(mg/day)/(fmol/punch)"
  )
  res <- vapply(ok, .labelUnitProblem, character(1), conv = conv)
  expect_equal(res[!is.na(res)], setNames(character(0), character(0)))
})

test_that(".labelUnitProblem() rejects notes, symbols, values and prose", {
  expect_match(.labelUnitProblem("", conv), "empty")
  expect_match(.labelUnitProblem(NA_character_, conv), "empty")
  expect_match(.labelUnitProblem(" L", conv), "spaces")
  expect_match(.labelUnitProblem("fraction; not reported", conv), "note")
  expect_match(.labelUnitProblem("CL, L/h", conv), "note")
  expect_match(.labelUnitProblem("log scale", conv), "'log' is not a recognised unit symbol")
  expect_match(.labelUnitProblem("unitless logit", conv), "space")
  expect_match(.labelUnitProblem("CL", conv), "'CL' is not a recognised unit symbol")
  expect_match(.labelUnitProblem("Table S2", conv), "not a recognised unit symbol")
  expect_match(.labelUnitProblem("2", conv), "no unit")
  expect_match(.labelUnitProblem("0", conv), "no unit")
  expect_match(.labelUnitProblem("L/h/70 kg", conv), "reference body weight")
  expect_match(.labelUnitProblem("L per 70 kg", conv), "space")
  expect_match(.labelUnitProblem("L//h", conv), "unexpected")
  expect_match(.labelUnitProblem("L/h/", conv), "ends with an operator")
  expect_match(.labelUnitProblem("(L/h", conv), "unbalanced")
  expect_match(.labelUnitProblem("kg^x", conv), "exponent must be a number")
  expect_match(.labelUnitProblem("ug {free}", conv), "outside the unit grammar")
  expect_match(.labelUnitProblem("ng h/mL", conv), "space")
})

test_that(".labelUnitProblem() names the canonical spelling of a known alias", {
  expect_match(.labelUnitProblem("1/hr", conv), "'hr' is a non-canonical spelling of 'h'")
  expect_match(.labelUnitProblem("L/hour", conv), "'hour' is a non-canonical spelling of 'h'")
  expect_match(.labelUnitProblem("mcg/mL", conv), "'mcg' is a non-canonical spelling of 'ug'")
  expect_match(.labelUnitProblem("days", conv), "'days' is a non-canonical spelling of 'day'")
})

test_that("checkModelConventions() errors on an unreadable label unit", {
  bad <- function() {
    ini({
      lcl <- 1
      label("Clearance (log scale)")
      lvc <- 1
      label("Central volume")
      propSd <- 0.1
      label("Proportional residual error (fraction; not reported)")
    })
    model({
      cl <- exp(lcl)
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ prop(propSd)
    })
  }
  issues <- suppressWarnings(checkModelConventions(bad, verbose = FALSE))
  pu <- issues[issues$category == "parameter_units", , drop = FALSE]
  expect_equal(sort(pu$name), c("lcl", "lvc", "propSd"))
  expect_equal(unique(pu$severity), "error")
  expect_match(pu$message[pu$name == "lvc"], "does not end in a parenthesised unit")
  expect_match(pu$message[pu$name == "propSd"], "note")
})

test_that("checkModelConventions() is silent on readable label units", {
  good <- function() {
    ini({
      lcl <- 1
      label("Clearance at the 70 kg reference (L/h)")
      lvc <- 1
      label("Central volume (L)")
      cov_wt_cl <- 0.75
      label("Allometric exponent on CL (unitless)")
      propSd <- 0.1
      label("Proportional residual error; not reported by the source (fraction)")
      addSd <- 0.1
      label("Additive residual error (not stated)")
    })
    model({
      cl <- exp(lcl) * (WT / 70)^cov_wt_cl
      vc <- exp(lvc)
      d/dt(central) <- -cl / vc * central
      Cc <- central / vc
      Cc ~ add(addSd) + prop(propSd)
    })
  }
  issues <- suppressWarnings(checkModelConventions(good, verbose = FALSE))
  expect_equal(nrow(issues[issues$category == "parameter_units", , drop = FALSE]), 0L)
})

test_that("a titre reported in assay units reads as a counted entity", {
  # Mycoplasma colour-changing units, viral plaque-forming-unit equivalents and
  # fungal colony equivalents: assay titres whose unit counts entities the way
  # CFU and PFU do.
  expect_true(is.na(.labelUnitProblem("log10 ccu/mL", conv)))
  expect_true(is.na(.labelUnitProblem("log10 CCU/mL", conv)))
  expect_true(is.na(.labelUnitProblem("PFUe/mL", conv)))
  expect_true(is.na(.labelUnitProblem("mL/(PFUe*h)", conv)))
  expect_true(is.na(.labelUnitProblem("log10 CE", conv)))
  # A symbol that is not on the list still fails, so the check is not widened.
  expect_false(is.na(.labelUnitProblem("log10 wibble/mL", conv)))
})
