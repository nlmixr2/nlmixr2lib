# Builds a one-compartment model whose clearance line(s) are `effect`, with
# extra thetas `thetas` (named numeric, all estimated).
.crTestUi <- function(effect, thetas = c(cov_eff = 0.75), covariateData = NULL) {
  iniLines <- c(
    list(quote(lcl <- 1), quote(lvc <- 3)),
    lapply(names(thetas), function(nm) call("<-", as.name(nm), thetas[[nm]])),
    list(quote(etalcl ~ 0.1), quote(propSd <- 0.1))
  )
  modelLines <- c(
    as.list(effect)[-1],
    list(
      quote(vc <- exp(lvc)),
      quote(d / dt(central) <- -cl / vc * central),
      quote(Cc <- central / vc),
      quote(Cc ~ prop(propSd))
    )
  )
  fbody <- call(
    "{",
    call("<-", as.name("covariateData"), covariateData),
    call("ini", as.call(c(as.name("{"), iniLines))),
    call("model", as.call(c(as.name("{"), modelLines)))
  )
  f <- eval(call("function", as.pairlist(alist()), fbody))
  suppressMessages(rxode2::rxode2(f))
}

.crOne <- function(effect, cov, thetas = c(cov_eff = 0.75)) {
  covariateReferences(.crTestUi(effect, thetas), covariates = cov)
}

test_that("a centred power, linear and exponential effect each give the reference", {
  power <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_eff
  }),
    "WT"
  )
  expect_equal(power$kind, "centred")
  expect_equal(power$reference, 70)
  expect_equal(power$variable, "cl")
  expect_equal(power$expression, "(WT/70)^cov_eff")

  linear <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (1 + cov_eff * (AGE - 40))
  }),
    "AGE"
  )
  expect_equal(linear$kind, "centred")
  expect_equal(linear$reference, 40)

  expMu <- .crOne(
    quote({
    cl <- exp(lcl + etalcl + cov_eff * (CRCL - 100))
  }),
    "CRCL"
  )
  expect_equal(expMu$reference, 100)

  expFactor <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * exp(cov_eff * (CRCL - 100))
  }),
    "CRCL"
  )
  expect_equal(expFactor$reference, 100)

  logLinear <- .crOne(
    quote({
    cl <- exp(lcl + etalcl + cov_eff * log(WT / 70))
  }),
    "WT"
  )
  expect_equal(logLinear$reference, 70)
})

test_that("the reference is in the covariate's input units", {
  # TBILI read in umol/L, converted to mg/dL and centred on 0.4 mg/dL.
  tbili <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (TBILI / 17.1 / 0.4)^cov_eff
  }),
    "TBILI"
  )
  expect_equal(tbili$reference, 0.4 * 17.1)
  expect_equal(tbili$kind, "centred")

  creat <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (CREAT / 88.4 / 0.8)^cov_eff
  }),
    "CREAT"
  )
  expect_equal(creat$reference, 0.8 * 88.4)
})

test_that("centring constants defined in model() or as thetas are resolved", {
  named <- .crOne(
    quote({
    wt_ref <- 62
    cl <- exp(lcl + etalcl) * (WT / wt_ref)^cov_eff
  }),
    "WT"
  )
  expect_equal(named$reference, 62)

  theta <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (1 + cov_eff * (AGE - age_ref))
  }),
    "AGE",
    thetas = c(cov_eff = 0.01, age_ref = 6.28)
  )
  expect_equal(theta$reference, 6.28)
})

test_that("effects carried through intermediate variables are followed", {
  lwt <- .crOne(
    quote({
    lwt <- log(WT / 70)
    cl <- exp(lcl + cov_eff * lwt + etalcl)
  }),
    "WT"
  )
  expect_equal(lwt$reference, 70)
  expect_equal(lwt$variable, "lwt")

  wtEff <- .crOne(
    quote({
    wt_eff <- (WT / 70)^0.75
    cl <- exp(lcl + etalcl) * wt_eff
  }),
    "WT",
    thetas = c()
  )
  expect_equal(wtEff$reference, 70)

  # A sum of components: the renal term is centred, not vanishing.
  renal <- .crOne(
    quote({
    clr <- exp(lcl) * (CRCL / 100)^cov_eff
    cl <- (clr + 2) * exp(etalcl)
  }),
    "CRCL"
  )
  expect_equal(renal$reference, 100)

  frac <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (1 - fr + fr * CRCL / 120)
  }),
    "CRCL",
    thetas = c(fr = 0.6)
  )
  expect_equal(frac$reference, 120)
})

test_that("uncentred, proportional and threshold effects are classified", {
  lin0 <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (1 + cov_eff * CRCL)
  }),
    "CRCL",
    thetas = c(cov_eff = 0.01)
  )
  expect_equal(lin0$kind, "uncentred")
  expect_equal(lin0$reference, 0)

  logBare <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (1 + cov_eff * log(ADA_TITER))
  }),
    "ADA_TITER",
    thetas = c(cov_eff = 0.03)
  )
  expect_equal(logBare$kind, "uncentred")
  expect_equal(logBare$reference, 1)

  emax <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (1 + cov_eff * AUC / (40 + AUC))
  }),
    "AUC",
    thetas = c(cov_eff = 0.5)
  )
  expect_equal(emax$kind, "uncentred")
  expect_equal(emax$reference, 0)

  prop <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * WT
  }),
    "WT",
    thetas = c()
  )
  expect_equal(prop$kind, "proportional")
  expect_equal(prop$reference, 1)

  thr <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (1 + cov_eff * (ADA_TITER >= 128))
  }),
    "ADA_TITER",
    thetas = c(cov_eff = 0.43)
  )
  expect_equal(thr$kind, "threshold")
  expect_true(is.na(thr$reference))
  expect_equal(thr$target, "0")
  expect_equal(thr$expression, "ADA_TITER >= 128")
})

test_that("saturating, data-dependent and unreadable effects are labelled", {
  mat <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * PMA^cov_eff / (47^cov_eff + PMA^cov_eff)
  }),
    "PMA",
    thetas = c(cov_eff = 3.4)
  )
  expect_equal(mat$kind, "saturating")

  dd <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (1 + cov_eff * (WT - WT_BASE))
  }),
    "WT",
    thetas = c(cov_eff = 0.01)
  )
  expect_equal(dd$kind, "data_dependent")

  odd <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * lgamma(WT)
  }),
    "WT",
    thetas = c()
  )
  expect_equal(odd$kind, "unrecognised")
  expect_equal(odd$expression, "lgamma(WT)")
})

test_that("each effect of a covariate keeps its own reference", {
  r <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (WT / 75)^cov_eff
    ka <- exp(lka) * (WT / 69)^cov_eff
  }),
    "WT",
    thetas = c(cov_eff = 0.75, lka = 0)
  )
  expect_equal(r$variable, c("cl", "ka"))
  expect_equal(r$reference, c(75, 69))
})

test_that("an indicator switch between two branches is read per branch", {
  # Kang 2020 form: ADA-negative records (ADA_POS = 0) take the second branch.
  r <- .crOne(
    quote({
    ratio <- ADA_POS * (ADA_TITER / 16) + (1 - ADA_POS)
    cl <- exp(lcl + etalcl) * ratio^cov_eff
  }),
    "ADA_TITER",
    thetas = c(cov_eff = 0.1)
  )
  expect_equal(r$kind, "centred")
  expect_equal(r$reference, 16)
})

test_that("covariateReferences() defaults to the continuous covariateData entries", {
  ui <- .crTestUi(
    quote({
      cl <- exp(lcl + etalcl) * (WT / 70)^cov_eff * (1 + cov_sexf * SEXF)
    }),
    thetas = c(cov_eff = 0.75, cov_sexf = -0.2),
    covariateData = quote(list(
      WT = list(description = "Body weight", units = "kg", type = "continuous"),
      SEXF = list(description = "Female", units = "(binary)", type = "binary")
    ))
  )
  r <- covariateReferences(ui)
  expect_equal(r$covariate, "WT")
  expect_equal(covariateReferences(ui, covariates = character(0)), .covRefEmpty())
})

test_that("a derived reference is neutral, and an off-by-unit value is not", {
  ui <- .crTestUi(
    quote({
    cl <- exp(lcl + etalcl) * (TBILI / 17.1 / 0.4)^cov_eff * (1 + cov_age * (AGE - 40))
  }),
    thetas = c(cov_eff = 0.5, cov_age = 0.01)
  )
  tb <- covariateReferences(ui, covariates = "TBILI")
  expect_true(.covRefNeutralAtUi(ui, tb, "TBILI", 6.84))
  # 0.4 is the reference in mg/dL; the input is umol/L.
  expect_false(.covRefNeutralAtUi(ui, tb, "TBILI", 0.4))
  age <- covariateReferences(ui, covariates = "AGE")
  expect_true(.covRefNeutralAtUi(ui, age, "AGE", 40))
  expect_false(.covRefNeutralAtUi(ui, age, "AGE", 41))
})

test_that("neutrality must hold whatever the other inputs are", {
  # Neutral at 16 for any ADA_POS; at 0 only when ADA_POS = 0.
  ui <- .crTestUi(
    quote({
    ratio <- ADA_POS * (ADA_TITER / 16) + (1 - ADA_POS)
    cl <- exp(lcl + etalcl) * ratio^cov_eff
  }),
    thetas = c(cov_eff = 0.1)
  )
  r <- covariateReferences(ui, covariates = "ADA_TITER")
  expect_true(.covRefNeutralAtUi(ui, r, "ADA_TITER", 16))
  expect_false(.covRefNeutralAtUi(ui, r, "ADA_TITER", 0))
})

test_that("threshold and if() effects are neutral below the threshold", {
  ui <- .crTestUi(
    quote({
    ada_high <- 0
    if (ADA_TITER >= 10000) ada_high <- 1
    cl <- exp(lcl + etalcl) * (1 + cov_eff * ada_high) * (1 + cov_eff * (ADA_TITER >= 128))
  }),
    thetas = c(cov_eff = 0.25)
  )
  r <- covariateReferences(ui, covariates = "ADA_TITER")
  expect_setequal(r$kind, "threshold")
  expect_true(all(.covRefNeutralAtUi(ui, r, "ADA_TITER", 0)))
  expect_false(all(.covRefNeutralAtUi(ui, r, "ADA_TITER", 200)))
})

test_that("library models give the references their notes state", {
  skip_on_cran()
  chen <- covariateReferences("Chen_2026_danicopan", covariates = "WT")
  expect_equal(unique(chen$reference[chen$variable %in% c("cl", "vc", "q", "vp")]), 75)
  expect_equal(chen$reference[chen$variable == "ap_base"], 69)
  sheng <- covariateReferences("Sheng_2026_sugemalimab", covariates = "ADA_TITER")
  expect_equal(sheng$reference, 0.5)
})

test_that("maturation, hinge and derived-covariate forms are labelled", {
  # 1 / (1 + (PMA / tm50)^-hill) reaches 1 only as PMA grows without bound.
  mat <- .crOne(
    quote({
    fmat <- 1 / (1 + (PMA / 47)^(-cov_eff))
    cl <- exp(lcl + etalcl) * fmat
  }),
    "PMA",
    thetas = c(cov_eff = 3.4)
  )
  expect_equal(mat$kind, "saturating")

  hinge <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (1 + cov_eff * max(CRP, 10))
  }),
    "CRP",
    thetas = c(cov_eff = 0.01)
  )
  expect_equal(hinge$kind, "threshold")
  expect_equal(hinge$expression, "max(CRP, 10)")

  # Cockcroft-Gault: AGE is an input to the derived CRCL, which is centred.
  cg <- .crTestUi(quote({
    crcl <- (140 - AGE) * WT / (72 * CREAT)
    cl <- exp(lcl + etalcl) * (crcl / 100)^cov_eff
  }))
  age <- covariateReferences(cg, covariates = "AGE")
  expect_equal(age$kind, "derived")
  expect_equal(age$variable, "crcl")
})

test_that("an observed variable is read as a parameter, not through its error model", {
  # The residual SD uses prob; the effect is read from prob's own definition.
  ui <- .crTestUi(
    quote({
    prob <- expit(cov_eff + cov_auc * AUC)
    sdp <- propSd * sqrt(prob * (1 - prob))
    cl <- exp(lcl + etalcl)
    prob ~ add(sdp)
  }),
    thetas = c(cov_eff = -1, cov_auc = 0.01)
  )
  r <- covariateReferences(ui, covariates = "AUC")
  expect_equal(r$kind, "uncentred")
  expect_equal(r$reference, 0)
})

test_that("a covariate converted by constants alone is structural, not centred", {
  # gfr_lh is a parameter (it multiplies a compartment amount) defined by a
  # unit conversion; an additive renal term would instead vanish at 0.
  ui <- .crTestUi(
    quote({
    gfr_lh <- CRCL * 60 / 1000
    renal_out <- gfr_lh * central
    cl <- exp(lcl + etalcl)
  }),
    thetas = c()
  )
  r <- covariateReferences(ui, covariates = "CRCL")
  expect_equal(r$kind, "structural")
  expect_true(is.na(r$reference))
})

test_that("a log-scale parameter carrying its own typical value is centred correctly", {
  # Frederiksen 2021 form: CL = THETA + (AGE - 37) * THETA, then log-normal IIV.
  r <- .crOne(
    quote({
    lcl_i <- log(tv + (AGE - 37) * cov_eff)
    cl <- exp(lcl_i + etalcl + lcl - lcl)
  }),
    "AGE",
    thetas = c(tv = 20, cov_eff = -0.1)
  )
  expect_equal(r$reference, 37)
  la <- .crOne(
    quote({
    lka <- log(exp(lcl) * (WT / 70)^cov_eff)
    cl <- exp(lka + etalcl)
  }),
    "WT"
  )
  expect_equal(la$reference, 70)
})

test_that("a covariate subtracted from its reference is centred on it", {
  r <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * exp(cov_eff * (age50 - AGE))
  }),
    "AGE",
    thetas = c(cov_eff = 0.02, age50 = 45)
  )
  expect_equal(r$reference, 45)
  # An added literal next to an added covariate term is still a component.
  comp <- .crOne(
    quote({
    clr <- exp(lcl) * (CRCL / 100)^cov_eff
    cl <- (clr + 2) * exp(etalcl)
  }),
    "CRCL"
  )
  expect_equal(comp$reference, 100)
})

test_that("each divisor centres the covariate it follows", {
  r <- covariateReferences(
    .crTestUi(
      quote({
    cl <- exp(lcl + etalcl) * (CRCL / 119.3) * (HT / 69)
  }),
      thetas = c()
    ),
    covariates = c("CRCL", "HT")
  )
  expect_equal(r$reference, c(119.3, 69))
})

test_that("maturation written with the covariate in a denominator is saturating", {
  hill <- .crOne(
    quote({
    fmat <- 1 / (1 + (47 / PAGE)^cov_eff)
    cl <- exp(lcl + etalcl) * fmat
  }),
    "PAGE",
    thetas = c(cov_eff = 3.4)
  )
  expect_equal(hill$kind, "saturating")
  ratio <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (1 - cov_eff * 30 / PAGE)
  }),
    "PAGE",
    thetas = c(cov_eff = 0.5)
  )
  expect_equal(ratio$kind, "saturating")
})

test_that("a covariate inside an ODE flux is structural", {
  ui <- .crTestUi(
    quote({
    cl <- exp(lcl + etalcl)
    d / dt(peripheral1) <- central / VC_INDIV - peripheral1
  }),
    thetas = c()
  )
  r <- covariateReferences(ui, covariates = "VC_INDIV")
  expect_equal(r$kind, "structural")
})

test_that("exponential maturation is saturating and tanh centring is inverted", {
  mat <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (1 - exp(-cov_eff * AGE))
  }),
    "AGE",
    thetas = c(cov_eff = 1.85)
  )
  expect_equal(mat$kind, "saturating")
  th <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (1 - tanh(cov_eff * (AGE - 71)))
  }),
    "AGE",
    thetas = c(cov_eff = 0.02)
  )
  expect_equal(th$reference, 71)
})

test_that("a typical value times a centred unit factor is read as a parameter", {
  r <- .crOne(
    quote({
    hill <- tvhill * (1 + cov_eff * (CRT_BL - 438.5))
    cl <- exp(lcl + etalcl) * 2^hill
  }),
    "CRT_BL",
    thetas = c(tvhill = 2, cov_eff = 0.006)
  )
  expect_equal(r$reference, 438.5)
})

test_that("caps, gates and hockey sticks are thresholds; a reference behind another covariate is read at its level 0", {
  cap <- covariateReferences(
    .crTestUi(quote({
    flag <- (CRCL >= 150)
    crclEff <- (1 - flag) * CRCL + flag * 150
    cl <- exp(lcl + etalcl) * (crclEff / 80)^cov_eff
  })),
    covariates = "CRCL"
  )
  expect_setequal(cap$kind, c("threshold", "centred"))
  expect_equal(cap$reference[cap$kind == "centred"], 80)

  ind <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (CRCL * (CRCL <= 140) + 140 * (CRCL > 140)) / 100
  }),
    "CRCL",
    thetas = c()
  )
  expect_equal(ind$kind, "threshold")

  hockey <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (AGE / 18)^(cov_eff * (AGE < 18))
  }),
    "AGE"
  )
  expect_equal(hockey$kind, "threshold")

  # The other covariate is read at its reference level only when it is an
  # indicator (binary or categorical).
  edemaData <- quote(list(
    WT = list(description = "Body weight", units = "kg", type = "continuous"),
    DIS_EDEMA = list(description = "Oedema", units = "(binary)", type = "binary")
  ))
  edema <- covariateReferences(
    .crTestUi(
      quote({
    wtc <- WT * (1 + cov_edema * DIS_EDEMA)
    cl <- exp(lcl + etalcl) * (wtc / 70)^cov_eff
  }),
      thetas = c(cov_eff = 1, cov_edema = 0.2),
      covariateData = edemaData
    ),
    covariates = "WT"
  )
  expect_equal(edema$reference, 70)
})

test_that("a Hill coefficient built from centred covariate factors is a parameter", {
  r <- .crOne(
    quote({
    cov_hill <- (ALB / 44)^cov_eff * (1 + cov_crt * (CRT_BL - 438.5))
    hill <- exp(lcl) * cov_hill
    cl <- exp(etalcl) * 2^hill / (3^hill + 2^hill)
  }),
    "CRT_BL",
    thetas = c(cov_eff = 1, cov_crt = 0.006)
  )
  expect_equal(r$reference, 438.5)
})

test_that("a covariate multiplying a ratio keeps the ratio's reference", {
  r <- covariateReferences(
    .crTestUi(quote({
    dosenorm <- DOSE * (WT / 60)^cov_eff
    cl <- exp(lcl + etalcl) * (dosenorm / 3000)^0.5
  })),
    covariates = c("WT", "DOSE")
  )
  expect_equal(r$reference[r$covariate == "WT"], 60)
  expect_equal(r$reference[r$covariate == "DOSE"], 3000)
})

test_that("a piecewise spline keeps its knot as the reference; an indicator switch's branches keep theirs", {
  spline <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (1 + cov_eff * (ALB - 41) * (ALB <= 41) + cov_hi * (ALB - 41) * (ALB > 41))
  }),
    "ALB",
    thetas = c(cov_eff = 0.02, cov_hi = 0.01)
  )
  expect_equal(unique(spline$reference[spline$kind == "centred"]), 41)

  gated <- .crOne(
    quote({
    lcov <- cov_eff * ON * (AUC - 104) + cov_hi * (1 - ON) * (AUC2 - 132)
    cl <- exp(lcl + etalcl + lcov)
  }),
    "AUC",
    thetas = c(cov_eff = -0.009, cov_hi = -0.007)
  )
  expect_equal(gated$reference, 104)
})

test_that("a polynomial in the covariate alone is neutral at zero", {
  r <- .crOne(
    quote({
    alb <- 39.1 - 0.0544 * EGA - 0.0021 * EGA^2
    cl <- exp(lcl + etalcl) * (alb / 39.1)^cov_eff
  }),
    "EGA"
  )
  expect_setequal(r$kind, "uncentred")
  expect_equal(unique(r$reference), 0)
})

test_that("a physiological polynomial and a base-10 sigmoid are read", {
  poly <- .crOne(
    quote({
    hct <- 39.1 - 0.0544 * EGA - 0.0021 * EGA^2
    cl <- exp(lcl + etalcl) * (1 - hct / 100)
  }),
    "EGA",
    thetas = c()
  )
  expect_setequal(poly$kind, "uncentred")
  expect_equal(unique(poly$reference), 0)

  sig <- .crOne(
    quote({
    cl <- exp(lcl + etalcl) * (1 + 2 / (1 + 10^((cov_eff - FT) * 0.3)))
  }),
    "FT",
    thetas = c(cov_eff = 32)
  )
  expect_equal(sig$kind, "saturating")
})

test_that("a mixture reads the reference out of every value branch", {
  # Both branches of the mixture carry the same allometric term, so the
  # reference is 43.5 whichever subpopulation a subject belongs to.
  mixed <- .crOne(
    quote({
      allm_cl <- (FFM / 43.5)^cov_ffm_cl
      cl <- mix(exp(lcl + etalcl) * allm_cl, p_cohort1, exp(lcl_mix2 + etalcl) * allm_cl)
    }),
    "FFM",
    thetas = c(cov_ffm_cl = 0.75, p_cohort1 = 0.3, lcl_mix2 = 2)
  )
  expect_equal(unique(mixed$reference[mixed$kind == "centred"]), 43.5)
  expect_false(any(mixed$kind == "unrecognised"))

  # The branches may differ: each is read on its own.
  split <- .crOne(
    quote({
      cl <- mix(exp(lcl + etalcl) * (FFM / 43.5)^cov_ffm_cl,
                p_cohort1,
                exp(lcl_mix2 + etalcl) * (FFM / 50)^cov_ffm_cl2)
    }),
    "FFM",
    thetas = c(cov_ffm_cl = 0.75, cov_ffm_cl2 = 0.6, p_cohort1 = 0.3, lcl_mix2 = 2)
  )
  expect_equal(sort(unique(split$reference[split$kind == "centred"])), c(43.5, 50))
})

test_that("a clamp that does not bind at the tested value leaves the effect neutral", {
  # `max(ADA_TITER, 1)` guards a log against a titre coded 0; at a titre of 1 it
  # returns the titre itself, so it cannot make the effect non-neutral there.
  ui <- .crTestUi(
    quote({
      titer_use <- max(ADA_TITER, 1)
      cl <- exp(lcl + etalcl) * (1 + cov_eff * log(titer_use))
    }),
    thetas = c(cov_eff = 0.0487)
  )
  rows <- covariateReferences(ui, covariates = "ADA_TITER")
  rows <- rows[rows$kind != "unrecognised", , drop = FALSE]
  expect_gt(nrow(rows), 0)
  expect_true(all(.covRefNeutralAtUi(ui, rows, "ADA_TITER", 1)))
  # At a titre of 0 the clamp does bind, so neutrality there is not claimed.
  expect_false(isTRUE(all(.covRefNeutralAtUi(ui, rows, "ADA_TITER", 0))))
})
