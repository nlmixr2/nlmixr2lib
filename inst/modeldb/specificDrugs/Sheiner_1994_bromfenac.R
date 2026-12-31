Sheiner_1994_bromfenac <- function() {
  description <- "Joint kinetic-dynamic model of pain relief and remedication after a single oral dose of bromfenac (0-100 mg) for dental-surgery (impacted third molar extraction) pain (Sheiner 1994). Population-average two-compartment oral PK with first-order absorption and a lag time (held fixed at values from a separate healthy-volunteer study) drives a hypothetical effect compartment. A monotone natural cubic spline of the effect-site concentration (knots at 0, two internal knots and the peak effect-site concentration at 100 mg) gives the drug effect on the cumulative logits of the 0-4 pain relief (PRL) score in a proportional-odds model whose thresholds are linear in the score, with a placebo intercept and one individual sensitivity random effect that grows with time as t^0.44. Remedication is a discrete-time logistic hazard at hours 2-7 that depends on the current pain relief score and on hour since dosing, with its own independent random effect; the model returns the hazard for every possible score. Time is the time since the bromfenac (or placebo) dose, which must be given at time 0."
  reference <- paste(
    "Sheiner LB.",
    "A new approach to the analysis of analgesic drug trials, illustrated",
    "with bromfenac data.",
    "Clin Pharmacol Ther. 1994;56(3):309-322.",
    "doi:10.1038/clpt.1994.142"
  )
  vignette <- "Sheiner_1994_bromfenac"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L",
    outcome = "Pain relief (PRL) score (ordinal, 0 = none to 4 = complete; 5 categories); remedication hazard (probability per hour among patients not yet remedicated)"
  )

  dosing <- "depot"

  covariateData <- list()

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Empirical Bayes estimates of both random effects were plotted against age and showed no interesting pattern, so age was not tested in the model (Sheiner 1994 Results, p. 317).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Empirical Bayes estimates of both random effects were plotted against gender and showed no interesting pattern, so gender was not tested in the model (Sheiner 1994 Results, p. 317).",
      source_name = "gender"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Empirical Bayes estimates of both random effects were plotted against weight and showed no interesting pattern, so weight was not tested in the model (Sheiner 1994 Results, p. 317).",
      source_name = "weight"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "bromfenac", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "bromfenac", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "bromfenac", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "bromfenac", units = "mg/L", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 376L,
    n_studies = NA_integer_,
    disease_state = "Adults with acute post-operative dental pain after impacted third molar extraction, dosed when they requested analgesia as the anaesthesia wore off.",
    dose_range = "Single oral dose of bromfenac 0 (placebo), 5, 10, 25, 50 or 100 mg; 79, 40, 87, 86, 42 and 42 patients respectively (Figure 1).",
    regions = "United States (Wyeth-Ayerst studies supplied by J.J. Zimmerman).",
    pk_source = "Population-average PK parameters from a separate study of healthy male volunteers given 50 mg bromfenac (J.J. Zimmerman, personal communication, March 1992); no PK was measured in the analgesic-trial patients.",
    notes = "376 patients from a series of previously reported bromfenac dental-pain studies (Forbes et al.; Methods section 4). PRL was recorded hourly at 1-8 h; patients who remedicated were not observed afterwards. The 8 patients who remedicated at 1 h were dropped, so remedication is modelled from 2 h. Age, sex and weight distributions are not reported."
  )

  paper_specific_parameters <- c("ncsk1", "ncsk2", "ncskmax", "ncsy1", "ncsy2", "ncsymax", "lpow_time")

  ini({
    # Population-average PK from the healthy-volunteer study (Methods section 4,
    # p. 314), held fixed for every patient.
    lvc <- fixed(log(5.64)); label("Central volume of distribution V1 (L)") # Methods section 4, p. 314: V1 = 5.64 L
    lcl <- fixed(log(4.9)); label("Clearance CL (L/h)") # Methods section 4, p. 314: CL = 4.9 L/hr
    lka <- fixed(log(8.46)); label("First-order absorption rate constant (1/h)") # Methods section 4, p. 314: ka = 8.46 hr^-1
    lalpha <- fixed(log(1.319)); label("Distribution-phase hybrid rate constant lambda1 (1/h)") # Methods section 4, p. 314: lambda1 = 1.319 hr^-1
    lbeta <- fixed(log(0.497)); label("Terminal-phase hybrid rate constant lambda2 (1/h)") # Methods section 4, p. 314: lambda2 = 0.497 hr^-1
    ltlag <- fixed(log(0.637)); label("Absorption lag time (h)") # Figure 3 left (digitised); Methods section 4 p. 314 prints 0.233 h, which cannot reproduce Figure 3, Figure 6 or the p. 319 doses (see vignette Errata)

    # Effect compartment (Technical Appendix section 6, p. 322)
    lke0 <- log(0.55); label("Effect-compartment equilibration rate constant ke0 (1/h)") # Appendix section 6, p. 322: keo = 0.55 hr^-1

    # Monotone natural cubic spline fd(Ce) through (0, 0), (ncsk1, ncsy1),
    # (ncsk2, ncsy2), (ncskmax, ncsymax). The paper does not print the spline
    # parameters ('uninformative per se -- see Fig 3, right, instead',
    # Appendix section 6, p. 322); the internal knots and the knot values were
    # fitted by the maintainers to the digitised Figure 3 right panel, with
    # the slope constrained non-negative (RMSE 0.015 logit).
    ncsk1 <- 0.7445; label("First internal spline knot, effect-site concentration (mg/L)") # Figure 3 right (digitised)
    ncsk2 <- 0.9172; label("Second internal spline knot, effect-site concentration (mg/L)") # Figure 3 right (digitised)
    ncskmax <- fixed(4.6967); label("Upper boundary spline knot Cemax, peak effect-site concentration after 100 mg (mg/L)") # Appendix p. 321: boundary knot at Cemax, the peak Ce at the highest dose (100 mg); computed from the PK above
    ncsy1 <- 4.5617; label("Drug effect fd at the first internal knot on the logit scale (unitless)") # Figure 3 right (digitised)
    ncsy2 <- 4.7499; label("Drug effect fd at the second internal knot on the logit scale (unitless)") # Figure 3 right (digitised)
    ncsymax <- 5.5039; label("Drug effect fd at Cemax on the logit scale (unitless)") # Figure 3 right (digitised)

    # Proportional-odds pain relief model (Eq. A1.0-A1.4, Appendix p. 321)
    logite0 <- 0.95; label("Cumulative logit of PRL = 0 with no drug effect, alpha0 on the logit scale (unitless)") # Appendix section 6, p. 322: alpha0 = 0.95
    logitstep1 <- 2.0; label("Increment of the cumulative logit per PRL grade, alpha1 on the logit scale (unitless)") # Appendix section 6, p. 322: alpha1 = 2.0 (fp linear in m: every threshold increment equals alpha1)
    lpow_time <- log(0.44); label("Power of time scaling the PRL sensitivity random effect, zeta (unitless)") # Appendix section 6, p. 322: zeta = 0.44 (Eq. A1.4, ft(t) = t^zeta)

    # Discrete-time logistic remedication hazard (Eq. A2, Appendix pp. 321-322)
    logithaz_base <- 2.3; label("Logit remedication hazard at 2 h with PRL = 0, gamma10 on the logit scale (unitless)") # Appendix section 6, p. 322: gamma1m, m = 0: 2.3
    logithazstep_prl1 <- -3.1; label("Change in logit remedication hazard from PRL 0 to 1, gamma11 on the logit scale (unitless)") # Appendix section 6, p. 322: gamma1m, m = 1: -3.1
    logithazstep_prl2 <- -2.4; label("Change in logit remedication hazard from PRL 1 to 2, gamma12 on the logit scale (unitless)") # Appendix section 6, p. 322: gamma1m, m = 2: -2.4
    logithazstep_prl3 <- -1.4; label("Change in logit remedication hazard from PRL 2 to 3, gamma13 on the logit scale (unitless)") # Appendix section 6, p. 322: gamma1m, m = 3: -1.4
    logithazstep_prl4 <- fixed(0); label("Change in logit remedication hazard from PRL 3 to 4, gamma14 on the logit scale (unitless)") # Appendix section 6, p. 322: gamma1m, m = 4: 0 (not significantly different from 0)
    logithazstep_t3 <- 0.60; label("Change in logit remedication hazard from hour 2 to 3, gamma23 on the logit scale (unitless)") # Appendix section 6, p. 322: gamma2t, t = 3: 0.60
    logithazstep_t4 <- 0.92; label("Change in logit remedication hazard from hour 3 to 4, gamma24 on the logit scale (unitless)") # Appendix section 6, p. 322: gamma2t, t = 4: 0.92
    logithazstep_t5 <- 0.57; label("Change in logit remedication hazard from hour 4 to 5, gamma25 on the logit scale (unitless)") # Appendix section 6, p. 322: gamma2t, t = 5: 0.57
    logithazstep_t6 <- fixed(0); label("Change in logit remedication hazard from hour 5 to 6, gamma26 on the logit scale (unitless)") # Appendix section 6, p. 322: gamma2t, t = 6: 0 (not significantly different from 0)
    logithazstep_t7 <- fixed(0); label("Change in logit remedication hazard from hour 6 to 7, gamma27 on the logit scale (unitless)") # Appendix section 6, p. 322: gamma2t, t = 7: 0 (not significantly different from 0)

    # Independent random effects (Eq. A2.3)
    etalogite0 ~ 3.8 # Appendix section 6, p. 322: omega_Y^2 = 3.8 (PRL sensitivity eta_Y)
    etalogithaz_base ~ 1.7 # Appendix section 6, p. 322: omega_T^2 = 1.7 (remedication eta_T)
  })
  model({
    # Population-average PK (no random effects; Methods section 3.4).
    vc <- exp(lvc)
    cl <- exp(lcl)
    ka <- exp(lka)
    alpha <- exp(lalpha)
    beta <- exp(lbeta)
    tlag <- exp(ltlag)
    ke0 <- exp(lke0)

    # Micro-constants from the biexponential (V1, CL, lambda1, lambda2) form.
    kel <- cl / vc
    k21 <- alpha * beta / kel
    k12 <- alpha + beta - kel - k21

    d/dt(depot) <- -ka * depot
    alag(depot) <- tlag
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc

    # Effect-site concentration in units of steady-state Cp (Eq. A1.3).
    d/dt(effect) <- ke0 * (Cc - effect)
    Ce <- effect

    # Interpolating natural cubic spline (second derivative 0 at the boundary
    # knots 0 and ncskmax); m1, m2 are the second derivatives at the internal
    # knots from the 2 x 2 tridiagonal system. Linear beyond ncskmax.
    h0 <- ncsk1
    h1 <- ncsk2 - ncsk1
    h2 <- ncskmax - ncsk2
    r1 <- 6 * ((ncsy2 - ncsy1) / h1 - ncsy1 / h0)
    r2 <- 6 * ((ncsymax - ncsy2) / h2 - (ncsy2 - ncsy1) / h1)
    a11 <- 2 * (h0 + h1)
    a22 <- 2 * (h1 + h2)
    det <- a11 * a22 - h1 * h1
    m1 <- (r1 * a22 - h1 * r2) / det
    m2 <- (a11 * r2 - h1 * r1) / det
    fd <- m1 * Ce^3 / (6 * h0) + (ncsy1 / h0 - m1 * h0 / 6) * Ce
    if (Ce > ncsk1) {
      fd <- m1 * (ncsk2 - Ce)^3 / (6 * h1) + m2 * (Ce - ncsk1)^3 / (6 * h1) +
        (ncsy1 / h1 - m1 * h1 / 6) * (ncsk2 - Ce) + (ncsy2 / h1 - m2 * h1 / 6) * (Ce - ncsk1)
    }
    if (Ce > ncsk2) {
      fd <- m2 * (ncskmax - Ce)^3 / (6 * h2) +
        (ncsy2 / h2 - m2 * h2 / 6) * (ncskmax - Ce) + ncsymax / h2 * (Ce - ncsk2)
    }
    if (Ce > ncskmax) {
      fd <- ncsymax + ((ncsymax - ncsy2) / h2 + m2 * h2 / 6) * (Ce - ncskmax)
    }

    # Proportional-odds model, Eq. A1.0: logit P(PRL <= m) =
    # fp(m) - fd(Ce) - t^zeta * eta_Y. fp(m) = alpha0 + alpha1 * m; the paper
    # prints alpha0 - alpha1 * m (Eq. A1.1), which with alpha1 = 2.0 would make
    # P(PRL <= m) fall with m (see vignette Errata). The random effect enters
    # with a minus sign so that a positive eta_Y means greater sensitivity.
    pow_time <- exp(lpow_time)
    ft <- t^pow_time
    lp <- logite0 - fd - ft * etalogite0
    pcum0 <- expit(lp)
    pcum1 <- expit(lp + logitstep1)
    pcum2 <- expit(lp + 2 * logitstep1)
    pcum3 <- expit(lp + 3 * logitstep1)

    p0 <- pcum0
    p1 <- pcum1 - pcum0
    p2 <- pcum2 - pcum1
    p3 <- pcum3 - pcum2
    p4 <- 1 - pcum3
    # Expected PRL score given eta_Y (sum over m of P(PRL > m)).
    prl_mean <- 4 - pcum0 - pcum1 - pcum2 - pcum3

    # Remedication hazard, Eq. A2: logit h(t | PRL_t = m) =
    # sum_{j <= m} gamma1j + sum_{2 < s <= t} gamma2s + eta_T for t in 2..7 h,
    # and 0 outside. haz_remed_prl<m> is the hazard if the score at t is m.
    lhaz <- logithaz_base + etalogithaz_base
    if (t >= 3) lhaz <- lhaz + logithazstep_t3
    if (t >= 4) lhaz <- lhaz + logithazstep_t4
    if (t >= 5) lhaz <- lhaz + logithazstep_t5
    if (t >= 6) lhaz <- lhaz + logithazstep_t6
    if (t >= 7) lhaz <- lhaz + logithazstep_t7
    hazwin <- 0
    if (t >= 2 && t <= 7) hazwin <- 1
    haz_remed_prl0 <- hazwin * expit(lhaz)
    haz_remed_prl1 <- hazwin * expit(lhaz + logithazstep_prl1)
    haz_remed_prl2 <- hazwin * expit(lhaz + logithazstep_prl1 + logithazstep_prl2)
    haz_remed_prl3 <- hazwin * expit(lhaz + logithazstep_prl1 + logithazstep_prl2 + logithazstep_prl3)
    haz_remed_prl4 <- hazwin * expit(lhaz + logithazstep_prl1 + logithazstep_prl2 + logithazstep_prl3 + logithazstep_prl4)
    # Hazard averaged over the PRL distribution at t, given both random effects.
    haz_remed <- p0 * haz_remed_prl0 + p1 * haz_remed_prl1 + p2 * haz_remed_prl2 +
      p3 * haz_remed_prl3 + p4 * haz_remed_prl4

    # rxode2 ordinal endpoint: simulated category k is PRL score k - 1.
    score ~ c(p0, p1, p2, p3)
  })
}
