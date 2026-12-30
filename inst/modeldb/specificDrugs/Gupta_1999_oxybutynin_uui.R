Gupta_1999_oxybutynin_uui <- function() {
  description <- paste(
    "Poisson mixed-effects dose-response model for the weekly number of urge",
    "urinary incontinence (U-UI) episodes in women with urge urinary",
    "incontinence given once-daily controlled-release oxybutynin (XL),",
    "immediate-release (IR) oxybutynin or placebo in a forced",
    "5-10-15 mg/day dose-escalation trial (Gupta 1999 study 1, final model",
    "A). The log weekly mean is a baseline with additive IIV, a separate",
    "baseline for the IR arm, a linear daily-dose effect with additive IIV",
    "shared by both formulations, and a placebo time course that declines",
    "exponentially to a plateau at a fraction A of baseline."
  )
  reference <- paste(
    "Gupta SK, Sathyan G, Lindemulder EA, Ho PL, Sheiner LB, Aarons L.",
    "Quantitative characterization of therapeutic index: application of",
    "mixed-effects modeling to evaluate oxybutynin dose-efficacy and dose-side",
    "effect relationships. Clin Pharmacol Ther. 1999;65(6):672-684.",
    "doi:10.1016/S0009-9236(99)90089-9"
  )
  vignette <- "Gupta_1999_oxybutynin"
  units <- list(
    time = "day",
    dosing = "mg/day (daily oral oxybutynin chloride dose; enters as the DOSE covariate, no dose events)",
    concentration = "count (the model output is the weekly number of U-UI episodes, not a drug concentration)"
  )

  covariateData <- list(
    DOSE = list(
      description = "Current total daily oxybutynin chloride dose of the record's week (time-varying)",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Use case (b) of the DOSE register entry: the dose in force during",
        "the week whose diary the record summarises. 0 during the",
        "single-blind placebo run-in week and throughout the placebo arm;",
        "5, 10 and 15 mg/day for two weeks each in the active arms (study 1",
        "forced escalation). The same daily dose was given once daily as",
        "oxybutynin XL or split three times daily as IR oxybutynin."
      ),
      source_name = "Dose"
    ),
    FORM_OXYBUTYNIN_IR = list(
      description = "Randomised to immediate-release oxybutynin (1) rather than oxybutynin XL or placebo (0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oxybutynin XL or placebo arm)",
      notes = paste(
        "Selects the IR-arm baseline alpha2 = 3.46 in place of the shared",
        "XL and placebo baseline alpha1 = 2.91 (Table II model A). The",
        "baseline difference reflects the higher weekly episode count of",
        "patients randomised to IR, not a formulation effect (Results).",
        "Time-fixed per subject."
      ),
      source_name = "treatment group (i = 1 XL, 2 IR, 3 placebo)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 82L,
    n_studies = 1L,
    age_range = "41-85 years (mean 56.8-59.6 by arm)",
    weight_range = "not reported",
    sex_female_pct = 100,
    race_ethnicity = c(White = 89.0, Black = 6.1, Hispanic = 2.4, Other = 2.4),
    disease_state = "Urge urinary incontinence (10-60 U-UI episodes per week at screening and at least 7 during the placebo run-in week, cystometrogram-demonstrated detrusor contraction and/or severe urge to void)",
    dose_range = "Oxybutynin XL once daily or IR oxybutynin three times daily, 5, 10 then 15 mg/day for 2 weeks each after a 1-week single-blind placebo run-in; placebo arm",
    regions = "United States (nine centres)",
    notes = paste(
      "Study 1 of Gupta 1999 (Table I): multicentre, randomised,",
      "double-blind, placebo- and active-controlled parallel-group",
      "forced-escalation trial; XL n = 34, IR n = 32, placebo n = 16. Weekly",
      "U-UI counts from 7-day urinary diaries at the baseline (run-in) week",
      "and each of the 6 treatment weeks. Race percentages are pooled over",
      "the three arms of Table I (73 White, 5 Black, 2 Hispanic, 2 Other)."
    )
  )

  paper_specific_compartments <- c("uui_count")

  ini({
    # Gupta 1999 Eq. 2-5 / Appendix A model 6 (final model A, Table II).
    lrbase <- 2.91
    label("Weekly U-UI episode count at time 0 (log-scale), oxybutynin XL and placebo arms; alpha1 (count/week)") # Table II model A 'alpha1' = 2.91 (SE 0.07); Appendix A model 6 'OROS & Placebo' = 2.91
    cov_form_oxybutynin_ir_lrbase <- 0.55
    label("Additive shift of the log baseline in the IR oxybutynin arm; alpha2 - alpha1 (unitless)") # Table II model A 'alpha2' = 3.46 (SE 0.10) for IR; 3.46 - 2.91 = 0.55
    slope_drug <- -0.144
    label("Linear effect of the daily oxybutynin dose on the log weekly U-UI count, XL and IR; gamma1 (1/(mg/day))") # Table II model A 'gamma1' = -0.144 (SE 0.012); Appendix A model 6 'OROS & IR' = -0.144
    lkplacebo <- fixed(log(0.094))
    label("Placebo time-course rate constant; beta1 (1/day)") # Table II model A 'beta1' = -0.094, Fixed (footnote: fixed from the placebo-only fit, Appendix A model 1); sign: see model() comment
    logitfplacebo <- fixed(5.7e-5)
    label("Logit of the asymptotic placebo retention fraction A; phi1 (unitless)") # Table II model A 'phi1' = 5.7e-5, Fixed; Appendix A model 1 phi = 5.7e-5 with A = 0.5

    etalrbase ~ 0.390 # Appendix A model 6 'Inter-sub. Variability (eta)' alpha = 0.390; Table II sqrt = 0.63
    etaslope_drug ~ 0.01 # Appendix A model 6 'Inter-sub. Variability (eta)' gamma = 0.01; Table II sqrt = 0.100
  })

  model({
    # Eq. 3: Int = alpha_i + eta1, with alpha2 for the IR arm.
    intercept <- lrbase + cov_form_oxybutynin_ir_lrbase * FORM_OXYBUTYNIN_IR + etalrbase

    # Eq. 4 prints fd = -(gamma + eta2) * Dose, but the printed gamma is
    # negative (-0.144) and episodes fall with dose (Figures 2 and 3), so
    # the estimate is the coefficient on +Dose; eta2 is additive (Methods).
    fd <- (slope_drug + etaslope_drug) * DOSE

    # Eq. 5: fp = log((1 - A) * exp(-beta * Time) + A), A = expit(phi).
    # beta prints as -0.094 but the placebo arm declines with time
    # (Figures 1 and 2), so the decay rate is +0.094 per day. t is days
    # from the start of the single-blind placebo run-in, so the baseline
    # diary week is t = 7 (Figure 2 'Visit Day').
    kplacebo <- exp(lkplacebo)
    fplacebo <- expit(logitfplacebo)
    fp <- log((1 - fplacebo) * exp(-kplacebo * t) + fplacebo)

    # Eq. 2 and Eq. 1: log(lambda) = Int + fd + fp; Y ~ Poisson(lambda).
    lambda <- exp(intercept + fd + fp)
    uui_count <- lambda
    uui_count ~ pois(lambda)
  })
}
