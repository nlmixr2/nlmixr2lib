Gupta_1999_oxybutynin_drymouth_study1 <- function() {
  description <- paste(
    "Proportional-odds mixed-effects dose-response model for dry mouth",
    "severity (4-point ordinal score: 1 none, 2 mild, 3 moderate, 4 severe)",
    "in women with urge urinary incontinence given once-daily",
    "controlled-release oxybutynin (XL), immediate-release (IR) oxybutynin",
    "or placebo in a forced 5-10-15 mg/day dose-escalation trial (Gupta",
    "1999 study 1, Table III / Appendix B model 15). The cumulative logits",
    "share one linear daily-dose slope for XL and IR and one additive random",
    "effect; the third threshold is separately estimated for the placebo",
    "arm, which reported no severe dry mouth. No time (placebo) effect."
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
    concentration = "dry_mouth (ordinal endpoint; simulated category k is dry mouth score k, 1 = none to 4 = severe)"
  )

  covariateData <- list(
    DOSE = list(
      description = "Current total daily oxybutynin chloride dose at the assessment (time-varying)",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Use case (b) of the DOSE register entry. 0 at baseline and",
        "throughout the placebo arm; 5, 10 and 15 mg/day for two weeks each",
        "in the active arms (study 1 forced escalation). XL and IR share",
        "the dose slope (Table III 'nu1 ... All')."
      ),
      source_name = "Dose"
    ),
    PLACEBO = list(
      description = "Randomised to placebo (1) rather than oxybutynin XL or IR (0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oxybutynin XL or IR arm)",
      notes = paste(
        "Selects the placebo-arm third threshold mu31 = 12.90 in place of the",
        "active-arm mu32 = 2.16 (Table III). Time-fixed per subject."
      ),
      source_name = "treatment group (i = 3 placebo)"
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
    disease_state = "Urge urinary incontinence (10-60 urge urinary incontinence episodes per week at screening)",
    dose_range = "Oxybutynin XL once daily or IR oxybutynin three times daily, 5, 10 then 15 mg/day for 2 weeks each after a 1-week single-blind placebo run-in; placebo arm",
    regions = "United States (nine centres)",
    notes = paste(
      "Study 1 of Gupta 1999 (Table I): XL n = 34, IR n = 32, placebo",
      "n = 16. Dry mouth severity was self-rated on a questionnaire at",
      "baseline and weekly through the 6 treatment weeks."
    )
  )

  paper_specific_compartments <- c("dry_mouth")

  ini({
    # Gupta 1999 Eq. 6-10: logit P(Y <= m) = sum_{L=1..m} mu_L + nu * Dose + eta,
    # the library's cumulative logit P(Y <= m) orientation, so no sign flip.
    logite0 <- 1.90
    label("Cumulative logit of P(dry mouth score <= 1, none) at dose 0; mu11 (unitless)") # Table III 'mu11 (intercept, m = 1)' = 1.90 (SE 0.27); Appendix B model 15 mu1 = 1.9
    logitstep1 <- 3.29
    label("Increment from logit P(score <= 1) to logit P(score <= 2); mu21 (unitless)") # Table III 'mu21 (intercept, m = 2)' = 3.29 (SE 0.27); Appendix B model 15 mu2 = 3.3
    logitstep2 <- 2.16
    label("Increment from logit P(score <= 2) to logit P(score <= 3), XL and IR arms; mu32 (unitless)") # Table III 'mu32 (intercept, m = 3)' = 2.16 (SE 0.32), 'XL and IR'
    cov_placebo_logitstep2 <- 10.74
    label("Additive shift of the third threshold increment in the placebo arm; mu31 - mu32 (unitless)") # Table III 'mu31 (intercept, m = 3)' = 12.90 (SE 1.04), 'Placebo'; 12.90 - 2.16 = 10.74
    cov_dose_dry_mouth <- -0.30
    label("Linear effect of the daily oxybutynin dose on the cumulative logits, XL and IR; nu1 (1/(mg/day))") # Table III 'nu1 (dose effect)' = -0.30 (SE 0.023), 'All'

    etalogite0 ~ 4.57 # Table III 'eta (intersubject variability)' = 4.57 (SE 1.06); Appendix B model 15 '4.57 (1.06)'
  })

  model({
    # Eq. 7-10 with fp dropped (kappa not significant, model 10 vs 11).
    lp <- logite0 + cov_dose_dry_mouth * DOSE + etalogite0
    step2 <- logitstep2 + cov_placebo_logitstep2 * PLACEBO

    pcum1 <- expit(lp)
    pcum2 <- expit(lp + logitstep1)
    pcum3 <- expit(lp + logitstep1 + step2)
    p1 <- pcum1
    p2 <- pcum2 - pcum1
    p3 <- pcum3 - pcum2

    # rxode2 ordinal endpoint: categories 1-4 carry p1, p2, p3 and
    # 1 - (p1 + p2 + p3), matching the paper's score coding 1-4.
    dry_mouth ~ c(p1, p2, p3)
  })
}
