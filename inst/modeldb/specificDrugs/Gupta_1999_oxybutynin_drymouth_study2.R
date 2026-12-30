Gupta_1999_oxybutynin_drymouth_study2 <- function() {
  description <- paste(
    "Proportional-odds mixed-effects dose-response model for dry mouth",
    "severity (4-point ordinal score: 1 none, 2 mild, 3 moderate, 4 severe)",
    "in adults with urge or mixed urinary incontinence individually titrated",
    "on once-daily controlled-release oxybutynin (XL, 5-30 mg/day) or",
    "immediate-release (IR) oxybutynin (5-20 mg/day) (Gupta 1999 study 2,",
    "Table IV / Appendix C model 25). The cumulative logits share the",
    "thresholds and one additive random effect across formulations, with",
    "separate linear daily-dose slopes for XL and IR. No time effect."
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
        "Use case (b) of the DOSE register entry. 0 at baseline; then the",
        "titrated daily dose in force at each dose-change visit and in the",
        "maintenance week, in 5 mg/day steps up to 30 mg/day for XL and",
        "20 mg/day for IR (study 2)."
      ),
      source_name = "Dose"
    ),
    FORM_OXYBUTYNIN_IR = list(
      description = "Randomised to immediate-release oxybutynin (1) rather than oxybutynin XL (0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oxybutynin XL)",
      notes = paste(
        "Selects the IR dose slope nu2 = -0.357 in place of the XL slope",
        "nu1 = -0.223 (Table IV). Time-fixed per subject."
      ),
      source_name = "treatment group (i = 1 XL, 2 IR)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 105L,
    n_studies = 1L,
    age_range = "34-76 years (mean 59.2 XL, 59.6 IR)",
    weight_range = "not reported",
    sex_female_pct = 92.4,
    race_ethnicity = c(White = 82.9, Black = 8.6, Asian = 1.0, Hispanic = 6.7, Other = 1.0),
    disease_state = "Urge urinary incontinence or mixed incontinence with a clinically significant urge component, known to respond to anticholinergic treatment (at least 6 urge urinary incontinence episodes per week off medication)",
    dose_range = "Oxybutynin XL 5-30 mg/day once daily or IR oxybutynin 5-20 mg/day (5 mg once to four times daily), titrated in 5 mg/day steps every 4-7 days",
    regions = "United States (13 centres)",
    notes = paste(
      "Study 2 of Gupta 1999 (Table I): multicentre, randomised,",
      "double-blind, active-controlled parallel-group individual",
      "dose-titration trial; XL n = 53, IR n = 52 (97 women, 8 men).",
      "Dry mouth was rated at baseline, at each dose-change visit and in",
      "the maintenance week; patients could step down one dose level for",
      "intolerable side effects."
    )
  )

  paper_specific_compartments <- c("dry_mouth")

  ini({
    # Gupta 1999 Eq. 6-10: logit P(Y <= m) = sum_{L=1..m} mu_L + nu_i * Dose + eta,
    # the library's cumulative logit P(Y <= m) orientation, so no sign flip.
    logite0 <- 3.08
    label("Cumulative logit of P(dry mouth score <= 1, none) at dose 0; mu11 (unitless)") # Table IV 'mu11 (intercept, m = 1)' = 3.08 (SE 0.52); Appendix C model 25 mu1 = 3.08
    logitstep1 <- 4.1
    label("Increment from logit P(score <= 1) to logit P(score <= 2); mu21 (unitless)") # Table IV 'mu21 (intercept, m = 2)' = 4.1 (SE 0.39); Appendix C model 25 mu2 = 4.1
    logitstep2 <- 4.57
    label("Increment from logit P(score <= 2) to logit P(score <= 3); mu31 (unitless)") # Table IV 'mu31 (intercept, m = 3)' = 4.57 (SE 0.80); Appendix C model 25 mu3 = 4.57
    cov_dose_dry_mouth <- -0.223
    label("Linear effect of the daily oxybutynin XL dose on the cumulative logits; nu1 (1/(mg/day))") # Table IV 'nu1 (dose effect - XL)' = -0.223 (SE 0.036)
    cov_form_oxybutynin_ir_dose_dry_mouth <- -0.134
    label("Additional dose slope for IR oxybutynin; nu2 - nu1 (1/(mg/day))") # Table IV 'nu2 (dose effect - IR)' = -0.357 (SE 0.058); -0.357 - (-0.223) = -0.134

    etalogite0 ~ 7.98 # Table IV 'eta (intersubject variability)' = 7.98 (SE 2.17); Appendix C model 25 '7.98 (2.17)'
  })

  model({
    # Eq. 7-10 with fp dropped (kappa not significant, model 20 vs 21).
    slope <- cov_dose_dry_mouth + cov_form_oxybutynin_ir_dose_dry_mouth * FORM_OXYBUTYNIN_IR
    lp <- logite0 + slope * DOSE + etalogite0

    pcum1 <- expit(lp)
    pcum2 <- expit(lp + logitstep1)
    pcum3 <- expit(lp + logitstep1 + logitstep2)
    p1 <- pcum1
    p2 <- pcum2 - pcum1
    p3 <- pcum3 - pcum2

    # rxode2 ordinal endpoint: categories 1-4 carry p1, p2, p3 and
    # 1 - (p1 + p2 + p3), matching the paper's score coding 1-4.
    dry_mouth ~ c(p1, p2, p3)
  })
}
