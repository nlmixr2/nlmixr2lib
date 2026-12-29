Koomen_2021_atrasentan_kidney <- function() {
  description <- "Parametric log-logistic time-to-event exposure-response model for the KIDNEY COMPOSITE OUTCOME (first of doubling of serum creatinine, end-stage kidney disease or renal death) in adults with type 2 diabetes and chronic kidney disease randomised to atrasentan 0.75 mg/day or placebo after a 6-week open-label atrasentan enrichment period (Koomen 2021, phase III SONAR trial, n = 3668). Hazard h(t) = gamma * lambda^gamma * t^(gamma - 1) / (1 + (lambda * t)^gamma) * exp(covariates) * (1 - AUC / (AUC + AUC50)) with t in days. The overall hazard carries uncentred effects of log baseline UACR, serum albumin, age, eGFR and White or Asian race; the shape gamma rises with the UACR reduction achieved during enrichment. No PK layer: the individual steady-state atrasentan AUC is a time-fixed data column (0 for placebo). Outputs `hazard` (events per day), `cumhaz`, `sur` (event-free probability) and `hr_drug` (hazard ratio for atrasentan vs placebo). Sister model: Koomen_2021_atrasentan_hf_edema."
  reference <- paste(
    "Koomen JV, Stevens J, Bakris G, Correa-Rotter R, Hou FF, Kitzman DW,",
    "Kohan DE, Makino H, McMurray JJV, Parving HH, Perkovic V, Tobe SW,",
    "de Zeeuw D, Heerspink HJL.",
    "Individual atrasentan exposure is associated with long-term kidney and",
    "heart failure outcomes in patients with type 2 diabetes and chronic",
    "kidney disease. Clin Pharmacol Ther. 2021;109(6):1631-1638.",
    "doi:10.1002/cpt.2143. PMCID PMC8246733.",
    "Structural equations from the Supplementary Materials NONMEM control",
    "stream 'Model code Kidney Composite Outcome'; estimates from Table 2.",
    sep = " "
  )
  vignette <- "Koomen_2021_atrasentan"
  units <- list(
    time = "day",
    dosing = "n/a (no drug-dosing events; the exposure driver is supplied as the AUC_ATRASENTAN data covariate, in ng*h/mL)",
    concentration = "probability (the model output `sur` is the kidney-event-free probability, not a drug concentration)"
  )

  paper_specific_parameters <- c("llam_haz")

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of the kidney composite outcome",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_ATRASENTAN = list(
      description = "Individual steady-state atrasentan plasma AUC over the 24 h dosing interval",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Required input, time-fixed per subject; 0 for placebo, which gives hr_drug = 1 (the control stream sets the drug effect to 0 for the placebo group). Derived in Koomen 2021 from a population PK model as the 0.75 mg daily dose divided by the individual clearance; patients on atrasentan without evaluable concentrations (78 of 1834) were given the geometric mean, 41.4 ng*h/mL. SONAR geometric mean 41.4 ng*h/mL, 2.5th-97.5th percentile 14.2-139.9 (Koomen 2021 Results).",
      source_name = "AUC"
    ),
    UACR = list(
      description = "Baseline urine albumin-to-creatinine ratio before the 6-week enrichment period",
      units = "mg/g",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as theta * log(UACR), uncentred. The control-stream column URUACRBC is the baseline from which the enrichment-period reduction is measured, so it is the PRE-enrichment value; a missing value was imputed with 821 mg/g, which is higher than the post-enrichment median of about 487 mg/g in Koomen 2021 Table 1. SONAR enrolled UACR 300-5000 mg/g.",
      source_name = "URUACRBC"
    ),
    RCFB6_UACR = list(
      description = "Relative change in UACR from baseline over the 6-week open-label atrasentan enrichment period (negative = reduction)",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "The control stream uses URUACPRC, the percent REDUCTION (positive for a decrease), so URUACPRC = -100 * RCFB6_UACR; reductions raise the log-logistic shape gamma and lower the hazard over the trial horizon. Floored at URUACPRC = -200% (RCFB6_UACR = 2) as in the control stream. Responders (72%) were defined by a reduction of at least 30% (RCFB6_UACR <= -0.30).",
      source_name = "URUACPRC"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as theta * ALB / 40 in the log hazard (missing imputed with 40 g/L in the control stream). Time-fixed at the double-blind baseline (control-stream column ALBBL2). Table 1 mean 39.1-39.2 g/L (SD 3.6).",
      source_name = "ALBBL2"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as theta * AGE / 65 in the log hazard (missing imputed with 65 years). Table 1 mean 64.4-64.6 years (SD 8.7-8.8).",
      source_name = "AGE"
    ),
    CRCL = list(
      description = "Baseline estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "eGFR, entering as theta * CRCL / 40 in the log hazard (missing imputed with 40). Time-fixed at the double-blind baseline (control-stream column EGFRBL2). SONAR enrolled eGFR 25-75 mL/min/1.73 m^2; Table 1 mean 43.1-43.5 (SD 13.7-13.9).",
      source_name = "EGFRBL2"
    ),
    RACE_WHITE = list(
      description = "White race indicator (1 = White, 0 = other)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Control stream 'Caucasian Race', RACE = 1; adds theta to the log hazard. The reference group (both race indicators 0) is Black or other race. 57.5% of SONAR patients (Table 1).",
      source_name = "RACE (RACE.EQ.1)"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (1 = Asian, 0 = other)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Control stream 'Asian Race', RACE = 2; adds theta to the log hazard. 32.7% of SONAR patients (Table 1).",
      source_name = "RACE (RACE.EQ.2)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 3668L,
    n_studies = 1L,
    age_range = "Mean 64.5 years (SD 8.7) (Koomen 2021 Table 1).",
    weight_range = "Mean 85.3 kg (SD 19.3) (Koomen 2021 Table 1).",
    sex_female_pct = 25.8,
    race_ethnicity = "White 57.5%, Asian 32.7%, Black 6.1%, other 3.7%; Hispanic or Latino 22.5% (Koomen 2021 Table 1).",
    disease_state = "Type 2 diabetes with chronic kidney disease: eGFR 25-75 mL/min/1.73 m^2 and UACR 300-5000 mg/g on a maximum tolerated dose of a renin-angiotensin system inhibitor; patients prone to fluid retention (BNP > 200 pg/mL, prior heart-failure admission, severe edema) were excluded.",
    dose_range = "Atrasentan 0.75 mg orally once daily (n = 1834) or placebo (n = 1834) after a 6-week open-label atrasentan 0.75 mg/day enrichment period.",
    regions = "Multinational (SONAR, NCT01858532).",
    notes = "Post hoc analysis of the double-blind period of SONAR, pooling UACR responders (>= 30% reduction during enrichment, 72%) and the randomised non-responders. Median follow-up 2.2 years; 152 (8.3%) kidney events on atrasentan vs 192 (10.5%) on placebo. Individual AUC from evaluable concentrations in 1756 of 1834 atrasentan patients. Fitted in NONMEM 7.3 with the Laplacian method."
  )

  ini({
    # Koomen 2021 Table 2, 'Composite kidney outcome' rows; the time unit is
    # days (control stream 'TRANSLATE(TIME/24)' on hourly data, Figure 2 axis).
    llam_haz <- log(380.51e-6); label("Rate parameter lambda of the log-logistic hazard (1/day)") # Table 2 Baseline hazard = 380.51 (RSE 32.38%); control stream BASE = THETA(1)/1000000
    lgamma <- log(2.14); label("Shape parameter gamma of the log-logistic hazard (unitless)") # Table 2 Shape parameter = 2.14 (RSE 4.43%)
    imax <- fixed(1); label("Maximum fractional reduction of the hazard by atrasentan (fraction)") # Supplementary control stream THETA(10) '1.0 FIX ;10. Emax'
    lauc50 <- log(128.49); label("Atrasentan AUC giving half the maximal hazard reduction (ng*h/mL)") # Table 2 AUC50 = 128.49 ng.h/mL (RSE 44.50%)
    cov_uacr_haz <- 1.14; label("Coefficient of log baseline UACR, UACR in mg/g, in the log hazard (unitless)") # Table 2 log UACR = 1.14 (RSE 6.10%)
    cov_alb_haz <- -2.40; label("Coefficient of serum albumin / 40 g/L in the log hazard (unitless)") # Table 2 Serum albumin = -2.40 (RSE 24.19%)
    cov_age_haz <- -2.35; label("Coefficient of age / 65 years in the log hazard (unitless)") # Table 2 Age = -2.35 (RSE 16.52%)
    cov_crcl_haz <- -2.28; label("Coefficient of eGFR / 40 mL/min/1.73 m^2 in the log hazard (unitless)") # Table 2 eGFR = -2.28 (RSE 10.71%)
    cov_race_white_haz <- -0.75; label("Additive effect of White race on the log hazard (unitless)") # Table 2 Whites = -0.75 (RSE 22.90%)
    cov_race_asian_haz <- -0.40; label("Additive effect of Asian race on the log hazard (unitless)") # Table 2 Asians = -0.40 (RSE 44.10%)
    cov_uacr_red_gamma <- 0.48; label("Exponential effect of the enrichment-period UACR reduction (fraction) on the shape gamma (unitless)") # Table 2 UACR reduction % on shape = 0.48 (RSE 24.22%)
    # The control stream carries ETA(1) on the baseline hazard with
    # '$OMEGA 0.0 FIX', so there is no between-subject variability and no
    # residual error: the likelihood is the survival / hazard density.
  })

  model({
    lam_haz <- exp(llam_haz)
    auc50 <- exp(lauc50)

    # Control stream COVRED = (URUACPRC/100)*THETA(7), with URUACPRC the
    # percent reduction floored at -200%.
    uacr_red <- -RCFB6_UACR
    if (uacr_red < -2) {
      uacr_red <- -2
    }
    gamma <- exp(lgamma) * exp(cov_uacr_red_gamma * uacr_red)

    # Control stream $PK: uncentred covariate terms summed in the exponent.
    lcov <- cov_uacr_haz * log(UACR) + cov_alb_haz * ALB / 40 + cov_age_haz * AGE / 65 +
      cov_crcl_haz * CRCL / 40 + cov_race_white_haz * RACE_WHITE + cov_race_asian_haz * RACE_ASIAN

    # Control stream DRUG = AUC*THETA(10)/(AUC+THETA(11)); 0 for placebo.
    hr_drug <- 1 - imax * AUC_ATRASENTAN / (AUC_ATRASENTAN + auc50)

    # Control stream $DES: log-logistic hazard, zero at t <= 0.
    if (t > 0) {
      hazard <- gamma * lam_haz^gamma * t^(gamma - 1) / (1 + (lam_haz * t)^gamma) * exp(lcov) * hr_drug
    } else {
      hazard <- 0
    }

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)
  })
}
