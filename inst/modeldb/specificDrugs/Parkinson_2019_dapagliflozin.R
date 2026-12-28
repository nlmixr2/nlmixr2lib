Parkinson_2019_dapagliflozin <- function() {
  description <- paste(
    "Longitudinal exposure-response (PD-only) mixed-effects model for repeated",
    "measures with an Emax component describing HbA1c over 24 weeks in adults",
    "with type 1 diabetes mellitus treated with once-daily dapagliflozin 5 mg,",
    "10 mg or placebo as an adjunct to adjustable insulin (DEPICT-1 and",
    "DEPICT-2 phase 3 trials, N = 1591). Steady-state dapagliflozin AUC",
    "(AUC_DAPA, supplied as a covariate from an upstream population PK",
    "analysis) drives visit-specific Emax drug effects at weeks 4, 8, 12, 18",
    "and 24 (reparameterized via E10 at median 10-mg AUC = 593 ng*h/mL) with a",
    "shared EAUC50 (exp(3.44) = 31.19 ng*h/mL), study-specific placebo effects",
    "per visit, a power covariate effect of baseline HbA1c on Emax (reference",
    "8.40%, exponent 1.53), log-normal IIV on baseline HbA1c and Emax, and",
    "additive residual error. No ODEs and no dosing events; model time is in",
    "weeks."
  )
  reference <- paste(
    "Parkinson J, Tang W, Astrand M, Melin J, Ekholm E, Hamren B,",
    "Boulton DW. Model-based characterization of the relationship between",
    "dapagliflozin systemic exposure and HbA1c response in patients with type",
    "1 diabetes mellitus. Diabetes Obes Metab. 2019;21(6):1381-1387.",
    "doi:10.1111/dom.13664."
  )
  vignette <- "Parkinson_2019_dapagliflozin"
  paper_specific_parameters <- c(
    "e10_wk12",
    "e10_wk18",
    "e10_wk24",
    "e10_wk4",
    "e10_wk8",
    "placebo_wk12_depict1",
    "placebo_wk12_depict2",
    "placebo_wk18_depict1",
    "placebo_wk18_depict2",
    "placebo_wk24_depict1",
    "placebo_wk24_depict2",
    "placebo_wk4_depict1",
    "placebo_wk4_depict2",
    "placebo_wk8_depict1",
    "placebo_wk8_depict2"
  )
  units <- list(
    time = "week",
    dosing = "n/a (no drug dosing events; dapagliflozin exposure enters through the per-subject AUC_DAPA covariate)",
    concentration = "% (HbA1c, NGSP)",
    AUC_DAPA = "ng*h/mL"
  )

  # Emax is derived algebraically at each visit from the visit-specific E10
  # parameter and auc50 (Supplement NONMEM code: TEMAX = E10*(593+EAUC50)/593;
  # TVEMAX = TEMAX * EXP(ETA(2))), so etaemax has no single 1-to-1 fixed-effect
  # parameter in ini().
  paper_specific_etas <- c("etaemax")

  covariateData <- list(
    AUC_DAPA = list(
      description = "Individual steady-state 24 h dapagliflozin plasma AUC (per-subject, time-fixed)",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Derived in the source from an upstream two-compartment population PK",
        "analysis of dapagliflozin in T1DM (Melin et al. 2018, PAGE Abstr 8427;",
        "summarized in Supporting Information 'Population pharmacokinetic",
        "model', typical CL/F = 20.5 L/h) and passed as a constant input to the",
        "exposure-response model (Methods 'Data'). Set AUC_DAPA = 0 for placebo.",
        "Table 2 mean (95% CI) steady-state AUC: DEPICT-1 5 mg = 293.0",
        "(279.3-306.6), 10 mg = 593.7 (559.8-627.6); DEPICT-2 5 mg = 297.4",
        "(280.7-314.0), 10 mg = 590.2 (561.5-618.9) ng*h/mL. Median 10-mg AUC",
        "used to reparameterize Emax via E10 is 593 ng*h/mL (Table S4 footnote)."
      ),
      source_name = "AUC"
    ),
    HBA1C = list(
      description = "Observed baseline HbA1c (per-subject, time-fixed)",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters Emax as a power covariate (HBA1C / 8.40)^cov_hba1c_emax",
        "(Supplement NONMEM code 'Covariate effect of HbA1c baseline' and",
        "Table S4 footnote; reference 8.40% is the pooled cohort median).",
        "Distinct from the modelled Hba1c observation, whose baseline intercept",
        "is the estimated rbase (8.46%). Units: NGSP. Table 1 combined median",
        "8.4% (range 7.5-10.9%)."
      ),
      source_name = "BHBA1C"
    ),
    STUDY_DEPICT2 = list(
      description = "Study indicator: 1 = DEPICT-2 (NCT02460978, study 230), 0 = DEPICT-1 (NCT02268214, study 229)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (DEPICT-1 / NCT02268214 / study 229)",
      notes = paste(
        "Selects the study-specific longitudinal placebo HbA1c trajectory at",
        "weeks 4, 8, 12, 18 and 24 (Methods 'Model development' and Table S4;",
        "study 229 = DEPICT-1 and study 230 = DEPICT-2 confirmed against",
        "Supporting Figure S2 panels A and B)."
      ),
      source_name = "study 229 / study 230"
    )
  )

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Estimated glomerular filtration rate (eGFR)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Screened on Emax and EAUC50 via stepwise covariate modelling (Methods 'Covariate analysis'); not retained in the final model. Table 1 combined median 89.6 (range 26.1-178.8; printed as mL/min/m^2)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened on Emax and EAUC50 via stepwise covariate modelling (Methods 'Covariate analysis'); not retained. Table 1 combined median 43 (range 18-75) years."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened on Emax and EAUC50 via stepwise covariate modelling (Methods 'Covariate analysis'); not retained. Table 1 combined 54.1% female."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened on Emax and EAUC50 via stepwise covariate modelling (Methods 'Covariate analysis'); not retained. Table 1 combined median 79.1 (range 44.6-184.8) kg."
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (Asian vs non-Asian)",
      units = "(binary)",
      type = "binary",
      notes = "Screened on Emax and EAUC50 via stepwise covariate modelling (Methods 'Covariate analysis'); not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1591L,
    n_studies = 2L,
    n_observations = 8992L,
    studies = paste(
      "DEPICT-1 (NCT02268214, study 229; n = 778, 4372 samples: placebo n = 260,",
      "5 mg n = 259, 10 mg n = 259) and DEPICT-2 (NCT02460978, study 230;",
      "n = 813, 4620 samples: placebo n = 272, 5 mg n = 271, 10 mg n = 270);",
      "Table S1 and Table S2."
    ),
    age_range = "18-75 years",
    age_median = "43 years",
    weight_range = "44.6-184.8 kg",
    weight_median = "79.1 kg",
    bmi_range = "18.2-65.8 kg/m^2 (median 27.3 kg/m^2)",
    sex_female_pct = 54.1,
    renal_function = "eGFR median 89.6 (range 26.1-178.8; printed as mL/min/m^2 in Table 1)",
    disease_state = paste(
      "Adults with type 1 diabetes mellitus on adjustable insulin therapy",
      "(64.7% multiple daily injections, 35.3% continuous subcutaneous insulin",
      "infusion by insulin pump). Baseline HbA1c median 8.4% (range 7.5-10.9%);",
      "baseline FPG median 9.81 mmol/L (range 1.33-30.87 mmol/L); Table 1."
    ),
    dose_range = "Placebo, dapagliflozin 5 mg, or dapagliflozin 10 mg orally once daily over 24 weeks (short-term double-blind periods of DEPICT-1 and DEPICT-2).",
    notes = paste(
      "Baseline demographics are in Table 1; per-arm subject and sample counts",
      "in Table S2. Most patients were White (exact percentages not printed in",
      "Parkinson 2019). Additional covariates screened and excluded in SCM:",
      "reduction in total insulin dose at week 24 relative to baseline and",
      "insulin administration method (MDI vs pump). Baseline CGM average daily",
      "glucose was explored but excluded from SCM due to correlation with",
      "baseline CGM and missingness (11% at week 12, 17.5% at week 24)."
    )
  )

  ini({
    # ---- Baseline HbA1c (Table S4) -----------------------------------------
    lrbase <- log(8.46); label("Typical baseline HbA1c (%)")  # Table S4, row 'Baseline HbA1c' = 8.46 (RSE 0.196%)

    # ---- Visit-specific dapagliflozin effect at median 10-mg AUC (593 ng*h/mL) ----
    # Estimated on the natural scale (% HbA1c) at each scheduled visit; Emax at
    # visit k is derived as TEMAX = E10 * (593 + EAUC50) / 593 (Table S4 and
    # Supplement NONMEM code).
    e10_wk4  <- 0.298; label("HbA1c drug effect at median 10-mg AUC (593 ng*h/mL), week 4 (%)")   # Table S4, row 'E10, week 4' = 0.298 (RSE 16.5%)
    e10_wk8  <- 0.473; label("HbA1c drug effect at median 10-mg AUC (593 ng*h/mL), week 8 (%)")   # Table S4, row 'E10, week 8' = 0.473 (RSE 7.88%)
    e10_wk12 <- 0.483; label("HbA1c drug effect at median 10-mg AUC (593 ng*h/mL), week 12 (%)")  # Table S4, row 'E10, week 12' = 0.483 (RSE 7.38%)
    e10_wk18 <- 0.465; label("HbA1c drug effect at median 10-mg AUC (593 ng*h/mL), week 18 (%)")  # Table S4, row 'E10, week 18' = 0.465 (RSE 6.14%)
    e10_wk24 <- 0.45;  label("HbA1c drug effect at median 10-mg AUC (593 ng*h/mL), week 24 (%)")  # Table S4, row 'E10, week 24' = 0.45 (RSE 5.98%)

    # ---- Study- and visit-specific placebo effects (Table S4) --------------
    # Study 229 = DEPICT-1 (NCT02268214); Study 230 = DEPICT-2 (NCT02460978),
    # confirmed against Supporting Figure S2 panels A and B.
    placebo_wk4_depict1  <- -0.183; label("Placebo change in HbA1c from baseline in DEPICT-1 (study 229), week 4 (%)")   # Table S4, row 'Placebo, week 4 (study 229)' = -0.183 (RSE 17.9%)
    placebo_wk8_depict1  <- -0.087; label("Placebo change in HbA1c from baseline in DEPICT-1 (study 229), week 8 (%)")   # Table S4, row 'Placebo, week 8 (study 229)' = -0.087 (RSE 33.2%)
    placebo_wk12_depict1 <- -0.09;  label("Placebo change in HbA1c from baseline in DEPICT-1 (study 229), week 12 (%)")  # Table S4, row 'Placebo, week 12 (study 229)' = -0.09 (RSE 30.6%)
    placebo_wk18_depict1 <-  0.032; label("Placebo change in HbA1c from baseline in DEPICT-1 (study 229), week 18 (%)")  # Table S4, row 'Placebo, week 18 (study 229)' = 0.032 (RSE 80.7%)
    placebo_wk24_depict1 <-  0.004; label("Placebo change in HbA1c from baseline in DEPICT-1 (study 229), week 24 (%)")  # Table S4, row 'Placebo, week 24 (study 229)' = 0.004 (RSE 307%)

    placebo_wk4_depict2  <- -0.168; label("Placebo change in HbA1c from baseline in DEPICT-2 (study 230), week 4 (%)")   # Table S4, row 'Placebo, week 4 (study 230)' = -0.168 (RSE 20.6%)
    placebo_wk8_depict2  <- -0.055; label("Placebo change in HbA1c from baseline in DEPICT-2 (study 230), week 8 (%)")   # Table S4, row 'Placebo, week 8 (study 230)' = -0.055 (RSE 49.7%)
    placebo_wk12_depict2 <- -0.026; label("Placebo change in HbA1c from baseline in DEPICT-2 (study 230), week 12 (%)")  # Table S4, row 'Placebo, week 12 (study 230)' = -0.026 (RSE 102%)
    placebo_wk18_depict2 <-  0.101; label("Placebo change in HbA1c from baseline in DEPICT-2 (study 230), week 18 (%)")  # Table S4, row 'Placebo, week 18 (study 230)' = 0.101 (RSE 27%)
    placebo_wk24_depict2 <-  0.049; label("Placebo change in HbA1c from baseline in DEPICT-2 (study 230), week 24 (%)")  # Table S4, row 'Placebo, week 24 (study 230)' = 0.049 (RSE 58.9%)

    # ---- Half-maximal exposure and baseline HbA1c covariate effect ---------
    # Table S4 reports Log EAUC50 = 3.44 (RSE 23.6%) on the natural-log scale
    # (exp(3.44) = 31.19 ng*h/mL; main text prints back-transformed 31.13
    # ng/mL*h, 95% CI 6.35-152.68, matching 3.438 before 3-sig-fig rounding).
    lauc50       <- 3.44; label("Dapagliflozin steady-state AUC at half-maximal HbA1c effect, EAUC50 (ng*h/mL)")  # Table S4, row 'Log EAUC50' = 3.44 (RSE 23.6%); main text 31.13 ng/mL*h
    cov_hba1c_emax <- 1.53; label("Power exponent of baseline HbA1c (HBA1C / 8.40) on Emax (unitless)")             # Table S4, row 'Baseline HbA1c~Emax' = 1.53 (RSE 27.4%)

    # ---- Inter-individual variability (Table S4) ---------------------------
    # Supplement 'Variability' explicitly defines %CV = 100 * sqrt(omega^2),
    # so omega^2 = (CV / 100)^2 for both log-normal random effects.
    etalrbase ~ 0.00582169  # Table S4, row 'IIV baseline HbA1c (CV%)' = 7.63% (RSE 2.07%); omega^2 = 0.0763^2
    etaemax   ~ 0.346921    # Table S4, row 'IIV Emax (CV%)' = 58.9% (RSE 6.56%); omega^2 = 0.589^2

    # ---- Residual error (Table S4) -----------------------------------------
    # Main text Methods ('Model development') and Table S4 specify an additive
    # error model with SD = 0.378% HbA1c (confirmed against VPC spread in
    # Supporting Figures S4 and S5). A single sentence in the Supplement prose
    # mistakenly says 'proportional'; Table S4 and the main text govern.
    addSd <- 0.378; label("Additive residual error SD on HbA1c (%)")  # Table S4, row 'Error (additive)' = 0.378 (RSE 2.48%)
  })

  model({
    # Discrete visit windows centred on the scheduled protocol visits
    # (baseline week 0, weeks 4, 8, 12, 18 and 24; model time is in weeks).
    # At baseline (time < 2), all visit flags are 0 so placebo_eff = 0 and
    # drug_eff = 0, leaving Hba1c = rbase.
    w4  <- 1 * (time >= 2)  * (time < 6)
    w8  <- 1 * (time >= 6)  * (time < 10)
    w12 <- 1 * (time >= 10) * (time < 15)
    w18 <- 1 * (time >= 15) * (time < 21)
    w24 <- 1 * (time >= 21)

    # Visit-specific E10 (drug effect at median 10-mg AUC = 593 ng*h/mL)
    e10 <- w4 * e10_wk4 + w8 * e10_wk8 + w12 * e10_wk12 +
      w18 * e10_wk18 + w24 * e10_wk24

    # Study- and visit-specific placebo change from baseline
    pl_depict1 <- w4 * placebo_wk4_depict1 + w8 * placebo_wk8_depict1 +
      w12 * placebo_wk12_depict1 + w18 * placebo_wk18_depict1 +
      w24 * placebo_wk24_depict1
    pl_depict2 <- w4 * placebo_wk4_depict2 + w8 * placebo_wk8_depict2 +
      w12 * placebo_wk12_depict2 + w18 * placebo_wk18_depict2 +
      w24 * placebo_wk24_depict2
    placebo_eff <- (1 - STUDY_DEPICT2) * pl_depict1 + STUDY_DEPICT2 * pl_depict2

    # Individual baseline HbA1c (log-normal BSV)
    rbase <- exp(lrbase + etalrbase)

    # Exposure-response Emax model (Supplement NONMEM equations):
    #   TEMAX      = E10 * (593 + EAUC50) / 593
    #   TVEMAX     = TEMAX * EXP(ETA(2))
    #   EMAXBHBA1C = (BHBA1C / 8.40)^THETA(18)
    #   EMAX       = EMAXBHBA1C * TVEMAX
    #   TRTEFF     = AUC * EMAX / (AUC + EAUC50)
    auc50 <- exp(lauc50)
    temax <- e10 * (593 + auc50) / 593
    emax <- temax * exp(etaemax) * (HBA1C / 8.40)^cov_hba1c_emax
    drug_eff <- emax * AUC_DAPA / (auc50 + AUC_DAPA)

    # Longitudinal HbA1c (%) with additive residual error
    Hba1c <- rbase + placebo_eff - drug_eff
    Hba1c ~ add(addSd)
  })
}
