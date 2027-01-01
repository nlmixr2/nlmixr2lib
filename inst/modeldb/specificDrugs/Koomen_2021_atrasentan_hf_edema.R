Koomen_2021_atrasentan_hf_edema <- function() {
  description <- "Parametric log-normal time-to-event exposure-response model for the HEART FAILURE OR EDEMA COMPOSITE OUTCOME (first hospitalisation for heart failure or moderate-to-severe peripheral edema) in adults with type 2 diabetes and chronic kidney disease randomised to atrasentan 0.75 mg/day or placebo after a 6-week open-label atrasentan enrichment period (Koomen 2021, phase III SONAR trial, n = 3668). The hazard is the log-normal hazard f(t) / (1 - F(t)) with log-time SD sdlogt and median tmed (days), multiplied by exp(covariates) for baseline B-type natriuretic peptide, eGFR, Asian race, Hispanic or Latino ethnicity, duration of diabetes and the absence of diuretic comedication (the control-stream diuretic flag is read as 1 for patients NOT on a diuretic, the coding that reproduces the published Figure 2 incidence). Atrasentan shortens the median by the Emax fraction AUC / (AUC + AUC50), which raises the hazard over the trial horizon (hazard ratio about 1.12-1.17 at the SONAR geometric-mean AUC of 41.4 ng*h/mL). No PK layer: the individual steady-state atrasentan AUC is a time-fixed data column (0 for placebo). Outputs `hazard` (events per day), `cumhaz` and `sur` (event-free probability). Sister model: Koomen_2021_atrasentan_kidney."
  reference <- paste(
    "Koomen JV, Stevens J, Bakris G, Correa-Rotter R, Hou FF, Kitzman DW,",
    "Kohan DE, Makino H, McMurray JJV, Parving HH, Perkovic V, Tobe SW,",
    "de Zeeuw D, Heerspink HJL.",
    "Individual atrasentan exposure is associated with long-term kidney and",
    "heart failure outcomes in patients with type 2 diabetes and chronic",
    "kidney disease. Clin Pharmacol Ther. 2021;109(6):1631-1638.",
    "doi:10.1002/cpt.2143. PMCID PMC8246733.",
    "Structural equations from the Supplementary Materials NONMEM control",
    "stream 'Model code heart failure and oedema composite outcome';",
    "estimates from Table 2.",
    sep = " "
  )
  vignette <- "Koomen_2021_atrasentan"
  units <- list(
    time = "day",
    dosing = "n/a (no drug-dosing events; the exposure driver is supplied as the AUC_ATRASENTAN data covariate, in ng*h/mL)",
    concentration = "probability (the model output `sur` is the probability of remaining free of heart-failure hospitalisation and moderate-to-severe edema, not a drug concentration)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of the heart-failure-or-edema composite outcome",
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
      notes = "Required input, time-fixed per subject; 0 for placebo (the control stream sets the drug effect to 0 for the placebo group). Derived in Koomen 2021 from a population PK model as the 0.75 mg daily dose divided by the individual clearance; atrasentan patients without evaluable concentrations were given the geometric mean, 41.4 ng*h/mL. SONAR geometric mean 41.4 ng*h/mL, 2.5th-97.5th percentile 14.2-139.9 (Koomen 2021 Results).",
      source_name = "AUC"
    ),
    B_TYPE_NATRIURETIC_PEPTIDE = list(
      description = "Baseline B-type natriuretic peptide at the start of the double-blind period",
      units = "pg/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as theta * B_TYPE_NATRIURETIC_PEPTIDE / 51 in the log hazard (missing imputed with 51 pg/mL in the control stream). Table 1 median 47-48 pg/mL, IQR about 25-87; SONAR excluded BNP > 200 pg/mL at screening.",
      source_name = "BBNP"
    ),
    CRCL = list(
      description = "Baseline estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "eGFR, entering as theta * CRCL / 40 in the log hazard (missing imputed with 40). Time-fixed at the double-blind baseline (control-stream column EGFRBL2). Table 1 mean 43.1-43.5 (SD 13.7-13.9).",
      source_name = "EGFRBL2"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (1 = Asian, 0 = other)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Control stream 'Asian Race', RACE = 2; adds theta to the log hazard. 32.7% of SONAR patients (Table 1).",
      source_name = "RACE (RACE.EQ.2)"
    ),
    RACE_HISPANIC = list(
      description = "Hispanic or Latino ethnicity indicator (1 = Hispanic or Latino, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Control stream 'Ethnicity (Hispanic or Latino)', ETHNIC = 1; adds theta to the log hazard. Recorded separately from race, so it can be 1 together with RACE_ASIAN. 22.5% of SONAR patients (Table 1).",
      source_name = "ETHNIC (ETHNIC.EQ.1)"
    ),
    T_DIAG_DIAB = list(
      description = "Duration of diabetes",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as theta * T_DIAG_DIAB / 15 in the log hazard (no missing-value guard in the control stream). Table 1 mean 16.5-16.6 years (SD 8.9-9.0).",
      source_name = "DIAB"
    ),
    CONMED_DIURETIC = list(
      description = "Diuretic comedication at baseline (1 = on a diuretic, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Canonical coding: 1 = on a diuretic. Control stream COVDIU = DIUR*THETA(9); Table 2 row 'Diuretic comedication' = -1.03. The data coding of DIUR is not stated in the paper. The model reads DIUR as 1 for patients NOT on a diuretic, so the -1.03 term applies to (1 - CONMED_DIURETIC) and diuretic users carry exp(1.03) = 2.8 times the hazard of non-users. This reading reproduces the predicted and observed cumulative incidence in Figure 2 for both arms; the literal reading (DIUR = 1 on a diuretic) predicts about half of it. The atrasentan hazard ratio is the same under both readings. 83.5% of SONAR patients were on a diuretic (Table 1). See the vignette's Assumptions and deviations section.",
      source_name = "DIUR"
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
    disease_state = "Type 2 diabetes with chronic kidney disease: eGFR 25-75 mL/min/1.73 m^2 and UACR 300-5000 mg/g on a maximum tolerated dose of a renin-angiotensin system inhibitor; patients prone to fluid retention (BNP > 200 pg/mL, prior heart-failure admission, severe edema) or with a weight gain of 3 kg or more or a BNP rise of 300 pg/mL or more during enrichment were excluded.",
    dose_range = "Atrasentan 0.75 mg orally once daily (n = 1834) or placebo (n = 1834) after a 6-week open-label atrasentan 0.75 mg/day enrichment period.",
    regions = "Multinational (SONAR, NCT01858532).",
    notes = "Post hoc analysis of the double-blind period of SONAR, pooling UACR responders and the randomised non-responders. Median follow-up 2.2 years; the composite of heart-failure hospitalisation or moderate-to-severe edema occurred in 285 (15.6%) patients on atrasentan vs 233 (12.7%) on placebo (HR 1.26). Fitted in NONMEM 7.3 with the Laplacian method."
  )

  ini({
    # Koomen 2021 Table 2, 'Composite heart failure and edema outcome' rows.
    # Table 2 labels THETA(1) 'Baseline hazard' and THETA(2) 'Shape
    # parameter'; in the control stream THETA(1) is the SD of log time and
    # THETA(2) * 1000 is the median time in days of the log-normal hazard.
    sd_log_time <- 1.89; label("Scale sigma of the log-normal event-time distribution, the SD of log time (unitless)") # Table 2 Baseline hazard = 1.89 (RSE 4.64%); control stream BASE = THETA(1)
    lt_median <- log(3880); label("Median event time of the log-normal distribution without atrasentan (day)") # Table 2 Shape parameter = 3.88 (RSE 27.10%); control stream ALPHA = THETA(2)*1000
    lauc50 <- log(174.00); label("Atrasentan AUC giving half the maximal shortening of the median time (ng*h/mL)") # Table 2 AUC50 = 174.00 ng.h/mL (RSE 50.62%)
    cov_b_type_natriuretic_peptide_haz <- 0.10; label("Coefficient of B-type natriuretic peptide / 51 pg/mL in the log hazard (unitless)") # Table 2 BNP = 0.10 (RSE 22.65%)
    cov_crcl_haz <- -0.44; label("Coefficient of eGFR / 40 mL/min/1.73 m^2 in the log hazard (unitless)") # Table 2 eGFR = -0.44 (RSE 29.60%)
    cov_race_asian_haz <- -0.54; label("Additive effect of Asian race on the log hazard (unitless)") # Table 2 Asians = -0.54 (RSE 19.98%)
    cov_race_hispanic_haz <- -0.39; label("Additive effect of Hispanic or Latino ethnicity on the log hazard (unitless)") # Table 2 Ethnicity (Hispanic / Latino) = -0.39 (RSE 29.45%)
    cov_t_diag_diab_haz <- 0.17; label("Coefficient of diabetes duration / 15 years in the log hazard (unitless)") # Table 2 Duration of diabetes = 0.17 (RSE 38.74%)
    cov_conmed_diuretic_haz <- -1.03; label("Additive effect on the log hazard of NOT taking a diuretic (control-stream DIUR = 1 - CONMED_DIURETIC) (unitless)") # Table 2 Diuretic comedication = -1.03 (RSE 17.72%)
    # The control stream carries ETA(1) on THETA(1) with '$OMEGA 0.0 FIX', so
    # there is no between-subject variability and no residual error.
  })

  model({
    auc50 <- exp(lauc50)

    # Control stream DRUG = AUC/(AUC+THETA(6)); 0 for placebo. The drug
    # shortens the median: ALPHA = THETA(2)*1000*(1 - DRUG).
    drug <- AUC_ATRASENTAN / (AUC_ATRASENTAN + auc50)
    t_median <- exp(lt_median) * (1 - drug)

    # Control stream COV: uncentred covariate terms summed in the exponent.
    # DIUR is read as 1 for patients not on a diuretic (1 - CONMED_DIURETIC);
    # see covariateData$CONMED_DIURETIC$notes.
    lcov <- cov_b_type_natriuretic_peptide_haz * B_TYPE_NATRIURETIC_PEPTIDE / 51 + cov_crcl_haz * CRCL / 40 + cov_race_asian_haz * RACE_ASIAN +
      cov_race_hispanic_haz * RACE_HISPANIC + cov_t_diag_diab_haz * T_DIAG_DIAB / 15 +
      cov_conmed_diuretic_haz * (1 - CONMED_DIURETIC)

    # Control stream $DES: log-normal hazard PDF / (1 - PHI(NUM/BASE)) with
    # NUM = LOG(T/ALPHA), zero at t <= 0.
    if (t > 0) {
      zlogt <- log(t / t_median) / sd_log_time
      pdf_logt <- exp(-zlogt^2 / 2) / (sqrt(2 * pi) * sd_log_time * t)
      hazard <- pdf_logt / (1 - pnorm(zlogt)) * exp(lcov)
    } else {
      zlogt <- 0
      pdf_logt <- 0
      hazard <- 0
    }

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)
  })
}
