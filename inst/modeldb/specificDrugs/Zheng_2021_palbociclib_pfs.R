Zheng_2021_palbociclib_pfs <- function() {
  description <- paste0(
    "Multivariate Cox proportional-hazards exposure-efficacy model for ",
    "PROGRESSION-FREE SURVIVAL (investigator-assessed) in postmenopausal ",
    "women with ER-positive, HER2-negative advanced breast cancer receiving ",
    "first-line palbociclib (125 mg orally once daily, 21 days on and 7 ",
    "days off per 28-day cycle, with dose reductions to 100 or 75 mg for ",
    "toxicity) plus letrozole 2.5 mg once daily in the phase 3 PALOMA-2 ",
    "trial (NCT01740427; Zheng 2021, n = 421 PK-evaluable patients, N = 277 ",
    "complete cases in the Table 3 multivariate fit stratified by visceral ",
    "vs non-visceral metastatic site). The uncentred log relative hazard is ",
    "-0.00224 * CAV + 0.00889 * KI67_PCT - 0.01334 * AGE + 0.01102 * AST + ",
    "0.00369 * TUMSZ - 0.17757 * (ALB * 0.1) + 0.00048 * ALP, where CAV is ",
    "the time-varying average palbociclib plasma concentration up to event ",
    "time t (ng/mL) and ALB (canonical g/L) is converted inline to g/dL ",
    "(Tables 1-3 misprint the albumin unit as mg/dL). Palbociclib exposure ",
    "is NOT statistically significantly associated with PFS (HR 0.998 per ",
    "ng/mL, 95% CI 0.992-1.003, p = 0.440); baseline Ki-67 expression ",
    "(p = 0.013) and baseline AST (p = 0.016) are the significant prognostic ",
    "factors. Outputs lhr and hr. NO BASELINE HAZARD IS ENCODED: the ",
    "stratified Cox fit leaves stratum-specific h0(t) nonparametric and the ",
    "paper does not print it, so only ratios of hr between two covariate ",
    "profiles within a stratum are meaningful. There is no PK layer, no ",
    "ODE, no between-subject random effect and no residual error."
  )
  reference <- paste(
    "Zheng J, Yu Y, Durairaj C, Dieras V, Finn RS, Wang DD.",
    "Impact of Dose Reduction on Efficacy: Implications of Exposure-Response",
    "Analysis of Palbociclib. Target Oncol. 2021;16(1):69-76.",
    "doi:10.1007/s11523-020-00771-5. PMID 33211314. PMCID PMC7810610.",
    "Multivariate Cox proportional-hazards coefficients from Table 3 (N = 277).",
    sep = " "
  )
  vignette <- "Zheng_2021_palbociclib_pfs"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; stratum-specific baseline hazard h0(t) and time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; palbociclib exposure enters as the CAV covariate column)",
    concentration = "hr (relative hazard of progression or death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CAV = list(
      description = "Time-varying individual average palbociclib plasma concentration up to each PFS event time t (Cavg,t). Supplied as data: this model has no PK layer.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Calculated in Zheng 2021 Methods as (Daily dose intensity up to t) /",
        "(CLi / F), where daily dose intensity is cumulative palbociclib dose",
        "(mg) up to time t divided by treatment duration (days) and CLi/F is",
        "the individual apparent clearance from the PALOMA-2 population PK",
        "analysis. Enters linearly and uncentred on the log-hazard scale.",
        "Reported mean +/- SD Cavg,t: 102.4 +/- 36.7 ng/mL in Asian patients",
        "(mean CL/F 33.6 L/h, dose intensity 75.9 +/- 15.9 mg/day) and",
        "82.8 +/- 31.6 ng/mL in non-Asian patients (mean CL/F 48.0 L/h,",
        "dose intensity 84.8 +/- 14.3 mg/day). Figure 1 median Cavg,t across",
        "all patients at risk sits near 70-90 ng/mL (5th-95th percentiles",
        "roughly 35-155 ng/mL)."
      ),
      source_name = "Cavg,t"
    ),
    KI67_PCT = list(
      description = "Baseline tumour Ki-67 proliferation index (% of tumour cells staining positive by immunohistochemistry)",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Assessed on archival tumour tissue per the PALOMA-2 biomarker",
        "protocol (Finn et al. 2020, Clin Cancer Res 26:110-121, ref 8).",
        "Table 1 (n = 351): mean 24.98% (SD 23.12%), median 20.00%,",
        "range 0.00-95.00%. Enters linearly and uncentred per 1 percentage point."
      ),
      source_name = "Ki67 expression"
    ),
    AGE = list(
      description = "Baseline patient age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 (n = 421): mean 61.70 years (SD 10.68), median 62.00, range 30.00-89.00. Enters linearly and uncentred per 1 year.",
      source_name = "Age"
    ),
    AST = list(
      description = "Baseline serum aspartate aminotransferase activity (BAST)",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline laboratory value. Table 1 (n = 421): mean 28.69 U/L (SD 15.95), median 25.00, range 3.00-153.00. Enters linearly and uncentred per 1 U/L.",
      source_name = "Baseline AST"
    ),
    TUMSZ = list(
      description = "Baseline tumour size per RECIST (sum of longest diameters of non-nodal lesions and short axis of nodal lesions)",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 (n = 322, footnote b): mean 53.44 mm (SD 40.93), median 42.00, range 10.00-258.00. Enters linearly and uncentred per 1 mm.",
      source_name = "Baseline tumor size"
    ),
    ALB = list(
      description = "Baseline serum albumin concentration in canonical SI units (g/L); converted inline to g/dL inside model()",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tables 1, 2 and 3 of Zheng 2021 print the unit as 'mg/dL', which is",
        "a typographical error for g/dL: Table 1 (n = 421) reports mean 4.07",
        "(SD 0.41), median 4.10, range 2.80-5.20 (normal adult serum albumin",
        "in g/dL; 28.0-52.0 g/L). Canonical ALB is in g/L, so model() applies",
        "alb_gdL <- ALB * 0.1 before multiplying by cov_alb_haz (-0.17757 per",
        "g/dL, HR 0.837). Enters linearly and uncentred."
      ),
      source_name = "Baseline albumin"
    ),
    ALP = list(
      description = "Baseline serum alkaline phosphatase activity",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline laboratory value. Table 1 (n = 421): mean 125.72 U/L (SD 109.44), median 94.00, range 17.00-1125.00. Enters linearly and uncentred per 1 U/L.",
      source_name = "Baseline alkaline phosphatase"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened in univariate Cox analysis (Zheng 2021 Methods; Table 1 n = 421, mean 70.47 kg, SD 16.65, median 67.95, range 34.50-156.80) but not statistically significant (p > 0.05) and not retained in Table 3; no coefficient reported."
    ),
    TBILI = list(
      description = "Baseline total bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened in univariate Cox analysis (Zheng 2021 Methods; Table 1 n = 421, mean 0.50 mg/dL, SD 0.20, median 0.50, range 0.07-1.40) but not retained in Table 3; no coefficient reported."
    ),
    NEUT = list(
      description = "Baseline absolute neutrophil count",
      units = "10^9/L",
      type = "continuous",
      notes = "Screened in univariate Cox analysis (Zheng 2021 Methods; Table 1 n = 421, printed as 10^6/mL = 10^9/L, mean 3.97, SD 1.66, median 3.66, range 1.45-12.31) but not retained in Table 3; no coefficient reported."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 277L,
    n_studies = 1L,
    n_observations = "421 right-censored investigator-assessed PFS times in the exposure-response cohort (180 events, 241 censored; Table 1); 277 complete-case patients with all 7 covariates entered the Table 3 multivariate Cox model",
    age_range = "30.00-89.00 years (mean 61.70, SD 10.68, median 62.00; n = 421, Table 1)",
    weight_range = "34.50-156.80 kg (mean 70.47, SD 16.65, median 67.95; n = 421, Table 1)",
    sex_female_pct = 100,
    race_ethnicity = c(White = 76.7, Asian = 15.2, Black = 1.9, Other = 6.2),
    disease_state = paste(
      "Postmenopausal women with ER-positive, HER2-negative advanced breast",
      "cancer with no prior systemic therapy for advanced disease (PALOMA-2,",
      "NCT01740427). Metastatic site (Cox stratification factor): visceral",
      "208 (49.4%), non-visceral 213 (50.6%). Disease-free interval: de novo",
      "139 (33.0%), <= 12 months 83 (19.7%), > 12 months 199 (47.3%).",
      "ECOG performance status 0 / 1 / 2: 243 / 169 / 9."
    ),
    dose_range = paste(
      "Palbociclib 125 mg orally once daily on days 1-21 of each 28-day",
      "cycle (7 days off) plus continuous oral letrozole 2.5 mg once daily;",
      "149 of 421 patients had dose reductions to 100 mg (n = 88) or 75 mg",
      "(n = 61), and 272 had no dose reduction."
    ),
    regions = "Multinational (phase 3 international multicenter trial PALOMA-2)",
    notes = paste(
      "Of 666 patients randomised 2:1 in PALOMA-2, 444 were assigned to",
      "palbociclib plus letrozole and 421 had PK data for the exposure-response",
      "analysis (Table 1; 23 lacked PK data). Metastatic site (visceral vs",
      "non-visceral) was included as a stratification factor in the Cox model.",
      "Additional prespecified covariates screened in univariate analysis and",
      "not retained (no coefficients reported): ECOG performance status,",
      "disease-free interval, CCND1 score (n = 358, median 120%), ER score",
      "(n = 361, median 120%), p16 score (n = 348, median 30%) and Rb score",
      "(n = 357, median 65%). A reduced sensitivity check with only Cavg,t,",
      "Ki67 and baseline AST reported p = 0.69 for Cavg,t with no coefficients."
    )
  )

  ini({
    # ==================================================================
    # Zheng 2021 Table 3, 'Multivariate analysis of Cox proportional model
    # (N = 277)', stratified by metastatic site (visceral vs non-visceral).
    # Log-hazard-ratio coefficients as printed; exp(beta) matches every
    # printed HR in Table 3. NO BASELINE HAZARD IS ENCODED: a stratified
    # Cox regression leaves h0_s(t) unspecified, so the model returns the
    # relative hazard hr and log relative hazard lhr only. No IIV, no
    # residual error, and no observation endpoint.
    # ==================================================================
    cov_cav_haz   <- -0.00224; label("Log hazard ratio for progression or death per 1 ng/mL of palbociclib Cavg,t (mL/ng)") # Zheng 2021 Table 3 'Cavg,t, ng/mL': coef -0.00224, HR 0.998 (95% CI 0.992-1.003), p = 0.440
    cov_ki67_haz  <-  0.00889; label("Log hazard ratio for progression or death per 1 percentage point of baseline Ki-67 expression (1/%)") # Zheng 2021 Table 3 'Ki67 expression, %': coef 0.00889, HR 1.009 (95% CI 1.002-1.016), p = 0.013
    cov_age_haz   <- -0.01334; label("Log hazard ratio for progression or death per 1 year of baseline age (1/year)") # Zheng 2021 Table 3 'Age, years': coef -0.01334, HR 0.987 (95% CI 0.971-1.002), p = 0.097
    cov_ast_haz   <-  0.01102; label("Log hazard ratio for progression or death per 1 U/L of baseline AST (L/U)") # Zheng 2021 Table 3 'Baseline AST, U/L': coef 0.01102, HR 1.011 (95% CI 1.002-1.02), p = 0.016
    cov_tumsz_haz <-  0.00369; label("Log hazard ratio for progression or death per 1 mm of baseline tumour size (1/mm)") # Zheng 2021 Table 3 'Baseline tumor size, mm': coef 0.00369, HR 1.004 (95% CI 0.999-1.008), p = 0.111
    cov_alb_haz   <- -0.17757; label("Log hazard ratio for progression or death per 1 g/dL of baseline serum albumin (dL/g)") # Zheng 2021 Table 3 'Baseline albumin, mg/dL' (typo for g/dL): coef -0.17757, HR 0.837 (95% CI 0.532-1.318), p = 0.443
    cov_alp_haz   <-  0.00048; label("Log hazard ratio for progression or death per 1 U/L of baseline alkaline phosphatase (L/U)") # Zheng 2021 Table 3 'Baseline alkaline phosphatase, U/L': coef 0.00048, HR 1.000 (95% CI 0.999-1.002), p = 0.490
  })

  model({
    # Canonical ALB is in SI g/L; convert to g/dL to match Table 3 calibration
    # (Tables 1-3 misprint the unit as mg/dL; Table 1 median is 4.10, range 2.80-5.20).
    alb_gdL <- ALB * 0.1

    # Uncentred linear predictor of the stratified multivariate Cox model
    # (Zheng 2021 Discussion equation and Table 3):
    #   log(lambda) = log(lambda0) + beta_1 * Cavg,t + beta_2 * Cov_1 + ...
    # Under proportional hazards, h_s(t) = h0_s(t) * hr within metastatic-site
    # stratum s; only ratios of hr between two covariate profiles are meaningful.
    lhr <- cov_cav_haz * CAV +
      cov_ki67_haz * KI67_PCT +
      cov_age_haz * AGE +
      cov_ast_haz * AST +
      cov_tumsz_haz * TUMSZ +
      cov_alb_haz * alb_gdL +
      cov_alp_haz * ALP

    hr <- exp(lhr)
  })
}
