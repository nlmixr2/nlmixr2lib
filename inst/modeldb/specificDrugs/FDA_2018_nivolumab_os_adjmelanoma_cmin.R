FDA_2018_nivolumab_os_adjmelanoma_cmin <- function() {
  description <- "Cox proportional-hazards exposure-response model for OVERALL SURVIVAL in completely resected stage IIIB/IIIC/IV melanoma (adjuvant) on nivolumab monotherapy (FDA reviewer analysis in BLA 125554/S-048, 2018; N = 448), with first-month Cmin (natural log) as the exposure metric. Outputs the log relative hazard lhr and the relative hazard hr. NO BASELINE HAZARD IS ENCODED: the Cox fit leaves it unspecified and the review does not print it. Exposure enters as a data column; there is no PK layer (the exposures came from the population PK model, see FDA_2018_nivolumab)."
  reference <- "U.S. Food and Drug Administration. BLA 125554/S-048 (Opdivo, nivolumab; 480 mg every 4 weeks dosing regimen) Multi-disciplinary Review, Office of Clinical Pharmacology Review, Appendix 4.3 Exposure Response Analyses (analyses conducted by the FDA reviewer). Reference ID 4228283; approval date March 5, 2018. https://www.accessdata.fda.gov/drugsatfda_docs/nda/2018/125554Orig1s048.pdf Coefficients from Table 15, PDF p. 195 (review p. 58)."
  vignette <- "FDA_2018_nivolumab"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as a covariate column)",
    concentration = "hr (relative hazard of death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Model-predicted nivolumab trough serum concentration over the first month of treatment ('Cmin in first month'; Ctrough1st in the efficacy analyses)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "TOTAL nivolumab serum concentration; landmark = the minimum over the first 28 days of treatment (for 3 mg/kg Q2W the trough before the third dose at day 28, Table 1 'Cmin28'; for 480 mg Q4W the trough before the second dose). Empirical-Bayes prediction from a population PK model refitted to PK data from the first two doses only (review Sections 4.1.2 and 4.3.1); supply it as data -- this model has no PK layer. Enters on the NATURAL-LOG scale (row 'Log Cmin (ug/mL)'); the natural log is the scale that reproduces the review's predicted urothelial-carcinoma ORR (19.9% for 3 mg/kg Q2W vs 17.4% for 480 mg Q4W) from the Table 1 Cmin28 geometric means; see the vignette.",
      source_name = "Ctrough1st / Cmin"
    ),
    PDL1_TUM_POS = list(
      description = "Baseline tumor-cell PD-L1 positivity indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (PD-L1 negative)",
      notes = "Row 'PDL1>=1%' / 'PDL1 >=1%' / 'PDL1: Positive'.",
      source_name = "PDL1"
    ),
    TNM_STAGE_IIIC = list(
      description = "AJCC stage IIIC melanoma at baseline (resected)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (stage IIIB, the remaining CheckMate 238 stage, when TNM_STAGE_IV is also 0)",
      notes = "Row 'STAGE IIIC'. The reference stage is not printed; CheckMate 238 enrolled resected stage IIIB, IIIC and IV melanoma, and only IIIC and IV carry rows, so IIIB is the reference. AJCC 7th edition (CheckMate 238 staging).",
      source_name = "STAGE"
    ),
    TNM_STAGE_IV = list(
      description = "AJCC stage IV melanoma at baseline (resected)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (stage IIIB when TNM_STAGE_IIIC is also 0)",
      notes = "Row 'STAGE IV'; see TNM_STAGE_IIIC for the reference.",
      source_name = "STAGE"
    ),
    SEXF = list(
      description = "Biological sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) is the reference of the source contrast 'Male vs Female'; the model uses (1 - SEXF)",
      notes = "Row 'Male vs Female': the log hazard ratio applies to males, entered as (1 - SEXF).",
      source_name = "Sex"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred (row 'Weight' / 'Baseline Weight').",
      source_name = "Weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 448L,
    n_studies = 1L,
    age_range = "Adults; demographics of the exposure-response analysis population are not printed in the review",
    weight_range = "not printed in the review",
    sex_female_pct = NA_real_,
    disease_state = "Completely resected stage IIIB, IIIC or IV melanoma, adjuvant treatment (CA209238)",
    dose_range = "Nivolumab IV 3 mg/kg every 2 weeks",
    regions = "Global",
    notes = "Section 4.3.1.6."
  )

  ini({
    # Table 15, PDF p. 195 (review p. 58): hazard ratios as printed; each coefficient is
    # log(HR). Natural logarithm for the log-transformed covariates.
    cov_pdl1_tum_pos_haz <- log(0.535)
    label("Log hazard ratio for tumor PD-L1 >= 1% versus < 1% (unitless)") # Table 15, PDF p. 195 (review p. 58), 'PDL1 >=1%': HR 0.535 (95% CI 0.388, 0.737), p = 0.000131; log(HR)
    cov_tnm_stage_iiic_haz <- log(1.64)
    label("Log hazard ratio for stage IIIC versus IIIB (unitless)") # Table 15, PDF p. 195 (review p. 58), 'STAGE IIIC': HR 1.64 (95% CI 1.12, 2.4), p = 0.0109; log(HR)
    cov_tnm_stage_iv_haz <- log(1.8)
    label("Log hazard ratio for stage IV versus IIIB (unitless)") # Table 15, PDF p. 195 (review p. 58), 'STAGE IV': HR 1.8 (95% CI 1.13, 2.85), p = 0.0127; log(HR)
    cov_sexm_haz <- log(1.7)
    label("Log hazard ratio for male versus female (unitless)") # Table 15, PDF p. 195 (review p. 58), 'Male vs Female': HR 1.7 (95% CI 1.17, 2.48), p = 0.00567; log(HR)
    cov_log_ctrough_haz <- log(1.3)
    label("Log hazard ratio per natural-log unit of first-month Cmin (unitless)") # Table 15, PDF p. 195 (review p. 58), 'Log Cmin(ug/mL)': HR 1.3 (95% CI 0.468, 3.61), p = 0.613; log(HR)
    cov_wt_haz <- log(0.988)
    label("Log hazard ratio per kg of baseline body weight (1/kg)") # Table 15, PDF p. 195 (review p. 58), 'Weight': HR 0.988 (95% CI 0.978, 0.999), p = 0.0296; log(HR)
  })

  model({
    # Linear predictor of the Cox model, uncentred: hr is relative to a
    # patient with every covariate term equal to zero. Under proportional
    # hazards h(t) = h0(t) * hr for the unreported baseline h0(t), so only
    # ratios of hr between patients are interpretable.
    lhr <- cov_pdl1_tum_pos_haz * PDL1_TUM_POS +
      cov_tnm_stage_iiic_haz * TNM_STAGE_IIIC +
      cov_tnm_stage_iv_haz * TNM_STAGE_IV +
      cov_sexm_haz * (1 - SEXF) +
      cov_log_ctrough_haz * log(CTROUGH) +
      cov_wt_haz * WT
    hr <- exp(lhr)
  })
}
