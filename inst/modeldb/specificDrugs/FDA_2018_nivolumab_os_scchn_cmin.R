FDA_2018_nivolumab_os_scchn_cmin <- function() {
  description <- "Cox proportional-hazards exposure-response model for OVERALL SURVIVAL in recurrent or metastatic squamous cell carcinoma of the head and neck on nivolumab monotherapy (FDA reviewer analysis in BLA 125554/S-048, 2018; N = 172), with first-month Cmin (natural log) as the exposure metric. Outputs the log relative hazard lhr and the relative hazard hr. NO BASELINE HAZARD IS ENCODED: the Cox fit leaves it unspecified and the review does not print it. Exposure enters as a data column; there is no PK layer (the exposures came from the population PK model, see FDA_2018_nivolumab)."
  reference <- "U.S. Food and Drug Administration. BLA 125554/S-048 (Opdivo, nivolumab; 480 mg every 4 weeks dosing regimen) Multi-disciplinary Review, Office of Clinical Pharmacology Review, Appendix 4.3 Exposure Response Analyses (analyses conducted by the FDA reviewer). Reference ID 4228283; approval date March 5, 2018. https://www.accessdata.fda.gov/drugsatfda_docs/nda/2018/125554Orig1s048.pdf Coefficients from Table 14, PDF p. 192 (review p. 55)."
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
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred (row 'Age').",
      source_name = "Age"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "The source coefficient is per g/dL (US convention of the BMS data sets; the review prints no unit, but per-g/L effects of this size would be implausibly strong). The canonical column is in g/L, so the model divides ALB by 10.",
      source_name = "Albumin / BALB"
    ),
    LDH = list(
      description = "Baseline serum lactate dehydrogenase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters on the natural-log scale (row 'Log Lactate dehydrogenase'). The review does not print the LDH unit; U/L is the unit of the BMS clinical data sets and the only unit the canonical column carries.",
      source_name = "LDH"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 172L,
    n_studies = 1L,
    age_range = "Adults; demographics of the exposure-response analysis population are not printed in the review",
    weight_range = "not printed in the review",
    sex_female_pct = NA_real_,
    disease_state = "Platinum-refractory recurrent or metastatic SCCHN (CA209141)",
    dose_range = "Nivolumab IV 3 mg/kg every 2 weeks",
    regions = "Global",
    notes = "Section 4.3.1.5. The covariates retained differ between the Cmin and the Cavg models (Table 14)."
  )

  ini({
    # Table 14, PDF p. 192 (review p. 55): hazard ratios as printed; each coefficient is
    # log(HR). Natural logarithm for the log-transformed covariates.
    cov_age_haz <- log(0.982)
    label("Log hazard ratio per year of age (1/year)") # Table 14, PDF p. 192 (review p. 55), 'Age': HR 0.982 (95% CI 0.966, 0.997), p = 0.0216; log(HR)
    cov_alb_haz <- log(0.465)
    label("Log hazard ratio per g/dL of baseline albumin (dL/g)") # Table 14, PDF p. 192 (review p. 55), 'Albumin': HR 0.465 (95% CI 0.326, 0.664), p = 2.46E-05; log(HR)
    cov_log_ctrough_haz <- log(0.281)
    label("Log hazard ratio per natural-log unit of first-month Cmin (unitless)") # Table 14, PDF p. 192 (review p. 55), 'Log CMIN (ug/mL)': HR 0.281 (95% CI 0.165, 0.477), p = 2.56E-06; log(HR)
    cov_log_ldh_haz <- log(1)
    label("Log hazard ratio per natural-log unit of baseline LDH; printed HR rounds to 1 (unitless)") # Table 14, PDF p. 192 (review p. 55), 'Log Lactate dehydrogenase': HR 1 (95% CI 1, 1), p = 0.00464; log(HR)
  })

  model({
    # Linear predictor of the Cox model, uncentred: hr is relative to a
    # patient with every covariate term equal to zero. Under proportional
    # hazards h(t) = h0(t) * hr for the unreported baseline h0(t), so only
    # ratios of hr between patients are interpretable.
    lhr <- cov_age_haz * AGE +
      cov_alb_haz * (ALB / 10) +
      cov_log_ctrough_haz * log(CTROUGH) +
      cov_log_ldh_haz * log(LDH)
    hr <- exp(lhr)
  })
}
