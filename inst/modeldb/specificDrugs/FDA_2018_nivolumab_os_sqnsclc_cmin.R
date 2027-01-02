FDA_2018_nivolumab_os_sqnsclc_cmin <- function() {
  description <- "Cox proportional-hazards exposure-response model for OVERALL SURVIVAL in previously treated squamous non-small-cell lung cancer on nivolumab monotherapy (FDA reviewer analysis in BLA 125554/S-048, 2018; N = 293), with first-month Cmin (natural log) as the exposure metric. Outputs the log relative hazard lhr and the relative hazard hr. NO BASELINE HAZARD IS ENCODED: the Cox fit leaves it unspecified and the review does not print it. Exposure enters as a data column; there is no PK layer (the exposures came from the population PK model, see FDA_2018_nivolumab)."
  reference <- "U.S. Food and Drug Administration. BLA 125554/S-048 (Opdivo, nivolumab; 480 mg every 4 weeks dosing regimen) Multi-disciplinary Review, Office of Clinical Pharmacology Review, Appendix 4.3 Exposure Response Analyses (analyses conducted by the FDA reviewer). Reference ID 4228283; approval date March 5, 2018. https://www.accessdata.fda.gov/drugsatfda_docs/nda/2018/125554Orig1s048.pdf Coefficients from Table 12, PDF p. 187 (review p. 50)."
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
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "The source coefficient is per g/dL (US convention of the BMS data sets; the review prints no unit, but per-g/L effects of this size would be implausibly strong). The canonical column is in g/L, so the model divides ALB by 10.",
      source_name = "Albumin / BALB"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance-status indicator (1 if PS >= 1, else 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG performance status 0)",
      notes = "Row 'ECOG (1+)' / 'Performance Score>0'.",
      source_name = "ECOG / PS"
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
    n_subjects = 293L,
    n_studies = 3L,
    age_range = "Adults; demographics of the exposure-response analysis population are not printed in the review",
    weight_range = "not printed in the review",
    sex_female_pct = NA_real_,
    disease_state = "Previously treated squamous NSCLC (CA209003, CA209017, CA209063)",
    dose_range = "Nivolumab IV 1, 3 or 10 mg/kg; 88% (N = 258) received 3 mg/kg every 2 weeks",
    regions = "Global",
    notes = "Section 4.3.1.3. Full covariate set: sex, age, weight, ECOG, line of therapy, disease stage, smoking, PD-L1, tumor size, albumin, LDH."
  )

  ini({
    # Table 12, PDF p. 187 (review p. 50): hazard ratios as printed; each coefficient is
    # log(HR). Natural logarithm for the log-transformed covariates.
    cov_alb_haz <- log(0.536)
    label("Log hazard ratio per g/dL of baseline albumin (dL/g)") # Table 12, PDF p. 187 (review p. 50), 'Albumin': HR 0.536 (95% CI 0.396, 0.725), p = 5.08E-05; log(HR)
    cov_ecog_ge1_haz <- log(1.96)
    label("Log hazard ratio for ECOG performance status >= 1 (unitless)") # Table 12, PDF p. 187 (review p. 50), 'ECOG (1+)': HR 1.96 (95% CI 1.3, 2.96), p = 0.00134; log(HR)
    cov_log_ctrough_haz <- log(0.631)
    label("Log hazard ratio per natural-log unit of first-month Cmin (unitless)") # Table 12, PDF p. 187 (review p. 50), 'Log CMIN (ug/mL)': HR 0.631 (95% CI 0.468, 0.85), p = 0.00246; log(HR)
    cov_log_ldh_haz <- log(2.26)
    label("Log hazard ratio per natural-log unit of baseline LDH (unitless)") # Table 12, PDF p. 187 (review p. 50), 'Log Lactate dehydrogenase': HR 2.26 (95% CI 1.64, 3.12), p = 7.79E-07; log(HR)
  })

  model({
    # Linear predictor of the Cox model, uncentred: hr is relative to a
    # patient with every covariate term equal to zero. Under proportional
    # hazards h(t) = h0(t) * hr for the unreported baseline h0(t), so only
    # ratios of hr between patients are interpretable.
    lhr <- cov_alb_haz * (ALB / 10) +
      cov_ecog_ge1_haz * ECOG_GE1 +
      cov_log_ctrough_haz * log(CTROUGH) +
      cov_log_ldh_haz * log(LDH)
    hr <- exp(lhr)
  })
}
