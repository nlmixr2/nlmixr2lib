FDA_2018_nivolumab_os_scchn_cavg <- function() {
  description <- "Cox proportional-hazards exposure-response model for OVERALL SURVIVAL in recurrent or metastatic squamous cell carcinoma of the head and neck on nivolumab monotherapy (FDA reviewer analysis in BLA 125554/S-048, 2018; N = 172), with first-month Cavg (natural log) as the exposure metric. Outputs the log relative hazard lhr and the relative hazard hr. NO BASELINE HAZARD IS ENCODED: the Cox fit leaves it unspecified and the review does not print it. Exposure enters as a data column; there is no PK layer (the exposures came from the population PK model, see FDA_2018_nivolumab)."
  reference <- "U.S. Food and Drug Administration. BLA 125554/S-048 (Opdivo, nivolumab; 480 mg every 4 weeks dosing regimen) Multi-disciplinary Review, Office of Clinical Pharmacology Review, Appendix 4.3 Exposure Response Analyses (analyses conducted by the FDA reviewer). Reference ID 4228283; approval date March 5, 2018. https://www.accessdata.fda.gov/drugsatfda_docs/nda/2018/125554Orig1s048.pdf Coefficients from Table 14, PDF p. 192 (review p. 55)."
  vignette <- "FDA_2018_nivolumab"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as a covariate column)",
    concentration = "hr (relative hazard of death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-predicted nivolumab time-averaged serum concentration over the first month of treatment ('Cavg in first month'; Cavg1st in the efficacy analyses)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "TOTAL nivolumab serum concentration averaged over the first 28 days of treatment (Table 1 'Cavg28'). Empirical-Bayes prediction from a population PK model refitted to PK data from the first two doses only (review Sections 4.1.2 and 4.3.1); supply it as data -- this model has no PK layer. Enters on the NATURAL-LOG scale (row 'Log CAVG (ug/mL)').",
      source_name = "Cavg1st / CAVG"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred (row 'Age').",
      source_name = "Age"
    ),
    RACE_WHITE = list(
      description = "Race indicator: White (Caucasian)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (Caucasian) is the reference of the source contrast 'Non:Caucasian'; the model uses (1 - RACE_WHITE)",
      notes = "Row 'Non:Caucasian': the log hazard ratio applies to non-Caucasian patients, entered as (1 - RACE_WHITE).",
      source_name = "Race"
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
    cov_age_haz <- log(1.03)
    label("Log hazard ratio per year of age (1/year)") # Table 14, PDF p. 192 (review p. 55), 'Age': HR 1.03 (95% CI 1, 1.05), p = 0.0332; log(HR)
    cov_log_cav_haz <- log(0.0613)
    label("Log hazard ratio per natural-log unit of first-month Cavg (unitless)") # Table 14, PDF p. 192 (review p. 55), 'Log CAVG (ug/mL)': HR 0.0613 (95% CI 0.0275, 0.137), p = 9.36E-12; log(HR)
    cov_race_nonwhite_haz <- log(0.528)
    label("Log hazard ratio for non-Caucasian versus Caucasian race (unitless)") # Table 14, PDF p. 192 (review p. 55), 'Non:Caucasian': HR 0.528 (95% CI 0.291, 0.956), p = 0.0351; log(HR)
  })

  model({
    # Linear predictor of the Cox model, uncentred: hr is relative to a
    # patient with every covariate term equal to zero. Under proportional
    # hazards h(t) = h0(t) * hr for the unreported baseline h0(t), so only
    # ratios of hr between patients are interpretable.
    lhr <- cov_age_haz * AGE +
      cov_log_cav_haz * log(CAV) +
      cov_race_nonwhite_haz * (1 - RACE_WHITE)
    hr <- exp(lhr)
  })
}
