FDA_2018_nivolumab_orr_uc_cmin <- function() {
  description <- "Logistic-regression exposure-response model for the probability of objective response (ORR) in locally advanced or metastatic urothelial carcinoma on nivolumab (FDA reviewer analysis in BLA 125554/S-048, 2018; N = 231), with first-month Cmin (natural log) as the exposure metric. Output prob_orr. No random effect or residual error is estimated; exposure enters as a data column (no PK layer; the exposures came from the population PK model, see FDA_2018_nivolumab)."
  reference <- "U.S. Food and Drug Administration. BLA 125554/S-048 (Opdivo, nivolumab; 480 mg every 4 weeks dosing regimen) Multi-disciplinary Review, Office of Clinical Pharmacology Review, Appendix 4.3 Exposure Response Analyses (analyses conducted by the FDA reviewer). Reference ID 4228283; approval date March 5, 2018. https://www.accessdata.fda.gov/drugsatfda_docs/nda/2018/125554Orig1s048.pdf Coefficients from Table 16, PDF p. 197 (review p. 60)."
  vignette <- "FDA_2018_nivolumab"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as a covariate column)",
    concentration = "prob_orr (probability of objective response, 0-1)"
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
    )
  )

  population <- list(
    species = "human",
    n_subjects = 231L,
    n_studies = 1L,
    age_range = "Adults; demographics of the exposure-response analysis population are not printed in the review",
    weight_range = "not printed in the review",
    sex_female_pct = NA_real_,
    disease_state = "Platinum-pretreated locally advanced or metastatic urothelial carcinoma (CA209275)",
    dose_range = "Nivolumab IV 3 mg/kg every 2 weeks",
    regions = "Global",
    notes = "Section 4.3.1.7. Stepwise covariate selection from the baseline covariates."
  )

  ini({
    # Table 16, PDF p. 197 (review p. 60): logistic-regression estimates on the logit
    # scale, transcribed as printed.
    logit_ref <- -4.865
    label("Logit of objective response with all covariate terms at zero (unitless)") # Table 16, PDF p. 197 (review p. 60), 'Intercept': estimate -4.865 (SE 2.201), p = 0.027, OR 0.008 (0, 0.463)
    cov_pdl1_tum_pos_logit <- 0.663
    label("Log-odds of response for tumor PD-L1 >= 1% (unitless)") # Table 16, PDF p. 197 (review p. 60), 'PDL1>=1%': estimate 0.663 (SE 0.333), p = 0.047, OR 1.94 (1.017, 3.779)
    cov_log_ctrough_logit <- 0.932
    label("Log-odds of response per natural-log unit of first-month Cmin (unitless)") # Table 16, PDF p. 197 (review p. 60), 'Log Cmin (ug/mL)': estimate 0.932 (SE 0.633), p = 0.141, OR 2.54 (0.774, 9.309)
    addSd_prob_orr <- fixed(0.001)
    label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_orr <- logit_ref +
      cov_pdl1_tum_pos_logit * PDL1_TUM_POS +
      cov_log_ctrough_logit * log(CTROUGH)
    prob_orr <- expit(logit_orr)
    # Deterministic event probability; sample binary outcomes with
    # rbinom(n, 1, prob_orr) on the rxSolve output.
    prob_orr ~ add(addSd_prob_orr)
  })
}
