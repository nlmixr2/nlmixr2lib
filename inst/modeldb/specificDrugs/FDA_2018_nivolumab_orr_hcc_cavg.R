FDA_2018_nivolumab_orr_hcc_cavg <- function() {
  description <- "Logistic-regression exposure-response model for the probability of objective response (ORR) in advanced hepatocellular carcinoma on nivolumab (FDA reviewer analysis in BLA 125554/S-048, 2018; N = 176), with first-month Cavg (natural log) as the exposure metric. Output prob_orr. No random effect or residual error is estimated; exposure enters as a data column (no PK layer; the exposures came from the population PK model, see FDA_2018_nivolumab)."
  reference <- "U.S. Food and Drug Administration. BLA 125554/S-048 (Opdivo, nivolumab; 480 mg every 4 weeks dosing regimen) Multi-disciplinary Review, Office of Clinical Pharmacology Review, Appendix 4.3 Exposure Response Analyses (analyses conducted by the FDA reviewer). Reference ID 4228283; approval date March 5, 2018. https://www.accessdata.fda.gov/drugsatfda_docs/nda/2018/125554Orig1s048.pdf Coefficients from Table 18, PDF p. 201 (review p. 64)."
  vignette <- "FDA_2018_nivolumab"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as a covariate column)",
    concentration = "prob_orr (probability of objective response, 0-1)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-predicted nivolumab time-averaged serum concentration over the first month of treatment ('Cavg in first month'; Cavg1st in the efficacy analyses)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "TOTAL nivolumab serum concentration averaged over the first 28 days of treatment (Table 1 'Cavg28'). Empirical-Bayes prediction from a population PK model refitted to PK data from the first two doses only (review Sections 4.1.2 and 4.3.1); supply it as data -- this model has no PK layer. Enters on the NATURAL-LOG scale (row 'Log CAVG (ug/mL)').",
      source_name = "Cavg1st / CAVG"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 176L,
    n_studies = 1L,
    age_range = "Adults; demographics of the exposure-response analysis population are not printed in the review",
    weight_range = "not printed in the review",
    sex_female_pct = NA_real_,
    disease_state = "Advanced hepatocellular carcinoma after sorafenib (CA209040)",
    dose_range = "Nivolumab IV 0.1 to 10 mg/kg every 2 weeks; 148 received 3 mg/kg",
    regions = "Global",
    notes = "Section 4.3.1.9. No covariate retained."
  )

  ini({
    # Table 18, PDF p. 201 (review p. 64): logistic-regression estimates on the logit
    # scale, transcribed as printed.
    logit_ref <- -0.406
    label("Logit of objective response with all covariate terms at zero (unitless)") # Table 18, PDF p. 201 (review p. 64), 'Intercept': estimate -0.406 (SE 0.658), p = 0.537, OR 0.666 (0.17, 2.39)
    cov_log_cav_logit <- -0.324
    label("Log-odds of response per natural-log unit of first-month Cavg (unitless)") # Table 18, PDF p. 201 (review p. 64), 'Log CAVG (ug/mL)': estimate -0.324 (SE 0.2), p = 0.105, OR 0.723 (0.488, 1.088)
    addSd_prob_orr <- fixed(0.001)
    label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_orr <- logit_ref +
      cov_log_cav_logit * log(CAV)
    prob_orr <- expit(logit_orr)
    # Deterministic event probability; sample binary outcomes with
    # rbinom(n, 1, prob_orr) on the rxSolve output.
    prob_orr ~ add(addSd_prob_orr)
  })
}
