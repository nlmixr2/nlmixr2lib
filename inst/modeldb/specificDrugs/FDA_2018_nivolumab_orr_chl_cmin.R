FDA_2018_nivolumab_orr_chl_cmin <- function() {
  description <- "Logistic-regression exposure-response model for the probability of objective response (ORR) in relapsed or refractory classical Hodgkin lymphoma on nivolumab (FDA reviewer analysis in BLA 125554/S-048, 2018; N = 101), with first-month Cmin (natural log) as the exposure metric. Output prob_orr. No random effect or residual error is estimated; exposure enters as a data column (no PK layer; the exposures came from the population PK model, see FDA_2018_nivolumab)."
  reference <- "U.S. Food and Drug Administration. BLA 125554/S-048 (Opdivo, nivolumab; 480 mg every 4 weeks dosing regimen) Multi-disciplinary Review, Office of Clinical Pharmacology Review, Appendix 4.3 Exposure Response Analyses (analyses conducted by the FDA reviewer). Reference ID 4228283; approval date March 5, 2018. https://www.accessdata.fda.gov/drugsatfda_docs/nda/2018/125554Orig1s048.pdf Coefficients from Table 17, PDF p. 199 (review p. 62)."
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
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "The source coefficient is per g/dL (US convention of the BMS data sets; the review prints no unit, but per-g/L effects of this size would be implausibly strong). The canonical column is in g/L, so the model divides ALB by 10.",
      source_name = "Albumin / BALB"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 101L,
    n_studies = 2L,
    age_range = "Adults; demographics of the exposure-response analysis population are not printed in the review",
    weight_range = "not printed in the review",
    sex_female_pct = NA_real_,
    disease_state = "Relapsed or refractory classical Hodgkin lymphoma after autologous HSCT (CA209039, CA209205)",
    dose_range = "Nivolumab IV 3 mg/kg every 2 weeks",
    regions = "Global",
    notes = "Section 4.3.1.8. Baseline albumin is retained in the Cmin model only."
  )

  ini({
    # Table 17, PDF p. 199 (review p. 62): logistic-regression estimates on the logit
    # scale, transcribed as printed.
    logit_ref <- -2.371
    label("Logit of objective response with all covariate terms at zero (unitless)") # Table 17, PDF p. 199 (review p. 62), 'Intercept': estimate -2.371 (SE 3.116), p = 0.447, OR 0.093 (0, 43.876)
    cov_alb_logit <- -0.871
    label("Log-odds of response per g/dL of baseline albumin (dL/g)") # Table 17, PDF p. 199 (review p. 62), 'BALB': estimate -0.871 (SE 0.442), p = 0.049, OR 0.418 (0.166, 0.955)
    cov_log_ctrough_logit <- 1.826
    label("Log-odds of response per natural-log unit of first-month Cmin (unitless)") # Table 17, PDF p. 199 (review p. 62), 'Log Cmin (ug/mL)': estimate 1.826 (SE 0.973), p = 0.06, OR 6.208 (0.964, 45.378)
    addSd_prob_orr <- fixed(0.001)
    label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_orr <- logit_ref +
      cov_alb_logit * (ALB / 10) +
      cov_log_ctrough_logit * log(CTROUGH)
    prob_orr <- expit(logit_orr)
    # Deterministic event probability; sample binary outcomes with
    # rbinom(n, 1, prob_orr) on the rxSolve output.
    prob_orr ~ add(addSd_prob_orr)
  })
}
