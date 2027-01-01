FDA_2016_reslizumab_muscle_cav <- function() {
  description <- paste(
    "Logistic-regression exposure-safety model for the probability of a muscle",
    "disorder adverse event with intravenous reslizumab in patients with",
    "asthma (4 studies, n = 1100, 59 events): logit(p) = intercept + slope *",
    "Cav,ss + slope * age, with the steady-state average reslizumab",
    "concentration (Cav,ss) and age entering linearly and uncentred. The",
    "Cav,ss slope is small and not significant (p = 0.86). No PK layer: Cav,ss",
    "is supplied as the CAV covariate. Fitted by the FDA reviewer (SAS,",
    "CAVSS.sas), FDA BLA 761033 Clinical Pharmacology Review Table 17."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology Review",
    "(Pediatric Clinical Pharmacology Review, PREA): BLA 761033 ORIG-1",
    "(Cinqair / reslizumab; applicant Teva). Reference ID 3861614; approval",
    "2016-03-23. Section 4.2 Appendix - Pharmacometrics Review, Section 3.4,",
    "Table 17 (reviewer's analysis; control stream CAVSS.sas). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/761033%20reslizumab%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2016_reslizumab"
  units <- list(
    time = "n/a (static landmark exposure-safety model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_muscle_disorder (probability of a muscle disorder adverse event, 0-1)"
  )

  covariateData <- list(
    CAV = list(
      description = "Steady-state average serum reslizumab concentration Cav,ss for the patient's regimen; 0 for placebo",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Individual Cav,ss predicted by the sponsor population PK model",
        "(modellib('FDA_2016_reslizumab')). Enters the logit linearly and",
        "uncentred. Phase 3 3 mg/kg Cav,ss quartile limits 18.3, 37.2, 44.4,",
        "54.1 and 92.4 ug/mL (Review Table 5)."
      ),
      source_name = "CAVSS"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the logit linearly and uncentred (the intercept is the logit at age 0).",
      source_name = "AGE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1100L,
    n_studies = 4L,
    n_observations = "1100 binary records (59 patients with a muscle disorder adverse event)",
    disease_state = "Asthma (Studies 10, 290, 3081 and 3082)",
    dose_range = "Intravenous reslizumab 0.3, 1 or 3 mg/kg and placebo",
    age_range = "12-77 years",
    notes = paste(
      "Muscle disorder adverse events defined by a broad Standardised MedDRA",
      "Query muscle-disorder category. Incidence 26/466 (5.6%) on placebo,",
      "6/174 (3.4%) at 0.3 mg/kg, 7/73 (9.6%) at 1 mg/kg and 20/387 (5.2%) at",
      "3 mg/kg (Review Table 7). Fitted by the FDA reviewer with SAS PROC",
      "LOGISTIC (dataset aefirst.xpt)."
    )
  )

  paper_specific_compartments <- c("prob_muscle_disorder")

  ini({
    # Table 17 (Review p. 105 / PDF p. 102), 'Analysis of Maximum Likelihood Estimates'.
    logit_ref <- -3.9035; label("Logit of the muscle disorder probability at Cav,ss = 0 and age 0 (unitless)") # Table 17 'Intercept' -3.9035 (SE 0.5247, p < 0.0001)
    cov_cav_logit <- -0.00107; label("Change in the logit per ug/mL of Cav,ss (1/(ug/mL))") # Table 17 'CAVSS' -0.00107 (SE 0.00599, p = 0.8588)
    cov_age_logit <- 0.0222; label("Change in the logit per year of age (1/year)") # Table 17 'AGE' 0.0222 (SE 0.0101, p = 0.0286)

    # The source likelihood is Bernoulli; rxode2 needs an observation
    # declaration, so the probability carries a placeholder residual.
    addSd_prob_muscle_disorder <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    logit_muscle_disorder <- logit_ref + cov_cav_logit * CAV + cov_age_logit * AGE
    prob_muscle_disorder <- expit(logit_muscle_disorder)
    prob_muscle_disorder ~ add(addSd_prob_muscle_disorder)
  })
}
