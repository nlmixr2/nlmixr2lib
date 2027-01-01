FDA_2016_reslizumab_muscle_ctrough <- function() {
  description <- paste(
    "Logistic-regression exposure-safety model for the probability of a muscle",
    "disorder adverse event with intravenous reslizumab in patients with",
    "asthma (4 studies, n = 1100, 59 events): logit(p) = intercept + slope *",
    "Cmin + slope * age, with the trough reslizumab concentration (Cmin) and",
    "age entering linearly and uncentred. The Cmin slope is not significant",
    "(p = 0.21). No PK layer: Cmin is supplied as the CTROUGH covariate.",
    "Fitted by the FDA reviewer (SAS), FDA BLA 761033 Clinical Pharmacology",
    "Review Table 18."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology Review",
    "(Pediatric Clinical Pharmacology Review, PREA): BLA 761033 ORIG-1",
    "(Cinqair / reslizumab; applicant Teva). Reference ID 3861614; approval",
    "2016-03-23. Section 4.2 Appendix - Pharmacometrics Review, Section 3.4,",
    "Table 18 (reviewer's analysis; control stream CAVSS.sas, output CMIN.pdf). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/761033%20reslizumab%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2016_reslizumab"
  units <- list(
    time = "n/a (static landmark exposure-safety model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "prob_muscle_disorder (probability of a muscle disorder adverse event, 0-1)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Trough serum reslizumab concentration Cmin for the patient's regimen; 0 for placebo",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Individual Cmin from the sponsor population PK model",
        "(modellib('FDA_2016_reslizumab')); the review does not state whether",
        "it is the steady-state or the first-interval trough. Units ug/mL, as",
        "the review reports Cmin in its Table 2.7 (dose-normalised geometric mean",
        "3.47 and 5.02 ug/mL per mg/kg in patients with and without a muscle",
        "disorder). Enters the logit linearly and uncentred."
      ),
      source_name = "CMIN"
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
    # Table 18 (Review p. 105 / PDF p. 102), 'Analysis of Maximum Likelihood
    # Estimates'. The table title says Cav,ss; its exposure row is CMIN.
    logit_ref <- -3.8124; label("Logit of the muscle disorder probability at Cmin = 0 and age 0 (unitless)") # Table 18 'Intercept' -3.8124 (SE 0.5212, p < 0.0001)
    cov_ctrough_logit <- -0.0147; label("Change in the logit per ug/mL of Cmin (1/(ug/mL))") # Table 18 'CMIN' -0.0147 (SE 0.0117, p = 0.2078)
    cov_age_logit <- 0.0223; label("Change in the logit per year of age (1/year)") # Table 18 'AGE' 0.0223 (SE 0.0101, p = 0.0272)

    # The source likelihood is Bernoulli; rxode2 needs an observation
    # declaration, so the probability carries a placeholder residual.
    addSd_prob_muscle_disorder <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    logit_muscle_disorder <- logit_ref + cov_ctrough_logit * CTROUGH + cov_age_logit * AGE
    prob_muscle_disorder <- expit(logit_muscle_disorder)
    prob_muscle_disorder ~ add(addSd_prob_muscle_disorder)
  })
}
