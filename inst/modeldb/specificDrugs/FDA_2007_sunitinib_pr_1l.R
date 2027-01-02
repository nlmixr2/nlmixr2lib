FDA_2007_sunitinib_pr_1l <- function() {
  description <- paste(
    "Logistic-regression exposure-response model for the probability of a",
    "best confirmed investigator-assessed RECIST partial response in adults",
    "with metastatic renal cell carcinoma treated with oral sunitinib",
    "(50 mg once daily, 4 weeks on / 2 weeks off), fitted by the sponsor to",
    "the first-line (treatment-naive) subset (study A6181034; FDA 2007",
    "Pharmacometrics Review Table PM4, 'FIRST-LINE'). logit(P) = -0.10 -",
    "0.23 * AUC_SUNITOT, where AUC_SUNITOT is the steady-state 24 h AUC of",
    "total drug (sunitinib plus SU12662) in ug*h/mL. No relationship was",
    "found (slope p = 0.7546); the review attributes this to the small",
    "subset of first-line patients with PK data.",
    "No PK layer, no between-subject variability and no residual error;",
    "the exposure is supplied as data. Sibling fits to the pooled dataset",
    "and the second-line subset are FDA_2007_sunitinib_pr_all and",
    "FDA_2007_sunitinib_pr_2l."
  )
  reference <- paste(
    "US Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Sutent (sunitinib malate) capsules, NDA 021938 (supplements S-002 to S-005)",
    "and NDA 021968 (supplements S-002 to S-006): Clinical Pharmacology and",
    "Biopharmaceutics Review, Section 5 Pharmacometrics Review (exposure-response",
    "analyses in metastatic renal cell carcinoma). Action date 2 February 2007.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2007/021938_s002_sutent.pdf",
    sep = " "
  )
  vignette <- "FDA_2007_sunitinib_mrcc_exposure_response"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_SUNITOT covariate column)",
    concentration = "prob_pr_investigator (probability of a best confirmed partial response, 0-1)"
  )

  covariateData <- list(
    AUC_SUNITOT = list(
      description = "Steady-state AUC over the 24 h dosing interval of total drug (sunitinib plus its active metabolite SU12662), per subject, computed by the sponsor as average dose / (CL/F)_sunitinib + 0.21 * average dose / (CL/F)_SU12662 from individual base-model population PK clearances.",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Uncentred: the intercept is the logit at zero exposure. Review median 1.99 ug*h/mL (lowest-quartile mean 1.34, highest-quartile mean 2.78). The review text writes the unit as ng.h/mL but its figure axes read ug*hr/ml, which is the scale consistent with sunitinib CL/F of 34-62 L/h.",
      source_name = "AUCT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 44L,
    n_studies = 1L,
    age_range = "study mean 62 years",
    weight_range = "study means 88 kg",
    sex_female_pct = 34.1,
    race_ethnicity = c(White = 97.7, Asian_Pacific_Islander = 2.3),
    disease_state = "Treatment-naive (first-line) metastatic renal cell carcinoma, sunitinib arm of the randomised phase 3 study A6181034 (sunitinib versus interferon-alfa), patients with PK data.",
    dose_range = "Sunitinib 50 mg orally once daily on schedule 4/2 (4 weeks on, 2 weeks off), with dose reductions (range 25-50 mg).",
    regions = "Multinational (sponsor phase 2 and phase 3 trials).",
    notes = "Table PM2 of the review (study A6181034: 44 patients with PK data, 29 male, 15 female). Table PM3 (second table of that number) lists 42 response-evaluable patients with 13 partial responses (printed 30.1%). The exact number in this fit is not printed."
  )

  ini({
    logit_ref <- -0.10; label("Logit of the partial-response probability at zero total-drug AUC, intercept (unitless)") # Table PM4 'FIRST-LINE (study 1034)' Intercept -0.10 (SE 1.42, p = 0.9463)
    cov_auc_sunitot_logit <- -0.23; label("Change in the partial-response logit per unit total-drug AUC (mL/(ug*h))") # Table PM4 'FIRST-LINE (study 1034)' AUCT -0.23 (SE 0.74, p = 0.7546); no odds ratio printed

    # No between-subject variability and no residual error are estimated in
    # the source logistic regression (SAS, Bernoulli likelihood).
    addSd_prob_pr_investigator <- fixed(0.001); label("Placeholder additive residual SD on the partial-response probability; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_pr <- logit_ref + cov_auc_sunitot_logit * AUC_SUNITOT
    prob_pr_investigator <- expit(logit_pr)
    prob_pr_investigator ~ add(addSd_prob_pr_investigator)
  })
}
