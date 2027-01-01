FDA_2007_sunitinib_pr_2l <- function() {
  description <- paste(
    "Logistic-regression exposure-response model for the probability of a",
    "best confirmed investigator-assessed RECIST partial response in adults",
    "with metastatic renal cell carcinoma treated with oral sunitinib",
    "(50 mg once daily, 4 weeks on / 2 weeks off), fitted by the sponsor to",
    "the second-line (cytokine-refractory) subset (studies RTKC-0511-014",
    "and A6181006; FDA 2007 Pharmacometrics Review Table PM4,",
    "'SECOND-LINE'). logit(P) = -1.60 + 0.62 * AUC_SUNITOT, where",
    "AUC_SUNITOT is the steady-state 24 h AUC of total drug (sunitinib plus",
    "SU12662) in ug*h/mL (slope p = 0.0445; odds ratio 1.86 per ug*h/mL).",
    "No PK layer, no between-subject variability and no residual error;",
    "the exposure is supplied as data. Sibling fits to the pooled dataset",
    "and the first-line subset are FDA_2007_sunitinib_pr_all and",
    "FDA_2007_sunitinib_pr_1l."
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
    n_subjects = 148L,
    n_studies = 2L,
    age_range = "study means 56 and 59 years",
    weight_range = "study means 88 kg",
    sex_female_pct = 34.5,
    race_ethnicity = c(White = 91.2, Black = 2.0, Asian_Pacific_Islander = 2.7, Other = 4.1),
    disease_state = "Cytokine-refractory (second-line) metastatic renal cell carcinoma, single-arm phase 2 studies RTKC-0511-014 and A6181006, patients with PK data.",
    dose_range = "Sunitinib 50 mg orally once daily on schedule 4/2 (4 weeks on, 2 weeks off), with dose reductions (range 25-62.5 mg).",
    regions = "Multinational (sponsor phase 2 and phase 3 trials).",
    notes = "Table PM2 of the review (148 patients with PK data: 97 male, 51 female). Table PM3 (second table of that number) lists 92 and 54 response-evaluable patients in studies A6181006 and RTKC-0511-014, with 35 and 23 partial responses. The exact number in this fit is not printed."
  )

  ini({
    logit_ref <- -1.60; label("Logit of the partial-response probability at zero total-drug AUC, intercept (unitless)") # Table PM4 'SECOND-LINE (study 14, 1006)' Intercept -1.60 (SE 0.66, p = 0.0149)
    cov_auc_sunitot_logit <- 0.62; label("Change in the partial-response logit per unit total-drug AUC (mL/(ug*h))") # Table PM4 'SECOND-LINE (study 14, 1006)' AUCT 0.62 (SE 0.31, p = 0.0445); odds ratio 1.86 (1.02 - 3.40)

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
