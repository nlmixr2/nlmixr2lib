FDA_2007_sunitinib_pr_all <- function() {
  description <- paste(
    "Logistic-regression exposure-response model for the probability of a",
    "best confirmed investigator-assessed RECIST partial response in adults",
    "with metastatic renal cell carcinoma treated with oral sunitinib",
    "(50 mg once daily, 4 weeks on / 2 weeks off), fitted by the sponsor to",
    "the pooled first- and second-line dataset (studies RTKC-0511-014,",
    "A6181006 and A6181034; FDA 2007 Pharmacometrics Review Table PM4,",
    "'ALL DATA'). logit(P) = -1.38 + 0.50 * AUC_SUNITOT, where AUC_SUNITOT",
    "is the steady-state 24 h AUC of total drug (sunitinib plus SU12662) in",
    "ug*h/mL. The exposure slope did not reach significance (p = 0.0727).",
    "No PK layer, no between-subject variability and no residual error;",
    "the exposure is supplied as data. Sibling fits to the first-line and",
    "second-line subsets are FDA_2007_sunitinib_pr_1l and",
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
    n_subjects = 192L,
    n_studies = 3L,
    age_range = "study means 56, 59 and 62 years",
    weight_range = "study means 88 kg",
    sex_female_pct = 34.4,
    race_ethnicity = c(White = 92.7, Black = 1.6, Asian_Pacific_Islander = 2.6, Other = 3.1),
    disease_state = "Metastatic renal cell carcinoma: 148 cytokine-refractory (second-line; studies RTKC-0511-014 and A6181006) and 44 treatment-naive (first-line; study A6181034) patients with PK data.",
    dose_range = "Sunitinib 50 mg orally once daily on schedule 4/2 (4 weeks on, 2 weeks off), with dose reductions to 25-37.5 mg (range 25-62.5 mg).",
    regions = "Multinational (sponsor phase 2 and phase 3 trials).",
    notes = "Table PM2 of the review (192 patients with PK data: 126 male, 66 female). The logistic analysis was limited to patients with confirmed RECIST scores; Table PM3 (second table of that number) lists 92, 54 and 42 response-evaluable patients in studies A6181006, RTKC-0511-014 and A6181034, with 35, 23 and 13 partial responses. The exact number in this fit is not printed."
  )

  ini({
    logit_ref <- -1.38; label("Logit of the partial-response probability at zero total-drug AUC, intercept (unitless)") # Table PM4 'ALL DATA (study 14, 1006, 1034)' Intercept -1.38 (SE 0.59, p = 0.0185)
    cov_auc_sunitot_logit <- 0.50; label("Change in the partial-response logit per unit total-drug AUC (mL/(ug*h))") # Table PM4 'ALL DATA' AUCT 0.50 (SE 0.28, p = 0.0727); odds ratio 1.65 (0.96 - 2.86)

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
