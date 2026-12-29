Gupta_2020_brigatinib_iorr <- function() {
  description <- paste0(
    "Binomial logistic-regression exposure-EFFICACY model for ",
    "intracranial objective response (complete or partial response of ",
    "central-nervous-system lesions) as a function of ",
    "the natural log of the brigatinib daily AUC time-averaged from the ",
    "first dose to the best intracranial response, in adults with ALK-positive ",
    "non-small cell lung cancer pooled from the phase I/II brigatinib ",
    "trial (NCT01449461) and the randomized phase II ALTA trial ",
    "(NCT02094573) (Gupta 2020, intracranial response analysis set, n = 88). The probability is ",
    "expit(-4.7783 + 0.5605 * log(AUC)), with AUC in ng*h/mL ",
    "(AUC_BRIG_EVT * 1000). The relationship is NOT statistically ",
    "significant (P = 0.121), although the paper notes a graphical trend ",
    "toward a greater probability of intracranial response with ",
    "increasing exposure. The model is packaged so that ",
    "the null result is reproducible rather than merely asserted. ",
    "Gupta_2020_brigatinib_iorr_eot is the same regression on the exposure ",
    "averaged over the whole treatment. There is no PK layer and no ODE: ",
    "the exposure metric is supplied as a data column, derived in the ",
    "source analysis from the individual post hoc parameters of the ",
    "population PK model packaged as Gupta_2021_brigatinib. No ",
    "between-subject random effect and no residual error are estimated ",
    "(Bernoulli likelihood)."
  )
  reference <- paste(
    "Gupta N, Wang X, Offman E, Rich B, Kerstein D, Hanley M,",
    "Diderichsen PM, Zhang P, Venkatakrishnan K. (2020).",
    "Brigatinib Dose Rationale in Anaplastic Lymphoma Kinase-Positive",
    "Non-Small Cell Lung Cancer: Exposure-Response Analyses of Pivotal ALTA",
    "Study. CPT Pharmacometrics Syst Pharmacol 9:718-730.",
    "doi:10.1002/psp4.12569.",
    "Individual brigatinib exposures derive from the population PK model",
    "of Gupta 2021; see modellib('Gupta_2021_brigatinib')."
  )
  vignette <- "Gupta_2020_brigatinib_exposure_response"
  units <- list(
    time = "n/a (static landmark exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_BRIG_EVT covariate column)",
    concentration = "prob_icorr (probability of an intracranial objective response, 0-1; also logit_icorr)"
  )

  covariateData <- list(
    AUC_BRIG_EVT = list(
      description = "Individual brigatinib daily AUC time-averaged from the first dose to the best intracranial response (Gupta 2020 Table 2: 'time-averaged AUC until best intracranial response'). Supplied as data: this model has no PK layer.",
      units = "ug*h/mL/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters on the natural-log scale in ng*h/mL, log(1000 *",
        "AUC_BRIG_EVT). Derived from the individual predicted",
        "concentration-time profile of the Gupta 2021 population PK model",
        "and the actual dosing history. Supplementary Figure S2b plots",
        "observed values of about 3 to 63 ug*h/mL/day (medians about 11 in",
        "non-responders and 14 in responders)."
      ),
      source_name = "Time-averaged AUC until IOR (h*ng/mL)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 88L,
    n_studies = 2L,
    n_observations = "88 binary intracranial-objective-response records, one per patient; 55 responders and 33 non-responders (Supplementary Figure S2)",
    age_range = "18-83 years (median 54; Gupta 2020 Table 1, efficacy population n = 279)",
    weight_range = "not reported for the exposure-response populations",
    sex_female_pct = 55.2,
    race_ethnicity = c(White = 70.6, Asian = 26.5, Black = 1.4),
    disease_state = "Locally advanced or metastatic ALK-positive non-small cell lung cancer; ALTA patients had progressed on crizotinib. ECOG 0 / 1 / 2 in 36.9 / 58.4 / 4.7 percent; prior chemotherapy 73.8 percent; brain metastases at baseline 19.7 percent.",
    dose_range = "Phase I/II: brigatinib 60-240 mg/day in the ALK-positive NSCLC efficacy subset. ALTA: 90 mg once daily or 180 mg once daily after a 7-day lead-in at 90 mg.",
    regions = "Multinational (phase I/II and ALTA); per-region counts not reported.",
    notes = "The demographics are those of the 279-patient efficacy exposure-response population (Table 1); the iORR regression used 88 patients with an intracranial response assessment (Supplementary Figure S2); the paper does not define this subset, which is larger than the 55 patients flagged with brain metastases at baseline in Table 1. Observed ALTA intracranial ORR in patients with measurable brain metastases 50 percent (90 mg) and 67 percent (180 mg)."
  )

  ini({
    # Gupta 2020 Table 2, 'Logistic regression estimates for iORR and
    # time-averaged AUC', block 'Time-averaged AUC until best intracranial
    # response'.
    # The column headed SD is the standard error of the estimate.
    logit_ref <- -4.7783; label("Logit of the probability of intracranial objective response at a time-averaged AUC of 1 ng*h/mL (unitless)") # Table 2, iORR, until best intracranial response: Intercept -4.7783 (SD 3.4094), P = 0.161
    cov_auc_logit <- 0.5605; label("Log-odds of intracranial objective response per unit natural log of the time-averaged AUC (unitless)") # Table 2, iORR, until best intracranial response: Log (time-averaged AUC until best intracranial response) 0.5605 (SD 0.3615), P = 0.121

    # The source is a binomial logistic regression (Bernoulli likelihood,
    # no random effects). The tiny additive residual below exists only so
    # rxode2 has an error model to attach to the typical-value
    # probability; it is not a published quantity.
    addSd_prob_icorr <- fixed(0.001); label("Placeholder additive residual SD on the typical-value response probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # The exposure enters as the natural log of the time-averaged AUC in
    # ng*h/mL; AUC_BRIG_EVT is in ug*h/mL/day.
    logit_icorr <- logit_ref + cov_auc_logit * log(1000 * AUC_BRIG_EVT)

    prob_icorr <- expit(logit_icorr)

    prob_icorr ~ add(addSd_prob_icorr)
  })
}
