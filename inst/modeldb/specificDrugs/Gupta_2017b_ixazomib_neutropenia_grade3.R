Gupta_2017b_ixazomib_neutropenia_grade3 <- function() {
  description <- paste(
    "Binomial logistic-regression exposure-safety model for grade >= 3 neutropenia as a",
    "function of the ixazomib AUC per day time-averaged from the first dose",
    "to the first occurrence of neutropenia, in adults with relapsed/refractory multiple",
    "myeloma treated with ixazomib 4 mg plus lenalidomide and dexamethasone",
    "(Gupta 2017, TOURMALINE-MM1 IRd arm, n = 347). The probability is",
    "expit(-1.431 + 0.000483 * AUC_IXAZ_EVT), with the exposure in",
    "ng*h/mL/day entering linearly and uncentred.",
    "The relationship is NOT statistically significant (OR 1.000, p = 0.8734); the model is packaged so that the null result is reproducible.",
    "The printed odds ratio 1.000 has no usable sign, so the slope (OR 1.00048, inside the rounding interval of the printed 1.000) was read from the same fitted curve.",
    "The paper prints no intercept; it was recovered from the fitted curve",
    "of Figure 4b with the slope held at the printed value. There is no",
    "PK layer and no ODE: the exposure is a data column derived in the",
    "source from the individual CL/F of the population PK model packaged as",
    "Gupta_2017_ixazomib. No between-subject variability and no residual",
    "error are estimated (Bernoulli likelihood). Fourteen companion",
    "exposure-response models in the Gupta_2017b_ixazomib_* family."
  )
  reference <- paste(
    "Gupta N, Yang H, Hanley MJ, Zhang S, Liu R, Kumar S, Richardson PG,",
    "Skacel T, Venkatakrishnan K. (2017). Dose and schedule selection of the",
    "oral proteasome inhibitor ixazomib in relapsed/refractory multiple",
    "myeloma: clinical and model-based analyses.",
    "Target Oncol 12(5):643-654.",
    "doi:10.1007/s11523-017-0524-3.",
    "Individual ixazomib CL/F values come from the population PK model of",
    "Gupta 2017 (Clin Pharmacokinet 56:1355-1368); see",
    "modellib('Gupta_2017_ixazomib')."
  )
  vignette <- "Gupta_2017b_ixazomib_exposure_response"
  units <- list(
    time = "n/a (static landmark exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_IXAZ_EVT covariate column)",
    concentration = "prob_neutropenia_grade3 (probability of grade >= 3 neutropenia, 0-1; also logit_neutropenia_grade3)"
  )

  covariateData <- list(
    AUC_IXAZ_EVT = list(
      description = "Individual ixazomib AUC per day time-averaged from day 1 of cycle 1 to the first occurrence of grade >= 3 neutropenia ascribed to ixazomib (or the end of the observation period for a patient without the event); a cycle 1 day 1 event is assigned the full 28-day cycle. Supplied as data: this model has no PK layer; the source derived it from the individual CL/F of the Gupta 2017 population PK model and the actual dosing history (Gupta 2017 Target Oncol Methods, Exposure-Response Analysis).",
      units = "ng*h/mL/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total ixazomib dose received before the event divided by the",
        "individual CL/F and by the days elapsed, counting the event day",
        "(a dose given on the event day is excluded), so the averaging",
        "window is endpoint- and patient-specific. Enters LINEARLY and",
        "uncentred. For an uninterrupted 4 mg regimen (three doses per",
        "28 days) the value is 3 * 4 mg / (CL/F) / 28 days, about 134",
        "ng*h/mL/day at the typical CL/F of Gupta_2017_ixazomib; the",
        "analysis-set medians are 119-124 ng*h/mL/day (Tables 2 and 3).",
        "In this model the exposure enters with slope 0.000483 per ng*h/mL/day."
      ),
      source_name = "Time averaged exposure (ng*h/mL/day)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 347L,
    n_studies = 1L,
    n_observations = "347 binary grade >= 3 neutropenia records, one per patient; observed 69/347; quartiles 16/87, 18/87, 19/87, 16/86 (Gupta 2017 Table 3)",
    disease_state = "Relapsed and/or refractory multiple myeloma after one to three prior therapies, ixazomib plus lenalidomide and dexamethasone (IRd) arm of the phase III TOURMALINE-MM1 trial (NCT01564537), first interim analysis (median follow-up about 15 months). Response and progression by an independent review committee (IMWG 2011 criteria); adverse events graded by NCI CTCAE v4.03.",
    dose_range = "Ixazomib 4.0 mg orally on days 1, 8 and 15 of 28-day cycles (first dose reduction 3.0 mg) with lenalidomide 25 mg on days 1-21 and dexamethasone 40 mg on days 1, 8, 15 and 22. The placebo-Rd comparator arm contributes no ixazomib exposure and is not modelled.",
    regions = "Global (TOURMALINE-MM1); per-region counts not reported in this paper.",
    age_range = "Not reported for the exposure-response analysis set in this paper (see Moreau 2016, N Engl J Med 374:1621-1634, for TOURMALINE-MM1 demographics).",
    weight_range = "Not reported for the exposure-response analysis set in this paper.",
    notes = "347 of the 360 intent-to-treat IRd patients (96 percent) had sufficient pharmacokinetic data to estimate CL/F and were included in the exposure-safety and time-to-dose-reduction analyses; 342 in the exposure-PFS analysis (five censored at randomisation) and 338 in the exposure-response analysis (nine not response-evaluable) (Gupta 2017 Methods). Observed grade >= 3 neutropenia 69/347; quartiles 16/87, 18/87, 19/87, 16/86 (Table 3)."
  )

  ini({
    # Gupta 2017 Figure 4b: logit(p) = logit_ref + cov_auc_logit * AUC_IXAZ_EVT.
    # The intercept is read off the fitted (black) curve of the panel with
    # the slope held at the value below; the vignette checks it against
    # the observed event total and the per-quartile counts.
    logit_ref <- -1.431; label("Logit of the probability of grade >= 3 neutropenia at zero ixazomib exposure (unitless)") # figure-derived: Figure 4b fitted curve with the slope fixed; observed 69/347; quartiles 16/87, 18/87, 19/87, 16/86
    cov_auc_logit <- 0.000483; label("Log-odds of grade >= 3 neutropenia per 1 ng*h/mL/day increase in AUC_IXAZ_EVT (unitless)") # figure-derived: Figure 4b fitted curve, free fit (OR 1.00048); the printed OR 1.000 (95 percent CI 0.995-1.006, p = 0.8734) rounds it but carries no sign

    # The source is a binomial logistic regression (Bernoulli likelihood, no
    # random effects). This residual exists only so rxode2 has an error
    # model to attach to the typical-value probability.
    addSd_prob_neutropenia_grade3 <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Exposure enters linearly and uncentred, so logit_ref is the logit at
    # zero exposure, an extrapolation below the observed range.
    logit_neutropenia_grade3 <- logit_ref + cov_auc_logit * AUC_IXAZ_EVT

    prob_neutropenia_grade3 <- expit(logit_neutropenia_grade3)

    prob_neutropenia_grade3 ~ add(addSd_prob_neutropenia_grade3)
  })
}
