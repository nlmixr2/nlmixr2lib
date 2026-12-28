Gupta_2017b_ixazomib_fatigue_grade2 <- function() {
  description <- paste(
    "Binomial logistic-regression exposure-safety model for grade >= 2 fatigue as a",
    "function of the ixazomib AUC per day time-averaged from the first dose",
    "to the first occurrence of fatigue, in adults with relapsed/refractory multiple",
    "myeloma treated with ixazomib 4 mg plus lenalidomide and dexamethasone",
    "(Gupta 2017, TOURMALINE-MM1 IRd arm, n = 347). The probability is",
    "expit(-2.844 + 0.00600746 * AUC_IXAZ_EVT), with the exposure in",
    "ng*h/mL/day entering linearly and uncentred.",
    "The relationship is statistically significant (OR 1.006 per ng*h/mL/day, p = 0.0358). Age was a significant covariate in the multivariable model (OR 1.055 per year), but the paper prints neither the age-adjusted exposure coefficient nor an intercept for that model, so this file encodes the exposure-only regression drawn in Figure 4e (annotated p = 0.0358, the same p as the printed exposure OR).",
    "The slope is log(1.234) / 35, from the printed odds ratio per 35 ng*h/mL/day (the exposure difference between the 4 mg and 3 mg doses).",
    "The paper prints no intercept; it was recovered from the fitted curve",
    "of Figure 4e with the slope held at the printed value. There is no",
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
    concentration = "prob_fatigue_grade2 (probability of grade >= 2 fatigue, 0-1; also logit_fatigue_grade2)"
  )

  covariateData <- list(
    AUC_IXAZ_EVT = list(
      description = "Individual ixazomib AUC per day time-averaged from day 1 of cycle 1 to the first occurrence of grade >= 2 fatigue ascribed to ixazomib (or the end of the observation period for a patient without the event); a cycle 1 day 1 event is assigned the full 28-day cycle. Supplied as data: this model has no PK layer; the source derived it from the individual CL/F of the Gupta 2017 population PK model and the actual dosing history (Gupta 2017 Target Oncol Methods, Exposure-Response Analysis).",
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
        "In this model the exposure enters with slope log(1.234) / 35 per ng*h/mL/day."
      ),
      source_name = "Time averaged exposure (ng*h/mL/day)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline.",
      units = "years",
      type = "continuous",
      notes = paste(
        "Gupta 2017 Results: for grade >= 2 fatigue, age was a statistically",
        "significant covariate (OR 1.055 per year, 95 percent CI",
        "1.014-1.098, p = 0.0088). The paper prints neither the",
        "age-adjusted exposure coefficient nor an intercept or age",
        "centring, so this file encodes the exposure-only base model",
        "(Figure 4e) and documents the age effect here rather than",
        "encoding it."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 347L,
    n_studies = 1L,
    n_observations = "347 binary grade >= 2 fatigue records, one per patient; observed 40/347; quartiles 11/87, 6/87, 8/87, 15/86 (Gupta 2017 Table 3)",
    disease_state = "Relapsed and/or refractory multiple myeloma after one to three prior therapies, ixazomib plus lenalidomide and dexamethasone (IRd) arm of the phase III TOURMALINE-MM1 trial (NCT01564537), first interim analysis (median follow-up about 15 months). Response and progression by an independent review committee (IMWG 2011 criteria); adverse events graded by NCI CTCAE v4.03.",
    dose_range = "Ixazomib 4.0 mg orally on days 1, 8 and 15 of 28-day cycles (first dose reduction 3.0 mg) with lenalidomide 25 mg on days 1-21 and dexamethasone 40 mg on days 1, 8, 15 and 22. The placebo-Rd comparator arm contributes no ixazomib exposure and is not modelled.",
    regions = "Global (TOURMALINE-MM1); per-region counts not reported in this paper.",
    age_range = "Not reported for the exposure-response analysis set in this paper (see Moreau 2016, N Engl J Med 374:1621-1634, for TOURMALINE-MM1 demographics).",
    weight_range = "Not reported for the exposure-response analysis set in this paper.",
    notes = "347 of the 360 intent-to-treat IRd patients (96 percent) had sufficient pharmacokinetic data to estimate CL/F and were included in the exposure-safety and time-to-dose-reduction analyses; 342 in the exposure-PFS analysis (five censored at randomisation) and 338 in the exposure-response analysis (nine not response-evaluable) (Gupta 2017 Methods). Observed grade >= 2 fatigue 40/347; quartiles 11/87, 6/87, 8/87, 15/86 (Table 3)."
  )

  ini({
    # Gupta 2017 Figure 4e: logit(p) = logit_ref + cov_auc_logit * AUC_IXAZ_EVT.
    # The intercept is read off the fitted (black) curve of the panel with
    # the slope held at the value below; the vignette checks it against
    # the observed event total and the per-quartile counts.
    logit_ref <- -2.844; label("Logit of the probability of grade >= 2 fatigue at zero ixazomib exposure (unitless)") # figure-derived: Figure 4e fitted curve with the slope fixed; observed 40/347; quartiles 11/87, 6/87, 8/87, 15/86
    cov_auc_logit <- log(1.234) / 35; label("Log-odds of grade >= 2 fatigue per 1 ng*h/mL/day increase in AUC_IXAZ_EVT (unitless)") # Gupta 2017 Results, Exposure-Safety Analysis: OR 1.006 (95 percent CI 1.000-1.012) per 1 ng*h/mL/day (p = 0.0358); slope = log(1.234) / 35 from the printed OR 1.234 per 35 ng*h/mL/day increase, the more precise of the two

    # The source is a binomial logistic regression (Bernoulli likelihood, no
    # random effects). This residual exists only so rxode2 has an error
    # model to attach to the typical-value probability.
    addSd_prob_fatigue_grade2 <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Exposure enters linearly and uncentred, so logit_ref is the logit at
    # zero exposure, an extrapolation below the observed range.
    logit_fatigue_grade2 <- logit_ref + cov_auc_logit * AUC_IXAZ_EVT

    prob_fatigue_grade2 <- expit(logit_fatigue_grade2)

    prob_fatigue_grade2 ~ add(addSd_prob_fatigue_grade2)
  })
}
