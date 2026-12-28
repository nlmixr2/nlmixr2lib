Gupta_2017b_ixazomib_vgpr <- function() {
  description <- paste(
    "Binomial logistic-regression exposure-efficacy model for very good partial response or better as a",
    "function of the ixazomib AUC per day time-averaged from the first dose",
    "to the first confirmed best response (or treatment discontinuation or start of alternative therapy), in adults with relapsed/refractory multiple",
    "myeloma treated with ixazomib 4 mg plus lenalidomide and dexamethasone",
    "(Gupta 2017, TOURMALINE-MM1 IRd arm, n = 338). The probability is",
    "expit(-0.366 + 0.00299551 * AUC_IXAZ_EVT), with the exposure in",
    "ng*h/mL/day entering linearly and uncentred.",
    "The relationship is NOT statistically significant (OR 1.003 per ng*h/mL/day, p = 0.2041); the model is packaged so that the null result is reproducible.",
    "The slope is log(1.003), the printed odds ratio per 1 ng*h/mL/day.",
    "The paper prints no intercept; it was recovered from the fitted curve",
    "of Figure 3b with the slope held at the printed value. There is no",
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
    concentration = "prob_vgpr_central (probability of very good partial response or better, 0-1; also logit_vgpr_central)"
  )

  covariateData <- list(
    AUC_IXAZ_EVT = list(
      description = "Individual ixazomib AUC per day time-averaged from day 1 of cycle 1 to the time of the first confirmed best response, treatment discontinuation or the start of alternative therapy (Supplementary Methods); for an event after the last dosing cycle the window ends at the end of that cycle. Supplied as data: this model has no PK layer; the source derived it from the individual CL/F of the Gupta 2017 population PK model and the actual dosing history (Gupta 2017 Target Oncol Methods, Exposure-Response Analysis).",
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
        "In this model the exposure enters with slope log(1.003) per ng*h/mL/day."
      ),
      source_name = "Time averaged exposure (ng*h/mL/day)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 338L,
    n_studies = 1L,
    n_observations = "338 binary best-response records (independent review committee, IMWG 2011), one per response-evaluable patient; observed 171/338; quartiles 32/85, 45/84, 49/85, 45/84 (Gupta 2017 Table 2)",
    disease_state = "Relapsed and/or refractory multiple myeloma after one to three prior therapies, ixazomib plus lenalidomide and dexamethasone (IRd) arm of the phase III TOURMALINE-MM1 trial (NCT01564537), first interim analysis (median follow-up about 15 months). Response and progression by an independent review committee (IMWG 2011 criteria); adverse events graded by NCI CTCAE v4.03.",
    dose_range = "Ixazomib 4.0 mg orally on days 1, 8 and 15 of 28-day cycles (first dose reduction 3.0 mg) with lenalidomide 25 mg on days 1-21 and dexamethasone 40 mg on days 1, 8, 15 and 22. The placebo-Rd comparator arm contributes no ixazomib exposure and is not modelled.",
    regions = "Global (TOURMALINE-MM1); per-region counts not reported in this paper.",
    age_range = "Not reported for the exposure-response analysis set in this paper (see Moreau 2016, N Engl J Med 374:1621-1634, for TOURMALINE-MM1 demographics).",
    weight_range = "Not reported for the exposure-response analysis set in this paper.",
    notes = "347 of the 360 intent-to-treat IRd patients (96 percent) had sufficient pharmacokinetic data to estimate CL/F and were included in the exposure-safety and time-to-dose-reduction analyses; 342 in the exposure-PFS analysis (five censored at randomisation) and 338 in the exposure-response analysis (nine not response-evaluable) (Gupta 2017 Methods). Observed very good partial response or better 171/338; quartiles 32/85, 45/84, 49/85, 45/84 (Table 2)."
  )

  ini({
    # Gupta 2017 Figure 3b: logit(p) = logit_ref + cov_auc_logit * AUC_IXAZ_EVT.
    # The intercept is read off the fitted (black) curve of the panel with
    # the slope held at the value below; the vignette checks it against
    # the observed event total and the per-quartile counts.
    logit_ref <- -0.366; label("Logit of the probability of very good partial response or better at zero ixazomib exposure (unitless)") # figure-derived: Figure 3b fitted curve with the slope fixed; observed 171/338; quartiles 32/85, 45/84, 49/85, 45/84
    cov_auc_logit <- log(1.003); label("Log-odds of very good partial response or better per 1 ng*h/mL/day increase in AUC_IXAZ_EVT (unitless)") # Gupta 2017 Results, Exposure-Clinical Response Analysis: OR 1.003 per 1 ng*h/mL/day (95 percent CI 0.998-1.008, p = 0.2041)

    # The source is a binomial logistic regression (Bernoulli likelihood, no
    # random effects). This residual exists only so rxode2 has an error
    # model to attach to the typical-value probability.
    addSd_prob_vgpr_central <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Exposure enters linearly and uncentred, so logit_ref is the logit at
    # zero exposure, an extrapolation below the observed range.
    logit_vgpr_central <- logit_ref + cov_auc_logit * AUC_IXAZ_EVT

    prob_vgpr_central <- expit(logit_vgpr_central)

    prob_vgpr_central ~ add(addSd_prob_vgpr_central)
  })
}
