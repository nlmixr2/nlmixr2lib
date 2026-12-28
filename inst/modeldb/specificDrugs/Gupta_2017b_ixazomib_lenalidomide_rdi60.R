Gupta_2017b_ixazomib_lenalidomide_rdi60 <- function() {
  description <- paste(
    "Binomial logistic-regression model for the probability that a patient",
    "keeps a lenalidomide relative dose intensity (RDI, dose received divided",
    "by dose prescribed) of at least 60 percent, as a function of the",
    "individual ixazomib AUC from time zero to infinity, in adults with",
    "relapsed/refractory multiple myeloma treated with ixazomib 4 mg plus",
    "lenalidomide 25 mg and dexamethasone (Gupta 2017, TOURMALINE-MM1 IRd",
    "arm, n = 347). The 60 percent cut-off is one lenalidomide dose level",
    "(25 to 15 mg). The probability is expit(3.480 - 0.0012978 * AUC_IXAZ_INF),",
    "with the exposure in ng*h/mL entering linearly and uncentred: a higher",
    "ixazomib exposure lowers the probability of maintaining lenalidomide dose",
    "intensity (p < 0.0001). The paper prints no coefficient for this",
    "regression; intercept and slope were both recovered from the fitted",
    "curve of Figure 6. There is no PK layer and no ODE: the exposure is a",
    "data column derived in the source from the individual CL/F of the",
    "population PK model packaged as Gupta_2017_ixazomib. No between-subject",
    "variability and no residual error are estimated (Bernoulli likelihood).",
    "Fourteen companion exposure-response models in the",
    "Gupta_2017b_ixazomib_* family."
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
    dosing = "n/a (no dose events; exposure enters as the AUC_IXAZ_INF covariate column)",
    concentration = "prob_lenalidomide_rdi60 (probability of a lenalidomide relative dose intensity >= 60 percent, 0-1; also logit_lenalidomide_rdi60)"
  )

  covariateData <- list(
    AUC_IXAZ_INF = list(
      description = "Individual ixazomib AUC from time zero to infinity (Gupta 2017 Target Oncol Figure 6, 'AUCinf'). Supplied as data: this model has no PK layer; the source derived it from the individual CL/F of the Gupta 2017 population PK model.",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The paper does not state the dose behind AUCinf. Its values (Figure",
        "6 quartile bounds 360, 872, 1198, 1573 and 2993 ng*h/mL, read from",
        "the exposure bar) match the 4 mg dose divided by the individual",
        "CL/F: 4 mg / 3.21 L/h = 1247 ng*h/mL at the typical CL/F of",
        "Gupta_2017_ixazomib against a figure median of about 1200. With",
        "linear PK this equals the steady-state AUC over one weekly dosing",
        "interval. Enters LINEARLY and uncentred with slope -0.0012978 per",
        "ng*h/mL (figure-derived). Distinct from AUC_IXAZ_EVT, which is a",
        "per-day average over an endpoint-specific window."
      ),
      source_name = "AUCinf (ng*h/mL)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 347L,
    n_studies = 1L,
    n_observations = "347 binary lenalidomide RDI >= 60 percent records, one per patient; observed 295/347; quartiles 81/87, 80/87, 71/87, 63/86 (Gupta 2017 Figure 6)",
    disease_state = "Relapsed and/or refractory multiple myeloma after one to three prior therapies, ixazomib plus lenalidomide and dexamethasone (IRd) arm of the phase III TOURMALINE-MM1 trial (NCT01564537), first interim analysis (median follow-up about 15 months). Response and progression by an independent review committee (IMWG 2011 criteria); adverse events graded by NCI CTCAE v4.03.",
    dose_range = "Ixazomib 4.0 mg orally on days 1, 8 and 15 of 28-day cycles (first dose reduction 3.0 mg) with lenalidomide 25 mg on days 1-21 and dexamethasone 40 mg on days 1, 8, 15 and 22. The placebo-Rd comparator arm contributes no ixazomib exposure and is not modelled.",
    regions = "Global (TOURMALINE-MM1); per-region counts not reported in this paper.",
    age_range = "Not reported for the exposure-response analysis set in this paper (see Moreau 2016, N Engl J Med 374:1621-1634, for TOURMALINE-MM1 demographics).",
    weight_range = "Not reported for the exposure-response analysis set in this paper.",
    notes = "347 of the 360 intent-to-treat IRd patients (96 percent) had sufficient pharmacokinetic data to estimate CL/F (Gupta 2017 Methods). The relationship was obtained within the TOURMALINE-MM1 dose-modification rules, under which lenalidomide was reduced before ixazomib for specific toxicities (platelets < 30 x 10^9/L, absolute neutrophil count < 0.5 x 10^9/L, grade 2/3 rash). Similar relationships were reported for RDI cut-offs of 70 and 80 percent (data not shown). Observed RDI >= 60 percent in 295/347 (Figure 6)."
  )

  ini({
    # Gupta 2017 Figure 6: logit(p) = logit_ref + cov_auc_logit * AUC_IXAZ_INF.
    # No coefficient is printed (Results: 'The relationship was significant
    # (p < 0.0001)'). Both values are a straight-line fit on the logit scale
    # to the fitted (black) curve over 400-2000 ng*h/mL, where the curve is
    # drawn through dense data; the vignette checks them against the
    # per-quartile counts printed in the panel.
    logit_ref <- 3.480; label("Logit of the probability of a lenalidomide RDI >= 60 percent at zero ixazomib exposure (unitless)") # figure-derived: Figure 6 fitted curve; observed 295/347, quartiles 81/87, 80/87, 71/87, 63/86
    cov_auc_logit <- -0.0012978; label("Log-odds of a lenalidomide RDI >= 60 percent per 1 ng*h/mL increase in AUC_IXAZ_INF (unitless)") # figure-derived: Figure 6 fitted curve (no coefficient printed; Results p < 0.0001)

    # The source is a binomial logistic regression (Bernoulli likelihood, no
    # random effects). This residual exists only so rxode2 has an error
    # model to attach to the typical-value probability.
    addSd_prob_lenalidomide_rdi60 <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Exposure enters linearly and uncentred, so logit_ref is the logit at
    # zero exposure, an extrapolation below the observed range.
    logit_lenalidomide_rdi60 <- logit_ref + cov_auc_logit * AUC_IXAZ_INF

    prob_lenalidomide_rdi60 <- expit(logit_lenalidomide_rdi60)

    prob_lenalidomide_rdi60 ~ add(addSd_prob_lenalidomide_rdi60)
  })
}
