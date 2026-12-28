Gupta_2017b_ixazomib_pfs <- function() {
  description <- paste(
    "Cox proportional-hazards exposure-efficacy model for progression-free",
    "survival (independent review committee, IMWG 2011) as a function of the",
    "ixazomib AUC per day time-averaged from the first dose to progression,",
    "death or censoring, in adults with relapsed/refractory multiple myeloma",
    "treated with ixazomib 4 mg plus lenalidomide and dexamethasone (Gupta",
    "2017, TOURMALINE-MM1 IRd arm, n = 342, 122 events). The model returns",
    "the RELATIVE hazard exp(log(1.002) * AUC_IXAZ_EVT), the printed hazard",
    "ratio 1.002 (95 percent CI 0.998-1.006) being per 1 ng*h/mL/day. The",
    "relationship is NOT statistically significant (p = 0.2569): exposure was",
    "not a predictor of PFS, so no covariate analysis was conducted. NO",
    "BASELINE HAZARD IS ENCODED: a Cox regression is semiparametric and leaves",
    "h0(t) unspecified, so the absolute survivor function is a quantity the",
    "fit never produced. There is no PK layer and no ODE: the exposure is a",
    "data column derived in the source from the individual CL/F of the",
    "population PK model packaged as Gupta_2017_ixazomib. Fourteen companion",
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
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as the AUC_IXAZ_EVT covariate column)",
    concentration = "hr (relative hazard of progression or death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    AUC_IXAZ_EVT = list(
      description = "Individual ixazomib AUC per day time-averaged from day 1 of cycle 1 to progression or death (or censoring); for an event after the last dosing cycle the window ends at the end of that cycle. Supplied as data: this model has no PK layer; the source derived it from the individual CL/F of the Gupta 2017 population PK model and the actual dosing history (Gupta 2017 Target Oncol Methods, Exposure-Response Analysis).",
      units = "ng*h/mL/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total ixazomib dose received before the event divided by the",
        "individual CL/F and by the days elapsed, counting the event day",
        "(a dose given on the event day is excluded), so the averaging",
        "window is endpoint- and patient-specific. Enters LINEARLY and",
        "uncentred. The PFS quartile bounds are 33.5-84.2, 84.8-117,",
        "117-148 and 148-276 ng*h/mL/day (Gupta 2017 Table 2).",
        "In this model the exposure enters with log hazard ratio log(1.002) per ng*h/mL/day."
      ),
      source_name = "Exposure, ng*h/mL/day"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 342L,
    n_studies = 1L,
    n_observations = "342 right-censored progression-free-survival times, one per patient; quartile events 32/86, 29/85, 30/86, 31/85 (Gupta 2017 Table 2)",
    disease_state = "Relapsed and/or refractory multiple myeloma after one to three prior therapies, ixazomib plus lenalidomide and dexamethasone (IRd) arm of the phase III TOURMALINE-MM1 trial (NCT01564537), first interim analysis (median follow-up about 15 months). Response and progression by an independent review committee (IMWG 2011 criteria); adverse events graded by NCI CTCAE v4.03.",
    dose_range = "Ixazomib 4.0 mg orally on days 1, 8 and 15 of 28-day cycles (first dose reduction 3.0 mg) with lenalidomide 25 mg on days 1-21 and dexamethasone 40 mg on days 1, 8, 15 and 22. The placebo-Rd comparator arm contributes no ixazomib exposure and is not modelled.",
    regions = "Global (TOURMALINE-MM1); per-region counts not reported in this paper.",
    age_range = "Not reported for the exposure-response analysis set in this paper (see Moreau 2016, N Engl J Med 374:1621-1634, for TOURMALINE-MM1 demographics).",
    weight_range = "Not reported for the exposure-response analysis set in this paper.",
    notes = "342 of the 360 intent-to-treat IRd patients: 347 had CL/F estimates and five were censored at randomisation (Gupta 2017 Methods). Median PFS by exposure quartile 20.6, 21.4, 16.8 and 18.4 months against 14.7 months for placebo-Rd; quartile hazard ratios versus placebo-Rd 0.675, 0.646, 0.748 and 0.794 (Table 2)."
  )

  ini({
    # Gupta 2017 Results, Exposure-Progression-Free Survival Relationship:
    # hazard ratio 1.002 (95 percent CI 0.998-1.006), p = 0.2569, per
    # 1 ng*h/mL/day. A Cox model leaves h0(t) unspecified, so only the
    # relative hazard is encoded; there is no IIV, no residual error and no
    # observation endpoint.
    cov_auc_haz <- log(1.002); label("Log hazard ratio for progression or death per 1 ng*h/mL/day increase in AUC_IXAZ_EVT (1/(ng*h/mL/day))") # Gupta 2017 Results: HR 1.002 (95 percent CI 0.998-1.006; p = 0.2569)
  })

  model({
    # Relative hazard against a hypothetical zero-exposure patient. Under
    # proportional hazards h(t) = h0(t) * hr for any baseline the user
    # supplies; only ratios of hr between two exposures are meaningful.
    lhr <- cov_auc_haz * AUC_IXAZ_EVT

    hr <- exp(lhr)
  })
}
