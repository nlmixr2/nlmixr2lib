Hanafin_2025_belantamab_oef_grade2 <- function() {
  description <- paste(
    "Cox proportional-hazards exposure-safety model for the time to the",
    "first grade >= 2 ophthalmic exam finding (KVA scale) in adults with relapsed/refractory multiple",
    "myeloma receiving belantamab mafodotin with pomalidomide and",
    "dexamethasone (BPd) in the DREAMM-8 trial (Hanafin 2025, n = 150).",
    "Final stepwise model has exposure only: the cycle 1 average belantamab",
    "mafodotin (ADC) concentration over the first 28-day dosing interval",
    "(CAV, ug/mL) enters the log hazard linearly with hazard ratio 1.57",
    "per 2.0 ug/mL. The model returns the RELATIVE hazard only (`hr`,",
    "`lhr`, against CAV = 0): a Cox regression leaves the baseline hazard",
    "unspecified and the paper prints no survival predictions from which to",
    "recover it. There is no PK layer: exposure is supplied as data and was",
    "derived in the source from the population PK model packaged as",
    "Papathanasiou_2025_belantamab. One of six exposure-response models in",
    "the Hanafin_2025_belantamab_* family."
  )
  reference <- paste(
    "Hanafin P, Ho YL, Papathanasiou T, Fulci G, Sule N, Kremer BE,",
    "Ferron-Brady G. Belantamab Mafodotin with Pomalidomide and",
    "Dexamethasone in Relapsed/Refractory Multiple Myeloma: A Comprehensive",
    "Exposure-Response Analysis of the DREAMM-8 Study. Target Oncol.",
    "2025;20(5):833-845. doi:10.1007/s11523-025-01174-0. Hazard ratio from",
    "Supplementary Table S3; hazard-ratio delta from the Supplementary",
    "Methods. Individual exposures derive from the population PK model of",
    "Papathanasiou 2025 (doi:10.1007/s40262-025-01508-1); see",
    "modellib('Papathanasiou_2025_belantamab').",
    sep = " "
  )
  vignette <- "Hanafin_2025_belantamab_exposure_response"
  units <- list(
    time = "n/a (the model itself has no time dimension; the source Cox model is on calendar time from the first dose)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "hr (relative hazard of a grade >= 2 ophthalmic exam finding, unitless; also lhr)"
  )

  covariateData <- list(
    CAV = list(
      description = "Cycle 1 average belantamab mafodotin (antibody-drug conjugate) plasma concentration over the first 28-day dosing interval (Cavg28)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Intact ADC, cycle 1 only (first dose 2.5 mg/kg IV), from the",
        "individual post hoc parameters of the Papathanasiou 2025 population",
        "PK model (modellib('Papathanasiou_2025_belantamab')). A single",
        "time-fixed value per patient, not a time-varying exposure. Enters",
        "the log hazard linearly and uncentred. Figure 2 quartiles, median",
        "(min, max): Q1 5.17 (2.53, 5.91), Q2 6.35 (5.94, 6.71), Q3 7.34",
        "(6.75, 8.16), Q4 8.66 (8.18, 11.70) ug/mL."
      ),
      source_name = "Belantamab mafodotin Cavg28"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 150L,
    n_studies = 1L,
    n_events = 131L,
    event_pct = 87.3,
    age_range = "40-82 years (median 66)",
    weight_range = "46.0-123 kg (median 76.8)",
    sex_female_pct = 34.7,
    disease_state = "Relapsed/refractory multiple myeloma, lenalidomide-exposed, after at least one prior line of therapy (53.3% one prior line); 16.0% with a history of dry eye and 15.3% with mild keratopathy at baseline",
    dose_range = "Belantamab mafodotin 2.5 mg/kg IV on day 1 of cycle 1, then 1.9 mg/kg every 4 weeks, with pomalidomide 4 mg orally on days 1-21 and dexamethasone 40 mg weekly of each 28-day cycle",
    notes = "All BPd-treated patients of the phase 3 DREAMM-8 trial (NCT04484623; data cutoff 29 January 2024) with at least one belantamab mafodotin dose and a measurable PK sample (Table 1). Events are sponsor-graded on the keratopathy and visual acuity (KVA) scale. Grade >= 2 ophthalmic exam findings (KVA scale; corneal exam findings or best-corrected visual acuity events) in 131 of 150 patients (Supplementary Table S2)."
  )

  ini({
    # Hanafin 2025 Supplementary Table S3, 'Time to first grade >=2 OEF (KVA)', final
    # model: Belantamab mafodotin Cavg28 only (univariate dOFV 15.20,
    # p < 0.001). The hazard ratio is printed for the Supplementary
    # Methods delta of 2.0 ug/mL Cavg28, so the per-ug/mL log-hazard slope
    # is log(HR) / 2. No baseline hazard (Cox model; relative hazard
    # only), no IIV, no residual error, no observation endpoint.
    cov_cav_haz <- log(1.57) / 2; label("Log hazard ratio per 1 ug/mL increase in cycle 1 Cavg28 (1/(ug/mL))") # Table S3 'Time to first grade >=2 OEF (KVA)' Belantamab mafodotin Cavg28 HR 1.57 (1.26-1.95) per 2.0 ug/mL (Supplementary Methods delta)
  })

  model({
    lhr <- cov_cav_haz * CAV
    hr <- exp(lhr)
  })
}
