Gupta_2020_brigatinib_pfs <- function() {
  description <- paste0(
    "Relative-hazard layer of the parametric time-to-event ",
    "exposure-EFFICACY model for progression-free survival (PFS) in ",
    "adults with ALK-positive non-small cell lung cancer pooled from the ",
    "phase I/II brigatinib trial (NCT01449461) and the randomized phase II ",
    "ALTA trial (NCT02094573) (Gupta 2020, efficacy population n = 279). ",
    "The hazard is h0(t) * exp(log(0.812) * log2(AUC_BRIG_DAY / AUCREF) + ",
    "log(1.80) * (log(TUM_SLD) - 3.69)): each doubling of the brigatinib ",
    "daily time-varying AUC lowers the hazard of progression or death by ",
    "18.8 percent, and each unit of the natural log of the baseline sum of ",
    "target lesions raises it 1.80-fold. The baseline hazard h0(t) is ",
    "log-logistic, but its shape and scale are not published anywhere ",
    "(main text, supplements or corrigendum), so this model returns the ",
    "relative hazard only and cannot simulate event times. The log-sum ",
    "centring (3.69, the Table 1 median) and the reference exposure (the ",
    "typical-patient 180 mg daily AUC of the companion iPFS code) only ",
    "rescale the unpublished baseline; ratios of hr are unaffected. ",
    "Companion models: Gupta_2020_brigatinib_ipfs (fully specified iPFS ",
    "model) and Gupta_2020_brigatinib_os."
  )
  reference <- paste(
    "Gupta N, Wang X, Offman E, Rich B, Kerstein D, Hanley M,",
    "Diderichsen PM, Zhang P, Venkatakrishnan K. (2020).",
    "Brigatinib Dose Rationale in Anaplastic Lymphoma Kinase-Positive",
    "Non-Small Cell Lung Cancer: Exposure-Response Analyses of Pivotal ALTA",
    "Study. CPT Pharmacometrics Syst Pharmacol 9:718-730.",
    "doi:10.1002/psp4.12569.",
    "Corrigendum: CPT Pharmacometrics Syst Pharmacol 10:1119 (2021),",
    "doi:10.1002/psp4.12698 (revised simulated PFS, iPFS and OS; model",
    "estimates unchanged).",
    "Individual brigatinib exposures derive from the population PK model",
    "of Gupta 2021; see modellib('Gupta_2021_brigatinib')."
  )
  vignette <- "Gupta_2020_brigatinib_exposure_response"
  units <- list(
    time = "n/a (relative hazard only; the log-logistic baseline hazard and therefore the time scale are unpublished)",
    dosing = "n/a (no dose events; exposure enters as the AUC_BRIG_DAY covariate column)",
    concentration = "hr (relative hazard of progression or death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    AUC_BRIG_DAY = list(
      description = "Individual brigatinib AUC over each treatment day, a time-varying covariate. Supplied as data: this model has no PK layer. Gupta 2020 integrated the individual predicted concentration-time profile (actual dosing history and individual post hoc parameters of the Gupta 2021 population PK model) over each day.",
      units = "ug*h/mL/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as log2(AUC_BRIG_DAY / 16.877562); each doubling multiplies",
        "the hazard by 0.812. Must be strictly positive. The source works in",
        "ng*h/mL; 1 ug*h/mL = 1000 ng*h/mL."
      ),
      source_name = "AUC (daily time-varying AUC)"
    ),
    TUM_SLD = list(
      description = "Baseline sum of target lesions (RECIST), entering on the natural-log scale.",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Gupta 2020 Table 1 reports the log sum of target lesions at",
        "baseline as median 3.69 (range 2.30-5.48), i.e. about 40 mm",
        "(10-240 mm). Hazard ratio 1.80 per unit of log(TUM_SLD), so a",
        "doubling of the lesion sum multiplies the hazard by",
        "1.80^log(2) = 1.50 (the Results' '50% increase')."
      ),
      source_name = "Log sum baseline target lesions"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 279L,
    n_studies = 2L,
    n_observations = "One progression-free-survival time (event or right-censored) per patient; event count not reported",
    age_range = "18-83 years (median 54; Gupta 2020 Table 1, efficacy population)",
    weight_range = "not reported for the exposure-response populations",
    sex_female_pct = 55.2,
    race_ethnicity = c(White = 70.6, Asian = 26.5, Black = 1.4),
    disease_state = "Locally advanced or metastatic ALK-positive non-small cell lung cancer; ALTA patients had progressed on crizotinib. ECOG 0 / 1 / 2 in 36.9 / 58.4 / 4.7 percent; prior chemotherapy 73.8 percent; brain metastases at baseline 19.7 percent; current or prior smoker 33.5 percent.",
    dose_range = "Phase I/II: brigatinib 60-240 mg/day in the ALK-positive NSCLC efficacy subset. ALTA: 90 mg once daily or 180 mg once daily after a 7-day lead-in at 90 mg.",
    regions = "Multinational (phase I/II and ALTA); per-region counts not reported.",
    notes = "Efficacy exposure-response population (phase I/II n = 78, ALTA n = 201); log sum of target lesions available for 275. Observed ALTA median PFS 9.2 months (90 mg) and 16.7 months (180 mg)."
  )

  ini({
    # Gupta 2020 Results, PFS paragraph: 'The hazard ratio estimate for the
    # effect of time-varying daily AUC (log2 (AUC/AUC under the reference
    # regimen of 90 mg q.d.)) was 0.812 (95% CI, 0.747-0.883)'; Table 2
    # prints it as 0.81 (0.75-0.88). The coefficient is its natural log.
    cov_auc_haz <- log(0.812); label("Log hazard ratio for progression or death per doubling of the daily AUC (unitless)") # Results, PFS paragraph: hazard ratio 0.812 (95% CI 0.747-0.883); Table 2: 0.81
    # Gupta 2020 Results and Table 2: log sum of baseline target lesions,
    # hazard ratio 1.80 (95% CI 1.39-2.35), P < 0.001.
    cov_tumsld_haz <- log(1.80); label("Log hazard ratio for progression or death per unit natural log of the baseline sum of target lesions (unitless)") # Table 2, PFS: Log sum baseline target lesions 1.80 (1.39-2.35)
  })

  model({
    # Reference daily AUC (ug*h/mL/day) of the companion iPFS simulation
    # code; it and the log-sum centring only rescale the unpublished
    # baseline hazard.
    aucref <- 16.877562

    lhr <- cov_auc_haz * log(AUC_BRIG_DAY / aucref) / log(2) + cov_tumsld_haz * (log(TUM_SLD) - 3.69)

    hr <- exp(lhr)
  })
}
