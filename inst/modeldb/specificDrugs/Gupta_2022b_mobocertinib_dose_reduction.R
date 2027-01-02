Gupta_2022b_mobocertinib_dose_reduction <- function() {
  description <- paste(
    "Cox proportional-hazards exposure-safety model for the time to the",
    "first adverse-event-related mobocertinib dose reduction, in adults with",
    "platinum-pretreated EGFR exon 20 insertion-positive metastatic non-small",
    "cell lung cancer treated with mobocertinib 160 mg once daily (Gupta",
    "2022b, phase I/II study, n = 114). The log relative hazard is linear and",
    "uncentred in the time-averaged molar-sum exposure of mobocertinib,",
    "AP32960 and AP32914 (CAV, nM*h/day); the coefficient comes from the",
    "printed hazard ratio 0.994 for the 753 nM*h/day exposure difference",
    "between 160 and 120 mg. The relationship is not significant (p = 0.959).",
    "Relative hazard only: the baseline hazard of a Cox model is",
    "nonparametric and is not reported, so the model returns lhr and hr and",
    "cannot simulate event times on its own.",
    sep = " "
  )
  reference <- paste(
    "Gupta N, Largajolli A, Witjes H, Diderichsen PM, Zhang S, Hanley MJ,",
    "Lin J, Mehta M (2022). Mobocertinib dose rationale in patients with",
    "metastatic NSCLC with EGFR exon 20 insertions: exposure-response analyses",
    "of a pivotal phase I/II study. Clin Pharmacol Ther 112(2):327-334.",
    "doi:10.1002/cpt.2622.",
    "Individual exposures were derived from the population PK model packaged",
    "as Gupta_2022_mobocertinib (Gupta 2022, CPT Pharmacometrics Syst",
    "Pharmacol 11:731-744, doi:10.1002/psp4.12785).",
    sep = " "
  )
  vignette <- "Gupta_2022b_mobocertinib_exposure_response"
  units <- list(
    time = "n/a (relative hazard only; the nonparametric baseline hazard is not reported)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "hr (hazard ratio relative to zero exposure, unitless)"
  )

  covariateData <- list(
    CAV = list(
      description = "Time-averaged molar-sum exposure: AUC of the molar-sum concentration of mobocertinib, AP32960 and AP32914 from the first dose to the first dose reduction (or to censoring) divided by that time",
      units = "nM*h/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Molar sum of mobocertinib, AP32960 and AP32914 plasma concentrations",
        "(nM), integrated over the window and divided by the window length in",
        "days, i.e. AUC_window / window = 24 h/day x the average molar-sum",
        "concentration. Predicted from the individual post hoc parameters of",
        "the Gupta_2022_mobocertinib population PK model and the actual",
        "dosing history. Reference points: the typical steady-state value is",
        "3300 nM*h/day at 160 mg once daily and 2547 nM*h/day at 120 mg once",
        "daily (Gupta 2022b Methods)."
      ),
      source_name = "Time-averaged exposure"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 114L,
    n_studies = 1L,
    n_observations = "114 time-to-first-dose-reduction records, one per patient (Figure 2h: 28, 29, 28 and 29 patients per exposure quartile)",
    age_range = "27-84 years (mean 59.6; Gupta 2022b Table 1, n = 114)",
    weight_range = "37.3-118.1 kg (mean 66.8)",
    sex_female_pct = 65.8,
    race_ethnicity = c(Asian = 59.6, White = 36.8, Black = 2.6, Other = 0.9),
    disease_state = "Locally advanced or metastatic non-small cell lung cancer with an EGFR exon 20 insertion mutation, previously treated with platinum-based chemotherapy (phase I/II study NCT02716116: dose-escalation part, expansion cohort 1 and the EXCLAIM extension cohort; data cut-off 29 May 2020).",
    dose_range = "Mobocertinib 160 mg orally once daily; the first dose reduction for adverse events was to 120 mg once daily.",
    regions = "Multinational; per-region counts not reported.",
    notes = "About 25 percent of patients had a dose reduction (Discussion). Figure 2h shows Kaplan-Meier curves of the time to first dose reduction by exposure quartile over 24 treatment cycles."
  )

  ini({
    # Gupta 2022b Results: 'The estimated HR for time to first dose reduction
    # during treatment with 160 mg q.d. vs. 120 mg q.d. was 0.994 (95% CI:
    # 0.797-1.24)', p = 0.959. Methods: every odds ratio and hazard ratio of
    # the paper is 'estimated for a decrease of exposure corresponding to a
    # change of 753 nM*h/day', and every printed odds ratio below 1 is the
    # 120 vs 160 mg (decrease) ratio. The hazard ratio is read in the same
    # direction, so beta = -log(0.994) / 753. Read literally as 160 vs 120 mg
    # the sign flips; either way the effect is null (hr 1.006 or 0.994 per
    # 753 nM*h/day).
    cov_cav_haz <- 7.992e-6; label("Log hazard ratio for a first dose reduction per 1 nM*h/day of time-averaged molar-sum exposure (1/(nM*h/day))") # derived: -log(0.994)/753 from the Results hazard ratio 0.994 (95% CI 0.797-1.24), p = 0.959, for the 753 nM*h/day exposure change
  })

  model({
    # Under proportional hazards hr is constant in time: h(t) = h0(t) * hr for
    # the unreported nonparametric baseline h0(t) at zero exposure.
    lhr <- cov_cav_haz * CAV
    hr <- exp(lhr)
  })
}
