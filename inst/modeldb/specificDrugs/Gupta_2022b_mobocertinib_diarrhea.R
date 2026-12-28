Gupta_2022b_mobocertinib_diarrhea <- function() {
  description <- paste(
    "Proportional-odds logistic exposure-safety model for the worst CTCAE",
    "grade of diarrhea in adults with platinum-pretreated EGFR exon 20",
    "insertion-positive metastatic non-small cell lung cancer treated with",
    "mobocertinib 160 mg once daily (Gupta 2022b, phase I/II study,",
    "n = 114). logit(P(grade >= k)) = intercept_k + slope * CAV with one",
    "slope shared by all thresholds, where CAV is the time-averaged",
    "molar-sum exposure of mobocertinib, AP32960 and AP32914 (nM*h/day).",
    "Outputs the cumulative probabilities prob_diarrhea, prob_diarrhea_grade2, prob_diarrhea_grade3, prob_diarrhea_grade4. The paper prints only",
    "the odds ratio for a 753 nM*h/day exposure decrease and the per-grade",
    "predicted rates at the typical 160 and 120 mg exposures; the thresholds",
    "and slope are solved from those printed values. Static landmark",
    "regression: no ODE, no random effects, no residual error.",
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
    time = "n/a (static landmark exposure-safety regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_diarrhea, prob_diarrhea_grade2, prob_diarrhea_grade3, prob_diarrhea_grade4 (cumulative probabilities of a worst grade of at least k, 0-1)"
  )

  covariateData <- list(
    CAV = list(
      description = "Time-averaged molar-sum exposure: AUC of the molar-sum concentration of mobocertinib, AP32960 and AP32914 from the first dose to the event (or to the end of the patient's observation) divided by that time",
      units = "nM*h/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Molar sum of mobocertinib, AP32960 and AP32914 plasma concentrations",
        "(nM), integrated over the window and divided by the window length in",
        "days, i.e. AUC_window / window = 24 h/day x the average molar-sum",
        "concentration. Predicted from the individual post hoc parameters of",
        "the Gupta_2022_mobocertinib population PK model and the actual",
        "dosing history, so dose reductions and interruptions lower it.",
        "Reference points: the typical steady-state value is 3300 nM*h/day",
        "at 160 mg once daily and 2547 nM*h/day at 120 mg once daily",
        "(Gupta 2022b Methods); Figures 1 and 2 span about 600-9800."
      ),
      source_name = "Time-averaged exposure"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 114L,
    n_studies = 1L,
    n_observations = "114 worst-grade records, one per patient; 105 of 114 (92 percent) with any grade (Table 3)",
    age_range = "27-84 years (mean 59.6; Gupta 2022b Table 1, n = 114)",
    weight_range = "37.3-118.1 kg (mean 66.8)",
    sex_female_pct = 65.8,
    race_ethnicity = c(Asian = 59.6, White = 36.8, Black = 2.6, Other = 0.9),
    disease_state = "Locally advanced or metastatic non-small cell lung cancer with an EGFR exon 20 insertion mutation, previously treated with platinum-based chemotherapy (phase I/II study NCT02716116: dose-escalation part, expansion cohort 1 and the EXCLAIM extension cohort; data cut-off 29 May 2020).",
    dose_range = "Mobocertinib 160 mg orally once daily; dose reductions for adverse events to 120 mg and then 80 mg once daily, and dose interruptions, were allowed and are reflected in the individual exposure metric.",
    regions = "Multinational; per-region counts not reported.",
    notes = "Exposure-response analysis population of Gupta 2022b. The dependent variable is the highest reported grade of the adverse event from the first dose to 30 days after the last dose; the exposure window ends at the first occurrence of that grade (Methods)."
  )

  ini({
    # Gupta 2022b Methods: logit(P_ik) = beta_0k + beta * X_i with
    # beta_01 > beta_02 > beta_03 > beta_04, i.e. thresholds for a worst grade
    # of at least k sharing one exposure slope. No coefficient is printed.
    # Table S2 gives the predicted rate of each grade threshold at the typical
    # 160 mg (CAV = 3300) and 120 mg (CAV = 2547) exposures and the odds ratio
    # for the 753 nM*h/day decrease, 0.88 (95% CI 0.74-1.05), p = 0.156. The thresholds and the
    # common slope were solved by weighted least squares on the logit scale
    # from all printed rates and the odds ratio, each weighted by its printed
    # rounding half-width; the solution reproduces every printed rate and the
    # odds ratio to the last printed digit, which also confirms the
    # proportional-odds (common-slope) structure.
    logit_ref_diarrhea <- 1.916; label("Logit of the probability of grade >= 1 diarrhea at CAV = 0 (unitless)") # derived: Table S2 Diarrhea 'grade >= 1' predicted rate 92.3 percent at 160 mg and 91.3 percent at 120 mg; no printed value exists
    logit_ref_diarrhea_grade2 <- -0.3124; label("Logit of the probability of grade >= 2 diarrhea at CAV = 0 (unitless)") # derived: Table S2 Diarrhea 'grade >= 2' predicted rate 56.3 percent at 160 mg and 53.1 percent at 120 mg; no printed value exists
    logit_ref_diarrhea_grade3 <- -1.8546; label("Logit of the probability of grade >= 3 diarrhea at CAV = 0 (unitless)") # derived: Table S2 Diarrhea 'grade >= 3' predicted rate 21.6 percent at 160 mg and 19.5 percent at 120 mg; no printed value exists
    logit_ref_diarrhea_grade4 <- -5.3883; label("Logit of the probability of grade 4 diarrhea at CAV = 0 (unitless)") # derived: Table S2 Diarrhea 'grade 4' predicted rate 0.8 percent at 160 mg and 0.7 percent at 120 mg; no printed value exists
    cov_cav_logit <- 0.0001714; label("Log-odds of a higher diarrhea grade per 1 nM*h/day increase in the time-averaged molar-sum exposure (1/(nM*h/day))") # derived: -log(OR)/753 for the Table S2 Diarrhea odds ratio 0.88 (95% CI 0.74-1.05), p = 0.156 of a 753 nM*h/day decrease, refined jointly with the per-grade predicted rates

    # Placeholder residuals, not from the source: the likelihood is ordinal.
    addSd_prob_diarrhea <- fixed(0.001); label("Placeholder additive residual SD on prob_diarrhea; the source likelihood is ordered categorical (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_diarrhea_grade2 <- fixed(0.001); label("Placeholder additive residual SD on prob_diarrhea_grade2; the source likelihood is ordered categorical (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_diarrhea_grade3 <- fixed(0.001); label("Placeholder additive residual SD on prob_diarrhea_grade3; the source likelihood is ordered categorical (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_diarrhea_grade4 <- fixed(0.001); label("Placeholder additive residual SD on prob_diarrhea_grade4; the source likelihood is ordered categorical (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Cumulative probabilities of a worst grade of at least k. One slope for
    # all thresholds, so the curves never cross and per-grade probabilities
    # are the differences of successive outputs.
    prob_diarrhea <- expit(logit_ref_diarrhea + cov_cav_logit * CAV)
    prob_diarrhea_grade2 <- expit(logit_ref_diarrhea_grade2 + cov_cav_logit * CAV)
    prob_diarrhea_grade3 <- expit(logit_ref_diarrhea_grade3 + cov_cav_logit * CAV)
    prob_diarrhea_grade4 <- expit(logit_ref_diarrhea_grade4 + cov_cav_logit * CAV)

    prob_diarrhea ~ add(addSd_prob_diarrhea)
    prob_diarrhea_grade2 ~ add(addSd_prob_diarrhea_grade2)
    prob_diarrhea_grade3 ~ add(addSd_prob_diarrhea_grade3)
    prob_diarrhea_grade4 ~ add(addSd_prob_diarrhea_grade4)
  })
}
