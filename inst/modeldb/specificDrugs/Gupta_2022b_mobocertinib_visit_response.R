Gupta_2022b_mobocertinib_visit_response <- function() {
  description <- paste(
    "Repeated-measures (longitudinal) logistic exposure-response model for",
    "the probability of a response of partial response or better at each",
    "tumour assessment by the independent review committee, in adults with",
    "platinum-pretreated EGFR exon 20 insertion-positive metastatic non-small",
    "cell lung cancer treated with mobocertinib 160 mg once daily (Gupta",
    "2022b, phase I/II study, 107 patients with valid longitudinal",
    "assessments). The logit is linear and uncentred in the normalized",
    "dynamic molar-sum exposure of mobocertinib, AP32960 and AP32914 over the",
    "interval since the previous assessment (CAV, nM*h/day), plus a",
    "normally distributed patient-level random intercept that carries the",
    "correlation between repeated assessments. The paper prints only the",
    "odds ratio for a 753 nM*h/day exposure decrease and the",
    "population-averaged predicted rates at the typical 160 and 120 mg",
    "exposures; the slope comes from the odds ratio and the intercept and",
    "random-intercept variance are solved from the two rates as marginal",
    "(random-effect-averaged) probabilities. No PK layer and no ODE: CAV is",
    "supplied as data. No residual error (Bernoulli likelihood).",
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
    time = "n/a (assessment index; time enters only through the interval exposure CAV)",
    dosing = "n/a (no dose events; exposure enters as the time-varying CAV covariate column)",
    concentration = "prob_visit_response_central (probability, 0-1, of partial response or better at an assessment)"
  )

  covariateData <- list(
    CAV = list(
      description = "Normalized dynamic molar-sum exposure: AUC of the molar-sum concentration of mobocertinib, AP32960 and AP32914 from the previous response assessment to the current one, divided by the length of that interval",
      units = "nM*h/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying: one value per assessment record, piecewise constant",
        "over the interval it summarises (for the first assessment the",
        "interval starts at the first dose). Molar sum of mobocertinib,",
        "AP32960 and AP32914 plasma concentrations (nM), integrated over the",
        "interval and divided by its length in days, i.e. 24 h/day x the",
        "average molar-sum concentration over the interval. Predicted from",
        "the individual post hoc parameters of the Gupta_2022_mobocertinib",
        "population PK model and the actual dosing history, so dose",
        "reductions and interruptions within the interval lower it.",
        "Reference points: the typical steady-state value is 3300 nM*h/day",
        "at 160 mg once daily and 2547 nM*h/day at 120 mg once daily",
        "(Gupta 2022b Methods); Figure 1a spans about 600-8600 nM*h/day."
      ),
      source_name = "Normalized dynamic exposure"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 107L,
    n_studies = 1L,
    n_observations = "Repeated IRC-assessed tumour response records (partial response or better vs stable disease or worse) per patient; total count not reported",
    age_range = "27-84 years (mean 59.6; Gupta 2022b Table 1, n = 114)",
    weight_range = "37.3-118.1 kg (mean 66.8)",
    sex_female_pct = 65.8,
    race_ethnicity = c(Asian = 59.6, White = 36.8, Black = 2.6, Other = 0.9),
    disease_state = "Locally advanced or metastatic non-small cell lung cancer with an EGFR exon 20 insertion mutation, previously treated with platinum-based chemotherapy (phase I/II study NCT02716116: dose-escalation part, expansion cohort 1 and the EXCLAIM extension cohort; data cut-off 29 May 2020).",
    dose_range = "Mobocertinib 160 mg orally once daily; dose reductions for adverse events to 120 mg and then 80 mg once daily, and dose interruptions, were allowed and are reflected in the individual exposure metric.",
    regions = "Multinational; per-region counts not reported.",
    notes = "Of the 114 patients of the exposure-response population (demographics in Table 1 are for all 114), seven without valid longitudinal response assessments were excluded (Figure 1 caption). Figure 1a quartiles: mean individual response probability 18, 28, 33 and 33 percent with 26, 27, 27 and 27 patients."
  )

  ini({
    # Gupta 2022b Methods: logit(P_it) = beta_0 + beta * X_it + eta_i, with
    # eta_i a patient-level random effect. No coefficient or variance is
    # printed. The odds ratio for the 753 nM*h/day decrease is 0.778 (95% CI
    # 0.550-1.10, p = 0.156; Results), so beta = -log(0.778) / 753. Table 2
    # gives the predicted response rates (95% CI) at the typical 160 mg
    # exposure (CAV = 3300) as 30.7 (23.2, 39.4) percent and at the typical
    # 120 mg exposure (CAV = 2547) as 27.9 (21.3, 35.8) percent. Those two
    # rates imply an odds ratio of 0.874, not 0.778, so they are not
    # conditional (eta = 0) predictions; read as population-averaged rates,
    # E_eta[expit(beta_0 + beta * CAV + eta)], they determine beta_0 and the
    # variance of eta exactly. Within the printed rounding of the two rates
    # (+/- 0.05 percent) the variance lies between 5.8 and 7.1. The
    # population-averaged reading is corroborated by Figure 1a: with beta held
    # at the printed value, a fit to the digitised solid curve (69 points,
    # RMSE 0.0017) gives beta_0 = -2.55 and variance 5.47, whereas no
    # eta = 0 curve fits it (best RMSE 0.044).
    logit_ref <- -2.6506; label("Conditional logit of the probability of response at an assessment at CAV = 0 for a patient with a zero random effect (unitless)") # derived: solved with the eta variance from the Table 2 longitudinal predicted rates 30.7 percent (160 mg) and 27.9 percent (120 mg) as population-averaged probabilities; no printed value exists
    cov_cav_logit <- 3.3354e-4; label("Conditional log-odds of response per 1 nM*h/day increase in the normalized dynamic molar-sum exposure (1/(nM*h/day))") # derived: -log(0.778)/753 from the Results odds ratio 0.778 (95% CI 0.550-1.10) for a 753 nM*h/day decrease; Table 2 0.78 (0.55, 1.10), p = 0.156

    etalogit_ref ~ 6.413 # derived: variance of the patient-level random intercept solved from the Table 2 longitudinal predicted rates (population-averaged); range 5.8-7.1 within their printed rounding; Figure 1a digitised fit 5.47; no printed value exists

    addSd_prob_visit_response_central <- fixed(0.001); label("Placeholder additive residual SD on prob_visit_response_central; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Per-assessment conditional probability for one patient. The
    # population-averaged rate at a given exposure is the mean over the random
    # intercept, which is flatter than the eta = 0 curve: 30.7 vs 17.5 percent
    # at CAV = 3300.
    logit_visit_response <- logit_ref + cov_cav_logit * CAV +
      etalogit_ref
    prob_visit_response_central <- expit(logit_visit_response)
    prob_visit_response_central ~ add(addSd_prob_visit_response_central)
  })
}
