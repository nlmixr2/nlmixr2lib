Gupta_2022b_mobocertinib_orr <- function() {
  description <- paste(
    "Binomial logistic-regression exposure-response model for the",
    "probability of a confirmed objective response (best confirmed response of partial response or better, assessed by the independent review committee) in adults with platinum-pretreated",
    "EGFR exon 20 insertion-positive metastatic non-small cell lung cancer",
    "treated with mobocertinib 160 mg once daily (Gupta 2022b, phase I/II",
    "study, n = 114). The logit is linear and uncentred in the time-averaged",
    "molar-sum exposure of mobocertinib and its active metabolites AP32960",
    "and AP32914 (CAV, nM*h/day). The paper prints only the odds ratio for",
    "the 753 nM*h/day exposure decrease of a 160 to 120 mg dose reduction and",
    "the predicted rates at the typical 160 and 120 mg exposures (3300 and",
    "2547 nM*h/day); the intercept and slope are solved from those printed",
    "values. No PK layer and no ODE: CAV is supplied as data, derived in the",
    "source from the Gupta_2022_mobocertinib population PK model. No random",
    "effect and no residual error (Bernoulli likelihood).",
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
    time = "n/a (static landmark exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_orr_central (probability, 0-1)"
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
    n_observations = "114 binary best-confirmed-response records, one per patient",
    age_range = "27-84 years (mean 59.6; Gupta 2022b Table 1, n = 114)",
    weight_range = "37.3-118.1 kg (mean 66.8)",
    sex_female_pct = 65.8,
    race_ethnicity = c(Asian = 59.6, White = 36.8, Black = 2.6, Other = 0.9),
    disease_state = "Locally advanced or metastatic non-small cell lung cancer with an EGFR exon 20 insertion mutation, previously treated with platinum-based chemotherapy (phase I/II study NCT02716116: dose-escalation part, expansion cohort 1 and the EXCLAIM extension cohort; data cut-off 29 May 2020).",
    dose_range = "Mobocertinib 160 mg orally once daily; dose reductions for adverse events to 120 mg and then 80 mg once daily, and dose interruptions, were allowed and are reflected in the individual exposure metric.",
    regions = "Multinational; per-region counts not reported.",
    notes = "Exposure-response analysis population of Gupta 2022b: 114 platinum-pretreated patients who received mobocertinib 160 mg once daily and had PK and efficacy or safety data. The exposure-safety endpoints count events from the first dose to 30 days after the last dose (Methods)."
  )

  ini({
    # Gupta 2022b prints no intercept or slope. Table 2 'Best confirmed response (PR or better)' gives the
    # predicted rate (95% CI) at the typical 160 mg exposure (CAV = 3300) as
    # 26.7 (19.3, 35.6) percent and at the typical 120 mg exposure (CAV = 2547) as
    # 24.5 (16.9, 34.1) percent, and the odds ratio for the 753 nM*h/day decrease as
    # 0.889 (95% CI 0.706-1.12), p = 0.3156 (Results; Table 2: 0.89, 0.71-1.12, p = 0.316).
    # The two coefficients were solved by weighted least squares on the logit
    # scale from the two rates and the odds ratio, each weighted by its
    # printed rounding half-width; the solution reproduces all three printed
    # values to their last printed digit.
    logit_ref <- -1.5244; label("Logit of the probability at CAV = 0 (unitless)") # derived: Table 2 'Best confirmed response (PR or better)' predicted rates at 160 and 120 mg with the printed odds ratio; no printed value exists
    cov_cav_logit <- 0.0001562; label("Log-odds per 1 nM*h/day increase in the time-averaged molar-sum exposure (1/(nM*h/day))") # derived: -log(OR)/753 for the printed odds ratio of a 753 nM*h/day decrease, refined jointly with the Table 2 'Best confirmed response (PR or better)' predicted rates

    addSd_prob_orr_central <- fixed(0.001); label("Placeholder additive residual SD on prob_orr_central; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_orr <- logit_ref + cov_cav_logit * CAV
    prob_orr_central <- expit(logit_orr)
    prob_orr_central ~ add(addSd_prob_orr_central)
  })
}
