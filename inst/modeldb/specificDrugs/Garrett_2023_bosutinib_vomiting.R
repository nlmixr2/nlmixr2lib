Garrett_2023_bosutinib_vomiting <- function() {
  description <- paste(
    "Ordinal (proportional-odds) logistic exposure-safety model for the worst",
    "CTCAE grade of vomiting in the first year of first-line bosutinib in",
    "adults with newly diagnosed chronic phase chronic myeloid leukaemia",
    "(BELA, BFORE and B1871048, n = 574). With eta = 0.009 * Cavg - 8.6 *",
    "TTE, logit(P(grade <= k)) = cut_k - eta for cutpoints -3.8, 0.7 and",
    "2.7, where Cavg is the model-predicted average bosutinib concentration",
    "(ng/mL) prior to the event from Garrett_2023_bosutinib and TTE is the",
    "time to the event in years (the day before the worst-grade event",
    "divided by 366; 1 for patients without the event). Outputs the",
    "probabilities of grade >= 1, >= 2 and >= 3. Static landmark",
    "regression: no ODE, no random effects, no residual error.",
    sep = " "
  )
  reference <- paste(
    "Garrett M, Knight B, Cortes JE, Deininger MW. Population modeling of",
    "bosutinib exposure-response in patients with newly diagnosed chronic",
    "phase chronic myeloid leukemia. Cancer Med. 2023;12(17):17981-17991.",
    "doi:10.1002/cam4.6439.",
    sep = " "
  )
  vignette <- "Garrett_2023_bosutinib_exposure_response"
  units <- list(
    time = "n/a (static landmark regression; time to event enters as the T_FIRSTDOSE covariate)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate)",
    concentration = "prob_vomiting, prob_vomiting_grade2, prob_vomiting_grade3 (probabilities, 0-1)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-predicted average bosutinib plasma concentration prior to the event",
      units = "ng/mL",
      type = "continuous",
      no_reference = paste(
        "Enters a logit or log-hazard linear predictor directly, without being normalised to a",
        "reference value, so the effect is never one at any value of the covariate."
      ),
      reference_category = NULL,
      notes = paste(
        "Cumulative AUC up to the event divided by the time to the event",
        "(Garrett 2023 Methods), from individual post hoc predictions of the",
        "population PK model. Enters LINEARLY, untransformed (Table S6",
        "'Cavg, ng/mL')."
      ),
      source_name = "Cavg"
    ),
    T_FIRSTDOSE = list(
      description = "Time from the first bosutinib dose to the worst-grade event (h)",
      units = "h",
      type = "continuous",
      no_reference = "An elapsed time since a dosing event, measured from zero; it has no reference level.",
      reference_category = NULL,
      notes = paste(
        "The source covariate is 'time to event' in years: the day prior to",
        "the first occurrence of the highest-grade event divided by 366, set",
        "to 1 (the 1-year landmark) for a patient with no event (Garrett 2023",
        "Methods). model() converts the canonical hours with",
        "T_FIRSTDOSE / 24 / 366. A per-subject scalar, not a running clock;",
        "for a patient without the event supply 366 days (8784 h)."
      ),
      source_name = "time to event"
    )
  )

  paper_specific_parameters <- c(
    "vomiting_cut1",
    "vomiting_cut2",
    "vomiting_cut3"
  )

  population <- list(
    species = "human",
    n_subjects = 574L,
    n_studies = 3L,
    age_range = "18-91 years (Garrett 2023 Table 1)",
    weight_range = "33.2-136.0 kg (Garrett 2023 Table 1)",
    sex_female_pct = 40.6,
    race_ethnicity = "White 64.2%, Asian 27.4%, Black 2.1%, Other 6.3% (Garrett 2023 Table 1, N = 573)",
    disease_state = "Newly diagnosed chronic phase chronic myeloid leukaemia (<= 6 months from diagnosis), ECOG 0-1, no prior TKI.",
    dose_range = "Bosutinib 500 mg QD (BELA) or 400 mg QD (BFORE, B1871048) starting dose; escalation to 600 mg and reduction to 300 (or 200) mg allowed.",
    regions = "Multinational; B1871048 enrolled Japanese patients only.",
    notes = "Worst vomiting grade in year 1: grade 0 75.8%, 1 14.8%, 2 7.5%, 3 1.9%, 4 0% (Garrett 2023 Table S5, N = 574)."
  )

  ini({
    # Table S6 vomiting, ordinal logistic regression with time to event, in
    # the R MASS::polr parameterisation logit(P(grade <= k)) = cut_k - eta,
    # confirmed by Figure 2C (1 week, Cavg 100 ng/mL: P(grade 1) ~ 0.5).
    vomiting_cut1 <- -3.8; label("Cutpoint of logit P(grade <= 0) (unitless)") # Table S6 vomiting 'Intercept: Grade 0 to 1' -3.8 (printed CI -5.1, 2.4)
    vomiting_cut2 <- 0.7; label("Cutpoint of logit P(grade <= 1) (unitless)") # Table S6 vomiting 'Intercept: Grade 1 to 2' 0.7 (-0.003, 1.5)
    vomiting_cut3 <- 2.7; label("Cutpoint of logit P(grade <= 2) (unitless)") # Table S6 vomiting 'Intercept: Grade 2 to 3' 2.7 (1.8, 3.7)
    cov_cav_vomiting <- 0.009; label("Log-odds of a higher vomiting grade per ng/mL of Cavg (mL/ng)") # Table S6 vomiting 'Cavg, ng/mL' 0.009 (0.002, 0.02)
    cov_tfirstdose_vomiting <- -8.6; label("Log-odds of a higher vomiting grade per year of time to event (1/year)") # Table S6 vomiting 'Time to event' -8.6 (printed CI -10.1, 7.1)

    # Placeholder residuals, not from the source: the likelihood is ordinal.
    addSd_prob_vomiting <- fixed(0.001); label("Placeholder additive residual SD on prob_vomiting; the source likelihood is ordered categorical (fraction)") # not from source; see the vignette Assumptions and deviations
    addSd_prob_vomiting_grade2 <- fixed(0.001); label("Placeholder additive residual SD on prob_vomiting_grade2; the source likelihood is ordered categorical (fraction)") # not from source; see the vignette Assumptions and deviations
    addSd_prob_vomiting_grade3 <- fixed(0.001); label("Placeholder additive residual SD on prob_vomiting_grade3; the source likelihood is ordered categorical (fraction)") # not from source; see the vignette Assumptions and deviations
  })

  model({
    tte <- T_FIRSTDOSE / 24 / 366
    eta_vomiting <- cov_cav_vomiting * CAV + cov_tfirstdose_vomiting * tte

    prob_vomiting <- expit(eta_vomiting - vomiting_cut1)
    prob_vomiting_grade2 <- expit(eta_vomiting - vomiting_cut2)
    prob_vomiting_grade3 <- expit(eta_vomiting - vomiting_cut3)

    prob_vomiting ~ add(addSd_prob_vomiting)
    prob_vomiting_grade2 ~ add(addSd_prob_vomiting_grade2)
    prob_vomiting_grade3 ~ add(addSd_prob_vomiting_grade3)
  })
}
