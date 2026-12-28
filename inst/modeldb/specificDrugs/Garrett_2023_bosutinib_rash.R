Garrett_2023_bosutinib_rash <- function() {
  description <- paste(
    "Ordinal (proportional-odds) logistic exposure-safety model for the worst",
    "CTCAE grade of rash in the first year of first-line bosutinib in adults",
    "with newly diagnosed chronic phase chronic myeloid leukaemia (BELA,",
    "BFORE and B1871048, n = 574). With eta = 0.006 * Ctrough,",
    "logit(P(grade <= k)) = cut_k - eta for cutpoints 1.3, 2.5 and 4.4,",
    "where Ctrough is the model-predicted bosutinib trough concentration",
    "(ng/mL) prior to the event from Garrett_2023_bosutinib. No",
    "time-to-event term (not significant for rash). Outputs the",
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
    time = "n/a (static landmark exposure-safety regression)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate)",
    concentration = "prob_rash, prob_rash_grade2, prob_rash_grade3 (probabilities, 0-1)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Model-predicted bosutinib trough plasma concentration prior to the event",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Individual post hoc prediction from the Garrett 2023 population PK",
        "model ('predicted trough concentration prior to event'). Enters",
        "LINEARLY, untransformed (Table S7 'Ctrough, ng/mL')."
      ),
      source_name = "Ctrough"
    )
  )

  paper_specific_parameters <- c(
    "rash_cut1",
    "rash_cut2",
    "rash_cut3"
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
    notes = "Worst rash grade in year 1: grade 0 71.3%, 1 17.1%, 2 9.8%, 3 1.9%, 4 0% (Garrett 2023 Table S5, N = 574)."
  )

  ini({
    # Table S7 rash, ordinal logistic regression without a time-to-event
    # term, in the R MASS::polr parameterisation
    # logit(P(grade <= k)) = cut_k - eta. At a typical Ctrough of 70 ng/mL
    # this gives P(grade >= 1, >= 2, >= 3) = 0.29, 0.11, 0.018 against the
    # observed 0.287, 0.117, 0.019 (Table S5).
    rash_cut1 <- 1.3; label("Cutpoint of logit P(grade <= 0) (unitless)") # Table S7 rash 'Intercept: Grade 0 to 1' 1.3 (95% CI 0.9, 1.8)
    rash_cut2 <- 2.5; label("Cutpoint of logit P(grade <= 1) (unitless)") # Table S7 rash 'Intercept: Grade 1 to 2' 2.5 (2.0, 2.9)
    rash_cut3 <- 4.4; label("Cutpoint of logit P(grade <= 2) (unitless)") # Table S7 rash 'Intercept: Grade 2 to 3' 4.4 (3.7, 5.1)
    cov_ctrough_rash <- 0.006; label("Log-odds of a higher rash grade per ng/mL of Ctrough (mL/ng)") # Table S7 rash 'Ctrough, ng/mL' 0.006 (8e-04, 0.01)

    # Placeholder residuals, not from the source: the likelihood is ordinal.
    addSd_prob_rash <- fixed(0.001); label("Placeholder additive residual SD on prob_rash; the source likelihood is ordered categorical (fraction)") # not from source; see the vignette Assumptions and deviations
    addSd_prob_rash_grade2 <- fixed(0.001); label("Placeholder additive residual SD on prob_rash_grade2; the source likelihood is ordered categorical (fraction)") # not from source; see the vignette Assumptions and deviations
    addSd_prob_rash_grade3 <- fixed(0.001); label("Placeholder additive residual SD on prob_rash_grade3; the source likelihood is ordered categorical (fraction)") # not from source; see the vignette Assumptions and deviations
  })

  model({
    eta_rash <- cov_ctrough_rash * CTROUGH

    prob_rash <- expit(eta_rash - rash_cut1)
    prob_rash_grade2 <- expit(eta_rash - rash_cut2)
    prob_rash_grade3 <- expit(eta_rash - rash_cut3)

    prob_rash ~ add(addSd_prob_rash)
    prob_rash_grade2 ~ add(addSd_prob_rash_grade2)
    prob_rash_grade3 ~ add(addSd_prob_rash_grade3)
  })
}
