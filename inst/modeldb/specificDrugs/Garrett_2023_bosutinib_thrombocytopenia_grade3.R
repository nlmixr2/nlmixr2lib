Garrett_2023_bosutinib_thrombocytopenia_grade3 <- function() {
  description <- paste(
    "Binary logistic exposure-safety model for thrombocytopenia of CTCAE",
    "grade > 2 (grade 3 or 4) in the first year of first-line bosutinib in",
    "adults with newly diagnosed chronic phase chronic myeloid leukaemia",
    "(BELA, BFORE and B1871048, n = 574). logit(P) = -1.5 - 0.06 *",
    "log(baseline platelets) - 0.03 * age + 0.008 * Cavg28, where Cavg28 is",
    "the model-predicted average bosutinib concentration (ng/mL) over the",
    "first 28 days of treatment from Garrett_2023_bosutinib. Static landmark",
    "regression: no ODE, no random effects, no residual error (Bernoulli",
    "likelihood).",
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
    dosing = "n/a (no dose events; exposure enters as the CAV covariate)",
    concentration = "prob_thrombocytopenia_grade3 (probability of grade 3-4 thrombocytopenia, 0-1)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-predicted average bosutinib plasma concentration over the first 28 days (Cavg28)",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cumulative AUC up to Day 28 divided by 28 days (Garrett 2023",
        "Methods; Figure S4 caption), from individual post hoc predictions",
        "of the population PK model. Enters LINEARLY, untransformed (Table",
        "S8 'Cavg28, ng/mL'). Analysis-population median 91.8 ng/mL (Figure",
        "S4); range 14.4-267.5 ng/mL (Table S1)."
      ),
      source_name = "Cavg28"
    ),
    PLT_BASE = list(
      description = "Baseline platelet count",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as a natural log, not normalised (Table S8 'log(BPLTS)'",
        "-0.06). Kept in the final model as a baseline adjustment although",
        "not significant (P = 0.8). Median 385.5-458.0 x 10^9/L across the",
        "three studies, range 60-4189 (Table 1)."
      ),
      source_name = "BPLTS"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters linearly, not centred (Table S8 'Age, years' -0.03).",
        "Analysis-population median 50 years (Figure S4)."
      ),
      source_name = "Age"
    )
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
    notes = "Grade 3-4 thrombocytopenia in year 1: 56 of 574 (9.8%; Garrett 2023 Table S5). Model fit: deviance difference 12.7 on 3 df, AIC 360.5, log-likelihood -176.2 (Table S8)."
  )

  ini({
    logit_ref <- -1.5; label("Logit of P(grade > 2 thrombocytopenia) at zero covariates (unitless)") # Table S8 Intercept -1.5 (95% CI -4.4, 1.3); Results equation
    cov_cav_logit <- 0.008; label("Log-odds of grade > 2 thrombocytopenia per ng/mL of Cavg28 (mL/ng)") # Table S8 'Cavg28, ng/mL' 0.008 (0.002, 0.01); Results equation
    cov_plt_base_logit <- -0.06; label("Log-odds of grade > 2 thrombocytopenia per unit increase in log(baseline platelets) (unitless)") # Table S8 'log(BPLTS)' -0.06 (-0.5, 0.4); Results equation
    cov_age_logit <- -0.03; label("Log-odds of grade > 2 thrombocytopenia per year of age (1/year)") # Table S8 'Age, years' -0.03 (printed CI -0.04, 0.007); Results equation

    # Placeholder residual, not from the source: the likelihood is Bernoulli.
    addSd_prob_thrombocytopenia_grade3 <- fixed(0.001); label("Placeholder additive residual SD on prob_thrombocytopenia_grade3; the source likelihood is Bernoulli (fraction)") # not from source; see the vignette Assumptions and deviations
  })

  model({
    logit_thrombocytopenia_grade3 <- logit_ref +
      cov_plt_base_logit * log(PLT_BASE) +
      cov_age_logit * AGE +
      cov_cav_logit * CAV
    prob_thrombocytopenia_grade3 <- expit(logit_thrombocytopenia_grade3)
    prob_thrombocytopenia_grade3 ~ add(addSd_prob_thrombocytopenia_grade3)
  })
}
