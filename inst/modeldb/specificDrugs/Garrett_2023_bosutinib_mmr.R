Garrett_2023_bosutinib_mmr <- function() {
  description <- paste(
    "Binomial logistic exposure-efficacy model for cumulative major molecular",
    "response (MMR) to first-line bosutinib in adults with newly diagnosed",
    "chronic phase chronic myeloid leukaemia (BELA, BFORE and B1871048,",
    "n = 573). logit(P(MMR)) = -4.5 + 1.3 * log(Ctrough), where Ctrough is",
    "the model-predicted bosutinib trough concentration (ng/mL) prior to the",
    "initial response, from the population PK model Garrett_2023_bosutinib.",
    "Static landmark regression: no ODE, no random effects, no residual",
    "error (Bernoulli likelihood). No demographic or laboratory covariate",
    "was retained.",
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
    time = "n/a (static landmark exposure-efficacy regression)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate)",
    concentration = "prob_mmr (probability of cumulative major molecular response, 0-1)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Model-predicted bosutinib trough plasma concentration prior to the initial response",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Individual post hoc prediction from the Garrett 2023 population PK",
        "model ('trough concentration prior to initial response', Methods).",
        "Enters as a natural log (log(Ctrough), Garrett 2023 equation and",
        "Table S2). Pooled median 75.7 ng/mL in responders and 47.0 ng/mL in",
        "non-responders (Table 2); geometric mean steady-state Ctrough 90.7",
        "ng/mL at 500 mg QD and 67.9 ng/mL at 400 mg QD (Tables S3, S4)."
      ),
      source_name = "Ctrough"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 573L,
    n_studies = 3L,
    age_range = "18-91 years (Garrett 2023 Table 1)",
    weight_range = "33.2-136.0 kg (Garrett 2023 Table 1)",
    sex_female_pct = 40.6,
    race_ethnicity = "White 64.2%, Asian 27.4%, Black 2.1%, Other 6.3% (Garrett 2023 Table 1)",
    disease_state = "Newly diagnosed chronic phase chronic myeloid leukaemia (<= 6 months from diagnosis), ECOG 0-1, no prior TKI.",
    dose_range = "Bosutinib 500 mg QD (BELA) or 400 mg QD (BFORE, B1871048) starting dose; escalation to 600 mg and reduction to 300 (or 200) mg allowed.",
    regions = "Multinational; B1871048 enrolled Japanese patients only.",
    notes = "407 responders and 166 non-responders (Garrett 2023 Table 2). Model fit: deviance difference 111.2 on 1 df, AIC 582.6, log-likelihood -289.3 (Table S2)."
  )

  ini({
    logit_ref <- -4.5; label("Logit of P(MMR) at Ctrough = 1 ng/mL (unitless)") # Table S2 MMR Intercept -4.5 (95% CI -6.1, -3.1); equation 1
    cov_ctrough_logit <- 1.3; label("Log-odds of MMR per unit increase in log(Ctrough) (unitless)") # Table S2 MMR log(Ctrough) 1.3 (1.0, 1.7); odds ratio 3.8 (2.7, 5.7); equation 1

    # Placeholder residual, not from the source: the likelihood is Bernoulli.
    addSd_prob_mmr <- fixed(0.001); label("Placeholder additive residual SD on prob_mmr; the source likelihood is Bernoulli (fraction)") # not from source; see the vignette Assumptions and deviations
  })

  model({
    logit_mmr <- logit_ref + cov_ctrough_logit * log(CTROUGH)
    prob_mmr <- expit(logit_mmr)
    prob_mmr ~ add(addSd_prob_mmr)
  })
}
