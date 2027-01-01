Garrett_2023_bosutinib_ccyr <- function() {
  description <- paste(
    "Binomial logistic exposure-efficacy model for cumulative complete",
    "cytogenetic response (CCyR) to first-line bosutinib in adults with newly",
    "diagnosed Ph-positive chronic phase chronic myeloid leukaemia (BELA,",
    "BFORE and B1871048, n = 554). logit(P(CCyR)) = -10.5 + 2.7 * log(Cavg),",
    "where Cavg is the model-predicted average bosutinib concentration",
    "(ng/mL), the cumulative AUC up to the initial response divided by that",
    "time, from the population PK model Garrett_2023_bosutinib. Static",
    "landmark regression: no ODE, no random effects, no residual error",
    "(Bernoulli likelihood). No demographic or laboratory covariate was",
    "retained.",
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
    dosing = "n/a (no dose events; exposure enters as the CAV covariate)",
    concentration = "prob_ccyr (probability of cumulative complete cytogenetic response, 0-1)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-predicted average bosutinib plasma concentration up to the initial response",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cumulative AUC up to the time of initial response divided by that",
        "time (Garrett 2023 Methods), from individual post hoc predictions of",
        "the population PK model. Enters as a natural log (log(Cavg),",
        "Garrett 2023 equation and Table S2). Pooled median 98.0 ng/mL in",
        "responders and 58.8 ng/mL in non-responders (Table 2); geometric",
        "mean Day-28 Cavg 120.8 ng/mL at 500 mg QD and 91.2 ng/mL at 400 mg",
        "QD (Tables S3, S4)."
      ),
      source_name = "Cavg"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 554L,
    n_studies = 3L,
    age_range = "18-91 years (Garrett 2023 Table 1, all 573 PK-evaluable patients)",
    weight_range = "33.2-136.0 kg (Garrett 2023 Table 1)",
    sex_female_pct = 40.6,
    race_ethnicity = "White 64.2%, Asian 27.4%, Black 2.1%, Other 6.3% (Garrett 2023 Table 1, N = 573)",
    disease_state = "Newly diagnosed Ph-positive chronic phase chronic myeloid leukaemia (<= 6 months from diagnosis), ECOG 0-1, no prior TKI.",
    dose_range = "Bosutinib 500 mg QD (BELA) or 400 mg QD (BFORE, B1871048) starting dose; escalation to 600 mg and reduction to 300 (or 200) mg allowed.",
    regions = "Multinational; B1871048 enrolled Japanese patients only.",
    notes = "Ph-positive patients only: 450 responders and 104 non-responders (Garrett 2023 Table 2). Model fit: deviance difference 102.6 on 1 df, AIC 436.5, log-likelihood -216.2 (Table S2)."
  )

  ini({
    logit_ref <- -10.5; label("Logit of P(CCyR) at Cavg = 1 ng/mL (unitless)") # Table S2 CCyR Intercept -10.5 (95% CI -13.3, -7.9); equation 2
    cov_cav_logit <- 2.7; label("Log-odds of CCyR per unit increase in log(Cavg) (unitless)") # Table S2 CCyR log(Cavg) 2.7 (2.1, 3.4); odds ratio 15.6 (8.5, 30.0); equation 2

    # Placeholder residual, not from the source: the likelihood is Bernoulli.
    addSd_prob_ccyr <- fixed(0.001); label("Placeholder additive residual SD on prob_ccyr; the source likelihood is Bernoulli (fraction)") # not from source; see the vignette Assumptions and deviations
  })

  model({
    logit_ccyr <- logit_ref + cov_cav_logit * log(CAV)
    prob_ccyr <- expit(logit_ccyr)
    prob_ccyr ~ add(addSd_prob_ccyr)
  })
}
