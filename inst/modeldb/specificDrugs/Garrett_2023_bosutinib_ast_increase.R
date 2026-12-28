Garrett_2023_bosutinib_ast_increase <- function() {
  description <- paste(
    "Ordinal (proportional-odds) logistic exposure-safety model for the worst",
    "CTCAE grade of elevated aspartate aminotransferase (AST) in the first",
    "year of first-line bosutinib in adults with newly diagnosed chronic",
    "phase chronic myeloid leukaemia (BELA, BFORE and B1871048, n = 569).",
    "With eta = 0.006 * Ctrough + 0.6 * log(baseline AST),",
    "logit(P(grade <= k)) = cut_k - eta for cutpoints 3.6, 4.1, 4.8 and",
    "7.5, where Ctrough is the model-predicted bosutinib trough",
    "concentration (ng/mL) prior to the event from Garrett_2023_bosutinib.",
    "No time-to-event term. Outputs the probabilities of grade >= 1, >= 2,",
    ">= 3 and >= 4. Static landmark regression: no ODE, no random effects,",
    "no residual error.",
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
    concentration = "prob_ast_increase, prob_ast_increase_grade2, prob_ast_increase_grade3, prob_ast_increase_grade4 (probabilities, 0-1)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Model-predicted bosutinib trough plasma concentration prior to the event",
      units = "ng/mL",
      type = "continuous",
      no_reference = paste(
        "Enters a logit or log-hazard linear predictor directly, without being normalised to a",
        "reference value, so the effect is never one at any value of the covariate."
      ),
      reference_category = NULL,
      notes = paste(
        "Individual post hoc prediction from the Garrett 2023 population PK",
        "model ('predicted trough concentration prior to event'). Enters",
        "LINEARLY, untransformed (Table S7 'Ctrough, ng/mL')."
      ),
      source_name = "Ctrough"
    ),
    AST_BASE = list(
      description = "Baseline aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      no_reference = paste(
        "Enters a logit or log-hazard linear predictor directly, without being normalised to a",
        "reference value, so the effect is never one at any value of the covariate."
      ),
      reference_category = NULL,
      notes = paste(
        "Enters as a natural log, not normalised (Table S7 'log(BAST), U/L'",
        "0.6). Included in the base model to adjust for baseline liver",
        "function (Garrett 2023 Methods). Median 24-26 U/L across the three",
        "studies, range 5.0-76.0 (Table 1)."
      ),
      source_name = "BAST"
    )
  )

  paper_specific_parameters <- c(
    "ast_increase_cut1",
    "ast_increase_cut2",
    "ast_increase_cut3",
    "ast_increase_cut4"
  )

  population <- list(
    species = "human",
    n_subjects = 569L,
    n_studies = 3L,
    age_range = "18-91 years (Garrett 2023 Table 1)",
    weight_range = "33.2-136.0 kg (Garrett 2023 Table 1)",
    sex_female_pct = 40.6,
    race_ethnicity = "White 64.2%, Asian 27.4%, Black 2.1%, Other 6.3% (Garrett 2023 Table 1, N = 573)",
    disease_state = "Newly diagnosed chronic phase chronic myeloid leukaemia (<= 6 months from diagnosis), ECOG 0-1, no prior TKI.",
    dose_range = "Bosutinib 500 mg QD (BELA) or 400 mg QD (BFORE, B1871048) starting dose; escalation to 600 mg and reduction to 300 (or 200) mg allowed.",
    regions = "Multinational; B1871048 enrolled Japanese patients only.",
    notes = "Worst elevated-AST grade in year 1: grade 0 73.9%, 1 8.9%, 2 7.7%, 3 8.9%, 4 0.7% (Garrett 2023 Table S5, N = 574); 569 patients had a baseline AST and entered the model (Table S7)."
  )

  ini({
    # Table S7 elevated AST, ordinal logistic regression without a
    # time-to-event term, in the R MASS::polr parameterisation
    # logit(P(grade <= k)) = cut_k - eta.
    ast_increase_cut1 <- 3.6; label("Cutpoint of logit P(grade <= 0) (unitless)") # Table S7 elevated AST 'Intercept: Grade 0 to 1' 3.6 (95% CI 1.8, 5.3)
    ast_increase_cut2 <- 4.1; label("Cutpoint of logit P(grade <= 1) (unitless)") # Table S7 elevated AST 'Intercept: Grade 1 to 2' 4.1 (2.4, 5.9)
    ast_increase_cut3 <- 4.8; label("Cutpoint of logit P(grade <= 2) (unitless)") # Table S7 elevated AST 'Intercept: Grade 2 to 3' 4.8 (3.0, 6.6)
    ast_increase_cut4 <- 7.5; label("Cutpoint of logit P(grade <= 3) (unitless)") # Table S7 elevated AST 'Intercept: Grade 3 to 4' 7.5 (5.5, 9.5)
    cov_ctrough_ast_increase <- 0.006; label("Log-odds of a higher AST grade per ng/mL of Ctrough (mL/ng)") # Table S7 elevated AST 'Ctrough, ng/mL' 0.006 (0.001, 0.01)
    cov_ast_base_ast_increase <- 0.6; label("Log-odds of a higher AST grade per unit increase in log(baseline AST) (unitless)") # Table S7 elevated AST 'log(BAST), U/L' 0.6 (0.1, 1.2); odds ratio 1.9

    # Placeholder residuals, not from the source: the likelihood is ordinal.
    addSd_prob_ast_increase <- fixed(0.001); label("Placeholder additive residual SD on prob_ast_increase; the source likelihood is ordered categorical (fraction)") # not from source; see the vignette Assumptions and deviations
    addSd_prob_ast_increase_grade2 <- fixed(0.001); label("Placeholder additive residual SD on prob_ast_increase_grade2; the source likelihood is ordered categorical (fraction)") # not from source; see the vignette Assumptions and deviations
    addSd_prob_ast_increase_grade3 <- fixed(0.001); label("Placeholder additive residual SD on prob_ast_increase_grade3; the source likelihood is ordered categorical (fraction)") # not from source; see the vignette Assumptions and deviations
    addSd_prob_ast_increase_grade4 <- fixed(0.001); label("Placeholder additive residual SD on prob_ast_increase_grade4; the source likelihood is ordered categorical (fraction)") # not from source; see the vignette Assumptions and deviations
  })

  model({
    eta_ast_increase <- cov_ctrough_ast_increase * CTROUGH +
      cov_ast_base_ast_increase * log(AST_BASE)

    prob_ast_increase <- expit(eta_ast_increase - ast_increase_cut1)
    prob_ast_increase_grade2 <- expit(eta_ast_increase - ast_increase_cut2)
    prob_ast_increase_grade3 <- expit(eta_ast_increase - ast_increase_cut3)
    prob_ast_increase_grade4 <- expit(eta_ast_increase - ast_increase_cut4)

    prob_ast_increase ~ add(addSd_prob_ast_increase)
    prob_ast_increase_grade2 ~ add(addSd_prob_ast_increase_grade2)
    prob_ast_increase_grade3 ~ add(addSd_prob_ast_increase_grade3)
    prob_ast_increase_grade4 ~ add(addSd_prob_ast_increase_grade4)
  })
}
