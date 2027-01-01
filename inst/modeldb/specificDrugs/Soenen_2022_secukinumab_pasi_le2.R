Soenen_2022_secukinumab_pasi_le2 <- function() {
  description <- paste(
    "Mixed-effects logistic exposure-response model for the probability of",
    "achieving optimal clinical response defined as absolute Psoriasis Area",
    "and Severity Index (PASI) <= 2 during steady-state secukinumab",
    "maintenance therapy in 64 adults with moderate to severe chronic plaque",
    "psoriasis (Soenen 2022, BIOLOPTIM-SEC, NCT04080661, 121 steady-state",
    "observations). logit(p_i) = -0.886 + eta_i + 0.062 * CTROUGH, with a",
    "subject-level additive random intercept on the logit scale (variance",
    "7.93) and linear uncentred steady-state secukinumab trough concentration",
    "CTROUGH (mg/L) as the sole retained predictor. Fitted in R (lme4::glmer,",
    "binomial likelihood). No ODE and no dosing events; drive CTROUGH from",
    "observed steady-state troughs or the companion model",
    "Soenen_2022_secukinumab. Companion response models from the same paper:",
    "Soenen_2022_secukinumab_pasi90 and",
    "Soenen_2022_secukinumab_pasi_le2_or_pasi90.",
    sep = " "
  )
  reference <- paste(
    "Soenen R, Wang Z, Grine L, Dreesen E, Schots L, Brouwers E,",
    "Declerck P, Thomas D, Lambert J. Therapeutic drug monitoring in",
    "dermatology: the way towards dose optimization of secukinumab in",
    "chronic plaque psoriasis. Clin Exp Dermatol. 2022;47(7):1324-1336.",
    "doi:10.1111/ced.15157. PMID: 35245966. PMCID: PMC9320967.",
    sep = " "
  )
  vignette <- "Soenen_2022_secukinumab"
  units <- list(
    time = "n/a (static steady-state exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; secukinumab exposure enters through the CTROUGH covariate)",
    concentration = "prob_pasi_le2 (probability of achieving absolute PASI <= 2, 0-1); CTROUGH in mg/L"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Individual steady-state secukinumab serum trough concentration during maintenance therapy",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Measured pre-dose serum secukinumab trough concentration (TC) at",
        "steady state (Week 24 onwards on standard 300 mg SC maintenance",
        "dosing; Figure 2 spans 12.0 to 88.6 mg/L). Enters the logit linearly",
        "and uncentred. Can be supplied from measured TDM samples or predicted",
        "from the companion trough model Soenen_2022_secukinumab. The ROC",
        "minimum effective threshold is 39.1 mg/L (typical response",
        "probability 82.3%, reported as 82.5% in Table 2); upper therapeutic",
        "window limit 45.2 mg/L."
      ),
      source_name = "TC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 64L,
    n_studies = 1L,
    n_observations = 121L,
    age_median = "47.5 years (IQR 37.0-60; Table 1, n = 78; Results text states 48.5 years)",
    weight_median = "83.5 kg (IQR 74.4-94.2; Table 1, n = 78)",
    bmi_median = "27.3 kg/m^2 (IQR 24.9-31.5; Table 1, n = 78; Results text states 28.4 kg/m^2)",
    sex_female_pct = 37.2,
    race_ethnicity = c(White = 97.4, Hispanic_Latino = 2.6),
    disease_state = "Moderate to severe chronic plaque psoriasis (median baseline PASI 11.0, IQR 8.4-15.0; median disease duration 17.0 years; Table 1)",
    dose_range = "Secukinumab 300 mg SC maintenance dosing (every 4 weeks or every month)",
    regions = "Belgium (three dermatology centres, including University Hospital of Ghent)",
    notes = paste(
      "Prospective multicentre BIOLOPTIM-SEC study (NCT04080661); 121 paired",
      "steady-state trough concentration and PASI observations from 64 adults",
      "during maintenance phase (Week 24 onwards). Fitted with R lme4::glmer",
      "(binomial family, logit link); final AIC = 130.3 (base AIC = 132.0).",
      "ROC AUC = 0.69 (95% CI 0.59-0.79)."
    )
  )

  ini({
    # Equation 2 and Supplementary Table S2, Response model (definition PASI <= 2), Final model (AIC = 130.3)
    logit_ref <- -0.886; label("Logit of achieving PASI <= 2 at zero secukinumab trough concentration (unitless)") # Table S2, Response model (definition PASI <= 2), Final model Intercept = -0.886 (142% RSE; bootstrap median -0.982, 95% CI -5.02 to 4.33)
    cov_ctrough_logit <- 0.062; label("Log-odds of achieving PASI <= 2 per 1 mg/L increase in secukinumab trough concentration (1/(mg/L))") # Table S2, Response model (definition PASI <= 2), Final model Slope = 0.062 (49.7% RSE; bootstrap median 0.0646, 95% CI -0.0285 to 0.201)

    # Subject-level additive random intercept on the logit scale (lme4::glmer).
    # Table S2 labels this row 'IIV of intercept (%)' = 7.93 with '%RSE' = 35.5;
    # across all six GLMM rows in Table S2, reported %RSE equals 100 * sqrt(val) / val
    # (100 * sqrt(7.93) / 7.93 = 35.51%), identifying 7.93 as the glmer logit-scale
    # random-intercept variance (SD = 2.816), not a %CV. See vignette Assumptions and deviations.
    etalogit_ref ~ 7.93 # Table S2, Response model (definition PASI <= 2), Final model 'IIV of intercept (%)' = 7.93 (glmer random-intercept variance on logit scale; SD = 2.816; reported %RSE 35.5)

    # Placeholder residual: the source likelihood is Bernoulli (no residual error parameter).
    addSd_prob_pasi_le2 <- fixed(0.001); label("Placeholder additive residual SD on prob_pasi_le2; not from source; Bernoulli likelihood (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Equation 2: P(optimal clinical response) = 1 - 1 / (1 + exp(intercept_i + theta_slope * TC_i))
    logit_pasi_le2 <- logit_ref + etalogit_ref + cov_ctrough_logit * CTROUGH
    prob_pasi_le2 <- expit(logit_pasi_le2)
    prob_pasi_le2 ~ add(addSd_prob_pasi_le2)
  })
}
