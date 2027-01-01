Soenen_2022_secukinumab_pasi_le2_or_pasi90 <- function() {
  description <- paste(
    "Mixed-effects logistic exposure-response model for the probability of",
    "achieving composite optimal clinical response defined as absolute",
    "Psoriasis Area and Severity Index (PASI) <= 2 or >= 90% reduction from",
    "baseline (PASI90) during steady-state secukinumab maintenance therapy",
    "in 64 adults with moderate to severe chronic plaque psoriasis (Soenen",
    "2022, BIOLOPTIM-SEC, NCT04080661, 121 steady-state observations).",
    "logit(p_i) = -1.14 + eta_i + 0.0943 * CTROUGH, with a subject-level",
    "additive random intercept on the logit scale (variance 13.6) and linear",
    "uncentred steady-state secukinumab trough concentration CTROUGH (mg/L)",
    "as the sole retained predictor. Fitted in R (lme4::glmer, binomial",
    "likelihood). No ODE and no dosing events; drive CTROUGH from observed",
    "steady-state troughs or the companion model Soenen_2022_secukinumab.",
    "Companion response models from the same paper:",
    "Soenen_2022_secukinumab_pasi_le2 and Soenen_2022_secukinumab_pasi90.",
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
    concentration = "prob_pasi_le2_or_pasi90 (probability of achieving PASI <= 2 or PASI90, 0-1); CTROUGH in mg/L"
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
        "probability 92.7%, matching Table 2); no separate upper limit was",
        "identified because 39.1 mg/L already reached 99% at the 95th",
        "percentile of model prediction."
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
      "(binomial family, logit link); final AIC = 117.5 (base AIC = 121.1).",
      "ROC AUC = 0.69 (95% CI 0.59-0.79)."
    )
  )

  ini({
    # Equation 2 and Supplementary Table S2, Response model (definition PASI <= 2 or Delta PASI >= 90), Final model (AIC = 117.5)
    logit_ref <- -1.14; label("Logit of achieving PASI <= 2 or PASI90 at zero secukinumab trough concentration (unitless)") # Table S2, Response model (definition PASI <= 2 or Delta PASI >= 90), Final model Intercept = -1.14 (141% RSE; bootstrap median -1.185, 95% CI -5.85 to 2.30)
    cov_ctrough_logit <- 0.0943; label("Log-odds of achieving PASI <= 2 or PASI90 per 1 mg/L increase in secukinumab trough concentration (1/(mg/L))") # Table S2, Response model (definition PASI <= 2 or Delta PASI >= 90), Final model Slope = 0.0943 (49.6% RSE; bootstrap median 0.0952, 95% CI 0.0312 to 0.341)

    # Subject-level additive random intercept on the logit scale (lme4::glmer).
    # Table S2 labels this row 'IIV of intercept (%)' = 13.6 with '%RSE' = 27.1;
    # 100 * sqrt(13.6) / 13.6 = 27.12%, identifying 13.6 as the glmer logit-scale
    # random-intercept variance (SD = 3.688), not a %CV. See vignette Assumptions and deviations.
    etalogit_ref ~ 13.6 # Table S2, Response model (definition PASI <= 2 or Delta PASI >= 90), Final model 'IIV of intercept (%)' = 13.6 (glmer random-intercept variance on logit scale; SD = 3.688; reported %RSE 27.1)

    # Placeholder residual: the source likelihood is Bernoulli (no residual error parameter).
    addSd_prob_pasi_le2_or_pasi90 <- fixed(0.001); label("Placeholder additive residual SD on prob_pasi_le2_or_pasi90; not from source; Bernoulli likelihood (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Equation 2: P(optimal clinical response) = 1 - 1 / (1 + exp(intercept_i + theta_slope * TC_i))
    logit_pasi_le2_or_pasi90 <- logit_ref + etalogit_ref + cov_ctrough_logit * CTROUGH
    prob_pasi_le2_or_pasi90 <- expit(logit_pasi_le2_or_pasi90)
    prob_pasi_le2_or_pasi90 ~ add(addSd_prob_pasi_le2_or_pasi90)
  })
}
