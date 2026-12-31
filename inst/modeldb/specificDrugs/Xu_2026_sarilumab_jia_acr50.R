Xu_2026_sarilumab_jia_acr50 <- function() {
  description <- "Landmark logistic exposure-response model for the probability of a JIA-ACR50 response at week 12 in children with polyarticular-course juvenile idiopathic arthritis treated with subcutaneous sarilumab (Xu 2026): logit(p) = b0 + b1*ln(Ctrough) + b2*Weight. No PK layer: the individual week-12 trough enters as the CTROUGH covariate (mg/L), for example from modellib('Xu_2026_sarilumab'). Logistic regression with no between-subject variability and a Bernoulli likelihood."
  reference <- "Xu C, Zhang M, Liu Y, Baret-Cormel L, De Benedetti F, Abdallah H, Kanamaluru V, Meng Z. Modeling, Simulation, and Extrapolation to Optimize Pediatric Development Plan: Sarilumab Polyarticular-Course Juvenile Arthritis Application. J Pharmacokinet Pharmacodyn. 2026. doi:10.1007/s10928-026-10024-z"
  vignette <- "Xu_2026_sarilumab_pcjia"
  units <- list(
    time = "n/a (static landmark exposure-response regression at week 12; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "prob_jia_acr50 (probability of a JIA-ACR50 response at week 12, 0-1)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Individual sarilumab serum trough concentration at week 12 (end of the 12-week core treatment phase).",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Observed pre-dose serum sarilumab concentration at week 12; for patients who discontinued, the last Ctrough before discontinuation was carried forward (Methods). Enters the linear predictor on the natural-log scale ('ln(exposure)', Supplemental Table S7). mg/L (equivalently ug/mL), the paper's concentration unit; not the register's default ng/mL.",
      source_name = "Ctrough"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline weight, a main effect in every base exposure-response model (Methods), entered linearly and uncentred (Supplemental Table S7).",
      source_name = "Weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 36L,
    n_studies = 1L,
    age_range = "2-17 years (42 enrolled pcJIA patients, Supplemental Table S5)",
    age_median = "8.5 years (42 enrolled pcJIA patients)",
    weight_range = "11.5-59.0 kg (42 enrolled pcJIA patients)",
    weight_median = "29.1 kg (42 enrolled pcJIA patients)",
    sex_female_pct = 64.3,
    disease_state = "Polyarticular-course juvenile idiopathic arthritis.",
    dose_range = "Sarilumab SC for 12 weeks: 2 or 2.5 mg/kg Q2W, 3 or 4 mg/kg Q2W, 2 or 2.5 mg/kg QW (lower dose for 30-60 kg, higher for 10-<30 kg).",
    regions = "Multinational.",
    notes = "Patients who completed the 12-week core treatment phase of the phase 2 dose-finding portion of NCT02776735 (N = 36, Table 3); dropouts counted as non-responders. Demographics are for the 42 enrolled patients (Supplemental Tables S5 and S6)."
  )

  ini({
    # Supplemental Table S7, JIA-ACR 50 block; footnote: logit of probability of
    # ACR50 response = b0 + b1*ln(Ctrough) + b2*Weight. Covariates are uncentred; ln is the natural log.
    logit_ref <- 1.4833
    label("Logit of the JIA-ACR50 response probability at CTROUGH = 1 mg/L and zero covariates (unitless)") # Supplemental Table S7, JIA-ACR 50 'b0' = 1.4833 (95% CI -0.5267, 3.4934), P = 0.1481
    cov_ctrough_logit <- 0.6791
    label("Log-odds of JIA-ACR50 response per unit increase in ln(CTROUGH) (unitless)") # Supplemental Table S7, JIA-ACR 50 'b1: ln(exposure)' = 0.6791 (95% CI 0.1662, 1.1920), P = 0.0095
    cov_wt_logit <- -0.00894
    label("Log-odds of JIA-ACR50 response per kg of baseline body weight (1/kg)") # Supplemental Table S7, JIA-ACR 50 'b2: Weight' = -0.00894 (95% CI -0.06471, 0.04683), P = 0.7534

    # Bernoulli likelihood in the source; this placeholder residual only lets
    # nlmixr2 accept the model for simulation. Not a published quantity.
    addSd_prob_jia_acr50 <- fixed(0.001)
    label("Placeholder additive residual SD on prob_jia_acr50; not from the source (fraction)")
  })
  model({
    logit_jia_acr50 <- logit_ref +
      cov_ctrough_logit * log(CTROUGH) +
      cov_wt_logit * WT
    prob_jia_acr50 <- expit(logit_jia_acr50)
    prob_jia_acr50 ~ add(addSd_prob_jia_acr50)
  })
}
