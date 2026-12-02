Chen_2020_mycophenolic_acid_active_sle_ctrough <- function() {
  description <- paste(
    "Landmark logistic exposure-response model for the probability of",
    "active systemic lupus erythematosus (SLEDAI >= 6) as a linear-logit",
    "function of the steady-state mycophenolic acid (MPA) trough in",
    "children with SLE on twice-daily mycophenolate mofetil (Chen 2020):",
    "logit(p) = beta0 + beta1 * Ctrough with beta0 = 1.30 and beta1 =",
    "-1.05 per ug/mL. Univariate two-parameter logistic regression; no",
    "between-subject variability and no residual error in the source",
    "(Bernoulli likelihood). There is no PK layer and no ODE: the",
    "individual pre-dose MPA concentration enters as the CTROUGH covariate",
    "column (ug/mL). One of four exposure-response models in",
    "the Chen_2020_mycophenolic_acid_* family (SLEDAI Emax and active-SLE",
    "logistic regression, each driven by AUC0-12 or Ctrough)."
  )
  reference <- paste(
    "Chen Y, Sun L, Xu H, Dong M, Mizuno T, Vinks AA, Brunner HI, Li Y,",
    "Li Z. PK/PD Study of Mycophenolate Mofetil in Children With Systemic",
    "Lupus Erythematosus to Inform Model-Based Precision Dosing. Front",
    "Pharmacol. 2020;11:605060. doi:10.3389/fphar.2020.605060. PMID:",
    "33488386. PMCID: PMC7819284. Coefficients from the Results text",
    "('The logistic regression coefficients from the fit were 1.30 and",
    "-1.05'), Eq. 2 and Table 3."
  )
  vignette <- "Chen_2020_mycophenolic_acid"
  units <- list(
    time = "n/a (static landmark logistic regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "prob_active_sle (probability of active SLE, SLEDAI >= 6, 0-1; not a drug concentration)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Individual steady-state mycophenolic acid trough (pre-dose) plasma concentration on twice-daily mycophenolate mofetil.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma MPA (EMIT immunoassay, Siemens Viva-E; linear range",
        "0.1-15 ug/mL) at steady state on a stable MMF dose for at least 10",
        "weeks. Taken as the measured pre-dose sample, drawn 30 min before",
        "the morning MMF dose (Methods, 'Laboratory Analysis'); the paper",
        "does not say whether Ctrough is that measured value or a Bayesian",
        "prediction at the end of the 12 h interval. Mean (SD) 1.3 (1.0) in",
        "active and 2.5 (1.7) ug/mL in inactive SLE (Results). Enters the",
        "logit LINEARLY, uncentred and untransformed, although Eq. 2 prints",
        "ln(Ctrough): only the linear form reproduces Table 3 and Figure 6B",
        "(see the vignette)."
      ),
      source_name = "Ctrough"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 67L,
    n_studies = 1L,
    age_range = "4-18 years",
    age_mean = "13.2 years (SD 2.8) (Supplementary Table S3)",
    weight_range = "18-73 kg (Supplementary Table S3)",
    weight_mean = "45.0 kg (SD 11.1) (Supplementary Table S3)",
    sex_female_pct = 83.6,
    race_ethnicity = "Chinese (single centre, Shanghai)",
    disease_state = paste(
      "Paediatric systemic lupus erythematosus (ACR criteria) on mycophenolate",
      "mofetil with prednisolone and hydroxychloroquine; 25 active (SLEDAI >=",
      "6, mean 13.4) and 42 inactive (mean SLEDAI 2.6) at the time of PK",
      "sampling (Table 1)."
    ),
    dose_range = paste(
      "Mycophenolate mofetil 20-40 mg/kg/day orally in two divided doses",
      "(maximum 1.5 g/day at initiation), as CellCept capsules (n = 21) or",
      "dispersible tablets (n = 46); mean 22.8-24.0 mg/kg/day by group",
      "(Table 1); 500-2000 mg per day (Supplementary Table S3)."
    ),
    regions = "China (Children's Hospital of Fudan University, Shanghai)",
    notes = paste(
      "Retrospective cross-sectional study, December 2015 to December 2017;",
      "one PK evaluation and one SLEDAI per patient. Patients on",
      "cyclosporine, tacrolimus or methotrexate were excluded. Fitting",
      "software not stated."
    )
  )

  ini({
    # Chen 2020 Eq. 2 prints f = 1 / (1 + exp(beta0' + beta1' * ln Ctrough))
    # and calls f the probability of active SLE. With the printed
    # coefficients that form reproduces neither Table 3 nor Figure 6B. The
    # standard logistic regression logit(P(active)) = beta0 + beta1 *
    # Ctrough, with Ctrough untransformed, reproduces all of them: P(active)
    # = 0.50, 0.20 and 0.10 at Ctrough = 1.24, 2.56 and 3.33 ug/mL (Table 3:
    # 1.24, 2.56, 3.33) and about 0.73 at Ctrough = 0.3 ug/mL (Figure 6B).
    logit_ref <- 1.30
    label("Logit of the probability of active SLE at CTROUGH = 0 (unitless logit)") # Results, 'The logistic regression coefficients from the fit were 1.30 and -1.05 for beta0 and beta1'
    e_ctrough_logit <- -1.05
    label("Log-odds of active SLE per 1 ug/mL increase in MPA trough concentration (unitless logit)") # Results, beta1 = -1.05; the multivariable Table 2 OR is 0.43 (95% CI 0.21-0.87), adjusted for sex, age, HCQ dose and CrCL

    # The source likelihood is Bernoulli; this placeholder residual only
    # lets nlmixr2 accept the model for simulation.
    addSd_prob_active_sle <- fixed(0.001)
    label("Placeholder additive residual SD on prob_active_sle; not from the source (unitless)")
  })

  model({
    logit_active_sle <- logit_ref + e_ctrough_logit * CTROUGH
    prob_active_sle <- expit(logit_active_sle)
    prob_active_sle ~ add(addSd_prob_active_sle)
  })
}
