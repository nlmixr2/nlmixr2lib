Chen_2020_mycophenolic_acid_active_sle_auc <- function() {
  description <- paste(
    "Landmark logistic exposure-response model for the probability of",
    "active systemic lupus erythematosus (SLEDAI >= 6) as a linear-logit",
    "function of the steady-state mycophenolic acid (MPA) AUC0-12 in",
    "children with SLE on twice-daily mycophenolate mofetil (Chen 2020):",
    "logit(p) = beta0 + beta1 * AUC with beta0 = 2.48 and beta1 = -0.074",
    "per ug*h/mL. Univariate two-parameter logistic regression; no",
    "between-subject variability and no residual error in the source",
    "(Bernoulli likelihood). There is no PK layer and no ODE: the",
    "individual AUC0-12 (a Bayesian estimate from four samples with the",
    "Woillard 2014 paediatric-SLE MPA model as prior) enters as the",
    "AUC_MPA_SS12 covariate column. One of four exposure-response models in",
    "the Chen_2020_mycophenolic_acid_* family (SLEDAI Emax and active-SLE",
    "logistic regression, each driven by AUC0-12 or Ctrough)."
  )
  reference <- paste(
    "Chen Y, Sun L, Xu H, Dong M, Mizuno T, Vinks AA, Brunner HI, Li Y,",
    "Li Z. PK/PD Study of Mycophenolate Mofetil in Children With Systemic",
    "Lupus Erythematosus to Inform Model-Based Precision Dosing. Front",
    "Pharmacol. 2020;11:605060. doi:10.3389/fphar.2020.605060. PMID:",
    "33488386. PMCID: PMC7819284. Coefficients from the Results text",
    "('The logistic regression coefficients were 2.48 and -0.074'), Eq. 1",
    "and Table 3."
  )
  vignette <- "Chen_2020_mycophenolic_acid"
  units <- list(
    time = "n/a (static landmark logistic regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_MPA_SS12 covariate column)",
    concentration = "prob_active_sle (probability of active SLE, SLEDAI >= 6, 0-1; not a drug concentration)"
  )

  covariateData <- list(
    AUC_MPA_SS12 = list(
      description = "Individual steady-state mycophenolic acid AUC over the 12 h twice-daily mycophenolate mofetil dosing interval (AUC0-12).",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma MPA (EMIT immunoassay, Siemens Viva-E) on a stable MMF",
        "dose for at least 10 weeks. Each child's AUC0-12 was a maximum a",
        "posteriori Bayesian estimate in MW/Pharm++ from samples at 30 min",
        "pre-dose and 20 min, 1 h and 3 h post-dose, with the Woillard 2014",
        "paediatric-SLE MPA population PK model as prior. Median 40.6, range",
        "12.6-170.8 ug*h/mL; mean (SD) 32.4 (14.8) in active and 55.7 (31.1)",
        "in inactive SLE (Results). Not dose-normalised, unlike AUC_MPA.",
        "Enters the logit LINEARLY, uncentred and untransformed, although Eq.",
        "1 prints ln(AUC): only the linear form reproduces Table 3 and Figure",
        "6A (see the vignette)."
      ),
      source_name = "MPA AUC0-12"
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
    # Chen 2020 Eq. 1 prints f = 1 / (1 + exp(beta0 + beta1 * ln AUC)) and
    # calls f the probability of active SLE. With the printed coefficients
    # that form reproduces neither Table 3 nor Figure 6A. The standard
    # logistic regression logit(P(active)) = beta0 + beta1 * AUC, with AUC
    # untransformed, reproduces all of them: P(active) = 0.50, 0.20 and
    # 0.10 at AUC = 33.5, 52.2 and 63.2 (Table 3: 34, 52, 63) and 0.82 at the
    # lowest observed AUC, 12.6 (Figure 6A). exp(beta1) = 0.929 also matches
    # the Table 2 odds ratio of 0.93 per ug*h/mL.
    logit_ref <- 2.48
    label("Logit of the probability of active SLE at AUC_MPA_SS12 = 0 (unitless logit)") # Results, 'The logistic regression coefficients were 2.48 and -0.074 for beta0 and beta1'
    e_auc_logit <- -0.074
    label("Log-odds of active SLE per 1 ug*h/mL increase in MPA AUC0-12 (unitless logit)") # Results, beta1 = -0.074; Table 2 multivariable OR 0.93 (95% CI 0.88-0.98)

    # The source likelihood is Bernoulli; this placeholder residual only
    # lets nlmixr2 accept the model for simulation.
    addSd_prob_active_sle <- fixed(0.001)
    label("Placeholder additive residual SD on prob_active_sle; not from the source (unitless)")
  })

  model({
    logit_active_sle <- logit_ref + e_auc_logit * AUC_MPA_SS12
    prob_active_sle <- expit(logit_active_sle)
    prob_active_sle ~ add(addSd_prob_active_sle)
  })
}
