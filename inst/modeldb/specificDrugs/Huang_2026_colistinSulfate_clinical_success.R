Huang_2026_colistinSulfate_clinical_success <- function() {
  description <- paste(
    "Static landmark logistic exposure-response model for clinical efficacy",
    "of intravenous colistin sulfate in critically ill adults with",
    "microbiologically confirmed carbapenem-resistant Gram-negative",
    "infections (Huang 2026; n = 55, 24 responders). The probability of",
    "clinical efficacy at end of treatment is expit(3.973 - 0.232 x APACHE II",
    "+ 0.031 x AUCss,24h/MIC), where AUCss,24h is the individual",
    "empirical-Bayes steady-state 24 h AUC of total colistin from the",
    "companion population PK model Huang_2026_colistinSulfate (supplied here",
    "as the AUC_COLISTIN data column) and MIC is the highest colistin MIC",
    "among the patient's confirmed pathogens (the MIC column). No ODE and no",
    "random effects. The paper's operative dosing target is not this curve",
    "but the univariable ROC cut-off derived alongside it, AUCss,24h/MIC >=",
    "40.53 (AUROC 0.712; sensitivity 62.5%, specificity 74.2%), which is",
    "exploratory and not externally validated."
  )
  reference <- paste(
    "Huang T, Niu L, Qin L, Feng H, Wei M, Zhu D, Wen H, Hu J, Chen Z,",
    "Zhang Z, Wu Y, Liu T (2026).",
    "Population Pharmacokinetics and Model-Informed Precision Dosing of",
    "Colistin Sulfate in Critically Ill Patients with Carbapenem-Resistant",
    "Gram-Negative Infections: A Prospective Pharmacokinetic-Pharmacodynamic",
    "Study.",
    "Drug Des Devel Ther 20:641015.",
    "doi:10.2147/DDDT.S641015. PMCID PMC13744153.",
    sep = " "
  )
  vignette <- "Huang_2026_colistinSulfate"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_COLISTIN covariate column)",
    concentration = "AUC_COLISTIN in ug*h/mL and MIC in mg/L; prob_clinical_success is a probability (0-1)"
  )

  covariateData <- list(
    AUC_COLISTIN = list(
      description = paste(
        "Individual steady-state 24 h area under the plasma",
        "concentration-time curve of TOTAL colistin (colistin A + colistin B)",
        "after intravenous colistin sulfate."
      ),
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Huang 2026 'AUCss,24h': derived by empirical Bayes estimation from",
        "the final population PK model for each modelling-cohort patient",
        "(Methods, Clinical Outcomes and PK/PD Index Calculation), i.e.",
        "24 h daily dose / individual CL at steady state. Simulate it from",
        "modellib('Huang_2026_colistinSulfate') -- with doses on that",
        "model's 100 mg per MU scale, the AUC is in real concentration-time",
        "units because the model reproduces the measured concentrations.",
        "Total, not unbound, concentration."
      ),
      source_name = "AUCss,24h"
    ),
    MIC = list(
      description = "Colistin MIC of the infecting isolate; for polymicrobial infections the highest MIC among the confirmed pathogens.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "'For patients with multiple confirmed pathogens, the highest MIC",
        "was used as a conservative denominator representing the least",
        "susceptible isolate' (Methods). Table 1 distribution: <= 0.5 mg/L",
        "67.3%, 1 mg/L 5.5%, >= 2 mg/L 27.3%."
      ),
      source_name = "MIC"
    ),
    APACHE_II = list(
      description = "APACHE II score.",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the logit linearly and uncentred. Modelling cohort 23.7 +/- 5.7 (Table 1).",
      source_name = "APACHE II"
    )
  )

  covariatesDataExcluded <- list(
    DIS_DIAB = list(
      description = "Diabetes mellitus (1 = yes)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Univariable P < 0.10 (Supplementary Table S2) but not retained in the two-predictor final model.",
      source_name = "Diabetes mellitus"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 55L,
    n_studies = 1L,
    n_observations = "55 binary outcome records, one per patient (24 clinical-efficacy events)",
    age_range = "adults >= 18 years; mean 59 +/- 15 years (Table 1)",
    weight_range = "mean 65 +/- 11 kg (Table 1)",
    sex_female_pct = 100 * 10 / 55,
    race_ethnicity = c(Asian = 100),
    disease_state = paste(
      "Critically ill ICU adults with microbiologically confirmed",
      "carbapenem-resistant Gram-negative infection (A. baumannii 78.2%, P.",
      "aeruginosa 38.2%, K. pneumoniae 25.5%) on intravenous colistin",
      "sulfate; pulmonary infection 92.7%."
    ),
    dose_range = "Colistin sulfate 1.0-1.5 MU/day intravenously in two or three infusions.",
    regions = "China (single-centre ICU; ChiCTR2300072191).",
    notes = paste(
      "Clinical efficacy = improvement in infection documented by the",
      "treating team at end of treatment, supported by ventilator weaning,",
      "reduced or discontinued vasopressors, temperature <= 38 C, white",
      "cell count <= 10 x 10^9/L and procalcitonin < 0.05 ng/mL or a",
      "decrease > 80%; all others were failures (Methods). Predictors were",
      "screened by univariable logistic regression (P < 0.10) and the final",
      "model limited to two predictors (12 events per predictor; AIC 63.7;",
      "VIF 1.20). Coefficients are from the printed logit equation; Table 4",
      "prints odds ratios of 1.04 and 0.81, which do not exponentiate from",
      "those coefficients (exp(0.031) = 1.031, exp(-0.232) = 0.793) -- the",
      "equation is followed because the paper's calculator example (84.8%)",
      "reproduces from it and not from the odds ratios."
    )
  )

  ini({
    # Huang 2026 Results, Clinical Outcomes and Efficacy Predictors: the
    # printed model
    #   logit(P) = 3.973 - 0.232 x (APACHE II) + 0.031 x (AUCss,24h/MIC).
    # Both covariates enter uncentred, so logit_ref is the logit at APACHE II
    # = 0 and zero exposure. Table 4 odds ratios (1.04 and 0.81) disagree
    # with exp() of these coefficients; the equation is used because the
    # Figure 4 calculator example (APACHE II 15, AUCss,24h/MIC 39.6 at 1.0 MU
    # q12h and CL 5.05 L/h) gives expit(1.721) = 84.8%, as printed, only
    # with the equation coefficients.
    logit_ref <- 3.973; label("Logit of clinical efficacy at APACHE II = 0 and zero AUCss,24h/MIC (unitless)")             # Results, logit equation: intercept 3.973
    cov_apache_logit <- -0.232; label("Log-odds of clinical efficacy per APACHE II point (unitless)")                         # Results, logit equation: -0.232 x APACHE II; Table 4 OR 0.81 (95% CI 0.69-0.94)
    cov_aucmic_logit <- 0.031; label("Log-odds of clinical efficacy per unit increase in AUCss,24h/MIC (unitless)") # Results, logit equation: +0.031 x AUCss,24h/MIC; Table 4 OR 1.04 (95% CI 1.01-1.06)

    addSd_prob_clinical_success <- fixed(0.001); label("Placeholder additive residual SD on the clinical-efficacy probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # PK/PD index: steady-state 24 h AUC (ug*h/mL) over the MIC (mg/L), in h.
    aucmic <- AUC_COLISTIN / MIC

    logit_clinical_success <- logit_ref + cov_apache_logit * APACHE_II + cov_aucmic_logit * aucmic
    prob_clinical_success <- expit(logit_clinical_success)

    prob_clinical_success ~ add(addSd_prob_clinical_success)
  })
}
