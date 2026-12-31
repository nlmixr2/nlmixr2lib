Muensterman_2022_upadacitinib_acr50 <- function() {
  description <- paste0(
    "Landmark logistic exposure-response model for the probability of an ",
    "ACR50 response at week 12 (non-responder imputation) in adults with ",
    "psoriatic arthritis treated with placebo or upadacitinib 15 or 30 mg ",
    "once daily in SELECT-PsA 1 and SELECT-PsA 2. The logit is an intercept ",
    "plus an Emax function of the steady-state average upadacitinib plasma ",
    "concentration (CAV, from modellib('Muensterman_2022_upadacitinib'); 0 ",
    "for placebo). Baseline hsCRP scales Emax as a power function; age, BMI ",
    "and DMARD-IR versus bDMARD-IR population shift the intercept. Fitted ",
    "with the gnm package in R (Bernoulli likelihood); no between-subject ",
    "variability or residual error in the source. One of seven ",
    "exposure-response models in the Muensterman_2022_upadacitinib_* family."
  )
  reference <- paste(
    "Muensterman E, Engelhardt B, Gopalakrishnan S, Anderson JK, Mohamed",
    "M-EF. Upadacitinib pharmacokinetics and exposure-response analyses of",
    "efficacy and safety in psoriatic arthritis patients - Analyses of",
    "phase III clinical trials. Clin Transl Sci. 2022;15(1):267-278.",
    "doi:10.1111/cts.13146.",
    "Coefficients are the 'ACR50' block of Table S4; the model form and the",
    "covariate centring values are the published R code (Supporting",
    "Information, LOG_REG_FINAL[['ACR50']]) and Supplementary Methods",
    "Equation 9.",
    sep = " "
  )
  vignette <- "Muensterman_2022_upadacitinib"
  units <- list(
    time = "n/a (static landmark logistic regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_acr50 (probability of an ACR50 response at week 12, 0-1; not a drug concentration)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-estimated steady-state average upadacitinib plasma concentration over the once-daily dosing interval.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Uncentred; 0 for placebo patients, so the intercept is the placebo ",
        "logit. Supplementary Methods Equation 6: Cavg = Dose x F_rel / ",
        "(CL/F x 24 h) from the individual CL/F of ",
        "modellib('Muensterman_2022_upadacitinib'). Table 1 PsA medians: ",
        "15.2 ng/mL (15 mg) and 28.9 ng/mL (30 mg)."
      ),
      source_name = "CAVG"
    ),
    CRP = list(
      description = "Baseline high-sensitivity C-reactive protein (hsCRP).",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Baseline only. Power-form effect on Emax, (CRP / 5.835)^0.15; the ",
        "5.835 mg/L reference is 'MED = 5.835' in the published R code ",
        "(Table S2 median 5.84 mg/L)."
      ),
      source_name = "CRP"
    ),
    AGE = list(
      description = "Baseline age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear additive effect on the intercept, centred at 52 years ('AGE = AGE - 52' in the published R code; Table S2 median 52.0).",
      source_name = "AGE"
    ),
    BMI = list(
      description = "Baseline body mass index.",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear additive effect on the intercept, centred at 29.60 kg/m^2 ('BMI = BMI - 29.60' in the published R code).",
      source_name = "BMI"
    ),
    BIOLOGIC_IR = list(
      description = "Biologic DMARD inadequate responder indicator (1 = bDMARD-IR, SELECT-PsA 2 population; 0 = non-biologic DMARD-IR, SELECT-PsA 1 population).",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (bDMARD-IR). The source term 'POPN' adds +0.38 to the logit for the DMARD-IR population, so the model applies it to (1 - BIOLOGIC_IR) and the intercept is the bDMARD-IR value.",
      notes = paste0(
        "Table S4 labels the row 'Relative additive effect of Population on ",
        "Intercept'; the Results name the contrast 'bDMARD-IR versus ",
        "DMARD-IR population', and the ACR70 block of the same table ",
        "names the same POPN term 'DMARD-IR'. The DMARD-IR population is the ",
        "higher-responding group in Figure 3. 33.5% of the exposure-response ",
        "population was bDMARD-IR (Table S2)."
      ),
      source_name = "POPN (1 = DMARD-IR; BIOLOGIC_IR = 1 - POPN)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1916L,
    n_studies = 2L,
    age_range = "19-83 years (Table S2)",
    age_median = "52.0 years (Table S2)",
    weight_median = "84.6 kg (Table S2)",
    sex_female_pct = 53.9,
    disease_state = "Moderately to severely active psoriatic arthritis; 66.5% non-biologic DMARD-IR (SELECT-PsA 1), 33.5% bDMARD-IR (SELECT-PsA 2).",
    dose_range = "Placebo (n = 635), upadacitinib 15 mg (n = 640) or 30 mg (n = 641) once daily, extended-release tablet.",
    regions = "North America 32.6%, Eastern Europe 35.2%, Western Europe and Oceania 11.0%, Latin America 11.2%, Asia 6.9%, other 3.0% (Table S2).",
    notes = "One binary record per patient at week 12, non-responder imputation; median baseline hsCRP 5.84 mg/L (Table S2)."
  )

  ini({
    # Table S4 'ACR50' block. Emax and EC50 are fitted on the log scale (the
    # R code writes exp(Emax) and exp(EC50)) and Table S4 prints them
    # back-transformed with log-symmetric 95% CIs, so they are stored as
    # lemax / lec50. The covariate coefficients are on the raw scale.
    logit_ref <- -2.42
    label("Logit of the week-12 ACR50 probability at zero exposure for a reference bDMARD-IR patient at the centring age and BMI (unitless)")
    # Table S4 ACR50 'Intercept' = -2.42 (95% CI -2.73; -2.12)

    lemax <- log(2.41)
    label("Maximum upadacitinib effect on the logit at the reference hsCRP (unitless)")
    # Table S4 ACR50 'Emax' = 2.41 (95% CI 1.93; 3.00)

    lec50 <- log(6.79)
    label("Average concentration giving half the maximum logit effect (ng/mL)")
    # Table S4 ACR50 'EC50' = 6.79 (95% CI 2.95; 15.7)

    cov_crp_emax <- 0.15
    label("Power exponent of baseline hsCRP on Emax (unitless)")
    # Table S4 ACR50 'hsCRP on Emax' = 0.15 (95% CI 0.10; 0.21)

    cov_bmi_logit <- -0.04
    label("Logit shift per kg/m^2 of baseline BMI above the centring value (unitless)")
    # Table S4 ACR50 'BMI on Intercept' = -0.04 (95% CI -0.06; -0.02)

    cov_age_logit <- -0.02
    label("Logit shift per year of age above the centring value (unitless)")
    # Table S4 ACR50 'Age on Intercept' = -0.02 (95% CI -0.02; -0.01)

    cov_biologic_ir_logit <- 0.38
    label("Logit shift for the DMARD-IR versus the bDMARD-IR population (unitless)")
    # Table S4 ACR50 'Relative additive effect of Population on Intercept' = 0.38 (95% CI 0.15; 0.61); applied to (1 - BIOLOGIC_IR)

    # The source maximises a Bernoulli likelihood; this placeholder residual
    # only lets nlmixr2 accept the model for simulation.
    addSd_prob_acr50 <- fixed(0.001)
    label("Placeholder additive residual SD on prob_acr50; not from the source (unitless)")
  })

  model({
    # Published R code, LOG_REG_FINAL[['ACR50']]:
    #   ACR50 ~ exp(Emax)*((CRP/MED)^contcov_eff)*CAVG/(CAVG + exp(EC50))
    #           + BMI + AGE + POPN, with MED = 5.835, BMI - 29.60, AGE - 52.
    ref_crp <- 5.835 # mg/L
    ref_age <- 52 # years
    ref_bmi <- 29.60 # kg/m^2

    emax <- exp(lemax) * (CRP / ref_crp)^cov_crp_emax
    ec50 <- exp(lec50)
    logit_acr50 <- logit_ref +
      cov_bmi_logit * (BMI - ref_bmi) +
      cov_age_logit * (AGE - ref_age) +
      cov_biologic_ir_logit * (1 - BIOLOGIC_IR) +
      emax * CAV / (ec50 + CAV)
    prob_acr50 <- expit(logit_acr50)
    prob_acr50 ~ add(addSd_prob_acr50)
  })
}
