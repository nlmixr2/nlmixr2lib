Muensterman_2022_upadacitinib_acr70 <- function() {
  description <- paste0(
    "Landmark logistic exposure-response model for the probability of an ",
    "ACR70 response at week 12 (non-responder imputation) in adults with ",
    "psoriatic arthritis treated with placebo or upadacitinib 15 or 30 mg ",
    "once daily in SELECT-PsA 1 and SELECT-PsA 2. The logit is an intercept ",
    "plus an Emax function of the steady-state average upadacitinib plasma ",
    "concentration (CAV, from modellib('Muensterman_2022_upadacitinib'); 0 ",
    "for placebo). Baseline hsCRP scales Emax as a power function; age, ",
    "sex and DMARD-IR versus bDMARD-IR population shift the intercept. Fitted ",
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
    "Coefficients are the 'ACR70' block of Table S4; the model form and the",
    "covariate centring values are the published R code (Supporting",
    "Information, LOG_REG_FINAL[['ACR70']]) and Supplementary Methods",
    "Equation 9.",
    sep = " "
  )
  vignette <- "Muensterman_2022_upadacitinib"
  units <- list(
    time = "n/a (static landmark logistic regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_acr70 (probability of an ACR70 response at week 12, 0-1; not a drug concentration)"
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
        "Baseline only. Power-form effect on Emax, (CRP / 5.835)^0.10; the ",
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
    SEXF = list(
      description = "Biological sex (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female). The source term SEX adds +0.63 to the logit for males, so the model applies it to (1 - SEXF) and the intercept is the female value.",
      notes = "Table S4 ACR70 'Relative additive effect of Male on Intercept'; males respond more often than females in Figure 3. 46.1% of the exposure-response population was male (Table S2).",
      source_name = "SEX (1 = male; SEXF = 1 - SEX)"
    ),
    BIOLOGIC_IR = list(
      description = "Biologic DMARD inadequate responder indicator (1 = bDMARD-IR, SELECT-PsA 2 population; 0 = non-biologic DMARD-IR, SELECT-PsA 1 population).",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (bDMARD-IR). The source term 'POPN' adds +0.53 to the logit for the DMARD-IR population, so the model applies it to (1 - BIOLOGIC_IR) and the intercept is the bDMARD-IR value.",
      notes = paste0(
        "Table S4 ACR50 labels the same POPN term 'Relative additive effect ",
        "of Population on Intercept'; this ACR70 block names the term ",
        "'Relative additive effect of DMARD-IR on Intercept'. The DMARD-IR population is the ",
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
    # Table S4 'ACR70' block. Emax and EC50 are fitted on the log scale (the
    # R code writes exp(Emax) and exp(EC50)) and Table S4 prints them
    # back-transformed with log-symmetric 95% CIs, so they are stored as
    # lemax / lec50. The covariate coefficients are on the raw scale.
    logit_ref <- -4.83
    label("Logit of the week-12 ACR70 probability at zero exposure for a reference female bDMARD-IR patient at the centring age (unitless)")
    # Table S4 ACR70 'Intercept' = -4.83 (95% CI -5.51; -4.15)

    lemax <- log(3.53)
    label("Maximum upadacitinib effect on the logit at the reference hsCRP (unitless)")
    # Table S4 ACR70 'Emax' = 3.53 (95% CI 2.77; 4.49)

    lec50 <- log(8.50)
    label("Average concentration giving half the maximum logit effect (ng/mL)")
    # Table S4 ACR70 'EC50' = 8.50 (95% CI 3.95; 18.3)

    cov_crp_emax <- 0.10
    label("Power exponent of baseline hsCRP on Emax (unitless)")
    # Table S4 ACR70 'hsCRP on Emax' = 0.10 (95% CI 0.05; 0.15)

    cov_sexf_logit <- 0.63
    label("Logit shift for males versus females (unitless)")
    # Table S4 ACR70 'Relative additive effect of Male on Intercept' = 0.63 (95% CI 0.34; 0.92); applied to (1 - SEXF)

    cov_age_logit <- -0.02
    label("Logit shift per year of age above the centring value (unitless)")
    # Table S4 ACR70 'Age on Intercept' = -0.02 (95% CI -0.03; -0.01)

    cov_biologic_ir_logit <- 0.53
    label("Logit shift for the DMARD-IR versus the bDMARD-IR population (unitless)")
    # Table S4 ACR70 'Relative additive effect of DMARD-IR on Intercept' = 0.53 (95% CI 0.19; 0.86); applied to (1 - BIOLOGIC_IR)

    # The source maximises a Bernoulli likelihood; this placeholder residual
    # only lets nlmixr2 accept the model for simulation.
    addSd_prob_acr70 <- fixed(0.001)
    label("Placeholder additive residual SD on prob_acr70; not from the source (unitless)")
  })

  model({
    # Published R code, LOG_REG_FINAL[['ACR70']]:
    #   ACR70 ~ exp(Emax)*((CRP/MED)^contcov_eff)*CAVG/(CAVG + exp(EC50))
    #           + SEX + AGE + POPN, with MED = 5.835 and AGE - 52.
    ref_crp <- 5.835 # mg/L
    ref_age <- 52 # years

    emax <- exp(lemax) * (CRP / ref_crp)^cov_crp_emax
    ec50 <- exp(lec50)
    logit_acr70 <- logit_ref +
      cov_sexf_logit * (1 - SEXF) +
      cov_age_logit * (AGE - ref_age) +
      cov_biologic_ir_logit * (1 - BIOLOGIC_IR) +
      emax * CAV / (ec50 + CAV)
    prob_acr70 <- expit(logit_acr70)
    prob_acr70 ~ add(addSd_prob_acr70)
  })
}
