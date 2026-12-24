Muensterman_2022_upadacitinib_siga01_wk24 <- function() {
  description <- paste0(
    "Landmark logistic exposure-response model for the probability of a ",
    "static Investigator Global Assessment of psoriasis (sIGA) of 0 or 1 with ",
    "at least a 2-point improvement from baseline at week 24 (non-responder ",
    "imputation; patients with baseline sIGA >= 2) in adults with psoriatic ",
    "arthritis treated with placebo or upadacitinib 15 or 30 mg once daily in ",
    "SELECT-PsA 1 and SELECT-PsA 2. The logit is an intercept plus an Emax ",
    "function of the steady-state average upadacitinib plasma concentration ",
    "(CAV, from modellib('Muensterman_2022_upadacitinib'); 0 for placebo). ",
    "No covariate was retained. Fitted with the gnm package in R (Bernoulli ",
    "likelihood); no between-subject variability or residual error in the ",
    "source. One of seven exposure-response models in the ",
    "Muensterman_2022_upadacitinib_* family."
  )
  reference <- paste(
    "Muensterman E, Engelhardt B, Gopalakrishnan S, Anderson JK, Mohamed",
    "M-EF. Upadacitinib pharmacokinetics and exposure-response analyses of",
    "efficacy and safety in psoriatic arthritis patients - Analyses of",
    "phase III clinical trials. Clin Transl Sci. 2022;15(1):267-278.",
    "doi:10.1111/cts.13146.",
    "Coefficients are the 'sIGA0/1 Week 24' block of Table S4; the model",
    "form is the published R code (Supporting Information,",
    "LOG_REG_FINAL[['SIGA_STAT_24']]) and Supplementary Methods Equation 9.",
    sep = " "
  )
  vignette <- "Muensterman_2022_upadacitinib"
  units <- list(
    time = "n/a (static landmark logistic regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_siga01_2pt (probability of sIGA 0/1 with a 2-point improvement at week 24, 0-1; not a drug concentration)"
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
    disease_state = "Moderately to severely active psoriatic arthritis; the sIGA endpoint is evaluated in patients with baseline sIGA >= 2 (76.0% of the study population, Table S2).",
    dose_range = "Placebo (n = 635), upadacitinib 15 mg (n = 640) or 30 mg (n = 641) once daily, extended-release tablet.",
    regions = "North America 32.6%, Eastern Europe 35.2%, Western Europe and Oceania 11.0%, Latin America 11.2%, Asia 6.9%, other 3.0% (Table S2).",
    notes = "n_subjects is the whole exposure-response population; the number of patients with baseline sIGA >= 2 entering this fit is not reported. One binary record per patient, non-responder imputation."
  )

  ini({
    # Table S4 'sIGA0/1 Week 24' block. Emax and EC50 are fitted on the log
    # scale (the R code writes exp(Emax) and exp(EC50)) and printed
    # back-transformed with log-symmetric 95% CIs.
    logit_ref <- -2.08
    label("Logit of the week-24 sIGA 0/1 probability at zero exposure (unitless)")
    # Table S4 sIGA0/1 Week 24 'Intercept' = -2.08 (95% CI -2.36; -1.79)

    lemax <- log(2.57)
    label("Maximum upadacitinib effect on the logit (unitless)")
    # Table S4 sIGA0/1 Week 24 'Emax' = 2.57 (95% CI 2.03; 3.26)

    lec50 <- log(7.43)
    label("Average concentration giving half the maximum logit effect (ng/mL)")
    # Table S4 sIGA0/1 Week 24 'EC50' = 7.43 (95% CI 3.12; 17.7)

    # The source maximises a Bernoulli likelihood; this placeholder residual
    # only lets nlmixr2 accept the model for simulation.
    addSd_prob_siga01_2pt <- fixed(0.001)
    label("Placeholder additive residual SD on prob_siga01_2pt; not from the source (unitless)")
  })

  model({
    # Published R code, LOG_REG_FINAL[['SIGA_STAT_24']]:
    #   SIGA_STAT_24 ~ exp(Emax)*CAVG/(CAVG + exp(EC50))
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    logit_siga01_2pt <- logit_ref + emax * CAV / (ec50 + CAV)
    prob_siga01_2pt <- expit(logit_siga01_2pt)
    prob_siga01_2pt ~ add(addSd_prob_siga01_2pt)
  })
}
