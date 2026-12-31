Muensterman_2022_upadacitinib_hb_decrease_lln <- function() {
  description <- paste0(
    "Landmark logistic exposure-safety model for the probability of a ",
    "hemoglobin decrease of more than 2 g/dL from baseline to a value below ",
    "the lower limit of normal (11.5 g/dL women, 12.5 g/dL men) at week 24 ",
    "(last observation carried forward) in adults with psoriatic arthritis ",
    "treated with placebo or upadacitinib 15 or 30 mg once daily in ",
    "SELECT-PsA 1 and SELECT-PsA 2. The logit is an intercept plus an Emax ",
    "function of the steady-state average upadacitinib plasma concentration ",
    "(CAV, from modellib('Muensterman_2022_upadacitinib'); 0 for placebo), ",
    "with age as a power function on EC50. Bernoulli likelihood; no ",
    "between-subject variability or residual error in the source. One of ",
    "seven exposure-response models in the Muensterman_2022_upadacitinib_* ",
    "family."
  )
  reference <- paste(
    "Muensterman E, Engelhardt B, Gopalakrishnan S, Anderson JK, Mohamed",
    "M-EF. Upadacitinib pharmacokinetics and exposure-response analyses of",
    "efficacy and safety in psoriatic arthritis patients - Analyses of",
    "phase III clinical trials. Clin Transl Sci. 2022;15(1):267-278.",
    "doi:10.1111/cts.13146.",
    "Coefficients are the '>2 g/dL Decrease from Baseline in Hemoglobin and",
    "< normal Hemoglobin levels Up to Week 24' block of Table S5; the model",
    "form is Supplementary Methods Equation 9.",
    sep = " "
  )
  vignette <- "Muensterman_2022_upadacitinib"
  units <- list(
    time = "n/a (static landmark logistic regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_hb_decrease_2g_lln (probability of a > 2 g/dL hemoglobin decrease to below the lower limit of normal at week 24, 0-1; not a drug concentration)"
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
    AGE = list(
      description = "Baseline age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Power-form effect on EC50, (AGE / 52)^-2.82. The functional form and ",
        "centring value are not printed for the safety models; both follow ",
        "the published efficacy R code, whose continuous-covariate Emax ",
        "terms are (COV / median)^effect and which centres age at 52 years ",
        "(Table S2 median)."
      ),
      source_name = "AGE"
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
    notes = "Laboratory endpoints analysed at week 24 with last observation carried forward; patients with no reportable value were excluded (Supplementary Methods)."
  )

  ini({
    # Table S5 '>2 g/dL Decrease from Baseline in Hemoglobin and < normal
    # Hemoglobin levels Up to Week 24' block. Emax and EC50 are printed with
    # log-symmetric 95% CIs and are stored on the log scale.
    logit_ref <- -5.79
    label("Logit of the probability of a hemoglobin decrease to below normal at zero exposure (unitless)")
    # Table S5 Hb decrease below normal 'Intercept' = -5.79 (95% CI -6.94; -4.65)

    lemax <- log(6.95)
    label("Maximum upadacitinib effect on the logit (unitless)")
    # Table S5 Hb decrease below normal 'Emax' = 6.95 (95% CI 2.92; 16.6)

    lec50 <- log(86.5)
    label("Average concentration giving half the maximum logit effect at the centring age (ng/mL)")
    # Table S5 Hb decrease below normal 'EC50' = 86.5 (95% CI 16.2; 463)

    cov_age_ec50 <- -2.82
    label("Power exponent of age on EC50 (unitless)")
    # Table S5 Hb decrease below normal 'Age on EC50' = -2.82 (95% CI -5.16; -0.48)

    # The source maximises a Bernoulli likelihood; this placeholder residual
    # only lets nlmixr2 accept the model for simulation.
    addSd_prob_hb_decrease_2g_lln <- fixed(0.001)
    label("Placeholder additive residual SD on prob_hb_decrease_2g_lln; not from the source (unitless)")
  })

  model({
    # Supplementary Methods Equation 9 with age on EC50 (Table S5).
    # Centring age assumed (see AGE in covariateData).
    ref_age <- 52 # years
    emax <- exp(lemax)
    ec50 <- exp(lec50) * (AGE / ref_age)^cov_age_ec50
    logit_hb_decrease_2g_lln <- logit_ref + emax * CAV / (ec50 + CAV)
    prob_hb_decrease_2g_lln <- expit(logit_hb_decrease_2g_lln)
    prob_hb_decrease_2g_lln ~ add(addSd_prob_hb_decrease_2g_lln)
  })
}
