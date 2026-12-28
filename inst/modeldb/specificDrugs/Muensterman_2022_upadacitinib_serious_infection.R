Muensterman_2022_upadacitinib_serious_infection <- function() {
  description <- paste0(
    "Landmark logistic exposure-safety model for the probability of at ",
    "least one serious infection through week 24 in adults with psoriatic ",
    "arthritis treated with placebo or upadacitinib 15 or 30 mg once daily ",
    "in SELECT-PsA 1 and SELECT-PsA 2. The logit is linear in the ",
    "steady-state average upadacitinib plasma concentration (CAV, from ",
    "modellib('Muensterman_2022_upadacitinib'); 0 for placebo), with ",
    "baseline age on the intercept. Bernoulli likelihood; no between-subject ",
    "variability or residual error in the source. One of seven ",
    "exposure-response models in the Muensterman_2022_upadacitinib_* family."
  )
  reference <- paste(
    "Muensterman E, Engelhardt B, Gopalakrishnan S, Anderson JK, Mohamed",
    "M-EF. Upadacitinib pharmacokinetics and exposure-response analyses of",
    "efficacy and safety in psoriatic arthritis patients - Analyses of",
    "phase III clinical trials. Clin Transl Sci. 2022;15(1):267-278.",
    "doi:10.1111/cts.13146.",
    "Coefficients are the 'Serious Infections Up to Week 24' block of",
    "Table S5; the model form is Supplementary Methods Equation 8.",
    sep = " "
  )
  vignette <- "Muensterman_2022_upadacitinib"
  units <- list(
    time = "n/a (static landmark logistic regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_serious_infection (probability of a serious infection through week 24, 0-1; not a drug concentration)"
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
        "Linear additive effect on the intercept. The centring value is not ",
        "printed for the safety models; 52 years is used, the median age of ",
        "the exposure-response population (Table S2) and the value the ",
        "published efficacy R code subtracts ('AGE = AGE - 52'). An ",
        "uncentred age would put the placebo risk near 17%, against the ",
        "1% of Table 3."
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
    notes = "Observed serious-infection rates through week 24 were 0.9%, 1.2% and 2.6% (SELECT-PsA 1) and 0.5%, 0.5% and 2.8% (SELECT-PsA 2) for placebo, 15 mg and 30 mg (Results)."
  )

  ini({
    # Table S5 'Serious Infections Up to Week 24' block; all coefficients on
    # the logit scale.
    logit_ref <- -5.19
    label("Logit of the probability of a serious infection through week 24 at zero exposure at the centring age (unitless)")
    # Table S5 Serious Infections 'Intercept' = -5.19 (95% CI -5.90; -4.49)

    cov_cav_logit <- 0.04
    label("Logit shift per ng/mL of upadacitinib average concentration (unitless)")
    # Table S5 Serious Infections 'Slope' = 0.04 (95% CI 0.01; 0.06)

    cov_age_logit <- 0.07
    label("Logit shift per year of age above the centring value (unitless)")
    # Table S5 Serious Infections 'Age on Intercept' = 0.07 (95% CI 0.03; 0.10)

    # The source maximises a Bernoulli likelihood; this placeholder residual
    # only lets nlmixr2 accept the model for simulation.
    addSd_prob_serious_infection <- fixed(0.001)
    label("Placeholder additive residual SD on prob_serious_infection; not from the source (unitless)")
  })

  model({
    # Supplementary Methods Equation 8: f(C) = Intercept + Slope * C, with
    # the age term added to the intercept. Centring age assumed (see AGE).
    ref_age <- 52 # years
    logit_serious_infection <- logit_ref +
      cov_age_logit * (AGE - ref_age) +
      cov_cav_logit * CAV
    prob_serious_infection <- expit(logit_serious_infection)
    prob_serious_infection ~ add(addSd_prob_serious_infection)
  })
}
