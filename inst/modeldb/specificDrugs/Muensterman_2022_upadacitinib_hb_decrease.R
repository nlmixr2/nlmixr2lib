Muensterman_2022_upadacitinib_hb_decrease <- function() {
  description <- paste0(
    "Landmark logistic exposure-safety model for the probability of a ",
    "hemoglobin decrease of more than 2 g/dL from baseline at week 24 (last ",
    "observation carried forward) in adults with psoriatic arthritis treated ",
    "with placebo or upadacitinib 15 or 30 mg once daily in SELECT-PsA 1 and ",
    "SELECT-PsA 2. The logit is an intercept plus an Emax function of the ",
    "steady-state average upadacitinib plasma concentration (CAV, from ",
    "modellib('Muensterman_2022_upadacitinib'); 0 for placebo), with ",
    "baseline hemoglobin on the intercept and age as a power function on ",
    "EC50. Bernoulli likelihood; no between-subject variability or residual ",
    "error in the source. One of seven exposure-response models in the ",
    "Muensterman_2022_upadacitinib_* family."
  )
  reference <- paste(
    "Muensterman E, Engelhardt B, Gopalakrishnan S, Anderson JK, Mohamed",
    "M-EF. Upadacitinib pharmacokinetics and exposure-response analyses of",
    "efficacy and safety in psoriatic arthritis patients - Analyses of",
    "phase III clinical trials. Clin Transl Sci. 2022;15(1):267-278.",
    "doi:10.1111/cts.13146.",
    "Coefficients are the '>2 g/dL Decrease from Baseline in Hemoglobin Up",
    "to Week 24' block of Table S5; the model form is Supplementary Methods",
    "Equation 9.",
    sep = " "
  )
  vignette <- "Muensterman_2022_upadacitinib"
  units <- list(
    time = "n/a (static landmark logistic regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_hb_decrease_2g (probability of a > 2 g/dL hemoglobin decrease from baseline at week 24, 0-1; not a drug concentration)"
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
        "Power-form effect on EC50, (AGE / 52)^-2.51: older patients reach ",
        "the drug effect at lower exposure. The functional form and centring ",
        "value are not printed for the safety models; both follow the ",
        "published efficacy R code, whose continuous-covariate Emax terms ",
        "are (COV / median)^effect and which centres age at 52 years (Table ",
        "S2 median)."
      ),
      source_name = "AGE"
    ),
    HGB = list(
      description = "Baseline hemoglobin concentration.",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Baseline only. Linear additive effect on the intercept, ",
        "+0.50 per g/dL above the centring value. The paper reports neither ",
        "the centring value nor the baseline hemoglobin distribution; 14 ",
        "g/dL is used as a rounded typical baseline for a 54% female adult ",
        "cohort. An uncentred term would put the placebo risk near 88%, ",
        "against the 1% of Table 3. Each 1 g/dL error in the reference moves ",
        "the logit by 0.50 (odds x 1.65), so predictions at a given absolute ",
        "hemoglobin carry that uncertainty; predictions for a cohort ",
        "described relative to its own median do not."
      ),
      source_name = "HBG"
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
    notes = "Laboratory endpoints analysed at week 24 with last observation carried forward; patients with no reportable value were excluded (Supplementary Methods). Baseline hemoglobin is not tabulated."
  )

  ini({
    # Table S5 '>2 g/dL Decrease from Baseline in Hemoglobin Up to Week 24'
    # block. Emax and EC50 are printed with log-symmetric 95% CIs (as in the
    # efficacy models, whose R code fits them as exp(theta)), so they are
    # stored on the log scale.
    logit_ref <- -4.97
    label("Logit of the probability of a hemoglobin decrease above the threshold at zero exposure at the centring baseline hemoglobin (unitless)")
    # Table S5 Hb decrease 'Intercept' = -4.97 (95% CI -5.71; -4.23)

    lemax <- log(6.84)
    label("Maximum upadacitinib effect on the logit (unitless)")
    # Table S5 Hb decrease 'Emax' = 6.84 (95% CI 2.48; 18.8)

    lec50 <- log(102)
    label("Average concentration giving half the maximum logit effect at the centring age (ng/mL)")
    # Table S5 Hb decrease 'EC50' = 102 (95% CI 19.2; 539)

    cov_age_ec50 <- -2.51
    label("Power exponent of age on EC50 (unitless)")
    # Table S5 Hb decrease 'Age on EC50' = -2.51 (95% CI -4.39; -0.63)

    cov_hgb_logit <- 0.50
    label("Logit shift per g/dL of baseline hemoglobin above the centring value (unitless)")
    # Table S5 Hb decrease 'Baseline HBG on Intercept' = 0.50 (printed 95% CI '0.28; -0.71', read as 0.28; 0.71 since the interval is symmetric about 0.50 only with a positive upper bound)

    # The source maximises a Bernoulli likelihood; this placeholder residual
    # only lets nlmixr2 accept the model for simulation.
    addSd_prob_hb_decrease_2g <- fixed(0.001)
    label("Placeholder additive residual SD on prob_hb_decrease_2g; not from the source (unitless)")
  })

  model({
    # Supplementary Methods Equation 9 with the covariates of Table S5.
    # Centring values assumed (see AGE and HGB in covariateData).
    ref_age <- 52 # years
    ref_hgb <- 14 # g/dL
    emax <- exp(lemax)
    ec50 <- exp(lec50) * (AGE / ref_age)^cov_age_ec50
    logit_hb_decrease_2g <- logit_ref +
      cov_hgb_logit * (HGB - ref_hgb) +
      emax * CAV / (ec50 + CAV)
    prob_hb_decrease_2g <- expit(logit_hb_decrease_2g)
    prob_hb_decrease_2g ~ add(addSd_prob_hb_decrease_2g)
  })
}
