Usansky_2026_brensocatib_hyperkeratosis <- function() {
  description <- "Landmark logistic exposure-safety model for the probability of mild to moderate hyperkeratosis during 52 weeks of once-daily oral brensocatib (DPP1 inhibitor) or placebo in adult and adolescent patients with non-cystic fibrosis bronchiectasis in the phase III ASPEN study (Usansky 2026, final multivariable model of Table S3, n = 1189). The logit is linear in log10 of the steady-state daily AUC24, baseline blood eosinophil count and history of asthma; placebo patients enter with log10 AUC24 fixed at 2.25. No PK layer and no ODE: AUC24 is supplied as a covariate, derived from the companion population PK model Usansky_2026_brensocatib. Sister models: Usansky_2026_brensocatib_exac_rate (annualized pulmonary exacerbation rate) and Usansky_2026_brensocatib_ttfpex (time to first pulmonary exacerbation)."
  reference <- "Usansky H, Rubino CM, Li C, Au Yeung S, Hammel J, Teper A, Fernandez C, Wang L, Chalmers JD, Mange K. Exposure-Response Relationships of Brensocatib in Adults and Adolescent Patients with Non-Cystic Fibrosis Bronchiectasis. Clin Pharmacol Ther. 2026. doi:10.1002/cpt.70591. Coefficients from Supplementary Table S3."
  paper_specific_parameters <- c("log10auc_placebo")
  vignette <- "Usansky_2026_brensocatib_exposure_response"
  units <- list(
    time = "n/a (landmark model: one binary outcome per patient over the 52-week study)",
    dosing = "n/a (no dose events; exposure enters as the AUC_BRENSOCATIB_SS covariate)",
    concentration = "prob_hyperkeratosis (probability of at least one mild to moderate hyperkeratosis adverse event during the study, 0-1)"
  )

  covariateData <- list(
    AUC_BRENSOCATIB_SS = list(
      description = "Individual steady-state brensocatib AUC over the 24-hour once-daily dosing interval (AUC24). Supplied as data: this model has no PK layer.",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Post hoc steady-state AUC24 from the population PK model (Usansky 2026 Methods 'Brensocatib exposure measures'; modellib('Usansky_2026_brensocatib')). Supply 0 for placebo: the model then uses log10 AUC24 = 2.25, the value the authors assigned to placebo patients (half of the lowest AUC24 in brensocatib-treated patients; Table S3 footnote a). ASPEN E-R population geometric mean (CV%) 1370 (40.9%) ng*h/mL at 10 mg and 4130 (40.1%) ng*h/mL at 25 mg (Table 1); highest predicted value 13,883 ng*h/mL (Results).",
      source_name = "AUC24"
    ),
    EOS = list(
      description = "Baseline blood eosinophil count",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = "The fit used eosinophils in 10^9 cells/L, uncentred (Table S3 footnote b; Table 1 reports a mean of 0.215 /L in the placebo arm, and the categorical alternative cut at 300 cells/uL). The model divides EOS by 1000 to recover 10^9 cells/L, so supply cells/uL (215, not 0.215).",
      source_name = "Baseline eosinophils"
    ),
    DIS_ASTHMA = list(
      description = "History of asthma at baseline (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no history of asthma)",
      notes = "Table S3 row 'Asthma'. About 20% of the ASPEN E-R population (Table S1: 111 of 563 placebo and 126 of 626 brensocatib patients).",
      source_name = "Asthma"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1189L,
    n_studies = 1L,
    n_observations = "1189 binary outcomes (one per patient): 21 patients with mild to moderate hyperkeratosis (4 of 563 placebo, 5 of 303 on 10 mg, 12 of 323 on 25 mg; Table 3)",
    age_range = "adolescents 12 to < 18 years (n = 39) and adults; mean age 58.8 to 60.0 years by arm (Table 1)",
    weight_range = "not reported; mean BMI 24.9 to 25.3 kg/m^2 by arm (Table 1)",
    sex_female_pct = 64.7,
    race_ethnicity = "White 71.7%, Asian 11.4%, American Indian or Alaska Native 1.4%, Black or African American 0.7%, Native Hawaiian or other Pacific Islander 0.2%, other/multiple/unknown 14.6% (Table 1)",
    disease_state = "Non-cystic fibrosis bronchiectasis (ASPEN, NCT04594369)",
    dose_range = "Brensocatib 10 mg or 25 mg orally once daily, or placebo, for 52 weeks",
    regions = "Europe 37.1%, Japan 6.2%, North America 15.7%, rest of world 41.0% (Table 1)",
    notes = "ASPEN E-R population: 626 brensocatib patients with evaluable PK (303 on 10 mg, 323 on 25 mg) and all 563 placebo patients; 530 brensocatib patients without PK data were excluded (Results 'Analysis population'; Table S1). The hyperkeratosis model was fitted to ASPEN only because dermatological AE definitions differed in WILLOW (Methods). Periodontal disease and pneumonia showed no exposure relationship and have no model."
  )

  paper_specific_compartments <- c("prob_hyperkeratosis")

  ini({
    # Usansky 2026 Supplementary Table S3, final multivariable logistic
    # regression for mild to moderate hyperkeratosis. Covariates are not
    # centred: the intercept is the logit at log10 AUC24 = 0, eosinophils = 0
    # and no asthma history.
    logit_ref <- -7.85; label("Logit of the hyperkeratosis probability at log10 AUC24 = 0, zero eosinophils and no asthma history (unitless)") # Table S3 'Intercept' -7.85 (SE 1.45), odds 0.000390 (0.0000168-0.00532)
    cov_log10auc_logit <- 1.33; label("Log-odds of hyperkeratosis per unit increase in log10 steady-state AUC24 (unitless)") # Table S3 'log10 AUC24' 1.33 (SE 0.425), odds ratio 3.77 (1.72-9.31), P = 0.002
    cov_eos_logit <- -2.50; label("Log-odds of hyperkeratosis per 10^9 cells/L of baseline blood eosinophils (L/10^9 cells)") # Table S3 'Baseline eosinophils' -2.50 (SE 1.94), odds ratio 0.0824 (0.00107-1.86)
    cov_asthma_logit <- 0.742; label("Log-odds of hyperkeratosis with a history of asthma (unitless)") # Table S3 'Asthma' 0.742 (SE 0.473), odds ratio 2.10 (0.783-5.16)

    # log10 AUC24 assigned to placebo patients; a convention of the analysis,
    # not an estimate.
    log10auc_placebo <- fixed(2.25); label("log10 AUC24 assigned to placebo patients (log10 ng*h/mL)") # Table S3 footnote a; Methods 'Brensocatib exposure measures'

    # The source is a binary logistic regression; a Bernoulli likelihood has
    # no residual error and no random effects were estimated. This tiny fixed
    # additive residual only gives rxode2 an error model to attach to the
    # probability.
    addSd_prob_hyperkeratosis <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Placebo (AUC24 = 0) takes the assigned log10 value; every treated
    # patient in the fit had AUC24 above 10^2.25 ng*h/mL.
    log10auc <- log10auc_placebo
    if (AUC_BRENSOCATIB_SS > 0) {
      log10auc <- log10(AUC_BRENSOCATIB_SS)
    }

    logit_hyperkeratosis <- logit_ref +
      cov_log10auc_logit * log10auc +
      cov_eos_logit * EOS / 1000 +
      cov_asthma_logit * DIS_ASTHMA

    prob_hyperkeratosis <- expit(logit_hyperkeratosis)

    prob_hyperkeratosis ~ add(addSd_prob_hyperkeratosis)
  })
}
