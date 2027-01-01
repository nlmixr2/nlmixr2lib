Zuo_2024_enfortumab_dose_adjustment_adc <- function() {
  description <- "Binomial logistic exposure-safety model for the probability of a treatment-emergent adverse event leading to dose adjustment (dose reduction, dose interruption or early discontinuation) in adults with locally advanced or metastatic urothelial carcinoma and other solid tumours treated with enfortumab vedotin 0.50-1.25 mg/kg (Zuo 2024, n = 748 pooled from five studies). The logit is linear and uncentred in CAV, the individual average ADC plasma concentration (ug/mL) from the start of treatment to the first occurrence of the event, or over the duration of exposure for a patient without the event, predicted from the companion population PK model Zuo_2024_enfortumab. No other covariate was evaluated. The slope is the printed odds ratio of Table 3; the intercept is not printed and was recovered by digitising the fitted curve of Supplementary Figure S3B with the slope held fixed. The exposure relationship is statistically significant. Its sibling fit on the other analyte is Zuo_2024_enfortumab_dose_adjustment_mmae."
  reference <- paste(
    "Zuo P, Bonate P, Garg A, Matsangou M, Tang M. Population",
    "Pharmacokinetic Modeling and Exposure-Response Analysis for the",
    "Antibody-Drug Conjugate Enfortumab Vedotin in Locally Advanced or",
    "Metastatic Urothelial Carcinoma. Clin Pharmacol Ther.",
    "2024;116(5):1278-1288. doi:10.1002/cpt.3383. PMID 39039635.",
    "Slope from Table 3; intercept digitised from Supplementary Figure S3B",
    "(left panel); no intercept is printed."
  )
  vignette <- "Zuo_2024_enfortumab"

  units <- list(
    time = "n/a (static landmark exposure-safety model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_dose_adjustment (probability of the event, 0-1)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average plasma concentration of enfortumab vedotin (conjugated antibody-drug conjugate, ADC) from the start of treatment to the first occurrence of the treatment-emergent adverse event leading to dose adjustment (dose reduction, dose interruption or early discontinuation), or over the duration of exposure for a patient without the event. Supplied as data: this model has no PK layer.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Zuo 2024 Methods (Exposure-response analysis): Cavg = AUC averaged over the period from the start of treatment to the time of the first occurrence of the AE, from individual empirical-Bayes parameters of the final population PK model and each patient's actual doses (Supplemental Methods). Reproduce the column from Cc of modellib('Zuo_2024_enfortumab'). Observed distribution for this endpoint (Table S5): mean 4.3 (CV 43%), median 4.0 (range 0.7-18.0) ug/mL. Enters LINEARLY and UNCENTRED.",
      source_name = "Cavg of enfortumab vedotin"
    )
  )

  paper_specific_parameters <- c("dose_adjustment_intercept")

  population <- list(
    species = "human",
    n_subjects = 748L,
    n_studies = 5L,
    age_range = "24-90 years (median 68)",
    weight_range = "37-158 kg (median 75)",
    sex_female_pct = 27,
    disease_state = "Locally advanced or metastatic urothelial carcinoma (93%) and other Nectin-4-expressing solid tumours (7%)",
    dose_range = "Enfortumab vedotin 0.50-1.25 mg/kg IV on days 1, 8 and 15 of a 28-day cycle or every 3 weeks; 91% received 1.25 mg/kg",
    notes = "Pooled AGS-22M6E-11-1, EV-101, EV-102, EV-201 (cohorts 1 and 2) and EV-301 (enfortumab vedotin arm), all dose levels. TEAE leading to dose adjustment in 554 of 748 patients (74%; Table S6). Events by quartile of Cavg (Figure S3B): 87/187, 136/187, 151/187, 180/187."
  )

  ini({
    # Zuo 2024 Table 3 prints only the odds ratio per unit Cavg; no
    # intercept is printed. It was recovered by digitising the fitted
    # (red) curve of Supplementary Figure S3B with the slope held at
    # the value below. A free two-parameter fit to the same digitised
    # curve returns an odds ratio of 2.560.
    dose_adjustment_intercept <- -2.547; label("Logit of the probability of TEAE leading to dose adjustment at Cavg = 0 (unitless)") # digitised from Figure S3B with the slope fixed; no printed value
    cov_cav_dose_adjustment <- log(2.57); label("Log-odds of TEAE leading to dose adjustment per 1 ug/mL increase in ADC Cavg (1/(ug/mL))") # Table 3: TEAE leading to dose adjustment, enfortumab vedotin Cavg, OR 2.57 (95% CI 2.14-3.12), P < 0.0001

    addSd_prob_dose_adjustment <- fixed(0.001); label("Placeholder additive residual SD on prob_dose_adjustment; the source likelihood is binomial (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_dose_adjustment <- dose_adjustment_intercept + cov_cav_dose_adjustment * CAV
    prob_dose_adjustment <- expit(logit_dose_adjustment)

    prob_dose_adjustment ~ add(addSd_prob_dose_adjustment)
  })
}
