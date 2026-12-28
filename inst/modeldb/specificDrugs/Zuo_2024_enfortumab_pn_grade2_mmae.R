Zuo_2024_enfortumab_pn_grade2_mmae <- function() {
  description <- "Binomial logistic exposure-safety model for the probability of a grade >= 2 peripheral neuropathy in adults with locally advanced or metastatic urothelial carcinoma and other solid tumours treated with enfortumab vedotin 0.50-1.25 mg/kg (Zuo 2024, n = 748 pooled from five studies). The logit is linear and uncentred in CAV, the individual average free MMAE plasma concentration (ng/mL) from the start of treatment to the first occurrence of the event, or over the duration of exposure for a patient without the event, predicted from the companion population PK model Zuo_2024_enfortumab. No other covariate was evaluated. The slope is the printed odds ratio of Table 3; the intercept is not printed and was recovered by digitising the fitted curve of Supplementary Figure S3D with the slope held fixed. The exposure relationship is statistically significant. Its sibling fit on the other analyte is Zuo_2024_enfortumab_pn_grade2_adc."
  reference <- paste(
    "Zuo P, Bonate P, Garg A, Matsangou M, Tang M. Population",
    "Pharmacokinetic Modeling and Exposure-Response Analysis for the",
    "Antibody-Drug Conjugate Enfortumab Vedotin in Locally Advanced or",
    "Metastatic Urothelial Carcinoma. Clin Pharmacol Ther.",
    "2024;116(5):1278-1288. doi:10.1002/cpt.3383. PMID 39039635.",
    "Slope from Table 3; intercept digitised from Supplementary Figure S3D",
    "(right panel); no intercept is printed."
  )
  vignette <- "Zuo_2024_enfortumab"

  units <- list(
    time = "n/a (static landmark exposure-safety model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_peripheral_neuropathy_grade2 (probability of the event, 0-1)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average plasma concentration of unconjugated (free) monomethyl auristatin E (MMAE) from the start of treatment to the first occurrence of the grade >= 2 peripheral neuropathy, or over the duration of exposure for a patient without the event. Supplied as data: this model has no PK layer.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Zuo 2024 Methods (Exposure-response analysis): Cavg = AUC averaged over the period from the start of treatment to the time of the first occurrence of the AE, from individual empirical-Bayes parameters of the final population PK model and each patient's actual doses (Supplemental Methods). Reproduce the column from Cc_mmae of modellib('Zuo_2024_enfortumab'). Observed distribution for this endpoint (Table S5): mean 2.5 (CV 61%), median 2.2 (range 0.3-12.0) ng/mL. Enters LINEARLY and UNCENTRED.",
      source_name = "Cavg of free MMAE"
    )
  )

  paper_specific_parameters <- c("pn_grade2_intercept")

  population <- list(
    species = "human",
    n_subjects = 748L,
    n_studies = 5L,
    age_range = "24-90 years (median 68)",
    weight_range = "37-158 kg (median 75)",
    sex_female_pct = 27,
    disease_state = "Locally advanced or metastatic urothelial carcinoma (93%) and other Nectin-4-expressing solid tumours (7%)",
    dose_range = "Enfortumab vedotin 0.50-1.25 mg/kg IV on days 1, 8 and 15 of a 28-day cycle or every 3 weeks; 91% received 1.25 mg/kg",
    notes = "Pooled AGS-22M6E-11-1, EV-101, EV-102, EV-201 (cohorts 1 and 2) and EV-301 (enfortumab vedotin arm), all dose levels. Grade >= 2 peripheral neuropathy in 238 of 748 patients (32%; Table S6). Events by quartile of Cavg (Figure S3D): 61/188, 54/186, 60/187, 53/187."
  )

  ini({
    # Zuo 2024 Table 3 prints only the odds ratio per unit Cavg; no
    # intercept is printed. It was recovered by digitising the fitted
    # (red) curve of Supplementary Figure S3D with the slope held at
    # the value below. A free two-parameter fit to the same digitised
    # curve returns an odds ratio of 0.897.
    pn_grade2_intercept <- -0.400; label("Logit of the probability of Grade >= 2 peripheral neuropathy at Cavg = 0 (unitless)") # digitised from Figure S3D with the slope fixed; no printed value
    cov_cav_pn_grade2 <- log(0.89); label("Log-odds of Grade >= 2 peripheral neuropathy per 1 ng/mL increase in free MMAE Cavg (1/(ng/mL))") # Table 3: Grade >= 2 peripheral neuropathy, free MMAE Cavg, OR 0.89 (95% CI 0.80-0.99), P 0.030

    addSd_prob_peripheral_neuropathy_grade2 <- fixed(0.001); label("Placeholder additive residual SD on prob_peripheral_neuropathy_grade2; the source likelihood is binomial (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_pn_grade2 <- pn_grade2_intercept + cov_cav_pn_grade2 * CAV
    prob_peripheral_neuropathy_grade2 <- expit(logit_pn_grade2)

    prob_peripheral_neuropathy_grade2 ~ add(addSd_prob_peripheral_neuropathy_grade2)
  })
}
