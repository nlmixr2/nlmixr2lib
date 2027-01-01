Passey_2023_tisotumabVedotin_orr_adc_auc <- function() {
  description <- "Binomial logistic-regression exposure-efficacy model (base model, exposure as the only predictor) for the probability of a CONFIRMED OBJECTIVE RESPONSE (complete or partial response, RECIST v1.1, by independent review committee) versus Cycle-1 tisotumab vedotin (ADC) AUC (AUC_TISOTUMAB_ADC, ug*day/mL) in patients with recurrent or metastatic cervical cancer from innovaTV 204 (n = 101) treated with tisotumab vedotin 2 mg/kg every 3 weeks (Passey 2023). logit(p) = -3.128 + 0.032 * AUC_TISOTUMAB_ADC; exposure-slope p = 0.048. The exposure slope is the printed base-model coefficient (Passey 2023 Table 2); the paper prints no intercept, so the intercept was recovered from the fitted curve of Figure 2a with the slope held at its printed value. There is no PK layer and no ODE: the exposure is supplied as a data column, in the source an individual prediction from the Gibiansky 2022 population PK model (Gibiansky_2022_tisotumab). One of 40 companion models in the Passey_2023_tisotumabVedotin_* family (endpoint x exposure metric)."
  reference <- paste(
    "Passey C, Voellinger J, Gibiansky L, Gunawan R, Nicacio L, Soumaoro I, Hanley WD, Winter H, Gupta M.",
    "Exposure-safety and exposure-efficacy analyses for tisotumab vedotin for patients with locally advanced",
    "or metastatic solid tumors. CPT Pharmacometrics Syst Pharmacol. 2023;12(9):1262-1273.",
    "doi:10.1002/psp4.13007. PMID 37496366; PMCID PMC10508544.",
    "Exposures from the population PK model of Gibiansky L et al. CPT Pharmacometrics Syst Pharmacol.",
    "2022;11(10):1358-1370, doi:10.1002/psp4.12850 (Gibiansky_2022_tisotumab)."
  )
  vignette <- "Passey_2023_tisotumabVedotin_exposure_response"
  units <- list(
    time = "n/a (static landmark exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_TISOTUMAB_ADC data column)",
    concentration = "prob_orr_central (probability of IRC-confirmed objective response, 0-1)"
  )

  covariateData <- list(
    AUC_TISOTUMAB_ADC = list(
      description = "Model-predicted Cycle-1 area under the serum concentration-time curve of the intact tisotumab vedotin antibody-drug conjugate (ADC), from the first dose to the second dose (day 0-21)",
      units = "ug*day/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Individual prediction from the final Gibiansky 2022 population PK model (modellib('Gibiansky_2022_tisotumab'), Passey 2023 reference 25) under the actual dosing history; single-dose (Cycle 1), not steady state. Enters LINEARLY and UNCENTRED, so the intercept is the logit at zero exposure, outside the observed range. Safety-population plotted range about 22-101 ug*day/mL; tertile bounds about 50.8 and 61.1; 10th-90th percentiles about 42.5-72.1 (Passey 2023 Figure S1A, digitised).",
      source_name = "ADCAUC1"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 101L,
    n_studies = 1L,
    age_range = "31-78 years (median 50)",
    weight_range = "33-110 kg (median 65)",
    sex_female_pct = 100,
    race_ethnicity = c(White = 95.0, Black = 1.0, Asian = 2.0, Other = 2.0),
    disease_state = "Recurrent or extrapelvic metastatic cervical cancer that progressed on or after platinum-based doublet chemotherapy (with bevacizumab if eligible); squamous histology 68.3 percent, prior bevacizumab 69.3 percent, prior radiation therapy 81.2 percent",
    dose_range = "Tisotumab vedotin 2 mg/kg IV every 3 weeks (at most 200 mg for patients >= 100 kg)",
    regions = "Outside the United States 85.1 percent, United States 14.9 percent",
    renal_function = "Normal 45.5 percent, mild impairment 39.6 percent, moderate impairment 14.9 percent",
    hepatic_function = "Normal 92.1 percent, mild impairment (NCI ODWG) 7.9 percent",
    notes = "Exposure-efficacy analysis set: the phase II single-arm innovaTV 204 trial (NCT03438396), data cut-off 6 February 2020 (Passey 2023 Tables S1-S3). 24 of 101 patients (23.8 percent) had an IRC-confirmed objective response. ECOG 0 58.4 percent, 1 41.6 percent; median albumin 42 g/L, LDH 173 U/L, sum of tumor diameters 52 mm."
  )

  ini({
    logit_ref <- -3.128; label("Logit of the probability of IRC-confirmed objective response at AUC_TISOTUMAB_ADC = 0 ug*day/mL (unitless)") # digitised from Figure 2a (fitted curve, slope fixed at the printed value; not printed)
    cov_auc_tisotumab_adc_logit <- 0.032; label("Log-odds of IRC-confirmed objective response per ug*day/mL increase in Cycle-1 tisotumab vedotin (ADC) AUC (1/(ug*day/mL))") # Passey 2023 Table 2, 'IRC-confirmed objective response' base model: coefficient 0.032 (SE 0.016, p = 0.048); full covariate model 0.043 (SE 0.024, p = 0.076) not packaged

    # The source is a Bernoulli-likelihood logistic regression with no
    # random effect and no residual error; the placeholder below exists only
    # because rxode2 needs an observation declaration.
    addSd_prob_orr_central <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor, linear and uncentred in the exposure metric
    # (Passey 2023 supplementary code: glm(y ~ x, family = binomial)).
    logit_orr_central <- logit_ref + cov_auc_tisotumab_adc_logit * AUC_TISOTUMAB_ADC
    prob_orr_central <- expit(logit_orr_central)
    prob_orr_central ~ add(addSd_prob_orr_central)
  })
}
