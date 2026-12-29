Passey_2023_tisotumabVedotin_sae_related_adc_auc <- function() {
  description <- "Binomial logistic-regression exposure-safety model (base model, exposure as the only predictor) for the probability of a TREATMENT-RELATED SERIOUS ADVERSE EVENT (SAE) versus Cycle-1 tisotumab vedotin (ADC) AUC (AUC_TISOTUMAB_ADC, ug*day/mL) in patients with locally advanced or metastatic solid tumors pooled from innovaTV 201, 202 and 204 (n = 272) treated with tisotumab vedotin 2 mg/kg every 3 weeks (Passey 2023). logit(p) = -2.141 + 0.013 * AUC_TISOTUMAB_ADC; exposure-slope p = 0.287. The exposure slope is the printed base-model coefficient (Passey 2023 Table 1); the model is not plotted and no intercept is printed, so the intercept was back-solved by the maintainers from the logistic maximum-likelihood identity (the mean fitted probability equals the observed event fraction, 54 of 272) over an exposure distribution reconstructed from the digitised quantiles of the same exposure metric in Figure S1. There is no PK layer and no ODE: the exposure is supplied as a data column, in the source an individual prediction from the Gibiansky 2022 population PK model (Gibiansky_2022_tisotumab). One of 40 companion models in the Passey_2023_tisotumabVedotin_* family (endpoint x exposure metric)."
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
    concentration = "prob_sae_related (probability of treatment-related SAE, 0-1)"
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
    n_subjects = 272L,
    n_studies = 3L,
    age_range = "21-79 years (median 56)",
    weight_range = "33-142 kg (median 69)",
    sex_female_pct = 83.1,
    race_ethnicity = c(White = 93.4, Black = 1.1, Asian = 2.6, Other = 2.9),
    disease_state = "Locally advanced or metastatic solid tumors known to express tissue factor; cervical cancer 58.1 percent (all 101 innovaTV 204 patients plus 57 from innovaTV 201/202)",
    dose_range = "Tisotumab vedotin 2 mg/kg IV every 3 weeks (at most 200 mg for patients >= 100 kg)",
    regions = "Outside the United States 85.3 percent, United States 14.7 percent",
    renal_function = "Normal 52.9 percent, mild impairment 36.4 percent, moderate impairment 10.7 percent",
    hepatic_function = "Normal 88.6 percent, mild impairment (NCI ODWG) 11.4 percent",
    notes = "Exposure-safety analysis set (Passey 2023 Table S1-S3): innovaTV 201 expansion cohort (n = 167), innovaTV 202 expansion cohort (n = 4) and innovaTV 204 (n = 101, data cut-off 6 February 2020). ECOG 0 43.0 percent, 1 57.0 percent; median baseline albumin 41 g/L, LDH 186 U/L, sum of tumor diameters 56 mm. AEs graded by NCI CTCAE v4.03 (innovaTV 201/202) or v5.0 (innovaTV 204)."
  )

  ini({
    logit_ref <- -2.141; label("Logit of the probability of treatment-related SAE at AUC_TISOTUMAB_ADC = 0 ug*day/mL (unitless)") # back-solved by the maintainers (not a printed value): mean fitted probability = 54/272 over the Figure S1 exposure quantiles
    cov_auc_tisotumab_adc_logit <- 0.013; label("Log-odds of treatment-related SAE per ug*day/mL increase in Cycle-1 tisotumab vedotin (ADC) AUC (1/(ug*day/mL))") # Passey 2023 Table 1, 'treatment-related SAE' base model: coefficient 0.013 (SE 0.012, p = 0.287); full covariate model 0.005 (SE 0.015, p = 0.721) not packaged

    # The source is a Bernoulli-likelihood logistic regression with no
    # random effect and no residual error; the placeholder below exists only
    # because rxode2 needs an observation declaration.
    addSd_prob_sae_related <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor, linear and uncentred in the exposure metric
    # (Passey 2023 supplementary code: glm(y ~ x, family = binomial)).
    logit_sae_related <- logit_ref + cov_auc_tisotumab_adc_logit * AUC_TISOTUMAB_ADC
    prob_sae_related <- expit(logit_sae_related)
    prob_sae_related ~ add(addSd_prob_sae_related)
  })
}
