Passey_2023_tisotumabVedotin_neuropathy_grade2_adc_cavg <- function() {
  description <- "Binomial logistic-regression exposure-safety model (base model, exposure as the only predictor) for the probability of a GRADE 2 OR HIGHER PERIPHERAL NEUROPATHY TEAE versus ADC CavgLast (CAV, ug/mL) in patients with locally advanced or metastatic solid tumors pooled from innovaTV 201, 202 and 204 (n = 272) treated with tisotumab vedotin 2 mg/kg every 3 weeks (Passey 2023). logit(p) = -1.848 + 0.231 * CAV; exposure-slope p = 0.383. The exposure slope is the printed base-model coefficient (Passey 2023 Table 1); the paper prints no intercept, so the intercept was recovered from the fitted curve of Figure S1Ec with the slope held at its printed value. There is no PK layer and no ODE: the exposure is supplied as a data column, in the source an individual prediction from the Gibiansky 2022 population PK model (Gibiansky_2022_tisotumab). One of 40 companion models in the Passey_2023_tisotumabVedotin_* family (endpoint x exposure metric)."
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
    dosing = "n/a (no dose events; exposure enters as the CAV data column)",
    concentration = "prob_peripheral_neuropathy_grade2 (probability of grade 2+ peripheral neuropathy, 0-1)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-predicted average serum concentration of the intact tisotumab vedotin antibody-drug conjugate (ADC) from the first dose to the end of the cycle in which the event (or censoring) occurred, CavgLast",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "CavgLast = AUC(0-Time)/Time, where Time runs from the first dose to the end of the cycle in which the event or censoring occurred, or over the whole treatment duration (last dose + 21 days) when no event occurred or for objective response (Passey 2023 Methods). The averaging window is therefore ENDPOINT-SPECIFIC and subject-specific: a CavgLast built for one endpoint is not the right input for another. Computed from the final Gibiansky 2022 population PK model with the actual dosing history (dose delays, reductions and interruptions). Units ug/mL. Enters LINEARLY and UNCENTRED. Plotted range about 1.05-4.62 ug/mL. For this endpoint the window ends at the end of the cycle in which the first grade 2+ peripheral neuropathy occurred (or at the end of treatment when none occurred).",
      source_name = "CavgLastADC"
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
    logit_ref <- -1.848; label("Logit of the probability of grade 2+ peripheral neuropathy at CAV = 0 ug/mL (unitless)") # digitised from Figure S1Ec (fitted curve, slope fixed at the printed value; not printed)
    cov_cav_logit <- 0.231; label("Log-odds of grade 2+ peripheral neuropathy per ug/mL increase in ADC CavgLast (1/(ug/mL))") # Passey 2023 Table 1, 'grade 2+ peripheral neuropathy' base model: coefficient 0.231 (SE 0.265, p = 0.383); full covariate model -0.174 (SE 0.300, p = 0.562) not packaged

    # The source is a Bernoulli-likelihood logistic regression with no
    # random effect and no residual error; the placeholder below exists only
    # because rxode2 needs an observation declaration.
    addSd_prob_peripheral_neuropathy_grade2 <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor, linear and uncentred in the exposure metric
    # (Passey 2023 supplementary code: glm(y ~ x, family = binomial)).
    logit_peripheral_neuropathy_grade2 <- logit_ref + cov_cav_logit * CAV
    prob_peripheral_neuropathy_grade2 <- expit(logit_peripheral_neuropathy_grade2)
    prob_peripheral_neuropathy_grade2 ~ add(addSd_prob_peripheral_neuropathy_grade2)
  })
}
