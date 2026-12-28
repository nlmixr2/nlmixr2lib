Passey_2023_tisotumabVedotin_orr_adc_cavg <- function() {
  description <- "Binomial logistic-regression exposure-efficacy model (base model, exposure as the only predictor) for the probability of a CONFIRMED OBJECTIVE RESPONSE (complete or partial response, RECIST v1.1, by independent review committee) versus ADC CavgLast (CAV, ug/mL) in patients with recurrent or metastatic cervical cancer from innovaTV 204 (n = 101) treated with tisotumab vedotin 2 mg/kg every 3 weeks (Passey 2023). logit(p) = -1.349 + 0.068 * CAV; exposure-slope p = 0.861. The exposure slope is the printed base-model coefficient (Passey 2023 Table 2); the paper prints no intercept, so the intercept was recovered from the fitted curve of Figure 2c with the slope held at its printed value. There is no PK layer and no ODE: the exposure is supplied as a data column, in the source an individual prediction from the Gibiansky 2022 population PK model (Gibiansky_2022_tisotumab). One of 40 companion models in the Passey_2023_tisotumabVedotin_* family (endpoint x exposure metric)."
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
    concentration = "prob_orr_central (probability of IRC-confirmed objective response, 0-1)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-predicted average serum concentration of the intact tisotumab vedotin antibody-drug conjugate (ADC) from the first dose to the end of the cycle in which the event (or censoring) occurred, CavgLast",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "CavgLast = AUC(0-Time)/Time, where Time runs from the first dose to the end of the cycle in which the event or censoring occurred, or over the whole treatment duration (last dose + 21 days) when no event occurred or for objective response (Passey 2023 Methods). The averaging window is therefore ENDPOINT-SPECIFIC and subject-specific: a CavgLast built for one endpoint is not the right input for another. Computed from the final Gibiansky 2022 population PK model with the actual dosing history (dose delays, reductions and interruptions). Units ug/mL. Enters LINEARLY and UNCENTRED. Plotted range about 1.05-4.62 ug/mL. For objective response the window is the whole treatment duration (first dose to last dose + 21 days).",
      source_name = "CavgLastADC"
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
    logit_ref <- -1.349; label("Logit of the probability of IRC-confirmed objective response at CAV = 0 ug/mL (unitless)") # digitised from Figure 2c (fitted curve, slope fixed at the printed value; not printed)
    cov_cav_logit <- 0.068; label("Log-odds of IRC-confirmed objective response per ug/mL increase in ADC CavgLast (1/(ug/mL))") # Passey 2023 Table 2, 'IRC-confirmed objective response' base model: coefficient 0.068 (SE 0.389, p = 0.861); full covariate model 0.262 (SE 0.498, p = 0.598) not packaged

    # The source is a Bernoulli-likelihood logistic regression with no
    # random effect and no residual error; the placeholder below exists only
    # because rxode2 needs an observation declaration.
    addSd_prob_orr_central <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor, linear and uncentred in the exposure metric
    # (Passey 2023 supplementary code: glm(y ~ x, family = binomial)).
    logit_orr_central <- logit_ref + cov_cav_logit * CAV
    prob_orr_central <- expit(logit_orr_central)
    prob_orr_central ~ add(addSd_prob_orr_central)
  })
}
