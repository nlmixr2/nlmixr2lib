Hanafin_2025_belantamab_cr <- function() {
  description <- paste(
    "Logistic exposure-efficacy model for the probability of complete",
    "response or better (>= CR, IMWG) in adults with relapsed/refractory",
    "multiple myeloma receiving belantamab mafodotin with pomalidomide and",
    "dexamethasone (BPd) in the DREAMM-8 trial (Hanafin 2025, n = 150, 62",
    "with >= CR). Final stepwise multivariate model: logit(P) = -4.296 +",
    "log(3.4) / 2 * CAV + log(0.183) * PRIOR_ANTICD38, where CAV is the",
    "individual cycle 1 average belantamab mafodotin (ADC) concentration over",
    "the first 28-day dosing interval (ug/mL) and PRIOR_ANTICD38 flags any",
    "prior anti-CD38 antibody therapy. Odds ratios are printed per 2.0 ug/mL",
    "of Cavg28; the intercept is not printed and was back-solved from the",
    "Table 2 typical-patient predictions (23.5% at 1.9 mg/kg, 45.1% at 2.5",
    "mg/kg). There is no PK layer: exposure is supplied as data and was",
    "derived in the source from the population PK model packaged as",
    "Papathanasiou_2025_belantamab. One of six exposure-response models in",
    "the Hanafin_2025_belantamab_* family."
  )
  reference <- paste(
    "Hanafin P, Ho YL, Papathanasiou T, Fulci G, Sule N, Kremer BE,",
    "Ferron-Brady G. Belantamab Mafodotin with Pomalidomide and",
    "Dexamethasone in Relapsed/Refractory Multiple Myeloma: A Comprehensive",
    "Exposure-Response Analysis of the DREAMM-8 Study. Target Oncol.",
    "2025;20(5):833-845. doi:10.1007/s11523-025-01174-0. Odds ratios from",
    "Supplementary Table S1; odds-ratio deltas from the Supplementary",
    "Methods; intercept back-solved from Table 2. Individual exposures",
    "derive from the population PK model of Papathanasiou 2025",
    "(doi:10.1007/s40262-025-01508-1); see",
    "modellib('Papathanasiou_2025_belantamab').",
    sep = " "
  )
  vignette <- "Hanafin_2025_belantamab_exposure_response"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_cr (probability of complete response or better, 0-1)"
  )

  covariateData <- list(
    CAV = list(
      description = "Cycle 1 average belantamab mafodotin (antibody-drug conjugate) plasma concentration over the first 28-day dosing interval (Cavg28)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Intact ADC, cycle 1 only (first dose 2.5 mg/kg IV), from the",
        "individual post hoc parameters of the Papathanasiou 2025 population",
        "PK model (modellib('Papathanasiou_2025_belantamab')). Enters",
        "linearly and uncentred. Figure 2 quartiles, median (min, max): Q1",
        "5.17 (2.53, 5.91), Q2 6.35 (5.94, 6.71), Q3 7.34 (6.75, 8.16), Q4",
        "8.66 (8.18, 11.70) ug/mL. Table 2 typical values 6.70 ug/mL at 2.5",
        "mg/kg and 5.09 ug/mL at 1.9 mg/kg (linear proportion)."
      ),
      source_name = "Belantamab mafodotin Cavg28"
    ),
    PRIOR_ANTICD38 = list(
      description = "Any prior anti-CD38 monoclonal antibody therapy (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Hanafin 2025 Table 1 and Supplementary Table S1 'Prior anti-CD38 treatment'; 36 of 150 patients (24.0%). Any prior line, not only the last prior regimen (contrast LAST_PRIOR_ANTICD38). The Table 2 typical patient is taken as anti-CD38-naive (see the vignette Assumptions and deviations).",
      source_name = "Prior anti-CD38 treatment"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 150L,
    n_studies = 1L,
    n_events = 62L,
    event_pct = 41.3,
    age_range = "40-82 years (median 66)",
    weight_range = "46.0-123 kg (median 76.8)",
    sex_female_pct = 34.7,
    disease_state = "Relapsed/refractory multiple myeloma, lenalidomide-exposed, after at least one prior line of therapy (53.3% one prior line); 13.3% with extramedullary disease; 24.0% with prior anti-CD38 therapy",
    dose_range = "Belantamab mafodotin 2.5 mg/kg IV on day 1 of cycle 1, then 1.9 mg/kg every 4 weeks, with pomalidomide 4 mg orally on days 1-21 and dexamethasone 40 mg weekly of each 28-day cycle",
    notes = "All BPd-treated patients of the phase 3 DREAMM-8 trial (NCT04484623; data cutoff 29 January 2024) with a measurable PK sample and measurable disease at baseline (Table 1). Nonevaluable patients counted as nonresponders."
  )

  ini({
    # Hanafin 2025 Supplementary Table S1, Probability of >= CR, final
    # model. Odds ratios are printed for the Supplementary Methods delta of
    # 2.0 ug/mL Cavg28, so the per-ug/mL log-odds slope is log(OR) / 2.
    # The intercept is not printed. Table 2 prints the typical-patient
    # prediction at two exposures (Cavg 5.09 ug/mL -> 23.5%, 6.70 ug/mL ->
    # 45.1%); with the printed slope, logit(0.235) - slope * 5.09 = -4.2948
    # and logit(0.451) - slope * 6.70 = -4.2963. Their mean, -4.2955, is
    # rounded to -4.296 and reproduces both Table 2 rows to 0.0002.
    logit_ref <- -4.296; label("Logit of the >= CR probability at zero cycle 1 Cavg28 in an anti-CD38-naive patient (unitless)") # back-solved from Table 2 '>= CR' 23.5% (1.9 mg/kg) and 45.1% (2.5 mg/kg) with the Table S1 slope; not printed
    cov_cav_logit <- log(3.4) / 2; label("Log-odds of >= CR per 1 ug/mL increase in cycle 1 Cavg28 (1/(ug/mL))") # Table S1 'Belantamab mafodotin Cavg28' OR 3.4 (1.98-6.24) per 2.0 ug/mL (Supplementary Methods delta)
    cov_prior_anticd38_logit <- log(0.183); label("Log-odds shift of >= CR for prior anti-CD38 antibody therapy (unitless)") # Table S1 'Prior anti-CD38 treatment' OR 0.183 (0.0606-0.476)

    # Bernoulli likelihood in the source; the fixed additive residual is a
    # placeholder so rxode2 has an error model, not a published quantity.
    addSd_prob_cr <- fixed(0.001); label("Placeholder additive residual SD on the response probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_cr <- logit_ref + cov_cav_logit * CAV + cov_prior_anticd38_logit * PRIOR_ANTICD38
    prob_cr <- expit(logit_cr)
    prob_cr ~ add(addSd_prob_cr)
  })
}
