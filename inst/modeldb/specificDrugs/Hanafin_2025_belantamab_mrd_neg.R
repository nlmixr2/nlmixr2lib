Hanafin_2025_belantamab_mrd_neg <- function() {
  description <- paste(
    "Logistic exposure-efficacy model for the probability of minimal",
    "residual disease (MRD) negativity in patients with complete response",
    "or better (stringent CR or CR) in adults with relapsed/refractory",
    "multiple myeloma receiving belantamab mafodotin with pomalidomide and",
    "dexamethasone (BPd) in the DREAMM-8 trial (Hanafin 2025, n = 150, 37",
    "MRD-negative). Final model has exposure only: logit(P) = -4.425 +",
    "log(2.53) / 2 * CAV, where CAV is the individual cycle 1 average",
    "belantamab mafodotin (ADC) concentration over the first 28-day dosing",
    "interval (ug/mL). The odds ratio is printed per 2.0 ug/mL; the",
    "intercept is not printed and was digitised by the maintainers from the",
    "Figure 2 MRD(-) curve with the slope held at the printed value. There",
    "is no PK layer: exposure is supplied as data and was derived in the",
    "source from the population PK model packaged as",
    "Papathanasiou_2025_belantamab. One of six exposure-response models in",
    "the Hanafin_2025_belantamab_* family."
  )
  reference <- paste(
    "Hanafin P, Ho YL, Papathanasiou T, Fulci G, Sule N, Kremer BE,",
    "Ferron-Brady G. Belantamab Mafodotin with Pomalidomide and",
    "Dexamethasone in Relapsed/Refractory Multiple Myeloma: A Comprehensive",
    "Exposure-Response Analysis of the DREAMM-8 Study. Target Oncol.",
    "2025;20(5):833-845. doi:10.1007/s11523-025-01174-0. Odds ratio from",
    "Supplementary Table S1; intercept digitised from Figure 2. Individual",
    "exposures derive from the population PK model of Papathanasiou 2025",
    "(doi:10.1007/s40262-025-01508-1); see",
    "modellib('Papathanasiou_2025_belantamab').",
    sep = " "
  )
  vignette <- "Hanafin_2025_belantamab_exposure_response"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_mrd_neg (probability of MRD negativity at complete response or better, 0-1)"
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
        "8.66 (8.18, 11.70) ug/mL."
      ),
      source_name = "Belantamab mafodotin Cavg28"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 150L,
    n_studies = 1L,
    n_events = 37L,
    event_pct = 24.7,
    age_range = "40-82 years (median 66)",
    weight_range = "46.0-123 kg (median 76.8)",
    sex_female_pct = 34.7,
    disease_state = "Relapsed/refractory multiple myeloma, lenalidomide-exposed, after at least one prior line of therapy (53.3% one prior line); 13.3% with extramedullary disease; 24.0% with prior anti-CD38 therapy",
    dose_range = "Belantamab mafodotin 2.5 mg/kg IV on day 1 of cycle 1, then 1.9 mg/kg every 4 weeks, with pomalidomide 4 mg orally on days 1-21 and dexamethasone 40 mg weekly of each 28-day cycle",
    notes = "All BPd-treated patients of the phase 3 DREAMM-8 trial (NCT04484623; data cutoff 29 January 2024) with a measurable PK sample and measurable disease at baseline (Table 1). The event is MRD negativity in a patient with sCR/CR; all other patients, including nonevaluable ones, count as non-events."
  )

  ini({
    # Hanafin 2025 Supplementary Table S1, Probability of MRD negativity
    # (sCR/CR), final model: Cavg28 only, so the Figure 2 univariate
    # MRD(-) curve is the final model. A free two-parameter fit to the
    # digitised curve gives OR 2.52 per 2.0 ug/mL, matching the printed
    # 2.53. Holding the slope at the printed value, the intercept that
    # fits the digitised curve is -4.425 (residual SD 0.005 logit units).
    logit_ref <- -4.425; label("Logit of the MRD-negativity probability at zero cycle 1 Cavg28 (unitless)") # Figure 2 MRD(-) curve, digitised with the slope held at the Table S1 value; intercept not printed
    cov_cav_logit <- log(2.53) / 2; label("Log-odds of MRD negativity per 1 ug/mL increase in cycle 1 Cavg28 (1/(ug/mL))") # Table S1 'Belantamab mafodotin Cavg28' OR 2.53 (1.48-4.58) per 2.0 ug/mL (Supplementary Methods delta)

    # Bernoulli likelihood in the source; the fixed additive residual is a
    # placeholder so rxode2 has an error model, not a published quantity.
    addSd_prob_mrd_neg <- fixed(0.001); label("Placeholder additive residual SD on the response probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_mrd_neg <- logit_ref + cov_cav_logit * CAV
    prob_mrd_neg <- expit(logit_mrd_neg)
    prob_mrd_neg ~ add(addSd_prob_mrd_neg)
  })
}
