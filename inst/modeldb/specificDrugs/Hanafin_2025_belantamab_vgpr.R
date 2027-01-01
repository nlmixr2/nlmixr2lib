Hanafin_2025_belantamab_vgpr <- function() {
  description <- paste(
    "Univariate logistic exposure-efficacy curve for the probability of very",
    "good partial response or better (>= VGPR, IMWG) in adults with",
    "relapsed/refractory multiple myeloma receiving belantamab mafodotin",
    "with pomalidomide and dexamethasone (BPd) in the DREAMM-8 trial",
    "(Hanafin 2025, n = 150, 99 with >= VGPR). logit(P) = -2.358 + 0.4484 *",
    "CAV, where CAV is the individual cycle 1 average belantamab mafodotin",
    "(ADC) concentration over the first 28-day dosing interval (ug/mL). This",
    "is the exposure-only curve plotted in Figures 2 and 4 (p = 0.0004),",
    "the paper's depth-of-response metric for its integrated benefit-risk",
    "plot; its coefficients are not printed and were digitised by the",
    "maintainers from Figure 2. The stepwise FINAL model for this endpoint",
    "retained extramedullary disease only (odds ratio 0.0378) and no",
    "exposure term, and its intercept is not published, so it is not",
    "encoded (see the vignette). There is no PK layer: exposure is supplied",
    "as data and was derived in the source from the population PK model",
    "packaged as Papathanasiou_2025_belantamab. One of six",
    "exposure-response models in the Hanafin_2025_belantamab_* family."
  )
  reference <- paste(
    "Hanafin P, Ho YL, Papathanasiou T, Fulci G, Sule N, Kremer BE,",
    "Ferron-Brady G. Belantamab Mafodotin with Pomalidomide and",
    "Dexamethasone in Relapsed/Refractory Multiple Myeloma: A Comprehensive",
    "Exposure-Response Analysis of the DREAMM-8 Study. Target Oncol.",
    "2025;20(5):833-845. doi:10.1007/s11523-025-01174-0. Intercept and",
    "slope digitised from Figure 2 (the same curve is replotted in Figure",
    "4). Individual exposures derive from the population PK model of",
    "Papathanasiou 2025 (doi:10.1007/s40262-025-01508-1); see",
    "modellib('Papathanasiou_2025_belantamab').",
    sep = " "
  )
  vignette <- "Hanafin_2025_belantamab_exposure_response"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_vgpr (probability of very good partial response or better, 0-1)"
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

  covariatesDataExcluded <- list(
    DIS_EMD = list(
      description = "Extramedullary disease at baseline (1 = present, 0 = absent)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "The only term of the stepwise final >= VGPR model (Supplementary Table S1, odds ratio 0.0378, 95% CI 0.00581-0.14; 20 of 150 patients with EMD). Not encoded: the final model's intercept is not printed, and this file packages the exposure-only curve of Figures 2 and 4 instead.",
      source_name = "Extramedullary disease"
    ),
    CTROUGH = list(
      description = "Cycle 1 belantamab mafodotin concentration at the end of the first 28-day dosing interval (Ctau28)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "In the full (pre-elimination) >= VGPR model, Ctau28 had odds ratio 1.52 (95% CI 1.12-2.11) per 0.5 ug/mL (Supplementary Table S1 footnote a); Table 2 uses that full model. Its EMD coefficient is not printed, so it is documented in the vignette rather than encoded.",
      source_name = "Belantamab mafodotin Ctau28"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 150L,
    n_studies = 1L,
    n_events = 99L,
    event_pct = 66.0,
    age_range = "40-82 years (median 66)",
    weight_range = "46.0-123 kg (median 76.8)",
    sex_female_pct = 34.7,
    disease_state = "Relapsed/refractory multiple myeloma, lenalidomide-exposed, after at least one prior line of therapy (53.3% one prior line); 13.3% with extramedullary disease; 24.0% with prior anti-CD38 therapy",
    dose_range = "Belantamab mafodotin 2.5 mg/kg IV on day 1 of cycle 1, then 1.9 mg/kg every 4 weeks, with pomalidomide 4 mg orally on days 1-21 and dexamethasone 40 mg weekly of each 28-day cycle",
    notes = "All BPd-treated patients of the phase 3 DREAMM-8 trial (NCT04484623; data cutoff 29 January 2024) with a measurable PK sample and measurable disease at baseline (Table 1). Nonevaluable patients counted as nonresponders."
  )

  ini({
    # Figure 2 >= VGPR curve ('prediction of the univariate logistic
    # regression model', p = 0.0004), digitised by the maintainers; no
    # coefficient is printed. Free two-parameter least squares on the
    # logit of the digitised curve (382 points between Cavg28 2.5 and
    # 11.7 ug/mL, residual SD 0.006 logit units), rounded to four
    # significant figures. Implied OR 2.45 per 2.0 ug/mL.
    logit_ref <- -2.358; label("Logit of the >= VGPR probability at zero cycle 1 Cavg28 (unitless)") # Figure 2 >= VGPR univariate curve, digitised; intercept not printed
    cov_cav_logit <- 0.4484; label("Log-odds of >= VGPR per 1 ug/mL increase in cycle 1 Cavg28 (1/(ug/mL))") # Figure 2 >= VGPR univariate curve, digitised; slope not printed (p = 0.0004 printed in the panel)

    # Bernoulli likelihood in the source; the fixed additive residual is a
    # placeholder so rxode2 has an error model, not a published quantity.
    addSd_prob_vgpr <- fixed(0.001); label("Placeholder additive residual SD on the response probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_vgpr <- logit_ref + cov_cav_logit * CAV
    prob_vgpr <- expit(logit_vgpr)
    prob_vgpr ~ add(addSd_prob_vgpr)
  })
}
