Papathanasiou_2026_belantamab_ttr_dreamm7 <- function() {
  description <- paste(
    "Cox proportional-hazards exposure-response model for TIME TO",
    "RESPONSE in adults with relapsed/refractory multiple myeloma",
    "treated with belantamab mafodotin, bortezomib and dexamethasone;",
    "fitted to the BVd arm of DREAMM-7 (n = 242, 2.5 mg/kg Q3W)",
    "(Papathanasiou 2026). The model returns the RELATIVE hazard (hr,",
    "and its log lhr) against a reference patient at the 2.5 mg/kg",
    "typical Cycle 1 Cavg of 7.8318 ug/mL and with every binary",
    "covariate at 0. No baseline hazard is encoded: a Cox regression",
    "leaves h0(t) unspecified. These are the coefficients of the",
    "paper's alternative model, which replaced the concentration at",
    "Day 21 selected by the stepwise search with Cavg (Supplementary",
    "Table 5 footnote). No ODE, no random effect, no residual error.",
    sep = " "
  )
  reference <- paste(
    "Papathanasiou T, Chen X, Carreno F, McKeown A, Roy-Ghanta S,",
    "Eccersley L, Kasinathan R, Patel N, Ferron-Brady G.",
    "Exposure-response analyses for belantamab mafodotin in",
    "combination with bortezomib and dexamethasone in patients with",
    "relapsed/refractory multiple myeloma from DREAMM-6 Arm B and",
    "DREAMM-7. Br J Cancer. 2026;135(1):60-68.",
    "doi:10.1038/s41416-026-03437-7. Exposures derive from the",
    "population PK model of Papathanasiou 2025",
    "(doi:10.1007/s40262-025-01508-1); see",
    "modellib('Papathanasiou_2025_belantamab').",
    sep = " "
  )
  vignette <- "Papathanasiou_2026_belantamab_exposure_response"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure and baseline covariates enter as data columns)",
    concentration = "hr (relative hazard vs the reference patient, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CAV = list(
      description = "Cycle 1 average belantamab mafodotin (antibody-drug conjugate) plasma concentration over the first 21 days after the first dose, from individual post hoc PK estimates",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Derived in the source from the individual post hoc estimates of the DREAMM-6 Arm B and DREAMM-7 population PK analyses (Papathanasiou_2025_belantamab). Figure 1 quartile medians 6.1 / 7.63 / 9.11 / 11.3 ug/mL (range 2.98-15.7); typical values 7.8318 ug/mL at 2.5 mg/kg and 5.9522 ug/mL at 1.9 mg/kg (Table 2 footnote). The printed odds or hazard ratio is per 2 ug/mL (Supplementary Methods, Deltas). Centred at 7.8318 ug/mL (the 2.5 mg/kg typical value) so that hr = 1 there; centring does not change any hazard ratio.",
      source_name = "Cavg over 21 days post-dose"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 242L,
    n_studies = 1L,
    age_range = "34-86 years (median 64.5)",
    weight_range = "43.7-133 kg (median 73.6)",
    sex_female_pct = 47.1,
    race_ethnicity = c(White = 85.1, Black = 3.3, Asian = 11.6),
    disease_state = "Relapsed/refractory multiple myeloma after at least one prior line of therapy; 5.4% extramedullary disease, 1.2% prior anti-CD38 therapy",
    dose_range = "Belantamab mafodotin 2.5 mg/kg IV every 3 weeks with bortezomib and dexamethasone",
    regions = "Europe 52.1%, North America 4.1%, North East Asia 10.7%, rest of world 33.1%",
    notes = "BVd arm of the phase III DREAMM-7 study only (Papathanasiou 2026 Table 1, DREAMM-7 column)."
  )

  ini({
    # Papathanasiou 2026 Cox proportional-hazards regression,
    # h(t | X) = h0(t) * exp(sum(bk * Xk)) (Supplementary Methods).
    # Hazard ratios are exp(b * delta) with the Supplementary Methods
    # deltas (2 ug/mL for Cavg, 50 U/L for LDH; 1 otherwise).
    cov_cav_haz <- 0.211; label("Log hazard ratio change per unit of Cycle 1 belantamab mafodotin Cavg (1/(ug/mL))") # Supplementary Table 5 'TTR*' 'Cavg over 21 days post-dose' = 0.211 per ug/mL (RSE 20.1%); HR 1.52 per 2 ug/mL
  })
  model({
    lhr <- cov_cav_haz * (CAV - 7.8318)
    hr <- exp(lhr)
  })
}
