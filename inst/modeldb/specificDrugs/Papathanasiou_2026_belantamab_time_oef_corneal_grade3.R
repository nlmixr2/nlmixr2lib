Papathanasiou_2026_belantamab_time_oef_corneal_grade3 <- function() {
  description <- paste(
    "Cox proportional-hazards exposure-response model for TIME TO A",
    "FIRST GRADE >=3 CORNEAL EXAM FINDING on the KVA scale in adults",
    "with relapsed/refractory multiple myeloma treated with belantamab",
    "mafodotin, bortezomib and dexamethasone; fitted to the pooled",
    "belantamab mafodotin + bortezomib + dexamethasone (BVd) arms of",
    "DREAMM-6 Arm B and DREAMM-7 (n = 349) (Papathanasiou 2026). The",
    "model returns the RELATIVE hazard (hr, and its log lhr) against a",
    "reference patient at the 2.5 mg/kg typical Cycle 1 Cavg of 7.8318",
    "ug/mL and with every binary covariate at 0. No baseline hazard is",
    "encoded: a Cox regression leaves h0(t) unspecified. Supplementary",
    "Table 7 prints only the hazard ratios; the coefficients are",
    "log(HR)/2 for Cavg and log(HR) for residing in Europe. No ODE, no",
    "random effect, no residual error.",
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
    ),
    REGION_EUROPE = list(
      description = "Resides in Europe (1 = yes, 0 = North America, North East Asia or rest of world)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "45.6% of the pooled population (Table 1). The authors caution that the effect should be interpreted with care because of the small sample sizes in the other regions.",
      source_name = "Residing in Europe"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 349L,
    n_studies = 2L,
    age_range = "32-86 years (median 65)",
    weight_range = "43.7-170 kg (median 75.7)",
    sex_female_pct = 43.6,
    race_ethnicity = c(White = 85.7, Black = 4.9, Asian = 9.2, `Native Hawaiian or other Pacific islander` = 0.3),
    disease_state = "Relapsed/refractory multiple myeloma after at least one prior line of therapy; 10.0% extramedullary disease, 18.3% prior anti-CD38 therapy, 87.7% prior bortezomib",
    dose_range = "Belantamab mafodotin 1.9-3.4 mg/kg IV (Q3W, split Q3W, Q6W or Q6W with step-down to 1.9 mg/kg) with bortezomib and dexamethasone; 82.5% on the standard Q3W schedule",
    regions = "Europe 45.6%, North America 9.2%, North East Asia 7.4%, rest of world 38.0%",
    notes = "Belantamab mafodotin + bortezomib + dexamethasone (BVd) arms of DREAMM-6 Arm B (n = 107, eight dose/schedule cohorts) and DREAMM-7 (n = 242, 2.5 mg/kg Q3W) pooled (Papathanasiou 2026 Table 1). Efficacy analyses additionally required measurable disease at baseline; Figure 1 shows 349 patients at risk."
  )

  ini({
    # Papathanasiou 2026 Cox proportional-hazards regression,
    # h(t | X) = h0(t) * exp(sum(bk * Xk)) (Supplementary Methods).
    # Hazard ratios are exp(b * delta) with the Supplementary Methods
    # deltas (2 ug/mL for Cavg, 50 U/L for LDH; 1 otherwise).
    cov_cav_haz <- log(1.34) / 2; label("Log hazard ratio change per unit of Cycle 1 belantamab mafodotin Cavg (1/(ug/mL))") # Supplementary Table 7 'Time to first grade >=3 corneal exam finding (KVA scale)' Cavg HR 1.34 (1.19, 1.52) per 2 ug/mL
    cov_region_europe_haz <- log(0.624); label("Log hazard ratio shift for residing in Europe (unitless)") # Supplementary Table 7 same endpoint 'Residing in Europe' HR 0.624 (0.481, 0.809)
  })
  model({
    lhr <- cov_cav_haz * (CAV - 7.8318) +
      cov_region_europe_haz * REGION_EUROPE
    hr <- exp(lhr)
  })
}
