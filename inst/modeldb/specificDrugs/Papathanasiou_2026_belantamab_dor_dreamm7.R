Papathanasiou_2026_belantamab_dor_dreamm7 <- function() {
  description <- paste(
    "Cox proportional-hazards exposure-response model for DURATION OF",
    "RESPONSE (time to progression or death after a first partial",
    "response or better) in adults with relapsed/refractory multiple",
    "myeloma treated with belantamab mafodotin, bortezomib and",
    "dexamethasone; fitted to the BVd arm of DREAMM-7 (n = 242, 2.5",
    "mg/kg Q3W) (Papathanasiou 2026). The model returns the RELATIVE",
    "hazard (hr, and its log lhr) against a reference patient with LDH",
    "at the analysis-population median and with every binary covariate",
    "at 0. No baseline hazard is encoded: a Cox regression leaves",
    "h0(t) unspecified. No exposure measure was retained. The LDH",
    "coefficient is printed to one significant figure (0.005); the",
    "model uses 0.0051, the midpoint of the printed symmetric Wald",
    "interval, which reproduces the printed HR 1.29 per 50 U/L. No",
    "ODE, no random effect, no residual error.",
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
    LDH = list(
      description = "Baseline serum lactate dehydrogenase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 186 U/L (range 59-3020) in DREAMM-7 (Table 1). Centred at that median so hr = 1 there; the printed hazard ratio is per 50 U/L.",
      source_name = "Baseline LDH"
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
    cov_ldh_haz <- 0.0051; label("Log hazard ratio change per unit of baseline LDH (1/(U/L))") # Supplementary Table 5 'DOR' 'Baseline LDH' printed 0.005 per U/L (one significant figure); value = midpoint of the Wald 95% CI (0.00276, 0.00744); HR 1.29 per 50 U/L
  })
  model({
    lhr <- cov_ldh_haz * (LDH - 186)
    hr <- exp(lhr)
  })
}
