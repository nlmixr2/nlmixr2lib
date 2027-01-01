Papathanasiou_2026_belantamab_pfs <- function() {
  description <- paste(
    "Cox proportional-hazards exposure-response model for",
    "PROGRESSION-FREE SURVIVAL (time to progression or death) in",
    "adults with relapsed/refractory multiple myeloma treated with",
    "belantamab mafodotin, bortezomib and dexamethasone; fitted to the",
    "pooled belantamab mafodotin + bortezomib + dexamethasone (BVd)",
    "arms of DREAMM-6 Arm B and DREAMM-7 (n = 349) (Papathanasiou",
    "2026). The model returns the RELATIVE hazard (hr, and its log",
    "lhr) against a reference patient with LDH at the",
    "analysis-population median and with every binary covariate at 0.",
    "No baseline hazard is encoded: a Cox regression leaves h0(t)",
    "unspecified. No exposure measure was retained once these baseline",
    "covariates were included (exposure was significant only in the",
    "univariate screen). The LDH coefficient is printed to one",
    "significant figure (0.002); the model uses 0.001565, the midpoint",
    "of the printed symmetric Wald interval, which reproduces the",
    "printed HR 1.08 per 50 U/L. No ODE, no random effect, no residual",
    "error.",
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
    PRIOR_ANTICD38 = list(
      description = "Any prior anti-CD38 antibody therapy, in any earlier line (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "18.3% of the pooled population, almost all from DREAMM-6 Arm B (57.0% vs 1.2% in DREAMM-7; Table 1); the authors caution that the effect is confounded with study. Any prior line, not only the last regimen (contrast LAST_PRIOR_ANTICD38).",
      source_name = "Prior anti-CD38 treatment"
    ),
    DIS_EMD = list(
      description = "Extramedullary disease at baseline (1 = present, 0 = absent)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "10.0% of the pooled population (20.6% DREAMM-6 Arm B, 5.4% DREAMM-7; Table 1).",
      source_name = "Extramedullary disease"
    ),
    LDH = list(
      description = "Baseline serum lactate dehydrogenase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 191 U/L (range 59-3020) pooled (Table 1). Centred at that median so hr = 1 there; the printed hazard ratio is per 50 U/L.",
      source_name = "Baseline LDH"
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
    cov_prior_anticd38_haz <- 1.04; label("Log hazard ratio shift for prior anti-CD38 therapy (unitless)") # Supplementary Table 3 'PFS' 'Prior anti-CD38 treatment' = 1.040 (RSE 19.9%); HR 2.82
    cov_dis_emd_haz <- 1.15; label("Log hazard ratio shift for extramedullary disease (unitless)") # Supplementary Table 3 'PFS' 'Extramedullary disease' = 1.150 (RSE 19.0%); HR 3.17
    cov_ldh_haz <- 0.001565; label("Log hazard ratio change per unit of baseline LDH (1/(U/L))") # Supplementary Table 3 'PFS' 'Baseline LDH' printed 0.002 per U/L (one significant figure); value = midpoint of the Wald 95% CI (0.00092, 0.00221); HR 1.08 per 50 U/L
  })
  model({
    lhr <- cov_prior_anticd38_haz * PRIOR_ANTICD38 +
      cov_dis_emd_haz * DIS_EMD +
      cov_ldh_haz * (LDH - 191)
    hr <- exp(lhr)
  })
}
