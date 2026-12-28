Papathanasiou_2026_belantamab_time_oef_bcva_grade3 <- function() {
  description <- paste(
    "Cox proportional-hazards exposure-response model for TIME TO A",
    "FIRST GRADE >=3 BCVA EVENT on the KVA scale in adults with",
    "relapsed/refractory multiple myeloma treated with belantamab",
    "mafodotin, bortezomib and dexamethasone; fitted to the pooled",
    "belantamab mafodotin + bortezomib + dexamethasone (BVd) arms of",
    "DREAMM-6 Arm B and DREAMM-7 (n = 349) (Papathanasiou 2026). The",
    "model returns the RELATIVE hazard (hr, and its log lhr) against a",
    "reference patient and with every binary covariate at 0. No",
    "baseline hazard is encoded: a Cox regression leaves h0(t)",
    "unspecified. No exposure measure was retained; the planned dosing",
    "schedule is the only covariate (reference: standard Q3W).",
    "Supplementary Table 7 prints only the hazard ratios; the",
    "coefficients are their logarithms. No ODE, no random effect, no",
    "residual error.",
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
    REGI_SPLIT_Q3W = list(
      description = "Planned split Q3W schedule: each 21-day cycle dose split 50:50 between Days 1 and 8 (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "DREAMM-6 Arm B only (3.4 or 2.5 mg/kg split; 7.2% of the pooled population). Reference schedule (all REGI_ flags 0) is the standard Q3W dose on Day 1 (Table 1 footnote c).",
      source_name = "Split dosing schedule"
    ),
    REGI_Q6W = list(
      description = "Planned stretch schedule: dosing on alternate 21-day cycles, i.e. every 6 weeks, without a planned dose reduction (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "DREAMM-6 Arm B only (2.5 or 1.9 mg/kg Q6W; 6.9% of the pooled population). Mutually exclusive with REGI_Q6W_STEPDOWN; reference is the standard Q3W schedule.",
      source_name = "Stretch dosing schedule"
    ),
    REGI_Q6W_STEPDOWN = list(
      description = "Planned step-down stretch schedule: 2.5 mg/kg in Cycle 1, then 1.9 mg/kg every 6 weeks from Cycle 3 (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "DREAMM-6 Arm B only (3.4% of the pooled population). Mutually exclusive with REGI_Q6W; reference is the standard Q3W schedule.",
      source_name = "Stepdown stretch dosing schedule"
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
    cov_regi_split_q3w_haz <- log(0.285); label("Log hazard ratio shift for the split Q3W schedule vs standard Q3W (unitless)") # Supplementary Table 7 'Time to first grade >=3 BCVA event (KVA scale)' 'Split dosing schedule' HR 0.285 (0.138, 0.586)
    cov_regi_q6w_haz <- log(0.574); label("Log hazard ratio shift for the Q6W stretch schedule vs standard Q3W (unitless)") # Supplementary Table 7 'Time to first grade >=3 BCVA event (KVA scale)' 'Stretch dosing schedule' HR 0.574 (0.326, 1.01)
    cov_regi_q6w_stepdown_haz <- log(0.286); label("Log hazard ratio shift for the Q6W step-down schedule vs standard Q3W (unitless)") # Supplementary Table 7 'Time to first grade >=3 BCVA event (KVA scale)' 'Stepdown stretch dosing schedule' HR 0.286 (0.117, 0.696)
  })
  model({
    lhr <- cov_regi_split_q3w_haz * REGI_SPLIT_Q3W +
      cov_regi_q6w_haz * REGI_Q6W +
      cov_regi_q6w_stepdown_haz * REGI_Q6W_STEPDOWN
    hr <- exp(lhr)
  })
}
