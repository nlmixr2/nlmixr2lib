Cohn_2017_ramucirumab_pfs_quartile <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-efficacy model for ",
    "PROGRESSION-FREE SURVIVAL with steady-state trough ramucirumab ",
    "serum concentration (CTROUGH, ug/mL) as a CATEGORICAL QUARTILE ",
    "covariate versus placebo plus FOLFIRI in adults with metastatic ",
    "colorectal cancer in the phase III RAISE trial (Cohn 2017, n = 906: ",
    "425 on ramucirumab 8 mg/kg IV every 2 weeks plus FOLFIRI across ",
    "quartiles Q1-Q4 and 481 on placebo plus FOLFIRI; Table 2 and ",
    "Figure 2b). Each quartile of predicted Cmin,ss (Q1 < 49.7, Q2 49.7 ",
    "to < 62.6, Q3 62.6 to < 81.1, Q4 >= 81.1 ug/mL) carries its ",
    "multivariate-adjusted log hazard ratio versus placebo plus FOLFIRI ",
    "(CTROUGH = 0): log(0.932), log(0.957), log(0.684) and log(0.546). ",
    "Five significant baseline prognostic covariates were adjusted in ",
    "the fit but their coefficients are not printed in the paper or ",
    "supplement and are documented in covariatesDataExcluded. Outputs ",
    "lhr and hr. NO BASELINE HAZARD IS ENCODED: a Cox regression is ",
    "semiparametric and leaves h0(t) unspecified, so the model returns ",
    "the relative hazard against placebo plus FOLFIRI only. There is no ",
    "PK layer, no ODE, no between-subject variability and no residual ",
    "error; CTROUGH derives from the companion population PK model ",
    "OBrien_2017_ramucirumab. Sister models: Cohn_2017_ramucirumab_os ",
    "(continuous log2 OS), Cohn_2017_ramucirumab_pfs (continuous log2 ",
    "PFS) and Cohn_2017_ramucirumab_os_quartile (OS quartiles vs ",
    "placebo)."
  )
  reference <- paste(
    "Cohn AL, Yoshino T, Heinemann V, Obermannova R, Bodoky G, Prausova J,",
    "Garcia-Carbonero R, Ciuleanu T, Garcia-Alfonso P, Portnoy DC,",
    "Van Cutsem E, Yamazaki K, Clingan PR, Polikoff J, Lonardi S,",
    "O'Brien LM, Gao L, Yang L, Ferry D, Nasroulah F, Tabernero J.",
    "Exposure-response relationship of ramucirumab in patients with",
    "advanced second-line colorectal cancer: exploratory analysis of the",
    "RAISE trial. Cancer Chemother Pharmacol. 2017;80(3):599-608.",
    "doi:10.1007/s00280-017-3380-z. PMCID PMC5573752.",
    "Adjusted hazard ratios from Table 2 (Progression-free survival);",
    "quartile boundaries from Figure 2b caption. Individual Cmin,ss",
    "values derive from the ramucirumab population PK meta-analysis of",
    "O'Brien et al. (2017, doi:10.1111/bcp.13403); see",
    "modellib('OBrien_2017_ramucirumab').",
    sep = " "
  )
  vignette <- "Cohn_2017_ramucirumab"
  paper_specific_parameters <- c("ctrough_q1_cut", "ctrough_q2_cut", "ctrough_q3_cut")
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "hr (relative hazard of progression or death versus placebo plus FOLFIRI, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Model-predicted minimum (pre-dose trough) steady-state ramucirumab serum concentration (Cmin,ss); set to 0 for the placebo plus FOLFIRI reference arm. Supplied as data: this model has no PK layer and assigns the exposure quartile from CTROUGH.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "(a) TOTAL ramucirumab serum concentration measured by a validated",
        "ELISA (Methods). (b) Landmark: steady-state trough concentration",
        "at the end of a 2-week dosing interval (Cmin,ss, 336 h) under",
        "ramucirumab 8 mg/kg IV (60-min infusion) every 2 weeks plus FOLFIRI;",
        "one time-fixed value per patient. (c) Individual empirical-Bayes",
        "prediction from the ramucirumab population PK model of O'Brien et",
        "al. (2017, modellib('OBrien_2017_ramucirumab')). Set CTROUGH = 0",
        "for the placebo plus FOLFIRI reference arm (hr = 1). Quartile",
        "boundaries from Figure 2b caption: Q1 (< 25%) 0 < CTROUGH < 49.7,",
        "Q2 (25% to < 50%) 49.7 <= CTROUGH < 62.6, Q3 (50% to < 75%)",
        "62.6 <= CTROUGH < 81.1, Q4 (>= 75%) CTROUGH >= 81.1 ug/mL."
      ),
      source_name = "Cmin,ss"
    )
  )

  covariatesDataExcluded <- list(
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status (1+ vs 0).",
      units = "(binary)",
      type = "binary",
      notes = "Adjusted in the multivariate PFS Cox model (Table 2 footnote b); coefficient not printed. In the full E-R efficacy population (Table 1, N = 906): ECOG 0 in 458 (50.6%), ECOG 1+ in 445 (49.1%), missing in 3 (0.3%)."
    ),
    METASTATIC_SITE_COUNT = list(
      description = "Number of metastatic sites at baseline (1, 2, or >= 3).",
      units = "(count)",
      type = "categorical",
      notes = "Adjusted in the multivariate PFS Cox model (Table 2 footnote b); coefficient not printed. In the full E-R efficacy population (Table 1, N = 906): 1 site 279 (30.8%), 2 sites 344 (38.0%), >= 3 sites 283 (31.2%)."
    ),
    LMET = list(
      description = "Liver-only metastasis indicator at baseline (yes vs no).",
      units = "(binary)",
      type = "binary",
      notes = "Adjusted in the multivariate PFS Cox model (Table 2 footnote b); coefficient not printed. RAISE specifically recorded liver-ONLY metastasis. In the full E-R efficacy population (Table 1, N = 906): yes 161 (17.8%), no 745 (82.2%)."
    ),
    CARCINOEMBRYONIC_ANTIGEN = list(
      description = "Baseline carcinoembryonic antigen (CEA; >= 200 ug/L vs < 200 ug/L, plus missing category).",
      units = "ug/L",
      type = "categorical",
      notes = "Adjusted in the multivariate PFS Cox model (Table 2 footnote b); coefficient not printed. Note that 1 ug/L = 1 ng/mL. In the full E-R efficacy population (Table 1, N = 906): < 200 ug/L 676 (74.6%), >= 200 ug/L 174 (19.2%), missing 56 (6.2%)."
    ),
    PRIOR_BEVACIZUMAB = list(
      description = "Prior bevacizumab use composite subgroup (all 3 prior-bevacizumab factors vs else; Table 1 also reports time from first to last bevacizumab dose < 3 vs >= 3 months).",
      units = "(binary)",
      type = "binary",
      notes = "Adjusted in the multivariate PFS Cox model (Table 2 footnote b; Supplemental Table 1 'Prior bevacizumab use (all 3 factors vs. else)'); coefficient not printed. In the full E-R efficacy population (Table 1, N = 906): time from first to last bevacizumab dose < 3 months 143 (15.8%), >= 3 months 759 (83.8%), missing 4 (0.4%)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 906L,
    n_studies = 1L,
    age_range = "60.9% < 65 years, 39.1% >= 65 years in the E-R efficacy set (Table 1; continuous range not printed in Cohn 2017)",
    sex_female_pct = 42.7,
    race_ethnicity = c(White = 75.3, Asian = 20.9, Other = 3.2, Missing = 0.7),
    disease_state = "Metastatic colorectal cancer progressing during or within 6 months of first-line bevacizumab, oxaliplatin and fluoropyrimidine (RAISE phase III trial)",
    dose_range = "Ramucirumab 8 mg/kg IV (60-min infusion) on Day 1 of each 2-week cycle + FOLFIRI (n = 425: Q1 106, Q2 106, Q3 106, Q4 107) versus placebo + FOLFIRI (n = 481)",
    regions = "Europe 44.2%, North America 25.4%, Other 30.5% (Table 1)",
    notes = paste(
      "Patients from both arms of RAISE with non-missing PK/exposure",
      "records who did not die or discontinue prior to Day 1 Cycle 3",
      "(Table 1, N = 906). Observed median PFS (Table 2): placebo + FOLFIRI",
      "5.2 months; ramucirumab + FOLFIRI Q1 5.4, Q2 4.6, Q3 6.8 and",
      "Q4 8.5 months. One patient randomized to placebo received",
      "ramucirumab as the first dose and was retained in placebo + FOLFIRI",
      "for efficacy (Results)."
    )
  )

  ini({
    # ==================================================================
    # Empirical Cmin,ss quartile cut points from Cohn 2017 Figure 2b
    # caption; defined by sample percentiles of the 425 ramucirumab
    # patients rather than jointly estimated with the hazard ratios,
    # hence fixed().
    # ==================================================================
    ctrough_q1_cut <- fixed(49.7); label("Upper boundary of ramucirumab Cmin,ss quartile Q1 (25th percentile) (ug/mL)") # Figure 2b caption: 'Q1 (<25%) <49.7 ug/mL'
    ctrough_q2_cut <- fixed(62.6); label("Upper boundary of ramucirumab Cmin,ss quartile Q2 (50th percentile) (ug/mL)") # Figure 2b caption: 'Q2 (25% to <50%) 49.7 to <62.6 ug/mL'
    ctrough_q3_cut <- fixed(81.1); label("Upper boundary of ramucirumab Cmin,ss quartile Q3 (75th percentile) (ug/mL)") # Figure 2b caption: 'Q3 (50% to <75%) 62.6 to <81.1 ug/mL, Q4 (>=75%) >=81.1 ug/mL'

    # ==================================================================
    # Cohn 2017 Table 2, Progression-free survival adjusted hazard ratios
    # versus PBO + FOLFIRI. Every log-CI midpoint matches log(HR) to
    # <= 0.001, confirming symmetric Wald CIs on the log-hazard scale.
    #
    # NO BASELINE HAZARD IS ENCODED (semiparametric Cox regression).
    # No IIV and no residual error.
    # ==================================================================
    cov_ctrough_q1_haz <- log(0.932); label("Log hazard ratio for progression or death in Cmin,ss Q1 (< 49.7 ug/mL) versus placebo + FOLFIRI; HR 0.932 (unitless)") # Table 2 PFS 'RAM + FOLFIRI Q1': HR 0.932 (95% CI 0.739, 1.175), p = 0.5516
    cov_ctrough_q2_haz <- log(0.957); label("Log hazard ratio for progression or death in Cmin,ss Q2 (49.7 to < 62.6 ug/mL) versus placebo + FOLFIRI; HR 0.957 (unitless)") # Table 2 PFS 'RAM + FOLFIRI Q2': HR 0.957 (95% CI 0.763, 1.200), p = 0.7013
    cov_ctrough_q3_haz <- log(0.684); label("Log hazard ratio for progression or death in Cmin,ss Q3 (62.6 to < 81.1 ug/mL) versus placebo + FOLFIRI; HR 0.684 (unitless)") # Table 2 PFS 'RAM + FOLFIRI Q3': HR 0.684 (95% CI 0.542, 0.864), p = 0.0014
    cov_ctrough_q4_haz <- log(0.546); label("Log hazard ratio for progression or death in Cmin,ss Q4 (>= 81.1 ug/mL) versus placebo + FOLFIRI; HR 0.546 (unitless)") # Table 2 PFS 'RAM + FOLFIRI Q4': HR 0.546 (95% CI 0.434, 0.688), p < 0.0001
  })

  model({
    # Exposure-quartile indicators matching Figure 2b boundary inequalities;
    # CTROUGH = 0 (placebo + FOLFIRI) sets all four indicators to 0 (hr = 1).
    ctrough_q1 <- (CTROUGH > 0) * (CTROUGH < ctrough_q1_cut)
    ctrough_q2 <- (CTROUGH >= ctrough_q1_cut) * (CTROUGH < ctrough_q2_cut)
    ctrough_q3 <- (CTROUGH >= ctrough_q2_cut) * (CTROUGH < ctrough_q3_cut)
    ctrough_q4 <- (CTROUGH >= ctrough_q3_cut)

    lhr <- cov_ctrough_q1_haz * ctrough_q1 +
      cov_ctrough_q2_haz * ctrough_q2 +
      cov_ctrough_q3_haz * ctrough_q3 +
      cov_ctrough_q4_haz * ctrough_q4
    hr <- exp(lhr)
  })
}
