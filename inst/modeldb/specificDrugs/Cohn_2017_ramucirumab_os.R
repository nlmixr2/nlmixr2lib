Cohn_2017_ramucirumab_os <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-efficacy model for OVERALL ",
    "SURVIVAL versus continuous log2-transformed steady-state trough ",
    "ramucirumab serum concentration (CTROUGH, ug/mL) in adults with ",
    "metastatic colorectal cancer treated with second-line ramucirumab ",
    "8 mg/kg IV every 2 weeks plus FOLFIRI in the phase III RAISE trial ",
    "(Cohn 2017, n = 425 ramucirumab-arm patients with 291 deaths; ",
    "Supplemental Table 3 multivariate-adjusted analysis). The log ",
    "relative hazard is log(0.605) * log2(CTROUGH / 62.6), reproducing ",
    "the multivariate-adjusted hazard ratio of 0.605 (95% CI 0.494-0.741, ",
    "p < 0.0001) per doubling of Cmin,ss centred at the cohort median ",
    "62.6 ug/mL. Six significant baseline prognostic covariates were ",
    "adjusted in the fit but their coefficients are not printed in the ",
    "paper or supplement and are documented in covariatesDataExcluded. ",
    "Outputs lhr and hr. NO BASELINE HAZARD IS ENCODED: a Cox regression ",
    "is semiparametric and leaves h0(t) unspecified, so only ratios of ",
    "hr between exposures are meaningful. There is no PK layer, no ODE, ",
    "no between-subject variability and no residual error; CTROUGH ",
    "derives from the companion population PK model ",
    "OBrien_2017_ramucirumab. Sister models: Cohn_2017_ramucirumab_pfs ",
    "(continuous PFS), Cohn_2017_ramucirumab_os_quartile (OS quartiles vs ",
    "placebo) and Cohn_2017_ramucirumab_pfs_quartile (PFS quartiles vs ",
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
    "Hazard ratio from Supplementary material 1, Supplemental Table 3",
    "(Overall survival, multivariate analysis). Individual Cmin,ss values",
    "derive from the ramucirumab population PK meta-analysis of O'Brien",
    "et al. (2017, doi:10.1111/bcp.13403); see",
    "modellib('OBrien_2017_ramucirumab').",
    sep = " "
  )
  vignette <- "Cohn_2017_ramucirumab"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "hr (relative hazard of death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Model-predicted minimum (pre-dose trough) steady-state ramucirumab serum concentration (Cmin,ss). Supplied as data: this model has no PK layer.",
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
        "al. (2017, modellib('OBrien_2017_ramucirumab')). Enters as",
        "log2(CTROUGH / 62.6) per Supplemental Table 3 footnote (1):",
        "'With log2-transformed exposure measure, reported HR measures the",
        "change in the hazards of death when the value of Cmin,ss is",
        "doubled.' Centred at 62.6 ug/mL, the 50th-percentile (Q2/Q3)",
        "boundary of the RAISE ramucirumab exposure-efficacy cohort",
        "(Figure 2a caption: Q1 < 49.7, Q2 49.7 to < 62.6, Q3 62.6 to <",
        "81.1, Q4 >= 81.1 ug/mL); centring changes only the reference at",
        "which hr = 1 and leaves every hazard ratio between two exposures",
        "unchanged. Must be strictly positive (ramucirumab-treated arm only,",
        "N = 425)."
      ),
      source_name = "Cmin,ss"
    )
  )

  covariatesDataExcluded <- list(
    T_PROGRESSION = list(
      description = "Time to disease progression after beginning first-line therapy (< 6 months vs >= 6 months).",
      units = "months",
      type = "binary",
      notes = "Selected by stepwise Cox regression (entry p = 0.05, exit p = 0.10) and included as an adjustment covariate in the multivariate OS Cox model (Results; Supplemental Table 3 footnote 2). No regression coefficient is printed in the paper or supplement, so the encoded model carries the adjusted exposure effect only. In the ramucirumab arm (Table 1, N = 425): < 6 months 95 (22.4%), >= 6 months 330 (77.6%)."
    ),
    TUM_KRAS_MUT = list(
      description = "Baseline tumour KRAS exon 2 mutation status (mutant vs wild-type).",
      units = "(binary)",
      type = "binary",
      notes = "Adjusted in the multivariate OS Cox model (Results; Supplemental Table 3 footnote 2); coefficient not printed. In the ramucirumab arm (Table 1, N = 425): mutant 216 (50.8%), wild-type 209 (49.2%)."
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status (1+ vs 0).",
      units = "(binary)",
      type = "binary",
      notes = "Adjusted in the multivariate OS Cox model (Results; Supplemental Table 3 footnote 2); coefficient not printed. In the ramucirumab arm (Table 1, N = 425): ECOG 0 in 220 (51.8%), ECOG 1+ in 202 (47.5%), missing in 3 (0.7%)."
    ),
    METASTATIC_SITE_COUNT = list(
      description = "Number of metastatic sites at baseline (1, 2, or >= 3).",
      units = "(count)",
      type = "categorical",
      notes = "Adjusted in the multivariate OS Cox model (Results; Supplemental Table 3 footnote 2); coefficient not printed. In the ramucirumab arm (Table 1, N = 425): 1 site 133 (31.3%), 2 sites 167 (39.3%), >= 3 sites 125 (29.4%)."
    ),
    LMET = list(
      description = "Liver-only metastasis indicator at baseline (yes vs no).",
      units = "(binary)",
      type = "binary",
      notes = "Adjusted in the multivariate OS Cox model (Results; Supplemental Table 3 footnote 2); coefficient not printed. Note that RAISE specifically recorded liver-ONLY metastasis rather than any liver metastasis. In the ramucirumab arm (Table 1, N = 425): yes 74 (17.4%), no 351 (82.6%)."
    ),
    CARCINOEMBRYONIC_ANTIGEN = list(
      description = "Baseline carcinoembryonic antigen (CEA; >= 200 ug/L vs < 200 ug/L, plus missing category).",
      units = "ug/L",
      type = "categorical",
      notes = "Adjusted in the multivariate OS Cox model (Results; Supplemental Table 3 footnote 2); coefficient not printed. Note that 1 ug/L = 1 ng/mL. In the ramucirumab arm (Table 1, N = 425): < 200 ug/L 317 (74.6%), >= 200 ug/L 83 (19.5%), missing 25 (5.9%)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 425L,
    n_studies = 1L,
    n_events = 291L,
    age_range = "62.4% < 65 years, 37.6% >= 65 years in the ramucirumab E-R arm (Table 1; continuous range not printed in Cohn 2017)",
    sex_female_pct = 48.0,
    race_ethnicity = c(White = 72.9, Asian = 22.8, Other = 3.8, Missing = 0.5),
    disease_state = "Metastatic colorectal cancer progressing during or within 6 months of first-line bevacizumab, oxaliplatin and fluoropyrimidine (RAISE phase III trial, ramucirumab + FOLFIRI arm)",
    dose_range = "Ramucirumab 8 mg/kg IV (60-min infusion) on Day 1 of each 2-week cycle + FOLFIRI",
    regions = "Europe 43.3%, North America 25.9%, Other 30.8% (Table 1)",
    notes = paste(
      "Ramucirumab + FOLFIRI patients from RAISE with non-missing PK",
      "concentration data who did not die or discontinue prior to Day 1",
      "Cycle 3 (N = 425; 291 deaths in Supplemental Table 3). Baseline",
      "demographics pooled across Q1-Q4 of Table 1. The univariate",
      "unadjusted log2(Cmin,ss) OS hazard ratio on the same 425 patients",
      "was 0.600 (95% CI 0.490-0.734, p < 0.0001; Supplemental Table 3)."
    )
  )

  ini({
    # ==================================================================
    # Cohn 2017 Supplementary material 1, Supplemental Table 3:
    # 'Overall survival (N = 425/291 events), Multivariate analysis
    # adjusting for significant factors (2)': HR 0.605 (95% CI 0.494,
    # 0.741), p < 0.0001 per doubling of Cmin,ss (log2-transformed
    # exposure). Log-CI midpoint (log(0.494) + log(0.741)) / 2 = -0.5025
    # matches log(0.605) = -0.5025 exactly, confirming a symmetric Wald
    # interval on the log-hazard scale.
    #
    # NO BASELINE HAZARD IS ENCODED (semiparametric Cox regression).
    # No IIV and no residual error.
    # ==================================================================
    cov_ctrough_haz <- log(0.605); label("Log hazard ratio for death per doubling of steady-state ramucirumab Cmin,ss; multivariate-adjusted HR 0.605 (unitless)") # Supplemental Table 3 OS multivariate HR 0.605 (95% CI 0.494, 0.741), p < 0.0001
  })

  model({
    # Linear predictor on log2(CTROUGH), centred at the cohort median
    # Cmin,ss of 62.6 ug/mL (Figure 2a 50th percentile). Under
    # proportional hazards hr = 1 at 62.6 ug/mL and scales by 0.605 for
    # every doubling of CTROUGH.
    lhr <- cov_ctrough_haz * log2(CTROUGH / 62.6)
    hr <- exp(lhr)
  })
}
