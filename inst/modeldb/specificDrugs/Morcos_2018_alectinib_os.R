Morcos_2018_alectinib_os <- function() {
  description <- paste0(
    "Cox proportional-hazards model for OVERALL SURVIVAL in adults with ",
    "crizotinib-resistant ALK-positive non-small cell lung cancer receiving ",
    "alectinib 600 mg orally twice daily with food (Morcos 2018, pooled ",
    "single-arm phase II studies NP28673 and NP28761, n = 207 of 225 ",
    "patients with observed steady-state trough data). The model returns the ",
    "RELATIVE hazard against the Figure 4 median reference patient ",
    "(log baseline tumor size = 3.78, i.e. 43.8 mm; prior crizotinib ",
    "duration = 366 days): lhr = 0.5354 * (log(TUMSZ) - 3.78) - ",
    "0.001209 * (T_PRIOR_CRIZOTINIB - 366), hr = exp(lhr). Both log hazard ",
    "ratios are back-solved from the P05 and P95 hazard ratios printed on ",
    "Figure 4. NO EXPOSURE TERM: combined molar steady-state trough ",
    "concentration of alectinib plus M4 (Ctrough,ss) entered the base model ",
    "as log(Ctrough,ss) but was dropped during backward elimination because ",
    "removing it lowered BIC, leaving a baseline-prognostic final model ",
    "(as in Tang_2026_datopotamab_pfs). NO BASELINE HAZARD IS ENCODED: a Cox ",
    "regression is semiparametric and leaves h0(t) unspecified, so only ",
    "RATIOS of hr between two covariate settings are meaningful. Algebraic ",
    "and deterministic: no PK layer, no ODE, no dose events, no ",
    "between-subject variability and no residual error."
  )
  reference <- paste(
    "Morcos PN, Nueesch E, Jaminion F, Guerini E, Hsu JC, Bordogna W,",
    "Balas B, Mercier F. Exposure-response analysis of alectinib in",
    "crizotinib-resistant ALK-positive non-small cell lung cancer.",
    "Cancer Chemother Pharmacol. 2018;82(1):129-138.",
    "doi:10.1007/s00280-018-3597-5. PMID: 29748847. PMCID: PMC6010493.",
    "Final Cox proportional-hazards coefficients back-solved from Figure 4",
    "(P05 and P95 hazard ratios relative to the median patient).",
    sep = " "
  )
  vignette <- "Morcos_2018_alectinib"
  units <- list(
    time = "n/a (semiparametric Cox regression; the baseline hazard and hence the time scale are left unspecified by the fit)",
    dosing = "n/a (no dose events; the final model has no exposure term)",
    concentration = "hr (relative hazard of death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    TUMSZ = list(
      description = "Baseline tumor size",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as the NATURAL log, centred at the Figure 4 median of 3.78",
        "(corresponding to exp(3.78) = 43.8 mm; P05 = 2.56 [12.9 mm],",
        "P95 = 4.98 [145.5 mm]). Table 1 reports Baseline tumor size (mm),",
        "mean 56.2 (SD 45.0). Figures 2 and 4 print '[mm^2]' on the label,",
        "which is a figure-label typo: a log-normal variable with mean",
        "56.2 mm and SD 45.0 mm has log-mean log(56.2) - 0.5 * log(1 +",
        "(45.0/56.2)^2) = 3.781 (matching 3.78), and the Figure 2 minimum",
        "sits at ~2.30 = log(10 mm), the RECIST measurable-lesion threshold.",
        "Supply TUMSZ in mm; passing mm^2 would shift log(TUMSZ) away from",
        "the 3.78 reference."
      ),
      source_name = "BTUM"
    ),
    T_PRIOR_CRIZOTINIB = list(
      description = "Duration of prior crizotinib treatment before alectinib initiation",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters LINEARLY on the log-hazard scale, centred at the Figure 4",
        "median of 366 days (P05 = 63.8 days, P95 = 999 days; Table 1 mean",
        "438 days, SD 293.2 days). Longer prior crizotinib duration is",
        "associated with lower mortality hazard (longer OS)."
      ),
      source_name = "PCRIZDUR"
    )
  )

  covariatesDataExcluded <- list(
    CTROUGH = list(
      description = "Observed combined molar steady-state trough concentration of alectinib plus active metabolite M4 (Ctrough,ss)",
      units = "nmol/L",
      type = "continuous",
      notes = paste(
        "Median of all pre-dose plasma samples collected after Day 8,",
        "summed after molecular-weight adjustment (geometric mean 1680 nM,",
        "geometric CV 45.2%, Table 1). Entered the base Cox model as",
        "log(Ctrough,ss) (lowest BIC among 5 functional forms tested: linear,",
        "log, halves, tertiles, Emax; base OF 1079.63, BIC 1084.96,",
        "Supplemental Table 1) but was dropped in backward elimination",
        "because removing it reduced BIC (95% CI for exposure HR included 1)."
      )
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      notes = "Table 1 mean 73.5 (SD 17.7) kg. Lowered BIC in univariate screening (Supplemental Table 1, BW) and was carried to forward addition over correlated BMI and BSA, but did not further reduce BIC and was not retained."
    ),
    BMI = list(
      description = "Baseline body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Table 1 mean 25.9 (SD 5.4) kg/m^2. Lowered BIC in univariate screening (Supplemental Table 1) but not advanced because it correlated with WT, which gave a larger BIC drop."
    ),
    BSA = list(
      description = "Baseline body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Table 1 mean 1.8 (SD 0.2) m^2. Lowered BIC in univariate screening (Supplemental Table 1) but not advanced because it correlated with WT, which gave a larger BIC drop."
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      notes = "Table 1 mean 52.3 (SD 11.4) years. Screened in Supplemental Table 1; did not lower BIC below the base model."
    ),
    ECOG_GE2 = list(
      description = "Baseline ECOG performance status 2 versus 0 or 1",
      units = "(binary)",
      type = "binary",
      notes = "Table 1: ECOG 0-1 in 185 (89.0%), ECOG 2 in 22 (11.0%). Screened in Supplemental Table 1 (ECOG); did not lower BIC."
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (versus White)",
      units = "(binary)",
      type = "binary",
      notes = "Table 1: White 151 (72.9%), Asian 42 (20.3%), Other 14 (6.8%). Race screened in Supplemental Table 1 (RACE); did not lower BIC."
    ),
    RACE_OTHER = list(
      description = "Other race indicator (versus White)",
      units = "(binary)",
      type = "binary",
      notes = "Table 1: Other 14 (6.8%). Race screened in Supplemental Table 1 (RACE); did not lower BIC."
    ),
    SMOKE = list(
      description = "Smoking status at baseline (past or present smoker versus non-smoker)",
      units = "(binary)",
      type = "binary",
      notes = "Table 1: non-smoker 143 (69.1%), past or present smoker 64 (30.9%). Screened in Supplemental Table 1 (SMK); did not lower BIC."
    ),
    DIS_CNS_METASTASES = list(
      description = "Presence of CNS metastases at baseline",
      units = "(binary)",
      type = "binary",
      notes = "Table 1: Yes 48 (23.0%), No 159 (77.0%). Screened in Supplemental Table 1 (CNSM); did not lower BIC."
    ),
    PRIOR_CHEMO = list(
      description = "Prior chemotherapy status at baseline",
      units = "(binary)",
      type = "binary",
      notes = "Table 1: Yes 158 (76.0%), No 49 (24.0%). Screened in Supplemental Table 1 (CHEM); did not lower BIC."
    ),
    HT = list(
      description = "Baseline height",
      units = "cm",
      type = "continuous",
      notes = "Table 1 mean 168.1 (SD 10.3) cm. Screened in Supplemental Table 1 (HT); did not lower BIC."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Table 1: Female 112 (54.0%), Male 95 (46.0%). Screened in Supplemental Table 1 (SEX); did not lower BIC."
    ),
    RACE_HISPANIC = list(
      description = "Hispanic ethnicity indicator (versus non-Hispanic)",
      units = "(binary)",
      type = "binary",
      notes = "Table 1: Hispanic 17 (8.0%), non-Hispanic 190 (92.0%). Screened in Supplemental Table 1 (ETHN); did not lower BIC."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 207L,
    n_studies = 2L,
    n_observations = "207 right-censored overall-survival times (one per patient); median follow-up 92.29 weeks",
    age_range = "mean 52.3 years (SD 11.4); inclusion criterion >= 18 years (Table 1)",
    weight_range = "mean 73.5 kg (SD 17.7) (Table 1)",
    sex_female_pct = 54.0,
    race_ethnicity = c(White = 72.9, Asian = 20.3, Other = 6.8),
    disease_state = paste(
      "Crizotinib-resistant ALK-positive locally advanced or metastatic",
      "non-small cell lung cancer (pooled single-arm phase II studies",
      "NP28673 [NCT01801111] and NP28761 [NCT01871805]); 23.0% CNS",
      "metastases at baseline; 76.0% prior chemotherapy; 89.0% ECOG 0-1,",
      "11.0% ECOG 2; 69.1% non-smokers; 8.0% Hispanic"
    ),
    dose_range = "Alectinib 600 mg orally twice daily with food until progression, death, or withdrawal",
    regions = "Global (NP28673) and North America (NP28761)",
    notes = paste(
      "Demographics from Morcos 2018 Table 1 (n = 207 of 225 enrolled",
      "patients with available observed Ctrough,ss). Median follow-up",
      "92.29 weeks (NP28673: 105.5 weeks, data cutoff 27 October 2017;",
      "NP28761: 75.71 weeks, data cutoff 12 October 2017). Pooled median OS",
      "29.1 months (95% CI 21.3-39.0). Observed combined alectinib + M4",
      "Ctrough,ss geometric mean 1680 nM (geometric CV 45.2%). Height mean",
      "168.1 cm (SD 10.3), BMI mean 25.9 kg/m^2 (SD 5.4), BSA mean 1.8 m^2",
      "(SD 0.2), baseline tumor size mean 56.2 mm (SD 45.0; median log",
      "value 3.78, P05 2.56, P95 4.98), prior crizotinib duration mean",
      "438 days (SD 293.2; median 366, P05 63.8, P95 999)."
    )
  )

  ini({
    # ==================================================================
    # Morcos 2018 Figure 4, 'Covariates from the final Cox proportional
    # hazards model' (R version 3.2.4). The paper prints only the P05
    # and P95 hazard ratios relative to the median patient, not the raw
    # regression coefficients; both log hazard ratios below are
    # BACK-SOLVED from the printed Figure 4 hazard ratios and checked
    # for consistency across both percentiles (and visually against the
    # Figure 2 Schoenfeld-residual Beta(t) axes):
    #
    #   Log(Tumor Size): median 3.78, P05 2.56 (HR 0.520, 95% CI 0.376-0.719),
    #     P95 4.98 (HR 1.90, 95% CI 1.38-2.61).
    #     From P95: log(1.90) / (4.98 - 3.78) = 0.53488
    #     From P05: log(0.520) / (2.56 - 3.78) = 0.53601
    #     Combined P05-to-P95 span: log(1.90 / 0.520) / (4.98 - 2.56) = 0.53545
    #     Back-solved SE: 0.1355 (P95) / 0.1356 (P05).
    #
    #   Prior Crizotinib (Days): median 366, P05 63.8 (HR 1.44, 95% CI 1.15-1.80),
    #     P95 999 (HR 0.465, 95% CI 0.293-0.740).
    #     From P95: log(0.465) / (999 - 366) = -0.0012097
    #     From P05: log(1.44) / (63.8 - 366) = -0.0012066
    #     Combined P05-to-P95 span: log(0.465 / 1.44) / (999 - 63.8) = -0.0012087
    #     Back-solved SE: 0.000373 (P95) / 0.000378 (P05).
    #
    # NO BASELINE HAZARD IS ENCODED: a Cox regression is semiparametric
    # and leaves h0(t) unspecified, so the model returns the RELATIVE
    # hazard hr only. No IIV, no residual error and no observation
    # endpoint.
    # ==================================================================
    cov_tumsz_haz <- 0.5354; label("Log hazard ratio for death per unit natural-log baseline tumor size; back-solved from Figure 4 (unitless)") # Back-solved from Figure 4: P95 (4.98 vs 3.78) HR 1.90 (1.38-2.61) -> 0.5349; P05 (2.56 vs 3.78) HR 0.520 (0.376-0.719) -> 0.5360; span -> 0.5354
    cov_t_prior_crizotinib_haz <- -0.001209; label("Log hazard ratio for death per day of prior crizotinib treatment; back-solved from Figure 4 (1/day)") # Back-solved from Figure 4: P95 (999 vs 366 d) HR 0.465 (0.293-0.740) -> -0.001210; P05 (63.8 vs 366 d) HR 1.44 (1.15-1.80) -> -0.001207; span -> -0.001209
  })

  model({
    # Linear predictor of the final Cox proportional-hazards model for OS,
    # centred at the Figure 4 median reference patient: log(TUMSZ) = 3.78
    # (TUMSZ = exp(3.78) = 43.8 mm) and T_PRIOR_CRIZOTINIB = 366 days.
    # Under proportional hazards h(t) = h0(t) * hr for the unreported
    # nonparametric baseline hazard h0(t) of the reference patient.
    lhr <- cov_tumsz_haz * (log(TUMSZ) - 3.78) +
      cov_t_prior_crizotinib_haz * (T_PRIOR_CRIZOTINIB - 366)
    hr <- exp(lhr)
  })
}
