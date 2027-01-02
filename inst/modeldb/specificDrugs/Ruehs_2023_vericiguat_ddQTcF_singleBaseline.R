Ruehs_2023_vericiguat_ddQTcF_singleBaseline <- function() {
  description <- paste(
    "Concentration-DeltaDeltaQTcF linear mixed-effects PD model for the",
    "soluble guanylate cyclase stimulator vericiguat in 74 adult patients with",
    "chronic coronary syndromes from the dedicated phase Ib QTc study",
    "(NCT03504982; oral vericiguat 2.5 mg once daily uptitrated to 5 and",
    "10 mg at 14-day intervals, placebo-controlled, moxifloxacin positive",
    "control). Single-baseline approach (Ruehs 2023 Table 1a): the endpoint",
    "is the time-matched, baseline- and placebo-corrected Fridericia QT",
    "interval (DeltaDeltaQTcF, ms), each on-treatment and placebo profile",
    "being corrected with the one baseline profile (day -1 or the day 63",
    "back-up) closest to it. Structure: DeltaDeltaQTcF = (e0 + etae0) +",
    "(slope + etaslope) * CP_VERICIGUAT_MGL + eps, with intercept 0.60 ms,",
    "slope 5.48 ms per mg/L (95% bootstrap CI -1.15 to 11.70, not",
    "significant), random intercept and random slope per patient and an",
    "additive residual error. PD-only model: the vericiguat plasma",
    "concentration (mg/L) is supplied as a time-varying covariate, which",
    "Ruehs_2021_vericiguat can generate (its Cc is in ug/L, divide by",
    "1000). Companion file Ruehs_2023_vericiguat_ddQTcF_modeledBaseline.R",
    "fits the same model to DeltaDeltaQTcF corrected with a modelled",
    "baseline.",
    sep = " "
  )

  reference <- paste(
    "Ruehs H, Solms A, Frei M, Becker C, Trujillo ME, Garmann D, Meyer M.",
    "(2023). Assessing QTc Effects of Vericiguat Using Two Different",
    "Concentration-QTc Modeling Approaches. Clin Pharmacokinet",
    "62(11):1639-1648. doi:10.1007/s40262-023-01282-y.",
    sep = " "
  )

  vignette <- "Ruehs_2023_vericiguat_qtc"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external vericiguat plasma-concentration covariate)",
    concentration = "(observation QTcF is DeltaDeltaQTcF, the time-matched baseline- and placebo-corrected Fridericia QT interval, ms; driving covariate CP_VERICIGUAT_MGL is in mg/L)"
  )

  covariateData <- list(
    CP_VERICIGUAT_MGL = list(
      description = "Instantaneous vericiguat plasma concentration at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an external PK source.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaDeltaQTcF = (e0 + etae0) + (slope + etaslope) *",
        "CP_VERICIGUAT_MGL (Ruehs 2023 Eq. 3). The paper regressed on the",
        "observed vericiguat plasma concentration matched to the closest",
        "ECG (pre-dose and 1.5-5 h post-dose on ECG profile days), up to",
        "745 ug/L (0.745 mg/L). The slope is reported in ms*L/mg, so the",
        "column is in mg/L; Ruehs_2021_vericiguat returns Cc in ug/L,",
        "which is divided by 1000 for this column. Set to 0 when no",
        "vericiguat is present."
      ),
      source_name = "Conc (vericiguat concentration)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 74L,
    n_studies = 1L,
    n_observations = 3785L,
    age_range = "adults (not reported in this paper; see Boettcher 2023)",
    weight_range = "not reported in this paper",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in this paper",
    disease_state = "Chronic coronary syndromes (CCS).",
    dose_range = paste(
      "Oral vericiguat once daily: 2.5 mg (treatment A), uptitrated to",
      "5 mg (B) and 10 mg (C) at 14 (+/-3)-day intervals over 42 days;",
      "a single moxifloxacin 400 mg positive-control dose (D) on day 8 or",
      "day 50 with placebo on other days (sequences A*BCD and DABC*)."
    ),
    regions = "not reported in this paper (multicentre; central ECG laboratory Nabios GmbH, Munich, Germany)",
    notes = paste(
      "Randomized, placebo-controlled, double-blind, double-dummy phase Ib",
      "dedicated QTc study (NCT03504982), described in Boettcher et al.",
      "2023 (Am J Cardiovasc Drugs 23:145-155). Triplicate 10-s ECGs pre-dose and at 1.5-7 h post-dose on",
      "visits 1-11; baseline profiles on day -1 and a back-up baseline on",
      "day 63. 3785 C-QTcF observations (pre-treatment baseline and",
      "placebo records excluded); vericiguat concentrations up to",
      "745 ug/L."
    )
  )

  ini({
    # Ruehs 2023 Table 1a (single-baseline approach): 'theta intercept (ms)
    # 0.60 (2.5% -1.16, 97.5% 2.43)'.
    e0 <- 0.60
    label("Intercept theta_intercept on DeltaDeltaQTcF (ms)")

    # Ruehs 2023 Table 1a: 'theta slope (ms*L/mg) 5.48 (2.5% -1.15,
    # 97.5% 11.70)'; Results: 'positive, but non-significant, slope'.
    slope <- 5.48
    label("Linear concentration-DeltaDeltaQTcF slope theta_slope (ms/(mg/L))")

    # Ruehs 2023 Table 1a reports standard deviations:
    #   SD(eta intercept) = 7.81 ms     -> variance 7.81^2  = 60.9961
    #   SD(eta slope)     = 24.39       -> variance 24.39^2 = 594.8721
    # The SD(eta slope) row is printed in 'mg/L'; as the SD of the slope it
    # carries the slope's units, ms*L/mg. No intercept-slope covariance is
    # reported, so the two etas are independent.
    etae0 ~ 60.9961
    etaslope ~ 594.8721

    # Ruehs 2023 Table 1a: 'sigma (ms) 8.88 (2.5% 8.66, 97.5% 9.10)';
    # Methods Eq. 3: residual error normally distributed with SD sigma.
    addSd <- 8.88
    label("Additive residual error SD on DeltaDeltaQTcF (ms)")
  })

  model({
    # Ruehs 2023 Methods Eq. 3: DeltaDeltaQTcF_ij = (theta_intercept +
    # eta_intercept,i) + (theta_slope + eta_slope,i) * Conc_ij + eps_ij.
    e0_i <- e0 + etae0
    slope_i <- slope + etaslope
    QTcF <- e0_i + slope_i * CP_VERICIGUAT_MGL
    QTcF ~ add(addSd)
  })
}
