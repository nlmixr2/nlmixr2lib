Zhou_2022_simurosertib_QTcF <- function() {
  description <- paste(
    "Linear mixed-effects concentration-QTcF model for simurosertib (TAK-931,",
    "an oral cell division cycle 7 kinase inhibitor) in 48 adults with",
    "advanced solid tumors from two phase 1/2 studies (Zhou 2022, the primary",
    "analysis). The absolute Fridericia-corrected QT interval (ms) is a",
    "random baseline plus an unstructured study-day by nominal-time fixed",
    "effect plus a direct linear effect of the time-matched simurosertib",
    "plasma concentration (slope -0.0148 ms per ng/mL); additive residual",
    "error. PD-only: concentration is the covariate CP_SIMUROSERTIB_NGML.",
    "Companion models: Zhou_2022_simurosertib_HR (heart rate) and",
    "Zhou_2022_simurosertib_QTcP (uncorrected QT with an estimated RR",
    "correction).",
    sep = " "
  )

  reference <- paste(
    "Zhou X, Diderichsen PM, Gupta N. Assessment of Effects of Investigational",
    "TAK-931, an Oral Cell Division Cycle 7 Kinase Inhibitor on the QTc",
    "Intervals in Patients With Advanced Solid Tumors.",
    "Clin Pharmacol Drug Dev. 2022;11(6):770-779. doi:10.1002/cpdd.1075.",
    "PMC9306994.",
    sep = " "
  )

  vignette <- "Zhou_2022_simurosertib_QTc"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model driven by the simurosertib plasma-concentration covariate CP_SIMUROSERTIB_NGML)",
    concentration = "(observation QTcF is the absolute Fridericia-corrected QT interval in ms; driving covariate CP_SIMUROSERTIB_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_SIMUROSERTIB_NGML = list(
      description = "Simurosertib (TAK-931) plasma concentration at the time of each ECG record, supplied as a time-varying covariate.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Zhou 2022 (Equations 1 and 3) used the observed plasma concentration from the PK sample drawn immediately after the time-matched triplicate ECG (Methods 'Overview of Data'); the effect is direct (no delay, no effect compartment).",
        "The slope is reported per ng/mL, so no in-model unit rescaling is needed.",
        "Set to 0 on pre-dose records. Geometric mean steady-state Cmax is 231 ng/mL after 50 mg QD and 341 ng/mL after 80 mg QD (Results).",
        "Zhou_2022_simurosertib.R is the companion population PK model and can supply a simulated concentration trajectory."
      ),
      source_name = "C_TAK931"
    ),
    STUDY_DAY = list(
      description = "Study day of the ECG record (1, 3 or 8). Crossed with NTIME to select one cell of the unstructured day-by-time fixed effect COVTIME.",
      units = "day",
      type = "categorical",
      reference_category = "1 (with NTIME = 0: the day-1 pre-dose record)",
      notes = paste(
        "Sampling days were day 1 and day 3 in study TAK-931-1003 (80 mg) and day 1 and day 8 in study TAK-931-2001 (50 mg QD) (Table S1).",
        "COVTIME is normalised to study day 1 and time 0 h (Methods 'Concentration-ECG Simulations')."
      ),
      source_name = "study day (D in the D:H parameter labels)"
    ),
    NTIME = list(
      description = "Nominal hour of the ECG sampling slot after the most recent dose (0, 1, 2, 4, 6, 8 or 24). Crossed with STUDY_DAY to select one cell of COVTIME.",
      units = "h",
      type = "categorical",
      reference_category = "0 (with STUDY_DAY = 1: the day-1 pre-dose record)",
      notes = paste(
        "Fifteen non-reference cells carry their own fixed effect: D1:H1, H2, H4, H6, H8; D3:H1, H2, H4, H8; D8:H1, H2, H4, H6, H8, H24.",
        "Table S1 lists a day-8 pre-dose (0 h) ECG in study 2001, but the parameter tables have no D8:H0 cell and do have a D8:H24 cell; the day-8 pre-dose record is 24 h after the day-7 dose, so it is coded NTIME = 24.",
        "A STUDY_DAY/NTIME pair outside the fifteen cells gets no time effect (the reference).",
        "Supply the nominal slot as a whole number, not rxode2's tad()."
      ),
      source_name = "time point (H in the D:H parameter labels)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 48L,
    n_studies = 2L,
    n_observations = 461L,
    age_range = "36-88 years (median 59)",
    weight_range = "51-127 kg (median 82)",
    sex_female_pct = 40,
    race_ethnicity = NA_character_,
    disease_state = "Adults with advanced solid tumors (metastatic pancreatic cancer, colorectal cancer and other solid tumors); ECOG 0 (48%) or 1 (52%); median BMI 27 kg/m^2 (19-40).",
    dose_range = paste(
      "Oral simurosertib 80 mg as a single dose on day 1 (TAK-931-1003, NCT03708211, n = 20)",
      "or 50 mg QD for 14 days of a 21-day cycle (TAK-931-2001, NCT03261947, n = 28)."
    ),
    regions = "The Netherlands (TAK-931-1003) and United States (TAK-931-2001)",
    notes = paste(
      "Time-matched PK samples and centrally read triplicate ECGs (averaged) on day 1 (0, 1, 2, 4, 8 h) and day 3 (1, 2, 4, 8 h) in study 1003 and on day 1 and day 8 (0, 1, 2, 4, 6, 8 h) in study 2001 (Table S1).",
      "Demographics from Table 1. Race is not reported.",
      "Age, weight, BMI, sex and ECOG were tested on the baseline and none was retained; interoccasion variability across study days was not identifiable (Results)."
    )
  )

  ini({
    e0 <- 407
    label("Typical baseline QTcF on day 1 before dosing (ms)")
    # Table 2 'BASE' (THETA1) = 407 (RSE 1%, bootstrap 95% CI 402 to 413)

    slope <- -0.0148
    label("Linear slope of QTcF on simurosertib plasma concentration (ms/(ng/mL))")
    # Table 2 'SLP' (THETA3) = -0.0148 (RSE 42%, bootstrap 95% CI -0.0273 to -0.000759)

    # Unstructured day-by-time fixed effects COVTIME (Equation 1), relative
    # to day 1, 0 h.
    cov_study_day1_ntime1_e0 <- 2.66
    label("Day 1, nominal 1 h time effect on the intercept (ms)")
    # Table 2 'D1:H1' (THETA4) = 2.66 (RSE 67%, bootstrap 95% CI -1.15 to 6.04)

    cov_study_day1_ntime2_e0 <- 0.922
    label("Day 1, nominal 2 h time effect on the intercept (ms)")
    # Table 2 'D1:H2' (THETA5) = 0.922 (RSE 209%, bootstrap 95% CI -3.17 to 4.66)

    cov_study_day1_ntime4_e0 <- 3.37
    label("Day 1, nominal 4 h time effect on the intercept (ms)")
    # Table 2 'D1:H4' (THETA6) = 3.37 (RSE 48%, bootstrap 95% CI 0.123 to 6.57)

    cov_study_day1_ntime6_e0 <- 0.867
    label("Day 1, nominal 6 h time effect on the intercept (ms)")
    # Table 2 'D1:H6' (THETA7) = 0.867 (RSE 266%, bootstrap 95% CI -3.84 to 5.44)

    cov_study_day1_ntime8_e0 <- -3.43
    label("Day 1, nominal 8 h time effect on the intercept (ms)")
    # Table 2 'D1:H8' (THETA8) = -3.43 (RSE 54%, bootstrap 95% CI -7.07 to 0.497)

    cov_study_day3_ntime1_e0 <- 3.45
    label("Day 3, nominal 1 h time effect on the intercept (ms)")
    # Table 2 'D3:H1' (THETA9) = 3.45 (RSE 98%, bootstrap 95% CI -3.30 to 11.0)

    cov_study_day3_ntime2_e0 <- 1.92
    label("Day 3, nominal 2 h time effect on the intercept (ms)")
    # Table 2 'D3:H2' (THETA10) = 1.92 (RSE 153%, bootstrap 95% CI -4.00 to 8.46)

    cov_study_day3_ntime4_e0 <- 6.02
    label("Day 3, nominal 4 h time effect on the intercept (ms)")
    # Table 2 'D3:H4' (THETA11) = 6.02 (RSE 54%, bootstrap 95% CI -0.351 to 13.6)

    cov_study_day3_ntime8_e0 <- -2.73
    label("Day 3, nominal 8 h time effect on the intercept (ms)")
    # Table 2 'D3:H8' (THETA12) = -2.73 (RSE 121%, bootstrap 95% CI -9.09 to 4.88)

    cov_study_day8_ntime1_e0 <- 2.40
    label("Day 8, nominal 1 h time effect on the intercept (ms)")
    # Table 2 'D8:H1' (THETA13) = 2.40 (RSE 120%, bootstrap 95% CI -3.22 to 8.19)

    cov_study_day8_ntime2_e0 <- 0.399
    label("Day 8, nominal 2 h time effect on the intercept (ms)")
    # Table 2 'D8:H2' (THETA14) = 0.399 (RSE 710%, bootstrap 95% CI -5.26 to 6.26)

    cov_study_day8_ntime4_e0 <- 0.369
    label("Day 8, nominal 4 h time effect on the intercept (ms)")
    # Table 2 'D8:H4' (THETA15) = 0.369 (RSE 858%, bootstrap 95% CI -6.53 to 6.63)

    cov_study_day8_ntime6_e0 <- -2.76
    label("Day 8, nominal 6 h time effect on the intercept (ms)")
    # Table 2 'D8:H6' (THETA16) = -2.76 (RSE 114%, bootstrap 95% CI -9.42 to 3.61)

    cov_study_day8_ntime8_e0 <- -3.20
    label("Day 8, nominal 8 h time effect on the intercept (ms)")
    # Table 2 'D8:H8' (THETA17) = -3.20 (RSE 88%, bootstrap 95% CI -8.67 to 2.20)

    cov_study_day8_ntime24_e0 <- -1.14
    label("Day 8, nominal 24 h time effect on the intercept (ms)")
    # Table 2 'D8:H24' (THETA18) = -1.14 (RSE 246%, bootstrap 95% CI -6.42 to 4.94)

    # Table 2 reports OMEGA(1,1) = 14.0 and SIGMA(1,1) = 8.95 without saying
    # whether they are variances or SDs. They are read as SDs (ms):
    # with them, the share of observed variance carried by the individual
    # baseline, omega^2 / (omega^2 + sigma^2), is 0.71, against 0.731 for the
    # paper's IPRED-vs-observed R^2 (Figure 1); the variance reading gives
    # 0.61. The vignette repeats this check.
    etae0 ~ 196
    # Table 2 'IIV BASE' OMEGA(1,1) = 14.0 ms (SD; RSE 10%, shrinkage 1%, bootstrap 95% CI 10.9 to 16.5); variance = 14.0^2

    addSd <- 8.95
    label("Additive residual error SD on QTcF (ms)")
    # Table 2 'RUV' SIGMA(1,1) = 8.95 ms (SD; RSE 7%, shrinkage 5%, bootstrap 95% CI 7.45 to 9.97)
  })

  model({
    # COVTIME: one fixed effect per study-day x nominal-time cell.
    time_effect <-
      cov_study_day1_ntime1_e0 * (STUDY_DAY == 1) * (NTIME == 1) +
      cov_study_day1_ntime2_e0 * (STUDY_DAY == 1) * (NTIME == 2) +
      cov_study_day1_ntime4_e0 * (STUDY_DAY == 1) * (NTIME == 4) +
      cov_study_day1_ntime6_e0 * (STUDY_DAY == 1) * (NTIME == 6) +
      cov_study_day1_ntime8_e0 * (STUDY_DAY == 1) * (NTIME == 8) +
      cov_study_day3_ntime1_e0 * (STUDY_DAY == 3) * (NTIME == 1) +
      cov_study_day3_ntime2_e0 * (STUDY_DAY == 3) * (NTIME == 2) +
      cov_study_day3_ntime4_e0 * (STUDY_DAY == 3) * (NTIME == 4) +
      cov_study_day3_ntime8_e0 * (STUDY_DAY == 3) * (NTIME == 8) +
      cov_study_day8_ntime1_e0 * (STUDY_DAY == 8) * (NTIME == 1) +
      cov_study_day8_ntime2_e0 * (STUDY_DAY == 8) * (NTIME == 2) +
      cov_study_day8_ntime4_e0 * (STUDY_DAY == 8) * (NTIME == 4) +
      cov_study_day8_ntime6_e0 * (STUDY_DAY == 8) * (NTIME == 6) +
      cov_study_day8_ntime8_e0 * (STUDY_DAY == 8) * (NTIME == 8) +
      cov_study_day8_ntime24_e0 * (STUDY_DAY == 8) * (NTIME == 24)

    conc <- CP_SIMUROSERTIB_NGML
    # Equation 1: QTcF = BASE + eta + COVTIME + SLP * C.
    QTcF <- e0 + etae0 + time_effect + slope * conc
    QTcF ~ add(addSd)
  })
}
