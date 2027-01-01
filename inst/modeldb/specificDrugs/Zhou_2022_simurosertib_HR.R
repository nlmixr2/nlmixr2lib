Zhou_2022_simurosertib_HR <- function() {
  description <- paste(
    "Linear mixed-effects concentration-heart-rate model for simurosertib",
    "(TAK-931, an oral cell division cycle 7 kinase inhibitor) in 48 adults",
    "with advanced solid tumors from two phase 1/2 studies (Zhou 2022). Heart",
    "rate (beats/min) is a random baseline plus an unstructured study-day by",
    "nominal-time fixed effect plus a direct linear effect of the",
    "time-matched simurosertib plasma concentration (slope 0.0147 beats/min",
    "per ng/mL); additive residual error. PD-only: concentration is the",
    "covariate CP_SIMUROSERTIB_NGML. Companion models:",
    "Zhou_2022_simurosertib_QTcF and Zhou_2022_simurosertib_QTcP.",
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
    concentration = "(observation hr is the absolute heart rate in beats/min; driving covariate CP_SIMUROSERTIB_NGML is in ng/mL)"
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
    e0 <- 77.5
    label("Typical baseline hr on day 1 before dosing (beats/min)")
    # Table S3 'BASE' (THETA1) = 77.5 (RSE 3%, bootstrap 95% CI 73.5 to 81.7)

    slope <- 0.0147
    label("Linear slope of hr on simurosertib plasma concentration (beats/min/(ng/mL))")
    # Table S3 'SLP' (THETA3) = 0.0147 (RSE 26%, bootstrap 95% CI 0.00629 to 0.0226)

    # Unstructured day-by-time fixed effects COVTIME (Equation 1), relative
    # to day 1, 0 h.
    cov_study_day1_ntime1_e0 <- -4.02
    label("Day 1, nominal 1 h time effect on the intercept (beats/min)")
    # Table S3 'D1H1' (THETA4) = -4.02 (RSE 26%, bootstrap 95% CI -5.99 to -1.81)

    cov_study_day1_ntime2_e0 <- -1.32
    label("Day 1, nominal 2 h time effect on the intercept (beats/min)")
    # Table S3 'D1H2' (THETA5) = -1.32 (RSE 105%, bootstrap 95% CI -4.21 to 1.67)

    cov_study_day1_ntime4_e0 <- 0.954
    label("Day 1, nominal 4 h time effect on the intercept (beats/min)")
    # Table S3 'D1H4' (THETA6) = 0.954 (RSE 117%, bootstrap 95% CI -1.29 to 3.15)

    cov_study_day1_ntime6_e0 <- 5.06
    label("Day 1, nominal 6 h time effect on the intercept (beats/min)")
    # Table S3 'D1H6' (THETA7) = 5.06 (RSE 33%, bootstrap 95% CI 1.70 to 8.19)

    cov_study_day1_ntime8_e0 <- 6.79
    label("Day 1, nominal 8 h time effect on the intercept (beats/min)")
    # Table S3 'D1H8' (THETA8) = 6.79 (RSE 20%, bootstrap 95% CI 4.08 to 9.40)

    cov_study_day3_ntime1_e0 <- -3.67
    label("Day 3, nominal 1 h time effect on the intercept (beats/min)")
    # Table S3 'D3H1' (THETA9) = -3.67 (RSE 55%, bootstrap 95% CI -7.94 to 0.137)

    cov_study_day3_ntime2_e0 <- -2.83
    label("Day 3, nominal 2 h time effect on the intercept (beats/min)")
    # Table S3 'D3H2' (THETA10) = -2.83 (RSE 68%, bootstrap 95% CI -6.87 to 0.893)

    cov_study_day3_ntime4_e0 <- -1.22
    label("Day 3, nominal 4 h time effect on the intercept (beats/min)")
    # Table S3 'D3H4' (THETA11) = -1.22 (RSE 144%, bootstrap 95% CI -4.83 to 2.13)

    cov_study_day3_ntime8_e0 <- 6.38
    label("Day 3, nominal 8 h time effect on the intercept (beats/min)")
    # Table S3 'D3H8' (THETA12) = 6.38 (RSE 35%, bootstrap 95% CI 1.68 to 10.4)

    cov_study_day8_ntime1_e0 <- -4.11
    label("Day 8, nominal 1 h time effect on the intercept (beats/min)")
    # Table S3 'D8H1' (THETA13) = -4.11 (RSE 38%, bootstrap 95% CI -7.21 to -0.824)

    cov_study_day8_ntime2_e0 <- -2.74
    label("Day 8, nominal 2 h time effect on the intercept (beats/min)")
    # Table S3 'D8H2' (THETA14) = -2.74 (RSE 63%, bootstrap 95% CI -6.31 to 0.779)

    cov_study_day8_ntime4_e0 <- -0.150
    label("Day 8, nominal 4 h time effect on the intercept (beats/min)")
    # Table S3 'D8H4' (THETA15) = -0.150 (RSE 938%, bootstrap 95% CI -2.91 to 2.56)

    cov_study_day8_ntime6_e0 <- -0.221
    label("Day 8, nominal 6 h time effect on the intercept (beats/min)")
    # Table S3 'D8H6' (THETA16) = -0.221 (RSE 842%, bootstrap 95% CI -3.94 to 3.69)

    cov_study_day8_ntime8_e0 <- 2.63
    label("Day 8, nominal 8 h time effect on the intercept (beats/min)")
    # Table S3 'D8H8' (THETA17) = 2.63 (RSE 89%, bootstrap 95% CI -2.44 to 7.53)

    cov_study_day8_ntime24_e0 <- -1.59
    label("Day 8, nominal 24 h time effect on the intercept (beats/min)")
    # Table S3 'D8H24' (THETA18) = -1.59 (RSE 94%, bootstrap 95% CI -4.67 to 1.42)

    # Table S3 reports OMEGA(1,1) = 13.8 and SIGMA(1,1) = 5.94 without saying
    # whether they are variances or SDs. They are read as SDs (beats/min):
    # with them, the share of observed variance carried by the individual
    # baseline, omega^2 / (omega^2 + sigma^2), is 0.84, against 0.859 for the
    # paper's IPRED-vs-observed R^2 (Figure 2); the variance reading gives
    # 0.70. The vignette repeats this check.
    etae0 ~ 190.44
    # Table S3 'IIV BASE' OMEGA(1,1) = 13.8 beats/min (SD; RSE 10%, shrinkage <1%, bootstrap 95% CI 11.0 to 16.2); variance = 13.8^2

    addSd <- 5.94
    label("Additive residual error SD on hr (beats/min)")
    # Table S3 'RUV' SIGMA(1,1) = 5.94 beats/min (SD; RSE 7%, shrinkage 5%, bootstrap 95% CI 4.93 to 6.67)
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
    # Equation 1: HR = BASE + eta + COVTIME + SLP * C.
    hr <- e0 + etae0 + time_effect + slope * conc
    hr ~ add(addSd)
  })
}
