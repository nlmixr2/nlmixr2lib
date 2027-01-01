Zhou_2022_simurosertib_QTcP <- function() {
  description <- paste(
    "Linear mixed-effects concentration-QT model with an estimated",
    "population RR correction for simurosertib (TAK-931, an oral cell",
    "division cycle 7 kinase inhibitor) in 48 adults with advanced solid",
    "tumors (Zhou 2022, the QTcP sensitivity analysis). The uncorrected QT",
    "interval (ms) is a random baseline QTcP scaled by RR (s) to the power",
    "CF = 0.406, plus an unstructured study-day by nominal-time fixed effect,",
    "plus a direct linear effect of the time-matched simurosertib plasma",
    "concentration (slope -0.00876 ms per ng/mL); additive residual error.",
    "PD-only: concentration is the covariate CP_SIMUROSERTIB_NGML and RR is",
    "a time-varying covariate in ms. Companion models:",
    "Zhou_2022_simurosertib_QTcF and Zhou_2022_simurosertib_HR.",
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
    concentration = "(observation qt is the uncorrected QT interval in ms; driving covariates CP_SIMUROSERTIB_NGML in ng/mL and RR in ms)"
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
    ),
    RR = list(
      description = "Time-matched ECG RR interval of the record.",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as (RR / 1000)^cov_rr_e0, so the baseline e0 is the QTcP at RR = 1000 ms (heart rate 60 beats/min).",
        "Zhou 2022 Figure S1 plots RR in ms (600-1000 ms range); the power term needs RR in seconds, hence the division by 1000."
      ),
      source_name = "RR"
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
    e0 <- 414
    label("Typical baseline QTcP at RR = 1000 ms on day 1 before dosing (ms)")
    # Table S4 'BASE' (THETA1) = 414 (RSE 1%, bootstrap 95% CI 406 to 422)

    cov_rr_e0 <- 0.406
    label("Population QT-RR correction factor CF: exponent of RR (s) on the baseline (unitless)")
    # Table S4 'CF' (THETA2) = 0.406 (RSE 7%, bootstrap 95% CI 0.356 to 0.462)

    slope <- -0.00876
    label("Linear slope of qt on simurosertib plasma concentration (ms/(ng/mL))")
    # Table S4 'SLP' (THETA3) = -0.00876 (RSE 63%, bootstrap 95% CI -0.0202 to 0.00232)

    # Unstructured day-by-time fixed effects COVTIME (Equation 1), relative
    # to day 1, 0 h.
    cov_study_day1_ntime1_e0 <- 1.16
    label("Day 1, nominal 1 h time effect on the intercept (ms)")
    # Table S4 'D1H1' (THETA4) = 1.16 (RSE 142%, bootstrap 95% CI -2.34 to 4.52)

    cov_study_day1_ntime2_e0 <- 0.344
    label("Day 1, nominal 2 h time effect on the intercept (ms)")
    # Table S4 'D1H2' (THETA5) = 0.344 (RSE 514%, bootstrap 95% CI -3.49 to 3.86)

    cov_study_day1_ntime4_e0 <- 3.58
    label("Day 1, nominal 4 h time effect on the intercept (ms)")
    # Table S4 'D1H4' (THETA6) = 3.58 (RSE 45%, bootstrap 95% CI 0.335 to 7.05)

    cov_study_day1_ntime6_e0 <- 2.38
    label("Day 1, nominal 6 h time effect on the intercept (ms)")
    # Table S4 'D1H6' (THETA7) = 2.38 (RSE 100%, bootstrap 95% CI -2.72 to 7.09)

    cov_study_day1_ntime8_e0 <- -0.891
    label("Day 1, nominal 8 h time effect on the intercept (ms)")
    # Table S4 'D1H8' (THETA8) = -0.891 (RSE 195%, bootstrap 95% CI -4.13 to 2.94)

    cov_study_day3_ntime1_e0 <- 1.92
    label("Day 3, nominal 1 h time effect on the intercept (ms)")
    # Table S4 'D3H1' (THETA9) = 1.92 (RSE 140%, bootstrap 95% CI -3.84 to 7.38)

    cov_study_day3_ntime2_e0 <- 0.691
    label("Day 3, nominal 2 h time effect on the intercept (ms)")
    # Table S4 'D3H2' (THETA10) = 0.691 (RSE 346%, bootstrap 95% CI -4.38 to 5.16)

    cov_study_day3_ntime4_e0 <- 5.22
    label("Day 3, nominal 4 h time effect on the intercept (ms)")
    # Table S4 'D3H4' (THETA11) = 5.22 (RSE 55%, bootstrap 95% CI -0.576 to 10.9)

    cov_study_day3_ntime8_e0 <- -0.297
    label("Day 3, nominal 8 h time effect on the intercept (ms)")
    # Table S4 'D3H8' (THETA12) = -0.297 (RSE 1027%, bootstrap 95% CI -6.13 to 6.08)

    cov_study_day8_ntime1_e0 <- 0.562
    label("Day 8, nominal 1 h time effect on the intercept (ms)")
    # Table S4 'D8H1' (THETA13) = 0.562 (RSE 438%, bootstrap 95% CI -3.89 to 6.14)

    cov_study_day8_ntime2_e0 <- -0.512
    label("Day 8, nominal 2 h time effect on the intercept (ms)")
    # Table S4 'D8H2' (THETA14) = -0.512 (RSE 516%, bootstrap 95% CI -5.33 to 5.01)

    cov_study_day8_ntime4_e0 <- 0.475
    label("Day 8, nominal 4 h time effect on the intercept (ms)")
    # Table S4 'D8H4' (THETA15) = 0.475 (RSE 613%, bootstrap 95% CI -5.27 to 6.20)

    cov_study_day8_ntime6_e0 <- -2.66
    label("Day 8, nominal 6 h time effect on the intercept (ms)")
    # Table S4 'D8H6' (THETA16) = -2.66 (RSE 118%, bootstrap 95% CI -8.71 to 3.51)

    cov_study_day8_ntime8_e0 <- -1.89
    label("Day 8, nominal 8 h time effect on the intercept (ms)")
    # Table S4 'D8H8' (THETA17) = -1.89 (RSE 144%, bootstrap 95% CI -6.98 to 4.27)

    cov_study_day8_ntime24_e0 <- -1.73
    label("Day 8, nominal 24 h time effect on the intercept (ms)")
    # Table S4 'D8H24' (THETA18) = -1.73 (RSE 144%, bootstrap 95% CI -6.38 to 3.24)

    # Table S4 reports OMEGA(1,1) = 13.8 and SIGMA(1,1) = 8.05 without saying
    # whether they are variances or SDs. They are read as SDs (ms), the
    # reading that reproduces the IPRED-vs-observed R^2 of the QTcF and HR
    # fits of the same analysis (Figures 1 and 2; see the vignette); the
    # QTcP R^2 is not printed.
    etae0 ~ 190.44
    # Table S4 'IIV BASE' OMEGA(1,1) = 13.8 ms (SD; RSE 9%, shrinkage 1%, bootstrap 95% CI 10.8 to 16.4); variance = 13.8^2

    addSd <- 8.05
    label("Additive residual error SD on qt (ms)")
    # Table S4 'RUV' SIGMA(1,1) = 8.05 ms (SD; RSE 8%, shrinkage 5%, bootstrap 95% CI 6.59 to 8.97)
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
    # Equation 3: QT = (BQTcP + eta) * RR^CF + COVTIME + SLP * C, RR in s.
    rr_s <- RR / 1000
    qt <- (e0 + etae0) * rr_s^cov_rr_e0 + time_effect + slope * conc
    qt ~ add(addSd)
  })
}
