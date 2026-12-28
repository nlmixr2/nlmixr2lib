Durairaj_2018_palbociclib_QTcF <- function() {
  description <- paste(
    "Linear mixed-effects concentration-QTc model of the absolute QT interval",
    "with the Fridericia heart-rate correction (QTcF = QT / RR^(1/3), ms)",
    "for oral palbociclib 125 mg once daily (3 weeks on, 1 week off) given",
    "with letrozole 2.5 mg once daily to postmenopausal women with ER+/HER2-",
    "advanced breast cancer in the PALOMA-2 QTc evaluation substudy (Durairaj",
    "2018, Supplemental Digital Content 4 Table 2). QTcS = intercept at the",
    "nominal time point (0, 2, 4, 6 or 8 h) + eta + (slope + eta) *",
    "palbociclib plasma concentration; correlated random effects on intercept",
    "and slope, additive residual error. Slope 0.0355 ms per ng/mL. PD-only:",
    "the palbociclib concentration is supplied as the time-varying covariate",
    "CP_PALBOCICLIB_NGML (0 on the drug-free Day 0 baseline records). The",
    "companion files Durairaj_2018_palbociclib_QTcS (study-specific",
    "correction, the paper's primary exposure-response endpoint) and",
    "Durairaj_2018_palbociclib_QTcB (Bazett) carry the same structure.",
    sep = " "
  )
  reference <- paste(
    "Durairaj C, Ruiz-Garcia A, Gauthier ER, Huang X, Lu DR, Hoffman JT,",
    "Finn RS, Joy AA, Ettl J, Rugo HS, Zheng J, Wilner KD, Wang DD. (2018).",
    "Palbociclib has no clinically relevant effect on the QTc interval in",
    "patients with advanced breast cancer. Anti-Cancer Drugs 29(3):271-280.",
    "doi:10.1097/CAD.0000000000000589.",
    "Parameter estimates from Supplemental Digital Content 4 Table 2",
    "(http://links.lww.com/ACD/A238); model equation from Eq. (2).",
    sep = " "
  )
  vignette <- "Durairaj_2018_palbociclib_QTc"
  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external palbociclib plasma-concentration covariate)",
    concentration = "(observation QTcF is the absolute Fridericia-corrected QT interval, ms; the driving covariate CP_PALBOCICLIB_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_PALBOCICLIB_NGML = list(
      description = "Instantaneous palbociclib plasma concentration at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as (slope + etaslope) * CP_PALBOCICLIB_NGML; the slope is",
        "reported in ms/ng/mL, so no in-model rescaling. Durairaj 2018 paired",
        "each triplicate-averaged ECG with a plasma sample drawn no more than",
        "1 h apart (HPLC-MS/MS, LLOQ 1.00 ng/mL) at 0 (predose), 2, 4, 6 and",
        "8 h on Cycle 1 Day 14; Day 0 baseline ECGs were entered with a",
        "concentration of 0 (Methods 'Exposure-response analysis'). Observed",
        "steady-state Cmax after 125 mg once daily: arithmetic mean 116.6",
        "ng/mL, median 117 ng/mL, geometric mean 110.4 ng/mL (Results 'Plasma",
        "pharmacokinetics of palbociclib')."
      ),
      source_name = "Conc"
    ),
    NTIME = list(
      description = "Nominal ECG time point (h): hours after the Cycle 1 Day 14 dose, or the clock-time-matched slot on the Day 0 baseline day",
      units = "h",
      type = "categorical",
      reference_category = "0 (predose; intercept theta1)",
      notes = paste(
        "Levels 0, 2, 4, 6 and 8 h. Durairaj 2018 Eq. (2) carries one",
        "intercept per nominal time point (theta1 to theta5) to absorb the",
        "circadian drift of QTc; on the drug-free Day 0 baseline the ECGs were",
        "taken at the same clock-time slots (0, 2, 4, 6, 8 h) as on Cycle 1",
        "Day 14, so the same index applies to both days. model() bins the",
        "supplied value to the nearest scheduled level; values above 8 h take",
        "the 8 h intercept (extrapolation outside the sampled day)."
      ),
      source_name = "nominal time"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 70L,
    n_studies = 1L,
    n_observations = "320 matched PK-ECG pairs (Results 'Exposure-response analysis of ECG data')",
    age_range = "36-86 years (mean 61.2)",
    weight_range = "48.1-157 kg (mean 75.2)",
    sex_female_pct = 100,
    race_ethnicity = c(White = 81.8, Black = 2.6, Asian = 9.1, Other = 6.5),
    disease_state = paste(
      "Postmenopausal women with ER+/HER2- locoregionally recurrent or",
      "metastatic (advanced) breast cancer, first-line endocrine-based",
      "therapy (PALOMA-2). Baseline QTc > 480 ms, a history of long or",
      "short QT syndrome, Brugada syndrome, torsade de pointes, QT-prolonging",
      "comedications within 7 days or uncontrolled electrolyte disorders",
      "were exclusions (Supplemental Digital Content 1, Section 1.1)."
    ),
    dose_range = paste(
      "Palbociclib 125 mg orally once daily on Days 1-21 of each 28-day",
      "cycle with letrozole 2.5 mg orally once daily continuously; ECG and",
      "PK on Cycle 1 Day 14 (steady state)."
    ),
    regions = "Multinational (PALOMA-2; a subset of sites took part in the QTc substudy).",
    notes = paste(
      "Concentration-QTc analysis set: 70 patients of the palbociclib plus",
      "letrozole arm of the QTc evaluation substudy (77 randomized). Race",
      "and the demographic summaries are those of the 77 palbociclib-arm",
      "patients of the QTc evaluation population (Table 1); the age and",
      "weight ranges are those quoted for the 70-patient analysis set.",
      "Model fitted in R 3.2.2 (linear mixed-effects model)."
    )
  )

  ini({
    # Supplemental Digital Content 4 Table 2, QTcF column. theta1-theta5 are
    # the absolute mean QTcS without drug at nominal times 0, 2, 4, 6 and 8 h;
    # theta1 is the reference intercept and the later time points enter as
    # differences from it (printed integer estimates, so each difference
    # carries the +/- 1 ms rounding of the printed values).
    e0 <- 412
    label("Intercept: mean QTcF without drug at nominal time 0 h (ms)") # SDC4 Table 2 theta1 = 412 (95% CI 408, 416)
    cov_ntime2_e0 <- 415 - 412
    label("Shift of the intercept at nominal time 2 h relative to 0 h (ms)") # SDC4 Table 2 theta2 = 415 (411, 419) minus theta1 = 412
    cov_ntime4_e0 <- 414 - 412
    label("Shift of the intercept at nominal time 4 h relative to 0 h (ms)") # SDC4 Table 2 theta3 = 414 (410, 418) minus theta1 = 412
    cov_ntime6_e0 <- 414 - 412
    label("Shift of the intercept at nominal time 6 h relative to 0 h (ms)") # SDC4 Table 2 theta4 = 414 (410, 417) minus theta1 = 412
    cov_ntime8_e0 <- 412 - 412
    label("Shift of the intercept at nominal time 8 h relative to 0 h (ms)") # SDC4 Table 2 theta5 = 412 (408, 416) minus theta1 = 412

    slope <- 0.0355
    label("Linear palbociclib-concentration slope on QTcF (ms/(ng/mL))") # SDC4 Table 2 theta6 = 0.0355 (0.00826, 0.0628)

    # SDC4 Table 2 prints the random effects as SDs: omega1 (intercept) =
    # 15.6 ms (13.1, 18.5), omega2 (slope) = 0.100 ms/(ng/mL) (0.0807, 0.125),
    # correlation -0.270 (-0.503, -0.000402).
    # Variances are the squared SDs; covariance = correlation * SD1 * SD2.
    etae0 + etaslope ~ c(
      15.6^2,
      -0.270 * 15.6 * 0.100, 0.100^2
    )

    addSd <- 7.21
    label("Additive residual error SD on QTcF (ms)") # SDC4 Table 2 sigma = 7.21 ms (6.79, 7.66)
  })

  model({
    # Nominal time point, binned to the scheduled 0/2/4/6/8 h levels.
    ntime_bin <- 2 * round(NTIME / 2)
    nt2 <- (ntime_bin == 2)
    nt4 <- (ntime_bin == 4)
    nt6 <- (ntime_bin == 6)
    nt8 <- (ntime_bin >= 8)

    e0_i <- e0 + cov_ntime2_e0 * nt2 + cov_ntime4_e0 * nt4 + cov_ntime6_e0 * nt6 + cov_ntime8_e0 * nt8 + etae0
    slope_i <- slope + etaslope

    # Durairaj 2018 Eq. (2): QTc_ij = theta_(time j) + eta1_i + (theta6 + eta2_i) * Conc_ij + eps_ij
    QTcF <- e0_i + slope_i * CP_PALBOCICLIB_NGML
    QTcF ~ add(addSd)
  })
}
