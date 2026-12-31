Dubois_2016_NCE05_human <- function() {
  description <- paste(
    "Concentration-QT PK/PD model for QT-interval prolongation by the",
    "investigational candidate molecule NCE05 in HEALTHY HUMAN volunteers",
    "(Dubois 2016). This is the clinical candidate-molecule arm of an",
    "interspecies QT comparison in which the same WinBUGS model was fitted",
    "independently to dogs, cynomolgus monkeys and humans for the reference",
    "compound moxifloxacin, and to monkeys and humans for NCE05. The model",
    "(Dubois 2016 Eq. 1) describes the uncorrected QT interval as a",
    "heart-rate (QT-RR) power correction plus a 24-h circadian baseline plus",
    "a LINEAR concentration-effect term:",
    "QT = QTc0 * RR^alpha + A * cos(2*pi/24 * (t - phi)) + slope * C.",
    "QTc0 is the individually corrected baseline QT at RR = 1 s, alpha the",
    "individual QT-RR correction exponent, A and phi the amplitude and",
    "acrophase of the circadian rhythm, slope the QT increase per unit",
    "plasma concentration, and C the NCE05 concentration at the time of each",
    "QT measurement. In humans the NCE05 slope (0.0052 ms/nM) was NOT",
    "significantly different from zero (95% CI -0.0048 to 0.016) and no QT",
    "increase was seen across the observed concentration range: this is a",
    "genuine negative result, packaged as reported. PD-only: the RR interval",
    "enters through the time-varying HR covariate (RR = 60 / HR, s) and the",
    "drug driver through the time-varying CP_NCE05_NM covariate; no popPK",
    "model is reported (concentrations by deconvolution), so users must",
    "supply their own concentration trajectory. Companion files:",
    "Dubois_2016_NCE05_monkey.R, Dubois_2016_moxifloxacin_dog.R,",
    "Dubois_2016_moxifloxacin_monkey.R, Dubois_2016_moxifloxacin_human.R.",
    sep = " "
  )
  reference <- paste(
    "Dubois VFS, Casey DE, Chain ASY, Danhof M, Della Pasqua O.",
    "Assessment of Interspecies Differences in Drug-Induced QTc Interval",
    "Prolongation in Cynomolgus Monkeys, Dogs and Humans.",
    "Pharm Res. 2016;33(1):40-51.",
    "doi:10.1007/s11095-015-1760-9.",
    "Structural model Eq. 1; parameter estimates Table IV (Healthy",
    "subjects, NCE05 column).",
    sep = " "
  )
  vignette <- "Dubois_2016_qtc_interspecies"
  paper_specific_parameters <- c("lpow_rr")
  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external NCE05 plasma-concentration covariate)",
    concentration = paste(
      "(observation qt is the uncorrected QT interval in ms; driving",
      "covariate CP_NCE05_NM is the NCE05 plasma concentration in nM and HR",
      "is heart rate in beats/min)"
    )
  )

  covariateData <- list(
    CP_NCE05_NM = list(
      description = "NCE05 (investigational candidate molecule) plasma concentration at the time of each QT measurement, supplied as a time-varying covariate (nM). Drives the linear concentration-effect term slope * CP_NCE05_NM.",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The slope is reported in ms per nM (Dubois 2016 Table IV), so no",
        "in-model unit rescaling is required. In the source the human NCE05",
        "concentrations were obtained by deconvolution (WinNonlin v4.1) and",
        "NOT by a popPK model (Dubois 2016 Data Analysis). Users must supply",
        "a concentration trajectory from their own PK source. The 1 mg dose",
        "group gave concentrations close to the LLOQ and was set to zero and",
        "treated as placebo (Dubois 2016 Limitations). Reference value",
        "observed: Cmax of 101 nM (Dubois 2016 Table IV), far below the",
        "monkey exposure (an 86-fold species difference in peak",
        "concentration). Set to 0 for placebo / baseline records; the",
        "concentration-slope term then collapses to 0."
      ),
      source_name = "C (deconvolved NCE05 plasma concentration)"
    ),
    HR = list(
      description = "Subject heart rate (beats/min) at the time of each QT measurement, supplied as a time-varying covariate. The RR interval used in the QT-RR power correction is derived in model() as RR = 60 / HR (seconds).",
      units = "beats/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Dubois 2016 Eq. 1 uses the measured RR interval directly in the",
        "QT-RR power term QTc0 * RR^alpha. RR and HR are exactly",
        "interconvertible (RR[s] = 60 / HR); HR is supplied here as the",
        "registered covariate and converted in model(). At HR = 60",
        "beats/min, RR = 1 s and the power term equals QTc0. Time-varying."
      ),
      source_name = "RR (measured RR interval; HR = 60 / RR[s])"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight, recorded as a demographic covariate for the human NCE05 cohort (Dubois 2016 Table IB) but not retained as an effect in the final QT model.",
      units = "kg",
      type = "continuous",
      notes = "Listed as a demographic covariate in Table IB; no weight effect on any QT parameter is reported, so it is documented here rather than in covariateData."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = NA_character_,
    sex_female_pct = 0,
    race_ethnicity = NA_character_,
    disease_state = "Healthy volunteers",
    dose_range = "Single ascending oral NCE05 1, 4, 14, 30 mg (1 mg set to zero and treated as placebo)",
    regions = NA_character_,
    notes = paste(
      "Phase I, first-time-in-human, randomized, double-blind,",
      "placebo-controlled, parallel-group, single-ascending-dose study in",
      "healthy male volunteers (n = 24) at 1, 4, 14 and 30 mg NCE05 (Dubois",
      "2016 Table IB). ECG measured QT and RR; concentrations obtained by",
      "deconvolution. The 1 mg arm, near the LLOQ, was set to zero and used",
      "as baseline/placebo. Cmax 101 nM; probability of QT prolongation",
      ">= 10 ms at Cmax = 0 (no measurable QT effect); the slope was not",
      "significantly different from zero. Cp50 = 2910 nM (extrapolated by",
      "linear regression far above the observed range); safety margin",
      "Cp50/Cmax = 29.1 in humans vs 4.5 in monkeys (Dubois 2016",
      "Interspecies Comparison)."
    )
  )

  ini({
    # ================================================================
    # System-specific QT parameters (Dubois 2016 Eq. 1; estimates from
    # Table IV, Healthy subjects NCE05 column, posterior means with 95%
    # credible intervals). All parameters are estimated (WinBUGS
    # posterior). RR is used in SECONDS in the QT-RR power term, so QTc0
    # is the QT at RR = 1 s (see vignette Errata on the Table I 'ms' RR
    # label).
    # ================================================================
    lrbase_qt <- log(378)
    label("Baseline corrected QT interval QTc0 at RR = 1 s (ms)") # Table IV Healthy subjects NCE05: QTc0 = 378 ms (373-383)

    lpow_rr <- log(0.26)
    label("QT-RR correction exponent alpha (unitless)") # Table IV: alpha = 0.26 (0.23-0.31)

    lamp <- log(4.2)
    label("Amplitude of the 24-h circadian QT rhythm A (ms)") # Table IV: A = 4.2 ms (2.6-5.8)

    ltacro <- log(8.1)
    label("Acrophase of the 24-h circadian QT rhythm phi; clock time of peak (h)") # Table IV: phi = 8.1 h (5.2-11)

    # Slope NOT significantly different from zero (95% CI spans zero);
    # kept as the reported point estimate. The additive eta encoding
    # allows the negative-capable distribution implied by the CI.
    slope <- 0.0052
    label("Linear NCE05 concentration-effect slope on QT; NOT significant (ms/nM)") # Table IV: slope = 0.0052 ms/nM (-0.0048 to 0.016)

    # ================================================================
    # Between-subject variability (BSV reported as percent CV; log-normal
    # system parameters give omega^2 = log(1 + (CV/100)^2), the
    # additive-eta slope gives variance (CV/100 * slope)^2).
    # ================================================================
    etalrbase_qt ~ 0.0027004 # Table IV BSV(QT0) = 5.2% -> log(1 + 0.052^2)
    etalpow_rr ~ 0.0354637 # Table IV BSV(alpha) = 19% -> log(1 + 0.19^2)
    etalamp ~ 0.0067015 # Table IV BSV(A) = 8.2% -> log(1 + 0.082^2)
    etaltacro ~ 0.0252778 # Table IV BSV(phi) = 16% -> log(1 + 0.16^2)
    etaslope ~ 3.70178e-06 # Table IV BSV(slope) = 37% -> (0.37 * 0.0052)^2

    # ================================================================
    # Residual error: additive on the QT interval (ms).
    # ================================================================
    addSd <- 16
    label("Additive residual error on QT (ms)") # Table IV Residual Error = 16 ms (13-19)
  })

  model({
    rbase_qt <- exp(lrbase_qt + etalrbase_qt)
    pow_rr <- exp(lpow_rr + etalpow_rr)
    amp <- exp(lamp + etalamp)
    tacro <- exp(ltacro + etaltacro)
    slope_i <- slope + etaslope

    # RR interval in seconds from the heart-rate covariate.
    rr <- 60 / HR

    # Dubois 2016 Eq. 1: QT-RR power correction + 24-h circadian baseline
    # + linear concentration-effect term. t is clock time (h); phi
    # (tacro) is the clock time at which the circadian rhythm peaks.
    qt <- rbase_qt * rr^pow_rr +
      amp * cos(2 * pi * (t - tacro) / 24) +
      slope_i * CP_NCE05_NM

    qt ~ add(addSd)
  })
}
