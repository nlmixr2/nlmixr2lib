Dubois_2016_moxifloxacin_human <- function() {
  description <- paste(
    "Concentration-QT PK/PD model for moxifloxacin-induced QT-interval",
    "prolongation in HEALTHY HUMAN volunteers (Dubois 2016). This is the",
    "clinical arm of an interspecies QT comparison in which the same",
    "WinBUGS model was fitted independently to dogs, cynomolgus monkeys and",
    "humans for moxifloxacin, and to monkeys and humans for a candidate",
    "molecule (NCE05). The model (Dubois 2016 Eq. 1) describes the",
    "uncorrected QT interval as a heart-rate (QT-RR) power correction plus a",
    "24-h circadian baseline plus a LINEAR concentration-effect term:",
    "QT = QTc0 * RR^alpha + A * cos(2*pi/24 * (t - phi)) + slope * C.",
    "QTc0 is the individually corrected baseline QT at RR = 1 s, alpha the",
    "individual QT-RR correction exponent, A and phi the amplitude and",
    "acrophase of the circadian rhythm, slope the QT increase per unit",
    "plasma concentration, and C the moxifloxacin concentration at the time",
    "of each QT measurement. The model separates system-specific parameters",
    "(QTc0, alpha, A, phi) from the drug-specific parameter (slope) so that",
    "drug effects can be compared across species. PD-only: the RR interval",
    "enters through the time-varying HR covariate (RR = 60 / HR, s) and the",
    "drug driver through the time-varying CP_MOXIFLOXACIN_NM covariate; a",
    "companion 2-compartment popPK model (Dubois 2016 Tables II-III) that",
    "generates the human concentrations is reproduced in the vignette.",
    "Companion files: Dubois_2016_moxifloxacin_dog.R,",
    "Dubois_2016_moxifloxacin_monkey.R, Dubois_2016_NCE05_monkey.R,",
    "Dubois_2016_NCE05_human.R.",
    sep = " "
  )
  reference <- paste(
    "Dubois VFS, Casey DE, Chain ASY, Danhof M, Della Pasqua O.",
    "Assessment of Interspecies Differences in Drug-Induced QTc Interval",
    "Prolongation in Cynomolgus Monkeys, Dogs and Humans.",
    "Pharm Res. 2016;33(1):40-51.",
    "doi:10.1007/s11095-015-1760-9.",
    "Structural model Eq. 1; parameter estimates Table IV",
    "(Healthy subjects, moxifloxacin column).",
    sep = " "
  )
  vignette <- "Dubois_2016_qtc_interspecies"
  paper_specific_parameters <- c("lpow_rr")
  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external moxifloxacin plasma-concentration covariate)",
    concentration = paste(
      "(observation qt is the uncorrected QT interval in ms; driving",
      "covariate CP_MOXIFLOXACIN_NM is the moxifloxacin plasma concentration",
      "in nM and HR is heart rate in beats/min)"
    )
  )

  covariateData <- list(
    CP_MOXIFLOXACIN_NM = list(
      description = "Moxifloxacin plasma concentration at the time of each QT measurement, supplied as a time-varying covariate (nM). Drives the linear concentration-effect term slope * CP_MOXIFLOXACIN_NM.",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The slope is reported in ms per nM (Dubois 2016 Table IV), so no",
        "in-model unit rescaling is required. In the source the human",
        "concentrations were predicted at the QT-measurement times by a",
        "2-compartment oral popPK model (Dubois 2016 Table II 'Healthy",
        "subjects' diagram and Table III): D1 = 0.629 h zero-order",
        "absorption duration, Ka = 2.21 /h, CL = 13.4 L/h, Vc = 122 L,",
        "Vp = 55.4 L, Q = 78.4 L/h. That popPK model is reproduced in the",
        "validation vignette to generate the concentration trajectory.",
        "Reference value observed: single 400 mg oral dose gives a Cmax of",
        "10,300 nM (Dubois 2016 Table IV). Set to 0 for placebo / baseline",
        "records; the concentration-slope term then collapses to 0."
      ),
      source_name = "C (predicted moxifloxacin plasma concentration)"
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
        "beats/min, RR = 1 s and the power term equals QTc0, which is why",
        "QTc0 is the baseline QT at RR = 1 s. Time-varying: heart rate (and",
        "hence RR) changes with circadian rhythm and food intake across the",
        "24-h recording."
      ),
      source_name = "RR (measured RR interval; HR = 60 / RR[s])"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male). Shifts the baseline QTc0 by the additive sex effect cov_sexf_qtb.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Dubois 2016 Table IV reports a 'Sex effect [ms]' of 8 (95% CI",
        "5-12) for the human moxifloxacin analysis only (the preclinical",
        "cohorts and the human NCE05 cohort were male or did not estimate a",
        "sex effect). The clinical cohort was 64% male / 36% female (Table",
        "I). The effect is encoded as an additive +8 ms shift of the",
        "baseline QTc0 for females (reference = male); the female direction",
        "follows the well-established longer baseline QTc in women and the",
        "positive point estimate. See vignette Errata."
      ),
      source_name = "sex (Sex effect applied to females; SEXF = 1 female)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "mean 27 years (18-50)",
    weight_range = "not reported for the QT analysis subset",
    sex_female_pct = 36,
    race_ethnicity = NA_character_,
    disease_state = "Healthy volunteers",
    dose_range = "Single 400 mg oral moxifloxacin (positive-control arm) vs placebo",
    regions = NA_character_,
    notes = paste(
      "Positive-control arm of a two-way crossover, single-blind,",
      "randomized, placebo-controlled Phase I thorough-QT trial; 137",
      "healthy volunteers received placebo or 400 mg moxifloxacin (Dubois",
      "2016 Table IA; previously published, refs 14-15). The PK/PD QT",
      "analysis (Table IV, Healthy subjects moxifloxacin column) was",
      "conducted on n = 24 after balanced data filtering across the",
      "absorption, peak and elimination phases. 12-lead ECG measured QT,",
      "RR and HR; concentrations predicted by the 2-compartment popPK model",
      "of Table III. Cmax 10,300 nM; probability of QT prolongation >= 10 ms",
      "at Cmax = 1.0; Cp50 (concentration giving 50% probability of >= 10 ms",
      "prolongation) = 2597 nM (Dubois 2016 Table IV and Interspecies",
      "Comparison)."
    )
  )

  ini({
    # ================================================================
    # System-specific QT parameters (Dubois 2016 Eq. 1; estimates from
    # Table IV, Healthy subjects moxifloxacin column, posterior means
    # with 95% credible intervals). The WinBUGS model gives posterior
    # distributions; all parameters are estimated (none fixed).
    # RR is used in SECONDS in the QT-RR power term, so QTc0 is the QT at
    # RR = 1 s (HR = 60); the Table I unit label 'ms' for RR is a
    # typo-level inconsistency with Eq. 1, which is dimensionally sound
    # only with RR in s (see vignette Errata). This matches the
    # Cirincione 2017 mealQT QT-RR parameterisation already in the
    # package.
    # ================================================================
    lrbase_qt <- log(399)
    label("Baseline corrected QT interval QTc0 at RR = 1 s (ms)") # Table IV Healthy subjects moxifloxacin: QTc0 = 399 ms (394-403)

    lpow_rr <- log(0.40)
    label("QT-RR correction exponent alpha (unitless)") # Table IV: alpha = 0.40 (0.38-0.42)

    lamp <- log(2.4)
    label("Amplitude of the 24-h circadian QT rhythm A (ms)") # Table IV: A = 2.4 ms (1.7-2.9)

    ltacro <- log(10.0)
    label("Acrophase of the 24-h circadian QT rhythm phi; clock time of peak (h)") # Table IV: phi = 10.0 h (7.3-12.9)

    # Drug-specific parameter: linear concentration-effect slope.
    # Bare (not log-transformed) and carries an ADDITIVE eta so it is
    # compatible with the near-zero / negative slopes of the companion
    # NCE05 models (same convention as Zhou_2025_fruquintinib_QTcP).
    slope <- 0.0039
    label("Linear moxifloxacin concentration-effect slope on QT (ms/nM)") # Table IV: slope = 0.0039 ms/nM (0.0033-0.0044)

    # Additive sex effect on the baseline QTc0 (human moxifloxacin only).
    cov_sexf_rbase_qt <- 8
    label("Additive baseline QTc0 shift for females (ms)") # Table IV: Sex effect = 8 ms (5-12); applied to females, reference male

    # ================================================================
    # Between-subject variability. Dubois 2016 Table IV reports BSV as a
    # percent CV for each parameter. For the log-normal system
    # parameters omega^2 = log(1 + (CV/100)^2); for the additive-eta
    # slope the between-subject SD is CV/100 * slope so the variance is
    # (CV/100 * slope)^2.
    # ================================================================
    etalrbase_qt ~ 0.0025069 # Table IV BSV(QT0) = 5.01% -> log(1 + 0.0501^2)
    etalpow_rr ~ 0.1553785 # Table IV BSV(alpha) = 41% -> log(1 + 0.41^2)
    etalamp ~ 0.0028051 # Table IV BSV(A) = 5.3% -> log(1 + 0.053^2)
    etaltacro ~ 0.0318862 # Table IV BSV(phi) = 18% -> log(1 + 0.18^2)
    etaslope ~ 2.5568e-06 # Table IV BSV(slope) = 41% -> (0.41 * 0.0039)^2

    # ================================================================
    # Residual error: additive on the QT interval (ms).
    # ================================================================
    addSd <- 5.3
    label("Additive residual error on QT (ms)") # Table IV Residual Error = 5.3 ms (5.2-5.4)
  })

  model({
    rbase_qt <- exp(lrbase_qt + etalrbase_qt) + cov_sexf_rbase_qt * SEXF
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
      slope_i * CP_MOXIFLOXACIN_NM

    qt ~ add(addSd)
  })
}
