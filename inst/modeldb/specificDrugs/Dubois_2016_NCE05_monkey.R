Dubois_2016_NCE05_monkey <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Concentration-QT PK/PD model for",
    "QT-interval prolongation by the investigational candidate molecule",
    "NCE05 in conscious telemetered cynomolgus macaques (Dubois 2016). This",
    "is the prospective candidate-molecule arm of an interspecies QT",
    "comparison in which the same WinBUGS model was fitted independently to",
    "dogs, cynomolgus monkeys and humans for the reference compound",
    "moxifloxacin, and to monkeys and humans for NCE05. The model (Dubois",
    "2016 Eq. 1) describes the uncorrected QT interval as a heart-rate",
    "(QT-RR) power correction plus a 24-h circadian baseline plus a LINEAR",
    "concentration-effect term:",
    "QT = QTc0 * RR^alpha + A * cos(2*pi/24 * (t - phi)) + slope * C.",
    "QTc0 is the individually corrected baseline QT at RR = 1 s, alpha the",
    "individual QT-RR correction exponent, A and phi the amplitude and",
    "acrophase of the circadian rhythm, slope the QT increase per unit",
    "plasma concentration, and C the NCE05 concentration at the time of each",
    "QT measurement. In monkeys NCE05 produced a markedly steeper slope",
    "(0.022 ms/nM) than in humans, illustrating that interspecies",
    "differences in drug sensitivity are not systematic. PD-only: the RR",
    "interval enters through the time-varying HR covariate (RR = 60 / HR, s)",
    "and the drug driver through the time-varying CP_NCE05_NM covariate; no",
    "monkey popPK model is reported (concentrations by deconvolution), so",
    "users must supply their own concentration trajectory. Companion files:",
    "Dubois_2016_NCE05_human.R, Dubois_2016_moxifloxacin_dog.R,",
    "Dubois_2016_moxifloxacin_monkey.R, Dubois_2016_moxifloxacin_human.R.",
    sep = " "
  )
  reference <- paste(
    "Dubois VFS, Casey DE, Chain ASY, Danhof M, Della Pasqua O.",
    "Assessment of Interspecies Differences in Drug-Induced QTc Interval",
    "Prolongation in Cynomolgus Monkeys, Dogs and Humans.",
    "Pharm Res. 2016;33(1):40-51.",
    "doi:10.1007/s11095-015-1760-9.",
    "Structural model Eq. 1; parameter estimates Table IV (Monkeys,",
    "NCE05 column).",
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
        "in-model unit rescaling is required. In the source the monkey NCE05",
        "concentrations were obtained by deconvolution (WinNonlin v4.1) and",
        "NOT by a popPK model (Dubois 2016 Data Analysis). Users must supply",
        "a concentration trajectory from their own PK source. NCE05 is an",
        "undisclosed development compound, so no structure or popPK model is",
        "available. Reference value observed: Cmax of 8660 nM across the",
        "25/40 mg/kg oral dose levels (Dubois 2016 Table IV). Set to 0 for",
        "placebo / baseline records; the concentration-slope term then",
        "collapses to 0."
      ),
      source_name = "C (deconvolved NCE05 plasma concentration)"
    ),
    HR = list(
      description = "Monkey heart rate (beats/min) at the time of each QT measurement, supplied as a time-varying covariate. The RR interval used in the QT-RR power correction is derived in model() as RR = 60 / HR (seconds).",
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

  population <- list(
    species = "cynomolgus monkey",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = "2.8-6.8 kg",
    sex_female_pct = 50,
    race_ethnicity = NA_character_,
    disease_state = "Conscious telemetered cynomolgus macaques (nonclinical safety pharmacology)",
    dose_range = "Oral NCE05 0, 25, 40 mg/kg (first three of four dose levels used; 80 mg/kg excluded)",
    regions = NA_character_,
    notes = paste(
      "Conscious telemetered cynomolgus macaques (n = 6; 3 female, 3 male;",
      "2.8-6.8 kg), oral NCE05 0, 25, 40 and 80 mg/kg; only the first three",
      "dose levels (0, 25, 40 mg/kg) were used (the 80 mg/kg level excluded",
      "for clinical relevance). ECG recorded (QT) and concentrations",
      "obtained by deconvolution. No sex effect was estimated for the",
      "candidate-molecule arm (reference compound only). Cmax 8660 nM;",
      "probability of QT prolongation >= 10 ms at Cmax = 1.0; Cp50",
      "(concentration giving 50% probability of >= 10 ms prolongation) =",
      "449 nM; safety margin Cp50/Cmax = 4.5 in monkeys vs 29.1 in humans",
      "(Dubois 2016 Interspecies Comparison)."
    )
  )

  ini({
    # ================================================================
    # System-specific QT parameters (Dubois 2016 Eq. 1; estimates from
    # Table IV, Monkeys NCE05 column, posterior means with 95% credible
    # intervals). All parameters are estimated (WinBUGS posterior). RR is
    # used in SECONDS in the QT-RR power term, so QTc0 is the QT at
    # RR = 1 s (see vignette Errata on the Table I 'ms' RR label).
    # ================================================================
    lrbase_qt <- log(367)
    label("Baseline corrected QT interval QTc0 at RR = 1 s (ms)") # Table IV Monkeys NCE05: QTc0 = 367 ms (349-390)

    lpow_rr <- log(0.55)
    label("QT-RR correction exponent alpha (unitless)") # Table IV: alpha = 0.55 (0.50-0.60)

    lamp <- log(7.6)
    label("Amplitude of the 24-h circadian QT rhythm A (ms)") # Table IV: A = 7.6 ms (2.6-21)

    ltacro <- log(24)
    label("Acrophase of the 24-h circadian QT rhythm phi; clock time of peak (h)") # Table IV: phi = 24 h (20-29)

    slope <- 0.022
    label("Linear NCE05 concentration-effect slope on QT (ms/nM)") # Table IV: slope = 0.022 ms/nM (0.0097-0.041)

    # ================================================================
    # Between-subject variability (BSV reported as percent CV; log-normal
    # system parameters give omega^2 = log(1 + (CV/100)^2), the
    # additive-eta slope gives variance (CV/100 * slope)^2).
    # ================================================================
    etalrbase_qt ~ 0.0027004 # Table IV BSV(QT0) = 5.2% -> log(1 + 0.052^2)
    etalpow_rr ~ 0.0003609 # Table IV BSV(alpha) = 1.9% -> log(1 + 0.019^2)
    etalamp ~ 0.0006758 # Table IV BSV(A) = 2.6% -> log(1 + 0.026^2)
    etaltacro ~ 0.0010235 # Table IV BSV(phi) = 3.2% -> log(1 + 0.032^2)
    etaslope ~ 8.53776e-05 # Table IV BSV(slope) = 42% -> (0.42 * 0.022)^2

    # ================================================================
    # Residual error: additive on the QT interval (ms).
    # ================================================================
    addSd <- 7.4
    label("Additive residual error on QT (ms)") # Table IV Residual Error = 7.4 ms (6.8-8.1)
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
