Dubois_2016_moxifloxacin_monkey <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Concentration-QT PK/PD model for",
    "moxifloxacin-induced QT-interval prolongation in conscious telemetered",
    "cynomolgus macaques (Dubois 2016). This is one species arm of an",
    "interspecies QT comparison in which the same WinBUGS model was fitted",
    "independently to dogs, cynomolgus monkeys and humans for moxifloxacin,",
    "and to monkeys and humans for a candidate molecule (NCE05). The model",
    "(Dubois 2016 Eq. 1) describes the uncorrected QT interval as a",
    "heart-rate (QT-RR) power correction plus a 24-h circadian baseline plus",
    "a LINEAR concentration-effect term:",
    "QT = QTc0 * RR^alpha + A * cos(2*pi/24 * (t - phi)) + slope * C.",
    "QTc0 is the individually corrected baseline QT at RR = 1 s, alpha the",
    "individual QT-RR correction exponent, A and phi the amplitude and",
    "acrophase of the circadian rhythm, slope the QT increase per unit",
    "plasma concentration, and C the moxifloxacin concentration at the time",
    "of each QT measurement. PD-only: the RR interval enters through the",
    "time-varying HR covariate (RR = 60 / HR, s) and the drug driver",
    "through the time-varying CP_MOXIFLOXACIN_NM covariate. No monkey popPK",
    "model is reported; the authors obtained monkey concentrations by",
    "deconvolution (WinNonlin), so users must supply their own concentration",
    "trajectory. Companion files: Dubois_2016_moxifloxacin_dog.R,",
    "Dubois_2016_moxifloxacin_human.R, Dubois_2016_NCE05_monkey.R,",
    "Dubois_2016_NCE05_human.R.",
    sep = " "
  )
  reference <- paste(
    "Dubois VFS, Casey DE, Chain ASY, Danhof M, Della Pasqua O.",
    "Assessment of Interspecies Differences in Drug-Induced QTc Interval",
    "Prolongation in Cynomolgus Monkeys, Dogs and Humans.",
    "Pharm Res. 2016;33(1):40-51.",
    "doi:10.1007/s11095-015-1760-9.",
    "Structural model Eq. 1; parameter estimates Table IV (Monkeys,",
    "moxifloxacin column).",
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
        "in-model unit rescaling is required. In the source the monkey",
        "concentrations were obtained by deconvolution (WinNonlin v4.1) and",
        "NOT by a popPK model, because no satisfactory individual",
        "predictions could be obtained by modelling the monkey PK data",
        "(Dubois 2016 Data Analysis, Table II 'Monkeys' = N/A). Users must",
        "therefore supply a concentration trajectory from their own PK",
        "source. Reference value observed: Cmax of 31,400 nM after the 90",
        "mg/kg oral dose (Dubois 2016 Table IV). Set to 0 for placebo /",
        "baseline records; the concentration-slope term then collapses to 0."
      ),
      source_name = "C (deconvolved moxifloxacin plasma concentration)"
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
    n_subjects = 8L,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = "2.8-6.8 kg",
    sex_female_pct = 0,
    race_ethnicity = NA_character_,
    disease_state = "Conscious telemetered cynomolgus macaques (nonclinical safety pharmacology)",
    dose_range = "Oral moxifloxacin 0 and 90 mg/kg (4-way crossover; only placebo and top dose used)",
    regions = NA_character_,
    notes = paste(
      "Conscious telemetered male cynomolgus macaques, 4-way crossover",
      "(n = 8), oral moxifloxacin 0-90 mg/kg; only the 0 and 90 mg/kg groups",
      "were used (intermediate doses unsuitable for modelling). ECG recorded",
      "continuously (QT, RR) and averaged over 24 h. Monkey concentrations",
      "obtained by deconvolution (no popPK model; Dubois 2016 Table II",
      "'Monkeys' = N/A). Cmax 31,400 nM; probability of QT prolongation",
      ">= 10 ms at Cmax = 1.0; Cp50 (concentration giving 50% probability of",
      ">= 10 ms prolongation) = 6469 nM (Dubois 2016 Interspecies",
      "Comparison)."
    )
  )

  ini({
    # ================================================================
    # System-specific QT parameters (Dubois 2016 Eq. 1; estimates from
    # Table IV, Monkeys moxifloxacin column, posterior means with 95%
    # credible intervals). All parameters are estimated (WinBUGS
    # posterior). RR is used in SECONDS in the QT-RR power term, so QTc0
    # is the QT at RR = 1 s (see vignette Errata on the Table I 'ms' RR
    # label).
    # ================================================================
    lrbase_qt <- log(341)
    label("Baseline corrected QT interval QTc0 at RR = 1 s (ms)") # Table IV Monkeys moxifloxacin: QTc0 = 341 ms (337-347)

    lpow_rr <- log(0.48)
    label("QT-RR correction exponent alpha (unitless)") # Table IV: alpha = 0.48 (0.36-0.64)

    lamp <- log(14.9)
    label("Amplitude of the 24-h circadian QT rhythm A (ms)") # Table IV: A = 14.9 ms (10.1-22.3)

    ltacro <- log(24.9)
    label("Acrophase of the 24-h circadian QT rhythm phi; clock time of peak (h)") # Table IV: phi = 24.9 h (20.6-30.2)

    slope <- 0.0016
    label("Linear moxifloxacin concentration-effect slope on QT (ms/nM)") # Table IV: slope = 0.0016 ms/nM (0.0008-0.0026)

    # ================================================================
    # Between-subject variability (BSV reported as percent CV; log-normal
    # system parameters give omega^2 = log(1 + (CV/100)^2), the
    # additive-eta slope gives variance (CV/100 * slope)^2).
    # ================================================================
    etalrbase_qt ~ 0.0029225 # Table IV BSV(QT0) = 5.41% -> log(1 + 0.0541^2)
    etalpow_rr ~ 0.2311911 # Table IV BSV(alpha) = 51% -> log(1 + 0.51^2)
    etalamp ~ 0.0107579 # Table IV BSV(A) = 10.4% -> log(1 + 0.104^2)
    etaltacro ~ 0.0038366 # Table IV BSV(phi) = 6.2% -> log(1 + 0.062^2)
    etaslope ~ 3.31776e-07 # Table IV BSV(slope) = 36% -> (0.36 * 0.0016)^2

    # ================================================================
    # Residual error: additive on the QT interval (ms).
    # ================================================================
    addSd <- 10.0
    label("Additive residual error on QT (ms)") # Table IV Residual Error = 10.0 ms (9.8-10.3)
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
      slope_i * CP_MOXIFLOXACIN_NM

    qt ~ add(addSd)
  })
}
