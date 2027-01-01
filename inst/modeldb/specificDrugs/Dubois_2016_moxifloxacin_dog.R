Dubois_2016_moxifloxacin_dog <- function() {
  description <- paste(
    "Preclinical (dog). Concentration-QT PK/PD model for",
    "moxifloxacin-induced QT-interval prolongation in conscious telemetered",
    "dogs (Dubois 2016). This is one species arm of an interspecies QT",
    "comparison in which the same WinBUGS model was fitted independently to",
    "dogs, cynomolgus monkeys and humans for moxifloxacin, and to monkeys",
    "and humans for a candidate molecule (NCE05). The model (Dubois 2016",
    "Eq. 1) describes the uncorrected QT interval as a heart-rate (QT-RR)",
    "power correction plus a 24-h circadian baseline plus a LINEAR",
    "concentration-effect term:",
    "QT = QTc0 * RR^alpha + A * cos(2*pi/24 * (t - phi)) + slope * C.",
    "QTc0 is the individually corrected baseline QT at RR = 1 s, alpha the",
    "individual QT-RR correction exponent, A and phi the amplitude and",
    "acrophase of the circadian rhythm, slope the QT increase per unit",
    "plasma concentration, and C the moxifloxacin concentration at the time",
    "of each QT measurement. PD-only: the RR interval enters through the",
    "time-varying HR covariate (RR = 60 / HR, s) and the drug driver",
    "through the time-varying CP_MOXIFLOXACIN_NM covariate; a companion",
    "1-compartment oral popPK model (Dubois 2016 Tables II-III) that",
    "generates the dog concentrations is reproduced in the vignette.",
    "Companion files: Dubois_2016_moxifloxacin_monkey.R,",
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
    "Structural model Eq. 1; parameter estimates Table IV (Dogs,",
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
        "in-model unit rescaling is required. In the source the dog",
        "concentrations were predicted at the QT-measurement times by a",
        "1-compartment oral popPK model (Dubois 2016 Table II 'Dogs'",
        "diagram and Table III): Ka = 1.78 /h, apparent CL/F = 3.39 L/h,",
        "apparent Vc/F = 43.23 L, with per-dose-level bioavailability F.",
        "That popPK model is reproduced in the validation vignette to",
        "generate the concentration trajectory. Reference value observed:",
        "Cmax of 112,930 nM across the 3/10/30 mg/kg dose levels (Dubois",
        "2016 Table IV). Set to 0 for placebo / baseline records; the",
        "concentration-slope term then collapses to 0."
      ),
      source_name = "C (predicted moxifloxacin plasma concentration)"
    ),
    HR = list(
      description = "Dog heart rate (beats/min) at the time of each QT measurement, supplied as a time-varying covariate. The RR interval used in the QT-RR power correction is derived in model() as RR = 60 / HR (seconds).",
      units = "beats/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Dubois 2016 Eq. 1 uses the measured RR interval directly in the",
        "QT-RR power term QTc0 * RR^alpha. RR and HR are exactly",
        "interconvertible (RR[s] = 60 / HR); HR is supplied here as the",
        "registered covariate and converted in model(). At HR = 60",
        "beats/min, RR = 1 s and the power term equals QTc0. Time-varying:",
        "the authors note food intake around 4 h post dose transiently",
        "shortens QT via its effect on heart rate (and hence RR)."
      ),
      source_name = "RR (measured RR interval; HR = 60 / RR[s])"
    )
  )

  population <- list(
    species = "dog",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = NA_character_,
    sex_female_pct = 0,
    race_ethnicity = NA_character_,
    disease_state = "Conscious telemetered dogs (nonclinical safety pharmacology)",
    dose_range = "Oral moxifloxacin 0, 3, 10, 30 mg/kg",
    regions = NA_character_,
    notes = paste(
      "Conscious telemetered dogs with implanted radiotelemetry (Dubois",
      "2016 Table IA; data previously published, refs 14-15). ECG recorded",
      "continuously (QT, RR, QRS) and averaged over 24 h; concentrations",
      "predicted by the 1-compartment popPK model of Table III. Cmax",
      "112,930 nM; probability of QT prolongation >= 10 ms at Cmax = 1.0;",
      "Cp50 (concentration giving 50% probability of >= 10 ms prolongation)",
      "= 20,300 nM (Dubois 2016 Interspecies Comparison). Dogs were the",
      "least sensitive of the three species to the QT-prolonging effect of",
      "moxifloxacin."
    )
  )

  ini({
    # ================================================================
    # System-specific QT parameters (Dubois 2016 Eq. 1; estimates from
    # Table IV, Dogs moxifloxacin column, posterior means with 95%
    # credible intervals). All parameters are estimated (WinBUGS
    # posterior). RR is used in SECONDS in the QT-RR power term, so QTc0
    # is the QT at RR = 1 s (see vignette Errata on the Table I 'ms' RR
    # label).
    # ================================================================
    lrbase_qt <- log(240)
    label("Baseline corrected QT interval QTc0 at RR = 1 s (ms)") # Table IV Dogs moxifloxacin: QTc0 = 240 ms (238-242)

    lpow_rr <- log(0.28)
    label("QT-RR correction exponent alpha (unitless)") # Table IV: alpha = 0.28 (0.22-0.35)

    lamp <- log(4.6)
    label("Amplitude of the 24-h circadian QT rhythm A (ms)") # Table IV: A = 4.6 ms (3.1-7.0)

    ltacro <- log(23.1)
    label("Acrophase of the 24-h circadian QT rhythm phi; clock time of peak (h)") # Table IV: phi = 23.1 h (15.1-34.6)

    slope <- 0.00056
    label("Linear moxifloxacin concentration-effect slope on QT (ms/nM)") # Table IV: slope = 0.00056 ms/nM (0.00002-0.0014)

    # ================================================================
    # Between-subject variability. Dubois 2016 Table IV reports BSV as a
    # percent CV for each parameter: log-normal system parameters give
    # omega^2 = log(1 + (CV/100)^2); the additive-eta slope gives
    # variance (CV/100 * slope)^2.
    # ================================================================
    etalrbase_qt ~ 0.0041645 # Table IV BSV(QT0) = 6.46% -> log(1 + 0.0646^2)
    etalpow_rr ~ 0.5536552 # Table IV BSV(alpha) = 86% -> log(1 + 0.86^2)
    etalamp ~ 0.0095582 # Table IV BSV(A) = 9.8% -> log(1 + 0.098^2)
    etaltacro ~ 0.0167588 # Table IV BSV(phi) = 13% -> log(1 + 0.13^2)
    etaslope ~ 1.96e-08 # Table IV BSV(slope) = 25% -> (0.25 * 0.00056)^2

    # ================================================================
    # Residual error: additive on the QT interval (ms).
    # ================================================================
    addSd <- 9.4
    label("Additive residual error on QT (ms)") # Table IV Residual Error = 9.4 ms (9.3-9.5)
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
