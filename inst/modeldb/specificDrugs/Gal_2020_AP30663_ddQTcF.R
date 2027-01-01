Gal_2020_AP30663_ddQTcF <- function() {
  description <- paste(
    "Prespecified linear concentration-QTc model for the KCa2 (small",
    "conductance Ca2+-activated K+) channel inhibitor AP30663 in 47 healthy",
    "adult men given single 30-minute intravenous infusions of 1-6 mg/kg or",
    "placebo in a first-in-human single-ascending-dose study. The endpoint is",
    "the placebo-corrected change from baseline (double-delta) of the",
    "Fridericia-corrected QT interval (DeltaDeltaQTcF, ms):",
    "DeltaDeltaQTcF = e0 + slope * CP_AP30663_UGML, with slope =",
    "1.201 ms per ug/mL (Results; SE 0.431, P = 0.003) and e0 = 6.46 ms, the",
    "placebo-corrected intercept at zero concentration (the treatment effect",
    "theta1 of the prespecified model, not printed), back-solved from the",
    "Table 2 predictions at the geometric-mean Cmax of the nine dose arms.",
    "PD-only model: AP30663 plasma concentration is supplied as the",
    "time-varying covariate CP_AP30663_UGML (ug/mL); the paper characterizes",
    "the PK by noncompartmental analysis only. Typical-value model: the",
    "prespecified model's per-subject additive random effects on intercept",
    "and slope and its residual error are not reported numerically, so no",
    "etas are declared and the residual SD is fixed to zero. Companion files",
    "Gal_2020_AP30663_jptpccfb.R, Gal_2020_AP30663_tptendcfb.R and",
    "Gal_2020_AP30663_qrscfb.R carry the three QT subinterval endpoints.",
    sep = " "
  )

  reference <- paste(
    "Gal P, Klaassen ES, Bergmann KR, Saghari M, Burggraaf J, Kemme MJB,",
    "Sylvest C, Sorensen U, Bentzen BH, Grunnet M, Diness JG, Edvardsson N.",
    "(2020). First Clinical Study with AP30663 - a KCa2 Channel Inhibitor in",
    "Development for Conversion of Atrial Fibrillation.",
    "Clin Transl Sci 13(6):1336-1344. doi:10.1111/cts.12835.",
    sep = " "
  )

  vignette <- "Gal_2020_AP30663_QTc"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external AP30663 plasma-concentration covariate)",
    concentration = paste(
      "(observation QTcF is DeltaDeltaQTcF, the placebo-corrected change from",
      "baseline in the Fridericia-corrected QT interval, ms; driving covariate",
      "CP_AP30663_UGML is in ug/mL)"
    )
  )

  covariateData <- list(
    CP_AP30663_UGML = list(
      description = paste(
        "Instantaneous AP30663 plasma concentration at the time of each ECG",
        "extraction, supplied as a time-varying covariate from observed serum",
        "samples or an external PK source."
      ),
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaDeltaQTcF = e0 + slope * CP_AP30663_UGML; Gal 2020",
        "reports the slope in ms per ug/mL, so the driver is in ug/mL and no",
        "in-model unit rescaling is used. The paper's PK tables report",
        "concentrations in ng/mL (divide by 1000). Set to 0 for placebo and",
        "below the 5 ng/mL quantification limit, as the analysis did.",
        "Reference values (Table 2, geometric-mean Cmax): 3.398, 7.154,",
        "6.609, 4.428, 4.644, 7.950, 7.994, 7.941 and 10.245 ug/mL across the",
        "nine dose arms (1-6 mg/kg)."
      ),
      source_name = "AP30663 plasma concentration (C)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 47L,
    n_studies = 1L,
    age_range = "18-45 years (inclusion); mean 23.7 (SD 3.0)",
    weight_range = "mean 74.2 kg (SD 10.0); BMI 18-30 kg/m^2 (inclusion), mean 23.1",
    sex_female_pct = 0,
    race_ethnicity = NULL,
    disease_state = "Healthy adult male volunteers.",
    dose_range = paste(
      "Single 30-minute intravenous infusions of AP30663 1, 2, 1.5, 3, 4, 5",
      "or 6 mg/kg (six ascending cohorts, with 2 mg/kg given at three drug-",
      "product concentrations) or placebo (0.9% NaCl), randomised 6:2 within",
      "each cohort (5:2 in cohort 1)."
    ),
    regions = "The Netherlands (Centre for Human Drug Research, Leiden)",
    notes = paste(
      "First-in-human single-ascending-dose, double-blind, placebo-controlled",
      "phase I study, January-September 2018. 47 men in six cohorts of eight",
      "(cohort 1 had seven). 24-hour 12-lead Holter ECGs; triplicate ECGs",
      "extracted at set intervals, each drawn just before the time-matched PK",
      "sample (Table S1). QTcF = QT / RR^(1/3). Concentration-QTc fitted with",
      "the prespecified direct-effect linear model of NONMEM 7.3; the direct",
      "(no-hysteresis) assumption held except for ddQTcF and ddJp-Tpc in the",
      "4 and 5 mg/kg arms. No subject reached QTcF > 450 ms or a prolongation",
      "> 60 ms."
    )
  )

  ini({
    # Gal 2020 Results (ECG parameters): the prespecified direct-effect linear
    # model DeltaPD = theta0 + theta1*TRT + theta2*(PD_i0 - mean(PD0)) +
    # theta3*NTIM + theta4*C. For the placebo-corrected prediction (active
    # minus placebo at the same time and baseline) this reduces to
    # DeltaDeltaQTcF = theta1 + theta4 * C.

    slope <- 1.201
    label("Linear concentration-DeltaDeltaQTcF slope, theta4 (ms/(ug/mL))")
    # Results: slope 1.201 ms/(ug/mL), SE 0.431, P = 0.003.

    e0 <- 6.46
    label("Placebo-corrected DeltaDeltaQTcF intercept at zero concentration, theta1 (ms)")
    # Not printed. Back-solved from Table 2 (placebo-corrected DeltaDeltaQTcF
    # at the geometric-mean Cmax of each dose arm) with the printed slope: with
    # C in ug/mL every arm gives theta1 in [6.458, 6.469], so 6.46 reproduces
    # all nine Table 2 rows to their 0.1 ms rounding. theta1 is the active-
    # versus-placebo treatment effect of the prespecified model.

    # The prespecified model carried a per-subject additive random effect on
    # the intercept and the slope, and a residual error; none is reported
    # numerically, so no etas are declared (typical-value model) and the
    # residual SD is fixed to zero.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaDeltaQTcF; not reported in source (ms)")
  })

  model({
    # Placebo-corrected change from baseline in QTcF (ms), direct effect.
    QTcF <- e0 + slope * CP_AP30663_UGML
    QTcF ~ add(addSd)
  })
}
