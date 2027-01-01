Gal_2020_AP30663_jptpccfb <- function() {
  description <- paste(
    "Prespecified linear concentration-QT-subinterval model for the KCa2",
    "(small conductance Ca2+-activated K+) channel inhibitor AP30663 in 47",
    "healthy adult men given single 30-minute intravenous infusions of 1-6",
    "mg/kg or placebo in a first-in-human single-ascending-dose study. The",
    "endpoint is the placebo-corrected change from baseline (double-delta) of",
    "the heart-rate-corrected J-point-to-T-peak subinterval (jptpccfb, ms):",
    "jptpccfb = e0 + slope * CP_AP30663_UGML, with slope = 0.799 ms per ug/mL",
    "(Results; SE 0.327, P = 0.007) and e0 = 3.48 ms, the placebo-corrected",
    "intercept at zero concentration (the treatment effect theta1 of the",
    "prespecified model, not printed), back-solved from the Table 2",
    "predictions at the geometric-mean Cmax of the nine dose arms. The",
    "Jp-Tpc subinterval was rate-corrected as (J-point to T-peak) / RR^0.58",
    "(Methods). PD-only model: AP30663 plasma concentration is supplied as",
    "the time-varying covariate CP_AP30663_UGML (ug/mL); the paper",
    "characterizes the PK by noncompartmental analysis only. Typical-value",
    "model: the prespecified model's per-subject additive random effects on",
    "intercept and slope and its residual error are not reported numerically,",
    "so no etas are declared and the residual SD is fixed to zero. Companion",
    "files Gal_2020_AP30663_ddQTcF.R, Gal_2020_AP30663_tptendcfb.R and",
    "Gal_2020_AP30663_qrscfb.R carry the QTcF, Tp-Tend and QRS endpoints.",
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
      "(observation jptpccfb is the placebo-corrected change from baseline in",
      "the heart-rate-corrected J-point-to-T-peak subinterval, ms; driving",
      "covariate CP_AP30663_UGML is in ug/mL)"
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
        "Drives jptpccfb = e0 + slope * CP_AP30663_UGML; Gal 2020 reports the",
        "slope in ms per ug/mL, so the driver is in ug/mL and no in-model unit",
        "rescaling is used. The paper's PK tables report concentrations in",
        "ng/mL (divide by 1000). Set to 0 for placebo and below the 5 ng/mL",
        "quantification limit. Reference values (Table 2, geometric-mean",
        "Cmax): 3.398-10.245 ug/mL across the nine dose arms (1-6 mg/kg)."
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
      "phase I study, January-September 2018. QT subintervals per Johannesen",
      "et al: the QT interval was split into QRS, J-point-to-T-peak corrected",
      "for heart rate (Jp-Tpc = (J-point to T-peak) / RR^0.58) and",
      "T-peak-to-T-end (Tp-Tend). Concentration-QT fitted with the",
      "prespecified direct-effect linear model of NONMEM 7.3; counterclockwise",
      "hysteresis was suggested for ddJp-Tpc in the 4 and 5 mg/kg arms."
    )
  )

  paper_specific_compartments <- c("jptpccfb")

  ini({
    # Gal 2020 Results (ECG parameters): prespecified direct-effect linear
    # model DeltaPD = theta0 + theta1*TRT + theta2*(PD_i0 - mean(PD0)) +
    # theta3*NTIM + theta4*C; placebo-corrected prediction = theta1 + theta4*C.

    slope <- 0.799
    label("Linear concentration-Jp-Tpc slope, theta4 (ms/(ug/mL))")
    # Results: slope 0.799 ms/(ug/mL), SE 0.327, P = 0.007.

    e0 <- 3.48
    label("Placebo-corrected Jp-Tpc-change intercept at zero concentration, theta1 (ms)")
    # Not printed. Back-solved from Table 2 (placebo-corrected DeltaDeltaJp-Tpc
    # at each dose arm's geometric-mean Cmax) with the printed slope: with C in
    # ug/mL every arm gives theta1 in [3.469, 3.498], so 3.48 reproduces all
    # nine Table 2 rows to their 0.1 ms rounding.

    # Per-subject additive random effects on intercept and slope and the
    # residual error are not reported numerically; typical-value model with
    # the residual SD fixed to zero.
    addSd <- fixed(0)
    label("Additive residual error SD on the Jp-Tpc change; not reported in source (ms)")
  })

  model({
    # Placebo-corrected change from baseline in the heart-rate-corrected
    # J-point-to-T-peak subinterval (ms), direct effect.
    jptpccfb <- e0 + slope * CP_AP30663_UGML
    jptpccfb ~ add(addSd)
  })
}
