Chui_2021_moxifloxacin_dog_ddQTcI <- function() {
  description <- paste(
    "Preclinical (beagle dog). Direct linear concentration-DeltaDeltaQTcI",
    "pharmacodynamic model for oral moxifloxacin in conscious male beagle",
    "dogs from a double Latin square cardiovascular telemetry study",
    "(8 x 4 crossover at 0, 10, 30 and 100 mg/kg PO nonfasted; PK arm in",
    "a subset of 6 animals, n = 4 per dose level, 72 matched pairs).",
    "The endpoint is vehicle- and baseline-adjusted individually",
    "heart-rate-corrected QT interval (DeltaDeltaQTcI, ms), modelled as",
    "DeltaDeltaQTcI = e0 + slope * CP_MOXIFLOXACIN_NGML with e0 = 0.2832 ms",
    "and slope = 0.0021 ms/(ng/mL) (90% CI 0.0018-0.0023; Chui 2021",
    "Table 1). Unbound slope reported using fu = 0.71 is 1.184 ms/uM free.",
    "No random effects or residual error SD are reported, so the packaged",
    "model is typical-value only with addSd = fixed(0). PD-only model:",
    "total moxifloxacin plasma concentration is supplied as a time-varying",
    "covariate. Companion files Chui_2021_moxifloxacin_nhp_ddQTcI.R",
    "(cynomolgus monkey direct C-QTc),",
    "Chui_2021_moxifloxacin_dog_hysteresis_ddQTcI.R (beagle dog",
    "hysteresis-adjusted effect-compartment C-QTc), and",
    "Chui_2021_moxifloxacin_nhp_hysteresis_ddQTcI.R (cynomolgus monkey",
    "hysteresis-adjusted effect-compartment C-QTc).",
    sep = " "
  )

  reference <- paste(
    "Chui RW, Baublits J, Chandra FA, Jones ZW, Engwall MJ, Vargas HM.",
    "Evaluation of moxifloxacin in canine and non-human primate telemetry",
    "assays: Comparison of QTc interval prolongation by timepoint and",
    "concentration-QTc analysis. Clin Transl Sci. 2021;14(6):2379-2390.",
    "doi:10.1111/cts.13103.",
    sep = " "
  )

  vignette <- "Chui_2021_moxifloxacin"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external moxifloxacin plasma-concentration covariate)",
    concentration = "(observation QTcI is DeltaDeltaQTcI, the vehicle- and baseline-corrected individually rate-corrected QT interval, ms; driving covariate CP_MOXIFLOXACIN_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_MOXIFLOXACIN_NGML = list(
      description = "Instantaneous total moxifloxacin plasma concentration paired with the telemetry ECG assessment, supplied as a time-varying covariate from observed plasma samples or an external PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaDeltaQTcI = e0 + slope * CP_MOXIFLOXACIN_NGML.",
        "Chui 2021 collected K2EDTA plasma samples predose and at ~2, 4, 8,",
        "24 and 48 h postdose in a subset of 6 telemetry dogs (n = 4/dose",
        "level, Table S1; 72 matched pairs total) during the PK phase and",
        "quantified total moxifloxacin by LC-MS/MS (Methods 'Plasma",
        "collection and exposure analysis'). Observed mean +/- SD Cmax",
        "(Table 1): 2980 +/- 405 ng/mL (Tmax 4 h) at 10 mg/kg,",
        "6730 +/- 640 ng/mL (Tmax 4 h) at 30 mg/kg and 18300 +/- 2520 ng/mL",
        "(Tmax 8 h) at 100 mg/kg. Unbound concentrations in Figure 3a used",
        "dog fu = 0.71. Set to 0 for pre-dose / vehicle records."
      ),
      source_name = "Concentration (ng/mL)"
    )
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 6L,
    n_studies = 1L,
    n_observations = 72L,
    age_range = "0.9-1.8 years (full telemetry cohort, N = 8)",
    weight_range = "9.8-12.3 kg (full telemetry cohort, N = 8)",
    sex_female_pct = 0,
    disease_state = "Conscious, non-naive healthy male beagle dogs surgically implanted with DSI PCT/PCTP telemetry transmitters (Lead II ECG configuration).",
    dose_range = paste(
      "Single oral doses of moxifloxacin hydrochloride suspended in 0.5%",
      "methylcellulose at 10, 30 and 100 mg/kg and vehicle (nonfasted)",
      "in an 8 x 4 double Latin square crossover (Days 1, 8, 15 and 22",
      "for telemetry, n = 8/dose; Days 29 and 36 for PK sampling in",
      "Animals 1-6, n = 4/dose; Table S1)."
    ),
    regions = "United States (Covance, Inc., Madison, WI)",
    notes = paste(
      "Eight male beagle dogs completed the 8 x 4 telemetry crossover;",
      "6 of the 8 (Animals 1-6, Table S1) entered the 2-day PK phase with",
      "n = 4/dose across 3 doses x 6 sampling times = 72 matched C-QTc",
      "pairs. Baseline predose control-day values pooled across N = 8",
      "dogs (Table S2, mean +/- SD [range]): QT 226 +/- 14 ms [207-242],",
      "QTcI 235 +/- 11 ms [217-245], HR 96 +/- 19 bpm [80-127]. Individual",
      "linear heart-rate correction: QTcI = QT - IACF * (HR - 75).",
      "Matched QTcI values were medians of 1-min bins over the 30 min",
      "prior to each PK sampling timepoint."
    )
  )

  ini({
    # Chui 2021 Table 1, Dog row, column 'Intercept': 0.2832 ms.
    e0 <- 0.2832
    label("Linear concentration-DeltaDeltaQTcI intercept (ms)")

    # Chui 2021 Table 1, Dog row, column 'Slope (ms/ng/ml)': 0.0021
    # (90% CI 0.0018-0.0023; p < 0.0001; unbound 1.184 ms/uM free using
    # fu = 0.71).
    slope <- 0.0021
    label("Linear concentration-DeltaDeltaQTcI slope (ms/(ng/mL))")

    # Residual error SD is not numerically reported in Chui 2021; the
    # direct C-QTc fit is an ordinary linear regression without random
    # effects, so no etas are declared and addSd is held at 0.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaDeltaQTcI; not reported in source (ms)")
  })

  model({
    # Chui 2021 Methods 'Concentration-QTc analysis' and Table 1:
    # linear regression of vehicle- and baseline-adjusted QTcI
    # (DeltaDeltaQTcI, ms) on total moxifloxacin plasma concentration
    # (ng/mL). Purely algebraic; no ODE states.
    QTcI <- e0 + slope * CP_MOXIFLOXACIN_NGML
    QTcI ~ add(addSd)
  })
}
