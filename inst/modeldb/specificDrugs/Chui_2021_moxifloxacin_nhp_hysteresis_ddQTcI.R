Chui_2021_moxifloxacin_nhp_hysteresis_ddQTcI <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Hysteresis-adjusted linear",
    "effect-compartment concentration-DeltaDeltaQTcI pharmacodynamic",
    "model for oral moxifloxacin in conscious male cynomolgus monkeys",
    "(non-human primates, NHPs) from a double Latin square cardiovascular",
    "telemetry study (8 x 4 crossover at 0, 30, 80 and 175 mg/kg PO",
    "nonfasted; PK arm in 6 animals, n = 4 per dose level, 72 matched",
    "pairs). The paper estimated individual two-compartment oral PK",
    "models with an effect compartment (dE/dt = KEF * C - KEF * E) in",
    "NONMEM 7.4.3 to account for counter-clockwise hysteresis loops",
    "(Figure S5; observed plasma concentrations were retained for a few",
    "NHP cases showing clockwise loops) and regressed DeltaDeltaQTcI on",
    "the predicted effect-compartment concentration E:",
    "DeltaDeltaQTcI = e0 + slope * CEFFECT, with e0 = -2.7244 ms and",
    "slope = 0.0040 ms/(ng/mL) (90% CI 0.0034-0.0046; Chui 2021 Table 2).",
    "The individual PK parameters and KEF are not published in Chui 2021,",
    "so CEFFECT (ng/mL) must be supplied externally. No random effects or",
    "residual error SD are reported, so the model is typical-value only",
    "with addSd = fixed(0). Companion files",
    "Chui_2021_moxifloxacin_dog_ddQTcI.R (beagle dog direct C-QTc),",
    "Chui_2021_moxifloxacin_nhp_ddQTcI.R (cynomolgus monkey direct",
    "C-QTc), and Chui_2021_moxifloxacin_dog_hysteresis_ddQTcI.R (beagle",
    "dog hysteresis-adjusted C-QTc).",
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
    dosing = "(none; PD-only model fed by an external moxifloxacin effect-compartment concentration covariate)",
    concentration = "(observation QTcI is DeltaDeltaQTcI, the vehicle- and baseline-corrected individually rate-corrected QT interval, ms; driving covariate CEFFECT is total moxifloxacin effect-compartment concentration in ng/mL)"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Predicted total moxifloxacin concentration in the hypothetical effect compartment (E), supplied as a time-varying covariate from an external PK + effect-compartment model (or observed plasma concentration where no counter-clockwise hysteresis was present).",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives Q = SLOPE * E + INT (Chui 2021 Methods 'Hysteresis' and",
        "Table 2), where dE/dt = KEF * C - KEF * E and C is central-compartment",
        "total moxifloxacin concentration from an individual two-compartment",
        "oral PK model fitted in NONMEM 7.4.3. In a couple of NHP cases",
        "showing clockwise loops, the PK/PD hysteresis model could not be",
        "estimated and observed plasma concentrations were retained (Results",
        "'Concentration-QTc relationship'). Because Chui 2021 does not report",
        "the PK parameters or KEF values, CEFFECT must be supplied externally",
        "in ng/mL (set to 0 for pre-dose / vehicle records). Predicted",
        "threshold CEFFECT for a 10 ms DeltaDeltaQTcI increase is 3181 ng/mL",
        "(90% CI 2635-3702 ng/mL; 6.5 uM free using fu = 0.82)."
      ),
      source_name = "E (predicted effect-compartment concentration, ng/mL)"
    )
  )

  population <- list(
    species = "cynomolgus monkey (non-human primate)",
    n_subjects = 6L,
    n_studies = 1L,
    n_observations = 72L,
    age_range = "4.3-5.1 years (full telemetry cohort, N = 8)",
    weight_range = "4.0-6.5 kg (full telemetry cohort, N = 8)",
    sex_female_pct = 0,
    disease_state = "Conscious, non-naive healthy male cynomolgus monkeys surgically implanted with DSI PCT/PCTP telemetry transmitters (Lead II ECG configuration).",
    dose_range = paste(
      "Single oral doses of moxifloxacin hydrochloride suspended in 0.5%",
      "methylcellulose at 30, 80 and 175 mg/kg and vehicle (nonfasted)",
      "in an 8 x 4 double Latin square crossover (Days 1, 8, 15 and 22",
      "for telemetry, n = 8/dose; Days 29 and 36 for PK sampling in",
      "Animals 1-6, n = 4/dose; Table S1)."
    ),
    regions = "United States (Covance, Inc., Madison, WI)",
    notes = paste(
      "Same NHP PK/PD dataset as Chui_2021_moxifloxacin_nhp_ddQTcI",
      "(6 male cynomolgus monkeys from the N = 8 telemetry cohort,",
      "n = 4/dose, 72 matched pairs; baseline QTcI 307 +/- 34 ms,",
      "Table S2). Individual hysteresis plots before and after",
      "effect-compartment adjustment are shown in Figure S5."
    )
  )

  ini({
    # Chui 2021 Table 2, NHP row, column 'Intercept (ms)': -2.7244 ms.
    e0 <- -2.7244
    label("Hysteresis-adjusted effect-compartment concentration-DeltaDeltaQTcI intercept (ms)")

    # Chui 2021 Table 2, NHP row, column 'Slope (ms/ng/ml)': 0.0040
    # (90% CI 0.0034-0.0046).
    slope <- 0.0040
    label("Hysteresis-adjusted effect-compartment concentration-DeltaDeltaQTcI slope (ms/(ng/mL))")

    # Residual error SD is not numerically reported in Chui 2021; no
    # etas are declared and addSd is held at 0.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaDeltaQTcI; not reported in source (ms)")
  })

  model({
    # Chui 2021 Methods 'Hysteresis' (Q = SLOPE * E + INT) and Table 2:
    # linear relationship between predicted effect-compartment
    # concentration E (CEFFECT, ng/mL) and DeltaDeltaQTcI (ms).
    # Purely algebraic because the upstream 2-cmt PK and KEF parameters
    # are not reported in the publication.
    QTcI <- e0 + slope * CEFFECT
    QTcI ~ add(addSd)
  })
}
