Shimomura_2023_trastuzumabDeruxtecan_QTcF_DXd <- function() {
  description <- paste(
    "Concentration-DeltaQTcF linear mixed-effects PD model for DXd",
    "(MAAA-1181a), the topoisomerase I inhibitor payload released from the",
    "anti-HER2 antibody-drug conjugate trastuzumab deruxtecan (T-DXd), in",
    "49 Japanese women with heavily pretreated HER2-positive or HER2-low",
    "unresectable/metastatic breast cancer receiving T-DXd 6.4 mg/kg IV",
    "every 3 weeks (phase 1 study DS8201-A-J102, NCT03366428). The endpoint",
    "is the change from time-matched baseline in the Fridericia-corrected",
    "QT interval (DeltaQTcF, ms); there is no placebo arm. Typical-value",
    "structure: DeltaQTcF = e0 + slope * CP_DXD_NGML, the population",
    "regression line printed in the Figure 2b legend (-4.94 + 0.65 x",
    "concentration, DXd serum concentration in ng/mL). The authors'",
    "equation also carries a centered baseline-QTcF term theta2 *",
    "(QTc_i0 - QTc0), which vanishes at the mean baseline; neither theta2",
    "nor the mean baseline is printed, so the model is the line at the",
    "mean baseline. Random effects on intercept and slope and the residual",
    "error are not reported, so the model is typical-value only. PD-only",
    "model: the DXd serum concentration is supplied as a time-varying",
    "covariate (no DXd PK model for T-DXd is in the registry). Companion",
    "file: Shimomura_2023_trastuzumabDeruxtecan_QTcF_parent.R (intact",
    "T-DXd).",
    sep = " "
  )

  reference <- paste(
    "Shimomura A, Takano T, Takahashi S, Sagara Y, Watanabe J, Tokunaga E,",
    "Shinkai T, Kamio T, Kikumori K, Kamiyama E, Fujisaki Y, Saotome D,",
    "Yamashita T. Effect of Trastuzumab Deruxtecan on",
    "QT/QTc Interval and Pharmacokinetics in HER2-Positive or HER2-Low",
    "Metastatic/Unresectable Breast Cancer. Clin Pharmacol Ther.",
    "2023;113(1):160-169. doi:10.1002/cpt.2757.",
    sep = " "
  )

  vignette <- "Shimomura_2023_trastuzumabDeruxtecan_QTc"

  units <- list(
    time = "day",
    dosing = "(none; PD-only model fed by an external DXd serum-concentration covariate)",
    concentration = "(observation QTcF is DeltaQTcF, the change from time-matched baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_DXD_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_DXD_NGML = list(
      description = "Instantaneous serum concentration of unconjugated (released) DXd, the topoisomerase I inhibitor payload of deruxtecan-based antibody-drug conjugates, at the time of each ECG, supplied as a time-varying covariate from observed samples or an upstream PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaQTcF = e0 + slope * CP_DXD_NGML. Shimomura 2023",
        "regressed on the observed serum concentration drawn within 10 min",
        "after each ECG on days 1, 8 and 15 of cycles 1 and 3 (Methods",
        "'Pharmacokinetic assessments'); Figure 2b spans 0 to about",
        "24 ng/mL. Mean (SD) Cmax 12.6 (4.49) ng/mL in cycle 1 and",
        "9.6 (3.89) ng/mL in cycle 3 after T-DXd 6.4 mg/kg (Table 2)."
      ),
      source_name = "C(DXd)it; 'MAAA-1181a' in the Figure 2b legend"
    )
  )

  covariatesDataExcluded <- list(
    QTC_BL = list(
      description = "Patient's baseline Fridericia-corrected QT interval (QTc_i=0).",
      units = "ms",
      type = "continuous",
      notes = paste(
        "Part of the authors' model as the centered fixed-effect term",
        "theta2 * (QTc_i=0 - QTc0), with QTc0 the overall mean baseline",
        "(Methods 'Baseline-adjusted QTc interval calculation'), but neither",
        "theta2 nor QTc0 is printed. The Figure 2b legend line is the",
        "prediction at the mean baseline, where the term is zero, so this",
        "model omits it."
      )
    ),
    NTIME = list(
      description = "Measurement time (nominal ECG time point) as a fixed factor.",
      units = "(categorical)",
      type = "categorical",
      notes = paste(
        "The Table 3 footnote states that its estimates come from a model in",
        "which 'measurement time is a fixed factor'; the Methods equation",
        "and the Figure 2 legend line have no time term, and no time-factor",
        "estimates are printed. Not encoded."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 49L,
    n_studies = 1L,
    age_range = "31-79 years (median 56; 25.5% >= 65 years)",
    weight_range = "not reported",
    sex_female_pct = 100,
    race_ethnicity = "Japanese (all seven study sites in Japan)",
    disease_state = paste(
      "Heavily pretreated HER2-expressing (IHC >= 1+ and/or ISH-positive)",
      "unresectable or metastatic breast cancer: 47 of 51 enrolled patients",
      "HER2-low (IHC 1+ or IHC 2+/ISH-negative, -equivocal or -missing) and",
      "4 HER2-positive; ECOG 0-1, LVEF >= 50%, screening QTcF <= 450 ms;",
      "all had prior anthracyclines and 78.4% >= 5 prior regimens."
    ),
    dose_range = "Trastuzumab deruxtecan 6.4 mg/kg IV on day 1 of each 21-day cycle.",
    regions = "Japan",
    notes = paste(
      "Cardiac Safety Analysis Set of 49 patients (51 enrolled; 2 excluded",
      "for prohibited QT-prolonging comedication). See",
      "Shimomura_2023_trastuzumabDeruxtecan_QTcF_parent.R for the study",
      "description."
    )
  )

  ini({
    # Shimomura 2023 Figure 2 legend, panel (b): 'DeltaQTcF, MAAA-1181a =
    # -4.94 + 0.65 x concentration'. The legend's concentration is the
    # Figure 2b x-axis 'Serum Concentration (ng/mL)'.
    e0 <- -4.94
    label("Population intercept of DeltaQTcF at zero DXd concentration and mean baseline QTcF (ms)")

    slope <- 0.65
    label("Linear DXd concentration-DeltaQTcF slope (ms/(ng/mL))")

    # The intercept and slope random effects (eta0i, eta1i) and the
    # residual error of the Methods equation are not reported numerically.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaQTcF; not reported in source (ms)")
  })

  model({
    # Shimomura 2023 Methods equation at the mean baseline (centered term
    # = 0) and without the unreported random effects: the Figure 2b
    # population line.
    QTcF <- e0 + slope * CP_DXD_NGML
    QTcF ~ add(addSd)
  })
}
