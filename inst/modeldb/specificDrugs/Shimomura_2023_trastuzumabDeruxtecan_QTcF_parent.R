Shimomura_2023_trastuzumabDeruxtecan_QTcF_parent <- function() {
  description <- paste(
    "Concentration-DeltaQTcF linear mixed-effects PD model for the anti-HER2",
    "antibody-drug conjugate trastuzumab deruxtecan (T-DXd, DS-8201a) in",
    "49 Japanese women with heavily pretreated HER2-positive or HER2-low",
    "unresectable/metastatic breast cancer receiving 6.4 mg/kg IV every",
    "3 weeks (phase 1 study DS8201-A-J102, NCT03366428). The endpoint is",
    "the change from time-matched baseline in the Fridericia-corrected QT",
    "interval (DeltaQTcF, ms); there is no placebo arm. Typical-value",
    "structure: DeltaQTcF = e0 + slope * CP_TRASTUZUMAB_DERUXTECAN_UGML,",
    "the population regression line printed in the Figure 2a legend",
    "(-5.34 + 0.044 x concentration, intact T-DXd serum concentration in",
    "ug/mL). The authors' equation also carries a centered baseline-QTcF",
    "term theta2 * (QTc_i0 - QTc0), which vanishes at the mean baseline;",
    "neither theta2 nor the mean baseline is printed, so the model is the",
    "line at the mean baseline. Random effects on intercept and slope and",
    "the residual error are not reported, so the model is typical-value",
    "only. PD-only model: the intact T-DXd serum concentration is supplied",
    "as a time-varying covariate; Yin_2021_trastuzumabDeruxtecan.R returns",
    "Cc in ug/mL and can generate it. Companion file:",
    "Shimomura_2023_trastuzumabDeruxtecan_QTcF_DXd.R (released payload DXd).",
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
    dosing = "(none; PD-only model fed by an external intact trastuzumab deruxtecan serum-concentration covariate)",
    concentration = "(observation QTcF is DeltaQTcF, the change from time-matched baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_TRASTUZUMAB_DERUXTECAN_UGML is in ug/mL)"
  )

  covariateData <- list(
    CP_TRASTUZUMAB_DERUXTECAN_UGML = list(
      description = "Instantaneous serum concentration of intact trastuzumab deruxtecan (the conjugated antibody-drug conjugate, not total anti-HER2 antibody and not released DXd) at the time of each ECG, supplied as a time-varying covariate from observed samples or an upstream PK source.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaQTcF = e0 + slope * CP_TRASTUZUMAB_DERUXTECAN_UGML.",
        "Shimomura 2023 regressed on the observed serum concentration drawn",
        "within 10 min after each ECG on days 1, 8 and 15 of cycles 1 and 3",
        "(Methods 'Pharmacokinetic assessments'); Figure 2a spans 0 to",
        "about 225 ug/mL. Mean (SD) Cmax 179 (112) ug/mL in cycle 1 and",
        "154 (23.3) ug/mL in cycle 3 after 6.4 mg/kg (Table 2)."
      ),
      source_name = "C(T-DXd)it; 'DS-8201a' in the Figure 2a legend"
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
        "theta2 nor QTc0 is printed. The Figure 2a legend line is the",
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
      "for prohibited QT-prolonging comedication). Triplicate 12-lead ECGs",
      "read centrally, cycles 1-3; QTcF baseline-adjusted with a",
      "time-matched baseline. Linear mixed-effects model fitted in SAS 9.3+",
      "(Shimomura 2023 Methods and Results 'QTc interval'; Table 1)."
    )
  )

  ini({
    # Shimomura 2023 Figure 2 legend, panel (a): 'DeltaQTcF, DS-8201a =
    # -5.34 + 0.044 x concentration'. The legend's concentration is the
    # Figure 2a x-axis 'Serum Concentration (ug/mL)'.
    e0 <- -5.34
    label("Population intercept of DeltaQTcF at zero T-DXd concentration and mean baseline QTcF (ms)")

    slope <- 0.044
    label("Linear intact T-DXd concentration-DeltaQTcF slope (ms/(ug/mL))")

    # The intercept and slope random effects (eta0i, eta1i) and the
    # residual error of the Methods equation are not reported numerically.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaQTcF; not reported in source (ms)")
  })

  model({
    # Shimomura 2023 Methods equation, DeltaQTcF_it = (theta0 + eta0i) +
    # (theta1 + eta1i) * C_it + theta2 * (QTc_i=0 - QTc0), at the mean
    # baseline (centered term = 0) and without the unreported random
    # effects: the Figure 2a population line.
    QTcF <- e0 + slope * CP_TRASTUZUMAB_DERUXTECAN_UGML
    QTcF ~ add(addSd)
  })
}
