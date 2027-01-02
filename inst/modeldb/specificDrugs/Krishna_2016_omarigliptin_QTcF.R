Krishna_2016_omarigliptin_QTcF <- function() {
  description <- paste(
    "Linear mixed-effects concentration-QTc model for the once-weekly",
    "dipeptidyl peptidase-4 inhibitor omarigliptin in healthy male subjects",
    "of the first-in-human single ascending dose study (single oral doses",
    "of 0.5-400 mg or placebo; Krishna 2016). The endpoint is the absolute",
    "Fridericia-corrected QT interval (QTcF, ms; average of triplicate",
    "ECGs) regressed on the time-matched omarigliptin plasma concentration:",
    "QTcF = 393.76 + 0.280 * C, with C in umol/L (slope 95% CI -0.25 to",
    "0.81 ms per umol/L, P = 0.3, not significant). The random effects and",
    "residual SD are not reported and are encoded as fixed(0), so the",
    "model returns typical-value predictions. PD-only model: the",
    "omarigliptin plasma concentration is supplied as the time-varying",
    "covariate CP_OMARIGLIPTIN_NM (nmol/L, divided by 1000 inside the",
    "model); placebo records carry 0. The companion DPP-4 inhibition model",
    "from the same study is Krishna_2016_omarigliptin_dpp4.",
    sep = " "
  )

  reference <- paste(
    "Krishna R, Addy C, Tatosian D, Glasgow XS, Gendrano IN 3rd, Robberechts",
    "M, Haazen W, de Hoon JN, Depre M, Martucci A, Peng JZ, Johnson-Levonas AO,",
    "Wagner JA,",
    "Stoch SA. Pharmacokinetics and pharmacodynamics of omarigliptin, a",
    "once-weekly dipeptidyl peptidase-4 (DPP-4) inhibitor, after single and",
    "multiple doses in healthy subjects. J Clin Pharmacol.",
    "2016;56(12):1528-1537. doi:10.1002/jcph.773. PMCID: PMC5111764.",
    sep = " "
  )

  vignette <- "Krishna_2016_omarigliptin"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external omarigliptin plasma-concentration covariate)",
    concentration = "(observation QTcF is the ABSOLUTE Fridericia-corrected QT interval in ms, not a change from baseline; driving covariate CP_OMARIGLIPTIN_NM is in nmol/L)"
  )

  covariateData <- list(
    CP_OMARIGLIPTIN_NM = list(
      description = "Instantaneous omarigliptin (parent) plasma concentration at the time of each ECG triplicate, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "nmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. The published slope is in ms per umol/L (Figure 4 caption, Discussion 'slope of 0.3 ms/uM'), so model() converts with conc_um = CP_OMARIGLIPTIN_NM / 1000.",
        "The Figure 4 x-axis label prints 'mM'; the caption, the Discussion (2.8 ms at a Cmax of 10 uM) and Table 1 (400 mg Cmax 9290 nM) show the axis is umol/L.",
        "In Krishna 2016 this was the time-matched observed plasma concentration (Methods 'ECG Analysis and PK/QTc Relationships').",
        "Placebo records carry 0 (Figure 4 plots placebo ECGs at zero concentration)."
      ),
      source_name = "omarigliptin plasma concentration (uM)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "19-45 years (inclusion criterion)",
    weight_range = "59-106 kg (inclusion criterion)",
    sex_female_pct = 0,
    disease_state = "Healthy, normoglycemic, nonobese (BMI 18-30 kg/m^2) nonsmoking men with creatinine clearance of at least 80 mL/min.",
    dose_range = paste(
      "Single oral doses of omarigliptin 0.5, 1.5, 5, 12.5, 25, 50, 100,",
      "200 and 400 mg fasted (alternating panels A and B, 6 active and 2",
      "placebo per period), and 10 mg fasted and fed (panel C); placebo",
      "records enter at zero concentration."
    ),
    regions = "Belgium",
    notes = paste(
      "Study 1 of Krishna 2016: double-blind, randomized, placebo-controlled, alternating-panel rising single-dose first-in-human study with enhanced ECG collection (5-lead telemetry and 12-lead ECGs) paired with PK sampling (Methods 'ECG Analysis and PK/QTc Relationships').",
      "Dependent variable: average of triplicate QTcF measurements at each time point; independent variable: time-matched omarigliptin plasma concentration; 'all available data' entered the fit (Results 'PK/QTc Relationships').",
      "The paper reports no baseline demographics beyond the inclusion criteria; age and weight are the inclusion ranges.",
      "A later thorough QT trial confirmed the low QTc risk (Discussion)."
    )
  )

  ini({
    # Krishna 2016 Figure 4 panel annotation: 'QTcF = 393.76 + 0.280 x Conc.
    # / P-Value = 0.302'. Results 'PK/QTc Relationships': slope (95% CI)
    # 0.28 (-0.25, 0.81). Both are linear-scale fixed effects; the slope's
    # confidence interval spans zero, so it is not log-transformed.
    e0 <- 393.76
    label("Intercept: typical QTcF at zero omarigliptin concentration (ms)") # Figure 4 annotation 'QTcF = 393.76 + ...'
    slope <- 0.280
    label("Concentration-QTcF slope (ms/(umol/L))") # Figure 4 annotation '0.280 x Conc.'; Results 0.28 (95% CI -0.25, 0.81)

    # Methods: 'a linear mixed-effects model with slope and intercept
    # parameters'. The random-effect structure, its variances and the
    # residual SD are not reported, so the residual SD is zero and the model
    # gives typical-value predictions.
    addSd <- fixed(0)
    label("Additive residual error SD on QTcF; zero because the source does not report it (ms)")
  })

  model({
    # Covariate is in nmol/L; the published slope is per umol/L.
    conc_um <- CP_OMARIGLIPTIN_NM / 1000

    QTcF <- e0 + slope * conc_um
    QTcF ~ add(addSd)
  })
}
