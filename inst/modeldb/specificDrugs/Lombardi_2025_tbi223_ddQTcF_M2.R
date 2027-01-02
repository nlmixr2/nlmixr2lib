Lombardi_2025_tbi223_ddQTcF_M2 <- function() {
  description <- paste(
    "Concentration-DeltaDeltaQTcF linear mixed-effects PD model for M2, the",
    "main metabolite of the oxazolidinone TBI-223, in healthy adults given",
    "single fasted oral-suspension doses of TBI-223 50 to 2600 mg or",
    "placebo in the single ascending dose study CL-001 (NCT03758612). The",
    "endpoint is the placebo-adjusted change from baseline in the",
    "Fridericia-corrected QT interval (DeltaDeltaQTcF, ms). Typical-value",
    "structure: DeltaDeltaQTcF = e0 + slope * CP_TBI223_M2_NGML with",
    "e0 = 1.47 ms and slope = 0.0028 ms per ng/mL, as printed. The fitted",
    "model also had treatment, time point and centred baseline QTcF terms",
    "and a random intercept and slope per subject, none of which is",
    "reported numerically. PD-only model: M2 plasma concentration is",
    "supplied as a time-varying covariate; the paper characterises the PK",
    "by NCA only. Companion file Lombardi_2025_tbi223_ddQTcF_parent.R is",
    "the separately fitted model for the parent drug.",
    sep = " "
  )

  reference <- paste(
    "Lombardi A, Pappas F, Bruinenberg P, Nedelman J, Taneja R, Hickman D,",
    "Beumont M, Sun E. (2025). Pharmacokinetics, tolerability, and safety",
    "of TBI-223, a novel oxazolidinone, in healthy participants.",
    "Antimicrob Agents Chemother 69(4):e01542-24.",
    "doi:10.1128/aac.01542-24.",
    sep = " "
  )

  vignette <- "Lombardi_2025_tbi223"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external M2 plasma-concentration covariate)",
    concentration = "(observation QTcF is DeltaDeltaQTcF, the placebo-adjusted change from baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_TBI223_M2_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_TBI223_M2_NGML = list(
      description = "Instantaneous plasma concentration of the TBI-223 metabolite M2 at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an external PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaDeltaQTcF = e0 + slope * CP_TBI223_M2_NGML. Lombardi",
        "2025 regressed on the measured M2 plasma concentration (LC-MS/MS,",
        "LLOQ 5 ng/mL) at the ECG time points; placebo records carry 0",
        "(Methods 'Concentration-QTc analysis'). Geometric-mean M2 Cmax",
        "after 1200 mg fasted TBI-223 suspension 2199 ng/mL (Results 'QTc",
        "analysis')."
      ),
      source_name = "M2 concentration (ng/mL)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 60L,
    n_studies = 1L,
    age_range = "19-49 years (CL-001 overall, n = 86: mean 34.1)",
    weight_range = "55.7-104.7 kg (CL-001 overall: mean 76.44)",
    sex_female_pct = 48.8,
    race_ethnicity = c(White = 62.8, Black = 33.7, Other = 3.5),
    disease_state = "Healthy adult volunteers.",
    dose_range = paste(
      "Single fasted oral-suspension doses of TBI-223 50, 100, 300, 600,",
      "1200, 2000 and 2600 mg (6 or 8 active per group) with 2 placebo per",
      "group (14 placebo in total)."
    ),
    regions = "United States (single site, San Antonio, TX)",
    notes = paste(
      "The concentration-QTc analysis used the oral-suspension fasting",
      "groups of SAD study CL-001 (Results 'QTc analysis'): 46 participants",
      "on TBI-223 and 14 on placebo by Table 1, so n_subjects counts those",
      "60; the paper does not state the analysed number. Age, weight, sex",
      "and race are the CL-001 overall values of Table 3 (n = 86, all",
      "groups); 50.0% were Hispanic or Latino. Holter ECGs at -45, -30 and",
      "-15 min and 0.5-48 h post-dose. A model of the same form was fitted",
      "to the multiple-dose study CL-002 but its coefficients are not",
      "printed. Analysis by ERT (now Clario)."
    )
  )

  ini({
    # Lombardi 2025 Results 'QTc analysis', second equation:
    # 'DeltaDeltaQTcF (ms) = 1.47 (ms) +0.0028 [ms/(ng/mL)] x M2
    # concentration (ng/mL)'.
    slope <- 0.0028
    label("Linear concentration-DeltaDeltaQTcF slope (ms/(ng/mL))")

    # Same equation: intercept 1.47 ms. At the geometric-mean M2 Cmax of
    # 2199 ng/mL the equation gives 7.63 ms against the printed 7.68 ms,
    # within the rounding of the two-significant-figure slope.
    e0 <- 1.47
    label("Treatment-specific intercept on DeltaDeltaQTcF (ms)")

    # The random intercept and slope per subject are not reported
    # numerically, so no etas are declared. Residual error is not reported
    # either.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaDeltaQTcF; not reported in source (ms)")
  })

  model({
    # Lombardi 2025 Methods 'Concentration-QTc analysis': the model with M2
    # alone ('separate models for each', Results 'QTc analysis'). The
    # placebo-adjusted form cancels the time and baseline terms. No ODE
    # states.
    QTcF <- e0 + slope * CP_TBI223_M2_NGML
    QTcF ~ add(addSd)
  })
}
