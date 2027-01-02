Lombardi_2025_tbi223_ddQTcF_parent <- function() {
  description <- paste(
    "Concentration-DeltaDeltaQTcF linear mixed-effects PD model for the",
    "oxazolidinone TBI-223 (parent) in healthy adults given single fasted",
    "oral-suspension doses of 50 to 2600 mg or placebo in the single",
    "ascending dose study CL-001 (NCT03758612). The endpoint is the",
    "placebo-adjusted change from baseline in the Fridericia-corrected QT",
    "interval (DeltaDeltaQTcF, ms). Typical-value structure:",
    "DeltaDeltaQTcF = e0 + slope * CP_TBI223_NGML with e0 = 1.56 ms and",
    "slope = 0.00070 ms per ng/mL, as printed. The fitted model also had",
    "treatment, time point and centred baseline QTcF terms and a random",
    "intercept and slope per subject, none of which is reported numerically.",
    "PD-only model: TBI-223 plasma concentration is supplied as a",
    "time-varying covariate; the paper characterises the PK by NCA only.",
    "Companion file Lombardi_2025_tbi223_ddQTcF_M2.R is the separately",
    "fitted model for the M2 metabolite.",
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
    dosing = "(none; PD-only model fed by an external TBI-223 plasma-concentration covariate)",
    concentration = "(observation QTcF is DeltaDeltaQTcF, the placebo-adjusted change from baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_TBI223_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_TBI223_NGML = list(
      description = "Instantaneous TBI-223 (parent) plasma concentration at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an external PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaDeltaQTcF = e0 + slope * CP_TBI223_NGML. Lombardi 2025",
        "regressed on the measured plasma concentration (LC-MS/MS, LLOQ",
        "5 ng/mL) at the ECG time points; placebo records carry 0",
        "(Methods 'Concentration-QTc analysis'). Geometric-mean Cmax after",
        "1200 mg fasted suspension 8136 ng/mL (Results 'QTc analysis');",
        "mean Cmax over 50-2600 mg 0.506-16.2 ug/mL (Table 4)."
      ),
      source_name = "TBI-223 concentration (ng/mL)"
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
    # Lombardi 2025 Results 'QTc analysis', first equation:
    # 'DeltaDeltaQTcF (ms) = 1.56 (ms) +0.00070 [ms/(ng/mL)] x TBI-223
    # concentration (ng/mL)'; the same equation in the Supplemental
    # Figure S6 caption with the slope in ms per ug/L.
    slope <- 0.00070
    label("Linear concentration-DeltaDeltaQTcF slope (ms/(ng/mL))")

    # Same equation: intercept 1.56 ms, the placebo-adjusted (treatment)
    # intercept. At the geometric-mean Cmax of 8136 ng/mL the equation
    # gives 7.26 ms against the printed 7.28 ms, within the rounding of
    # the two-significant-figure slope.
    e0 <- 1.56
    label("Treatment-specific intercept on DeltaDeltaQTcF (ms)")

    # The random intercept and slope per subject are not reported
    # numerically, so no etas are declared. Residual error is not reported
    # either.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaDeltaQTcF; not reported in source (ms)")
  })

  model({
    # Lombardi 2025 Methods 'Concentration-QTc analysis': linear mixed
    # effects on DeltaQTcF with concentration (0 for placebo), treatment,
    # time point and centred baseline QTcF, random intercept and slope per
    # subject. The Results print its placebo-adjusted form, in which the
    # time and baseline terms cancel. No ODE states.
    QTcF <- e0 + slope * CP_TBI223_NGML
    QTcF ~ add(addSd)
  })
}
