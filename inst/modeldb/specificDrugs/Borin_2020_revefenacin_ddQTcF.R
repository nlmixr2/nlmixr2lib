Borin_2020_revefenacin_ddQTcF <- function() {
  description <- paste(
    "Linear concentration-QTc model for the inhaled long-acting muscarinic",
    "antagonist revefenacin in 42 healthy adults from a randomized,",
    "placebo- and moxifloxacin-controlled, 4-way crossover thorough-QT",
    "study (single nebulized doses of 175 and 700 ug). The endpoint is the",
    "placebo-corrected change from baseline in the Fridericia-corrected QT",
    "interval (DeltaDeltaQTcF, ms): DeltaDeltaQTcF = e0 + slope_drug *",
    "CONC_REVEFENACIN_NGML, with the printed intercept 0.3 ms and slope",
    "-0.3 ms per ng/mL (95% CI -1.47 to 0.87), the selected 'linear model",
    "with a fixed intercept' (model 1). The random intercept and slope and",
    "the residual variance are not reported, so this is a typical-value",
    "model. PD-only model: the revefenacin plasma concentration is supplied",
    "as a time-varying covariate; the paper characterises the PK by NCA",
    "only. The paper's joint parent + THRX-195518 model is not packaged",
    "because its intercept is not printed.",
    sep = " "
  )

  reference <- paste(
    "Borin MT, Barnes CN, Darpo B, Pendyala S, Xue H, Bourdet DL.",
    "Revefenacin, a Long-Acting Muscarinic Antagonist, Does Not Prolong QT",
    "Interval in Healthy Subjects: Results of a Placebo- and",
    "Positive-Controlled Thorough QT Study. Clin Pharmacol Drug Dev.",
    "2020;9(1):130-139. doi:10.1002/cpdd.732.",
    sep = " "
  )

  vignette <- "Borin_2020_revefenacin"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external revefenacin plasma-concentration covariate)",
    concentration = "(observation QTcF is DeltaDeltaQTcF, the placebo-corrected change from baseline in the Fridericia-corrected QT interval, ms; driving covariate CONC_REVEFENACIN_NGML is in ng/mL)"
  )

  covariateData <- list(
    CONC_REVEFENACIN_NGML = list(
      description = "Total revefenacin (parent) plasma concentration at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an external PK source. Set to 0 for placebo.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaDeltaQTcF = e0 + slope_drug * CONC_REVEFENACIN_NGML.",
        "Borin 2020 regressed the time-matched DeltaDeltaQTcF on the",
        "time-matched LC-MS/MS revefenacin plasma concentration (LLOQ",
        "0.0005 ng/mL) drawn at 0.25-24 h after the start of nebulization",
        "(Methods 'Pharmacokinetic Assessments' and 'Concentration-QTc",
        "Analysis'). Mean (SD) Cmax 0.35 (0.17) ng/mL after 175 ug and",
        "1.42 (0.69) ng/mL after 700 ug (Table 2); the observed range",
        "reached about 3.1 ng/mL (Figures 4-5, Abstract)."
      ),
      source_name = "Conc (time-matched revefenacin plasma concentration)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 42L,
    n_studies = 1L,
    age_range = "18-54 years (mean 34.7; safety set of 48)",
    weight_range = "57.3-92.7 kg (mean 72.0; safety set of 48); BMI 19-32 kg/m^2 (inclusion)",
    sex_female_pct = round(100 * 29 / 48, 1),
    race_ethnicity = "not reported",
    disease_state = "Healthy nonsmoking adult volunteers with normal blood pressure and heart rate and no clinically significant ECG abnormality or cardiovascular history.",
    dose_range = paste(
      "Single inhaled revefenacin 175 ug (therapeutic) and 700 ug",
      "(supratherapeutic) via PARI LC Sprint jet nebulizer, nebulized",
      "placebo, and open-label oral moxifloxacin 400 mg, in a randomized",
      "4-way crossover with >= 14-day washouts. Moxifloxacin periods were",
      "the positive control and were not part of the concentration-QTc",
      "model."
    ),
    regions = "United States (Celerion, Tempe, Arizona)",
    notes = paste(
      "NCT02820311. 48 subjects (29 women, 19 men) enrolled; 36 completed",
      "all four periods. The PK/PD analysis used 42 subjects (6 who did not",
      "receive placebo were excluded). Continuous 12-lead Holter ECGs with",
      "up to ten 14-s replicates extracted at -60, -45 and -30 min (the",
      "period baseline) and 0.25-24 h post-dose, time-matched to PK",
      "samples. Fitted in NONMEM. Age and weight are reported for the",
      "safety set of 48, not the 42 in the PK/PD set."
    )
  )

  ini({
    # Borin 2020 Methods 'Concentration-QTc Analysis':
    #   DeltaDeltaQTcF_ij = alpha_i + beta_i * Conc_ij + eps_ij,
    #   Theta_i = TVTheta + eta_Theta,i (additive IIV on slope and intercept)
    # Results 'C-QTc Analysis': model 1 ('a linear model with a fixed
    # intercept') was selected.

    e0 <- 0.3
    label("Intercept of the concentration-DeltaDeltaQTcF line (ms)")
    # Results 'C-QTc Analysis': 'a statistically nonsignificant intercept of 0.3 milliseconds (Figure 5)'

    slope_drug <- -0.3
    label("Linear revefenacin concentration-DeltaDeltaQTcF slope (ms/(ng/mL))")
    # Results 'C-QTc Analysis': 'the estimated slope of the C-QTc relationship was -0.3 milliseconds per ng/mL (95%CI, -1.47 to 0.87 milliseconds per ng/mL)'

    # The IIV variances omega^2 on intercept and slope and the residual
    # variance sigma^2 are not reported, so no etas are declared.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaDeltaQTcF; not reported in source (ms)")
  })

  model({
    # Typical-value DeltaDeltaQTcF (Methods 'Concentration-QTc Analysis').
    # Algebraic in the concentration column; no ODE states.
    QTcF <- e0 + slope_drug * CONC_REVEFENACIN_NGML
    QTcF ~ add(addSd)
  })
}
