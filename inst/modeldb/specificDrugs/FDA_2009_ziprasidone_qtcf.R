FDA_2009_ziprasidone_qtcf <- function() {
  description <- paste(
    "Linear mixed-effects concentration-QTcF model for ziprasidone in",
    "children and adolescents (10-17 years) with bipolar I disorder, fitted",
    "by the FDA pharmacometrics reviewer (SAS / S-Plus) to the time-matched",
    "serum concentrations and ECGs of the ziprasidone arm of the 4-week",
    "placebo-controlled study A1281132, as reported in the FDA Clinical",
    "Pharmacology review of the NDA 20-825 pediatric supplement (2009). The",
    "endpoint is the change from baseline in the Fridericia-corrected QT",
    "interval (DeltaQTcF, ms): the review's table labels it DeltaDeltaQTcF,",
    "but its text explains that no time-matched placebo ECGs existed, so",
    "the QTcF values were baseline-corrected only. DeltaQTcF = e0 + slope *",
    "CP_ZIPRASIDONE_NGML, with additive between-subject variability on the",
    "intercept and the slope (no covariance reported) and an additive",
    "residual error. PD-only model: the ziprasidone serum concentration is",
    "supplied as a time-varying covariate (for example from",
    "FDA_2009_ziprasidone_a1281132.R).",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology /",
    "Biopharmaceutics Review (with Pharmacometric review) of Geodon",
    "(ziprasidone) capsules, NDA 20-825 SE5-032 pediatric supplement (bipolar",
    "I disorder, children and adolescents 10-17 years), sponsor Pfizer,",
    "submitted October 21, 2008; reviewer Andre Jackson, pharmacometrics",
    "secondary reviewer Hao Zhu; signed April 6-8, 2009. Drugs@FDA",
    "application NDA020825 (original approval February 5, 2001).",
    "'Reviewer's Analysis' of concentration-QTcF, PDF pp. 81-83 (Table 7",
    "'Summary of Model Selection' and Table 8 'Summary of the Model",
    "Parameters', PDF p. 83).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020825_Ziprasidone_Clinpharm_PREA.pdf",
    sep = " "
  )
  vignette <- "FDA_2009_ziprasidone"
  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external ziprasidone serum-concentration covariate)",
    concentration = "(observation QTcF is DeltaQTcF, the change from baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_ZIPRASIDONE_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_ZIPRASIDONE_NGML = list(
      description = "Instantaneous ziprasidone serum concentration at the time of each ECG, supplied as a time-varying covariate.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaQTcF = e0 + slope * CP_ZIPRASIDONE_NGML. The reviewer",
        "used the time-matched observed ziprasidone concentrations of study",
        "A1281132 (pre-dose, 0.75-3 h and 5-7 h after the Week 4 morning",
        "dose; review PDF pp. 78, 83)."
      ),
      source_name = "concentration"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Tested by the reviewer and not statistically significant on the",
        "concentration-DeltaQTcF relationship (P = 0.20; review PDF p. 83).",
        "The sponsor's own covariate model put body weight on the intercept",
        "(PDF pp. 80-81), but that table is not usable (see vignette)."
      )
    )
  )

  population <- list(
    species = "human",
    n_studies = 1L,
    age_range = "10-17 years",
    disease_state = "Children and adolescents with bipolar I disorder (manic or mixed episode).",
    dose_range = paste(
      "Ziprasidone capsules titrated from 20 mg/day to 120-160 mg/day",
      "(subjects > 45 kg) or 60-80 mg/day (< 45 kg) by Day 14; 30-80 mg BID",
      "in the treatment group (review PDF p. 78)."
    ),
    regions = "Multinational (Pfizer study A1281132)",
    notes = paste(
      "About 222 subjects were randomised 2:1 to ziprasidone (148) or",
      "placebo (74) (review PDF p. 78); the analysis used the ziprasidone",
      "subjects with time-matched concentrations, whose number is not",
      "printed. ECGs at baseline (triplicate) and Days 7, 14, 21 and 28."
    )
  )

  ini({
    # Review Table 8 'Summary of the Model Parameters', PDF p. 83,
    # Model 1: DeltaDeltaQTcF = Intercept + slope*concentration.
    e0 <- 1.98
    label("Intercept of the concentration-DeltaQTcF line (ms)") # Table 8 'Intercept, msec' 1.98 (90% CI -0.89 to 4.86); P = 0.25
    slope <- 0.76 / 10
    label("Linear concentration-DeltaQTcF slope (ms/(ng/mL))") # Table 8 'Slope, msec per 10 ng/mL' 0.76 (90% CI 0.52 to 0.99)

    # Table 8 'Between-subject variability (SD)': 12.3 ms on the
    # intercept and 0.43 ms per 10 ng/mL on the slope; additive etas,
    # variance = SD^2. No covariance is printed.
    etae0 ~ 12.3^2 # Table 8 intercept BSV SD 12.3 ms
    etaslope ~ (0.43 / 10)^2 # Table 8 slope BSV SD 0.43 ms per 10 ng/mL

    addSd <- 9.38
    label("Additive residual error SD on DeltaQTcF (ms)") # Table 8 'Residual Variability, msec' 9.38
  })

  model({
    e0_i <- e0 + etae0
    slope_i <- slope + etaslope
    QTcF <- e0_i + slope_i * CP_ZIPRASIDONE_NGML
    QTcF ~ add(addSd)
  })
}
