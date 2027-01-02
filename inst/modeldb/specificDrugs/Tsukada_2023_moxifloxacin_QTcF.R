Tsukada_2023_moxifloxacin_QTcF <- function() {
  description <- paste(
    "Typical-value linear concentration-QTc model for moxifloxacin, the",
    "positive control of a randomized, single-dose, three-period crossover",
    "thorough-QT study of ulotaront in 66 adults with schizophrenia",
    "(moxifloxacin 400 mg, ulotaront 150 mg, placebo; NCT04369391), fitted",
    "to demonstrate assay sensitivity. The endpoint is ddQTcF, the",
    "placebo-adjusted change from baseline in the Fridericia-corrected QT",
    "interval (ms): ddQTcF = e0 + slope * CP_MOXIFLOXACIN_NGML, with a",
    "treatment-specific intercept of 2.58 ms and a slope of about 0.0044 ms",
    "per ng/mL (10.32 ms at the 1750 ng/mL geometric-mean Cmax). Random",
    "effects and residual error were not reported. PD-only model: the",
    "moxifloxacin plasma concentration is supplied as a time-varying",
    "covariate. The ulotaront model of the same study is",
    "Tsukada_2023_ulotaront_QTcF.R.",
    sep = " "
  )

  reference <- paste(
    "Tsukada H, Milanovic SM, Darpo B, Xue H, Xiong K, Tripp E, Lennek L,",
    "Worden M, Hopkins SC, Galluppi GR. A randomized, single-dose, crossover",
    "study of the effects of ulotaront on electrocardiogram intervals in",
    "subjects with schizophrenia. Clin Transl Sci. 2023;16(6):1063-1074.",
    "doi:10.1111/cts.13512.",
    sep = " "
  )

  vignette <- "Tsukada_2023_ulotaront_QTc"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external moxifloxacin plasma-concentration covariate)",
    concentration = "(observation QTcF is ddQTcF, the placebo-adjusted change from baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_MOXIFLOXACIN_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_MOXIFLOXACIN_NGML = list(
      description = "Instantaneous moxifloxacin plasma concentration time-matched to each ECG, supplied as a time-varying covariate.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives slope * CP_MOXIFLOXACIN_NGML directly in ng/mL (the slope is",
        "printed in ms per ng/mL, so no rescaling). Set to 0 in the placebo",
        "period. Geometric-mean Cmax 1750 ng/mL after a single fasted 400 mg",
        "oral dose (Results 'Concentration-QTc analysis')."
      ),
      source_name = "moxifloxacin plasma concentration"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 66L,
    n_studies = 1L,
    age_range = "24-64 years; mean 48.3",
    weight_range = "57.8-122.8 kg; mean 84.21",
    sex_female_pct = 21.2,
    disease_state = "Clinically stable adults with schizophrenia (DSM-5), PANSS total score <= 80 and CGI-S <= 4.",
    dose_range = "Single oral moxifloxacin 400 mg (open label), ulotaront 150 mg and placebo in a six-sequence Williams-square three-period crossover.",
    regions = "United States (five sites)",
    notes = "NCT04369391. Same subjects and ECG / PK schedule as Tsukada_2023_ulotaront_QTcF.R; 60 completed all three periods."
  )

  ini({
    # Tsukada 2023 Results 'Concentration-QTc analysis': 'a similar linear
    # mixed-effects model with a treatment effect-specific intercept was used
    # in the assay sensitivity analysis for moxifloxacin'.
    e0 <- 2.58
    label("Treatment-specific intercept of ddQTcF, moxifloxacin minus placebo (ms)") # Results 'Concentration-QTc analysis': treatment effect-specific intercept of 2.58 ms

    slope <- 0.004423
    label("Linear moxifloxacin concentration-ddQTcF slope (ms/(ng/mL))") # Results: slope printed 0.0044 (90% CI 0.00299-0.00585, P < 0.0001); 0.004423 = (10.32 - 2.58) / 1750 from the printed prediction at Cmax

    # Random effects and residual error not reported (typical-value model).
    addSd <- fixed(0)
    label("Additive residual error SD on ddQTcF; not reported in source (ms)")
  })

  model({
    QTcF <- e0 + slope * CP_MOXIFLOXACIN_NGML
    QTcF ~ add(addSd)
  })
}
