Darpo_2026_ledaborbactamEtzadroxil_QTcF <- function() {
  description <- paste(
    "Linear concentration-QTc model for ledaborbactam etzadroxil, the oral",
    "prodrug of the boronic-acid beta-lactamase inhibitor ledaborbactam,",
    "in 47 healthy adults (35 active, 12 placebo)",
    "given single oral doses of 100-1000 mg ledaborbactam etzadroxil or",
    "placebo (phase 1 study VNRX-7145-101). The endpoint is the",
    "model-predicted placebo-corrected change from baseline in the",
    "Fridericia-corrected QT interval (DeltaDeltaQTcF, ms) of an actively",
    "treated subject: DeltaDeltaQTcF = e0 + slope *",
    "CP_LEDABORBACTAM_ETZADROXIL_NGML, with treatment-specific intercept",
    "1.79 ms and slope 0.00031 ms per ng/mL (90% CI -0.001203 to 0.001816).",
    "The source linear mixed-effects",
    "model also carried nominal-time effects, centred baseline QTcF and",
    "correlated random intercept and slope, none of which are printed, so",
    "this is a typical-value model. PD-only model: the prodrug plasma",
    "concentration is supplied as a time-varying covariate. Companion",
    "single-analyte models from the same paper:",
    "Darpo_2026_ledaborbactam_QTcF.R (active drug),",
    "Darpo_2026_cisCeftibuten_QTcF.R and Darpo_2026_transCeftibuten_QTcF.R.",
    sep = " "
  )

  reference <- paste(
    "Darpo B, Xue H, Hamed KA, Litherland K, Engelhardt M, Lowe K,",
    "McGovern PC. No clinically relevant QTc prolongation with ceftibuten",
    "or ledaborbactam etzadroxil: concentration-QTc analyses from two phase",
    "I studies. J Antimicrob Chemother. 2026;81(11):dkag365.",
    "doi:10.1093/jac/dkag365. Correction: J Antimicrob Chemother.",
    "2027;82(1):dkag428. doi:10.1093/jac/dkag428 (corrects only the legend",
    "key of Figure 1b; no model value is affected).",
    sep = " "
  )

  vignette <- "Darpo_2026_ceftibuten_ledaborbactam_QTc"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external ledaborbactam etzadroxil (prodrug) plasma-concentration covariate)",
    concentration = "(observation QTcF is DeltaDeltaQTcF, the placebo-corrected change from baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_LEDABORBACTAM_ETZADROXIL_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_LEDABORBACTAM_ETZADROXIL_NGML = list(
      description = "Total plasma concentration of the prodrug ledaborbactam etzadroxil at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an external PK source. Set to 0 for placebo.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaDeltaQTcF = e0 + slope * CP_LEDABORBACTAM_ETZADROXIL_NGML; the",
        "slope is printed in ms per ng/mL (Supplementary Table S2), so the",
        "column is supplied in ng/mL without rescaling. In the source the",
        "concentration was the LC-MS/MS measurement in acidified plasma at",
        "the ECG nominal time (0.5-24 h post-dose, 12 pairs per subject;",
        "Supplementary Information 'Data extraction'). Geometric-mean Cmax",
        "0.17, 0.17, 0.35, 0.92, 1.16 and 1.84 ug/mL after 100, 200, 300,",
        "500, 800 and 1000 mg ledaborbactam etzadroxil (Results 'PK",
        "profile'); an effect > 10 ms was excluded across the observed",
        "range, up to 2.6 ug/mL (2600 ng/mL)."
      ),
      source_name = "CONC2 (ledaborbactam etzadroxil plasma concentration)"
    )
  )

  covariatesDataExcluded <- list(
    QTC_BL = list(
      description = "Centred baseline QTcF (individual baseline minus population mean baseline).",
      units = "ms",
      type = "continuous",
      notes = "In the fitted change-from-baseline model as gamma * BQTc, but gamma is not printed and the placebo-corrected prediction DeltaDeltaQTcF = alpha + theta * CONC does not use it (Supplementary Information 'Model details')."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 47L,
    n_studies = 1L,
    age_range = "mean 33.5 years (SD 5.79) active, 33.8 (9.15) placebo",
    weight_range = "not reported; BMI mean 26.43 (SD 3.25) kg/m^2 active, 27.45 (2.40) placebo",
    sex_female_pct = round(100 * (18 + 8) / 47, 1),
    race_ethnicity = c(
      White = 70.2,
      Black = 23.4,
      Asian = 2.1,
      `White + Black` = 4.3,
      `Hispanic or Latino` = 61.7
    ),
    disease_state = "Healthy adult volunteers.",
    dose_range = "Single oral ledaborbactam etzadroxil 100, 200, 300, 500, 800 or 1000 mg (n = 6 each; 5 evaluable at 300 mg) or placebo (n = 2 per dose level, pooled n = 12).",
    regions = "Single centre (not stated in the article)",
    notes = paste(
      "Single-ascending-dose cohorts of NCT04243863 (VNRX-7145-101). One of",
      "36 actively treated participants was excluded (no pre-dose ECG).",
      "Continuous Holter ECG; up to 10 replicate ECGs extracted at three",
      "pre-dose times and at 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 12 and",
      "24 h post-dose, time-matched to PK samples. Baseline QTcF means",
      "388.4-409.7 ms across groups. Demographics from Supplementary Table S1;",
      "Hispanic or Latino is ethnicity, recorded separately from race."
    )
  )

  ini({
    # Darpo 2026 Supplementary Information 'Model details':
    #   DeltaQTcF_ijk = alpha * TRT_j + beta_k * t_k + eta_mu,i
    #                 + (theta + eta_c,i) * CONC_ijk + gamma * BQTc_i + eps_ijk
    #   DeltaDeltaQTcF = alpha + theta * CONC   (model-predicted, placebo-corrected)
    # Values from Supplementary Table S2, column 'Ledaborbactam etzadroxil'.

    e0 <- 1.79
    label("Treatment-specific intercept on DeltaDeltaQTcF (ms)")
    # Table S2 'Treatment-specific intercept, ms' = 1.79

    slope <- 0.00031
    label("Linear ledaborbactam etzadroxil concentration-DeltaDeltaQTcF slope (ms/(ng/mL))")
    # Table S2 'Slope estimate' = 0.00031 (90% CI -0.001203 to 0.001816) ms per ng/mL

    # Random intercept and slope (unstructured covariance) and the residual
    # variance sigma^2 are not printed, so no etas are declared.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaDeltaQTcF; not reported in source (ms)")
  })

  model({
    # Model-predicted placebo-corrected change from baseline in QTcF of an
    # actively treated subject (Supplementary Information 'Model details').
    # Algebraic in the concentration column; no ODE states.
    QTcF <- e0 + slope * CP_LEDABORBACTAM_ETZADROXIL_NGML
    QTcF ~ add(addSd)
  })
}
