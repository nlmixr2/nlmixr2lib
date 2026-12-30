Darpo_2026_transCeftibuten_QTcF <- function() {
  description <- paste(
    "Linear concentration-QTc model for trans-ceftibuten (the minor isomer",
    "of the oral cephalosporin ceftibuten; the AIC-selected primary",
    "ceftibuten model of the paper) in 36 healthy adults (27 active, 9 placebo) given single",
    "oral doses of 400, 800 or 1200 mg ceftibuten or placebo (phase 1 study",
    "VNRX-5024-101). The endpoint is the model-predicted placebo-corrected",
    "change from baseline in the Fridericia-corrected QT interval",
    "(DeltaDeltaQTcF, ms) of an actively treated subject: DeltaDeltaQTcF =",
    "e0 + slope * CP_CEFTIBUTEN_TRANS_NGML, with treatment-specific",
    "intercept -0.59 ms and slope -0.0016 ms per ng/mL (90% CI -0.00331 to",
    "0.00007). The",
    "source linear mixed-effects model also carried nominal-time effects,",
    "centred baseline QTcF and correlated random intercept and slope, none",
    "of which are printed, so this is a typical-value model. PD-only model:",
    "the trans-ceftibuten plasma concentration is supplied as a",
    "time-varying covariate. Companion single-analyte models from the same",
    "paper: Darpo_2026_cisCeftibuten_QTcF.R, Darpo_2026_ledaborbactam_QTcF.R and",
    "Darpo_2026_ledaborbactamEtzadroxil_QTcF.R.",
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
    dosing = "(none; PD-only model fed by an external trans-ceftibuten plasma-concentration covariate)",
    concentration = "(observation QTcF is DeltaDeltaQTcF, the placebo-corrected change from baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_CEFTIBUTEN_TRANS_NGML is in ng/mL (= ug/L))"
  )

  covariateData <- list(
    CP_CEFTIBUTEN_TRANS_NGML = list(
      description = "Total plasma concentration of trans-ceftibuten at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an external PK source. Set to 0 for placebo.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaDeltaQTcF = e0 + slope * CP_CEFTIBUTEN_TRANS_NGML; the",
        "slope is printed in ms per ug/L (Supplementary Table S2), so the",
        "column is supplied in ng/mL (= ug/L) without rescaling. In the",
        "source the concentration was the LC-MS/MS measurement at the ECG",
        "nominal time (0.5-24 h post-dose, 13 pairs per subject;",
        "Supplementary Information 'Data extraction'). Geometric-mean Cmax",
        "0.8, 1.5 and 1.8 ug/mL (800, 1500 and 1800 ng/mL) after 400, 800",
        "and 1200 mg (Results 'PK profile'); an effect > 10 ms was excluded",
        "up to about 2.2 ug/mL (2200 ng/mL)."
      ),
      source_name = "CONC2 (trans-ceftibuten plasma concentration)"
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
    n_subjects = 36L,
    n_studies = 1L,
    age_range = "mean 28.8 years (SD 7.50) active, 24.3 (3.94) placebo",
    weight_range = "not reported; BMI mean 23.59 (SD 2.01) kg/m^2 active, 23.32 (3.38) placebo",
    sex_female_pct = round(100 * (17 + 5) / 36, 1),
    race_ethnicity = c(
      White = 75,
      Black = 8.3,
      Asian = 5.6,
      `White + Black` = 8.3,
      `White + Asian` = 2.8
    ),
    disease_state = "Healthy adult volunteers.",
    dose_range = "Single oral ceftibuten 400, 800 or 1200 mg (n = 9 each) or placebo (n = 3 per dose level, pooled n = 9).",
    regions = "Single centre (not stated in the article)",
    notes = paste(
      "Single-ascending-dose cohorts of NCT04314206 (VNRX-5024-101).",
      "Continuous Holter ECG; up to 10 replicate ECGs extracted at three",
      "pre-dose times and at 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 12, 16 and",
      "24 h post-dose, time-matched to PK samples. Baseline QTcF means",
      "401.7-406.6 ms across groups. Demographics from Supplementary Table S1."
    )
  )

  ini({
    # Darpo 2026 Supplementary Information 'Model details':
    #   DeltaQTcF_ijk = alpha * TRT_j + beta_k * t_k + eta_mu,i
    #                 + (theta + eta_c,i) * CONC_ijk + gamma * BQTc_i + eps_ijk
    #   DeltaDeltaQTcF = alpha + theta * CONC   (model-predicted, placebo-corrected)
    # Values from Supplementary Table S2, column 'Trans-ceftibuten'.

    e0 <- -0.59
    label("Treatment-specific intercept on DeltaDeltaQTcF (ms)")
    # Table S2 'Treatment-specific intercept, ms' = -0.59

    slope <- -0.0016
    label("Linear trans-ceftibuten concentration-DeltaDeltaQTcF slope (ms/(ng/mL))")
    # Table S2 'Slope estimate' = -0.0016 (90% CI -0.00331 to 0.00007) ms per ug/L

    # Random intercept and slope (unstructured covariance) and the residual
    # variance sigma^2 are not printed, so no etas are declared.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaDeltaQTcF; not reported in source (ms)")
  })

  model({
    # Model-predicted placebo-corrected change from baseline in QTcF of an
    # actively treated subject (Supplementary Information 'Model details').
    # Algebraic in the concentration column; no ODE states.
    QTcF <- e0 + slope * CP_CEFTIBUTEN_TRANS_NGML
    QTcF ~ add(addSd)
  })
}
