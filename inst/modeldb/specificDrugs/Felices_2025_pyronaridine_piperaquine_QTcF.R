Felices_2025_pyronaridine_piperaquine_QTcF <- function() {
  description <- paste(
    "Concentration-QTc mixed-effects model for the antimalarial combination",
    "pyronaridine (PYR) + piperaquine (PQP) in 37 healthy adults of African",
    "sub-Saharan origin from a randomized, double-blind, placebo-controlled",
    "Phase 1 study (NCT05160363; PYR, PQP, PYR + PQP and double placebo once",
    "daily for 3 days, dosed by body weight; Felices 2025). The endpoint is",
    "DeltaQTcF, the change from baseline in the Fridericia-corrected QT",
    "interval (msec). The final model is linear in PYR concentration and a",
    "saturable Emax function of PQP concentration:",
    "DeltaQTcF = (e0 + etae0) + (slope + etaslope) * PYR",
    "+ (emax + etaemax) * PQP / (ec50 + PQP)",
    "+ cov_trt_pyr_e0 * TRT_PYR + cov_trt_pqp_e0 * TRT_PQP",
    "+ cov_trt_pyr_pqp_e0 * TRT_PYR_PQP + cov_qtc_bl_e0 * (QTC_BL - 400) + eps,",
    "with PYR slope 0.009375 msec/(ng/mL), PQP Emax 25.66 msec and EC50 300",
    "ng/mL (Felices 2025 Table 2 / Table S1). Correlated additive random",
    "effects on the intercept (variance 19.26), PYR slope (0.000146) and PQP",
    "Emax (10.43); additive residual SD 6.49 msec. The time-matched",
    "placebo-corrected effect DeltaDeltaQTcF is the treatment-specific",
    "intercept plus the drug term(s) (23.1 msec at the day-3 PYR + PQP PQP",
    "Cmax). PD-only model: PYR whole-blood and PQP plasma concentrations are",
    "supplied as the time-varying covariates CP_PYRONARIDINE_NGML and",
    "CP_PIPERAQUINE_NGML (ng/mL); placebo records carry 0. The 27 day-by-time",
    "diurnal nuisance fixed effects of the published model, which the authors",
    "state are not relevant for interpretation and which cancel in every",
    "placebo-corrected prediction, are omitted (see the vignette).",
    sep = " "
  )
  reference <- paste(
    "Felices M, Borghini-Fuhrer I, Abla N, Chalon S.",
    "Concentration-Response Analysis of the Combination of Pyronaridine and",
    "Piperaquine on Corrected QT Interval From a Randomized, Double-Blind,",
    "Placebo-Controlled Study in Healthy Adults of African Sub-Saharan Origin.",
    "Clin Transl Sci. 2025;18(7):e70305. doi:10.1111/cts.70305.",
    sep = " "
  )
  vignette <- "Felices_2025_pyronaridine_piperaquine"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by external PYR and PQP concentration covariates)",
    concentration = "(observation QTcF is DeltaQTcF, the change from baseline in the Fridericia-corrected QT interval, msec; driving covariates CP_PYRONARIDINE_NGML and CP_PIPERAQUINE_NGML are in ng/mL)"
  )

  covariateData <- list(
    CP_PYRONARIDINE_NGML = list(
      description = "Instantaneous pyronaridine whole-blood concentration at the time of each ECG observation, supplied as a time-varying covariate from observed blood samples or an upstream PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the linear concentration-DeltaQTcF limb (slope + etaslope) * CP_PYRONARIDINE_NGML; the slope is reported directly in msec per ng/mL (Felices 2025 Table 2), so no in-model unit rescaling is required.",
        "PYR was assayed in whole blood with a 1.00 ng/mL lower limit of quantitation (Methods 'Procedures and Assessments').",
        "Placebo records carry 0 ('Participants receiving a placebo had concentration values set to 0', 'Analysis Dataset').",
        "Reference values: geometric-mean Cmax 321.4 ng/mL (PYR + placebo, day 3) and 432.1 ng/mL (PYR + PQP, day 3) (Table 3)."
      ),
      source_name = "PYR concentration (PYR_ijkl)"
    ),
    CP_PIPERAQUINE_NGML = list(
      description = "Instantaneous piperaquine plasma concentration at the time of each ECG observation, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the saturable Emax concentration-DeltaQTcF limb (emax + etaemax) * CP_PIPERAQUINE_NGML / (ec50 + CP_PIPERAQUINE_NGML); Emax (msec) and EC50 (ng/mL) are on the native linear scale (Felices 2025 Table 2), so no in-model unit rescaling is required.",
        "PQP was assayed in plasma with a 1.00 ng/mL lower limit of quantitation (Methods 'Procedures and Assessments').",
        "Placebo records carry 0 ('Analysis Dataset').",
        "Reference values: geometric-mean Cmax 473.3 ng/mL (PQP + placebo, day 3) and 642.6 ng/mL (PYR + PQP, day 3) (Table 3); the linear rising phase extended to about 500 ng/mL before flattening (Figure S5)."
      ),
      source_name = "PQP concentration (PQP_ijkl)"
    ),
    TRT_PYR = list(
      description = "Randomized-arm indicator: 1 = the PYR + placebo arm, 0 otherwise. Time-fixed within a subject in this parallel-group design.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not in the PYR + placebo arm)",
      notes = paste(
        "Carries the treatment-specific intercept theta_3,PYR (Felices 2025 Equation S2), 'a specific treatment shift for each treatment investigated' included to capture any non-concentration-related arm offset; the placebo + placebo arm is the reference (theta_3,placebo = 0).",
        "In the placebo-corrected DeltaDeltaQTcF, this shift is the arm's offset over placebo at zero/low concentration (Methods S1: PYR-placebo prediction = theta_3,PYR + slope * GM(Cmax,PYR))."
      ),
      source_name = "TRT (PYR + placebo level), theta_3,PYR"
    ),
    TRT_PQP = list(
      description = "Randomized-arm indicator: 1 = the PQP + placebo arm, 0 otherwise. Time-fixed within a subject in this parallel-group design.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not in the PQP + placebo arm)",
      notes = paste(
        "Carries the treatment-specific intercept theta_3,PQP (Felices 2025 Equation S2); the placebo + placebo arm is the reference (theta_3,placebo = 0).",
        "Methods S1: PQP-placebo prediction = theta_3,PQP + emax * GM(Cmax,PQP) / (ec50 + GM(Cmax,PQP))."
      ),
      source_name = "TRT (PQP + placebo level), theta_3,PQP"
    ),
    TRT_PYR_PQP = list(
      description = "Randomized-arm indicator: 1 = the PYR + PQP combination arm, 0 otherwise. Time-fixed within a subject in this parallel-group design.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not in the PYR + PQP arm)",
      notes = paste(
        "Carries the treatment-specific intercept theta_3,PYR+PQP (Felices 2025 Equation S2); the placebo + placebo arm is the reference (theta_3,placebo = 0).",
        "In the combination arm both CP_PYRONARIDINE_NGML and CP_PIPERAQUINE_NGML are non-zero and this indicator is 1, so the prediction carries both drug limbs plus theta_3,PYR+PQP (Methods S1)."
      ),
      source_name = "TRT (PYR + PQP level), theta_3,PYR+PQP"
    ),
    QTC_BL = list(
      description = "Subject's pre-dose baseline Fridericia-corrected QT interval (msec), the average of triplicate ECGs at 1.5, 1 and 0.5 h pre-dose on day 1. Time-fixed within a subject. Enters the intercept as the centered term cov_qtc_bl_e0 * (QTC_BL - 400); set QTC_BL = 400 for the typical subject.",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Felices 2025 Equation S2 term theta_6 * (QTcF_i,baseline - mean(QTcF0)); baseline defined as the average of triplicate ECGs at 1.5, 1 and 0.5 h pre-dose on day 1 (Methods 'Analysis Dataset').",
        "Fridericia correction (Methods 'Analysis Dataset'; Bazett was the fallback only if the time-matched HR difference to placebo reached 10 bpm, which it did not).",
        "Centering reference: the paper centers on the mean of all baselines but does not print that mean. Eligibility excluded QTcF > 450 msec in healthy adults, so the cohort mean baseline is near the registered rounded standard of 400 msec; the model uses 400. This term cancels exactly in the placebo-corrected DeltaDeltaQTcF (it does not depend on treatment), so the exact reference does not affect any validated prediction."
      ),
      source_name = "QTcF_i,baseline (theta_6 baseline covariate)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 37L,
    n_studies = 1L,
    age_range = "18-45 years",
    weight_range = ">= 50 kg; BMI 18-28 kg/m^2",
    sex_female_pct = NA_real_,
    race_ethnicity = c(`Black, sub-Saharan African` = 100),
    disease_state = "Healthy adult volunteers of self-reported black ethnicity and sub-Saharan ancestry",
    dose_range = paste(
      "Once daily (fasted) for 3 days, by body weight: PYR 540 mg (50-<65 kg)",
      "or 720 mg (>=65 kg); PQP 960 mg (50-<75 kg) or 1280 mg (>=75 kg).",
      "Arms: PYR + PQP (n=15), PYR + placebo (n=8), PQP + placebo (n=8),",
      "placebo + placebo (n=6). PYR doses 8.1-11.0 mg/kg; PQP 13.1-18.9 mg/kg."
    ),
    regions = "United Kingdom (Richmond Pharmacology Ltd., London)",
    notes = paste(
      "Phase 1, single-center, randomized, double-blind, placebo-controlled,",
      "parallel-group study (NCT05160363; EudraCT 2021-005698-21), conducted",
      "14 Feb - 31 May 2022. Triplicate digitalized ECGs at times matched to",
      "PK samples. 1329 ECGs and 1032/1033 PYR/PQP ECG-matched pairs (Table 1).",
      "Model fitted in SAS 9.4 (final AIC 6939.1). DeltaDeltaQTcF 90% CI upper",
      "bound exceeded the 10 msec regulatory threshold for PQP and PYR + PQP,",
      "but not for PYR alone (Table 3). Sex distribution of the analysis set",
      "was not reported in this concentration-QTc paper (baseline demographics",
      "were published separately, reference 18)."
    )
  )

  ini({
    # Felices 2025 final concentration-QTcF model (Equation S2; estimates from
    # Table 2 and the full Table S1). DeltaQTcF (msec) is linear in PYR
    # concentration and a saturable Emax function of PQP concentration. All
    # parameters are on the native linear msec scale (the endpoint is a
    # change in msec and can be negative), so none are log-transformed. The
    # 27 day-by-time (theta_4,k,l) diurnal fixed effects of Table S1 are
    # omitted: the authors state they 'are not relevant for the
    # interpretation of the model', they are shared by every arm and so
    # cancel in the placebo-corrected DeltaDeltaQTcF (Methods S1), and they
    # have no canonical day-by-time covariate encoding.

    e0 <- -3.2369
    label("Intercept of DeltaQTcF: placebo, mean baseline (ms)")
    # Table S1 theta_0 'Intercept (placebo, Day 3, Time 456 h)' = -3.2369 (95% CI -7.82, 1.35)

    cov_trt_pyr_e0 <- 1.9266
    label("Treatment-specific intercept for the PYR + placebo arm (ms)")
    # Table S1 theta_3,PYR = 1.9266 (95% CI -3.38, 7.24)

    cov_trt_pqp_e0 <- 3.4972
    label("Treatment-specific intercept for the PQP + placebo arm (ms)")
    # Table S1 theta_3,PQP = 3.4972 (95% CI -2.04, 9.03)

    cov_trt_pyr_pqp_e0 <- 2.5538
    label("Treatment-specific intercept for the PYR + PQP arm (ms)")
    # Table S1 theta_3,PYR+PQP = 2.5538 (95% CI -2.71, 7.81)

    cov_qtc_bl_e0 <- -0.1161
    label("Effect of centered baseline QTcF on the intercept (ms/ms)")
    # Table S1 theta_6 'Baseline covariate' = -0.1161 (95% CI -0.2086, -0.02363)

    slope <- 0.009375
    label("Linear PYR concentration-DeltaQTcF slope (ms/(ng/mL))")
    # Table S1 theta_2 'PYR slope' = 0.009375 (95% CI 0.001035, 0.01771)

    emax <- 25.6571
    label("PQP maximum effect on DeltaQTcF, Emax (ms)")
    # Table S1 theta_1^1 'PQP Emax' = 25.6571 (95% CI 17.3303, 33.9840)

    ec50 <- 300.00
    label("PQP concentration at half-maximal effect, EC50 (ng/mL)")
    # Table S1 theta_2^1 'PQP EC50' = 300.00 (95% CI 58.2206, 541.78)

    # Correlated additive between-subject random effects on the intercept,
    # the PYR slope and the PQP Emax. Table S1 reports VARIANCES and
    # covariances directly (not SDs); covariances were estimated only
    # between the Emax random effect and the others, so cov(etae0, etaslope)
    # is fixed at 0:
    #   var(etae0)              = 19.2559
    #   cov(etae0, etaslope)    = 0        (not estimated)
    #   var(etaslope)           = 0.000146
    #   cov(etae0, etaemax)     = 0.1169
    #   cov(etaslope, etaemax)  = -0.02719
    #   var(etaemax)            = 10.4294
    etae0 + etaslope + etaemax ~ c(
      19.2559,
      0, 0.000146,
      0.1169, -0.02719, 10.4294
    )

    addSd <- 6.49123
    label("Additive residual error SD on DeltaQTcF (ms)")
    # Table S1 'Residual' variance = 42.1360, so SD = sqrt(42.1360) = 6.49123
    # (the text reports 'residual variability was weak (SD = 6.5 msec)')
  })

  model({
    # Baseline QTcF centered on the cohort mean baseline; 400 msec is the
    # rounded standard used because the paper does not print the mean.
    qtc_bl_ref <- 400
    qtc_bl_centered <- QTC_BL - qtc_bl_ref

    e0_i <- e0 + etae0 +
      cov_trt_pyr_e0 * TRT_PYR +
      cov_trt_pqp_e0 * TRT_PQP +
      cov_trt_pyr_pqp_e0 * TRT_PYR_PQP +
      cov_qtc_bl_e0 * qtc_bl_centered
    slope_i <- slope + etaslope
    emax_i <- emax + etaemax

    # Change from baseline in QTcF (msec): linear in PYR, saturable in PQP.
    QTcF <- e0_i +
      slope_i * CP_PYRONARIDINE_NGML +
      emax_i * CP_PIPERAQUINE_NGML / (ec50 + CP_PIPERAQUINE_NGML)
    QTcF ~ add(addSd)
  })
}
