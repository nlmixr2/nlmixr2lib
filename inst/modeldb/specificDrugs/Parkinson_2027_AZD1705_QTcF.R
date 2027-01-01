Parkinson_2027_AZD1705_QTcF <- function() {
  description <- paste(
    "Prespecified linear mixed-effects concentration-QTc model for AZD1705,",
    "a GalNAc-conjugated small interfering RNA (siRNA) that reduces hepatic",
    "production of angiopoietin-like protein 3 (ANGPTL3), in 56 participants",
    "with dyslipidemia from the single ascending dose part of the phase 1",
    "first-in-human study NCT06238466 (single subcutaneous doses of 15-600 mg,",
    "including Japanese and Chinese 300 mg cohorts, or placebo), used as a",
    "thorough-QT study substitute. The endpoint is the change from baseline",
    "in the Fridericia-corrected QT interval (DeltaQTcF, ms):",
    "DeltaQTcF = (theta0 + eta0) + theta1 * ON_TREATMENT",
    "+ (theta2 + eta2) * C + theta3(NTIME) + theta4 * (QTC_BL - 400),",
    "with intercept theta0 = 0.043 ms, treatment-specific intercept",
    "theta1 = -0.058 ms, slope theta2 = 0.011 ms per nmol/L (95% CI -0.011,",
    "0.033; not significant), twelve nominal-time intercept shifts",
    "(0.5-72 h against the pre-dose 0 h reference) and a centered",
    "baseline-QTcF coefficient theta4 = -0.069 ms/ms. The intercept and",
    "slope random effects (unstructured covariance) and the residual SD are",
    "not reported and are encoded as fixed(0), so the model returns",
    "typical-value predictions. The time-matched placebo-corrected effect is",
    "DeltaDeltaQTcF = theta1 + theta2 * C (2.56 ms at the 600 mg geometric",
    "mean Cmax of 236.43 nmol/L). PD-only model: AZD1705 plasma",
    "concentration is supplied as the time-varying covariate CP_AZD1705_NM",
    "(nmol/L); placebo records carry 0. No population PK model of AZD1705",
    "is published.",
    sep = " "
  )

  reference <- paste(
    "Parkinson J, Florica D, Bergh N, Edlund H. Concentration-QTc Modeling",
    "Indicates the ANGPTL3-Targeting GalNAc-siRNA AZD1705 Does Not Prolong",
    "the QT Interval. CPT Pharmacometrics Syst Pharmacol. 2027;16(1):e70396.",
    "doi:10.1002/psp4.70396. PMCID: PMC13894033.",
    "Fixed-effect estimates are from Supplementary Table S3; the model",
    "structure is Equation 1 and the placebo correction Equation 2.",
    sep = " "
  )

  vignette <- "Parkinson_2027_AZD1705"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external AZD1705 plasma-concentration covariate)",
    concentration = "(observation QTcF is the CHANGE FROM BASELINE in the Fridericia-corrected QT interval, DeltaQTcF, in ms; driving covariate CP_AZD1705_NM is in nmol/L)"
  )

  covariateData <- list(
    CP_AZD1705_NM = list(
      description = "Instantaneous AZD1705 plasma concentration at the time of each ECG observation, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "nmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. Drives the linear concentration-DeltaQTcF term (theta2 + eta2) * CP_AZD1705_NM; the slope is reported in ms per nmol/L (Parkinson 2027 Abstract, Results 'C-QTc Model' and Table S3), so no in-model unit rescaling is required.",
        "In Parkinson 2027 this was the observed (time-matched) AZD1705 plasma concentration from the PK sample paired with each dECG recording (Methods 'ECG and PK Sampling'); samples missing or below the lower limit of quantification in the active arm were excluded together with their dECG.",
        "Placebo records carry 0 (Equation 2 evaluates the placebo arm at C = 0).",
        "Reference values: geometric mean Cmax 3.17, 10.76, 28.11, 99.48 and 236.43 nmol/L after 15, 50, 150, 300 and 600 mg, and 99.37 and 137.39 nmol/L in the Chinese and Japanese 300 mg cohorts (Table 1)."
      ),
      source_name = "C_ijk (observed AZD1705 concentration)"
    ),
    ON_TREATMENT = list(
      description = "Treatment-arm indicator: 1 = AZD1705 (any dose), 0 = placebo. Time-fixed within subject in this parallel-group design.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo arm)",
      notes = paste(
        "Source paper writes this as TRT_j, 'fixed effect associated with treatment j (0 = placebo, 1 = active drug)' (Parkinson 2027 Equation 1 legend).",
        "Table S3 reports one coefficient, 'theta1 (active arm)', against the 'Placebo arm' reference, so all dose groups share one treatment intercept.",
        "The time-matched placebo-corrected effect is theta1 * 1 + theta2 * C minus theta1 * 0, i.e. DeltaDeltaQTcF = theta1 + theta2 * C (Equation 2)."
      ),
      source_name = "TRT_j"
    ),
    QTC_BL = list(
      description = "Subject's pre-dose (time 0) baseline Fridericia-corrected QT interval. Time-fixed. Enters the intercept as the centered term cov_qtc_bl_e0 * (QTC_BL - 400); set QTC_BL = 400 ms for the typical subject.",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline is the pre-dose dECG (time 0; Equation 1 legend 'QTc_ij0').",
        "Fridericia correction, supported by the QTcF-RR scatter plot of Figure S2.",
        "Centering reference: the paper centers on 'the overall mean of QTc_ij0, that is, the mean of all the baseline (= time 0) QTc values' (Equation 1 legend; Table S3 row 'BQTcF-mean BQTcF') but prints neither that mean nor any baseline QTcF summary (Table S1 lists demographics and lipids only). The model uses the rounded 400 ms. A centering error of d ms shifts every DeltaQTcF prediction by 0.069 * d ms and cancels exactly in the placebo-corrected DeltaDeltaQTcF."
      ),
      source_name = "QTc_ijk=0 / BQTcF (baseline QTcF)"
    ),
    NTIME = list(
      description = "Nominal post-dose dECG time point in hours. Levels 0 (pre-dose; reference), 0.5, 1, 1.5, 2, 4, 6, 8, 12, 24, 36, 48 and 72 h; each non-reference level carries its own intercept shift.",
      units = "h",
      type = "categorical",
      reference_category = "0 (pre-dose)",
      notes = paste(
        "Parkinson 2027 Equation 1 term theta3 * TIME_k, 'fixed effect associated with time' at (nominal) time k; Table S3 lists 'Time = 0' as the reference group and one estimate per post-dose nominal time.",
        "Nominal dECG/PK times were pre-dose and 0.5, 1, 1.5, 2, 4, 6, 8, 12, 24, 36, 48 and 72 h after dosing (Methods 'ECG and PK Sampling'); the Day 113 follow-up was excluded from the model (Results 'Exploratory Data Analysis').",
        "model() bins the supplied value to the nearest scheduled level (cut points 0.25, 0.75, 1.25, 1.75, 3, 5, 7, 10, 18, 30, 42 and 60 h).",
        "Supply the NOMINAL time, not rxode2's tad()."
      ),
      source_name = "TIME_k (nominal time)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 56L,
    n_studies = 1L,
    n_observations = 713L,
    age_range = "19-60 years (median 41 AZD1705, 45 placebo)",
    bmi_range = "18.6-36.2 kg/m^2 (median 27 AZD1705, 27.5 placebo)",
    sex_female_pct = 100 * 10 / 56,
    race_ethnicity = c(
      White = 100 * 18 / 56,
      Black_or_African_American = 100 * 19 / 56,
      Asian = 100 * 17 / 56,
      American_Indian_or_Alaska_Native = 100 * 1 / 56,
      Multiple = 100 * 1 / 56
    ),
    disease_state = "Participants with dyslipidemia who were otherwise healthy (median LDL-C 125-132 mg/dL, triglycerides 130.5-142.5 mg/dL; Table S1).",
    dose_range = paste(
      "Single subcutaneous doses of AZD1705 15, 50, 150, 300 or 600 mg",
      "(6 per dose level) or placebo (10), plus Japanese and Chinese",
      "cohorts given 300 mg (6 per cohort) or placebo (2 per cohort); one",
      "Chinese participant received half the planned dose (150 mg) and is",
      "analysed at the actual dose."
    ),
    regions = NA_character_,
    notes = paste(
      "Single ascending dose part of phase 1 study NCT06238466: single-blind, placebo-controlled, prospectively designed as a thorough-QT study substitute (Methods 'Study Design').",
      "Thirteen time-matched PK and dECG samples per participant (pre-dose to 72 h), centrally read by Clario; 713 time-matched pairs from 14 placebo and 42 AZD1705 participants entered the model, 45 missing or below-LLOQ PK samples were excluded with their dECG (Table S2), and the Day 113 samples were excluded because all active-arm PK samples were below the LLOQ (Results).",
      "Analysis in R 4.4.2 with previously published code (Methods); the same code and Table S3 layout as the balcinrenone C-QTc analysis (Sundell_2025_balcinrenone_QTcF).",
      "Demographics (Table S1): 46 of 56 participants male (11/14 placebo, 35/42 AZD1705); race White 18, Black or African American 19, Asian 17, American Indian or Alaska Native 1, multiple 1; 16 Hispanic or Latino. No baseline QTcF or heart-rate summary is reported.",
      "Model-predicted DeltaDeltaQTcF (90% CI) at the geometric mean Cmax ranged from -0.02 (-2.72, 2.67) ms at 15 mg to 2.56 (-2.11, 7.23) ms at 600 mg (Table 1)."
    )
  )

  ini({
    # Parkinson 2027 Equation 1 (prespecified linear mixed-effects model):
    #   DeltaQTc_ijk = theta0 + eta0_i + theta1 * TRT_j + (theta2 + eta2_i) * C_ijk
    #                + theta3 * TIME_k + theta4 * (QTc_ij0 - mean QTc0)
    # All values are from Supplementary Table S3 ('Fixed effects parameter
    # estimates in the final model'). Every parameter is on the linear ms scale.

    e0 <- 0.043
    label("Intercept theta0 on DeltaQTcF: placebo, pre-dose, mean baseline (ms)")
    # Table S3 'theta0 (intercept)' = 0.043 (95% CI -3.167, 3.254)

    cov_on_treatment_e0 <- -0.058
    label("Treatment-specific intercept theta1 for the AZD1705 arm (ms)")
    # Table S3 'theta1 (active arm)' = -0.058 (95% CI -3.298, 3.182), reference 'Placebo arm'

    slope <- 0.011
    label("Concentration-DeltaQTcF slope theta2 (ms/(nmol/L))")
    # Table S3 'theta2 (slope conc.)' = 0.011 (95% CI -0.011, 0.033); Abstract 'ms/nmol/L'

    # Nominal-time intercept shifts theta3 against the 'Time = 0' reference.
    cov_ntime0p5_e0 <- 0.402
    label("Effect of the 0.5 h nominal time point on the intercept (ms)")
    # Table S3 'theta3 (time = 0.5)' = 0.402 (95% CI -2.000, 2.804)

    cov_ntime1_e0 <- 1.679
    label("Effect of the 1 h nominal time point on the intercept (ms)")
    # Table S3 'theta3 (time = 1)' = 1.679 (95% CI -0.757, 4.115)

    cov_ntime1p5_e0 <- 0.244
    label("Effect of the 1.5 h nominal time point on the intercept (ms)")
    # Table S3 'theta3 (time = 1.5)' = 0.244 (95% CI -2.210, 2.698)

    cov_ntime2_e0 <- -0.123
    label("Effect of the 2 h nominal time point on the intercept (ms)")
    # Table S3 'theta3 (time = 2)' = -0.123 (95% CI -2.602, 2.356)

    cov_ntime4_e0 <- -0.852
    label("Effect of the 4 h nominal time point on the intercept (ms)")
    # Table S3 'theta3 (time = 4)' = -0.852 (95% CI -3.402, 1.699)

    cov_ntime6_e0 <- -2.916
    label("Effect of the 6 h nominal time point on the intercept (ms)")
    # Table S3 'theta3 (time = 6)' = -2.916 (95% CI -5.474, -0.359)

    cov_ntime8_e0 <- -5.066
    label("Effect of the 8 h nominal time point on the intercept (ms)")
    # Table S3 'theta3 (time = 8)' = -5.066 (95% CI -7.635, -2.497)

    cov_ntime12_e0 <- -3.299
    label("Effect of the 12 h nominal time point on the intercept (ms)")
    # Table S3 'theta3 (time = 12)' = -3.299 (95% CI -5.785, -0.814)

    cov_ntime24_e0 <- -4.690
    label("Effect of the 24 h nominal time point on the intercept (ms)")
    # Table S3 'theta3 (time = 24)' = -4.690 (95% CI -7.124, -2.256)

    cov_ntime36_e0 <- -4.178
    label("Effect of the 36 h nominal time point on the intercept (ms)")
    # Table S3 'theta3 (time = 36)' = -4.178 (95% CI -6.605, -1.751)

    cov_ntime48_e0 <- -6.733
    label("Effect of the 48 h nominal time point on the intercept (ms)")
    # Table S3 'theta3 (time = 48)' = -6.733 (95% CI -9.159, -4.306)

    cov_ntime72_e0 <- -6.578
    label("Effect of the 72 h nominal time point on the intercept (ms)")
    # Table S3 'theta3 (time = 72)' = -6.578 (95% CI -8.967, -4.188)

    cov_qtc_bl_e0 <- -0.069
    label("Effect of centered baseline QTcF on the intercept, theta4 (ms/ms)")
    # Table S3 'theta4 (BQTcF-mean BQTcF)' = -0.069 (95% CI -0.159, 0.021)

    # Random effects eta0_i (intercept) and eta2_i (slope) with an
    # unstructured covariance (Equation 1 legend). Their variances, covariance
    # and the residual SD are not reported in the paper or its supplement
    # (Table S3 lists fixed effects only), so all three are fixed to zero and
    # the model gives typical-value predictions.
    etae0 ~ fixed(0)
    etaslope ~ fixed(0)

    addSd <- fixed(0)
    label("Additive residual error SD on DeltaQTcF; zero because the source does not report it (ms)")
  })

  model({
    # Nominal-time class effect: bin NTIME to the nearest scheduled level;
    # NTIME < 0.25 is the pre-dose 0 h reference (all indicators 0).
    nt0p5 <- (NTIME >= 0.25) * (NTIME < 0.75)
    nt1 <- (NTIME >= 0.75) * (NTIME < 1.25)
    nt1p5 <- (NTIME >= 1.25) * (NTIME < 1.75)
    nt2 <- (NTIME >= 1.75) * (NTIME < 3)
    nt4 <- (NTIME >= 3) * (NTIME < 5)
    nt6 <- (NTIME >= 5) * (NTIME < 7)
    nt8 <- (NTIME >= 7) * (NTIME < 10)
    nt12 <- (NTIME >= 10) * (NTIME < 18)
    nt24 <- (NTIME >= 18) * (NTIME < 30)
    nt36 <- (NTIME >= 30) * (NTIME < 42)
    nt48 <- (NTIME >= 42) * (NTIME < 60)
    nt72 <- (NTIME >= 60)
    ntime_effect <-
      cov_ntime0p5_e0 * nt0p5 + cov_ntime1_e0 * nt1 + cov_ntime1p5_e0 * nt1p5 +
      cov_ntime2_e0 * nt2 + cov_ntime4_e0 * nt4 + cov_ntime6_e0 * nt6 +
      cov_ntime8_e0 * nt8 + cov_ntime12_e0 * nt12 + cov_ntime24_e0 * nt24 +
      cov_ntime36_e0 * nt36 + cov_ntime48_e0 * nt48 + cov_ntime72_e0 * nt72

    # Baseline QTcF centered on the overall mean baseline, which the paper
    # does not print; 400 ms is the rounded standard (see covariateData).
    qtc_bl_ref <- 400
    qtc_bl_centered <- QTC_BL - qtc_bl_ref

    e0_i <- e0 + etae0 +
      cov_on_treatment_e0 * ON_TREATMENT +
      cov_qtc_bl_e0 * qtc_bl_centered +
      ntime_effect
    slope_i <- slope + etaslope

    # Change from baseline in QTcF (ms)
    QTcF <- e0_i + slope_i * CP_AZD1705_NM
    QTcF ~ add(addSd)
  })
}
