Masters_2021_glasdegib_QTcF <- function() {
  description <- paste(
    "Prespecified linear mixed-effects concentration-QTc model (Garnett",
    "white-paper form) for the oral Hedgehog-pathway (Smoothened) inhibitor",
    "glasdegib in 35 healthy male volunteers from the randomized,",
    "placebo- and moxifloxacin-controlled crossover thorough QT study",
    "B1371023 (single oral doses of 150 and 300 mg glasdegib). The endpoint",
    "is the change from the period-specific pre-dose baseline in the",
    "Fridericia-corrected QT interval (DeltaQTcF, ms):",
    "DeltaQTcF = (theta0 + theta_TRT * ON_TREATMENT + beta_k(NTIME) + eta0)",
    "+ gamma * (QTC_BL - 400) + (beta1 + eta1) * C + eps,",
    "with intercept -1.195 ms at the 0 h reference time, glasdegib",
    "treatment-specific intercept 1.791 ms, eight nominal-time intercept",
    "shifts (0.5-24 h), baseline-QTcF coefficient -0.126 and slope",
    "0.00488 ms per ng/mL (printed rounded as 0.005). Uncorrelated random",
    "effects on intercept (SD 2.0048 ms) and slope (SD 0.0020 ms per",
    "ng/mL) and an additive residual SD of 5.1247 ms. The time-matched",
    "placebo-corrected effect is DeltaDeltaQTcF = 1.791 + 0.00488 * C.",
    "PD-only model: the glasdegib plasma concentration is supplied as the",
    "time-varying covariate CP_GLASDEGIB_NGML (ng/mL; 0 on placebo",
    "records); Lin_2020_glasdegib_healthy can supply the concentration",
    "trajectory.",
    sep = " "
  )

  reference <- paste(
    "Masters JC, Shaik N, Mendes da Costa L, Hee B, LaBadie RR.",
    "Clinical and Model-Based Evaluation of the Effect of Glasdegib on",
    "Cardiac Repolarization From a Randomized Thorough QT Study.",
    "Clin Pharmacol Drug Dev. 2021;10(3):272-282. doi:10.1002/cpdd.862.",
    sep = " "
  )

  vignette <- "Masters_2021_glasdegib"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external glasdegib plasma-concentration covariate)",
    concentration = "(observation QTcF is the CHANGE FROM BASELINE in the Fridericia-corrected QT interval, DeltaQTcF, in ms; driving covariate CP_GLASDEGIB_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_GLASDEGIB_NGML = list(
      description = "Instantaneous glasdegib plasma concentration at the time of each ECG observation, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. Drives the linear term (beta1 + eta1) * CP_GLASDEGIB_NGML; the slope is in ms per ng/mL (Masters 2021 Table 3 and Supplementary Table S2 'CON1'), so no in-model unit rescaling is required.",
        "In Masters 2021 this was the observed glasdegib concentration time-matched to the ECGs at 0, 0.5, 1, 1.5, 2, 3, 4, 6 and 24 h post-dose (Methods, Pharmacokinetic Evaluation and Safety and Electrocardiogram Assessments).",
        "Placebo records carry 0 (Equation 1 legend: 'Ci0k = 0 for placebo')."
      ),
      source_name = "Cijk / CON1"
    ),
    ON_TREATMENT = list(
      description = "Treatment indicator: 1 = glasdegib (either dose), 0 = placebo.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo)",
      notes = paste(
        "Masters 2021 Equation 1: 'theta_j is the treatment-specific intercept (any glasdegib versus placebo)'; Supplementary Table S2 'JTRT1 is the treatment effect of glasdegib versus placebo', so the 150 mg and 300 mg periods share one coefficient.",
        "Moxifloxacin periods were not part of the exposure-response dataset (Results, Exposure-Response Analysis: placebo and the two glasdegib arms).",
        "The time-matched placebo-corrected effect is DeltaDeltaQTcF = theta_TRT + beta1 * C."
      ),
      source_name = "JTRT"
    ),
    QTC_BL = list(
      description = "Subject's period-specific pre-dose baseline Fridericia-corrected QT interval (QTcF_ij0). Enters the intercept as the centered term cov_qtc_bl_e0 * (QTC_BL - 400); set QTC_BL = 400 ms for the typical subject.",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Mean of the triplicate ECGs at -1, -0.5 and 0 h before each period's dose (Methods, Safety and Electrocardiogram Assessments), so it is time-fixed within a treatment period and can differ between periods of the crossover.",
        "Masters 2021 centers it on 'the overall population mean of all baseline QTc values' (Equation 1 legend; Supplementary Table S2 'CENTBQTF') but does not print that mean; the model uses 400 ms, the rounded healthy-volunteer standard used by the other Pfizer nlme C-QTc models in the package. A centering error of d ms shifts every DeltaQTcF prediction by -0.126 * d ms and cancels in DeltaDeltaQTcF."
      ),
      source_name = "QTcij0 (CENTBQTF after centering)"
    ),
    NTIME = list(
      description = "Nominal post-dose ECG time point in hours. Levels 0 (reference), 0.5, 1, 1.5, 2, 3, 4, 6 and 24 h; each non-reference level carries its own intercept shift.",
      units = "h",
      type = "categorical",
      reference_category = "0 (the 0 h ECG, the last of the three pre-dose readings)",
      notes = paste(
        "Masters 2021 Equation 1 beta_0k, 'the population mean DeltaQTc with placebo for time k (categorical fixed effect of time (diurnal variation))'; Supplementary Table S2 lists NTPD0.5 ... NTPD24, so the 0 h time point is the reference carried by the intercept.",
        "The 0 h ECG is a modelled observation: the dataset holds '9 time-matched ECG-PK pairs per treatment arm at nominal times between 0 and 24 hours' (Results), and DeltaQTc at 0 h is the 0 h reading minus the mean of the -1, -0.5 and 0 h readings.",
        "model() bins the supplied value to the nearest scheduled level (cut points 0.25, 0.75, 1.25, 1.75, 2.5, 3.5, 5 and 15 h). Supply the NOMINAL time, not rxode2's tad()."
      ),
      source_name = "NTPD (beta_0k)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_studies = 1L,
    n_observations = 945L,
    age_range = "18-55 years (eligibility); mean 36.2 (SD 10.89) years in the 36 enrolled subjects",
    weight_range = "> 50 kg (eligibility); mean 75.8 (SD 9.86) kg",
    sex_female_pct = 0,
    race_ethnicity = c(White = 88.9, Black = 5.6, Other = 5.6),
    disease_state = "Healthy volunteers",
    dose_range = "Single oral doses of glasdegib 150 mg (therapeutic exposure) and 300 mg (supratherapeutic exposure), placebo and moxifloxacin 400 mg, fasted, in a 4-period crossover with >= 6-day washouts",
    regions = "Belgium (Pfizer Clinical Research Unit, Brussels)",
    notes = paste(
      "Thorough QT study B1371023 (NCT03162900). 36 men enrolled (Supplementary Table S1: 100% male, mean BMI 23.6 kg/m^2); one discontinued after the placebo and moxifloxacin periods, so the exposure-response dataset holds the 35 subjects who received glasdegib (Results).",
      "945 DeltaQTcF observations: 9 nominal times x 3 treatments (placebo, glasdegib 150 mg, glasdegib 300 mg) x 35 subjects, consistent with the 899 fixed-effect degrees of freedom of Supplementary Table S2.",
      "Fitted with nlme 3.1-131 in R. Covariates were not screened because the population was homogeneous, so the final model equals the base model (Results).",
      "Single-dose glasdegib PK (Table 1): CL/F 10.4 and 10.1 L/h, t1/2 15.8 and 15.5 h, median Tmax 2 h at 150 and 300 mg."
    )
  )

  ini({
    # Masters 2021 Equation 1 and Supplementary Table S2 (final LME model of
    # DeltaQTcF versus glasdegib concentration).
    e0 <- -1.195
    label("Intercept on DeltaQTcF: placebo, 0 h, mean baseline (ms)")
    # Table S2 '(Intercept)' = -1.195 (SE 0.689; 95% CI -2.548 to 0.157)

    slope <- 0.00488
    label("Concentration-DeltaQTcF slope beta1 (ms/(ng/mL))")
    # Table S2 'CON1' = 0.005 (SE 0.001; 95% CI 0.004 to 0.006) and Table 3
    # 'QTcF' slope 0.005 are printed to three decimals. The unrounded value is
    # recovered from Table 3's model-derived DeltaDeltaQTcF = JTRT1 + slope * C:
    #   (7.34 - 1.791) / 1137 = 0.004880
    #   (13.72 - 1.791) / 2445 = 0.004879
    #   (13.72 - 7.34) / (2445 - 1137) = 0.004878
    # The two rows agree to four significant figures; 0.005 would give 7.48
    # and 14.02 ms instead of the printed 7.34 and 13.72 ms.

    cov_on_treatment_e0 <- 1.791
    label("Treatment-specific intercept theta_TRT for glasdegib (ms)")
    # Table S2 'JTRT1' = 1.791 (SE 0.497; 95% CI 0.815 to 2.766)

    cov_qtc_bl_e0 <- -0.126
    label("Effect of centered baseline QTcF on the intercept, gamma (ms/ms)")
    # Table S2 'CENTBQTF' = -0.126 (SE 0.023; 95% CI -0.171 to -0.081)

    # Nominal-time intercept shifts beta_0k against the 0 h reference.
    cov_ntime0p5_e0 <- -1.011
    label("Effect of the 0.5 h nominal time point on the intercept (ms)")
    # Table S2 'NTPD0.5' = -1.011 (95% CI -2.419 to 0.396)

    cov_ntime1_e0 <- -2.136
    label("Effect of the 1 h nominal time point on the intercept (ms)")
    # Table S2 'NTPD1' = -2.136 (95% CI -3.639 to -0.633)

    cov_ntime1p5_e0 <- -0.776
    label("Effect of the 1.5 h nominal time point on the intercept (ms)")
    # Table S2 'NTPD1.5' = -0.776 (95% CI -2.309 to 0.757)

    cov_ntime2_e0 <- -0.739
    label("Effect of the 2 h nominal time point on the intercept (ms)")
    # Table S2 'NTPD2' = -0.739 (95% CI -2.291 to 0.813)

    cov_ntime3_e0 <- 0.487
    label("Effect of the 3 h nominal time point on the intercept (ms)")
    # Table S2 'NTPD3' = 0.487 (95% CI -1.059 to 2.033)

    cov_ntime4_e0 <- 1.752
    label("Effect of the 4 h nominal time point on the intercept (ms)")
    # Table S2 'NTPD4' = 1.752 (95% CI 0.219 to 3.286)

    cov_ntime6_e0 <- -1.970
    label("Effect of the 6 h nominal time point on the intercept (ms)")
    # Table S2 'NTPD6' = -1.970 (95% CI -3.443 to -0.497)

    cov_ntime24_e0 <- 2.810
    label("Effect of the 24 h nominal time point on the intercept (ms)")
    # Table S2 'NTPD24' = 2.810 (95% CI 1.415 to 4.206)

    # Table S2 'Random effects' rows give each variance and its SD; no
    # correlation row is printed, so the two random effects are uncorrelated.
    etae0 ~ 4.0193
    # Table S2 random effect '(Intercept)' variance 4.0193 (SD 2.0048 ms)
    etaslope ~ 4e-06
    # Table S2 random effect 'CON1' SD 0.0020 ms per ng/mL; variance printed as 0.0000, so 0.0020^2

    addSd <- 5.1247
    label("Additive residual error SD on DeltaQTcF (ms)")
    # Table S2 'Residual error' SD 5.1247 (variance 26.2622; 95% CI 4.886 to 5.375)
  })

  model({
    # Nominal-time class effect: bin NTIME to the nearest scheduled level;
    # NTIME < 0.25 is the 0 h reference (all indicators 0).
    nt0p5 <- (NTIME >= 0.25) * (NTIME < 0.75)
    nt1 <- (NTIME >= 0.75) * (NTIME < 1.25)
    nt1p5 <- (NTIME >= 1.25) * (NTIME < 1.75)
    nt2 <- (NTIME >= 1.75) * (NTIME < 2.5)
    nt3 <- (NTIME >= 2.5) * (NTIME < 3.5)
    nt4 <- (NTIME >= 3.5) * (NTIME < 5)
    nt6 <- (NTIME >= 5) * (NTIME < 15)
    nt24 <- (NTIME >= 15)
    ntime_effect <-
      cov_ntime0p5_e0 * nt0p5 + cov_ntime1_e0 * nt1 + cov_ntime1p5_e0 * nt1p5 +
      cov_ntime2_e0 * nt2 + cov_ntime3_e0 * nt3 + cov_ntime4_e0 * nt4 +
      cov_ntime6_e0 * nt6 + cov_ntime24_e0 * nt24

    # Baseline QTcF centered on the (unreported) overall mean; 400 ms used.
    qtc_bl_ref <- 400
    qtc_bl_centered <- QTC_BL - qtc_bl_ref

    e0_i <- e0 + etae0 +
      cov_on_treatment_e0 * ON_TREATMENT +
      cov_qtc_bl_e0 * qtc_bl_centered +
      ntime_effect
    slope_i <- slope + etaslope

    # Change from baseline in QTcF (ms)
    QTcF <- e0_i + slope_i * CP_GLASDEGIB_NGML
    QTcF ~ add(addSd)
  })
}
