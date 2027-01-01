Ye_2022_CC90001_QTcF <- function() {
  description <- paste(
    "Linear concentration-QTc model for the oral c-Jun N-terminal kinase",
    "(JNK) inhibitor CC-90001 (BMS-986360) in healthy adults from the",
    "pooled single- and multiple-ascending-dose parts of trial NCT02110420",
    "(10-720 mg single doses; 30-480 mg once daily for 14 days). The",
    "endpoint is the change from baseline in the Fridericia-corrected QT",
    "interval (DeltaQTcF, ms). The published linear mixed-effects model",
    "(Garnett method) carries concentration, a nonparametric placebo",
    "effect for time, study part and a participant random effect; only",
    "the concentration slope is printed (-0.49 ms per ug/mL, 95% CI",
    "-0.913 to -0.0643). This file encodes the population regression lines",
    "of Ye 2022 Figure 5: DeltaQTcF = e0 + cov_study_cc90001_mad_e0 *",
    "STUDY_CC90001_MAD + slope * CP_CC90001_NGML / 1000, with the",
    "single-ascending-dose intercept (-2.1 ms) and the multiple-ascending-dose",
    "shift (-3.4 ms) digitised from that figure at zero concentration. The",
    "time-specific placebo effects, the random-effect variance and the",
    "residual SD are not reported; the model returns the typical regression",
    "line (residual SD fixed at 0). Plasma CC-90001 concentration is supplied",
    "as the CP_CC90001_NGML data column. The skin phosphorylated c-Jun",
    "exposure-response model of the same paper is",
    "modellib('Ye_2022_CC90001_pcjun')."
  )
  reference <- paste(
    "Ye Y, Gaudy A, Thomas M, Reyes J, Burkhardt B, Horan G, Liu L, Chen J,",
    "Ghosh A, Carayannopoulos LN, Tatosian DA, Palmisano M. Safety,",
    "Pharmacokinetics, and Pharmacodynamics of CC-90001 (BMS-986360), a",
    "c-Jun N-terminal Kinase Inhibitor, in Phase 1 Studies in Healthy",
    "Participants. Clin Pharmacol Drug Dev. 2022;11(12):1394-1404.",
    "doi:10.1002/cpdd.1178"
  )
  vignette <- "Ye_2022_CC90001"
  units <- list(
    time = "h (only through the time-matched concentration column; the model has no time term)",
    dosing = "n/a (no dose events; concentration enters as the CP_CC90001_NGML covariate column)",
    concentration = "(observation QTcF is DeltaQTcF, the change from baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_CC90001_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_CC90001_NGML = list(
      description = "Plasma CC-90001 concentration time-matched to the ECG extraction, supplied as a time-varying covariate (0 for placebo and predose records).",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Ye 2022 Safety Analyses: continuous 12-lead ECGs were extracted",
        "over 5-minute windows at time points matched to PK samples (SAD:",
        "1, 2, 5, 8, 24, 48 and 72 h after dosing; MAD: 2 h on day 1 and 1,",
        "2, 5 and 8 h on days 14 and 17). Plasma CC-90001 by LC-MS/MS",
        "(calibration range 1-1000 ng/mL). The slope is printed per ug/mL,",
        "so model() divides the ng/mL column by 1000. Figure 5 spans 0 to",
        "about 8000 ng/mL."
      ),
      source_name = "plasma CC-90001 concentration"
    ),
    STUDY_CC90001_MAD = list(
      description = "Study-part indicator: 1 = multiple-ascending-dose (MAD) part of NCT02110420, 0 = single-ascending-dose (SAD) part.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (SAD part)",
      notes = paste(
        "Ye 2022 Statistical Analyses: the concentration-QTcF model 'included",
        "concentration, nonparametric placebo effect for time, and study",
        "part as terms'. Figure 5 draws separate SAD and MAD regression",
        "lines of equal slope; the MAD line lies about 3.4 ms below the SAD",
        "line."
      ),
      source_name = "study part"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 96L,
    n_studies = 1L,
    age_range = "18-50 years (eligibility); mean (SD) 30.5 (10.2) years SAD and 33.2 (8.0) years MAD",
    weight_range = "BMI 18-33 kg/m^2 (eligibility); mean (SD) BMI 26.3 (3.8) kg/m^2 SAD and 26.9 (3.4) kg/m^2 MAD",
    sex_female_pct = 5.2,
    race_ethnicity = c(White = 64.6, Black = 34.4, Other = 1.0),
    disease_state = "healthy adults",
    dose_range = "CC-90001 single oral doses of 10, 30, 60, 120, 240, 480 or 720 mg (SAD) and 30, 60, 120, 240 or 480 mg once daily for 14 days (MAD), fasted; placebo in 2 of 8 participants per cohort",
    regions = "United States (PPD Phase 1 Clinic, Austin, Texas)",
    notes = paste(
      "NCT02110420 SAD (n = 56) and MAD (n = 40) parts, 6 active and 2",
      "placebo per cohort (Ye 2022 Results 'Study Populations';",
      "demographics Table S3: SAD 91.1% and MAD 100% male; White 41 and 21,",
      "Black 14 and 19, Other 1 and 0). ECGs read centrally (iCardiac",
      "Technologies, TQT Plus, 10 replicates per time point). Adjusted R^2",
      "0.193 (fixed effects only) and 0.613 (with participant effects)",
      "(Figure 5 legend)."
    )
  )

  ini({
    # Ye 2022 Results 'Safety' and Figure 5: linear mixed-effects
    # concentration-DeltaQTcF model (Garnett et al. method).
    e0 <- -2.1
    label("DeltaQTcF at zero concentration in the SAD part, intercept (ms)") # not printed; digitised from Figure 5: SAD regression line at 0 ng/mL (-2.08)
    cov_study_cc90001_mad_e0 <- -3.4
    label("Additive shift of the intercept in the MAD part (ms)") # not printed; digitised from Figure 5: MAD line at 0 ng/mL (-5.51) minus SAD line (-2.08)
    slope <- -0.49
    label("Concentration-DeltaQTcF slope (ms/(ug/mL))") # Results 'Safety': slope -.49/ug/mL (95% CI -.913 to -.0643)

    # The participant random effect and the residual SD are not reported in
    # Ye 2022; residual SD encoded as zero so the model returns the typical
    # regression line.
    addSd <- fixed(0)
    label("Additive residual SD on DeltaQTcF; not reported in the source (ms)") # not reported in Ye 2022
  })

  model({
    conc_ugml <- CP_CC90001_NGML / 1000
    QTcF <- e0 + cov_study_cc90001_mad_e0 * STUDY_CC90001_MAD + slope * conc_ugml

    QTcF ~ add(addSd)
  })
}
