Jolling_2019_tanimilast_dQTcF <- function() {
  description <- paste(
    "Prespecified linear mixed-effects concentration-QTc model for the",
    "inhaled phosphodiesterase-4 inhibitor tanimilast (CHF6001) in 122",
    "healthy adults from the pooled single- and multiple-ascending-dose",
    "parts of two phase I studies (first-in-human CCD-1006-PR-0048 and",
    "Extension CCD-06001AA1-08; 0.02-4.8 mg single doses, 0.1-1.6 mg once",
    "daily or 1.2-2.4 mg twice daily). The endpoint is the change from the",
    "period baseline in the Fridericia-corrected QT interval (DeltaQTcF,",
    "ms): DeltaQTcF = (e0 + etae0) + cov_on_treatment_e0 * ON_TREATMENT +",
    "nominal-time effect + (slope + etaslope) * CP_TANIMILAST_NGML +",
    "cov_qtc_bl_e0 * (QTC_BL - 400) + eps, with intercept -1.09 ms, slope",
    "-0.576 ms per ng/mL and nine per-timepoint fixed effects. Additive",
    "residual SD 5.67 ms in the Extension study and 5.032 ms in the",
    "first-in-human study. PD-only model: the tanimilast plasma",
    "concentration is supplied as the time-varying covariate",
    "CP_TANIMILAST_NGML. The companion oscillatory (cosine) model of the",
    "same paper is Jolling_2019_tanimilast_QTcF.R.",
    sep = " "
  )

  reference <- paste(
    "Jolling K, Abelo A, Luyckx N, Nandeuil MA, Govoni M, Cella M,",
    "Lindauer A. Concentration-QT Modeling Following Inhalation of the",
    "Novel Inhaled Phosphodiesterase-4 Inhibitor CHF6001 in Healthy",
    "Volunteers Shows an Absence of QT Prolongation. CPT Pharmacometrics",
    "Syst Pharmacol. 2019;8(7):460-468. doi:10.1002/psp4.12405.",
    sep = " "
  )

  vignette <- "Jolling_2019_tanimilast_QTc"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external tanimilast plasma-concentration covariate)",
    concentration = "(observation QTcF is the CHANGE FROM THE PERIOD BASELINE in the Fridericia-corrected QT interval, DeltaQTcF, in ms; driving covariate CP_TANIMILAST_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_TANIMILAST_NGML = list(
      description = "Instantaneous total tanimilast (CHF6001, parent) plasma concentration at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an upstream PK source. 0 in placebo periods.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Jolling 2019 reports concentrations and the slope per pg/mL; the model is written per ng/mL, so 1000 pg/mL = 1 ng/mL and the Table S2 slope '-0.576 x 10^-3 ms/pg/mL' becomes -0.576 ms/(ng/mL) with no change of digits (Code S1 likewise divides THETA(2) + ETA(2) by 1000 to work in pg/mL).",
        "The source regressed on the observed concentration of the PK sample drawn just after each triplicate ECG extraction (Methods 'ECG collection'); time points without a PK sample were excluded.",
        "Highest observed concentration 12.77 ng/mL; geometric-mean Cmax at day 14 of 2.4 mg twice daily about 5.7 ng/mL; typical day-14 Cmax of that regimen from the population PK model 6.189 ng/mL (Results and Methods 'Postprocessing')."
      ),
      source_name = "CONC (pg/mL)"
    ),
    ON_TREATMENT = list(
      description = "Active-treatment indicator: 1 = active tanimilast period, 0 = placebo period.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo)",
      notes = paste(
        "Code S1: 'IF(PLAC.EQ.0) BASETRT=THETA(5)', with PLAC = 1 on placebo records of the Data S1 excerpt, so the 1.11 ms term is added on ACTIVE records.",
        "Table S2 labels the row 'TRT effect (if placebo)' and the Methods describe the term as 'ThetaPLC if placebo, 0 for active treatment'; the published model code is followed here (see the vignette)."
      ),
      source_name = "PLAC (1 = placebo), ON_TREATMENT = 1 - PLAC"
    ),
    NTIME = list(
      description = "Nominal (scheduled) time in hours after the first dose of the dosing day (STAD in Code S1). Levels 0 (pre-dose reference), 0.5, 1, 1.5, 2, 4, 8, 12, 24 and 48 h.",
      units = "h",
      type = "categorical",
      reference_category = "0 (pre-dose)",
      notes = paste(
        "Code S1 sets STAD = STIME in the single-ascending-dose parts and STAD = STIME - 24 * (DAYN - 1) in the multiple-ascending-dose parts, i.e. the scheduled hour within the dosing day; with twice-daily dosing the slots run 0-12 h after the morning dose.",
        "The 1.5 h slot exists only in the first-in-human study and the 48 h slot only in the Extension single-ascending-dose part; the first-in-human 3 h ECGs were excluded (no PK sample).",
        "Inside model() the value is binned to the nearest scheduled level; any other value maps to the pre-dose reference."
      ),
      source_name = "STAD (derived from STIME and DAYN)"
    ),
    QTC_BL = list(
      description = "Period-specific pre-dose baseline Fridericia-corrected QT interval (mean of the pre-dose triplicate of the period). Enters the intercept as cov_qtc_bl_e0 * (QTC_BL - 400).",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Code S1: QTcF0 = BLQTcFD and 'THETA(4)*(QTcF0-400)'; the centring value 400 ms is the code's (the Methods describe it as the overall mean baseline, 404.07 ms in Table S1).",
        "In the crossover single-ascending-dose parts each period has its own pre-dose baseline (Data S1: 418.33 ms and 411.33 ms for the two periods of the first subject).",
        "Table S1 baseline QTcF: median 405.50 ms, range 363.67-466.00 ms."
      ),
      source_name = "BLQTcFD"
    ),
    STUDY_CHF6001_FIH = list(
      description = "Study indicator: 1 = record from the first-in-human study CCD-1006-PR-0048 (STU = 48), 0 = record from the Extension study CCD-06001AA1-08 (STU = 8).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Extension study CCD-06001AA1-08)",
      notes = "Selects the residual SD only: W = THETA(3) + THETA(6) if STU = 48 (Code S1), i.e. 5.67 ms in the Extension study and 5.67 - 0.638 = 5.032 ms in the first-in-human study (Table S2). Does not change the typical prediction.",
      source_name = "STU (48 = first-in-human, 8 = Extension)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 122L,
    n_studies = 2L,
    n_observations = 1808L,
    age_range = "19-55 years (median 33.5)",
    weight_range = "52.4-118.0 kg (median 82.0)",
    sex_female_pct = 9.8,
    race_ethnicity = "not reported",
    disease_state = "Healthy volunteers.",
    dose_range = paste(
      "Inhaled tanimilast (CHF6001) dry powder: single doses 0.02-4.8 mg or",
      "placebo in crossover periods (Aerolizer in the first-in-human study,",
      "NEXThaler in the Extension study); multiple doses of 0.1, 0.3, 0.6,",
      "1.2 or 1.6 mg once daily for 7 days (first-in-human) or 1.2, 2 or",
      "2.4 mg twice daily for 14 days (Extension), or placebo, in parallel",
      "cohorts."
    ),
    regions = "not reported",
    notes = paste(
      "Studies CCD-1006-PR-0048 (first-in-human; 74 subjects, all male) and CCD-06001AA1-08 (Extension; 48 subjects, 12 female).",
      "By part: Extension MAD 36, Extension SAD 12, FIH MAD 54, FIH SAD 20 (Table S1).",
      "22 subjects received placebo only; 100 received at least one tanimilast dose.",
      "ECGs were 12-lead Holter extractions in triplicate before each PK sample; the triplicate-mean QTcF was analysed.",
      "Fitted with NONMEM 7.3 (FOCE-I)."
    )
  )

  ini({
    # Jolling 2019 Methods 'C-QT modeling' equation and Code S1 (final dQTcF
    # LME model). All values are the Table S2 final estimates; Code S1 carries
    # initial estimates only. Every parameter is on the linear ms scale.

    e0 <- -1.09
    label("Intercept INT on DeltaQTcF: placebo, pre-dose, baseline QTcF 400 ms (ms)")
    # Table S2 'Intercept (ms)' = -1.09 (SE 0.635); Results -1.09 (90% CI -2.14 to -0.0485)

    slope <- -0.576
    label("Concentration-DeltaQTcF slope SL (ms/(ng/mL))")
    # Table S2 'Slope (10-3 ms/pg/ml)' = -0.576 (SE 0.331) = -0.576 ms per ng/mL

    cov_qtc_bl_e0 <- -0.231
    label("Effect of baseline QTcF centred on 400 ms, BL.effect (ms/ms)")
    # Table S2 'Baseline effect (ms)' = -0.231 (SE 0.037)

    cov_on_treatment_e0 <- 1.11
    label("Treatment-imbalance term TRT, added on active-treatment records (ms)")
    # Table S2 'TRT effect (if placebo)' = 1.11 (SE 0.574); applied to PLAC = 0 per Code S1

    # Nominal-time fixed effects against the pre-dose reference.
    cov_ntime0p5_e0 <- -1.5
    label("Effect of the 0.5 h nominal time point on the intercept (ms)")
    # Table S2 'TIME effect (0.5 h) (ms)' = -1.5 (SE 0.39)

    cov_ntime1_e0 <- -0.214
    label("Effect of the 1 h nominal time point on the intercept (ms)")
    # Table S2 'TIME effect (1 h) (ms)' = -0.214 (SE 0.741)

    cov_ntime1p5_e0 <- -4.08
    label("Effect of the 1.5 h nominal time point on the intercept (ms)")
    # Table S2 'TIME effect (1.5 h) (ms)' = -4.08 (SE 0.496)

    cov_ntime2_e0 <- -1.33
    label("Effect of the 2 h nominal time point on the intercept (ms)")
    # Table S2 'TIME effect (2 h) (ms)' = -1.33 (SE 0.688)

    cov_ntime4_e0 <- -5.26
    label("Effect of the 4 h nominal time point on the intercept (ms)")
    # Table S2 'TIME effect (4 h) (ms)' = -5.26 (SE 0.799)

    cov_ntime8_e0 <- -2.87
    label("Effect of the 8 h nominal time point on the intercept (ms)")
    # Table S2 'TIME effect (8 h) (ms)' = -2.87 (SE 0.554)

    cov_ntime12_e0 <- -4.03
    label("Effect of the 12 h nominal time point on the intercept (ms)")
    # Table S2 'TIME effect (12 h) (ms)' = -4.03 (SE 0.578)

    cov_ntime24_e0 <- -0.403
    label("Effect of the 24 h nominal time point on the intercept (ms)")
    # Table S2 'TIME effect (24 h) (ms)' = -0.403 (SE 0.759)

    cov_ntime48_e0 <- -5.45
    label("Effect of the 48 h nominal time point on the intercept (ms)")
    # Table S2 'TIME effect (48 h) (ms)' = -5.45 (SE 1.56)

    # Additive random effects on intercept and slope. Code S1 estimates them
    # as an unstructured $OMEGA BLOCK(2), but Table S2 reports only the two
    # variances, so the covariance is set to zero (see the vignette).
    etae0 ~ 19.5 # Table S2 'Var(Intercept)' = 19.5 ms^2 (SE 3.49; shrinkage 5.71%)
    etaslope ~ 2.62 # Table S2 'Var(Slope)' = 2.62 (10^-3 ms/pg/mL)^2 = 2.62 (ms/(ng/mL))^2 (shrinkage 45.2%)

    addSd <- 5.67
    label("Additive residual error SD on DeltaQTcF, Extension study (ms)")
    # Table S2 'Residual error (SD) (ms)' = 5.67 (SE 0.279)

    cov_study_chf6001_fih_addSd <- -0.638
    label("Additive shift of the residual SD in the first-in-human study (ms)")
    # Table S2 'Additional Residual error FIH (SD) (ms)' = -0.638 (SE 0.326)
  })

  model({
    # Nominal-time class effect (Code S1 BASETIME): bin NTIME to the nearest
    # scheduled level; NTIME < 0.25 or any unscheduled value is the pre-dose
    # reference.
    nt0p5 <- (NTIME >= 0.25) * (NTIME < 0.75)
    nt1 <- (NTIME >= 0.75) * (NTIME < 1.25)
    nt1p5 <- (NTIME >= 1.25) * (NTIME < 1.75)
    nt2 <- (NTIME >= 1.75) * (NTIME < 3)
    nt4 <- (NTIME >= 3) * (NTIME < 6)
    nt8 <- (NTIME >= 6) * (NTIME < 10)
    nt12 <- (NTIME >= 10) * (NTIME < 18)
    nt24 <- (NTIME >= 18) * (NTIME < 36)
    nt48 <- (NTIME >= 36) * (NTIME < 60)
    ntime_effect <-
      cov_ntime0p5_e0 * nt0p5 + cov_ntime1_e0 * nt1 + cov_ntime1p5_e0 * nt1p5 +
      cov_ntime2_e0 * nt2 + cov_ntime4_e0 * nt4 + cov_ntime8_e0 * nt8 +
      cov_ntime12_e0 * nt12 + cov_ntime24_e0 * nt24 + cov_ntime48_e0 * nt48

    # Baseline QTcF centred on 400 ms (Code S1 'THETA(4)*(QTcF0-400)').
    qtc_bl_ref <- 400
    qtc_bl_centered <- QTC_BL - qtc_bl_ref

    e0_i <- e0 + etae0 +
      cov_on_treatment_e0 * ON_TREATMENT +
      cov_qtc_bl_e0 * qtc_bl_centered +
      ntime_effect
    slope_i <- slope + etaslope

    # Study-specific additive residual SD (Code S1 'W = THETA(3) + BASESTU2').
    addSd_i <- addSd + cov_study_chf6001_fih_addSd * STUDY_CHF6001_FIH

    # Change from the period baseline in QTcF (ms)
    QTcF <- e0_i + slope_i * CP_TANIMILAST_NGML
    QTcF ~ add(addSd_i)
  })
}
