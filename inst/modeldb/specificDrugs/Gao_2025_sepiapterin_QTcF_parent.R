Gao_2025_sepiapterin_QTcF_parent <- function() {
  description <- paste(
    "Prespecified linear mixed-effects concentration-QTc model relating the",
    "change from baseline in the Fridericia-corrected QT interval (DeltaQTcF,",
    "ms) to the plasma concentration of the parent drug sepiapterin (an",
    "oral tetrahydrobiopterin precursor) in 120 healthy adults (three phase",
    "1 studies, single or multiple doses of 20-60 mg/kg fasted, low-fat or",
    "high-fat) and patients with phenylketonuria aged 1.4-61 years (phase 3",
    "study, 60 mg/kg/day with food). DeltaQTcF = (0 + etae0) + slope *",
    "CP_SEPIAPTERIN_NGML + nominal-time shift (2-36 h) + cov_qtc_bl_e0 *",
    "(QTC_BL - 404) + cov_fed_lowfat_e0 * FED_LOWFAT + cov_fed_highfat_e0 *",
    "FED_HIGHFAT + cov_age_e0 * (AGE - 31) + eps. The intercept was set to",
    "zero and the slope (-0.193 ms/(ng/mL)) has a 95% CI that includes",
    "zero. Additive random effect on the intercept (SD 4.90 ms) and",
    "additive residual error (SD 5.65 ms). PD-only model: the sepiapterin",
    "concentration is supplied as the time-varying covariate",
    "CP_SEPIAPTERIN_NGML. The companion model for the active metabolite is",
    "Gao_2025_sepiapterin_QTcF_BH4.R.",
    sep = " "
  )

  reference <- paste(
    "Gao L, Hu Y, Smith N, Uvarov A, Peyret T, Gosselin NH, Kong R.",
    "No QT interval prolongation effect of sepiapterin: a",
    "concentration-QTc analysis of pooled data from phase 1 and phase 3",
    "studies in healthy volunteers and patients with phenylketonuria.",
    "J Pharmacokinet Pharmacodyn. 2025;52(1):12.",
    "doi:10.1007/s10928-024-09948-1.",
    sep = " "
  )

  vignette <- "Gao_2025_sepiapterin_QTcF"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external sepiapterin plasma-concentration covariate)",
    concentration = "(observation QTcF is the CHANGE FROM BASELINE in the Fridericia-corrected QT interval, DeltaQTcF, in ms; driving covariate CP_SEPIAPTERIN_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_SEPIAPTERIN_NGML = list(
      description = "Plasma concentration of the parent drug sepiapterin at the time of each ECG.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the linear term slope * CP_SEPIAPTERIN_NGML (Gao 2025 Methods 'Cardiodynamic evaluation and C-QTc modeling analysis'; Table S4 reports the slope in ms/(ng/mL), so no in-model unit rescaling is needed).",
        "Concentrations below the limit of quantification were set to 0 (Methods 'Pairs of PK-ECG data'); 44.2% of post-dose sepiapterin concentrations were BLQ (Table S3).",
        "Observed: mean 1.60, 1.66 and 0.480 ng/mL at 2, 4 and 8 h post dose, maximum 8.99 ng/mL (Tables 2 and S5); typical Cmax at 60 mg/kg is 2.82 ng/mL in patients with PKU and 4.66 ng/mL in healthy volunteers (Table 5). Sepiapterin Cmax and AUC are < 2% of those of BH4."
      ),
      source_name = "C_ij (sepiapterin concentration)"
    ),
    T_LASTDOSE = list(
      description = "Nominal (protocol-scheduled) time after the sepiapterin dose of the current period at which the triplicate ECG was recorded, in hours. Selects one of the seven estimated nominal-time effects.",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Gao 2025 carries the term theta_2j * Time_j with nominal time as a categorical covariate (Results 'C-QTc modeling analysis': 'the C-QTc model using nominal time as a categorical covariate was more suitable for capturing diurnal variation'). Table S4 reports one estimate per post-dose nominal time: 2, 4, 6, 8, 12, 24 and 36 h.",
        "Because the intercept was set to zero, every nominal time has its own estimated shift and none is an omitted reference level. The model is defined only on that grid; pre-dose (0 h) is the baseline itself and has DeltaQTcF = 0 by construction.",
        "model() bins the supplied value to the nearest scheduled level (< 3 h -> 2 h; 3-5 h -> 4 h; 5-7 h -> 6 h; 7-10 h -> 8 h; 10-18 h -> 12 h; 18-30 h -> 24 h; >= 30 h -> 36 h) so small protocol-window slippage does not fall through to the wrong class.",
        "PD-only model with no dosing records, so rxode2's tad() is unavailable and the post-dose clock is supplied as a covariate column."
      ),
      source_name = "Time_j (nominal time post dose)"
    ),
    QTC_BL = list(
      description = "Subject's pre-dose baseline Fridericia-corrected QT interval for the period (the last pre-dose triplicate ECG on the first dosing day of the period). Enters as cov_qtc_bl_e0 * (QTC_BL - 404); set QTC_BL = 404 ms for the typical subject.",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "QTcF = QT / RR^(1/3), QT in ms and RR in s (Methods 'Correction of QT interval').",
        "The equation centers on 'the overall QTc mean of all the baseline QTc values', which the paper does not print. 404 ms is the observation-weighted mean of (QTcF - DeltaQTcF) across the nine dose-by-meal columns of Table S5 (404.5 ms), rounded to the whole ms; the pooled observation-level QTcF mean is 402 ms."
      ),
      source_name = "QTc_i,j=0 (baseline QTcF)"
    ),
    FED_LOWFAT = list(
      description = "1 = sepiapterin administered with a low-fat (low-calorie) meal, 0 = fasted or high-fat meal.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted, when FED_HIGHFAT = 0)",
      notes = "Table S4 'Low-fat meal (vs fasted)' = -5.52 ms. Low-fat meal per FDA food-effect guidance in the healthy-volunteer studies; patients with PKU took sepiapterin with their Phe-restricted diet, which the authors class as low fat (Methods 'Study design'; Results 'Simulations of DeltaQTcF ...'). FED_LOWFAT and FED_HIGHFAT are mutually exclusive.",
      source_name = "meal condition (low fat)"
    ),
    FED_HIGHFAT = list(
      description = "1 = sepiapterin administered with a high-fat high-calorie meal, 0 = fasted or low-fat meal.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted, when FED_LOWFAT = 0)",
      notes = "Table S4 'High-fat meal (vs fasted)' = -3.97 ms. High-fat high-calorie meal per FDA food-effect guidance (Methods 'Study design'). FED_LOWFAT and FED_HIGHFAT are mutually exclusive.",
      source_name = "meal condition (high fat)"
    ),
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as cov_age_e0 * (AGE - 31); Table S4 'Median corrected age (age - 31 years old)' = -0.078 ms/year (95% CI -0.16 to 0.00042). 31 years is the overall median age (Table S1).",
      source_name = "age"
    )
  )

  covariatesDataExcluded <- list(
    STUDY_PKU = list(
      description = "Clinical study ID (PTC923-MD-005-HV, PTC923-MD-007-HV, PTC923-DDI-101-HV, PTC923-MD-003-PKU).",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened and not retained (did not pass the likelihood-ratio test); no estimate reported (Results 'C-QTc modeling analysis')."
    ),
    DIS_PKU = list(
      description = "Disease status: 1 = patient with phenylketonuria, 0 = healthy volunteer.",
      units = "(binary)",
      type = "binary",
      notes = "Screened and not retained; no estimate reported."
    ),
    SEXF = list(
      description = "Sex (1 = female).",
      units = "(binary)",
      type = "binary",
      notes = "Screened and not retained; no estimate reported."
    ),
    RACE_ASIAN = list(
      description = "Race (White, Asian, Black or African American, other were recorded).",
      units = "(binary)",
      type = "binary",
      notes = "Race was screened and not retained; no estimate reported."
    ),
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      notes = "Screened and not retained; no estimate reported."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 120L,
    n_studies = 4L,
    age_range = "1.42-61.0 years (mean 31.5, median 31.0)",
    weight_range = "10.7-136 kg (mean 67.8, median 68.0)",
    sex_female_pct = 47.5,
    race_ethnicity = c(White = 60.8, Asian = 19.2, Black = 12.5, Other = 7.5),
    disease_state = paste(
      "Healthy adult volunteers (n = 103; studies PTC923-MD-005-HV,",
      "PTC923-MD-007-HV and PTC923-DDI-101-HV) and pediatric and adult",
      "patients with phenylketonuria (n = 17; phase 3 study",
      "PTC923-MD-003-PKU, 7 aged < 12 years and 2 aged 12-18 years)."
    ),
    dose_range = paste(
      "Oral sepiapterin: healthy volunteers single or repeated doses of 20,",
      "40 or 60 mg/kg fasted, with a low-fat or with a high-fat meal;",
      "patients with PKU 60 mg/kg/day with food (one patient 30 mg/kg/day)."
    ),
    regions = "Australia, USA and other sites (nine clinical sites)",
    notes = paste(
      "Pooled time-matched triplicate ECG and PK data from 120 of 260 enrolled subjects (Table S1); analyses fitted on proxy IDs (subject + period).",
      "No placebo arm, so the endpoint is DeltaQTcF rather than DeltaDeltaQTcF.",
      "Fitted with nlme in R 4.2.3; predictions with the 'contrast' package."
    )
  )

  ini({
    # Gao 2025 Methods 'Cardiodynamic evaluation and C-QTc modeling analysis':
    #   DeltaQTc_ij = (theta0 + eta0_i) + (theta1 + eta1_i) * C_ij
    #               + theta2j * Time_j + theta3 * (QTc_i,j=0 - mean QTc_0)
    #               + Cov_k,eff,i + eps_ij
    # with Cov = theta_k * (Cov - median) for continuous covariates and
    # theta_k * Cov for categorical ones. All values are from the
    # supplementary Table S4 ('Sepiapterin concentration-DeltaQTcF model
    # parameters'); every term is
    # additive on the linear ms scale.

    e0 <- fixed(0)
    label("Intercept on DeltaQTcF, set to zero in the final model (ms)")
    # Results 'C-QTc modeling analysis': 'The intercept was found to be
    # nonsignificant and was, therefore, set to zero.' The random effect on
    # the intercept is retained (Table S4 'BSV Intercept'). The
    # sepiapterin model uses the same LME structure as the BH4 model
    # (Results 'C-QTc modeling analysis'); like Table 3, Table S4 lists no
    # intercept row.

    slope <- -0.193
    label("Sepiapterin concentration-DeltaQTcF slope; 95% CI includes 0 (ms/(ng/mL))")
    # Table S4 'Slope of sepiapterin [theta1, ms/(ng/mL)]' = -0.193 (SE 0.27, 95% CI -0.719 to 0.333)

    cov_tad2h_e0 <- -0.87
    label("Effect of the 2 h nominal post-dose time on DeltaQTcF, additive (ms)")
    # Table S4 '2 hours post dose' = -0.87 (SE 1.12)

    cov_tad4h_e0 <- 3.18
    label("Effect of the 4 h nominal post-dose time on DeltaQTcF, additive (ms)")
    # Table S4 '4 hours post dose' = 3.18 (SE 1.13)

    cov_tad6h_e0 <- -0.051
    label("Effect of the 6 h nominal post-dose time on DeltaQTcF, additive (ms)")
    # Table S4 '6 hours post dose' = -0.051 (SE 1.96)

    cov_tad8h_e0 <- 1.40
    label("Effect of the 8 h nominal post-dose time on DeltaQTcF, additive (ms)")
    # Table S4 '8 hours post dose' = 1.40 (SE 1.07)

    cov_tad12h_e0 <- 2.51
    label("Effect of the 12 h nominal post-dose time on DeltaQTcF, additive (ms)")
    # Table S4 '12 hours post dose' = 2.51 (SE 1.34)

    cov_tad24h_e0 <- 3.80
    label("Effect of the 24 h nominal post-dose time on DeltaQTcF, additive (ms)")
    # Table S4 '24 hours post dose' = 3.80 (SE 1.19)

    cov_tad36h_e0 <- 3.18
    label("Effect of the 36 h nominal post-dose time on DeltaQTcF, additive (ms)")
    # Table S4 '36 hours post dose' = 3.18 (SE 1.32)

    cov_qtc_bl_e0 <- -0.19
    label("Effect of centered baseline QTcF on DeltaQTcF (ms/ms)")
    # Table S4 'Baseline QTcF' = -0.19 (SE 0.023)

    cov_fed_lowfat_e0 <- -5.52
    label("Effect of a low-fat meal versus fasted on DeltaQTcF, additive (ms)")
    # Table S4 'Low-fat meal (vs fasted)' = -5.52 (SE 1.16)

    cov_fed_highfat_e0 <- -3.97
    label("Effect of a high-fat meal versus fasted on DeltaQTcF, additive (ms)")
    # Table S4 'High-fat meal (vs fasted)' = -3.97 (SE 1.21)

    cov_age_e0 <- -0.078
    label("Effect of age centered at 31 years on DeltaQTcF (ms/year)")
    # Table S4 'Median corrected age (age - 31 years old)' = -0.078 (SE 0.040)

    # Table S4 'BSV Intercept (eta0, ms)' = 4.90 is a standard deviation;
    # variance = 4.90^2 = 24.01. No random effect on the slope is reported
    # in the final model.
    etae0 ~ 24.01

    addSd <- 5.65
    label("Additive residual error SD on DeltaQTcF (ms)")
    # Table S4 'Residual error (sigma, ms)' = 5.65 (SE 0.15)
  })

  model({
    # Nominal-time class: bin T_LASTDOSE to the nearest scheduled level.
    i_tad2h <- (T_LASTDOSE < 3)
    i_tad4h <- (T_LASTDOSE >= 3) * (T_LASTDOSE < 5)
    i_tad6h <- (T_LASTDOSE >= 5) * (T_LASTDOSE < 7)
    i_tad8h <- (T_LASTDOSE >= 7) * (T_LASTDOSE < 10)
    i_tad12h <- (T_LASTDOSE >= 10) * (T_LASTDOSE < 18)
    i_tad24h <- (T_LASTDOSE >= 18) * (T_LASTDOSE < 30)
    i_tad36h <- (T_LASTDOSE >= 30)

    tad_effect <- cov_tad2h_e0 * i_tad2h + cov_tad4h_e0 * i_tad4h +
      cov_tad6h_e0 * i_tad6h + cov_tad8h_e0 * i_tad8h +
      cov_tad12h_e0 * i_tad12h + cov_tad24h_e0 * i_tad24h +
      cov_tad36h_e0 * i_tad36h

    # Baseline QTcF centered on the approximate cohort mean (see QTC_BL notes).
    qtc_bl_ref <- 404
    qtc_bl_centered <- QTC_BL - qtc_bl_ref

    # Age centered on the median of 31 years (Table S4).
    age_centered <- AGE - 31

    e0_i <- e0 + etae0

    # Change from baseline in QTcF (ms)
    QTcF <- e0_i + slope * CP_SEPIAPTERIN_NGML + tad_effect +
      cov_qtc_bl_e0 * qtc_bl_centered +
      cov_fed_lowfat_e0 * FED_LOWFAT + cov_fed_highfat_e0 * FED_HIGHFAT +
      cov_age_e0 * age_centered
    QTcF ~ add(addSd)
  })
}
