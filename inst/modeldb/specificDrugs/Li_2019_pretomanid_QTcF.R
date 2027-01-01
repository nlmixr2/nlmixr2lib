Li_2019_pretomanid_QTcF <- function() {
  description <- paste(
    "Concentration-QTc linear mixed-effects PD model for pretomanid",
    "and its combination partners in patients with tuberculosis, using",
    "Fridericia's heart-rate correction QTcF = QT / RR^(1/3). The",
    "endpoint is change from time-matched baseline in QTcF (DeltaQTcF,",
    "ms). Pooled from eight phase 2/3 studies (4,652 time-matched",
    "post-dose ECG + PK observations, 830 subjects). The final model is",
    "additive in three simultaneous linear concentration-DeltaQTc",
    "slopes -- pretomanid, the bedaquiline M2 metabolite, and",
    "moxifloxacin -- on a time-varying intercept:",
    "DeltaQTcF = intercept",
    "+ slope_pretomanid * CP_PRETOMANID_UGML",
    "+ slope_bedaquiline_m2 * CP_BEDAQUILINE_M2_UGML",
    "+ slope_moxifloxacin * CP_MOXIFLOXACIN_UGML + eps,",
    "intercept = secular_trend + cov_qtc_bl_e0 * (QTC_BL - 390) + eta,",
    "secular_trend = pmax_secular * (1 - exp(-k_secular * w)),",
    "where w is the week of treatment (model time t), QTC_BL is the",
    "subject's baseline QTcF centred on the cohort median of 390 ms,",
    "eta is the between-subject random intercept and eps the residual.",
    "The secular trend (asymptotic-exponential rise of the intercept,",
    "Pmax = 9.36 ms, onset rate lambda = 1.03 per week) replaces the",
    "paper's nonparametric per-study/visit/time intercept so the model",
    "is self-contained and simulatable. PD-only model: the three plasma",
    "concentrations (ug/mL) are supplied as time-varying covariate",
    "columns. This is the Fridericia-correction refit of the primary",
    "QTcN analysis; companion files Li_2019_pretomanid_QTcN.R (primary,",
    "population-specific correction) and Li_2019_pretomanid_QTcB.R",
    "(Bazett correction) report the same structure for the other two",
    "corrections.",
    sep = " "
  )

  reference <- paste(
    "Li H, Salinger DH, Everitt D, Li M, Del Parigi A, Mendel C,",
    "Nedelman JR. (2019). Long-Term Effects on QT Prolongation of",
    "Pretomanid Alone and in Combinations in Patients with Tuberculosis.",
    "Antimicrobial Agents and Chemotherapy 63(10):e00445-19.",
    "doi:10.1128/AAC.00445-19.",
    sep = " "
  )

  vignette <- "Li_2019_pretomanid_QTc"

  units <- list(
    time = "week",
    dosing = "(none; PD-only model driven by the week of treatment -- model time t -- and three time-varying plasma-concentration covariates)",
    concentration = "(observation QTcF is the change from time-matched baseline in the Fridericia-corrected QT interval QTcF = QT / RR^(1/3), ms; the driving covariates CP_PRETOMANID_UGML, CP_BEDAQUILINE_M2_UGML and CP_MOXIFLOXACIN_UGML are in ug/mL)"
  )

  covariateData <- list(
    CP_PRETOMANID_UGML = list(
      description = "Instantaneous pretomanid plasma concentration at the time of each ECG observation, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. Drives the linear",
        "concentration-DeltaQTcF slope term slope_pretomanid *",
        "CP_PRETOMANID_UGML (Li 2019 Table 1; slope 1.54 ms per",
        "ug/mL for QTcF). Observed, time-matched pretomanid plasma",
        "concentrations; only ECGs time matched with valid drug",
        "concentrations were used (Li 2019 Methods 'Data'). Typical",
        "steady-state maxima were 1.6, 3.2 and 6.2 ug/ml at 100, 200",
        "and 400 mg QD (Li 2019 Table 3). Set to 0 outside the",
        "drug-exposure window. The slope is on the ug/mL scale, so",
        "the covariate is supplied directly in ug/mL."
      ),
      source_name = "concentration_pretomanid (Li 2019 Eq. for DeltaQTc)"
    ),
    CP_BEDAQUILINE_M2_UGML = list(
      description = "Instantaneous plasma concentration of M2 (N-desmethyl-bedaquiline), the bedaquiline metabolite responsible for QTc prolongation, supplied as a time-varying covariate.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. Drives slope_bedaquiline_m2 *",
        "CP_BEDAQUILINE_M2_UGML (Li 2019 Table 1; slope 18.3 ms per",
        "ug/mL for QTcF). The M2 metabolite, not the bedaquiline",
        "parent, is the active QTc component (Li 2019 Results 'Model",
        "development and final model'). The mean Nix-TB BPaL M2",
        "concentration of 0.25 ug/ml was used for the BPaL",
        "simulations. Set to 0 outside the drug-exposure window."
      ),
      source_name = "concentration_M2 (Li 2019 Eq. for DeltaQTc)"
    ),
    CP_MOXIFLOXACIN_UGML = list(
      description = "Instantaneous moxifloxacin plasma concentration at the time of each ECG observation, supplied as a time-varying covariate.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. Drives slope_moxifloxacin *",
        "CP_MOXIFLOXACIN_UGML (Li 2019 Table 1; slope 2.47 ms per",
        "ug/mL for QTcF). Set to 0 outside the drug-exposure window."
      ),
      source_name = "concentration_moxifloxacin (Li 2019 Eq. for DeltaQTc)"
    ),
    QTC_BL = list(
      description = "Subject's pre-treatment baseline QTcF (the Fridericia-corrected QT interval, QT / RR^(1/3)), treated as a time-fixed per-subject covariate. Enters the intercept through the centred term cov_qtc_bl_e0 * (QTC_BL - 390). Set QTC_BL = 390 ms (the cohort median baseline QTcF) for the typical subject; the centred term then collapses to 0.",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. Baseline QTc was computed as the",
        "average of the pre-treatment ECGs (Li 2019 Methods 'Data').",
        "The paper centred the baseline on its median; the median",
        "baseline QTcF was 390 ms (Li 2019 Results 'Model development",
        "and final model'). The coefficient cov_qtc_bl_e0 = -0.362 is",
        "negative (regression-to-the-mean shrinkage). For the",
        "population-specific and Bazett corrections the median",
        "baselines are 405 ms and 415 ms; see the companion files",
        "Li_2019_pretomanid_QTcN.R and Li_2019_pretomanid_QTcB.R."
      ),
      source_name = "QTc_baseline (Li 2019 Eq. for intercept)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 830L,
    n_studies = 8L,
    n_observations = 4652L,
    age_range = "18-77 years; median 31",
    weight_range = "30-137.2 kg; median 53",
    sex_female_pct = round(100 * 345 / 830, 1),
    race_ethnicity = "Asian 16, Black 543, mixed 210, native Hawaiian/Pacific islander 1, other 47, White 13 (Li 2019 Table S1).",
    disease_state = paste(
      "Patients with pulmonary tuberculosis: drug-susceptible TB",
      "(656), multidrug-resistant TB (123), and extensively",
      "drug-resistant TB (51). Pooled from eight studies CL-007,",
      "CL-010, NC-001, NC-002, NC-003, NC-005, STAND and Nix-TB (Li",
      "2019 Methods 'Data')."
    ),
    dose_range = paste(
      "Pretomanid 0/50/100/150/200/600/1000/1200 mg; bedaquiline",
      "0/200/400/700 mg; moxifloxacin 0/400 mg; pyrazinamide",
      "0/1500 mg; linezolid 0/600 mg (Li 2019 Table S2). The",
      "recommended clinical pretomanid dose is 200 mg QD."
    ),
    regions = NA_character_,
    notes = paste(
      "PD-only concentration-QTc analysis; no placebo arms (the",
      "secular trend plays the role of a placebo response). Model",
      "development used QTcN and QTcF independently and reached the",
      "same final model. QTcF (Fridericia, r = 1/3) under-corrects",
      "QT at the high pre-treatment heart rates of this cohort and",
      "is reported as a supportive correction alongside the primary",
      "QTcN; its secular trend is correspondingly the largest of the",
      "three (Pmax = 9.36 ms) because the decreasing heart rate on",
      "treatment inflates QTcF (Li 2019 Discussion). The",
      "nonparametric per-study/visit/time intercept of the published",
      "two-stage fit is represented here by its stage-2 secular-trend",
      "form so the model is simulatable."
    )
  )

  paper_specific_parameters <- c("lk_secular")

  ini({
    # ==================================================================
    # Final concentration-DeltaQTcF model (Li 2019 Table 1, QTcF column,
    # and Table 2 secular-trend parameters, QTcF column). Fridericia
    # correction QTcF = QT / RR^(1/3).
    # ==================================================================

    e0 <- fixed(0)
    label("Constant intercept offset of DeltaQTcF; 0 by construction, the secular trend carries the time course (ms)")

    slope_pretomanid <- 1.54
    label("Linear pretomanid concentration-DeltaQTcF slope (ms/(ug/mL))")
    # Li 2019 Table 1 QTcF 'Slope_pretomanid [ms/(ug/ml)]' = 1.54
    # (90% CI 1.21, 1.88).

    slope_bedaquiline_m2 <- 18.3
    label("Linear bedaquiline M2 metabolite concentration-DeltaQTcF slope (ms/(ug/mL))")
    # Li 2019 Table 1 QTcF 'Slope_M2 [ms/(ug/ml)]' = 18.3 (90% CI
    # 14.1, 22.4).

    slope_moxifloxacin <- 2.47
    label("Linear moxifloxacin concentration-DeltaQTcF slope (ms/(ug/mL))")
    # Li 2019 Table 1 QTcF 'Slope_moxifloxacin [ms/(ug/ml)]' = 2.47
    # (90% CI 1.52, 3.41).

    cov_qtc_bl_e0 <- -0.362
    label("Effect of centred baseline QTcF on the intercept; additive (ms/ms)")
    # Li 2019 Table 1 QTcF 'Slope_baseline' = -0.362 (90% CI -0.397,
    # -0.327). Multiplies (QTC_BL - 390).

    pmax_secular <- 9.36
    label("Asymptotic (steady-state) value of the secular-trend intercept (ms)")
    # Li 2019 Table 2 QTcF 'Pmax (ms)' = 9.36 (95% CI 9.13-9.59).

    lk_secular <- log(1.03)
    label("Log onset rate of the secular trend; lambda, log(2)/lambda = half-time to plateau (1/week)")
    # Li 2019 Table 2 QTcF 'lambda (1/wk)' = 1.03 (95% CI 0.94-1.12).

    etae0 ~ 88.1721
    label("Between-subject variability of the intercept (variance, ms^2)")
    # Li 2019 Table 1 QTcF 'SD of the random effect of the intercept,
    # eta (ms)' = 9.39 (90% CI 8.88, 9.94); variance 9.39^2 = 88.1721.

    addSd <- 10.4
    label("Additive residual error SD on DeltaQTcF (ms)")
    # Li 2019 Table 1 QTcF 'SD of the residual error, eps (ms)' = 10.4
    # (90% CI 10.2, 10.6).
  })

  model({
    # Model time t is the week of treatment, w (Li 2019 Table 2 /
    # Methods 'Secular trend').
    k_secular <- exp(lk_secular)
    secular <- pmax_secular * (1 - exp(-k_secular * t))

    # Median baseline QTcF, the centring reference (Li 2019 Results
    # 'Model development and final model': median baseline QTcF 390 ms).
    qtc_bl_ref <- 390
    qtc_bl_centered <- QTC_BL - qtc_bl_ref

    intercept <- e0 + secular + cov_qtc_bl_e0 * qtc_bl_centered + etae0

    ddqtc <- slope_pretomanid * CP_PRETOMANID_UGML +
      slope_bedaquiline_m2 * CP_BEDAQUILINE_M2_UGML +
      slope_moxifloxacin * CP_MOXIFLOXACIN_UGML

    QTcF <- intercept + ddqtc

    QTcF ~ add(addSd)
  })
}
