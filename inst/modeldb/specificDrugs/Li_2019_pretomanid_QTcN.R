Li_2019_pretomanid_QTcN <- function() {
  description <- paste(
    "Concentration-QTc linear mixed-effects PD model for pretomanid",
    "and its combination partners in patients with tuberculosis, using",
    "the population-specific heart-rate correction QTcN = QT / RR^0.42",
    "(the paper's primary correction; r = 0.42 estimated from",
    "pretreatment QT-RR regression, between Fridericia's 0.33 and",
    "Bazett's 0.50). The endpoint is change from time-matched baseline",
    "in QTcN (DeltaQTcN, ms). Pooled from eight phase 2/3 studies",
    "(4,652 time-matched post-dose ECG + PK observations, 830 subjects).",
    "The final model is additive in three simultaneous linear",
    "concentration-DeltaQTc slopes -- pretomanid, the bedaquiline M2",
    "metabolite, and moxifloxacin -- on a time-varying intercept:",
    "DeltaQTcN = intercept",
    "+ slope_pretomanid * CP_PRETOMANID_UGML",
    "+ slope_bedaquiline_m2 * CP_BEDAQUILINE_M2_UGML",
    "+ slope_moxifloxacin * CP_MOXIFLOXACIN_UGML + eps,",
    "intercept = secular_trend + cov_qtc_bl_e0 * (QTC_BL - 405) + eta,",
    "secular_trend = pmax_secular * (1 - exp(-k_secular * w)),",
    "where w is the week of treatment (model time t), QTC_BL is the",
    "subject's baseline QTcN centred on the cohort median of 405 ms,",
    "eta is the between-subject random intercept and eps the residual.",
    "The secular trend (an asymptotic-exponential rise of the intercept",
    "over the first weeks of treatment, plateauing at Pmax = 3.99 ms",
    "with onset rate lambda = 2.3 per week) replaces the paper's",
    "nonparametric per-study/visit/time intercept so the model is",
    "self-contained and simulatable. PD-only model: the three plasma",
    "concentrations (ug/mL) are supplied as time-varying covariate",
    "columns; linezolid and pyrazinamide were tested and not retained",
    "(no significant QTc effect), and drug-drug interaction terms were",
    "not significant and were dropped. Companion files",
    "Li_2019_pretomanid_QTcF.R (Fridericia correction) and",
    "Li_2019_pretomanid_QTcB.R (Bazett correction) report the same",
    "structure refitted to the other two corrections.",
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
    concentration = "(observation QTcP is the change from time-matched baseline in the population-specific corrected QT interval QTcN = QT / RR^0.42, ms; the driving covariates CP_PRETOMANID_UGML, CP_BEDAQUILINE_M2_UGML and CP_MOXIFLOXACIN_UGML are in ug/mL)"
  )

  covariateData <- list(
    CP_PRETOMANID_UGML = list(
      description = "Instantaneous pretomanid plasma concentration at the time of each ECG observation, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. Drives the linear",
        "concentration-DeltaQTcN slope term slope_pretomanid *",
        "CP_PRETOMANID_UGML (Li 2019 Table 1; slope 1.61 ms per",
        "ug/mL for QTcN). In the source analysis these were observed,",
        "time-matched pretomanid plasma concentrations; only ECGs",
        "time matched with valid drug concentrations were used (Li",
        "2019 Methods 'Data'). Typical steady-state maximum",
        "concentrations of a DS-TB subject in the fed state were 1.6,",
        "3.2 and 6.2 ug/ml at 100, 200 and 400 mg QD (Li 2019 Table",
        "3). Set to 0 outside the drug-exposure window (the slope",
        "term then collapses to 0).",
        "The slope is reported on the ug/mL scale, so the covariate",
        "is supplied directly in ug/mL with no in-model rescaling."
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
        "CP_BEDAQUILINE_M2_UGML (Li 2019 Table 1; slope 19.3 ms per",
        "ug/mL for QTcN -- the steepest of the three drug slopes).",
        "Exploratory plots and prior knowledge identified the M2",
        "metabolite, not the bedaquiline parent, as the active QTc",
        "component, so plasma M2 concentrations were used (Li 2019",
        "Results 'Model development and final model'). The mean M2",
        "concentration observed in the Nix-TB BPaL study, 0.25 ug/ml,",
        "was used for the BPaL simulations (Li 2019 Table 4). Set to",
        "0 outside the drug-exposure window."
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
        "CP_MOXIFLOXACIN_UGML (Li 2019 Table 1; slope 2.60 ms per",
        "ug/mL for QTcN). Moxifloxacin was a significant QTc",
        "contributor in the pa+mox+pyr and four-drug combinations",
        "(Li 2019 Table S2). Set to 0 outside the drug-exposure",
        "window."
      ),
      source_name = "concentration_moxifloxacin (Li 2019 Eq. for DeltaQTc)"
    ),
    QTC_BL = list(
      description = "Subject's pre-treatment baseline QTcN (the population-specific corrected QT interval, QT / RR^0.42), treated as a time-fixed per-subject covariate. Enters the intercept through the centred term cov_qtc_bl_e0 * (QTC_BL - 405). Set QTC_BL = 405 ms (the cohort median baseline QTcN) for the typical subject; the centred term then collapses to 0.",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. Baseline QTc was computed as the",
        "average of the pre-treatment ECGs (screening, day before",
        "start, and day-1 predose; Li 2019 Methods 'Data'). The",
        "paper centred the baseline on its median; the median",
        "baseline QTcN was 405 ms (Li 2019 Results 'Model development",
        "and final model'). The coefficient cov_qtc_bl_e0 = -0.305 is",
        "negative (regression-to-the-mean shrinkage: subjects with a",
        "higher-than-median baseline have a smaller predicted",
        "DeltaQTc). For the Fridericia and Bazett corrections the",
        "median baselines are 390 ms and 415 ms respectively; see",
        "the companion files Li_2019_pretomanid_QTcF.R and",
        "Li_2019_pretomanid_QTcB.R, which use the same QTC_BL",
        "canonical covariate with their own centring reference."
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
      "2019 Methods 'Data'). Patients with TB tend to have elevated",
      "heart rates (median baseline 88.5 bpm) that normalize on",
      "treatment, which motivated the population-specific QTcN",
      "correction."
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
      "secular trend plays the role of a placebo response). Mixed-",
      "effects modelling was performed with the nlme package in R",
      "v3.3.2 (Li 2019 Methods 'Software'). Model development used",
      "QTcN and QTcF independently and reached the same final model,",
      "which was then applied to QTcB. QTcN (r = 0.42) was the",
      "primary correction because it showed no residual correlation",
      "with heart rate (Li 2019 Fig. 2). Drug-drug interaction terms",
      "and the linezolid and pyrazinamide slopes were not retained",
      "(P >= 0.001). The nonparametric per-study/visit/time intercept",
      "of the published two-stage fit is represented here by its",
      "stage-2 secular-trend form so the model is simulatable."
    )
  )

  paper_specific_parameters <- c("lk_secular")

  ini({
    # ==================================================================
    # Final concentration-DeltaQTcN model (Li 2019 Table 1, QTcN column,
    # and Table 2 secular-trend parameters, QTcN column). Primary
    # correction QTcN = QT / RR^0.42. Estimates are reported with 90%
    # CIs (Table 1) / 95% CIs (Table 2); point estimates used here.
    # ==================================================================

    # Constant intercept offset. The time-dependent part of the
    # intercept is carried by the secular trend (0 at treatment start),
    # and the per-subject random intercept by etae0; the fixed constant
    # offset is therefore 0 by construction (DeltaQTc from baseline is 0
    # at week 0, median baseline, zero concentrations). Kept so the
    # between-subject random intercept has a home (etae0).
    e0 <- fixed(0)
    label("Constant intercept offset of DeltaQTcN; 0 by construction, the secular trend carries the time course (ms)")

    slope_pretomanid <- 1.61
    label("Linear pretomanid concentration-DeltaQTcN slope (ms/(ug/mL))")
    # Li 2019 Table 1 QTcN 'Slope_pretomanid [ms/(ug/ml)]' = 1.61
    # (90% CI 1.28, 1.94). Bare linear scale (reported on ug/mL).

    slope_bedaquiline_m2 <- 19.3
    label("Linear bedaquiline M2 metabolite concentration-DeltaQTcN slope (ms/(ug/mL))")
    # Li 2019 Table 1 QTcN 'Slope_M2 [ms/(ug/ml)]' = 19.3 (90% CI
    # 15.2, 23.3). The M2 metabolite is the active QTc component.

    slope_moxifloxacin <- 2.60
    label("Linear moxifloxacin concentration-DeltaQTcN slope (ms/(ug/mL))")
    # Li 2019 Table 1 QTcN 'Slope_moxifloxacin [ms/(ug/ml)]' = 2.60
    # (90% CI 1.66, 3.54).

    cov_qtc_bl_e0 <- -0.305
    label("Effect of centred baseline QTcN on the intercept; additive (ms/ms)")
    # Li 2019 Table 1 QTcN 'Slope_baseline' = -0.305 (90% CI -0.342,
    # -0.268). Multiplies (QTC_BL - 405), the median-centred baseline.

    # ------------------------------------------------------------------
    # Secular trend (Li 2019 Table 2, QTcN): the per-study/visit/time
    # intercept, as a function of treatment week w, rises as
    #   Ew = Pmax * (1 - exp(-lambda * w)).
    # ------------------------------------------------------------------
    pmax_secular <- 3.99
    label("Asymptotic (steady-state) value of the secular-trend intercept (ms)")
    # Li 2019 Table 2 QTcN 'Pmax (ms)' = 3.99 (95% CI 3.87-4.11). Bare
    # scale: a secular shift of the placebo-analogue intercept can in
    # principle be of either sign.

    lk_secular <- log(2.3)
    label("Log onset rate of the secular trend; lambda, log(2)/lambda = half-time to plateau (1/week)")
    # Li 2019 Table 2 QTcN 'lambda (1/wk)' = 2.3 (95% CI 1.92-2.67).
    # Log-transformed because the rate is strictly positive.

    # ------------------------------------------------------------------
    # Between-subject random intercept (Li 2019 Table 1 'SD of the
    # random effect of the intercept, eta'). Additive on the intercept.
    # ------------------------------------------------------------------
    etae0 ~ 91.7764
    label("Between-subject variability of the intercept (variance, ms^2)")
    # Li 2019 Table 1 QTcN 'SD of the random effect of the intercept,
    # eta (ms)' = 9.58 (90% CI 9.06, 10.1); variance 9.58^2 = 91.7764.

    # ------------------------------------------------------------------
    # Residual error (Li 2019 Table 1 'SD of the residual error, eps').
    # ------------------------------------------------------------------
    addSd <- 10.2
    label("Additive residual error SD on DeltaQTcN (ms)")
    # Li 2019 Table 1 QTcN 'SD of the residual error, eps (ms)' = 10.2
    # (90% CI 10.1, 10.4).
  })

  model({
    # Model time t is the week of treatment, w (Li 2019 Table 2 /
    # Methods 'Secular trend'). The secular trend is the asymptotic-
    # exponential rise of the intercept over the first weeks of
    # treatment, replacing the published nonparametric intercept.
    k_secular <- exp(lk_secular)
    secular <- pmax_secular * (1 - exp(-k_secular * t))

    # Median baseline QTcN, the centring reference (Li 2019 Results
    # 'Model development and final model': median baseline QTcN 405 ms).
    qtc_bl_ref <- 405
    qtc_bl_centered <- QTC_BL - qtc_bl_ref

    # Intercept: secular trend + median-centred baseline effect +
    # between-subject random intercept (Li 2019 Eq. for intercept).
    intercept <- e0 + secular + cov_qtc_bl_e0 * qtc_bl_centered + etae0

    # Additive concentration-DeltaQTc effects of the three retained
    # drugs (Li 2019 Eq. for DeltaQTc; interaction terms dropped).
    ddqtc <- slope_pretomanid * CP_PRETOMANID_UGML +
      slope_bedaquiline_m2 * CP_BEDAQUILINE_M2_UGML +
      slope_moxifloxacin * CP_MOXIFLOXACIN_UGML

    # DeltaQTcN: change from time-matched baseline in the population-
    # specific corrected QT interval, named QTcP (population-based
    # correction) per the observation-variable canonical.
    QTcP <- intercept + ddqtc

    QTcP ~ add(addSd)
  })
}
