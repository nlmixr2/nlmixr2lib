Li_2019_pretomanid_QTcB <- function() {
  description <- paste(
    "Concentration-QTc linear mixed-effects PD model for pretomanid",
    "and its combination partners in patients with tuberculosis, using",
    "Bazett's heart-rate correction QTcB = QT / RR^(1/2). The endpoint",
    "is change from time-matched baseline in QTcB (DeltaQTcB, ms),",
    "observed through the generic canonical QTc per the QTcB alias",
    "rule. Pooled from eight phase 2/3 studies (4,652 time-matched",
    "post-dose ECG + PK observations, 830 subjects). The final model is",
    "additive in three simultaneous linear concentration-DeltaQTc",
    "slopes -- pretomanid, the bedaquiline M2 metabolite, and",
    "moxifloxacin -- on a time-varying intercept:",
    "DeltaQTcB = intercept",
    "+ slope_pretomanid * CP_PRETOMANID_UGML",
    "+ slope_bedaquiline_m2 * CP_BEDAQUILINE_M2_UGML",
    "+ slope_moxifloxacin * CP_MOXIFLOXACIN_UGML + eps,",
    "intercept = secular_trend + cov_qtc_bl_e0 * (QTC_BL - 415) + eta,",
    "secular_trend = pmax_secular * (1 - exp(-k_secular * w)),",
    "where w is the week of treatment (model time t), QTC_BL is the",
    "subject's baseline QTcB centred on the cohort median of 415 ms,",
    "eta is the between-subject random intercept and eps the residual.",
    "The secular trend (asymptotic-exponential rise of the intercept,",
    "Pmax = 1.29 ms, onset rate lambda = 4.64 per week) replaces the",
    "paper's nonparametric per-study/visit/time intercept so the model",
    "is self-contained and simulatable. PD-only model: the three plasma",
    "concentrations (ug/mL) are supplied as time-varying covariate",
    "columns. Bazett over-corrects QT at the high pre-treatment heart",
    "rates of this cohort, giving the smallest secular trend of the",
    "three corrections. Companion files Li_2019_pretomanid_QTcN.R",
    "(primary, population-specific correction) and",
    "Li_2019_pretomanid_QTcF.R (Fridericia correction) report the same",
    "structure for the other two corrections.",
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
    concentration = "(observation QTc is the change from time-matched baseline in the Bazett-corrected QT interval QTcB = QT / RR^(1/2), ms, named with the generic QTc canonical per the QTcB alias rule; the driving covariates CP_PRETOMANID_UGML, CP_BEDAQUILINE_M2_UGML and CP_MOXIFLOXACIN_UGML are in ug/mL)"
  )

  covariateData <- list(
    CP_PRETOMANID_UGML = list(
      description = "Instantaneous pretomanid plasma concentration at the time of each ECG observation, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. Drives the linear",
        "concentration-DeltaQTcB slope term slope_pretomanid *",
        "CP_PRETOMANID_UGML (Li 2019 Table 1; slope 1.53 ms per",
        "ug/mL for QTcB). Observed, time-matched pretomanid plasma",
        "concentrations (Li 2019 Methods 'Data'). Typical steady-",
        "state maxima were 1.6, 3.2 and 6.2 ug/ml at 100, 200 and",
        "400 mg QD. Set to 0 outside the drug-exposure window."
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
        "CP_BEDAQUILINE_M2_UGML (Li 2019 Table 1; slope 19.6 ms per",
        "ug/mL for QTcB). The M2 metabolite, not the bedaquiline",
        "parent, is the active QTc component (Li 2019 Results 'Model",
        "development and final model'). Set to 0 outside the",
        "drug-exposure window."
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
        "CP_MOXIFLOXACIN_UGML (Li 2019 Table 1; slope 2.77 ms per",
        "ug/mL for QTcB). Set to 0 outside the drug-exposure window."
      ),
      source_name = "concentration_moxifloxacin (Li 2019 Eq. for DeltaQTc)"
    ),
    QTC_BL = list(
      description = "Subject's pre-treatment baseline QTcB (the Bazett-corrected QT interval, QT / RR^(1/2)), treated as a time-fixed per-subject covariate. Enters the intercept through the centred term cov_qtc_bl_e0 * (QTC_BL - 415). Set QTC_BL = 415 ms (the cohort median baseline QTcB) for the typical subject; the centred term then collapses to 0.",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. Baseline QTc was computed as the",
        "average of the pre-treatment ECGs (Li 2019 Methods 'Data').",
        "The paper centred the baseline on its median; the median",
        "baseline QTcB was 415 ms (Li 2019 Results 'Model",
        "development and final model'). The coefficient cov_qtc_bl_e0 =",
        "-0.251 is negative (regression-to-the-mean shrinkage). For",
        "the population-specific and Fridericia corrections the",
        "median baselines are 405 ms and 390 ms; see the companion",
        "files Li_2019_pretomanid_QTcN.R and Li_2019_pretomanid_QTcF.R."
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
      "secular trend plays the role of a placebo response). The final",
      "model developed on QTcN/QTcF was applied to QTcB. QTcB",
      "(Bazett, r = 1/2) over-corrects QT at the high pre-treatment",
      "heart rates of this cohort, so the decreasing heart rate on",
      "treatment deflates QTcB and gives the smallest secular trend",
      "of the three corrections (Pmax = 1.29 ms; Li 2019 Discussion).",
      "The nonparametric per-study/visit/time intercept of the",
      "published two-stage fit is represented here by its stage-2",
      "secular-trend form so the model is simulatable."
    )
  )

  paper_specific_parameters <- c("lk_secular")

  ini({
    # ==================================================================
    # Final concentration-DeltaQTcB model (Li 2019 Table 1, QTcB column,
    # and Table 2 secular-trend parameters, QTcB column). Bazett
    # correction QTcB = QT / RR^(1/2).
    # ==================================================================

    e0 <- fixed(0)
    label("Constant intercept offset of DeltaQTcB; 0 by construction, the secular trend carries the time course (ms)")

    slope_pretomanid <- 1.53
    label("Linear pretomanid concentration-DeltaQTcB slope (ms/(ug/mL))")
    # Li 2019 Table 1 QTcB 'Slope_pretomanid [ms/(ug/ml)]' = 1.53
    # (90% CI 1.18, 1.88).

    slope_bedaquiline_m2 <- 19.6
    label("Linear bedaquiline M2 metabolite concentration-DeltaQTcB slope (ms/(ug/mL))")
    # Li 2019 Table 1 QTcB 'Slope_M2 [ms/(ug/ml)]' = 19.6 (90% CI
    # 15.2, 24).

    slope_moxifloxacin <- 2.77
    label("Linear moxifloxacin concentration-DeltaQTcB slope (ms/(ug/mL))")
    # Li 2019 Table 1 QTcB 'Slope_moxifloxacin [ms/(ug/ml)]' = 2.77
    # (90% CI 1.77, 3.76).

    cov_qtc_bl_e0 <- -0.251
    label("Effect of centred baseline QTcB on the intercept; additive (ms/ms)")
    # Li 2019 Table 1 QTcB 'Slope_baseline' = -0.251 (90% CI -0.288,
    # -0.214). Multiplies (QTC_BL - 415).

    pmax_secular <- 1.29
    label("Asymptotic (steady-state) value of the secular-trend intercept (ms)")
    # Li 2019 Table 2 QTcB 'Pmax (ms)' = 1.29 (95% CI 1.19-1.38).

    lk_secular <- log(4.64)
    label("Log onset rate of the secular trend; lambda, log(2)/lambda = half-time to plateau (1/week)")
    # Li 2019 Table 2 QTcB 'lambda (1/wk)' = 4.64 (95% CI 2.69-6.6).

    etae0 ~ 110.25
    label("Between-subject variability of the intercept (variance, ms^2)")
    # Li 2019 Table 1 QTcB 'SD of the random effect of the intercept,
    # eta (ms)' = 10.5 (90% CI 9.95, 11.1); variance 10.5^2 = 110.25.

    addSd <- 10.8
    label("Additive residual error SD on DeltaQTcB (ms)")
    # Li 2019 Table 1 QTcB 'SD of the residual error, eps (ms)' = 10.8
    # (90% CI 10.6, 11.1).
  })

  model({
    # Model time t is the week of treatment, w (Li 2019 Table 2 /
    # Methods 'Secular trend').
    k_secular <- exp(lk_secular)
    secular <- pmax_secular * (1 - exp(-k_secular * t))

    # Median baseline QTcB, the centring reference (Li 2019 Results
    # 'Model development and final model': median baseline QTcB 415 ms).
    qtc_bl_ref <- 415
    qtc_bl_centered <- QTC_BL - qtc_bl_ref

    intercept <- e0 + secular + cov_qtc_bl_e0 * qtc_bl_centered + etae0

    ddqtc <- slope_pretomanid * CP_PRETOMANID_UGML +
      slope_bedaquiline_m2 * CP_BEDAQUILINE_M2_UGML +
      slope_moxifloxacin * CP_MOXIFLOXACIN_UGML

    # DeltaQTcB named with the generic QTc canonical per the QTcB
    # alias rule.
    QTc <- intercept + ddqtc

    QTc ~ add(addSd)
  })
}
