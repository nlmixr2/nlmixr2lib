Vaddady_2024_quizartinib_QTcF <- function() {
  description <- paste(
    "Population concentration-QTcF pharmacodynamic model for oral quizartinib",
    "in adults with newly diagnosed FLT3-internal-tandem-duplication-positive",
    "acute myeloid leukemia from the Phase 3 QuANTUM-First trial (Vaddady",
    "2024). Direct-response Emax model (Hill exponent fixed to 1) linking",
    "time-matched observed quizartinib plasma concentrations to the absolute",
    "Fridericia-corrected QT interval (QTcF, ms); adding the active metabolite",
    "AC886 did not improve the fit and was not retained. Baseline QTcF",
    "(409 ms at age 56 years without hypokalaemia) includes empirical",
    "clock-time decile shifts for the 3rd decile (10:18 < clock time <= 10:54,",
    "-1.68 ms) and 10th decile (>15:36, -1.18 ms), multiplied by an",
    "exponential age effect centred at 56 years and a fractional shift for",
    "time-varying hypokalaemia (serum potassium < 3.5 mmol/L). Interindividual",
    "variability is exponential on baseline QTcF and EC50, additive on Emax,",
    "and exponential on the additive residual error SD (13.2 ms). PD-only",
    "model: quizartinib plasma concentration is supplied as the time-varying",
    "covariate CP_QUIZARTINIB_NGML (ng/mL), which can be measured directly or",
    "generated from the companion population PK model Vaddady_2024_quizartinib."
  )
  reference <- paste(
    "Vaddady P, Smania G, Nakayama S, Inoue H, Kurumaddali A, Abutarif M,",
    "Zheng M. Concentration-QTcF analysis of quizartinib in patients with",
    "newly diagnosed FLT3-internal-tandem-duplication-positive acute myeloid",
    "leukemia. Clin Transl Sci. 2024;17(11):e70065. doi:10.1111/cts.70065.",
    "Companion population PK model: modellib('Vaddady_2024_quizartinib')",
    "(doi:10.1111/cts.70074)."
  )
  vignette <- "Vaddady_2024_quizartinib_QTcF"
  paper_specific_etas <- c("eta_re_add")
  units <- list(
    time = "h",
    dosing = "(none; PD-only model driven by time-matched quizartinib plasma concentration CP_QUIZARTINIB_NGML)",
    concentration = "(observation QTcF is the absolute Fridericia-corrected QT interval in ms; driving covariate CP_QUIZARTINIB_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_QUIZARTINIB_NGML = list(
      description = "Observed (or externally predicted) quizartinib plasma concentration time-matched to each ECG measurement",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying. Drives the direct-response Emax drug effect",
        "EFF_drug = (emax + etaemax) * C^hill / (C^hill + ec50^hill) with",
        "hill fixed to 1 (Vaddady 2024 Equation 10 and Supplement 2 NONMEM",
        "$PRED). Set to 0 for placebo and pre-dose records. Vaddady 2024 used",
        "time-matched observed concentrations (within <=30 min post-dose or",
        "<=90 min pre-dose) rather than PK model predictions due to high",
        "shrinkage on absorption parameters; predicted concentrations from",
        "modellib('Vaddady_2024_quizartinib') (Cc, ng/mL) can also be used."
      ),
      source_name = "QUIZCONC"
    ),
    TCLOCK = list(
      description = "Wall-clock time of day at the ECG measurement (0-24 h)",
      units = "hour",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per record in decimal hours (0-24). Vaddady 2024",
        "Equation 11 and Supplement 2 NONMEM $PRED retain two empirical",
        "clock-time decile shifts on baseline QTcF before covariate",
        "multiplication: -1.68 ms when 10.3 < TCLOCK <= 10.9 (10:18 to 10:54,",
        "3rd decile) and -1.18 ms when TCLOCK > 15.6 (after 15:36, 10th",
        "decile), with 0 ms otherwise."
      ),
      source_name = "CTIME"
    ),
    AGE = list(
      description = "Patient age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed baseline covariate. Enters baseline QTcF exponentially",
        "as exp(cov_age_rbase * (AGE - 56)), centred at the cohort median of",
        "56.0 years (Vaddady 2024 Table 1, Equation 11, and Supplement 2",
        "NONMEM $PRED: BASEAGEYBL = EXP(THETA(18)*(AGEYBL - 56)))."
      ),
      source_name = "AGEYBL"
    ),
    DIS_HYPOKALEMIA = list(
      description = "Hypokalaemia status indicator at the time of ECG (1 = serum potassium < 3.5 mmol/L, 0 = serum potassium >= 3.5 mmol/L)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no hypokalaemia, serum potassium >= 3.5 mmol/L; 474/531 = 89.3% at baseline per Table 1)",
      notes = paste(
        "Time-varying binary indicator derived from serum potassium with a",
        "cut-off of 3.5 mmol/L (Vaddady 2024 Table 1 footnote a, Equation 11,",
        "and Supplement 2 NONMEM $PRED). Multiplies baseline QTcF by",
        "(1 + cov_dis_hypokalemia_rbase) = 1.00997 when hypokalaemia is present."
      ),
      source_name = "HYPOK"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened on baseline QTcF and Emax by SCM (Table 1; median 70.3 kg, range 36.8-152 kg); not retained in the final model."
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened on baseline QTcF and Emax by SCM (Table 1; 288 female [54.2%], 243 male [45.8%]); not retained in the final model."
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Race (White 59.5%, Asian 29.4%, Black 1.3%, American Indian 0.2%, Other 9.6%; Table 1) was screened on baseline QTcF and Emax by SCM; not retained."
    ),
    RACE_BLACK = list(
      description = "Black race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened as part of race on baseline QTcF and Emax by SCM (Table 1; 7/531 = 1.3%); not retained."
    ),
    CALCIUM = list(
      description = "Time-varying serum calcium concentration",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened on baseline QTcF and Emax by SCM (Table 1; baseline median 2.22 mM, range 1.00-2.71 mM). Statistically significant on Emax during SCM but estimated with high uncertainty, increased Emax IIV, and not supported graphically (Figure S4); not retained."
    ),
    CONMED_BETABLOCKER = list(
      description = "Time-varying concomitant beta-blocker use",
      units = "(binary)",
      type = "binary",
      notes = "Screened on baseline QTcF and Emax by SCM (Table 1; weak beta-blockers 32/531 = 6.0% at baseline); not retained."
    ),
    CP_AC886_NGML = list(
      description = "Time-matched plasma concentration of active metabolite AC886",
      units = "ng/mL",
      type = "continuous",
      notes = "Tested as an additive Emax term alongside quizartinib (Supplement 2 NONMEM $PRED carries EMAX_M = 0 FIX, EC50_M = 0 FIX, GAMMA_M = 1 FIX); did not significantly improve fit after accounting for quizartinib and was not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 531L,
    n_studies = 1L,
    n_observations = "22,764 triplicate QTcF observations (15,477 from 268 patients in the placebo arm; 7,287 from 263 patients in the quizartinib arm)",
    age_range = "20.0-75.0 years (median 56.0)",
    age_median = "56.0 years",
    weight_range = "36.8-152 kg (median 70.3)",
    weight_median = "70.3 kg",
    sex_female_pct = 54.2,
    race_ethnicity = c(
      White = 59.5,
      Asian = 29.4,
      Other = 9.6,
      Black = 1.3,
      "American Indian" = 0.2
    ),
    disease_state = "Newly diagnosed FLT3-internal-tandem-duplication-positive acute myeloid leukemia (AML) in the Phase 3 QuANTUM-First trial (NCT02668653)",
    dose_range = paste(
      "Oral quizartinib (or placebo) 40 mg QD during induction (with cytarabine",
      "plus daunorubicin or idarubicin) and consolidation (with high-dose",
      "cytarabine), then continuation monotherapy starting at 30 mg QD and",
      "escalating to 60 mg QD on Day 15 if QTcF <= 450 ms; dose reductions to",
      "30 mg (adverse events / QTcF prolongation) or 20 mg (concomitant strong",
      "CYP3A inhibitors)"
    ),
    regions = "Multinational (Phase 3 QuANTUM-First trial)",
    co_medication = paste(
      "At baseline (Table 1): concomitant QT-prolonging drugs 333/531 (62.7%),",
      "weak beta-blockers 32/531 (6.0%), induction anthracycline idarubicin",
      "303/531 (57.1%), daunorubicin 210/531 (39.5%), none 17/531 (3.2%),",
      "missing 1/531 (0.2%). Baseline hypokalaemia (<3.5 mmol/L): 57/531 (10.7%);",
      "baseline serum calcium median 2.22 mM (range 1.00-2.71); baseline serum",
      "magnesium median 0.860 mM (range 0.410-2.08)."
    ),
    notes = paste(
      "Baseline demographics are Vaddady 2024 Table 1 (531 of 539 randomized",
      "patients had >=1 QTcF observation with a time-matched PK sample).",
      "Individual triplicate ECG QTcF measurements (not averaged) were",
      "analysed in NONMEM 7.5 with FOCE-I. Concomitant QT-prolonging drugs,",
      "serum magnesium, and induction anthracycline (daunorubicin/idarubicin)",
      "were also screened on baseline QTcF and Emax by SCM and not retained.",
      "A sensitivity analysis excluding observations affected by QTcF-based",
      "dose reductions (20,455 observations from 531 patients) confirmed",
      "consistent DeltaQTcF predictions (Table 2, Figure 5)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # STRUCTURAL PARAMETERS -- Vaddady 2024 Table 2 ('Final model') and
    # Equations 9-11. Supplement 2 ($THETA) provides the NONMEM structure
    # and initial estimates from the prior run (e.g. BASE = 409.329,
    # HDEC3 = -1.74151, HDEC10 = -1.24742, EMAX = 35.1501, EC50 = 260.52);
    # final parameter estimates below follow Table 2 verbatim.
    # ------------------------------------------------------------------
    lrbase <- log(409)
    label("Typical baseline QTcF at age 56 years without hypokalaemia outside deciles 3 and 10 (ms)") # Table 2 'Baseline' = 409 ms (RSE 0.192%); Eq. 11

    cov_tclock_decile3_rbase <- -1.68
    label("Additive baseline QTcF shift for 3rd clock-time decile, 10:18 < TCLOCK <= 10:54 (ms)") # Table 2 'Fixed time effect for 3rd decile of clock time' = -1.68 ms (RSE 33.9%); Eq. 11

    cov_tclock_decile10_rbase <- -1.18
    label("Additive baseline QTcF shift for 10th clock-time decile, TCLOCK > 15:36 (ms)") # Table 2 'Fixed time effect for 10th decile of clock time' = -1.18 ms (RSE 54.7%); Eq. 11

    emax <- 35.2
    label("Typical maximum quizartinib drug effect Emax on QTcF (ms)") # Table 2 'Emax' = 35.2 ms (RSE 8.56%); Eq. 10

    lec50 <- log(260)
    label("Quizartinib plasma concentration producing half-maximal QTcF effect EC50 (ng/mL)") # Table 2 'EC50' = 260 ng/mL (RSE 14.2%); Eq. 10

    hill <- fixed(1)
    label("Hill exponent on quizartinib concentration in the Emax drug effect (unitless)") # Supplement 2 $THETA '1 FIX ; 14_GAMMA_P'; Eq. 10

    # ------------------------------------------------------------------
    # COVARIATE EFFECTS ON BASELINE QTcF -- Table 2 and Equation 11
    # ------------------------------------------------------------------
    cov_age_rbase <- 0.000800
    label("Exponential age coefficient on baseline QTcF centred at 56 years (1/year)") # Table 2 'Age effect on Baseline' = 0.000800 1/year (RSE 17.7%); Eq. 11

    cov_dis_hypokalemia_rbase <- 0.00997
    label("Fractional change in baseline QTcF with hypokalaemia (unitless)") # Table 2 'Hypokalaemia effect on Baseline' = 0.00997 (RSE 21.2%); Eq. 11

    # ------------------------------------------------------------------
    # INTERINDIVIDUAL VARIABILITY -- Table 2 and Supplement 2 $OMEGA
    # ------------------------------------------------------------------
    # Table 2 reports exponential IIV parameters in a column headed '(CV)'
    # on the approximate SD scale omega (matching Supplement 2 $OMEGA:
    # 0.0410^2 = 0.001681 vs 0.00168233; 0.741^2 = 0.549081 vs 0.549983;
    # 0.312^2 = 0.097344 vs 0.0975042) and additive Emax IIV as an SD in
    # ms (30.7^2 = 942.49 vs 943.562). nlmixr2 takes variances.
    etalrbase ~ 0.0410^2 # Table 2 'IIV Baseline (CV)' = 0.0410 (RSE 3.34%, SHR 1.22%); omega^2
    etaemax ~ 30.7^2 # Table 2 'IIV Emax (ms)' = 30.7 ms (RSE 9.77%, SHR 15.9%); additive variance
    etalec50 ~ 0.741^2 # Table 2 'IIV EC50 (CV)' = 0.741 (RSE 17.6%, SHR 46.2%); omega^2
    eta_re_add ~ 0.312^2 # Table 2 'IIV RUV (CV)' = 0.312 (RSE 4.23%, SHR 4.49%); omega^2

    # ------------------------------------------------------------------
    # RESIDUAL UNEXPLAINED VARIABILITY -- Table 2 and Equation 4
    # ------------------------------------------------------------------
    addSd <- 13.2
    label("Additive residual error SD on QTcF before IIV scaling (ms)") # Table 2 'Additive RUV' = 13.2 ms (RSE 1.53%, SHR 0.307%); Supplement 2 $SIGMA = 173.276 (~= 13.16^2)
  })

  model({
    # Reference age for baseline QTcF centring (Table 1 median, Equation 11).
    ref_age <- 56

    # Empirical clock-time decile indicators (Supplement 2 $PRED; Equation 11):
    # 3rd decile: 10.3 < TCLOCK <= 10.9 (10:18 to 10:54)
    # 10th decile: TCLOCK > 15.6 (after 15:36)
    hdec3 <- (TCLOCK > 10.3) * (TCLOCK <= 10.9)
    hdec10 <- (TCLOCK > 15.6)

    base_time <- cov_tclock_decile3_rbase * hdec3 + cov_tclock_decile10_rbase * hdec10

    # Covariate effects on baseline QTcF (Equations 5, 6, 7, 11).
    base_cov <- exp(cov_age_rbase * (AGE - ref_age)) *
      (1 + cov_dis_hypokalemia_rbase * DIS_HYPOKALEMIA)

    # Individual baseline QTcF (Supplement 2 $PRED: TVBASE = BASECOV * (THETA(1) + BASETIME);
    # BASE = TVBASE * EXP(ETA(1))).
    rbase <- (exp(lrbase) + base_time) * base_cov * exp(etalrbase)

    # Direct-response Emax drug effect of quizartinib (Equation 10, Supplement 2 $PRED).
    # Additive IIV on Emax; log-normal IIV on EC50; Hill exponent fixed to 1.
    emax_i <- emax + etaemax
    ec50_i <- exp(lec50 + etalec50)

    if (CP_QUIZARTINIB_NGML > 0) {
      eff_drug <- emax_i * CP_QUIZARTINIB_NGML^hill /
        (CP_QUIZARTINIB_NGML^hill + ec50_i^hill)
    } else {
      eff_drug <- 0
    }

    # Predicted absolute QTcF (ms, Equation 9).
    QTcF <- rbase + eff_drug

    # Additive residual error with log-normal IIV on the residual SD
    # (Equation 4: Y = Yhat + eps_add * exp(eta_RUV); Supplement 2 $PRED).
    sd_qtc <- addSd * exp(eta_re_add)
    QTcF ~ add(sd_qtc)
  })
}
