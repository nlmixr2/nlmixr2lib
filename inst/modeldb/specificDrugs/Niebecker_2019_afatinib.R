Niebecker_2019_afatinib <- function() {
  description <- paste(
    "Joint longitudinal ordered-categorical first-order Markov logistic",
    "regression model of daily diarrhea and rash/acne CTCAE severity grades",
    "(0, 1, 2, >= 3) in patients with solid tumors receiving oral afatinib",
    "monotherapy across six phase II/III studies (Studies A-F, n = 769;",
    "externally evaluated on Study G / LUX-Lung 3, n = 229; Niebecker 2019).",
    "Daily afatinib exposure is computed from actual daily dose and individual",
    "empirical Bayes exposure scaling factors from the Freiwald 2014 popPK",
    "model via auc_daily = EXPOSURE_FACTOR_AFATINIB * (DOSE_AFATINIB_MG /",
    "70)^0.485 * DOSE_AFATINIB_MG (ng/mL daily average concentration). For",
    "diarrhea, exposure enters a first-order effect compartment with tolerance",
    "on EC50 driven by cumulative days on treatment (days_on_treatment_cum)",
    "and multiplicative Emax penalties after the first day of grade >= 2",
    "diarrhea or grade >= 1 rash/acne. For rash/acne, exposure passes through",
    "a two-stage transit/effect cascade with faster off-treatment washout",
    "(asymmetry factor 1.78 when dose = 0), and tolerance on EC50 is driven by",
    "a first-order exposure moderator compartment (re-sensitization half-life",
    "33.2 days). Random effects on diarrhea and rash/acne Emax are correlated",
    "(r = 0.753). All 16 diarrhea and 16 rash/acne daily transition",
    "probabilities are emitted as algebraic outputs for day-by-day Markov",
    "clinical trial simulation alongside the three sister Table S2 trial",
    "execution models."
  )
  reference <- paste(
    "Niebecker R, Maas H, Staab A, Freiwald M, Karlsson MO.",
    "Modeling Exposure-Driven Adverse Event Time Courses in Oncology",
    "Exemplified by Afatinib.",
    "CPT Pharmacometrics Syst Pharmacol. 2019;8(4):230-239.",
    "doi:10.1002/psp4.12384. PMCID: PMC6482278.",
    "Final parameter estimates from Table S1 (Supplement 5); structural",
    "equations from Supplemental Material S1 (Supplement 8) and the NONMEM",
    "control stream pkae_estimation.mod in Data S2 (Supplement 10).",
    "Individual afatinib exposure factors (EXPOSURE_FACTOR_AFATINIB) derive",
    "from Freiwald M et al., Cancer Chemother Pharmacol. 2014;73:759-770.",
    "Sister trial-execution models from Table S2:",
    "modellib('Niebecker_2019_afatinib_dropout_progression'),",
    "modellib('Niebecker_2019_afatinib_dropout_other'),",
    "modellib('Niebecker_2019_afatinib_dose_reduction_other')."
  )
  vignette <- "Niebecker_2019_afatinib"
  paper_specific_parameters <- c(
    "asym_washout_rash",
    "scale_prev1_diarrhea",
    "scale_prev23_diarrhea",
    "scale_prev123_rash"
  )
  paper_specific_parameter_pattern <- "^b[1-3][0-3]_(diarrhea|rash)$"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ng/mL",
    outcome = "daily diarrhea and rash/acne CTCAE grade transition probabilities (fraction)"
  )

  compartmentData <- list(
    effect_diarrhea = list(
      analyte = "afatinib",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    days_on_treatment_cum = list(
      analyte = "cumulative days on afatinib treatment",
      units = "day",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect_rash1 = list(
      analyte = "afatinib",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect_rash2 = list(
      analyte = "afatinib",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    moderator = list(
      analyte = "afatinib",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    DOSE_AFATINIB_MG = list(
      description = "Actual administered daily oral afatinib dose on the current record; 0 on off-treatment or treatment-interruption days",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying daily dosing history (50, 40, 30, 20 or 0 mg in Studies",
        "A-G; Table 2). Enters daily exposure as",
        "auc_daily = EXPOSURE_FACTOR_AFATINIB * (DOSE_AFATINIB_MG / 70)^0.485",
        "* DOSE_AFATINIB_MG, sets the active-treatment indicator on_treatment",
        "= 1 when DOSE_AFATINIB_MG > 1 (pkae_estimation.mod line 64), and",
        "triggers the rash/acne off-treatment washout asymmetry factor when",
        "DOSE_AFATINIB_MG == 0 (line 56)."
      ),
      source_name = "ADOS"
    ),
    EXPOSURE_FACTOR_AFATINIB = list(
      description = "Individual dose-normalized afatinib exposure scaling factor from Freiwald 2014 popPK empirical Bayes estimates",
      units = "ng/mL/mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. Multiplies (DOSE_AFATINIB_MG / 70)^0.485 *",
        "DOSE_AFATINIB_MG to give individual daily afatinib exposure in ng/mL",
        "(numerically equal to daily AUC in ng*day/mL = Cavg,24h), matching",
        "Table S1 EC50 and TC50 units (ng/mL). Typical value is ~0.985",
        "ng/mL/mg for Freiwald 2014 typical CL/F = 42.3 L/h (1015.2 L/day);",
        "the mock patient in Data S1 (supplement9.csv) carries AFEXP = 1.35."
      ),
      source_name = "AFEXP"
    ),
    AE_HISTORY_DIARRHEA_GE2 = list(
      description = "Time-varying cumulative on-treatment history indicator for CTCAE grade >= 2 diarrhea",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no prior CTCAE grade >= 2 diarrhea during treatment)",
      notes = paste(
        "Monotonic ever-had flag carried forward across days: 0 before the",
        "first day with CTCAE grade >= 2 diarrhea and 1 on every day after",
        "that day (pkae_estimation.mod lines 39 and 305:",
        "IF(PDVDIAR.GE.2.OR.PMAXDVDIAR.EQ.1) MAXDVDIAR=1). Multiplies",
        "diarrhea Emax by (1 + cov_ae_history_diarrhea_ge2_emax_diarrhea) =",
        "1.0968 (Table S1 Penalty Prev_Diar = +9.68%)."
      ),
      source_name = "MAXDVDIAR"
    ),
    AE_HISTORY_RASH_GE1 = list(
      description = "Time-varying cumulative on-treatment history indicator for CTCAE grade >= 1 rash/acne",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no prior CTCAE grade >= 1 rash/acne during treatment)",
      notes = paste(
        "Monotonic ever-had flag carried forward across days: 0 before the",
        "first day with CTCAE grade >= 1 rash/acne and 1 on every day after",
        "that day (pkae_estimation.mod lines 40 and 306:",
        "IF(PDVRASH.GE.1.OR.PMAXDVRASH.EQ.1) MAXDVRASH=1). Multiplies",
        "diarrhea Emax by (1 + cov_ae_history_rash_ge1_emax_diarrhea) = 1.142",
        "(Table S1 Penalty Prev_Rash = +14.2%)."
      ),
      source_name = "MAXDVRASH"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 769L,
    n_studies = 6L,
    n_observations = "162,597 patient-days with AE status observations (102,888 after protocol-deviation censoring) in Studies A-F; plus 229 patients and 106,435 patient-days in external evaluation Study G (Table 1)",
    age_range = "Adult oncology patients (per-study age range not tabulated in Niebecker 2019)",
    weight_range = "Not tabulated in Niebecker 2019",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Patients with various advanced/metastatic solid tumors receiving",
      "afatinib monotherapy across seven phase II/III studies (Table 1):",
      "Study A (HER2-negative metastatic breast cancer, n = 50), Study B",
      "(HER2-positive metastatic breast cancer, n = 41), Study C (LUX-Lung 2,",
      "EGFR-mutation-positive NSCLC, n = 129), Study D (LUX-Lung 1, NSCLC",
      "post-erlotinib/gefitinib, n = 390), Study E (SCCHN, n = 97), Study F",
      "(LUX-Lung 4, Japanese NSCLC, n = 62); external evaluation Study G",
      "(LUX-Lung 3, EGFR-mutation-positive NSCLC, n = 229)."
    ),
    dose_range = paste(
      "Studies A-F: starting dose 50 mg oral once daily (40 mg after protocol",
      "amendment in Study C), up to 2 dose reductions in 10 mg increments.",
      "Study G: starting dose 40 mg oral once daily, optional escalation to",
      "50 mg after 21 days, reductions in 10 mg increments down to 20 mg",
      "(Table 2)."
    ),
    notes = paste(
      "Observed maximum diarrhea grades in Studies A-F (Table 1): grade 0",
      "12% (91), grade 1 36% (279), grade 2 31% (238), grade >= 3 21% (161).",
      "Observed maximum rash/acne grades in Studies A-F: grade 0 18% (141),",
      "grade 1 26% (199), grade 2 38% (296), grade >= 3 17% (133). 8.7% of",
      "patients in Studies A-F had no evaluable PK data and used population",
      "PK predictions. No covariate analysis beyond exposure and time was",
      "performed (Discussion)."
    )
  )

  paper_specific_compartments <- c("days_on_treatment_cum", "effect_diarrhea", "effect_rash1", "effect_rash2")

  ini({
    # ========================================================================
    # Final parameter estimates from Niebecker 2019 Table S1 (Supplement 5).
    # Note: Data S2 (pkae_estimation.mod) carries initial values in $THETA /
    # $OMEGA; Table S1 holds the final estimates used below, while
    # pkae_estimation.mod supplies the exact structural equations and fixed
    # Hill exponents (THETA 15 and THETA 35 = 1 FIX).
    # ========================================================================

    # --- Diarrhea baseline cumulative-logit intercepts B(b/a), Table S1 ---
    b10_diarrhea <- -7.63;  label("Diarrhea baseline logit B1/0 for grade >= 1 given previous grade 0 (unitless)") # Table S1 Diarrhoea B1/0 = -7.63 (RSE 3.25%)
    b20_diarrhea <- -1.40;  label("Diarrhea baseline logit increment B2/0 from grade >= 1 to >= 2 given previous grade 0 (unitless)") # Table S1 Diarrhoea B2/0 = -1.40 (RSE 3.96%)
    b30_diarrhea <- -1.51;  label("Diarrhea baseline logit increment B3/0 from grade >= 2 to >= 3 given previous grade 0 (unitless)") # Table S1 Diarrhoea B3/0 = -1.51 (RSE 7.57%)
    b11_diarrhea <-  2.74;  label("Diarrhea baseline logit B1/1 for grade >= 1 given previous grade 1 (unitless)") # Table S1 Diarrhoea B1/1 = 2.74 (RSE 4.61%)
    b21_diarrhea <- -11.1;  label("Diarrhea baseline logit increment B2/1 from grade >= 1 to >= 2 given previous grade 1 (unitless)") # Table S1 Diarrhoea B2/1 = -11.1 (RSE 1.09%)
    b31_diarrhea <- -1.76;  label("Diarrhea baseline logit increment B3/1 from grade >= 2 to >= 3 given previous grade 1 (unitless)") # Table S1 Diarrhoea B3/1 = -1.76 (RSE 8.00%)
    b12_diarrhea <-  2.76;  label("Diarrhea baseline logit B1/2 for grade >= 1 given previous grade 2 (unitless)") # Table S1 Diarrhoea B1/2 = 2.76 (RSE 7.76%)
    b22_diarrhea <- -1.24;  label("Diarrhea baseline logit increment B2/2 from grade >= 1 to >= 2 given previous grade 2 (unitless)") # Table S1 Diarrhoea B2/2 = -1.24 (RSE 8.27%)
    b32_diarrhea <- -7.18;  label("Diarrhea baseline logit increment B3/2 from grade >= 2 to >= 3 given previous grade 2 (unitless)") # Table S1 Diarrhoea B3/2 = -7.18 (RSE 3.49%)
    b13_diarrhea <-  2.58;  label("Diarrhea baseline logit B1/3 for grade >= 1 given previous grade >= 3 (unitless)") # Table S1 Diarrhoea B1/3 = 2.58 (RSE 9.67%)
    b23_diarrhea <- -0.509; label("Diarrhea baseline logit increment B2/3 from grade >= 1 to >= 2 given previous grade >= 3 (unitless)") # Table S1 Diarrhoea B2/3 = -0.509 (RSE 28.7%)
    b33_diarrhea <- -0.545; label("Diarrhea baseline logit increment B3/3 from grade >= 2 to >= 3 given previous grade >= 3 (unitless)") # Table S1 Diarrhoea B3/3 = -0.545 (RSE 22.1%)

    # --- Diarrhea drug-effect and tolerance submodel, Table S1 & Data S2 ---
    lemax_diarrhea <- log(5.74); label("Maximum afatinib drug effect on diarrhea cumulative logits EMAX (unitless)") # Table S1 Diarrhoea EMAX = 5.74 (RSE 4.69%); exponential IIV in pkae_estimation.mod line 85
    tvec50_diarrhea <- fixed(1); label("Baseline diarrhea EC50 at time zero (ng/mL)") # Table S1 Diarrhoea EC50, TIME=0 = 1 FIX; pkae_estimation.mod THETA(14) = 1 FIX
    hill_diarrhea <- fixed(1); label("Hill exponent of diarrhea exposure-response Emax submodel (unitless)") # pkae_estimation.mod THETA(15) = 1 FIX (HILL)
    # Table S1 prints PKE_HL = 0.467 with unit typo [d^-1]; pkae_estimation.mod
    # lines 46-47 and Supp Material S1 Eq. 1 define DKPKE = log(2) / PKE_HL,
    # confirming PKE_HL is a half-life in days (DKPKE = 1.484 1/day).
    lke0_diarrhea <- log(log(2) / 0.467); label("First-order equilibration rate constant of diarrhea exposure effect compartment, log(2) / PKE_HL (1/day)") # Table S1 Diarrhoea PKE_HL = 0.467 day (RSE 17.3%); pkae_estimation.mod DKPKE = LOG(2)/THETA(18)
    scale_prev1_diarrhea <- -0.421; label("Fractional scaling of diarrhea drug effect when previous grade is 1, Scale Prev_1 (fraction)") # Table S1 Diarrhoea Scale Prev_1 = -42.1% (RSE 9.24%); pkae_estimation.mod THETA(16)
    scale_prev23_diarrhea <- -0.642; label("Additional fractional scaling of diarrhea drug effect when previous grade is 2 or 3, Scale Prev_2/3 (fraction)") # Table S1 Diarrhoea Scale Prev_2/3 = -64.2% (RSE 10.2%); pkae_estimation.mod THETA(17), applied multiplicatively with Scale Prev_1
    ec50_time_max_diarrhea <- 98.7; label("Maximum additive tolerance increment on diarrhea EC50, TMAX (ng/mL)") # Table S1 Diarrhoea TMAX = 98.7 (RSE 13.6%); additive on EC50 (ng/mL)
    ec50_t50_diarrhea <- 92.6; label("Cumulative days on treatment for half-maximal diarrhea tolerance, TD50 (day)") # Table S1 Diarrhoea TD50 = 92.6 d (RSE 16.6%)
    cov_ae_history_diarrhea_ge2_emax_diarrhea <- 0.0968; label("Fractional penalty on diarrhea EMAX after first day of grade >= 2 diarrhea (fraction)") # Table S1 Diarrhoea Penalty Prev_Diar = 9.68% (RSE 20.8%); pkae_estimation.mod THETA(42)
    cov_ae_history_rash_ge1_emax_diarrhea <- 0.142; label("Fractional penalty on diarrhea EMAX after first day of grade >= 1 rash/acne (fraction)") # Table S1 Diarrhoea Penalty Prev_Rash = 14.2% (RSE 19.3%); pkae_estimation.mod THETA(43)

    # --- Rash/acne baseline cumulative-logit intercepts B(b/a), Table S1 ---
    b10_rash <- -7.55;  label("Rash/acne baseline logit B1/0 for grade >= 1 given previous grade 0 (unitless)") # Table S1 Rash/Acne B1/0 = -7.55 (RSE 4.34%)
    b20_rash <- -1.14;  label("Rash/acne baseline logit increment B2/0 from grade >= 1 to >= 2 given previous grade 0 (unitless)") # Table S1 Rash/Acne B2/0 = -1.14 (RSE 4.96%)
    b30_rash <- -2.19;  label("Rash/acne baseline logit increment B3/0 from grade >= 2 to >= 3 given previous grade 0 (unitless)") # Table S1 Rash/Acne B3/0 = -2.19 (RSE 8.60%)
    b11_rash <-  3.70;  label("Rash/acne baseline logit B1/1 for grade >= 1 given previous grade 1 (unitless)") # Table S1 Rash/Acne B1/1 = 3.70 (RSE 3.55%)
    b21_rash <- -11.3;  label("Rash/acne baseline logit increment B2/1 from grade >= 1 to >= 2 given previous grade 1 (unitless)") # Table S1 Rash/Acne B2/1 = -11.3 (RSE 1.20%)
    b31_rash <- -2.06;  label("Rash/acne baseline logit increment B3/1 from grade >= 2 to >= 3 given previous grade 1 (unitless)") # Table S1 Rash/Acne B3/1 = -2.06 (RSE 7.78%)
    b12_rash <-  3.91;  label("Rash/acne baseline logit B1/2 for grade >= 1 given previous grade 2 (unitless)") # Table S1 Rash/Acne B1/2 = 3.91 (RSE 4.24%)
    b22_rash <- -1.02;  label("Rash/acne baseline logit increment B2/2 from grade >= 1 to >= 2 given previous grade 2 (unitless)") # Table S1 Rash/Acne B2/2 = -1.02 (RSE 7.99%)
    b32_rash <- -12.3;  label("Rash/acne baseline logit increment B3/2 from grade >= 2 to >= 3 given previous grade 2 (unitless)") # Table S1 Rash/Acne B3/2 = -12.3 (RSE 1.72%)
    b13_rash <-  4.17;  label("Rash/acne baseline logit B1/3 for grade >= 1 given previous grade >= 3 (unitless)") # Table S1 Rash/Acne B1/3 = 4.17 (RSE 11.1%)
    b23_rash <- -2.25;  label("Rash/acne baseline logit increment B2/3 from grade >= 1 to >= 2 given previous grade >= 3 (unitless)") # Table S1 Rash/Acne B2/3 = -2.25 (RSE 18.9%)
    b33_rash <- -0.266; label("Rash/acne baseline logit increment B3/3 from grade >= 2 to >= 3 given previous grade >= 3 (unitless)") # Table S1 Rash/Acne B3/3 = -0.266 (RSE 28.6%)

    # --- Rash/acne drug-effect and tolerance submodel, Table S1 & Data S2 ---
    # Note: pkae_estimation.mod THETA(44) (PENALTY_REMAX_RASH = 0 FIX; NE in
    # Table S1) is identically zero and omitted so no unused ini() symbol exists.
    lemax_rash <- log(7.08); label("Maximum afatinib drug effect on rash/acne cumulative logits EMAX (unitless)") # Table S1 Rash/Acne EMAX = 7.08 (RSE 7.49%); exponential IIV in pkae_estimation.mod line 176
    tvec50_rash <- fixed(0.1); label("Baseline rash/acne EC50 at time zero (ng/mL)") # Table S1 Rash/Acne EC50, TIME=0 = 0.1 FIX; pkae_estimation.mod THETA(34) = 0.1 FIX
    hill_rash <- fixed(1); label("Hill exponent of rash/acne exposure-response Emax submodel (unitless)") # pkae_estimation.mod THETA(35) = 1 FIX (RHILL)
    # Table S1 prints PKE_HL = 2.39 with unit typo [d^-1] and footnote 0.844 d;
    # pkae_estimation.mod lines 54-55 and Supp Material S1 Eqs. 6-7 define
    # RKPKE = log(2) / PKE_HL (0.290 1/day); see vignette Assumptions.
    lke0_rash <- log(log(2) / 2.39); label("First-order transit and effect rate constant for rash/acne during on-treatment periods, log(2) / PKE_HL (1/day)") # Table S1 Rash/Acne PKE_HL = 2.39 day (RSE 7.30%); pkae_estimation.mod RKPKE = LOG(2)/THETA(37)
    asym_washout_rash <- 1.78; label("Off-treatment asymmetry multiplier on rash/acne effect rate constant when dose is zero, AsymKEoff-treatment (unitless)") # Table S1 Rash/Acne AsymKEoff-treatment = 1.78 (RSE 12.9%); pkae_estimation.mod THETA(41)
    scale_prev123_rash <- -0.370; label("Fractional scaling of rash/acne drug effect when previous grade is >= 1, Scale Prev_1/2/3 (fraction)") # Table S1 Rash/Acne Scale Prev_1/2/3 = -37.0% (RSE 14.7%); pkae_estimation.mod THETA(36)
    ec50_tolerance_max_rash <- 130; label("Maximum additive tolerance increment on rash/acne EC50, TMAX (ng/mL)") # Table S1 Rash/Acne TMAX = 130 (RSE 30.7%); additive on EC50 (ng/mL)
    ec50_tolerance_c50_rash <- 55.6; label("Tolerance-compartment exposure for half-maximal rash/acne tolerance, TC50 (ng/mL)") # Table S1 Rash/Acne TC50 = 55.6 ng/mL (RSE 40.1%)
    # Supp Material S1 Eq. 8 omits log(2)/ as a typo; pkae_estimation.mod
    # lines 58-59 define RKT0 = LOG(2)/RTHL (0.0209 1/day).
    lke0_moderator_rash <- log(log(2) / 33.2); label("First-order equilibration rate constant of rash/acne tolerance moderator compartment, log(2) / TOL_HL (1/day)") # Table S1 Rash/Acne TOL_HL = 33.2 d (RSE 23.4%); pkae_estimation.mod RKT0 = LOG(2)/THETA(38)

    # --- Interindividual variability ($OMEGA), Table S1 & Data S2 ---
    # Table S1 reports variances directly (confirmed by matching magnitudes in
    # pkae_estimation.mod $OMEGA). ETA(2) (rash X/0), ETA(7) (diarrhea X/3),
    # and ETA(8) (rash X/3) are NE in Table S1 (0 FIX in pkae_estimation.mod)
    # and omitted.
    etab10_diarrhea ~ 0.217 # Table S1 Diarrhoea omega X/0 = 0.217 (RSE 41.0%)
    etab11_diarrhea ~ 2.52  # Table S1 Diarrhoea omega X/1 = 2.52 (RSE 11.0%)
    etab12_diarrhea ~ 1.45  # Table S1 Diarrhoea omega X/2 = 1.45 (RSE 23.4%)
    etab11_rash     ~ 1.01  # Table S1 Rash/Acne omega X/1 = 1.01 (RSE 22.4%)
    etab12_rash     ~ 1.96  # Table S1 Rash/Acne omega X/2 = 1.96 (RSE 17.3%)
    etalemax_diarrhea + etalemax_rash ~ c(
      0.0155,
      0.753 * sqrt(0.0155 * 0.0268), 0.0268
    ) # Table S1 omega Drug effect EMAX diarrhea = 0.0155 (RSE 28.5%), rash/acne = 0.0268 (RSE 27.2%), correlation = 0.753 (RSE 20.3%)
  })

  model({
    # 1. Daily afatinib exposure and treatment-day indicator (Data S2 $PK)
    # Guard dose == 0 explicitly before fractional power (0/70)^0.485.
    auc_daily <- 0
    if (DOSE_AFATINIB_MG > 0) {
      auc_daily <- EXPOSURE_FACTOR_AFATINIB *
        (DOSE_AFATINIB_MG / 70)^0.485 * DOSE_AFATINIB_MG
    }
    on_treatment <- 0
    if (DOSE_AFATINIB_MG > 1) {
      on_treatment <- 1
    }

    # 2. Equilibration rate constants (Data S2 $PK)
    ke0_diarrhea <- exp(lke0_diarrhea)
    ke0_rash <- exp(lke0_rash)
    ke0_rash_now <- ke0_rash
    if (DOSE_AFATINIB_MG == 0) {
      ke0_rash_now <- asym_washout_rash * ke0_rash
    }
    ke0_moderator_rash <- exp(lke0_moderator_rash)

    # 3. ODE system (Data S2 $DES, lines 68-74; initial conditions = 0)
    effect_diarrhea(0) <- 0
    days_on_treatment_cum(0) <- 0
    effect_rash1(0) <- 0
    effect_rash2(0) <- 0
    moderator(0) <- 0

    d/dt(effect_diarrhea) <- ke0_diarrhea * (auc_daily - effect_diarrhea)
    d/dt(days_on_treatment_cum) <- on_treatment
    d/dt(effect_rash1) <- ke0_rash_now * (auc_daily - effect_rash1)
    d/dt(effect_rash2) <- ke0_rash_now * (effect_rash1 - effect_rash2)
    d/dt(moderator) <- ke0_moderator_rash * (auc_daily - moderator)

    # 4. Diarrhea drug-effect and tolerance submodel (Eqs. 2-5; Data S2 $ERROR)
    tole_diarrhea <- ec50_time_max_diarrhea * days_on_treatment_cum /
      (ec50_t50_diarrhea + days_on_treatment_cum)
    emax_diarrhea <- exp(lemax_diarrhea + etalemax_diarrhea) *
      (1 + cov_ae_history_diarrhea_ge2_emax_diarrhea * AE_HISTORY_DIARRHEA_GE2) *
      (1 + cov_ae_history_rash_ge1_emax_diarrhea * AE_HISTORY_RASH_GE1)
    ec50_diarrhea <- tvec50_diarrhea + tole_diarrhea
    eff_diarrhea_pos <- max(effect_diarrhea, 0)
    drug_diarrhea <- emax_diarrhea * eff_diarrhea_pos^hill_diarrhea /
      (ec50_diarrhea^hill_diarrhea + eff_diarrhea_pos^hill_diarrhea)

    # Diarrhea cumulative logits and transition probabilities p<next><prev>_diarrhea
    # From grade 0
    lp10_diarrhea <- b10_diarrhea + drug_diarrhea + etab10_diarrhea
    pge10_diarrhea <- expit(lp10_diarrhea)
    pge20_diarrhea <- expit(lp10_diarrhea + b20_diarrhea)
    pge30_diarrhea <- expit(lp10_diarrhea + b20_diarrhea + b30_diarrhea)
    p00_diarrhea <- 1 - pge10_diarrhea
    p10_diarrhea <- pge10_diarrhea - pge20_diarrhea
    p20_diarrhea <- pge20_diarrhea - pge30_diarrhea
    p30_diarrhea <- pge30_diarrhea

    # From grade 1
    lp11_diarrhea <- b11_diarrhea + (1 + scale_prev1_diarrhea) * drug_diarrhea + etab11_diarrhea
    pge11_diarrhea <- expit(lp11_diarrhea)
    pge21_diarrhea <- expit(lp11_diarrhea + b21_diarrhea)
    pge31_diarrhea <- expit(lp11_diarrhea + b21_diarrhea + b31_diarrhea)
    p01_diarrhea <- 1 - pge11_diarrhea
    p11_diarrhea <- pge11_diarrhea - pge21_diarrhea
    p21_diarrhea <- pge21_diarrhea - pge31_diarrhea
    p31_diarrhea <- pge31_diarrhea

    # From grade 2
    scale_g23_diarrhea <- (1 + scale_prev1_diarrhea) * (1 + scale_prev23_diarrhea)
    lp12_diarrhea <- b12_diarrhea + scale_g23_diarrhea * drug_diarrhea + etab12_diarrhea
    pge12_diarrhea <- expit(lp12_diarrhea)
    pge22_diarrhea <- expit(lp12_diarrhea + b22_diarrhea)
    pge32_diarrhea <- expit(lp12_diarrhea + b22_diarrhea + b32_diarrhea)
    p02_diarrhea <- 1 - pge12_diarrhea
    p12_diarrhea <- pge12_diarrhea - pge22_diarrhea
    p22_diarrhea <- pge22_diarrhea - pge32_diarrhea
    p32_diarrhea <- pge32_diarrhea

    # From grade >= 3 (no IIV: ETA(7) = 0 FIX / NE)
    lp13_diarrhea <- b13_diarrhea + scale_g23_diarrhea * drug_diarrhea
    pge13_diarrhea <- expit(lp13_diarrhea)
    pge23_diarrhea <- expit(lp13_diarrhea + b23_diarrhea)
    pge33_diarrhea <- expit(lp13_diarrhea + b23_diarrhea + b33_diarrhea)
    p03_diarrhea <- 1 - pge13_diarrhea
    p13_diarrhea <- pge13_diarrhea - pge23_diarrhea
    p23_diarrhea <- pge23_diarrhea - pge33_diarrhea
    p33_diarrhea <- pge33_diarrhea

    # 5. Rash/acne drug-effect and tolerance submodel (Eqs. 9-12; Data S2 $ERROR)
    mod_rash_pos <- max(moderator, 0)
    tole_rash <- ec50_tolerance_max_rash * mod_rash_pos /
      (ec50_tolerance_c50_rash + mod_rash_pos)
    emax_rash <- exp(lemax_rash + etalemax_rash)
    ec50_rash <- tvec50_rash + tole_rash
    eff_rash_pos <- max(effect_rash2, 0)
    drug_rash <- emax_rash * eff_rash_pos^hill_rash /
      (ec50_rash^hill_rash + eff_rash_pos^hill_rash)

    # Rash/acne cumulative logits and transition probabilities p<next><prev>_rash
    # From grade 0 (no IIV: ETA(2) = 0 FIX / NE)
    lp10_rash <- b10_rash + drug_rash
    pge10_rash <- expit(lp10_rash)
    pge20_rash <- expit(lp10_rash + b20_rash)
    pge30_rash <- expit(lp10_rash + b20_rash + b30_rash)
    p00_rash <- 1 - pge10_rash
    p10_rash <- pge10_rash - pge20_rash
    p20_rash <- pge20_rash - pge30_rash
    p30_rash <- pge30_rash

    # From grade 1
    scale_g123_rash <- 1 + scale_prev123_rash
    lp11_rash <- b11_rash + scale_g123_rash * drug_rash + etab11_rash
    pge11_rash <- expit(lp11_rash)
    pge21_rash <- expit(lp11_rash + b21_rash)
    pge31_rash <- expit(lp11_rash + b21_rash + b31_rash)
    p01_rash <- 1 - pge11_rash
    p11_rash <- pge11_rash - pge21_rash
    p21_rash <- pge21_rash - pge31_rash
    p31_rash <- pge31_rash

    # From grade 2
    lp12_rash <- b12_rash + scale_g123_rash * drug_rash + etab12_rash
    pge12_rash <- expit(lp12_rash)
    pge22_rash <- expit(lp12_rash + b22_rash)
    pge32_rash <- expit(lp12_rash + b22_rash + b32_rash)
    p02_rash <- 1 - pge12_rash
    p12_rash <- pge12_rash - pge22_rash
    p22_rash <- pge22_rash - pge32_rash
    p32_rash <- pge32_rash

    # From grade >= 3 (no IIV: ETA(8) = 0 FIX / NE)
    lp13_rash <- b13_rash + scale_g123_rash * drug_rash
    pge13_rash <- expit(lp13_rash)
    pge23_rash <- expit(lp13_rash + b23_rash)
    pge33_rash <- expit(lp13_rash + b23_rash + b33_rash)
    p03_rash <- 1 - pge13_rash
    p13_rash <- pge13_rash - pge23_rash
    p23_rash <- pge23_rash - pge33_rash
    p33_rash <- pge33_rash
  })
}
