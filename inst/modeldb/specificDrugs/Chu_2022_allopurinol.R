Chu_2022_allopurinol <- function() {
  description <- paste(
    "Joint parent-metabolite population PK/PD model for intravenous allopurinol,",
    "its active metabolite oxypurinol, and purine-pathway biomarkers",
    "(hypoxanthine, xanthine, and uric acid) in 46 (near-)term neonates with",
    "hypoxic-ischemic encephalopathy (HIE) from the ALBINO trial and two",
    "historical cohorts (Chu 2022). Structural PK: sequential one-compartment",
    "allopurinol and one-compartment oxypurinol (formation fraction fm fixed to",
    "1; CL2 and V2 estimated relative to fm) with oxypurinol-driven Emax",
    "autoinhibition of allopurinol metabolic clearance (IC50auto = 2 mg/L,",
    "Emaxauto = 1). No demographic or therapeutic-hypothermia covariates were",
    "retained on PK; historical cohorts carry higher residual variability",
    "(1.51x allopurinol, 4.3x oxypurinol). Structural PD: sequential turnover",
    "cascade hypoxanthine -> xanthine -> uric acid (states in mg/L) with",
    "combined allopurinol plus oxypurinol Emax inhibition of xanthine oxidase",
    "(IC50 = 0.36 mg/L, Emax = 1) on both oxidation steps, and hypoxia-related",
    "initial excesses (Init3D, Init4D, Init5D) added to the steady-state",
    "turnover baselines at birth."
  )
  reference <- paste(
    "Chu WY, Annink KV, Nijstad AL, Maiwald CA, Schroth M, el Bakkali L,",
    "van Bel F, Benders MJNL, van Weissenbruch MM, Hagen A, Franz AR,",
    "Dorlo TPC, Allegaert K, Huitema ADR; ALBINO Study Group.",
    "Pharmacokinetic/Pharmacodynamic Modelling of Allopurinol, its Active",
    "Metabolite Oxypurinol, and Biomarkers Hypoxanthine, Xanthine and Uric",
    "Acid in Hypoxic-Ischemic Encephalopathy Neonates.",
    "Clin Pharmacokinet. 2022;61(2):321-333.",
    "doi:10.1007/s40262-021-01068-0",
    sep = " "
  )
  vignette <- "Chu_2022_allopurinol"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # K45 (xanthine -> urate conversion rate constant) is derived from the
  # steady-state baseline identity tvK45 = tvK34 * EBASE3 / EBASE4 (Table 3B
  # footnote d) and therefore has no standalone fixed effect in ini(), while
  # carrying a 35% IIV in a correlated block with CL2 and Kout5 (Table 3C/3E).
  paper_specific_etas <- c("etak_urate_form")

  compartmentData <- list(
    central = list(analyte = "allopurinol", units = "mg", specimen = "plasma", verified = TRUE),
    central_oxy = list(analyte = "oxypurinol", units = "mg", specimen = "plasma", verified = TRUE),
    hypoxanthine = list(analyte = "hypoxanthine", units = "mg/L", specimen = "plasma", verified = TRUE),
    xanthine = list(analyte = "xanthine", units = "mg/L", specimen = "plasma", verified = TRUE),
    urate = list(analyte = "urate", units = "mg/L", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    STUDY_VANBEL_BENDERS = list(
      description = "Historical pre-hypothermia HIE cohort indicator (van Bel 1998 or Benders 2006 vs ALBINO)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ALBINO study, NCT03162653)",
      notes = "Subject-level (time-fixed). Scales residual unexplained variability only: 1.51x for allopurinol and 4.3x for oxypurinol (Chu 2022 Table 3D and PK Modelling text). Set to 0 for ALBINO-like prospective simulations.",
      source_name = "historical study"
    )
  )

  # Covariates evaluated in step 2 of Chu 2022 (Methods and PK Modelling text)
  # and excluded from the final model because none improved OFV. Therapeutic
  # hypothermia (TH vs non-TH, 13 vs 33 neonates) was also evaluated on CL1 and
  # CL2 and found non-significant.
  covariatesDataExcluded <- list(
    WT_BIRTH = list(
      description = "Birth weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as body-size descriptor with fixed allometric exponents 0.75 on CL and 1 on Vd (Chu 2022 Methods, Table 2: mean 3452 +/- 630 g); excluded because it did not improve OFV (ESM S1)."
    ),
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened via fixed sigmoidal Hill maturation (TM50 = 54.2 weeks, Hill = 3.92 from Favie et al.; Chu 2022 Methods, Table 2: mean 39.2 +/- 1.56 weeks); excluded because it did not improve OFV (ESM S1)."
    ),
    PNA = list(
      description = "Postnatal age (chronological time since birth)",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in hours of life as organ-recovery effect on CL (fixed +1.23%/h and +0.54%/h from Favie et al.; Chu 2022 Methods and PK Modelling); excluded because OFV change was insignificant."
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened on allopurinol and oxypurinol CL (Chu 2022 Methods and PK Modelling; Table 2: 56.5% male, 43.5% female); no significant difference."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 46L,
    n_studies = 3L,
    age_range = "(Near-)term neonates on day 1 of life; gestational age mean 39.2 +/- 1.56 weeks (ALBINO 39.2 +/- 1.79, van Bel 38.8 +/- 1.66, Benders 39.4 +/- 1.18 weeks)",
    weight_range = "Birth weight mean 3452 +/- 630 g (ALBINO 3487 +/- 582 g, van Bel 3337 +/- 790 g, Benders 3489 +/- 597 g)",
    sex_female_pct = 43.5,
    race_ethnicity = NA_character_,
    disease_state = "Hypoxic-ischemic encephalopathy (HIE) / perinatal asphyxia in (near-)term neonates; 13 of 46 (28.3%) received therapeutic hypothermia (all in ALBINO). Median lactate at 12-24 h after birth 4.45 mmol/L (IQR 3.35-12.4); median Thompson score at 2-6 h 10 (IQR 6-14.5).",
    dose_range = "IV allopurinol on day 1 of life: first dose 20 mg/kg (over 10 min within 45 min of birth in ALBINO; over 10-30 min within 4 h of birth in van Bel and Benders); second dose 12 h later of 10 mg/kg in ALBINO therapeutic-hypothermia neonates (n = 13) or 20 mg/kg in historical cohorts (n = 24 of 26); ALBINO non-hypothermia neonates (n = 7) received a single 20 mg/kg dose.",
    regions = "The Netherlands (UMC Utrecht, Amsterdam UMC location VUmc) and Germany (University Hospital Tuebingen, Cnopf Children's Hospital Nuremberg)",
    n_observations = "192 allopurinol, 164 oxypurinol, 97 hypoxanthine, 91 xanthine, and 97 uric acid plasma observations (median 4 samples/patient, range 2-6; biomarkers measured in ALBINO only). Below-LLOQ observations in ALBINO (14 allopurinol, 10 oxypurinol): first BLQ per subject imputed at LLOQ/2.",
    notes = "Pooled analysis of the prospective ALBINO PK substudy (NCT03162653; n = 20) and two historical pre-hypothermia cohorts (van Bel et al. 1998, n = 11; Benders et al. 2006, n = 15; previously pooled by van Kesteren et al. 2006). Simultaneous fit in NONMEM 7.3 (FOCE-I, ADVAN6); 95% CIs by sampling importance resampling (SIR). Demographics from Chu 2022 Table 2; study designs and LLOQs from Table 1."
  )

  paper_specific_parameters <- c("lrexcess_hypoxanthine", "lrexcess_xanthine", "lrexcess_urate")

  ini({
    # ---------------------------------------------------------------------
    # PK structural parameters (Chu 2022 Table 3A)
    # ---------------------------------------------------------------------
    lcl       <- log(0.83);       label("Allopurinol clearance CL1 (L/h)")                                                   # Table 3A: CL1 = 0.83 L/h (95% CI 0.62-1.09)
    lvc       <- log(2.43);       label("Allopurinol volume of distribution V1 (L)")                                         # Table 3A: V1 = 2.43 L (95% CI 2.25-2.63)
    lcl_oxy   <- log(0.26);       label("Oxypurinol apparent clearance CL2/fm (L/h)")                                        # Table 3A: CL2 = 0.26 L/h relative to fm (95% CI 0.23-0.3)
    lvc_oxy   <- log(11);         label("Oxypurinol apparent volume of distribution V2/fm (L)")                              # Table 3A: V2 = 11 L relative to fm (95% CI 9.9-12.2)
    fm        <- fixed(1);        label("Allopurinol-to-oxypurinol formation fraction (unitless)")                           # Methods p. 323 and Table 3A footnote a: fm assumed 1
    lic50_oxy <- log(2);          label("Oxypurinol concentration for 50% autoinhibition of allopurinol CL (mg/L)")          # Table 3A: IC50auto = 2 mg/L (95% CI 1.1-3.2)
    limax_oxy <- fixed(log(1));   label("Maximum achievable autoinhibition of allopurinol CL (fraction)")                    # Table 3A: Emaxauto = 1, footnote b (assuming full inhibition)

    # ---------------------------------------------------------------------
    # PD structural parameters (Chu 2022 Table 3B)
    # Table 3B prints K34, K45, and Kout5 with unit 'mg/L x h'; dimensional
    # analysis of Eqs. 1-3 and Discussion p. 331 ('uric acid (0.035 h-1)')
    # confirm these are first-order rate constants in 1/h.
    # K45 (5.72 1/h) and EBASE5 (16.34 mg/L) are derived in model() from
    # Eqs. 4-6 (Table 3B footnote d).
    # ---------------------------------------------------------------------
    lrbase_hypoxanthine   <- log(0.036);      label("Endogenous hypoxanthine baseline concentration EBASE3 (mg/L)")          # Table 3B: EBASE3 = 0.036 mg/L (95% CI 0.029-0.043)
    lrexcess_hypoxanthine <- log(2.17);       label("Disease-related initial hypoxanthine excess Init3D (mg/L)")             # Table 3B: Init3D = 2.17 mg/L (95% CI 1.57-2.92)
    lk_xanthine_form      <- log(15.9);       label("Hypoxanthine-to-xanthine conversion rate constant K34 (1/h)")           # Table 3B: K34 = 15.9 (95% CI 11.8-19.6)
    lrbase_xanthine       <- fixed(log(0.1)); label("Endogenous xanthine baseline concentration EBASE4 (mg/L)")              # Table 3B: EBASE4 = 0.1 mg/L, footnote c (set from Fig. 2d)
    lrexcess_xanthine     <- log(1.61);       label("Disease-related initial xanthine excess Init4D (mg/L)")                 # Table 3B: Init4D = 1.61 mg/L (95% CI 1.34-1.94)
    lrexcess_urate        <- log(52.5);       label("Disease-related initial uric acid excess Init5D (mg/L)")                # Table 3B: Init5D = 52.5 mg/L (95% CI 47.9-57.9)
    lkout_urate           <- log(0.035);      label("Uric acid elimination rate constant Kout5 (1/h)")                       # Table 3B: Kout5 = 0.035 (95% CI 0.031-0.039)
    lic50                 <- log(0.36);       label("Combined allopurinol plus oxypurinol IC50 for XO inhibition (mg/L)")    # Table 3B: IC50 = 0.36 mg/L (95% CI 0.31-0.42)
    limax                 <- fixed(log(1));   label("Maximum achievable XO inhibition effect Emax (fraction)")               # Table 3B: Emax = 1, footnote b (assuming full inhibition)

    # ---------------------------------------------------------------------
    # Study-level residual variability multipliers (Chu 2022 Table 3D)
    # ---------------------------------------------------------------------
    cov_study_vanbel_benders_ruv     <- 1.51; label("Historical-study multiplier on allopurinol residual SD (unitless)")       # Table 3D: 1.51 (95% CI 1.23-1.85)
    cov_study_vanbel_benders_ruv_oxy <- 4.3;  label("Historical-study multiplier on oxypurinol residual SD (unitless)")        # Table 3D: 4.3 (95% CI 3.5-5.2)

    # ---------------------------------------------------------------------
    # Interindividual variability (Chu 2022 Table 3C and Table 3E)
    # Exponential model (Eq. 7); %CV converted via omega^2 = log(1 + CV^2).
    # Correlated 3x3 block for CL2, K45, and Kout5 (Table 3E):
    #   r(CL2, K45)   = 0.75
    #   r(CL2, Kout5) = 0.90
    #   r(K45, Kout5) = 0.76
    # ---------------------------------------------------------------------
    etalcl                   ~ log(1 + 0.611^2) # Table 3C: IIV CL1 61.1% (95% CI 51.8-72.7%)
    etalvc                   ~ log(1 + 0.254^2) # Table 3C: IIV V1 25.4% (95% CI 18.3-30.8%)
    etalvc_oxy               ~ log(1 + 0.339^2) # Table 3C: IIV V2 33.9% (95% CI 26.1-40.5%)
    etalk_xanthine_form      ~ log(1 + 0.195^2) # Table 3C: IIV K34 19.5% (95% CI 10.4-26.3%)
    etalrexcess_hypoxanthine ~ log(1 + 0.778^2) # Table 3C: IIV Init3D 77.8% (95% CI 54.6-99.4%)
    etalrexcess_urate        ~ log(1 + 0.326^2) # Table 3C: IIV Init5D 32.6% (95% CI 26.7-39.2%)

    etalcl_oxy + etak_urate_form + etalkout_urate ~ c(
      log(1 + 0.390^2),
      0.75 * sqrt(log(1 + 0.390^2) * log(1 + 0.35^2)),
      log(1 + 0.35^2),
      0.90 * sqrt(log(1 + 0.390^2) * log(1 + 0.265^2)),
      0.76 * sqrt(log(1 + 0.35^2) * log(1 + 0.265^2)),
      log(1 + 0.265^2)
    ) # Table 3C/3E: IIV CL2 39.0%, K45 35%, Kout5 26.5%; r(CL2,K45)=75%, r(CL2,Kout5)=90%, r(K45,Kout5)=76%

    # ---------------------------------------------------------------------
    # Residual unexplained variability (Chu 2022 Table 3D, ALBINO reference)
    # ---------------------------------------------------------------------
    propSd              <- 0.293;       label("Allopurinol proportional residual SD in ALBINO (fraction)")                   # Table 3D: 29.3% (95% CI 25.5-33.1%)
    addSd               <- fixed(0.05); label("Allopurinol additive residual SD in ALBINO, LLOQ/2 (mg/L)")                   # Table 3D: 0.05 mg/L (Results p. 325: LLOQ/2)
    addSd_oxy           <- 0.61;        label("Oxypurinol additive residual SD in ALBINO (mg/L)")                            # Table 3D: 0.61 mg/L (95% CI 0.53-0.69)
    propSd_hypoxanthine <- 0.915;       label("Hypoxanthine proportional residual SD (fraction)")                            # Table 3D: 91.5% (95% CI 81.1-101%)
    propSd_xanthine     <- 0.357;       label("Xanthine proportional residual SD (fraction)")                                # Table 3D: 35.7% (95% CI 31.3-40%)
    propSd_urate        <- 0.102;       label("Uric acid proportional residual SD (fraction)")                               # Table 3D: 10.2% (95% CI 9-11.8%)
  })

  model({
    # ---------------------------------------------------------------------
    # 1. Individual PK parameters
    # ---------------------------------------------------------------------
    cl       <- exp(lcl + etalcl)
    vc       <- exp(lvc + etalvc)
    cl_oxy   <- exp(lcl_oxy + etalcl_oxy)
    vc_oxy   <- exp(lvc_oxy + etalvc_oxy)
    ic50_oxy <- exp(lic50_oxy)
    imax_oxy <- exp(limax_oxy)

    kel     <- cl / vc
    kel_oxy <- cl_oxy / vc_oxy

    # ---------------------------------------------------------------------
    # 2. Individual PD parameters and steady-state baselines (Eqs. 4-6)
    # Typical K45 is derived from tvK34 * EBASE3 / EBASE4 (= 5.724 1/h),
    # then scaled by its own random effect etak_urate_form so that K34 IIV
    # does not propagate into K45 (consistent with K34 sitting outside the
    # CL2 / K45 / Kout5 correlation block in Table 3E).
    # ---------------------------------------------------------------------
    rbase_hypoxanthine   <- exp(lrbase_hypoxanthine)
    rbase_xanthine_pop   <- exp(lrbase_xanthine)
    rexcess_hypoxanthine <- exp(lrexcess_hypoxanthine + etalrexcess_hypoxanthine)
    rexcess_xanthine     <- exp(lrexcess_xanthine)
    rexcess_urate        <- exp(lrexcess_urate + etalrexcess_urate)

    k_xanthine_form    <- exp(lk_xanthine_form + etalk_xanthine_form)
    tvk_urate_form     <- exp(lk_xanthine_form) * rbase_hypoxanthine / rbase_xanthine_pop
    k_urate_form       <- tvk_urate_form * exp(etak_urate_form)
    kout_urate         <- exp(lkout_urate + etalkout_urate)

    kin_hypoxanthine <- rbase_hypoxanthine * k_xanthine_form
    rbase_xanthine   <- k_xanthine_form * rbase_hypoxanthine / k_urate_form
    rbase_urate      <- k_urate_form * rbase_xanthine / kout_urate

    ic50 <- exp(lic50)
    imax <- exp(limax)

    # ---------------------------------------------------------------------
    # 3. Concentrations and inhibition functions (Fig. 3, Table 3A-B)
    # ---------------------------------------------------------------------
    Cc     <- central / vc
    Cc_oxy <- central_oxy / vc_oxy

    # Oxypurinol-driven autoinhibition of allopurinol -> oxypurinol conversion
    autoi <- imax_oxy * Cc_oxy / (ic50_oxy + Cc_oxy)

    # Combined allopurinol + oxypurinol inhibition of xanthine oxidase (EFF)
    c_xo <- Cc + Cc_oxy
    eff  <- 1 - imax * c_xo / (ic50 + c_xo)

    # ---------------------------------------------------------------------
    # 4. ODE system (PK sequential 1-cmt + PD Eqs. 1-3)
    # ---------------------------------------------------------------------
    d/dt(central)      <- -kel * central * (1 - autoi)
    d/dt(central_oxy)  <-  fm * kel * central * (1 - autoi) - kel_oxy * central_oxy

    d/dt(hypoxanthine) <-  kin_hypoxanthine - k_xanthine_form * hypoxanthine * eff
    d/dt(xanthine)     <-  k_xanthine_form * hypoxanthine * eff - k_urate_form * xanthine * eff
    d/dt(urate)        <-  k_urate_form * xanthine * eff - kout_urate * urate

    # Initial conditions at birth (Eq. 11: A0(n) = EBASEn + Initn)
    hypoxanthine(0) <- rbase_hypoxanthine + rexcess_hypoxanthine
    xanthine(0)     <- rbase_xanthine     + rexcess_xanthine
    urate(0)        <- rbase_urate        + rexcess_urate

    # ---------------------------------------------------------------------
    # 5. Residual error models (Eqs. 8-10, Table 3D)
    # Historical van Bel / Benders cohorts carry 1.51x (allopurinol) and
    # 4.3x (oxypurinol) higher residual SD relative to ALBINO.
    # ---------------------------------------------------------------------
    ruv_fac     <- cov_study_vanbel_benders_ruv^STUDY_VANBEL_BENDERS
    ruv_fac_oxy <- cov_study_vanbel_benders_ruv_oxy^STUDY_VANBEL_BENDERS
    propSd_i    <- propSd * ruv_fac
    addSd_i     <- addSd * ruv_fac
    addSd_oxy_i <- addSd_oxy * ruv_fac_oxy

    Cc           ~ add(addSd_i) + prop(propSd_i)
    Cc_oxy       ~ add(addSd_oxy_i)
    hypoxanthine ~ prop(propSd_hypoxanthine)
    xanthine     ~ prop(propSd_xanthine)
    urate        ~ prop(propSd_urate)
  })
}
