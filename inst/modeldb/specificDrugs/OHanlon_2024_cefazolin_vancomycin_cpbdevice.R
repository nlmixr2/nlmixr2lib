OHanlon_2024_cefazolin_vancomycin_cpbdevice <- function() {
  description <- paste(
    "Ex vivo (cardiopulmonary bypass device). Joint mechanistic saturable-binding",
    "pharmacokinetic model describing cefazolin and vancomycin adsorption to",
    "cardiopulmonary bypass (CPB) circuits across four device sizes (neonate,",
    "infant, child, adult) and three polymer coatings (Xcoating PMEA, Rheoparin,",
    "PH.I.S.I.O), with cefazolin albumin binding, red-cell partitioning,",
    "cardioplegia dilution, and drug loss from experimental sampling."
  )
  reference <- paste(
    "O'Hanlon CJ, Holford N, Anderson BJ, Greaves M, Blackburn L, Tingle MD,",
    "Hannam JA (2024) A pharmacokinetic framework describing antibiotic adsorption",
    "to cardiopulmonary bypass devices. CPT Pharmacometrics Syst Pharmacol",
    "13(8):1409-1421. doi:10.1002/psp4.13180"
  )
  vignette <- "OHanlon_2024_cefazolin_vancomycin_cpbdevice"
  dosing <- c("central", "central_van", "depot_van")
  paper_specific_compartments <- c(
    "bound_device",
    "bound_albumin",
    "rbc_partitioned",
    "sampled_unbound",
    "sampled_albumin",
    "sampled_rbc",
    "bound_device_van",
    "rbc_partitioned_van",
    "sampled_unbound_van",
    "sampled_rbc_van",
    "vol_removed"
  )
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    CIRCUIT_SIZE_NEONATE = list(
      description        = "Neonatal CPB circuit size indicator (Terumo RX05, 0.5 m^2)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (non-neonate; adult circuit when all three CIRCUIT_SIZE_* indicators are 0)",
      notes              = "Time-fixed per run. Mutually exclusive with CIRCUIT_SIZE_INFANT and CIRCUIT_SIZE_CHILD. Selects neonate Bmax for cefazolin and vancomycin.",
      source_name        = "SIZE == 1"
    ),
    CIRCUIT_SIZE_INFANT = list(
      description        = "Infant (paediatric) CPB circuit size indicator (Medos 2800 hilite, 0.8 m^2)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (non-infant; adult circuit when all three CIRCUIT_SIZE_* indicators are 0)",
      notes              = "Time-fixed per run. Mutually exclusive with CIRCUIT_SIZE_NEONATE and CIRCUIT_SIZE_CHILD. Selects infant Bmax for cefazolin; vancomycin was not tested in an infant circuit (Data S1 falls through to adult Bmax).",
      source_name        = "SIZE == 2"
    ),
    CIRCUIT_SIZE_CHILD = list(
      description        = "Child CPB circuit size indicator (Terumo RX15, 1.5 m^2)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (non-child; adult circuit when all three CIRCUIT_SIZE_* indicators are 0)",
      notes              = "Time-fixed per run. Mutually exclusive with CIRCUIT_SIZE_NEONATE and CIRCUIT_SIZE_INFANT. Selects child Bmax for cefazolin and vancomycin.",
      source_name        = "SIZE == 3"
    ),
    CIRCUIT_COATING_PMEA = list(
      description        = "Poly-2-methoxyethyl acrylate (Xcoating) CPB circuit coating indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (non-PMEA coating: Rheoparin heparin or PH.I.S.I.O phosphorylcholine)",
      notes              = "Time-fixed per run. 1 = Xcoating PMEA (neonate and child circuits in Table 1); 0 = Rheoparin (infant) or PH.I.S.I.O (adult), pooled by the authors for cefazolin Kd and T2off.",
      source_name        = "COAT == 1"
    ),
    CIRCUIT_PRIME_CRYSTALLOID_VOL = list(
      description        = "Crystalloid priming solution volume (Plasmalyte plus other cell-free crystalloid additives)",
      units              = "L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-fixed per run. Sum of Data S1 PLYT and OTHV, which enter every volume expression identically. Typical Table 2 range: 0-1.0 L.",
      source_name        = "PLYT + OTHV"
    ),
    CIRCUIT_PRIME_WHOLEBLOOD_VOL = list(
      description        = "Whole-blood priming volume added to the CPB circuit",
      units              = "L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-fixed per run. 0 L when no whole blood is added; contributes non-cellular plasma, red-cell volume (via HCT), and 40 g/L albumin stock (Table 2 runs NWBC, IWBC, CWBV).",
      source_name        = "WHBL"
    ),
    CIRCUIT_PRIME_RBC_VOL = list(
      description        = "Washed or packed red blood cell priming volume added to the CPB circuit",
      units              = "L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-fixed per run. 0 L when no packed/washed RBCs are added; contributes cellular and non-cellular fluid (via HCT) without supplying albumin (Table 2 runs CPRC, NPRV, APRV).",
      source_name        = "WRBC"
    ),
    CIRCUIT_PRIME_ALBUMIN_VOL = list(
      description        = "Exogenous 4% albumin priming solution (40 g/L Albumex) volume added to the CPB circuit",
      units              = "L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-fixed per run. 0 L when no albumin solution is added; 1.0 L in Table 2 run CAC. Stock albumin concentration is hard-coded at 40 g/L per Table 2 footnote and Data S1.",
      source_name        = "ALB"
    ),
    CIRCUIT_CARDIOPLEGIA_VOL = list(
      description        = "Cumulative Buckberg cardioplegia solution volume added to the CPB circuit",
      units              = "L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-varying within a run (0 L initially, stepping to 0.1-0.2 L at ~20 min in Table 2 runs with cardioplegia). Build event tables for covsInterpolation = 'locf'.",
      source_name        = "CDPLG"
    ),
    CIRCUIT_SAMPLING_ACTIVE = list(
      description        = "Active experimental sampling window gate (1 during each 20 s sample withdrawal, 0 otherwise)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (between samples; no sampling withdrawal in progress)",
      notes              = "Time-varying binary gate replacing Data S1 ISSAMPLE_C/ISSAMPLE_V. Set to 0 throughout for closed-circuit adsorption predictions without sampling loss (Table 4). Under LOCF, set to 1 at t_sample - 20/3600 h and back to 0 at t_sample.",
      source_name        = "ISSAMPLE_C / ISSAMPLE_V"
    ),
    HCT = list(
      description        = "Hematocrit of the priming blood product (whole blood or washed RBCs) before mixing with crystalloid",
      units              = "%",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-fixed per run. Canonical units are percent; Data S1 carries HCT as a volume fraction, so model() divides HCT by 100. Set to 0 when priming solution contains no blood products.",
      source_name        = "HCT"
    )
  )

  compartmentData <- list(
    central             = list(analyte = "cefazolin", units = "mg", specimen = "plasma", verified = TRUE),
    bound_device        = list(analyte = "cefazolin", units = "mg", specimen = "not applicable", verified = TRUE),
    bound_albumin       = list(analyte = "cefazolin", units = "mg", specimen = "plasma", verified = TRUE),
    rbc_partitioned     = list(analyte = "cefazolin", units = "mg", specimen = "blood cell", verified = TRUE),
    sampled_unbound     = list(analyte = "cefazolin", units = "mg", specimen = "not applicable", verified = TRUE),
    sampled_albumin     = list(analyte = "cefazolin", units = "mg", specimen = "not applicable", verified = TRUE),
    sampled_rbc         = list(analyte = "cefazolin", units = "mg", specimen = "not applicable", verified = TRUE),
    depot_van           = list(analyte = "vancomycin", units = "mg", specimen = "administration site", verified = TRUE),
    central_van         = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE),
    bound_device_van    = list(analyte = "vancomycin", units = "mg", specimen = "not applicable", verified = TRUE),
    rbc_partitioned_van = list(analyte = "vancomycin", units = "mg", specimen = "blood cell", verified = TRUE),
    sampled_unbound_van = list(analyte = "vancomycin", units = "mg", specimen = "not applicable", verified = TRUE),
    sampled_rbc_van     = list(analyte = "vancomycin", units = "mg", specimen = "not applicable", verified = TRUE),
    vol_removed         = list(analyte = "non-cellular fluid", units = "L", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species       = "ex vivo (cardiopulmonary bypass device)",
    n_subjects    = 12L,
    n_studies     = 1L,
    disease_state = "Closed ex vivo cardiopulmonary bypass (CPB) circuits emulating neonatal, infant, child, and adult cardiac surgery without a patient (Sorin S5 CPB machine with Sorin T3 heat exchanger)",
    dose_range    = "Cefazolin: 300-2500 mg across 9 runs (single bolus or 250 + 1000 + 1250 mg in CAC); Vancomycin: 50-100 mg across 4 runs (APCV dosed with both drugs; APRV 50 mg rapid + 50 mg depot)",
    regions       = "New Zealand (Starship Children's Hospital, Auckland)",
    n_samples     = "225 unbound cefazolin samples and 100 unbound vancomycin samples (25 serial samples per run over 1 h; ~2 mL per sample; all above LLOQ)",
    device_sizes  = "Neonate (Terumo RX05, 0.5 m^2, Xcoating PMEA), Infant/paediatric (Medos 2800 hilite, 0.8 m^2, Rheoparin), Child (Terumo RX15, 1.5 m^2, Xcoating PMEA), Adult (LivaNova Inspire 6, 1.4 m^2, PH.I.S.I.O)",
    notes         = "Experimental conditions and priming compositions in O'Hanlon 2024 Tables 1-2; flow rates (60-204 L/h) derived from reference cardiac index values in Supplementary Table S1. Temperature (30-37 deg C) and priming albumin were screened and not retained on device binding parameters."
  )

  ini({
    # Shared input mixing duration (rapid 1-3 s injection approximated as zero-order infusion)
    ld1 <- log(1.14); label("Rapid-infusion mixing duration into CPB reservoir (min)")  # Table 3: TK0 = 1.14 min (bootstrap avg 1.15, RSE 11.2%); Data S1 POP_TK0 = 68.5 s

    # Cefazolin device binding capacities by circuit size (Table 3, Original estimates)
    lbmax_neonate <- log(27.4); label("Cefazolin maximum binding capacity for neonate CPB circuit (mg)")  # Table 3: Bmax Neonate = 27.4 mg (RSE 29.7%)
    lbmax_infant  <- log(48.7); label("Cefazolin maximum binding capacity for infant CPB circuit (mg)")   # Table 3: Bmax Infant = 48.7 mg (RSE 33.0%)
    lbmax_child   <- log(70.1); label("Cefazolin maximum binding capacity for child CPB circuit (mg)")    # Table 3: Bmax Child = 70.1 mg (RSE 16.2%)
    lbmax_adult   <- log(196);  label("Cefazolin maximum binding capacity for adult CPB circuit (mg)")    # Table 3: Bmax Adult = 196 mg (RSE 1.0%)

    # Cefazolin device binding affinity and dissociation half-time by circuit coating (Table 3)
    lkd_pmea           <- log(114);       label("Cefazolin equilibrium dissociation constant for Xcoating PMEA circuits (mg/L)")            # Table 3: Kd Xcoating = 114 mg/L (RSE 50.3%)
    lthalf_off_pmea    <- log(71);        label("Cefazolin dissociation half-time for Xcoating PMEA circuits (min)")                        # Table 3: T2off Xcoating = 71 min (RSE 7.61%)
    lkd_nopmea         <- fixed(log(1));  label("Cefazolin equilibrium dissociation constant for Rheoparin and PH.I.S.I.O circuits (mg/L)") # Table 3: Kd PH.I.S.I.O/Rheoparin = 1 FIX; Results p. 1414
    lthalf_off_nopmea  <- fixed(log(1));  label("Cefazolin dissociation half-time for Rheoparin and PH.I.S.I.O circuits (min)")             # Table 3: T2off PH.I.S.I.O/Rheoparin = 1 FIX; Results p. 1414

    # Cefazolin albumin binding parameters (Table 3, Methods p. 1411, Data S1)
    lbmax_albumin      <- log(276);        label("Cefazolin population albumin binding capacity standardized to reference albumin (mg/L)")  # Table 3: Bmax Albumin = 276 mg/L (RSE 9.9%)
    lkd_albumin        <- fixed(log(28.7)); label("Cefazolin equilibrium dissociation constant for albumin, from pediatric CPB study (mg/L)") # Table 3: Kd Albumin = 28.7 FIX; Methods p. 1411
    lthalf_off_albumin <- fixed(log(1));   label("Cefazolin dissociation half-time from albumin, assumed fast (min)")                        # Table 3: T2off Albumin = 1 FIX; Methods p. 1411

    # Red-cell partitioning parameters (Methods p. 1411, Data S1)
    kp_rbc         <- fixed(0.08); label("Cefazolin erythrocyte-to-plasma-water partition coefficient, from Derendorf 1987 (unitless)")  # Methods p. 1411: assumed 0.08; Data S1 RBC_PARTITION_CEF = 0.08
    thalf_eq_rbc <- fixed(5);    label("Red-cell partitioning equilibration half-time, assumed from Derendorf 1987 (min)")             # Methods p. 1411: assumed 5 min; Data S1 TEQ_RBC_CEF = 5/60 h (also used in KEQ_RBC_VAN)

    # Vancomycin depot input and device binding parameters (Table 6, Original estimates; Data S1)
    lthalf_abs_van        <- log(1.15);  label("Vancomycin first-order input half-time from depot for run APRV (h)")                  # Table 6: Tabs = 1.15 h (printed 'Tables', RSE 9.78%); Data S1 TABS_11 = 1.15
    lbmax_van_neonate     <- log(5.20);  label("Vancomycin maximum binding capacity for neonate CPB circuit (mg)")                    # Table 6: Bmax neonate = 5.20 mg (RSE 132%)
    lbmax_van_child       <- log(13.4);  label("Vancomycin maximum binding capacity for child CPB circuit (mg)")                      # Table 6: Bmax child = 13.4 mg (RSE 47.8%)
    lbmax_van_adult       <- log(7.58);  label("Vancomycin maximum binding capacity for adult CPB circuit (mg)")                      # Table 6: Bmax adult = 7.58 mg (RSE 18.0%)
    lkd_van_pmea          <- log(0.01);  label("Vancomycin equilibrium dissociation constant for Xcoating PMEA circuits (mg/L)")      # Table 6: Kd Xcoating = 0.01 mg/L (RSE 282%)
    lthalf_off_van_pmea   <- log(0.685); label("Vancomycin dissociation half-time for Xcoating PMEA circuits (min)")                  # Table 6: T2off Xcoating = 0.685 min (RSE 101%)
    lkd_van_nopmea        <- log(0.01);  label("Vancomycin equilibrium dissociation constant for PH.I.S.I.O circuits (mg/L)")         # Table 6: Kd PH.I.S.I.O = 0.01 mg/L (RSE 188%)
    lthalf_off_van_nopmea <- log(0.751); label("Vancomycin dissociation half-time for PH.I.S.I.O circuits (min)")                     # Table 6: T2off PH.I.S.I.O = 0.751 min (RSE 87.2%)
    kp_rbc_van              <- fixed(0.333); label("Vancomycin erythrocyte-to-plasma-water partition coefficient, from Shin 1992 (unitless)") # Data S1: RBC_PARTITION_VAN = 0.333

    # Inter-run variability on shared mixing duration TK0 (Table 3: PPV = sqrt(omega) = 0.254 -> omega = 0.254^2 = 0.064516)
    etald1 ~ 0.064516  # Table 3: 'PPV TK0' = 0.254 (sqrt(omega), RSE 60.3%); Data S1 initial $OMEGA 0.069

    # Combined residual unexplained variability (Tables 3 and 6, Equation 6, Data S1 $ERROR)
    propSd     <- 0.0607; label("Cefazolin proportional residual error SD (fraction)")  # Table 3: RUV CV = 0.0607 (RSE 51.8%)
    addSd      <- 12.1;   label("Cefazolin additive residual error SD (mg/L)")          # Table 3: RUV SD = 12.1 mg/L (RSE 24.5%)
    propSd_van <- 0.129;  label("Vancomycin proportional residual error SD (fraction)") # Table 6: RUV CV = 0.129 (RSE 81.5%)
    addSd_van  <- 1.30;   label("Vancomycin additive residual error SD (mg/L)")         # Table 6: RUV SD = 1.30 mg/L (RSE 303%)
  })

  model({
    # 1. Circuit priming volumes, hematocrit, and albumin concentration (Data S1 $PK)
    sampdur <- 20 / 3600   # h (20 s sampling window; Methods p. 1411, Data S1)
    vol_samp <- 2 / 1000   # L (2 mL average sample volume; Methods p. 1411, Data S1)
    alb_prim_conc <- 40    # g/L (4% Albumex and whole-blood albumin stock; Table 2 footnote, Data S1)

    hct_frac <- HCT / 100
    blood_vol <- CIRCUIT_PRIME_WHOLEBLOOD_VOL + CIRCUIT_PRIME_RBC_VOL
    prime_vol_total <- CIRCUIT_PRIME_CRYSTALLOID_VOL + blood_vol + CIRCUIT_PRIME_ALBUMIN_VOL
    ncf_vol_dev <- CIRCUIT_PRIME_CRYSTALLOID_VOL + blood_vol * (1 - hct_frac) + CIRCUIT_PRIME_ALBUMIN_VOL
    hct_device <- hct_frac * blood_vol / max(prime_vol_total, 1e-9)

    has_blood <- ifelse(blood_vol > 0, 1, 0)
    # Follows Data S1 verbatim: RBC_VOL_DEVICE = (WHBL + WRBC) * HCT_DEVICE when blood products are present, else 1 L nominal
    rbc_vol_device <- ifelse(has_blood > 0, max(blood_vol * hct_device, 1e-9), 1)

    ncf_vol_samp <- vol_samp * (1 - hct_device)  # L non-cellular fluid per sample
    rbc_vol_samp <- vol_samp * hct_device        # L cellular fluid per sample

    vol_device <- max(ncf_vol_dev + CIRCUIT_CARDIOPLEGIA_VOL - vol_removed, 1e-6)  # L

    cont_alb <- ifelse((CIRCUIT_PRIME_ALBUMIN_VOL + CIRCUIT_PRIME_WHOLEBLOOD_VOL) > 0, 1, 0)
    alb_conc <- ifelse(
      cont_alb > 0,
      alb_prim_conc * (CIRCUIT_PRIME_ALBUMIN_VOL + CIRCUIT_PRIME_WHOLEBLOOD_VOL) /
        max(ncf_vol_dev + CIRCUIT_CARDIOPLEGIA_VOL, 1e-9),
      0
    )  # g/L

    # 2. Individual parameters
    d1 <- exp(ld1 + etald1) / 60  # min -> h
    vc <- vol_device              # L (POP_VC_CEF = 1 FIX in Data S1)
    vc_van <- vol_device          # L (POP_VC_VAN = 1 FIX in Data S1)

    # Cefazolin device binding (Equations 1-2, Data S1 $PK)
    is_adult_size <- 1 - CIRCUIT_SIZE_NEONATE - CIRCUIT_SIZE_INFANT - CIRCUIT_SIZE_CHILD
    bmax_cef <- exp(lbmax_neonate) * CIRCUIT_SIZE_NEONATE +
      exp(lbmax_infant) * CIRCUIT_SIZE_INFANT +
      exp(lbmax_child) * CIRCUIT_SIZE_CHILD +
      exp(lbmax_adult) * is_adult_size
    kd_cef <- exp(lkd_pmea) * CIRCUIT_COATING_PMEA +
      exp(lkd_nopmea) * (1 - CIRCUIT_COATING_PMEA)
    thalf_off_cef <- (exp(lthalf_off_pmea) * CIRCUIT_COATING_PMEA +
      exp(lthalf_off_nopmea) * (1 - CIRCUIT_COATING_PMEA)) / 60  # min -> h
    koff_cef <- log(2) / thalf_off_cef  # 1/h
    kon_cef <- koff_cef / kd_cef        # L/(mg*h)

    # Cefazolin albumin binding (Data S1 $PK scales by ALB_CONC / 37 * NCF_VOL_DEV; Eq. 3 prints 40 g/L)
    bmax_alb <- exp(lbmax_albumin) * cont_alb * (alb_conc / 37) * ncf_vol_dev  # mg
    kd_alb <- exp(lkd_albumin)               # mg/L
    thalf_off_alb <- exp(lthalf_off_albumin) / 60  # min -> h
    koff_alb <- log(2) / thalf_off_alb       # 1/h
    kon_alb <- koff_alb / kd_alb             # L/(mg*h)

    # Red-cell equilibration rate constant (1/h; Data S1 uses TEQ_RBC_CEF = 5 min for both drugs)
    keq_rbc <- log(2) / (thalf_eq_rbc / 60)  # 1/h

    # Vancomycin depot absorption and device binding (Data S1 $PK: SIZE==1 neo, SIZE==3 child, else adult)
    thalf_abs_van <- exp(lthalf_abs_van)     # h
    ka_van <- log(2) / thalf_abs_van         # 1/h
    is_van_adult_or_other <- 1 - CIRCUIT_SIZE_NEONATE - CIRCUIT_SIZE_CHILD
    bmax_van <- exp(lbmax_van_neonate) * CIRCUIT_SIZE_NEONATE +
      exp(lbmax_van_child) * CIRCUIT_SIZE_CHILD +
      exp(lbmax_van_adult) * is_van_adult_or_other
    kd_van <- exp(lkd_van_pmea) * CIRCUIT_COATING_PMEA +
      exp(lkd_van_nopmea) * (1 - CIRCUIT_COATING_PMEA)
    thalf_off_van <- (exp(lthalf_off_van_pmea) * CIRCUIT_COATING_PMEA +
      exp(lthalf_off_van_nopmea) * (1 - CIRCUIT_COATING_PMEA)) / 60  # min -> h
    koff_van <- log(2) / thalf_off_van       # 1/h
    kon_van <- koff_van / kd_van             # L/(mg*h)

    # 3. Fluxes (Data S1 $DES)
    c_cef <- central / vc                          # mg/L unbound cefazolin
    c_cef_rbc <- rbc_partitioned / rbc_vol_device  # mg/L cefazolin in RBCs
    c_van <- central_van / vc_van                  # mg/L unbound vancomycin
    c_van_rbc <- rbc_partitioned_van / rbc_vol_device  # mg/L vancomycin in RBCs

    ron_cef <- kon_cef * c_cef * (bmax_cef - bound_device)             # mg/h
    roff_cef <- koff_cef * bound_device                                # mg/h
    ron_alb <- kon_alb * c_cef * (bmax_alb - bound_albumin) * cont_alb # mg/h
    roff_alb <- koff_alb * bound_albumin * cont_alb                    # mg/h

    ron_van <- kon_van * c_van * (bmax_van - bound_device_van)         # mg/h
    roff_van <- koff_van * bound_device_van                            # mg/h

    rin_rbc_cef <- keq_rbc * rbc_vol_device * kp_rbc * c_cef * has_blood      # mg/h
    rout_rbc_cef <- keq_rbc * rbc_vol_device * c_cef_rbc * has_blood        # mg/h
    rin_rbc_van <- keq_rbc * rbc_vol_device * kp_rbc_van * c_van * has_blood  # mg/h
    rout_rbc_van <- keq_rbc * rbc_vol_device * c_van_rbc * has_blood        # mg/h

    # Experimental sampling removal rates (mg/h and L/h)
    # Algebraically, Data S1 (DCC_CEF/FU_CEF - DCC_CEF) == bound_albumin / vc
    r_samp_unb_cef <- CIRCUIT_SAMPLING_ACTIVE * c_cef * ncf_vol_samp / sampdur
    r_samp_alb_cef <- CIRCUIT_SAMPLING_ACTIVE * (bound_albumin / vc) * ncf_vol_samp / sampdur * cont_alb
    r_samp_rbc_cef <- CIRCUIT_SAMPLING_ACTIVE * c_cef_rbc * rbc_vol_samp / sampdur * has_blood
    r_samp_unb_van <- CIRCUIT_SAMPLING_ACTIVE * c_van * ncf_vol_samp / sampdur
    r_samp_rbc_van <- CIRCUIT_SAMPLING_ACTIVE * c_van_rbc * rbc_vol_samp / sampdur * has_blood
    r_samp_vol <- CIRCUIT_SAMPLING_ACTIVE * ncf_vol_samp / sampdur

    # 4. ODE system (Data S1 $DES verbatim; closed circuit with no systemic elimination)
    # Note: Data S1 DADT(2) and DADT(3) omit the RBC-partitioning exchange terms (-rin_rbc + rout_rbc)
    d/dt(central) <- roff_cef - ron_cef + roff_alb - ron_alb - r_samp_unb_cef
    d/dt(bound_device) <- ron_cef - roff_cef
    d/dt(bound_albumin) <- ron_alb - roff_alb - r_samp_alb_cef
    d/dt(rbc_partitioned) <- rin_rbc_cef - rout_rbc_cef - r_samp_rbc_cef
    d/dt(sampled_unbound) <- r_samp_unb_cef
    d/dt(sampled_albumin) <- r_samp_alb_cef
    d/dt(sampled_rbc) <- r_samp_rbc_cef

    d/dt(depot_van) <- -ka_van * depot_van
    d/dt(central_van) <- ka_van * depot_van + roff_van - ron_van - r_samp_unb_van
    d/dt(bound_device_van) <- ron_van - roff_van
    d/dt(rbc_partitioned_van) <- rin_rbc_van - rout_rbc_van - r_samp_rbc_van
    d/dt(sampled_unbound_van) <- r_samp_unb_van
    d/dt(sampled_rbc_van) <- r_samp_rbc_van

    d/dt(vol_removed) <- r_samp_vol

    # 5. Zero-order mixing durations for rapid injections (apply with rate = -2 on dose records)
    dur(central) <- d1
    dur(central_van) <- d1

    # 6. Observations and combined residual error (Equation 6, Data S1 $ERROR)
    Cc <- central / vc
    Cc_van <- central_van / vc_van
    Cc ~ prop(propSd) + add(addSd)
    Cc_van ~ prop(propSd_van) + add(addSd_van)
  })
}
