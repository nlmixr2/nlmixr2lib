Eleveld_2025_remimazolam_bis <- function() {
  description <- paste(
    "Sequential population PK/PD inhibitory-Emax model for the bispectral",
    "index (BIS) produced by intravenous remimazolam (Eleveld 2025; 118 833",
    "observations, 613 individuals). The remimazolam three-compartment and",
    "CNS 7054 two-compartment arterial pharmacokinetics of",
    "modellib('Eleveld_2025_remimazolam') are carried forward unchanged and",
    "drive a massless effect compartment with its own equilibration rate",
    "constant ke0. BIS falls from its baseline by a sigmoidal Emax (fractional",
    "inhibition) term in effect-site concentration, in which arterial CNS 7054",
    "acts as a competitive antagonist producing acute tolerance. Effect-site",
    "Ce50 and ke0 decrease with age; the baseline carries additive variability",
    "equal to the residual error. The arterial-only PK layer is used (the",
    "effect site is linked to arterial concentrations); the venous",
    "arterio-venous model of the PK file is not needed for the PD and is",
    "omitted.",
    sep = " "
  )
  reference <- paste(
    "Eleveld DJ, Colin P, Van den Berg JP, Koomen JV, Stoehr T, Struys MMRF.",
    "Development and analysis of a remimazolam pharmacokinetics and",
    "pharmacodynamics model with proposed dosing and concentrations for",
    "anaesthesia and sedation. Br J Anaesth. 2025;135(1):206-217.",
    "doi:10.1016/j.bja.2025.02.038. PMC12597572.",
    "Pharmacokinetic layer: see modellib('Eleveld_2025_remimazolam').",
    sep = " "
  )
  vignette <- "Eleveld_2025_remimazolam"
  paper_specific_parameters <- c("f_venonly_etalcl")
  units <- list(
    time = "min",
    dosing = "mg (remimazolam)",
    concentration = "ng/mL (remimazolam and CNS 7054; the model output BIS is dimensionless, 0-100)"
  )

  compartmentData <- list(
    central = list(analyte = "remimazolam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "remimazolam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "remimazolam", units = "mg", specimen = "plasma", verified = TRUE),
    transit1 = list(
      analyte = "CNS 7054 (formed, not yet in the central compartment)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    central_cns7054 = list(analyte = "CNS 7054", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_cns7054 = list(analyte = "CNS 7054", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "remimazolam", units = "ng/mL", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Reference 70 kg; same allometric scaling as modellib('Eleveld_2025_remimazolam').",
      source_name = "WGT"
    ),
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Reference 35 years. On the PK layer, exp(K/1000 * (AGE - 35)) on remimazolam V3 and CNS 7054 Q2. On the BIS PD, both effect-site Ce50 (KCe50~age = -16.4) and ke0 (Kke0~age = -10.6) decrease with age.",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Sex indicator, 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Source coding M1F2 (male = 1, female = 2); K/100 * (M1F2 - 1) = K/100 * SEXF. PK-layer effects on remimazolam CL and V3.",
      source_name = "M1F2"
    ),
    CONMED_OPIOID = list(
      description = "Concomitant opioid administration, 1 = opioids present, 0 = absent.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Source coding OA1P2 (absent = 1, present = 2); CONMED_OPIOID = OA1P2 - 1. PK-layer effect only (lowers remimazolam and CNS 7054 CL); the BIS PD has no opioid term.",
      source_name = "OA1P2"
    ),
    HEPIMP_MODSEV = list(
      description = "Hepatic impairment indicator, 1 = Child-Pugh score > 8, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Classification scheme: Child-Pugh score > 8 (scores 9-15), NOT the usual Child-Pugh >= 7 cut-point. Missing hepatic function taken as normal. Source coding P1GT8; HEPIMP_MODSEV = P1GT8 - 1. PK-layer effects: raises remimazolam V3 and CNS 7054 Q2.",
      source_name = "P1GT8"
    ),
    RENALIMP_ESRD = list(
      description = "End-stage renal disease indicator, 1 = ESRD, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "ESRD definition not stated in the paper. Missing renal function taken as normal. Source coding H1ESRD2; RENALIMP_ESRD = H1ESRD2 - 1. PK-layer effect: lowers CNS 7054 CL.",
      source_name = "H1ESRD2"
    ),
    SAMPLE_VENOUS_ONLY = list(
      description = "Venous-only sampling indicator, 1 = the individual contributed only venous samples, 0 = arterial (or arterial and venous) samples.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Subject-level estimation device inherited from the PK layer: scales the SD of the remimazolam CL random effect by Kw2CL~ven = 1.86 (supplementary $PK ETA(4)*ETCLV). Set to 0 when simulating new individuals.",
      source_name = "AVFLAG (AVFLAG == 2)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 613L,
    n_studies = 20L,
    age_range = "6-93 years",
    weight_range = "21-171 kg",
    sex_female_pct = 100 * 258 / 613,
    disease_state = "Subset of the PK cohort with both remimazolam and CNS 7054 samples and BIS recordings: healthy volunteers and patients during general anaesthesia.",
    dose_range = "Intravenous boluses, infusions and target-controlled infusions across the pooled studies (Supplementary Table S1).",
    regions = "Europe, USA and Japan (PAION and UMCG data).",
    biomarkers = "Bispectral index (BIS), a processed-EEG depth-of-anaesthesia measure on a 0-100 scale; median-filtered in 10 s epochs, with an assumed 15 s signal-processing delay.",
    n_observations = "118 833 BIS observations from 613 individuals (355 male, 258 female).",
    notes = "The BIS model was fit sequentially (FOCE-I) on the individual remimazolam and CNS 7054 concentration estimates. Estimates from Table 1 'BIS' and the supplementary $THETA / $ERR blocks. The sigmoid (Hill) coefficient was fixed to 1. Baseline BIS carries additive variability equal to the residual variability (BASE = THETA(43) + BISSD*ETA(15))."
  )

  ini({
    # ---------------------------------------------------------------------
    # Pharmacokinetic layer -- identical to modellib('Eleveld_2025_remimazolam')
    # with the venous arterio-venous model dropped. All $THETA values FIXED.
    # ---------------------------------------------------------------------
    lvc <- fixed(1.460310); label("Remimazolam central volume V1ref at 70 kg (L)") # Table 1 V1ref = 4.31 L; $THETA(1) FIXED
    lvp <- fixed(2.509550); label("Remimazolam peripheral volume V2ref at 70 kg (L)") # Table 1 V2ref = 12.3 L; $THETA(2) FIXED
    lvp2 <- fixed(2.925370); label("Remimazolam peripheral volume V3ref at 70 kg (L)") # Table 1 V3ref = 18.6 L; $THETA(3) FIXED
    lcl <- fixed(0.1131190); label("Remimazolam elimination clearance CLref at 70 kg (L/min)") # Table 1 CLref = 1.12 L/min; $THETA(4) FIXED
    lq <- fixed(0.3733570); label("Remimazolam intercompartmental clearance Q2ref (L/min)") # Table 1 Q2ref = 1.45 L/min; $THETA(5) FIXED
    lq2 <- fixed(-1.211240); label("Remimazolam intercompartmental clearance Q3ref (L/min)") # Table 1 Q3ref = 0.298 L/min; $THETA(6) FIXED
    cov_age_vp2 <- fixed(7.308170); label("Age effect on remimazolam V3, K/1000 per year (unitless)") # Table 1 KV3~age = 7.31; $THETA(11) FIXED
    cov_sexf_cl <- fixed(16.28020); label("Female sex effect on remimazolam CL, K/100 (unitless)") # Table 1 KCL~sex = 16.3; $THETA(12) FIXED
    cov_sexf_vp2 <- fixed(28.70370); label("Female sex effect on remimazolam V3, K/100 (unitless)") # Table 1 KV3~sex = 28.7; $THETA(13) FIXED
    cov_opioid_cl <- fixed(-13.93400); label("Concomitant opioid effect on remimazolam CL, K/100 (unitless)") # Table 1 KCL~opiates = -13.9; $THETA(14) FIXED
    cov_hepimp_vp2 <- fixed(82.37880); label("Child-Pugh score > 8 effect on remimazolam V3, K/100 (unitless)") # Table 1 KV3~Pugh = 82.4; $THETA(15) FIXED
    f_venonly_etalcl <- fixed(1.861520); label("Multiplier of the remimazolam CL random-effect SD for venous-only sampling (unitless)") # Table 1 Kw2CL~ven = 1.86; $THETA(16) FIXED
    lktr <- fixed(-1.535490); label("CNS 7054 formation (depot) rate constant Kdepot at 70 kg (1/min)") # Table 1 Kdepot = 0.215 1/min; $THETA(21) FIXED
    lvc_cns7054 <- fixed(1.924610); label("CNS 7054 central volume V1ref at 70 kg (L)") # Table 1 V1ref = 6.85 L; $THETA(19) FIXED
    lvp_cns7054 <- fixed(1.633100); label("CNS 7054 peripheral volume V2ref at 70 kg (L)") # Table 1 V2ref = 5.12 L; $THETA(24) FIXED
    lcl_cns7054 <- fixed(-2.710040); label("CNS 7054 clearance CLref at 70 kg (L/min)") # Table 1 CLref = 0.0665 L/min; $THETA(20) FIXED
    lq_cns7054 <- fixed(-1.961730); label("CNS 7054 intercompartmental clearance Q2ref (L/min)") # Table 1 Q2ref = 0.141 L/min; $THETA(25) FIXED
    cov_esrd_cl_cns7054 <- fixed(-218.2610); label("End-stage renal disease effect on CNS 7054 CL, K/100 (unitless)") # Table 1 KCL~renal = -218; $THETA(26) FIXED
    cov_wt_cns7054 <- fixed(0.5184820); label("CNS 7054 weight size exponent Kscale (unitless)") # Table 1 Kscale = 0.518; $THETA(27) FIXED
    cov_opioid_cl_cns7054 <- fixed(-32.75030); label("Concomitant opioid effect on CNS 7054 CL, K/100 (unitless)") # Table 1 KCL~opiates = -32.8; $THETA(28) FIXED
    cov_hepimp_q_cns7054 <- fixed(188.2800); label("Child-Pugh score > 8 effect on CNS 7054 Q2, K/100 (unitless)") # Table 1 KQ2~Pugh = 188; $THETA(29) FIXED
    cov_age_q_cns7054 <- fixed(15.74090); label("Age effect on CNS 7054 Q2, K/1000 per year (unitless)") # Table 1 KQ2~age = 15.7; $THETA(30) FIXED

    # ---------------------------------------------------------------------
    # BIS inhibitory-Emax PD -- Table 1 ('BIS') and supplementary $THETA /
    # $ERR. Fractional inhibition BIS = base * (1 - peff); sigmoid Hill
    # coefficient fixed to 1.
    # ---------------------------------------------------------------------
    lke0 <- fixed(-1.931140); label("BIS effect-site equilibration rate constant ke0ref at age 35 (1/min)") # Table 1 ke0ref = 0.145 1/min; $THETA(42) = -1.931140 FIXED
    lec50 <- fixed(-0.01780770); label("Remimazolam effect-site Ce50 for BIS at age 35 (ug/mL)") # Table 1 Ce50ref = 0.982 ug/mL; $THETA(41) = -0.01780770 FIXED
    rbase <- fixed(93.71960); label("Drug-free baseline BIS (unitless)") # Table 1 Baseline = 93.7; $THETA(43) = 93.71960 FIXED
    lec50_cns7054 <- fixed(2.129380); label("CNS 7054 competitive-interaction concentration Ca50 for BIS (ug/mL)") # Table 1 Ca50 = 8.41 ug/mL; $THETA(45) 'e50(met)=8.409651' = 2.129380 FIXED; supplementary ME50B
    cov_age_ec50 <- fixed(-16.40380); label("Age effect on BIS Ce50, K/1000 per year (unitless)") # Table 1 KCe50~age = -16.4; $THETA(46) = -16.40380 FIXED
    cov_age_ke0 <- fixed(-10.64560); label("Age effect on BIS ke0, K/1000 per year (unitless)") # Table 1 Kke0~age = -10.6; $THETA(47) = -10.64560 FIXED

    # PK-layer inter-individual variability, Table 1 'IIV (omega2)'.
    etalvc ~ 0.0631 # Table 1 remimazolam V1ref omega2 = 0.0631 (CV 25.5%)
    etalvp ~ 0.203 # Table 1 remimazolam V2ref omega2 = 0.203 (CV 47.5%)
    etalvp2 ~ 0.138 # Table 1 remimazolam V3ref omega2 = 0.138 (CV 38.4%)
    etalcl ~ 0.0297 # Table 1 remimazolam CLref omega2 = 0.0297 (CV 17.4%)
    etalq ~ 0.105 # Table 1 remimazolam Q2ref omega2 = 0.105 (CV 33.2%)
    etalq2 ~ 0.118 # Table 1 remimazolam Q3ref omega2 = 0.118 (CV 35.5%)
    etalktr ~ 0.257 # Table 1 CNS7054 Kdepot omega2 = 0.257 (CV 54.2%)
    etalvc_cns7054 ~ 0.0888 # Table 1 CNS7054 V1ref omega2 = 0.0888 (CV 30.5%)
    etalvp_cns7054 ~ 0.443 # Table 1 CNS7054 V2ref omega2 = 0.443 (CV 74.7%)
    etalcl_cns7054 ~ 0.145 # Table 1 CNS7054 CLref omega2 = 0.145 (CV 39.5%)
    etalq_cns7054 ~ 0.989 # Table 1 CNS7054 Q2ref omega2 = 0.989 (CV 130%)
    # BIS PD IIV (Table 1) on ke0 and Ce50; baseline additive variability.
    etalke0 ~ 0.549 # Table 1 BIS ke0ref omega2 = 0.549 (CV 85.5%)
    etalec50 ~ 0.228 # Table 1 BIS Ce50ref omega2 = 0.228 (CV 50.6%)
    etarbase ~ fixed(46.00822) # Results: baseline variability equal to the residual variability; supplementary $PK BASE = THETA(43) + BISSD*ETA(15), so variance = 6.782936^2 = 46.00822

    # BIS additive residual error (supplementary $PK BISSD = EXP(THETA(44))).
    addSd_BIS <- fixed(6.782936); label("BIS additive residual SD (unitless)") # $THETA(44) 'BIS error=6.782936' = 1.914410 FIXED; exp(1.914410) = 6.782936
  })

  model({
    mrat <- 425.3 / 439.3 # supplementary $PK MRAT (100% molar conversion)
    mgL_to_ngmL <- 1000
    ngmL_to_ugmL <- 1 / 1000

    vsiz <- WT / 70
    csiz <- vsiz^0.75
    vsiz_cns7054 <- vsiz^cov_wt_cns7054

    vc <- vsiz * exp(lvc + etalvc)
    vp <- vsiz * exp(lvp + etalvp)
    vp2 <- vsiz * exp(lvp2 + etalvp2 + cov_age_vp2 / 1000 * (AGE - 35) +
      cov_sexf_vp2 / 100 * SEXF + cov_hepimp_vp2 / 100 * HEPIMP_MODSEV)
    etacl_scale <- 1 + (f_venonly_etalcl - 1) * SAMPLE_VENOUS_ONLY
    cl <- csiz * exp(lcl + etalcl * etacl_scale + cov_sexf_cl / 100 * SEXF +
      cov_opioid_cl / 100 * CONMED_OPIOID)
    q <- (vp / exp(lvp))^0.75 * exp(lq + etalq)
    q2 <- (vp2 / exp(lvp2))^0.75 * exp(lq2 + etalq2)

    vc_cns7054 <- exp(lvc_cns7054 + etalvc_cns7054) * vsiz_cns7054
    vp_cns7054 <- exp(lvp_cns7054 + etalvp_cns7054) * vsiz_cns7054
    cl_cns7054 <- exp(lcl_cns7054 + etalcl_cns7054 +
      cov_esrd_cl_cns7054 / 100 * RENALIMP_ESRD +
      cov_opioid_cl_cns7054 / 100 * CONMED_OPIOID) * vsiz_cns7054^0.75
    q_cns7054 <- exp(lq_cns7054 + etalq_cns7054 +
      cov_hepimp_q_cns7054 / 100 * HEPIMP_MODSEV + cov_age_q_cns7054 / 1000 * (AGE - 35)) *
      (vp_cns7054 / exp(lvp_cns7054))^0.75
    ktr <- exp(lktr + etalktr) * vsiz_cns7054^(-0.25)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2
    kel_cns7054 <- cl_cns7054 / vc_cns7054
    k12_cns7054 <- q_cns7054 / vc_cns7054
    k21_cns7054 <- q_cns7054 / vp_cns7054

    # BIS PD parameters (age on ke0 and Ce50; additive baseline variability).
    ke0 <- exp(lke0 + etalke0 + cov_age_ke0 / 1000 * (AGE - 35))
    ec50 <- exp(lec50 + etalec50 + cov_age_ec50 / 1000 * (AGE - 35))
    ec50_cns7054 <- exp(lec50_cns7054)
    base <- rbase + etarbase

    # Structural ODEs (arterial PK + BIS effect site; supplementary $DES
    # A(1)-A(3), A(5)-A(7), A(10)).
    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    Cc <- central / vc * mgL_to_ngmL
    d/dt(transit1) <- kel * central * mrat - ktr * transit1
    d/dt(central_cns7054) <- ktr * transit1 - (kel_cns7054 + k12_cns7054) * central_cns7054 +
      k21_cns7054 * peripheral1_cns7054
    d/dt(peripheral1_cns7054) <- k12_cns7054 * central_cns7054 - k21_cns7054 * peripheral1_cns7054
    Cc_cns7054 <- central_cns7054 / vc_cns7054 * mgL_to_ngmL
    d/dt(effect) <- ke0 * (Cc - effect)

    # Competitive interaction of arterial CNS 7054 with the remimazolam
    # effect-site concentration (both in ug/mL), Hill coefficient 1.
    cmet <- Cc_cns7054 * ngmL_to_ugmL
    ce <- effect * ngmL_to_ugmL

    # Fractional inhibition of the baseline (supplementary $ERR PEFFB / BPRED).
    peff <- (ce / ec50) / (1 + ce / ec50 + cmet / ec50_cns7054)
    BIS <- base * (1 - peff)

    BIS ~ add(addSd_BIS)
  })
}
