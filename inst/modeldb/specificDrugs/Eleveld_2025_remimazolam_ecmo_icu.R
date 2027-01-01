Eleveld_2025_remimazolam_ecmo_icu <- function() {
  description <- paste(
    "Post hoc extracorporeal-membrane-oxygenation (ECMO) and intensive-care",
    "(ICU) adjustment of the Eleveld 2025 remimazolam / CNS 7054",
    "pharmacokinetic model. The remimazolam three-compartment and CNS 7054",
    "two-compartment arterial / venous pharmacokinetics of",
    "modellib('Eleveld_2025_remimazolam') are carried forward unchanged, and",
    "multiplicative factors from Table 2 (estimated on the 141 ECMO and ICU",
    "patients excluded from the main PK model) are applied: an increased",
    "remimazolam V1 while ECMO is running; decreased remimazolam V1/V2/V3 and",
    "CL and increased CNS 7054 V2 for ECMO patients as a group; and increased",
    "remimazolam V3, decreased CNS 7054 CL and a further decrease in",
    "remimazolam CL after 24 h for ICU patients. The authors recommend the",
    "unadjusted population model with titration-to-effect for TCI in these",
    "patients (Discussion); this model reproduces the reported adjustments for",
    "completeness.",
    sep = " "
  )
  reference <- paste(
    "Eleveld DJ, Colin P, Van den Berg JP, Koomen JV, Stoehr T, Struys MMRF.",
    "Development and analysis of a remimazolam pharmacokinetics and",
    "pharmacodynamics model with proposed dosing and concentrations for",
    "anaesthesia and sedation. Br J Anaesth. 2025;135(1):206-217.",
    "doi:10.1016/j.bja.2025.02.038. PMC12597572.",
    "Base pharmacokinetic model: see modellib('Eleveld_2025_remimazolam').",
    sep = " "
  )
  vignette <- "Eleveld_2025_remimazolam"
  paper_specific_parameters <- c("f_venonly_etalcl", "lfven_delay")
  units <- list(
    time = "min",
    dosing = "mg (remimazolam)",
    concentration = "ng/mL (remimazolam and CNS 7054)"
  )

  compartmentData <- list(
    central = list(analyte = "remimazolam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "remimazolam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "remimazolam", units = "mg", specimen = "plasma", verified = TRUE),
    venous = list(analyte = "remimazolam", units = "ng/mL", specimen = "plasma", verified = TRUE),
    transit1 = list(
      analyte = "CNS 7054 (formed, not yet in the central compartment)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    central_cns7054 = list(analyte = "CNS 7054", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_cns7054 = list(analyte = "CNS 7054", units = "mg", specimen = "plasma", verified = TRUE),
    venous_cns7054 = list(analyte = "CNS 7054", units = "ng/mL", specimen = "plasma", verified = TRUE)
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
      notes = "Reference 35 years. Exponential effect exp(K/1000 * (AGE - 35)) on remimazolam V3 and CNS 7054 Q2.",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Sex indicator, 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Source coding M1F2 (male = 1, female = 2); K/100 * (M1F2 - 1) = K/100 * SEXF. Effects on remimazolam CL and V3.",
      source_name = "M1F2"
    ),
    CONMED_OPIOID = list(
      description = "Concomitant opioid administration, 1 = opioids present, 0 = absent.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Source coding OA1P2 (absent = 1, present = 2); CONMED_OPIOID = OA1P2 - 1. Lowers remimazolam and CNS 7054 CL.",
      source_name = "OA1P2"
    ),
    HEPIMP_MODSEV = list(
      description = "Hepatic impairment indicator, 1 = Child-Pugh score > 8, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Classification scheme: Child-Pugh score > 8 (scores 9-15). Missing hepatic function taken as normal. Source coding P1GT8; HEPIMP_MODSEV = P1GT8 - 1. Raises remimazolam V3 and CNS 7054 Q2.",
      source_name = "P1GT8"
    ),
    RENALIMP_ESRD = list(
      description = "End-stage renal disease indicator, 1 = ESRD, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "ESRD definition not stated. Missing renal function taken as normal. Source coding H1ESRD2; RENALIMP_ESRD = H1ESRD2 - 1. Lowers CNS 7054 CL.",
      source_name = "H1ESRD2"
    ),
    SAMPLE_VENOUS_ONLY = list(
      description = "Venous-only sampling indicator, 1 = the individual contributed only venous samples, 0 = arterial (or arterial and venous) samples.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Subject-level estimation device inherited from the PK layer: scales the SD of the remimazolam CL random effect by Kw2CL~ven = 1.86. Set to 0 when simulating new individuals.",
      source_name = "AVFLAG (AVFLAG == 2)"
    ),
    ECMO_STATUS = list(
      description = "ECMO-patient-cohort indicator, 1 = individual receiving ECMO (whole record, before, during and after support), 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "SUBJECT-LEVEL (time-fixed). Carries the Table 2 'Fx~IECMO' (individuals receiving ECMO, treated as a group) adjustments, estimated on study CNS7056-010: remimazolam V1 and V2 x 0.189 (KV~IECMO), V3 x 0.722 (KV3~IECMO), CL x 0.815 (KCL~IECMO); CNS 7054 V2 x 2.03 (KV2~IECMO) and CL x 0.815 (shared KCL~IECMO). Paired with the time-varying ECMO_ACTIVE; both must be supplied for the ECMO adjustments to be exact.",
      source_name = "Fx~IECMO (individuals receiving ECMO)"
    ),
    ECMO_ACTIVE = list(
      description = "ECMO-in-progress indicator, 1 = record drawn while ECMO support is running, 0 = before cannulation, after decannulation, or never on ECMO.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "TIME-VARYING within subject. Carries the Table 2 'Fx~ECMO' (during ECMO) adjustment: remimazolam V1 x 46.1 (KV1~ECMO) only between the start and end of ECMO. Meaningful only together with ECMO_STATUS = 1.",
      source_name = "Fx~ECMO (during ECMO)"
    ),
    DIS_CRITILL = list(
      description = "ICU-treatment indicator, 1 = individual treated in the intensive care unit, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "SUBJECT-LEVEL (time-fixed). Carries the Table 2 ICU adjustments for the ONO-2745-04 and REHSCU_ICU sedation cohorts: remimazolam V3 x 1.59 (KV3~ICU) and CNS 7054 CL x 0.426 (KCL~ICU); and gates the further remimazolam CL x 0.264 (KCL~24h) once ICU treatment has lasted more than 24 h (see T_FIRSTDOSE). Predictive performance was poor in these patients, especially for venous samples (Results).",
      source_name = "Fx~ICU"
    ),
    T_FIRSTDOSE = list(
      description = "Time since the first remimazolam dose of the ICU treatment course.",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = "Used only as the switch for the Table 2 'Fx~24h' ('treatment in ICU longer than 24 hours') factor: remimazolam CL x 0.264 (KCL~24h) when DIS_CRITILL = 1 and T_FIRSTDOSE > 24. Time zero is taken as the start of remimazolam ICU sedation; the paper does not define the clock further.",
      source_name = "Fx~24h"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 141L,
    n_studies = 3L,
    age_range = "adults (ECMO cardiac-surgery and ICU-sedation cohorts)",
    disease_state = "Cardiac-surgery patients receiving ECMO (study CNS7056-010) and patients sedated in the ICU (studies ONO-2745-04 and REHSCU_ICU) -- the 141 individuals excluded from the main PK model because ECMO and ICU treatment disrupted model development.",
    dose_range = "Intravenous infusions for ECMO cardiac anaesthesia and ICU sedation.",
    regions = "Europe and Japan (PAION and UMCG data).",
    notes = "Post hoc analysis layered on the fixed main PK model (Table 2). The ECMO adjustment is estimated on study CNS7056-010 (62 individuals); the ICU adjustment on ONO-2745-04 (49) and REHSCU_ICU (30). Table 2 values are reported as point estimates with 99% confidence limits (no full-precision or IIV values are published for the post hoc factors). MdAPE for remimazolam arterial samples was 19.0% (ECMO) and 24.4% (ICU); venous ICU predictions were poor (83.7%). The authors recommend the unadjusted population model with titration-to-effect for TCI in these patients."
  )

  ini({
    # ---------------------------------------------------------------------
    # Base PK layer -- remimazolam (3-cmt) + CNS 7054 (2-cmt) + arterio-venous
    # delay, identical to modellib('Eleveld_2025_remimazolam'). All $THETA
    # values FIXED in the supplement.
    # ---------------------------------------------------------------------
    lvc <- fixed(1.460310); label("Remimazolam central volume V1ref at 70 kg (L)") # Table 1 V1ref = 4.31 L; $THETA(1) FIXED
    lvp <- fixed(2.509550); label("Remimazolam peripheral volume V2ref at 70 kg (L)") # Table 1 V2ref = 12.3 L; $THETA(2) FIXED
    lvp2 <- fixed(2.925370); label("Remimazolam peripheral volume V3ref at 70 kg (L)") # Table 1 V3ref = 18.6 L; $THETA(3) FIXED
    lcl <- fixed(0.1131190); label("Remimazolam elimination clearance CLref at 70 kg (L/min)") # Table 1 CLref = 1.12 L/min; $THETA(4) FIXED
    lq <- fixed(0.3733570); label("Remimazolam intercompartmental clearance Q2ref (L/min)") # Table 1 Q2ref = 1.45 L/min; $THETA(5) FIXED
    lq2 <- fixed(-1.211240); label("Remimazolam intercompartmental clearance Q3ref (L/min)") # Table 1 Q3ref = 0.298 L/min; $THETA(6) FIXED
    lfven_delay <- fixed(-2.022110); label("Mixing fraction of the delayed venous state in venous plasma (fraction)") # Table 1 Fven = 13.2%; $THETA(9) FIXED
    lkdelay_ven <- fixed(-4.237270); label("Arterio-venous first-order delay rate constant Kdelayref at 70 kg (1/min)") # Table 1 Kdelayref = 0.0144 1/min; $THETA(10) FIXED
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
    # Post hoc ECMO / ICU adjustment factors, Table 2. These are estimated
    # (reported with 99% confidence limits), not held FIXED in the supplement,
    # so they are left as ordinary parameters; no full-precision or IIV values
    # are published for them.
    # ---------------------------------------------------------------------
    cov_ecmo_active_vc <- 46.1; label("Remimazolam V1 multiplier while ECMO is running, KV1~ECMO (unitless)") # Table 2 KV1~ECMO = 46.1
    cov_ecmo_vc <- 0.189; label("Remimazolam V1 and V2 multiplier for ECMO patients, KV~IECMO (unitless)") # Table 2 KV~IECMO = 0.189
    cov_ecmo_vp_cns7054 <- 2.03; label("CNS 7054 V2 multiplier for ECMO patients, KV2~IECMO (unitless)") # Table 2 KV2~IECMO = 2.03
    cov_ecmo_vp2 <- 0.722; label("Remimazolam V3 multiplier for ECMO patients, KV3~IECMO (unitless)") # Table 2 KV3~IECMO = 0.722
    cov_icu_vp2 <- 1.59; label("Remimazolam V3 multiplier for ICU patients, KV3~ICU (unitless)") # Table 2 KV3~ICU = 1.59
    cov_ecmo_cl <- 0.815; label("Remimazolam and CNS 7054 CL multiplier for ECMO patients, KCL~IECMO (unitless)") # Table 2 KCL~IECMO = 0.815
    cov_icu24_cl <- 0.264; label("Remimazolam CL multiplier after 24 h of ICU treatment, KCL~24h (unitless)") # Table 2 KCL~24h = 0.264
    cov_icu_cl_cns7054 <- 0.426; label("CNS 7054 CL multiplier for ICU patients, KCL~ICU (unitless)") # Table 2 KCL~ICU = 0.426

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

    # Residual error (transform-both-sides log; log-normal observation model).
    expSd <- fixed(0.1205923); label("Remimazolam arterial residual SD on the log scale (unitless)") # $THETA(7) = -2.115340 FIXED; exp = 0.1205923
    expSd_Cvenous <- fixed(0.3767456); label("Remimazolam venous residual SD on the log scale (unitless)") # $THETA(8) = -0.9761850 FIXED; exp = 0.3767456
    expSd_cns7054 <- fixed(0.06515801); label("CNS 7054 arterial residual SD on the log scale (unitless)") # $THETA(22) = -2.730940 FIXED; exp = 0.06515801
    expSd_Cvenous_cns7054 <- fixed(0.1635527); label("CNS 7054 venous residual SD on the log scale (unitless)") # $THETA(23) = -1.810620 FIXED; exp = 0.1635527
  })

  model({
    mrat <- 425.3 / 439.3
    mgL_to_ngmL <- 1000

    vsiz <- WT / 70
    csiz <- vsiz^0.75
    vsiz_cns7054 <- vsiz^cov_wt_cns7054

    # ICU-longer-than-24 h switch (Table 2 Fx~24h).
    icu24 <- DIS_CRITILL * (T_FIRSTDOSE > 24)

    # Base PK-model parameters (subscript PK in Table 2). Q2 / Q3 use
    # compartmental allometry on the PK-model (pre-adjustment) volumes, and
    # are not themselves adjusted by the post hoc factors.
    vc_pk <- vsiz * exp(lvc + etalvc)
    vp_pk <- vsiz * exp(lvp + etalvp)
    vp2_pk <- vsiz * exp(lvp2 + etalvp2 + cov_age_vp2 / 1000 * (AGE - 35) +
      cov_sexf_vp2 / 100 * SEXF + cov_hepimp_vp2 / 100 * HEPIMP_MODSEV)
    etacl_scale <- 1 + (f_venonly_etalcl - 1) * SAMPLE_VENOUS_ONLY
    cl_pk <- csiz * exp(lcl + etalcl * etacl_scale + cov_sexf_cl / 100 * SEXF +
      cov_opioid_cl / 100 * CONMED_OPIOID)
    q <- (vp_pk / exp(lvp))^0.75 * exp(lq + etalq)
    q2 <- (vp2_pk / exp(lvp2))^0.75 * exp(lq2 + etalq2)
    vc_cns7054 <- exp(lvc_cns7054 + etalvc_cns7054) * vsiz_cns7054
    vp_cns7054_pk <- exp(lvp_cns7054 + etalvp_cns7054) * vsiz_cns7054
    cl_cns7054_pk <- exp(lcl_cns7054 + etalcl_cns7054 +
      cov_esrd_cl_cns7054 / 100 * RENALIMP_ESRD +
      cov_opioid_cl_cns7054 / 100 * CONMED_OPIOID) * vsiz_cns7054^0.75
    q_cns7054 <- exp(lq_cns7054 + etalq_cns7054 +
      cov_hepimp_q_cns7054 / 100 * HEPIMP_MODSEV + cov_age_q_cns7054 / 1000 * (AGE - 35)) *
      (vp_cns7054_pk / exp(lvp_cns7054))^0.75
    ktr <- exp(lktr + etalktr) * vsiz_cns7054^(-0.25)

    # Post hoc ECMO / ICU multipliers (Table 2). All equal 1 outside the ECMO
    # and ICU cohorts.
    vc <- vc_pk * cov_ecmo_active_vc^ECMO_ACTIVE * cov_ecmo_vc^ECMO_STATUS
    vp <- vp_pk * cov_ecmo_vc^ECMO_STATUS
    vp2 <- vp2_pk * cov_ecmo_vp2^ECMO_STATUS * cov_icu_vp2^DIS_CRITILL
    cl <- cl_pk * cov_ecmo_cl^ECMO_STATUS * cov_icu24_cl^icu24
    vp_cns7054 <- vp_cns7054_pk * cov_ecmo_vp_cns7054^ECMO_STATUS
    cl_cns7054 <- cl_cns7054_pk * cov_ecmo_cl^ECMO_STATUS * cov_icu_cl_cns7054^DIS_CRITILL

    # Arterio-venous mixing (shared by remimazolam and CNS 7054).
    fven_delay <- exp(lfven_delay)
    kdelay_ven <- exp(lkdelay_ven) * vsiz^(-0.25)

    # Micro-constants from the adjusted parameters.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2
    kel_cns7054 <- cl_cns7054 / vc_cns7054
    k12_cns7054 <- q_cns7054 / vc_cns7054
    k21_cns7054 <- q_cns7054 / vp_cns7054

    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    Cc <- central / vc * mgL_to_ngmL
    d/dt(venous) <- kdelay_ven * (Cc - venous)
    d/dt(transit1) <- kel * central * mrat - ktr * transit1
    d/dt(central_cns7054) <- ktr * transit1 - (kel_cns7054 + k12_cns7054) * central_cns7054 +
      k21_cns7054 * peripheral1_cns7054
    d/dt(peripheral1_cns7054) <- k12_cns7054 * central_cns7054 - k21_cns7054 * peripheral1_cns7054
    Cc_cns7054 <- central_cns7054 / vc_cns7054 * mgL_to_ngmL
    d/dt(venous_cns7054) <- kdelay_ven * (Cc_cns7054 - venous_cns7054)

    Cvenous <- fven_delay * venous + (1 - fven_delay) * Cc
    Cvenous_cns7054 <- fven_delay * venous_cns7054 + (1 - fven_delay) * Cc_cns7054

    Cc ~ lnorm(expSd)
    Cvenous ~ lnorm(expSd_Cvenous)
    Cc_cns7054 ~ lnorm(expSd_cns7054)
    Cvenous_cns7054 ~ lnorm(expSd_Cvenous_cns7054)
  })
}
