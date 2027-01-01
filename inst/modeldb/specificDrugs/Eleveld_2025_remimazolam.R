Eleveld_2025_remimazolam <- function() {
  description <- paste(
    "Population pharmacokinetic model for intravenous remimazolam and its",
    "inactive carboxylic-acid metabolite CNS 7054, developed from 20 pooled",
    "studies (933 individuals aged 6-93 years, 21-171 kg; Eleveld 2025).",
    "Remimazolam is a three-compartment model; CNS 7054 is a two-compartment",
    "model fed by all of remimazolam elimination clearance (100% molar",
    "conversion) through one first-order delay (depot) compartment. Arterial",
    "concentrations are the central concentrations; venous concentrations are",
    "a fixed-fraction mixture of the central concentration and a first-order",
    "delayed copy of it (Hermann/Henthorn arterio-venous model). Volumes",
    "scale linearly and clearances with exponent 0.75 on weight (CNS 7054:",
    "estimated size exponent), with age, sex, concomitant-opioid, Child-Pugh",
    "score > 8 and end-stage-renal-disease covariate effects. The companion",
    "PD models (modellib('Eleveld_2025_remimazolam_moaas') and",
    "modellib('Eleveld_2025_remimazolam_bis')) and the post hoc ECMO / ICU",
    "adjustments (modellib('Eleveld_2025_remimazolam_ecmo_icu')) build on",
    "this PK layer.",
    sep = " "
  )
  reference <- paste(
    "Eleveld DJ, Colin P, Van den Berg JP, Koomen JV, Stoehr T, Struys MMRF.",
    "Development and analysis of a remimazolam pharmacokinetics and",
    "pharmacodynamics model with proposed dosing and concentrations for",
    "anaesthesia and sedation. Br J Anaesth. 2025;135(1):206-217.",
    "doi:10.1016/j.bja.2025.02.038. PMC12597572.",
    sep = " "
  )
  vignette <- "Eleveld_2025_remimazolam"
  paper_specific_parameters <- c("f_venonly_etalcl", "lfven_delay")
  units <- list(
    time = "min",
    dosing = "mg (remimazolam)",
    concentration = "ng/mL (remimazolam and CNS 7054)"
  )

  # What each ODE state holds, verified against the supplementary NONMEM $DES
  # block (A(1)-A(8)) and Figure 1. The venous states hold a CONCENTRATION in
  # ng/mL (they equilibrate towards the central concentration), not an amount;
  # the canonical bare 'venous' compartment is reused with concentration units
  # declared here (maintainers' ruling 2026-12-24).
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
      notes = "Reference 70 kg. Remimazolam volumes scale with (WT/70), clearance with (WT/70)^0.75, and Q2/Q3 with (V2/V2ref)^0.75 and (V3/V3ref)^0.75 (compartmental allometry). The arterio-venous delay rate constant scales with (WT/70)^-0.25. CNS 7054 volumes scale with (WT/70)^Kscale, clearance with ((WT/70)^Kscale)^0.75 and the formation-delay (depot) rate constant with ((WT/70)^Kscale)^-0.25 (supplementary $PK: VSCA, CLM, KMD).",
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
      notes = "Source coding M1F2 (male = 1, female = 2); the source term K/100 * (M1F2 - 1) equals K/100 * SEXF. Effects on remimazolam CL and V3.",
      source_name = "M1F2"
    ),
    CONMED_OPIOID = list(
      description = "Concomitant opioid administration, 1 = opioids present, 0 = absent.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Source coding OA1P2 (absent = 1, present = 2); CONMED_OPIOID = OA1P2 - 1. Handled as a binary covariate without regard to the opioid or its concentration (Limitations). Lowers remimazolam and CNS 7054 CL. The paper's dosing simulations assume opioids are present.",
      source_name = "OA1P2"
    ),
    HEPIMP_MODSEV = list(
      description = "Hepatic impairment indicator, 1 = Child-Pugh score > 8, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Classification scheme: Child-Pugh score > 8 (scores 9-15, i.e. the upper part of Child-Pugh class B plus class C), NOT the usual Child-Pugh >= 7 (class B/C) cut-point; documented here as the HEPIMP_MODSEV register entry requires. Missing hepatic function was taken as normal. Source coding P1GT8 (normal = 1, score > 8 = 2); HEPIMP_MODSEV = P1GT8 - 1. Raises remimazolam V3 and CNS 7054 Q2.",
      source_name = "P1GT8"
    ),
    RENALIMP_ESRD = list(
      description = "End-stage renal disease indicator, 1 = ESRD, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "The paper does not state the ESRD definition; the data came from the CNS7056-012 hepatic/renal impairment study (Stoehr 2021). Missing renal function was taken as normal. Source coding H1ESRD2 (normal = 1, ESRD = 2); RENALIMP_ESRD = H1ESRD2 - 1. Acts on CNS 7054 CL only.",
      source_name = "H1ESRD2"
    ),
    SAMPLE_VENOUS_ONLY = list(
      description = "Venous-only sampling indicator, 1 = the individual contributed only venous samples, 0 = arterial (or arterial and venous) samples.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Subject-level estimation device: the remimazolam CL random effect is multiplied by Kw2CL~ven = 1.86 for individuals whose samples were venous only (supplementary $PK: ETCLV = 1, IF (AVFLAG.EQ.2) ETCLV = THETA(16), with CL = CSIZ*EXP(THETA(4) + ETA(4)*ETCLV + ...)). Derive SAMPLE_VENOUS_ONLY = as.integer(AVFLAG == 2). Set to 0 when simulating new individuals.",
      source_name = "AVFLAG (AVFLAG == 2)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 933L,
    n_studies = 20L,
    age_range = "6-93 years",
    weight_range = "21-171 kg",
    sex_female_pct = 100 * 365 / 933,
    disease_state = "Healthy volunteers and patients receiving remimazolam for procedural sedation (colonoscopy, bronchoscopy), general anaesthesia (including ASA III patients), paediatric procedural sedation, and hepatic or renal impairment. A further 141 ECMO and ICU patients (studies CNS7056-010, ONO-2745-04 and REHSCU_ICU) were excluded from this model and used only for the post hoc adjustments (see modellib('Eleveld_2025_remimazolam_ecmo_icu')).",
    dose_range = "Intravenous boluses, infusions and target-controlled infusions across 20 phase I-III studies (Supplementary Table S1).",
    regions = "Europe, USA and Japan (PAION and UMCG data).",
    n_observations = "Remimazolam 7633 concentrations (3737 arterial, 3896 venous; 933 individuals); CNS 7054 7420 (3276 arterial, 4144 venous; 905 individuals).",
    notes = "1930 individual sessions in the aggregated files; multiple sessions of one individual were treated as independent individuals. Remimazolam and CNS 7054 concentrations in the first 2 and 3 min of drug administration, respectively, were excluded. The CNS 7054 model was fit sequentially on the individual remimazolam estimates. Demographics in Supplementary Figure S1."
  )

  ini({
    # Remimazolam PK -- Eleveld 2025 Table 1 ('Remimazolam') with the
    # full-precision final values of the supplementary $THETA block. All
    # $THETA values are flagged FIXED in the supplement because the published
    # final model is applied with its parameters held, so they are wrapped in
    # fixed() to preserve that provenance.
    lvc <- fixed(1.460310); label("Remimazolam central volume V1ref at 70 kg (L)") # Table 1 V1ref = 4.31 L; $THETA(1) 'remimazolam log(v1)' = 1.460310 FIXED
    lvp <- fixed(2.509550); label("Remimazolam peripheral volume V2ref at 70 kg (L)") # Table 1 V2ref = 12.3 L; $THETA(2) 'remimazolam log(v2)' = 2.509550 FIXED
    lvp2 <- fixed(2.925370); label("Remimazolam peripheral volume V3ref at 70 kg (L)") # Table 1 V3ref = 18.6 L; $THETA(3) 'remimazolam log(v3)' = 2.925370 FIXED
    lcl <- fixed(0.1131190); label("Remimazolam elimination clearance CLref at 70 kg (L/min)") # Table 1 CLref = 1.12 L/min; $THETA(4) 'remimazolam log(cl)' = 0.1131190 FIXED
    lq <- fixed(0.3733570); label("Remimazolam intercompartmental clearance Q2ref (L/min)") # Table 1 Q2ref = 1.45 L/min; $THETA(5) 'remimazolam log(q2)' = 0.3733570 FIXED
    lq2 <- fixed(-1.211240); label("Remimazolam intercompartmental clearance Q3ref (L/min)") # Table 1 Q3ref = 0.298 L/min; $THETA(6) 'remimazolam log(q3)' = -1.211240 FIXED
    lfven_delay <- fixed(-2.022110); label("Mixing fraction of the delayed venous state in venous plasma (fraction)") # Table 1 Fven = 13.2%; $THETA(9) 'venous log(fraction)' = -2.022110 FIXED
    lkdelay_ven <- fixed(-4.237270); label("Arterio-venous first-order delay rate constant Kdelayref at 70 kg (1/min)") # Table 1 Kdelayref = 0.0144 1/min; $THETA(10) 'venous log(ke0)' = -4.237270 FIXED
    cov_age_vp2 <- fixed(7.308170); label("Age effect on remimazolam V3, K/1000 per year (unitless)") # Table 1 KV3~age = 7.31; $THETA(11) = 7.308170 FIXED
    cov_sexf_cl <- fixed(16.28020); label("Female sex effect on remimazolam CL, K/100 (unitless)") # Table 1 KCL~sex = 16.3; $THETA(12) = 16.28020 FIXED
    cov_sexf_vp2 <- fixed(28.70370); label("Female sex effect on remimazolam V3, K/100 (unitless)") # Table 1 KV3~sex = 28.7; $THETA(13) = 28.70370 FIXED
    cov_opioid_cl <- fixed(-13.93400); label("Concomitant opioid effect on remimazolam CL, K/100 (unitless)") # Table 1 KCL~opiates = -13.9; $THETA(14) = -13.93400 FIXED
    cov_hepimp_vp2 <- fixed(82.37880); label("Child-Pugh score > 8 effect on remimazolam V3, K/100 (unitless)") # Table 1 KV3~Pugh = 82.4; $THETA(15) = 82.37880 FIXED
    f_venonly_etalcl <- fixed(1.861520); label("Multiplier of the remimazolam CL random-effect SD for venous-only sampling (unitless)") # Table 1 Kw2CL~ven = 1.86; $THETA(16) 'venous variance CL' = 1.861520 FIXED

    # CNS 7054 PK -- Table 1 ('CNS7054') and the supplementary $THETA block.
    lktr <- fixed(-1.535490); label("CNS 7054 formation (depot) rate constant Kdepot at 70 kg (1/min)") # Table 1 Kdepot = 0.215 1/min; $THETA(21) 'CNS7054 log(kdepot)' = -1.535490 FIXED
    lvc_cns7054 <- fixed(1.924610); label("CNS 7054 central volume V1ref at 70 kg (L)") # Table 1 V1ref = 6.85 L; $THETA(19) 'CNS7054 log(v1)' = 1.924610 FIXED
    lvp_cns7054 <- fixed(1.633100); label("CNS 7054 peripheral volume V2ref at 70 kg (L)") # Table 1 V2ref = 5.12 L; $THETA(24) 'CNS7054 log(v2)' = 1.633100 FIXED
    lcl_cns7054 <- fixed(-2.710040); label("CNS 7054 clearance CLref at 70 kg (L/min)") # Table 1 CLref = 0.0665 L/min; $THETA(20) 'CNS7054 log(cl)' = -2.710040 FIXED
    lq_cns7054 <- fixed(-1.961730); label("CNS 7054 intercompartmental clearance Q2ref (L/min)") # Table 1 Q2ref = 0.141 L/min; $THETA(25) 'CNS7054 log(q2)' = -1.961730 FIXED
    cov_esrd_cl_cns7054 <- fixed(-218.2610); label("End-stage renal disease effect on CNS 7054 CL, K/100 (unitless)") # Table 1 KCL~renal = -218; $THETA(26) = -218.2610 FIXED
    cov_wt_cns7054 <- fixed(0.5184820); label("CNS 7054 weight size exponent Kscale (unitless)") # Table 1 Kscale = 0.518; $THETA(27) 'CNS7054 size power' = 0.5184820 FIXED
    cov_opioid_cl_cns7054 <- fixed(-32.75030); label("Concomitant opioid effect on CNS 7054 CL, K/100 (unitless)") # Table 1 KCL~opiates = -32.8; $THETA(28) = -32.75030 FIXED
    cov_hepimp_q_cns7054 <- fixed(188.2800); label("Child-Pugh score > 8 effect on CNS 7054 Q2, K/100 (unitless)") # Table 1 KQ2~Pugh = 188; $THETA(29) = 188.2800 FIXED
    cov_age_q_cns7054 <- fixed(15.74090); label("Age effect on CNS 7054 Q2, K/1000 per year (unitless)") # Table 1 KQ2~age = 15.7; $THETA(30) = 15.74090 FIXED

    # Inter-individual variability, Table 1 'IIV (omega2)' column (variances
    # in the log domain).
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

    # Residual error. Transform-both-sides (log) was used, so the $THETA
    # log(SD) values are SDs on the log scale and the observation model is
    # log-normal.
    expSd <- fixed(0.1205923); label("Remimazolam arterial residual SD on the log scale (unitless)") # $THETA(7) 'remimazolam arterial log(SD)' = -2.115340 FIXED; exp(-2.115340) = 0.1205923
    expSd_Cvenous <- fixed(0.3767456); label("Remimazolam venous residual SD on the log scale (unitless)") # $THETA(8) 'remimazolam venous log(SD)' = -0.9761850 FIXED; exp(-0.9761850) = 0.3767456
    expSd_cns7054 <- fixed(0.06515801); label("CNS 7054 arterial residual SD on the log scale (unitless)") # $THETA(22) 'CNS7054 arterial log(SD)' = -2.730940 FIXED; exp(-2.730940) = 0.06515801
    expSd_Cvenous_cns7054 <- fixed(0.1635527); label("CNS 7054 venous residual SD on the log scale (unitless)") # $THETA(23) 'CNS7054 venous log(SD)' = -1.810620 FIXED; exp(-1.810620) = 0.1635527
  })

  model({
    # Molecular-weight correction for 100% conversion of remimazolam
    # (439.3 g/mol) to CNS 7054 (425.3 g/mol); supplementary $PK MRAT.
    mrat <- 425.3 / 439.3
    mgL_to_ngmL <- 1000

    # Size factors (reference individual 70 kg, 35 years).
    vsiz <- WT / 70
    csiz <- vsiz^0.75
    vsiz_cns7054 <- vsiz^cov_wt_cns7054

    # Remimazolam disposition. Q2 and Q3 use compartmental allometry on the
    # individual V2 and V3, as in the supplementary $PK.
    vc <- vsiz * exp(lvc + etalvc)
    vp <- vsiz * exp(lvp + etalvp)
    vp2 <- vsiz * exp(lvp2 + etalvp2 + cov_age_vp2 / 1000 * (AGE - 35) +
      cov_sexf_vp2 / 100 * SEXF + cov_hepimp_vp2 / 100 * HEPIMP_MODSEV)
    # Venous-only sampling scales the SD of the CL random effect by 1.86
    # (supplementary $PK ETA(4)*ETCLV).
    etacl_scale <- 1 + (f_venonly_etalcl - 1) * SAMPLE_VENOUS_ONLY
    cl <- csiz * exp(lcl + etalcl * etacl_scale + cov_sexf_cl / 100 * SEXF +
      cov_opioid_cl / 100 * CONMED_OPIOID)
    q <- (vp / exp(lvp))^0.75 * exp(lq + etalq)
    q2 <- (vp2 / exp(lvp2))^0.75 * exp(lq2 + etalq2)

    # Arterio-venous mixing (shared by remimazolam and CNS 7054).
    fven_delay <- exp(lfven_delay)
    kdelay_ven <- exp(lkdelay_ven) * vsiz^(-0.25)

    # CNS 7054 disposition.
    vc_cns7054 <- exp(lvc_cns7054 + etalvc_cns7054) * vsiz_cns7054
    vp_cns7054 <- exp(lvp_cns7054 + etalvp_cns7054) * vsiz_cns7054
    cl_cns7054 <- exp(lcl_cns7054 + etalcl_cns7054 +
      cov_esrd_cl_cns7054 / 100 * RENALIMP_ESRD +
      cov_opioid_cl_cns7054 / 100 * CONMED_OPIOID) * vsiz_cns7054^0.75
    q_cns7054 <- exp(lq_cns7054 + etalq_cns7054 +
      cov_hepimp_q_cns7054 / 100 * HEPIMP_MODSEV + cov_age_q_cns7054 / 1000 * (AGE - 35)) *
      (vp_cns7054 / exp(lvp_cns7054))^0.75
    ktr <- exp(lktr + etalktr) * vsiz_cns7054^(-0.25)

    # Micro-constants.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2
    kel_cns7054 <- cl_cns7054 / vc_cns7054
    k12_cns7054 <- q_cns7054 / vc_cns7054
    k21_cns7054 <- q_cns7054 / vp_cns7054

    # Structural ODEs (supplementary $DES, A(1)-A(8)).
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

    # Venous predictions (supplementary $ERR VPRED / MVPRED).
    Cvenous <- fven_delay * venous + (1 - fven_delay) * Cc
    Cvenous_cns7054 <- fven_delay * venous_cns7054 + (1 - fven_delay) * Cc_cns7054

    Cc ~ lnorm(expSd)
    Cvenous ~ lnorm(expSd_Cvenous)
    Cc_cns7054 ~ lnorm(expSd_cns7054)
    Cvenous_cns7054 ~ lnorm(expSd_Cvenous_cns7054)
  })
}
