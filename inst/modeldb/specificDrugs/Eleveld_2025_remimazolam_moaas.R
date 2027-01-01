Eleveld_2025_remimazolam_moaas <- function() {
  description <- paste(
    "Sequential population PK/PD proportional-odds model for the Modified",
    "Observer's Assessment of Alertness and Sedation (MOAA/S) score produced",
    "by intravenous remimazolam (Eleveld 2025; 12 670 observations, 449",
    "individuals). The remimazolam three-compartment and CNS 7054",
    "two-compartment arterial pharmacokinetics of",
    "modellib('Eleveld_2025_remimazolam') are carried forward unchanged and",
    "drive a massless effect compartment with its own equilibration rate",
    "constant ke0. The drug raises the cumulative MOAA/S logits by a common",
    "Emax term in effect-site concentration (proportional odds), in which",
    "arterial CNS 7054 acts as a competitive antagonist producing acute",
    "tolerance. Concomitant opioids shift probability from MOAA/S 1 to 0.",
    "The arterial-only PK layer is used here (the effect site is linked to",
    "arterial concentrations); the venous arterio-venous model of the PK file",
    "is not needed for the PD and is omitted.",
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
    concentration = "ng/mL (remimazolam and CNS 7054; the model outputs are MOAA/S category probabilities in 0-1)"
  )

  # Arterial PK states only; the effect compartment holds a concentration
  # (ng/mL), not an amount (supplementary $DES A(9) = MOAA/S effect site).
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
      notes = "Reference 35 years. On the PK layer, exp(K/1000 * (AGE - 35)) on remimazolam V3 and CNS 7054 Q2. On the PD, remimazolam effect-site Ce50 decreases with age (KCe50~age = -7.63).",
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
      notes = "Source coding OA1P2 (absent = 1, present = 2); CONMED_OPIOID = OA1P2 - 1. Lowers remimazolam and CNS 7054 CL (PK layer) and, in the MOAA/S model, shifts probability density from MOAA/S score 1 to score 0 (Kd01~opiates = 1.67) while leaving P(MOAA/S <= 1) essentially unchanged. The paper's dosing simulations assume opioids are present.",
      source_name = "OA1P2"
    ),
    HEPIMP_MODSEV = list(
      description = "Hepatic impairment indicator, 1 = Child-Pugh score > 8, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Classification scheme: Child-Pugh score > 8 (scores 9-15), NOT the usual Child-Pugh >= 7 cut-point. Missing hepatic function taken as normal. Source coding P1GT8 (normal = 1, score > 8 = 2); HEPIMP_MODSEV = P1GT8 - 1. PK-layer effects: raises remimazolam V3 and CNS 7054 Q2.",
      source_name = "P1GT8"
    ),
    RENALIMP_ESRD = list(
      description = "End-stage renal disease indicator, 1 = ESRD, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "ESRD definition not stated in the paper. Missing renal function taken as normal. Source coding H1ESRD2 (normal = 1, ESRD = 2); RENALIMP_ESRD = H1ESRD2 - 1. PK-layer effect: lowers CNS 7054 CL.",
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
    n_subjects = 449L,
    n_studies = 20L,
    age_range = "6-93 years",
    weight_range = "21-171 kg",
    sex_female_pct = 100 * 157 / 449,
    disease_state = "Subset of the PK cohort with both remimazolam and CNS 7054 samples and MOAA/S scores: healthy volunteers and patients during procedural sedation and general anaesthesia.",
    dose_range = "Intravenous boluses, infusions and target-controlled infusions across the pooled studies (Supplementary Table S1).",
    regions = "Europe, USA and Japan (PAION and UMCG data).",
    biomarkers = "Modified Observer's Assessment of Alertness and Sedation (MOAA/S), a six-level ordinal sedation scale scored 5 (responds readily to name in normal tone) down to 0 (no response to painful trapezius squeeze); Supplementary Table S2.",
    n_observations = "12 670 MOAA/S observations from 449 individuals (292 male, 157 female).",
    notes = "The MOAA/S model was fit sequentially (LAPLACE) on the individual remimazolam and CNS 7054 concentration estimates, so it requires both analytes in the same individual. Estimates from Table 1 'MOAA/S' and the supplementary $THETA / $ERR blocks. The sigmoid (Hill) coefficient was fixed to 1. Only MOAA/S Ce50 carries IIV (Table 1)."
  )

  ini({
    # ---------------------------------------------------------------------
    # Pharmacokinetic layer -- remimazolam (3-cmt) and CNS 7054 (2-cmt)
    # arterial disposition, identical to modellib('Eleveld_2025_remimazolam')
    # with the venous arterio-venous model dropped (the effect site is driven
    # by arterial concentrations). Reproduced so the PD model is
    # self-contained. All $THETA values are FIXED in the supplement.
    # ---------------------------------------------------------------------
    lvc <- fixed(1.460310); label("Remimazolam central volume V1ref at 70 kg (L)") # Table 1 V1ref = 4.31 L; $THETA(1) = 1.460310 FIXED
    lvp <- fixed(2.509550); label("Remimazolam peripheral volume V2ref at 70 kg (L)") # Table 1 V2ref = 12.3 L; $THETA(2) = 2.509550 FIXED
    lvp2 <- fixed(2.925370); label("Remimazolam peripheral volume V3ref at 70 kg (L)") # Table 1 V3ref = 18.6 L; $THETA(3) = 2.925370 FIXED
    lcl <- fixed(0.1131190); label("Remimazolam elimination clearance CLref at 70 kg (L/min)") # Table 1 CLref = 1.12 L/min; $THETA(4) = 0.1131190 FIXED
    lq <- fixed(0.3733570); label("Remimazolam intercompartmental clearance Q2ref (L/min)") # Table 1 Q2ref = 1.45 L/min; $THETA(5) = 0.3733570 FIXED
    lq2 <- fixed(-1.211240); label("Remimazolam intercompartmental clearance Q3ref (L/min)") # Table 1 Q3ref = 0.298 L/min; $THETA(6) = -1.211240 FIXED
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
    # MOAA/S proportional-odds PD -- Table 1 ('MOAA/S') and supplementary
    # $THETA / $ERR. Library-wide proportional-odds convention: logite0 is the
    # cumulative logit of the lowest grade (MOAA/S = 0) and logitstep<m> the
    # positive increment to threshold m. The sigmoid-Emax drug term (max
    # increment imax = DEFF) is added once to every cumulative logit. The
    # sigmoid Hill coefficient is fixed to 1.
    # ---------------------------------------------------------------------
    limax <- fixed(2.990080); label("Maximum drug-induced increment in each cumulative MOAA/S logit, DEFF (unitless)") # Table 1 DEFF = 19.9; $THETA(31) 'drug effect scale' = 2.990080 FIXED; exp = 19.89
    lke0 <- fixed(-1.209760); label("MOAA/S effect-site equilibration rate constant ke0 (1/min)") # Table 1 ke0 = 0.298 1/min; $THETA(32) = -1.209760 FIXED
    logite0 <- fixed(-16.59520); label("Cumulative logit of MOAA/S = 0 without opioids, b0 (unitless)") # Table 1 b0 = -16.6; $THETA(33) 'odds p0' = -16.59520 FIXED
    logitstep1 <- fixed(2.652840); label("Cumulative-logit increment from MOAA/S 0 to <=1 without opioids, d01 (unitless)") # Table 1 d01 = 2.65; exp($THETA(34) = 0.9756720) = 2.652840 FIXED
    logitstep2 <- fixed(0.9421804); label("Cumulative-logit increment from MOAA/S <=1 to <=2, d12 (unitless)") # Table 1 d12 = 0.942; exp($THETA(35) = -0.05955830) = 0.9421804 FIXED
    logitstep3 <- fixed(1.469881); label("Cumulative-logit increment from MOAA/S <=2 to <=3, d23 (unitless)") # Table 1 d23 = 1.47; exp($THETA(36) = 0.3851300) = 1.469881 FIXED
    logitstep4 <- fixed(2.539749); label("Cumulative-logit increment from MOAA/S <=3 to <=4, d34 (unitless)") # Table 1 d34 = 2.54; exp($THETA(37) = 0.9320940) = 2.539749 FIXED
    lec50 <- fixed(-1.703500); label("Remimazolam effect-site Ce50 for MOAA/S at age 35 (ug/mL)") # Table 1 Ce50ref = 0.182 ug/mL; $THETA(38) = -1.703500 FIXED
    lec50_cns7054 <- fixed(2.478340); label("CNS 7054 competitive-interaction concentration Ca50 for MOAA/S (ug/mL)") # Table 1 Ca50 = 11.9 ug/mL; $THETA(39) 'me50=11.921' = 2.478340 FIXED; supplementary ME50M
    cov_age_ec50 <- fixed(-7.626000); label("Age effect on MOAA/S Ce50, K/1000 per year (unitless)") # Table 1 KCe50~age = -7.63; $THETA(40) = -7.626000 FIXED
    cov_opioid_logitstep1 <- fixed(1.668420); label("Opioid shift of the MOAA/S 0->1 logit increment, Kd01~opiates (unitless)") # Table 1 Kd01~opiates = 1.67; $THETA(48) = 1.668420 FIXED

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
    # Only MOAA/S Ce50 carries PD IIV (Table 1).
    etalec50 ~ 0.195 # Table 1 MOAA/S Ce50ref omega2 = 0.195 (CV 46.3%)

    # Placeholder residual. MOAA/S was fit by an exact ordered-categorical
    # likelihood (LAPLACE), so no residual error is estimated; rxode2 requires
    # an observation model, so the cumulative probability P(MOAA/S <= 1) -- the
    # paper's loss-of-consciousness target -- is exposed with a small additive
    # placeholder, following the Zhou_2018_remimazolam_moaas.R precedent. This
    # value is NOT from the source.
    addSd_prob_moaas_le1 <- 0.05; label("Additive residual error on P(MOAA/S <= 1), placeholder not from the source (unitless)")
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

    # PD parameters.
    imax <- exp(limax)
    ke0 <- exp(lke0)
    ec50 <- exp(lec50 + etalec50 + cov_age_ec50 / 1000 * (AGE - 35))
    ec50_cns7054 <- exp(lec50_cns7054)

    # Structural ODEs (arterial PK + MOAA/S effect site; supplementary $DES
    # A(1)-A(3), A(5)-A(7), A(9)).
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

    # Sigmoid-Emax drug increment to the cumulative logits, max = DEFF.
    drug <- imax * (ce / ec50) / (1 + ce / ec50 + cmet / ec50_cns7054)

    # Opioids shift mass from MOAA/S 1 to 0: the 0->1 increment shrinks by
    # exp(-Kd01~opiates) and the lowest cumulative logit rises by the same
    # amount, so the cumulative logit for MOAA/S <= 1 is unchanged
    # (supplementary $ERR DEOP / DEB0).
    d01 <- logitstep1 * exp(-cov_opioid_logitstep1 * CONMED_OPIOID)
    logite0_eff <- logite0 + logitstep1 - d01
    logit_moaas_le0 <- logite0_eff + drug
    logit_moaas_le1 <- logit_moaas_le0 + d01
    logit_moaas_le2 <- logit_moaas_le1 + logitstep2
    logit_moaas_le3 <- logit_moaas_le2 + logitstep3
    logit_moaas_le4 <- logit_moaas_le3 + logitstep4
    prob_moaas_le0 <- expit(logit_moaas_le0)
    prob_moaas_le1 <- expit(logit_moaas_le1)
    prob_moaas_le2 <- expit(logit_moaas_le2)
    prob_moaas_le3 <- expit(logit_moaas_le3)
    prob_moaas_le4 <- expit(logit_moaas_le4)
    prob_moaas0 <- prob_moaas_le0
    prob_moaas1 <- prob_moaas_le1 - prob_moaas_le0
    prob_moaas2 <- prob_moaas_le2 - prob_moaas_le1
    prob_moaas3 <- prob_moaas_le3 - prob_moaas_le2
    prob_moaas4 <- prob_moaas_le4 - prob_moaas_le3
    prob_moaas5 <- 1 - prob_moaas_le4
    # Probability-weighted MOAA/S score (supplementary $ERR MPRED).
    moaas_expected <- prob_moaas1 + 2 * prob_moaas2 + 3 * prob_moaas3 +
      4 * prob_moaas4 + 5 * prob_moaas5

    prob_moaas_le1 ~ add(addSd_prob_moaas_le1)
  })
}
