Dhillon_2020_erythropoietin_sheep <- function() {
  description <- paste(
    "Preclinical (fetal sheep). Two-compartment IV population PK model with",
    "parallel first-order and Michaelis-Menten (mixed-order) elimination for",
    "high-dose human recombinant erythropoietin (rEPO) in preterm and",
    "near-term fetal sheep (Dhillon 2020), coupled to a joint linear fetal",
    "body-weight growth sub-model, theory-based allometric weight scaling",
    "(reference 70 kg), linear gestational-age maturation on first-order and",
    "mixed-order elimination centered at 120 gestation days, and 18",
    "multiplicative intervention factors for global asphyxia, cerebral",
    "ischemia alone, and cerebral ischemia with therapeutic hypothermia."
  )
  reference <- paste(
    "Dhillon SK, Wassink G, Lear CA, Davidson JO, Holford NHG, Gunn AJ,",
    "Bennet L. The Effect of Size, Maturation, Global Asphyxia, Cerebral",
    "Ischemia, and Therapeutic Hypothermia on the Pharmacokinetics of",
    "High-Dose Recombinant Erythropoietin in Fetal Sheep.",
    "Int J Mol Sci. 2020;21(9):3042.",
    "doi:10.3390/ijms21093042. PMID:32344930. PMCID:PMC7247678."
  )
  vignette <- "Dhillon_2020_erythropoietin_sheep"
  units <- list(time = "h", dosing = "IU", concentration = "IU/L")

  compartmentData <- list(
    central = list(
      analyte = "erythropoietin",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "erythropoietin",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    )
  )

  paper_specific_parameters <- c("lwt0_preterm", "lwt0_nearterm", "lwt_slope")
  paper_specific_etas <- c("etalwt0", "etalwt_slope")

  covariateData <- list(
    EGA = list(
      description = "Estimated gestational / postconceptional age of the fetal sheep (time-varying)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying. The source paper expresses gestational/postconceptional",
        "age in fetal days since conception (GEST_DAY = TIME_PCA / 24 in the",
        "supplement NM-TRAN code; full term ~147 days in sheep, preterm cohort",
        "starting at 104 +/- 1 days [0.70 gestation], near-term cohort starting",
        "at 129 +/- 1 days [0.87 gestation], centered at 120 days). Canonical EGA",
        "is expressed in maternal weeks and EGA = 0 is the register's",
        "non-pregnant anchor rather than conception; supply EGA = GEST_DAY / 7",
        "(e.g., 104 / 7 = 14.857 weeks at preterm start, 129 / 7 = 18.429 weeks",
        "at near-term start) and model() converts inline via gest_day <- EGA * 7",
        "so the printed day-scale slopes (0.0194 and 0.0396 /day) and 120-day",
        "centering stay visible."
      ),
      source_name = "TIME_PCA"
    ),
    STUDY_PRETERM = list(
      description = "Preterm vs near-term fetal sheep cohort indicator (1 = preterm at ~104 d GA, 0 = near-term at ~129 d GA)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (near-term fetal sheep cohort, ~129 days gestation)",
      notes = paste(
        "Subject-level, time-fixed. Selects the initial in-utero body weight",
        "intercept in the joint fetal growth sub-model: WT0 = 1.50 kg when",
        "STUDY_PRETERM = 1 (preterm) and 3.82 kg when STUDY_PRETERM = 0",
        "(near-term) per Table 1 and Supplement NM-TRAN $PK (ISPRE)."
      ),
      source_name = "ISPRE"
    ),
    HIE_GLOBAL = list(
      description = "Global fetal asphyxia intervention indicator (1 = 25 min complete umbilical cord occlusion, 0 = sham/none)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no global asphyxia)",
      notes = paste(
        "Subject-level, time-fixed. Applied in the preterm cohort (27 of 28",
        "rEPO-treated preterm fetuses underwent 25 min umbilical cord occlusion;",
        "1 pilot preterm fetus underwent sham asphyxia). Multiplies Vc, Vp, Q,",
        "CL, Vmax, and Km by the Table 2 ASP factors."
      ),
      source_name = "ASPH"
    ),
    HIE_CEREBRAL = list(
      description = "Global cerebral ischemia intervention indicator (1 = 30 min bilateral carotid artery occlusion, 0 = sham/none)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no cerebral ischemia)",
      notes = paste(
        "Subject-level, time-fixed. Applied in the near-term cohort (16 of 21",
        "rEPO-treated near-term fetuses underwent 30 min bilateral carotid",
        "occlusion; 5 underwent sham ischemia). Combined with",
        "THERAPEUTIC_HYPOTHERMIA per Supplement NM-TRAN $PK: ischemia alone",
        "(HIE_CEREBRAL = 1, THERAPEUTIC_HYPOTHERMIA = 0) applies the ISC",
        "factors; ischemia plus hypothermia (HIE_CEREBRAL = 1,",
        "THERAPEUTIC_HYPOTHERMIA = 1) applies the COOL factors."
      ),
      source_name = "ISCH"
    ),
    THERAPEUTIC_HYPOTHERMIA = list(
      description = "Therapeutic hypothermia indicator (1 = 69 h selective head cooling to 31-33 degC starting 3 h post-ischemia, 0 = normothermia)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normothermia / no therapeutic hypothermia)",
      notes = paste(
        "Subject-level, time-fixed. Applied in 8 of 21 rEPO-treated near-term",
        "fetuses (always paired with HIE_CEREBRAL = 1 in this study). Per",
        "Supplement NM-TRAN $PK, when HIE_CEREBRAL = 1 and",
        "THERAPEUTIC_HYPOTHERMIA = 1 the COOL factors replace the ISC factors."
      ),
      source_name = "COOL"
    )
  )

  population <- list(
    species = "sheep (Romney-Suffolk cross fetal sheep, in utero)",
    n_subjects = 61L,
    n_studies = 1L,
    n_observations = 446L,
    ga_range = "Preterm: 104 +/- 1 days gestation (0.70 gestation); Near-term: 129 +/- 1 days gestation (0.87 gestation); full term ~147 days",
    weight_range = "Estimated initial in-utero weight 1.50 kg (preterm) and 3.82 kg (near-term); post-mortem mean group weights 1.5-2.5 kg (preterm) and 4.4-4.9 kg (near-term) (Table 1 and Table S3)",
    disease_state = paste(
      "Experimental perinatal hypoxic-ischemic brain injury models in",
      "instrumented fetal sheep: preterm global asphyxia (25 min umbilical",
      "cord occlusion, n = 35 asphyxia + 1 sham) and near-term cerebral",
      "ischemia (30 min bilateral carotid artery occlusion, n = 20 ischemia +",
      "5 sham; 8 with concurrent 69 h head cooling to 31-33 degC). 49 fetuses",
      "received rEPO (28 preterm, 21 near-term) and 12 received vehicle."
    ),
    dose_range = paste(
      "IV rEPO loading infusion + maintenance infusion or repeated boluses:",
      "preterm pilot 3000 IU load + 500 IU/h from 6-168 h (n = 4);",
      "preterm 5000 IU (1 min) + 833.3 IU/h from 0.5-72 h (n = 8);",
      "preterm 2000 IU (2 min) + 520 IU/h from 6-72 h (n = 8);",
      "preterm 5000 IU bolus (2 min) q48h x 3 doses from 6 h (n = 8);",
      "near-term 20000 IU (5 min) + 3333.2 IU/h for 69 h from 3 h (n = 21)."
    ),
    regions = "University of Auckland, New Zealand (Animal Ethics R1359 and R1942).",
    notes = paste(
      "446 plasma rEPO concentrations above LLOQ (2.5 IU/L; Quantikine DEP00",
      "human EPO ELISA; 65 baseline BLQ samples excluded) jointly analyzed",
      "with post-mortem fetal body weights (DVID = 2) in NONMEM 7.4.4",
      "(ADVAN13, FOCE-I) with Wings for NONMEM and 200-replicate",
      "non-parametric bootstrap (Tables 1-2, Supplement Tables S1-S8 and",
      "NM-TRAN control stream). Reference group (no asphyxia, ischemia, or",
      "hypothermia) consists of 5 near-term sham-ischemia plus 1 preterm",
      "sham-asphyxia sheep."
    )
  )

  ini({
    # Structural PK parameters at 70 kg reference weight, 120 gestation days,
    # and no intervention (Table 1 'Original' and Supplement NM-TRAN $THETA(1..6)).
    lcl <- log(0.471)
    label("First-order clearance at 70 kg and 120 gestation days (L/h)") # Table 1 CL = 0.471 L/h/70 kg (RSE 15.6%); NM-TRAN THETA(1) = 0.471

    lvmax <- log(4830)
    label("Maximum mixed-order elimination rate at 70 kg and 120 gestation days (IU/h)") # Table 1 Vmax = 4830 IU/h/70 kg (RSE 49.6%); NM-TRAN THETA(2) = 4830

    lkm <- log(441)
    label("Michaelis-Menten constant for mixed-order elimination (IU/L)") # Table 1 Km = 441 IU/L (RSE 103.5%); NM-TRAN THETA(3) = 441

    lvc <- log(7.67)
    label("Central volume of distribution at 70 kg (L)") # Table 1 V1 = 7.67 L/70 kg (RSE 11.3%); NM-TRAN THETA(4) = 7.67

    lq <- log(0.379)
    label("Intercompartmental clearance at 70 kg (L/h)") # Table 1 Q = 0.379 L/h/70 kg (RSE 24.7%); NM-TRAN THETA(5) = 0.379

    lvp <- log(13.4)
    label("Peripheral volume of distribution at 70 kg (L)") # Table 1 V2 = 13.4 L/70 kg (RSE 18.8%); NM-TRAN THETA(6) = 13.4

    # Theory-based allometric body-weight exponents (Supplement NM-TRAN $PK,
    # Methods 4.4, Discussion 3.1: 0.75 on CL/Q/Vmax, 1 on Vc/Vp, ref 70 kg).
    cov_wt_cl_q <- fixed(0.75)
    label("Allometric body-weight exponent on CL and Q (unitless)") # NM-TRAN $PK: (WTKG/70)**0.75 on GRP_CL and GRP_Q

    cov_wt_vmax <- fixed(0.75)
    label("Allometric body-weight exponent on Vmax (unitless)") # NM-TRAN $PK: (WTKG/70)**0.75 on GRP_VMAX

    cov_wt_vc_vp <- fixed(1)
    label("Allometric body-weight exponent on Vc and Vp (unitless)") # NM-TRAN $PK: (WTKG/70) on GRP_V and GRP_V2

    # Linear gestational-age maturation slopes centered at 120 gestation days
    # (Table 1 and NM-TRAN THETA(31..32): FMATFO = 1 + SLOPE_FO*(GEST_DAY-120),
    # FMATMO = 1 + SLOPE_MO*(GEST_DAY-120)).
    cov_ega_cl <- 0.0194
    label("Linear gestational-age maturation slope on first-order elimination (1/day)") # Table 1 SLOPE FO = 0.0194 /day (RSE 81.9%); NM-TRAN THETA(31) = 0.0194

    cov_ega_vmax <- 0.0396
    label("Linear gestational-age maturation slope on mixed-order elimination (1/day)") # Table 1 SLOPE MO = 0.0396 /day (RSE 34.9%); NM-TRAN THETA(32) = 0.0396

    # Multiplicative intervention factors for global asphyxia (HIE_GLOBAL = 1;
    # Table 2 'Original' and NM-TRAN THETA(9..14)).
    cov_hie_global_vc <- 1.03
    label("Multiplicative factor of global asphyxia on Vc (unitless)") # Table 2 FV1 ASP = 1.030 (RSE 12.0%); NM-TRAN THETA(9) = 1.03

    cov_hie_global_vp <- 0.419
    label("Multiplicative factor of global asphyxia on Vp (unitless)") # Table 2 FV2 ASP = 0.419 (RSE 36.6%); NM-TRAN THETA(10) = 0.419

    cov_hie_global_q <- 0.570
    label("Multiplicative factor of global asphyxia on Q (unitless)") # Table 2 FQ ASP = 0.570 (RSE 41.7%); NM-TRAN THETA(11) = 0.57

    cov_hie_global_cl <- 1.39
    label("Multiplicative factor of global asphyxia on CL (unitless)") # Table 2 FCL ASP = 1.390 (RSE 35.4%); NM-TRAN THETA(12) = 1.39

    cov_hie_global_vmax <- 2.04
    label("Multiplicative factor of global asphyxia on Vmax (unitless)") # Table 2 FVM ASP = 2.040 (RSE 45.4%); NM-TRAN THETA(13) = 2.04

    cov_hie_global_km <- 2.89
    label("Multiplicative factor of global asphyxia on Km (unitless)") # Table 2 FKM ASP = 2.890 (RSE 110.3%); NM-TRAN THETA(14) = 2.89

    # Multiplicative intervention factors for cerebral ischemia alone
    # (HIE_CEREBRAL = 1 & THERAPEUTIC_HYPOTHERMIA = 0; Table 2 and NM-TRAN THETA(15..20)).
    cov_hie_cerebral_vc <- 0.872
    label("Multiplicative factor of cerebral ischemia alone on Vc (unitless)") # Table 2 FV1 ISC = 0.872 (RSE 13.5%); NM-TRAN THETA(15) = 0.872

    cov_hie_cerebral_vp <- 1.20
    label("Multiplicative factor of cerebral ischemia alone on Vp (unitless)") # Table 2 FV2 ISC = 1.200 (RSE 17.9%); NM-TRAN THETA(16) = 1.2

    cov_hie_cerebral_q <- 1.79
    label("Multiplicative factor of cerebral ischemia alone on Q (unitless)") # Table 2 FQ ISC = 1.790 (RSE 23.8%); NM-TRAN THETA(17) = 1.79

    cov_hie_cerebral_cl <- 1.51
    label("Multiplicative factor of cerebral ischemia alone on CL (unitless)") # Table 2 FCL ISC = 1.510 (RSE 14.7%); NM-TRAN THETA(18) = 1.51

    cov_hie_cerebral_vmax <- 0.505
    label("Multiplicative factor of cerebral ischemia alone on Vmax (unitless)") # Table 2 FVM ISC = 0.505 (RSE 43.9%); NM-TRAN THETA(19) = 0.505

    cov_hie_cerebral_km <- 0.850
    label("Multiplicative factor of cerebral ischemia alone on Km (unitless)") # Table 2 FKM ISC = 0.850 (RSE 68.8%); NM-TRAN THETA(20) = 0.85

    # Multiplicative intervention factors for cerebral ischemia + therapeutic
    # hypothermia (HIE_CEREBRAL = 1 & THERAPEUTIC_HYPOTHERMIA = 1; Table 2 and
    # NM-TRAN THETA(21..26)).
    cov_therapeutic_hypothermia_vc <- 1.32
    label("Multiplicative factor of cerebral ischemia plus hypothermia on Vc (unitless)") # Table 2 FV1 COOL = 1.320 (RSE 25.3%); NM-TRAN THETA(21) = 1.32

    cov_therapeutic_hypothermia_vp <- 1.17
    label("Multiplicative factor of cerebral ischemia plus hypothermia on Vp (unitless)") # Table 2 FV2 COOL = 1.170 (RSE 20.5%); NM-TRAN THETA(22) = 1.17

    cov_therapeutic_hypothermia_q <- 1.33
    label("Multiplicative factor of cerebral ischemia plus hypothermia on Q (unitless)") # Table 2 FQ COOL = 1.330 (RSE 25.6%); NM-TRAN THETA(23) = 1.33

    cov_therapeutic_hypothermia_cl <- 1.20
    label("Multiplicative factor of cerebral ischemia plus hypothermia on CL (unitless)") # Table 2 FCL COOL = 1.200 (RSE 15.8%); NM-TRAN THETA(24) = 1.2

    cov_therapeutic_hypothermia_vmax <- 0.775
    label("Multiplicative factor of cerebral ischemia plus hypothermia on Vmax (unitless)") # Table 2 FVM COOL = 0.775 (RSE 38.6%); NM-TRAN THETA(25) = 0.775

    cov_therapeutic_hypothermia_km <- 0.884
    label("Multiplicative factor of cerebral ischemia plus hypothermia on Km (unitless)") # Table 2 FKM COOL = 0.884 (RSE 64.0%); NM-TRAN THETA(26) = 0.884

    # Joint linear fetal body-weight growth sub-model (Table 1 and NM-TRAN
    # THETA(33..35): WTKG = WT0 + (WT_SLOPE/24) * TIME).
    lwt0_preterm <- log(1.50)
    label("Initial fetal body weight in preterm sheep at GA 104 days (kg)") # Table 1 WT0 preterm = 1.50 kg (RSE 8.0%); NM-TRAN THETA(33) = 1.5

    lwt0_nearterm <- log(3.82)
    label("Initial fetal body weight in near-term sheep at GA 129 days (kg)") # Table 1 WT0 near-term = 3.82 kg (RSE 5.9%); NM-TRAN THETA(34) = 3.82

    lwt_slope <- log(0.0716)
    label("Linear fetal body weight growth rate (kg/day)") # NM-TRAN THETA(35) = 0.0716 kg/day; Discussion 3.1 = 0.0716 kg/day; Table 1 rounded 0.072 kg/d (RSE 40.0%)

    # Inter-individual variability (Supplement NM-TRAN $OMEGA and Table 1).
    # Table 1 reports PPV = sqrt(omega^2). In NM-TRAN $OMEGA BLOCK(3), the
    # 3-sig-fig printed covariances (0.00973, 0.0249, 0.488) with variances
    # (0.00054, 0.27, 1.16) have a tiny negative eigenvalue (-3.07e-6) from
    # rounding; using Table 1 correlations (R12 = 0.804, R13 = 0.992,
    # R23 = 0.872) with the NM-TRAN variances gives covariances 0.009708,
    # 0.024828, 0.488009 (within 0.3% of NM-TRAN) and a strictly positive
    # definite block (smallest eigenvalue +2.13e-7). PPV_Q and PPV_V2 were
    # 0 FIX in NM-TRAN and are omitted.
    etalcl + etalvmax + etalkm ~ c(
      0.00054,
      0.009708, 0.27,
      0.024828, 0.488009, 1.16
    ) # NM-TRAN $OMEGA BLOCK(3) variances 0.00054, 0.27, 1.16; covariances from Table 1 R12=0.804, R13=0.992, R23=0.872
    etalvc ~ 0.0447 # NM-TRAN $OMEGA PPV_V = 0.0447; Table 1 PPV V1 = 0.211
    etalwt0 ~ 0.00216 # NM-TRAN $OMEGA PPV_WT0 = 0.00216; Table 1 PPV WT0 = 0.046
    etalwt_slope ~ 0.528 # NM-TRAN $OMEGA PPV_WT_SLOPE = 0.528; Table 1 PPV WTslope = 0.727

    # Residual unexplained variability (Table 1 and NM-TRAN THETA(7, 8, 36);
    # NM-TRAN $ERROR uses SD = SQRT((CONC*THETA(7))^2 + THETA(8)^2), matching
    # nlmixr2 combined2 add() + prop()).
    propSd <- 0.211
    label("Proportional residual error on plasma rEPO concentration (fraction)") # Table 1 RUV PROP rEPO = 0.211 (RSE 11.0%); NM-TRAN THETA(7) = 0.211

    addSd <- 5.08
    label("Additive residual error on plasma rEPO concentration (IU/L)") # Table 1 RUV ADD rEPO = 5.08 IU/L (RSE 28.0%); NM-TRAN THETA(8) = 5.08

    addSd_weight <- 0.367
    label("Additive residual error on post-mortem fetal body weight (kg)") # Table 1 RUV ADD WT = 0.367 kg (RSE 19.6%); NM-TRAN THETA(36) = 0.367
  })

  model({
    # 1. Joint linear fetal body-weight growth sub-model (Supplement NM-TRAN $PK)
    wt0_pop <- exp(lwt0_nearterm) * (1 - STUDY_PRETERM) + exp(lwt0_preterm) * STUDY_PRETERM
    wt0 <- wt0_pop * exp(etalwt0)
    wt_slope <- (exp(lwt_slope) / 24) * exp(etalwt_slope) # kg/day -> kg/h
    wt_pred <- wt0 + wt_slope * time

    # 2. Linear gestational-age maturation factors (centered at 120 gestation days)
    # Canonical EGA is in weeks; convert inline to fetal gestation days.
    gest_day <- EGA * 7
    fmat_fo <- 1 + cov_ega_cl * (gest_day - 120)
    fmat_mo <- 1 + cov_ega_vmax * (gest_day - 120)

    # 3. Mutually exclusive intervention multipliers (Supplement NM-TRAN $PK)
    isch_only <- HIE_CEREBRAL * (1 - THERAPEUTIC_HYPOTHERMIA)
    isch_cool <- HIE_CEREBRAL * THERAPEUTIC_HYPOTHERMIA

    fvc <- (cov_hie_global_vc^HIE_GLOBAL) * (cov_hie_cerebral_vc^isch_only) * (cov_therapeutic_hypothermia_vc^isch_cool)
    fvp <- (cov_hie_global_vp^HIE_GLOBAL) * (cov_hie_cerebral_vp^isch_only) * (cov_therapeutic_hypothermia_vp^isch_cool)
    fq <- (cov_hie_global_q^HIE_GLOBAL) * (cov_hie_cerebral_q^isch_only) * (cov_therapeutic_hypothermia_q^isch_cool)
    fcl <- (cov_hie_global_cl^HIE_GLOBAL) * (cov_hie_cerebral_cl^isch_only) * (cov_therapeutic_hypothermia_cl^isch_cool)
    fvmax <- (cov_hie_global_vmax^HIE_GLOBAL) * (cov_hie_cerebral_vmax^isch_only) * (cov_therapeutic_hypothermia_vmax^isch_cool)
    fkm <- (cov_hie_global_km^HIE_GLOBAL) * (cov_hie_cerebral_km^isch_only) * (cov_therapeutic_hypothermia_km^isch_cool)

    # 4. Individual PK parameters with theory-based allometry (reference 70 kg)
    vc <- exp(lvc + etalvc) * fvc * (wt_pred / 70)^cov_wt_vc_vp
    vp <- exp(lvp) * fvp * (wt_pred / 70)^cov_wt_vc_vp
    cl <- exp(lcl + etalcl) * fcl * (wt_pred / 70)^cov_wt_cl_q
    q <- exp(lq) * fq * (wt_pred / 70)^cov_wt_cl_q
    vmax <- exp(lvmax + etalvmax) * fvmax * (wt_pred / 70)^cov_wt_vmax
    km <- exp(lkm + etalkm) * fkm

    # 5. ODE system -- faithfully reproduces Supplement NM-TRAN $DES (page 15).
    # Note: the authors' published NM-TRAN control stream omits the -q * Cc
    # outflow term from DADT(1) (writing DADT(1) = Q*C2 - (FMATFO*CL +
    # FMATMO*DCLMO)*C1 while DADT(2) = Q*(C1 - C2)), unlike Figure 2 of the
    # main text. Numerical checks confirm that Tables 1-2, Table S1, Figure 1,
    # and Figure 4 VPC were generated with this exact NM-TRAN equation (adding
    # -q * Cc underpredicts near-term concentrations by ~3-fold during infusion
    # and 14-90-fold post-infusion). See vignette Errata for full details.
    Cc <- central / vc
    c_periph <- peripheral1 / vp
    cl_mo <- vmax / (km + Cc)

    d/dt(central) <- q * c_periph - (fmat_fo * cl + fmat_mo * cl_mo) * Cc
    d/dt(peripheral1) <- q * (Cc - c_periph)

    # 6. Observations and residual error (DVID = 1 plasma rEPO; DVID = 2 fetal weight)
    Cc ~ add(addSd) + prop(propSd)
    weight <- wt_pred
    weight ~ add(addSd_weight)
  })
}
