Horton_2012_lithium_pbpk <- function() {
  description <- paste(
    "PBPK (flow-limited, 8-compartment, MATLAB). Lithium disposition in a",
    "first-trimester pregnant woman and her fetus after oral controlled-release",
    "lithium carbonate dosing (Horton 2012). Eight well-mixed flow-limited",
    "compartments: maternal plasma, brain, thyroid, bone, gastrointestinal tract,",
    "kidney, uterus, and first-trimester fetus (connected exclusively through the",
    "uterus, with no fetal renal clearance). Oral lithium carbonate doses (mg)",
    "enter the GI tract as a constant zero-order infusion over 4 h (240 min;",
    "dose records use rate = -2 and cmt = 'gut') scaled by 8/300 mEq Li per mg",
    "Li2CO3; elimination is solely renal via maternal kidney clearance (20 mL/min).",
    "Outputs (Cc, Cbrain, Cfetus, Cuterus, Cbone, Cthyroid, Ckidney, Cgut) are",
    "in mEq/L (= mmol/L), reproducing all published figure and Table 2 numbers",
    "(the paper mislabels mEq/L as 'mEq/mL'). Deterministic typical-individual",
    "model: no between-subject variability and no residual-error model."
  )
  reference <- paste(
    "Horton S, Tuerk A, Cook D, Cook J, Dhurjati P.",
    "Maximum Recommended Dosage of Lithium for Pregnant Women Based on a PBPK",
    "Model for Lithium Absorption.",
    "Advances in Bioinformatics. 2012;2012:352729.",
    "doi:10.1155/2012/352729. PMID 22693500. PMCID PMC3369391.",
    "Equations 1-12 (Section 2.3); parameters in Table 1 and Section 2.1/2.3;",
    "simulated fetal exposures in Table 2 and Figures 2-5.",
    sep = " "
  )
  vignette <- "Horton_2012_lithium_pbpk"

  paper_specific_parameters <- c("conv_li")
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "mEq/L",
    amount = "mEq"
  )

  # Oral controlled-release lithium carbonate doses (mg) enter the GI tract
  # compartment over dur(gut) = 240 min (4 h) using rate = -2 on dose records.
  dosing <- c("gut")

  paper_specific_compartments <- c("thyroid", "uterus", "fetus")

  compartmentData <- list(
    plasma = list(analyte = "lithium", units = "mEq", specimen = "plasma", verified = TRUE),
    brain = list(analyte = "lithium", units = "mEq", specimen = "tissue", verified = TRUE),
    thyroid = list(analyte = "lithium", units = "mEq", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "lithium", units = "mEq", specimen = "tissue", verified = TRUE),
    uterus = list(analyte = "lithium", units = "mEq", specimen = "tissue", verified = TRUE),
    fetus = list(analyte = "lithium", units = "mEq", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "lithium", units = "mEq", specimen = "tissue", verified = TRUE),
    gut = list(analyte = "lithium", units = "mEq", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "adult pregnant woman (first trimester; typical reference physiology, no age covariate)",
    weight_range = "reference adult female physiology (bone mass 8 kg; plasma volume 5200 mL; Table 1)",
    sex_female_pct = 100,
    disease_state = "Bipolar disorder during first-trimester pregnancy (forward PBPK simulation, not fitted to individual clinical data)",
    dose_range = paste(
      "Oral controlled-release lithium carbonate (Li2CO3): single 900 mg dose",
      "(Figure 2); twice-daily pathological regimens 450/900 mg and 900/900 mg",
      "(Figure 3); eliminated regimens 700/700 mg and 1000/300 mg (Figure 4);",
      "reduced-risk regimens 300/300, 600/600, 300/300/500, 400/400/400, and",
      "300/300/300/300 mg/day (Table 2, Figure 5)."
    ),
    notes = paste(
      "Deterministic forward PBPK simulation in MATLAB adapted from Bischoff et",
      "al. (1971) by adding brain, uterus, and first-trimester fetus compartments.",
      "No clinical cohort was fitted (n_subjects = 0); all physiological volumes,",
      "blood flows, partition coefficients, and renal clearance come from",
      "literature references cited in Table 1 (Lexi-Comp Online [3], pregnancy",
      "physiology [7], bone physiology [14-15], and adult organ physiology [16]).",
      "Fetal partition coefficient R_F = 0.8 was chosen arbitrarily as a relative",
      "scaling constant (Section 2.1). No inter-individual variability or",
      "residual-error model is included."
    )
  )

  ini({
    # =====================================================================
    # Dosing conversion, absorption duration, and renal clearance (Table 1,
    # Section 2.3 Eq 11, Section 3.1). Every parameter is a literature-fixed
    # constant; nothing was estimated from data.
    # =====================================================================
    conv_li <- fixed(8 / 300); label("Lithium content conversion factor for lithium carbonate dose (mEq/mg)") # Table 1: 'Conversion factor for lithium content of drug dose' = 8/300 mEq (mmol) Li/mg dose [3]
    ld1 <- fixed(log(240)); label("Controlled-release zero-order absorption duration delta_t (min)") # Section 2.3 Eq 11: delta_t = 4 hours = 240 min; Section 3.1: 'drug release occurs over four hours'
    lcl_renal <- fixed(log(20)); label("Kidney lithium clearance rate kk (mL/min)") # Table 1: 'Kidney clearance rate (kk)' = 20 mL/min [3]; Section 3.1

    # =====================================================================
    # Physiological volumes of organ/tissue compartments (Table 1, mL)
    # =====================================================================
    lv_plasma <- fixed(log(5200)); label("Plasma compartment volume V_P (mL)") # Table 1: Plasma (V_P) = 5200 mL [16]
    lv_bone <- fixed(log(7273)); label("Bone compartment volume V_B; 8 kg bone at 1.1 g/mL (mL)") # Table 1: Bone (V_B) = 7273 mL (calculated from bone mass 8 kg [14] and bone density 1.1 g/mL [15])
    lv_kidney <- fixed(log(280)); label("Kidney compartment volume V_K (mL)") # Table 1: Kidney (V_K) = 280 mL [16]
    lv_uterus <- fixed(log(1000)); label("Uterus compartment volume V_U (mL)") # Table 1: Uterus (V_U) = 1000 mL [7]
    lv_gut <- fixed(log(1650)); label("Gastrointestinal tract compartment volume V_G (mL)") # Table 1: Gastrointestinal (GI) tract (V_G) = 1650 mL [16]
    lv_thyroid <- fixed(log(13)); label("Thyroid compartment volume V_T (mL)") # Table 1: Thyroid (V_T) = 13 mL [16]
    lv_brain <- fixed(log(1450)); label("Brain compartment volume V_Br (mL)") # Table 1: Brain (V_Br) = 1450 mL [16]
    lv_fetus <- fixed(log(150)); label("First-trimester fetus compartment volume V_F (mL)") # Table 1: Fetus, 1st Trimester (V_F) = 150 mL [7]

    # =====================================================================
    # Blood flow to organs (Table 1, mL/min)
    # =====================================================================
    lq_bone <- fixed(log(272)); label("Blood flow to bone Q_B (mL/min)") # Table 1: Bone (Q_B) = 272 mL/min (calculated from bone perfusion and bone mass [14])
    lq_kidney <- fixed(log(1240)); label("Blood flow to kidney Q_K (mL/min)") # Table 1: Kidney (Q_K) = 1240 mL/min [16]
    lq_uterus <- fixed(log(475)); label("Blood flow to uterus Q_U (mL/min)") # Table 1: Uterus (Q_U) = 475 mL/min [7]
    lq_gut <- fixed(log(1100)); label("Blood flow to gastrointestinal tract Q_G (mL/min)") # Table 1: GI Tract (Q_G) = 1100 mL/min [16]
    lq_thyroid <- fixed(log(60)); label("Blood flow to thyroid Q_T (mL/min)") # Table 1: Thyroid (Q_T) = 60 mL/min (modeled based on similar sized organs)
    lq_brain <- fixed(log(700)); label("Blood flow to brain Q_Br (mL/min)") # Table 1: Brain (Q_Br) = 700 mL/min [16]
    lq_fetus <- fixed(log(300)); label("Blood flow to first-trimester fetus Q_F (mL/min)") # Table 1: Fetus, 1st trimester (Q_F) = 300 mL/min [7]

    # =====================================================================
    # Tissue to plasma equilibrium distribution ratios (Table 1, unitless)
    # =====================================================================
    lkp_bone <- fixed(log(1.5)); label("Bone-to-plasma lithium partition coefficient R_B (unitless)") # Table 1: Bone (R_B) = 1.5 [3]
    lkp_kidney <- fixed(log(1)); label("Kidney-to-plasma lithium partition coefficient R_K (unitless)") # Table 1: Kidney (R_K) = 1 [3]
    lkp_uterus <- fixed(log(0.4)); label("Uterus-to-plasma lithium partition coefficient R_U (unitless)") # Table 1: Uterus (R_U) = 0.4 [3]
    lkp_gut <- fixed(log(1)); label("Gastrointestinal-tract-to-plasma lithium partition coefficient R_G (unitless)") # Table 1: GI Tract (R_G) = 1 [3]
    lkp_thyroid <- fixed(log(1.5)); label("Thyroid-to-plasma lithium partition coefficient R_T (unitless)") # Table 1: Thyroid (R_T) = 1.5 [3]
    lkp_brain <- fixed(log(1.5)); label("Brain-to-plasma lithium partition coefficient R_Br (unitless)") # Table 1: Brain (R_Br) = 1.5 [3]
    lkp_fetus <- fixed(log(0.8)); label("Fetus-to-plasma lithium partition coefficient R_F; assumed arbitrary scaling constant (unitless)") # Table 1: Fetus (R_F) = 0.8 (estimated; Section 2.1 rationale)
  })

  model({
    # ---------------------------------------------------------------------
    # 1. Back-transformed structural parameters
    # ---------------------------------------------------------------------
    d1 <- exp(ld1)
    cl_renal <- exp(lcl_renal)

    v_plasma <- exp(lv_plasma)
    v_bone <- exp(lv_bone)
    v_kidney <- exp(lv_kidney)
    v_uterus <- exp(lv_uterus)
    v_gut <- exp(lv_gut)
    v_thyroid <- exp(lv_thyroid)
    v_brain <- exp(lv_brain)
    v_fetus <- exp(lv_fetus)

    q_bone <- exp(lq_bone)
    q_kidney <- exp(lq_kidney)
    q_uterus <- exp(lq_uterus)
    q_gut <- exp(lq_gut)
    q_thyroid <- exp(lq_thyroid)
    q_brain <- exp(lq_brain)
    q_fetus <- exp(lq_fetus)

    kp_bone <- exp(lkp_bone)
    kp_kidney <- exp(lkp_kidney)
    kp_uterus <- exp(lkp_uterus)
    kp_gut <- exp(lkp_gut)
    kp_thyroid <- exp(lkp_thyroid)
    kp_brain <- exp(lkp_brain)
    kp_fetus <- exp(lkp_fetus)

    # ---------------------------------------------------------------------
    # 2. Internal tissue concentrations (mEq/mL; states are amounts in mEq
    #    and volumes are in mL) and venous-outflow concentrations (C_i / R_i)
    # ---------------------------------------------------------------------
    c_plasma <- plasma / v_plasma
    c_brain <- brain / v_brain
    c_thyroid <- thyroid / v_thyroid
    c_bone <- bone / v_bone
    c_uterus <- uterus / v_uterus
    c_fetus <- fetus / v_fetus
    c_kidney <- kidney / v_kidney
    c_gut <- gut / v_gut

    cv_brain <- c_brain / kp_brain
    cv_thyroid <- c_thyroid / kp_thyroid
    cv_bone <- c_bone / kp_bone
    cv_uterus <- c_uterus / kp_uterus
    cv_fetus <- c_fetus / kp_fetus
    cv_kidney <- c_kidney / kp_kidney
    cv_gut <- c_gut / kp_gut

    # ---------------------------------------------------------------------
    # 3. Coupled mass-balance ODEs (mEq/min), Equations 4-10 and 12
    #    Written in amount form (V_i * dC_i/dt) with constant organ volumes.
    # ---------------------------------------------------------------------
    # Eq 4: Brain
    d/dt(brain) <- q_brain * (c_plasma - cv_brain)
    # Eq 5: Thyroid
    d/dt(thyroid) <- q_thyroid * (c_plasma - cv_thyroid)
    # Eq 6: Bone
    d/dt(bone) <- q_bone * (c_plasma - cv_bone)
    # Eq 7: Uterus (connected to maternal plasma and to the fetus)
    d/dt(uterus) <- q_uterus * (c_plasma - cv_uterus) +
      q_fetus * (cv_fetus - cv_uterus)
    # Eq 8: Fetus (connected exclusively via uterus; no fetal renal clearance)
    d/dt(fetus) <- q_fetus * (cv_uterus - cv_fetus)
    # Eq 9: Kidneys (maternal renal lithium elimination kk * C_K / R_K)
    d/dt(kidney) <- q_kidney * (c_plasma - cv_kidney) - cl_renal * cv_kidney
    # Eq 10 & 11: GI tract (receives oral controlled-release input G(t) via
    # dose into 'gut' with f(gut) = conv_li and dur(gut) = d1)
    d/dt(gut) <- q_gut * (c_plasma - cv_gut)
    # Eq 12: Plasma (aorta / mixed arterial-venous central pool)
    d/dt(plasma) <- q_gut * cv_gut + q_kidney * cv_kidney + q_bone * cv_bone +
      q_uterus * cv_uterus + q_thyroid * cv_thyroid + q_brain * cv_brain -
      (q_gut + q_kidney + q_bone + q_uterus + q_thyroid + q_brain) * c_plasma

    # ---------------------------------------------------------------------
    # 4. Bioavailability conversion (mg Li2CO3 -> mEq Li) and zero-order
    #    controlled-release duration (Eq 11: delta_t = 4 h = 240 min)
    # ---------------------------------------------------------------------
    f(gut) <- conv_li
    dur(gut) <- d1

    # ---------------------------------------------------------------------
    # 5. Outputs in mEq/L (= mmol/L = 1000 * mEq/mL), matching Figures 2-5
    #    and Table 2 numerically (the paper mislabels mEq/L as 'mEq/mL').
    # ---------------------------------------------------------------------
    Cc <- 1000 * c_plasma
    Cbrain <- 1000 * c_brain
    Cthyroid <- 1000 * c_thyroid
    Cbone <- 1000 * c_bone
    Cuterus <- 1000 * c_uterus
    Cfetus <- 1000 * c_fetus
    Ckidney <- 1000 * c_kidney
    Cgut <- 1000 * c_gut
  })
}
