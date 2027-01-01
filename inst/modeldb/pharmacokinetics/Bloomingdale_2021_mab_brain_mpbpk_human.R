Bloomingdale_2021_mab_brain_mpbpk_human <- function() {
  description <- paste(
    "PBPK (minimal brain mPBPK, 16 ODEs). Human (70 kg reference adult).",
    "Minimal physiologically based pharmacokinetic model of monoclonal antibody",
    "disposition in plasma, lumped non-brain tissue, brain vascular, BBB and BCSFB",
    "endosomal FcRn-recycling spaces, brain ISF, brain CSF, and lymph, reduced from",
    "the Chang 2019 full brain PBPK model. Deterministic typical-value model:",
    "no between-subject variability or residual error. Dose into central in nmol",
    "(for a 150 kDa IgG in a 70 kg adult, dose_nmol = 70 * dose_mg_kg / 150 * 1000);",
    "predicted concentrations Cc (plasma), Cisf (brain ISF), Ccsf (CSF), and Cbrain",
    "(whole-brain homogenate) are in nmol/L (nM). Siblings in this library:",
    "Bloomingdale_2021_mab_brain_mpbpk_mouse, Bloomingdale_2021_mab_brain_mpbpk_rat,",
    "and Bloomingdale_2021_mab_brain_mpbpk_monkey.",
    sep = " "
  )
  reference <- paste(
    "Bloomingdale P, Bakshi S, Maass C, van Maanen E, Pichardo-Almarza C,",
    "Yadav DB, van der Graaf P, Mehrotra N. Minimal brain PBPK model to support",
    "the preclinical and clinical development of antibody therapeutics for CNS",
    "diseases. J Pharmacokinet Pharmacodyn. 2021;48(6):861-871.",
    "doi:10.1007/s10928-021-09776-7. PMID 34378151. PMCID PMC8604880.",
    "Transcribed from Fig. 2, Table 1, and the published MATLAB ESM code",
    "(MOESM1: mPBPKv2.m and parameters_human_mPBPKv2.m).",
    sep = " "
  )
  vignette <- "Bloomingdale_2021_mab_brain_mpbpk"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")
  dosing <- "central"

  paper_specific_parameters <- c(
    "f_bbb",
    "lkclup_b",
    "lkclup_t",
    "f_recycled_vascular_tissue",
    "f_recycled_vascular_brain"
  )

  compartmentData <- list(
    central = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    tissue_vasc = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    tissue_endosome_unbound = list(
      analyte = "mAb (FcRn-unbound)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    tissue_endosome_bound = list(analyte = "mAb-FcRn complex", units = "nmol", specimen = "endosome", verified = TRUE),
    tissue_isf = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    brain_vascular = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    bbb_endosome_unbound = list(analyte = "mAb (FcRn-unbound)", units = "nmol", specimen = "endosome", verified = TRUE),
    bbb_endosome_bound = list(analyte = "mAb-FcRn complex", units = "nmol", specimen = "endosome", verified = TRUE),
    brain_isf = list(analyte = "mAb", units = "nmol", specimen = "brain ISF", verified = TRUE),
    bcsfb_endosome_unbound = list(
      analyte = "mAb (FcRn-unbound)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    bcsfb_endosome_bound = list(analyte = "mAb-FcRn complex", units = "nmol", specimen = "endosome", verified = TRUE),
    csf = list(analyte = "mAb", units = "nmol", specimen = "CSF", verified = TRUE),
    lymph = list(analyte = "mAb", units = "nmol", specimen = "lymph", verified = TRUE),
    tissue_fcrn = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "endosome", verified = TRUE),
    bbb_fcrn = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "endosome", verified = TRUE),
    bcsfb_fcrn = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "endosome", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human (70 kg reference adult physiology)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    weight_range = "70 kg (single reference body weight in Methods Sensitivity analysis and ESM Run_Compare_mPBPKv2.m)",
    disease_state = "Not applicable (generic platform mAb brain mPBPK model reduced from Chang 2019 full PBPK)",
    dose_range = "1, 3, 10, 30, and 100 mg/kg single IV bolus over 1000 h (Fig. 3; 150 kDa IgG)",
    notes = paste(
      "Mechanistic deterministic platform model parameterized from Chang 2019 as tabulated in",
      "Bloomingdale 2021 Table 1 and implemented in MOESM1 parameters_human_mPBPKv2.m.",
      "Follows the published MATLAB ESM values where Table 1 prints rounded or discrepant values",
      "(notably BR_kCLUP = 0.03047 1/h vs Table 1 0.0195 1/h, and BR_BCSFB_RC = 0.9974 vs Table 1 0.9973);",
      "see vignette Errata for full reconciliation.",
      sep = " "
    )
  )

  ini({
    # Drug and FcRn kinetics (Table 1 Human column; MOESM1 parameters_human_mPBPKv2.m)
    lfcrn      <- fixed(log(4.982e-5)); label("Endosomal free-FcRn baseline concentration FcRn (mol/L)")         # MOESM1 p.FcRn_Conc = 0.4982e-4 (Table 1: 4.98e-5)
    lkdeg      <- fixed(log(26.6));     label("Endosomal degradation rate of FcRn-unbound mAb kdeg (1/h)")         # Table 1 & MOESM1 p.Kdeg_IgG = 26.6
    f_recycled_vascular_tissue  <- fixed(0.715);         label("Fraction of FcRn-bound mAb recycled to tissue vasculature FR (fraction)") # Table 1 & MOESM1 p.FR = 0.715
    f_recycled_vascular_brain   <- fixed(0.715);         label("Fraction of FcRn-bound mAb recycled to brain vasculature FRB (fraction)") # Table 1 & MOESM1 p.BR_FR = 0.715
    lkon_fcrn  <- fixed(log(5.59e8));   label("FcRn-mAb association rate constant konFcRn (1/(M*h))")              # Table 1 & MOESM1 p.FcRn_Kon = 5.59e8
    lkoff_fcrn <- fixed(log(23.85));    label("FcRn-mAb dissociation rate constant koffFcRn (1/h)")                # MOESM1 p.FcRn_Koff = 23.85 (Table 1: 23.9)

    # Endosomal pinocytosis uptake rates and BBB/BCSFB surface-area split
    lkclup_t   <- fixed(log(0.55));     label("Tissue endosomal uptake clearance rate constant kCLUPT (1/h)")      # Table 1 & MOESM1 p.kCLUP = 0.55
    lkclup_b   <- fixed(log(0.03047));  label("Brain endosomal uptake clearance rate constant kCLUPB (1/h)")       # MOESM1 p.BR_kCLUP = 0.03047 (Table 1 prints 0.0195; code outranks table)
    f_bbb      <- fixed(17 / (17 + 1.7)); label("Fraction of brain barrier surface area at BBB fBBB (fraction)")   # MOESM1 p.BR_BBB_PSA/(p.BR_CP_PSA+p.BR_BBB_PSA) = 0.9090909091 (Table 1: 0.909)

    # Vascular and lymphatic reflection coefficients
    reflection_vascular_bbb   <- fixed(1);            label("Blood-brain barrier vascular reflection coefficient sigmaBBB (unitless)")    # Table 1 & MOESM1 p.BR_BBB_RC = 1
    reflection_vascular_bcsfb <- fixed(0.9974);       label("Blood-CSF barrier vascular reflection coefficient sigmaBCSFB (unitless)")    # MOESM1 p.BR_BCSFB_RC = 0.9974 & Results p.865 (Table 1 prints 0.9973)
    reflection_vascular_tissue    <- fixed(0.9233374942); label("Volume-weighted tissue vascular reflection coefficient sigmaTv (unitless)")  # MOESM1 p.tissue_RC_vascular (Table 1: 0.9233)
    reflection_lymph_tissue    <- fixed(0.2);          label("Tissue lymphatic reflection coefficient sigmaTL (unitless)")                 # Table 1 & MOESM1 p.tissue_RC_lymph = 0.2
    reflection_glymphatic_brain_isf   <- fixed(0.2);          label("Brain ISF glymphatic reflection coefficient sigmaISF (unitless)")            # Table 1 & MOESM1 p.BR_ISF_RC = 0.2
    reflection_glymphatic_csf   <- fixed(0.2);          label("Brain CSF glymphatic reflection coefficient sigmaCSF (unitless)")            # Table 1 & MOESM1 p.BR_SAS_RC = 0.2

    # Physiological volumes (MOESM1 parameters_human_mPBPKv2.m; Table 1 Human column)
    v_plasma      <- fixed(3.1258535);   label("Plasma volume VP (L)")                                        # MOESM1 p.plasma_volume (Table 1: 3.13)
    v_tissue_v    <- fixed(1.681410584); label("Lumped tissue vascular volume VTv (L)")                       # MOESM1 p.tissue_volume_vascular (Table 1: 1.68)
    v_tissue_e    <- fixed(0.335243725); label("Lumped tissue endosomal volume VTe (L)")                      # MOESM1 p.tissue_volume_endosomal (Table 1: 0.335)
    v_tissue_i    <- fixed(11.09880841); label("Lumped tissue interstitial volume VTi (L)")                   # MOESM1 p.tissue_volume_interstitial (Table 1: 11.1)
    v_brain_vascular     <- fixed(0.03189736);  label("Brain vascular volume VBv (L)")                               # MOESM1 p.brain_volume_vascular (Table 1: 0.0319)
    v_brain_endosomal     <- fixed(0.0072494);   label("Total brain endosomal volume VBe (L)")                        # MOESM1 p.brain_volume_endosomal = VBE_BBB + VBE_BCSFB
    v_brain_interstitial     <- fixed(0.2609784);   label("Brain interstitial fluid volume VBi (L)")                     # MOESM1 p.brain_volume_interstitial (Table 1: 0.261)
    v_csf         <- fixed(0.1425);      label("Total brain CSF volume VCSF (L)")                             # MOESM1 p.CSF_volume_total (Table 1: 0.143)
    v_lymph       <- fixed(0.27427);     label("Lymph compartment volume VL (L)")                             # MOESM1 p.lymph_volume (Table 1: 0.274)
    v_brain_whole <- fixed(1.44988);     label("Whole-brain parenchymal volume for homogenate output VBtotal (L)") # MOESM1 p.brain_volume_whole
    v_lateral_ventricle      <- fixed(0.0225);      label("Lateral ventricle CSF volume for homogenate output VCSFLV (L)")    # MOESM1 p.CSF_volume_Lventricle
    v_csf_tfv     <- fixed(0.0225);      label("Third-fourth ventricle CSF volume for homogenate output VCSFTFV (L)") # MOESM1 p.CSF_volume_TFventricle

    # Physiological flows (MOESM1 parameters_human_mPBPKv2.m; Table 1 Human column)
    q_tissue     <- fixed(160.4592); label("Lumped tissue plasma flow QT (L/h)")         # MOESM1 p.tissue_flow_plasma (Table 1: 160.5)
    q_brain     <- fixed(21.4533);  label("Brain plasma flow QB (L/h)")                 # MOESM1 p.brain_flow_plasma (Table 1: 21.5)
    q_brain_extracellular <- fixed(0.0105);   label("Brain extracellular fluid flow QBECF (L/h)") # Table 1 & MOESM1 p.ECF_flow_total
    q_brain_csf <- fixed(0.024);    label("Brain CSF flow QBCSF (L/h)")                 # Table 1 & MOESM1 p.CSF_flow_total
  })

  model({
    # 1. Back-transform rate constants and convert molar units to nM (nmol/L)
    fcrn_nM   <- exp(lfcrn) * 1e9
    kdeg      <- exp(lkdeg)
    kon_fcrn  <- exp(lkon_fcrn) * 1e-9
    koff_fcrn <- exp(lkoff_fcrn)
    kclup_t   <- exp(lkclup_t)
    kclup_b   <- exp(lkclup_b)

    # 2. Derived physiological flows, endosomal volumes, and uptake clearances (Eqs. 4, 6-12)
    lt         <- 0.002 * q_tissue
    lb         <- q_brain_extracellular + q_brain_csf
    v_bbb_e    <- v_brain_endosomal * f_bbb
    v_bcsfb_e  <- v_brain_endosomal * (1 - f_bbb)
    clup_t     <- kclup_t * v_tissue_e
    clup_b     <- kclup_b * v_brain_endosomal
    clup_bbb   <- clup_b * f_bbb
    clup_bcsfb <- clup_b * (1 - f_bbb)

    # 3. Compartment concentrations (nmol/L = nM)
    c_plasma      <- central / v_plasma
    c_tissue_vasc <- tissue_vasc / v_tissue_v
    c_tissue_endosome_unbound   <- tissue_endosome_unbound / v_tissue_e
    c_tissue_endosome_bound   <- tissue_endosome_bound / v_tissue_e
    c_tissue_isf  <- tissue_isf / v_tissue_i
    c_brain_vasc  <- brain_vascular / v_brain_vascular
    c_bbb_endosome_unbound      <- bbb_endosome_unbound / v_bbb_e
    c_bbb_endosome_bound      <- bbb_endosome_bound / v_bbb_e
    c_brain_isf   <- brain_isf / v_brain_interstitial
    c_bcsfb_endosome_unbound    <- bcsfb_endosome_unbound / v_bcsfb_e
    c_bcsfb_endosome_bound    <- bcsfb_endosome_bound / v_bcsfb_e
    c_csf         <- csf / v_csf
    c_lymph       <- lymph / v_lymph
    c_tissue_fcrn <- tissue_fcrn / v_tissue_e
    c_bbb_fcrn    <- bbb_fcrn / v_bbb_e
    c_bcsfb_fcrn  <- bcsfb_fcrn / v_bcsfb_e

    # 4. Initial conditions: free endosomal FcRn pools (nmol)
    tissue_fcrn(0) <- fcrn_nM * v_tissue_e
    bbb_fcrn(0)    <- fcrn_nM * v_bbb_e
    bcsfb_fcrn(0)  <- fcrn_nM * v_bcsfb_e

    # 5. ODE system (Fig. 2 Eqs. 1-16; MOESM1 mPBPKv2.m, expressed in nmol)
    # 1. Plasma
    d/dt(central) <- (q_tissue - lt) * c_tissue_vasc +
      (q_brain - lb) * c_brain_vasc +
      (lt + lb) * c_lymph -
      q_tissue * c_plasma -
      q_brain * c_plasma

    # 2. Tissue vascular
    d/dt(tissue_vasc) <- q_tissue * c_plasma -
      (q_tissue - lt) * c_tissue_vasc -
      (1 - reflection_vascular_tissue) * lt * c_tissue_vasc -
      clup_t * c_tissue_vasc +
      clup_t * f_recycled_vascular_tissue * c_tissue_endosome_bound

    # 3. Tissue endosomal (unbound mAb)
    d/dt(tissue_endosome_unbound) <- clup_t * (c_tissue_vasc + c_tissue_isf) -
      (kon_fcrn * c_tissue_endosome_unbound * c_tissue_fcrn - koff_fcrn * c_tissue_endosome_bound) * v_tissue_e -
      kdeg * tissue_endosome_unbound

    # 4. Tissue endosomal (FcRn-bound mAb)
    d/dt(tissue_endosome_bound) <- (kon_fcrn * c_tissue_endosome_unbound * c_tissue_fcrn - koff_fcrn * c_tissue_endosome_bound) * v_tissue_e -
      clup_t * c_tissue_endosome_bound

    # 5. Tissue interstitial
    d/dt(tissue_isf) <- (1 - reflection_vascular_tissue) * lt * c_tissue_vasc -
      (1 - reflection_lymph_tissue) * lt * c_tissue_isf +
      clup_t * (1 - f_recycled_vascular_tissue) * c_tissue_endosome_bound -
      clup_t * c_tissue_isf

    # 6. Brain vascular
    d/dt(brain_vascular) <- q_brain * c_plasma -
      (q_brain - lb) * c_brain_vasc -
      (1 - reflection_vascular_bbb) * q_brain_extracellular * c_brain_vasc -
      (1 - reflection_vascular_bcsfb) * q_brain_csf * c_brain_vasc -
      clup_b * c_brain_vasc +
      clup_bbb * f_recycled_vascular_brain * c_bbb_endosome_bound +
      clup_bcsfb * f_recycled_vascular_brain * c_bcsfb_endosome_bound

    # 7. BBB endosomal (unbound mAb)
    d/dt(bbb_endosome_unbound) <- clup_bbb * (c_brain_vasc + c_brain_isf) -
      (kon_fcrn * c_bbb_endosome_unbound * c_bbb_fcrn - koff_fcrn * c_bbb_endosome_bound) * v_bbb_e -
      kdeg * bbb_endosome_unbound

    # 8. BBB endosomal (FcRn-bound mAb)
    d/dt(bbb_endosome_bound) <- (kon_fcrn * c_bbb_endosome_unbound * c_bbb_fcrn - koff_fcrn * c_bbb_endosome_bound) * v_bbb_e -
      clup_bbb * c_bbb_endosome_bound

    # 9. Brain interstitial fluid (ISF)
    d/dt(brain_isf) <- (1 - reflection_vascular_bbb) * q_brain_extracellular * c_brain_vasc -
      (1 - reflection_glymphatic_brain_isf) * q_brain_extracellular * c_brain_isf +
      clup_bbb * (1 - f_recycled_vascular_brain) * c_bbb_endosome_bound -
      clup_bbb * c_brain_isf -
      q_brain_extracellular * c_brain_isf +
      q_brain_extracellular * c_csf

    # 10. BCSFB endosomal (unbound mAb)
    d/dt(bcsfb_endosome_unbound) <- clup_bcsfb * (c_brain_vasc + c_csf) -
      (kon_fcrn * c_bcsfb_endosome_unbound * c_bcsfb_fcrn - koff_fcrn * c_bcsfb_endosome_bound) * v_bcsfb_e -
      kdeg * bcsfb_endosome_unbound

    # 11. BCSFB endosomal (FcRn-bound mAb)
    d/dt(bcsfb_endosome_bound) <- (kon_fcrn * c_bcsfb_endosome_unbound * c_bcsfb_fcrn - koff_fcrn * c_bcsfb_endosome_bound) * v_bcsfb_e -
      clup_bcsfb * c_bcsfb_endosome_bound

    # 12. Brain CSF
    d/dt(csf) <- (1 - reflection_vascular_bcsfb) * q_brain_csf * c_brain_vasc -
      clup_bcsfb * c_csf +
      clup_bcsfb * (1 - f_recycled_vascular_brain) * c_bcsfb_endosome_bound +
      q_brain_extracellular * c_brain_isf -
      (1 - reflection_glymphatic_csf) * q_brain_csf * c_csf -
      q_brain_extracellular * c_csf

    # 13. Lymph
    d/dt(lymph) <- (1 - reflection_lymph_tissue) * lt * c_tissue_isf +
      (1 - reflection_glymphatic_csf) * q_brain_csf * c_csf +
      (1 - reflection_glymphatic_brain_isf) * q_brain_extracellular * c_brain_isf -
      (lt + lb) * c_lymph

    # 14. Tissue endosomal unbound FcRn
    d/dt(tissue_fcrn) <- -(kon_fcrn * c_tissue_endosome_unbound * c_tissue_fcrn - koff_fcrn * c_tissue_endosome_bound) * v_tissue_e +
      clup_t * c_tissue_endosome_bound

    # 15. BBB endosomal unbound FcRn
    d/dt(bbb_fcrn) <- -(kon_fcrn * c_bbb_endosome_unbound * c_bbb_fcrn - koff_fcrn * c_bbb_endosome_bound) * v_bbb_e +
      clup_bbb * c_bbb_endosome_bound

    # 16. BCSFB endosomal unbound FcRn
    d/dt(bcsfb_fcrn) <- -(kon_fcrn * c_bcsfb_endosome_unbound * c_bcsfb_fcrn - koff_fcrn * c_bcsfb_endosome_bound) * v_bcsfb_e +
      clup_bcsfb * c_bcsfb_endosome_bound

    # 6. Observations (nmol/L = nM; MOESM1 mPBPKv2.m Conc struct)
    Cc     <- c_plasma
    Cisf   <- c_brain_isf
    Ccsf   <- c_csf
    Cbrain <- (bbb_endosome_unbound + bbb_endosome_bound + brain_isf + bcsfb_endosome_unbound + bcsfb_endosome_bound +
      c_csf * (v_lateral_ventricle + v_csf_tfv)) / (v_brain_whole + v_lateral_ventricle + v_csf_tfv)
  })
}
