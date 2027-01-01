Yoneyama_2022_AMG420_qsp <- function() {
  description <- paste(
    "QSP. Human physiologically-based two-pore minimal PBPK and mechanistic",
    "bispecific T-cell engager (TCE) target-engagement platform model for",
    "AMG420 (pacanalotamab, BiTE format, 54 kDa, BCMA x CD3) in multiple",
    "myeloma patients. Shares the exact five-organ two-pore mPBPK, T-cell and",
    "myeloma-cell extravasation, and bispecific binding network of",
    "modellib('Yoneyama_2022_PF06863135_qsp') without the subcutaneous depot",
    "(45 ODE states; AMG420 is administered by 28-day continuous IV infusion),",
    "parameterized with 54 kDa two-pore coefficients, AMG420 binding affinities",
    "and clinical plasma clearance calibrated to Topp et al. (2020) PK data",
    "(Yoneyama 2022 PLoS Comput Biol)."
  )
  reference <- paste(
    "Yoneyama T, Kim MS, Piatkov K, Wang H, Zhu AZX.",
    "Leveraging a physiologically-based quantitative translational modeling",
    "platform for designing B cell maturation antigen-targeting bispecific",
    "T cell engagers for treatment of multiple myeloma.",
    "PLoS Comput Biol. 2022;18(7):e1009715.",
    "doi:10.1371/journal.pcbi.1009715."
  )
  vignette <- "Yoneyama_2022_bcma_tce_platform"

  # Time is days. Free TCE states (central, bonemarrow, spleen, other, lymph)
  # hold amounts per kg body weight (nmol/kg). All receptor, dimer, trimer and
  # shed-target states hold concentrations (nM). For AMG420 (MW = 54,000 Da),
  # 1 mg/kg = 1e6 / 54000 = 18.5185 nmol/kg; 0.04 mg/kg/week (400 ug/day in a
  # 70 kg patient) over 28 days = 0.16 mg/kg total = 2.9630 nmol/kg over 28 d.
  paper_specific_parameters <- c(
    "ae_drug",
    "al_a0l_drug",
    "as_a0s_drug",
    "rl_pore",
    "rs_pore",
    "xj_iso",
    "starling_dp",
    "xpl_sbcma",
    "xps_sbcma",
    "pel_sbcma",
    "pes_sbcma",
    "lymph_flow_bone_marrow",
    "lymph_flow_spleen",
    "l_other"
  )

  units <- list(time = "day", dosing = "nmol/kg", concentration = "nM")
  dosing <- "central"

  paper_specific_compartments <- c(
    "target_bcma_central",
    "drug_bcma_central",
    "trimer_central",
    "complex_cd3_sbcma",
    "target_cd3_bonemarrow",
    "target_bcma_bonemarrow",
    "complex_cd3_sbcma_bonemarrow",
    "target_cd3_spleen",
    "drug_cd3_spleen",
    "target_bcma_spleen",
    "drug_bcma_spleen",
    "trimer_spleen",
    "target_spleen",
    "complex_spleen",
    "complex_cd3_sbcma_spleen",
    "target_cd3_other",
    "drug_cd3_other",
    "target_bcma_other",
    "drug_bcma_other",
    "trimer_other",
    "target_other",
    "complex_other",
    "complex_cd3_sbcma_other",
    "target_cd3_lymph",
    "drug_cd3_lymph",
    "target_bcma_lymph",
    "drug_bcma_lymph",
    "trimer_lymph",
    "target_lymph",
    "complex_lymph",
    "complex_cd3_sbcma_lymph"
  )

  compartmentData <- list(
    central = list(analyte = "AMG420, free (SBML BL.A1)", units = "nmol/kg", specimen = "plasma", verified = TRUE),
    target_cd3_central = list(analyte = "CD3, free (SBML BL.E1)", units = "nM", specimen = "plasma", verified = TRUE),
    drug_cd3_central = list(
      analyte = "AMG420-CD3 dimer (SBML BL.EA1)",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    target_bcma_central = list(
      analyte = "membrane BCMA, free (SBML BL.T1)",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    drug_bcma_central = list(
      analyte = "AMG420-BCMA dimer (SBML BL.TA1)",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    trimer_central = list(
      analyte = "BCMA-AMG420-CD3 trimer (SBML BL.TAE1)",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    target = list(analyte = "shed BCMA, free (SBML BL.F1)", units = "nM", specimen = "plasma", verified = TRUE),
    complex = list(
      analyte = "AMG420-shed BCMA dimer (SBML BL.FA1)",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    complex_cd3_sbcma = list(
      analyte = "shed BCMA-AMG420-CD3 inactive trimer (SBML BL.FAE1)",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    bonemarrow = list(analyte = "AMG420, free (SBML BM.A1)", units = "nmol/kg", specimen = "tumor", verified = TRUE),
    target_cd3_bonemarrow = list(analyte = "CD3, free (SBML BM.E1)", units = "nM", specimen = "tumor", verified = TRUE),
    drug_cd3_bonemarrow = list(
      analyte = "AMG420-CD3 dimer (SBML BM.EA1)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_bcma_bonemarrow = list(
      analyte = "membrane BCMA, free (SBML BM.T1)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    drug_bcma_bonemarrow = list(
      analyte = "AMG420-BCMA dimer (SBML BM.TA1)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    trimer = list(
      analyte = "BCMA-AMG420-CD3 immune synapse trimer (SBML BM.TAE1)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_bonemarrow = list(
      analyte = "shed BCMA, free (SBML BM.F1)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    complex_bonemarrow = list(
      analyte = "AMG420-shed BCMA dimer (SBML BM.FA1)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    complex_cd3_sbcma_bonemarrow = list(
      analyte = "shed BCMA-AMG420-CD3 inactive trimer (SBML BM.FAE1)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    spleen = list(analyte = "AMG420, free (SBML SP.A1)", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    target_cd3_spleen = list(analyte = "CD3, free (SBML SP.E1)", units = "nM", specimen = "tissue", verified = TRUE),
    drug_cd3_spleen = list(
      analyte = "AMG420-CD3 dimer (SBML SP.EA1)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    target_bcma_spleen = list(
      analyte = "membrane BCMA, free (SBML SP.T1)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    drug_bcma_spleen = list(
      analyte = "AMG420-BCMA dimer (SBML SP.TA1)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    trimer_spleen = list(
      analyte = "BCMA-AMG420-CD3 trimer (SBML SP.TAE1)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    target_spleen = list(analyte = "shed BCMA, free (SBML SP.F1)", units = "nM", specimen = "tissue", verified = TRUE),
    complex_spleen = list(
      analyte = "AMG420-shed BCMA dimer (SBML SP.FA1)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    complex_cd3_sbcma_spleen = list(
      analyte = "shed BCMA-AMG420-CD3 inactive trimer (SBML SP.FAE1)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    other = list(analyte = "AMG420, free (SBML Tis.A1)", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    target_cd3_other = list(analyte = "CD3, free (SBML Tis.E1)", units = "nM", specimen = "tissue", verified = TRUE),
    drug_cd3_other = list(
      analyte = "AMG420-CD3 dimer (SBML Tis.EA1)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    target_bcma_other = list(
      analyte = "membrane BCMA, free (SBML Tis.T1)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    drug_bcma_other = list(
      analyte = "AMG420-BCMA dimer (SBML Tis.TA1)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    trimer_other = list(
      analyte = "BCMA-AMG420-CD3 trimer (SBML Tis.TAE1)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    target_other = list(analyte = "shed BCMA, free (SBML Tis.F1)", units = "nM", specimen = "tissue", verified = TRUE),
    complex_other = list(
      analyte = "AMG420-shed BCMA dimer (SBML Tis.FA1)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    complex_cd3_sbcma_other = list(
      analyte = "shed BCMA-AMG420-CD3 inactive trimer (SBML Tis.FAE1)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    lymph = list(analyte = "AMG420, free (SBML LN.A1)", units = "nmol/kg", specimen = "lymph", verified = TRUE),
    target_cd3_lymph = list(analyte = "CD3, free (SBML LN.E1)", units = "nM", specimen = "lymph", verified = TRUE),
    drug_cd3_lymph = list(
      analyte = "AMG420-CD3 dimer (SBML LN.EA1)",
      units = "nM",
      specimen = "lymph",
      verified = TRUE
    ),
    target_bcma_lymph = list(
      analyte = "membrane BCMA, free (SBML LN.T1)",
      units = "nM",
      specimen = "lymph",
      verified = TRUE
    ),
    drug_bcma_lymph = list(
      analyte = "AMG420-BCMA dimer (SBML LN.TA1)",
      units = "nM",
      specimen = "lymph",
      verified = TRUE
    ),
    trimer_lymph = list(
      analyte = "BCMA-AMG420-CD3 trimer (SBML LN.TAE1)",
      units = "nM",
      specimen = "lymph",
      verified = TRUE
    ),
    target_lymph = list(analyte = "shed BCMA, free (SBML LN.F1)", units = "nM", specimen = "lymph", verified = TRUE),
    complex_lymph = list(
      analyte = "AMG420-shed BCMA dimer (SBML LN.FA1)",
      units = "nM",
      specimen = "lymph",
      verified = TRUE
    ),
    complex_cd3_sbcma_lymph = list(
      analyte = "shed BCMA-AMG420-CD3 inactive trimer (SBML LN.FAE1)",
      units = "nM",
      specimen = "lymph",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "relapsed/refractory multiple myeloma (20% myeloma cells in bone marrow; baseline plasma sBCMA = 100 nM)",
    dose_range = "400 ug/day (0.04 mg/kg/week) 28-day continuous IV infusion for PK calibration (S1 Text Fig G); 0.001-1000 mg/kg/week simulated (Fig 7)",
    notes = paste(
      "Systemic CL estimated against clinical plasma PK from Topp et al. (2020)",
      "at 400 ug/day continuous IV infusion for 28 days (Table 2, S1 Text Fig G).",
      "Binding affinity to shed BCMA (5.36 nM) carried from the in vitro",
      "cytotoxicity fit (Table 1)."
    )
  )

  ini({
    # Systemic PK (Table 2: estimated against Topp et al. 2020 clinical PK, S1 Text Fig G)
    lcl <- log(0.540); label("Systemic plasma clearance of AMG420 (L/day/kg)") # Table 2: CL = 0.540 (11.5% RSE)

    # Bispecific binding kinetics (Table 2)
    kon_cd3   <- fixed(86);   label("Association rate constant to CD3 (1/(nM*day))") # Table 2: kon = 86
    kd_cd3    <- fixed(20);   label("Equilibrium dissociation constant to CD3 (nM)") # Table 2 (ref 32): kd,CD3 = 20
    kon_bcma  <- fixed(86);   label("Association rate constant to membrane BCMA (1/(nM*day))") # Table 2: kon = 86
    kd_bcma   <- fixed(0.1);  label("Equilibrium dissociation constant to membrane BCMA (nM)") # Table 2 (ref 32): kd,target = 0.1
    kon_sbcma <- fixed(86);   label("Association rate constant to shed BCMA (1/(nM*day))") # Table 2: kon = 86
    kd_sbcma  <- fixed(5.36); label("Equilibrium dissociation constant to shed BCMA, from in vitro fit (nM)") # Table 1 & Table 2: kd,shed target = 5.36 (14.1% RSE in vitro)

    # Two-pore parameters for 54 kDa BiTE (Table 2, S1 Text Eqs S15-S18)
    ae_drug     <- fixed(3.24);    label("Stokes-Einstein radius of 54 kDa AMG420 (nm)") # Table 2: ae = 3.24
    reflection_vascular_large_pore_drug  <- fixed(0.0865);  label("Large-pore vascular reflection coefficient for 54 kDa AMG420 (unitless)") # Table 2: sigvL = 0.0865
    reflection_vascular_small_pore_drug  <- fixed(0.902);   label("Small-pore vascular reflection coefficient for 54 kDa AMG420 (unitless)") # Table 2: sigvS = 0.902
    al_a0l_drug <- fixed(0.524);   label("Fractional accessible large-pore area for 54 kDa AMG420 (unitless)") # Table 2: AL/A0L = 0.524
    as_a0s_drug <- fixed(0.00267); label("Fractional accessible small-pore area for 54 kDa AMG420 (unitless)") # Table 2: AS/A0S = 0.00267
    rl_pore     <- fixed(22.85);   label("Endothelial large-pore radius (nm)") # Table 2 (ref 24): rL = 22.85
    rs_pore     <- fixed(4.44);    label("Endothelial small-pore radius (nm)") # Table 2 (ref 24): rS = 4.44
    f_hydraulic_conductance_large_pore     <- fixed(0.042);   label("Fractional hydraulic conductance of large pores (unitless)") # Table 2 (ref 24): alphaL = 0.042
    f_hydraulic_conductance_small_pore     <- fixed(0.958);   label("Fractional hydraulic conductance of small pores (unitless)") # Table 2 (ref 24): alphaS = 0.958
    xj_iso      <- fixed(0.38);    label("Isogravimetric lymph flow coefficient (unitless)") # Table 2 (ref 24): xj = 0.38
    starling_dp <- fixed(1);       label("Starling net transvascular pressure difference (mmHg)") # Table 2 (ref 24): DeltaP - sigma_a*DeltaPi = 1

    # Two-pore biodistribution constants for 5 kDa shed BCMA (Table 2, S1 Code SBML)
    xpl_sbcma   <- fixed(0.681);   label("Large-pore diffusion-to-lymph coefficient XpL for 5 kDa shed BCMA (unitless)") # SBML XpL_F1 = 0.681
    xps_sbcma   <- fixed(104);     label("Small-pore diffusion-to-lymph coefficient XpS for 5 kDa shed BCMA (unitless)") # SBML XpS_F1 = 104
    pel_sbcma   <- fixed(0.61);    label("Large-pore Peclet number PeL for 5 kDa shed BCMA (unitless)") # SBML PeL_F1 = 0.61
    pes_sbcma   <- fixed(0.00386); label("Small-pore Peclet number PeS for 5 kDa shed BCMA (unitless)") # SBML PeS_F1 = 0.00386
    reflection_vascular_large_pore_sbcma <- fixed(0.0157);  label("Large-pore vascular reflection coefficient for 5 kDa shed BCMA (unitless)") # Table 2, SBML sigvL_F1 = 0.0157
    reflection_vascular_small_pore_sbcma <- fixed(0.305);   label("Small-pore vascular reflection coefficient for 5 kDa shed BCMA (unitless)") # Table 2, SBML sigvS_F1 = 0.305

    # Human physiological volumes (Table 3, S1 Code SBML)
    lvc     <- fixed(log(0.044)); label("Central plasma volume per kg body weight (L/kg)") # Table 3, SBML V_BL = 0.044
    v_bone_marrow    <- fixed(0.0266);     label("Bone marrow interstitial volume (L/kg)") # Table 3, SBML V_BM = 0.0266
    v_spleen    <- fixed(0.00062);    label("Spleen interstitial volume (L/kg)") # Table 3, SBML V_SP = 0.00062
    v_other <- fixed(0.133);      label("Other tissue interstitial volume (L/kg)") # Table 3, SBML V_Tis = 0.133
    v_lymph_node    <- fixed(0.00386);    label("Lymph node volume (L/kg)") # Table 3, SBML V_LN = 0.00386
    v_totbl <- fixed(0.0801);     label("Total whole-blood volume for imaging readout (L/kg)") # SBML V_totBL = 0.0801
    v_totbm <- fixed(0.0423);     label("Total bone marrow volume (L/kg)") # Table 3, SBML V_totBM = 0.0423
    v_totsp <- fixed(0.0031);     label("Total spleen volume (L/kg)") # Table 3, SBML V_totSP = 0.0031
    v_bmv   <- fixed(0.0032);     label("Bone marrow vascular plasma volume (L/kg)") # Table 3, SBML V_BMv = 0.0032
    v_spv   <- fixed(0.0004);     label("Spleen vascular plasma volume (L/kg)") # Table 3, SBML V_SPv = 0.0004

    # Human plasma, lymphatic and cell transmigration flows (Table 3, S1 Code SBML)
    q_bone_marrow      <- fixed(0.88);    label("Bone marrow plasma flow rate (L/day/kg)") # Table 3, SBML Q_BM = 0.88
    q_spleen      <- fixed(2.14);    label("Spleen plasma flow rate (L/day/kg)") # Table 3, SBML Q_SP = 2.14
    q_other   <- fixed(58.47);   label("Other tissue plasma flow rate (L/day/kg)") # SBML Q_Tis = 58.47 (Table 3 rounded 58.5)
    lymph_flow_bone_marrow      <- fixed(0.0155);  label("Bone marrow lymphatic flow rate (L/day/kg)") # Table 3, SBML L_BM = 0.0155
    lymph_flow_spleen      <- fixed(0.00018); label("Spleen lymphatic flow rate (L/day/kg)") # Table 3, SBML L_SP = 0.00018
    l_other   <- fixed(0.24);    label("Other tissue lymphatic flow rate (L/day/kg)") # Table 3, SBML L_Tis = 0.240
    cl_transmigration_bone_marrow      <- fixed(11.4);    label("Bone marrow T/tumor cell transmigration rate (L/day/kg)") # Table 3, SBML J_BM = 11.4
    cl_transmigration_spleen      <- fixed(1.88);    label("Spleen T/tumor cell transmigration rate (L/day/kg)") # Table 3, SBML J_SP = 1.88
    j_other   <- fixed(89.2);    label("Other tissue T/tumor cell transmigration rate (L/day/kg)") # Table 3, SBML J_Tis = 89.2
    reflection_lymph_bone_marrow  <- fixed(0.2);     label("Bone marrow lymphatic reflection coefficient (unitless)") # Table 3, SBML sigis_BM = 0.2
    reflection_lymph_spleen  <- fixed(0.2);     label("Spleen lymphatic reflection coefficient (unitless)") # Table 3, SBML sigis_SP = 0.2
    reflection_lymph_other <- fixed(0.2);     label("Other tissue lymphatic reflection coefficient (unitless)") # Table 3, SBML sigis_Tis = 0.2

    # Baseline target, CD3 and shed BCMA levels and turnover (Table 3, S1 Text Table C, SBML)
    bl_cd3_bl    <- fixed(0.393);     label("Baseline free CD3 concentration in plasma (nM)") # Table 3, SBML BLe_BL = 0.393
    bl_cd3_bm    <- fixed(3.66);      label("Baseline free CD3 concentration in bone marrow (nM)") # Table 3, SBML BLe_BM = 3.66
    bl_cd3_sp    <- fixed(98.26);     label("Baseline free CD3 concentration in spleen (nM)") # Table 3, SBML BLe_SP = 98.26
    bl_cd3_other <- fixed(2.21);      label("Baseline free CD3 concentration in other tissue (nM)") # Table 3, SBML BLe_Tis = 2.21
    bl_cd3_ln    <- fixed(64.5);      label("Baseline free CD3 concentration in lymph node (nM)") # Table 3, SBML BLe_LN = 64.5
    kdeg_tcell   <- fixed(0.03);      label("First-order T-cell degradation rate constant in spleen and other tissue (1/day)") # Table 3, SBML kdege = 0.03

    bl_bcma_bl    <- fixed(4.87e-5);  label("Baseline membrane BCMA concentration in plasma (nM)") # Table 3, SBML BLt_BL = 4.87e-5
    bl_bcma_bm    <- fixed(0.830);    label("Baseline membrane BCMA concentration in bone marrow (nM)") # Table 3 & Table C = 0.830 (SBML carries 0.823)
    bl_bcma_sp    <- fixed(0.0349);   label("Baseline membrane BCMA concentration in spleen (nM)") # Table 3, SBML BLt_SP = 0.0349
    bl_bcma_other <- fixed(0.000382); label("Baseline membrane BCMA concentration in other tissue (nM)") # Table 3, SBML BLt_Tis = 0.000382
    bl_bcma_ln    <- fixed(0.0147);   label("Baseline membrane BCMA concentration in lymph node (nM)") # Table 3, SBML BLt_LN = 0.0147
    bcma_per_cell <- fixed(12590);    label("BCMA receptor expression per multiple myeloma cell (receptors/cell)") # Table 3, SBML target_exp = 12590

    bl_sbcma_bl   <- fixed(100);      label("Baseline shed BCMA concentration in plasma (nM)") # Table 3, SBML BLf_BL = 100
    kdeg_sbcma    <- fixed(31.8);     label("First-order elimination rate constant of shed BCMA from plasma (1/day)") # SBML kdegf = 31.8 (reproduces Table C BM 345 nM and LN 91.9 nM)

    # Proportional residual error from AMG420 clinical PK fit (Table 2, S1 Text Fig G)
    propSd <- 0.458; label("Proportional residual error on AMG420 plasma concentration (fraction)") # Table 2: Proportional error = 0.458
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)

    # Derived dissociation rates and lymphatic / turnover balance
    koff_cd3   <- kon_cd3   * kd_cd3
    koff_bcma  <- kon_bcma  * kd_bcma
    koff_sbcma <- kon_sbcma * kd_sbcma
    l_ln       <- lymph_flow_bone_marrow + l_other + lymph_flow_spleen
    ksyn_cd3   <- kdeg_tcell * (bl_cd3_other + bl_cd3_sp * v_spleen / v_other)
    ksyn_sbcma <- kdeg_sbcma * bl_sbcma_bl * vc / v_bone_marrow

    # Two-pore coefficients for 54 kDa AMG420 via S1 Text Eqs S15-S18
    # Physical constant RT/(6*pi*N) * (8 / (DeltaP [Pa])) converted to nm^3
    # at body temperature T = 310.15 K (R = 8.3144626 J/mol/K, N = 6.02214076e23,
    # 1 mmHg = 133.322368 Pa).
    c_tp       <- (8.3144626 * 310.15 / (6 * 3.141592653589793 * 6.02214076e23)) *
                  (8 / (starling_dp * 133.322368)) * 1e27
    xpl_drug   <- c_tp * (1 / ae_drug) * al_a0l_drug * (f_hydraulic_conductance_large_pore / (rl_pore * rl_pore))
    xps_drug   <- c_tp * (1 / ae_drug) * as_a0s_drug * (f_hydraulic_conductance_small_pore / (rs_pore * rs_pore))
    pel_drug   <- (f_hydraulic_conductance_large_pore + xj_iso) * (1 - reflection_vascular_large_pore_drug) / xpl_drug
    pes_drug   <- (f_hydraulic_conductance_small_pore - xj_iso) * (1 - reflection_vascular_small_pore_drug) / xps_drug
    psgen_drug <- (xpl_drug * pel_drug) / (exp(pel_drug) - 1) +
                  (xps_drug * pes_drug) / (exp(pes_drug) - 1)
    jgen_drug  <- 1 - (f_hydraulic_conductance_large_pore + xj_iso) * reflection_vascular_large_pore_drug - (f_hydraulic_conductance_small_pore - xj_iso) * reflection_vascular_small_pore_drug

    # Two-pore generalized factors for 5 kDa shed BCMA (S1 Code SBML)
    psgen_sbcma <- (xpl_sbcma * pel_sbcma) / (exp(pel_sbcma) - 1) +
                   (xps_sbcma * pes_sbcma) / (exp(pes_sbcma) - 1)
    jgen_sbcma  <- 1 - 0.422 * reflection_vascular_large_pore_sbcma - 0.578 * reflection_vascular_small_pore_sbcma

    # Effective T-cell and tumor-cell transmigration flows Q''
    qpp_bm    <- (q_bone_marrow    * cl_transmigration_bone_marrow)    / (q_bone_marrow    + cl_transmigration_bone_marrow)
    qpp_sp    <- (q_spleen    * cl_transmigration_spleen)    / (q_spleen    + cl_transmigration_spleen)
    qpp_other <- (q_other * j_other) / (q_other + j_other)

    # Steady-state tissue retention factors
    kp_cd3_bm    <- ((lymph_flow_bone_marrow    * bl_cd3_bm)    / qpp_bm)    / bl_cd3_bl
    kp_cd3_sp    <- ((lymph_flow_spleen    * bl_cd3_sp)    / qpp_sp)    / bl_cd3_bl
    kp_cd3_other <- ((l_other * bl_cd3_other) / qpp_other) / bl_cd3_bl
    kp_cd3_ln    <- ((l_ln    * bl_cd3_ln)    / (qpp_bm + qpp_other + qpp_sp)) / bl_cd3_bl

    kp_bcma_bm    <- ((lymph_flow_bone_marrow    * bl_bcma_bm)    / qpp_bm)    / bl_bcma_bl
    kp_bcma_sp    <- ((lymph_flow_spleen    * bl_bcma_sp)    / qpp_sp)    / bl_bcma_bl
    kp_bcma_other <- ((l_other * bl_bcma_other) / qpp_other) / bl_bcma_bl
    kp_bcma_ln    <- ((l_ln    * bl_bcma_ln)    / (qpp_bm + qpp_other + qpp_sp)) / bl_bcma_bl

    # Integrated two-pore transport clearances Q' and (Q-L)' (Eqs 1-2)
    qp_d_bm    <- (q_bone_marrow    * lymph_flow_bone_marrow    * (psgen_drug + jgen_drug)) / ((q_bone_marrow    - lymph_flow_bone_marrow)    + lymph_flow_bone_marrow    * (psgen_drug + jgen_drug))
    qml_d_bm   <- ((q_bone_marrow   - lymph_flow_bone_marrow)   * lymph_flow_bone_marrow    * psgen_drug)     / ((q_bone_marrow    - lymph_flow_bone_marrow)    + lymph_flow_bone_marrow    * (psgen_drug + jgen_drug))
    qp_d_sp    <- (q_spleen    * lymph_flow_spleen    * (psgen_drug + jgen_drug)) / ((q_spleen    - lymph_flow_spleen)    + lymph_flow_spleen    * (psgen_drug + jgen_drug))
    qml_d_sp   <- ((q_spleen   - lymph_flow_spleen)   * lymph_flow_spleen    * psgen_drug)     / ((q_spleen    - lymph_flow_spleen)    + lymph_flow_spleen    * (psgen_drug + jgen_drug))
    qp_d_other <- (q_other * l_other * (psgen_drug + jgen_drug)) / ((q_other - l_other) + l_other * (psgen_drug + jgen_drug))
    qml_d_oth  <- ((q_other - l_other) * l_other * psgen_drug)   / ((q_other - l_other) + l_other * (psgen_drug + jgen_drug))

    qp_f_bm    <- (q_bone_marrow    * lymph_flow_bone_marrow    * (psgen_sbcma + jgen_sbcma)) / ((q_bone_marrow    - lymph_flow_bone_marrow)    + lymph_flow_bone_marrow    * (psgen_sbcma + jgen_sbcma))
    qml_f_bm   <- ((q_bone_marrow   - lymph_flow_bone_marrow)   * lymph_flow_bone_marrow    * psgen_sbcma)      / ((q_bone_marrow    - lymph_flow_bone_marrow)    + lymph_flow_bone_marrow    * (psgen_sbcma + jgen_sbcma))
    qp_f_sp    <- (q_spleen    * lymph_flow_spleen    * (psgen_sbcma + jgen_sbcma)) / ((q_spleen    - lymph_flow_spleen)    + lymph_flow_spleen    * (psgen_sbcma + jgen_sbcma))
    qml_f_sp   <- ((q_spleen   - lymph_flow_spleen)   * lymph_flow_spleen    * psgen_sbcma)      / ((q_spleen    - lymph_flow_spleen)    + lymph_flow_spleen    * (psgen_sbcma + jgen_sbcma))
    qp_f_other <- (q_other * l_other * (psgen_sbcma + jgen_sbcma)) / ((q_other - l_other) + l_other * (psgen_sbcma + jgen_sbcma))
    qml_f_oth  <- ((q_other - l_other) * l_other * psgen_sbcma)    / ((q_other - l_other) + l_other * (psgen_sbcma + jgen_sbcma))

    # Steady-state initial conditions
    target_cd3_central(0)    <- bl_cd3_bl
    target_cd3_bonemarrow(0) <- bl_cd3_bm
    target_cd3_spleen(0)     <- bl_cd3_sp
    target_cd3_other(0)      <- bl_cd3_other
    target_cd3_lymph(0)      <- bl_cd3_ln

    target_bcma_central(0)    <- bl_bcma_bl
    target_bcma_bonemarrow(0) <- bl_bcma_bm
    target_bcma_spleen(0)     <- bl_bcma_sp
    target_bcma_other(0)      <- bl_bcma_other
    target_bcma_lymph(0)      <- bl_bcma_ln

    sbcma_bm0    <- (qp_f_bm    * bl_sbcma_bl + kdeg_sbcma * vc * bl_sbcma_bl) / (qml_f_bm  + lymph_flow_bone_marrow    * (1 - reflection_lymph_bone_marrow))
    sbcma_sp0    <- (qp_f_sp    * bl_sbcma_bl)                                 / (qml_f_sp  + lymph_flow_spleen    * (1 - reflection_lymph_spleen))
    sbcma_other0 <- (qp_f_other * bl_sbcma_bl)                                 / (qml_f_oth + l_other * (1 - reflection_lymph_other))
    sbcma_ln0    <- (lymph_flow_bone_marrow * (1 - reflection_lymph_bone_marrow) * sbcma_bm0 +
                     l_other * (1 - reflection_lymph_other) * sbcma_other0 +
                     lymph_flow_spleen * (1 - reflection_lymph_spleen) * sbcma_sp0) / l_ln

    target(0)            <- bl_sbcma_bl
    target_bonemarrow(0) <- sbcma_bm0
    target_spleen(0)     <- sbcma_sp0
    target_other(0)      <- sbcma_other0
    target_lymph(0)      <- sbcma_ln0

    # Free TCE concentrations per compartment (nM)
    c_bl    <- central    / vc
    c_bm    <- bonemarrow / v_bone_marrow
    c_sp    <- spleen     / v_spleen
    c_other <- other      / v_other
    c_ln    <- lymph      / v_lymph_node

    # Central blood (plasma) compartment
    d/dt(central) <- -(cl / vc) * central + l_ln * c_ln -
      (qp_d_other * c_bl - qml_d_oth * c_other) -
      (qp_d_bm    * c_bl - qml_d_bm  * c_bm) -
      (qp_d_sp    * c_bl - qml_d_sp  * c_sp) -
      (kon_cd3   * c_bl * target_cd3_central  - koff_cd3   * drug_cd3_central)  * vc -
      (kon_bcma  * c_bl * target_bcma_central - koff_bcma  * drug_bcma_central) * vc -
      (kon_sbcma * c_bl * target              - koff_sbcma * complex)           * vc

    d/dt(target_cd3_central) <- (l_ln * target_cd3_lymph / kp_cd3_ln - (qpp_other + qpp_bm + qpp_sp) * target_cd3_central) / vc -
      (kon_cd3 * c_bl              * target_cd3_central - koff_cd3 * drug_cd3_central) -
      (kon_cd3 * drug_bcma_central * target_cd3_central - koff_cd3 * trimer_central) -
      (kon_cd3 * complex           * target_cd3_central - koff_cd3 * complex_cd3_sbcma)

    d/dt(drug_cd3_central) <- (l_ln * drug_cd3_lymph / kp_cd3_ln - (qpp_other + qpp_bm + qpp_sp) * drug_cd3_central) / vc +
      (kon_cd3   * c_bl                * target_cd3_central - koff_cd3   * drug_cd3_central) -
      (kon_bcma  * target_bcma_central * drug_cd3_central   - koff_bcma  * trimer_central) -
      (kon_sbcma * target              * drug_cd3_central   - koff_sbcma * complex_cd3_sbcma)

    d/dt(target_bcma_central) <- (l_ln * target_bcma_lymph / kp_bcma_ln - (qpp_other + qpp_bm + qpp_sp) * target_bcma_central) / vc -
      (kon_bcma * c_bl             * target_bcma_central - koff_bcma * drug_bcma_central) -
      (kon_bcma * drug_cd3_central * target_bcma_central - koff_bcma * trimer_central)

    d/dt(drug_bcma_central) <- (l_ln * drug_bcma_lymph / kp_bcma_ln - (qpp_other + qpp_bm + qpp_sp) * drug_bcma_central) / vc +
      (kon_bcma * c_bl              * target_bcma_central - koff_bcma * drug_bcma_central) -
      (kon_cd3  * drug_bcma_central * target_cd3_central  - koff_cd3  * trimer_central)

    d/dt(trimer_central) <- (l_ln * trimer_lymph / kp_bcma_ln - (qpp_other + qpp_bm + qpp_sp) * trimer_central) / vc +
      (kon_bcma * target_bcma_central * drug_cd3_central   - koff_bcma * trimer_central) +
      (kon_cd3  * drug_bcma_central   * target_cd3_central - koff_cd3  * trimer_central)

    d/dt(target) <- -kdeg_sbcma * target + l_ln * target_lymph / vc -
      (qp_f_bm    * target - qml_f_bm  * target_bonemarrow) / vc -
      (qp_f_other * target - qml_f_oth * target_other)      / vc -
      (qp_f_sp    * target - qml_f_sp  * target_spleen)     / vc -
      (kon_sbcma * c_bl             * target - koff_sbcma * complex) -
      (kon_sbcma * drug_cd3_central * target - koff_sbcma * complex_cd3_sbcma)

    d/dt(complex) <- -(cl / vc) * complex + l_ln * complex_lymph / vc -
      (qp_d_bm    * complex - qml_d_bm  * complex_bonemarrow) / vc -
      (qp_d_other * complex - qml_d_oth * complex_other)      / vc -
      (qp_d_sp    * complex - qml_d_sp  * complex_spleen)     / vc +
      (kon_sbcma * c_bl    * target             - koff_sbcma * complex) -
      (kon_cd3   * complex * target_cd3_central - koff_cd3   * complex_cd3_sbcma)

    d/dt(complex_cd3_sbcma) <- (l_ln * complex_cd3_sbcma_lymph / kp_cd3_ln - (qpp_other + qpp_bm + qpp_sp) * complex_cd3_sbcma) / vc +
      (kon_sbcma * target  * drug_cd3_central   - koff_sbcma * complex_cd3_sbcma) +
      (kon_cd3   * complex * target_cd3_central - koff_cd3   * complex_cd3_sbcma)

    # Bone marrow interstitial compartment (tumor site)
    d/dt(bonemarrow) <- (qp_d_bm * c_bl - qml_d_bm * c_bm) - lymph_flow_bone_marrow * (1 - reflection_lymph_bone_marrow) * c_bm -
      (kon_cd3   * c_bm * target_cd3_bonemarrow  - koff_cd3   * drug_cd3_bonemarrow)  * v_bone_marrow -
      (kon_bcma  * c_bm * target_bcma_bonemarrow - koff_bcma  * drug_bcma_bonemarrow) * v_bone_marrow -
      (kon_sbcma * c_bm * target_bonemarrow      - koff_sbcma * complex_bonemarrow)   * v_bone_marrow

    d/dt(target_cd3_bonemarrow) <- (qpp_bm * target_cd3_central - lymph_flow_bone_marrow * target_cd3_bonemarrow / kp_cd3_bm) / v_bone_marrow -
      (kon_cd3 * c_bm                 * target_cd3_bonemarrow - koff_cd3 * drug_cd3_bonemarrow) -
      (kon_cd3 * drug_bcma_bonemarrow * target_cd3_bonemarrow - koff_cd3 * trimer) -
      (kon_cd3 * complex_bonemarrow   * target_cd3_bonemarrow - koff_cd3 * complex_cd3_sbcma_bonemarrow)

    d/dt(drug_cd3_bonemarrow) <- (qpp_bm * drug_cd3_central - lymph_flow_bone_marrow * drug_cd3_bonemarrow / kp_cd3_bm) / v_bone_marrow +
      (kon_cd3   * c_bm                   * target_cd3_bonemarrow - koff_cd3   * drug_cd3_bonemarrow) -
      (kon_bcma  * target_bcma_bonemarrow * drug_cd3_bonemarrow   - koff_bcma  * trimer) -
      (kon_sbcma * target_bonemarrow      * drug_cd3_bonemarrow   - koff_sbcma * complex_cd3_sbcma_bonemarrow)

    d/dt(target_bcma_bonemarrow) <- (qpp_bm * target_bcma_central - lymph_flow_bone_marrow * target_bcma_bonemarrow / kp_bcma_bm) / v_bone_marrow -
      (kon_bcma * c_bm                * target_bcma_bonemarrow - koff_bcma * drug_bcma_bonemarrow) -
      (kon_bcma * drug_cd3_bonemarrow * target_bcma_bonemarrow - koff_bcma * trimer)

    d/dt(drug_bcma_bonemarrow) <- (qpp_bm * drug_bcma_central - lymph_flow_bone_marrow * drug_bcma_bonemarrow / kp_bcma_bm) / v_bone_marrow +
      (kon_bcma * c_bm                 * target_bcma_bonemarrow - koff_bcma * drug_bcma_bonemarrow) -
      (kon_cd3  * drug_bcma_bonemarrow * target_cd3_bonemarrow  - koff_cd3  * trimer)

    d/dt(trimer) <- (qpp_bm * trimer_central - lymph_flow_bone_marrow * trimer / kp_bcma_bm) / v_bone_marrow +
      (kon_cd3  * drug_bcma_bonemarrow   * target_cd3_bonemarrow - koff_cd3  * trimer) +
      (kon_bcma * target_bcma_bonemarrow * drug_cd3_bonemarrow   - koff_bcma * trimer)

    d/dt(target_bonemarrow) <- ksyn_sbcma +
      (qp_f_bm * target - qml_f_bm * target_bonemarrow - lymph_flow_bone_marrow * (1 - reflection_lymph_bone_marrow) * target_bonemarrow) / v_bone_marrow -
      (kon_sbcma * c_bm                * target_bonemarrow - koff_sbcma * complex_bonemarrow) -
      (kon_sbcma * drug_cd3_bonemarrow * target_bonemarrow - koff_sbcma * complex_cd3_sbcma_bonemarrow)

    d/dt(complex_bonemarrow) <- (qp_d_bm * complex - qml_d_bm * complex_bonemarrow - lymph_flow_bone_marrow * (1 - reflection_lymph_bone_marrow) * complex_bonemarrow) / v_bone_marrow +
      (kon_sbcma * c_bm               * target_bonemarrow     - koff_sbcma * complex_bonemarrow) -
      (kon_cd3   * complex_bonemarrow * target_cd3_bonemarrow - koff_cd3   * complex_cd3_sbcma_bonemarrow)

    d/dt(complex_cd3_sbcma_bonemarrow) <- (qpp_bm * complex_cd3_sbcma - lymph_flow_bone_marrow * complex_cd3_sbcma_bonemarrow / kp_cd3_bm) / v_bone_marrow +
      (kon_sbcma * target_bonemarrow  * drug_cd3_bonemarrow   - koff_sbcma * complex_cd3_sbcma_bonemarrow) +
      (kon_cd3   * complex_bonemarrow * target_cd3_bonemarrow - koff_cd3   * complex_cd3_sbcma_bonemarrow)

    # Spleen interstitial compartment
    d/dt(spleen) <- (qp_d_sp * c_bl - qml_d_sp * c_sp) - lymph_flow_spleen * (1 - reflection_lymph_spleen) * c_sp -
      (kon_cd3   * c_sp * target_cd3_spleen  - koff_cd3   * drug_cd3_spleen)  * v_spleen -
      (kon_bcma  * c_sp * target_bcma_spleen - koff_bcma  * drug_bcma_spleen) * v_spleen -
      (kon_sbcma * c_sp * target_spleen      - koff_sbcma * complex_spleen)   * v_spleen

    d/dt(target_cd3_spleen) <- (qpp_sp * target_cd3_central - lymph_flow_spleen * target_cd3_spleen / kp_cd3_sp) / v_spleen -
      kdeg_tcell * target_cd3_spleen -
      (kon_cd3 * c_sp             * target_cd3_spleen - koff_cd3 * drug_cd3_spleen) -
      (kon_cd3 * drug_bcma_spleen * target_cd3_spleen - koff_cd3 * trimer_spleen) -
      (kon_cd3 * complex_spleen   * target_cd3_spleen - koff_cd3 * complex_cd3_sbcma_spleen)

    d/dt(drug_cd3_spleen) <- (qpp_sp * drug_cd3_central - lymph_flow_spleen * drug_cd3_spleen / kp_cd3_sp) / v_spleen -
      kdeg_tcell * drug_cd3_spleen +
      (kon_cd3   * c_sp               * target_cd3_spleen - koff_cd3   * drug_cd3_spleen) -
      (kon_bcma  * target_bcma_spleen * drug_cd3_spleen   - koff_bcma  * trimer_spleen) -
      (kon_sbcma * target_spleen      * drug_cd3_spleen   - koff_sbcma * complex_cd3_sbcma_spleen)

    d/dt(target_bcma_spleen) <- (qpp_sp * target_bcma_central - lymph_flow_spleen * target_bcma_spleen / kp_bcma_sp) / v_spleen -
      (kon_bcma * c_sp            * target_bcma_spleen - koff_bcma * drug_bcma_spleen) -
      (kon_bcma * drug_cd3_spleen * target_bcma_spleen - koff_bcma * trimer_spleen)

    d/dt(drug_bcma_spleen) <- (qpp_sp * drug_bcma_central - lymph_flow_spleen * drug_bcma_spleen / kp_bcma_sp) / v_spleen +
      (kon_bcma * c_sp             * target_bcma_spleen - koff_bcma * drug_bcma_spleen) -
      (kon_cd3  * drug_bcma_spleen * target_cd3_spleen  - koff_cd3  * trimer_spleen)

    d/dt(trimer_spleen) <- (qpp_sp * trimer_central - lymph_flow_spleen * trimer_spleen / kp_bcma_sp) / v_spleen -
      kdeg_tcell * trimer_spleen +
      (kon_cd3  * drug_bcma_spleen   * target_cd3_spleen - koff_cd3  * trimer_spleen) +
      (kon_bcma * target_bcma_spleen * drug_cd3_spleen   - koff_bcma * trimer_spleen)

    d/dt(target_spleen) <- (qp_f_sp * target - qml_f_sp * target_spleen - lymph_flow_spleen * (1 - reflection_lymph_spleen) * target_spleen) / v_spleen -
      (kon_sbcma * c_sp            * target_spleen - koff_sbcma * complex_spleen) -
      (kon_sbcma * drug_cd3_spleen * target_spleen - koff_sbcma * complex_cd3_sbcma_spleen)

    d/dt(complex_spleen) <- (qp_d_sp * complex - qml_d_sp * complex_spleen - lymph_flow_spleen * (1 - reflection_lymph_spleen) * complex_spleen) / v_spleen +
      (kon_sbcma * c_sp           * target_spleen     - koff_sbcma * complex_spleen) -
      (kon_cd3   * complex_spleen * target_cd3_spleen - koff_cd3   * complex_cd3_sbcma_spleen)

    d/dt(complex_cd3_sbcma_spleen) <- (qpp_sp * complex_cd3_sbcma - lymph_flow_spleen * complex_cd3_sbcma_spleen / kp_cd3_sp) / v_spleen -
      kdeg_tcell * complex_cd3_sbcma_spleen +
      (kon_sbcma * target_spleen  * drug_cd3_spleen   - koff_sbcma * complex_cd3_sbcma_spleen) +
      (kon_cd3   * complex_spleen * target_cd3_spleen - koff_cd3   * complex_cd3_sbcma_spleen)

    # Other tissue interstitial compartment
    d/dt(other) <- (qp_d_other * c_bl - qml_d_oth * c_other) - l_other * (1 - reflection_lymph_other) * c_other -
      (kon_cd3   * c_other * target_cd3_other  - koff_cd3   * drug_cd3_other)  * v_other -
      (kon_bcma  * c_other * target_bcma_other - koff_bcma  * drug_bcma_other) * v_other -
      (kon_sbcma * c_other * target_other      - koff_sbcma * complex_other)   * v_other

    d/dt(target_cd3_other) <- ksyn_cd3 +
      (qpp_other * target_cd3_central - l_other * target_cd3_other / kp_cd3_other) / v_other -
      kdeg_tcell * target_cd3_other -
      (kon_cd3 * c_other         * target_cd3_other - koff_cd3 * drug_cd3_other) -
      (kon_cd3 * drug_bcma_other * target_cd3_other - koff_cd3 * trimer_other) -
      (kon_cd3 * complex_other   * target_cd3_other - koff_cd3 * complex_cd3_sbcma_other)

    d/dt(drug_cd3_other) <- (qpp_other * drug_cd3_central - l_other * drug_cd3_other / kp_cd3_other) / v_other -
      kdeg_tcell * drug_cd3_other +
      (kon_cd3   * c_other           * target_cd3_other - koff_cd3   * drug_cd3_other) -
      (kon_bcma  * target_bcma_other * drug_cd3_other   - koff_bcma  * trimer_other) -
      (kon_sbcma * target_other      * drug_cd3_other   - koff_sbcma * complex_cd3_sbcma_other)

    d/dt(target_bcma_other) <- (qpp_other * target_bcma_central - l_other * target_bcma_other / kp_bcma_other) / v_other -
      (kon_bcma * c_other        * target_bcma_other - koff_bcma * drug_bcma_other) -
      (kon_bcma * drug_cd3_other * target_bcma_other - koff_bcma * trimer_other)

    d/dt(drug_bcma_other) <- (qpp_other * drug_bcma_central - l_other * drug_bcma_other / kp_bcma_other) / v_other +
      (kon_bcma * c_other         * target_bcma_other - koff_bcma * drug_bcma_other) -
      (kon_cd3  * drug_bcma_other * target_cd3_other  - koff_cd3  * trimer_other)

    d/dt(trimer_other) <- (qpp_other * trimer_central - l_other * trimer_other / kp_bcma_other) / v_other -
      kdeg_tcell * trimer_other +
      (kon_cd3  * drug_bcma_other   * target_cd3_other - koff_cd3  * trimer_other) +
      (kon_bcma * target_bcma_other * drug_cd3_other   - koff_bcma * trimer_other)

    d/dt(target_other) <- (qp_f_other * target - qml_f_oth * target_other - l_other * (1 - reflection_lymph_other) * target_other) / v_other -
      (kon_sbcma * c_other        * target_other - koff_sbcma * complex_other) -
      (kon_sbcma * drug_cd3_other * target_other - koff_sbcma * complex_cd3_sbcma_other)

    d/dt(complex_other) <- (qp_d_other * complex - qml_d_oth * complex_other - l_other * (1 - reflection_lymph_other) * complex_other) / v_other +
      (kon_sbcma * c_other       * target_other     - koff_sbcma * complex_other) -
      (kon_cd3   * complex_other * target_cd3_other - koff_cd3   * complex_cd3_sbcma_other)

    d/dt(complex_cd3_sbcma_other) <- (qpp_other * complex_cd3_sbcma - l_other * complex_cd3_sbcma_other / kp_cd3_other) / v_other -
      kdeg_tcell * complex_cd3_sbcma_other +
      (kon_sbcma * target_other  * drug_cd3_other   - koff_sbcma * complex_cd3_sbcma_other) +
      (kon_cd3   * complex_other * target_cd3_other - koff_cd3   * complex_cd3_sbcma_other)

    # Lymph node compartment
    d/dt(lymph) <- lymph_flow_bone_marrow * (1 - reflection_lymph_bone_marrow) * c_bm +
      l_other * (1 - reflection_lymph_other) * c_other +
      lymph_flow_spleen * (1 - reflection_lymph_spleen) * c_sp -
      l_ln * c_ln -
      (kon_cd3   * c_ln * target_cd3_lymph  - koff_cd3   * drug_cd3_lymph)  * v_lymph_node -
      (kon_bcma  * c_ln * target_bcma_lymph - koff_bcma  * drug_bcma_lymph) * v_lymph_node -
      (kon_sbcma * c_ln * target_lymph      - koff_sbcma * complex_lymph)   * v_lymph_node

    d/dt(target_cd3_lymph) <- (lymph_flow_bone_marrow * target_cd3_bonemarrow / kp_cd3_bm +
                               l_other * target_cd3_other / kp_cd3_other +
                               lymph_flow_spleen * target_cd3_spleen / kp_cd3_sp -
                               l_ln * target_cd3_lymph / kp_cd3_ln) / v_lymph_node -
      (kon_cd3 * c_ln            * target_cd3_lymph - koff_cd3 * drug_cd3_lymph) -
      (kon_cd3 * drug_bcma_lymph * target_cd3_lymph - koff_cd3 * trimer_lymph) -
      (kon_cd3 * complex_lymph   * target_cd3_lymph - koff_cd3 * complex_cd3_sbcma_lymph)

    d/dt(drug_cd3_lymph) <- (lymph_flow_bone_marrow * drug_cd3_bonemarrow / kp_cd3_bm +
                             l_other * drug_cd3_other / kp_cd3_other +
                             lymph_flow_spleen * drug_cd3_spleen / kp_cd3_sp -
                             l_ln * drug_cd3_lymph / kp_cd3_ln) / v_lymph_node +
      (kon_cd3   * c_ln              * target_cd3_lymph - koff_cd3   * drug_cd3_lymph) -
      (kon_bcma  * target_bcma_lymph * drug_cd3_lymph   - koff_bcma  * trimer_lymph) -
      (kon_sbcma * target_lymph      * drug_cd3_lymph   - koff_sbcma * complex_cd3_sbcma_lymph)

    d/dt(target_bcma_lymph) <- (lymph_flow_bone_marrow * target_bcma_bonemarrow / kp_bcma_bm +
                                l_other * target_bcma_other / kp_bcma_other +
                                lymph_flow_spleen * target_bcma_spleen / kp_bcma_sp -
                                l_ln * target_bcma_lymph / kp_bcma_ln) / v_lymph_node -
      (kon_bcma * c_ln           * target_bcma_lymph - koff_bcma * drug_bcma_lymph) -
      (kon_bcma * drug_cd3_lymph * target_bcma_lymph - koff_bcma * trimer_lymph)

    d/dt(drug_bcma_lymph) <- (lymph_flow_bone_marrow * drug_bcma_bonemarrow / kp_bcma_bm +
                              l_other * drug_bcma_other / kp_bcma_other +
                              lymph_flow_spleen * drug_bcma_spleen / kp_bcma_sp -
                              l_ln * drug_bcma_lymph / kp_bcma_ln) / v_lymph_node +
      (kon_bcma * c_ln            * target_bcma_lymph - koff_bcma * drug_bcma_lymph) -
      (kon_cd3  * drug_bcma_lymph * target_cd3_lymph  - koff_cd3  * trimer_lymph)

    d/dt(trimer_lymph) <- (lymph_flow_bone_marrow * trimer / kp_bcma_bm +
                           l_other * trimer_other / kp_bcma_other +
                           lymph_flow_spleen * trimer_spleen / kp_bcma_sp -
                           l_ln * trimer_lymph / kp_bcma_ln) / v_lymph_node +
      (kon_cd3  * drug_bcma_lymph   * target_cd3_lymph - koff_cd3  * trimer_lymph) +
      (kon_bcma * target_bcma_lymph * drug_cd3_lymph   - koff_bcma * trimer_lymph)

    d/dt(target_lymph) <- (lymph_flow_bone_marrow * (1 - reflection_lymph_bone_marrow) * target_bonemarrow +
                           l_other * (1 - reflection_lymph_other) * target_other +
                           lymph_flow_spleen * (1 - reflection_lymph_spleen) * target_spleen -
                           l_ln * target_lymph) / v_lymph_node -
      (kon_sbcma * c_ln           * target_lymph - koff_sbcma * complex_lymph) -
      (kon_sbcma * drug_cd3_lymph * target_lymph - koff_sbcma * complex_cd3_sbcma_lymph)

    d/dt(complex_lymph) <- (lymph_flow_bone_marrow * (1 - reflection_lymph_bone_marrow) * complex_bonemarrow +
                            l_other * (1 - reflection_lymph_other) * complex_other +
                            lymph_flow_spleen * (1 - reflection_lymph_spleen) * complex_spleen -
                            l_ln * complex_lymph) / v_lymph_node +
      (kon_sbcma * c_ln          * target_lymph     - koff_sbcma * complex_lymph) -
      (kon_cd3   * complex_lymph * target_cd3_lymph - koff_cd3   * complex_cd3_sbcma_lymph)

    d/dt(complex_cd3_sbcma_lymph) <- (lymph_flow_bone_marrow * complex_cd3_sbcma_bonemarrow / kp_cd3_bm +
                                      l_other * complex_cd3_sbcma_other / kp_cd3_other +
                                      lymph_flow_spleen * complex_cd3_sbcma_spleen / kp_cd3_sp -
                                      l_ln * complex_cd3_sbcma_lymph / kp_cd3_ln) / v_lymph_node +
      (kon_sbcma * target_lymph  * drug_cd3_lymph   - koff_sbcma * complex_cd3_sbcma_lymph) +
      (kon_cd3   * complex_lymph * target_cd3_lymph - koff_cd3   * complex_cd3_sbcma_lymph)

    # Derived immune-synapse and total-tissue readouts
    trimer_per_cell_bm    <- (trimer        / (target_bcma_bonemarrow + drug_bcma_bonemarrow + trimer))        * bcma_per_cell
    trimer_per_cell_bl    <- (trimer_central / (target_bcma_central   + drug_bcma_central    + trimer_central)) * bcma_per_cell
    trimer_per_cell_sp    <- (trimer_spleen / (target_bcma_spleen     + drug_bcma_spleen     + trimer_spleen))  * bcma_per_cell
    trimer_per_cell_other <- (trimer_other  / (target_bcma_other      + drug_bcma_other      + trimer_other))   * bcma_per_cell
    trimer_per_cell_ln    <- (trimer_lymph  / (target_bcma_lymph      + drug_bcma_lymph      + trimer_lymph))   * bcma_per_cell

    bl_conc_total <- c_bl + complex + drug_bcma_central + drug_cd3_central + trimer_central + complex_cd3_sbcma
    Cimg_bl <- (central + (complex + drug_bcma_central + drug_cd3_central + trimer_central + complex_cd3_sbcma) * vc) / v_totbl
    Cimg_bm <- (bonemarrow + (complex_bonemarrow + drug_bcma_bonemarrow + drug_cd3_bonemarrow + trimer + complex_cd3_sbcma_bonemarrow) * v_bone_marrow + bl_conc_total * v_bmv) / v_totbm
    Cimg_sp <- (spleen + (complex_spleen + drug_bcma_spleen + drug_cd3_spleen + trimer_spleen + complex_cd3_sbcma_spleen) * v_spleen + bl_conc_total * v_spv) / v_totsp
    Cimg_ln <- (lymph + (complex_lymph + drug_bcma_lymph + drug_cd3_lymph + trimer_lymph + complex_cd3_sbcma_lymph) * v_lymph_node) / v_lymph_node

    Cc       <- c_bl
    Cc_total <- c_bl + complex
    Cc ~ prop(propSd)
  })
}
