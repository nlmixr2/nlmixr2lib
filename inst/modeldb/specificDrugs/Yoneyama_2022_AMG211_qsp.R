Yoneyama_2022_AMG211_qsp <- function() {
  description <- paste(
    "QSP. Human physiologically-based two-pore minimal PBPK and T-cell",
    "extravasation biodistribution model for AMG211 (CEA x CD3 BiTE, 54 kDa),",
    "verified against clinical [89Zr]AMG211 PET imaging in blood, bone marrow",
    "and spleen (Moek et al. 2019; 15 ODE states: free AMG211, free CD3 and",
    "AMG211-CD3 dimers across central plasma, bone marrow, spleen, other",
    "tissue and lymph node, with negligible CEA expression in healthy",
    "hematopoietic organs; Yoneyama 2022 PLoS Comput Biol)."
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

  # Time is days. Free AMG211 states (central, bonemarrow, spleen, other, lymph)
  # hold amounts per kg body weight (nmol/kg). Free CD3 and AMG211-CD3 dimer
  # states hold concentrations (nM). For AMG211 (MW = 54,000 Da), the clinical
  # PET imaging dose of 200 ug [89Zr]AMG211 + 1800 ug cold AMG211 = 2000 ug
  # infused over 3 h (0.125 day) in a 70 kg patient is (2/70)*1e6/54000 =
  # 0.5291 nmol/kg.
  paper_specific_parameters <- c(
    "ae_drug",
    "al_a0l_drug",
    "as_a0s_drug",
    "rl_pore",
    "rs_pore",
    "xj_iso",
    "starling_dp",
    "lymph_flow_bone_marrow",
    "lymph_flow_spleen",
    "l_other"
  )

  units <- list(time = "day", dosing = "nmol/kg", concentration = "nM")
  dosing <- "central"

  paper_specific_compartments <- c(
    "target_cd3_bonemarrow",
    "target_cd3_spleen",
    "drug_cd3_spleen",
    "target_cd3_other",
    "drug_cd3_other",
    "target_cd3_lymph",
    "drug_cd3_lymph"
  )

  compartmentData <- list(
    central = list(analyte = "AMG211, free", units = "nmol/kg", specimen = "plasma", verified = TRUE),
    target_cd3_central = list(analyte = "CD3, free", units = "nM", specimen = "plasma", verified = TRUE),
    drug_cd3_central = list(analyte = "AMG211-CD3 dimer", units = "nM", specimen = "plasma", verified = TRUE),
    bonemarrow = list(analyte = "AMG211, free", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    target_cd3_bonemarrow = list(analyte = "CD3, free", units = "nM", specimen = "tissue", verified = TRUE),
    drug_cd3_bonemarrow = list(analyte = "AMG211-CD3 dimer", units = "nM", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "AMG211, free", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    target_cd3_spleen = list(analyte = "CD3, free", units = "nM", specimen = "tissue", verified = TRUE),
    drug_cd3_spleen = list(analyte = "AMG211-CD3 dimer", units = "nM", specimen = "tissue", verified = TRUE),
    other = list(analyte = "AMG211, free", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    target_cd3_other = list(analyte = "CD3, free", units = "nM", specimen = "tissue", verified = TRUE),
    drug_cd3_other = list(analyte = "AMG211-CD3 dimer", units = "nM", specimen = "tissue", verified = TRUE),
    lymph = list(analyte = "AMG211, free", units = "nmol/kg", specimen = "lymph", verified = TRUE),
    target_cd3_lymph = list(analyte = "CD3, free", units = "nM", specimen = "lymph", verified = TRUE),
    drug_cd3_lymph = list(analyte = "AMG211-CD3 dimer", units = "nM", specimen = "lymph", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 4L,
    disease_state = "patients with gastrointestinal adenocarcinoma undergoing [89Zr]AMG211 PET imaging (Moek et al. 2019)",
    dose_range = "37 MBq / 200 ug [89Zr]AMG211 + 1800 ug cold AMG211 (2000 ug total) IV infusion over 3 h",
    notes = paste(
      "Whole-body PET imaging at 3, 6 and 24 h post-infusion (n = 4; blood mean,",
      "bone marrow and spleen median; Fig 4, Section 2.3 and Section 4.3).",
      "Assuming negligible CEA in blood, bone marrow, spleen and lymph node,",
      "only systemic CL of AMG211 was estimated (0.164 L/day/kg, 52.1% RSE)."
    )
  )

  ini({
    # Systemic PK (Table 2: estimated from Moek et al. 2019 PET data, Fig 4)
    lcl <- log(0.164); label("Systemic plasma clearance of AMG211 (L/day/kg)") # Table 2: CL = 0.164 (52.1% RSE)

    # CD3 binding kinetics (Table 2; kon,target = 0 in Section 4.3)
    kon_cd3 <- fixed(86);  label("Association rate constant to CD3 (1/(nM*day))") # Table 2: kon = 86
    kd_cd3  <- fixed(310); label("Equilibrium dissociation constant of AMG211 to CD3 (nM)") # Table 2 (ref 28): kd,CD3 = 310

    # Two-pore parameters for 54 kDa BiTE (Table 2, S1 Text Eqs S15-S18)
    ae_drug     <- fixed(3.24);    label("Stokes-Einstein radius of 54 kDa AMG211 (nm)") # Table 2: ae = 3.24
    reflection_vascular_large_pore_drug  <- fixed(0.0865);  label("Large-pore vascular reflection coefficient for 54 kDa AMG211 (unitless)") # Table 2: sigvL = 0.0865
    reflection_vascular_small_pore_drug  <- fixed(0.902);   label("Small-pore vascular reflection coefficient for 54 kDa AMG211 (unitless)") # Table 2: sigvS = 0.902
    al_a0l_drug <- fixed(0.524);   label("Fractional accessible large-pore area for 54 kDa AMG211 (unitless)") # Table 2: AL/A0L = 0.524
    as_a0s_drug <- fixed(0.00267); label("Fractional accessible small-pore area for 54 kDa AMG211 (unitless)") # Table 2: AS/A0S = 0.00267
    rl_pore     <- fixed(22.85);   label("Endothelial large-pore radius (nm)") # Table 2 (ref 24): rL = 22.85
    rs_pore     <- fixed(4.44);    label("Endothelial small-pore radius (nm)") # Table 2 (ref 24): rS = 4.44
    f_hydraulic_conductance_large_pore     <- fixed(0.042);   label("Fractional hydraulic conductance of large pores (unitless)") # Table 2 (ref 24): alphaL = 0.042
    f_hydraulic_conductance_small_pore     <- fixed(0.958);   label("Fractional hydraulic conductance of small pores (unitless)") # Table 2 (ref 24): alphaS = 0.958
    xj_iso      <- fixed(0.38);    label("Isogravimetric lymph flow coefficient (unitless)") # Table 2 (ref 24): xj = 0.38
    starling_dp <- fixed(1);       label("Starling net transvascular pressure difference (mmHg)") # Table 2 (ref 24): DeltaP - sigma_a*DeltaPi = 1

    # Human physiological volumes (Table 3, S1 Code SBML)
    lvc     <- fixed(log(0.044)); label("Central plasma volume per kg body weight (L/kg)") # Table 3, SBML V_BL = 0.044
    v_bone_marrow    <- fixed(0.0266);     label("Bone marrow interstitial volume (L/kg)") # Table 3, SBML V_BM = 0.0266
    v_spleen    <- fixed(0.00062);    label("Spleen interstitial volume (L/kg)") # Table 3, SBML V_SP = 0.00062
    v_other <- fixed(0.133);      label("Other tissue interstitial volume (L/kg)") # Table 3, SBML V_Tis = 0.133
    v_lymph_node    <- fixed(0.00386);    label("Lymph node volume (L/kg)") # Table 3, SBML V_LN = 0.00386
    v_totbl <- fixed(0.0801);     label("Total whole-blood volume for PET imaging readout (L/kg)") # SBML V_totBL = 0.0801
    v_totbm <- fixed(0.0423);     label("Total bone marrow volume for PET imaging readout (L/kg)") # Table 3, SBML V_totBM = 0.0423
    v_totsp <- fixed(0.0031);     label("Total spleen volume for PET imaging readout (L/kg)") # Table 3, SBML V_totSP = 0.0031
    v_bmv   <- fixed(0.0032);     label("Bone marrow vascular plasma volume (L/kg)") # Table 3, SBML V_BMv = 0.0032
    v_spv   <- fixed(0.0004);     label("Spleen vascular plasma volume (L/kg)") # Table 3, SBML V_SPv = 0.0004

    # Human plasma, lymphatic and T-cell transmigration flows (Table 3, S1 Code SBML)
    q_bone_marrow      <- fixed(0.88);    label("Bone marrow plasma flow rate (L/day/kg)") # Table 3, SBML Q_BM = 0.88
    q_spleen      <- fixed(2.14);    label("Spleen plasma flow rate (L/day/kg)") # Table 3, SBML Q_SP = 2.14
    q_other   <- fixed(58.47);   label("Other tissue plasma flow rate (L/day/kg)") # SBML Q_Tis = 58.47 (Table 3 rounded 58.5)
    lymph_flow_bone_marrow      <- fixed(0.0155);  label("Bone marrow lymphatic flow rate (L/day/kg)") # Table 3, SBML L_BM = 0.0155
    lymph_flow_spleen      <- fixed(0.00018); label("Spleen lymphatic flow rate (L/day/kg)") # Table 3, SBML L_SP = 0.00018
    l_other   <- fixed(0.24);    label("Other tissue lymphatic flow rate (L/day/kg)") # Table 3, SBML L_Tis = 0.240
    cl_transmigration_bone_marrow      <- fixed(11.4);    label("Bone marrow T-cell transmigration rate (L/day/kg)") # Table 3, SBML J_BM = 11.4
    cl_transmigration_spleen      <- fixed(1.88);    label("Spleen T-cell transmigration rate (L/day/kg)") # Table 3, SBML J_SP = 1.88
    j_other   <- fixed(89.2);    label("Other tissue T-cell transmigration rate (L/day/kg)") # Table 3, SBML J_Tis = 89.2
    reflection_lymph_bone_marrow  <- fixed(0.2);     label("Bone marrow lymphatic reflection coefficient (unitless)") # Table 3, SBML sigis_BM = 0.2
    reflection_lymph_spleen  <- fixed(0.2);     label("Spleen lymphatic reflection coefficient (unitless)") # Table 3, SBML sigis_SP = 0.2
    reflection_lymph_other <- fixed(0.2);     label("Other tissue lymphatic reflection coefficient (unitless)") # Table 3, SBML sigis_Tis = 0.2

    # Baseline CD3 levels and T-cell turnover (Table 3, S1 Code SBML)
    bl_cd3_bl    <- fixed(0.393); label("Baseline free CD3 concentration in plasma (nM)") # Table 3, SBML BLe_BL = 0.393
    bl_cd3_bm    <- fixed(3.66);  label("Baseline free CD3 concentration in bone marrow (nM)") # Table 3, SBML BLe_BM = 3.66
    bl_cd3_sp    <- fixed(98.26); label("Baseline free CD3 concentration in spleen (nM)") # Table 3, SBML BLe_SP = 98.26
    bl_cd3_other <- fixed(2.21);  label("Baseline free CD3 concentration in other tissue (nM)") # Table 3, SBML BLe_Tis = 2.21
    bl_cd3_ln    <- fixed(64.5);  label("Baseline free CD3 concentration in lymph node (nM)") # Table 3, SBML BLe_LN = 64.5
    kdeg_tcell   <- fixed(0.03);  label("First-order T-cell degradation rate constant in spleen and other tissue (1/day)") # Table 3, SBML kdege = 0.03

    # Proportional residual error from AMG211 PET fit (Table 2, Fig 4)
    propSd <- 0.330; label("Proportional residual error on AMG211 blood concentration (fraction)") # Table 2: Proportional error = 0.330
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)

    koff_cd3 <- kon_cd3 * kd_cd3
    l_ln     <- lymph_flow_bone_marrow + l_other + lymph_flow_spleen
    ksyn_cd3 <- kdeg_tcell * (bl_cd3_other + bl_cd3_sp * v_spleen / v_other)

    # Two-pore coefficients for 54 kDa AMG211 via S1 Text Eqs S15-S18
    c_tp       <- (8.3144626 * 310.15 / (6 * 3.141592653589793 * 6.02214076e23)) *
                  (8 / (starling_dp * 133.322368)) * 1e27
    xpl_drug   <- c_tp * (1 / ae_drug) * al_a0l_drug * (f_hydraulic_conductance_large_pore / (rl_pore * rl_pore))
    xps_drug   <- c_tp * (1 / ae_drug) * as_a0s_drug * (f_hydraulic_conductance_small_pore / (rs_pore * rs_pore))
    pel_drug   <- (f_hydraulic_conductance_large_pore + xj_iso) * (1 - reflection_vascular_large_pore_drug) / xpl_drug
    pes_drug   <- (f_hydraulic_conductance_small_pore - xj_iso) * (1 - reflection_vascular_small_pore_drug) / xps_drug
    psgen_drug <- (xpl_drug * pel_drug) / (exp(pel_drug) - 1) +
                  (xps_drug * pes_drug) / (exp(pes_drug) - 1)
    jgen_drug  <- 1 - (f_hydraulic_conductance_large_pore + xj_iso) * reflection_vascular_large_pore_drug - (f_hydraulic_conductance_small_pore - xj_iso) * reflection_vascular_small_pore_drug

    # Effective T-cell transmigration flows Q'' and retention factors
    qpp_bm       <- (q_bone_marrow    * cl_transmigration_bone_marrow)    / (q_bone_marrow    + cl_transmigration_bone_marrow)
    qpp_sp       <- (q_spleen    * cl_transmigration_spleen)    / (q_spleen    + cl_transmigration_spleen)
    qpp_other    <- (q_other * j_other) / (q_other + j_other)
    kp_cd3_bm    <- ((lymph_flow_bone_marrow    * bl_cd3_bm)    / qpp_bm)    / bl_cd3_bl
    kp_cd3_sp    <- ((lymph_flow_spleen    * bl_cd3_sp)    / qpp_sp)    / bl_cd3_bl
    kp_cd3_other <- ((l_other * bl_cd3_other) / qpp_other) / bl_cd3_bl
    kp_cd3_ln    <- ((l_ln    * bl_cd3_ln)    / (qpp_bm + qpp_other + qpp_sp)) / bl_cd3_bl

    # Integrated two-pore transport clearances Q' and (Q-L)' (Eqs 1-2)
    qp_d_bm    <- (q_bone_marrow    * lymph_flow_bone_marrow    * (psgen_drug + jgen_drug)) / ((q_bone_marrow    - lymph_flow_bone_marrow)    + lymph_flow_bone_marrow    * (psgen_drug + jgen_drug))
    qml_d_bm   <- ((q_bone_marrow   - lymph_flow_bone_marrow)   * lymph_flow_bone_marrow    * psgen_drug)     / ((q_bone_marrow    - lymph_flow_bone_marrow)    + lymph_flow_bone_marrow    * (psgen_drug + jgen_drug))
    qp_d_sp    <- (q_spleen    * lymph_flow_spleen    * (psgen_drug + jgen_drug)) / ((q_spleen    - lymph_flow_spleen)    + lymph_flow_spleen    * (psgen_drug + jgen_drug))
    qml_d_sp   <- ((q_spleen   - lymph_flow_spleen)   * lymph_flow_spleen    * psgen_drug)     / ((q_spleen    - lymph_flow_spleen)    + lymph_flow_spleen    * (psgen_drug + jgen_drug))
    qp_d_other <- (q_other * l_other * (psgen_drug + jgen_drug)) / ((q_other - l_other) + l_other * (psgen_drug + jgen_drug))
    qml_d_oth  <- ((q_other - l_other) * l_other * psgen_drug)   / ((q_other - l_other) + l_other * (psgen_drug + jgen_drug))

    # Steady-state initial conditions for free CD3
    target_cd3_central(0)    <- bl_cd3_bl
    target_cd3_bonemarrow(0) <- bl_cd3_bm
    target_cd3_spleen(0)     <- bl_cd3_sp
    target_cd3_other(0)      <- bl_cd3_other
    target_cd3_lymph(0)      <- bl_cd3_ln

    c_bl    <- central    / vc
    c_bm    <- bonemarrow / v_bone_marrow
    c_sp    <- spleen     / v_spleen
    c_other <- other      / v_other
    c_ln    <- lymph      / v_lymph_node

    # Central blood (plasma)
    d/dt(central) <- -(cl / vc) * central + l_ln * c_ln -
      (qp_d_other * c_bl - qml_d_oth * c_other) -
      (qp_d_bm    * c_bl - qml_d_bm  * c_bm) -
      (qp_d_sp    * c_bl - qml_d_sp  * c_sp) -
      (kon_cd3 * c_bl * target_cd3_central - koff_cd3 * drug_cd3_central) * vc

    d/dt(target_cd3_central) <- (l_ln * target_cd3_lymph / kp_cd3_ln - (qpp_other + qpp_bm + qpp_sp) * target_cd3_central) / vc -
      (kon_cd3 * c_bl * target_cd3_central - koff_cd3 * drug_cd3_central)

    d/dt(drug_cd3_central) <- (l_ln * drug_cd3_lymph / kp_cd3_ln - (qpp_other + qpp_bm + qpp_sp) * drug_cd3_central) / vc +
      (kon_cd3 * c_bl * target_cd3_central - koff_cd3 * drug_cd3_central)

    # Bone marrow
    d/dt(bonemarrow) <- (qp_d_bm * c_bl - qml_d_bm * c_bm) - lymph_flow_bone_marrow * (1 - reflection_lymph_bone_marrow) * c_bm -
      (kon_cd3 * c_bm * target_cd3_bonemarrow - koff_cd3 * drug_cd3_bonemarrow) * v_bone_marrow

    d/dt(target_cd3_bonemarrow) <- (qpp_bm * target_cd3_central - lymph_flow_bone_marrow * target_cd3_bonemarrow / kp_cd3_bm) / v_bone_marrow -
      (kon_cd3 * c_bm * target_cd3_bonemarrow - koff_cd3 * drug_cd3_bonemarrow)

    d/dt(drug_cd3_bonemarrow) <- (qpp_bm * drug_cd3_central - lymph_flow_bone_marrow * drug_cd3_bonemarrow / kp_cd3_bm) / v_bone_marrow +
      (kon_cd3 * c_bm * target_cd3_bonemarrow - koff_cd3 * drug_cd3_bonemarrow)

    # Spleen
    d/dt(spleen) <- (qp_d_sp * c_bl - qml_d_sp * c_sp) - lymph_flow_spleen * (1 - reflection_lymph_spleen) * c_sp -
      (kon_cd3 * c_sp * target_cd3_spleen - koff_cd3 * drug_cd3_spleen) * v_spleen

    d/dt(target_cd3_spleen) <- (qpp_sp * target_cd3_central - lymph_flow_spleen * target_cd3_spleen / kp_cd3_sp) / v_spleen -
      kdeg_tcell * target_cd3_spleen -
      (kon_cd3 * c_sp * target_cd3_spleen - koff_cd3 * drug_cd3_spleen)

    d/dt(drug_cd3_spleen) <- (qpp_sp * drug_cd3_central - lymph_flow_spleen * drug_cd3_spleen / kp_cd3_sp) / v_spleen -
      kdeg_tcell * drug_cd3_spleen +
      (kon_cd3 * c_sp * target_cd3_spleen - koff_cd3 * drug_cd3_spleen)

    # Other tissue
    d/dt(other) <- (qp_d_other * c_bl - qml_d_oth * c_other) - l_other * (1 - reflection_lymph_other) * c_other -
      (kon_cd3 * c_other * target_cd3_other - koff_cd3 * drug_cd3_other) * v_other

    d/dt(target_cd3_other) <- ksyn_cd3 +
      (qpp_other * target_cd3_central - l_other * target_cd3_other / kp_cd3_other) / v_other -
      kdeg_tcell * target_cd3_other -
      (kon_cd3 * c_other * target_cd3_other - koff_cd3 * drug_cd3_other)

    d/dt(drug_cd3_other) <- (qpp_other * drug_cd3_central - l_other * drug_cd3_other / kp_cd3_other) / v_other -
      kdeg_tcell * drug_cd3_other +
      (kon_cd3 * c_other * target_cd3_other - koff_cd3 * drug_cd3_other)

    # Lymph node
    d/dt(lymph) <- lymph_flow_bone_marrow * (1 - reflection_lymph_bone_marrow) * c_bm +
      l_other * (1 - reflection_lymph_other) * c_other +
      lymph_flow_spleen * (1 - reflection_lymph_spleen) * c_sp -
      l_ln * c_ln -
      (kon_cd3 * c_ln * target_cd3_lymph - koff_cd3 * drug_cd3_lymph) * v_lymph_node

    d/dt(target_cd3_lymph) <- (lymph_flow_bone_marrow * target_cd3_bonemarrow / kp_cd3_bm +
                               l_other * target_cd3_other / kp_cd3_other +
                               lymph_flow_spleen * target_cd3_spleen / kp_cd3_sp -
                               l_ln * target_cd3_lymph / kp_cd3_ln) / v_lymph_node -
      (kon_cd3 * c_ln * target_cd3_lymph - koff_cd3 * drug_cd3_lymph)

    d/dt(drug_cd3_lymph) <- (lymph_flow_bone_marrow * drug_cd3_bonemarrow / kp_cd3_bm +
                             l_other * drug_cd3_other / kp_cd3_other +
                             lymph_flow_spleen * drug_cd3_spleen / kp_cd3_sp -
                             l_ln * drug_cd3_lymph / kp_cd3_ln) / v_lymph_node +
      (kon_cd3 * c_ln * target_cd3_lymph - koff_cd3 * drug_cd3_lymph)

    # Total tissue PET imaging readouts (Fig 4, S1 Code SBML img_tot_Ab)
    bl_conc_total <- c_bl + drug_cd3_central
    Cimg_bl <- (central + drug_cd3_central * vc) / v_totbl
    Cimg_bm <- (bonemarrow + drug_cd3_bonemarrow * v_bone_marrow + bl_conc_total * v_bmv) / v_totbm
    Cimg_sp <- (spleen + drug_cd3_spleen * v_spleen + bl_conc_total * v_spv) / v_totsp
    Cimg_ln <- (lymph + drug_cd3_lymph * v_lymph_node) / v_lymph_node

    # Whole-blood total AMG211 (nM) is the clinical blood PET readout (Fig 4)
    Cc <- Cimg_bl
    Cc_unbound <- c_bl
    Cc ~ prop(propSd)
  })
}
