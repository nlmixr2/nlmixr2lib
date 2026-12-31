Arulraj_2023_pembrolizumab_qsp <- function() {
  description <- paste(
    "QSP. Quantitative systems pharmacology (QSP-IO) model of metastatic",
    "triple-negative breast cancer (TNBC) treated with the anti-PD-1 antibody",
    "pembrolizumab, with multiple metastatic tumours. Physiological compartments:",
    "central, peripheral, primary tumour, two lung metastatic tumours and one",
    "other metastatic tumour, and three tumour-draining lymph nodes (primary,",
    "lung, other), each tumour with its own T cell-cancer cell and macrophage-cancer",
    "cell synapse and each lymph node with its own APC endosome, APC surface and",
    "T cell-APC synapse. Covers naive and activated CD4+ and CD8+ T cell",
    "trafficking and proliferation, five cancer clones per tumour with",
    "Gompertzian growth against a vasculature-driven carrying capacity, a",
    "self-antigen and eight neoantigens with antigen-specific cytotoxic T cell",
    "populations, antigen release, uptake, endosomal processing and MHC",
    "presentation, TCR kinetic proofreading, PD-1/PD-L1/PD-L2,",
    "CTLA-4/CD28/CD80/CD86 and CD47/SIRP-alpha checkpoint binding, Th-to-Treg",
    "transdifferentiation, M1/M2 macrophage recruitment, polarisation and",
    "phagocytosis, MDSC recruitment with arginase-I and nitric-oxide",
    "suppression, IL-2, IL-10, IL-12, IFN-gamma, TGF-beta and CCL2 dynamics, and",
    "pembrolizumab PK with lymphatic drainage. Metastases are seeded at",
    "parameterised times. 724 species ODEs, three latched seeding switches and",
    "24 states that emulate the cell-count reset events; 22 algebraic species,",
    "1428 reactions and 312 rules translated from the SimBiology export in Data",
    "S1, with the events, dosing and pre-treatment protocol taken from the",
    "authors' MATLAB code (Mendeley Data doi:10.17632/r46rk4vwdv.1).",
    "Deterministic mechanism",
    "model: the authors generated virtual patients by Latin hypercube sampling",
    "of the parameter distributions in Data S1, so no etas and no residual",
    "error are encoded.",
    sep = " "
  )
  reference <- paste(
    "Arulraj T, Wang H, Emens LA, Santa-Maria CA, Popel AS. A",
    "transcriptome-informed QSP model of metastatic triple-negative breast",
    "cancer identifies predictive biomarkers for PD-1 inhibition. Sci Adv.",
    "2023;9(26):eadg0289. doi:10.1126/sciadv.adg0289. Model source code:",
    "Mendeley Data doi:10.17632/r46rk4vwdv.1 (QSP-mets).",
    sep = " "
  )
  vignette <- "Arulraj_2023_pembrolizumab_qsp"
  # States keep the SimBiology species names of Data S1 (q_<compartment>_<species>
  # amounts, c_<compartment>_<species> concentrations), plus the seeding switches
  # start_<met> and the reset-event arms arm_<compartment>_<species>.
  paper_specific_compartment_pattern <- "^(q|c|arm)_|^start_(Ln1|Ln2|other)$"

  units <- list(
    time = "unit_day",
    dosing = paste(
      "nmol (pembrolizumab into q_V_C_aPD1); unit doses at time 0 into the",
      "start_<met> and clone states of each metastasis, which the model scales",
      "and lags to the seeding event",
      sep = " "
    ),
    concentration = "nmol/L (pembrolizumab)"
  )
  dosing <- c(
    "q_V_C_aPD1",
    "start_Ln1",
    "start_Ln2",
    "start_other",
    "q_V_T_Ln1_C1",
    "q_V_T_Ln1_C2",
    "q_V_T_Ln1_C3",
    "q_V_T_Ln1_C4",
    "q_V_T_Ln1_C5",
    "q_V_T_Ln2_C1",
    "q_V_T_Ln2_C2",
    "q_V_T_Ln2_C3",
    "q_V_T_Ln2_C4",
    "q_V_T_Ln2_C5",
    "q_V_T_other_C1",
    "q_V_T_other_C2",
    "q_V_T_other_C3",
    "q_V_T_other_C4",
    "q_V_T_other_C5"
  )

  # One entry per ODE state: the Data S1 species description, its name and location,
  # and the unit of the state (amounts for q_*, concentrations or densities for c_*).
  paper_specific_parameters <- c(
    "apc0_t_ln1",
    "apc0_t_ln2",
    "apc0_t_other",
    "delay_ln1",
    "delay_ln2",
    "delay_other",
    "il12_50",
    "init_rules",
    "initial_met_diameter",
    "k_antigen2_deg",
    "k_antigen3_deg",
    "k_antigen4_deg",
    "k_antigen5_deg",
    "k_antigen6_deg",
    "k_antigen7_deg",
    "k_antigen8_deg",
    "k_c1_death_ln1",
    "k_c1_death_ln2",
    "k_c1_death_other",
    "k_c1_growth_ln1",
    "k_c1_growth_ln2",
    "k_c1_growth_other",
    "k_c1_therapy_ln1",
    "k_c1_therapy_ln2",
    "k_c1_therapy_other",
    "k_c2_death_ln1",
    "k_c2_death_ln2",
    "k_c2_death_other",
    "k_c2_growth",
    "k_c2_growth_ln1",
    "k_c2_growth_ln2",
    "k_c2_growth_other",
    "k_c2_therapy_ln1",
    "k_c2_therapy_ln2",
    "k_c2_therapy_other",
    "k_c3_death",
    "k_c3_death_ln1",
    "k_c3_death_ln2",
    "k_c3_death_other",
    "k_c3_growth",
    "k_c3_growth_ln1",
    "k_c3_growth_ln2",
    "k_c3_growth_other",
    "k_c3_therapy",
    "k_c3_therapy_ln1",
    "k_c3_therapy_ln2",
    "k_c3_therapy_other",
    "k_c4_death",
    "k_c4_death_ln1",
    "k_c4_death_ln2",
    "k_c4_death_other",
    "k_c4_growth",
    "k_c4_growth_ln1",
    "k_c4_growth_ln2",
    "k_c4_growth_other",
    "k_c4_therapy",
    "k_c4_therapy_ln1",
    "k_c4_therapy_ln2",
    "k_c4_therapy_other",
    "k_c5_death",
    "k_c5_death_ln1",
    "k_c5_death_ln2",
    "k_c5_death_other",
    "k_c5_growth",
    "k_c5_growth_ln1",
    "k_c5_growth_ln2",
    "k_c5_growth_other",
    "k_c5_therapy",
    "k_c5_therapy_ln1",
    "k_c5_therapy_ln2",
    "k_c5_therapy_other",
    "k_cl_actla4",
    "k_cl_apd1",
    "k_cl_apdl1",
    "k_epitope2_deg",
    "k_epitope3_deg",
    "k_epitope4_deg",
    "k_epitope5_deg",
    "k_epitope6_deg",
    "k_epitope7_deg",
    "k_epitope8_deg",
    "k_floor_arm",
    "k_floor_reset",
    "k_m1p2_tcr_off",
    "k_m1p2_tcr_on",
    "k_m1p2_tcr_p",
    "k_m1p3_tcr_off",
    "k_m1p3_tcr_on",
    "k_m1p3_tcr_p",
    "k_m1p4_tcr_off",
    "k_m1p4_tcr_on",
    "k_m1p4_tcr_p",
    "k_m1p5_tcr_off",
    "k_m1p5_tcr_on",
    "k_m1p5_tcr_p",
    "k_m1p6_tcr_off",
    "k_m1p6_tcr_on",
    "k_m1p6_tcr_p",
    "k_m1p7_tcr_off",
    "k_m1p7_tcr_on",
    "k_m1p7_tcr_p",
    "k_m1p8_tcr_off",
    "k_m1p8_tcr_on",
    "k_m1p8_tcr_p",
    "k_m2_pol_ln1",
    "k_m2_pol_ln2",
    "k_m2_pol_other",
    "k_mac_mig_ln1",
    "k_mac_mig_ln2",
    "k_mac_mig_other",
    "k_mdsc_mig_ln1",
    "k_mdsc_mig_ln2",
    "k_mdsc_mig_other",
    "k_p2_d1",
    "k_p2_on",
    "k_p2_up",
    "k_p3_d1",
    "k_p3_on",
    "k_p3_up",
    "k_p4_d1",
    "k_p4_on",
    "k_p4_up",
    "k_p5_d1",
    "k_p5_on",
    "k_p5_up",
    "k_p6_d1",
    "k_p6_on",
    "k_p6_up",
    "k_p7_d1",
    "k_p7_on",
    "k_p7_up",
    "k_p8_d1",
    "k_p8_on",
    "k_p8_up",
    "k_vas_deg",
    "k_xp2_deg",
    "k_xp3_deg",
    "k_xp4_deg",
    "k_xp5_deg",
    "k_xp6_deg",
    "k_xp7_deg",
    "k_xp8_deg",
    "n0_ln1",
    "n0_ln2",
    "n_costim_ln1",
    "n_costim_ln2",
    "n_il2_cd4_ln1",
    "n_il2_cd4_ln2",
    "n_il2_cd8_ln1",
    "n_il2_cd8_ln2",
    "n_m1p2_tcr",
    "n_m1p3_tcr",
    "n_m1p4_tcr",
    "n_m1p5_tcr",
    "n_m1p6_tcr",
    "n_m1p7_tcr",
    "n_m1p8_tcr",
    "n_t2_clones",
    "n_t3_clones",
    "n_t4_clones",
    "n_t5_clones",
    "n_t6_clones",
    "n_t7_clones",
    "n_t8_clones",
    "ncells_c1",
    "ncells_c1_ln1",
    "ncells_c1_ln2",
    "ncells_c1_other",
    "ncells_c2",
    "ncells_c2_ln1",
    "ncells_c2_ln2",
    "ncells_c2_other",
    "ncells_c3",
    "ncells_c3_ln1",
    "ncells_c3_ln2",
    "ncells_c3_other",
    "ncells_c4",
    "ncells_c4_ln1",
    "ncells_c4_ln2",
    "ncells_c4_other",
    "ncells_c5",
    "ncells_c5_ln1",
    "ncells_c5_ln2",
    "ncells_c5_other",
    "p0_c3",
    "p0_c4",
    "p0_c5",
    "p1_c3",
    "p1_c4",
    "p1_c5",
    "p2_50",
    "p2_c1",
    "p2_c2",
    "p2_c3",
    "p2_c4",
    "p2_c5",
    "p3_50",
    "p3_c1",
    "p3_c2",
    "p3_c3",
    "p3_c4",
    "p3_c5",
    "p4_50",
    "p4_c1",
    "p4_c2",
    "p4_c3",
    "p4_c4",
    "p4_c5",
    "p5_50",
    "p5_c1",
    "p5_c2",
    "p5_c3",
    "p5_c4",
    "p5_c5",
    "p6_50",
    "p6_c1",
    "p6_c2",
    "p6_c3",
    "p6_c4",
    "p6_c5",
    "p7_50",
    "p7_c1",
    "p7_c2",
    "p7_c3",
    "p7_c4",
    "p7_c5",
    "p8_50",
    "p8_c1",
    "p8_c2",
    "p8_c3",
    "p8_c4",
    "p8_c5",
    "k_m1p2_tcr_nonsignal",
    "k_m1p3_tcr_nonsignal",
    "k_m1p4_tcr_nonsignal",
    "k_m1p5_tcr_nonsignal",
    "k_m1p6_tcr_nonsignal",
    "k_m1p7_tcr_nonsignal",
    "k_m1p8_tcr_nonsignal",
    "seeding",
    "start",
    "tcr_p2_total",
    "tcr_p3_total",
    "tcr_p4_total",
    "tcr_p5_total",
    "tcr_p6_total",
    "tcr_p7_total",
    "tcr_p8_total",
    "vol_a_e_ln1",
    "vol_a_e_ln2",
    "vol_a_e_other",
    "vol_a_s_ln1",
    "vol_a_s_ln2",
    "vol_a_s_other",
    "vol_syn_m_c_ln1",
    "vol_syn_m_c_ln2",
    "vol_syn_m_c_other",
    "vol_syn_t_apc_ln1",
    "vol_syn_t_apc_ln2",
    "vol_syn_t_c1_ln1",
    "vol_syn_t_c1_ln2",
    "vol_syn_t_c1_other",
    "vol_v_c",
    "vol_v_e_ln1",
    "vol_v_e_ln2",
    "vol_v_e_other",
    "vol_v_p",
    "k_m1p0_tcr_nonsignal",
    "k_m1p1_tcr_nonsignal",
    "unit_cell",
    "unit_day",
    "n_generations_tcr",
    "kexternalization_mhc"
  )

  compartmentData <- list(
    q_V_C_nT0 = list(
      analyte = "Naive CD4 T cells in the central compartment [Data S1 species V_C.nT0]",
      units = "unit_cell",
      specimen = "plasma",
      verified = TRUE
    ),
    q_V_C_T0 = list(
      analyte = "Tregs in the central compartment [Data S1 species V_C.T0]",
      units = "unit_cell",
      specimen = "plasma",
      verified = TRUE
    ),
    q_V_C_nT1 = list(
      analyte = "Naive CD8 T cells in the central compartment [Data S1 species V_C.nT1]",
      units = "unit_cell",
      specimen = "plasma",
      verified = TRUE
    ),
    q_V_C_T1 = list(
      analyte = "Cytotoxic T cells in the central compartment (specific to neo-antigen 1) [Data S1 species V_C.T1]",
      units = "unit_cell",
      specimen = "plasma",
      verified = TRUE
    ),
    q_V_C_T2 = list(
      analyte = "Cytotoxic T cells in the central compartment (specific to neo-antigen 2) [Data S1 species V_C.T2]",
      units = "unit_cell",
      specimen = "plasma",
      verified = TRUE
    ),
    q_V_C_T3 = list(
      analyte = "Cytotoxic T cells in the central compartment (specific to neo-antigen 3) [Data S1 species V_C.T3]",
      units = "unit_cell",
      specimen = "plasma",
      verified = TRUE
    ),
    q_V_C_T4 = list(
      analyte = "Cytotoxic T cells in the central compartment (specific to neo-antigen 4) [Data S1 species V_C.T4]",
      units = "unit_cell",
      specimen = "plasma",
      verified = TRUE
    ),
    q_V_C_T5 = list(
      analyte = "Cytotoxic T cells in the central compartment (specific to neo-antigen 5) [Data S1 species V_C.T5]",
      units = "unit_cell",
      specimen = "plasma",
      verified = TRUE
    ),
    q_V_C_T6 = list(
      analyte = "Cytotoxic T cells in the central compartment (specific to neo-antigen 6) [Data S1 species V_C.T6]",
      units = "unit_cell",
      specimen = "plasma",
      verified = TRUE
    ),
    q_V_C_T7 = list(
      analyte = "Cytotoxic T cells in the central compartment (specific to neo-antigen 7) [Data S1 species V_C.T7]",
      units = "unit_cell",
      specimen = "plasma",
      verified = TRUE
    ),
    q_V_C_T8 = list(
      analyte = "Cytotoxic T cells in the central compartment (specific to neo-antigen 8) [Data S1 species V_C.T8]",
      units = "unit_cell",
      specimen = "plasma",
      verified = TRUE
    ),
    q_V_C_aPD1 = list(
      analyte = "anti-PD1 antibody in central compartment [Data S1 species V_C.aPD1]",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    q_V_C_aPDL1 = list(
      analyte = "anti-PDL1 antibody in central compartment [Data S1 species V_C.aPDL1]",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    q_V_C_aCTLA4 = list(
      analyte = "anti-CTLA4 antibody in central compartment [Data S1 species V_C.aCTLA4]",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    q_V_C_Th = list(
      analyte = "helper T cells in the central compartment [Data S1 species V_C.Th]",
      units = "unit_cell",
      specimen = "plasma",
      verified = TRUE
    ),
    q_V_P_nT0 = list(
      analyte = "naive CD4 T cells in the peripheral compartment [Data S1 species V_P.nT0]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_P_T0 = list(
      analyte = "Tregs in the peripheral compartment [Data S1 species V_P.T0]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_P_nT1 = list(
      analyte = "naive CD8 T cells in the peripheral compartment [Data S1 species V_P.nT1]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_P_T1 = list(
      analyte = "Cytotoxic T cells in the peripheral compartment (specific to neo-antigen 1) [Data S1 species V_P.T1]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_P_T2 = list(
      analyte = "Cytotoxic T cells in the peripheral compartment (specific to neo-antigen 2) [Data S1 species V_P.T2]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_P_T3 = list(
      analyte = "Cytotoxic T cells in the peripheral compartment (specific to neo-antigen 3) [Data S1 species V_P.T3]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_P_T4 = list(
      analyte = "Cytotoxic T cells in the peripheral compartment (specific to neo-antigen 4) [Data S1 species V_P.T4]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_P_T5 = list(
      analyte = "Cytotoxic T cells in the peripheral compartment (specific to neo-antigen 5) [Data S1 species V_P.T5]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_P_T6 = list(
      analyte = "Cytotoxic T cells in the peripheral compartment (specific to neo-antigen 6) [Data S1 species V_P.T6]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_P_T7 = list(
      analyte = "Cytotoxic T cells in the peripheral compartment (specific to neo-antigen 7) [Data S1 species V_P.T7]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_P_T8 = list(
      analyte = "Cytotoxic T cells in the peripheral compartment (specific to neo-antigen 8) [Data S1 species V_P.T8]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_P_aPD1 = list(
      analyte = "anti-PD1 antibody in peripheral compartment [Data S1 species V_P.aPD1]",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_P_aPDL1 = list(
      analyte = "anti-PDL1 antibody in peripheral compartment [Data S1 species V_P.aPDL1]",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_P_aCTLA4 = list(
      analyte = "anti-CTLA4 antibody in peripheral compartment [Data S1 species V_P.aCTLA4]",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_P_Th = list(
      analyte = "helper T cells in the peripheral compartment [Data S1 species V_P.Th]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_T_C_x = list(
      analyte = "Dead cancer cells in the primary tumour compartment [Data S1 species V_T.C_x]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_T1_exh = list(
      analyte = "Exhausted CD8 effector T cells in primary tumor [Data S1 species V_T.T1_exh]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Th_exh = list(
      analyte = "Exhausted CD4 effector T cells in primary tumor [Data S1 species V_T.Th_exh]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_C1 = list(
      analyte = "cancer clone C1 cells in primary tumour [Data S1 species V_T.C1]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_C1 = list(
      analyte = "armed state of the reset event of V_T_C1",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_C2 = list(
      analyte = "cancer clone C2 cells in primary tumour [Data S1 species V_T.C2]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_C2 = list(
      analyte = "armed state of the reset event of V_T_C2",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_C3 = list(
      analyte = "cancer clone C3 cells in primary tumour [Data S1 species V_T.C3]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_C3 = list(
      analyte = "armed state of the reset event of V_T_C3",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_C4 = list(
      analyte = "cancer clone C4 cells in primary tumour [Data S1 species V_T.C4]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_C4 = list(
      analyte = "armed state of the reset event of V_T_C4",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_C5 = list(
      analyte = "cancer clone C5 cells in primary tumour [Data S1 species V_T.C5]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_C5 = list(
      analyte = "armed state of the reset event of V_T_C5",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_K = list(
      analyte = "Maximal tumor capacity (Desai 2006, PMID: 16489089) [Data S1 species V_T.K]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_K = list(
      analyte = "armed state of the reset event of V_T_K",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_c_vas = list(
      analyte = "Angiogenic factors [Data S1 species V_T.c_vas]",
      units = "ug",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_T0 = list(
      analyte = "Tregs in the tumor compartment [Data S1 species V_T.T0]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_T1 = list(
      analyte = "Cytotoxic T cells in the primary tumor compartment (specific to neo-antigen 1) [Data S1 species V_T.T1]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_T2 = list(
      analyte = "Cytotoxic T cells in the primary tumor compartment (specific to neo-antigen 2) [Data S1 species V_T.T2]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_T3 = list(
      analyte = "Cytotoxic T cells in the primary tumor compartment (specific to neo-antigen 3) [Data S1 species V_T.T3]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_T4 = list(
      analyte = "Cytotoxic T cells in the primary tumor compartment (specific to neo-antigen 4) [Data S1 species V_T.T4]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_T5 = list(
      analyte = "Cytotoxic T cells in the primary tumor compartment (specific to neo-antigen 5) [Data S1 species V_T.T5]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_T6 = list(
      analyte = "Cytotoxic T cells in the primary tumor compartment (specific to neo-antigen 6) [Data S1 species V_T.T6]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_T7 = list(
      analyte = "Cytotoxic T cells in the primary tumor compartment (specific to neo-antigen 7) [Data S1 species V_T.T7]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_T8 = list(
      analyte = "Cytotoxic T cells in the primary tumor compartment (specific to neo-antigen 8) [Data S1 species V_T.T8]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_APC = list(
      analyte = "naive antigen presenting cells in the primary tumour [Data S1 species V_T.APC]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_mAPC = list(
      analyte = "mature antigen presenting cells in the primary tumour [Data S1 species V_T.mAPC]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_c = list(
      analyte = "maturation cytokines in the primary tumour compartment [Data S1 species V_T.c]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_P0 = list(
      analyte = "free antigen (P0) in the primary tumor compartment [Data S1 species V_T.P0]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_P1 = list(
      analyte = "free antigen (P1) in the primary tumor compartment [Data S1 species V_T.P1]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_P2 = list(
      analyte = "free antigen (P2) in the primary tumor compartment [Data S1 species V_T.P2]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_P3 = list(
      analyte = "free antigen (P3) in the primary tumor compartment [Data S1 species V_T.P3]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_P4 = list(
      analyte = "free antigen (P4) in the primary tumor compartment [Data S1 species V_T.P4]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_P5 = list(
      analyte = "free antigen (P5) in the primary tumor compartment [Data S1 species V_T.P5]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_P6 = list(
      analyte = "free antigen (P6) in the primary tumor compartment [Data S1 species V_T.P6]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_P7 = list(
      analyte = "free antigen (P7) in the primary tumor compartment [Data S1 species V_T.P7]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_P8 = list(
      analyte = "free antigen (P8) in the primary tumor compartment [Data S1 species V_T.P8]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_aPD1 = list(
      analyte = "anti-PD1 antibody in primary tumour compartment [Data S1 species V_T.aPD1]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_aPDL1 = list(
      analyte = "anti-PDL1 antibody in primary tumour compartment [Data S1 species V_T.aPDL1]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_aCTLA4 = list(
      analyte = "anti-CTLA4 antibody in primary tumour compartment [Data S1 species V_T.aCTLA4]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Th = list(
      analyte = "helper T cells in the primary tumor compartment [Data S1 species V_T.Th]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_TGFb = list(
      analyte = "TGFb in the primary tumor comparment [Data S1 species V_T.TGFb]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_IFNg = list(
      analyte = "IFNg in the primary tumor comparment [Data S1 species V_T.IFNg]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_MDSC = list(
      analyte = "MDSCs in theprimary tumour compartment [Data S1 species V_T.MDSC]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_NO = list(
      analyte = "NO in the primary tumor compartment [Data S1 species V_T.NO]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_ArgI = list(
      analyte = "Arg I in the primary tumor compartment [Data S1 species V_T.ArgI]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_CCL2 = list(
      analyte = "CCL2 in the primary tumor compartment [Data S1 species V_T.CCL2]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Mac_M1 = list(
      analyte = "M1 macrophages in the primary tumor compartment [Data S1 species V_T.Mac_M1]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Mac_M2 = list(
      analyte = "M2 macrophages in the primary tumor compartment [Data S1 species V_T.Mac_M2]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_IL12 = list(
      analyte = "IL-12 in the primary tumor compartment [Data S1 species V_T.IL12]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_IL10 = list(
      analyte = "IL-10 in the primary tumor compartment [Data S1 species V_T.IL10]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_C_x = list(
      analyte = "Dead cancer cells in the lung metastases compartment 1 [Data S1 species V_T_Ln1.C_x]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_T1_exh = list(
      analyte = "Exhausted CD8 effector T cells in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.T1_exh]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_Th_exh = list(
      analyte = "Exhausted CD4 effector T cells in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.Th_exh]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_C1 = list(
      analyte = "cancer clone C1 cells in lung metastatic tumor 1 [Data S1 species V_T_Ln1.C1]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_Ln1_C1 = list(
      analyte = "armed state of the reset event of V_T_Ln1_C1",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_Ln1_C2 = list(
      analyte = "cancer clone C2 cells in lung metastatic tumor 1 [Data S1 species V_T_Ln1.C2]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_Ln1_C2 = list(
      analyte = "armed state of the reset event of V_T_Ln1_C2",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_Ln1_C3 = list(
      analyte = "cancer clone C3 cells in lung metastatic tumor 1 [Data S1 species V_T_Ln1.C3]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_Ln1_C3 = list(
      analyte = "armed state of the reset event of V_T_Ln1_C3",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_Ln1_C4 = list(
      analyte = "cancer clone C4 cells in lung metastatic tumor 1 [Data S1 species V_T_Ln1.C4]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_Ln1_C4 = list(
      analyte = "armed state of the reset event of V_T_Ln1_C4",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_Ln1_C5 = list(
      analyte = "cancer clones C5 cells in lung metastatic tumor 1 [Data S1 species V_T_Ln1.C5]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_Ln1_C5 = list(
      analyte = "armed state of the reset event of V_T_Ln1_C5",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_Ln1_K = list(
      analyte = "Maximal tumor capacity (Desai 2006, PMID: 16489089) [Data S1 species V_T_Ln1.K]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_Ln1_K = list(
      analyte = "armed state of the reset event of V_T_Ln1_K",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_Ln1_c_vas = list(
      analyte = "Angiogenic factors [Data S1 species V_T_Ln1.c_vas]",
      units = "ug",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_T0 = list(
      analyte = "Tregs in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.T0]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_T1 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 1 (specific to neo-antigen 1) [Data S1 species V_T_Ln1.T1]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_T2 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 1 (specific to neo-antigen 2) [Data S1 species V_T_Ln1.T2]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_T3 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 1 (specific to neo-antigen 3) [Data S1 species V_T_Ln1.T3]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_T4 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 1 (specific to neo-antigen 4) [Data S1 species V_T_Ln1.T4]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_T5 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 1 (specific to neo-antigen 5) [Data S1 species V_T_Ln1.T5]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_T6 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 1 (specific to neo-antigen 6) [Data S1 species V_T_Ln1.T6]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_T7 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 1 (specific to neo-antigen 7) [Data S1 species V_T_Ln1.T7]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_T8 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 1 (specific to neo-antigen 8) [Data S1 species V_T_Ln1.T8]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_APC = list(
      analyte = "naive antigen presenting cells in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.APC]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_mAPC = list(
      analyte = "mature antigen presenting cells in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.mAPC]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_c = list(
      analyte = "maturation cytokines in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.c]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_P0 = list(
      analyte = "free antigen (P0) in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.P0]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_P1 = list(
      analyte = "free antigen (P1) in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.P1]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_P2 = list(
      analyte = "free antigen (P2) in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.P2]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_P3 = list(
      analyte = "free antigen (P3) in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.P3]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_P4 = list(
      analyte = "free antigen (P4) in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.P4]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_P5 = list(
      analyte = "free antigen (P5) in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.P5]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_P6 = list(
      analyte = "free antigen (P6) in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.P6]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_P7 = list(
      analyte = "free antigen (P7) in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.P7]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_P8 = list(
      analyte = "free antigen (P8) in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.P8]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_aPD1 = list(
      analyte = "anti-PD1 antibody in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.aPD1]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_aPDL1 = list(
      analyte = "anti-PDL1 antibody in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.aPDL1]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_aCTLA4 = list(
      analyte = "anti-CTLA4 antibody in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.aCTLA4]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_Th = list(
      analyte = "helper T cells in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.Th]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_TGFb = list(
      analyte = "TGFb in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.TGFb]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_IFNg = list(
      analyte = "IFNg in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.IFNg]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_MDSC = list(
      analyte = "MDSCs in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.MDSC]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_NO = list(
      analyte = "NO in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.NO]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_ArgI = list(
      analyte = "Arg I in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.ArgI]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_CCL2 = list(
      analyte = "CCL2 in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.CCL2]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_Mac_M1 = list(
      analyte = "M1 macrophages in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.Mac_M1]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_Mac_M2 = list(
      analyte = "M2 macrophages in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.Mac_M2]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_IL12 = list(
      analyte = "IL-12 in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.IL12]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln1_IL10 = list(
      analyte = "IL-10 in the lung metastatic tumor compartment 1 [Data S1 species V_T_Ln1.IL10]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_C_x = list(
      analyte = "Dead cancer cells in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.C_x]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_T1_exh = list(
      analyte = "Exhausted CD8 effector T cells in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.T1_exh]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_Th_exh = list(
      analyte = "Exhausted CD4 effector T cells in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.Th_exh]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_C1 = list(
      analyte = "cancer clone C1 cells in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.C1]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_Ln2_C1 = list(
      analyte = "armed state of the reset event of V_T_Ln2_C1",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_Ln2_C2 = list(
      analyte = "cancer clone C2 cells in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.C2]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_Ln2_C2 = list(
      analyte = "armed state of the reset event of V_T_Ln2_C2",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_Ln2_C3 = list(
      analyte = "cancer clone C3 cells in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.C3]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_Ln2_C3 = list(
      analyte = "armed state of the reset event of V_T_Ln2_C3",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_Ln2_C4 = list(
      analyte = "cancer clone C4 cells in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.C4]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_Ln2_C4 = list(
      analyte = "armed state of the reset event of V_T_Ln2_C4",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_Ln2_C5 = list(
      analyte = "cancer clone C5 cells in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.C5]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_Ln2_C5 = list(
      analyte = "armed state of the reset event of V_T_Ln2_C5",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_Ln2_K = list(
      analyte = "Maximal tumor capacity (Desai 2006, PMID: 16489089) [Data S1 species V_T_Ln2.K]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_Ln2_K = list(
      analyte = "armed state of the reset event of V_T_Ln2_K",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_Ln2_c_vas = list(
      analyte = "Angiogenic factors [Data S1 species V_T_Ln2.c_vas]",
      units = "ug",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_T0 = list(
      analyte = "Tregs in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.T0]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_T1 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 2 (specific to neo-antigen 1) [Data S1 species V_T_Ln2.T1]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_T2 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 2 (specific to neo-antigen 2) [Data S1 species V_T_Ln2.T2]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_T3 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 2 (specific to neo-antigen 3) [Data S1 species V_T_Ln2.T3]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_T4 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 2 (specific to neo-antigen 4) [Data S1 species V_T_Ln2.T4]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_T5 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 2 (specific to neo-antigen 5) [Data S1 species V_T_Ln2.T5]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_T6 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 2 (specific to neo-antigen 6) [Data S1 species V_T_Ln2.T6]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_T7 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 2 (specific to neo-antigen 7) [Data S1 species V_T_Ln2.T7]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_T8 = list(
      analyte = "Cytotoxic T cells in the lung metastatic tumor compartment 2 (specific to neo-antigen 8) [Data S1 species V_T_Ln2.T8]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_APC = list(
      analyte = "naive antigen presenting cells in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.APC]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_mAPC = list(
      analyte = "mature antigen presenting cells in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.mAPC]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_c = list(
      analyte = "maturation cytokines in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.c]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_P0 = list(
      analyte = "free antigen (P0) in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.P0]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_P1 = list(
      analyte = "free antigen (P1) in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.P1]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_P2 = list(
      analyte = "free antigen (P2) in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.P2]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_P3 = list(
      analyte = "free antigen (P3) in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.P3]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_P4 = list(
      analyte = "free antigen (P4) in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.P4]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_P5 = list(
      analyte = "free antigen (P5) in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.P5]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_P6 = list(
      analyte = "free antigen (P6) in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.P6]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_P7 = list(
      analyte = "free antigen (P7) in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.P7]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_P8 = list(
      analyte = "free antigen (P8) in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.P8]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_aPD1 = list(
      analyte = "anti-PD1 antibody in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.aPD1]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_aPDL1 = list(
      analyte = "anti-PDL1 antibody in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.aPDL1]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_aCTLA4 = list(
      analyte = "anti-CTLA4 antibody in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.aCTLA4]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_Th = list(
      analyte = "helper T cells in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.Th]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_TGFb = list(
      analyte = "TGFb in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.TGFb]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_IFNg = list(
      analyte = "IFNg in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.IFNg]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_MDSC = list(
      analyte = "MDSCs in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.MDSC]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_NO = list(
      analyte = "NO in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.NO]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_ArgI = list(
      analyte = "Arg I in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.ArgI]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_CCL2 = list(
      analyte = "CCL2 in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.CCL2]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_Mac_M1 = list(
      analyte = "M1 macrophages in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.Mac_M1]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_Mac_M2 = list(
      analyte = "M2 macrophages in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.Mac_M2]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_IL12 = list(
      analyte = "IL-12 in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.IL12]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Ln2_IL10 = list(
      analyte = "IL-10 in the lung metastatic tumor compartment 2 [Data S1 species V_T_Ln2.IL10]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_C_x = list(
      analyte = "Dead cancer cells in the other metastatic tumor compartment [Data S1 species V_T_other.C_x]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_T1_exh = list(
      analyte = "Exhausted CD8 effector T cells in the other metastatic tumor compartment [Data S1 species V_T_other.T1_exh]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_Th_exh = list(
      analyte = "Exhausted CD4 effector T cells in the other metastatic tumor compartment [Data S1 species V_T_other.Th_exh]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_C1 = list(
      analyte = "cancer clone C1 cells in the other metastatic tumor compartment [Data S1 species V_T_other.C1]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_other_C1 = list(
      analyte = "armed state of the reset event of V_T_other_C1",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_other_C2 = list(
      analyte = "cancer clone C2 cells in the other metastatic tumor compartment [Data S1 species V_T_other.C2]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_other_C2 = list(
      analyte = "armed state of the reset event of V_T_other_C2",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_other_C3 = list(
      analyte = "cancer clone C3 cells in the other metastatic tumor compartment [Data S1 species V_T_other.C3]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_other_C3 = list(
      analyte = "armed state of the reset event of V_T_other_C3",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_other_C4 = list(
      analyte = "cancer clone C4 cells in the other metastatic tumor compartment [Data S1 species V_T_other.C4]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_other_C4 = list(
      analyte = "armed state of the reset event of V_T_other_C4",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_other_C5 = list(
      analyte = "cancer clone C5 cells in the other metastatic tumor compartment [Data S1 species V_T_other.C5]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_other_C5 = list(
      analyte = "armed state of the reset event of V_T_other_C5",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_other_K = list(
      analyte = "Maximal tumor capacity (Desai 2006, PMID: 16489089) [Data S1 species V_T_other.K]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    arm_V_T_other_K = list(
      analyte = "armed state of the reset event of V_T_other_K",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_V_T_other_c_vas = list(
      analyte = "Angiogenic factors [Data S1 species V_T_other.c_vas]",
      units = "ug",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_T0 = list(
      analyte = "Tregs in the other metastatic tumor compartment [Data S1 species V_T_other.T0]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_T1 = list(
      analyte = "Cytotoxic T cells in the other metastatic tumor compartment (specific to neo-antigen 1) [Data S1 species V_T_other.T1]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_T2 = list(
      analyte = "Cytotoxic T cells in the other metastatic tumor compartment (specific to neo-antigen 2) [Data S1 species V_T_other.T2]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_T3 = list(
      analyte = "Cytotoxic T cells in the other metastatic tumor compartment (specific to neo-antigen 3) [Data S1 species V_T_other.T3]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_T4 = list(
      analyte = "Cytotoxic T cells in the other metastatic tumor compartment (specific to neo-antigen 4) [Data S1 species V_T_other.T4]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_T5 = list(
      analyte = "Cytotoxic T cells in the other metastatic tumor compartment (specific to neo-antigen 5) [Data S1 species V_T_other.T5]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_T6 = list(
      analyte = "Cytotoxic T cells in the other metastatic tumor compartment (specific to neo-antigen 6) [Data S1 species V_T_other.T6]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_T7 = list(
      analyte = "Cytotoxic T cells in the other metastatic tumor compartment (specific to neo-antigen 7) [Data S1 species V_T_other.T7]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_T8 = list(
      analyte = "Cytotoxic T cells in the other metastatic tumor compartment (specific to neo-antigen 8) [Data S1 species V_T_other.T8]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_APC = list(
      analyte = "naive antigen presenting cells in the other metastatic tumor compartment [Data S1 species V_T_other.APC]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_mAPC = list(
      analyte = "mature antigen presenting cells in the other metastatic tumor compartment [Data S1 species V_T_other.mAPC]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_c = list(
      analyte = "maturation cytokines in the other metastatic tumor compartment [Data S1 species V_T_other.c]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_P0 = list(
      analyte = "free antigen (P0) in the other metastatic tumor compartment [Data S1 species V_T_other.P0]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_P1 = list(
      analyte = "free antigen (P1) in the other metastatic tumor compartment [Data S1 species V_T_other.P1]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_P2 = list(
      analyte = "free antigen (P2) in the other metastatic tumor compartment [Data S1 species V_T_other.P2]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_P3 = list(
      analyte = "free antigen (P3) in the other metastatic tumor compartment [Data S1 species V_T_other.P3]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_P4 = list(
      analyte = "free antigen (P4) in the other metastatic tumor compartment [Data S1 species V_T_other.P4]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_P5 = list(
      analyte = "free antigen (P5) in the other metastatic tumor compartment [Data S1 species V_T_other.P5]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_P6 = list(
      analyte = "free antigen (P6) in the other metastatic tumor compartment [Data S1 species V_T_other.P6]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_P7 = list(
      analyte = "free antigen (P7) in the other metastatic tumor compartment [Data S1 species V_T_other.P7]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_P8 = list(
      analyte = "free antigen (P8) in the other metastatic tumor compartment [Data S1 species V_T_other.P8]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_aPD1 = list(
      analyte = "anti-PD1 antibody in the other metastatic tumor compartment [Data S1 species V_T_other.aPD1]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_aPDL1 = list(
      analyte = "anti-PDL1 antibody in the other metastatic tumor compartment [Data S1 species V_T_other.aPDL1]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_aCTLA4 = list(
      analyte = "anti-CTLA4 antibody in the other metastatic tumor compartment [Data S1 species V_T_other.aCTLA4]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_Th = list(
      analyte = "helper T cells in the other metastatic tumor compartment [Data S1 species V_T_other.Th]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_TGFb = list(
      analyte = "TGFb in the other metastatic tumor compartment [Data S1 species V_T_other.TGFb]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_IFNg = list(
      analyte = "IFNg in the other metastatic tumor compartment [Data S1 species V_T_other.IFNg]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_MDSC = list(
      analyte = "MDSCs in the other metastatic tumor compartment [Data S1 species V_T_other.MDSC]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_NO = list(
      analyte = "NO in the other metastatic tumor compartment [Data S1 species V_T_other.NO]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_ArgI = list(
      analyte = "Arg I in the other metastatic tumor compartment [Data S1 species V_T_other.ArgI]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_CCL2 = list(
      analyte = "CCL2 in the other metastatic tumor compartment [Data S1 species V_T_other.CCL2]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_Mac_M1 = list(
      analyte = "M1 macrophages in the other metastatic tumor compartment [Data S1 species V_T_other.Mac_M1]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_Mac_M2 = list(
      analyte = "M2 macrophages in the other metastatic tumor compartment [Data S1 species V_T_other.Mac_M2]",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_IL12 = list(
      analyte = "IL-12 in the other metastatic tumor compartment [Data S1 species V_T_other.IL12]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_other_IL10 = list(
      analyte = "IL-10 in the other metastatic tumor compartment [Data S1 species V_T_other.IL10]",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_LN_nT0 = list(
      analyte = "naive CD4 cells in the lymph node draining primary tumor [Data S1 species V_LN.nT0]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_aT0 = list(
      analyte = "activated Tregs in the lymph node draining primary tumor [Data S1 species V_LN.aT0]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_T0 = list(
      analyte = "Tregs in the lymph node draining primary tumor [Data S1 species V_LN.T0]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_IL2 = list(
      analyte = "IL2 in the lymph node compartment draining primary tumor [Data S1 species V_LN.IL2]",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_nT1 = list(
      analyte = "naive CD8 T cells in the lymph node draining primary tumor [Data S1 species V_LN.nT1]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_aT1 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 1) [Data S1 species V_LN.aT1]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_T1 = list(
      analyte = "cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 1) [Data S1 species V_LN.T1]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_aT2 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 2) [Data S1 species V_LN.aT2]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_T2 = list(
      analyte = "cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 2) [Data S1 species V_LN.T2]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_aT3 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 3) [Data S1 species V_LN.aT3]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_T3 = list(
      analyte = "cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 3) [Data S1 species V_LN.T3]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_aT4 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 4) [Data S1 species V_LN.aT4]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_T4 = list(
      analyte = "cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 4) [Data S1 species V_LN.T4]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_aT5 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 5) [Data S1 species V_LN.aT5]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_T5 = list(
      analyte = "cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 5) [Data S1 species V_LN.T5]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_aT6 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 6) [Data S1 species V_LN.aT6]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_T6 = list(
      analyte = "cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 6) [Data S1 species V_LN.T6]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_aT7 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 7) [Data S1 species V_LN.aT7]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_T7 = list(
      analyte = "cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 7) [Data S1 species V_LN.T7]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_aT8 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 8) [Data S1 species V_LN.aT8]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_T8 = list(
      analyte = "cytotoxic T cells in the lymph node draining primary tumor (specific to neo-antigen 8) [Data S1 species V_LN.T8]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_mAPC = list(
      analyte = "mature antigen presenting cells in the lymph node draining primary tumor [Data S1 species V_LN.mAPC]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_APC = list(
      analyte = "naive antigen presenting cells in the lymph node draining primary tumor [Data S1 species V_LN.APC]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_aPD1 = list(
      analyte = "anti-PD1 antibody in lymph node draining primary tumor [Data S1 species V_LN.aPD1]",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_aPDL1 = list(
      analyte = "anti-PDL1 antibody in lymph node draining primary tumor [Data S1 species V_LN.aPDL1]",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_aCTLA4 = list(
      analyte = "anti-CTLA4 antibody in lymph node draining primary tumor [Data S1 species V_LN.aCTLA4]",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_aTh = list(
      analyte = "activated helper T cells in the lymph node draining primary tumor [Data S1 species V_LN.aTh]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Th = list(
      analyte = "helper T cells in the lymph node draining primary tumor [Data S1 species V_LN.Th]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_nT0 = list(
      analyte = "naive CD4 T cells in the lymph node draining lung metastases [Data S1 species V_LN_Ln1.nT0]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_aT0 = list(
      analyte = "activated Tregs in the lymph node draining lung metastases [Data S1 species V_LN_Ln1.aT0]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_T0 = list(
      analyte = "Tregs in the lymph node draining lung metastases [Data S1 species V_LN_Ln1.T0]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_IL2 = list(
      analyte = "IL2 in the lymph node draining lung metastases [Data S1 species V_LN_Ln1.IL2]",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_nT1 = list(
      analyte = "naive CD8 T cells in the lymph node draining lung metastases [Data S1 species V_LN_Ln1.nT1]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_aT1 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 1) [Data S1 species V_LN_Ln1.aT1]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_T1 = list(
      analyte = "cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 1) [Data S1 species V_LN_Ln1.T1]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_aT2 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 2) [Data S1 species V_LN_Ln1.aT2]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_T2 = list(
      analyte = "cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 2) [Data S1 species V_LN_Ln1.T2]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_aT3 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 3) [Data S1 species V_LN_Ln1.aT3]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_T3 = list(
      analyte = "cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 3) [Data S1 species V_LN_Ln1.T3]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_aT4 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 4) [Data S1 species V_LN_Ln1.aT4]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_T4 = list(
      analyte = "cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 4) [Data S1 species V_LN_Ln1.T4]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_aT5 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 5) [Data S1 species V_LN_Ln1.aT5]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_T5 = list(
      analyte = "cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 5) [Data S1 species V_LN_Ln1.T5]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_aT6 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 6) [Data S1 species V_LN_Ln1.aT6]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_T6 = list(
      analyte = "cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 6) [Data S1 species V_LN_Ln1.T6]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_aT7 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 7) [Data S1 species V_LN_Ln1.aT7]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_T7 = list(
      analyte = "cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 7) [Data S1 species V_LN_Ln1.T7]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_aT8 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 8) [Data S1 species V_LN_Ln1.aT8]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_T8 = list(
      analyte = "cytotoxic T cells in the lymph node draining lung metastases (specific to neo-antigen 8) [Data S1 species V_LN_Ln1.T8]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_mAPC_Ln1 = list(
      analyte = "mature antigen presenting cells in the lymph node draining lung metastases (from lung metastatic tumor 1) [Data S1 species V_LN_Ln1.mAPC_Ln1]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_mAPC_Ln2 = list(
      analyte = "mature antigen presenting cells in the lymph node draining lung metastases (from lung metastatic tumor 2) [Data S1 species V_LN_Ln1.mAPC_Ln2]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_APC = list(
      analyte = "naive antigen presenting cells in the lymph node draining lung metastases [Data S1 species V_LN_Ln1.APC]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_aPD1 = list(
      analyte = "anti-PD1 antibody in lymph node draining lung metastases [Data S1 species V_LN_Ln1.aPD1]",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_aPDL1 = list(
      analyte = "anti-PDL1 antibody in lymph node draining lung metastases [Data S1 species V_LN_Ln1.aPDL1]",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_aCTLA4 = list(
      analyte = "anti-CTLA4 antibody in lymph node draining lung metastases [Data S1 species V_LN_Ln1.aCTLA4]",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_aTh = list(
      analyte = "activated helper T cells in the lymph node draining lung metastases [Data S1 species V_LN_Ln1.aTh]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln1_Th = list(
      analyte = "helper T cells in the lymph node draining lung metastases [Data S1 species V_LN_Ln1.Th]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_nT0 = list(
      analyte = "naive CD4 T cells in the lymph node draining other metastatic tumor [Data S1 species V_LN_Ln2.nT0]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_aT0 = list(
      analyte = "activated Tregs in the lymph node draining other metastatic tumor [Data S1 species V_LN_Ln2.aT0]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_T0 = list(
      analyte = "Tregs in the lymph node draining other metastatic tumor [Data S1 species V_LN_Ln2.T0]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_IL2 = list(
      analyte = "IL2 in the lymph node draining other metastatic tumor [Data S1 species V_LN_Ln2.IL2]",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_nT1 = list(
      analyte = "naive CD8 T cells in the lymph node draining other metastatic tumor [Data S1 species V_LN_Ln2.nT1]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_aT1 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 1) [Data S1 species V_LN_Ln2.aT1]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_T1 = list(
      analyte = "Cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 1) [Data S1 species V_LN_Ln2.T1]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_aT2 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 2) [Data S1 species V_LN_Ln2.aT2]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_T2 = list(
      analyte = "Cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 2) [Data S1 species V_LN_Ln2.T2]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_aT3 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 3) [Data S1 species V_LN_Ln2.aT3]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_T3 = list(
      analyte = "Cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 3) [Data S1 species V_LN_Ln2.T3]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_aT4 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 4) [Data S1 species V_LN_Ln2.aT4]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_T4 = list(
      analyte = "Cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 4) [Data S1 species V_LN_Ln2.T4]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_aT5 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 5) [Data S1 species V_LN_Ln2.aT5]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_T5 = list(
      analyte = "Cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 5) [Data S1 species V_LN_Ln2.T5]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_aT6 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 6) [Data S1 species V_LN_Ln2.aT6]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_T6 = list(
      analyte = "Cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 6) [Data S1 species V_LN_Ln2.T6]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_aT7 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 7) [Data S1 species V_LN_Ln2.aT7]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_T7 = list(
      analyte = "Cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 7) [Data S1 species V_LN_Ln2.T7]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_aT8 = list(
      analyte = "activated cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 8) [Data S1 species V_LN_Ln2.aT8]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_T8 = list(
      analyte = "Cytotoxic T cells in the lymph node draining other metastatic tumor (specific to neo-antigen 8) [Data S1 species V_LN_Ln2.T8]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_mAPC_other = list(
      analyte = "mature antigen presenting cells in the lymph node drainig other metastatic tumor [Data S1 species V_LN_Ln2.mAPC_other]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_APC = list(
      analyte = "naive antigen presenting cells in the lymph node darining other metastatic tumor [Data S1 species V_LN_Ln2.APC]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_aPD1 = list(
      analyte = "anti-PD1 antibody in lymph node draining other metastatic tumor [Data S1 species V_LN_Ln2.aPD1]",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_aPDL1 = list(
      analyte = "anti-PDL1 antibody in lymph node draining other metastatic tumor [Data S1 species V_LN_Ln2.aPDL1]",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_aCTLA4 = list(
      analyte = "anti-CTLA4 antibody in lymph node draining other metastatic tumor [Data S1 species V_LN_Ln2.aCTLA4]",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_aTh = list(
      analyte = "activated helper T cells in the lymph node draining other metastatic tumor [Data S1 species V_LN_Ln2.aTh]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_Ln2_Th = list(
      analyte = "helper T cells in the lymph node draining other metastatic tumor [Data S1 species V_LN_Ln2.Th]",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    c_V_e_P0 = list(
      analyte = "antigen P0 in the APC endosomes (in primary tumor) [Data S1 species V_e.P0]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_p0 = list(
      analyte = "epitope p0 in the APC endosomes (in primary tumor) [Data S1 species V_e.p0]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_P1 = list(
      analyte = "antigen P1 in the APC endosomes (in primary tumor) [Data S1 species V_e.P1]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_p1 = list(
      analyte = "epitope p1 in the APC endosomes (in primary tumor) [Data S1 species V_e.p1]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_P2 = list(
      analyte = "antigen P2 in the APC endosomes (in primary tumor) [Data S1 species V_e.P2]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_p2 = list(
      analyte = "epitope p2 in the APC endosomes (in primary tumor) [Data S1 species V_e.p2]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_P3 = list(
      analyte = "antigen P3 in the APC endosomes (in primary tumor) [Data S1 species V_e.P3]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_p3 = list(
      analyte = "epitope p3 in the APC endosomes (in primary tumor) [Data S1 species V_e.p3]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_P4 = list(
      analyte = "antigen P4 in the APC endosomes (in primary tumor) [Data S1 species V_e.P4]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_p4 = list(
      analyte = "epitope p4 in the APC endosomes (in primary tumor) [Data S1 species V_e.p4]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_P5 = list(
      analyte = "antigen P5 in the APC endosomes (in primary tumor) [Data S1 species V_e.P5]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_p5 = list(
      analyte = "epitope p5 in the APC endosomes (in primary tumor) [Data S1 species V_e.p5]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_P6 = list(
      analyte = "antigen P6 in the APC endosomes (in primary tumor) [Data S1 species V_e.P6]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_p6 = list(
      analyte = "epitope p6 in the APC endosomes (in primary tumor) [Data S1 species V_e.p6]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_P7 = list(
      analyte = "antigen P7 in the APC endosomes (in primary tumor) [Data S1 species V_e.P7]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_p7 = list(
      analyte = "epitope p7 in the APC endosomes (in primary tumor) [Data S1 species V_e.p7]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_P8 = list(
      analyte = "antigen P8 in the APC endosomes (in primary tumor) [Data S1 species V_e.P8]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_p8 = list(
      analyte = "epitope p8 in the APC endosomes (in primary tumor) [Data S1 species V_e.p8]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_M1 = list(
      analyte = "MHC per area on the endosomal surface (in primary tumor) [Data S1 species A_e.M1]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_M1p0 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (self-antigen in primary tumor) [Data S1 species A_e.M1p0]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_M1p1 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 1 in primary tumor) [Data S1 species A_e.M1p1]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_M1p2 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 2 in primary tumor) [Data S1 species A_e.M1p2]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_M1p3 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 3 in primary tumor) [Data S1 species A_e.M1p3]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_M1p4 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 4 in primary tumor) [Data S1 species A_e.M1p4]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_M1p5 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 5 in primary tumor) [Data S1 species A_e.M1p5]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_M1p6 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 6 in primary tumor) [Data S1 species A_e.M1p6]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_M1p7 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 7 in primary tumor) [Data S1 species A_e.M1p7]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_M1p8 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 8 in primary tumor) [Data S1 species A_e.M1p8]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_s_M1 = list(
      analyte = "MHC per area on the cell surface (in primary tumor) [Data S1 species A_s.M1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_M1p0 = list(
      analyte = "Antigen-MHC complex on the cell surface (self-antigen in primary tumor) [Data S1 species A_s.M1p0]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_M1p1 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 1 in primary tumor) [Data S1 species A_s.M1p1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_M1p2 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 2 in primary tumor) [Data S1 species A_s.M1p2]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_M1p3 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 3 in primary tumor) [Data S1 species A_s.M1p3]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_M1p4 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 4 in primary tumor) [Data S1 species A_s.M1p4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_M1p5 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 5 in primary tumor) [Data S1 species A_s.M1p5]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_M1p6 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 6 in primary tumor) [Data S1 species A_s.M1p6]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_M1p7 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 7 in primary tumor) [Data S1 species A_s.M1p7]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_M1p8 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 8 in primary tumor) [Data S1 species A_s.M1p8]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_V_e_Ln1_P0 = list(
      analyte = "antigen P0 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.P0]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_p0 = list(
      analyte = "epitope p0 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.p0]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_P1 = list(
      analyte = "antigen P1 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.P1]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_p1 = list(
      analyte = "epitope p1 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.p1]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_P2 = list(
      analyte = "antigen P2 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.P2]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_p2 = list(
      analyte = "epitope p2 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.p2]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_P3 = list(
      analyte = "antigen P3 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.P3]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_p3 = list(
      analyte = "epitope p3 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.p3]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_P4 = list(
      analyte = "antigen P4 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.P4]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_p4 = list(
      analyte = "epitope p4 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.p4]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_P5 = list(
      analyte = "antigen P5 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.P5]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_p5 = list(
      analyte = "epitope p5 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.p5]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_P6 = list(
      analyte = "antigen P6 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.P6]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_p6 = list(
      analyte = "epitope p6 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.p6]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_P7 = list(
      analyte = "antigen P7 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.P7]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_p7 = list(
      analyte = "epitope p7 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.p7]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_P8 = list(
      analyte = "antigen P8 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.P8]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln1_p8 = list(
      analyte = "epitope p8 in the APC endosomes (in lung metastatic tumor 1) [Data S1 species V_e_Ln1.p8]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln1_M1 = list(
      analyte = "MHC per area on the endosomal surface (in lung metastatic tumor 1) [Data S1 species A_e_Ln1.M1]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln1_M1p0 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (self-antigen in lung metastatic tumor 1) [Data S1 species A_e_Ln1.M1p0]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln1_M1p1 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 1 in lung metastatic tumor 1) [Data S1 species A_e_Ln1.M1p1]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln1_M1p2 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 2 in lung metastatic tumor 1) [Data S1 species A_e_Ln1.M1p2]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln1_M1p3 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 3 in lung metastatic tumor 1) [Data S1 species A_e_Ln1.M1p3]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln1_M1p4 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 4 in lung metastatic tumor 1) [Data S1 species A_e_Ln1.M1p4]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln1_M1p5 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 5 in lung metastatic tumor 1) [Data S1 species A_e_Ln1.M1p5]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln1_M1p6 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 6 in lung metastatic tumor 1) [Data S1 species A_e_Ln1.M1p6]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln1_M1p7 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 7 in lung metastatic tumor 1) [Data S1 species A_e_Ln1.M1p7]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln1_M1p8 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 8 in lung metastatic tumor 1) [Data S1 species A_e_Ln1.M1p8]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_s_Ln1_M1 = list(
      analyte = "MHC per area on the cell surface (in lung metastatic tumor 1) [Data S1 species A_s_Ln1.M1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln1_M1p0 = list(
      analyte = "Antigen-MHC complex on the cell surface (self-antigen in lung metastatic tumor 1) [Data S1 species A_s_Ln1.M1p0]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln1_M1p1 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 1 in lung metastatic tumor 1) [Data S1 species A_s_Ln1.M1p1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln1_M1p2 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 2 in lung metastatic tumor 1) [Data S1 species A_s_Ln1.M1p2]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln1_M1p3 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 3 in lung metastatic tumor 1) [Data S1 species A_s_Ln1.M1p3]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln1_M1p4 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 4 in lung metastatic tumor 1) [Data S1 species A_s_Ln1.M1p4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln1_M1p5 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 5 in lung metastatic tumor 1) [Data S1 species A_s_Ln1.M1p5]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln1_M1p6 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 6 in lung metastatic tumor 1) [Data S1 species A_s_Ln1.M1p6]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln1_M1p7 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 7 in lung metastatic tumor 1) [Data S1 species A_s_Ln1.M1p7]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln1_M1p8 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 8 in lung metastatic tumor 1) [Data S1 species A_s_Ln1.M1p8]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_V_e_Ln2_P0 = list(
      analyte = "antigen P0 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.P0]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_p0 = list(
      analyte = "epitope p0 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.p0]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_P1 = list(
      analyte = "antigen P1 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.P1]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_p1 = list(
      analyte = "epitope p1 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.p1]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_P2 = list(
      analyte = "antigen P2 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.P2]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_p2 = list(
      analyte = "epitope p2 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.p2]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_P3 = list(
      analyte = "antigen P3 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.P3]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_p3 = list(
      analyte = "epitope p3 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.p3]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_P4 = list(
      analyte = "antigen P4 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.P4]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_p4 = list(
      analyte = "epitope p4 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.p4]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_P5 = list(
      analyte = "antigen P5 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.P5]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_p5 = list(
      analyte = "epitope p5 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.p5]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_P6 = list(
      analyte = "antigen P6 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.P6]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_p6 = list(
      analyte = "epitope p6 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.p6]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_P7 = list(
      analyte = "antigen P7 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.P7]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_p7 = list(
      analyte = "epitope p7 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.p7]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_P8 = list(
      analyte = "antigen P8 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.P8]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_Ln2_p8 = list(
      analyte = "epitope p8 in the APC endosomes (in lung metastatic tumor 2) [Data S1 species V_e_Ln2.p8]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln2_M1 = list(
      analyte = "MHC per area on the endosomal surface (in lung metastatic tumor 2) [Data S1 species A_e_Ln2.M1]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln2_M1p0 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (self-antigen in lung metastatic tumor 2) [Data S1 species A_e_Ln2.M1p0]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln2_M1p1 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 1 in lung metastatic compartment 2) [Data S1 species A_e_Ln2.M1p1]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln2_M1p2 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 2 in lung metastatic compartment 2) [Data S1 species A_e_Ln2.M1p2]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln2_M1p3 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 3 in lung metastatic compartment 2) [Data S1 species A_e_Ln2.M1p3]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln2_M1p4 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 4 in lung metastatic compartment 2) [Data S1 species A_e_Ln2.M1p4]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln2_M1p5 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 5 in lung metastatic compartment 2) [Data S1 species A_e_Ln2.M1p5]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln2_M1p6 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 6 in lung metastatic compartment 2) [Data S1 species A_e_Ln2.M1p6]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln2_M1p7 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 7 in lung metastatic compartment 2) [Data S1 species A_e_Ln2.M1p7]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_Ln2_M1p8 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 8 in lung metastatic compartment 2) [Data S1 species A_e_Ln2.M1p8]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_s_Ln2_M1 = list(
      analyte = "MHC per area on the cell surface (in lung metastatic tumor 2) [Data S1 species A_s_Ln2.M1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln2_M1p0 = list(
      analyte = "Antigen-MHC complex on the cell surface (self-antigen in lung metastatic tumor 2) [Data S1 species A_s_Ln2.M1p0]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln2_M1p1 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 1 in lung metastatic tumor 2) [Data S1 species A_s_Ln2.M1p1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln2_M1p2 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 2 in lung metastatic tumor 2) [Data S1 species A_s_Ln2.M1p2]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln2_M1p3 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 3 in lung metastatic tumor 2) [Data S1 species A_s_Ln2.M1p3]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln2_M1p4 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 4 in lung metastatic tumor 2) [Data S1 species A_s_Ln2.M1p4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln2_M1p5 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 5 in lung metastatic tumor 2) [Data S1 species A_s_Ln2.M1p5]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln2_M1p6 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 6 in lung metastatic tumor 2) [Data S1 species A_s_Ln2.M1p6]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln2_M1p7 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 7 in lung metastatic tumor 2) [Data S1 species A_s_Ln2.M1p7]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_Ln2_M1p8 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 8 in lung metastatic tumor 2) [Data S1 species A_s_Ln2.M1p8]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_V_e_other_P0 = list(
      analyte = "antigen P0 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.P0]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_p0 = list(
      analyte = "epitope p0 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.p0]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_P1 = list(
      analyte = "antigen P1 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.P1]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_p1 = list(
      analyte = "epitope p1 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.p1]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_P2 = list(
      analyte = "antigen P2 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.P2]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_p2 = list(
      analyte = "epitope p2 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.p2]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_P3 = list(
      analyte = "antigen P3 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.P3]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_p3 = list(
      analyte = "epitope p3 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.p3]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_P4 = list(
      analyte = "antigen P4 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.P4]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_p4 = list(
      analyte = "epitope p4 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.p4]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_P5 = list(
      analyte = "antigen P5 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.P5]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_p5 = list(
      analyte = "epitope p5 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.p5]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_P6 = list(
      analyte = "antigen P6 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.P6]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_p6 = list(
      analyte = "epitope p6 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.p6]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_P7 = list(
      analyte = "antigen P7 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.P7]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_p7 = list(
      analyte = "epitope p7 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.p7]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_P8 = list(
      analyte = "antigen P8 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.P8]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_V_e_other_p8 = list(
      analyte = "epitope p8 in the APC endosomes (in other metastatic tumor) [Data S1 species V_e_other.p8]",
      units = "nmol/L",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_other_M1 = list(
      analyte = "MHC per area on the endosomal surface (in other metastatic tumor) [Data S1 species A_e_other.M1]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_other_M1p0 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (self-antigen in other metastatic tumor) [Data S1 species A_e_other.M1p0]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_other_M1p1 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 1 in other metastatic tumor) [Data S1 species A_e_other.M1p1]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_other_M1p2 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 2 in other metastatic tumor) [Data S1 species A_e_other.M1p2]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_other_M1p3 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 3 in other metastatic tumor) [Data S1 species A_e_other.M1p3]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_other_M1p4 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 4 in other metastatic tumor) [Data S1 species A_e_other.M1p4]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_other_M1p5 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 5 in other metastatic tumor) [Data S1 species A_e_other.M1p5]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_other_M1p6 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 6 in other metastatic tumor) [Data S1 species A_e_other.M1p6]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_other_M1p7 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 7 in other metastatic tumor) [Data S1 species A_e_other.M1p7]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_e_other_M1p8 = list(
      analyte = "Antigen-MHC complex on the endosomal surface (neo-antigen 8 in other metastatic tumor) [Data S1 species A_e_other.M1p8]",
      units = "molecule/um^2",
      specimen = "endosome",
      verified = TRUE
    ),
    c_A_s_other_M1 = list(
      analyte = "MHC per area on the cell surface (in other metastatic tumor) [Data S1 species A_s_other.M1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_other_M1p0 = list(
      analyte = "Antigen-MHC complex on the cell surface (self-antigen in other metastatic tumor) [Data S1 species A_s_other.M1p0]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_other_M1p1 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 1 in other metastatic tumor) [Data S1 species A_s_other.M1p1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_other_M1p2 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 2 in other metastatic tumor) [Data S1 species A_s_other.M1p2]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_other_M1p3 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 3 in other metastatic tumor) [Data S1 species A_s_other.M1p3]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_other_M1p4 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 4 in other metastatic tumor) [Data S1 species A_s_other.M1p4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_other_M1p5 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 5 in other metastatic tumor) [Data S1 species A_s_other.M1p5]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_other_M1p6 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 6 in other metastatic tumor) [Data S1 species A_s_other.M1p6]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_other_M1p7 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 7 in other metastatic tumor) [Data S1 species A_s_other.M1p7]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_A_s_other_M1p8 = list(
      analyte = "Antigen-MHC complex on the cell surface (neo-antigen 8 in other metastatic tumor) [Data S1 species A_s_other.M1p8]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_C1_PD1_PDL1 = list(
      analyte = "PD1-PDL1 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.PD1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_PD1_PDL2 = list(
      analyte = "PD1-PDL2 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.PD1_PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_PD1 = list(
      analyte = "PD1 (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_PDL1 = list(
      analyte = "PDL1 (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_PDL2 = list(
      analyte = "PDL2 (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_PD1_aPD1 = list(
      analyte = "PD1-aPD1 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.PD1_aPD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_PD1_aPD1_PD1 = list(
      analyte = "PD1-aPD1-PD1 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.PD1_aPD1_PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_PDL1_aPDL1 = list(
      analyte = "PDL1-aPDL1 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.PDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_PDL1_aPDL1_PDL1 = list(
      analyte = "PDL1-aPDL1-PDL1 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.PDL1_aPDL1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_TPDL1 = list(
      analyte = "PDL1 on T cell (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.TPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_TPDL1_aPDL1 = list(
      analyte = "TPDL1-aPDL1 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.TPDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_TPDL1_aPDL1_TPDL1 = list(
      analyte = "TPDL1-aPDL1-TPDL1 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.TPDL1_aPDL1_TPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CD28_CD80 = list(
      analyte = "CD28-CD80 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CD28_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CD28_CD80_CD28 = list(
      analyte = "CD28-CD80-CD28 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CD28_CD80_CD28]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CD28_CD86 = list(
      analyte = "CD28-CD86 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CD28_CD86]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CD80_CTLA4_CD80 = list(
      analyte = "CD80-CTLA4-CD80 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CD80_CTLA4_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CTLA4_CD80_CTLA4 = list(
      analyte = "CTLA4-CD80-CTLA4 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CTLA4_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CD80_CTLA4_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4-CD80-CTLA4 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CD80_CTLA4_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CD86_CTLA4 = list(
      analyte = "CD86-CTLA4 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CD86_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CD86_CTLA4_CD86 = list(
      analyte = "CD86-CTLA4-CD86 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CD86_CTLA4_CD86]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_PDL1_CD80 = list(
      analyte = "PDL1-CD80 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.PDL1_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_PDL1_CD80_CD28 = list(
      analyte = "PDL1-CD80-CD28 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.PDL1_CD80_CD28]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_PDL1_CD80_CTLA4 = list(
      analyte = "PDL1-CD80-CTLA4 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.PDL1_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CD28 = list(
      analyte = "CD28 (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CD28]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CTLA4 = list(
      analyte = "CTLA4 (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CD80 = list(
      analyte = "CD80 dimer (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CD80m = list(
      analyte = "CD80 monomer (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CD80m]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CD86 = list(
      analyte = "CD86 (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CD86]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CTLA4_aCTLA4 = list(
      analyte = "CTLA4-aCTLA4 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CTLA4_aCTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_CTLA4_aCTLA4_CTLA4 = list(
      analyte = "CTLA4-aCTLA4-CTLA4 complex (synapse between T cell and cancer cell in primary tumor) [Data S1 species syn_T_C1.CTLA4_aCTLA4_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_PD1_PDL1 = list(
      analyte = "PD1-PDL1 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.PD1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_PD1_PDL2 = list(
      analyte = "PD1-PDL2 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.PD1_PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_PD1 = list(
      analyte = "PD1 (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_PDL1 = list(
      analyte = "PDL1 (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_PDL2 = list(
      analyte = "PDL2 (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_PD1_aPD1 = list(
      analyte = "PD1-aPD1 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.PD1_aPD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_PD1_aPD1_PD1 = list(
      analyte = "PD1-aPD1-PD1 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.PD1_aPD1_PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_PDL1_aPDL1 = list(
      analyte = "PDL1-aPDL1 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.PDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_PDL1_aPDL1_PDL1 = list(
      analyte = "PDL1-aPDL1-PDL1 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.PDL1_aPDL1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_TPDL1 = list(
      analyte = "PDL1 on T cell (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.TPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_TPDL1_aPDL1 = list(
      analyte = "TPDL1-aPDL1 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.TPDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_TPDL1_aPDL1_TPDL1 = list(
      analyte = "TPDL1-aPDL1-TPDL1 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.TPDL1_aPDL1_TPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CD28_CD80 = list(
      analyte = "CD28-CD80 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CD28_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CD28_CD80_CD28 = list(
      analyte = "CD28-CD80-CD28 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CD28_CD80_CD28]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CD28_CD86 = list(
      analyte = "CD28-CD86 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CD28_CD86]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CD80_CTLA4_CD80 = list(
      analyte = "CD80-CTLA4-CD80 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CD80_CTLA4_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CTLA4_CD80_CTLA4 = list(
      analyte = "CTLA4-CD80-CTLA4 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CTLA4_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CD80_CTLA4_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4-CD80-CTLA4 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CD80_CTLA4_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CD86_CTLA4 = list(
      analyte = "CD86-CTLA4 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CD86_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CD86_CTLA4_CD86 = list(
      analyte = "CD86-CTLA4-CD86 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CD86_CTLA4_CD86]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_PDL1_CD80 = list(
      analyte = "PDL1-CD80 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.PDL1_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_PDL1_CD80_CD28 = list(
      analyte = "PDL1-CD80-CD28 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.PDL1_CD80_CD28]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_PDL1_CD80_CTLA4 = list(
      analyte = "PDL1-CD80-CTLA4 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.PDL1_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CD28 = list(
      analyte = "CD28 (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CD28]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CTLA4 = list(
      analyte = "CTLA4 (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CD80 = list(
      analyte = "CD80 dimer (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CD80m = list(
      analyte = "CD80 monomer (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CD80m]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CD86 = list(
      analyte = "CD86 (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CD86]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CTLA4_aCTLA4 = list(
      analyte = "CTLA4-aCTLA4 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CTLA4_aCTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln1_CTLA4_aCTLA4_CTLA4 = list(
      analyte = "CTLA4-aCTLA4-CTLA4 complex (synapse between T cell and cancer cell in lung metastatic tumor 1) [Data S1 species syn_T_C1_Ln1.CTLA4_aCTLA4_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_PD1_PDL1 = list(
      analyte = "PD1-PDL1 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.PD1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_PD1_PDL2 = list(
      analyte = "PD1-PDL2 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.PD1_PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_PD1 = list(
      analyte = "PD1 (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_PDL1 = list(
      analyte = "PDL1 (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_PDL2 = list(
      analyte = "PDL2 (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_PD1_aPD1 = list(
      analyte = "PD1-aPD1 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.PD1_aPD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_PD1_aPD1_PD1 = list(
      analyte = "PD1-aPD1-PD1 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.PD1_aPD1_PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_PDL1_aPDL1 = list(
      analyte = "PDL1-aPDL1 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.PDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_PDL1_aPDL1_PDL1 = list(
      analyte = "PDL1-aPDL1-PDL1 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.PDL1_aPDL1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_TPDL1 = list(
      analyte = "PDL1 on T cell (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.TPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_TPDL1_aPDL1 = list(
      analyte = "TPDL1-aPDL1 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.TPDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_TPDL1_aPDL1_TPDL1 = list(
      analyte = "TPDL1-aPDL1-TPDL1 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.TPDL1_aPDL1_TPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CD28_CD80 = list(
      analyte = "CD28-CD80 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CD28_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CD28_CD80_CD28 = list(
      analyte = "CD28-CD80-CD28 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CD28_CD80_CD28]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CD28_CD86 = list(
      analyte = "CD28-CD86 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CD28_CD86]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CD80_CTLA4_CD80 = list(
      analyte = "CD80-CTLA4-CD80 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CD80_CTLA4_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CTLA4_CD80_CTLA4 = list(
      analyte = "CTLA4-CD80-CTLA4 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CTLA4_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CD80_CTLA4_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4-CD80-CTLA4 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CD80_CTLA4_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CD86_CTLA4 = list(
      analyte = "CD86-CTLA4 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CD86_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CD86_CTLA4_CD86 = list(
      analyte = "CD86-CTLA4-CD86 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CD86_CTLA4_CD86]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_PDL1_CD80 = list(
      analyte = "PDL1-CD80 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.PDL1_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_PDL1_CD80_CD28 = list(
      analyte = "PDL1-CD80-CD28 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.PDL1_CD80_CD28]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_PDL1_CD80_CTLA4 = list(
      analyte = "PDL1-CD80-CTLA4 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.PDL1_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CD28 = list(
      analyte = "CD28 (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CD28]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CTLA4 = list(
      analyte = "CTLA4 (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CD80 = list(
      analyte = "CD80 dimer (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CD80m = list(
      analyte = "CD80 monomer (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CD80m]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CD86 = list(
      analyte = "CD86 (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CD86]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CTLA4_aCTLA4 = list(
      analyte = "CTLA4-aCTLA4 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CTLA4_aCTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_Ln2_CTLA4_aCTLA4_CTLA4 = list(
      analyte = "CTLA4-aCTLA4-CTLA4 complex (synapse between T cell and cancer cell in lung metastatic tumor 2) [Data S1 species syn_T_C1_Ln2.CTLA4_aCTLA4_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_PD1_PDL1 = list(
      analyte = "PD1-PDL1 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.PD1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_PD1_PDL2 = list(
      analyte = "PD1-PDL2 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.PD1_PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_PD1 = list(
      analyte = "PD1 (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_PDL1 = list(
      analyte = "PDL1 (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_PDL2 = list(
      analyte = "PDL2 (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_PD1_aPD1 = list(
      analyte = "PD1-aPD1 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.PD1_aPD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_PD1_aPD1_PD1 = list(
      analyte = "PD1-aPD1-PD1 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.PD1_aPD1_PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_PDL1_aPDL1 = list(
      analyte = "PDL1-aPDL1 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.PDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_PDL1_aPDL1_PDL1 = list(
      analyte = "PDL1-aPDL1-PDL1 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.PDL1_aPDL1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_TPDL1 = list(
      analyte = "PDL1 on T cell (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.TPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_TPDL1_aPDL1 = list(
      analyte = "TPDL1-aPDL1 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.TPDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_TPDL1_aPDL1_TPDL1 = list(
      analyte = "TPDL1-aPDL1-TPDL1 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.TPDL1_aPDL1_TPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CD28_CD80 = list(
      analyte = "CD28-CD80 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CD28_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CD28_CD80_CD28 = list(
      analyte = "CD28-CD80-CD28 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CD28_CD80_CD28]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CD28_CD86 = list(
      analyte = "CD28-CD86 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CD28_CD86]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CD80_CTLA4_CD80 = list(
      analyte = "CD80-CTLA4-CD80 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CD80_CTLA4_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CTLA4_CD80_CTLA4 = list(
      analyte = "CTLA4-CD80-CTLA4 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CTLA4_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CD80_CTLA4_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4-CD80-CTLA4 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CD80_CTLA4_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CD86_CTLA4 = list(
      analyte = "CD86-CTLA4 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CD86_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CD86_CTLA4_CD86 = list(
      analyte = "CD86-CTLA4-CD86 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CD86_CTLA4_CD86]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_PDL1_CD80 = list(
      analyte = "PDL1-CD80 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.PDL1_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_PDL1_CD80_CD28 = list(
      analyte = "PDL1-CD80-CD28 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.PDL1_CD80_CD28]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_PDL1_CD80_CTLA4 = list(
      analyte = "PDL1-CD80-CTLA4 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.PDL1_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CD28 = list(
      analyte = "CD28 (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CD28]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CTLA4 = list(
      analyte = "CTLA4 (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CD80 = list(
      analyte = "CD80 dimer (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CD80m = list(
      analyte = "CD80 monomer (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CD80m]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CD86 = list(
      analyte = "CD86 (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CD86]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CTLA4_aCTLA4 = list(
      analyte = "CTLA4-aCTLA4 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CTLA4_aCTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_C1_other_CTLA4_aCTLA4_CTLA4 = list(
      analyte = "CTLA4-aCTLA4-CTLA4 complex (synapse between T cell and cancer cell in other metastatic tumor) [Data S1 species syn_T_C1_other.CTLA4_aCTLA4_CTLA4]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_T_APC_PD1_PDL1 = list(
      analyte = "PD1-PDL1 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.PD1_PDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_PD1_PDL2 = list(
      analyte = "PD1-PDL2 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.PD1_PDL2]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_PD1 = list(
      analyte = "PD1 (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.PD1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_PDL1 = list(
      analyte = "PDL1 (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.PDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_PDL2 = list(
      analyte = "PDL2 (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.PDL2]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_PD1_aPD1 = list(
      analyte = "PD1-aPD1 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.PD1_aPD1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_PD1_aPD1_PD1 = list(
      analyte = "PD1-aPD1-PD1 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.PD1_aPD1_PD1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_PDL1_aPDL1 = list(
      analyte = "PDL1-aPDL1 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.PDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_PDL1_aPDL1_PDL1 = list(
      analyte = "PDL1-aPDL1-PDL1 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.PDL1_aPDL1_PDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_TPDL1 = list(
      analyte = "PDL1 on T cell (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.TPDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_TPDL1_aPDL1 = list(
      analyte = "TPDL1-aPDL1 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.TPDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_TPDL1_aPDL1_TPDL1 = list(
      analyte = "TPDL1-aPDL1-TPDL1 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.TPDL1_aPDL1_TPDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CD28_CD80 = list(
      analyte = "CD28-CD80 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CD28_CD80]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CD28_CD80_CD28 = list(
      analyte = "CD28-CD80-CD28 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CD28_CD80_CD28]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CD28_CD86 = list(
      analyte = "CD28-CD86 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CD28_CD86]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CD80_CTLA4_CD80 = list(
      analyte = "CD80-CTLA4-CD80 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CD80_CTLA4_CD80]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CTLA4_CD80_CTLA4 = list(
      analyte = "CTLA4-CD80-CTLA4 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CTLA4_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CD80_CTLA4_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4-CD80-CTLA4 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CD80_CTLA4_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CD86_CTLA4 = list(
      analyte = "CD86-CTLA4 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CD86_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CD86_CTLA4_CD86 = list(
      analyte = "CD86-CTLA4-CD86 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CD86_CTLA4_CD86]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_PDL1_CD80 = list(
      analyte = "PDL1-CD80 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.PDL1_CD80]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_PDL1_CD80_CD28 = list(
      analyte = "PDL1-CD80-CD28 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.PDL1_CD80_CD28]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_PDL1_CD80_CTLA4 = list(
      analyte = "PDL1-CD80-CTLA4 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.PDL1_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CD28 = list(
      analyte = "CD28 (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CD28]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CTLA4 = list(
      analyte = "CTLA4 (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CD80 = list(
      analyte = "CD80 dimer (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CD80]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CD80m = list(
      analyte = "CD80 monomer (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CD80m]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CD86 = list(
      analyte = "CD86 (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CD86]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CTLA4_aCTLA4 = list(
      analyte = "CTLA4-aCTLA4 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CTLA4_aCTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_CTLA4_aCTLA4_CTLA4 = list(
      analyte = "CTLA4-aCTLA4-CTLA4 complex (synapse between T cell and APC in LN draining primary tumor) [Data S1 species syn_T_APC.CTLA4_aCTLA4_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_PD1_PDL1 = list(
      analyte = "PD1-PDL1 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.PD1_PDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_PD1_PDL2 = list(
      analyte = "PD1-PDL2 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.PD1_PDL2]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_PD1 = list(
      analyte = "PD1 (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.PD1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_PDL1 = list(
      analyte = "PDL1 (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.PDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_PDL2 = list(
      analyte = "PDL2 (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.PDL2]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_PD1_aPD1 = list(
      analyte = "PD1-aPD1 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.PD1_aPD1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_PD1_aPD1_PD1 = list(
      analyte = "PD1-aPD1-PD1 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.PD1_aPD1_PD1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_PDL1_aPDL1 = list(
      analyte = "PDL1-aPDL1 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.PDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_PDL1_aPDL1_PDL1 = list(
      analyte = "PDL1-aPDL1-PDL1 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.PDL1_aPDL1_PDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_TPDL1 = list(
      analyte = "PDL1 on T cell (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.TPDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_TPDL1_aPDL1 = list(
      analyte = "TPDL1-aPDL1 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.TPDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_TPDL1_aPDL1_TPDL1 = list(
      analyte = "TPDL1-aPDL1-TPDL1 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.TPDL1_aPDL1_TPDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CD28_CD80 = list(
      analyte = "CD28-CD80 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CD28_CD80]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CD28_CD80_CD28 = list(
      analyte = "CD28-CD80-CD28 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CD28_CD80_CD28]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CD28_CD86 = list(
      analyte = "CD28-CD86 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CD28_CD86]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CD80_CTLA4_CD80 = list(
      analyte = "CD80-CTLA4-CD80 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CD80_CTLA4_CD80]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CTLA4_CD80_CTLA4 = list(
      analyte = "CTLA4-CD80-CTLA4 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CTLA4_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CD80_CTLA4_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4-CD80-CTLA4 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CD80_CTLA4_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CD86_CTLA4 = list(
      analyte = "CD86-CTLA4 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CD86_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CD86_CTLA4_CD86 = list(
      analyte = "CD86-CTLA4-CD86 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CD86_CTLA4_CD86]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_PDL1_CD80 = list(
      analyte = "PDL1-CD80 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.PDL1_CD80]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_PDL1_CD80_CD28 = list(
      analyte = "PDL1-CD80-CD28 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.PDL1_CD80_CD28]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_PDL1_CD80_CTLA4 = list(
      analyte = "PDL1-CD80-CTLA4 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.PDL1_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CD28 = list(
      analyte = "CD28 (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CD28]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CTLA4 = list(
      analyte = "CTLA4 (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CD80 = list(
      analyte = "CD80 dimer (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CD80]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CD80m = list(
      analyte = "CD80 monomer (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CD80m]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CD86 = list(
      analyte = "CD86 (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CD86]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CTLA4_aCTLA4 = list(
      analyte = "CTLA4-aCTLA4 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CTLA4_aCTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln1_CTLA4_aCTLA4_CTLA4 = list(
      analyte = "CTLA4-aCTLA4-CTLA4 complex (synapse between T cell and APC in LN draining lung metastases) [Data S1 species syn_T_APC_Ln1.CTLA4_aCTLA4_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_PD1_PDL1 = list(
      analyte = "PD1-PDL1 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.PD1_PDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_PD1_PDL2 = list(
      analyte = "PD1-PDL2 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.PD1_PDL2]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_PD1 = list(
      analyte = "PD1 (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.PD1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_PDL1 = list(
      analyte = "PDL1 (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.PDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_PDL2 = list(
      analyte = "PDL2 (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.PDL2]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_PD1_aPD1 = list(
      analyte = "PD1-aPD1 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.PD1_aPD1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_PD1_aPD1_PD1 = list(
      analyte = "PD1-aPD1-PD1 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.PD1_aPD1_PD1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_PDL1_aPDL1 = list(
      analyte = "PDL1-aPDL1 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.PDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_PDL1_aPDL1_PDL1 = list(
      analyte = "PDL1-aPDL1-PDL1 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.PDL1_aPDL1_PDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_TPDL1 = list(
      analyte = "PDL1 on T cell (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.TPDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_TPDL1_aPDL1 = list(
      analyte = "TPDL1-aPDL1 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.TPDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_TPDL1_aPDL1_TPDL1 = list(
      analyte = "TPDL1-aPDL1-TPDL1 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.TPDL1_aPDL1_TPDL1]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CD28_CD80 = list(
      analyte = "CD28-CD80 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CD28_CD80]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CD28_CD80_CD28 = list(
      analyte = "CD28-CD80-CD28 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CD28_CD80_CD28]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CD28_CD86 = list(
      analyte = "CD28-CD86 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CD28_CD86]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CD80_CTLA4_CD80 = list(
      analyte = "CD80-CTLA4-CD80 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CD80_CTLA4_CD80]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CTLA4_CD80_CTLA4 = list(
      analyte = "CTLA4-CD80-CTLA4 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CTLA4_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CD80_CTLA4_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4-CD80-CTLA4 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CD80_CTLA4_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CD86_CTLA4 = list(
      analyte = "CD86-CTLA4 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CD86_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CD86_CTLA4_CD86 = list(
      analyte = "CD86-CTLA4-CD86 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CD86_CTLA4_CD86]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_PDL1_CD80 = list(
      analyte = "PDL1-CD80 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.PDL1_CD80]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_PDL1_CD80_CD28 = list(
      analyte = "PDL1-CD80-CD28 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.PDL1_CD80_CD28]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_PDL1_CD80_CTLA4 = list(
      analyte = "PDL1-CD80-CTLA4 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.PDL1_CD80_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CD28 = list(
      analyte = "CD28 (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CD28]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CTLA4 = list(
      analyte = "CTLA4 (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CD80 = list(
      analyte = "CD80 dimer (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CD80]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CD80m = list(
      analyte = "CD80 monomer (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CD80m]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CD86 = list(
      analyte = "CD86 (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CD86]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CTLA4_aCTLA4 = list(
      analyte = "CTLA4-aCTLA4 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CTLA4_aCTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_T_APC_Ln2_CTLA4_aCTLA4_CTLA4 = list(
      analyte = "CTLA4-aCTLA4-CTLA4 complex (synapse between T cell and APC in LN draining other metastatic tumor) [Data S1 species syn_T_APC_Ln2.CTLA4_aCTLA4_CTLA4]",
      units = "molecule/um^2",
      specimen = "tissue",
      verified = TRUE
    ),
    c_syn_M_C_CD47 = list(
      analyte = "CD47 on cancer cell (synapse between macrophage and cancer cell in primary tumor) [Data S1 species syn_M_C.CD47]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_SIRPa = list(
      analyte = "SIRPa on macrophage (synapse between macrophage and cancer cell in primary tumor) [Data S1 species syn_M_C.SIRPa]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_CD47_SIRPa = list(
      analyte = "CD47-SIRPa complex (synapse between macrophage and cancer cell in primary tumor) [Data S1 species syn_M_C.CD47_SIRPa]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_PD1_PDL1 = list(
      analyte = "PD1-PDL1 complex (synapse between macrophage and cancer cell in primary tumor) [Data S1 species syn_M_C.PD1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_PD1_PDL2 = list(
      analyte = "PD1-PDL2 complex (synapse between macrophage and cancer cell in primary tumor) [Data S1 species syn_M_C.PD1_PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_PD1 = list(
      analyte = "PD1 (synapse between macrophage and cancer cell in primary tumor) [Data S1 species syn_M_C.PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_PDL1 = list(
      analyte = "PDL1 (synapse between macrophage and cancer cell in primary tumor) [Data S1 species syn_M_C.PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_PDL2 = list(
      analyte = "PDL2 (synapse between macrophage and cancer cell in primary tumor) [Data S1 species syn_M_C.PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_PD1_aPD1 = list(
      analyte = "PD1-aPD1 complex (synapse between macrophage and cancer cell in primary tumor) [Data S1 species syn_M_C.PD1_aPD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_PD1_aPD1_PD1 = list(
      analyte = "PD1-aPD1-PD1 complex (synapse between macrophage and cancer cell in primary tumor) [Data S1 species syn_M_C.PD1_aPD1_PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_PDL1_aPDL1 = list(
      analyte = "PDL1-aPDL1 complex (synapse between macrophage and cancer cell in primary tumor) [Data S1 species syn_M_C.PDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_PDL1_aPDL1_PDL1 = list(
      analyte = "PDL1-aPDL1-PDL1 complex (synapse between macrophage and cancer cell in primary tumor) [Data S1 species syn_M_C.PDL1_aPDL1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_PDL1_CD80 = list(
      analyte = "PDL1-CD80 complex (synapse between macrophage and cancer cell in primary tumor) [Data S1 species syn_M_C.PDL1_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_CD80 = list(
      analyte = "CD80 (synapse between macrophage and cancer cell in primary tumor) [Data S1 species syn_M_C.CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_CD80m = list(
      analyte = "CD80 monomer (synapse between macrophage and cancer cell in primary tumor) [Data S1 species syn_M_C.CD80m]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln1_CD47 = list(
      analyte = "CD47 on cancer cell (synapse between macrophage and cancer cell in lung metastatic tumor 1) [Data S1 species syn_M_C_Ln1.CD47]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln1_SIRPa = list(
      analyte = "SIRPa on macrophage (synapse between macrophage and cancer cell in lung metastatic tumor 1) [Data S1 species syn_M_C_Ln1.SIRPa]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln1_CD47_SIRPa = list(
      analyte = "CD47-SIRPa complex (synapse between macrophage and cancer cell in lung metastatic tumor 1) [Data S1 species syn_M_C_Ln1.CD47_SIRPa]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln1_PD1_PDL1 = list(
      analyte = "PD1-PDL1 complex (synapse between macrophage and cancer cell in lung metastatic tumor 1) [Data S1 species syn_M_C_Ln1.PD1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln1_PD1_PDL2 = list(
      analyte = "PD1-PDL2 complex (synapse between macrophage and cancer cell in lung metastatic tumor 1) [Data S1 species syn_M_C_Ln1.PD1_PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln1_PD1 = list(
      analyte = "PD1 (synapse between macrophage and cancer cell in lung metastatic tumor 1) [Data S1 species syn_M_C_Ln1.PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln1_PDL1 = list(
      analyte = "PDL1 (synapse between macrophage and cancer cell in lung metastatic tumor 1) [Data S1 species syn_M_C_Ln1.PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln1_PDL2 = list(
      analyte = "PDL2 (synapse between macrophage and cancer cell in lung metastatic tumor 1) [Data S1 species syn_M_C_Ln1.PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln1_PD1_aPD1 = list(
      analyte = "PD1-aPD1 complex (synapse between macrophage and cancer cell in lung metastatic tumor 1) [Data S1 species syn_M_C_Ln1.PD1_aPD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln1_PD1_aPD1_PD1 = list(
      analyte = "PD1-aPD1-PD1 complex (synapse between macrophage and cancer cell in lung metastatic tumor 1) [Data S1 species syn_M_C_Ln1.PD1_aPD1_PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln1_PDL1_aPDL1 = list(
      analyte = "PDL1-aPDL1 complex (synapse between macrophage and cancer cell in lung metastatic tumor 1) [Data S1 species syn_M_C_Ln1.PDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln1_PDL1_aPDL1_PDL1 = list(
      analyte = "PDL1-aPDL1-PDL1 complex (synapse between macrophage and cancer cell in lung metastatic tumor 1) [Data S1 species syn_M_C_Ln1.PDL1_aPDL1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln1_PDL1_CD80 = list(
      analyte = "PDL1-CD80 complex (synapse between macrophage and cancer cell in lung metastatic tumor 1) [Data S1 species syn_M_C_Ln1.PDL1_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln1_CD80 = list(
      analyte = "CD80 (synapse between macrophage and cancer cell in lung metastatic tumor 1) [Data S1 species syn_M_C_Ln1.CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln1_CD80m = list(
      analyte = "CD80 monomer (synapse between macrophage and cancer cell in lung metastatic tumor 1) [Data S1 species syn_M_C_Ln1.CD80m]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln2_CD47 = list(
      analyte = "CD47 on cancer cell (synapse between macrophage and cancer cell in lung metastatic tumor 2) [Data S1 species syn_M_C_Ln2.CD47]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln2_SIRPa = list(
      analyte = "SIRPa on macrophage (synapse between macrophage and cancer cell in lung metastatic tumor 2) [Data S1 species syn_M_C_Ln2.SIRPa]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln2_CD47_SIRPa = list(
      analyte = "CD47-SIRPa complex (synapse between macrophage and cancer cell in lung metastatic tumor 2) [Data S1 species syn_M_C_Ln2.CD47_SIRPa]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln2_PD1_PDL1 = list(
      analyte = "PD1-PDL1 complex (synapse between macrophage and cancer cell in lung metastatic tumor 2) [Data S1 species syn_M_C_Ln2.PD1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln2_PD1_PDL2 = list(
      analyte = "PD1-PDL2 complex (synapse between macrophage and cancer cell in lung metastatic tumor 2) [Data S1 species syn_M_C_Ln2.PD1_PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln2_PD1 = list(
      analyte = "PD1 (synapse between macrophage and cancer cell in lung metastatic tumor 2) [Data S1 species syn_M_C_Ln2.PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln2_PDL1 = list(
      analyte = "PDL1 (synapse between macrophage and cancer cell in lung metastatic tumor 2) [Data S1 species syn_M_C_Ln2.PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln2_PDL2 = list(
      analyte = "PDL2 (synapse between macrophage and cancer cell in lung metastatic tumor 2) [Data S1 species syn_M_C_Ln2.PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln2_PD1_aPD1 = list(
      analyte = "PD1-aPD1 complex (synapse between macrophage and cancer cell in lung metastatic tumor 2) [Data S1 species syn_M_C_Ln2.PD1_aPD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln2_PD1_aPD1_PD1 = list(
      analyte = "PD1-aPD1-PD1 complex (synapse between macrophage and cancer cell in lung metastatic tumor 2) [Data S1 species syn_M_C_Ln2.PD1_aPD1_PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln2_PDL1_aPDL1 = list(
      analyte = "PDL1-aPDL1 complex (synapse between macrophage and cancer cell in lung metastatic tumor 2) [Data S1 species syn_M_C_Ln2.PDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln2_PDL1_aPDL1_PDL1 = list(
      analyte = "PDL1-aPDL1-PDL1 complex (synapse between macrophage and cancer cell in lung metastatic tumor 2) [Data S1 species syn_M_C_Ln2.PDL1_aPDL1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln2_PDL1_CD80 = list(
      analyte = "PDL1-CD80 complex (synapse between macrophage and cancer cell in lung metastatic tumor 2) [Data S1 species syn_M_C_Ln2.PDL1_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln2_CD80 = list(
      analyte = "CD80 (synapse between macrophage and cancer cell in lung metastatic tumor 2) [Data S1 species syn_M_C_Ln2.CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_Ln2_CD80m = list(
      analyte = "CD80 monomer (synapse between macrophage and cancer cell in lung metastatic tumor 2) [Data S1 species syn_M_C_Ln2.CD80m]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_other_CD47 = list(
      analyte = "CD47 on cancer cell (synapse between macrophage and cancer cell in other metastatic tumor) [Data S1 species syn_M_C_other.CD47]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_other_SIRPa = list(
      analyte = "SIRPa on macrophage (synapse between macrophage and cancer cell in other metastatic tumor) [Data S1 species syn_M_C_other.SIRPa]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_other_CD47_SIRPa = list(
      analyte = "CD47-SIRPa complex (synapse between macrophage and cancer cell in other metastatic tumor) [Data S1 species syn_M_C_other.CD47_SIRPa]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_other_PD1_PDL1 = list(
      analyte = "PD1-PDL1 complex (synapse between macrophage and cancer cell in other metastatic tumor) [Data S1 species syn_M_C_other.PD1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_other_PD1_PDL2 = list(
      analyte = "PD1-PDL2 complex (synapse between macrophage and cancer cell in other metastatic tumor) [Data S1 species syn_M_C_other.PD1_PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_other_PD1 = list(
      analyte = "PD1 (synapse between macrophage and cancer cell in other metastatic tumor) [Data S1 species syn_M_C_other.PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_other_PDL1 = list(
      analyte = "PDL1 (synapse between macrophage and cancer cell in other metastatic tumor) [Data S1 species syn_M_C_other.PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_other_PDL2 = list(
      analyte = "PDL2 (synapse between macrophage and cancer cell in other metastatic tumor) [Data S1 species syn_M_C_other.PDL2]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_other_PD1_aPD1 = list(
      analyte = "PD1-aPD1 complex (synapse between macrophage and cancer cell in other metastatic tumor) [Data S1 species syn_M_C_other.PD1_aPD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_other_PD1_aPD1_PD1 = list(
      analyte = "PD1-aPD1-PD1 complex (synapse between macrophage and cancer cell in other metastatic tumor) [Data S1 species syn_M_C_other.PD1_aPD1_PD1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_other_PDL1_aPDL1 = list(
      analyte = "PDL1-aPDL1 complex (synapse between macrophage and cancer cell in other metastatic tumor) [Data S1 species syn_M_C_other.PDL1_aPDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_other_PDL1_aPDL1_PDL1 = list(
      analyte = "PDL1-aPDL1-PDL1 complex (synapse between macrophage and cancer cell in other metastatic tumor) [Data S1 species syn_M_C_other.PDL1_aPDL1_PDL1]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_other_PDL1_CD80 = list(
      analyte = "PDL1-CD80 complex (synapse between macrophage and cancer cell in other metastatic tumor) [Data S1 species syn_M_C_other.PDL1_CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_other_CD80 = list(
      analyte = "CD80 (synapse between macrophage and cancer cell in other metastatic tumor) [Data S1 species syn_M_C_other.CD80]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    c_syn_M_C_other_CD80m = list(
      analyte = "CD80 monomer (synapse between macrophage and cancer cell in other metastatic tumor) [Data S1 species syn_M_C_other.CD80m]",
      units = "molecule/um^2",
      specimen = "tumor",
      verified = TRUE
    ),
    start_Ln1 = list(
      analyte = "metastasis seeding switch for Ln1 (1 after seeding)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    start_Ln2 = list(
      analyte = "metastasis seeding switch for Ln2 (1 after seeding)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    start_other = list(
      analyte = "metastasis seeding switch for other (1 after seeding)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human (in silico virtual cohort)",
    n_subjects = 816L,
    n_studies = 1L,
    disease_state = "previously treated metastatic triple-negative breast cancer",
    dose_range = "Pembrolizumab 200 mg IV every 3 weeks (KEYNOTE-119 pembrolizumab arm).",
    notes = paste(
      "Virtual patients were generated by Latin hypercube sampling of the",
      "parameter distributions in Data S1 (1000 parameter sets; the 816 in",
      "which a metastasis reached its pre-treatment diameter were kept). The",
      "primary tumour was assumed resected (no cancer cells in the primary",
      "compartment); metastases were seeded at sampled times until one reached",
      "the sampled target diameter (geometric median 1.65 cm), and the state at",
      "that time started the 400-day treatment simulation. Calibrated to",
      "KEYNOTE-119 response rates, duration of and time to response and the",
      "65% prevalence of lung metastases, and to transcriptome-derived immune",
      "cell fractions of lung and other metastases relative to matched primary",
      "tumours (Siegel 2018, GSE110590; Huang 2021, GSE184717). Response by",
      "RECIST v1.1 with 9-week assessments and a 24-week minimum for stable",
      "disease.",
      sep = " "
    )
  )

  ini({
    # Compartment capacities (Data S1 'Compartments'), converted to L (volumes) or dm^2 (areas).
    vol_v_c <- fixed(5); label("Capacity of compartment V_C: Central compartment (estimated) (L)")  # Data S1 Compartments (V_C = 5.0 liter)
    vol_v_p <- fixed(60); label("Capacity of compartment V_P: Peripheral compartment (estimated) (L)")  # Data S1 Compartments (V_P = 60.0 liter)
    v_lymph_node <- fixed(0.0011126473981463852); label("Capacity of compartment V_LN: Lymph node (LN) compartment draining primary tumor; Volume of lumped tumor-draining LNs calculated based on number of LNs (estimated) and average LN diameter (Schmidt 2007, PMID: 17724531) (L)")  # Data S1 Compartments (V_LN = 1112.647398146385 millimeter^3)
    v_lymph_node_ln1 <- fixed(0.0011126473981463852); label("Capacity of compartment V_LN_Ln1: Lymph node compartment draining both lung metastatic tumor compartments (L)")  # Data S1 Compartments (V_LN_Ln1 = 1112.647398146385 millimeter^3)
    v_lymph_node_ln2 <- fixed(0.0011126473981463852); label("Capacity of compartment V_LN_Ln2: Lymph node compartment draining other metastatic tumors (L)")  # Data S1 Compartments (V_LN_Ln2 = 1112.647398146385 millimeter^3)
    vol_v_e <- fixed(4.0000000000000004e-16); label("Capacity of compartment V_e: APC endosomal compartment calculated based on the volume of a single endosome (Agrawal and Linderman 1996, PMID: 8944895) and the number of endosomes per cell (Agrawal and Linderman 1996, PMID: 8944895) (L)")  # Data S1 Compartments (V_e = 4.0000000000000004e-16 liter)
    vol_a_e <- fixed(1.5000000000000002e-09); label("Capacity of compartment A_e: APC endosomal surface compartment calculated based on the surface area of a single endosome (Agrawal and Linderman 1996, PMID: 8944895) and the number of endosomes per cell (Agrawal and Linderman 1996, PMID: 8944895) (dm^2)")  # Data S1 Compartments (A_e = 15.0 micrometer^2)
    vol_a_s <- fixed(9.000000000000001e-08); label("Capacity of compartment A_s: APC surface compartment (Agrawal and Linderman 1996, PMID: 8944895) (dm^2)")  # Data S1 Compartments (A_s = 900.0 micrometer^2)
    vol_v_e_ln1 <- fixed(4.0000000000000004e-16); label("Capacity of compartment V_e_Ln1: APC endosomal comparment calculated based on the volume of a single endosome (Agrawal and Linderman 1996, PMID: 8944895) and the number of endosomes per cell (Agrawal and Linderman 1996, PMID: 8944895) (L)")  # Data S1 Compartments (V_e_Ln1 = 4.0000000000000004e-16 liter)
    vol_a_e_ln1 <- fixed(1.5000000000000002e-09); label("Capacity of compartment A_e_Ln1: APC endosomal surface compartment calculated based on the surface area of a single endosome (Agrawal and Linderman 1996, PMID: 8944895) and the number of endosomes per cell (Agrawal and Linderman 1996, PMID: 8944895) (dm^2)")  # Data S1 Compartments (A_e_Ln1 = 15.0 micrometer^2)
    vol_a_s_ln1 <- fixed(9.000000000000001e-08); label("Capacity of compartment A_s_Ln1: APC surface comparment (Agrawal and Linderman 1996, PMID: 8944895) (dm^2)")  # Data S1 Compartments (A_s_Ln1 = 900.0 micrometer^2)
    vol_v_e_ln2 <- fixed(4.0000000000000004e-16); label("Capacity of compartment V_e_Ln2: APC endosomal compartment calculated based on the volume of a single endosome (Agrawal and Linderman 1996, PMID: 8944895) and the number of endosomes per cell (Agrawal and Linderman 1996, PMID: 8944895) (L)")  # Data S1 Compartments (V_e_Ln2 = 4.0000000000000004e-16 liter)
    vol_a_e_ln2 <- fixed(1.5000000000000002e-09); label("Capacity of compartment A_e_Ln2: APC endosomal surface compartment calculated based on the surface area of a single endosome (Agrawal and Linderman 1996, PMID: 8944895) and the number of endosomes per cell (Agrawal and Linderman 1996, PMID: 8944895) (dm^2)")  # Data S1 Compartments (A_e_Ln2 = 15.0 micrometer^2)
    vol_a_s_ln2 <- fixed(9.000000000000001e-08); label("Capacity of compartment A_s_Ln2: APC surface compartment (Agrawal and Linderman 1996, PMID: 8944895) (dm^2)")  # Data S1 Compartments (A_s_Ln2 = 900.0 micrometer^2)
    vol_v_e_other <- fixed(4.0000000000000004e-16); label("Capacity of compartment V_e_other: APC endosomal compartment calculated based on the volume of a single endosome (Agrawal and Linderman 1996, PMID: 8944895) and the number of endosomes per cell (Agrawal and Linderman 1996, PMID: 8944895) (L)")  # Data S1 Compartments (V_e_other = 4.0000000000000004e-16 litre)
    vol_a_e_other <- fixed(1.5000000000000002e-09); label("Capacity of compartment A_e_other: APC endosomal surface compartment calculated based on the surface area of a single endosome (Agrawal and Linderman 1996, PMID: 8944895) and the number of endosomes per cell (Agrawal and Linderman 1996, PMID: 8944895) (dm^2)")  # Data S1 Compartments (A_e_other = 15.0 micrometer^2)
    vol_a_s_other <- fixed(9.000000000000001e-08); label("Capacity of compartment A_s_other: APC surface compartment (Agrawal and Linderman 1996, PMID: 8944895) (dm^2)")  # Data S1 Compartments (A_s_other = 900.0 micrometer^2)
    vol_syn_t_c1 <- fixed(3.780000000000001e-09); label("Capacity of compartment syn_T_C1: synapse compartment between T cell and cancer cell (Jansson 2005, PMID: 16034096) in primary tumor (dm^2)")  # Data S1 Compartments (syn_T_C1 = 37.8 micrometer^2)
    vol_syn_t_c1_ln1 <- fixed(3.780000000000001e-09); label("Capacity of compartment syn_T_C1_Ln1: synapse compartment between T cell and cancer cell (Jansson 2005, PMID: 16034096) in lung metastatic tumor 1 (dm^2)")  # Data S1 Compartments (syn_T_C1_Ln1 = 37.8 micrometer^2)
    vol_syn_t_c1_ln2 <- fixed(3.780000000000001e-09); label("Capacity of compartment syn_T_C1_Ln2: synapse compartment between T cell and cancer cell (Jansson 2005, PMID: 16034096) in lung metastatic tumor 2 (dm^2)")  # Data S1 Compartments (syn_T_C1_Ln2 = 37.8 micrometer^2)
    vol_syn_t_c1_other <- fixed(3.780000000000001e-09); label("Capacity of compartment syn_T_C1_other: synapse compartment between T cell and cancer cell (Jansson 2005, PMID: 16034096) in other metastatic tumor (dm^2)")  # Data S1 Compartments (syn_T_C1_other = 37.8 micrometer^2)
    vol_syn_t_apc <- fixed(3.780000000000001e-09); label("Capacity of compartment syn_T_APC: synapse compartment between T cell and APC (Jansson 2005, PMID: 16034096) in LN compartment draining primary tumor (dm^2)")  # Data S1 Compartments (syn_T_APC = 37.8 micrometer^2)
    vol_syn_t_apc_ln1 <- fixed(3.780000000000001e-09); label("Capacity of compartment syn_T_APC_Ln1: synapse compartment between T cell and APC (Jansson 2005, PMID: 16034096) in LN compartment draining lung metastatic tumors (dm^2)")  # Data S1 Compartments (syn_T_APC_Ln1 = 37.8 micrometer^2)
    vol_syn_t_apc_ln2 <- fixed(3.780000000000001e-09); label("Capacity of compartment syn_T_APC_Ln2: synapse compartment between T cell and APC (Jansson 2005, PMID: 16034096) in LN compartment dtaining other metastatic tumors (dm^2)")  # Data S1 Compartments (syn_T_APC_Ln2 = 37.8 micrometer^2)
    vol_syn_m_c <- fixed(3.780000000000001e-09); label("Capacity of compartment syn_M_C: synapse compartment between macrophage and cancer cell (Jansson 2005, PMID: 16034096) in primary tumor (dm^2)")  # Data S1 Compartments (syn_M_C = 37.8 micrometer^2)
    vol_syn_m_c_ln1 <- fixed(3.780000000000001e-09); label("Capacity of compartment syn_M_C_Ln1: synapse compartment between macrophage and cancer cell (Jansson 2005, PMID: 16034096) in lung metastatic tumor 1 (dm^2)")  # Data S1 Compartments (syn_M_C_Ln1 = 37.8 micrometer^2)
    vol_syn_m_c_ln2 <- fixed(3.780000000000001e-09); label("Capacity of compartment syn_M_C_Ln2: synapse compartment between macrophage and cancer cell (Jansson 2005, PMID: 16034096) in lung metastatic tumor 2 (dm^2)")  # Data S1 Compartments (syn_M_C_Ln2 = 37.8 micrometer^2)
    vol_syn_m_c_other <- fixed(3.780000000000001e-09); label("Capacity of compartment syn_M_C_other: synapse compartment between macrophage and cancer cell (Jansson 2005, PMID: 16034096) in other metastatic tumor (dm^2)")  # Data S1 Compartments (syn_M_C_other = 37.8 micrometer^2)
    avogadro_per_nmol <- fixed(602214076000000); label("Avogadro constant expressed per nanomole (molecule/nmol)")  # SI-defined constant; converts the molecule-based units of Data S1 to nmol
    k_floor_reset <- fixed(1000); label("Rate of the fast drain that stands in for the cancer-cell and carrying-capacity reset events (1/day)")  # encoding device for Data S1 Events 42-65 (see the article, Assumptions)
    init_rules <- fixed(1); label("Switch for the initial-assignment rules and parameter-dependent initial amounts: 1 applies them at time 0, 0 keeps the states passed as inits (unitless)")  # encoding device for the authors' restart of the treatment run with initial-assignment rules inactive (QSP-mets simbio_init.m; see the article, Assumptions)
    k_floor_arm <- fixed(10); label("Charge and discharge rate of the armed states of the reset events (1/day)")  # encoding device for Data S1 Events 42-65 (see the article, Assumptions)

    # Model parameters (Data S1 'Parameters'), converted to day, L, dm^2, nmol, cell and ug.
    unit_cell <- fixed(1); label("unit parameter for calculation (cell)")  # Data S1 Parameters (cell = 1.0 cell)
    unit_day <- fixed(1); label("unit parameter for calculation (day)")  # Data S1 Parameters (day = 1.0 day)
    v_tmin <- fixed(1e-09); label("minimum tumor compartment volume (L)")  # Data S1 Parameters (V_Tmin = 1e-06 milliliter)
    vol_cell <- fixed(2.572440784514443e-12); label("Average volume of cancer cell Volume of a cancer cell calculated based on cancer cell diameter (Abramczyk 2015, PMID: 25730442) (L/cell)")  # Data S1 Parameters (vol_cell = 2572.4407845144424 micrometer^3/cell)
    vol_tcell <- fixed(1.7501570979953928e-13); label("Average volume of T cells Volume of a T cell calculated based on the average T cell diameter (Chapman 1981, PMID: 6975780) (L/cell)")  # Data S1 Parameters (vol_Tcell = 175.01570979953922 micrometer^3/cell)
    k_cell_clear <- fixed(0.1); label("Rate of dead cell clearance from tumour compartment (estimated) (1/day)")  # Data S1 Parameters (k_cell_clear = 0.1 1/day)
    void_frac_tumor <- fixed(0.37); label("Void fraction of the tumor (Finley 2012, PMID: 22547351) (unitless)")  # Data S1 Parameters (Ve_T = 0.37 dimensionless)
    seeding <- fixed(1); label("Parameter to turn on or off metastatic tumor seeding (unitless)")  # Data S1 Parameters (seeding = 1.0 dimensionless)
    start <- fixed(1); label("Parameter to turn on or off metastatic tumor evaluations (unitless)")  # Data S1 Parameters (start = 1.0 dimensionless)
    delay_ln1 <- fixed(2100); label("Seeding time of lung metastatic tumor (day)")  # Data S1 Parameters (delay_Ln1 = 2100.0 day)
    delay_ln2 <- fixed(2100); label("Seeding time of lung metastatic tumor (day)")  # Data S1 Parameters (delay_Ln2 = 2100.0 day)
    delay_other <- fixed(2100); label("Seeding time of other metastatic tumor (day)")  # Data S1 Parameters (delay_other = 2100.0 day)
    ncells_c1 <- fixed(1982278.0283434924); label("number of cells (cell)")  # Data S1 Parameters (ncells_C1 = 1982278.0283434924 cell)
    k_c1_growth <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C1_growth = 0.0065 1/day)
    k_c1_death <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C1_death = 0.0001 1/day)
    ncells_c1_ln1 <- fixed(3492722.600187106); label("number of cells (cell)")  # Data S1 Parameters (ncells_C1_Ln1 = 3492722.600187106 cell)
    k_c1_growth_ln1 <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C1_growth_Ln1 = 0.0065 1/day)
    k_c1_death_ln1 <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C1_death_Ln1 = 0.0001 1/day)
    ncells_c1_ln2 <- fixed(1679.4842219116072); label("number of cells (cell)")  # Data S1 Parameters (ncells_C1_Ln2 = 1679.4842219116072 cell)
    k_c1_growth_ln2 <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C1_growth_Ln2 = 0.0065 1/day)
    k_c1_death_ln2 <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C1_death_Ln2 = 0.0001 1/day)
    ncells_c1_other <- fixed(202146.31384203135); label("number of cells (cell)")  # Data S1 Parameters (ncells_C1_other = 202146.31384203135 cell)
    k_c1_growth_other <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C1_growth_other = 0.0065 1/day)
    k_c1_death_other <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C1_death_other = 0.0001 1/day)
    ncells_c2 <- fixed(45658.466316665515); label("number of cells (cell)")  # Data S1 Parameters (ncells_C2 = 45658.466316665515 cell)
    k_c2_growth <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C2_growth = 0.0065 1/day)
    k_c2_death <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C2_death = 0.0001 1/day)
    ncells_c2_ln1 <- fixed(480957.2844109731); label("number of cells (cell)")  # Data S1 Parameters (ncells_C2_Ln1 = 480957.2844109731 cell)
    k_c2_growth_ln1 <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C2_growth_Ln1 = 0.0065 1/day)
    k_c2_death_ln1 <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C2_death_Ln1 = 0.0001 1/day)
    ncells_c2_ln2 <- fixed(3265694.52798634); label("number of cells (cell)")  # Data S1 Parameters (ncells_C2_Ln2 = 3265694.52798634 cell)
    k_c2_growth_ln2 <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C2_growth_Ln2 = 0.0065 1/day)
    k_c2_death_ln2 <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C2_death_Ln2 = 0.0001 1/day)
    ncells_c2_other <- fixed(653763.435537451); label("number of cells (cell)")  # Data S1 Parameters (ncells_C2_other = 653763.435537451 cell)
    k_c2_growth_other <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C2_growth_other = 0.0065 1/day)
    k_c2_death_other <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C2_death_other = 0.0001 1/day)
    ncells_c3 <- fixed(1927.595918669742); label("number of cells (cell)")  # Data S1 Parameters (ncells_C3 = 1927.595918669742 cell)
    k_c3_growth <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C3_growth = 0.0065 1/day)
    k_c3_death <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C3_death = 0.0001 1/day)
    ncells_c3_ln1 <- fixed(43274.84757771233); label("number of cells (cell)")  # Data S1 Parameters (ncells_C3_Ln1 = 43274.84757771233 cell)
    k_c3_growth_ln1 <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C3_growth_Ln1 = 0.0065 1/day)
    k_c3_death_ln1 <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C3_death_Ln1 = 0.0001 1/day)
    ncells_c3_ln2 <- fixed(47077.41924551729); label("number of cells (cell)")  # Data S1 Parameters (ncells_C3_Ln2 = 47077.41924551729 cell)
    k_c3_growth_ln2 <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C3_growth_Ln2 = 0.0065 1/day)
    k_c3_death_ln2 <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C3_death_Ln2 = 0.0001 1/day)
    ncells_c3_other <- fixed(65708.30539021324); label("number of cells (cell)")  # Data S1 Parameters (ncells_C3_other = 65708.30539021324 cell)
    k_c3_growth_other <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C3_growth_other = 0.0065 1/day)
    k_c3_death_other <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C3_death_other = 0.0001 1/day)
    ncells_c4 <- fixed(2488714.557032739); label("number of cells (cell)")  # Data S1 Parameters (ncells_C4 = 2488714.557032739 cell)
    k_c4_growth <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C4_growth = 0.0065 1/day)
    k_c4_death <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C4_death = 0.0001 1/day)
    ncells_c4_ln1 <- fixed(473526.8162795717); label("number of cells (cell)")  # Data S1 Parameters (ncells_C4_Ln1 = 473526.8162795717 cell)
    k_c4_growth_ln1 <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C4_growth_Ln1 = 0.0065 1/day)
    k_c4_death_ln1 <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C4_death_Ln1 = 0.0001 1/day)
    ncells_c4_ln2 <- fixed(454817.5194239787); label("number of cells (cell)")  # Data S1 Parameters (ncells_C4_Ln2 = 454817.5194239787 cell)
    k_c4_growth_ln2 <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C4_growth_Ln2 = 0.0065 1/day)
    k_c4_death_ln2 <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C4_death_Ln2 = 0.0001 1/day)
    ncells_c4_other <- fixed(1684126.8018890768); label("number of cells (cell)")  # Data S1 Parameters (ncells_C4_other = 1684126.8018890768 cell)
    k_c4_growth_other <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C4_growth_other = 0.0065 1/day)
    k_c4_death_other <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C4_death_other = 0.0001 1/day)
    ncells_c5 <- fixed(181421.3523884335); label("number of cells (cell)")  # Data S1 Parameters (ncells_C5 = 181421.3523884335 cell)
    k_c5_growth <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C5_growth = 0.0065 1/day)
    k_c5_death <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C5_death = 0.0001 1/day)
    ncells_c5_ln1 <- fixed(209518.4515446368); label("number of cells (cell)")  # Data S1 Parameters (ncells_C5_Ln1 = 209518.4515446368 cell)
    k_c5_growth_ln1 <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C5_growth_Ln1 = 0.0065 1/day)
    k_c5_death_ln1 <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C5_death_Ln1 = 0.0001 1/day)
    ncells_c5_ln2 <- fixed(930731.0491222523); label("number of cells (cell)")  # Data S1 Parameters (ncells_C5_Ln2 = 930731.0491222523 cell)
    k_c5_growth_ln2 <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C5_growth_Ln2 = 0.0065 1/day)
    k_c5_death_ln2 <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C5_death_Ln2 = 0.0001 1/day)
    ncells_c5_other <- fixed(2094255.1433412277); label("number of cells (cell)")  # Data S1 Parameters (ncells_C5_other = 2094255.1433412277 cell)
    k_c5_growth_other <- fixed(0.0065); label("Cancer cell growth rate (Ryu 2014, PMID: 24895040; Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_C5_growth_other = 0.0065 1/day)
    k_c5_death_other <- fixed(0.0001); label("Cancer cell death rate from innate immune cells (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_C5_death_other = 0.0001 1/day)
    k_k_g <- fixed(4.12); label("Tumour vasculature growth rate (Desai 2006, PMID: 16489089) (1/day)")  # Data S1 Parameters (k_K_g = 4.12 1/day)
    k_k_d <- fixed(0.0034); label("Tumour vasculature inhibition rate (Desai 2006, PMID: 16489089; Hahnfeldt 1999, PMID: 10519381) (1/day)")  # Data S1 Parameters (k_K_d = 0.0034 1/day)
    k_vas_csec <- fixed(1.1e-10); label("Secretion rate of angiogenic factors by cancer cells (Volk 2008, PMID: 18516298) (ug/(cell*day))")  # Data S1 Parameters (k_vas_Csec = 0.00011 picogram/cell/day)
    k_vas_deg <- fixed(16.6); label("Degradation rate of angiogenic factors (Finley 2011, PMID: 22104283) (1/day)")  # Data S1 Parameters (k_vas_deg = 16.6 1/day)
    c_vas_50 <- fixed(1.07); label("Half-maximal conc. of angiogenic factor on tumor capacity growth (Desai 2006, PMID: 16489089) (ug/L)")  # Data S1 Parameters (c_vas_50 = 1070.0 picogram/milliliter)
    initial_met_diameter <- fixed(0.16000000000000003); label("Initial diameter of metastatic tumors (based on tumor dia at autopsy, Huang 2021, PMID: 34711268) (dm)")  # Data S1 Parameters (initial_met_diameter = 1.6 centimeter)
    k_c1_therapy <- fixed(0); label("Rate of C1 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C1_therapy = 0.0 1/day)
    k_c2_therapy <- fixed(0); label("Rate of C2 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C2_therapy = 0.0 1/day)
    k_c3_therapy <- fixed(0); label("Rate of C3 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C3_therapy = 0.0 1/day)
    k_c4_therapy <- fixed(0); label("Rate of C4 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C4_therapy = 0.0 1/day)
    k_c5_therapy <- fixed(0); label("Rate of C5 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C5_therapy = 0.0 1/day)
    k_c1_therapy_ln1 <- fixed(0); label("Rate of C1 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C1_therapy_Ln1 = 0.0 1/day)
    k_c2_therapy_ln1 <- fixed(0); label("Rate of C2 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C2_therapy_Ln1 = 0.0 1/day)
    k_c3_therapy_ln1 <- fixed(0); label("Rate of C3 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C3_therapy_Ln1 = 0.0 1/day)
    k_c4_therapy_ln1 <- fixed(0); label("Rate of C4 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C4_therapy_Ln1 = 0.0 1/day)
    k_c5_therapy_ln1 <- fixed(0); label("Rate of C5 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C5_therapy_Ln1 = 0.0 1/day)
    k_c1_therapy_ln2 <- fixed(0); label("Rate of C1 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C1_therapy_Ln2 = 0.0 1/day)
    k_c2_therapy_ln2 <- fixed(0); label("Rate of C2 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C2_therapy_Ln2 = 0.0 1/day)
    k_c3_therapy_ln2 <- fixed(0); label("Rate of C3 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C3_therapy_Ln2 = 0.0 1/day)
    k_c4_therapy_ln2 <- fixed(0); label("Rate of C4 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C4_therapy_Ln2 = 0.0 1/day)
    k_c5_therapy_ln2 <- fixed(0); label("Rate of C5 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C5_therapy_Ln2 = 0.0 1/day)
    k_c1_therapy_other <- fixed(0); label("Rate of C1 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C1_therapy_other = 0.0 1/day)
    k_c2_therapy_other <- fixed(0); label("Rate of C2 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C2_therapy_other = 0.0 1/day)
    k_c3_therapy_other <- fixed(0); label("Rate of C3 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C3_therapy_other = 0.0 1/day)
    k_c4_therapy_other <- fixed(0); label("Rate of C4 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C4_therapy_other = 0.0 1/day)
    k_c5_therapy_other <- fixed(0); label("Rate of C5 killing by therapy (see Rules) (1/day)")  # Data S1 Parameters (k_C5_therapy_other = 0.0 1/day)
    div_t0 <- fixed(1160000); label("T Cell Diversity (Robins 2009, PMID: 19706884) (unitless)")  # Data S1 Parameters (div_T0 = 1160000.0 dimensionless)
    n_t0_clones <- fixed(63); label("Number of T cell clones (estimated) (unitless)")  # Data S1 Parameters (n_T0_clones = 63.0 dimensionless)
    k_naive_t0_lymph_node_in <- fixed(0.1); label("Rate of naive T cell transport into the LN calculated based on the steady-state naive T cell level in healthy individuals (Autissier 2010, PMID: 20099249) (1/day)")  # Data S1 Parameters (q_nT0_LN_in = 0.1 1/day)
    k_t0_lymph_node_out <- fixed(24); label("Rate of activated T cell transport out of the LN (De Boer and Perelson 1995, PMID: 7475092) (1/day)")  # Data S1 Parameters (q_T0_LN_out = 24.0 1/day)
    k_naive_t0_lymph_node_out <- fixed(2.88); label("Rate of naive T cell transport out of the LN (Mandl 2012, PMID: 23071319) (1/day)")  # Data S1 Parameters (q_nT0_LN_out = 2.88 1/day)
    k_t0_act <- fixed(5); label("T0 activation rate (De Boer and Perelson 1995, PMID: 7475092; Robertson-Tessi 2012, PMID: 22051568) (1/day)")  # Data S1 Parameters (k_T0_act = 5.0 1/day)
    k_t0_pro <- fixed(1); label("T0 proliferation rate (Marchingo 2014, PMID: 25430770) (1/day)")  # Data S1 Parameters (k_T0_pro = 1.0 1/day)
    k_t0_death <- fixed(0.01); label("T0 death rate (De Boer and Perelson 1995, PMID: 7475092) (1/day)")  # Data S1 Parameters (k_T0_death = 0.01 1/day)
    q_T0_P_in <- fixed(3507.84); label("rate of T0 transport into the peripheral compartment calculated based on T cell transmigration rate (Zhu 1996, PMID: 8706023) and T cell adhesion density (Zhu 1996, PMID: 8706023) (1/day)")  # Data S1 Parameters (q_T0_P_in = 2.436 1/minute)
    q_T0_P_out <- fixed(24); label("rate of T0 transport out of the peripheral compartment (De Boer and Perelson 1995, PMID: 7475092) (1/day)")  # Data S1 Parameters (q_T0_P_out = 24.0 1/day)
    q_T0_T_in <- fixed(83.51999999999998); label("rate of T0 transport into the tumor compartment calculated based on T cell transmigration rate (Zhu 1996, PMID: 8706023) and T cell adhesion density (Zhu 1996, PMID: 8706023) (1/(L*day))")  # Data S1 Parameters (q_T0_T_in = 5.8e-05 1/(centimeter^3*minute))
    q_nT0_P_in <- fixed(254.016); label("rate of nT0 transport into the peripheral compartment calculated based on T cell transmigration rate (Zhu 1996, PMID: 8706023) and T cell adhesion density (Zhu 1996, PMID: 8706023) (1/day)")  # Data S1 Parameters (q_nT0_P_in = 0.1764 1/minute)
    q_nT0_P_out <- fixed(5.1); label("rate of nT0 transport out of the peripheral compartment calculated based on steady-state naive T cell density in healthy individuals (Autissier 2010, PMID: 20099249) (1/day)")  # Data S1 Parameters (q_nT0_P_out = 5.1 1/day)
    kin_naive_t0_thymus <- fixed(70000000); label("Thymic output of nT0 (Bains 2009, PMID: 19179300; Yeh 2017, PMID: 28912973) (cell/day)")  # Data S1 Parameters (Q_nT0_thym = 70000000.0 cell/day)
    k_nt0_pro <- fixed(320000000); label("rate of nT0 proliferation (Braber 2012, PMID: 22365666) (cell/day)")  # Data S1 Parameters (k_nT0_pro = 320000000.0 cell/day)
    km_nt0_pro <- fixed(1000000000); label("half-maximal peripheral proliferation of of nT0 (Braber 2012, PMID: 22365666) (cell)")  # Data S1 Parameters (K_nT0_pro = 1000000000.0 cell)
    k_nt0_death <- fixed(0.002); label("rate of nT0 death (Braber 2012, PMID: 22365666) (1/day)")  # Data S1 Parameters (k_nT0_death = 0.002 1/day)
    k_il2_deg <- fixed(288); label("rate of IL2 degradation (Lotze 1985, PMID: 3871099) (1/day)")  # Data S1 Parameters (k_IL2_deg = 0.2 1/minute)
    k_il2_cons <- fixed(0.000144); label("rate of IL2 consumption by T cells (Lotze 1985, PMID: 3871099) (nmol/(cell*day))")  # Data S1 Parameters (k_IL2_cons = 6e-06 nanomole/cell/hour)
    k_il2_sec <- fixed(0.00072); label("rate of IL2 secretion from T cells (Han 2012, PMID: 22160692; Thurley 2015, PMID: 25923703; Liu 2001) (nmol/(cell*day))")  # Data S1 Parameters (k_IL2_sec = 3e-05 nanomole/cell/hour)
    il2_50 <- fixed(0.32); label("T cell activation half-maximal IL2 concentration (Marchingo 2014, PMID: 25430770) (nmol/L)")  # Data S1 Parameters (IL2_50 = 0.32 nanomolarity)
    il2_50_treg <- fixed(0.32); label("Treg activation half-maximal IL2 concentration (Wang and Smith 1987, PMID: 3116143) (nmol/L)")  # Data S1 Parameters (IL2_50_Treg = 0.32 nanomolarity)
    n_generations_tcr <- fixed(2); label("number of activated T cell generation by TCR signaling only(Marchingo 2014, PMID: 25430770) (unitless)")  # Data S1 Parameters (N0 = 2.0 dimensionless)
    n_costim <- fixed(3); label("number of activated T cell generation by co-stimulatory signaling only (Marchingo 2014, PMID: 25430770) (unitless)")  # Data S1 Parameters (N_costim = 3.0 dimensionless)
    n_il2_cd8 <- fixed(11); label("maximum number of activated T cell generations due to IL2 (Marchingo 2014, PMID: 25430770) (unitless)")  # Data S1 Parameters (N_IL2_CD8 = 11.0 dimensionless)
    n_il2_cd4 <- fixed(8.5); label("maximum number of activated T cell generations due to IL2 (Marchingo 2014, PMID: 25430770) (unitless)")  # Data S1 Parameters (N_IL2_CD4 = 8.5 dimensionless)
    n0_ln1 <- fixed(2); label("number of activated T cell generation by TCR signaling only(Marchingo 2014, PMID: 25430770) (unitless)")  # Data S1 Parameters (N0_Ln1 = 2.0 dimensionless)
    n_costim_ln1 <- fixed(3); label("number of activated T cell generation by co-stimulatory signaling only (Marchingo 2014, PMID: 25430770) (unitless)")  # Data S1 Parameters (N_costim_Ln1 = 3.0 dimensionless)
    n_il2_cd8_ln1 <- fixed(11); label("maximum number of activated T cell generations due to IL2 (Marchingo 2014, PMID: 25430770) (unitless)")  # Data S1 Parameters (N_IL2_CD8_Ln1 = 11.0 dimensionless)
    n_il2_cd4_ln1 <- fixed(8.5); label("maximum number of activated T cell generations due to IL2 (Marchingo 2014, PMID: 25430770) (unitless)")  # Data S1 Parameters (N_IL2_CD4_Ln1 = 8.5 dimensionless)
    n0_ln2 <- fixed(2); label("number of activated T cell generation by TCR signaling only(Marchingo 2014, PMID: 25430770) (unitless)")  # Data S1 Parameters (N0_Ln2 = 2.0 dimensionless)
    n_costim_ln2 <- fixed(3); label("number of activated T cell generation by co-stimulatory signaling only (Marchingo 2014, PMID: 25430770) (unitless)")  # Data S1 Parameters (N_costim_Ln2 = 3.0 dimensionless)
    n_il2_cd8_ln2 <- fixed(11); label("maximum number of activated T cell generations due to IL2 (Marchingo 2014, PMID: 25430770) (unitless)")  # Data S1 Parameters (N_IL2_CD8_Ln2 = 11.0 dimensionless)
    n_il2_cd4_ln2 <- fixed(8.5); label("maximum number of activated T cell generations due to IL2 (Marchingo 2014, PMID: 25430770) (unitless)")  # Data S1 Parameters (N_IL2_CD4_Ln2 = 8.5 dimensionless)
    k_treg <- fixed(0.05); label("Rate of T cell death by Tregs (estimated) (1/day)")  # Data S1 Parameters (k_Treg = 0.05 1/day)
    div_t1 <- fixed(1110000); label("T Cell Diversity (Robins 2009, PMID: 19706884) (unitless)")  # Data S1 Parameters (div_T1 = 1110000.0 dimensionless)
    n_t1_clones <- fixed(0.01990660066108658); label("Number of T cell clones (estimated) (unitless)")  # Data S1 Parameters (n_T1_clones = 0.01990660066108658 dimensionless)
    n_t2_clones <- fixed(0.1396391381438656); label("Number of T cell clones (estimated) (unitless)")  # Data S1 Parameters (n_T2_clones = 0.1396391381438656 dimensionless)
    n_t3_clones <- fixed(0.002982060735932175); label("Number of T cell clones (estimated) (unitless)")  # Data S1 Parameters (n_T3_clones = 0.002982060735932175 dimensionless)
    n_t4_clones <- fixed(0.007683907334372377); label("Number of T cell clones (estimated) (unitless)")  # Data S1 Parameters (n_T4_clones = 0.007683907334372377 dimensionless)
    n_t5_clones <- fixed(0.052586244369443494); label("Number of T cell clones (estimated) (unitless)")  # Data S1 Parameters (n_T5_clones = 0.052586244369443494 dimensionless)
    n_t6_clones <- fixed(51.32759224277027); label("Number of T cell clones (estimated) (unitless)")  # Data S1 Parameters (n_T6_clones = 51.32759224277027 dimensionless)
    n_t7_clones <- fixed(10.572772832757598); label("Number of T cell clones (estimated) (unitless)")  # Data S1 Parameters (n_T7_clones = 10.572772832757598 dimensionless)
    n_t8_clones <- fixed(0.8768369732274285); label("Number of T cell clones (estimated) (unitless)")  # Data S1 Parameters (n_T8_clones = 0.8768369732274285 dimensionless)
    k_naive_t1_lymph_node_in <- fixed(0.076); label("Rate of naive T cell transport into the LN calculated based on the steady-state naive T cell level in healthy individuals (Autissier 2010, PMID: 20099249) (1/day)")  # Data S1 Parameters (q_nT1_LN_in = 0.076 1/day)
    k_t1_lymph_node_out <- fixed(24); label("Rate of activated T cell transport out of the LN (De Boer and Perelson 1995, PMID: 7475092) (1/day)")  # Data S1 Parameters (q_T1_LN_out = 24.0 1/day)
    k_naive_t1_lymph_node_out <- fixed(1.8); label("Rate of naive T cell transport out of the LN (Mandl 2012, PMID: 23071319) (1/day)")  # Data S1 Parameters (q_nT1_LN_out = 1.8 1/day)
    k_t1_act <- fixed(23); label("T1 activation rate (De Boer and Perelson 1995, PMID: 7475092; Robertson-Tessi 2012, PMID: 22051568) (1/day)")  # Data S1 Parameters (k_T1_act = 23.0 1/day)
    k_t1_pro <- fixed(1); label("T1 proliferation rate (Marchingo 2014, PMID: 25430770) (1/day)")  # Data S1 Parameters (k_T1_pro = 1.0 1/day)
    k_t1_death <- fixed(0.01); label("T1 death rate (De Boer and Perelson 1995, PMID: 7475092) (1/day)")  # Data S1 Parameters (k_T1_death = 0.01 1/day)
    q_T1_T_in <- fixed(83.51999999999998); label("rate of T1 transport into the tumor compartment calculated based on T cell transmigration rate (Zhu 1996, PMID: 8706023) and T cell adhesion density (Zhu 1996, PMID: 8706023) (1/(L*day))")  # Data S1 Parameters (q_T1_T_in = 5.8e-05 1/(centimeter^3*minute))
    q_T1_T_in_Ln1 <- fixed(50.4); label("rate of T1 transport into the tumor compartment calculated based on T cell transmigration rate estimated and T cell adhesion density (Zhu 1996, PMID: 8706023) (1/(L*day))")  # Data S1 Parameters (q_T1_T_in_Ln1 = 3.5000000000000004e-05 1/(centimeter^3*minute))
    q_T1_T_in_Ln2 <- fixed(50.4); label("rate of T1 transport into the tumor compartment calculated based on T cell transmigration rate estimated and T cell adhesion density (Zhu 1996, PMID: 8706023) (1/(L*day))")  # Data S1 Parameters (q_T1_T_in_Ln2 = 3.5000000000000004e-05 1/(centimeter^3*minute))
    q_T1_T_in_other <- fixed(71.99999999999999); label("rate of T1 transport into the tumor compartment calculated based on T cell transmigration rate estimated and T cell adhesion density (Zhu 1996, PMID: 8706023) (1/(L*day))")  # Data S1 Parameters (q_T1_T_in_other = 5e-05 1/(centimeter^3*minute))
    q_T1_P_in <- fixed(3507.84); label("rate of T1 transport into the peripheral compartment calculated based on T cell transmigration rate (Zhu 1996, PMID: 8706023) and T cell adhesion density (Zhu 1996, PMID: 8706023) (1/day)")  # Data S1 Parameters (q_T1_P_in = 2.436 1/minute)
    q_T1_P_out <- fixed(24); label("rate of T1 transport out of the peripheral compartment (De Boer and Perelson 1995, PMID: 7475092) (1/day)")  # Data S1 Parameters (q_T1_P_out = 24.0 1/day)
    q_nT1_P_in <- fixed(254.016); label("rate of nT1 transport into the peripheral compartment calculated based on T cell transmigration rate (Zhu 1996, PMID: 8706023) and T cell adhesion density (Zhu 1996, PMID: 8706023) (1/day)")  # Data S1 Parameters (q_nT1_P_in = 0.1764 1/minute)
    q_nT1_P_out <- fixed(5.1); label("rate of nT1 transport out of the peripheral compartment calculated based on steady-state naive T cell density in healthy individuals (Autissier 2010, PMID: 20099249) (1/day)")  # Data S1 Parameters (q_nT1_P_out = 5.1 1/day)
    kin_naive_t1_thymus <- fixed(35000000); label("Thymic output of nT1 (Bains 2009, PMID: 19179300; Ye 2002, PMID: 11994448) (cell/day)")  # Data S1 Parameters (Q_nT1_thym = 35000000.0 cell/day)
    k_nt1_pro <- fixed(320000000); label("rate of nT1 proliferation (Braber 2012, PMID: 22365666) (cell/day)")  # Data S1 Parameters (k_nT1_pro = 320000000.0 cell/day)
    km_nt1_pro <- fixed(1000000000); label("half-maximal peripheral proliferation of of nT1 (Braber 2012, PMID: 22365666) (cell)")  # Data S1 Parameters (K_nT1_pro = 1000000000.0 cell)
    k_nt1_death <- fixed(0.002); label("rate of nT1 death (Braber 2012, PMID: 22365666) (1/day)")  # Data S1 Parameters (k_nT1_death = 0.002 1/day)
    kdeath_tcell_exhaustion <- fixed(0.1); label("Rate of T cell exhaustion by cancer cells (estimated) (1/day)")  # Data S1 Parameters (k_T1 = 0.1 1/day)
    k_c_t1 <- fixed(0.95); label("Rate of cancer cell death by T cells (Robertson-Tessi 2012, PMID: 22051568) (1/day)")  # Data S1 Parameters (k_C_T1 = 0.95 1/day)
    k_t_c <- fixed(1.2); label("Dependence of Teff killing rate on Teff/C ratio (Robertson-Tessi 2012, PMID: 22051568) (unitless)")  # Data S1 Parameters (K_T_C = 1.2 dimensionless)
    k_t_treg <- fixed(11); label("Dependence of Teff killing rate on Teff/Treg ratio (Robertson-Tessi 2012, PMID: 22051568) (unitless)")  # Data S1 Parameters (K_T_Treg = 11.0 dimensionless)
    k_apc_mat <- fixed(1.5); label("Maximum rate of APC maturation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_APC_mat = 1.5 1/day)
    k_apc_mig <- fixed(4); label("Rate of APC migration (Russo 2016, PMID: 26876174) (1/day)")  # Data S1 Parameters (k_APC_mig = 4.0 1/day)
    k_apc_death <- fixed(0.01); label("Rate of APC death (Marino and Kirschner 2004, PMID: 15038983) (1/day)")  # Data S1 Parameters (k_APC_death = 0.01 1/day)
    k_mapc_death <- fixed(0.02); label("Rate of mAPC death(Marino and Kirschner 2004, PMID: 15038983) (1/day)")  # Data S1 Parameters (k_mAPC_death = 0.02 1/day)
    apc0_t <- fixed(400000000); label("Steady state density of CD103+ APCs in the tumor, calculated to fit basal APC equal to 26000/cm^3 from (Lavin 2017, PMID: 28475900) (cell/L)")  # Data S1 Parameters (APC0_T = 400000.0 cell/milliliter)
    apc0_t_ln1 <- fixed(100000000); label("Steady state density of CD103+ APCs in the tumor, estimated to fit APC abundance of metastatic tumors from transcriptomic data of Siegel 2018, PMID: 29480819 (cell/L)")  # Data S1 Parameters (APC0_T_Ln1 = 100000.0 cell/milliliter)
    apc0_t_ln2 <- fixed(100000000); label("Steady state density of CD103+ APCs in the tumor, estimated to fit APC abundance of metastatic tumors from transcriptomic data of Siegel 2018, PMID: 29480819 (cell/L)")  # Data S1 Parameters (APC0_T_Ln2 = 100000.0 cell/milliliter)
    apc0_t_other <- fixed(100000000); label("Steady state density of CD103+ APCs in the tumor, estimated to fit APC abundance of metastatic tumors from transcriptomic data of Siegel 2018, PMID: 29480819 (cell/L)")  # Data S1 Parameters (APC0_T_other = 100000.0 cell/milliliter)
    apc0_ln <- fixed(1200000000); label("Steady state density of all APC subtypes in the LN (Catron 2004, PMID: 15357945)- divided by 10 to only take CD103+ based on (Lavin 2017, PMID: 28475900) (cell/L)")  # Data S1 Parameters (APC0_LN = 1200000.0 cell/milliliter)
    kdeg_cytokine <- fixed(2); label("Cytokine rate constant (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_c = 2.0 1/day)
    c0 <- fixed(1); label("Baseline cytokine concentration (Chen 2014, PMID: 25184733) (nmol/L)")  # Data S1 Parameters (c0 = 1e-09 molarity)
    damps <- fixed(1.34e-05); label("Concentration of cytokines released per dying cancer cell (Milo 2013, PMID: 24114984, Ponomarenko 2016, PMID: 27298622) (nmol/cell)")  # Data S1 Parameters (DAMPs = 1.34e-14 mole/cell)
    n_sites_apc <- fixed(10); label("Maxium number of T Cells an APC can interact with (De Boer and Perelson 1995, PMID: 7475092) (unitless)")  # Data S1 Parameters (n_sites_APC = 10.0 dimensionless)
    kint_mhc <- fixed(14.4); label("Rate of MHC internalization (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (kin = 14.4 1/day)
    kexternalization_mhc <- fixed(28.8); label("Rate of MHC externalization (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (kout = 28.8 1/day)
    k_p0_up <- fixed(14.4); label("Rate of antigen uptake by APCs (Chen 2014, PMID: 25184733) (1/(cell*day))")  # Data S1 Parameters (k_P0_up = 14.4 1/day/cell)
    k_xp0_deg <- fixed(2); label("Rate of extracellular antigen degradation (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_xP0_deg = 2.0 1/day)
    k_antigen0_deg <- fixed(17.28); label("Rate of endosomal antigen degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_P0_deg = 17.28 1/day)
    k_epitope0_deg <- fixed(144); label("Rate of endosomal epitope degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_p0_deg = 144.0 1/day)
    k_p0_on <- fixed(0.000144); label("Rate of antigen-MHC binding (Agrawal and Linderman 1996, PMID: 8944895) (L/(nmol*day))")  # Data S1 Parameters (k_P0_on = 144000.0 1/day/molarity)
    k_p0_d1 <- fixed(100); label("Antigen-MHC kd (Stone 2015, PMID: 25618219) (nmol/L)")  # Data S1 Parameters (k_P0_d1 = 1e-07 molarity)
    p0_50 <- fixed(4.392960495168906e-10); label("calculated based on the number of molecules for half-maximal T cell activation (Kimachi 1997, PMID: 9464819) and synapse surface area (nmol/dm^2)")  # Data S1 Parameters (p0_50 = 2.6455026455026456e-05 molecule/micrometer^2)
    a_t_cell <- fixed(1.513104119304374e-08); label("Surface area of the T cell calculated based on the average T cell diameter (Chapman 1981, PMID: 6975780) (dm^2)")  # Data S1 Parameters (A_Tcell = 151.31041193043737 micrometer^2)
    a_cancer_cell <- fixed(9.079202768874503e-08); label("Surface area of the Cancer cell calculated based on the average cancer cell diameter (Abramczyk 2015, PMID: 25730442) (dm^2)")  # Data S1 Parameters (A_cell = 907.9202768874502 micrometer^2)
    a_apc <- fixed(9.000000000000001e-08); label("Surface area of the APC (Agrawal and Linderman 1996, PMID: 8944895) (dm^2)")  # Data S1 Parameters (A_APC = 900.0 micrometer^2)
    p0_c1 <- fixed(0.00054); label("Concentration of P0 in C1 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P0_C1 = 5.4e-13 mole/cell)
    p0_c2 <- fixed(0.00054); label("Concentration of P0 in C2 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P0_C2 = 5.4e-13 mole/cell)
    p0_c3 <- fixed(0.00054); label("Concentration of P0 in C3 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P0_C3 = 5.4e-13 mole/cell)
    p0_c4 <- fixed(0.00054); label("Concentration of P0 in C4 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P0_C4 = 5.4e-13 mole/cell)
    p0_c5 <- fixed(0.00054); label("Concentration of P0 in C5 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P0_C5 = 5.4e-13 mole/cell)
    k_m1p0_tcr_on <- fixed(5203129616.640002); label("Rate of TCR binding to MHC-peptide complex (Lever 2014, PMID: 25145757) (dm^2/(nmol*day))")  # Data S1 Parameters (k_M1p0_TCR_on = 1.0 1/(second*molecule/micrometer^2))
    k_m1p0_tcr_off <- fixed(86400); label("Rate of TCR unbinding from MHC-peptide complex (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p0_TCR_off = 1.0 1/second)
    k_m1p0_tcr_p <- fixed(86400); label("Rate of MHC-peptide-TCR complex modification (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p0_TCR_p = 1.0 1/second)
    k_m1p0_tcr_nonsignal <- fixed(7776); label("Rate of MHC-peptide-TCR complex with maximal modification that leads to non-signaling(Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (phi_M1p0_TCR = 0.09 1/second)
    n_m1p0_tcr <- fixed(10); label("Number of modifcation steps for MHC-peptide-TCR complex (Lever 2014, PMID: 25145757) (unitless)")  # Data S1 Parameters (N_M1p0_TCR = 10.0 dimensionless)
    tcr_p0_total <- fixed(0.0017238567613680398); label("Total number of TCR molecules per naive T cell calculated based on the number of molecules for TCR (Lever 2014, PMID: 25145757) and T cell surface area (nmol/dm^2)")  # Data S1 Parameters (TCR_p0_tot = 103.81308067036068 molecule/micrometer^2)
    k_p1_up <- fixed(14.4); label("Rate of antigen uptake by APCs (Chen 2014, PMID: 25184733) (1/(cell*day))")  # Data S1 Parameters (k_P1_up = 14.4 1/day/cell)
    k_xp1_deg <- fixed(2); label("Rate of extracellular antigen degradation (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_xP1_deg = 2.0 1/day)
    k_antigen1_deg <- fixed(17.28); label("Rate of endosomal antigen degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_P1_deg = 17.28 1/day)
    k_epitope1_deg <- fixed(144); label("Rate of endosomal epitope degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_p1_deg = 144.0 1/day)
    k_p1_on <- fixed(0.000144); label("Rate of antigen-MHC binding (Agrawal and Linderman 1996, PMID: 8944895) (L/(nmol*day))")  # Data S1 Parameters (k_P1_on = 144000.0 1/day/molarity)
    k_p1_d1 <- fixed(10); label("Antigen-MHC kd (Stone 2015, PMID: 25618219) (nmol/L)")  # Data S1 Parameters (k_P1_d1 = 1e-08 molarity)
    p1_50 <- fixed(4.392960495168906e-10); label("calculated based on the number of molecules for half-maximal T cell activation (Kimachi 1997, PMID: 9464819) and synapse surface area (nmol/dm^2)")  # Data S1 Parameters (p1_50 = 2.6455026455026456e-05 molecule/micrometer^2)
    p1_c1 <- fixed(6.75e-05); label("Concentration of P1 in C1 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P1_C1 = 6.75e-14 mole/cell)
    p1_c2 <- fixed(6.75e-05); label("Concentration of P1 in C2 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P1_C2 = 6.75e-14 mole/cell)
    p1_c3 <- fixed(6.75e-05); label("Concentration of P1 in C3 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P1_C3 = 6.75e-14 mole/cell)
    p1_c4 <- fixed(6.75e-05); label("Concentration of P1 in C4 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P1_C4 = 6.75e-14 mole/cell)
    p1_c5 <- fixed(6.75e-05); label("Concentration of P1 in C5 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P1_C5 = 6.75e-14 mole/cell)
    k_m1p1_tcr_on <- fixed(5203129616.640002); label("Rate of TCR binding to MHC-peptide complex (Lever 2014, PMID: 25145757) (dm^2/(nmol*day))")  # Data S1 Parameters (k_M1p1_TCR_on = 1.0 1/(second*molecule/micrometer^2))
    k_m1p1_tcr_off <- fixed(86400); label("Rate of TCR unbinding from MHC-peptide complex (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p1_TCR_off = 1.0 1/second)
    k_m1p1_tcr_p <- fixed(86400); label("Rate of MHC-peptide-TCR complex modification (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p1_TCR_p = 1.0 1/second)
    k_m1p1_tcr_nonsignal <- fixed(7776); label("Rate of MHC-peptide-TCR complex with maximal modification that leads to non-signaling(Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (phi_M1p1_TCR = 0.09 1/second)
    n_m1p1_tcr <- fixed(10); label("Number of modifcation steps for MHC-peptide-TCR complex (Lever 2014, PMID: 25145757) (unitless)")  # Data S1 Parameters (N_M1p1_TCR = 10.0 dimensionless)
    tcr_p1_total <- fixed(0.0017238567613680398); label("Total number of TCR molecules per naive T cell calculated based on the number of molecules for TCR (Lever 2014, PMID: 25145757) and T cell surface area (nmol/dm^2)")  # Data S1 Parameters (TCR_p1_tot = 103.81308067036068 molecule/micrometer^2)
    k_p2_up <- fixed(14.4); label("Rate of antigen uptake by APCs (Chen 2014, PMID: 25184733) (1/(cell*day))")  # Data S1 Parameters (k_P2_up = 14.4 1/day/cell)
    k_xp2_deg <- fixed(2); label("Rate of extracellular antigen degradation (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_xP2_deg = 2.0 1/day)
    k_antigen2_deg <- fixed(17.28); label("Rate of endosomal antigen degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_P2_deg = 17.28 1/day)
    k_epitope2_deg <- fixed(144); label("Rate of endosomal epitope degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_p2_deg = 144.0 1/day)
    k_p2_on <- fixed(0.000144); label("Rate of antigen-MHC binding (Agrawal and Linderman 1996, PMID: 8944895) (L/(nmol*day))")  # Data S1 Parameters (k_P2_on = 144000.0 1/day/molarity)
    k_p2_d1 <- fixed(10); label("Antigen-MHC kd (Stone 2015, PMID: 25618219) (nmol/L)")  # Data S1 Parameters (k_P2_d1 = 1e-08 molarity)
    p2_50 <- fixed(4.392960495168906e-10); label("calculated based on the number of molecules for half-maximal T cell activation (Kimachi 1997, PMID: 9464819) and synapse surface area (nmol/dm^2)")  # Data S1 Parameters (p2_50 = 2.6455026455026456e-05 molecule/micrometer^2)
    p2_c1 <- fixed(6.75e-05); label("Concentration of P2 in C1 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P2_C1 = 6.75e-14 mole/cell)
    p2_c2 <- fixed(6.75e-05); label("Concentration of P2 in C2 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P2_C2 = 6.75e-14 mole/cell)
    p2_c3 <- fixed(6.75e-05); label("Concentration of P2 in C3 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P2_C3 = 6.75e-14 mole/cell)
    p2_c4 <- fixed(6.75e-05); label("Concentration of P2 in C4 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P2_C4 = 6.75e-14 mole/cell)
    p2_c5 <- fixed(6.75e-05); label("Concentration of P2 in C5 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P2_C5 = 6.75e-14 mole/cell)
    k_m1p2_tcr_on <- fixed(5203129616.640002); label("Rate of TCR binding to MHC-peptide complex (Lever 2014, PMID: 25145757) (dm^2/(nmol*day))")  # Data S1 Parameters (k_M1p2_TCR_on = 1.0 1/(second*molecule/micrometer^2))
    k_m1p2_tcr_off <- fixed(86400); label("Rate of TCR unbinding from MHC-peptide complex (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p2_TCR_off = 1.0 1/second)
    k_m1p2_tcr_p <- fixed(86400); label("Rate of MHC-peptide-TCR complex modification (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p2_TCR_p = 1.0 1/second)
    k_m1p2_tcr_nonsignal <- fixed(7776); label("Rate of MHC-peptide-TCR complex with maximal modification that leads to non-signaling(Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (phi_M1p2_TCR = 0.09 1/second)
    n_m1p2_tcr <- fixed(10); label("Number of modifcation steps for MHC-peptide-TCR complex (Lever 2014, PMID: 25145757) (unitless)")  # Data S1 Parameters (N_M1p2_TCR = 10.0 dimensionless)
    tcr_p2_total <- fixed(0.0017238567613680398); label("Total number of TCR molecules per naive T cell calculated based on the number of molecules for TCR (Lever 2014, PMID: 25145757) and T cell surface area (nmol/dm^2)")  # Data S1 Parameters (TCR_p2_tot = 103.81308067036068 molecule/micrometer^2)
    k_p3_up <- fixed(14.4); label("Rate of antigen uptake by APCs (Chen 2014, PMID: 25184733) (1/(cell*day))")  # Data S1 Parameters (k_P3_up = 14.4 1/day/cell)
    k_xp3_deg <- fixed(2); label("Rate of extracellular antigen degradation (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_xP3_deg = 2.0 1/day)
    k_antigen3_deg <- fixed(17.28); label("Rate of endosomal antigen degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_P3_deg = 17.28 1/day)
    k_epitope3_deg <- fixed(144); label("Rate of endosomal epitope degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_p3_deg = 144.0 1/day)
    k_p3_on <- fixed(0.000144); label("Rate of antigen-MHC binding (Agrawal and Linderman 1996, PMID: 8944895) (L/(nmol*day))")  # Data S1 Parameters (k_P3_on = 144000.0 1/day/molarity)
    k_p3_d1 <- fixed(10); label("Antigen-MHC kd (Stone 2015, PMID: 25618219) (nmol/L)")  # Data S1 Parameters (k_P3_d1 = 1e-08 molarity)
    p3_50 <- fixed(4.392960495168906e-10); label("calculated based on the number of molecules for half-maximal T cell activation (Kimachi 1997, PMID: 9464819) and synapse surface area (nmol/dm^2)")  # Data S1 Parameters (p3_50 = 2.6455026455026456e-05 molecule/micrometer^2)
    p3_c1 <- fixed(6.75e-05); label("Concentration of P3 in C1 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P3_C1 = 6.75e-14 mole/cell)
    p3_c2 <- fixed(6.75e-05); label("Concentration of P3 in C2 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P3_C2 = 6.75e-14 mole/cell)
    p3_c3 <- fixed(6.75e-05); label("Concentration of P3 in C3 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P3_C3 = 6.75e-14 mole/cell)
    p3_c4 <- fixed(6.75e-05); label("Concentration of P3 in C4 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P3_C4 = 6.75e-14 mole/cell)
    p3_c5 <- fixed(6.75e-05); label("Concentration of P3 in C5 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P3_C5 = 6.75e-14 mole/cell)
    k_m1p3_tcr_on <- fixed(5203129616.640002); label("Rate of TCR binding to MHC-peptide complex (Lever 2014, PMID: 25145757) (dm^2/(nmol*day))")  # Data S1 Parameters (k_M1p3_TCR_on = 1.0 1/(second*molecule/micrometer^2))
    k_m1p3_tcr_off <- fixed(86400); label("Rate of TCR unbinding from MHC-peptide complex (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p3_TCR_off = 1.0 1/second)
    k_m1p3_tcr_p <- fixed(86400); label("Rate of MHC-peptide-TCR complex modification (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p3_TCR_p = 1.0 1/second)
    k_m1p3_tcr_nonsignal <- fixed(7776); label("Rate of MHC-peptide-TCR complex with maximal modification that leads to non-signaling(Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (phi_M1p3_TCR = 0.09 1/second)
    n_m1p3_tcr <- fixed(10); label("Number of modifcation steps for MHC-peptide-TCR complex (Lever 2014, PMID: 25145757) (unitless)")  # Data S1 Parameters (N_M1p3_TCR = 10.0 dimensionless)
    tcr_p3_total <- fixed(0.0017238567613680398); label("Total number of TCR molecules per naive T cell calculated based on the number of molecules for TCR (Lever 2014, PMID: 25145757) and T cell surface area (nmol/dm^2)")  # Data S1 Parameters (TCR_p3_tot = 103.81308067036068 molecule/micrometer^2)
    k_p4_up <- fixed(14.4); label("Rate of antigen uptake by APCs (Chen 2014, PMID: 25184733) (1/(cell*day))")  # Data S1 Parameters (k_P4_up = 14.4 1/day/cell)
    k_xp4_deg <- fixed(2); label("Rate of extracellular antigen degradation (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_xP4_deg = 2.0 1/day)
    k_antigen4_deg <- fixed(17.28); label("Rate of endosomal antigen degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_P4_deg = 17.28 1/day)
    k_epitope4_deg <- fixed(144); label("Rate of endosomal epitope degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_p4_deg = 144.0 1/day)
    k_p4_on <- fixed(0.000144); label("Rate of antigen-MHC binding (Agrawal and Linderman 1996, PMID: 8944895) (L/(nmol*day))")  # Data S1 Parameters (k_P4_on = 144000.0 1/day/molarity)
    k_p4_d1 <- fixed(10); label("Antigen-MHC kd (Stone 2015, PMID: 25618219) (nmol/L)")  # Data S1 Parameters (k_P4_d1 = 1e-08 molarity)
    p4_50 <- fixed(4.392960495168906e-10); label("calculated based on the number of molecules for half-maximal T cell activation (Kimachi 1997, PMID: 9464819) and synapse surface area (nmol/dm^2)")  # Data S1 Parameters (p4_50 = 2.6455026455026456e-05 molecule/micrometer^2)
    p4_c1 <- fixed(6.75e-05); label("Concentration of P4 in C1 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P4_C1 = 6.75e-14 mole/cell)
    p4_c2 <- fixed(6.75e-05); label("Concentration of P4 in C2 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P4_C2 = 6.75e-14 mole/cell)
    p4_c3 <- fixed(6.75e-05); label("Concentration of P4 in C3 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P4_C3 = 6.75e-14 mole/cell)
    p4_c4 <- fixed(6.75e-05); label("Concentration of P4 in C4 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P4_C4 = 6.75e-14 mole/cell)
    p4_c5 <- fixed(6.75e-05); label("Concentration of P4 in C5 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P4_C5 = 6.75e-14 mole/cell)
    k_m1p4_tcr_on <- fixed(5203129616.640002); label("Rate of TCR binding to MHC-peptide complex (Lever 2014, PMID: 25145757) (dm^2/(nmol*day))")  # Data S1 Parameters (k_M1p4_TCR_on = 1.0 1/(second*molecule/micrometer^2))
    k_m1p4_tcr_off <- fixed(86400); label("Rate of TCR unbinding from MHC-peptide complex (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p4_TCR_off = 1.0 1/second)
    k_m1p4_tcr_p <- fixed(86400); label("Rate of MHC-peptide-TCR complex modification (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p4_TCR_p = 1.0 1/second)
    k_m1p4_tcr_nonsignal <- fixed(7776); label("Rate of MHC-peptide-TCR complex with maximal modification that leads to non-signaling(Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (phi_M1p4_TCR = 0.09 1/second)
    n_m1p4_tcr <- fixed(10); label("Number of modifcation steps for MHC-peptide-TCR complex (Lever 2014, PMID: 25145757) (unitless)")  # Data S1 Parameters (N_M1p4_TCR = 10.0 dimensionless)
    tcr_p4_total <- fixed(0.0017238567613680398); label("Total number of TCR molecules per naive T cell calculated based on the number of molecules for TCR (Lever 2014, PMID: 25145757) and T cell surface area (nmol/dm^2)")  # Data S1 Parameters (TCR_p4_tot = 103.81308067036068 molecule/micrometer^2)
    k_p5_up <- fixed(14.4); label("Rate of antigen uptake by APCs (Chen 2014, PMID: 25184733) (1/(cell*day))")  # Data S1 Parameters (k_P5_up = 14.4 1/day/cell)
    k_xp5_deg <- fixed(2); label("Rate of extracellular antigen degradation (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_xP5_deg = 2.0 1/day)
    k_antigen5_deg <- fixed(17.28); label("Rate of endosomal antigen degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_P5_deg = 17.28 1/day)
    k_epitope5_deg <- fixed(144); label("Rate of endosomal epitope degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_p5_deg = 144.0 1/day)
    k_p5_on <- fixed(0.000144); label("Rate of antigen-MHC binding (Agrawal and Linderman 1996, PMID: 8944895) (L/(nmol*day))")  # Data S1 Parameters (k_P5_on = 144000.0 1/day/molarity)
    k_p5_d1 <- fixed(10); label("Antigen-MHC kd (Stone 2015, PMID: 25618219) (nmol/L)")  # Data S1 Parameters (k_P5_d1 = 1e-08 molarity)
    p5_50 <- fixed(4.392960495168906e-10); label("calculated based on the number of molecules for half-maximal T cell activation (Kimachi 1997, PMID: 9464819) and synapse surface area (nmol/dm^2)")  # Data S1 Parameters (p5_50 = 2.6455026455026456e-05 molecule/micrometer^2)
    p5_c1 <- fixed(6.75e-05); label("Concentration of P5 in C1 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P5_C1 = 6.75e-14 mole/cell)
    p5_c2 <- fixed(6.75e-05); label("Concentration of P5 in C2 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P5_C2 = 6.75e-14 mole/cell)
    p5_c3 <- fixed(6.75e-05); label("Concentration of P5 in C3 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P5_C3 = 6.75e-14 mole/cell)
    p5_c4 <- fixed(6.75e-05); label("Concentration of P5 in C4 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P5_C4 = 6.75e-14 mole/cell)
    p5_c5 <- fixed(6.75e-05); label("Concentration of P5 in C5 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P5_C5 = 6.75e-14 mole/cell)
    k_m1p5_tcr_on <- fixed(5203129616.640002); label("Rate of TCR binding to MHC-peptide complex (Lever 2014, PMID: 25145757) (dm^2/(nmol*day))")  # Data S1 Parameters (k_M1p5_TCR_on = 1.0 1/(second*molecule/micrometer^2))
    k_m1p5_tcr_off <- fixed(86400); label("Rate of TCR unbinding from MHC-peptide complex (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p5_TCR_off = 1.0 1/second)
    k_m1p5_tcr_p <- fixed(86400); label("Rate of MHC-peptide-TCR complex modification (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p5_TCR_p = 1.0 1/second)
    k_m1p5_tcr_nonsignal <- fixed(7776); label("Rate of MHC-peptide-TCR complex with maximal modification that leads to non-signaling(Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (phi_M1p5_TCR = 0.09 1/second)
    n_m1p5_tcr <- fixed(10); label("Number of modifcation steps for MHC-peptide-TCR complex (Lever 2014, PMID: 25145757) (unitless)")  # Data S1 Parameters (N_M1p5_TCR = 10.0 dimensionless)
    tcr_p5_total <- fixed(0.0017238567613680398); label("Total number of TCR molecules per naive T cell calculated based on the number of molecules for TCR (Lever 2014, PMID: 25145757) and T cell surface area (nmol/dm^2)")  # Data S1 Parameters (TCR_p5_tot = 103.81308067036068 molecule/micrometer^2)
    k_p6_up <- fixed(14.4); label("Rate of antigen uptake by APCs (Chen 2014, PMID: 25184733) (1/(cell*day))")  # Data S1 Parameters (k_P6_up = 14.4 1/day/cell)
    k_xp6_deg <- fixed(2); label("Rate of extracellular antigen degradation (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_xP6_deg = 2.0 1/day)
    k_antigen6_deg <- fixed(17.28); label("Rate of endosomal antigen degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_P6_deg = 17.28 1/day)
    k_epitope6_deg <- fixed(144); label("Rate of endosomal epitope degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_p6_deg = 144.0 1/day)
    k_p6_on <- fixed(0.000144); label("Rate of antigen-MHC binding (Agrawal and Linderman 1996, PMID: 8944895) (L/(nmol*day))")  # Data S1 Parameters (k_P6_on = 144000.0 1/day/molarity)
    k_p6_d1 <- fixed(10); label("Antigen-MHC kd (Stone 2015, PMID: 25618219) (nmol/L)")  # Data S1 Parameters (k_P6_d1 = 1e-08 molarity)
    p6_50 <- fixed(4.392960495168906e-10); label("calculated based on the number of molecules for half-maximal T cell activation (Kimachi 1997, PMID: 9464819) and synapse surface area (nmol/dm^2)")  # Data S1 Parameters (p6_50 = 2.6455026455026456e-05 molecule/micrometer^2)
    p6_c1 <- fixed(6.75e-05); label("Concentration of P6 in C1 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P6_C1 = 6.75e-14 mole/cell)
    p6_c2 <- fixed(6.75e-05); label("Concentration of P6 in C2 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P6_C2 = 6.75e-14 mole/cell)
    p6_c3 <- fixed(6.75e-05); label("Concentration of P6 in C3 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P6_C3 = 6.75e-14 mole/cell)
    p6_c4 <- fixed(6.75e-05); label("Concentration of P6 in C4 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P6_C4 = 6.75e-14 mole/cell)
    p6_c5 <- fixed(6.75e-05); label("Concentration of P6 in C5 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P6_C5 = 6.75e-14 mole/cell)
    k_m1p6_tcr_on <- fixed(5203129616.640002); label("Rate of TCR binding to MHC-peptide complex (Lever 2014, PMID: 25145757) (dm^2/(nmol*day))")  # Data S1 Parameters (k_M1p6_TCR_on = 1.0 1/(second*molecule/micrometer^2))
    k_m1p6_tcr_off <- fixed(86400); label("Rate of TCR unbinding from MHC-peptide complex (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p6_TCR_off = 1.0 1/second)
    k_m1p6_tcr_p <- fixed(86400); label("Rate of MHC-peptide-TCR complex modification (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p6_TCR_p = 1.0 1/second)
    k_m1p6_tcr_nonsignal <- fixed(7776); label("Rate of MHC-peptide-TCR complex with maximal modification that leads to non-signaling(Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (phi_M1p6_TCR = 0.09 1/second)
    n_m1p6_tcr <- fixed(10); label("Number of modifcation steps for MHC-peptide-TCR complex (Lever 2014, PMID: 25145757) (unitless)")  # Data S1 Parameters (N_M1p6_TCR = 10.0 dimensionless)
    tcr_p6_total <- fixed(0.0017238567613680398); label("Total number of TCR molecules per naive T cell calculated based on the number of molecules for TCR (Lever 2014, PMID: 25145757) and T cell surface area (nmol/dm^2)")  # Data S1 Parameters (TCR_p6_tot = 103.81308067036068 molecule/micrometer^2)
    k_p7_up <- fixed(14.4); label("Rate of antigen uptake by APCs (Chen 2014, PMID: 25184733) (1/(cell*day))")  # Data S1 Parameters (k_P7_up = 14.4 1/day/cell)
    k_xp7_deg <- fixed(2); label("Rate of extracellular antigen degradation (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_xP7_deg = 2.0 1/day)
    k_antigen7_deg <- fixed(17.28); label("Rate of endosomal antigen degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_P7_deg = 17.28 1/day)
    k_epitope7_deg <- fixed(144); label("Rate of endosomal epitope degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_p7_deg = 144.0 1/day)
    k_p7_on <- fixed(0.000144); label("Rate of antigen-MHC binding (Agrawal and Linderman 1996, PMID: 8944895) (L/(nmol*day))")  # Data S1 Parameters (k_P7_on = 144000.0 1/day/molarity)
    k_p7_d1 <- fixed(10); label("Antigen-MHC kd (Stone 2015, PMID: 25618219) (nmol/L)")  # Data S1 Parameters (k_P7_d1 = 1e-08 molarity)
    p7_50 <- fixed(4.392960495168906e-10); label("calculated based on the number of molecules for half-maximal T cell activation (Kimachi 1997, PMID: 9464819) and synapse surface area (nmol/dm^2)")  # Data S1 Parameters (p7_50 = 2.6455026455026456e-05 molecule/micrometer^2)
    p7_c1 <- fixed(6.75e-05); label("Concentration of P7 in C1 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P7_C1 = 6.75e-14 mole/cell)
    p7_c2 <- fixed(6.75e-05); label("Concentration of P7 in C2 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P7_C2 = 6.75e-14 mole/cell)
    p7_c3 <- fixed(6.75e-05); label("Concentration of P7 in C3 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P7_C3 = 6.75e-14 mole/cell)
    p7_c4 <- fixed(6.75e-05); label("Concentration of P7 in C4 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P7_C4 = 6.75e-14 mole/cell)
    p7_c5 <- fixed(6.75e-05); label("Concentration of P7 in C5 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P7_C5 = 6.75e-14 mole/cell)
    k_m1p7_tcr_on <- fixed(5203129616.640002); label("Rate of TCR binding to MHC-peptide complex (Lever 2014, PMID: 25145757) (dm^2/(nmol*day))")  # Data S1 Parameters (k_M1p7_TCR_on = 1.0 1/(second*molecule/micrometer^2))
    k_m1p7_tcr_off <- fixed(86400); label("Rate of TCR unbinding from MHC-peptide complex (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p7_TCR_off = 1.0 1/second)
    k_m1p7_tcr_p <- fixed(86400); label("Rate of MHC-peptide-TCR complex modification (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p7_TCR_p = 1.0 1/second)
    k_m1p7_tcr_nonsignal <- fixed(7776); label("Rate of MHC-peptide-TCR complex with maximal modification that leads to non-signaling(Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (phi_M1p7_TCR = 0.09 1/second)
    n_m1p7_tcr <- fixed(10); label("Number of modifcation steps for MHC-peptide-TCR complex (Lever 2014, PMID: 25145757) (unitless)")  # Data S1 Parameters (N_M1p7_TCR = 10.0 dimensionless)
    tcr_p7_total <- fixed(0.0017238567613680398); label("Total number of TCR molecules per naive T cell calculated based on the number of molecules for TCR (Lever 2014, PMID: 25145757) and T cell surface area (nmol/dm^2)")  # Data S1 Parameters (TCR_p7_tot = 103.81308067036068 molecule/micrometer^2)
    k_p8_up <- fixed(14.4); label("Rate of antigen uptake by APCs (Chen 2014, PMID: 25184733) (1/(cell*day))")  # Data S1 Parameters (k_P8_up = 14.4 1/day/cell)
    k_xp8_deg <- fixed(2); label("Rate of extracellular antigen degradation (Palsson 2013, PMID: 24074340) (1/day)")  # Data S1 Parameters (k_xP8_deg = 2.0 1/day)
    k_antigen8_deg <- fixed(17.28); label("Rate of endosomal antigen degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_P8_deg = 17.28 1/day)
    k_epitope8_deg <- fixed(144); label("Rate of endosomal epitope degradation (Chen 2014, PMID: 25184733) (1/day)")  # Data S1 Parameters (k_p8_deg = 144.0 1/day)
    k_p8_on <- fixed(0.000144); label("Rate of antigen-MHC binding (Agrawal and Linderman 1996, PMID: 8944895) (L/(nmol*day))")  # Data S1 Parameters (k_P8_on = 144000.0 1/day/molarity)
    k_p8_d1 <- fixed(10); label("Antigen-MHC kd (Stone 2015, PMID: 25618219) (nmol/L)")  # Data S1 Parameters (k_P8_d1 = 1e-08 molarity)
    p8_50 <- fixed(4.392960495168906e-10); label("calculated based on the number of molecules for half-maximal T cell activation (Kimachi 1997, PMID: 9464819) and synapse surface area (nmol/dm^2)")  # Data S1 Parameters (p8_50 = 2.6455026455026456e-05 molecule/micrometer^2)
    p8_c1 <- fixed(6.75e-05); label("Concentration of P8 in C1 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P8_C1 = 6.75e-14 mole/cell)
    p8_c2 <- fixed(6.75e-05); label("Concentration of P8 in C2 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P8_C2 = 6.75e-14 mole/cell)
    p8_c3 <- fixed(6.75e-05); label("Concentration of P8 in C3 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P8_C3 = 6.75e-14 mole/cell)
    p8_c4 <- fixed(6.75e-05); label("Concentration of P8 in C4 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P8_C4 = 6.75e-14 mole/cell)
    p8_c5 <- fixed(6.75e-05); label("Concentration of P8 in C5 (estimated by 2.7e6 proteins/um^3 in a cancer cell (Milo 2013, PMID: 24114984) * cancer cell volume / Avogadro constant) (nmol/cell)")  # Data S1 Parameters (P8_C5 = 6.75e-14 mole/cell)
    k_m1p8_tcr_on <- fixed(5203129616.640002); label("Rate of TCR binding to MHC-peptide complex (Lever 2014, PMID: 25145757) (dm^2/(nmol*day))")  # Data S1 Parameters (k_M1p8_TCR_on = 1.0 1/(second*molecule/micrometer^2))
    k_m1p8_tcr_off <- fixed(86400); label("Rate of TCR unbinding from MHC-peptide complex (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p8_TCR_off = 1.0 1/second)
    k_m1p8_tcr_p <- fixed(86400); label("Rate of MHC-peptide-TCR complex modification (Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (k_M1p8_TCR_p = 1.0 1/second)
    k_m1p8_tcr_nonsignal <- fixed(7776); label("Rate of MHC-peptide-TCR complex with maximal modification that leads to non-signaling(Lever 2014, PMID: 25145757) (1/day)")  # Data S1 Parameters (phi_M1p8_TCR = 0.09 1/second)
    n_m1p8_tcr <- fixed(10); label("Number of modifcation steps for MHC-peptide-TCR complex (Lever 2014, PMID: 25145757) (unitless)")  # Data S1 Parameters (N_M1p8_TCR = 10.0 dimensionless)
    tcr_p8_total <- fixed(0.0017238567613680398); label("Total number of TCR molecules per naive T cell calculated based on the number of molecules for TCR (Lever 2014, PMID: 25145757) and T cell surface area (nmol/dm^2)")  # Data S1 Parameters (TCR_p8_tot = 103.81308067036068 molecule/micrometer^2)
    kon_pd1_pdl1 <- fixed(518400000); label("kon of PD1-PDL1 binding kon for PD1-PDL1 (Cheng 2013, PMID: 23417675) (dm^2/(nmol*day))")  # Data S1 Parameters (kon_PD1_PDL1 = 0.06 1/(micromolarity*nanometer*second))
    q_P_aPD1 <- fixed(0.791424); label("Volumetric flow rate of aPD1 between central and peripheral compartment(Ahamadi 2016, PMID: 27863186) (L/day)")  # Data S1 Parameters (q_P_aPD1 = 9.16e-06 liter/second)
    q_T_aPD1 <- fixed(0.00736128); label("Volumetric flow rate of aPD1 between central and tumor compartment(Wang 2019, PMID: 31218069) (L/day)")  # Data S1 Parameters (q_T_aPD1 = 8.52e-05 milliliter/second)
    q_lymph_node_apd1 <- fixed(0.0002808); label("Volumetric flow rate of aPD1 between central and TDLN compartment(Meijer 2017, PMID: 28510992) (L/day)")  # Data S1 Parameters (q_LN_aPD1 = 3.25e-06 milliliter/second)
    q_LD_aPD1 <- fixed(2.16); label("Rate of lymphatic drainage of aPD1 from TDLN to central compartment(Zhu 1996, PMID: 8706023) (1/day)")  # Data S1 Parameters (q_LD_aPD1 = 0.0015 1/minute)
    k_cl_apd1 <- fixed(0.315); label("Clearance rate of aPD1 from central compartment(Ahamadi 2016, PMID: 27863186) (L/day)")  # Data S1 Parameters (k_cl_aPD1 = 0.315 liter/day)
    f_volume_available_c_apd1 <- fixed(0.698); label("Volume fraction of interstitial space available to aPD1 in central compartment(Ahamadi 2016, PMID: 27863186) (unitless)")  # Data S1 Parameters (gamma_C_aPD1 = 0.698 dimensionless)
    f_volume_available_p_apd1 <- fixed(0.0789); label("Volume fraction of interstitial space available to aPD1 in peripheral compartment(Ahamadi 2016, PMID: 27863186) (unitless)")  # Data S1 Parameters (gamma_P_aPD1 = 0.0789 dimensionless)
    f_volume_available_t_apd1 <- fixed(0.522); label("Volume fraction of interstitial space available to aPD1 in tumor compartment(Coghlin 2010, PMID: 20125040; Finley 2015, PMID: 26783500) (unitless)")  # Data S1 Parameters (gamma_T_aPD1 = 0.522 dimensionless)
    f_volume_available_ln_apd1 <- fixed(0.2); label("Volume fraction of interstitial space available to aPD1 in TDLN compartment(Wang 2019, PMID: 31218069) (unitless)")  # Data S1 Parameters (gamma_LN_aPD1 = 0.2 dimensionless)
    q_P_aPDL1 <- fixed(0.75168); label("Volumetric flow rate of aPDL1 between central and peripheral compartment(Stroh 2017, PMID: 27981577) (L/day)")  # Data S1 Parameters (q_P_aPDL1 = 8.7e-06 liter/second)
    q_T_aPDL1 <- fixed(0.00736128); label("Volumetric flow rate of aPDL1 between central and tumor compartment(Wang 2019, PMID: 31218069) (L/day)")  # Data S1 Parameters (q_T_aPDL1 = 8.52e-05 milliliter/second)
    q_lymph_node_apdl1 <- fixed(0.0002808); label("Volumetric flow rate of aPDL1 between central and TDLN compartment(Meijer 2017, PMID: 28510992) (L/day)")  # Data S1 Parameters (q_LN_aPDL1 = 3.25e-06 milliliter/second)
    q_LD_aPDL1 <- fixed(2.16); label("Rate of lymphatic drainage of aPDL1 from TDLN to central compartment(Zhu 1996, PMID: 8706023) (1/day)")  # Data S1 Parameters (q_LD_aPDL1 = 0.0015 1/minute)
    k_cl_apdl1 <- fixed(0.324); label("Clearance rate of aPDL1 from central compartment(Stroh 2017, PMID: 27981577) (L/day)")  # Data S1 Parameters (k_cl_aPDL1 = 0.324 liter/day)
    f_volume_available_c_apdl1 <- fixed(0.61); label("Volume fraction of interstitial space available to aPDL1 in central compartment(Stroh 2017, PMID: 27981577) (unitless)")  # Data S1 Parameters (gamma_C_aPDL1 = 0.61 dimensionless)
    f_volume_available_p_apdl1 <- fixed(0.068); label("Volume fraction of interstitial space available to aPDL1 in peripheral compartment(Stroh 2017, PMID: 27981577) (unitless)")  # Data S1 Parameters (gamma_P_aPDL1 = 0.068 dimensionless)
    f_volume_available_t_apdl1 <- fixed(0.522); label("Volume fraction of interstitial space available to aPDL1 in tumor compartment(Coghlin 2010, PMID: 20125040; Finley 2015, PMID: 26783500) (unitless)")  # Data S1 Parameters (gamma_T_aPDL1 = 0.522 dimensionless)
    f_volume_available_ln_apdl1 <- fixed(0.2); label("Volume fraction of interstitial space available to aPDL1 in TDLN compartment(Wang 2019, PMID: 31218069) (unitless)")  # Data S1 Parameters (gamma_LN_aPDL1 = 0.2 dimensionless)
    q_P_aCTLA4 <- fixed(0.4605984); label("Volumetric flow rate of aCTLA4 between central and peripheral compartment(Wang 2014, PMID: 24737343) (L/day)")  # Data S1 Parameters (q_P_aCTLA4 = 5.331e-06 liter/second)
    q_T_aCTLA4 <- fixed(0.00736128); label("Volumetric flow rate of aCTLA4 between central and tumor compartment(Wang 2019, PMID: 31218069) (L/day)")  # Data S1 Parameters (q_T_aCTLA4 = 8.52e-05 milliliter/second)
    q_lymph_node_actla4 <- fixed(0.0002808); label("Volumetric flow rate of aCTLA4 between central and TDLN compartment(Meijer 2017, PMID: 28510992) (L/day)")  # Data S1 Parameters (q_LN_aCTLA4 = 3.25e-06 milliliter/second)
    q_LD_aCTLA4 <- fixed(2.16); label("Rate of lymphatic drainage of aCTLA4 from TDLN to central compartment(Zhu 1996, PMID: 8706023) (1/day)")  # Data S1 Parameters (q_LD_aCTLA4 = 0.0015 1/minute)
    k_cl_actla4 <- fixed(0.3276); label("Clearance rate of aCTLA4 from central compartment(Wang 2014, PMID: 24737343) (L/day)")  # Data S1 Parameters (k_cl_aCTLA4 = 0.3276 liter/day)
    f_volume_available_c_actla4 <- fixed(0.794); label("Volume fraction of interstitial space available to aCTLA4 in central compartment(Wang 2014, PMID: 24737343) (unitless)")  # Data S1 Parameters (gamma_C_aCTLA4 = 0.794 dimensionless)
    f_volume_available_p_actla4 <- fixed(0.062); label("Volume fraction of interstitial space available to aCTLA4 in peripheral compartment(Wang 2014, PMID: 24737343) (unitless)")  # Data S1 Parameters (gamma_P_aCTLA4 = 0.062 dimensionless)
    f_volume_available_t_actla4 <- fixed(0.522); label("Volume fraction of interstitial space available to aCTLA4 in tumor compartment(Coghlin 2010, PMID: 20125040; Finley 2015, PMID: 26783500) (unitless)")  # Data S1 Parameters (gamma_T_aCTLA4 = 0.522 dimensionless)
    f_volume_available_ln_actla4 <- fixed(0.2); label("Volume fraction of interstitial space available to aCTLA4 in TDLN compartment(Wang 2019, PMID: 31218069) (unitless)")  # Data S1 Parameters (gamma_LN_aCTLA4 = 0.2 dimensionless)
    k_out_pdl1 <- fixed(8.302695335869233e-11); label("Expression rate of PDL1 on tumor cells (Mimura 2018, PMID: 29034543) (nmol/day)")  # Data S1 Parameters (k_out_PDL1 = 50000.0 molecule/day)
    k_in_pdl1 <- fixed(1); label("Degradation rate of PDL1 on tumor cells (Hsu 2018, PMID: 30442814) (1/day)")  # Data S1 Parameters (k_in_PDL1 = 1.0 1/day)
    r_pdl1_ifng <- fixed(6); label("Number of folds increase of PDL1 expression by IFNg (Shin 2017, PMID: 27903500) (unitless)")  # Data S1 Parameters (r_PDL1_IFNg = 6.0 dimensionless)
    kon_pd1_pdl2 <- fixed(691200000); label("kon of PD1-PDL2 binding (Cheng 2013, PMID: 23417675) (dm^2/(nmol*day))")  # Data S1 Parameters (kon_PD1_PDL2 = 0.08 1/(micromolarity*nanometer*second))
    kon_pd1_apd1 <- fixed(57.888000000000005); label("kon of PD1-aPD1 binding (Wang 2014, PMID: 24872026; Brown 2020, PMID: 32134960) (L/(nmol*day))")  # Data S1 Parameters (kon_PD1_aPD1 = 670000.0 1/(molarity*second))
    kon_pdl1_apdl1 <- fixed(37.15200000000001); label("kon of PDL1-aPDL1 binding (Wang 2014, PMID: 24872026) (L/(nmol*day))")  # Data S1 Parameters (kon_PDL1_aPDL1 = 430000.0 1/(molarity*second))
    kon_cd28_cd80 <- fixed(1152000000); label("kon of CD28-CD80 binding (van der Merwe 1997, PMID: 9053440) (dm^2/(nmol*day))")  # Data S1 Parameters (kon_CD28_CD80 = 0.13333333333333333 1/(micromolarity*nanometer*second))
    kon_cd28_cd86 <- fixed(4032000000); label("kon of CD28-CD86 binding (Collins 2002, PMID: 12196291) (dm^2/(nmol*day))")  # Data S1 Parameters (kon_CD28_CD86 = 0.4666666666666667 1/(micromolarity*nanometer*second))
    kon_ctla4_cd80 <- fixed(2880000000); label("kon of CTLA4-CD80 binding (van der Merwe 1997, PMID: 9053440) (dm^2/(nmol*day))")  # Data S1 Parameters (kon_CTLA4_CD80 = 0.3333333333333333 1/(micromolarity*nanometer*second))
    kon_ctla4_cd86 <- fixed(5760000000); label("kon of CTLA4-CD86 binding (Jansson 2005, PMID: 16034096; Collins 2002, PMID: 12196291) (dm^2/(nmol*day))")  # Data S1 Parameters (kon_CTLA4_CD86 = 0.6666666666666666 1/(micromolarity*nanometer*second))
    kon_cd80_pdl1 <- fixed(921600000); label("kon of CD80-PDL1 binding (Cheng 2013, PMID: 23417675) (dm^2/(nmol*day))")  # Data S1 Parameters (kon_CD80_PDL1 = 0.10666666666666667 1/(micromolarity*nanometer*second))
    kon_ctla4_actla4 <- fixed(33.09120000000001); label("kon of CTLA4-aCTLA4 binding (Wang 2014, PMID: 24872026) (L/(nmol*day))")  # Data S1 Parameters (kon_CTLA4_aCTLA4 = 383000.0 1/(molarity*second))
    kon_cd80_cd80 <- fixed(1699200.0000000002); label("kon of CD80 self-association (Ikemizu 2000, PMID: 10661405) (dm^2/(nmol*day))")  # Data S1 Parameters (kon_CD80_CD80 = 0.00019666666666666669 1/(micromolarity*nanometer*second))
    koff_pd1_pdl1 <- fixed(127526.4); label("koff of PD1-PDL1 binding calculated based on the measured kd and kon (Cheng 2013, PMID: 23417675) (1/day)")  # Data S1 Parameters (koff_PD1_PDL1 = 1.476 1/second)
    koff_pd1_pdl2 <- fixed(47692.8); label("koff of PD1-PDL2 binding calculated based on the measured kd and kon (Cheng 2013, PMID: 23417675) (1/day)")  # Data S1 Parameters (koff_PD1_PDL2 = 0.552 1/second)
    koff_pd1_apd1 <- fixed(231.55200000000002); label("koff of PD1-aPD1 binding calculated based on the measured kd and kon (Wang 2014, PMID: 24872026; Brown 2020, PMID: 32134960) (1/day)")  # Data S1 Parameters (koff_PD1_aPD1 = 0.00268 1/second)
    koff_pdl1_apdl1 <- fixed(14.860800000000001); label("koff of PDL1-aPDL1 binding calculated based on the measured kd and kon (Wang 2014, PMID: 24872026) (1/day)")  # Data S1 Parameters (koff_PDL1_aPDL1 = 0.000172 1/second)
    koff_cd28_cd80 <- fixed(138240); label("koff of CD28-CD80 binding calculated based on the measured kd and kon (van der Merwe 1997, PMID: 9053440) (1/day)")  # Data S1 Parameters (koff_CD28_CD80 = 1.6 1/second)
    koff_cd28_cd86 <- fixed(2419200); label("koff of CD28-CD86 binding calculated based on the measured kd and kon (Collins 2002, PMID: 12196291) (1/day)")  # Data S1 Parameters (koff_CD28_CD86 = 28.0 1/second)
    koff_ctla4_cd80 <- fixed(36288); label("koff of CTLA4-CD80 binding calculated based on the measured kd and kon (van der Merwe 1997, PMID: 9053440) (1/day)")  # Data S1 Parameters (koff_CTLA4_CD80 = 0.42 1/second)
    koff_ctla4_cd86 <- fixed(449280); label("koff of CTLA4-CD86 binding calculated based on the measured kd and kon (Jansson 2005, PMID: 16034096; Collins 2002, PMID: 12196291) (1/day)")  # Data S1 Parameters (koff_CTLA4_CD86 = 5.2 1/second)
    koff_cd80_pdl1 <- fixed(519782.4); label("koff of CD80-PDL1 binding calculated based on the measured kd and kon (Cheng 2013, PMID: 23417675; Butte 2008, PMID: 18585785) (1/day)")  # Data S1 Parameters (koff_CD80_PDL1 = 6.016 1/second)
    koff_ctla4_actla4 <- fixed(602.25984); label("koff of CTLA4-aCTLA4 binding calculated based on the measured kd and kon (Wang 2014, PMID: 24872026) (1/day)")  # Data S1 Parameters (koff_CTLA4_aCTLA4 = 0.0069706 1/second)
    koff_cd80_cd80 <- fixed(866.5920000000001); label("koff of CD80 self-association calculated based on the measured kd and kon (Ikemizu 2000, PMID: 10661405) (1/day)")  # Data S1 Parameters (koff_CD80_CD80 = 0.01003 1/second)
    crossarm_efficiency_pd1_apd1 <- fixed(3333333309.5322742); label("Antibody cross-arm binding efficiency that also includes the conversion of kon from 3D to 2D (estimated based on Wang 2014, PMID: 24872026) (1/dm)")  # Data S1 Parameters (Chi_PD1_aPD1 = 33.33333309532274 1/nanometer)
    crossarm_efficiency_pdl1_apdl1 <- fixed(3333333309.5322742); label("Antibody cross-arm binding efficiency that also includes the conversion of kon from 3D to 2D (Wang 2014, PMID: 24872026) (1/dm)")  # Data S1 Parameters (Chi_PDL1_aPDL1 = 33.33333309532274 1/nanometer)
    crossarm_efficiency_ctla4_actla4 <- fixed(3333333309.5322742); label("Antibody cross-arm binding efficiency that also includes the conversion of kon from 3D to 2D (estimated) (1/dm)")  # Data S1 Parameters (Chi_CTLA4_aCTLA4 = 33.33333309532274 1/nanometer)
    pd1_50 <- fixed(9.963234403043078e-05); label("PD1/PDL1 concentration for half-maximal T cell inactivation (Jafarnejad 2019, PMID: 31236847) (nmol/dm^2)")  # Data S1 Parameters (PD1_50 = 6.0 molecule/micrometer^2)
    n_pd1 <- fixed(2); label("Hill coefficient for PD1/PDL1 half-maximal T cell inactivation (estimated) (unitless)")  # Data S1 Parameters (n_PD1 = 2.0 dimensionless)
    cd28_cd8x_50 <- fixed(0.0033210781343476926); label("CD28-CD80/CD28-CD86 concentration for half-maximal T cell co-estimulation estimated assuming T cell activation is inhibited by 70% at baseline CTLA-4 expression (Parry 2005, PMID: 16227604) (nmol/dm^2)")  # Data S1 Parameters (CD28_CD8X_50 = 200.0 molecule/micrometer^2)
    n_cd28_cd8x <- fixed(2); label("Hill coefficient for CD28-CD80/CD28-CD86 half-maximal T cell co-estimulation (estimated) (unitless)")  # Data S1 Parameters (n_CD28_CD8X = 2.0 dimensionless)
    t_pd1_total <- fixed(4.632903997415032e-11); label("concentration of PD1 on T cells (Cheng 2013, PMID: 23417675; Mkrtichyan 2012, PMID: 22837483; Gatalica 2014, PMID: 25392179) (nmol)")  # Data S1 Parameters (T_PD1_total = 27900.0 molecule)
    t_cd28_total <- fixed(3.0553918835998774e-10); label("concentration of CD28 on T cells (Jansson 2005, PMID: 16034096) (nmol)")  # Data S1 Parameters (T_CD28_total = 184000.0 molecule)
    t_ctla4_syn <- fixed(1.3284312537390772e-11); label("concentration of CTLA4 on T cells (Jansson 2005, PMID: 16034096) (nmol)")  # Data S1 Parameters (T_CTLA4_syn = 8000.0 molecule)
    t_pdl1_total <- fixed(1.3898711992245096e-10); label("concentration of PDL1 on T cells (Cheng 2013, PMID: 23417675; Mkrtichyan 2012, PMID: 22837483; Gatalica 2014, PMID: 25392179) (nmol)")  # Data S1 Parameters (T_PDL1_total = 83700.0 molecule)
    c1_pdl1_base <- fixed(1.992646880608616e-10); label("baseline number of PDL1 molecules per C1 cell (Cheng 2013, PMID: 23417675; Mkrtichyan 2012, PMID: 22837483; Shin 2017, PMID: 27903500; Gatalica 2014, PMID: 25392179) (nmol)")  # Data S1 Parameters (C1_PDL1_base = 120000.00000000001 molecule)
    r_pdl2c1 <- fixed(0.07); label("PDL2/PDL1 molecule ratio on C1cell (Cheng 2013, PMID: 23417675) (unitless)")  # Data S1 Parameters (r_PDL2C1 = 0.07 dimensionless)
    c1_cd80_total <- fixed(1.3284312537390773e-10); label("number of CD80 molecules per C1 cell (Jansson 2005, PMID: 16034096) (nmol)")  # Data S1 Parameters (C1_CD80_total = 80000.0 molecule)
    c1_cd86_total <- fixed(1.4280635977695081e-09); label("number of CD86 molecules per C1 cell (Jansson 2005, PMID: 16034096) (nmol)")  # Data S1 Parameters (C1_CD86_total = 860000.0 molecule)
    apc_pdl1_base <- fixed(1.992646880608616e-10); label("baseline number of PDL1 molecules per APC cell (Cheng 2013, PMID: 23417675; Mkrtichyan 2012, PMID: 22837483; Shin 2017, PMID: 27903500; Gatalica 2014, PMID: 25392179) (nmol)")  # Data S1 Parameters (APC_PDL1_base = 120000.00000000001 molecule)
    r_pdl2apc <- fixed(0.07); label("PDL2/PDL1 molecule ratio on APCcell (Cheng 2013, PMID: 23417675) (unitless)")  # Data S1 Parameters (r_PDL2APC = 0.07 dimensionless)
    apc_cd80_total <- fixed(1.3284312537390773e-10); label("number of CD80 molecules per APC cell (Jansson 2005, PMID: 16034096) (nmol)")  # Data S1 Parameters (APC_CD80_total = 80000.0 molecule)
    apc_cd86_total <- fixed(1.4280635977695081e-09); label("number of CD86 molecules per APC cell (Jansson 2005, PMID: 16034096) (nmol)")  # Data S1 Parameters (APC_CD86_total = 860000.0 molecule)
    k_th_act <- fixed(10); label("Rate of T helper cell activation (Robertson-Tessi 2012, PMID: 22051568) (1/day)")  # Data S1 Parameters (k_Th_act = 10.0 1/day)
    k_th_treg <- fixed(0.022); label("Th differentiation rate to Treg (Robertson-Tessi 2012, PMID: 22051568) (1/day)")  # Data S1 Parameters (k_Th_Treg = 0.022 1/day)
    k_tgfb_tsec <- fixed(1.2e-10); label("TGF secretion rate by Treg (Liyanage 2002, PMID: 12193750) (nmol/(cell*day))")  # Data S1 Parameters (k_TGFb_Tsec = 1.2e-10 nanomole/cell/day)
    k_tgfb_deg <- fixed(14.3); label("TGF degradtion rate (Robertson-Tessi 2012, PMID: 22051568) (1/day)")  # Data S1 Parameters (k_TGFb_deg = 14.3 1/day)
    tgfb_50 <- fixed(0.07); label("Half-Maximal TGFb level for Th-to-Treg differentiation / chemoresistance development / M1-to-M2 polarization (Robertson-Tessi 2012, PMID: 22051568) (nmol/L)")  # Data S1 Parameters (TGFb_50 = 0.07 nanomolarity)
    tgfb_50_teff <- fixed(0.14); label("Half-Maximal TGFb level for CD8 T cell inhibition (Robertson-Tessi 2012, PMID: 22051568) (nmol/L)")  # Data S1 Parameters (TGFb_50_Teff = 0.14 nanomolarity)
    kc_rec <- fixed(20200000); label("Half-Maximal cancer cell number for T cell recruitment (Pillis 2006, PMID: 16153659) (cell^2)")  # Data S1 Parameters (Kc_rec = 20200000.0 cell^2)
    tgfbase <- fixed(0.016); label("Baseline TGFb level in breast tumor (Ivanovic 2003, PMID: 12751375; Manuyakorn 2008, PMID: 19317336; Panis 2013, PMID: 23393376) (nmol/L)")  # Data S1 Parameters (TGFbase = 0.016 nanomolarity)
    k_ifng_sec <- fixed(5e-13); label("IFNg secretion rate by T helper cell (Autenshlyus 2021, PMID: 34059727; Borj 2017, doi:10.15171/ijbms.2017.05) (nmol/(cell*day))")  # Data S1 Parameters (k_IFNg_sec = 5e-13 nanomole/cell/day)
    k_ifng_deg <- fixed(7.68); label("IFNg degradation rate (Hofstra 1998, PMID: 9806748) (1/day)")  # Data S1 Parameters (k_IFNg_deg = 7.68 1/day)
    ifng_50_ind <- fixed(0.00296); label("Half-Maximal IFNg level for PD-L1 induction (Shin 2017, PMID: 27903500) (nmol/L)")  # Data S1 Parameters (IFNg_50_ind = 2.96 picomolarity)
    k_ccl2_sec <- fixed(1.7e-12); label("rate of CCL2 secretion (Huang 2007, PMID: 17257744; Dutta 2018, PMID: 29594759) (nmol/(cell*day))")  # Data S1 Parameters (k_CCL2_sec = 1.7e-12 nanomole/cell/day)
    k_ccl2_deg <- fixed(1.44); label("rate of CCL2 degradation (Tanimoto 2007, PMID: 18089573) (1/day)")  # Data S1 Parameters (k_CCL2_deg = 0.06 1/hour)
    ccl2_50 <- fixed(0.23); label("Half-maximal CCL2 level of MDSC recruitment (Opalek 2007, PMID: 17888174; Ernst 1994, PMID: 8144933) (nmol/L)")  # Data S1 Parameters (CCL2_50 = 0.23 nanomolarity)
    k_mdsc_mig <- fixed(11000000); label("Rate of MDSC recruitment into the tumor (Diaz-Montero 2009, PMID: 18446337; Huang 2007, PMID: 17257744) (cell/(L*day))")  # Data S1 Parameters (k_MDSC_mig = 11000.0 cell/(milliliter*day))
    k_mdsc_mig_ln1 <- fixed(11000000); label("Rate of MDSC recruitment into the tumor (Estimated based on MDSC abundance in metastatic tumors using transcriptomic data from Siegel 2018, PMID: 29480819) (cell/(L*day))")  # Data S1 Parameters (k_MDSC_mig_Ln1 = 11000.0 cell/(milliliter*day))
    k_mdsc_mig_ln2 <- fixed(11000000); label("Rate of MDSC recruitment into the tumor (Estimated based on MDSC abundance in metastatic tumors using transcriptomic data from Siegel 2018, PMID: 29480819) (cell/(L*day))")  # Data S1 Parameters (k_MDSC_mig_Ln2 = 11000.0 cell/(milliliter*day))
    k_mdsc_mig_other <- fixed(65000000); label("Rate of MDSC recruitment into the tumor (Estimated based on MDSC abundance in metastatic tumors using transcriptomic data from Siegel 2018, PMID: 29480819) (cell/(L*day))")  # Data S1 Parameters (k_MDSC_mig_other = 65000.0 cell/(milliliter*day))
    k_mdsc_death <- fixed(0.015); label("Rate of MDSC death (Lai 2018, PMID: 29735668) (1/day)")  # Data S1 Parameters (k_MDSC_death = 0.015 1/day)
    k_no_deg <- fixed(135); label("rate of NO degradation (Hakim 1996, PMID: 8953625) (1/day)")  # Data S1 Parameters (k_NO_deg = 135.0 1/day)
    k_argi_deg <- fixed(0.173); label("rate of ArgI degradation (Schimke 1964, PMID: 14257612) (1/day)")  # Data S1 Parameters (k_ArgI_deg = 0.173 1/day)
    k_no_sec <- fixed(4.8e-07); label("rate of NO secretion from MDSCs (Serafini 2008, PMID: 18593947) (nmol/(cell*day))")  # Data S1 Parameters (k_NO_sec = 4.8e-07 nanomole/cell/day)
    k_argi_sec <- fixed(14); label("rate of ArgI secretion (Serafini 2008, PMID: 18593947) (nmol/(cell*day))")  # Data S1 Parameters (k_ArgI_sec = 0.014 (mU*microliter)/cell/day)
    argi_50_teff <- fixed(61700000000); label("rate of ArgI-induced T cell death (Serafini 2008, PMID: 18593947) (nmol/L)")  # Data S1 Parameters (ArgI_50_Teff = 61.7 mU)
    no_50_teff <- fixed(0.75); label("rate of NO-induced T cell death (Serafini 2008, PMID: 18593947) (nmol/L)")  # Data S1 Parameters (NO_50_Teff = 0.75 nanomolarity)
    argi_50_treg <- fixed(22100000000); label("Half-maximal ArgI level of Treg expansion (estimated based on Serafini 2008, PMID: 18593947) (nmol/L)")  # Data S1 Parameters (ArgI_50_Treg = 22.1 mU)
    k_mac_mig <- fixed(170000000); label("Recruitment rate of macrophage into tumor compartment (Yang 2018, PMID: 30026826) (cell/(L*day))")  # Data S1 Parameters (k_Mac_mig = 170000.0 cell/(milliliter*day))
    k_m2_pol <- fixed(0.25); label("Rate of M1 to M2 macrophage polarization (estimated assuming that polarization takes roughly 2-3 days) (1/day)")  # Data S1 Parameters (k_M2_pol = 0.25 1/day)
    k_mac_mig_ln1 <- fixed(350000000); label("Recruitment rate of macrophage into tumor compartment (Estimated based on macrophage abundance in metastatic tumors using transcriptomic data from Siegel 2018, PMID: 29480819) (cell/(L*day))")  # Data S1 Parameters (k_Mac_mig_Ln1 = 350000.0 cell/(milliliter*day))
    k_m2_pol_ln1 <- fixed(1.1); label("Rate of M1 to M2 macrophage polarization (estimated to fit M2 macrophage abundance in metastatic tumors from transcriptomic data of Siegel 2018, PMID: 29480819) (1/day)")  # Data S1 Parameters (k_M2_pol_Ln1 = 1.1 1/day)
    k_mac_mig_ln2 <- fixed(350000000); label("Recruitment rate of macrophage into tumor compartment (Estimated based on macrophage abundance in metastatic tumors using transcriptomic data from Siegel 2018, PMID: 29480819) (cell/(L*day))")  # Data S1 Parameters (k_Mac_mig_Ln2 = 350000.0 cell/(milliliter*day))
    k_m2_pol_ln2 <- fixed(1.1); label("Rate of M1 to M2 macrophage polarization (estimated to fit M2 macrophage abundance in metastatic tumors from transcriptomic data of Siegel 2018, PMID: 29480819) (1/day)")  # Data S1 Parameters (k_M2_pol_Ln2 = 1.1 1/day)
    k_mac_mig_other <- fixed(300000000); label("Recruitment rate of macrophage into tumor compartment (Estimated based on macrophage abundance in metastatic tumors using transcriptomic data from Siegel 2018, PMID: 29480819) (cell/(L*day))")  # Data S1 Parameters (k_Mac_mig_other = 300000.0 cell/(milliliter*day))
    k_m2_pol_other <- fixed(0.4); label("Rate of M1 to M2 macrophage polarization (estimated to fit M2 macrophage abundance in metastatic tumors from transcriptomic data of Siegel 2018, PMID: 29480819) (1/day)")  # Data S1 Parameters (k_M2_pol_other = 0.4 1/day)
    k_mac_death <- fixed(0.02); label("Death rate of macrophages into tumor compartment (Ginhoux 2016, PMID: 26982352) (1/day)")  # Data S1 Parameters (k_Mac_death = 0.02 1/day)
    k_tgfb_msec <- fixed(2e-11); label("Secretion rate of TGFb by macrophage in tumor compartment (Matsuo 2000, PMID: 10652049) (nmol/(cell*day))")  # Data S1 Parameters (k_TGFb_Msec = 2e-11 nanomole/cell/day)
    k_vas_msec <- fixed(1.7e-11); label("Secretion rate of angiogenic factor by macrophage in tumor compartment (Wu 2010, PMID: 20692534) (ug/(cell*day))")  # Data S1 Parameters (k_vas_Msec = 1.7e-05 picogram/cell/day)
    k_il12_sec <- fixed(8.5e-12); label("Secretion rate of IL-12 by mAPC in tumor compartment (Heufler 1996, PMID: 8605935) (nmol/(cell*day))")  # Data S1 Parameters (k_IL12_sec = 8.5e-12 nanomole/cell/day)
    k_il12_msec <- fixed(5e-13); label("Secretion rate of IL-12 by macrophage in tumor compartment (Clough 2007, PMID: 17597818; Sica 2000, PMID: 10623821) (nmol/(cell*day))")  # Data S1 Parameters (k_IL12_Msec = 5e-13 nanomole/cell/day)
    k_il12_deg <- fixed(0.5544); label("Degradation rate of IL-12 in tumor compartment (Carreno 2000, PMID: 10707873) (1/day)")  # Data S1 Parameters (k_IL12_deg = 0.0231 1/hour)
    k_il10_sec <- fixed(3e-12); label("Secretion rate of IL-10 by macrophage in tumor compartment (Autenshlyus 2021, PMID: 34059727) (nmol/(cell*day))")  # Data S1 Parameters (k_IL10_sec = 3e-12 nanomole/cell/day)
    k_il10_deg <- fixed(4); label("Degradation rate of IL-10 in tumor compartment (Saxena 2015, PMID: 25481648) (1/day)")  # Data S1 Parameters (k_IL10_deg = 4.0 1/day)
    k_m1_pol <- fixed(0.045); label("Rate of M2 to M1 macrophage polarization (estimated based on the M1/M2 ratio) (1/day)")  # Data S1 Parameters (k_M1_pol = 0.045 1/day)
    il10_50 <- fixed(0.008); label("Half-maximal IL10 level for M1 to M2 polarization / maintaining Treg function / mAPC inhibition (*STAT6 related) (Altan-Bonnet 2019, PMID: 30770905) (nmol/L)")  # Data S1 Parameters (IL10_50 = 8.0 picomolarity)
    il12_50 <- fixed(0.00014000000000000001); label("Half-maximal IL-12 level for M2 to M1 macrophage polarization (Altan-Bonnet 2019, PMID: 30770905) (nmol/L)")  # Data S1 Parameters (IL12_50 = 0.14 picomolarity)
    ifng_50 <- fixed(0.0029); label("Half-maximal IFNg level for M2 to M1 macrophage polarization (Altan-Bonnet 2019, PMID: 30770905) (nmol/L)")  # Data S1 Parameters (IFNg_50 = 2.9 picomolarity)
    k_m1_phago <- fixed(0.33); label("Rate of M1 macrophage-mediated killing of cancer cell (Pan 2020, PMID: 33365025) (1/day)")  # Data S1 Parameters (k_M1_phago = 0.33 1/day)
    vol_mcell <- fixed(4.8490482608158466e-12); label("Volume of a single macrophage cell Volume of a macrophage calculated based on the average macrophage diameter (Krombach 1997, PMID: 9400735) (L/cell)")  # Data S1 Parameters (vol_Mcell = 4849.048260815845 micrometer^3/cell)
    kon_cd47_sirpa <- fixed(9000000); label("kon of CD47-SIRPa binding (Hayes 2020, PMID: 31964705) (dm^2/(nmol*day))")  # Data S1 Parameters (kon_CD47_SIRPa = 0.0625 1/(micromolarity*minute*nanometer))
    koff_cd47_sirpa <- fixed(432); label("koff of CD47-SIRPa binding (Hayes 2020, PMID: 31964705) (1/day)")  # Data S1 Parameters (koff_CD47_SIRPa = 0.3 1/minute)
    sirpa_50 <- fixed(0.0006143994548543231); label("SIRPa occupancy for half-maximal CD47/SIRPa inhibition on phagocytosis of cancer cells by macrophages (Willingham 2012, PMID: 22451913) (nmol/dm^2)")  # Data S1 Parameters (SIRPa_50 = 37.0 molecule/micrometer^2)
    n_sirpa <- fixed(2); label("Hill coefficient for CD47/SIRPa inhibition on phagocytosis of cancer cells by macrophages (estimated) (unitless)")  # Data S1 Parameters (n_SIRPa = 2.0 dimensionless)
    c_cd47 <- fixed(0.006642156268695385); label("CD47 expression on cancer cells (Morrissey 2020, PMID: 32768386) (nmol/dm^2)")  # Data S1 Parameters (C_CD47 = 400.0 molecule/micrometer^2)
    m_pd1_total <- fixed(2.0756738339673084e-11); label("PD-1 expression on macrophages estimated based on PD-1 expression on T cell (Cheng 2013, PMID: 23417675; Mkrtichyan 2012, PMID: 22837483) and adjusted to fit its inhibitory effect on phagocytosis (Gordon 2017, PMID: 28514441) (nmol)")  # Data S1 Parameters (M_PD1_total = 12500.0 molecule)
    m_sirpa <- fixed(0.0016605390671738463); label("SIRPa expression on macrophages (Subramanian 2006, PMID: 16291597) (nmol/dm^2)")  # Data S1 Parameters (M_SIRPa = 100.0 molecule/micrometer^2)
    a_macrophage <- fixed(1.385442360233099e-07); label("Surface area of the macrophage calculated based on the average macrophage diameter (Krombach 1997, PMID: 9400735) (dm^2)")  # Data S1 Parameters (A_Mcell = 1385.4423602330987 micrometer^2)
    il10_50_phago <- fixed(0.27); label("Half-maximal IL-10 level for phagocytosis by macrophage (Bian 2016, PMID: 27578867) (nmol/L)")  # Data S1 Parameters (IL10_50_phago = 270.0 picomolarity)
    k_mac_c <- fixed(2); label("Association coefficient for macrophage and cancer cell (estimated) (unitless)")  # Data S1 Parameters (K_Mac_C = 2.0 dimensionless)
  })

  model({
    # ---------- parameter aliases ----------
    # A bare sum of two fixed parameters is read by rxode2 as a mu-referencing
    # expression, so each parameter that is added to another is copied first.
    a_ArgI_50_Teff <- argi_50_teff
    a_ArgI_50_Treg <- argi_50_treg
    a_CCL2_50 <- ccl2_50
    a_IFNg_50 <- ifng_50
    a_IFNg_50_ind <- ifng_50_ind
    a_IL10_50 <- il10_50
    a_IL10_50_phago <- il10_50_phago
    a_IL12_50 <- il12_50
    a_IL2_50 <- il2_50
    a_IL2_50_Treg <- il2_50_treg
    a_Kc_rec <- kc_rec
    a_N0 <- n_generations_tcr
    a_N0_Ln1 <- n0_ln1
    a_N0_Ln2 <- n0_ln2
    a_NO_50_Teff <- no_50_teff
    a_TCR_p0_total <- tcr_p0_total
    a_TCR_p1_total <- tcr_p1_total
    a_TCR_p2_total <- tcr_p2_total
    a_TCR_p3_total <- tcr_p3_total
    a_TCR_p4_total <- tcr_p4_total
    a_TCR_p5_total <- tcr_p5_total
    a_TCR_p6_total <- tcr_p6_total
    a_TCR_p7_total <- tcr_p7_total
    a_TCR_p8_total <- tcr_p8_total
    a_TGFb_50 <- tgfb_50
    a_TGFb_50_Teff <- tgfb_50_teff
    a_TGFbase <- tgfbase
    a_V_Tmin <- v_tmin
    a_c0 <- c0
    a_c_vas_50 <- c_vas_50
    a_cell <- unit_cell
    a_k_C1_death <- k_c1_death
    a_k_C1_death_Ln1 <- k_c1_death_ln1
    a_k_C1_death_Ln2 <- k_c1_death_ln2
    a_k_C1_death_other <- k_c1_death_other
    a_k_C1_therapy <- k_c1_therapy
    a_k_C1_therapy_Ln1 <- k_c1_therapy_ln1
    a_k_C1_therapy_Ln2 <- k_c1_therapy_ln2
    a_k_C1_therapy_other <- k_c1_therapy_other
    a_k_C2_death <- k_c2_death
    a_k_C2_death_Ln1 <- k_c2_death_ln1
    a_k_C2_death_Ln2 <- k_c2_death_ln2
    a_k_C2_death_other <- k_c2_death_other
    a_k_C2_therapy <- k_c2_therapy
    a_k_C2_therapy_Ln1 <- k_c2_therapy_ln1
    a_k_C2_therapy_Ln2 <- k_c2_therapy_ln2
    a_k_C2_therapy_other <- k_c2_therapy_other
    a_k_C3_death <- k_c3_death
    a_k_C3_death_Ln1 <- k_c3_death_ln1
    a_k_C3_death_Ln2 <- k_c3_death_ln2
    a_k_C3_death_other <- k_c3_death_other
    a_k_C3_therapy <- k_c3_therapy
    a_k_C3_therapy_Ln1 <- k_c3_therapy_ln1
    a_k_C3_therapy_Ln2 <- k_c3_therapy_ln2
    a_k_C3_therapy_other <- k_c3_therapy_other
    a_k_C4_death <- k_c4_death
    a_k_C4_death_Ln1 <- k_c4_death_ln1
    a_k_C4_death_Ln2 <- k_c4_death_ln2
    a_k_C4_death_other <- k_c4_death_other
    a_k_C4_therapy <- k_c4_therapy
    a_k_C4_therapy_Ln1 <- k_c4_therapy_ln1
    a_k_C4_therapy_Ln2 <- k_c4_therapy_ln2
    a_k_C4_therapy_other <- k_c4_therapy_other
    a_k_C5_death <- k_c5_death
    a_k_C5_death_Ln1 <- k_c5_death_ln1
    a_k_C5_death_Ln2 <- k_c5_death_ln2
    a_k_C5_death_other <- k_c5_death_other
    a_k_C5_therapy <- k_c5_therapy
    a_k_C5_therapy_Ln1 <- k_c5_therapy_ln1
    a_k_C5_therapy_Ln2 <- k_c5_therapy_ln2
    a_k_C5_therapy_other <- k_c5_therapy_other
    a_k_M1p0_TCR_off <- k_m1p0_tcr_off
    a_k_M1p0_TCR_p <- k_m1p0_tcr_p
    a_k_M1p1_TCR_off <- k_m1p1_tcr_off
    a_k_M1p1_TCR_p <- k_m1p1_tcr_p
    a_k_M1p2_TCR_off <- k_m1p2_tcr_off
    a_k_M1p2_TCR_p <- k_m1p2_tcr_p
    a_k_M1p3_TCR_off <- k_m1p3_tcr_off
    a_k_M1p3_TCR_p <- k_m1p3_tcr_p
    a_k_M1p4_TCR_off <- k_m1p4_tcr_off
    a_k_M1p4_TCR_p <- k_m1p4_tcr_p
    a_k_M1p5_TCR_off <- k_m1p5_tcr_off
    a_k_M1p5_TCR_p <- k_m1p5_tcr_p
    a_k_M1p6_TCR_off <- k_m1p6_tcr_off
    a_k_M1p6_TCR_p <- k_m1p6_tcr_p
    a_k_M1p7_TCR_off <- k_m1p7_tcr_off
    a_k_M1p7_TCR_p <- k_m1p7_tcr_p
    a_k_M1p8_TCR_off <- k_m1p8_tcr_off
    a_k_M1p8_TCR_p <- k_m1p8_tcr_p
    a_p0_50 <- p0_50
    a_p1_50 <- p1_50
    a_p2_50 <- p2_50
    a_p3_50 <- p3_50
    a_p4_50 <- p4_50
    a_p5_50 <- p5_50
    a_p6_50 <- p6_50
    a_p7_50 <- p7_50
    a_p8_50 <- p8_50
    a_phi_M1p0_TCR <- k_m1p0_tcr_nonsignal
    a_phi_M1p1_TCR <- k_m1p1_tcr_nonsignal
    a_phi_M1p2_TCR <- k_m1p2_tcr_nonsignal
    a_phi_M1p3_TCR <- k_m1p3_tcr_nonsignal
    a_phi_M1p4_TCR <- k_m1p4_tcr_nonsignal
    a_phi_M1p5_TCR <- k_m1p5_tcr_nonsignal
    a_phi_M1p6_TCR <- k_m1p6_tcr_nonsignal
    a_phi_M1p7_TCR <- k_m1p7_tcr_nonsignal
    a_phi_M1p8_TCR <- k_m1p8_tcr_nonsignal

    # ---------- initial conditions ----------
    # Data S1 'Species' InitialAmount; the primary-tumour clones start at ncells_C<i>
    # (cancer_module.m). Initial-assignment rules are evaluated in the base unit system
    # and converted to the state's unit. Expression initial conditions apply only when
    # init_rules is 1; with init_rules = 0 a restart keeps the states passed as inits,
    # as the authors' treatment run does with the initial-assignment rules inactive.
    q_V_C_nT0(0) <- 3706.896551724138   # Data S1 Species (V_C.nT0 InitialAmount = 3706.896551724138 cell)
    q_V_C_nT1(0) <- 2274.774774774775   # Data S1 Species (V_C.nT1 InitialAmount = 2274.774774774775 cell)
    q_V_P_nT0(0) <- 185344.8275862069   # Data S1 Species (V_P.nT0 InitialAmount = 185344.8275862069 cell)
    q_V_P_nT1(0) <- 113738.73873873874   # Data S1 Species (V_P.nT1 InitialAmount = 113738.73873873874 cell)
    if (init_rules == 1) {
      q_V_T_C1(0) <- ncells_c1   # Data S1 Species (V_T.C1 InitialAmount = ncells_C1)
      q_V_T_C2(0) <- ncells_c2   # Data S1 Species (V_T.C2 InitialAmount = ncells_C2)
      q_V_T_C3(0) <- ncells_c3   # Data S1 Species (V_T.C3 InitialAmount = ncells_C3)
      q_V_T_C4(0) <- ncells_c4   # Data S1 Species (V_T.C4 InitialAmount = ncells_C4)
      q_V_T_C5(0) <- ncells_c5   # Data S1 Species (V_T.C5 InitialAmount = ncells_C5)
    }
    q_V_T_K(0) <- 10300   # Data S1 Species (V_T.K InitialAmount = 10300.0 cell)
    q_V_T_Ln1_C1(0) <- 1e-06   # Data S1 Species (V_T_Ln1.C1 InitialAmount = 1e-06 cell)
    q_V_T_Ln1_C2(0) <- 1e-06   # Data S1 Species (V_T_Ln1.C2 InitialAmount = 1e-06 cell)
    q_V_T_Ln1_C3(0) <- 1e-06   # Data S1 Species (V_T_Ln1.C3 InitialAmount = 1e-06 cell)
    q_V_T_Ln1_C4(0) <- 1e-06   # Data S1 Species (V_T_Ln1.C4 InitialAmount = 1e-06 cell)
    q_V_T_Ln1_C5(0) <- 1e-06   # Data S1 Species (V_T_Ln1.C5 InitialAmount = 1e-06 cell)
    q_V_T_Ln1_K(0) <- 10300   # Data S1 Species (V_T_Ln1.K InitialAmount = 10300.0 cell)
    q_V_T_Ln2_C1(0) <- 1e-06   # Data S1 Species (V_T_Ln2.C1 InitialAmount = 1e-06 cell)
    q_V_T_Ln2_C2(0) <- 1e-06   # Data S1 Species (V_T_Ln2.C2 InitialAmount = 1e-06 cell)
    q_V_T_Ln2_C3(0) <- 1e-06   # Data S1 Species (V_T_Ln2.C3 InitialAmount = 1e-06 cell)
    q_V_T_Ln2_C4(0) <- 1e-06   # Data S1 Species (V_T_Ln2.C4 InitialAmount = 1e-06 cell)
    q_V_T_Ln2_C5(0) <- 1e-06   # Data S1 Species (V_T_Ln2.C5 InitialAmount = 1e-06 cell)
    q_V_T_Ln2_K(0) <- 10300   # Data S1 Species (V_T_Ln2.K InitialAmount = 10300.0 cell)
    q_V_T_other_C1(0) <- 1e-06   # Data S1 Species (V_T_other.C1 InitialAmount = 1e-06 cell)
    q_V_T_other_C2(0) <- 1e-06   # Data S1 Species (V_T_other.C2 InitialAmount = 1e-06 cell)
    q_V_T_other_C3(0) <- 1e-06   # Data S1 Species (V_T_other.C3 InitialAmount = 1e-06 cell)
    q_V_T_other_C4(0) <- 1e-06   # Data S1 Species (V_T_other.C4 InitialAmount = 1e-06 cell)
    q_V_T_other_C5(0) <- 1e-06   # Data S1 Species (V_T_other.C5 InitialAmount = 1e-06 cell)
    q_V_T_other_K(0) <- 10300   # Data S1 Species (V_T_other.K InitialAmount = 10300.0 cell)
    q_V_LN_nT0(0) <- 155.68965517241378   # Data S1 Species (V_LN.nT0 InitialAmount = 155.68965517241378 cell)
    q_V_LN_IL2(0) <- 2.114030056478132e-07   # Data S1 Species (V_LN.IL2 InitialAmount = 0.00019 nanomolarity)
    q_V_LN_nT1(0) <- 113.73873873873873   # Data S1 Species (V_LN.nT1 InitialAmount = 113.73873873873873 cell)
    q_V_LN_Ln1_nT0(0) <- 155.68965517241378   # Data S1 Species (V_LN_Ln1.nT0 InitialAmount = 155.68965517241378 cell)
    q_V_LN_Ln1_IL2(0) <- 2.114030056478132e-07   # Data S1 Species (V_LN_Ln1.IL2 InitialAmount = 0.00019 nanomolarity)
    q_V_LN_Ln1_nT1(0) <- 113.73873873873873   # Data S1 Species (V_LN_Ln1.nT1 InitialAmount = 113.73873873873873 cell)
    q_V_LN_Ln2_nT0(0) <- 155.68965517241378   # Data S1 Species (V_LN_Ln2.nT0 InitialAmount = 155.68965517241378 cell)
    q_V_LN_Ln2_IL2(0) <- 2.114030056478132e-07   # Data S1 Species (V_LN_Ln2.IL2 InitialAmount = 0.00019 nanomolarity)
    q_V_LN_Ln2_nT1(0) <- 113.73873873873873   # Data S1 Species (V_LN_Ln2.nT1 InitialAmount = 113.73873873873873 cell)
    c_A_e_M1(0) <- 2185.792349726776   # Data S1 Species (A_e.M1 InitialAmount = 2185.792349726776 molecule/micrometer^2)
    c_A_s_M1(0) <- 1e-06   # Data S1 Species (A_s.M1 InitialAmount = 1e-06 molecule/micrometer^2)
    c_A_e_Ln1_M1(0) <- 2185.792349726776   # Data S1 Species (A_e_Ln1.M1 InitialAmount = 2185.792349726776 molecule/micrometer^2)
    c_A_s_Ln1_M1(0) <- 1e-06   # Data S1 Species (A_s_Ln1.M1 InitialAmount = 1e-06 molecule/micrometer^2)
    c_A_e_Ln2_M1(0) <- 2185.792349726776   # Data S1 Species (A_e_Ln2.M1 InitialAmount = 2185.792349726776 molecule/micrometer^2)
    c_A_s_Ln2_M1(0) <- 1e-06   # Data S1 Species (A_s_Ln2.M1 InitialAmount = 1e-06 molecule/micrometer^2)
    c_A_e_other_M1(0) <- 2185.792349726776   # Data S1 Species (A_e_other.M1 InitialAmount = 2185.792349726776 molecule/micrometer^2)
    c_A_s_other_M1(0) <- 1e-06   # Data S1 Species (A_s_other.M1 InitialAmount = 1e-06 molecule/micrometer^2)
    if (init_rules == 1) {
      c_syn_T_C1_PD1(0) <- (t_pd1_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 142 (initial assignment): syn_T_C1.PD1 = T_PD1_total /A_Tcell
      c_syn_T_C1_PDL1(0) <- (c1_pdl1_base/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 146 (initial assignment): syn_T_C1.PDL1 = C1_PDL1_base /A_cell
      c_syn_T_C1_PDL2(0) <- (c1_pdl1_base*r_pdl2c1/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 147 (initial assignment): syn_T_C1.PDL2 = C1_PDL1_base*r_PDL2C1 /A_cell
      c_syn_T_C1_TPDL1(0) <- (t_pdl1_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 145 (initial assignment): syn_T_C1.TPDL1 = T_PDL1_total /A_Tcell
      c_syn_T_C1_CD28(0) <- (t_cd28_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 143 (initial assignment): syn_T_C1.CD28 = T_CD28_total /A_Tcell
      c_syn_T_C1_CTLA4(0) <- (t_ctla4_syn/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 144 (initial assignment): syn_T_C1.CTLA4 = T_CTLA4_syn /A_Tcell
      c_syn_T_C1_CD80(0) <- (c1_cd80_total/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 150 (initial assignment): syn_T_C1.CD80 = C1_CD80_total /A_cell
      c_syn_T_C1_CD86(0) <- (c1_cd86_total/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 151 (initial assignment): syn_T_C1.CD86 = C1_CD86_total /A_cell
      c_syn_T_C1_Ln1_PD1(0) <- (t_pd1_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 154 (initial assignment): syn_T_C1_Ln1.PD1 = T_PD1_total /A_Tcell
      c_syn_T_C1_Ln1_PDL1(0) <- (c1_pdl1_base/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 158 (initial assignment): syn_T_C1_Ln1.PDL1 = C1_PDL1_base /A_cell
      c_syn_T_C1_Ln1_PDL2(0) <- (c1_pdl1_base*r_pdl2c1/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 159 (initial assignment): syn_T_C1_Ln1.PDL2 = C1_PDL1_base*r_PDL2C1 /A_cell
      c_syn_T_C1_Ln1_TPDL1(0) <- (t_pdl1_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 157 (initial assignment): syn_T_C1_Ln1.TPDL1 = T_PDL1_total /A_Tcell
      c_syn_T_C1_Ln1_CD28(0) <- (t_cd28_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 155 (initial assignment): syn_T_C1_Ln1.CD28 = T_CD28_total /A_Tcell
      c_syn_T_C1_Ln1_CTLA4(0) <- (t_ctla4_syn/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 156 (initial assignment): syn_T_C1_Ln1.CTLA4 = T_CTLA4_syn /A_Tcell
      c_syn_T_C1_Ln1_CD80(0) <- (c1_cd80_total/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 162 (initial assignment): syn_T_C1_Ln1.CD80 = C1_CD80_total /A_cell
      c_syn_T_C1_Ln1_CD86(0) <- (c1_cd86_total/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 163 (initial assignment): syn_T_C1_Ln1.CD86 = C1_CD86_total /A_cell
      c_syn_T_C1_Ln2_PD1(0) <- (t_pd1_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 166 (initial assignment): syn_T_C1_Ln2.PD1 = T_PD1_total /A_Tcell
      c_syn_T_C1_Ln2_PDL1(0) <- (c1_pdl1_base/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 170 (initial assignment): syn_T_C1_Ln2.PDL1 = C1_PDL1_base /A_cell
      c_syn_T_C1_Ln2_PDL2(0) <- (c1_pdl1_base*r_pdl2c1/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 171 (initial assignment): syn_T_C1_Ln2.PDL2 = C1_PDL1_base*r_PDL2C1 /A_cell
      c_syn_T_C1_Ln2_TPDL1(0) <- (t_pdl1_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 169 (initial assignment): syn_T_C1_Ln2.TPDL1 = T_PDL1_total /A_Tcell
      c_syn_T_C1_Ln2_CD28(0) <- (t_cd28_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 167 (initial assignment): syn_T_C1_Ln2.CD28 = T_CD28_total /A_Tcell
      c_syn_T_C1_Ln2_CTLA4(0) <- (t_ctla4_syn/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 168 (initial assignment): syn_T_C1_Ln2.CTLA4 = T_CTLA4_syn /A_Tcell
      c_syn_T_C1_Ln2_CD80(0) <- (c1_cd80_total/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 174 (initial assignment): syn_T_C1_Ln2.CD80 = C1_CD80_total /A_cell
      c_syn_T_C1_Ln2_CD86(0) <- (c1_cd86_total/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 175 (initial assignment): syn_T_C1_Ln2.CD86 = C1_CD86_total /A_cell
      c_syn_T_C1_other_PD1(0) <- (t_pd1_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 178 (initial assignment): syn_T_C1_other.PD1 = T_PD1_total /A_Tcell
      c_syn_T_C1_other_PDL1(0) <- (c1_pdl1_base/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 182 (initial assignment): syn_T_C1_other.PDL1 = C1_PDL1_base /A_cell
      c_syn_T_C1_other_PDL2(0) <- (c1_pdl1_base*r_pdl2c1/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 183 (initial assignment): syn_T_C1_other.PDL2 = C1_PDL1_base*r_PDL2C1 /A_cell
      c_syn_T_C1_other_TPDL1(0) <- (t_pdl1_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 181 (initial assignment): syn_T_C1_other.TPDL1 = T_PDL1_total /A_Tcell
      c_syn_T_C1_other_CD28(0) <- (t_cd28_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 179 (initial assignment): syn_T_C1_other.CD28 = T_CD28_total /A_Tcell
      c_syn_T_C1_other_CTLA4(0) <- (t_ctla4_syn/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 180 (initial assignment): syn_T_C1_other.CTLA4 = T_CTLA4_syn /A_Tcell
      c_syn_T_C1_other_CD80(0) <- (c1_cd80_total/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 186 (initial assignment): syn_T_C1_other.CD80 = C1_CD80_total /A_cell
      c_syn_T_C1_other_CD86(0) <- (c1_cd86_total/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 187 (initial assignment): syn_T_C1_other.CD86 = C1_CD86_total /A_cell
      c_syn_T_APC_PD1(0) <- (t_pd1_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 190 (initial assignment): syn_T_APC.PD1 = T_PD1_total /A_Tcell
      c_syn_T_APC_PDL1(0) <- (apc_pdl1_base/a_apc)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 194 (initial assignment): syn_T_APC.PDL1 = APC_PDL1_base /A_APC
      c_syn_T_APC_PDL2(0) <- (apc_pdl1_base*r_pdl2apc/a_apc)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 195 (initial assignment): syn_T_APC.PDL2 = APC_PDL1_base*r_PDL2APC /A_APC
      c_syn_T_APC_TPDL1(0) <- (t_pdl1_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 193 (initial assignment): syn_T_APC.TPDL1 = T_PDL1_total /A_Tcell
      c_syn_T_APC_CD28(0) <- (t_cd28_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 191 (initial assignment): syn_T_APC.CD28 = T_CD28_total /A_Tcell
      c_syn_T_APC_CTLA4(0) <- (t_ctla4_syn/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 192 (initial assignment): syn_T_APC.CTLA4 = T_CTLA4_syn /A_Tcell
      c_syn_T_APC_CD80(0) <- (apc_cd80_total/a_apc)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 198 (initial assignment): syn_T_APC.CD80 = APC_CD80_total /A_APC
      c_syn_T_APC_CD86(0) <- (apc_cd86_total/a_apc)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 199 (initial assignment): syn_T_APC.CD86 = APC_CD86_total /A_APC
      c_syn_T_APC_Ln1_PD1(0) <- (t_pd1_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 202 (initial assignment): syn_T_APC_Ln1.PD1 = T_PD1_total /A_Tcell
      c_syn_T_APC_Ln1_PDL1(0) <- (apc_pdl1_base/a_apc)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 206 (initial assignment): syn_T_APC_Ln1.PDL1 = APC_PDL1_base /A_APC
      c_syn_T_APC_Ln1_PDL2(0) <- (apc_pdl1_base*r_pdl2apc/a_apc)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 207 (initial assignment): syn_T_APC_Ln1.PDL2 = APC_PDL1_base*r_PDL2APC /A_APC
      c_syn_T_APC_Ln1_TPDL1(0) <- (t_pdl1_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 205 (initial assignment): syn_T_APC_Ln1.TPDL1 = T_PDL1_total /A_Tcell
      c_syn_T_APC_Ln1_CD28(0) <- (t_cd28_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 203 (initial assignment): syn_T_APC_Ln1.CD28 = T_CD28_total /A_Tcell
      c_syn_T_APC_Ln1_CTLA4(0) <- (t_ctla4_syn/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 204 (initial assignment): syn_T_APC_Ln1.CTLA4 = T_CTLA4_syn /A_Tcell
      c_syn_T_APC_Ln1_CD80(0) <- (apc_cd80_total/a_apc)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 210 (initial assignment): syn_T_APC_Ln1.CD80 = APC_CD80_total /A_APC
      c_syn_T_APC_Ln1_CD86(0) <- (apc_cd86_total/a_apc)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 211 (initial assignment): syn_T_APC_Ln1.CD86 = APC_CD86_total /A_APC
      c_syn_T_APC_Ln2_PD1(0) <- (t_pd1_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 214 (initial assignment): syn_T_APC_Ln2.PD1 = T_PD1_total /A_Tcell
      c_syn_T_APC_Ln2_PDL1(0) <- (apc_pdl1_base/a_apc)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 218 (initial assignment): syn_T_APC_Ln2.PDL1 = APC_PDL1_base /A_APC
      c_syn_T_APC_Ln2_PDL2(0) <- (apc_pdl1_base*r_pdl2apc/a_apc)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 219 (initial assignment): syn_T_APC_Ln2.PDL2 = APC_PDL1_base*r_PDL2APC /A_APC
      c_syn_T_APC_Ln2_TPDL1(0) <- (t_pdl1_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 217 (initial assignment): syn_T_APC_Ln2.TPDL1 = T_PDL1_total /A_Tcell
      c_syn_T_APC_Ln2_CD28(0) <- (t_cd28_total/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 215 (initial assignment): syn_T_APC_Ln2.CD28 = T_CD28_total /A_Tcell
      c_syn_T_APC_Ln2_CTLA4(0) <- (t_ctla4_syn/a_t_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 216 (initial assignment): syn_T_APC_Ln2.CTLA4 = T_CTLA4_syn /A_Tcell
      c_syn_T_APC_Ln2_CD80(0) <- (apc_cd80_total/a_apc)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 222 (initial assignment): syn_T_APC_Ln2.CD80 = APC_CD80_total /A_APC
      c_syn_T_APC_Ln2_CD86(0) <- (apc_cd86_total/a_apc)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 223 (initial assignment): syn_T_APC_Ln2.CD86 = APC_CD86_total /A_APC
      c_syn_M_C_CD47(0) <- (c_cd47)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 260 (initial assignment): syn_M_C.CD47 = C_CD47
      c_syn_M_C_SIRPa(0) <- (m_sirpa)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 254 (initial assignment): syn_M_C.SIRPa = M_SIRPa
      c_syn_M_C_PD1(0) <- (m_pd1_total/a_macrophage)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 253 (initial assignment): syn_M_C.PD1 = M_PD1_total /A_Mcell
      c_syn_M_C_PDL1(0) <- (c1_pdl1_base/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 256 (initial assignment): syn_M_C.PDL1 = C1_PDL1_base /A_cell
      c_syn_M_C_PDL2(0) <- (c1_pdl1_base*r_pdl2c1/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 257 (initial assignment): syn_M_C.PDL2 = C1_PDL1_base*r_PDL2C1 /A_cell
      c_syn_M_C_CD80(0) <- (c1_cd80_total/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 255 (initial assignment): syn_M_C.CD80 = C1_CD80_total/A_cell
      c_syn_M_C_Ln1_CD47(0) <- (c_cd47)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 271 (initial assignment): syn_M_C_Ln1.CD47 = C_CD47
      c_syn_M_C_Ln1_SIRPa(0) <- (m_sirpa)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 265 (initial assignment): syn_M_C_Ln1.SIRPa = M_SIRPa
      c_syn_M_C_Ln1_PD1(0) <- (m_pd1_total/a_macrophage)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 264 (initial assignment): syn_M_C_Ln1.PD1 = M_PD1_total /A_Mcell
      c_syn_M_C_Ln1_PDL1(0) <- (c1_pdl1_base/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 267 (initial assignment): syn_M_C_Ln1.PDL1 = C1_PDL1_base /A_cell
      c_syn_M_C_Ln1_PDL2(0) <- (c1_pdl1_base*r_pdl2c1/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 268 (initial assignment): syn_M_C_Ln1.PDL2 = C1_PDL1_base*r_PDL2C1 /A_cell
      c_syn_M_C_Ln1_CD80(0) <- (c1_cd80_total/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 266 (initial assignment): syn_M_C_Ln1.CD80 = C1_CD80_total/A_cell
      c_syn_M_C_Ln2_CD47(0) <- (c_cd47)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 282 (initial assignment): syn_M_C_Ln2.CD47 = C_CD47
      c_syn_M_C_Ln2_SIRPa(0) <- (m_sirpa)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 276 (initial assignment): syn_M_C_Ln2.SIRPa = M_SIRPa
      c_syn_M_C_Ln2_PD1(0) <- (m_pd1_total/a_macrophage)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 275 (initial assignment): syn_M_C_Ln2.PD1 = M_PD1_total /A_Mcell
      c_syn_M_C_Ln2_PDL1(0) <- (c1_pdl1_base/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 278 (initial assignment): syn_M_C_Ln2.PDL1 = C1_PDL1_base /A_cell
      c_syn_M_C_Ln2_PDL2(0) <- (c1_pdl1_base*r_pdl2c1/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 279 (initial assignment): syn_M_C_Ln2.PDL2 = C1_PDL1_base*r_PDL2C1 /A_cell
      c_syn_M_C_Ln2_CD80(0) <- (c1_cd80_total/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 277 (initial assignment): syn_M_C_Ln2.CD80 = C1_CD80_total/A_cell
      c_syn_M_C_other_CD47(0) <- (c_cd47)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 293 (initial assignment): syn_M_C_other.CD47 = C_CD47
      c_syn_M_C_other_SIRPa(0) <- (m_sirpa)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 287 (initial assignment): syn_M_C_other.SIRPa = M_SIRPa
      c_syn_M_C_other_PD1(0) <- (m_pd1_total/a_macrophage)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 286 (initial assignment): syn_M_C_other.PD1 = M_PD1_total /A_Mcell
      c_syn_M_C_other_PDL1(0) <- (c1_pdl1_base/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 289 (initial assignment): syn_M_C_other.PDL1 = C1_PDL1_base /A_cell
      c_syn_M_C_other_PDL2(0) <- (c1_pdl1_base*r_pdl2c1/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 290 (initial assignment): syn_M_C_other.PDL2 = C1_PDL1_base*r_PDL2C1 /A_cell
      c_syn_M_C_other_CD80(0) <- (c1_cd80_total/a_cancer_cell)*(avogadro_per_nmol*1e-10)   # Data S1 Rules row 288 (initial assignment): syn_M_C_other.CD80 = C1_CD80_total/A_cell
    }

    # ---------- species values and repeated-assignment rules ----------
    # q_* states are amounts (cell, nmol or ug) and c_* states are concentrations
    # (nmol/L in the APC endosome, molecule/um^2 on surfaces and synapses).
    # x_* is each species in the unit system of the rate laws: day, L, dm^2, nmol,
    # cell and ug; volumetric species as concentration, cells as counts.
    # Cell counts enter the rate laws floored at zero, so that round-off below zero in
    # an empty cell population cannot feed back into the reactions.
    x_V_C_nT0 <- max(q_V_C_nT0, 0)
    x_V_C_T0 <- max(q_V_C_T0, 0)
    x_V_C_nT1 <- max(q_V_C_nT1, 0)
    x_V_C_T1 <- max(q_V_C_T1, 0)
    x_V_C_T2 <- max(q_V_C_T2, 0)
    x_V_C_T3 <- max(q_V_C_T3, 0)
    x_V_C_T4 <- max(q_V_C_T4, 0)
    x_V_C_T5 <- max(q_V_C_T5, 0)
    x_V_C_T6 <- max(q_V_C_T6, 0)
    x_V_C_T7 <- max(q_V_C_T7, 0)
    x_V_C_T8 <- max(q_V_C_T8, 0)
    x_V_C_aPD1 <- q_V_C_aPD1/vol_v_c
    x_V_C_aPDL1 <- q_V_C_aPDL1/vol_v_c
    x_V_C_aCTLA4 <- q_V_C_aCTLA4/vol_v_c
    x_V_C_Th <- max(q_V_C_Th, 0)
    x_V_P_nT0 <- max(q_V_P_nT0, 0)
    x_V_P_T0 <- max(q_V_P_T0, 0)
    x_V_P_nT1 <- max(q_V_P_nT1, 0)
    x_V_P_T1 <- max(q_V_P_T1, 0)
    x_V_P_T2 <- max(q_V_P_T2, 0)
    x_V_P_T3 <- max(q_V_P_T3, 0)
    x_V_P_T4 <- max(q_V_P_T4, 0)
    x_V_P_T5 <- max(q_V_P_T5, 0)
    x_V_P_T6 <- max(q_V_P_T6, 0)
    x_V_P_T7 <- max(q_V_P_T7, 0)
    x_V_P_T8 <- max(q_V_P_T8, 0)
    x_V_P_aPD1 <- q_V_P_aPD1/vol_v_p
    x_V_P_aPDL1 <- q_V_P_aPDL1/vol_v_p
    x_V_P_aCTLA4 <- q_V_P_aCTLA4/vol_v_p
    x_V_P_Th <- max(q_V_P_Th, 0)
    x_V_T_C_x <- max(q_V_T_C_x, 0)
    x_V_T_T1_exh <- max(q_V_T_T1_exh, 0)
    x_V_T_Th_exh <- max(q_V_T_Th_exh, 0)
    x_V_T_C1 <- max(q_V_T_C1, 0)
    x_V_T_C2 <- max(q_V_T_C2, 0)
    x_V_T_C3 <- max(q_V_T_C3, 0)
    x_V_T_C4 <- max(q_V_T_C4, 0)
    x_V_T_C5 <- max(q_V_T_C5, 0)
    x_V_T_K <- max(q_V_T_K, 0)
    x_V_T_T0 <- max(q_V_T_T0, 0)
    x_V_T_T1 <- max(q_V_T_T1, 0)
    x_V_T_T2 <- max(q_V_T_T2, 0)
    x_V_T_T3 <- max(q_V_T_T3, 0)
    x_V_T_T4 <- max(q_V_T_T4, 0)
    x_V_T_T5 <- max(q_V_T_T5, 0)
    x_V_T_T6 <- max(q_V_T_T6, 0)
    x_V_T_T7 <- max(q_V_T_T7, 0)
    x_V_T_T8 <- max(q_V_T_T8, 0)
    x_V_T_APC <- max(q_V_T_APC, 0)
    x_V_T_mAPC <- max(q_V_T_mAPC, 0)
    x_V_T_Th <- max(q_V_T_Th, 0)
    x_V_T_MDSC <- max(q_V_T_MDSC, 0)
    x_V_T_Mac_M1 <- max(q_V_T_Mac_M1, 0)
    x_V_T_Mac_M2 <- max(q_V_T_Mac_M2, 0)
    x_V_T_Ln1_C_x <- max(q_V_T_Ln1_C_x, 0)
    x_V_T_Ln1_T1_exh <- max(q_V_T_Ln1_T1_exh, 0)
    x_V_T_Ln1_Th_exh <- max(q_V_T_Ln1_Th_exh, 0)
    x_V_T_Ln1_C1 <- max(q_V_T_Ln1_C1, 0)
    x_V_T_Ln1_C2 <- max(q_V_T_Ln1_C2, 0)
    x_V_T_Ln1_C3 <- max(q_V_T_Ln1_C3, 0)
    x_V_T_Ln1_C4 <- max(q_V_T_Ln1_C4, 0)
    x_V_T_Ln1_C5 <- max(q_V_T_Ln1_C5, 0)
    x_V_T_Ln1_K <- max(q_V_T_Ln1_K, 0)
    x_V_T_Ln1_T0 <- max(q_V_T_Ln1_T0, 0)
    x_V_T_Ln1_T1 <- max(q_V_T_Ln1_T1, 0)
    x_V_T_Ln1_T2 <- max(q_V_T_Ln1_T2, 0)
    x_V_T_Ln1_T3 <- max(q_V_T_Ln1_T3, 0)
    x_V_T_Ln1_T4 <- max(q_V_T_Ln1_T4, 0)
    x_V_T_Ln1_T5 <- max(q_V_T_Ln1_T5, 0)
    x_V_T_Ln1_T6 <- max(q_V_T_Ln1_T6, 0)
    x_V_T_Ln1_T7 <- max(q_V_T_Ln1_T7, 0)
    x_V_T_Ln1_T8 <- max(q_V_T_Ln1_T8, 0)
    x_V_T_Ln1_APC <- max(q_V_T_Ln1_APC, 0)
    x_V_T_Ln1_mAPC <- max(q_V_T_Ln1_mAPC, 0)
    x_V_T_Ln1_Th <- max(q_V_T_Ln1_Th, 0)
    x_V_T_Ln1_MDSC <- max(q_V_T_Ln1_MDSC, 0)
    x_V_T_Ln1_Mac_M1 <- max(q_V_T_Ln1_Mac_M1, 0)
    x_V_T_Ln1_Mac_M2 <- max(q_V_T_Ln1_Mac_M2, 0)
    x_V_T_Ln2_C_x <- max(q_V_T_Ln2_C_x, 0)
    x_V_T_Ln2_T1_exh <- max(q_V_T_Ln2_T1_exh, 0)
    x_V_T_Ln2_Th_exh <- max(q_V_T_Ln2_Th_exh, 0)
    x_V_T_Ln2_C1 <- max(q_V_T_Ln2_C1, 0)
    x_V_T_Ln2_C2 <- max(q_V_T_Ln2_C2, 0)
    x_V_T_Ln2_C3 <- max(q_V_T_Ln2_C3, 0)
    x_V_T_Ln2_C4 <- max(q_V_T_Ln2_C4, 0)
    x_V_T_Ln2_C5 <- max(q_V_T_Ln2_C5, 0)
    x_V_T_Ln2_K <- max(q_V_T_Ln2_K, 0)
    x_V_T_Ln2_T0 <- max(q_V_T_Ln2_T0, 0)
    x_V_T_Ln2_T1 <- max(q_V_T_Ln2_T1, 0)
    x_V_T_Ln2_T2 <- max(q_V_T_Ln2_T2, 0)
    x_V_T_Ln2_T3 <- max(q_V_T_Ln2_T3, 0)
    x_V_T_Ln2_T4 <- max(q_V_T_Ln2_T4, 0)
    x_V_T_Ln2_T5 <- max(q_V_T_Ln2_T5, 0)
    x_V_T_Ln2_T6 <- max(q_V_T_Ln2_T6, 0)
    x_V_T_Ln2_T7 <- max(q_V_T_Ln2_T7, 0)
    x_V_T_Ln2_T8 <- max(q_V_T_Ln2_T8, 0)
    x_V_T_Ln2_APC <- max(q_V_T_Ln2_APC, 0)
    x_V_T_Ln2_mAPC <- max(q_V_T_Ln2_mAPC, 0)
    x_V_T_Ln2_Th <- max(q_V_T_Ln2_Th, 0)
    x_V_T_Ln2_MDSC <- max(q_V_T_Ln2_MDSC, 0)
    x_V_T_Ln2_Mac_M1 <- max(q_V_T_Ln2_Mac_M1, 0)
    x_V_T_Ln2_Mac_M2 <- max(q_V_T_Ln2_Mac_M2, 0)
    x_V_T_other_C_x <- max(q_V_T_other_C_x, 0)
    x_V_T_other_T1_exh <- max(q_V_T_other_T1_exh, 0)
    x_V_T_other_Th_exh <- max(q_V_T_other_Th_exh, 0)
    x_V_T_other_C1 <- max(q_V_T_other_C1, 0)
    x_V_T_other_C2 <- max(q_V_T_other_C2, 0)
    x_V_T_other_C3 <- max(q_V_T_other_C3, 0)
    x_V_T_other_C4 <- max(q_V_T_other_C4, 0)
    x_V_T_other_C5 <- max(q_V_T_other_C5, 0)
    x_V_T_other_K <- max(q_V_T_other_K, 0)
    x_V_T_other_T0 <- max(q_V_T_other_T0, 0)
    x_V_T_other_T1 <- max(q_V_T_other_T1, 0)
    x_V_T_other_T2 <- max(q_V_T_other_T2, 0)
    x_V_T_other_T3 <- max(q_V_T_other_T3, 0)
    x_V_T_other_T4 <- max(q_V_T_other_T4, 0)
    x_V_T_other_T5 <- max(q_V_T_other_T5, 0)
    x_V_T_other_T6 <- max(q_V_T_other_T6, 0)
    x_V_T_other_T7 <- max(q_V_T_other_T7, 0)
    x_V_T_other_T8 <- max(q_V_T_other_T8, 0)
    x_V_T_other_APC <- max(q_V_T_other_APC, 0)
    x_V_T_other_mAPC <- max(q_V_T_other_mAPC, 0)
    x_V_T_other_Th <- max(q_V_T_other_Th, 0)
    x_V_T_other_MDSC <- max(q_V_T_other_MDSC, 0)
    x_V_T_other_Mac_M1 <- max(q_V_T_other_Mac_M1, 0)
    x_V_T_other_Mac_M2 <- max(q_V_T_other_Mac_M2, 0)
    x_V_LN_nT0 <- max(q_V_LN_nT0, 0)
    x_V_LN_aT0 <- max(q_V_LN_aT0, 0)
    x_V_LN_T0 <- max(q_V_LN_T0, 0)
    x_V_LN_IL2 <- q_V_LN_IL2/v_lymph_node
    x_V_LN_nT1 <- max(q_V_LN_nT1, 0)
    x_V_LN_aT1 <- max(q_V_LN_aT1, 0)
    x_V_LN_T1 <- max(q_V_LN_T1, 0)
    x_V_LN_aT2 <- max(q_V_LN_aT2, 0)
    x_V_LN_T2 <- max(q_V_LN_T2, 0)
    x_V_LN_aT3 <- max(q_V_LN_aT3, 0)
    x_V_LN_T3 <- max(q_V_LN_T3, 0)
    x_V_LN_aT4 <- max(q_V_LN_aT4, 0)
    x_V_LN_T4 <- max(q_V_LN_T4, 0)
    x_V_LN_aT5 <- max(q_V_LN_aT5, 0)
    x_V_LN_T5 <- max(q_V_LN_T5, 0)
    x_V_LN_aT6 <- max(q_V_LN_aT6, 0)
    x_V_LN_T6 <- max(q_V_LN_T6, 0)
    x_V_LN_aT7 <- max(q_V_LN_aT7, 0)
    x_V_LN_T7 <- max(q_V_LN_T7, 0)
    x_V_LN_aT8 <- max(q_V_LN_aT8, 0)
    x_V_LN_T8 <- max(q_V_LN_T8, 0)
    x_V_LN_mAPC <- max(q_V_LN_mAPC, 0)
    x_V_LN_APC <- max(q_V_LN_APC, 0)
    x_V_LN_aPD1 <- q_V_LN_aPD1/v_lymph_node
    x_V_LN_aPDL1 <- q_V_LN_aPDL1/v_lymph_node
    x_V_LN_aCTLA4 <- q_V_LN_aCTLA4/v_lymph_node
    x_V_LN_aTh <- max(q_V_LN_aTh, 0)
    x_V_LN_Th <- max(q_V_LN_Th, 0)
    x_V_LN_Ln1_nT0 <- max(q_V_LN_Ln1_nT0, 0)
    x_V_LN_Ln1_aT0 <- max(q_V_LN_Ln1_aT0, 0)
    x_V_LN_Ln1_T0 <- max(q_V_LN_Ln1_T0, 0)
    x_V_LN_Ln1_IL2 <- q_V_LN_Ln1_IL2/v_lymph_node_ln1
    x_V_LN_Ln1_nT1 <- max(q_V_LN_Ln1_nT1, 0)
    x_V_LN_Ln1_aT1 <- max(q_V_LN_Ln1_aT1, 0)
    x_V_LN_Ln1_T1 <- max(q_V_LN_Ln1_T1, 0)
    x_V_LN_Ln1_aT2 <- max(q_V_LN_Ln1_aT2, 0)
    x_V_LN_Ln1_T2 <- max(q_V_LN_Ln1_T2, 0)
    x_V_LN_Ln1_aT3 <- max(q_V_LN_Ln1_aT3, 0)
    x_V_LN_Ln1_T3 <- max(q_V_LN_Ln1_T3, 0)
    x_V_LN_Ln1_aT4 <- max(q_V_LN_Ln1_aT4, 0)
    x_V_LN_Ln1_T4 <- max(q_V_LN_Ln1_T4, 0)
    x_V_LN_Ln1_aT5 <- max(q_V_LN_Ln1_aT5, 0)
    x_V_LN_Ln1_T5 <- max(q_V_LN_Ln1_T5, 0)
    x_V_LN_Ln1_aT6 <- max(q_V_LN_Ln1_aT6, 0)
    x_V_LN_Ln1_T6 <- max(q_V_LN_Ln1_T6, 0)
    x_V_LN_Ln1_aT7 <- max(q_V_LN_Ln1_aT7, 0)
    x_V_LN_Ln1_T7 <- max(q_V_LN_Ln1_T7, 0)
    x_V_LN_Ln1_aT8 <- max(q_V_LN_Ln1_aT8, 0)
    x_V_LN_Ln1_T8 <- max(q_V_LN_Ln1_T8, 0)
    x_V_LN_Ln1_mAPC_Ln1 <- max(q_V_LN_Ln1_mAPC_Ln1, 0)
    x_V_LN_Ln1_mAPC_Ln2 <- max(q_V_LN_Ln1_mAPC_Ln2, 0)
    x_V_LN_Ln1_APC <- max(q_V_LN_Ln1_APC, 0)
    x_V_LN_Ln1_aPD1 <- q_V_LN_Ln1_aPD1/v_lymph_node_ln1
    x_V_LN_Ln1_aPDL1 <- q_V_LN_Ln1_aPDL1/v_lymph_node_ln1
    x_V_LN_Ln1_aCTLA4 <- q_V_LN_Ln1_aCTLA4/v_lymph_node_ln1
    x_V_LN_Ln1_aTh <- max(q_V_LN_Ln1_aTh, 0)
    x_V_LN_Ln1_Th <- max(q_V_LN_Ln1_Th, 0)
    x_V_LN_Ln2_nT0 <- max(q_V_LN_Ln2_nT0, 0)
    x_V_LN_Ln2_aT0 <- max(q_V_LN_Ln2_aT0, 0)
    x_V_LN_Ln2_T0 <- max(q_V_LN_Ln2_T0, 0)
    x_V_LN_Ln2_IL2 <- q_V_LN_Ln2_IL2/v_lymph_node_ln2
    x_V_LN_Ln2_nT1 <- max(q_V_LN_Ln2_nT1, 0)
    x_V_LN_Ln2_aT1 <- max(q_V_LN_Ln2_aT1, 0)
    x_V_LN_Ln2_T1 <- max(q_V_LN_Ln2_T1, 0)
    x_V_LN_Ln2_aT2 <- max(q_V_LN_Ln2_aT2, 0)
    x_V_LN_Ln2_T2 <- max(q_V_LN_Ln2_T2, 0)
    x_V_LN_Ln2_aT3 <- max(q_V_LN_Ln2_aT3, 0)
    x_V_LN_Ln2_T3 <- max(q_V_LN_Ln2_T3, 0)
    x_V_LN_Ln2_aT4 <- max(q_V_LN_Ln2_aT4, 0)
    x_V_LN_Ln2_T4 <- max(q_V_LN_Ln2_T4, 0)
    x_V_LN_Ln2_aT5 <- max(q_V_LN_Ln2_aT5, 0)
    x_V_LN_Ln2_T5 <- max(q_V_LN_Ln2_T5, 0)
    x_V_LN_Ln2_aT6 <- max(q_V_LN_Ln2_aT6, 0)
    x_V_LN_Ln2_T6 <- max(q_V_LN_Ln2_T6, 0)
    x_V_LN_Ln2_aT7 <- max(q_V_LN_Ln2_aT7, 0)
    x_V_LN_Ln2_T7 <- max(q_V_LN_Ln2_T7, 0)
    x_V_LN_Ln2_aT8 <- max(q_V_LN_Ln2_aT8, 0)
    x_V_LN_Ln2_T8 <- max(q_V_LN_Ln2_T8, 0)
    x_V_LN_Ln2_mAPC_other <- max(q_V_LN_Ln2_mAPC_other, 0)
    x_V_LN_Ln2_APC <- max(q_V_LN_Ln2_APC, 0)
    x_V_LN_Ln2_aPD1 <- q_V_LN_Ln2_aPD1/v_lymph_node_ln2
    x_V_LN_Ln2_aPDL1 <- q_V_LN_Ln2_aPDL1/v_lymph_node_ln2
    x_V_LN_Ln2_aCTLA4 <- q_V_LN_Ln2_aCTLA4/v_lymph_node_ln2
    x_V_LN_Ln2_aTh <- max(q_V_LN_Ln2_aTh, 0)
    x_V_LN_Ln2_Th <- max(q_V_LN_Ln2_Th, 0)
    x_V_e_P0 <- max(c_V_e_P0, 0)
    x_V_e_p0 <- max(c_V_e_p0, 0)
    x_V_e_P1 <- max(c_V_e_P1, 0)
    x_V_e_p1 <- max(c_V_e_p1, 0)
    x_V_e_P2 <- max(c_V_e_P2, 0)
    x_V_e_p2 <- max(c_V_e_p2, 0)
    x_V_e_P3 <- max(c_V_e_P3, 0)
    x_V_e_p3 <- max(c_V_e_p3, 0)
    x_V_e_P4 <- max(c_V_e_P4, 0)
    x_V_e_p4 <- max(c_V_e_p4, 0)
    x_V_e_P5 <- max(c_V_e_P5, 0)
    x_V_e_p5 <- max(c_V_e_p5, 0)
    x_V_e_P6 <- max(c_V_e_P6, 0)
    x_V_e_p6 <- max(c_V_e_p6, 0)
    x_V_e_P7 <- max(c_V_e_P7, 0)
    x_V_e_p7 <- max(c_V_e_p7, 0)
    x_V_e_P8 <- max(c_V_e_P8, 0)
    x_V_e_p8 <- max(c_V_e_p8, 0)
    x_A_e_M1 <- c_A_e_M1/(avogadro_per_nmol*1e-10)
    x_A_e_M1p0 <- c_A_e_M1p0/(avogadro_per_nmol*1e-10)
    x_A_e_M1p1 <- c_A_e_M1p1/(avogadro_per_nmol*1e-10)
    x_A_e_M1p2 <- c_A_e_M1p2/(avogadro_per_nmol*1e-10)
    x_A_e_M1p3 <- c_A_e_M1p3/(avogadro_per_nmol*1e-10)
    x_A_e_M1p4 <- c_A_e_M1p4/(avogadro_per_nmol*1e-10)
    x_A_e_M1p5 <- c_A_e_M1p5/(avogadro_per_nmol*1e-10)
    x_A_e_M1p6 <- c_A_e_M1p6/(avogadro_per_nmol*1e-10)
    x_A_e_M1p7 <- c_A_e_M1p7/(avogadro_per_nmol*1e-10)
    x_A_e_M1p8 <- c_A_e_M1p8/(avogadro_per_nmol*1e-10)
    x_A_s_M1 <- c_A_s_M1/(avogadro_per_nmol*1e-10)
    x_A_s_M1p0 <- c_A_s_M1p0/(avogadro_per_nmol*1e-10)
    x_A_s_M1p1 <- c_A_s_M1p1/(avogadro_per_nmol*1e-10)
    x_A_s_M1p2 <- c_A_s_M1p2/(avogadro_per_nmol*1e-10)
    x_A_s_M1p3 <- c_A_s_M1p3/(avogadro_per_nmol*1e-10)
    x_A_s_M1p4 <- c_A_s_M1p4/(avogadro_per_nmol*1e-10)
    x_A_s_M1p5 <- c_A_s_M1p5/(avogadro_per_nmol*1e-10)
    x_A_s_M1p6 <- c_A_s_M1p6/(avogadro_per_nmol*1e-10)
    x_A_s_M1p7 <- c_A_s_M1p7/(avogadro_per_nmol*1e-10)
    x_A_s_M1p8 <- c_A_s_M1p8/(avogadro_per_nmol*1e-10)
    x_V_e_Ln1_P0 <- max(c_V_e_Ln1_P0, 0)
    x_V_e_Ln1_p0 <- max(c_V_e_Ln1_p0, 0)
    x_V_e_Ln1_P1 <- max(c_V_e_Ln1_P1, 0)
    x_V_e_Ln1_p1 <- max(c_V_e_Ln1_p1, 0)
    x_V_e_Ln1_P2 <- max(c_V_e_Ln1_P2, 0)
    x_V_e_Ln1_p2 <- max(c_V_e_Ln1_p2, 0)
    x_V_e_Ln1_P3 <- max(c_V_e_Ln1_P3, 0)
    x_V_e_Ln1_p3 <- max(c_V_e_Ln1_p3, 0)
    x_V_e_Ln1_P4 <- max(c_V_e_Ln1_P4, 0)
    x_V_e_Ln1_p4 <- max(c_V_e_Ln1_p4, 0)
    x_V_e_Ln1_P5 <- max(c_V_e_Ln1_P5, 0)
    x_V_e_Ln1_p5 <- max(c_V_e_Ln1_p5, 0)
    x_V_e_Ln1_P6 <- max(c_V_e_Ln1_P6, 0)
    x_V_e_Ln1_p6 <- max(c_V_e_Ln1_p6, 0)
    x_V_e_Ln1_P7 <- max(c_V_e_Ln1_P7, 0)
    x_V_e_Ln1_p7 <- max(c_V_e_Ln1_p7, 0)
    x_V_e_Ln1_P8 <- max(c_V_e_Ln1_P8, 0)
    x_V_e_Ln1_p8 <- max(c_V_e_Ln1_p8, 0)
    x_A_e_Ln1_M1 <- c_A_e_Ln1_M1/(avogadro_per_nmol*1e-10)
    x_A_e_Ln1_M1p0 <- c_A_e_Ln1_M1p0/(avogadro_per_nmol*1e-10)
    x_A_e_Ln1_M1p1 <- c_A_e_Ln1_M1p1/(avogadro_per_nmol*1e-10)
    x_A_e_Ln1_M1p2 <- c_A_e_Ln1_M1p2/(avogadro_per_nmol*1e-10)
    x_A_e_Ln1_M1p3 <- c_A_e_Ln1_M1p3/(avogadro_per_nmol*1e-10)
    x_A_e_Ln1_M1p4 <- c_A_e_Ln1_M1p4/(avogadro_per_nmol*1e-10)
    x_A_e_Ln1_M1p5 <- c_A_e_Ln1_M1p5/(avogadro_per_nmol*1e-10)
    x_A_e_Ln1_M1p6 <- c_A_e_Ln1_M1p6/(avogadro_per_nmol*1e-10)
    x_A_e_Ln1_M1p7 <- c_A_e_Ln1_M1p7/(avogadro_per_nmol*1e-10)
    x_A_e_Ln1_M1p8 <- c_A_e_Ln1_M1p8/(avogadro_per_nmol*1e-10)
    x_A_s_Ln1_M1 <- c_A_s_Ln1_M1/(avogadro_per_nmol*1e-10)
    x_A_s_Ln1_M1p0 <- c_A_s_Ln1_M1p0/(avogadro_per_nmol*1e-10)
    x_A_s_Ln1_M1p1 <- c_A_s_Ln1_M1p1/(avogadro_per_nmol*1e-10)
    x_A_s_Ln1_M1p2 <- c_A_s_Ln1_M1p2/(avogadro_per_nmol*1e-10)
    x_A_s_Ln1_M1p3 <- c_A_s_Ln1_M1p3/(avogadro_per_nmol*1e-10)
    x_A_s_Ln1_M1p4 <- c_A_s_Ln1_M1p4/(avogadro_per_nmol*1e-10)
    x_A_s_Ln1_M1p5 <- c_A_s_Ln1_M1p5/(avogadro_per_nmol*1e-10)
    x_A_s_Ln1_M1p6 <- c_A_s_Ln1_M1p6/(avogadro_per_nmol*1e-10)
    x_A_s_Ln1_M1p7 <- c_A_s_Ln1_M1p7/(avogadro_per_nmol*1e-10)
    x_A_s_Ln1_M1p8 <- c_A_s_Ln1_M1p8/(avogadro_per_nmol*1e-10)
    x_V_e_Ln2_P0 <- max(c_V_e_Ln2_P0, 0)
    x_V_e_Ln2_p0 <- max(c_V_e_Ln2_p0, 0)
    x_V_e_Ln2_P1 <- max(c_V_e_Ln2_P1, 0)
    x_V_e_Ln2_p1 <- max(c_V_e_Ln2_p1, 0)
    x_V_e_Ln2_P2 <- max(c_V_e_Ln2_P2, 0)
    x_V_e_Ln2_p2 <- max(c_V_e_Ln2_p2, 0)
    x_V_e_Ln2_P3 <- max(c_V_e_Ln2_P3, 0)
    x_V_e_Ln2_p3 <- max(c_V_e_Ln2_p3, 0)
    x_V_e_Ln2_P4 <- max(c_V_e_Ln2_P4, 0)
    x_V_e_Ln2_p4 <- max(c_V_e_Ln2_p4, 0)
    x_V_e_Ln2_P5 <- max(c_V_e_Ln2_P5, 0)
    x_V_e_Ln2_p5 <- max(c_V_e_Ln2_p5, 0)
    x_V_e_Ln2_P6 <- max(c_V_e_Ln2_P6, 0)
    x_V_e_Ln2_p6 <- max(c_V_e_Ln2_p6, 0)
    x_V_e_Ln2_P7 <- max(c_V_e_Ln2_P7, 0)
    x_V_e_Ln2_p7 <- max(c_V_e_Ln2_p7, 0)
    x_V_e_Ln2_P8 <- max(c_V_e_Ln2_P8, 0)
    x_V_e_Ln2_p8 <- max(c_V_e_Ln2_p8, 0)
    x_A_e_Ln2_M1 <- c_A_e_Ln2_M1/(avogadro_per_nmol*1e-10)
    x_A_e_Ln2_M1p0 <- c_A_e_Ln2_M1p0/(avogadro_per_nmol*1e-10)
    x_A_e_Ln2_M1p1 <- c_A_e_Ln2_M1p1/(avogadro_per_nmol*1e-10)
    x_A_e_Ln2_M1p2 <- c_A_e_Ln2_M1p2/(avogadro_per_nmol*1e-10)
    x_A_e_Ln2_M1p3 <- c_A_e_Ln2_M1p3/(avogadro_per_nmol*1e-10)
    x_A_e_Ln2_M1p4 <- c_A_e_Ln2_M1p4/(avogadro_per_nmol*1e-10)
    x_A_e_Ln2_M1p5 <- c_A_e_Ln2_M1p5/(avogadro_per_nmol*1e-10)
    x_A_e_Ln2_M1p6 <- c_A_e_Ln2_M1p6/(avogadro_per_nmol*1e-10)
    x_A_e_Ln2_M1p7 <- c_A_e_Ln2_M1p7/(avogadro_per_nmol*1e-10)
    x_A_e_Ln2_M1p8 <- c_A_e_Ln2_M1p8/(avogadro_per_nmol*1e-10)
    x_A_s_Ln2_M1 <- c_A_s_Ln2_M1/(avogadro_per_nmol*1e-10)
    x_A_s_Ln2_M1p0 <- c_A_s_Ln2_M1p0/(avogadro_per_nmol*1e-10)
    x_A_s_Ln2_M1p1 <- c_A_s_Ln2_M1p1/(avogadro_per_nmol*1e-10)
    x_A_s_Ln2_M1p2 <- c_A_s_Ln2_M1p2/(avogadro_per_nmol*1e-10)
    x_A_s_Ln2_M1p3 <- c_A_s_Ln2_M1p3/(avogadro_per_nmol*1e-10)
    x_A_s_Ln2_M1p4 <- c_A_s_Ln2_M1p4/(avogadro_per_nmol*1e-10)
    x_A_s_Ln2_M1p5 <- c_A_s_Ln2_M1p5/(avogadro_per_nmol*1e-10)
    x_A_s_Ln2_M1p6 <- c_A_s_Ln2_M1p6/(avogadro_per_nmol*1e-10)
    x_A_s_Ln2_M1p7 <- c_A_s_Ln2_M1p7/(avogadro_per_nmol*1e-10)
    x_A_s_Ln2_M1p8 <- c_A_s_Ln2_M1p8/(avogadro_per_nmol*1e-10)
    x_V_e_other_P0 <- max(c_V_e_other_P0, 0)
    x_V_e_other_p0 <- max(c_V_e_other_p0, 0)
    x_V_e_other_P1 <- max(c_V_e_other_P1, 0)
    x_V_e_other_p1 <- max(c_V_e_other_p1, 0)
    x_V_e_other_P2 <- max(c_V_e_other_P2, 0)
    x_V_e_other_p2 <- max(c_V_e_other_p2, 0)
    x_V_e_other_P3 <- max(c_V_e_other_P3, 0)
    x_V_e_other_p3 <- max(c_V_e_other_p3, 0)
    x_V_e_other_P4 <- max(c_V_e_other_P4, 0)
    x_V_e_other_p4 <- max(c_V_e_other_p4, 0)
    x_V_e_other_P5 <- max(c_V_e_other_P5, 0)
    x_V_e_other_p5 <- max(c_V_e_other_p5, 0)
    x_V_e_other_P6 <- max(c_V_e_other_P6, 0)
    x_V_e_other_p6 <- max(c_V_e_other_p6, 0)
    x_V_e_other_P7 <- max(c_V_e_other_P7, 0)
    x_V_e_other_p7 <- max(c_V_e_other_p7, 0)
    x_V_e_other_P8 <- max(c_V_e_other_P8, 0)
    x_V_e_other_p8 <- max(c_V_e_other_p8, 0)
    x_A_e_other_M1 <- c_A_e_other_M1/(avogadro_per_nmol*1e-10)
    x_A_e_other_M1p0 <- c_A_e_other_M1p0/(avogadro_per_nmol*1e-10)
    x_A_e_other_M1p1 <- c_A_e_other_M1p1/(avogadro_per_nmol*1e-10)
    x_A_e_other_M1p2 <- c_A_e_other_M1p2/(avogadro_per_nmol*1e-10)
    x_A_e_other_M1p3 <- c_A_e_other_M1p3/(avogadro_per_nmol*1e-10)
    x_A_e_other_M1p4 <- c_A_e_other_M1p4/(avogadro_per_nmol*1e-10)
    x_A_e_other_M1p5 <- c_A_e_other_M1p5/(avogadro_per_nmol*1e-10)
    x_A_e_other_M1p6 <- c_A_e_other_M1p6/(avogadro_per_nmol*1e-10)
    x_A_e_other_M1p7 <- c_A_e_other_M1p7/(avogadro_per_nmol*1e-10)
    x_A_e_other_M1p8 <- c_A_e_other_M1p8/(avogadro_per_nmol*1e-10)
    x_A_s_other_M1 <- c_A_s_other_M1/(avogadro_per_nmol*1e-10)
    x_A_s_other_M1p0 <- c_A_s_other_M1p0/(avogadro_per_nmol*1e-10)
    x_A_s_other_M1p1 <- c_A_s_other_M1p1/(avogadro_per_nmol*1e-10)
    x_A_s_other_M1p2 <- c_A_s_other_M1p2/(avogadro_per_nmol*1e-10)
    x_A_s_other_M1p3 <- c_A_s_other_M1p3/(avogadro_per_nmol*1e-10)
    x_A_s_other_M1p4 <- c_A_s_other_M1p4/(avogadro_per_nmol*1e-10)
    x_A_s_other_M1p5 <- c_A_s_other_M1p5/(avogadro_per_nmol*1e-10)
    x_A_s_other_M1p6 <- c_A_s_other_M1p6/(avogadro_per_nmol*1e-10)
    x_A_s_other_M1p7 <- c_A_s_other_M1p7/(avogadro_per_nmol*1e-10)
    x_A_s_other_M1p8 <- c_A_s_other_M1p8/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_PD1_PDL1 <- c_syn_T_C1_PD1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_PD1_PDL2 <- c_syn_T_C1_PD1_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_PD1 <- c_syn_T_C1_PD1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_PDL1 <- c_syn_T_C1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_PDL2 <- c_syn_T_C1_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_PD1_aPD1 <- c_syn_T_C1_PD1_aPD1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_PD1_aPD1_PD1 <- c_syn_T_C1_PD1_aPD1_PD1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_PDL1_aPDL1 <- c_syn_T_C1_PDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_PDL1_aPDL1_PDL1 <- c_syn_T_C1_PDL1_aPDL1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_TPDL1 <- c_syn_T_C1_TPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_TPDL1_aPDL1 <- c_syn_T_C1_TPDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_TPDL1_aPDL1_TPDL1 <- c_syn_T_C1_TPDL1_aPDL1_TPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CD28_CD80 <- c_syn_T_C1_CD28_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CD28_CD80_CD28 <- c_syn_T_C1_CD28_CD80_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CD28_CD86 <- c_syn_T_C1_CD28_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CD80_CTLA4 <- c_syn_T_C1_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CD80_CTLA4_CD80 <- c_syn_T_C1_CD80_CTLA4_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CTLA4_CD80_CTLA4 <- c_syn_T_C1_CTLA4_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CD80_CTLA4_CD80_CTLA4 <- c_syn_T_C1_CD80_CTLA4_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CD86_CTLA4 <- c_syn_T_C1_CD86_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CD86_CTLA4_CD86 <- c_syn_T_C1_CD86_CTLA4_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_PDL1_CD80 <- c_syn_T_C1_PDL1_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_PDL1_CD80_CD28 <- c_syn_T_C1_PDL1_CD80_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_PDL1_CD80_CTLA4 <- c_syn_T_C1_PDL1_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CD28 <- c_syn_T_C1_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CTLA4 <- c_syn_T_C1_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CD80 <- c_syn_T_C1_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CD80m <- c_syn_T_C1_CD80m/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CD86 <- c_syn_T_C1_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CTLA4_aCTLA4 <- c_syn_T_C1_CTLA4_aCTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_CTLA4_aCTLA4_CTLA4 <- c_syn_T_C1_CTLA4_aCTLA4_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_PD1_PDL1 <- c_syn_T_C1_Ln1_PD1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_PD1_PDL2 <- c_syn_T_C1_Ln1_PD1_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_PD1 <- c_syn_T_C1_Ln1_PD1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_PDL1 <- c_syn_T_C1_Ln1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_PDL2 <- c_syn_T_C1_Ln1_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_PD1_aPD1 <- c_syn_T_C1_Ln1_PD1_aPD1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_PD1_aPD1_PD1 <- c_syn_T_C1_Ln1_PD1_aPD1_PD1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_PDL1_aPDL1 <- c_syn_T_C1_Ln1_PDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_PDL1_aPDL1_PDL1 <- c_syn_T_C1_Ln1_PDL1_aPDL1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_TPDL1 <- c_syn_T_C1_Ln1_TPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_TPDL1_aPDL1 <- c_syn_T_C1_Ln1_TPDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_TPDL1_aPDL1_TPDL1 <- c_syn_T_C1_Ln1_TPDL1_aPDL1_TPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CD28_CD80 <- c_syn_T_C1_Ln1_CD28_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CD28_CD80_CD28 <- c_syn_T_C1_Ln1_CD28_CD80_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CD28_CD86 <- c_syn_T_C1_Ln1_CD28_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CD80_CTLA4 <- c_syn_T_C1_Ln1_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CD80_CTLA4_CD80 <- c_syn_T_C1_Ln1_CD80_CTLA4_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CTLA4_CD80_CTLA4 <- c_syn_T_C1_Ln1_CTLA4_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CD80_CTLA4_CD80_CTLA4 <- c_syn_T_C1_Ln1_CD80_CTLA4_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CD86_CTLA4 <- c_syn_T_C1_Ln1_CD86_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CD86_CTLA4_CD86 <- c_syn_T_C1_Ln1_CD86_CTLA4_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_PDL1_CD80 <- c_syn_T_C1_Ln1_PDL1_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_PDL1_CD80_CD28 <- c_syn_T_C1_Ln1_PDL1_CD80_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_PDL1_CD80_CTLA4 <- c_syn_T_C1_Ln1_PDL1_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CD28 <- c_syn_T_C1_Ln1_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CTLA4 <- c_syn_T_C1_Ln1_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CD80 <- c_syn_T_C1_Ln1_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CD80m <- c_syn_T_C1_Ln1_CD80m/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CD86 <- c_syn_T_C1_Ln1_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CTLA4_aCTLA4 <- c_syn_T_C1_Ln1_CTLA4_aCTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln1_CTLA4_aCTLA4_CTLA4 <- c_syn_T_C1_Ln1_CTLA4_aCTLA4_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_PD1_PDL1 <- c_syn_T_C1_Ln2_PD1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_PD1_PDL2 <- c_syn_T_C1_Ln2_PD1_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_PD1 <- c_syn_T_C1_Ln2_PD1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_PDL1 <- c_syn_T_C1_Ln2_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_PDL2 <- c_syn_T_C1_Ln2_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_PD1_aPD1 <- c_syn_T_C1_Ln2_PD1_aPD1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_PD1_aPD1_PD1 <- c_syn_T_C1_Ln2_PD1_aPD1_PD1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_PDL1_aPDL1 <- c_syn_T_C1_Ln2_PDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_PDL1_aPDL1_PDL1 <- c_syn_T_C1_Ln2_PDL1_aPDL1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_TPDL1 <- c_syn_T_C1_Ln2_TPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_TPDL1_aPDL1 <- c_syn_T_C1_Ln2_TPDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_TPDL1_aPDL1_TPDL1 <- c_syn_T_C1_Ln2_TPDL1_aPDL1_TPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CD28_CD80 <- c_syn_T_C1_Ln2_CD28_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CD28_CD80_CD28 <- c_syn_T_C1_Ln2_CD28_CD80_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CD28_CD86 <- c_syn_T_C1_Ln2_CD28_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CD80_CTLA4 <- c_syn_T_C1_Ln2_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CD80_CTLA4_CD80 <- c_syn_T_C1_Ln2_CD80_CTLA4_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CTLA4_CD80_CTLA4 <- c_syn_T_C1_Ln2_CTLA4_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CD80_CTLA4_CD80_CTLA4 <- c_syn_T_C1_Ln2_CD80_CTLA4_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CD86_CTLA4 <- c_syn_T_C1_Ln2_CD86_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CD86_CTLA4_CD86 <- c_syn_T_C1_Ln2_CD86_CTLA4_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_PDL1_CD80 <- c_syn_T_C1_Ln2_PDL1_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_PDL1_CD80_CD28 <- c_syn_T_C1_Ln2_PDL1_CD80_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_PDL1_CD80_CTLA4 <- c_syn_T_C1_Ln2_PDL1_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CD28 <- c_syn_T_C1_Ln2_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CTLA4 <- c_syn_T_C1_Ln2_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CD80 <- c_syn_T_C1_Ln2_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CD80m <- c_syn_T_C1_Ln2_CD80m/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CD86 <- c_syn_T_C1_Ln2_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CTLA4_aCTLA4 <- c_syn_T_C1_Ln2_CTLA4_aCTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_Ln2_CTLA4_aCTLA4_CTLA4 <- c_syn_T_C1_Ln2_CTLA4_aCTLA4_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_PD1_PDL1 <- c_syn_T_C1_other_PD1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_PD1_PDL2 <- c_syn_T_C1_other_PD1_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_PD1 <- c_syn_T_C1_other_PD1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_PDL1 <- c_syn_T_C1_other_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_PDL2 <- c_syn_T_C1_other_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_PD1_aPD1 <- c_syn_T_C1_other_PD1_aPD1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_PD1_aPD1_PD1 <- c_syn_T_C1_other_PD1_aPD1_PD1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_PDL1_aPDL1 <- c_syn_T_C1_other_PDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_PDL1_aPDL1_PDL1 <- c_syn_T_C1_other_PDL1_aPDL1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_TPDL1 <- c_syn_T_C1_other_TPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_TPDL1_aPDL1 <- c_syn_T_C1_other_TPDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_TPDL1_aPDL1_TPDL1 <- c_syn_T_C1_other_TPDL1_aPDL1_TPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CD28_CD80 <- c_syn_T_C1_other_CD28_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CD28_CD80_CD28 <- c_syn_T_C1_other_CD28_CD80_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CD28_CD86 <- c_syn_T_C1_other_CD28_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CD80_CTLA4 <- c_syn_T_C1_other_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CD80_CTLA4_CD80 <- c_syn_T_C1_other_CD80_CTLA4_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CTLA4_CD80_CTLA4 <- c_syn_T_C1_other_CTLA4_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CD80_CTLA4_CD80_CTLA4 <- c_syn_T_C1_other_CD80_CTLA4_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CD86_CTLA4 <- c_syn_T_C1_other_CD86_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CD86_CTLA4_CD86 <- c_syn_T_C1_other_CD86_CTLA4_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_PDL1_CD80 <- c_syn_T_C1_other_PDL1_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_PDL1_CD80_CD28 <- c_syn_T_C1_other_PDL1_CD80_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_PDL1_CD80_CTLA4 <- c_syn_T_C1_other_PDL1_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CD28 <- c_syn_T_C1_other_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CTLA4 <- c_syn_T_C1_other_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CD80 <- c_syn_T_C1_other_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CD80m <- c_syn_T_C1_other_CD80m/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CD86 <- c_syn_T_C1_other_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CTLA4_aCTLA4 <- c_syn_T_C1_other_CTLA4_aCTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_C1_other_CTLA4_aCTLA4_CTLA4 <- c_syn_T_C1_other_CTLA4_aCTLA4_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_PD1_PDL1 <- c_syn_T_APC_PD1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_PD1_PDL2 <- c_syn_T_APC_PD1_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_PD1 <- c_syn_T_APC_PD1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_PDL1 <- c_syn_T_APC_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_PDL2 <- c_syn_T_APC_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_PD1_aPD1 <- c_syn_T_APC_PD1_aPD1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_PD1_aPD1_PD1 <- c_syn_T_APC_PD1_aPD1_PD1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_PDL1_aPDL1 <- c_syn_T_APC_PDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_PDL1_aPDL1_PDL1 <- c_syn_T_APC_PDL1_aPDL1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_TPDL1 <- c_syn_T_APC_TPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_TPDL1_aPDL1 <- c_syn_T_APC_TPDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_TPDL1_aPDL1_TPDL1 <- c_syn_T_APC_TPDL1_aPDL1_TPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CD28_CD80 <- c_syn_T_APC_CD28_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CD28_CD80_CD28 <- c_syn_T_APC_CD28_CD80_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CD28_CD86 <- c_syn_T_APC_CD28_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CD80_CTLA4 <- c_syn_T_APC_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CD80_CTLA4_CD80 <- c_syn_T_APC_CD80_CTLA4_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CTLA4_CD80_CTLA4 <- c_syn_T_APC_CTLA4_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CD80_CTLA4_CD80_CTLA4 <- c_syn_T_APC_CD80_CTLA4_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CD86_CTLA4 <- c_syn_T_APC_CD86_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CD86_CTLA4_CD86 <- c_syn_T_APC_CD86_CTLA4_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_PDL1_CD80 <- c_syn_T_APC_PDL1_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_PDL1_CD80_CD28 <- c_syn_T_APC_PDL1_CD80_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_PDL1_CD80_CTLA4 <- c_syn_T_APC_PDL1_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CD28 <- c_syn_T_APC_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CTLA4 <- c_syn_T_APC_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CD80 <- c_syn_T_APC_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CD80m <- c_syn_T_APC_CD80m/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CD86 <- c_syn_T_APC_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CTLA4_aCTLA4 <- c_syn_T_APC_CTLA4_aCTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_CTLA4_aCTLA4_CTLA4 <- c_syn_T_APC_CTLA4_aCTLA4_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_PD1_PDL1 <- c_syn_T_APC_Ln1_PD1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_PD1_PDL2 <- c_syn_T_APC_Ln1_PD1_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_PD1 <- c_syn_T_APC_Ln1_PD1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_PDL1 <- c_syn_T_APC_Ln1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_PDL2 <- c_syn_T_APC_Ln1_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_PD1_aPD1 <- c_syn_T_APC_Ln1_PD1_aPD1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_PD1_aPD1_PD1 <- c_syn_T_APC_Ln1_PD1_aPD1_PD1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_PDL1_aPDL1 <- c_syn_T_APC_Ln1_PDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_PDL1_aPDL1_PDL1 <- c_syn_T_APC_Ln1_PDL1_aPDL1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_TPDL1 <- c_syn_T_APC_Ln1_TPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_TPDL1_aPDL1 <- c_syn_T_APC_Ln1_TPDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_TPDL1_aPDL1_TPDL1 <- c_syn_T_APC_Ln1_TPDL1_aPDL1_TPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CD28_CD80 <- c_syn_T_APC_Ln1_CD28_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CD28_CD80_CD28 <- c_syn_T_APC_Ln1_CD28_CD80_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CD28_CD86 <- c_syn_T_APC_Ln1_CD28_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CD80_CTLA4 <- c_syn_T_APC_Ln1_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CD80_CTLA4_CD80 <- c_syn_T_APC_Ln1_CD80_CTLA4_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CTLA4_CD80_CTLA4 <- c_syn_T_APC_Ln1_CTLA4_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CD80_CTLA4_CD80_CTLA4 <- c_syn_T_APC_Ln1_CD80_CTLA4_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CD86_CTLA4 <- c_syn_T_APC_Ln1_CD86_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CD86_CTLA4_CD86 <- c_syn_T_APC_Ln1_CD86_CTLA4_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_PDL1_CD80 <- c_syn_T_APC_Ln1_PDL1_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_PDL1_CD80_CD28 <- c_syn_T_APC_Ln1_PDL1_CD80_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_PDL1_CD80_CTLA4 <- c_syn_T_APC_Ln1_PDL1_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CD28 <- c_syn_T_APC_Ln1_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CTLA4 <- c_syn_T_APC_Ln1_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CD80 <- c_syn_T_APC_Ln1_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CD80m <- c_syn_T_APC_Ln1_CD80m/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CD86 <- c_syn_T_APC_Ln1_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CTLA4_aCTLA4 <- c_syn_T_APC_Ln1_CTLA4_aCTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln1_CTLA4_aCTLA4_CTLA4 <- c_syn_T_APC_Ln1_CTLA4_aCTLA4_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_PD1_PDL1 <- c_syn_T_APC_Ln2_PD1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_PD1_PDL2 <- c_syn_T_APC_Ln2_PD1_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_PD1 <- c_syn_T_APC_Ln2_PD1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_PDL1 <- c_syn_T_APC_Ln2_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_PDL2 <- c_syn_T_APC_Ln2_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_PD1_aPD1 <- c_syn_T_APC_Ln2_PD1_aPD1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_PD1_aPD1_PD1 <- c_syn_T_APC_Ln2_PD1_aPD1_PD1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_PDL1_aPDL1 <- c_syn_T_APC_Ln2_PDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_PDL1_aPDL1_PDL1 <- c_syn_T_APC_Ln2_PDL1_aPDL1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_TPDL1 <- c_syn_T_APC_Ln2_TPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_TPDL1_aPDL1 <- c_syn_T_APC_Ln2_TPDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_TPDL1_aPDL1_TPDL1 <- c_syn_T_APC_Ln2_TPDL1_aPDL1_TPDL1/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CD28_CD80 <- c_syn_T_APC_Ln2_CD28_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CD28_CD80_CD28 <- c_syn_T_APC_Ln2_CD28_CD80_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CD28_CD86 <- c_syn_T_APC_Ln2_CD28_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CD80_CTLA4 <- c_syn_T_APC_Ln2_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CD80_CTLA4_CD80 <- c_syn_T_APC_Ln2_CD80_CTLA4_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CTLA4_CD80_CTLA4 <- c_syn_T_APC_Ln2_CTLA4_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CD80_CTLA4_CD80_CTLA4 <- c_syn_T_APC_Ln2_CD80_CTLA4_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CD86_CTLA4 <- c_syn_T_APC_Ln2_CD86_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CD86_CTLA4_CD86 <- c_syn_T_APC_Ln2_CD86_CTLA4_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_PDL1_CD80 <- c_syn_T_APC_Ln2_PDL1_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_PDL1_CD80_CD28 <- c_syn_T_APC_Ln2_PDL1_CD80_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_PDL1_CD80_CTLA4 <- c_syn_T_APC_Ln2_PDL1_CD80_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CD28 <- c_syn_T_APC_Ln2_CD28/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CTLA4 <- c_syn_T_APC_Ln2_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CD80 <- c_syn_T_APC_Ln2_CD80/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CD80m <- c_syn_T_APC_Ln2_CD80m/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CD86 <- c_syn_T_APC_Ln2_CD86/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CTLA4_aCTLA4 <- c_syn_T_APC_Ln2_CTLA4_aCTLA4/(avogadro_per_nmol*1e-10)
    x_syn_T_APC_Ln2_CTLA4_aCTLA4_CTLA4 <- c_syn_T_APC_Ln2_CTLA4_aCTLA4_CTLA4/(avogadro_per_nmol*1e-10)
    x_syn_M_C_CD47 <- c_syn_M_C_CD47/(avogadro_per_nmol*1e-10)
    x_syn_M_C_SIRPa <- c_syn_M_C_SIRPa/(avogadro_per_nmol*1e-10)
    x_syn_M_C_CD47_SIRPa <- c_syn_M_C_CD47_SIRPa/(avogadro_per_nmol*1e-10)
    x_syn_M_C_PD1_PDL1 <- c_syn_M_C_PD1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_PD1_PDL2 <- c_syn_M_C_PD1_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_M_C_PD1 <- c_syn_M_C_PD1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_PDL1 <- c_syn_M_C_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_PDL2 <- c_syn_M_C_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_M_C_PD1_aPD1 <- c_syn_M_C_PD1_aPD1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_PD1_aPD1_PD1 <- c_syn_M_C_PD1_aPD1_PD1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_PDL1_aPDL1 <- c_syn_M_C_PDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_PDL1_aPDL1_PDL1 <- c_syn_M_C_PDL1_aPDL1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_PDL1_CD80 <- c_syn_M_C_PDL1_CD80/(avogadro_per_nmol*1e-10)
    x_syn_M_C_CD80 <- c_syn_M_C_CD80/(avogadro_per_nmol*1e-10)
    x_syn_M_C_CD80m <- c_syn_M_C_CD80m/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln1_CD47 <- c_syn_M_C_Ln1_CD47/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln1_SIRPa <- c_syn_M_C_Ln1_SIRPa/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln1_CD47_SIRPa <- c_syn_M_C_Ln1_CD47_SIRPa/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln1_PD1_PDL1 <- c_syn_M_C_Ln1_PD1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln1_PD1_PDL2 <- c_syn_M_C_Ln1_PD1_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln1_PD1 <- c_syn_M_C_Ln1_PD1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln1_PDL1 <- c_syn_M_C_Ln1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln1_PDL2 <- c_syn_M_C_Ln1_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln1_PD1_aPD1 <- c_syn_M_C_Ln1_PD1_aPD1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln1_PD1_aPD1_PD1 <- c_syn_M_C_Ln1_PD1_aPD1_PD1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln1_PDL1_aPDL1 <- c_syn_M_C_Ln1_PDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln1_PDL1_aPDL1_PDL1 <- c_syn_M_C_Ln1_PDL1_aPDL1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln1_PDL1_CD80 <- c_syn_M_C_Ln1_PDL1_CD80/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln1_CD80 <- c_syn_M_C_Ln1_CD80/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln1_CD80m <- c_syn_M_C_Ln1_CD80m/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln2_CD47 <- c_syn_M_C_Ln2_CD47/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln2_SIRPa <- c_syn_M_C_Ln2_SIRPa/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln2_CD47_SIRPa <- c_syn_M_C_Ln2_CD47_SIRPa/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln2_PD1_PDL1 <- c_syn_M_C_Ln2_PD1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln2_PD1_PDL2 <- c_syn_M_C_Ln2_PD1_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln2_PD1 <- c_syn_M_C_Ln2_PD1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln2_PDL1 <- c_syn_M_C_Ln2_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln2_PDL2 <- c_syn_M_C_Ln2_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln2_PD1_aPD1 <- c_syn_M_C_Ln2_PD1_aPD1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln2_PD1_aPD1_PD1 <- c_syn_M_C_Ln2_PD1_aPD1_PD1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln2_PDL1_aPDL1 <- c_syn_M_C_Ln2_PDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln2_PDL1_aPDL1_PDL1 <- c_syn_M_C_Ln2_PDL1_aPDL1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln2_PDL1_CD80 <- c_syn_M_C_Ln2_PDL1_CD80/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln2_CD80 <- c_syn_M_C_Ln2_CD80/(avogadro_per_nmol*1e-10)
    x_syn_M_C_Ln2_CD80m <- c_syn_M_C_Ln2_CD80m/(avogadro_per_nmol*1e-10)
    x_syn_M_C_other_CD47 <- c_syn_M_C_other_CD47/(avogadro_per_nmol*1e-10)
    x_syn_M_C_other_SIRPa <- c_syn_M_C_other_SIRPa/(avogadro_per_nmol*1e-10)
    x_syn_M_C_other_CD47_SIRPa <- c_syn_M_C_other_CD47_SIRPa/(avogadro_per_nmol*1e-10)
    x_syn_M_C_other_PD1_PDL1 <- c_syn_M_C_other_PD1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_other_PD1_PDL2 <- c_syn_M_C_other_PD1_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_M_C_other_PD1 <- c_syn_M_C_other_PD1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_other_PDL1 <- c_syn_M_C_other_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_other_PDL2 <- c_syn_M_C_other_PDL2/(avogadro_per_nmol*1e-10)
    x_syn_M_C_other_PD1_aPD1 <- c_syn_M_C_other_PD1_aPD1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_other_PD1_aPD1_PD1 <- c_syn_M_C_other_PD1_aPD1_PD1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_other_PDL1_aPDL1 <- c_syn_M_C_other_PDL1_aPDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_other_PDL1_aPDL1_PDL1 <- c_syn_M_C_other_PDL1_aPDL1_PDL1/(avogadro_per_nmol*1e-10)
    x_syn_M_C_other_PDL1_CD80 <- c_syn_M_C_other_PDL1_CD80/(avogadro_per_nmol*1e-10)
    x_syn_M_C_other_CD80 <- c_syn_M_C_other_CD80/(avogadro_per_nmol*1e-10)
    x_syn_M_C_other_CD80m <- c_syn_M_C_other_CD80m/(avogadro_per_nmol*1e-10)
    C_total <- 0*a_cell+x_V_T_C1+x_V_T_C2+x_V_T_C3+x_V_T_C4+x_V_T_C5   # Data S1 Rules row 2
    T_total <- 0*a_cell+x_V_T_T0+x_V_T_T1+x_V_T_T2+x_V_T_T3+x_V_T_T4+x_V_T_T5+x_V_T_T6+x_V_T_T7+x_V_T_T8+x_V_T_Th   # Data S1 Rules row 3
    Tcyt_total <- 0*a_cell+x_V_T_T1+x_V_T_T2+x_V_T_T3+x_V_T_T4+x_V_T_T5+x_V_T_T6+x_V_T_T7+x_V_T_T8   # Data S1 Rules row 4
    C1_Tcyt_total <- 0*a_cell+x_V_T_T1+x_V_T_T2+x_V_T_T3+x_V_T_T4+x_V_T_T5+x_V_T_T6+x_V_T_T7+x_V_T_T8   # Data S1 Rules row 5
    C2_Tcyt_total <- 0*a_cell+x_V_T_T1+x_V_T_T2+x_V_T_T3+x_V_T_T4+x_V_T_T5+x_V_T_T6+x_V_T_T7+x_V_T_T8   # Data S1 Rules row 6
    C3_Tcyt_total <- 0*a_cell+x_V_T_T1+x_V_T_T2+x_V_T_T3+x_V_T_T4+x_V_T_T5+x_V_T_T6+x_V_T_T7+x_V_T_T8   # Data S1 Rules row 7
    C4_Tcyt_total <- 0*a_cell+x_V_T_T1+x_V_T_T2+x_V_T_T3+x_V_T_T4+x_V_T_T5+x_V_T_T6+x_V_T_T7+x_V_T_T8   # Data S1 Rules row 8
    C5_Tcyt_total <- 0*a_cell+x_V_T_T1+x_V_T_T2+x_V_T_T3+x_V_T_T4+x_V_T_T5+x_V_T_T6+x_V_T_T7+x_V_T_T8   # Data S1 Rules row 9
    C_Ln1_total <- 0*a_cell+x_V_T_Ln1_C1+x_V_T_Ln1_C2+x_V_T_Ln1_C3+x_V_T_Ln1_C4+x_V_T_Ln1_C5   # Data S1 Rules row 12
    T_Ln1_total <- 0*a_cell+x_V_T_Ln1_T0+x_V_T_Ln1_T1+x_V_T_Ln1_T2+x_V_T_Ln1_T3+x_V_T_Ln1_T4+x_V_T_Ln1_T5+x_V_T_Ln1_T6+x_V_T_Ln1_T7+x_V_T_Ln1_T8+x_V_T_Ln1_Th   # Data S1 Rules row 13
    Tcyt_Ln1_total <- 0*a_cell+x_V_T_Ln1_T1+x_V_T_Ln1_T2+x_V_T_Ln1_T3+x_V_T_Ln1_T4+x_V_T_Ln1_T5+x_V_T_Ln1_T6+x_V_T_Ln1_T7+x_V_T_Ln1_T8   # Data S1 Rules row 14
    C1_Tcyt_Ln1_total <- 0*a_cell+x_V_T_Ln1_T1+x_V_T_Ln1_T2+x_V_T_Ln1_T3+x_V_T_Ln1_T4+x_V_T_Ln1_T5+x_V_T_Ln1_T6+x_V_T_Ln1_T7+x_V_T_Ln1_T8   # Data S1 Rules row 15
    C2_Tcyt_Ln1_total <- 0*a_cell+x_V_T_Ln1_T1+x_V_T_Ln1_T2+x_V_T_Ln1_T3+x_V_T_Ln1_T4+x_V_T_Ln1_T5+x_V_T_Ln1_T6+x_V_T_Ln1_T7+x_V_T_Ln1_T8   # Data S1 Rules row 16
    C3_Tcyt_Ln1_total <- 0*a_cell+x_V_T_Ln1_T1+x_V_T_Ln1_T2+x_V_T_Ln1_T3+x_V_T_Ln1_T4+x_V_T_Ln1_T5+x_V_T_Ln1_T6+x_V_T_Ln1_T7+x_V_T_Ln1_T8   # Data S1 Rules row 17
    C4_Tcyt_Ln1_total <- 0*a_cell+x_V_T_Ln1_T1+x_V_T_Ln1_T2+x_V_T_Ln1_T3+x_V_T_Ln1_T4+x_V_T_Ln1_T5+x_V_T_Ln1_T6+x_V_T_Ln1_T7+x_V_T_Ln1_T8   # Data S1 Rules row 18
    C5_Tcyt_Ln1_total <- 0*a_cell+x_V_T_Ln1_T1+x_V_T_Ln1_T2+x_V_T_Ln1_T3+x_V_T_Ln1_T4+x_V_T_Ln1_T5+x_V_T_Ln1_T6+x_V_T_Ln1_T7+x_V_T_Ln1_T8   # Data S1 Rules row 19
    C_Ln2_total <- 0*a_cell+x_V_T_Ln2_C1+x_V_T_Ln2_C2+x_V_T_Ln2_C3+x_V_T_Ln2_C4+x_V_T_Ln2_C5   # Data S1 Rules row 22
    T_Ln2_total <- 0*a_cell+x_V_T_Ln2_T0+x_V_T_Ln2_T1+x_V_T_Ln2_T2+x_V_T_Ln2_T3+x_V_T_Ln2_T4+x_V_T_Ln2_T5+x_V_T_Ln2_T6+x_V_T_Ln2_T7+x_V_T_Ln2_T8+x_V_T_Ln2_Th   # Data S1 Rules row 23
    Tcyt_Ln2_total <- 0*a_cell+x_V_T_Ln2_T1+x_V_T_Ln2_T2+x_V_T_Ln2_T3+x_V_T_Ln2_T4+x_V_T_Ln2_T5+x_V_T_Ln2_T6+x_V_T_Ln2_T7+x_V_T_Ln2_T8   # Data S1 Rules row 24
    C1_Tcyt_Ln2_total <- 0*a_cell+x_V_T_Ln2_T1+x_V_T_Ln2_T2+x_V_T_Ln2_T3+x_V_T_Ln2_T4+x_V_T_Ln2_T5+x_V_T_Ln2_T6+x_V_T_Ln2_T7+x_V_T_Ln2_T8   # Data S1 Rules row 25
    C2_Tcyt_Ln2_total <- 0*a_cell+x_V_T_Ln2_T1+x_V_T_Ln2_T2+x_V_T_Ln2_T3+x_V_T_Ln2_T4+x_V_T_Ln2_T5+x_V_T_Ln2_T6+x_V_T_Ln2_T7+x_V_T_Ln2_T8   # Data S1 Rules row 26
    C3_Tcyt_Ln2_total <- 0*a_cell+x_V_T_Ln2_T1+x_V_T_Ln2_T2+x_V_T_Ln2_T3+x_V_T_Ln2_T4+x_V_T_Ln2_T5+x_V_T_Ln2_T6+x_V_T_Ln2_T7+x_V_T_Ln2_T8   # Data S1 Rules row 27
    C4_Tcyt_Ln2_total <- 0*a_cell+x_V_T_Ln2_T1+x_V_T_Ln2_T2+x_V_T_Ln2_T3+x_V_T_Ln2_T4+x_V_T_Ln2_T5+x_V_T_Ln2_T6+x_V_T_Ln2_T7+x_V_T_Ln2_T8   # Data S1 Rules row 28
    C5_Tcyt_Ln2_total <- 0*a_cell+x_V_T_Ln2_T1+x_V_T_Ln2_T2+x_V_T_Ln2_T3+x_V_T_Ln2_T4+x_V_T_Ln2_T5+x_V_T_Ln2_T6+x_V_T_Ln2_T7+x_V_T_Ln2_T8   # Data S1 Rules row 29
    C_other_total <- 0*a_cell+x_V_T_other_C1+x_V_T_other_C2+x_V_T_other_C3+x_V_T_other_C4+x_V_T_other_C5   # Data S1 Rules row 32
    T_other_total <- 0*a_cell+x_V_T_other_T0+x_V_T_other_T1+x_V_T_other_T2+x_V_T_other_T3+x_V_T_other_T4+x_V_T_other_T5+x_V_T_other_T6+x_V_T_other_T7+x_V_T_other_T8+x_V_T_other_Th   # Data S1 Rules row 33
    Tcyt_other_total <- 0*a_cell+x_V_T_other_T1+x_V_T_other_T2+x_V_T_other_T3+x_V_T_other_T4+x_V_T_other_T5+x_V_T_other_T6+x_V_T_other_T7+x_V_T_other_T8   # Data S1 Rules row 34
    C1_Tcyt_other_total <- 0*a_cell+x_V_T_other_T1+x_V_T_other_T2+x_V_T_other_T3+x_V_T_other_T4+x_V_T_other_T5+x_V_T_other_T6+x_V_T_other_T7+x_V_T_other_T8   # Data S1 Rules row 35
    C2_Tcyt_other_total <- 0*a_cell+x_V_T_other_T1+x_V_T_other_T2+x_V_T_other_T3+x_V_T_other_T4+x_V_T_other_T5+x_V_T_other_T6+x_V_T_other_T7+x_V_T_other_T8   # Data S1 Rules row 36
    C3_Tcyt_other_total <- 0*a_cell+x_V_T_other_T1+x_V_T_other_T2+x_V_T_other_T3+x_V_T_other_T4+x_V_T_other_T5+x_V_T_other_T6+x_V_T_other_T7+x_V_T_other_T8   # Data S1 Rules row 37
    C4_Tcyt_other_total <- 0*a_cell+x_V_T_other_T1+x_V_T_other_T2+x_V_T_other_T3+x_V_T_other_T4+x_V_T_other_T5+x_V_T_other_T6+x_V_T_other_T7+x_V_T_other_T8   # Data S1 Rules row 38
    C5_Tcyt_other_total <- 0*a_cell+x_V_T_other_T1+x_V_T_other_T2+x_V_T_other_T3+x_V_T_other_T4+x_V_T_other_T5+x_V_T_other_T6+x_V_T_other_T7+x_V_T_other_T8   # Data S1 Rules row 39
    T_LN_total <- 0*a_cell+x_V_LN_T0+x_V_LN_T1+x_V_LN_T2+x_V_LN_T3+x_V_LN_T4+x_V_LN_T5+x_V_LN_T6+x_V_LN_T7+x_V_LN_T8+x_V_LN_Th   # Data S1 Rules row 41
    T_LN_Ln1_total <- 0*a_cell+x_V_LN_Ln1_T0+x_V_LN_Ln1_T1+x_V_LN_Ln1_T2+x_V_LN_Ln1_T3+x_V_LN_Ln1_T4+x_V_LN_Ln1_T5+x_V_LN_Ln1_T6+x_V_LN_Ln1_T7+x_V_LN_Ln1_T8+x_V_LN_Ln1_Th   # Data S1 Rules row 42
    T_LN_Ln2_total <- 0*a_cell+x_V_LN_Ln2_T0+x_V_LN_Ln2_T1+x_V_LN_Ln2_T2+x_V_LN_Ln2_T3+x_V_LN_Ln2_T4+x_V_LN_Ln2_T5+x_V_LN_Ln2_T6+x_V_LN_Ln2_T7+x_V_LN_Ln2_T8+x_V_LN_Ln2_Th   # Data S1 Rules row 43
    C_max <- x_V_T_K   # Data S1 Rules row 44
    C_max_Ln1 <- x_V_T_Ln1_K   # Data S1 Rules row 45
    C_max_Ln2 <- x_V_T_Ln2_K   # Data S1 Rules row 46
    C_max_other <- x_V_T_other_K   # Data S1 Rules row 47
    Tregs_ <- x_V_T_T0   # Data S1 Rules row 48
    Tregs__Ln1 <- x_V_T_Ln1_T0   # Data S1 Rules row 49
    Tregs__Ln2 <- x_V_T_Ln2_T0   # Data S1 Rules row 50
    Tregs__other <- x_V_T_other_T0   # Data S1 Rules row 51
    H_APC <- n_sites_apc*x_V_LN_mAPC/(n_sites_apc*x_V_LN_mAPC+x_V_LN_nT0*n_t0_clones+a_cell)   # Data S1 Rules row 58
    H_mAPC <- n_sites_apc*x_V_LN_mAPC/(n_sites_apc*x_V_LN_mAPC+x_V_LN_nT1*n_t1_clones+a_cell)   # Data S1 Rules row 59
    H_APCh <- n_sites_apc*x_V_LN_mAPC/(n_sites_apc*x_V_LN_mAPC+x_V_LN_nT0*n_t1_clones+a_cell)   # Data S1 Rules row 60
    H_APC_Ln1 <- n_sites_apc*x_V_LN_Ln1_mAPC_Ln1/(n_sites_apc*x_V_LN_Ln1_mAPC_Ln1+x_V_LN_Ln1_nT0*n_t0_clones+a_cell)   # Data S1 Rules row 61
    H_mAPC_Ln1 <- n_sites_apc*x_V_LN_Ln1_mAPC_Ln1/(n_sites_apc*x_V_LN_Ln1_mAPC_Ln1+x_V_LN_Ln1_nT1*n_t1_clones+a_cell)   # Data S1 Rules row 62
    H_APCh_Ln1 <- n_sites_apc*x_V_LN_Ln1_mAPC_Ln1/(n_sites_apc*x_V_LN_Ln1_mAPC_Ln1+x_V_LN_Ln1_nT0*n_t1_clones+a_cell)   # Data S1 Rules row 63
    H_APC_Ln2 <- n_sites_apc*x_V_LN_Ln1_mAPC_Ln2/(n_sites_apc*x_V_LN_Ln1_mAPC_Ln2+x_V_LN_Ln1_nT0*n_t0_clones+a_cell)   # Data S1 Rules row 64
    H_mAPC_Ln2 <- n_sites_apc*x_V_LN_Ln1_mAPC_Ln2/(n_sites_apc*x_V_LN_Ln1_mAPC_Ln2+x_V_LN_Ln1_nT1*n_t1_clones+a_cell)   # Data S1 Rules row 65
    H_APCh_Ln2 <- n_sites_apc*x_V_LN_Ln1_mAPC_Ln2/(n_sites_apc*x_V_LN_Ln1_mAPC_Ln2+x_V_LN_Ln1_nT0*n_t1_clones+a_cell)   # Data S1 Rules row 66
    H_APC_other <- n_sites_apc*x_V_LN_Ln2_mAPC_other/(n_sites_apc*x_V_LN_Ln2_mAPC_other+x_V_LN_Ln2_nT0*n_t0_clones+a_cell)   # Data S1 Rules row 67
    H_mAPC_other <- n_sites_apc*x_V_LN_Ln2_mAPC_other/(n_sites_apc*x_V_LN_Ln2_mAPC_other+x_V_LN_Ln2_nT1*n_t1_clones+a_cell)   # Data S1 Rules row 68
    H_APCh_other <- n_sites_apc*x_V_LN_Ln2_mAPC_other/(n_sites_apc*x_V_LN_Ln2_mAPC_other+x_V_LN_Ln2_nT0*n_t1_clones+a_cell)   # Data S1 Rules row 69
    # The TCR-occupancy rules (Data S1 Rules rows 70-141) take the smaller root of a
    # quadratic, written in
    # Data S1 as 0.5*(S - sqrt(S^2 - 4*A*B)). It is entered here as the identical
    # 2*A*B/(S + sqrt(S^2 - 4*A*B)), which does not cancel when the peptide-MHC
    # density A is small next to S.
    pTCR_p0_MHC_total <- a_k_M1p0_TCR_off/(a_k_M1p0_TCR_off+a_phi_M1p0_TCR)*(a_k_M1p0_TCR_p/(a_k_M1p0_TCR_off+a_k_M1p0_TCR_p))^n_m1p0_tcr*(2*x_A_s_M1p0/n_t0_clones*a_TCR_p0_total/(x_A_s_M1p0/n_t0_clones+a_TCR_p0_total+a_k_M1p0_TCR_off/k_m1p0_tcr_on+a_TCR_p0_total*sqrt(((x_A_s_M1p0/n_t0_clones+a_TCR_p0_total+a_k_M1p0_TCR_off/k_m1p0_tcr_on)/a_TCR_p0_total)^2-4*x_A_s_M1p0/n_t0_clones/a_TCR_p0_total)))   # Data S1 Rules row 70
    H_P0 <- pTCR_p0_MHC_total/(pTCR_p0_MHC_total+a_p0_50)   # Data S1 Rules row 71
    pTCR_p0_MHC_Ln1_total <- a_k_M1p0_TCR_off/(a_k_M1p0_TCR_off+a_phi_M1p0_TCR)*(a_k_M1p0_TCR_p/(a_k_M1p0_TCR_off+a_k_M1p0_TCR_p))^n_m1p0_tcr*(2*x_A_s_Ln1_M1p0/n_t0_clones*a_TCR_p0_total/(x_A_s_Ln1_M1p0/n_t0_clones+a_TCR_p0_total+a_k_M1p0_TCR_off/k_m1p0_tcr_on+a_TCR_p0_total*sqrt(((x_A_s_Ln1_M1p0/n_t0_clones+a_TCR_p0_total+a_k_M1p0_TCR_off/k_m1p0_tcr_on)/a_TCR_p0_total)^2-4*x_A_s_Ln1_M1p0/n_t0_clones/a_TCR_p0_total)))   # Data S1 Rules row 72
    H_P0_Ln1 <- pTCR_p0_MHC_Ln1_total/(pTCR_p0_MHC_Ln1_total+a_p0_50)   # Data S1 Rules row 73
    pTCR_p0_MHC_Ln2_total <- a_k_M1p0_TCR_off/(a_k_M1p0_TCR_off+a_phi_M1p0_TCR)*(a_k_M1p0_TCR_p/(a_k_M1p0_TCR_off+a_k_M1p0_TCR_p))^n_m1p0_tcr*(2*x_A_s_Ln2_M1p0/n_t0_clones*a_TCR_p0_total/(x_A_s_Ln2_M1p0/n_t0_clones+a_TCR_p0_total+a_k_M1p0_TCR_off/k_m1p0_tcr_on+a_TCR_p0_total*sqrt(((x_A_s_Ln2_M1p0/n_t0_clones+a_TCR_p0_total+a_k_M1p0_TCR_off/k_m1p0_tcr_on)/a_TCR_p0_total)^2-4*x_A_s_Ln2_M1p0/n_t0_clones/a_TCR_p0_total)))   # Data S1 Rules row 74
    H_P0_Ln2 <- pTCR_p0_MHC_Ln2_total/(pTCR_p0_MHC_Ln2_total+a_p0_50)   # Data S1 Rules row 75
    pTCR_p0_MHC_other_total <- a_k_M1p0_TCR_off/(a_k_M1p0_TCR_off+a_phi_M1p0_TCR)*(a_k_M1p0_TCR_p/(a_k_M1p0_TCR_off+a_k_M1p0_TCR_p))^n_m1p0_tcr*(2*x_A_s_other_M1p0/n_t0_clones*a_TCR_p0_total/(x_A_s_other_M1p0/n_t0_clones+a_TCR_p0_total+a_k_M1p0_TCR_off/k_m1p0_tcr_on+a_TCR_p0_total*sqrt(((x_A_s_other_M1p0/n_t0_clones+a_TCR_p0_total+a_k_M1p0_TCR_off/k_m1p0_tcr_on)/a_TCR_p0_total)^2-4*x_A_s_other_M1p0/n_t0_clones/a_TCR_p0_total)))   # Data S1 Rules row 76
    H_P0_other <- pTCR_p0_MHC_other_total/(pTCR_p0_MHC_other_total+a_p0_50)   # Data S1 Rules row 77
    pTCR_p1_MHC_total <- a_k_M1p1_TCR_off/(a_k_M1p1_TCR_off+a_phi_M1p1_TCR)*(a_k_M1p1_TCR_p/(a_k_M1p1_TCR_off+a_k_M1p1_TCR_p))^n_m1p1_tcr*(2*x_A_s_M1p1/n_t1_clones*a_TCR_p1_total/(x_A_s_M1p1/n_t1_clones+a_TCR_p1_total+a_k_M1p1_TCR_off/k_m1p1_tcr_on+a_TCR_p1_total*sqrt(((x_A_s_M1p1/n_t1_clones+a_TCR_p1_total+a_k_M1p1_TCR_off/k_m1p1_tcr_on)/a_TCR_p1_total)^2-4*x_A_s_M1p1/n_t1_clones/a_TCR_p1_total)))   # Data S1 Rules row 78
    H_P1 <- pTCR_p1_MHC_total/(pTCR_p1_MHC_total+a_p1_50)   # Data S1 Rules row 79
    pTCR_p1_MHC_Ln1_total <- a_k_M1p1_TCR_off/(a_k_M1p1_TCR_off+a_phi_M1p1_TCR)*(a_k_M1p1_TCR_p/(a_k_M1p1_TCR_off+a_k_M1p1_TCR_p))^n_m1p1_tcr*(2*x_A_s_Ln1_M1p1/n_t1_clones*a_TCR_p1_total/(x_A_s_Ln1_M1p1/n_t1_clones+a_TCR_p1_total+a_k_M1p1_TCR_off/k_m1p1_tcr_on+a_TCR_p1_total*sqrt(((x_A_s_Ln1_M1p1/n_t1_clones+a_TCR_p1_total+a_k_M1p1_TCR_off/k_m1p1_tcr_on)/a_TCR_p1_total)^2-4*x_A_s_Ln1_M1p1/n_t1_clones/a_TCR_p1_total)))   # Data S1 Rules row 80
    H_P1_Ln1 <- pTCR_p1_MHC_Ln1_total/(pTCR_p1_MHC_Ln1_total+a_p1_50)   # Data S1 Rules row 81
    pTCR_p1_MHC_Ln2_total <- a_k_M1p1_TCR_off/(a_k_M1p1_TCR_off+a_phi_M1p1_TCR)*(a_k_M1p1_TCR_p/(a_k_M1p1_TCR_off+a_k_M1p1_TCR_p))^n_m1p1_tcr*(2*x_A_s_Ln2_M1p1/n_t1_clones*a_TCR_p1_total/(x_A_s_Ln2_M1p1/n_t1_clones+a_TCR_p1_total+a_k_M1p1_TCR_off/k_m1p1_tcr_on+a_TCR_p1_total*sqrt(((x_A_s_Ln2_M1p1/n_t1_clones+a_TCR_p1_total+a_k_M1p1_TCR_off/k_m1p1_tcr_on)/a_TCR_p1_total)^2-4*x_A_s_Ln2_M1p1/n_t1_clones/a_TCR_p1_total)))   # Data S1 Rules row 82
    H_P1_Ln2 <- pTCR_p1_MHC_Ln2_total/(pTCR_p1_MHC_Ln2_total+a_p1_50)   # Data S1 Rules row 83
    pTCR_p1_MHC_other_total <- a_k_M1p1_TCR_off/(a_k_M1p1_TCR_off+a_phi_M1p1_TCR)*(a_k_M1p1_TCR_p/(a_k_M1p1_TCR_off+a_k_M1p1_TCR_p))^n_m1p1_tcr*(2*x_A_s_other_M1p1/n_t1_clones*a_TCR_p1_total/(x_A_s_other_M1p1/n_t1_clones+a_TCR_p1_total+a_k_M1p1_TCR_off/k_m1p1_tcr_on+a_TCR_p1_total*sqrt(((x_A_s_other_M1p1/n_t1_clones+a_TCR_p1_total+a_k_M1p1_TCR_off/k_m1p1_tcr_on)/a_TCR_p1_total)^2-4*x_A_s_other_M1p1/n_t1_clones/a_TCR_p1_total)))   # Data S1 Rules row 84
    H_P1_other <- pTCR_p1_MHC_other_total/(pTCR_p1_MHC_other_total+a_p1_50)   # Data S1 Rules row 85
    pTCR_p2_MHC_total <- a_k_M1p2_TCR_off/(a_k_M1p2_TCR_off+a_phi_M1p2_TCR)*(a_k_M1p2_TCR_p/(a_k_M1p2_TCR_off+a_k_M1p2_TCR_p))^n_m1p2_tcr*(2*x_A_s_M1p2/n_t2_clones*a_TCR_p2_total/(x_A_s_M1p2/n_t2_clones+a_TCR_p2_total+a_k_M1p2_TCR_off/k_m1p2_tcr_on+a_TCR_p2_total*sqrt(((x_A_s_M1p2/n_t2_clones+a_TCR_p2_total+a_k_M1p2_TCR_off/k_m1p2_tcr_on)/a_TCR_p2_total)^2-4*x_A_s_M1p2/n_t2_clones/a_TCR_p2_total)))   # Data S1 Rules row 86
    H_P2 <- pTCR_p2_MHC_total/(pTCR_p2_MHC_total+a_p2_50)   # Data S1 Rules row 87
    pTCR_p2_MHC_Ln1_total <- a_k_M1p2_TCR_off/(a_k_M1p2_TCR_off+a_phi_M1p2_TCR)*(a_k_M1p2_TCR_p/(a_k_M1p2_TCR_off+a_k_M1p2_TCR_p))^n_m1p2_tcr*(2*x_A_s_Ln1_M1p2/n_t2_clones*a_TCR_p2_total/(x_A_s_Ln1_M1p2/n_t2_clones+a_TCR_p2_total+a_k_M1p2_TCR_off/k_m1p2_tcr_on+a_TCR_p2_total*sqrt(((x_A_s_Ln1_M1p2/n_t2_clones+a_TCR_p2_total+a_k_M1p2_TCR_off/k_m1p2_tcr_on)/a_TCR_p2_total)^2-4*x_A_s_Ln1_M1p2/n_t2_clones/a_TCR_p2_total)))   # Data S1 Rules row 88
    H_P2_Ln1 <- pTCR_p2_MHC_Ln1_total/(pTCR_p2_MHC_Ln1_total+a_p2_50)   # Data S1 Rules row 89
    pTCR_p2_MHC_Ln2_total <- a_k_M1p2_TCR_off/(a_k_M1p2_TCR_off+a_phi_M1p2_TCR)*(a_k_M1p2_TCR_p/(a_k_M1p2_TCR_off+a_k_M1p2_TCR_p))^n_m1p2_tcr*(2*x_A_s_Ln2_M1p2/n_t2_clones*a_TCR_p2_total/(x_A_s_Ln2_M1p2/n_t2_clones+a_TCR_p2_total+a_k_M1p2_TCR_off/k_m1p2_tcr_on+a_TCR_p2_total*sqrt(((x_A_s_Ln2_M1p2/n_t2_clones+a_TCR_p2_total+a_k_M1p2_TCR_off/k_m1p2_tcr_on)/a_TCR_p2_total)^2-4*x_A_s_Ln2_M1p2/n_t2_clones/a_TCR_p2_total)))   # Data S1 Rules row 90
    H_P2_Ln2 <- pTCR_p2_MHC_Ln2_total/(pTCR_p2_MHC_Ln2_total+a_p2_50)   # Data S1 Rules row 91
    pTCR_p2_MHC_other_total <- a_k_M1p2_TCR_off/(a_k_M1p2_TCR_off+a_phi_M1p2_TCR)*(a_k_M1p2_TCR_p/(a_k_M1p2_TCR_off+a_k_M1p2_TCR_p))^n_m1p2_tcr*(2*x_A_s_other_M1p2/n_t2_clones*a_TCR_p2_total/(x_A_s_other_M1p2/n_t2_clones+a_TCR_p2_total+a_k_M1p2_TCR_off/k_m1p2_tcr_on+a_TCR_p2_total*sqrt(((x_A_s_other_M1p2/n_t2_clones+a_TCR_p2_total+a_k_M1p2_TCR_off/k_m1p2_tcr_on)/a_TCR_p2_total)^2-4*x_A_s_other_M1p2/n_t2_clones/a_TCR_p2_total)))   # Data S1 Rules row 92
    H_P2_other <- pTCR_p2_MHC_other_total/(pTCR_p2_MHC_other_total+a_p2_50)   # Data S1 Rules row 93
    pTCR_p3_MHC_total <- a_k_M1p3_TCR_off/(a_k_M1p3_TCR_off+a_phi_M1p3_TCR)*(a_k_M1p3_TCR_p/(a_k_M1p3_TCR_off+a_k_M1p3_TCR_p))^n_m1p3_tcr*(2*x_A_s_M1p3/n_t3_clones*a_TCR_p3_total/(x_A_s_M1p3/n_t3_clones+a_TCR_p3_total+a_k_M1p3_TCR_off/k_m1p3_tcr_on+a_TCR_p3_total*sqrt(((x_A_s_M1p3/n_t3_clones+a_TCR_p3_total+a_k_M1p3_TCR_off/k_m1p3_tcr_on)/a_TCR_p3_total)^2-4*x_A_s_M1p3/n_t3_clones/a_TCR_p3_total)))   # Data S1 Rules row 94
    H_P3 <- pTCR_p3_MHC_total/(pTCR_p3_MHC_total+a_p3_50)   # Data S1 Rules row 95
    pTCR_p3_MHC_Ln1_total <- a_k_M1p3_TCR_off/(a_k_M1p3_TCR_off+a_phi_M1p3_TCR)*(a_k_M1p3_TCR_p/(a_k_M1p3_TCR_off+a_k_M1p3_TCR_p))^n_m1p3_tcr*(2*x_A_s_Ln1_M1p3/n_t3_clones*a_TCR_p3_total/(x_A_s_Ln1_M1p3/n_t3_clones+a_TCR_p3_total+a_k_M1p3_TCR_off/k_m1p3_tcr_on+a_TCR_p3_total*sqrt(((x_A_s_Ln1_M1p3/n_t3_clones+a_TCR_p3_total+a_k_M1p3_TCR_off/k_m1p3_tcr_on)/a_TCR_p3_total)^2-4*x_A_s_Ln1_M1p3/n_t3_clones/a_TCR_p3_total)))   # Data S1 Rules row 96
    H_P3_Ln1 <- pTCR_p3_MHC_Ln1_total/(pTCR_p3_MHC_Ln1_total+a_p3_50)   # Data S1 Rules row 97
    pTCR_p3_MHC_Ln2_total <- a_k_M1p3_TCR_off/(a_k_M1p3_TCR_off+a_phi_M1p3_TCR)*(a_k_M1p3_TCR_p/(a_k_M1p3_TCR_off+a_k_M1p3_TCR_p))^n_m1p3_tcr*(2*x_A_s_Ln2_M1p3/n_t3_clones*a_TCR_p3_total/(x_A_s_Ln2_M1p3/n_t3_clones+a_TCR_p3_total+a_k_M1p3_TCR_off/k_m1p3_tcr_on+a_TCR_p3_total*sqrt(((x_A_s_Ln2_M1p3/n_t3_clones+a_TCR_p3_total+a_k_M1p3_TCR_off/k_m1p3_tcr_on)/a_TCR_p3_total)^2-4*x_A_s_Ln2_M1p3/n_t3_clones/a_TCR_p3_total)))   # Data S1 Rules row 98
    H_P3_Ln2 <- pTCR_p3_MHC_Ln2_total/(pTCR_p3_MHC_Ln2_total+a_p3_50)   # Data S1 Rules row 99
    pTCR_p3_MHC_other_total <- a_k_M1p3_TCR_off/(a_k_M1p3_TCR_off+a_phi_M1p3_TCR)*(a_k_M1p3_TCR_p/(a_k_M1p3_TCR_off+a_k_M1p3_TCR_p))^n_m1p3_tcr*(2*x_A_s_other_M1p3/n_t3_clones*a_TCR_p3_total/(x_A_s_other_M1p3/n_t3_clones+a_TCR_p3_total+a_k_M1p3_TCR_off/k_m1p3_tcr_on+a_TCR_p3_total*sqrt(((x_A_s_other_M1p3/n_t3_clones+a_TCR_p3_total+a_k_M1p3_TCR_off/k_m1p3_tcr_on)/a_TCR_p3_total)^2-4*x_A_s_other_M1p3/n_t3_clones/a_TCR_p3_total)))   # Data S1 Rules row 100
    H_P3_other <- pTCR_p3_MHC_other_total/(pTCR_p3_MHC_other_total+a_p3_50)   # Data S1 Rules row 101
    pTCR_p4_MHC_total <- a_k_M1p4_TCR_off/(a_k_M1p4_TCR_off+a_phi_M1p4_TCR)*(a_k_M1p4_TCR_p/(a_k_M1p4_TCR_off+a_k_M1p4_TCR_p))^n_m1p4_tcr*(2*x_A_s_M1p4/n_t4_clones*a_TCR_p4_total/(x_A_s_M1p4/n_t4_clones+a_TCR_p4_total+a_k_M1p4_TCR_off/k_m1p4_tcr_on+a_TCR_p4_total*sqrt(((x_A_s_M1p4/n_t4_clones+a_TCR_p4_total+a_k_M1p4_TCR_off/k_m1p4_tcr_on)/a_TCR_p4_total)^2-4*x_A_s_M1p4/n_t4_clones/a_TCR_p4_total)))   # Data S1 Rules row 102
    H_P4 <- pTCR_p4_MHC_total/(pTCR_p4_MHC_total+a_p4_50)   # Data S1 Rules row 103
    pTCR_p4_MHC_Ln1_total <- a_k_M1p4_TCR_off/(a_k_M1p4_TCR_off+a_phi_M1p4_TCR)*(a_k_M1p4_TCR_p/(a_k_M1p4_TCR_off+a_k_M1p4_TCR_p))^n_m1p4_tcr*(2*x_A_s_Ln1_M1p4/n_t4_clones*a_TCR_p4_total/(x_A_s_Ln1_M1p4/n_t4_clones+a_TCR_p4_total+a_k_M1p4_TCR_off/k_m1p4_tcr_on+a_TCR_p4_total*sqrt(((x_A_s_Ln1_M1p4/n_t4_clones+a_TCR_p4_total+a_k_M1p4_TCR_off/k_m1p4_tcr_on)/a_TCR_p4_total)^2-4*x_A_s_Ln1_M1p4/n_t4_clones/a_TCR_p4_total)))   # Data S1 Rules row 104
    H_P4_Ln1 <- pTCR_p4_MHC_Ln1_total/(pTCR_p4_MHC_Ln1_total+a_p4_50)   # Data S1 Rules row 105
    pTCR_p4_MHC_Ln2_total <- a_k_M1p4_TCR_off/(a_k_M1p4_TCR_off+a_phi_M1p4_TCR)*(a_k_M1p4_TCR_p/(a_k_M1p4_TCR_off+a_k_M1p4_TCR_p))^n_m1p4_tcr*(2*x_A_s_Ln2_M1p4/n_t4_clones*a_TCR_p4_total/(x_A_s_Ln2_M1p4/n_t4_clones+a_TCR_p4_total+a_k_M1p4_TCR_off/k_m1p4_tcr_on+a_TCR_p4_total*sqrt(((x_A_s_Ln2_M1p4/n_t4_clones+a_TCR_p4_total+a_k_M1p4_TCR_off/k_m1p4_tcr_on)/a_TCR_p4_total)^2-4*x_A_s_Ln2_M1p4/n_t4_clones/a_TCR_p4_total)))   # Data S1 Rules row 106
    H_P4_Ln2 <- pTCR_p4_MHC_Ln2_total/(pTCR_p4_MHC_Ln2_total+a_p4_50)   # Data S1 Rules row 107
    pTCR_p4_MHC_other_total <- a_k_M1p4_TCR_off/(a_k_M1p4_TCR_off+a_phi_M1p4_TCR)*(a_k_M1p4_TCR_p/(a_k_M1p4_TCR_off+a_k_M1p4_TCR_p))^n_m1p4_tcr*(2*x_A_s_other_M1p4/n_t4_clones*a_TCR_p4_total/(x_A_s_other_M1p4/n_t4_clones+a_TCR_p4_total+a_k_M1p4_TCR_off/k_m1p4_tcr_on+a_TCR_p4_total*sqrt(((x_A_s_other_M1p4/n_t4_clones+a_TCR_p4_total+a_k_M1p4_TCR_off/k_m1p4_tcr_on)/a_TCR_p4_total)^2-4*x_A_s_other_M1p4/n_t4_clones/a_TCR_p4_total)))   # Data S1 Rules row 108
    H_P4_other <- pTCR_p4_MHC_other_total/(pTCR_p4_MHC_other_total+a_p4_50)   # Data S1 Rules row 109
    pTCR_p5_MHC_total <- a_k_M1p5_TCR_off/(a_k_M1p5_TCR_off+a_phi_M1p5_TCR)*(a_k_M1p5_TCR_p/(a_k_M1p5_TCR_off+a_k_M1p5_TCR_p))^n_m1p5_tcr*(2*x_A_s_M1p5/n_t5_clones*a_TCR_p5_total/(x_A_s_M1p5/n_t5_clones+a_TCR_p5_total+a_k_M1p5_TCR_off/k_m1p5_tcr_on+a_TCR_p5_total*sqrt(((x_A_s_M1p5/n_t5_clones+a_TCR_p5_total+a_k_M1p5_TCR_off/k_m1p5_tcr_on)/a_TCR_p5_total)^2-4*x_A_s_M1p5/n_t5_clones/a_TCR_p5_total)))   # Data S1 Rules row 110
    H_P5 <- pTCR_p5_MHC_total/(pTCR_p5_MHC_total+a_p5_50)   # Data S1 Rules row 111
    pTCR_p5_MHC_Ln1_total <- a_k_M1p5_TCR_off/(a_k_M1p5_TCR_off+a_phi_M1p5_TCR)*(a_k_M1p5_TCR_p/(a_k_M1p5_TCR_off+a_k_M1p5_TCR_p))^n_m1p5_tcr*(2*x_A_s_Ln1_M1p5/n_t5_clones*a_TCR_p5_total/(x_A_s_Ln1_M1p5/n_t5_clones+a_TCR_p5_total+a_k_M1p5_TCR_off/k_m1p5_tcr_on+a_TCR_p5_total*sqrt(((x_A_s_Ln1_M1p5/n_t5_clones+a_TCR_p5_total+a_k_M1p5_TCR_off/k_m1p5_tcr_on)/a_TCR_p5_total)^2-4*x_A_s_Ln1_M1p5/n_t5_clones/a_TCR_p5_total)))   # Data S1 Rules row 112
    H_P5_Ln1 <- pTCR_p5_MHC_Ln1_total/(pTCR_p5_MHC_Ln1_total+a_p5_50)   # Data S1 Rules row 113
    pTCR_p5_MHC_Ln2_total <- a_k_M1p5_TCR_off/(a_k_M1p5_TCR_off+a_phi_M1p5_TCR)*(a_k_M1p5_TCR_p/(a_k_M1p5_TCR_off+a_k_M1p5_TCR_p))^n_m1p5_tcr*(2*x_A_s_Ln2_M1p5/n_t5_clones*a_TCR_p5_total/(x_A_s_Ln2_M1p5/n_t5_clones+a_TCR_p5_total+a_k_M1p5_TCR_off/k_m1p5_tcr_on+a_TCR_p5_total*sqrt(((x_A_s_Ln2_M1p5/n_t5_clones+a_TCR_p5_total+a_k_M1p5_TCR_off/k_m1p5_tcr_on)/a_TCR_p5_total)^2-4*x_A_s_Ln2_M1p5/n_t5_clones/a_TCR_p5_total)))   # Data S1 Rules row 114
    H_P5_Ln2 <- pTCR_p5_MHC_Ln2_total/(pTCR_p5_MHC_Ln2_total+a_p5_50)   # Data S1 Rules row 115
    pTCR_p5_MHC_other_total <- a_k_M1p5_TCR_off/(a_k_M1p5_TCR_off+a_phi_M1p5_TCR)*(a_k_M1p5_TCR_p/(a_k_M1p5_TCR_off+a_k_M1p5_TCR_p))^n_m1p5_tcr*(2*x_A_s_other_M1p5/n_t5_clones*a_TCR_p5_total/(x_A_s_other_M1p5/n_t5_clones+a_TCR_p5_total+a_k_M1p5_TCR_off/k_m1p5_tcr_on+a_TCR_p5_total*sqrt(((x_A_s_other_M1p5/n_t5_clones+a_TCR_p5_total+a_k_M1p5_TCR_off/k_m1p5_tcr_on)/a_TCR_p5_total)^2-4*x_A_s_other_M1p5/n_t5_clones/a_TCR_p5_total)))   # Data S1 Rules row 116
    H_P5_other <- pTCR_p5_MHC_other_total/(pTCR_p5_MHC_other_total+a_p5_50)   # Data S1 Rules row 117
    pTCR_p6_MHC_total <- a_k_M1p6_TCR_off/(a_k_M1p6_TCR_off+a_phi_M1p6_TCR)*(a_k_M1p6_TCR_p/(a_k_M1p6_TCR_off+a_k_M1p6_TCR_p))^n_m1p6_tcr*(2*x_A_s_M1p6/n_t6_clones*a_TCR_p6_total/(x_A_s_M1p6/n_t6_clones+a_TCR_p6_total+a_k_M1p6_TCR_off/k_m1p6_tcr_on+a_TCR_p6_total*sqrt(((x_A_s_M1p6/n_t6_clones+a_TCR_p6_total+a_k_M1p6_TCR_off/k_m1p6_tcr_on)/a_TCR_p6_total)^2-4*x_A_s_M1p6/n_t6_clones/a_TCR_p6_total)))   # Data S1 Rules row 118
    H_P6 <- pTCR_p6_MHC_total/(pTCR_p6_MHC_total+a_p6_50)   # Data S1 Rules row 119
    pTCR_p6_MHC_Ln1_total <- a_k_M1p6_TCR_off/(a_k_M1p6_TCR_off+a_phi_M1p6_TCR)*(a_k_M1p6_TCR_p/(a_k_M1p6_TCR_off+a_k_M1p6_TCR_p))^n_m1p6_tcr*(2*x_A_s_Ln1_M1p6/n_t6_clones*a_TCR_p6_total/(x_A_s_Ln1_M1p6/n_t6_clones+a_TCR_p6_total+a_k_M1p6_TCR_off/k_m1p6_tcr_on+a_TCR_p6_total*sqrt(((x_A_s_Ln1_M1p6/n_t6_clones+a_TCR_p6_total+a_k_M1p6_TCR_off/k_m1p6_tcr_on)/a_TCR_p6_total)^2-4*x_A_s_Ln1_M1p6/n_t6_clones/a_TCR_p6_total)))   # Data S1 Rules row 120
    H_P6_Ln1 <- pTCR_p6_MHC_Ln1_total/(pTCR_p6_MHC_Ln1_total+a_p6_50)   # Data S1 Rules row 121
    pTCR_p6_MHC_Ln2_total <- a_k_M1p6_TCR_off/(a_k_M1p6_TCR_off+a_phi_M1p6_TCR)*(a_k_M1p6_TCR_p/(a_k_M1p6_TCR_off+a_k_M1p6_TCR_p))^n_m1p6_tcr*(2*x_A_s_Ln2_M1p6/n_t6_clones*a_TCR_p6_total/(x_A_s_Ln2_M1p6/n_t6_clones+a_TCR_p6_total+a_k_M1p6_TCR_off/k_m1p6_tcr_on+a_TCR_p6_total*sqrt(((x_A_s_Ln2_M1p6/n_t6_clones+a_TCR_p6_total+a_k_M1p6_TCR_off/k_m1p6_tcr_on)/a_TCR_p6_total)^2-4*x_A_s_Ln2_M1p6/n_t6_clones/a_TCR_p6_total)))   # Data S1 Rules row 122
    H_P6_Ln2 <- pTCR_p6_MHC_Ln2_total/(pTCR_p6_MHC_Ln2_total+a_p6_50)   # Data S1 Rules row 123
    pTCR_p6_MHC_other_total <- a_k_M1p6_TCR_off/(a_k_M1p6_TCR_off+a_phi_M1p6_TCR)*(a_k_M1p6_TCR_p/(a_k_M1p6_TCR_off+a_k_M1p6_TCR_p))^n_m1p6_tcr*(2*x_A_s_other_M1p6/n_t6_clones*a_TCR_p6_total/(x_A_s_other_M1p6/n_t6_clones+a_TCR_p6_total+a_k_M1p6_TCR_off/k_m1p6_tcr_on+a_TCR_p6_total*sqrt(((x_A_s_other_M1p6/n_t6_clones+a_TCR_p6_total+a_k_M1p6_TCR_off/k_m1p6_tcr_on)/a_TCR_p6_total)^2-4*x_A_s_other_M1p6/n_t6_clones/a_TCR_p6_total)))   # Data S1 Rules row 124
    H_P6_other <- pTCR_p6_MHC_other_total/(pTCR_p6_MHC_other_total+a_p6_50)   # Data S1 Rules row 125
    pTCR_p7_MHC_total <- a_k_M1p7_TCR_off/(a_k_M1p7_TCR_off+a_phi_M1p7_TCR)*(a_k_M1p7_TCR_p/(a_k_M1p7_TCR_off+a_k_M1p7_TCR_p))^n_m1p7_tcr*(2*x_A_s_M1p7/n_t7_clones*a_TCR_p7_total/(x_A_s_M1p7/n_t7_clones+a_TCR_p7_total+a_k_M1p7_TCR_off/k_m1p7_tcr_on+a_TCR_p7_total*sqrt(((x_A_s_M1p7/n_t7_clones+a_TCR_p7_total+a_k_M1p7_TCR_off/k_m1p7_tcr_on)/a_TCR_p7_total)^2-4*x_A_s_M1p7/n_t7_clones/a_TCR_p7_total)))   # Data S1 Rules row 126
    H_P7 <- pTCR_p7_MHC_total/(pTCR_p7_MHC_total+a_p7_50)   # Data S1 Rules row 127
    pTCR_p7_MHC_Ln1_total <- a_k_M1p7_TCR_off/(a_k_M1p7_TCR_off+a_phi_M1p7_TCR)*(a_k_M1p7_TCR_p/(a_k_M1p7_TCR_off+a_k_M1p7_TCR_p))^n_m1p7_tcr*(2*x_A_s_Ln1_M1p7/n_t7_clones*a_TCR_p7_total/(x_A_s_Ln1_M1p7/n_t7_clones+a_TCR_p7_total+a_k_M1p7_TCR_off/k_m1p7_tcr_on+a_TCR_p7_total*sqrt(((x_A_s_Ln1_M1p7/n_t7_clones+a_TCR_p7_total+a_k_M1p7_TCR_off/k_m1p7_tcr_on)/a_TCR_p7_total)^2-4*x_A_s_Ln1_M1p7/n_t7_clones/a_TCR_p7_total)))   # Data S1 Rules row 128
    H_P7_Ln1 <- pTCR_p7_MHC_Ln1_total/(pTCR_p7_MHC_Ln1_total+a_p7_50)   # Data S1 Rules row 129
    pTCR_p7_MHC_Ln2_total <- a_k_M1p7_TCR_off/(a_k_M1p7_TCR_off+a_phi_M1p7_TCR)*(a_k_M1p7_TCR_p/(a_k_M1p7_TCR_off+a_k_M1p7_TCR_p))^n_m1p7_tcr*(2*x_A_s_Ln2_M1p7/n_t7_clones*a_TCR_p7_total/(x_A_s_Ln2_M1p7/n_t7_clones+a_TCR_p7_total+a_k_M1p7_TCR_off/k_m1p7_tcr_on+a_TCR_p7_total*sqrt(((x_A_s_Ln2_M1p7/n_t7_clones+a_TCR_p7_total+a_k_M1p7_TCR_off/k_m1p7_tcr_on)/a_TCR_p7_total)^2-4*x_A_s_Ln2_M1p7/n_t7_clones/a_TCR_p7_total)))   # Data S1 Rules row 130
    H_P7_Ln2 <- pTCR_p7_MHC_Ln2_total/(pTCR_p7_MHC_Ln2_total+a_p7_50)   # Data S1 Rules row 131
    pTCR_p7_MHC_other_total <- a_k_M1p7_TCR_off/(a_k_M1p7_TCR_off+a_phi_M1p7_TCR)*(a_k_M1p7_TCR_p/(a_k_M1p7_TCR_off+a_k_M1p7_TCR_p))^n_m1p7_tcr*(2*x_A_s_other_M1p7/n_t7_clones*a_TCR_p7_total/(x_A_s_other_M1p7/n_t7_clones+a_TCR_p7_total+a_k_M1p7_TCR_off/k_m1p7_tcr_on+a_TCR_p7_total*sqrt(((x_A_s_other_M1p7/n_t7_clones+a_TCR_p7_total+a_k_M1p7_TCR_off/k_m1p7_tcr_on)/a_TCR_p7_total)^2-4*x_A_s_other_M1p7/n_t7_clones/a_TCR_p7_total)))   # Data S1 Rules row 132
    H_P7_other <- pTCR_p7_MHC_other_total/(pTCR_p7_MHC_other_total+a_p7_50)   # Data S1 Rules row 133
    pTCR_p8_MHC_total <- a_k_M1p8_TCR_off/(a_k_M1p8_TCR_off+a_phi_M1p8_TCR)*(a_k_M1p8_TCR_p/(a_k_M1p8_TCR_off+a_k_M1p8_TCR_p))^n_m1p8_tcr*(2*x_A_s_M1p8/n_t8_clones*a_TCR_p8_total/(x_A_s_M1p8/n_t8_clones+a_TCR_p8_total+a_k_M1p8_TCR_off/k_m1p8_tcr_on+a_TCR_p8_total*sqrt(((x_A_s_M1p8/n_t8_clones+a_TCR_p8_total+a_k_M1p8_TCR_off/k_m1p8_tcr_on)/a_TCR_p8_total)^2-4*x_A_s_M1p8/n_t8_clones/a_TCR_p8_total)))   # Data S1 Rules row 134
    H_P8 <- pTCR_p8_MHC_total/(pTCR_p8_MHC_total+a_p8_50)   # Data S1 Rules row 135
    pTCR_p8_MHC_Ln1_total <- a_k_M1p8_TCR_off/(a_k_M1p8_TCR_off+a_phi_M1p8_TCR)*(a_k_M1p8_TCR_p/(a_k_M1p8_TCR_off+a_k_M1p8_TCR_p))^n_m1p8_tcr*(2*x_A_s_Ln1_M1p8/n_t8_clones*a_TCR_p8_total/(x_A_s_Ln1_M1p8/n_t8_clones+a_TCR_p8_total+a_k_M1p8_TCR_off/k_m1p8_tcr_on+a_TCR_p8_total*sqrt(((x_A_s_Ln1_M1p8/n_t8_clones+a_TCR_p8_total+a_k_M1p8_TCR_off/k_m1p8_tcr_on)/a_TCR_p8_total)^2-4*x_A_s_Ln1_M1p8/n_t8_clones/a_TCR_p8_total)))   # Data S1 Rules row 136
    H_P8_Ln1 <- pTCR_p8_MHC_Ln1_total/(pTCR_p8_MHC_Ln1_total+a_p8_50)   # Data S1 Rules row 137
    pTCR_p8_MHC_Ln2_total <- a_k_M1p8_TCR_off/(a_k_M1p8_TCR_off+a_phi_M1p8_TCR)*(a_k_M1p8_TCR_p/(a_k_M1p8_TCR_off+a_k_M1p8_TCR_p))^n_m1p8_tcr*(2*x_A_s_Ln2_M1p8/n_t8_clones*a_TCR_p8_total/(x_A_s_Ln2_M1p8/n_t8_clones+a_TCR_p8_total+a_k_M1p8_TCR_off/k_m1p8_tcr_on+a_TCR_p8_total*sqrt(((x_A_s_Ln2_M1p8/n_t8_clones+a_TCR_p8_total+a_k_M1p8_TCR_off/k_m1p8_tcr_on)/a_TCR_p8_total)^2-4*x_A_s_Ln2_M1p8/n_t8_clones/a_TCR_p8_total)))   # Data S1 Rules row 138
    H_P8_Ln2 <- pTCR_p8_MHC_Ln2_total/(pTCR_p8_MHC_Ln2_total+a_p8_50)   # Data S1 Rules row 139
    pTCR_p8_MHC_other_total <- a_k_M1p8_TCR_off/(a_k_M1p8_TCR_off+a_phi_M1p8_TCR)*(a_k_M1p8_TCR_p/(a_k_M1p8_TCR_off+a_k_M1p8_TCR_p))^n_m1p8_tcr*(2*x_A_s_other_M1p8/n_t8_clones*a_TCR_p8_total/(x_A_s_other_M1p8/n_t8_clones+a_TCR_p8_total+a_k_M1p8_TCR_off/k_m1p8_tcr_on+a_TCR_p8_total*sqrt(((x_A_s_other_M1p8/n_t8_clones+a_TCR_p8_total+a_k_M1p8_TCR_off/k_m1p8_tcr_on)/a_TCR_p8_total)^2-4*x_A_s_other_M1p8/n_t8_clones/a_TCR_p8_total)))   # Data S1 Rules row 140
    H_P8_other <- pTCR_p8_MHC_other_total/(pTCR_p8_MHC_other_total+a_p8_50)   # Data S1 Rules row 141
    x_syn_T_C1_PDL1_total <- x_syn_T_C1_PDL1+x_syn_T_C1_PD1_PDL1+x_syn_T_C1_PDL1_aPDL1+2*x_syn_T_C1_PDL1_aPDL1_PDL1+x_syn_T_C1_PDL1_CD80+x_syn_T_C1_PDL1_CD80_CD28+x_syn_T_C1_PDL1_CD80_CTLA4   # Data S1 Rules row 148
    x_syn_T_C1_PDL2_total <- x_syn_T_C1_PD1_PDL2+x_syn_T_C1_PDL2   # Data S1 Rules row 149
    H_PD1_C1 <- ((x_syn_T_C1_PD1_PDL1+x_syn_T_C1_PD1_PDL2)/pd1_50)^n_pd1/(((x_syn_T_C1_PD1_PDL1+x_syn_T_C1_PD1_PDL2)/pd1_50)^n_pd1+1)   # Data S1 Rules row 152
    H_CD28_C1 <- ((x_syn_T_C1_CD28_CD80+x_syn_T_C1_CD28_CD86+2*x_syn_T_C1_CD28_CD80_CD28+x_syn_T_C1_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x/(((x_syn_T_C1_CD28_CD80+x_syn_T_C1_CD28_CD86+2*x_syn_T_C1_CD28_CD80_CD28+x_syn_T_C1_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x+1)   # Data S1 Rules row 153
    x_syn_T_C1_Ln1_PDL1_total <- x_syn_T_C1_Ln1_PDL1+x_syn_T_C1_Ln1_PD1_PDL1+x_syn_T_C1_Ln1_PDL1_aPDL1+2*x_syn_T_C1_Ln1_PDL1_aPDL1_PDL1+x_syn_T_C1_Ln1_PDL1_CD80+x_syn_T_C1_Ln1_PDL1_CD80_CD28+x_syn_T_C1_Ln1_PDL1_CD80_CTLA4   # Data S1 Rules row 160
    x_syn_T_C1_Ln1_PDL2_total <- x_syn_T_C1_Ln1_PD1_PDL2+x_syn_T_C1_Ln1_PDL2   # Data S1 Rules row 161
    H_PD1_C1_Ln1 <- ((x_syn_T_C1_Ln1_PD1_PDL1+x_syn_T_C1_Ln1_PD1_PDL2)/pd1_50)^n_pd1/(((x_syn_T_C1_Ln1_PD1_PDL1+x_syn_T_C1_Ln1_PD1_PDL2)/pd1_50)^n_pd1+1)   # Data S1 Rules row 164
    H_CD28_C1_Ln1 <- ((x_syn_T_C1_Ln1_CD28_CD80+x_syn_T_C1_Ln1_CD28_CD86+2*x_syn_T_C1_Ln1_CD28_CD80_CD28+x_syn_T_C1_Ln1_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x/(((x_syn_T_C1_Ln1_CD28_CD80+x_syn_T_C1_Ln1_CD28_CD86+2*x_syn_T_C1_Ln1_CD28_CD80_CD28+x_syn_T_C1_Ln1_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x+1)   # Data S1 Rules row 165
    x_syn_T_C1_Ln2_PDL1_total <- x_syn_T_C1_Ln2_PDL1+x_syn_T_C1_Ln2_PD1_PDL1+x_syn_T_C1_Ln2_PDL1_aPDL1+2*x_syn_T_C1_Ln2_PDL1_aPDL1_PDL1+x_syn_T_C1_Ln2_PDL1_CD80+x_syn_T_C1_Ln2_PDL1_CD80_CD28+x_syn_T_C1_Ln2_PDL1_CD80_CTLA4   # Data S1 Rules row 172
    x_syn_T_C1_Ln2_PDL2_total <- x_syn_T_C1_Ln2_PD1_PDL2+x_syn_T_C1_Ln2_PDL2   # Data S1 Rules row 173
    H_PD1_C1_Ln2 <- ((x_syn_T_C1_Ln2_PD1_PDL1+x_syn_T_C1_Ln2_PD1_PDL2)/pd1_50)^n_pd1/(((x_syn_T_C1_Ln2_PD1_PDL1+x_syn_T_C1_Ln2_PD1_PDL2)/pd1_50)^n_pd1+1)   # Data S1 Rules row 176
    H_CD28_C1_Ln2 <- ((x_syn_T_C1_Ln2_CD28_CD80+x_syn_T_C1_Ln2_CD28_CD86+2*x_syn_T_C1_Ln2_CD28_CD80_CD28+x_syn_T_C1_Ln2_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x/(((x_syn_T_C1_Ln2_CD28_CD80+x_syn_T_C1_Ln2_CD28_CD86+2*x_syn_T_C1_Ln2_CD28_CD80_CD28+x_syn_T_C1_Ln2_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x+1)   # Data S1 Rules row 177
    x_syn_T_C1_other_PDL1_total <- x_syn_T_C1_other_PDL1+x_syn_T_C1_other_PD1_PDL1+x_syn_T_C1_other_PDL1_aPDL1+2*x_syn_T_C1_other_PDL1_aPDL1_PDL1+x_syn_T_C1_other_PDL1_CD80+x_syn_T_C1_other_PDL1_CD80_CD28+x_syn_T_C1_other_PDL1_CD80_CTLA4   # Data S1 Rules row 184
    x_syn_T_C1_other_PDL2_total <- x_syn_T_C1_other_PD1_PDL2+x_syn_T_C1_other_PDL2   # Data S1 Rules row 185
    H_PD1_C1_other <- ((x_syn_T_C1_other_PD1_PDL1+x_syn_T_C1_other_PD1_PDL2)/pd1_50)^n_pd1/(((x_syn_T_C1_other_PD1_PDL1+x_syn_T_C1_other_PD1_PDL2)/pd1_50)^n_pd1+1)   # Data S1 Rules row 188
    H_CD28_C1_other <- ((x_syn_T_C1_other_CD28_CD80+x_syn_T_C1_other_CD28_CD86+2*x_syn_T_C1_other_CD28_CD80_CD28+x_syn_T_C1_other_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x/(((x_syn_T_C1_other_CD28_CD80+x_syn_T_C1_other_CD28_CD86+2*x_syn_T_C1_other_CD28_CD80_CD28+x_syn_T_C1_other_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x+1)   # Data S1 Rules row 189
    x_syn_T_APC_PDL1_total <- x_syn_T_APC_PDL1+x_syn_T_APC_PD1_PDL1+x_syn_T_APC_PDL1_aPDL1+2*x_syn_T_APC_PDL1_aPDL1_PDL1+x_syn_T_APC_PDL1_CD80+x_syn_T_APC_PDL1_CD80_CD28+x_syn_T_APC_PDL1_CD80_CTLA4   # Data S1 Rules row 196
    x_syn_T_APC_PDL2_total <- x_syn_T_APC_PD1_PDL2+x_syn_T_APC_PDL2   # Data S1 Rules row 197
    H_PD1_APC <- ((x_syn_T_APC_PD1_PDL1+x_syn_T_APC_PD1_PDL2)/pd1_50)^n_pd1/(((x_syn_T_APC_PD1_PDL1+x_syn_T_APC_PD1_PDL2)/pd1_50)^n_pd1+1)   # Data S1 Rules row 200
    H_CD28_APC <- ((x_syn_T_APC_CD28_CD80+x_syn_T_APC_CD28_CD86+2*x_syn_T_APC_CD28_CD80_CD28+x_syn_T_APC_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x/(((x_syn_T_APC_CD28_CD80+x_syn_T_APC_CD28_CD86+2*x_syn_T_APC_CD28_CD80_CD28+x_syn_T_APC_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x+1)   # Data S1 Rules row 201
    x_syn_T_APC_Ln1_PDL1_total <- x_syn_T_APC_Ln1_PDL1+x_syn_T_APC_Ln1_PD1_PDL1+x_syn_T_APC_Ln1_PDL1_aPDL1+2*x_syn_T_APC_Ln1_PDL1_aPDL1_PDL1+x_syn_T_APC_Ln1_PDL1_CD80+x_syn_T_APC_Ln1_PDL1_CD80_CD28+x_syn_T_APC_Ln1_PDL1_CD80_CTLA4   # Data S1 Rules row 208
    x_syn_T_APC_Ln1_PDL2_total <- x_syn_T_APC_Ln1_PD1_PDL2+x_syn_T_APC_Ln1_PDL2   # Data S1 Rules row 209
    H_PD1_APC_Ln1 <- ((x_syn_T_APC_Ln1_PD1_PDL1+x_syn_T_APC_Ln1_PD1_PDL2)/pd1_50)^n_pd1/(((x_syn_T_APC_Ln1_PD1_PDL1+x_syn_T_APC_Ln1_PD1_PDL2)/pd1_50)^n_pd1+1)   # Data S1 Rules row 212
    H_CD28_APC_Ln1 <- ((x_syn_T_APC_Ln1_CD28_CD80+x_syn_T_APC_Ln1_CD28_CD86+2*x_syn_T_APC_Ln1_CD28_CD80_CD28+x_syn_T_APC_Ln1_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x/(((x_syn_T_APC_Ln1_CD28_CD80+x_syn_T_APC_Ln1_CD28_CD86+2*x_syn_T_APC_Ln1_CD28_CD80_CD28+x_syn_T_APC_Ln1_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x+1)   # Data S1 Rules row 213
    x_syn_T_APC_Ln2_PDL1_total <- x_syn_T_APC_Ln2_PDL1+x_syn_T_APC_Ln2_PD1_PDL1+x_syn_T_APC_Ln2_PDL1_aPDL1+2*x_syn_T_APC_Ln2_PDL1_aPDL1_PDL1+x_syn_T_APC_Ln2_PDL1_CD80+x_syn_T_APC_Ln2_PDL1_CD80_CD28+x_syn_T_APC_Ln2_PDL1_CD80_CTLA4   # Data S1 Rules row 220
    x_syn_T_APC_Ln2_PDL2_total <- x_syn_T_APC_Ln2_PD1_PDL2+x_syn_T_APC_Ln2_PDL2   # Data S1 Rules row 221
    H_PD1_APC_Ln2 <- ((x_syn_T_APC_Ln2_PD1_PDL1+x_syn_T_APC_Ln2_PD1_PDL2)/pd1_50)^n_pd1/(((x_syn_T_APC_Ln2_PD1_PDL1+x_syn_T_APC_Ln2_PD1_PDL2)/pd1_50)^n_pd1+1)   # Data S1 Rules row 224
    H_CD28_APC_Ln2 <- ((x_syn_T_APC_Ln2_CD28_CD80+x_syn_T_APC_Ln2_CD28_CD86+2*x_syn_T_APC_Ln2_CD28_CD80_CD28+x_syn_T_APC_Ln2_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x/(((x_syn_T_APC_Ln2_CD28_CD80+x_syn_T_APC_Ln2_CD28_CD86+2*x_syn_T_APC_Ln2_CD28_CD80_CD28+x_syn_T_APC_Ln2_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x+1)   # Data S1 Rules row 225
    N_aTh <- a_N0+n_costim*H_CD28_APC+n_il2_cd4*x_V_LN_IL2/(a_IL2_50+x_V_LN_IL2)   # Data S1 Rules row 234
    N_aTh_Ln1 <- a_N0_Ln1+n_costim_ln1*H_CD28_APC_Ln1+n_il2_cd4_ln1*x_V_LN_Ln1_IL2/(a_IL2_50+x_V_LN_Ln1_IL2)   # Data S1 Rules row 235
    N_aTh_Ln2 <- a_N0_Ln2+n_costim_ln2*H_CD28_APC_Ln2+n_il2_cd4_ln2*x_V_LN_Ln2_IL2/(a_IL2_50+x_V_LN_Ln2_IL2)   # Data S1 Rules row 236
    x_syn_M_C_PDL1_total <- x_syn_M_C_PDL1+x_syn_M_C_PD1_PDL1+x_syn_M_C_PDL1_aPDL1+2*x_syn_M_C_PDL1_aPDL1_PDL1+x_syn_M_C_PDL1_CD80   # Data S1 Rules row 258
    x_syn_M_C_PDL2_total <- x_syn_M_C_PD1_PDL2+x_syn_M_C_PDL2   # Data S1 Rules row 259
    H_SIRPa <- (x_syn_M_C_CD47_SIRPa/sirpa_50)^n_sirpa/((x_syn_M_C_CD47_SIRPa/sirpa_50)^n_sirpa+1)   # Data S1 Rules row 261
    H_PD1_M <- ((x_syn_M_C_PD1_PDL1+x_syn_M_C_PD1_PDL2)/pd1_50)^n_pd1/(((x_syn_M_C_PD1_PDL1+x_syn_M_C_PD1_PDL2)/pd1_50)^n_pd1+1)   # Data S1 Rules row 262
    H_Mac_C <- 1-(1-H_SIRPa)*(1-H_PD1_M)   # Data S1 Rules row 263
    x_syn_M_C_Ln1_PDL1_total <- x_syn_M_C_Ln1_PDL1+x_syn_M_C_Ln1_PD1_PDL1+x_syn_M_C_Ln1_PDL1_aPDL1+2*x_syn_M_C_Ln1_PDL1_aPDL1_PDL1+x_syn_M_C_Ln1_PDL1_CD80   # Data S1 Rules row 269
    x_syn_M_C_Ln1_PDL2_total <- x_syn_M_C_Ln1_PD1_PDL2+x_syn_M_C_Ln1_PDL2   # Data S1 Rules row 270
    H_SIRPa_Ln1 <- (x_syn_M_C_Ln1_CD47_SIRPa/sirpa_50)^n_sirpa/((x_syn_M_C_Ln1_CD47_SIRPa/sirpa_50)^n_sirpa+1)   # Data S1 Rules row 272
    H_PD1_M_Ln1 <- ((x_syn_M_C_Ln1_PD1_PDL1+x_syn_M_C_Ln1_PD1_PDL2)/pd1_50)^n_pd1/(((x_syn_M_C_Ln1_PD1_PDL1+x_syn_M_C_Ln1_PD1_PDL2)/pd1_50)^n_pd1+1)   # Data S1 Rules row 273
    H_Mac_C_Ln1 <- 1-(1-H_SIRPa_Ln1)*(1-H_PD1_M_Ln1)   # Data S1 Rules row 274
    x_syn_M_C_Ln2_PDL1_total <- x_syn_M_C_Ln2_PDL1+x_syn_M_C_Ln2_PD1_PDL1+x_syn_M_C_Ln2_PDL1_aPDL1+2*x_syn_M_C_Ln2_PDL1_aPDL1_PDL1+x_syn_M_C_Ln2_PDL1_CD80   # Data S1 Rules row 280
    x_syn_M_C_Ln2_PDL2_total <- x_syn_M_C_Ln2_PD1_PDL2+x_syn_M_C_Ln2_PDL2   # Data S1 Rules row 281
    H_SIRPa_Ln2 <- (x_syn_M_C_Ln2_CD47_SIRPa/sirpa_50)^n_sirpa/((x_syn_M_C_Ln2_CD47_SIRPa/sirpa_50)^n_sirpa+1)   # Data S1 Rules row 283
    H_PD1_M_Ln2 <- ((x_syn_M_C_Ln2_PD1_PDL1+x_syn_M_C_Ln2_PD1_PDL2)/pd1_50)^n_pd1/(((x_syn_M_C_Ln2_PD1_PDL1+x_syn_M_C_Ln2_PD1_PDL2)/pd1_50)^n_pd1+1)   # Data S1 Rules row 284
    H_Mac_C_Ln2 <- 1-(1-H_SIRPa_Ln2)*(1-H_PD1_M_Ln2)   # Data S1 Rules row 285
    x_syn_M_C_other_PDL1_total <- x_syn_M_C_other_PDL1+x_syn_M_C_other_PD1_PDL1+x_syn_M_C_other_PDL1_aPDL1+2*x_syn_M_C_other_PDL1_aPDL1_PDL1+x_syn_M_C_other_PDL1_CD80   # Data S1 Rules row 291
    x_syn_M_C_other_PDL2_total <- x_syn_M_C_other_PD1_PDL2+x_syn_M_C_other_PDL2   # Data S1 Rules row 292
    H_SIRPa_other <- (x_syn_M_C_other_CD47_SIRPa/sirpa_50)^n_sirpa/((x_syn_M_C_other_CD47_SIRPa/sirpa_50)^n_sirpa+1)   # Data S1 Rules row 294
    H_PD1_M_other <- ((x_syn_M_C_other_PD1_PDL1+x_syn_M_C_other_PD1_PDL2)/pd1_50)^n_pd1/(((x_syn_M_C_other_PD1_PDL1+x_syn_M_C_other_PD1_PDL2)/pd1_50)^n_pd1+1)   # Data S1 Rules row 295
    H_Mac_C_other <- 1-(1-H_SIRPa_other)*(1-H_PD1_M_other)   # Data S1 Rules row 296
    M_total <- x_V_T_Mac_M1+x_V_T_Mac_M2   # Data S1 Rules row 297
    M_Ln1_total <- x_V_T_Ln1_Mac_M1+x_V_T_Ln1_Mac_M2   # Data S1 Rules row 301
    M_Ln2_total <- x_V_T_Ln2_Mac_M1+x_V_T_Ln2_Mac_M2   # Data S1 Rules row 305
    M_other_total <- x_V_T_other_Mac_M1+x_V_T_other_Mac_M2   # Data S1 Rules row 309
    vol_V_T <- a_V_Tmin+((x_V_T_C_x+C_total)*vol_cell+(x_V_T_T1_exh+x_V_T_Th_exh+T_total)*vol_tcell)/void_frac_tumor+M_total*vol_mcell/void_frac_tumor   # Data S1 Rules row 1
    vol_V_T_Ln1 <- a_V_Tmin+((x_V_T_Ln1_C_x+C_Ln1_total)*vol_cell+(x_V_T_Ln1_T1_exh+x_V_T_Ln1_Th_exh+T_Ln1_total)*vol_tcell)/void_frac_tumor+M_Ln1_total*vol_mcell/void_frac_tumor   # Data S1 Rules row 11
    vol_V_T_Ln2 <- a_V_Tmin+((x_V_T_Ln2_C_x+C_Ln2_total)*vol_cell+(x_V_T_Ln2_T1_exh+x_V_T_Ln2_Th_exh+T_Ln2_total)*vol_tcell)/void_frac_tumor+M_Ln2_total*vol_mcell/void_frac_tumor   # Data S1 Rules row 21
    vol_V_T_other <- a_V_Tmin+((x_V_T_other_C_x+C_other_total)*vol_cell+(x_V_T_other_T1_exh+x_V_T_other_Th_exh+T_other_total)*vol_tcell)/void_frac_tumor+M_other_total*vol_mcell/void_frac_tumor   # Data S1 Rules row 31
    N_aT <- a_N0+n_costim*H_CD28_APC+n_il2_cd8*x_V_LN_IL2/(a_IL2_50+x_V_LN_IL2)   # Data S1 Rules row 52
    N_aT0 <- a_N0+n_costim*H_CD28_APC+n_il2_cd4*x_V_LN_IL2/(a_IL2_50+x_V_LN_IL2)   # Data S1 Rules row 53
    N_aT_Ln1 <- a_N0_Ln1+n_costim_ln1*H_CD28_APC_Ln1+n_il2_cd8_ln1*x_V_LN_Ln1_IL2/(a_IL2_50+x_V_LN_Ln1_IL2)   # Data S1 Rules row 54
    N_aT0_Ln1 <- a_N0_Ln1+n_costim_ln1*H_CD28_APC_Ln1+n_il2_cd4_ln1*x_V_LN_Ln1_IL2/(a_IL2_50+x_V_LN_Ln1_IL2)   # Data S1 Rules row 55
    N_aT_Ln2 <- a_N0_Ln2+n_costim_ln2*H_CD28_APC_Ln2+n_il2_cd8_ln2*x_V_LN_Ln2_IL2/(a_IL2_50+x_V_LN_Ln2_IL2)   # Data S1 Rules row 56
    N_aT0_Ln2 <- a_N0_Ln2+n_costim_ln2*H_CD28_APC_Ln2+n_il2_cd4_ln2*x_V_LN_Ln2_IL2/(a_IL2_50+x_V_LN_Ln2_IL2)   # Data S1 Rules row 57
    x_V_T_c_vas <- q_V_T_c_vas/vol_V_T
    x_V_T_c <- q_V_T_c/vol_V_T
    x_V_T_P0 <- q_V_T_P0/vol_V_T
    x_V_T_P1 <- q_V_T_P1/vol_V_T
    x_V_T_P2 <- q_V_T_P2/vol_V_T
    x_V_T_P3 <- q_V_T_P3/vol_V_T
    x_V_T_P4 <- q_V_T_P4/vol_V_T
    x_V_T_P5 <- q_V_T_P5/vol_V_T
    x_V_T_P6 <- q_V_T_P6/vol_V_T
    x_V_T_P7 <- q_V_T_P7/vol_V_T
    x_V_T_P8 <- q_V_T_P8/vol_V_T
    x_V_T_aPD1 <- q_V_T_aPD1/vol_V_T
    x_V_T_aPDL1 <- q_V_T_aPDL1/vol_V_T
    x_V_T_aCTLA4 <- q_V_T_aCTLA4/vol_V_T
    x_V_T_TGFb <- q_V_T_TGFb/vol_V_T
    x_V_T_IFNg <- q_V_T_IFNg/vol_V_T
    x_V_T_NO <- q_V_T_NO/vol_V_T
    x_V_T_ArgI <- q_V_T_ArgI/vol_V_T
    x_V_T_CCL2 <- q_V_T_CCL2/vol_V_T
    x_V_T_IL12 <- q_V_T_IL12/vol_V_T
    x_V_T_IL10 <- q_V_T_IL10/vol_V_T
    x_V_T_Ln1_c_vas <- q_V_T_Ln1_c_vas/vol_V_T_Ln1
    x_V_T_Ln1_c <- q_V_T_Ln1_c/vol_V_T_Ln1
    x_V_T_Ln1_P0 <- q_V_T_Ln1_P0/vol_V_T_Ln1
    x_V_T_Ln1_P1 <- q_V_T_Ln1_P1/vol_V_T_Ln1
    x_V_T_Ln1_P2 <- q_V_T_Ln1_P2/vol_V_T_Ln1
    x_V_T_Ln1_P3 <- q_V_T_Ln1_P3/vol_V_T_Ln1
    x_V_T_Ln1_P4 <- q_V_T_Ln1_P4/vol_V_T_Ln1
    x_V_T_Ln1_P5 <- q_V_T_Ln1_P5/vol_V_T_Ln1
    x_V_T_Ln1_P6 <- q_V_T_Ln1_P6/vol_V_T_Ln1
    x_V_T_Ln1_P7 <- q_V_T_Ln1_P7/vol_V_T_Ln1
    x_V_T_Ln1_P8 <- q_V_T_Ln1_P8/vol_V_T_Ln1
    x_V_T_Ln1_aPD1 <- q_V_T_Ln1_aPD1/vol_V_T_Ln1
    x_V_T_Ln1_aPDL1 <- q_V_T_Ln1_aPDL1/vol_V_T_Ln1
    x_V_T_Ln1_aCTLA4 <- q_V_T_Ln1_aCTLA4/vol_V_T_Ln1
    x_V_T_Ln1_TGFb <- q_V_T_Ln1_TGFb/vol_V_T_Ln1
    x_V_T_Ln1_IFNg <- q_V_T_Ln1_IFNg/vol_V_T_Ln1
    x_V_T_Ln1_NO <- q_V_T_Ln1_NO/vol_V_T_Ln1
    x_V_T_Ln1_ArgI <- q_V_T_Ln1_ArgI/vol_V_T_Ln1
    x_V_T_Ln1_CCL2 <- q_V_T_Ln1_CCL2/vol_V_T_Ln1
    x_V_T_Ln1_IL12 <- q_V_T_Ln1_IL12/vol_V_T_Ln1
    x_V_T_Ln1_IL10 <- q_V_T_Ln1_IL10/vol_V_T_Ln1
    x_V_T_Ln2_c_vas <- q_V_T_Ln2_c_vas/vol_V_T_Ln2
    x_V_T_Ln2_c <- q_V_T_Ln2_c/vol_V_T_Ln2
    x_V_T_Ln2_P0 <- q_V_T_Ln2_P0/vol_V_T_Ln2
    x_V_T_Ln2_P1 <- q_V_T_Ln2_P1/vol_V_T_Ln2
    x_V_T_Ln2_P2 <- q_V_T_Ln2_P2/vol_V_T_Ln2
    x_V_T_Ln2_P3 <- q_V_T_Ln2_P3/vol_V_T_Ln2
    x_V_T_Ln2_P4 <- q_V_T_Ln2_P4/vol_V_T_Ln2
    x_V_T_Ln2_P5 <- q_V_T_Ln2_P5/vol_V_T_Ln2
    x_V_T_Ln2_P6 <- q_V_T_Ln2_P6/vol_V_T_Ln2
    x_V_T_Ln2_P7 <- q_V_T_Ln2_P7/vol_V_T_Ln2
    x_V_T_Ln2_P8 <- q_V_T_Ln2_P8/vol_V_T_Ln2
    x_V_T_Ln2_aPD1 <- q_V_T_Ln2_aPD1/vol_V_T_Ln2
    x_V_T_Ln2_aPDL1 <- q_V_T_Ln2_aPDL1/vol_V_T_Ln2
    x_V_T_Ln2_aCTLA4 <- q_V_T_Ln2_aCTLA4/vol_V_T_Ln2
    x_V_T_Ln2_TGFb <- q_V_T_Ln2_TGFb/vol_V_T_Ln2
    x_V_T_Ln2_IFNg <- q_V_T_Ln2_IFNg/vol_V_T_Ln2
    x_V_T_Ln2_NO <- q_V_T_Ln2_NO/vol_V_T_Ln2
    x_V_T_Ln2_ArgI <- q_V_T_Ln2_ArgI/vol_V_T_Ln2
    x_V_T_Ln2_CCL2 <- q_V_T_Ln2_CCL2/vol_V_T_Ln2
    x_V_T_Ln2_IL12 <- q_V_T_Ln2_IL12/vol_V_T_Ln2
    x_V_T_Ln2_IL10 <- q_V_T_Ln2_IL10/vol_V_T_Ln2
    x_V_T_other_c_vas <- q_V_T_other_c_vas/vol_V_T_other
    x_V_T_other_c <- q_V_T_other_c/vol_V_T_other
    x_V_T_other_P0 <- q_V_T_other_P0/vol_V_T_other
    x_V_T_other_P1 <- q_V_T_other_P1/vol_V_T_other
    x_V_T_other_P2 <- q_V_T_other_P2/vol_V_T_other
    x_V_T_other_P3 <- q_V_T_other_P3/vol_V_T_other
    x_V_T_other_P4 <- q_V_T_other_P4/vol_V_T_other
    x_V_T_other_P5 <- q_V_T_other_P5/vol_V_T_other
    x_V_T_other_P6 <- q_V_T_other_P6/vol_V_T_other
    x_V_T_other_P7 <- q_V_T_other_P7/vol_V_T_other
    x_V_T_other_P8 <- q_V_T_other_P8/vol_V_T_other
    x_V_T_other_aPD1 <- q_V_T_other_aPD1/vol_V_T_other
    x_V_T_other_aPDL1 <- q_V_T_other_aPDL1/vol_V_T_other
    x_V_T_other_aCTLA4 <- q_V_T_other_aCTLA4/vol_V_T_other
    x_V_T_other_TGFb <- q_V_T_other_TGFb/vol_V_T_other
    x_V_T_other_IFNg <- q_V_T_other_IFNg/vol_V_T_other
    x_V_T_other_NO <- q_V_T_other_NO/vol_V_T_other
    x_V_T_other_ArgI <- q_V_T_other_ArgI/vol_V_T_other
    x_V_T_other_CCL2 <- q_V_T_other_CCL2/vol_V_T_other
    x_V_T_other_IL12 <- q_V_T_other_IL12/vol_V_T_other
    x_V_T_other_IL10 <- q_V_T_other_IL10/vol_V_T_other
    H_TGFb <- x_V_T_TGFb/(x_V_T_TGFb+a_TGFb_50)   # Data S1 Rules row 226
    H_TGFb_Teff <- x_V_T_TGFb/(x_V_T_TGFb+a_TGFb_50_Teff)   # Data S1 Rules row 227
    H_TGFb_Ln1 <- x_V_T_Ln1_TGFb/(x_V_T_Ln1_TGFb+a_TGFb_50)   # Data S1 Rules row 228
    H_TGFb_Teff_Ln1 <- x_V_T_Ln1_TGFb/(x_V_T_Ln1_TGFb+a_TGFb_50_Teff)   # Data S1 Rules row 229
    H_TGFb_Ln2 <- x_V_T_Ln2_TGFb/(x_V_T_Ln2_TGFb+a_TGFb_50)   # Data S1 Rules row 230
    H_TGFb_Teff_Ln2 <- x_V_T_Ln2_TGFb/(x_V_T_Ln2_TGFb+a_TGFb_50_Teff)   # Data S1 Rules row 231
    H_TGFb_other <- x_V_T_other_TGFb/(x_V_T_other_TGFb+a_TGFb_50)   # Data S1 Rules row 232
    H_TGFb_Teff_other <- x_V_T_other_TGFb/(x_V_T_other_TGFb+a_TGFb_50_Teff)   # Data S1 Rules row 233
    H_NO <- x_V_T_NO/(a_NO_50_Teff+x_V_T_NO)   # Data S1 Rules row 237
    H_ArgI_Teff <- x_V_T_ArgI/(a_ArgI_50_Teff+x_V_T_ArgI)   # Data S1 Rules row 238
    H_ArgI_Treg <- x_V_T_ArgI/(a_ArgI_50_Treg+x_V_T_ArgI)   # Data S1 Rules row 239
    H_MDSC <- 1-(1-H_NO)*(1-H_ArgI_Teff)   # Data S1 Rules row 240
    H_NO_Ln1 <- x_V_T_Ln1_NO/(a_NO_50_Teff+x_V_T_Ln1_NO)   # Data S1 Rules row 241
    H_ArgI_Teff_Ln1 <- x_V_T_Ln1_ArgI/(a_ArgI_50_Teff+x_V_T_Ln1_ArgI)   # Data S1 Rules row 242
    H_ArgI_Treg_Ln1 <- x_V_T_Ln1_ArgI/(a_ArgI_50_Treg+x_V_T_Ln1_ArgI)   # Data S1 Rules row 243
    H_MDSC_Ln1 <- 1-(1-H_NO_Ln1)*(1-H_ArgI_Teff_Ln1)   # Data S1 Rules row 244
    H_NO_Ln2 <- x_V_T_Ln2_NO/(a_NO_50_Teff+x_V_T_Ln2_NO)   # Data S1 Rules row 245
    H_ArgI_Teff_Ln2 <- x_V_T_Ln2_ArgI/(a_ArgI_50_Teff+x_V_T_Ln2_ArgI)   # Data S1 Rules row 246
    H_ArgI_Treg_Ln2 <- x_V_T_Ln2_ArgI/(a_ArgI_50_Treg+x_V_T_Ln2_ArgI)   # Data S1 Rules row 247
    H_MDSC_Ln2 <- 1-(1-H_NO_Ln2)*(1-H_ArgI_Teff_Ln2)   # Data S1 Rules row 248
    H_NO_other <- x_V_T_other_NO/(a_NO_50_Teff+x_V_T_other_NO)   # Data S1 Rules row 249
    H_ArgI_Teff_other <- x_V_T_other_ArgI/(a_ArgI_50_Teff+x_V_T_other_ArgI)   # Data S1 Rules row 250
    H_ArgI_Treg_other <- x_V_T_other_ArgI/(a_ArgI_50_Treg+x_V_T_other_ArgI)   # Data S1 Rules row 251
    H_MDSC_other <- 1-(1-H_NO_other)*(1-H_ArgI_Teff_other)   # Data S1 Rules row 252
    H_IL10 <- x_V_T_IL10/(a_IL10_50+x_V_T_IL10)   # Data S1 Rules row 298
    H_IL10_phago <- x_V_T_IL10/(a_IL10_50_phago+x_V_T_IL10)   # Data S1 Rules row 299
    H_IL12 <- x_V_T_IL12/(a_IL12_50+x_V_T_IL12)   # Data S1 Rules row 300
    H_IL10_Ln1 <- x_V_T_Ln1_IL10/(a_IL10_50+x_V_T_Ln1_IL10)   # Data S1 Rules row 302
    H_IL10_phago_Ln1 <- x_V_T_Ln1_IL10/(a_IL10_50_phago+x_V_T_Ln1_IL10)   # Data S1 Rules row 303
    H_IL12_Ln1 <- x_V_T_Ln1_IL12/(a_IL12_50+x_V_T_Ln1_IL12)   # Data S1 Rules row 304
    H_IL10_Ln2 <- x_V_T_Ln2_IL10/(a_IL10_50+x_V_T_Ln2_IL10)   # Data S1 Rules row 306
    H_IL10_phago_Ln2 <- x_V_T_Ln2_IL10/(a_IL10_50_phago+x_V_T_Ln2_IL10)   # Data S1 Rules row 307
    H_IL12_Ln2 <- x_V_T_Ln2_IL12/(a_IL12_50+x_V_T_Ln2_IL12)   # Data S1 Rules row 308
    H_IL10_other <- x_V_T_other_IL10/(a_IL10_50+x_V_T_other_IL10)   # Data S1 Rules row 310
    H_IL10_phago_other <- x_V_T_other_IL10/(a_IL10_50_phago+x_V_T_other_IL10)   # Data S1 Rules row 311
    H_IL12_other <- x_V_T_other_IL12/(a_IL12_50+x_V_T_other_IL12)   # Data S1 Rules row 312
    R_Tcell <- 0*a_cell/unit_day+(a_k_C1_death+a_k_C1_therapy)*x_V_T_C1+k_c_t1*x_V_T_C1*C1_Tcyt_total/(k_t_c*x_V_T_C1+C1_Tcyt_total+a_cell)*C1_Tcyt_total/(C1_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+(a_k_C2_death+a_k_C2_therapy)*x_V_T_C2+k_c_t1*x_V_T_C2*C2_Tcyt_total/(k_t_c*x_V_T_C2+C2_Tcyt_total+a_cell)*C2_Tcyt_total/(C2_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+(a_k_C3_death+a_k_C3_therapy)*x_V_T_C3+k_c_t1*x_V_T_C3*C3_Tcyt_total/(k_t_c*x_V_T_C3+C3_Tcyt_total+a_cell)*C3_Tcyt_total/(C3_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+(a_k_C4_death+a_k_C4_therapy)*x_V_T_C4+k_c_t1*x_V_T_C4*C4_Tcyt_total/(k_t_c*x_V_T_C4+C4_Tcyt_total+a_cell)*C4_Tcyt_total/(C4_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+(a_k_C5_death+a_k_C5_therapy)*x_V_T_C5+k_c_t1*x_V_T_C5*C5_Tcyt_total/(k_t_c*x_V_T_C5+C5_Tcyt_total+a_cell)*C5_Tcyt_total/(C5_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+k_m1_phago*x_V_T_C1*x_V_T_Mac_M1/(x_V_T_Mac_M1+k_mac_c*x_V_T_C1+a_cell)*(1-H_Mac_C)*(1-H_IL10_phago)+k_m1_phago*x_V_T_C2*x_V_T_Mac_M1/(x_V_T_Mac_M1+k_mac_c*x_V_T_C2+a_cell)*(1-H_Mac_C)*(1-H_IL10_phago)+k_m1_phago*x_V_T_C3*x_V_T_Mac_M1/(x_V_T_Mac_M1+k_mac_c*x_V_T_C3+a_cell)*(1-H_Mac_C)*(1-H_IL10_phago)+k_m1_phago*x_V_T_C4*x_V_T_Mac_M1/(x_V_T_Mac_M1+k_mac_c*x_V_T_C4+a_cell)*(1-H_Mac_C)*(1-H_IL10_phago)+k_m1_phago*x_V_T_C5*x_V_T_Mac_M1/(x_V_T_Mac_M1+k_mac_c*x_V_T_C5+a_cell)*(1-H_Mac_C)*(1-H_IL10_phago)   # Data S1 Rules row 10
    R_Tcell_Ln1 <- 0*a_cell/unit_day+(a_k_C1_death_Ln1+a_k_C1_therapy_Ln1)*x_V_T_Ln1_C1+k_c_t1*x_V_T_Ln1_C1*C1_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C1+C1_Tcyt_Ln1_total+a_cell)*C1_Tcyt_Ln1_total/(C1_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+(a_k_C2_death_Ln1+a_k_C2_therapy_Ln1)*x_V_T_Ln1_C2+k_c_t1*x_V_T_Ln1_C2*C2_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C2+C2_Tcyt_Ln1_total+a_cell)*C2_Tcyt_Ln1_total/(C2_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+(a_k_C3_death_Ln1+a_k_C3_therapy_Ln1)*x_V_T_Ln1_C3+k_c_t1*x_V_T_Ln1_C3*C3_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C3+C3_Tcyt_Ln1_total+a_cell)*C3_Tcyt_Ln1_total/(C3_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+(a_k_C4_death_Ln1+a_k_C4_therapy_Ln1)*x_V_T_Ln1_C4+k_c_t1*x_V_T_Ln1_C4*C4_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C4+C4_Tcyt_Ln1_total+a_cell)*C4_Tcyt_Ln1_total/(C4_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+(a_k_C5_death_Ln1+a_k_C5_therapy_Ln1)*x_V_T_Ln1_C5+k_c_t1*x_V_T_Ln1_C5*C5_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C5+C5_Tcyt_Ln1_total+a_cell)*C5_Tcyt_Ln1_total/(C5_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+k_m1_phago*x_V_T_Ln1_C1*x_V_T_Ln1_Mac_M1/(x_V_T_Ln1_Mac_M1+k_mac_c*x_V_T_Ln1_C1+a_cell)*(1-H_Mac_C_Ln1)*(1-H_IL10_phago_Ln1)+k_m1_phago*x_V_T_Ln1_C2*x_V_T_Ln1_Mac_M1/(x_V_T_Ln1_Mac_M1+k_mac_c*x_V_T_Ln1_C2+a_cell)*(1-H_Mac_C_Ln1)*(1-H_IL10_phago_Ln1)+k_m1_phago*x_V_T_Ln1_C3*x_V_T_Ln1_Mac_M1/(x_V_T_Ln1_Mac_M1+k_mac_c*x_V_T_Ln1_C3+a_cell)*(1-H_Mac_C_Ln1)*(1-H_IL10_phago_Ln1)+k_m1_phago*x_V_T_Ln1_C4*x_V_T_Ln1_Mac_M1/(x_V_T_Ln1_Mac_M1+k_mac_c*x_V_T_Ln1_C4+a_cell)*(1-H_Mac_C_Ln1)*(1-H_IL10_phago_Ln1)+k_m1_phago*x_V_T_Ln1_C5*x_V_T_Ln1_Mac_M1/(x_V_T_Ln1_Mac_M1+k_mac_c*x_V_T_Ln1_C5+a_cell)*(1-H_Mac_C_Ln1)*(1-H_IL10_phago_Ln1)   # Data S1 Rules row 20
    R_Tcell_Ln2 <- 0*a_cell/unit_day+(a_k_C1_death_Ln2+a_k_C1_therapy_Ln2)*x_V_T_Ln2_C1+k_c_t1*x_V_T_Ln2_C1*C1_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C1+C1_Tcyt_Ln2_total+a_cell)*C1_Tcyt_Ln2_total/(C1_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+(a_k_C2_death_Ln2+a_k_C2_therapy_Ln2)*x_V_T_Ln2_C2+k_c_t1*x_V_T_Ln2_C2*C2_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C2+C2_Tcyt_Ln2_total+a_cell)*C2_Tcyt_Ln2_total/(C2_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+(a_k_C3_death_Ln2+a_k_C3_therapy_Ln2)*x_V_T_Ln2_C3+k_c_t1*x_V_T_Ln2_C3*C3_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C3+C3_Tcyt_Ln2_total+a_cell)*C3_Tcyt_Ln2_total/(C3_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+(a_k_C4_death_Ln2+a_k_C4_therapy_Ln2)*x_V_T_Ln2_C4+k_c_t1*x_V_T_Ln2_C4*C4_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C4+C4_Tcyt_Ln2_total+a_cell)*C4_Tcyt_Ln2_total/(C4_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+(a_k_C5_death_Ln2+a_k_C5_therapy_Ln2)*x_V_T_Ln2_C5+k_c_t1*x_V_T_Ln2_C5*C5_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C5+C5_Tcyt_Ln2_total+a_cell)*C5_Tcyt_Ln2_total/(C5_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+k_m1_phago*x_V_T_Ln2_C1*x_V_T_Ln2_Mac_M1/(x_V_T_Ln2_Mac_M1+k_mac_c*x_V_T_Ln2_C1+a_cell)*(1-H_Mac_C_Ln2)*(1-H_IL10_phago_Ln2)+k_m1_phago*x_V_T_Ln2_C2*x_V_T_Ln2_Mac_M1/(x_V_T_Ln2_Mac_M1+k_mac_c*x_V_T_Ln2_C2+a_cell)*(1-H_Mac_C_Ln2)*(1-H_IL10_phago_Ln2)+k_m1_phago*x_V_T_Ln2_C3*x_V_T_Ln2_Mac_M1/(x_V_T_Ln2_Mac_M1+k_mac_c*x_V_T_Ln2_C3+a_cell)*(1-H_Mac_C_Ln2)*(1-H_IL10_phago_Ln2)+k_m1_phago*x_V_T_Ln2_C4*x_V_T_Ln2_Mac_M1/(x_V_T_Ln2_Mac_M1+k_mac_c*x_V_T_Ln2_C4+a_cell)*(1-H_Mac_C_Ln2)*(1-H_IL10_phago_Ln2)+k_m1_phago*x_V_T_Ln2_C5*x_V_T_Ln2_Mac_M1/(x_V_T_Ln2_Mac_M1+k_mac_c*x_V_T_Ln2_C5+a_cell)*(1-H_Mac_C_Ln2)*(1-H_IL10_phago_Ln2)   # Data S1 Rules row 30
    R_Tcell_other <- 0*a_cell/unit_day+(a_k_C1_death_other+a_k_C1_therapy_other)*x_V_T_other_C1+k_c_t1*x_V_T_other_C1*C1_Tcyt_other_total/(k_t_c*x_V_T_other_C1+C1_Tcyt_other_total+a_cell)*C1_Tcyt_other_total/(C1_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+(a_k_C2_death_other+a_k_C2_therapy_other)*x_V_T_other_C2+k_c_t1*x_V_T_other_C2*C2_Tcyt_other_total/(k_t_c*x_V_T_other_C2+C2_Tcyt_other_total+a_cell)*C2_Tcyt_other_total/(C2_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+(a_k_C3_death_other+a_k_C3_therapy_other)*x_V_T_other_C3+k_c_t1*x_V_T_other_C3*C3_Tcyt_other_total/(k_t_c*x_V_T_other_C3+C3_Tcyt_other_total+a_cell)*C3_Tcyt_other_total/(C3_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+(a_k_C4_death_other+a_k_C4_therapy_other)*x_V_T_other_C4+k_c_t1*x_V_T_other_C4*C4_Tcyt_other_total/(k_t_c*x_V_T_other_C4+C4_Tcyt_other_total+a_cell)*C4_Tcyt_other_total/(C4_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+(a_k_C5_death_other+a_k_C5_therapy_other)*x_V_T_other_C5+k_c_t1*x_V_T_other_C5*C5_Tcyt_other_total/(k_t_c*x_V_T_other_C5+C5_Tcyt_other_total+a_cell)*C5_Tcyt_other_total/(C5_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+k_m1_phago*x_V_T_other_C1*x_V_T_other_Mac_M1/(x_V_T_other_Mac_M1+k_mac_c*x_V_T_other_C1+a_cell)*(1-H_Mac_C_other)*(1-H_IL10_phago_other)+k_m1_phago*x_V_T_other_C2*x_V_T_other_Mac_M1/(x_V_T_other_Mac_M1+k_mac_c*x_V_T_other_C2+a_cell)*(1-H_Mac_C_other)*(1-H_IL10_phago_other)+k_m1_phago*x_V_T_other_C3*x_V_T_other_Mac_M1/(x_V_T_other_Mac_M1+k_mac_c*x_V_T_other_C3+a_cell)*(1-H_Mac_C_other)*(1-H_IL10_phago_other)+k_m1_phago*x_V_T_other_C4*x_V_T_other_Mac_M1/(x_V_T_other_Mac_M1+k_mac_c*x_V_T_other_C4+a_cell)*(1-H_Mac_C_other)*(1-H_IL10_phago_other)+k_m1_phago*x_V_T_other_C5*x_V_T_other_Mac_M1/(x_V_T_other_Mac_M1+k_mac_c*x_V_T_other_C5+a_cell)*(1-H_Mac_C_other)*(1-H_IL10_phago_other)   # Data S1 Rules row 40

    # ---------- reaction fluxes (amount/day) ----------
    r1 <- k_cell_clear*x_V_T_C_x   # Data S1 Reactions row 1: V_T.C_x -> null
    r2 <- k_cell_clear*x_V_T_T1_exh   # Data S1 Reactions row 2: V_T.T1_exh -> null
    r3 <- k_cell_clear*x_V_T_Th_exh   # Data S1 Reactions row 3: V_T.Th_exh -> null
    r4 <- k_cell_clear*x_V_T_Ln1_C_x   # Data S1 Reactions row 4: V_T_Ln1.C_x -> null
    r5 <- k_cell_clear*x_V_T_Ln1_T1_exh   # Data S1 Reactions row 5: V_T_Ln1.T1_exh -> null
    r6 <- k_cell_clear*x_V_T_Ln1_Th_exh   # Data S1 Reactions row 6: V_T_Ln1.Th_exh -> null
    r7 <- k_cell_clear*x_V_T_Ln2_C_x   # Data S1 Reactions row 7: V_T_Ln2.C_x -> null
    r8 <- k_cell_clear*x_V_T_Ln2_T1_exh   # Data S1 Reactions row 8: V_T_Ln2.T1_exh -> null
    r9 <- k_cell_clear*x_V_T_Ln2_Th_exh   # Data S1 Reactions row 9: V_T_Ln2.Th_exh -> null
    r10 <- k_cell_clear*x_V_T_other_C_x   # Data S1 Reactions row 10: V_T_other.C_x -> null
    r11 <- k_cell_clear*x_V_T_other_T1_exh   # Data S1 Reactions row 11: V_T_other.T1_exh -> null
    r12 <- k_cell_clear*x_V_T_other_Th_exh   # Data S1 Reactions row 12: V_T_other.Th_exh -> null
    r13 <- k_vas_csec*C_total   # Data S1 Reactions row 13: null -> V_T.c_vas
    r14 <- (k_vas_deg*x_V_T_c_vas)*vol_V_T   # Data S1 Reactions row 14: V_T.c_vas -> null
    r15 <- k_k_g*C_total*x_V_T_c_vas/(x_V_T_c_vas+a_c_vas_50)   # Data S1 Reactions row 15: null -> V_T.K
    r16 <- k_k_d*x_V_T_K*((C_total/a_cell*2.57e-06)^(1/3))^2   # Data S1 Reactions row 16: V_T.K -> null
    r17 <- start*k_c1_growth*x_V_T_C1*log(max(C_max/(C_total+a_cell), 1))   # Data S1 Reactions row 17: null -> V_T.C1
    r18 <- a_k_C1_death*x_V_T_C1   # Data S1 Reactions row 18: V_T.C1 -> V_T.C_x
    r19 <- start*k_c2_growth*x_V_T_C2*log(max(C_max/(C_total+a_cell), 1))   # Data S1 Reactions row 19: null -> V_T.C2
    r20 <- a_k_C2_death*x_V_T_C2   # Data S1 Reactions row 20: V_T.C2 -> V_T.C_x
    r21 <- start*k_c3_growth*x_V_T_C3*log(max(C_max/(C_total+a_cell), 1))   # Data S1 Reactions row 21: null -> V_T.C3
    r22 <- a_k_C3_death*x_V_T_C3   # Data S1 Reactions row 22: V_T.C3 -> V_T.C_x
    r23 <- start*k_c4_growth*x_V_T_C4*log(max(C_max/(C_total+a_cell), 1))   # Data S1 Reactions row 23: null -> V_T.C4
    r24 <- a_k_C4_death*x_V_T_C4   # Data S1 Reactions row 24: V_T.C4 -> V_T.C_x
    r25 <- start*k_c5_growth*x_V_T_C5*log(max(C_max/(C_total+a_cell), 1))   # Data S1 Reactions row 25: null -> V_T.C5
    r26 <- a_k_C5_death*x_V_T_C5   # Data S1 Reactions row 26: V_T.C5 -> V_T.C_x
    r27 <- k_vas_csec*C_Ln1_total   # Data S1 Reactions row 27: null -> V_T_Ln1.c_vas
    r28 <- (k_vas_deg*x_V_T_Ln1_c_vas)*vol_V_T_Ln1   # Data S1 Reactions row 28: V_T_Ln1.c_vas -> null
    r29 <- k_k_g*C_Ln1_total*x_V_T_Ln1_c_vas/(x_V_T_Ln1_c_vas+a_c_vas_50)   # Data S1 Reactions row 29: null -> V_T_Ln1.K
    r30 <- k_k_d*x_V_T_Ln1_K*((C_Ln1_total/a_cell*2.57e-06)^(1/3))^2   # Data S1 Reactions row 30: V_T_Ln1.K -> null
    r31 <- start_Ln1*k_c1_growth_ln1*x_V_T_Ln1_C1*log(max(C_max_Ln1/(C_Ln1_total+a_cell), 1))   # Data S1 Reactions row 31: null -> V_T_Ln1.C1
    r32 <- a_k_C1_death_Ln1*x_V_T_Ln1_C1   # Data S1 Reactions row 32: V_T_Ln1.C1 -> V_T_Ln1.C_x
    r33 <- start_Ln1*k_c2_growth_ln1*x_V_T_Ln1_C2*log(max(C_max_Ln1/(C_Ln1_total+a_cell), 1))   # Data S1 Reactions row 33: null -> V_T_Ln1.C2
    r34 <- a_k_C2_death_Ln1*x_V_T_Ln1_C2   # Data S1 Reactions row 34: V_T_Ln1.C2 -> V_T_Ln1.C_x
    r35 <- start_Ln1*k_c3_growth_ln1*x_V_T_Ln1_C3*log(max(C_max_Ln1/(C_Ln1_total+a_cell), 1))   # Data S1 Reactions row 35: null -> V_T_Ln1.C3
    r36 <- a_k_C3_death_Ln1*x_V_T_Ln1_C3   # Data S1 Reactions row 36: V_T_Ln1.C3 -> V_T_Ln1.C_x
    r37 <- start_Ln1*k_c4_growth_ln1*x_V_T_Ln1_C4*log(max(C_max_Ln1/(C_Ln1_total+a_cell), 1))   # Data S1 Reactions row 37: null -> V_T_Ln1.C4
    r38 <- a_k_C4_death_Ln1*x_V_T_Ln1_C4   # Data S1 Reactions row 38: V_T_Ln1.C4 -> V_T_Ln1.C_x
    r39 <- start_Ln1*k_c5_growth_ln1*x_V_T_Ln1_C5*log(max(C_max_Ln1/(C_Ln1_total+a_cell), 1))   # Data S1 Reactions row 39: null -> V_T_Ln1.C5
    r40 <- a_k_C5_death_Ln1*x_V_T_Ln1_C5   # Data S1 Reactions row 40: V_T_Ln1.C5 -> V_T_Ln1.C_x
    r41 <- k_vas_csec*C_Ln2_total   # Data S1 Reactions row 41: null -> V_T_Ln2.c_vas
    r42 <- (k_vas_deg*x_V_T_Ln2_c_vas)*vol_V_T_Ln2   # Data S1 Reactions row 42: V_T_Ln2.c_vas -> null
    r43 <- k_k_g*C_Ln2_total*x_V_T_Ln2_c_vas/(x_V_T_Ln2_c_vas+a_c_vas_50)   # Data S1 Reactions row 43: null -> V_T_Ln2.K
    r44 <- k_k_d*x_V_T_Ln2_K*((C_Ln2_total/a_cell*2.57e-06)^(1/3))^2   # Data S1 Reactions row 44: V_T_Ln2.K -> null
    r45 <- start_Ln2*k_c1_growth_ln2*x_V_T_Ln2_C1*log(max(C_max_Ln2/(C_Ln2_total+a_cell), 1))   # Data S1 Reactions row 45: null -> V_T_Ln2.C1
    r46 <- a_k_C1_death_Ln2*x_V_T_Ln2_C1   # Data S1 Reactions row 46: V_T_Ln2.C1 -> V_T_Ln2.C_x
    r47 <- start_Ln2*k_c2_growth_ln2*x_V_T_Ln2_C2*log(max(C_max_Ln2/(C_Ln2_total+a_cell), 1))   # Data S1 Reactions row 47: null -> V_T_Ln2.C2
    r48 <- a_k_C2_death_Ln2*x_V_T_Ln2_C2   # Data S1 Reactions row 48: V_T_Ln2.C2 -> V_T_Ln2.C_x
    r49 <- start_Ln2*k_c3_growth_ln2*x_V_T_Ln2_C3*log(max(C_max_Ln2/(C_Ln2_total+a_cell), 1))   # Data S1 Reactions row 49: null -> V_T_Ln2.C3
    r50 <- a_k_C3_death_Ln2*x_V_T_Ln2_C3   # Data S1 Reactions row 50: V_T_Ln2.C3 -> V_T_Ln2.C_x
    r51 <- start_Ln2*k_c4_growth_ln2*x_V_T_Ln2_C4*log(max(C_max_Ln2/(C_Ln2_total+a_cell), 1))   # Data S1 Reactions row 51: null -> V_T_Ln2.C4
    r52 <- a_k_C4_death_Ln2*x_V_T_Ln2_C4   # Data S1 Reactions row 52: V_T_Ln2.C4 -> V_T_Ln2.C_x
    r53 <- start_Ln2*k_c5_growth_ln2*x_V_T_Ln2_C5*log(max(C_max_Ln2/(C_Ln2_total+a_cell), 1))   # Data S1 Reactions row 53: null -> V_T_Ln2.C5
    r54 <- a_k_C5_death_Ln2*x_V_T_Ln2_C5   # Data S1 Reactions row 54: V_T_Ln2.C5 -> V_T_Ln2.C_x
    r55 <- k_vas_csec*C_other_total   # Data S1 Reactions row 55: null -> V_T_other.c_vas
    r56 <- (k_vas_deg*x_V_T_other_c_vas)*vol_V_T_other   # Data S1 Reactions row 56: V_T_other.c_vas -> null
    r57 <- k_k_g*C_other_total*x_V_T_other_c_vas/(x_V_T_other_c_vas+a_c_vas_50)   # Data S1 Reactions row 57: null -> V_T_other.K
    r58 <- k_k_d*x_V_T_other_K*((C_other_total/a_cell*2.57e-06)^(1/3))^2   # Data S1 Reactions row 58: V_T_other.K -> null
    r59 <- start_other*k_c1_growth_other*x_V_T_other_C1*log(max(C_max_other/(C_other_total+a_cell), 1))   # Data S1 Reactions row 59: null -> V_T_other.C1
    r60 <- a_k_C1_death_other*x_V_T_other_C1   # Data S1 Reactions row 60: V_T_other.C1 -> V_T_other.C_x
    r61 <- start_other*k_c2_growth_other*x_V_T_other_C2*log(max(C_max_other/(C_other_total+a_cell), 1))   # Data S1 Reactions row 61: null -> V_T_other.C2
    r62 <- a_k_C2_death_other*x_V_T_other_C2   # Data S1 Reactions row 62: V_T_other.C2 -> V_T_other.C_x
    r63 <- start_other*k_c3_growth_other*x_V_T_other_C3*log(max(C_max_other/(C_other_total+a_cell), 1))   # Data S1 Reactions row 63: null -> V_T_other.C3
    r64 <- a_k_C3_death_other*x_V_T_other_C3   # Data S1 Reactions row 64: V_T_other.C3 -> V_T_other.C_x
    r65 <- start_other*k_c4_growth_other*x_V_T_other_C4*log(max(C_max_other/(C_other_total+a_cell), 1))   # Data S1 Reactions row 65: null -> V_T_other.C4
    r66 <- a_k_C4_death_other*x_V_T_other_C4   # Data S1 Reactions row 66: V_T_other.C4 -> V_T_other.C_x
    r67 <- start_other*k_c5_growth_other*x_V_T_other_C5*log(max(C_max_other/(C_other_total+a_cell), 1))   # Data S1 Reactions row 67: null -> V_T_other.C5
    r68 <- a_k_C5_death_other*x_V_T_other_C5   # Data S1 Reactions row 68: V_T_other.C5 -> V_T_other.C_x
    r69 <- kin_naive_t0_thymus/div_t0   # Data S1 Reactions row 69: null -> V_C.nT0
    r70 <- k_nt0_pro/div_t0*x_V_P_nT0/(km_nt0_pro/div_t0+x_V_P_nT0)   # Data S1 Reactions row 70: null -> V_P.nT0
    r71 <- k_nt0_death*x_V_P_nT0   # Data S1 Reactions row 71: V_P.nT0 -> null
    r72 <- k_nt0_death*x_V_C_nT0   # Data S1 Reactions row 72: V_C.nT0 -> null
    r73 <- q_nT0_P_in*x_V_C_nT0   # Data S1 Reactions row 73: V_C.nT0 -> V_P.nT0
    r74 <- q_nT0_P_out*x_V_P_nT0   # Data S1 Reactions row 74: V_P.nT0 -> V_C.nT0
    r75 <- k_t0_death*x_V_C_T0   # Data S1 Reactions row 75: V_C.T0 -> null
    r76 <- k_t0_death*x_V_P_T0   # Data S1 Reactions row 76: V_P.T0 -> null
    r77 <- q_T0_P_in*x_V_C_T0   # Data S1 Reactions row 77: V_C.T0 -> V_P.T0
    r78 <- q_T0_P_out*x_V_P_T0   # Data S1 Reactions row 78: V_P.T0 -> V_C.T0
    r79 <- k_t0_act*H_APC*H_P0*x_V_LN_nT0   # Data S1 Reactions row 79: V_LN.nT0 -> null
    r80 <- k_t0_act*H_APC*H_P0*x_V_LN_nT0*n_t0_clones   # Data S1 Reactions row 80: null -> V_LN.aT0
    r81 <- k_t0_act*H_APC_Ln1*H_P0_Ln1*x_V_LN_Ln1_nT0   # Data S1 Reactions row 81: V_LN_Ln1.nT0 -> null
    r82 <- k_t0_act*H_APC_Ln1*H_P0_Ln1*x_V_LN_Ln1_nT0*n_t0_clones   # Data S1 Reactions row 82: null -> V_LN_Ln1.aT0
    r83 <- k_t0_act*H_APC_Ln2*H_P0_Ln2*x_V_LN_Ln1_nT0   # Data S1 Reactions row 83: V_LN_Ln1.nT0 -> null
    r84 <- k_t0_act*H_APC_Ln2*H_P0_Ln2*x_V_LN_Ln1_nT0*n_t0_clones   # Data S1 Reactions row 84: null -> V_LN_Ln1.aT0
    r85 <- k_t0_act*H_APC_other*H_P0_other*x_V_LN_Ln2_nT0   # Data S1 Reactions row 85: V_LN_Ln2.nT0 -> null
    r86 <- k_t0_act*H_APC_other*H_P0_other*x_V_LN_Ln2_nT0*n_t0_clones   # Data S1 Reactions row 86: null -> V_LN_Ln2.aT0
    r87 <- k_nt0_death*x_V_LN_nT0   # Data S1 Reactions row 87: V_LN.nT0 -> null
    r88 <- k_nt0_pro/div_t0*x_V_LN_nT0/(km_nt0_pro/div_t0+x_V_LN_nT0)   # Data S1 Reactions row 88: null -> V_LN.nT0
    r89 <- k_naive_t0_lymph_node_in*x_V_C_nT0   # Data S1 Reactions row 89: V_C.nT0 -> V_LN.nT0
    r90 <- k_naive_t0_lymph_node_out*x_V_LN_nT0   # Data S1 Reactions row 90: V_LN.nT0 -> V_C.nT0
    r91 <- k_t0_pro/N_aT0*x_V_LN_aT0   # Data S1 Reactions row 91: V_LN.aT0 -> null
    r92 <- k_t0_pro/N_aT0*2^N_aT0*x_V_LN_aT0   # Data S1 Reactions row 92: null -> V_LN.T0
    r93 <- k_t0_death*x_V_LN_T0   # Data S1 Reactions row 93: V_LN.T0 -> null
    r94 <- k_t0_lymph_node_out*x_V_LN_T0   # Data S1 Reactions row 94: V_LN.T0 -> V_C.T0
    r95 <- k_il2_deg*x_V_LN_IL2*v_lymph_node   # Data S1 Reactions row 95: V_LN.IL2 -> null
    r96 <- k_il2_cons*x_V_LN_T1*x_V_LN_IL2/(a_IL2_50+x_V_LN_IL2)   # Data S1 Reactions row 96: V_LN.IL2 -> null
    r97 <- k_il2_cons*x_V_LN_T2*x_V_LN_IL2/(a_IL2_50+x_V_LN_IL2)   # Data S1 Reactions row 97: V_LN.IL2 -> null
    r98 <- k_il2_cons*x_V_LN_T3*x_V_LN_IL2/(a_IL2_50+x_V_LN_IL2)   # Data S1 Reactions row 98: V_LN.IL2 -> null
    r99 <- k_il2_cons*x_V_LN_T4*x_V_LN_IL2/(a_IL2_50+x_V_LN_IL2)   # Data S1 Reactions row 99: V_LN.IL2 -> null
    r100 <- k_il2_cons*x_V_LN_T5*x_V_LN_IL2/(a_IL2_50+x_V_LN_IL2)   # Data S1 Reactions row 100: V_LN.IL2 -> null
    r101 <- k_il2_cons*x_V_LN_T6*x_V_LN_IL2/(a_IL2_50+x_V_LN_IL2)   # Data S1 Reactions row 101: V_LN.IL2 -> null
    r102 <- k_il2_cons*x_V_LN_T7*x_V_LN_IL2/(a_IL2_50+x_V_LN_IL2)   # Data S1 Reactions row 102: V_LN.IL2 -> null
    r103 <- k_il2_cons*x_V_LN_T8*x_V_LN_IL2/(a_IL2_50+x_V_LN_IL2)   # Data S1 Reactions row 103: V_LN.IL2 -> null
    r104 <- k_il2_cons*x_V_LN_T0*x_V_LN_IL2/(a_IL2_50_Treg+x_V_LN_IL2)   # Data S1 Reactions row 104: V_LN.IL2 -> null
    r105 <- k_nt0_death*x_V_LN_Ln1_nT0   # Data S1 Reactions row 105: V_LN_Ln1.nT0 -> null
    r106 <- k_nt0_pro/div_t0*x_V_LN_Ln1_nT0/(km_nt0_pro/div_t0+x_V_LN_Ln1_nT0)   # Data S1 Reactions row 106: null -> V_LN_Ln1.nT0
    r107 <- k_naive_t0_lymph_node_in*x_V_C_nT0   # Data S1 Reactions row 107: V_C.nT0 -> V_LN_Ln1.nT0
    r108 <- k_naive_t0_lymph_node_out*x_V_LN_Ln1_nT0   # Data S1 Reactions row 108: V_LN_Ln1.nT0 -> V_C.nT0
    r109 <- k_t0_pro/N_aT0_Ln1*x_V_LN_Ln1_aT0   # Data S1 Reactions row 109: V_LN_Ln1.aT0 -> null
    r110 <- k_t0_pro/N_aT0_Ln1*2^N_aT0_Ln1*x_V_LN_Ln1_aT0   # Data S1 Reactions row 110: null -> V_LN_Ln1.T0
    r111 <- k_t0_death*x_V_LN_Ln1_T0   # Data S1 Reactions row 111: V_LN_Ln1.T0 -> null
    r112 <- k_t0_lymph_node_out*x_V_LN_Ln1_T0   # Data S1 Reactions row 112: V_LN_Ln1.T0 -> V_C.T0
    r113 <- k_il2_deg*x_V_LN_Ln1_IL2*v_lymph_node_ln1   # Data S1 Reactions row 113: V_LN_Ln1.IL2 -> null
    r114 <- k_il2_cons*x_V_LN_Ln1_T1*x_V_LN_Ln1_IL2/(a_IL2_50+x_V_LN_Ln1_IL2)   # Data S1 Reactions row 114: V_LN_Ln1.IL2 -> null
    r115 <- k_il2_cons*x_V_LN_Ln1_T2*x_V_LN_Ln1_IL2/(a_IL2_50+x_V_LN_Ln1_IL2)   # Data S1 Reactions row 115: V_LN_Ln1.IL2 -> null
    r116 <- k_il2_cons*x_V_LN_Ln1_T3*x_V_LN_Ln1_IL2/(a_IL2_50+x_V_LN_Ln1_IL2)   # Data S1 Reactions row 116: V_LN_Ln1.IL2 -> null
    r117 <- k_il2_cons*x_V_LN_Ln1_T4*x_V_LN_Ln1_IL2/(a_IL2_50+x_V_LN_Ln1_IL2)   # Data S1 Reactions row 117: V_LN_Ln1.IL2 -> null
    r118 <- k_il2_cons*x_V_LN_Ln1_T5*x_V_LN_Ln1_IL2/(a_IL2_50+x_V_LN_Ln1_IL2)   # Data S1 Reactions row 118: V_LN_Ln1.IL2 -> null
    r119 <- k_il2_cons*x_V_LN_Ln1_T6*x_V_LN_Ln1_IL2/(a_IL2_50+x_V_LN_Ln1_IL2)   # Data S1 Reactions row 119: V_LN_Ln1.IL2 -> null
    r120 <- k_il2_cons*x_V_LN_Ln1_T7*x_V_LN_Ln1_IL2/(a_IL2_50+x_V_LN_Ln1_IL2)   # Data S1 Reactions row 120: V_LN_Ln1.IL2 -> null
    r121 <- k_il2_cons*x_V_LN_Ln1_T8*x_V_LN_Ln1_IL2/(a_IL2_50+x_V_LN_Ln1_IL2)   # Data S1 Reactions row 121: V_LN_Ln1.IL2 -> null
    r122 <- k_il2_cons*x_V_LN_Ln1_T0*x_V_LN_Ln1_IL2/(a_IL2_50_Treg+x_V_LN_Ln1_IL2)   # Data S1 Reactions row 122: V_LN_Ln1.IL2 -> null
    r123 <- k_nt0_death*x_V_LN_Ln2_nT0   # Data S1 Reactions row 123: V_LN_Ln2.nT0 -> null
    r124 <- k_nt0_pro/div_t0*x_V_LN_Ln2_nT0/(km_nt0_pro/div_t0+x_V_LN_Ln2_nT0)   # Data S1 Reactions row 124: null -> V_LN_Ln2.nT0
    r125 <- k_naive_t0_lymph_node_in*x_V_C_nT0   # Data S1 Reactions row 125: V_C.nT0 -> V_LN_Ln2.nT0
    r126 <- k_naive_t0_lymph_node_out*x_V_LN_Ln2_nT0   # Data S1 Reactions row 126: V_LN_Ln2.nT0 -> V_C.nT0
    r127 <- k_t0_pro/N_aT0_Ln2*x_V_LN_Ln2_aT0   # Data S1 Reactions row 127: V_LN_Ln2.aT0 -> null
    r128 <- k_t0_pro/N_aT0_Ln2*2^N_aT0_Ln2*x_V_LN_Ln2_aT0   # Data S1 Reactions row 128: null -> V_LN_Ln2.T0
    r129 <- k_t0_death*x_V_LN_Ln2_T0   # Data S1 Reactions row 129: V_LN_Ln2.T0 -> null
    r130 <- k_t0_lymph_node_out*x_V_LN_Ln2_T0   # Data S1 Reactions row 130: V_LN_Ln2.T0 -> V_C.T0
    r131 <- k_il2_deg*x_V_LN_Ln2_IL2*v_lymph_node_ln2   # Data S1 Reactions row 131: V_LN_Ln2.IL2 -> null
    r132 <- k_il2_cons*x_V_LN_Ln2_T1*x_V_LN_Ln2_IL2/(a_IL2_50+x_V_LN_Ln2_IL2)   # Data S1 Reactions row 132: V_LN_Ln2.IL2 -> null
    r133 <- k_il2_cons*x_V_LN_Ln2_T2*x_V_LN_Ln2_IL2/(a_IL2_50+x_V_LN_Ln2_IL2)   # Data S1 Reactions row 133: V_LN_Ln2.IL2 -> null
    r134 <- k_il2_cons*x_V_LN_Ln2_T3*x_V_LN_Ln2_IL2/(a_IL2_50+x_V_LN_Ln2_IL2)   # Data S1 Reactions row 134: V_LN_Ln2.IL2 -> null
    r135 <- k_il2_cons*x_V_LN_Ln2_T4*x_V_LN_Ln2_IL2/(a_IL2_50+x_V_LN_Ln2_IL2)   # Data S1 Reactions row 135: V_LN_Ln2.IL2 -> null
    r136 <- k_il2_cons*x_V_LN_Ln2_T5*x_V_LN_Ln2_IL2/(a_IL2_50+x_V_LN_Ln2_IL2)   # Data S1 Reactions row 136: V_LN_Ln2.IL2 -> null
    r137 <- k_il2_cons*x_V_LN_Ln2_T6*x_V_LN_Ln2_IL2/(a_IL2_50+x_V_LN_Ln2_IL2)   # Data S1 Reactions row 137: V_LN_Ln2.IL2 -> null
    r138 <- k_il2_cons*x_V_LN_Ln2_T7*x_V_LN_Ln2_IL2/(a_IL2_50+x_V_LN_Ln2_IL2)   # Data S1 Reactions row 138: V_LN_Ln2.IL2 -> null
    r139 <- k_il2_cons*x_V_LN_Ln2_T8*x_V_LN_Ln2_IL2/(a_IL2_50+x_V_LN_Ln2_IL2)   # Data S1 Reactions row 139: V_LN_Ln2.IL2 -> null
    r140 <- k_il2_cons*x_V_LN_Ln2_T0*x_V_LN_Ln2_IL2/(a_IL2_50_Treg+x_V_LN_Ln2_IL2)   # Data S1 Reactions row 140: V_LN_Ln2.IL2 -> null
    r141 <- k_t0_death*x_V_T_T0   # Data S1 Reactions row 141: V_T.T0 -> null
    r142 <- k_cell_clear*x_V_T_T0*(a_Kc_rec/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 142: V_T.T0 -> null
    r143 <- q_T0_T_in*vol_V_T*x_V_C_T0*(C_total^2/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 143: V_C.T0 -> V_T.T0
    r144 <- k_t0_death*x_V_T_Ln1_T0   # Data S1 Reactions row 144: V_T_Ln1.T0 -> null
    r145 <- k_cell_clear*x_V_T_Ln1_T0*(a_Kc_rec/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 145: V_T_Ln1.T0 -> null
    r146 <- q_T0_T_in*vol_V_T_Ln1*x_V_C_T0*(C_Ln1_total^2/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 146: V_C.T0 -> V_T_Ln1.T0
    r147 <- k_t0_death*x_V_T_Ln2_T0   # Data S1 Reactions row 147: V_T_Ln2.T0 -> null
    r148 <- k_cell_clear*x_V_T_Ln2_T0*(a_Kc_rec/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 148: V_T_Ln2.T0 -> null
    r149 <- q_T0_T_in*vol_V_T_Ln2*x_V_C_T0*(C_Ln2_total^2/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 149: V_C.T0 -> V_T_Ln2.T0
    r150 <- k_t0_death*x_V_T_other_T0   # Data S1 Reactions row 150: V_T_other.T0 -> null
    r151 <- k_cell_clear*x_V_T_other_T0*(a_Kc_rec/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 151: V_T_other.T0 -> null
    r152 <- q_T0_T_in*vol_V_T_other*x_V_C_T0*(C_other_total^2/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 152: V_C.T0 -> V_T_other.T0
    r153 <- kin_naive_t1_thymus/div_t1   # Data S1 Reactions row 153: null -> V_C.nT1
    r154 <- k_nt1_pro/div_t1*x_V_P_nT1/(km_nt1_pro/div_t1+x_V_P_nT1)   # Data S1 Reactions row 154: null -> V_P.nT1
    r155 <- k_nt1_death*x_V_P_nT1   # Data S1 Reactions row 155: V_P.nT1 -> null
    r156 <- k_nt1_death*x_V_C_nT1   # Data S1 Reactions row 156: V_C.nT1 -> null
    r157 <- q_nT1_P_in*x_V_C_nT1   # Data S1 Reactions row 157: V_C.nT1 -> V_P.nT1
    r158 <- q_nT1_P_out*x_V_P_nT1   # Data S1 Reactions row 158: V_P.nT1 -> V_C.nT1
    r159 <- k_t1_death*x_V_C_T1   # Data S1 Reactions row 159: V_C.T1 -> null
    r160 <- k_t1_death*x_V_P_T1   # Data S1 Reactions row 160: V_P.T1 -> null
    r161 <- q_T1_P_in*x_V_C_T1   # Data S1 Reactions row 161: V_C.T1 -> V_P.T1
    r162 <- q_T1_P_out*x_V_P_T1   # Data S1 Reactions row 162: V_P.T1 -> V_C.T1
    r163 <- k_t1_death*x_V_C_T2   # Data S1 Reactions row 163: V_C.T2 -> null
    r164 <- k_t1_death*x_V_P_T2   # Data S1 Reactions row 164: V_P.T2 -> null
    r165 <- q_T1_P_in*x_V_C_T2   # Data S1 Reactions row 165: V_C.T2 -> V_P.T2
    r166 <- q_T1_P_out*x_V_P_T2   # Data S1 Reactions row 166: V_P.T2 -> V_C.T2
    r167 <- k_t1_death*x_V_C_T3   # Data S1 Reactions row 167: V_C.T3 -> null
    r168 <- k_t1_death*x_V_P_T3   # Data S1 Reactions row 168: V_P.T3 -> null
    r169 <- q_T1_P_in*x_V_C_T3   # Data S1 Reactions row 169: V_C.T3 -> V_P.T3
    r170 <- q_T1_P_out*x_V_P_T3   # Data S1 Reactions row 170: V_P.T3 -> V_C.T3
    r171 <- k_t1_death*x_V_C_T4   # Data S1 Reactions row 171: V_C.T4 -> null
    r172 <- k_t1_death*x_V_P_T4   # Data S1 Reactions row 172: V_P.T4 -> null
    r173 <- q_T1_P_in*x_V_C_T4   # Data S1 Reactions row 173: V_C.T4 -> V_P.T4
    r174 <- q_T1_P_out*x_V_P_T4   # Data S1 Reactions row 174: V_P.T4 -> V_C.T4
    r175 <- k_t1_death*x_V_C_T5   # Data S1 Reactions row 175: V_C.T5 -> null
    r176 <- k_t1_death*x_V_P_T5   # Data S1 Reactions row 176: V_P.T5 -> null
    r177 <- q_T1_P_in*x_V_C_T5   # Data S1 Reactions row 177: V_C.T5 -> V_P.T5
    r178 <- q_T1_P_out*x_V_P_T5   # Data S1 Reactions row 178: V_P.T5 -> V_C.T5
    r179 <- k_t1_death*x_V_C_T6   # Data S1 Reactions row 179: V_C.T6 -> null
    r180 <- k_t1_death*x_V_P_T6   # Data S1 Reactions row 180: V_P.T6 -> null
    r181 <- q_T1_P_in*x_V_C_T6   # Data S1 Reactions row 181: V_C.T6 -> V_P.T6
    r182 <- q_T1_P_out*x_V_P_T6   # Data S1 Reactions row 182: V_P.T6 -> V_C.T6
    r183 <- k_t1_death*x_V_C_T7   # Data S1 Reactions row 183: V_C.T7 -> null
    r184 <- k_t1_death*x_V_P_T7   # Data S1 Reactions row 184: V_P.T7 -> null
    r185 <- q_T1_P_in*x_V_C_T7   # Data S1 Reactions row 185: V_C.T7 -> V_P.T7
    r186 <- q_T1_P_out*x_V_P_T7   # Data S1 Reactions row 186: V_P.T7 -> V_C.T7
    r187 <- k_t1_death*x_V_C_T8   # Data S1 Reactions row 187: V_C.T8 -> null
    r188 <- k_t1_death*x_V_P_T8   # Data S1 Reactions row 188: V_P.T8 -> null
    r189 <- q_T1_P_in*x_V_C_T8   # Data S1 Reactions row 189: V_C.T8 -> V_P.T8
    r190 <- q_T1_P_out*x_V_P_T8   # Data S1 Reactions row 190: V_P.T8 -> V_C.T8
    r191 <- k_t1_act*H_mAPC*H_P1*x_V_LN_nT1   # Data S1 Reactions row 191: V_LN.nT1 -> null
    r192 <- k_t1_act*H_mAPC*H_P1*x_V_LN_nT1*n_t1_clones   # Data S1 Reactions row 192: null -> V_LN.aT1
    r193 <- k_t1_act*H_mAPC*H_P2*x_V_LN_nT1   # Data S1 Reactions row 193: V_LN.nT1 -> null
    r194 <- k_t1_act*H_mAPC*H_P2*x_V_LN_nT1*n_t2_clones   # Data S1 Reactions row 194: null -> V_LN.aT2
    r195 <- k_t1_act*H_mAPC*H_P3*x_V_LN_nT1   # Data S1 Reactions row 195: V_LN.nT1 -> null
    r196 <- k_t1_act*H_mAPC*H_P3*x_V_LN_nT1*n_t3_clones   # Data S1 Reactions row 196: null -> V_LN.aT3
    r197 <- k_t1_act*H_mAPC*H_P4*x_V_LN_nT1   # Data S1 Reactions row 197: V_LN.nT1 -> null
    r198 <- k_t1_act*H_mAPC*H_P4*x_V_LN_nT1*n_t4_clones   # Data S1 Reactions row 198: null -> V_LN.aT4
    r199 <- k_t1_act*H_mAPC*H_P5*x_V_LN_nT1   # Data S1 Reactions row 199: V_LN.nT1 -> null
    r200 <- k_t1_act*H_mAPC*H_P5*x_V_LN_nT1*n_t5_clones   # Data S1 Reactions row 200: null -> V_LN.aT5
    r201 <- k_t1_act*H_mAPC*H_P6*x_V_LN_nT1   # Data S1 Reactions row 201: V_LN.nT1 -> null
    r202 <- k_t1_act*H_mAPC*H_P6*x_V_LN_nT1*n_t6_clones   # Data S1 Reactions row 202: null -> V_LN.aT6
    r203 <- k_t1_act*H_mAPC*H_P7*x_V_LN_nT1   # Data S1 Reactions row 203: V_LN.nT1 -> null
    r204 <- k_t1_act*H_mAPC*H_P7*x_V_LN_nT1*n_t7_clones   # Data S1 Reactions row 204: null -> V_LN.aT7
    r205 <- k_t1_act*H_mAPC*H_P8*x_V_LN_nT1   # Data S1 Reactions row 205: V_LN.nT1 -> null
    r206 <- k_t1_act*H_mAPC*H_P8*x_V_LN_nT1*n_t8_clones   # Data S1 Reactions row 206: null -> V_LN.aT8
    r207 <- k_t1_act*H_mAPC_Ln1*H_P1_Ln1*x_V_LN_Ln1_nT1   # Data S1 Reactions row 207: V_LN_Ln1.nT1 -> null
    r208 <- k_t1_act*H_mAPC_Ln1*H_P1_Ln1*x_V_LN_Ln1_nT1*n_t1_clones   # Data S1 Reactions row 208: null -> V_LN_Ln1.aT1
    r209 <- k_t1_act*H_mAPC_Ln1*H_P2_Ln1*x_V_LN_Ln1_nT1   # Data S1 Reactions row 209: V_LN_Ln1.nT1 -> null
    r210 <- k_t1_act*H_mAPC_Ln1*H_P2_Ln1*x_V_LN_Ln1_nT1*n_t2_clones   # Data S1 Reactions row 210: null -> V_LN_Ln1.aT2
    r211 <- k_t1_act*H_mAPC_Ln1*H_P3_Ln1*x_V_LN_Ln1_nT1   # Data S1 Reactions row 211: V_LN_Ln1.nT1 -> null
    r212 <- k_t1_act*H_mAPC_Ln1*H_P3_Ln1*x_V_LN_Ln1_nT1*n_t3_clones   # Data S1 Reactions row 212: null -> V_LN_Ln1.aT3
    r213 <- k_t1_act*H_mAPC_Ln1*H_P4_Ln1*x_V_LN_Ln1_nT1   # Data S1 Reactions row 213: V_LN_Ln1.nT1 -> null
    r214 <- k_t1_act*H_mAPC_Ln1*H_P4_Ln1*x_V_LN_Ln1_nT1*n_t4_clones   # Data S1 Reactions row 214: null -> V_LN_Ln1.aT4
    r215 <- k_t1_act*H_mAPC_Ln1*H_P5_Ln1*x_V_LN_Ln1_nT1   # Data S1 Reactions row 215: V_LN_Ln1.nT1 -> null
    r216 <- k_t1_act*H_mAPC_Ln1*H_P5_Ln1*x_V_LN_Ln1_nT1*n_t5_clones   # Data S1 Reactions row 216: null -> V_LN_Ln1.aT5
    r217 <- k_t1_act*H_mAPC_Ln1*H_P6_Ln1*x_V_LN_Ln1_nT1   # Data S1 Reactions row 217: V_LN_Ln1.nT1 -> null
    r218 <- k_t1_act*H_mAPC_Ln1*H_P6_Ln1*x_V_LN_Ln1_nT1*n_t6_clones   # Data S1 Reactions row 218: null -> V_LN_Ln1.aT6
    r219 <- k_t1_act*H_mAPC_Ln1*H_P7_Ln1*x_V_LN_Ln1_nT1   # Data S1 Reactions row 219: V_LN_Ln1.nT1 -> null
    r220 <- k_t1_act*H_mAPC_Ln1*H_P7_Ln1*x_V_LN_Ln1_nT1*n_t7_clones   # Data S1 Reactions row 220: null -> V_LN_Ln1.aT7
    r221 <- k_t1_act*H_mAPC_Ln1*H_P8_Ln1*x_V_LN_Ln1_nT1   # Data S1 Reactions row 221: V_LN_Ln1.nT1 -> null
    r222 <- k_t1_act*H_mAPC_Ln1*H_P8_Ln1*x_V_LN_Ln1_nT1*n_t8_clones   # Data S1 Reactions row 222: null -> V_LN_Ln1.aT8
    r223 <- k_t1_act*H_mAPC_Ln2*H_P1_Ln2*x_V_LN_Ln1_nT1   # Data S1 Reactions row 223: V_LN_Ln1.nT1 -> null
    r224 <- k_t1_act*H_mAPC_Ln2*H_P1_Ln2*x_V_LN_Ln1_nT1*n_t1_clones   # Data S1 Reactions row 224: null -> V_LN_Ln1.aT1
    r225 <- k_t1_act*H_mAPC_Ln2*H_P2_Ln2*x_V_LN_Ln1_nT1   # Data S1 Reactions row 225: V_LN_Ln1.nT1 -> null
    r226 <- k_t1_act*H_mAPC_Ln2*H_P2_Ln2*x_V_LN_Ln1_nT1*n_t2_clones   # Data S1 Reactions row 226: null -> V_LN_Ln1.aT2
    r227 <- k_t1_act*H_mAPC_Ln2*H_P3_Ln2*x_V_LN_Ln1_nT1   # Data S1 Reactions row 227: V_LN_Ln1.nT1 -> null
    r228 <- k_t1_act*H_mAPC_Ln2*H_P3_Ln2*x_V_LN_Ln1_nT1*n_t3_clones   # Data S1 Reactions row 228: null -> V_LN_Ln1.aT3
    r229 <- k_t1_act*H_mAPC_Ln2*H_P4_Ln2*x_V_LN_Ln1_nT1   # Data S1 Reactions row 229: V_LN_Ln1.nT1 -> null
    r230 <- k_t1_act*H_mAPC_Ln2*H_P4_Ln2*x_V_LN_Ln1_nT1*n_t4_clones   # Data S1 Reactions row 230: null -> V_LN_Ln1.aT4
    r231 <- k_t1_act*H_mAPC_Ln2*H_P5_Ln2*x_V_LN_Ln1_nT1   # Data S1 Reactions row 231: V_LN_Ln1.nT1 -> null
    r232 <- k_t1_act*H_mAPC_Ln2*H_P5_Ln2*x_V_LN_Ln1_nT1*n_t5_clones   # Data S1 Reactions row 232: null -> V_LN_Ln1.aT5
    r233 <- k_t1_act*H_mAPC_Ln2*H_P6_Ln2*x_V_LN_Ln1_nT1   # Data S1 Reactions row 233: V_LN_Ln1.nT1 -> null
    r234 <- k_t1_act*H_mAPC_Ln2*H_P6_Ln2*x_V_LN_Ln1_nT1*n_t6_clones   # Data S1 Reactions row 234: null -> V_LN_Ln1.aT6
    r235 <- k_t1_act*H_mAPC_Ln2*H_P7_Ln2*x_V_LN_Ln1_nT1   # Data S1 Reactions row 235: V_LN_Ln1.nT1 -> null
    r236 <- k_t1_act*H_mAPC_Ln2*H_P7_Ln2*x_V_LN_Ln1_nT1*n_t7_clones   # Data S1 Reactions row 236: null -> V_LN_Ln1.aT7
    r237 <- k_t1_act*H_mAPC_Ln2*H_P8_Ln2*x_V_LN_Ln1_nT1   # Data S1 Reactions row 237: V_LN_Ln1.nT1 -> null
    r238 <- k_t1_act*H_mAPC_Ln2*H_P8_Ln2*x_V_LN_Ln1_nT1*n_t8_clones   # Data S1 Reactions row 238: null -> V_LN_Ln1.aT8
    r239 <- k_t1_act*H_mAPC_other*H_P1_other*x_V_LN_Ln2_nT1   # Data S1 Reactions row 239: V_LN_Ln2.nT1 -> null
    r240 <- k_t1_act*H_mAPC_other*H_P1_other*x_V_LN_Ln2_nT1*n_t1_clones   # Data S1 Reactions row 240: null -> V_LN_Ln2.aT1
    r241 <- k_t1_act*H_mAPC_other*H_P2_other*x_V_LN_Ln2_nT1   # Data S1 Reactions row 241: V_LN_Ln2.nT1 -> null
    r242 <- k_t1_act*H_mAPC_other*H_P2_other*x_V_LN_Ln2_nT1*n_t2_clones   # Data S1 Reactions row 242: null -> V_LN_Ln2.aT2
    r243 <- k_t1_act*H_mAPC_other*H_P3_other*x_V_LN_Ln2_nT1   # Data S1 Reactions row 243: V_LN_Ln2.nT1 -> null
    r244 <- k_t1_act*H_mAPC_other*H_P3_other*x_V_LN_Ln2_nT1*n_t3_clones   # Data S1 Reactions row 244: null -> V_LN_Ln2.aT3
    r245 <- k_t1_act*H_mAPC_other*H_P4_other*x_V_LN_Ln2_nT1   # Data S1 Reactions row 245: V_LN_Ln2.nT1 -> null
    r246 <- k_t1_act*H_mAPC_other*H_P4_other*x_V_LN_Ln2_nT1*n_t4_clones   # Data S1 Reactions row 246: null -> V_LN_Ln2.aT4
    r247 <- k_t1_act*H_mAPC_other*H_P5_other*x_V_LN_Ln2_nT1   # Data S1 Reactions row 247: V_LN_Ln2.nT1 -> null
    r248 <- k_t1_act*H_mAPC_other*H_P5_other*x_V_LN_Ln2_nT1*n_t5_clones   # Data S1 Reactions row 248: null -> V_LN_Ln2.aT5
    r249 <- k_t1_act*H_mAPC_other*H_P6_other*x_V_LN_Ln2_nT1   # Data S1 Reactions row 249: V_LN_Ln2.nT1 -> null
    r250 <- k_t1_act*H_mAPC_other*H_P6_other*x_V_LN_Ln2_nT1*n_t6_clones   # Data S1 Reactions row 250: null -> V_LN_Ln2.aT6
    r251 <- k_t1_act*H_mAPC_other*H_P7_other*x_V_LN_Ln2_nT1   # Data S1 Reactions row 251: V_LN_Ln2.nT1 -> null
    r252 <- k_t1_act*H_mAPC_other*H_P7_other*x_V_LN_Ln2_nT1*n_t7_clones   # Data S1 Reactions row 252: null -> V_LN_Ln2.aT7
    r253 <- k_t1_act*H_mAPC_other*H_P8_other*x_V_LN_Ln2_nT1   # Data S1 Reactions row 253: V_LN_Ln2.nT1 -> null
    r254 <- k_t1_act*H_mAPC_other*H_P8_other*x_V_LN_Ln2_nT1*n_t8_clones   # Data S1 Reactions row 254: null -> V_LN_Ln2.aT8
    r255 <- k_nt1_pro/div_t1*x_V_LN_nT1/(km_nt1_pro/div_t1+x_V_LN_nT1)   # Data S1 Reactions row 255: null -> V_LN.nT1
    r256 <- k_nt1_death*x_V_LN_nT1   # Data S1 Reactions row 256: V_LN.nT1 -> null
    r257 <- k_naive_t1_lymph_node_in*x_V_C_nT1   # Data S1 Reactions row 257: V_C.nT1 -> V_LN.nT1
    r258 <- k_naive_t1_lymph_node_out*x_V_LN_nT1   # Data S1 Reactions row 258: V_LN.nT1 -> V_C.nT1
    r259 <- k_t1_pro/N_aT*x_V_LN_aT1   # Data S1 Reactions row 259: V_LN.aT1 -> null
    r260 <- k_t1_pro/N_aT*2^N_aT*x_V_LN_aT1   # Data S1 Reactions row 260: null -> V_LN.T1
    r261 <- k_t1_death*x_V_LN_T1   # Data S1 Reactions row 261: V_LN.T1 -> null
    r262 <- k_t1_lymph_node_out*x_V_LN_T1   # Data S1 Reactions row 262: V_LN.T1 -> V_C.T1
    r263 <- k_t1_pro/N_aT*x_V_LN_aT2   # Data S1 Reactions row 263: V_LN.aT2 -> null
    r264 <- k_t1_pro/N_aT*2^N_aT*x_V_LN_aT2   # Data S1 Reactions row 264: null -> V_LN.T2
    r265 <- k_t1_death*x_V_LN_T2   # Data S1 Reactions row 265: V_LN.T2 -> null
    r266 <- k_t1_lymph_node_out*x_V_LN_T2   # Data S1 Reactions row 266: V_LN.T2 -> V_C.T2
    r267 <- k_t1_pro/N_aT*x_V_LN_aT3   # Data S1 Reactions row 267: V_LN.aT3 -> null
    r268 <- k_t1_pro/N_aT*2^N_aT*x_V_LN_aT3   # Data S1 Reactions row 268: null -> V_LN.T3
    r269 <- k_t1_death*x_V_LN_T3   # Data S1 Reactions row 269: V_LN.T3 -> null
    r270 <- k_t1_lymph_node_out*x_V_LN_T3   # Data S1 Reactions row 270: V_LN.T3 -> V_C.T3
    r271 <- k_t1_pro/N_aT*x_V_LN_aT4   # Data S1 Reactions row 271: V_LN.aT4 -> null
    r272 <- k_t1_pro/N_aT*2^N_aT*x_V_LN_aT4   # Data S1 Reactions row 272: null -> V_LN.T4
    r273 <- k_t1_death*x_V_LN_T4   # Data S1 Reactions row 273: V_LN.T4 -> null
    r274 <- k_t1_lymph_node_out*x_V_LN_T4   # Data S1 Reactions row 274: V_LN.T4 -> V_C.T4
    r275 <- k_t1_pro/N_aT*x_V_LN_aT5   # Data S1 Reactions row 275: V_LN.aT5 -> null
    r276 <- k_t1_pro/N_aT*2^N_aT*x_V_LN_aT5   # Data S1 Reactions row 276: null -> V_LN.T5
    r277 <- k_t1_death*x_V_LN_T5   # Data S1 Reactions row 277: V_LN.T5 -> null
    r278 <- k_t1_lymph_node_out*x_V_LN_T5   # Data S1 Reactions row 278: V_LN.T5 -> V_C.T5
    r279 <- k_t1_pro/N_aT*x_V_LN_aT6   # Data S1 Reactions row 279: V_LN.aT6 -> null
    r280 <- k_t1_pro/N_aT*2^N_aT*x_V_LN_aT6   # Data S1 Reactions row 280: null -> V_LN.T6
    r281 <- k_t1_death*x_V_LN_T6   # Data S1 Reactions row 281: V_LN.T6 -> null
    r282 <- k_t1_lymph_node_out*x_V_LN_T6   # Data S1 Reactions row 282: V_LN.T6 -> V_C.T6
    r283 <- k_t1_pro/N_aT*x_V_LN_aT7   # Data S1 Reactions row 283: V_LN.aT7 -> null
    r284 <- k_t1_pro/N_aT*2^N_aT*x_V_LN_aT7   # Data S1 Reactions row 284: null -> V_LN.T7
    r285 <- k_t1_death*x_V_LN_T7   # Data S1 Reactions row 285: V_LN.T7 -> null
    r286 <- k_t1_lymph_node_out*x_V_LN_T7   # Data S1 Reactions row 286: V_LN.T7 -> V_C.T7
    r287 <- k_t1_pro/N_aT*x_V_LN_aT8   # Data S1 Reactions row 287: V_LN.aT8 -> null
    r288 <- k_t1_pro/N_aT*2^N_aT*x_V_LN_aT8   # Data S1 Reactions row 288: null -> V_LN.T8
    r289 <- k_t1_death*x_V_LN_T8   # Data S1 Reactions row 289: V_LN.T8 -> null
    r290 <- k_t1_lymph_node_out*x_V_LN_T8   # Data S1 Reactions row 290: V_LN.T8 -> V_C.T8
    r291 <- k_il2_sec*x_V_LN_aT1   # Data S1 Reactions row 291: null -> V_LN.IL2
    r292 <- k_il2_sec*x_V_LN_aT2   # Data S1 Reactions row 292: null -> V_LN.IL2
    r293 <- k_il2_sec*x_V_LN_aT3   # Data S1 Reactions row 293: null -> V_LN.IL2
    r294 <- k_il2_sec*x_V_LN_aT4   # Data S1 Reactions row 294: null -> V_LN.IL2
    r295 <- k_il2_sec*x_V_LN_aT5   # Data S1 Reactions row 295: null -> V_LN.IL2
    r296 <- k_il2_sec*x_V_LN_aT6   # Data S1 Reactions row 296: null -> V_LN.IL2
    r297 <- k_il2_sec*x_V_LN_aT7   # Data S1 Reactions row 297: null -> V_LN.IL2
    r298 <- k_il2_sec*x_V_LN_aT8   # Data S1 Reactions row 298: null -> V_LN.IL2
    r299 <- k_nt1_pro/div_t1*x_V_LN_Ln1_nT1/(km_nt1_pro/div_t1+x_V_LN_Ln1_nT1)   # Data S1 Reactions row 299: null -> V_LN_Ln1.nT1
    r300 <- k_nt1_death*x_V_LN_Ln1_nT1   # Data S1 Reactions row 300: V_LN_Ln1.nT1 -> null
    r301 <- k_naive_t1_lymph_node_in*x_V_C_nT1   # Data S1 Reactions row 301: V_C.nT1 -> V_LN_Ln1.nT1
    r302 <- k_naive_t1_lymph_node_out*x_V_LN_Ln1_nT1   # Data S1 Reactions row 302: V_LN_Ln1.nT1 -> V_C.nT1
    r303 <- k_t1_pro/N_aT_Ln1*x_V_LN_Ln1_aT1   # Data S1 Reactions row 303: V_LN_Ln1.aT1 -> null
    r304 <- k_t1_pro/N_aT_Ln1*2^N_aT_Ln1*x_V_LN_Ln1_aT1   # Data S1 Reactions row 304: null -> V_LN_Ln1.T1
    r305 <- k_t1_death*x_V_LN_Ln1_T1   # Data S1 Reactions row 305: V_LN_Ln1.T1 -> null
    r306 <- k_t1_lymph_node_out*x_V_LN_Ln1_T1   # Data S1 Reactions row 306: V_LN_Ln1.T1 -> V_C.T1
    r307 <- k_t1_pro/N_aT_Ln1*x_V_LN_Ln1_aT2   # Data S1 Reactions row 307: V_LN_Ln1.aT2 -> null
    r308 <- k_t1_pro/N_aT_Ln1*2^N_aT_Ln1*x_V_LN_Ln1_aT2   # Data S1 Reactions row 308: null -> V_LN_Ln1.T2
    r309 <- k_t1_death*x_V_LN_Ln1_T2   # Data S1 Reactions row 309: V_LN_Ln1.T2 -> null
    r310 <- k_t1_lymph_node_out*x_V_LN_Ln1_T2   # Data S1 Reactions row 310: V_LN_Ln1.T2 -> V_C.T2
    r311 <- k_t1_pro/N_aT_Ln1*x_V_LN_Ln1_aT3   # Data S1 Reactions row 311: V_LN_Ln1.aT3 -> null
    r312 <- k_t1_pro/N_aT_Ln1*2^N_aT_Ln1*x_V_LN_Ln1_aT3   # Data S1 Reactions row 312: null -> V_LN_Ln1.T3
    r313 <- k_t1_death*x_V_LN_Ln1_T3   # Data S1 Reactions row 313: V_LN_Ln1.T3 -> null
    r314 <- k_t1_lymph_node_out*x_V_LN_Ln1_T3   # Data S1 Reactions row 314: V_LN_Ln1.T3 -> V_C.T3
    r315 <- k_t1_pro/N_aT_Ln1*x_V_LN_Ln1_aT4   # Data S1 Reactions row 315: V_LN_Ln1.aT4 -> null
    r316 <- k_t1_pro/N_aT_Ln1*2^N_aT_Ln1*x_V_LN_Ln1_aT4   # Data S1 Reactions row 316: null -> V_LN_Ln1.T4
    r317 <- k_t1_death*x_V_LN_Ln1_T4   # Data S1 Reactions row 317: V_LN_Ln1.T4 -> null
    r318 <- k_t1_lymph_node_out*x_V_LN_Ln1_T4   # Data S1 Reactions row 318: V_LN_Ln1.T4 -> V_C.T4
    r319 <- k_t1_pro/N_aT_Ln1*x_V_LN_Ln1_aT5   # Data S1 Reactions row 319: V_LN_Ln1.aT5 -> null
    r320 <- k_t1_pro/N_aT_Ln1*2^N_aT_Ln1*x_V_LN_Ln1_aT5   # Data S1 Reactions row 320: null -> V_LN_Ln1.T5
    r321 <- k_t1_death*x_V_LN_Ln1_T5   # Data S1 Reactions row 321: V_LN_Ln1.T5 -> null
    r322 <- k_t1_lymph_node_out*x_V_LN_Ln1_T5   # Data S1 Reactions row 322: V_LN_Ln1.T5 -> V_C.T5
    r323 <- k_t1_pro/N_aT_Ln1*x_V_LN_Ln1_aT6   # Data S1 Reactions row 323: V_LN_Ln1.aT6 -> null
    r324 <- k_t1_pro/N_aT_Ln1*2^N_aT_Ln1*x_V_LN_Ln1_aT6   # Data S1 Reactions row 324: null -> V_LN_Ln1.T6
    r325 <- k_t1_death*x_V_LN_Ln1_T6   # Data S1 Reactions row 325: V_LN_Ln1.T6 -> null
    r326 <- k_t1_lymph_node_out*x_V_LN_Ln1_T6   # Data S1 Reactions row 326: V_LN_Ln1.T6 -> V_C.T6
    r327 <- k_t1_pro/N_aT_Ln1*x_V_LN_Ln1_aT7   # Data S1 Reactions row 327: V_LN_Ln1.aT7 -> null
    r328 <- k_t1_pro/N_aT_Ln1*2^N_aT_Ln1*x_V_LN_Ln1_aT7   # Data S1 Reactions row 328: null -> V_LN_Ln1.T7
    r329 <- k_t1_death*x_V_LN_Ln1_T7   # Data S1 Reactions row 329: V_LN_Ln1.T7 -> null
    r330 <- k_t1_lymph_node_out*x_V_LN_Ln1_T7   # Data S1 Reactions row 330: V_LN_Ln1.T7 -> V_C.T7
    r331 <- k_t1_pro/N_aT_Ln1*x_V_LN_Ln1_aT8   # Data S1 Reactions row 331: V_LN_Ln1.aT8 -> null
    r332 <- k_t1_pro/N_aT_Ln1*2^N_aT_Ln1*x_V_LN_Ln1_aT8   # Data S1 Reactions row 332: null -> V_LN_Ln1.T8
    r333 <- k_t1_death*x_V_LN_Ln1_T8   # Data S1 Reactions row 333: V_LN_Ln1.T8 -> null
    r334 <- k_t1_lymph_node_out*x_V_LN_Ln1_T8   # Data S1 Reactions row 334: V_LN_Ln1.T8 -> V_C.T8
    r335 <- k_il2_sec*x_V_LN_Ln1_aT1   # Data S1 Reactions row 335: null -> V_LN_Ln1.IL2
    r336 <- k_il2_sec*x_V_LN_Ln1_aT2   # Data S1 Reactions row 336: null -> V_LN_Ln1.IL2
    r337 <- k_il2_sec*x_V_LN_Ln1_aT3   # Data S1 Reactions row 337: null -> V_LN_Ln1.IL2
    r338 <- k_il2_sec*x_V_LN_Ln1_aT4   # Data S1 Reactions row 338: null -> V_LN_Ln1.IL2
    r339 <- k_il2_sec*x_V_LN_Ln1_aT5   # Data S1 Reactions row 339: null -> V_LN_Ln1.IL2
    r340 <- k_il2_sec*x_V_LN_Ln1_aT6   # Data S1 Reactions row 340: null -> V_LN_Ln1.IL2
    r341 <- k_il2_sec*x_V_LN_Ln1_aT7   # Data S1 Reactions row 341: null -> V_LN_Ln1.IL2
    r342 <- k_il2_sec*x_V_LN_Ln1_aT8   # Data S1 Reactions row 342: null -> V_LN_Ln1.IL2
    r343 <- k_nt1_pro/div_t1*x_V_LN_Ln2_nT1/(km_nt1_pro/div_t1+x_V_LN_Ln2_nT1)   # Data S1 Reactions row 343: null -> V_LN_Ln2.nT1
    r344 <- k_nt1_death*x_V_LN_Ln2_nT1   # Data S1 Reactions row 344: V_LN_Ln2.nT1 -> null
    r345 <- k_naive_t1_lymph_node_in*x_V_C_nT1   # Data S1 Reactions row 345: V_C.nT1 -> V_LN_Ln2.nT1
    r346 <- k_naive_t1_lymph_node_out*x_V_LN_Ln2_nT1   # Data S1 Reactions row 346: V_LN_Ln2.nT1 -> V_C.nT1
    r347 <- k_t1_pro/N_aT_Ln2*x_V_LN_Ln2_aT1   # Data S1 Reactions row 347: V_LN_Ln2.aT1 -> null
    r348 <- k_t1_pro/N_aT_Ln2*2^N_aT_Ln2*x_V_LN_Ln2_aT1   # Data S1 Reactions row 348: null -> V_LN_Ln2.T1
    r349 <- k_t1_death*x_V_LN_Ln2_T1   # Data S1 Reactions row 349: V_LN_Ln2.T1 -> null
    r350 <- k_t1_lymph_node_out*x_V_LN_Ln2_T1   # Data S1 Reactions row 350: V_LN_Ln2.T1 -> V_C.T1
    r351 <- k_t1_pro/N_aT_Ln2*x_V_LN_Ln2_aT2   # Data S1 Reactions row 351: V_LN_Ln2.aT2 -> null
    r352 <- k_t1_pro/N_aT_Ln2*2^N_aT_Ln2*x_V_LN_Ln2_aT2   # Data S1 Reactions row 352: null -> V_LN_Ln2.T2
    r353 <- k_t1_death*x_V_LN_Ln2_T2   # Data S1 Reactions row 353: V_LN_Ln2.T2 -> null
    r354 <- k_t1_lymph_node_out*x_V_LN_Ln2_T2   # Data S1 Reactions row 354: V_LN_Ln2.T2 -> V_C.T2
    r355 <- k_t1_pro/N_aT_Ln2*x_V_LN_Ln2_aT3   # Data S1 Reactions row 355: V_LN_Ln2.aT3 -> null
    r356 <- k_t1_pro/N_aT_Ln2*2^N_aT_Ln2*x_V_LN_Ln2_aT3   # Data S1 Reactions row 356: null -> V_LN_Ln2.T3
    r357 <- k_t1_death*x_V_LN_Ln2_T3   # Data S1 Reactions row 357: V_LN_Ln2.T3 -> null
    r358 <- k_t1_lymph_node_out*x_V_LN_Ln2_T3   # Data S1 Reactions row 358: V_LN_Ln2.T3 -> V_C.T3
    r359 <- k_t1_pro/N_aT_Ln2*x_V_LN_Ln2_aT4   # Data S1 Reactions row 359: V_LN_Ln2.aT4 -> null
    r360 <- k_t1_pro/N_aT_Ln2*2^N_aT_Ln2*x_V_LN_Ln2_aT4   # Data S1 Reactions row 360: null -> V_LN_Ln2.T4
    r361 <- k_t1_death*x_V_LN_Ln2_T4   # Data S1 Reactions row 361: V_LN_Ln2.T4 -> null
    r362 <- k_t1_lymph_node_out*x_V_LN_Ln2_T4   # Data S1 Reactions row 362: V_LN_Ln2.T4 -> V_C.T4
    r363 <- k_t1_pro/N_aT_Ln2*x_V_LN_Ln2_aT5   # Data S1 Reactions row 363: V_LN_Ln2.aT5 -> null
    r364 <- k_t1_pro/N_aT_Ln2*2^N_aT_Ln2*x_V_LN_Ln2_aT5   # Data S1 Reactions row 364: null -> V_LN_Ln2.T5
    r365 <- k_t1_death*x_V_LN_Ln2_T5   # Data S1 Reactions row 365: V_LN_Ln2.T5 -> null
    r366 <- k_t1_lymph_node_out*x_V_LN_Ln2_T5   # Data S1 Reactions row 366: V_LN_Ln2.T5 -> V_C.T5
    r367 <- k_t1_pro/N_aT_Ln2*x_V_LN_Ln2_aT6   # Data S1 Reactions row 367: V_LN_Ln2.aT6 -> null
    r368 <- k_t1_pro/N_aT_Ln2*2^N_aT_Ln2*x_V_LN_Ln2_aT6   # Data S1 Reactions row 368: null -> V_LN_Ln2.T6
    r369 <- k_t1_death*x_V_LN_Ln2_T6   # Data S1 Reactions row 369: V_LN_Ln2.T6 -> null
    r370 <- k_t1_lymph_node_out*x_V_LN_Ln2_T6   # Data S1 Reactions row 370: V_LN_Ln2.T6 -> V_C.T6
    r371 <- k_t1_pro/N_aT_Ln2*x_V_LN_Ln2_aT7   # Data S1 Reactions row 371: V_LN_Ln2.aT7 -> null
    r372 <- k_t1_pro/N_aT_Ln2*2^N_aT_Ln2*x_V_LN_Ln2_aT7   # Data S1 Reactions row 372: null -> V_LN_Ln2.T7
    r373 <- k_t1_death*x_V_LN_Ln2_T7   # Data S1 Reactions row 373: V_LN_Ln2.T7 -> null
    r374 <- k_t1_lymph_node_out*x_V_LN_Ln2_T7   # Data S1 Reactions row 374: V_LN_Ln2.T7 -> V_C.T7
    r375 <- k_t1_pro/N_aT_Ln2*x_V_LN_Ln2_aT8   # Data S1 Reactions row 375: V_LN_Ln2.aT8 -> null
    r376 <- k_t1_pro/N_aT_Ln2*2^N_aT_Ln2*x_V_LN_Ln2_aT8   # Data S1 Reactions row 376: null -> V_LN_Ln2.T8
    r377 <- k_t1_death*x_V_LN_Ln2_T8   # Data S1 Reactions row 377: V_LN_Ln2.T8 -> null
    r378 <- k_t1_lymph_node_out*x_V_LN_Ln2_T8   # Data S1 Reactions row 378: V_LN_Ln2.T8 -> V_C.T8
    r379 <- k_il2_sec*x_V_LN_Ln2_aT1   # Data S1 Reactions row 379: null -> V_LN_Ln2.IL2
    r380 <- k_il2_sec*x_V_LN_Ln2_aT2   # Data S1 Reactions row 380: null -> V_LN_Ln2.IL2
    r381 <- k_il2_sec*x_V_LN_Ln2_aT3   # Data S1 Reactions row 381: null -> V_LN_Ln2.IL2
    r382 <- k_il2_sec*x_V_LN_Ln2_aT4   # Data S1 Reactions row 382: null -> V_LN_Ln2.IL2
    r383 <- k_il2_sec*x_V_LN_Ln2_aT5   # Data S1 Reactions row 383: null -> V_LN_Ln2.IL2
    r384 <- k_il2_sec*x_V_LN_Ln2_aT6   # Data S1 Reactions row 384: null -> V_LN_Ln2.IL2
    r385 <- k_il2_sec*x_V_LN_Ln2_aT7   # Data S1 Reactions row 385: null -> V_LN_Ln2.IL2
    r386 <- k_il2_sec*x_V_LN_Ln2_aT8   # Data S1 Reactions row 386: null -> V_LN_Ln2.IL2
    r387 <- k_t1_death*x_V_T_T1   # Data S1 Reactions row 387: V_T.T1 -> V_T.T1_exh
    r388 <- k_cell_clear*x_V_T_T1*(a_Kc_rec/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 388: V_T.T1 -> V_T.T1_exh
    r389 <- k_treg*x_V_T_T1*Tregs_/(x_V_T_T1+Tregs_+a_cell)*H_IL10   # Data S1 Reactions row 389: V_T.T1 -> V_T.T1_exh
    r390 <- kdeath_tcell_exhaustion*x_V_T_T1*C_total/(C_total+x_V_T_T1+a_cell)*H_PD1_C1   # Data S1 Reactions row 390: V_T.T1 -> V_T.T1_exh
    r391 <- q_T1_T_in*vol_V_T*x_V_C_T1*(C_total^2/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 391: V_C.T1 -> V_T.T1
    r392 <- k_t1_death*x_V_T_T2   # Data S1 Reactions row 392: V_T.T2 -> V_T.T1_exh
    r393 <- k_cell_clear*x_V_T_T2*(a_Kc_rec/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 393: V_T.T2 -> V_T.T1_exh
    r394 <- k_treg*x_V_T_T2*Tregs_/(x_V_T_T2+Tregs_+a_cell)   # Data S1 Reactions row 394: V_T.T2 -> V_T.T1_exh
    r395 <- kdeath_tcell_exhaustion*x_V_T_T2*C_total/(C_total+x_V_T_T2+a_cell)*H_PD1_C1   # Data S1 Reactions row 395: V_T.T2 -> V_T.T1_exh
    r396 <- q_T1_T_in*vol_V_T*x_V_C_T2*(C_total^2/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 396: V_C.T2 -> V_T.T2
    r397 <- k_t1_death*x_V_T_T3   # Data S1 Reactions row 397: V_T.T3 -> V_T.T1_exh
    r398 <- k_cell_clear*x_V_T_T3*(a_Kc_rec/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 398: V_T.T3 -> V_T.T1_exh
    r399 <- k_treg*x_V_T_T3*Tregs_/(x_V_T_T3+Tregs_+a_cell)   # Data S1 Reactions row 399: V_T.T3 -> V_T.T1_exh
    r400 <- kdeath_tcell_exhaustion*x_V_T_T3*C_total/(C_total+x_V_T_T3+a_cell)*H_PD1_C1   # Data S1 Reactions row 400: V_T.T3 -> V_T.T1_exh
    r401 <- q_T1_T_in*vol_V_T*x_V_C_T3*(C_total^2/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 401: V_C.T3 -> V_T.T3
    r402 <- k_t1_death*x_V_T_T4   # Data S1 Reactions row 402: V_T.T4 -> V_T.T1_exh
    r403 <- k_cell_clear*x_V_T_T4*(a_Kc_rec/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 403: V_T.T4 -> V_T.T1_exh
    r404 <- k_treg*x_V_T_T4*Tregs_/(x_V_T_T4+Tregs_+a_cell)   # Data S1 Reactions row 404: V_T.T4 -> V_T.T1_exh
    r405 <- kdeath_tcell_exhaustion*x_V_T_T4*C_total/(C_total+x_V_T_T4+a_cell)*H_PD1_C1   # Data S1 Reactions row 405: V_T.T4 -> V_T.T1_exh
    r406 <- q_T1_T_in*vol_V_T*x_V_C_T4*(C_total^2/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 406: V_C.T4 -> V_T.T4
    r407 <- k_t1_death*x_V_T_T5   # Data S1 Reactions row 407: V_T.T5 -> V_T.T1_exh
    r408 <- k_cell_clear*x_V_T_T5*(a_Kc_rec/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 408: V_T.T5 -> V_T.T1_exh
    r409 <- k_treg*x_V_T_T5*Tregs_/(x_V_T_T5+Tregs_+a_cell)   # Data S1 Reactions row 409: V_T.T5 -> V_T.T1_exh
    r410 <- kdeath_tcell_exhaustion*x_V_T_T5*C_total/(C_total+x_V_T_T5+a_cell)*H_PD1_C1   # Data S1 Reactions row 410: V_T.T5 -> V_T.T1_exh
    r411 <- q_T1_T_in*vol_V_T*x_V_C_T5*(C_total^2/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 411: V_C.T5 -> V_T.T5
    r412 <- k_t1_death*x_V_T_T6   # Data S1 Reactions row 412: V_T.T6 -> V_T.T1_exh
    r413 <- k_cell_clear*x_V_T_T6*(a_Kc_rec/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 413: V_T.T6 -> V_T.T1_exh
    r414 <- k_treg*x_V_T_T6*Tregs_/(x_V_T_T6+Tregs_+a_cell)   # Data S1 Reactions row 414: V_T.T6 -> V_T.T1_exh
    r415 <- kdeath_tcell_exhaustion*x_V_T_T6*C_total/(C_total+x_V_T_T6+a_cell)*H_PD1_C1   # Data S1 Reactions row 415: V_T.T6 -> V_T.T1_exh
    r416 <- q_T1_T_in*vol_V_T*x_V_C_T6*(C_total^2/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 416: V_C.T6 -> V_T.T6
    r417 <- k_t1_death*x_V_T_T7   # Data S1 Reactions row 417: V_T.T7 -> V_T.T1_exh
    r418 <- k_cell_clear*x_V_T_T7*(a_Kc_rec/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 418: V_T.T7 -> V_T.T1_exh
    r419 <- k_treg*x_V_T_T7*Tregs_/(x_V_T_T7+Tregs_+a_cell)   # Data S1 Reactions row 419: V_T.T7 -> V_T.T1_exh
    r420 <- kdeath_tcell_exhaustion*x_V_T_T7*C_total/(C_total+x_V_T_T7+a_cell)*H_PD1_C1   # Data S1 Reactions row 420: V_T.T7 -> V_T.T1_exh
    r421 <- q_T1_T_in*vol_V_T*x_V_C_T7*(C_total^2/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 421: V_C.T7 -> V_T.T7
    r422 <- k_t1_death*x_V_T_T8   # Data S1 Reactions row 422: V_T.T8 -> V_T.T1_exh
    r423 <- k_cell_clear*x_V_T_T8*(a_Kc_rec/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 423: V_T.T8 -> V_T.T1_exh
    r424 <- k_treg*x_V_T_T8*Tregs_/(x_V_T_T8+Tregs_+a_cell)   # Data S1 Reactions row 424: V_T.T8 -> V_T.T1_exh
    r425 <- kdeath_tcell_exhaustion*x_V_T_T8*C_total/(C_total+x_V_T_T8+a_cell)*H_PD1_C1   # Data S1 Reactions row 425: V_T.T8 -> V_T.T1_exh
    r426 <- q_T1_T_in*vol_V_T*x_V_C_T8*(C_total^2/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 426: V_C.T8 -> V_T.T8
    r427 <- k_t1_death*x_V_T_Ln1_T1   # Data S1 Reactions row 427: V_T_Ln1.T1 -> V_T_Ln1.T1_exh
    r428 <- k_cell_clear*x_V_T_Ln1_T1*(a_Kc_rec/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 428: V_T_Ln1.T1 -> V_T_Ln1.T1_exh
    r429 <- k_treg*x_V_T_Ln1_T1*Tregs__Ln1/(x_V_T_Ln1_T1+Tregs__Ln1+a_cell)*H_IL10_Ln1   # Data S1 Reactions row 429: V_T_Ln1.T1 -> V_T_Ln1.T1_exh
    r430 <- kdeath_tcell_exhaustion*x_V_T_Ln1_T1*C_Ln1_total/(C_Ln1_total+x_V_T_Ln1_T1+a_cell)*H_PD1_C1_Ln1   # Data S1 Reactions row 430: V_T_Ln1.T1 -> V_T_Ln1.T1_exh
    r431 <- q_T1_T_in_Ln1*vol_V_T_Ln1*x_V_C_T1*(C_Ln1_total^2/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 431: V_C.T1 -> V_T_Ln1.T1
    r432 <- k_t1_death*x_V_T_Ln1_T2   # Data S1 Reactions row 432: V_T_Ln1.T2 -> V_T_Ln1.T1_exh
    r433 <- k_cell_clear*x_V_T_Ln1_T2*(a_Kc_rec/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 433: V_T_Ln1.T2 -> V_T_Ln1.T1_exh
    r434 <- k_treg*x_V_T_Ln1_T2*Tregs__Ln1/(x_V_T_Ln1_T2+Tregs__Ln1+a_cell)   # Data S1 Reactions row 434: V_T_Ln1.T2 -> V_T_Ln1.T1_exh
    r435 <- kdeath_tcell_exhaustion*x_V_T_Ln1_T2*C_Ln1_total/(C_Ln1_total+x_V_T_Ln1_T2+a_cell)*H_PD1_C1_Ln1   # Data S1 Reactions row 435: V_T_Ln1.T2 -> V_T_Ln1.T1_exh
    r436 <- q_T1_T_in_Ln1*vol_V_T_Ln1*x_V_C_T2*(C_Ln1_total^2/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 436: V_C.T2 -> V_T_Ln1.T2
    r437 <- k_t1_death*x_V_T_Ln1_T3   # Data S1 Reactions row 437: V_T_Ln1.T3 -> V_T_Ln1.T1_exh
    r438 <- k_cell_clear*x_V_T_Ln1_T3*(a_Kc_rec/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 438: V_T_Ln1.T3 -> V_T_Ln1.T1_exh
    r439 <- k_treg*x_V_T_Ln1_T3*Tregs__Ln1/(x_V_T_Ln1_T3+Tregs__Ln1+a_cell)   # Data S1 Reactions row 439: V_T_Ln1.T3 -> V_T_Ln1.T1_exh
    r440 <- kdeath_tcell_exhaustion*x_V_T_Ln1_T3*C_Ln1_total/(C_Ln1_total+x_V_T_Ln1_T3+a_cell)*H_PD1_C1_Ln1   # Data S1 Reactions row 440: V_T_Ln1.T3 -> V_T_Ln1.T1_exh
    r441 <- q_T1_T_in_Ln1*vol_V_T_Ln1*x_V_C_T3*(C_Ln1_total^2/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 441: V_C.T3 -> V_T_Ln1.T3
    r442 <- k_t1_death*x_V_T_Ln1_T4   # Data S1 Reactions row 442: V_T_Ln1.T4 -> V_T_Ln1.T1_exh
    r443 <- k_cell_clear*x_V_T_Ln1_T4*(a_Kc_rec/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 443: V_T_Ln1.T4 -> V_T_Ln1.T1_exh
    r444 <- k_treg*x_V_T_Ln1_T4*Tregs__Ln1/(x_V_T_Ln1_T4+Tregs__Ln1+a_cell)   # Data S1 Reactions row 444: V_T_Ln1.T4 -> V_T_Ln1.T1_exh
    r445 <- kdeath_tcell_exhaustion*x_V_T_Ln1_T4*C_Ln1_total/(C_Ln1_total+x_V_T_Ln1_T4+a_cell)*H_PD1_C1_Ln1   # Data S1 Reactions row 445: V_T_Ln1.T4 -> V_T_Ln1.T1_exh
    r446 <- q_T1_T_in_Ln1*vol_V_T_Ln1*x_V_C_T4*(C_Ln1_total^2/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 446: V_C.T4 -> V_T_Ln1.T4
    r447 <- k_t1_death*x_V_T_Ln1_T5   # Data S1 Reactions row 447: V_T_Ln1.T5 -> V_T_Ln1.T1_exh
    r448 <- k_cell_clear*x_V_T_Ln1_T5*(a_Kc_rec/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 448: V_T_Ln1.T5 -> V_T_Ln1.T1_exh
    r449 <- k_treg*x_V_T_Ln1_T5*Tregs__Ln1/(x_V_T_Ln1_T5+Tregs__Ln1+a_cell)   # Data S1 Reactions row 449: V_T_Ln1.T5 -> V_T_Ln1.T1_exh
    r450 <- kdeath_tcell_exhaustion*x_V_T_Ln1_T5*C_Ln1_total/(C_Ln1_total+x_V_T_Ln1_T5+a_cell)*H_PD1_C1_Ln1   # Data S1 Reactions row 450: V_T_Ln1.T5 -> V_T_Ln1.T1_exh
    r451 <- q_T1_T_in_Ln1*vol_V_T_Ln1*x_V_C_T5*(C_Ln1_total^2/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 451: V_C.T5 -> V_T_Ln1.T5
    r452 <- k_t1_death*x_V_T_Ln1_T6   # Data S1 Reactions row 452: V_T_Ln1.T6 -> V_T_Ln1.T1_exh
    r453 <- k_cell_clear*x_V_T_Ln1_T6*(a_Kc_rec/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 453: V_T_Ln1.T6 -> V_T_Ln1.T1_exh
    r454 <- k_treg*x_V_T_Ln1_T6*Tregs__Ln1/(x_V_T_Ln1_T6+Tregs__Ln1+a_cell)   # Data S1 Reactions row 454: V_T_Ln1.T6 -> V_T_Ln1.T1_exh
    r455 <- kdeath_tcell_exhaustion*x_V_T_Ln1_T6*C_Ln1_total/(C_Ln1_total+x_V_T_Ln1_T6+a_cell)*H_PD1_C1_Ln1   # Data S1 Reactions row 455: V_T_Ln1.T6 -> V_T_Ln1.T1_exh
    r456 <- q_T1_T_in_Ln1*vol_V_T_Ln1*x_V_C_T6*(C_Ln1_total^2/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 456: V_C.T6 -> V_T_Ln1.T6
    r457 <- k_t1_death*x_V_T_Ln1_T7   # Data S1 Reactions row 457: V_T_Ln1.T7 -> V_T_Ln1.T1_exh
    r458 <- k_cell_clear*x_V_T_Ln1_T7*(a_Kc_rec/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 458: V_T_Ln1.T7 -> V_T_Ln1.T1_exh
    r459 <- k_treg*x_V_T_Ln1_T7*Tregs__Ln1/(x_V_T_Ln1_T7+Tregs__Ln1+a_cell)   # Data S1 Reactions row 459: V_T_Ln1.T7 -> V_T_Ln1.T1_exh
    r460 <- kdeath_tcell_exhaustion*x_V_T_Ln1_T7*C_Ln1_total/(C_Ln1_total+x_V_T_Ln1_T7+a_cell)*H_PD1_C1_Ln1   # Data S1 Reactions row 460: V_T_Ln1.T7 -> V_T_Ln1.T1_exh
    r461 <- q_T1_T_in_Ln1*vol_V_T_Ln1*x_V_C_T7*(C_Ln1_total^2/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 461: V_C.T7 -> V_T_Ln1.T7
    r462 <- k_t1_death*x_V_T_Ln1_T8   # Data S1 Reactions row 462: V_T_Ln1.T8 -> V_T_Ln1.T1_exh
    r463 <- k_cell_clear*x_V_T_Ln1_T8*(a_Kc_rec/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 463: V_T_Ln1.T8 -> V_T_Ln1.T1_exh
    r464 <- k_treg*x_V_T_Ln1_T8*Tregs__Ln1/(x_V_T_Ln1_T8+Tregs__Ln1+a_cell)   # Data S1 Reactions row 464: V_T_Ln1.T8 -> V_T_Ln1.T1_exh
    r465 <- kdeath_tcell_exhaustion*x_V_T_Ln1_T8*C_Ln1_total/(C_Ln1_total+x_V_T_Ln1_T8+a_cell)*H_PD1_C1_Ln1   # Data S1 Reactions row 465: V_T_Ln1.T8 -> V_T_Ln1.T1_exh
    r466 <- q_T1_T_in_Ln1*vol_V_T_Ln1*x_V_C_T8*(C_Ln1_total^2/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 466: V_C.T8 -> V_T_Ln1.T8
    r467 <- k_t1_death*x_V_T_Ln2_T1   # Data S1 Reactions row 467: V_T_Ln2.T1 -> V_T_Ln2.T1_exh
    r468 <- k_cell_clear*x_V_T_Ln2_T1*(a_Kc_rec/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 468: V_T_Ln2.T1 -> V_T_Ln2.T1_exh
    r469 <- k_treg*x_V_T_Ln2_T1*Tregs__Ln2/(x_V_T_Ln2_T1+Tregs__Ln2+a_cell)*H_IL10_Ln2   # Data S1 Reactions row 469: V_T_Ln2.T1 -> V_T_Ln2.T1_exh
    r470 <- kdeath_tcell_exhaustion*x_V_T_Ln2_T1*C_Ln2_total/(C_Ln2_total+x_V_T_Ln2_T1+a_cell)*H_PD1_C1_Ln2   # Data S1 Reactions row 470: V_T_Ln2.T1 -> V_T_Ln2.T1_exh
    r471 <- q_T1_T_in_Ln2*vol_V_T_Ln2*x_V_C_T1*(C_Ln2_total^2/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 471: V_C.T1 -> V_T_Ln2.T1
    r472 <- k_t1_death*x_V_T_Ln2_T2   # Data S1 Reactions row 472: V_T_Ln2.T2 -> V_T_Ln2.T1_exh
    r473 <- k_cell_clear*x_V_T_Ln2_T2*(a_Kc_rec/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 473: V_T_Ln2.T2 -> V_T_Ln2.T1_exh
    r474 <- k_treg*x_V_T_Ln2_T2*Tregs__Ln2/(x_V_T_Ln2_T2+Tregs__Ln2+a_cell)   # Data S1 Reactions row 474: V_T_Ln2.T2 -> V_T_Ln2.T1_exh
    r475 <- kdeath_tcell_exhaustion*x_V_T_Ln2_T2*C_Ln2_total/(C_Ln2_total+x_V_T_Ln2_T2+a_cell)*H_PD1_C1_Ln2   # Data S1 Reactions row 475: V_T_Ln2.T2 -> V_T_Ln2.T1_exh
    r476 <- q_T1_T_in_Ln2*vol_V_T_Ln2*x_V_C_T2*(C_Ln2_total^2/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 476: V_C.T2 -> V_T_Ln2.T2
    r477 <- k_t1_death*x_V_T_Ln2_T3   # Data S1 Reactions row 477: V_T_Ln2.T3 -> V_T_Ln2.T1_exh
    r478 <- k_cell_clear*x_V_T_Ln2_T3*(a_Kc_rec/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 478: V_T_Ln2.T3 -> V_T_Ln2.T1_exh
    r479 <- k_treg*x_V_T_Ln2_T3*Tregs__Ln2/(x_V_T_Ln2_T3+Tregs__Ln2+a_cell)   # Data S1 Reactions row 479: V_T_Ln2.T3 -> V_T_Ln2.T1_exh
    r480 <- kdeath_tcell_exhaustion*x_V_T_Ln2_T3*C_Ln2_total/(C_Ln2_total+x_V_T_Ln2_T3+a_cell)*H_PD1_C1_Ln2   # Data S1 Reactions row 480: V_T_Ln2.T3 -> V_T_Ln2.T1_exh
    r481 <- q_T1_T_in_Ln2*vol_V_T_Ln2*x_V_C_T3*(C_Ln2_total^2/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 481: V_C.T3 -> V_T_Ln2.T3
    r482 <- k_t1_death*x_V_T_Ln2_T4   # Data S1 Reactions row 482: V_T_Ln2.T4 -> V_T_Ln2.T1_exh
    r483 <- k_cell_clear*x_V_T_Ln2_T4*(a_Kc_rec/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 483: V_T_Ln2.T4 -> V_T_Ln2.T1_exh
    r484 <- k_treg*x_V_T_Ln2_T4*Tregs__Ln2/(x_V_T_Ln2_T4+Tregs__Ln2+a_cell)   # Data S1 Reactions row 484: V_T_Ln2.T4 -> V_T_Ln2.T1_exh
    r485 <- kdeath_tcell_exhaustion*x_V_T_Ln2_T4*C_Ln2_total/(C_Ln2_total+x_V_T_Ln2_T4+a_cell)*H_PD1_C1_Ln2   # Data S1 Reactions row 485: V_T_Ln2.T4 -> V_T_Ln2.T1_exh
    r486 <- q_T1_T_in_Ln2*vol_V_T_Ln2*x_V_C_T4*(C_Ln2_total^2/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 486: V_C.T4 -> V_T_Ln2.T4
    r487 <- k_t1_death*x_V_T_Ln2_T5   # Data S1 Reactions row 487: V_T_Ln2.T5 -> V_T_Ln2.T1_exh
    r488 <- k_cell_clear*x_V_T_Ln2_T5*(a_Kc_rec/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 488: V_T_Ln2.T5 -> V_T_Ln2.T1_exh
    r489 <- k_treg*x_V_T_Ln2_T5*Tregs__Ln2/(x_V_T_Ln2_T5+Tregs__Ln2+a_cell)   # Data S1 Reactions row 489: V_T_Ln2.T5 -> V_T_Ln2.T1_exh
    r490 <- kdeath_tcell_exhaustion*x_V_T_Ln2_T5*C_Ln2_total/(C_Ln2_total+x_V_T_Ln2_T5+a_cell)*H_PD1_C1_Ln2   # Data S1 Reactions row 490: V_T_Ln2.T5 -> V_T_Ln2.T1_exh
    r491 <- q_T1_T_in_Ln2*vol_V_T_Ln2*x_V_C_T5*(C_Ln2_total^2/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 491: V_C.T5 -> V_T_Ln2.T5
    r492 <- k_t1_death*x_V_T_Ln2_T6   # Data S1 Reactions row 492: V_T_Ln2.T6 -> V_T_Ln2.T1_exh
    r493 <- k_cell_clear*x_V_T_Ln2_T6*(a_Kc_rec/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 493: V_T_Ln2.T6 -> V_T_Ln2.T1_exh
    r494 <- k_treg*x_V_T_Ln2_T6*Tregs__Ln2/(x_V_T_Ln2_T6+Tregs__Ln2+a_cell)   # Data S1 Reactions row 494: V_T_Ln2.T6 -> V_T_Ln2.T1_exh
    r495 <- kdeath_tcell_exhaustion*x_V_T_Ln2_T6*C_Ln2_total/(C_Ln2_total+x_V_T_Ln2_T6+a_cell)*H_PD1_C1_Ln2   # Data S1 Reactions row 495: V_T_Ln2.T6 -> V_T_Ln2.T1_exh
    r496 <- q_T1_T_in_Ln2*vol_V_T_Ln2*x_V_C_T6*(C_Ln2_total^2/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 496: V_C.T6 -> V_T_Ln2.T6
    r497 <- k_t1_death*x_V_T_Ln2_T7   # Data S1 Reactions row 497: V_T_Ln2.T7 -> V_T_Ln2.T1_exh
    r498 <- k_cell_clear*x_V_T_Ln2_T7*(a_Kc_rec/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 498: V_T_Ln2.T7 -> V_T_Ln2.T1_exh
    r499 <- k_treg*x_V_T_Ln2_T7*Tregs__Ln2/(x_V_T_Ln2_T7+Tregs__Ln2+a_cell)   # Data S1 Reactions row 499: V_T_Ln2.T7 -> V_T_Ln2.T1_exh
    r500 <- kdeath_tcell_exhaustion*x_V_T_Ln2_T7*C_Ln2_total/(C_Ln2_total+x_V_T_Ln2_T7+a_cell)*H_PD1_C1_Ln2   # Data S1 Reactions row 500: V_T_Ln2.T7 -> V_T_Ln2.T1_exh
    r501 <- q_T1_T_in_Ln2*vol_V_T_Ln2*x_V_C_T7*(C_Ln2_total^2/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 501: V_C.T7 -> V_T_Ln2.T7
    r502 <- k_t1_death*x_V_T_Ln2_T8   # Data S1 Reactions row 502: V_T_Ln2.T8 -> V_T_Ln2.T1_exh
    r503 <- k_cell_clear*x_V_T_Ln2_T8*(a_Kc_rec/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 503: V_T_Ln2.T8 -> V_T_Ln2.T1_exh
    r504 <- k_treg*x_V_T_Ln2_T8*Tregs__Ln2/(x_V_T_Ln2_T8+Tregs__Ln2+a_cell)   # Data S1 Reactions row 504: V_T_Ln2.T8 -> V_T_Ln2.T1_exh
    r505 <- kdeath_tcell_exhaustion*x_V_T_Ln2_T8*C_Ln2_total/(C_Ln2_total+x_V_T_Ln2_T8+a_cell)*H_PD1_C1_Ln2   # Data S1 Reactions row 505: V_T_Ln2.T8 -> V_T_Ln2.T1_exh
    r506 <- q_T1_T_in_Ln2*vol_V_T_Ln2*x_V_C_T8*(C_Ln2_total^2/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 506: V_C.T8 -> V_T_Ln2.T8
    r507 <- k_t1_death*x_V_T_other_T1   # Data S1 Reactions row 507: V_T_other.T1 -> V_T_other.T1_exh
    r508 <- k_cell_clear*x_V_T_other_T1*(a_Kc_rec/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 508: V_T_other.T1 -> V_T_other.T1_exh
    r509 <- k_treg*x_V_T_other_T1*Tregs__other/(x_V_T_other_T1+Tregs__other+a_cell)*H_IL10_other   # Data S1 Reactions row 509: V_T_other.T1 -> V_T_other.T1_exh
    r510 <- kdeath_tcell_exhaustion*x_V_T_other_T1*C_other_total/(C_other_total+x_V_T_other_T1+a_cell)*H_PD1_C1_other   # Data S1 Reactions row 510: V_T_other.T1 -> V_T_other.T1_exh
    r511 <- q_T1_T_in_other*vol_V_T_other*x_V_C_T1*(C_other_total^2/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 511: V_C.T1 -> V_T_other.T1
    r512 <- k_t1_death*x_V_T_other_T2   # Data S1 Reactions row 512: V_T_other.T2 -> V_T_other.T1_exh
    r513 <- k_cell_clear*x_V_T_other_T2*(a_Kc_rec/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 513: V_T_other.T2 -> V_T_other.T1_exh
    r514 <- k_treg*x_V_T_other_T2*Tregs__other/(x_V_T_other_T2+Tregs__other+a_cell)   # Data S1 Reactions row 514: V_T_other.T2 -> V_T_other.T1_exh
    r515 <- kdeath_tcell_exhaustion*x_V_T_other_T2*C_other_total/(C_other_total+x_V_T_other_T2+a_cell)*H_PD1_C1_other   # Data S1 Reactions row 515: V_T_other.T2 -> V_T_other.T1_exh
    r516 <- q_T1_T_in_other*vol_V_T_other*x_V_C_T2*(C_other_total^2/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 516: V_C.T2 -> V_T_other.T2
    r517 <- k_t1_death*x_V_T_other_T3   # Data S1 Reactions row 517: V_T_other.T3 -> V_T_other.T1_exh
    r518 <- k_cell_clear*x_V_T_other_T3*(a_Kc_rec/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 518: V_T_other.T3 -> V_T_other.T1_exh
    r519 <- k_treg*x_V_T_other_T3*Tregs__other/(x_V_T_other_T3+Tregs__other+a_cell)   # Data S1 Reactions row 519: V_T_other.T3 -> V_T_other.T1_exh
    r520 <- kdeath_tcell_exhaustion*x_V_T_other_T3*C_other_total/(C_other_total+x_V_T_other_T3+a_cell)*H_PD1_C1_other   # Data S1 Reactions row 520: V_T_other.T3 -> V_T_other.T1_exh
    r521 <- q_T1_T_in_other*vol_V_T_other*x_V_C_T3*(C_other_total^2/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 521: V_C.T3 -> V_T_other.T3
    r522 <- k_t1_death*x_V_T_other_T4   # Data S1 Reactions row 522: V_T_other.T4 -> V_T_other.T1_exh
    r523 <- k_cell_clear*x_V_T_other_T4*(a_Kc_rec/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 523: V_T_other.T4 -> V_T_other.T1_exh
    r524 <- k_treg*x_V_T_other_T4*Tregs__other/(x_V_T_other_T4+Tregs__other+a_cell)   # Data S1 Reactions row 524: V_T_other.T4 -> V_T_other.T1_exh
    r525 <- kdeath_tcell_exhaustion*x_V_T_other_T4*C_other_total/(C_other_total+x_V_T_other_T4+a_cell)*H_PD1_C1_other   # Data S1 Reactions row 525: V_T_other.T4 -> V_T_other.T1_exh
    r526 <- q_T1_T_in_other*vol_V_T_other*x_V_C_T4*(C_other_total^2/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 526: V_C.T4 -> V_T_other.T4
    r527 <- k_t1_death*x_V_T_other_T5   # Data S1 Reactions row 527: V_T_other.T5 -> V_T_other.T1_exh
    r528 <- k_cell_clear*x_V_T_other_T5*(a_Kc_rec/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 528: V_T_other.T5 -> V_T_other.T1_exh
    r529 <- k_treg*x_V_T_other_T5*Tregs__other/(x_V_T_other_T5+Tregs__other+a_cell)   # Data S1 Reactions row 529: V_T_other.T5 -> V_T_other.T1_exh
    r530 <- kdeath_tcell_exhaustion*x_V_T_other_T5*C_other_total/(C_other_total+x_V_T_other_T5+a_cell)*H_PD1_C1_other   # Data S1 Reactions row 530: V_T_other.T5 -> V_T_other.T1_exh
    r531 <- q_T1_T_in_other*vol_V_T_other*x_V_C_T5*(C_other_total^2/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 531: V_C.T5 -> V_T_other.T5
    r532 <- k_t1_death*x_V_T_other_T6   # Data S1 Reactions row 532: V_T_other.T6 -> V_T_other.T1_exh
    r533 <- k_cell_clear*x_V_T_other_T6*(a_Kc_rec/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 533: V_T_other.T6 -> V_T_other.T1_exh
    r534 <- k_treg*x_V_T_other_T6*Tregs__other/(x_V_T_other_T6+Tregs__other+a_cell)   # Data S1 Reactions row 534: V_T_other.T6 -> V_T_other.T1_exh
    r535 <- kdeath_tcell_exhaustion*x_V_T_other_T6*C_other_total/(C_other_total+x_V_T_other_T6+a_cell)*H_PD1_C1_other   # Data S1 Reactions row 535: V_T_other.T6 -> V_T_other.T1_exh
    r536 <- q_T1_T_in_other*vol_V_T_other*x_V_C_T6*(C_other_total^2/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 536: V_C.T6 -> V_T_other.T6
    r537 <- k_t1_death*x_V_T_other_T7   # Data S1 Reactions row 537: V_T_other.T7 -> V_T_other.T1_exh
    r538 <- k_cell_clear*x_V_T_other_T7*(a_Kc_rec/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 538: V_T_other.T7 -> V_T_other.T1_exh
    r539 <- k_treg*x_V_T_other_T7*Tregs__other/(x_V_T_other_T7+Tregs__other+a_cell)   # Data S1 Reactions row 539: V_T_other.T7 -> V_T_other.T1_exh
    r540 <- kdeath_tcell_exhaustion*x_V_T_other_T7*C_other_total/(C_other_total+x_V_T_other_T7+a_cell)*H_PD1_C1_other   # Data S1 Reactions row 540: V_T_other.T7 -> V_T_other.T1_exh
    r541 <- q_T1_T_in_other*vol_V_T_other*x_V_C_T7*(C_other_total^2/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 541: V_C.T7 -> V_T_other.T7
    r542 <- k_t1_death*x_V_T_other_T8   # Data S1 Reactions row 542: V_T_other.T8 -> V_T_other.T1_exh
    r543 <- k_cell_clear*x_V_T_other_T8*(a_Kc_rec/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 543: V_T_other.T8 -> V_T_other.T1_exh
    r544 <- k_treg*x_V_T_other_T8*Tregs__other/(x_V_T_other_T8+Tregs__other+a_cell)   # Data S1 Reactions row 544: V_T_other.T8 -> V_T_other.T1_exh
    r545 <- kdeath_tcell_exhaustion*x_V_T_other_T8*C_other_total/(C_other_total+x_V_T_other_T8+a_cell)*H_PD1_C1_other   # Data S1 Reactions row 545: V_T_other.T8 -> V_T_other.T1_exh
    r546 <- q_T1_T_in_other*vol_V_T_other*x_V_C_T8*(C_other_total^2/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 546: V_C.T8 -> V_T_other.T8
    r547 <- k_c_t1*x_V_T_C1*C1_Tcyt_total/(k_t_c*x_V_T_C1+C1_Tcyt_total+a_cell)*C1_Tcyt_total/(C1_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)   # Data S1 Reactions row 547: V_T.C1 -> V_T.C_x
    r548 <- k_c_t1*x_V_T_C2*C2_Tcyt_total/(k_t_c*x_V_T_C2+C2_Tcyt_total+a_cell)*C2_Tcyt_total/(C2_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)   # Data S1 Reactions row 548: V_T.C2 -> V_T.C_x
    r549 <- k_c_t1*x_V_T_C3*C3_Tcyt_total/(k_t_c*x_V_T_C3+C3_Tcyt_total+a_cell)*C3_Tcyt_total/(C3_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)   # Data S1 Reactions row 549: V_T.C3 -> V_T.C_x
    r550 <- k_c_t1*x_V_T_C4*C4_Tcyt_total/(k_t_c*x_V_T_C4+C4_Tcyt_total+a_cell)*C4_Tcyt_total/(C4_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)   # Data S1 Reactions row 550: V_T.C4 -> V_T.C_x
    r551 <- k_c_t1*x_V_T_C5*C5_Tcyt_total/(k_t_c*x_V_T_C5+C5_Tcyt_total+a_cell)*C5_Tcyt_total/(C5_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)   # Data S1 Reactions row 551: V_T.C5 -> V_T.C_x
    r552 <- k_c_t1*x_V_T_Ln1_C1*C1_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C1+C1_Tcyt_Ln1_total+a_cell)*C1_Tcyt_Ln1_total/(C1_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)   # Data S1 Reactions row 552: V_T_Ln1.C1 -> V_T_Ln1.C_x
    r553 <- k_c_t1*x_V_T_Ln1_C2*C2_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C2+C2_Tcyt_Ln1_total+a_cell)*C2_Tcyt_Ln1_total/(C2_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)   # Data S1 Reactions row 553: V_T_Ln1.C2 -> V_T_Ln1.C_x
    r554 <- k_c_t1*x_V_T_Ln1_C3*C3_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C3+C3_Tcyt_Ln1_total+a_cell)*C3_Tcyt_Ln1_total/(C3_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)   # Data S1 Reactions row 554: V_T_Ln1.C3 -> V_T_Ln1.C_x
    r555 <- k_c_t1*x_V_T_Ln1_C4*C4_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C4+C4_Tcyt_Ln1_total+a_cell)*C4_Tcyt_Ln1_total/(C4_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)   # Data S1 Reactions row 555: V_T_Ln1.C4 -> V_T_Ln1.C_x
    r556 <- k_c_t1*x_V_T_Ln1_C5*C5_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C5+C5_Tcyt_Ln1_total+a_cell)*C5_Tcyt_Ln1_total/(C5_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)   # Data S1 Reactions row 556: V_T_Ln1.C5 -> V_T_Ln1.C_x
    r557 <- k_c_t1*x_V_T_Ln2_C1*C1_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C1+C1_Tcyt_Ln2_total+a_cell)*C1_Tcyt_Ln2_total/(C1_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)   # Data S1 Reactions row 557: V_T_Ln2.C1 -> V_T_Ln2.C_x
    r558 <- k_c_t1*x_V_T_Ln2_C2*C2_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C2+C2_Tcyt_Ln2_total+a_cell)*C2_Tcyt_Ln2_total/(C2_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)   # Data S1 Reactions row 558: V_T_Ln2.C2 -> V_T_Ln2.C_x
    r559 <- k_c_t1*x_V_T_Ln2_C3*C3_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C3+C3_Tcyt_Ln2_total+a_cell)*C3_Tcyt_Ln2_total/(C3_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)   # Data S1 Reactions row 559: V_T_Ln2.C3 -> V_T_Ln2.C_x
    r560 <- k_c_t1*x_V_T_Ln2_C4*C4_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C4+C4_Tcyt_Ln2_total+a_cell)*C4_Tcyt_Ln2_total/(C4_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)   # Data S1 Reactions row 560: V_T_Ln2.C4 -> V_T_Ln2.C_x
    r561 <- k_c_t1*x_V_T_Ln2_C5*C5_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C5+C5_Tcyt_Ln2_total+a_cell)*C5_Tcyt_Ln2_total/(C5_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)   # Data S1 Reactions row 561: V_T_Ln2.C5 -> V_T_Ln2.C_x
    r562 <- k_c_t1*x_V_T_other_C1*C1_Tcyt_other_total/(k_t_c*x_V_T_other_C1+C1_Tcyt_other_total+a_cell)*C1_Tcyt_other_total/(C1_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)   # Data S1 Reactions row 562: V_T_other.C1 -> V_T_other.C_x
    r563 <- k_c_t1*x_V_T_other_C2*C2_Tcyt_other_total/(k_t_c*x_V_T_other_C2+C2_Tcyt_other_total+a_cell)*C2_Tcyt_other_total/(C2_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)   # Data S1 Reactions row 563: V_T_other.C2 -> V_T_other.C_x
    r564 <- k_c_t1*x_V_T_other_C3*C3_Tcyt_other_total/(k_t_c*x_V_T_other_C3+C3_Tcyt_other_total+a_cell)*C3_Tcyt_other_total/(C3_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)   # Data S1 Reactions row 564: V_T_other.C3 -> V_T_other.C_x
    r565 <- k_c_t1*x_V_T_other_C4*C4_Tcyt_other_total/(k_t_c*x_V_T_other_C4+C4_Tcyt_other_total+a_cell)*C4_Tcyt_other_total/(C4_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)   # Data S1 Reactions row 565: V_T_other.C4 -> V_T_other.C_x
    r566 <- k_c_t1*x_V_T_other_C5*C5_Tcyt_other_total/(k_t_c*x_V_T_other_C5+C5_Tcyt_other_total+a_cell)*C5_Tcyt_other_total/(C5_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)   # Data S1 Reactions row 566: V_T_other.C5 -> V_T_other.C_x
    r567 <- k_apc_death*(apc0_t*vol_V_T-x_V_T_APC)   # Data S1 Reactions row 567: null -> V_T.APC
    r568 <- k_apc_mat*x_V_T_APC*H_IL12*(1-H_IL10)   # Data S1 Reactions row 568: V_T.APC -> V_T.mAPC
    r569 <- k_apc_mig*x_V_T_mAPC   # Data S1 Reactions row 569: V_T.mAPC -> V_LN.mAPC
    r570 <- k_mapc_death*x_V_T_mAPC   # Data S1 Reactions row 570: V_T.mAPC -> null
    r571 <- (kdeg_cytokine*(a_c0-x_V_T_c))*vol_V_T   # Data S1 Reactions row 571: null -> V_T.c
    r572 <- R_Tcell*damps   # Data S1 Reactions row 572: null -> V_T.c
    r573 <- k_apc_death*(apc0_t_ln1*vol_V_T_Ln1-x_V_T_Ln1_APC)   # Data S1 Reactions row 573: null -> V_T_Ln1.APC
    r574 <- k_apc_mat*x_V_T_Ln1_APC*H_IL12_Ln1*(1-H_IL10_Ln1)   # Data S1 Reactions row 574: V_T_Ln1.APC -> V_T_Ln1.mAPC
    r575 <- k_apc_mig*x_V_T_Ln1_mAPC   # Data S1 Reactions row 575: V_T_Ln1.mAPC -> V_LN_Ln1.mAPC_Ln1
    r576 <- k_mapc_death*x_V_T_Ln1_mAPC   # Data S1 Reactions row 576: V_T_Ln1.mAPC -> null
    r577 <- (kdeg_cytokine*(a_c0-x_V_T_Ln1_c))*vol_V_T_Ln1   # Data S1 Reactions row 577: null -> V_T_Ln1.c
    r578 <- R_Tcell_Ln1*damps   # Data S1 Reactions row 578: null -> V_T_Ln1.c
    r579 <- k_apc_death*(apc0_t_ln2*vol_V_T_Ln2-x_V_T_Ln2_APC)   # Data S1 Reactions row 579: null -> V_T_Ln2.APC
    r580 <- k_apc_mat*x_V_T_Ln2_APC*H_IL12_Ln2*(1-H_IL10_Ln2)   # Data S1 Reactions row 580: V_T_Ln2.APC -> V_T_Ln2.mAPC
    r581 <- k_apc_mig*x_V_T_Ln2_mAPC   # Data S1 Reactions row 581: V_T_Ln2.mAPC -> V_LN_Ln1.mAPC_Ln2
    r582 <- k_mapc_death*x_V_T_Ln2_mAPC   # Data S1 Reactions row 582: V_T_Ln2.mAPC -> null
    r583 <- (kdeg_cytokine*(a_c0-x_V_T_Ln2_c))*vol_V_T_Ln2   # Data S1 Reactions row 583: null -> V_T_Ln2.c
    r584 <- R_Tcell_Ln2*damps   # Data S1 Reactions row 584: null -> V_T_Ln2.c
    r585 <- k_apc_death*(apc0_t_other*vol_V_T_other-x_V_T_other_APC)   # Data S1 Reactions row 585: null -> V_T_other.APC
    r586 <- k_apc_mat*x_V_T_other_APC*H_IL12_other*(1-H_IL10_other)   # Data S1 Reactions row 586: V_T_other.APC -> V_T_other.mAPC
    r587 <- k_apc_mig*x_V_T_other_mAPC   # Data S1 Reactions row 587: V_T_other.mAPC -> V_LN_Ln2.mAPC_other
    r588 <- k_mapc_death*x_V_T_other_mAPC   # Data S1 Reactions row 588: V_T_other.mAPC -> null
    r589 <- (kdeg_cytokine*(a_c0-x_V_T_other_c))*vol_V_T_other   # Data S1 Reactions row 589: null -> V_T_other.c
    r590 <- R_Tcell_other*damps   # Data S1 Reactions row 590: null -> V_T_other.c
    r591 <- k_apc_death*(apc0_ln*v_lymph_node-x_V_LN_APC)   # Data S1 Reactions row 591: null -> V_LN.APC
    r592 <- k_apc_death*(apc0_ln*v_lymph_node_ln1-x_V_LN_Ln1_APC)   # Data S1 Reactions row 592: null -> V_LN_Ln1.APC
    r593 <- k_apc_death*(apc0_ln*v_lymph_node_ln2-x_V_LN_Ln2_APC)   # Data S1 Reactions row 593: null -> V_LN_Ln2.APC
    r594 <- k_mapc_death*x_V_LN_mAPC   # Data S1 Reactions row 594: V_LN.mAPC -> null
    r595 <- k_mapc_death*x_V_LN_Ln1_mAPC_Ln1   # Data S1 Reactions row 595: V_LN_Ln1.mAPC_Ln1 -> null
    r596 <- k_mapc_death*x_V_LN_Ln1_mAPC_Ln2   # Data S1 Reactions row 596: V_LN_Ln1.mAPC_Ln2 -> null
    r597 <- k_mapc_death*x_V_LN_Ln2_mAPC_other   # Data S1 Reactions row 597: V_LN_Ln2.mAPC_other -> null
    r598 <- kexternalization_mhc*x_A_e_M1*vol_a_e-kint_mhc*x_A_s_M1*vol_a_s   # Data S1 Reactions row 598: A_e.M1 -> A_s.M1
    r599 <- kexternalization_mhc*x_A_e_Ln1_M1*vol_a_e_ln1-kint_mhc*x_A_s_Ln1_M1*vol_a_s_ln1   # Data S1 Reactions row 599: A_e_Ln1.M1 -> A_s_Ln1.M1
    r600 <- kexternalization_mhc*x_A_e_Ln2_M1*vol_a_e_ln2-kint_mhc*x_A_s_Ln2_M1*vol_a_s_ln2   # Data S1 Reactions row 600: A_e_Ln2.M1 -> A_s_Ln2.M1
    r601 <- kexternalization_mhc*x_A_e_other_M1*vol_a_e_other-kint_mhc*x_A_s_other_M1*vol_a_s_other   # Data S1 Reactions row 601: A_e_other.M1 -> A_s_other.M1
    r602 <- n_t0_clones*(p0_c1*(a_k_C1_death+a_k_C1_therapy)*x_V_T_C1+p0_c1*k_c_t1*x_V_T_C1*C1_Tcyt_total/(k_t_c*x_V_T_C1+C1_Tcyt_total+a_cell)*C1_Tcyt_total/(C1_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p0_c2*(a_k_C2_death+a_k_C2_therapy)*x_V_T_C2+p0_c2*k_c_t1*x_V_T_C2*C2_Tcyt_total/(k_t_c*x_V_T_C2+C2_Tcyt_total+a_cell)*C2_Tcyt_total/(C2_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p0_c3*(a_k_C3_death+a_k_C3_therapy)*x_V_T_C3+p0_c3*k_c_t1*x_V_T_C3*C3_Tcyt_total/(k_t_c*x_V_T_C3+C3_Tcyt_total+a_cell)*C3_Tcyt_total/(C3_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p0_c4*(a_k_C4_death+a_k_C4_therapy)*x_V_T_C4+p0_c4*k_c_t1*x_V_T_C4*C4_Tcyt_total/(k_t_c*x_V_T_C4+C4_Tcyt_total+a_cell)*C4_Tcyt_total/(C4_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p0_c5*(a_k_C5_death+a_k_C5_therapy)*x_V_T_C5+p0_c5*k_c_t1*x_V_T_C5*C5_Tcyt_total/(k_t_c*x_V_T_C5+C5_Tcyt_total+a_cell)*C5_Tcyt_total/(C5_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC))   # Data S1 Reactions row 602: null -> V_T.P0
    r603 <- k_xp0_deg*x_V_T_P0*vol_V_T   # Data S1 Reactions row 603: V_T.P0 -> null
    r604 <- k_p0_up*x_V_T_APC*x_V_T_P0*vol_V_T   # Data S1 Reactions row 604: V_T.P0 -> null
    r605 <- k_p0_up*a_cell*x_V_T_P0*vol_v_e   # Data S1 Reactions row 605: null -> V_e.P0
    r606 <- k_antigen0_deg*x_V_e_P0*vol_v_e   # Data S1 Reactions row 606: V_e.P0 -> V_e.p0
    r607 <- k_epitope0_deg*x_V_e_p0*vol_v_e   # Data S1 Reactions row 607: V_e.p0 -> null
    r608 <- k_p0_on*x_V_e_p0*x_A_e_M1*vol_a_e   # Data S1 Reactions row 608: V_e.p0 + A_e.M1 -> A_e.M1p0
    r609 <- k_p0_d1*k_p0_on*x_A_e_M1p0*vol_a_e   # Data S1 Reactions row 609: A_e.M1p0 -> V_e.p0 + A_e.M1
    r610 <- k_p0_d1*k_p0_on*x_A_s_M1p0*vol_a_s   # Data S1 Reactions row 610: A_s.M1p0 -> A_s.M1
    r611 <- kexternalization_mhc*x_A_e_M1p0*vol_a_e   # Data S1 Reactions row 611: A_e.M1p0 -> A_s.M1p0
    r612 <- n_t0_clones*(p0_c1*(a_k_C1_death_Ln1+a_k_C1_therapy_Ln1)*x_V_T_Ln1_C1+p0_c1*k_c_t1*x_V_T_Ln1_C1*C1_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C1+C1_Tcyt_Ln1_total+a_cell)*C1_Tcyt_Ln1_total/(C1_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p0_c2*(a_k_C2_death_Ln1+a_k_C2_therapy_Ln1)*x_V_T_Ln1_C2+p0_c2*k_c_t1*x_V_T_Ln1_C2*C2_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C2+C2_Tcyt_Ln1_total+a_cell)*C2_Tcyt_Ln1_total/(C2_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p0_c3*(a_k_C3_death_Ln1+a_k_C3_therapy_Ln1)*x_V_T_Ln1_C3+p0_c3*k_c_t1*x_V_T_Ln1_C3*C3_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C3+C3_Tcyt_Ln1_total+a_cell)*C3_Tcyt_Ln1_total/(C3_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p0_c4*(a_k_C4_death_Ln1+a_k_C4_therapy_Ln1)*x_V_T_Ln1_C4+p0_c4*k_c_t1*x_V_T_Ln1_C4*C4_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C4+C4_Tcyt_Ln1_total+a_cell)*C4_Tcyt_Ln1_total/(C4_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p0_c5*(a_k_C5_death_Ln1+a_k_C5_therapy_Ln1)*x_V_T_Ln1_C5+p0_c5*k_c_t1*x_V_T_Ln1_C5*C5_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C5+C5_Tcyt_Ln1_total+a_cell)*C5_Tcyt_Ln1_total/(C5_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1))   # Data S1 Reactions row 612: null -> V_T_Ln1.P0
    r613 <- k_xp0_deg*x_V_T_Ln1_P0*vol_V_T_Ln1   # Data S1 Reactions row 613: V_T_Ln1.P0 -> null
    r614 <- k_p0_up*x_V_T_Ln1_APC*x_V_T_Ln1_P0*vol_V_T_Ln1   # Data S1 Reactions row 614: V_T_Ln1.P0 -> null
    r615 <- k_p0_up*a_cell*x_V_T_Ln1_P0*vol_v_e_ln1   # Data S1 Reactions row 615: null -> V_e_Ln1.P0
    r616 <- k_antigen0_deg*x_V_e_Ln1_P0*vol_v_e_ln1   # Data S1 Reactions row 616: V_e_Ln1.P0 -> V_e_Ln1.p0
    r617 <- k_epitope0_deg*x_V_e_Ln1_p0*vol_v_e_ln1   # Data S1 Reactions row 617: V_e_Ln1.p0 -> null
    r618 <- k_p0_on*x_V_e_Ln1_p0*x_A_e_Ln1_M1*vol_a_e_ln1   # Data S1 Reactions row 618: V_e_Ln1.p0 + A_e_Ln1.M1 -> A_e_Ln1.M1p0
    r619 <- k_p0_d1*k_p0_on*x_A_e_Ln1_M1p0*vol_a_e_ln1   # Data S1 Reactions row 619: A_e_Ln1.M1p0 -> V_e_Ln1.p0 + A_e_Ln1.M1
    r620 <- k_p0_d1*k_p0_on*x_A_s_Ln1_M1p0*vol_a_s_ln1   # Data S1 Reactions row 620: A_s_Ln1.M1p0 -> A_s_Ln1.M1
    r621 <- kexternalization_mhc*x_A_e_Ln1_M1p0*vol_a_e_ln1   # Data S1 Reactions row 621: A_e_Ln1.M1p0 -> A_s_Ln1.M1p0
    r622 <- n_t0_clones*(p0_c1*(a_k_C1_death_Ln2+a_k_C1_therapy_Ln2)*x_V_T_Ln2_C1+p0_c1*k_c_t1*x_V_T_Ln2_C1*C1_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C1+C1_Tcyt_Ln2_total+a_cell)*C1_Tcyt_Ln2_total/(C1_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p0_c2*(a_k_C2_death_Ln2+a_k_C2_therapy_Ln2)*x_V_T_Ln2_C2+p0_c2*k_c_t1*x_V_T_Ln2_C2*C2_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C2+C2_Tcyt_Ln2_total+a_cell)*C2_Tcyt_Ln2_total/(C2_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p0_c3*(a_k_C3_death_Ln2+a_k_C3_therapy_Ln2)*x_V_T_Ln2_C3+p0_c3*k_c_t1*x_V_T_Ln2_C3*C3_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C3+C3_Tcyt_Ln2_total+a_cell)*C3_Tcyt_Ln2_total/(C3_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p0_c4*(a_k_C4_death_Ln2+a_k_C4_therapy_Ln2)*x_V_T_Ln2_C4+p0_c4*k_c_t1*x_V_T_Ln2_C4*C4_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C4+C4_Tcyt_Ln2_total+a_cell)*C4_Tcyt_Ln2_total/(C4_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p0_c5*(a_k_C5_death_Ln2+a_k_C5_therapy_Ln2)*x_V_T_Ln2_C5+p0_c5*k_c_t1*x_V_T_Ln2_C5*C5_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C5+C5_Tcyt_Ln2_total+a_cell)*C5_Tcyt_Ln2_total/(C5_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2))   # Data S1 Reactions row 622: null -> V_T_Ln2.P0
    r623 <- k_xp0_deg*x_V_T_Ln2_P0*vol_V_T_Ln2   # Data S1 Reactions row 623: V_T_Ln2.P0 -> null
    r624 <- k_p0_up*x_V_T_Ln2_APC*x_V_T_Ln2_P0*vol_V_T_Ln2   # Data S1 Reactions row 624: V_T_Ln2.P0 -> null
    r625 <- k_p0_up*a_cell*x_V_T_Ln2_P0*vol_v_e_ln2   # Data S1 Reactions row 625: null -> V_e_Ln2.P0
    r626 <- k_antigen0_deg*x_V_e_Ln2_P0*vol_v_e_ln2   # Data S1 Reactions row 626: V_e_Ln2.P0 -> V_e_Ln2.p0
    r627 <- k_epitope0_deg*x_V_e_Ln2_p0*vol_v_e_ln2   # Data S1 Reactions row 627: V_e_Ln2.p0 -> null
    r628 <- k_p0_on*x_V_e_Ln2_p0*x_A_e_Ln2_M1*vol_a_e_ln2   # Data S1 Reactions row 628: V_e_Ln2.p0 + A_e_Ln2.M1 -> A_e_Ln2.M1p0
    r629 <- k_p0_d1*k_p0_on*x_A_e_Ln2_M1p0*vol_a_e_ln2   # Data S1 Reactions row 629: A_e_Ln2.M1p0 -> V_e_Ln2.p0 + A_e_Ln2.M1
    r630 <- k_p0_d1*k_p0_on*x_A_s_Ln2_M1p0*vol_a_s_ln2   # Data S1 Reactions row 630: A_s_Ln2.M1p0 -> A_s_Ln2.M1
    r631 <- kexternalization_mhc*x_A_e_Ln2_M1p0*vol_a_e_ln2   # Data S1 Reactions row 631: A_e_Ln2.M1p0 -> A_s_Ln2.M1p0
    r632 <- n_t0_clones*(p0_c1*(a_k_C1_death_other+a_k_C1_therapy_other)*x_V_T_other_C1+p0_c1*k_c_t1*x_V_T_other_C1*C1_Tcyt_other_total/(k_t_c*x_V_T_other_C1+C1_Tcyt_other_total+a_cell)*C1_Tcyt_other_total/(C1_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p0_c2*(a_k_C2_death_other+a_k_C2_therapy_other)*x_V_T_other_C2+p0_c2*k_c_t1*x_V_T_other_C2*C2_Tcyt_other_total/(k_t_c*x_V_T_other_C2+C2_Tcyt_other_total+a_cell)*C2_Tcyt_other_total/(C2_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p0_c3*(a_k_C3_death_other+a_k_C3_therapy_other)*x_V_T_other_C3+p0_c3*k_c_t1*x_V_T_other_C3*C3_Tcyt_other_total/(k_t_c*x_V_T_other_C3+C3_Tcyt_other_total+a_cell)*C3_Tcyt_other_total/(C3_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p0_c4*(a_k_C4_death_other+a_k_C4_therapy_other)*x_V_T_other_C4+p0_c4*k_c_t1*x_V_T_other_C4*C4_Tcyt_other_total/(k_t_c*x_V_T_other_C4+C4_Tcyt_other_total+a_cell)*C4_Tcyt_other_total/(C4_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p0_c5*(a_k_C5_death_other+a_k_C5_therapy_other)*x_V_T_other_C5+p0_c5*k_c_t1*x_V_T_other_C5*C5_Tcyt_other_total/(k_t_c*x_V_T_other_C5+C5_Tcyt_other_total+a_cell)*C5_Tcyt_other_total/(C5_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other))   # Data S1 Reactions row 632: null -> V_T_other.P0
    r633 <- k_xp0_deg*x_V_T_other_P0*vol_V_T_other   # Data S1 Reactions row 633: V_T_other.P0 -> null
    r634 <- k_p0_up*x_V_T_other_APC*x_V_T_other_P0*vol_V_T_other   # Data S1 Reactions row 634: V_T_other.P0 -> null
    r635 <- k_p0_up*a_cell*x_V_T_other_P0*vol_v_e_other   # Data S1 Reactions row 635: null -> V_e_other.P0
    r636 <- k_antigen0_deg*x_V_e_other_P0*vol_v_e_other   # Data S1 Reactions row 636: V_e_other.P0 -> V_e_other.p0
    r637 <- k_epitope0_deg*x_V_e_other_p0*vol_v_e_other   # Data S1 Reactions row 637: V_e_other.p0 -> null
    r638 <- k_p0_on*x_V_e_other_p0*x_A_e_other_M1*vol_a_e_other   # Data S1 Reactions row 638: V_e_other.p0 + A_e_other.M1 -> A_e_other.M1p0
    r639 <- k_p0_d1*k_p0_on*x_A_e_other_M1p0*vol_a_e_other   # Data S1 Reactions row 639: A_e_other.M1p0 -> V_e_other.p0 + A_e_other.M1
    r640 <- k_p0_d1*k_p0_on*x_A_s_other_M1p0*vol_a_s_other   # Data S1 Reactions row 640: A_s_other.M1p0 -> A_s_other.M1
    r641 <- kexternalization_mhc*x_A_e_other_M1p0*vol_a_e_other   # Data S1 Reactions row 641: A_e_other.M1p0 -> A_s_other.M1p0
    r642 <- n_t1_clones*(p1_c1*(a_k_C1_death+a_k_C1_therapy)*x_V_T_C1+p1_c1*k_c_t1*x_V_T_C1*C1_Tcyt_total/(k_t_c*x_V_T_C1+C1_Tcyt_total+a_cell)*C1_Tcyt_total/(C1_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p1_c2*(a_k_C2_death+a_k_C2_therapy)*x_V_T_C2+p1_c2*k_c_t1*x_V_T_C2*C2_Tcyt_total/(k_t_c*x_V_T_C2+C2_Tcyt_total+a_cell)*C2_Tcyt_total/(C2_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p1_c3*(a_k_C3_death+a_k_C3_therapy)*x_V_T_C3+p1_c3*k_c_t1*x_V_T_C3*C3_Tcyt_total/(k_t_c*x_V_T_C3+C3_Tcyt_total+a_cell)*C3_Tcyt_total/(C3_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p1_c4*(a_k_C4_death+a_k_C4_therapy)*x_V_T_C4+p1_c4*k_c_t1*x_V_T_C4*C4_Tcyt_total/(k_t_c*x_V_T_C4+C4_Tcyt_total+a_cell)*C4_Tcyt_total/(C4_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p1_c5*(a_k_C5_death+a_k_C5_therapy)*x_V_T_C5+p1_c5*k_c_t1*x_V_T_C5*C5_Tcyt_total/(k_t_c*x_V_T_C5+C5_Tcyt_total+a_cell)*C5_Tcyt_total/(C5_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC))   # Data S1 Reactions row 642: null -> V_T.P1
    r643 <- k_xp1_deg*x_V_T_P1*vol_V_T   # Data S1 Reactions row 643: V_T.P1 -> null
    r644 <- k_p1_up*x_V_T_APC*x_V_T_P1*vol_V_T   # Data S1 Reactions row 644: V_T.P1 -> null
    r645 <- k_p1_up*a_cell*x_V_T_P1*vol_v_e   # Data S1 Reactions row 645: null -> V_e.P1
    r646 <- k_antigen1_deg*x_V_e_P1*vol_v_e   # Data S1 Reactions row 646: V_e.P1 -> V_e.p1
    r647 <- k_epitope1_deg*x_V_e_p1*vol_v_e   # Data S1 Reactions row 647: V_e.p1 -> null
    r648 <- k_p1_on*x_V_e_p1*x_A_e_M1*vol_a_e   # Data S1 Reactions row 648: V_e.p1 + A_e.M1 -> A_e.M1p1
    r649 <- k_p1_d1*k_p1_on*x_A_e_M1p1*vol_a_e   # Data S1 Reactions row 649: A_e.M1p1 -> V_e.p1 + A_e.M1
    r650 <- k_p1_d1*k_p1_on*x_A_s_M1p1*vol_a_s   # Data S1 Reactions row 650: A_s.M1p1 -> A_s.M1
    r651 <- kexternalization_mhc*x_A_e_M1p1*vol_a_e   # Data S1 Reactions row 651: A_e.M1p1 -> A_s.M1p1
    r652 <- n_t1_clones*(p1_c1*(a_k_C1_death_Ln1+a_k_C1_therapy_Ln1)*x_V_T_Ln1_C1+p1_c1*k_c_t1*x_V_T_Ln1_C1*C1_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C1+C1_Tcyt_Ln1_total+a_cell)*C1_Tcyt_Ln1_total/(C1_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p1_c2*(a_k_C2_death_Ln1+a_k_C2_therapy_Ln1)*x_V_T_Ln1_C2+p1_c2*k_c_t1*x_V_T_Ln1_C2*C2_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C2+C2_Tcyt_Ln1_total+a_cell)*C2_Tcyt_Ln1_total/(C2_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p1_c3*(a_k_C3_death_Ln1+a_k_C3_therapy_Ln1)*x_V_T_Ln1_C3+p1_c3*k_c_t1*x_V_T_Ln1_C3*C3_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C3+C3_Tcyt_Ln1_total+a_cell)*C3_Tcyt_Ln1_total/(C3_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p1_c4*(a_k_C4_death_Ln1+a_k_C4_therapy_Ln1)*x_V_T_Ln1_C4+p1_c4*k_c_t1*x_V_T_Ln1_C4*C4_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C4+C4_Tcyt_Ln1_total+a_cell)*C4_Tcyt_Ln1_total/(C4_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p1_c5*(a_k_C5_death_Ln1+a_k_C5_therapy_Ln1)*x_V_T_Ln1_C5+p1_c5*k_c_t1*x_V_T_Ln1_C5*C5_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C5+C5_Tcyt_Ln1_total+a_cell)*C5_Tcyt_Ln1_total/(C5_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1))   # Data S1 Reactions row 652: null -> V_T_Ln1.P1
    r653 <- k_xp1_deg*x_V_T_Ln1_P1*vol_V_T_Ln1   # Data S1 Reactions row 653: V_T_Ln1.P1 -> null
    r654 <- k_p1_up*x_V_T_Ln1_APC*x_V_T_Ln1_P1*vol_V_T_Ln1   # Data S1 Reactions row 654: V_T_Ln1.P1 -> null
    r655 <- k_p1_up*a_cell*x_V_T_Ln1_P1*vol_v_e_ln1   # Data S1 Reactions row 655: null -> V_e_Ln1.P1
    r656 <- k_antigen1_deg*x_V_e_Ln1_P1*vol_v_e_ln1   # Data S1 Reactions row 656: V_e_Ln1.P1 -> V_e_Ln1.p1
    r657 <- k_epitope1_deg*x_V_e_Ln1_p1*vol_v_e_ln1   # Data S1 Reactions row 657: V_e_Ln1.p1 -> null
    r658 <- k_p1_on*x_V_e_Ln1_p1*x_A_e_Ln1_M1*vol_a_e_ln1   # Data S1 Reactions row 658: V_e_Ln1.p1 + A_e_Ln1.M1 -> A_e_Ln1.M1p1
    r659 <- k_p1_d1*k_p1_on*x_A_e_Ln1_M1p1*vol_a_e_ln1   # Data S1 Reactions row 659: A_e_Ln1.M1p1 -> V_e_Ln1.p1 + A_e_Ln1.M1
    r660 <- k_p1_d1*k_p1_on*x_A_s_Ln1_M1p1*vol_a_s_ln1   # Data S1 Reactions row 660: A_s_Ln1.M1p1 -> A_s_Ln1.M1
    r661 <- kexternalization_mhc*x_A_e_Ln1_M1p1*vol_a_e_ln1   # Data S1 Reactions row 661: A_e_Ln1.M1p1 -> A_s_Ln1.M1p1
    r662 <- n_t1_clones*(p1_c1*(a_k_C1_death_Ln2+a_k_C1_therapy_Ln2)*x_V_T_Ln2_C1+p1_c1*k_c_t1*x_V_T_Ln2_C1*C1_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C1+C1_Tcyt_Ln2_total+a_cell)*C1_Tcyt_Ln2_total/(C1_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p1_c2*(a_k_C2_death_Ln2+a_k_C2_therapy_Ln2)*x_V_T_Ln2_C2+p1_c2*k_c_t1*x_V_T_Ln2_C2*C2_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C2+C2_Tcyt_Ln2_total+a_cell)*C2_Tcyt_Ln2_total/(C2_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p1_c3*(a_k_C3_death_Ln2+a_k_C3_therapy_Ln2)*x_V_T_Ln2_C3+p1_c3*k_c_t1*x_V_T_Ln2_C3*C3_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C3+C3_Tcyt_Ln2_total+a_cell)*C3_Tcyt_Ln2_total/(C3_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p1_c4*(a_k_C4_death_Ln2+a_k_C4_therapy_Ln2)*x_V_T_Ln2_C4+p1_c4*k_c_t1*x_V_T_Ln2_C4*C4_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C4+C4_Tcyt_Ln2_total+a_cell)*C4_Tcyt_Ln2_total/(C4_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p1_c5*(a_k_C5_death_Ln2+a_k_C5_therapy_Ln2)*x_V_T_Ln2_C5+p1_c5*k_c_t1*x_V_T_Ln2_C5*C5_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C5+C5_Tcyt_Ln2_total+a_cell)*C5_Tcyt_Ln2_total/(C5_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2))   # Data S1 Reactions row 662: null -> V_T_Ln2.P1
    r663 <- k_xp1_deg*x_V_T_Ln2_P1*vol_V_T_Ln2   # Data S1 Reactions row 663: V_T_Ln2.P1 -> null
    r664 <- k_p1_up*x_V_T_Ln2_APC*x_V_T_Ln2_P1*vol_V_T_Ln2   # Data S1 Reactions row 664: V_T_Ln2.P1 -> null
    r665 <- k_p1_up*a_cell*x_V_T_Ln2_P1*vol_v_e_ln2   # Data S1 Reactions row 665: null -> V_e_Ln2.P1
    r666 <- k_antigen1_deg*x_V_e_Ln2_P1*vol_v_e_ln2   # Data S1 Reactions row 666: V_e_Ln2.P1 -> V_e_Ln2.p1
    r667 <- k_epitope1_deg*x_V_e_Ln2_p1*vol_v_e_ln2   # Data S1 Reactions row 667: V_e_Ln2.p1 -> null
    r668 <- k_p1_on*x_V_e_Ln2_p1*x_A_e_Ln2_M1*vol_a_e_ln2   # Data S1 Reactions row 668: V_e_Ln2.p1 + A_e_Ln2.M1 -> A_e_Ln2.M1p1
    r669 <- k_p1_d1*k_p1_on*x_A_e_Ln2_M1p1*vol_a_e_ln2   # Data S1 Reactions row 669: A_e_Ln2.M1p1 -> V_e_Ln2.p1 + A_e_Ln2.M1
    r670 <- k_p1_d1*k_p1_on*x_A_s_Ln2_M1p1*vol_a_s_ln2   # Data S1 Reactions row 670: A_s_Ln2.M1p1 -> A_s_Ln2.M1
    r671 <- kexternalization_mhc*x_A_e_Ln2_M1p1*vol_a_e_ln2   # Data S1 Reactions row 671: A_e_Ln2.M1p1 -> A_s_Ln2.M1p1
    r672 <- n_t1_clones*(p1_c1*(a_k_C1_death_other+a_k_C1_therapy_other)*x_V_T_other_C1+p1_c1*k_c_t1*x_V_T_other_C1*C1_Tcyt_other_total/(k_t_c*x_V_T_other_C1+C1_Tcyt_other_total+a_cell)*C1_Tcyt_other_total/(C1_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p1_c2*(a_k_C2_death_other+a_k_C2_therapy_other)*x_V_T_other_C2+p1_c2*k_c_t1*x_V_T_other_C2*C2_Tcyt_other_total/(k_t_c*x_V_T_other_C2+C2_Tcyt_other_total+a_cell)*C2_Tcyt_other_total/(C2_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p1_c3*(a_k_C3_death_other+a_k_C3_therapy_other)*x_V_T_other_C3+p1_c3*k_c_t1*x_V_T_other_C3*C3_Tcyt_other_total/(k_t_c*x_V_T_other_C3+C3_Tcyt_other_total+a_cell)*C3_Tcyt_other_total/(C3_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p1_c4*(a_k_C4_death_other+a_k_C4_therapy_other)*x_V_T_other_C4+p1_c4*k_c_t1*x_V_T_other_C4*C4_Tcyt_other_total/(k_t_c*x_V_T_other_C4+C4_Tcyt_other_total+a_cell)*C4_Tcyt_other_total/(C4_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p1_c5*(a_k_C5_death_other+a_k_C5_therapy_other)*x_V_T_other_C5+p1_c5*k_c_t1*x_V_T_other_C5*C5_Tcyt_other_total/(k_t_c*x_V_T_other_C5+C5_Tcyt_other_total+a_cell)*C5_Tcyt_other_total/(C5_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other))   # Data S1 Reactions row 672: null -> V_T_other.P1
    r673 <- k_xp1_deg*x_V_T_other_P1*vol_V_T_other   # Data S1 Reactions row 673: V_T_other.P1 -> null
    r674 <- k_p1_up*x_V_T_other_APC*x_V_T_other_P1*vol_V_T_other   # Data S1 Reactions row 674: V_T_other.P1 -> null
    r675 <- k_p1_up*a_cell*x_V_T_other_P1*vol_v_e_other   # Data S1 Reactions row 675: null -> V_e_other.P1
    r676 <- k_antigen1_deg*x_V_e_other_P1*vol_v_e_other   # Data S1 Reactions row 676: V_e_other.P1 -> V_e_other.p1
    r677 <- k_epitope1_deg*x_V_e_other_p1*vol_v_e_other   # Data S1 Reactions row 677: V_e_other.p1 -> null
    r678 <- k_p1_on*x_V_e_other_p1*x_A_e_other_M1*vol_a_e_other   # Data S1 Reactions row 678: V_e_other.p1 + A_e_other.M1 -> A_e_other.M1p1
    r679 <- k_p1_d1*k_p1_on*x_A_e_other_M1p1*vol_a_e_other   # Data S1 Reactions row 679: A_e_other.M1p1 -> V_e_other.p1 + A_e_other.M1
    r680 <- k_p1_d1*k_p1_on*x_A_s_other_M1p1*vol_a_s_other   # Data S1 Reactions row 680: A_s_other.M1p1 -> A_s_other.M1
    r681 <- kexternalization_mhc*x_A_e_other_M1p1*vol_a_e_other   # Data S1 Reactions row 681: A_e_other.M1p1 -> A_s_other.M1p1
    r682 <- n_t2_clones*(p2_c1*(a_k_C1_death+a_k_C1_therapy)*x_V_T_C1+p2_c1*k_c_t1*x_V_T_C1*C1_Tcyt_total/(k_t_c*x_V_T_C1+C1_Tcyt_total+a_cell)*C1_Tcyt_total/(C1_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p2_c2*(a_k_C2_death+a_k_C2_therapy)*x_V_T_C2+p2_c2*k_c_t1*x_V_T_C2*C2_Tcyt_total/(k_t_c*x_V_T_C2+C2_Tcyt_total+a_cell)*C2_Tcyt_total/(C2_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p2_c3*(a_k_C3_death+a_k_C3_therapy)*x_V_T_C3+p2_c3*k_c_t1*x_V_T_C3*C3_Tcyt_total/(k_t_c*x_V_T_C3+C3_Tcyt_total+a_cell)*C3_Tcyt_total/(C3_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p2_c4*(a_k_C4_death+a_k_C4_therapy)*x_V_T_C4+p2_c4*k_c_t1*x_V_T_C4*C4_Tcyt_total/(k_t_c*x_V_T_C4+C4_Tcyt_total+a_cell)*C4_Tcyt_total/(C4_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p2_c5*(a_k_C5_death+a_k_C5_therapy)*x_V_T_C5+p2_c5*k_c_t1*x_V_T_C5*C5_Tcyt_total/(k_t_c*x_V_T_C5+C5_Tcyt_total+a_cell)*C5_Tcyt_total/(C5_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC))   # Data S1 Reactions row 682: null -> V_T.P2
    r683 <- k_xp2_deg*x_V_T_P2*vol_V_T   # Data S1 Reactions row 683: V_T.P2 -> null
    r684 <- k_p2_up*x_V_T_APC*x_V_T_P2*vol_V_T   # Data S1 Reactions row 684: V_T.P2 -> null
    r685 <- k_p2_up*a_cell*x_V_T_P2*vol_v_e   # Data S1 Reactions row 685: null -> V_e.P2
    r686 <- k_antigen2_deg*x_V_e_P2*vol_v_e   # Data S1 Reactions row 686: V_e.P2 -> V_e.p2
    r687 <- k_epitope2_deg*x_V_e_p2*vol_v_e   # Data S1 Reactions row 687: V_e.p2 -> null
    r688 <- k_p2_on*x_V_e_p2*x_A_e_M1*vol_a_e   # Data S1 Reactions row 688: V_e.p2 + A_e.M1 -> A_e.M1p2
    r689 <- k_p2_d1*k_p2_on*x_A_e_M1p2*vol_a_e   # Data S1 Reactions row 689: A_e.M1p2 -> V_e.p2 + A_e.M1
    r690 <- k_p2_d1*k_p2_on*x_A_s_M1p2*vol_a_s   # Data S1 Reactions row 690: A_s.M1p2 -> A_s.M1
    r691 <- kexternalization_mhc*x_A_e_M1p2*vol_a_e   # Data S1 Reactions row 691: A_e.M1p2 -> A_s.M1p2
    r692 <- n_t2_clones*(p2_c1*(a_k_C1_death_Ln1+a_k_C1_therapy_Ln1)*x_V_T_Ln1_C1+p2_c1*k_c_t1*x_V_T_Ln1_C1*C1_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C1+C1_Tcyt_Ln1_total+a_cell)*C1_Tcyt_Ln1_total/(C1_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p2_c2*(a_k_C2_death_Ln1+a_k_C2_therapy_Ln1)*x_V_T_Ln1_C2+p2_c2*k_c_t1*x_V_T_Ln1_C2*C2_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C2+C2_Tcyt_Ln1_total+a_cell)*C2_Tcyt_Ln1_total/(C2_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p2_c3*(a_k_C3_death_Ln1+a_k_C3_therapy_Ln1)*x_V_T_Ln1_C3+p2_c3*k_c_t1*x_V_T_Ln1_C3*C3_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C3+C3_Tcyt_Ln1_total+a_cell)*C3_Tcyt_Ln1_total/(C3_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p2_c4*(a_k_C4_death_Ln1+a_k_C4_therapy_Ln1)*x_V_T_Ln1_C4+p2_c4*k_c_t1*x_V_T_Ln1_C4*C4_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C4+C4_Tcyt_Ln1_total+a_cell)*C4_Tcyt_Ln1_total/(C4_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p2_c5*(a_k_C5_death_Ln1+a_k_C5_therapy_Ln1)*x_V_T_Ln1_C5+p2_c5*k_c_t1*x_V_T_Ln1_C5*C5_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C5+C5_Tcyt_Ln1_total+a_cell)*C5_Tcyt_Ln1_total/(C5_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1))   # Data S1 Reactions row 692: null -> V_T_Ln1.P2
    r693 <- k_xp2_deg*x_V_T_Ln1_P2*vol_V_T_Ln1   # Data S1 Reactions row 693: V_T_Ln1.P2 -> null
    r694 <- k_p2_up*x_V_T_Ln1_APC*x_V_T_Ln1_P2*vol_V_T_Ln1   # Data S1 Reactions row 694: V_T_Ln1.P2 -> null
    r695 <- k_p2_up*a_cell*x_V_T_Ln1_P2*vol_v_e_ln1   # Data S1 Reactions row 695: null -> V_e_Ln1.P2
    r696 <- k_antigen2_deg*x_V_e_Ln1_P2*vol_v_e_ln1   # Data S1 Reactions row 696: V_e_Ln1.P2 -> V_e_Ln1.p2
    r697 <- k_epitope2_deg*x_V_e_Ln1_p2*vol_v_e_ln1   # Data S1 Reactions row 697: V_e_Ln1.p2 -> null
    r698 <- k_p2_on*x_V_e_Ln1_p2*x_A_e_Ln1_M1*vol_a_e_ln1   # Data S1 Reactions row 698: V_e_Ln1.p2 + A_e_Ln1.M1 -> A_e_Ln1.M1p2
    r699 <- k_p2_d1*k_p2_on*x_A_e_Ln1_M1p2*vol_a_e_ln1   # Data S1 Reactions row 699: A_e_Ln1.M1p2 -> V_e_Ln1.p2 + A_e_Ln1.M1
    r700 <- k_p2_d1*k_p2_on*x_A_s_Ln1_M1p2*vol_a_s_ln1   # Data S1 Reactions row 700: A_s_Ln1.M1p2 -> A_s_Ln1.M1
    r701 <- kexternalization_mhc*x_A_e_Ln1_M1p2*vol_a_e_ln1   # Data S1 Reactions row 701: A_e_Ln1.M1p2 -> A_s_Ln1.M1p2
    r702 <- n_t2_clones*(p2_c1*(a_k_C1_death_Ln2+a_k_C1_therapy_Ln2)*x_V_T_Ln2_C1+p2_c1*k_c_t1*x_V_T_Ln2_C1*C1_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C1+C1_Tcyt_Ln2_total+a_cell)*C1_Tcyt_Ln2_total/(C1_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p2_c2*(a_k_C2_death_Ln2+a_k_C2_therapy_Ln2)*x_V_T_Ln2_C2+p2_c2*k_c_t1*x_V_T_Ln2_C2*C2_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C2+C2_Tcyt_Ln2_total+a_cell)*C2_Tcyt_Ln2_total/(C2_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p2_c3*(a_k_C3_death_Ln2+a_k_C3_therapy_Ln2)*x_V_T_Ln2_C3+p2_c3*k_c_t1*x_V_T_Ln2_C3*C3_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C3+C3_Tcyt_Ln2_total+a_cell)*C3_Tcyt_Ln2_total/(C3_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p2_c4*(a_k_C4_death_Ln2+a_k_C4_therapy_Ln2)*x_V_T_Ln2_C4+p2_c4*k_c_t1*x_V_T_Ln2_C4*C4_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C4+C4_Tcyt_Ln2_total+a_cell)*C4_Tcyt_Ln2_total/(C4_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p2_c5*(a_k_C5_death_Ln2+a_k_C5_therapy_Ln2)*x_V_T_Ln2_C5+p2_c5*k_c_t1*x_V_T_Ln2_C5*C5_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C5+C5_Tcyt_Ln2_total+a_cell)*C5_Tcyt_Ln2_total/(C5_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2))   # Data S1 Reactions row 702: null -> V_T_Ln2.P2
    r703 <- k_xp2_deg*x_V_T_Ln2_P2*vol_V_T_Ln2   # Data S1 Reactions row 703: V_T_Ln2.P2 -> null
    r704 <- k_p2_up*x_V_T_Ln2_APC*x_V_T_Ln2_P2*vol_V_T_Ln2   # Data S1 Reactions row 704: V_T_Ln2.P2 -> null
    r705 <- k_p2_up*a_cell*x_V_T_Ln2_P2*vol_v_e_ln2   # Data S1 Reactions row 705: null -> V_e_Ln2.P2
    r706 <- k_antigen2_deg*x_V_e_Ln2_P2*vol_v_e_ln2   # Data S1 Reactions row 706: V_e_Ln2.P2 -> V_e_Ln2.p2
    r707 <- k_epitope2_deg*x_V_e_Ln2_p2*vol_v_e_ln2   # Data S1 Reactions row 707: V_e_Ln2.p2 -> null
    r708 <- k_p2_on*x_V_e_Ln2_p2*x_A_e_Ln2_M1*vol_a_e_ln2   # Data S1 Reactions row 708: V_e_Ln2.p2 + A_e_Ln2.M1 -> A_e_Ln2.M1p2
    r709 <- k_p2_d1*k_p2_on*x_A_e_Ln2_M1p2*vol_a_e_ln2   # Data S1 Reactions row 709: A_e_Ln2.M1p2 -> V_e_Ln2.p2 + A_e_Ln2.M1
    r710 <- k_p2_d1*k_p2_on*x_A_s_Ln2_M1p2*vol_a_s_ln2   # Data S1 Reactions row 710: A_s_Ln2.M1p2 -> A_s_Ln2.M1
    r711 <- kexternalization_mhc*x_A_e_Ln2_M1p2*vol_a_e_ln2   # Data S1 Reactions row 711: A_e_Ln2.M1p2 -> A_s_Ln2.M1p2
    r712 <- n_t2_clones*(p2_c1*(a_k_C1_death_other+a_k_C1_therapy_other)*x_V_T_other_C1+p2_c1*k_c_t1*x_V_T_other_C1*C1_Tcyt_other_total/(k_t_c*x_V_T_other_C1+C1_Tcyt_other_total+a_cell)*C1_Tcyt_other_total/(C1_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p2_c2*(a_k_C2_death_other+a_k_C2_therapy_other)*x_V_T_other_C2+p2_c2*k_c_t1*x_V_T_other_C2*C2_Tcyt_other_total/(k_t_c*x_V_T_other_C2+C2_Tcyt_other_total+a_cell)*C2_Tcyt_other_total/(C2_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p2_c3*(a_k_C3_death_other+a_k_C3_therapy_other)*x_V_T_other_C3+p2_c3*k_c_t1*x_V_T_other_C3*C3_Tcyt_other_total/(k_t_c*x_V_T_other_C3+C3_Tcyt_other_total+a_cell)*C3_Tcyt_other_total/(C3_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p2_c4*(a_k_C4_death_other+a_k_C4_therapy_other)*x_V_T_other_C4+p2_c4*k_c_t1*x_V_T_other_C4*C4_Tcyt_other_total/(k_t_c*x_V_T_other_C4+C4_Tcyt_other_total+a_cell)*C4_Tcyt_other_total/(C4_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p2_c5*(a_k_C5_death_other+a_k_C5_therapy_other)*x_V_T_other_C5+p2_c5*k_c_t1*x_V_T_other_C5*C5_Tcyt_other_total/(k_t_c*x_V_T_other_C5+C5_Tcyt_other_total+a_cell)*C5_Tcyt_other_total/(C5_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other))   # Data S1 Reactions row 712: null -> V_T_other.P2
    r713 <- k_xp2_deg*x_V_T_other_P2*vol_V_T_other   # Data S1 Reactions row 713: V_T_other.P2 -> null
    r714 <- k_p2_up*x_V_T_other_APC*x_V_T_other_P2*vol_V_T_other   # Data S1 Reactions row 714: V_T_other.P2 -> null
    r715 <- k_p2_up*a_cell*x_V_T_other_P2*vol_v_e_other   # Data S1 Reactions row 715: null -> V_e_other.P2
    r716 <- k_antigen2_deg*x_V_e_other_P2*vol_v_e_other   # Data S1 Reactions row 716: V_e_other.P2 -> V_e_other.p2
    r717 <- k_epitope2_deg*x_V_e_other_p2*vol_v_e_other   # Data S1 Reactions row 717: V_e_other.p2 -> null
    r718 <- k_p2_on*x_V_e_other_p2*x_A_e_other_M1*vol_a_e_other   # Data S1 Reactions row 718: V_e_other.p2 + A_e_other.M1 -> A_e_other.M1p2
    r719 <- k_p2_d1*k_p2_on*x_A_e_other_M1p2*vol_a_e_other   # Data S1 Reactions row 719: A_e_other.M1p2 -> V_e_other.p2 + A_e_other.M1
    r720 <- k_p2_d1*k_p2_on*x_A_s_other_M1p2*vol_a_s_other   # Data S1 Reactions row 720: A_s_other.M1p2 -> A_s_other.M1
    r721 <- kexternalization_mhc*x_A_e_other_M1p2*vol_a_e_other   # Data S1 Reactions row 721: A_e_other.M1p2 -> A_s_other.M1p2
    r722 <- n_t3_clones*(p3_c1*(a_k_C1_death+a_k_C1_therapy)*x_V_T_C1+p3_c1*k_c_t1*x_V_T_C1*C1_Tcyt_total/(k_t_c*x_V_T_C1+C1_Tcyt_total+a_cell)*C1_Tcyt_total/(C1_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p3_c2*(a_k_C2_death+a_k_C2_therapy)*x_V_T_C2+p3_c2*k_c_t1*x_V_T_C2*C2_Tcyt_total/(k_t_c*x_V_T_C2+C2_Tcyt_total+a_cell)*C2_Tcyt_total/(C2_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p3_c3*(a_k_C3_death+a_k_C3_therapy)*x_V_T_C3+p3_c3*k_c_t1*x_V_T_C3*C3_Tcyt_total/(k_t_c*x_V_T_C3+C3_Tcyt_total+a_cell)*C3_Tcyt_total/(C3_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p3_c4*(a_k_C4_death+a_k_C4_therapy)*x_V_T_C4+p3_c4*k_c_t1*x_V_T_C4*C4_Tcyt_total/(k_t_c*x_V_T_C4+C4_Tcyt_total+a_cell)*C4_Tcyt_total/(C4_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p3_c5*(a_k_C5_death+a_k_C5_therapy)*x_V_T_C5+p3_c5*k_c_t1*x_V_T_C5*C5_Tcyt_total/(k_t_c*x_V_T_C5+C5_Tcyt_total+a_cell)*C5_Tcyt_total/(C5_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC))   # Data S1 Reactions row 722: null -> V_T.P3
    r723 <- k_xp3_deg*x_V_T_P3*vol_V_T   # Data S1 Reactions row 723: V_T.P3 -> null
    r724 <- k_p3_up*x_V_T_APC*x_V_T_P3*vol_V_T   # Data S1 Reactions row 724: V_T.P3 -> null
    r725 <- k_p3_up*a_cell*x_V_T_P3*vol_v_e   # Data S1 Reactions row 725: null -> V_e.P3
    r726 <- k_antigen3_deg*x_V_e_P3*vol_v_e   # Data S1 Reactions row 726: V_e.P3 -> V_e.p3
    r727 <- k_epitope3_deg*x_V_e_p3*vol_v_e   # Data S1 Reactions row 727: V_e.p3 -> null
    r728 <- k_p3_on*x_V_e_p3*x_A_e_M1*vol_a_e   # Data S1 Reactions row 728: V_e.p3 + A_e.M1 -> A_e.M1p3
    r729 <- k_p3_d1*k_p3_on*x_A_e_M1p3*vol_a_e   # Data S1 Reactions row 729: A_e.M1p3 -> V_e.p3 + A_e.M1
    r730 <- k_p3_d1*k_p3_on*x_A_s_M1p3*vol_a_s   # Data S1 Reactions row 730: A_s.M1p3 -> A_s.M1
    r731 <- kexternalization_mhc*x_A_e_M1p3*vol_a_e   # Data S1 Reactions row 731: A_e.M1p3 -> A_s.M1p3
    r732 <- n_t3_clones*(p3_c1*(a_k_C1_death_Ln1+a_k_C1_therapy_Ln1)*x_V_T_Ln1_C1+p3_c1*k_c_t1*x_V_T_Ln1_C1*C1_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C1+C1_Tcyt_Ln1_total+a_cell)*C1_Tcyt_Ln1_total/(C1_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p3_c2*(a_k_C2_death_Ln1+a_k_C2_therapy_Ln1)*x_V_T_Ln1_C2+p3_c2*k_c_t1*x_V_T_Ln1_C2*C2_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C2+C2_Tcyt_Ln1_total+a_cell)*C2_Tcyt_Ln1_total/(C2_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p3_c3*(a_k_C3_death_Ln1+a_k_C3_therapy_Ln1)*x_V_T_Ln1_C3+p3_c3*k_c_t1*x_V_T_Ln1_C3*C3_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C3+C3_Tcyt_Ln1_total+a_cell)*C3_Tcyt_Ln1_total/(C3_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p3_c4*(a_k_C4_death_Ln1+a_k_C4_therapy_Ln1)*x_V_T_Ln1_C4+p3_c4*k_c_t1*x_V_T_Ln1_C4*C4_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C4+C4_Tcyt_Ln1_total+a_cell)*C4_Tcyt_Ln1_total/(C4_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p3_c5*(a_k_C5_death_Ln1+a_k_C5_therapy_Ln1)*x_V_T_Ln1_C5+p3_c5*k_c_t1*x_V_T_Ln1_C5*C5_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C5+C5_Tcyt_Ln1_total+a_cell)*C5_Tcyt_Ln1_total/(C5_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1))   # Data S1 Reactions row 732: null -> V_T_Ln1.P3
    r733 <- k_xp3_deg*x_V_T_Ln1_P3*vol_V_T_Ln1   # Data S1 Reactions row 733: V_T_Ln1.P3 -> null
    r734 <- k_p3_up*x_V_T_Ln1_APC*x_V_T_Ln1_P3*vol_V_T_Ln1   # Data S1 Reactions row 734: V_T_Ln1.P3 -> null
    r735 <- k_p3_up*a_cell*x_V_T_Ln1_P3*vol_v_e_ln1   # Data S1 Reactions row 735: null -> V_e_Ln1.P3
    r736 <- k_antigen3_deg*x_V_e_Ln1_P3*vol_v_e_ln1   # Data S1 Reactions row 736: V_e_Ln1.P3 -> V_e_Ln1.p3
    r737 <- k_epitope3_deg*x_V_e_Ln1_p3*vol_v_e_ln1   # Data S1 Reactions row 737: V_e_Ln1.p3 -> null
    r738 <- k_p3_on*x_V_e_Ln1_p3*x_A_e_Ln1_M1*vol_a_e_ln1   # Data S1 Reactions row 738: V_e_Ln1.p3 + A_e_Ln1.M1 -> A_e_Ln1.M1p3
    r739 <- k_p3_d1*k_p3_on*x_A_e_Ln1_M1p3*vol_a_e_ln1   # Data S1 Reactions row 739: A_e_Ln1.M1p3 -> V_e_Ln1.p3 + A_e_Ln1.M1
    r740 <- k_p3_d1*k_p3_on*x_A_s_Ln1_M1p3*vol_a_s_ln1   # Data S1 Reactions row 740: A_s_Ln1.M1p3 -> A_s_Ln1.M1
    r741 <- kexternalization_mhc*x_A_e_Ln1_M1p3*vol_a_e_ln1   # Data S1 Reactions row 741: A_e_Ln1.M1p3 -> A_s_Ln1.M1p3
    r742 <- n_t3_clones*(p3_c1*(a_k_C1_death_Ln2+a_k_C1_therapy_Ln2)*x_V_T_Ln2_C1+p3_c1*k_c_t1*x_V_T_Ln2_C1*C1_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C1+C1_Tcyt_Ln2_total+a_cell)*C1_Tcyt_Ln2_total/(C1_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p3_c2*(a_k_C2_death_Ln2+a_k_C2_therapy_Ln2)*x_V_T_Ln2_C2+p3_c2*k_c_t1*x_V_T_Ln2_C2*C2_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C2+C2_Tcyt_Ln2_total+a_cell)*C2_Tcyt_Ln2_total/(C2_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p3_c3*(a_k_C3_death_Ln2+a_k_C3_therapy_Ln2)*x_V_T_Ln2_C3+p3_c3*k_c_t1*x_V_T_Ln2_C3*C3_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C3+C3_Tcyt_Ln2_total+a_cell)*C3_Tcyt_Ln2_total/(C3_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p3_c4*(a_k_C4_death_Ln2+a_k_C4_therapy_Ln2)*x_V_T_Ln2_C4+p3_c4*k_c_t1*x_V_T_Ln2_C4*C4_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C4+C4_Tcyt_Ln2_total+a_cell)*C4_Tcyt_Ln2_total/(C4_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p3_c5*(a_k_C5_death_Ln2+a_k_C5_therapy_Ln2)*x_V_T_Ln2_C5+p3_c5*k_c_t1*x_V_T_Ln2_C5*C5_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C5+C5_Tcyt_Ln2_total+a_cell)*C5_Tcyt_Ln2_total/(C5_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2))   # Data S1 Reactions row 742: null -> V_T_Ln2.P3
    r743 <- k_xp3_deg*x_V_T_Ln2_P3*vol_V_T_Ln2   # Data S1 Reactions row 743: V_T_Ln2.P3 -> null
    r744 <- k_p3_up*x_V_T_Ln2_APC*x_V_T_Ln2_P3*vol_V_T_Ln2   # Data S1 Reactions row 744: V_T_Ln2.P3 -> null
    r745 <- k_p3_up*a_cell*x_V_T_Ln2_P3*vol_v_e_ln2   # Data S1 Reactions row 745: null -> V_e_Ln2.P3
    r746 <- k_antigen3_deg*x_V_e_Ln2_P3*vol_v_e_ln2   # Data S1 Reactions row 746: V_e_Ln2.P3 -> V_e_Ln2.p3
    r747 <- k_epitope3_deg*x_V_e_Ln2_p3*vol_v_e_ln2   # Data S1 Reactions row 747: V_e_Ln2.p3 -> null
    r748 <- k_p3_on*x_V_e_Ln2_p3*x_A_e_Ln2_M1*vol_a_e_ln2   # Data S1 Reactions row 748: V_e_Ln2.p3 + A_e_Ln2.M1 -> A_e_Ln2.M1p3
    r749 <- k_p3_d1*k_p3_on*x_A_e_Ln2_M1p3*vol_a_e_ln2   # Data S1 Reactions row 749: A_e_Ln2.M1p3 -> V_e_Ln2.p3 + A_e_Ln2.M1
    r750 <- k_p3_d1*k_p3_on*x_A_s_Ln2_M1p3*vol_a_s_ln2   # Data S1 Reactions row 750: A_s_Ln2.M1p3 -> A_s_Ln2.M1
    r751 <- kexternalization_mhc*x_A_e_Ln2_M1p3*vol_a_e_ln2   # Data S1 Reactions row 751: A_e_Ln2.M1p3 -> A_s_Ln2.M1p3
    r752 <- n_t3_clones*(p3_c1*(a_k_C1_death_other+a_k_C1_therapy_other)*x_V_T_other_C1+p3_c1*k_c_t1*x_V_T_other_C1*C1_Tcyt_other_total/(k_t_c*x_V_T_other_C1+C1_Tcyt_other_total+a_cell)*C1_Tcyt_other_total/(C1_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p3_c2*(a_k_C2_death_other+a_k_C2_therapy_other)*x_V_T_other_C2+p3_c2*k_c_t1*x_V_T_other_C2*C2_Tcyt_other_total/(k_t_c*x_V_T_other_C2+C2_Tcyt_other_total+a_cell)*C2_Tcyt_other_total/(C2_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p3_c3*(a_k_C3_death_other+a_k_C3_therapy_other)*x_V_T_other_C3+p3_c3*k_c_t1*x_V_T_other_C3*C3_Tcyt_other_total/(k_t_c*x_V_T_other_C3+C3_Tcyt_other_total+a_cell)*C3_Tcyt_other_total/(C3_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p3_c4*(a_k_C4_death_other+a_k_C4_therapy_other)*x_V_T_other_C4+p3_c4*k_c_t1*x_V_T_other_C4*C4_Tcyt_other_total/(k_t_c*x_V_T_other_C4+C4_Tcyt_other_total+a_cell)*C4_Tcyt_other_total/(C4_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p3_c5*(a_k_C5_death_other+a_k_C5_therapy_other)*x_V_T_other_C5+p3_c5*k_c_t1*x_V_T_other_C5*C5_Tcyt_other_total/(k_t_c*x_V_T_other_C5+C5_Tcyt_other_total+a_cell)*C5_Tcyt_other_total/(C5_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other))   # Data S1 Reactions row 752: null -> V_T_other.P3
    r753 <- k_xp3_deg*x_V_T_other_P3*vol_V_T_other   # Data S1 Reactions row 753: V_T_other.P3 -> null
    r754 <- k_p3_up*x_V_T_other_APC*x_V_T_other_P3*vol_V_T_other   # Data S1 Reactions row 754: V_T_other.P3 -> null
    r755 <- k_p3_up*a_cell*x_V_T_other_P3*vol_v_e_other   # Data S1 Reactions row 755: null -> V_e_other.P3
    r756 <- k_antigen3_deg*x_V_e_other_P3*vol_v_e_other   # Data S1 Reactions row 756: V_e_other.P3 -> V_e_other.p3
    r757 <- k_epitope3_deg*x_V_e_other_p3*vol_v_e_other   # Data S1 Reactions row 757: V_e_other.p3 -> null
    r758 <- k_p3_on*x_V_e_other_p3*x_A_e_other_M1*vol_a_e_other   # Data S1 Reactions row 758: V_e_other.p3 + A_e_other.M1 -> A_e_other.M1p3
    r759 <- k_p3_d1*k_p3_on*x_A_e_other_M1p3*vol_a_e_other   # Data S1 Reactions row 759: A_e_other.M1p3 -> V_e_other.p3 + A_e_other.M1
    r760 <- k_p3_d1*k_p3_on*x_A_s_other_M1p3*vol_a_s_other   # Data S1 Reactions row 760: A_s_other.M1p3 -> A_s_other.M1
    r761 <- kexternalization_mhc*x_A_e_other_M1p3*vol_a_e_other   # Data S1 Reactions row 761: A_e_other.M1p3 -> A_s_other.M1p3
    r762 <- n_t4_clones*(p4_c1*(a_k_C1_death+a_k_C1_therapy)*x_V_T_C1+p4_c1*k_c_t1*x_V_T_C1*C1_Tcyt_total/(k_t_c*x_V_T_C1+C1_Tcyt_total+a_cell)*C1_Tcyt_total/(C1_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p4_c2*(a_k_C2_death+a_k_C2_therapy)*x_V_T_C2+p4_c2*k_c_t1*x_V_T_C2*C2_Tcyt_total/(k_t_c*x_V_T_C2+C2_Tcyt_total+a_cell)*C2_Tcyt_total/(C2_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p4_c3*(a_k_C3_death+a_k_C3_therapy)*x_V_T_C3+p4_c3*k_c_t1*x_V_T_C3*C3_Tcyt_total/(k_t_c*x_V_T_C3+C3_Tcyt_total+a_cell)*C3_Tcyt_total/(C3_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p4_c4*(a_k_C4_death+a_k_C4_therapy)*x_V_T_C4+p4_c4*k_c_t1*x_V_T_C4*C4_Tcyt_total/(k_t_c*x_V_T_C4+C4_Tcyt_total+a_cell)*C4_Tcyt_total/(C4_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p4_c5*(a_k_C5_death+a_k_C5_therapy)*x_V_T_C5+p4_c5*k_c_t1*x_V_T_C5*C5_Tcyt_total/(k_t_c*x_V_T_C5+C5_Tcyt_total+a_cell)*C5_Tcyt_total/(C5_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC))   # Data S1 Reactions row 762: null -> V_T.P4
    r763 <- k_xp4_deg*x_V_T_P4*vol_V_T   # Data S1 Reactions row 763: V_T.P4 -> null
    r764 <- k_p4_up*x_V_T_APC*x_V_T_P4*vol_V_T   # Data S1 Reactions row 764: V_T.P4 -> null
    r765 <- k_p4_up*a_cell*x_V_T_P4*vol_v_e   # Data S1 Reactions row 765: null -> V_e.P4
    r766 <- k_antigen4_deg*x_V_e_P4*vol_v_e   # Data S1 Reactions row 766: V_e.P4 -> V_e.p4
    r767 <- k_epitope4_deg*x_V_e_p4*vol_v_e   # Data S1 Reactions row 767: V_e.p4 -> null
    r768 <- k_p4_on*x_V_e_p4*x_A_e_M1*vol_a_e   # Data S1 Reactions row 768: V_e.p4 + A_e.M1 -> A_e.M1p4
    r769 <- k_p4_d1*k_p4_on*x_A_e_M1p4*vol_a_e   # Data S1 Reactions row 769: A_e.M1p4 -> V_e.p4 + A_e.M1
    r770 <- k_p4_d1*k_p4_on*x_A_s_M1p4*vol_a_s   # Data S1 Reactions row 770: A_s.M1p4 -> A_s.M1
    r771 <- kexternalization_mhc*x_A_e_M1p4*vol_a_e   # Data S1 Reactions row 771: A_e.M1p4 -> A_s.M1p4
    r772 <- n_t4_clones*(p4_c1*(a_k_C1_death_Ln1+a_k_C1_therapy_Ln1)*x_V_T_Ln1_C1+p4_c1*k_c_t1*x_V_T_Ln1_C1*C1_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C1+C1_Tcyt_Ln1_total+a_cell)*C1_Tcyt_Ln1_total/(C1_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p4_c2*(a_k_C2_death_Ln1+a_k_C2_therapy_Ln1)*x_V_T_Ln1_C2+p4_c2*k_c_t1*x_V_T_Ln1_C2*C2_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C2+C2_Tcyt_Ln1_total+a_cell)*C2_Tcyt_Ln1_total/(C2_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p4_c3*(a_k_C3_death_Ln1+a_k_C3_therapy_Ln1)*x_V_T_Ln1_C3+p4_c3*k_c_t1*x_V_T_Ln1_C3*C3_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C3+C3_Tcyt_Ln1_total+a_cell)*C3_Tcyt_Ln1_total/(C3_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p4_c4*(a_k_C4_death_Ln1+a_k_C4_therapy_Ln1)*x_V_T_Ln1_C4+p4_c4*k_c_t1*x_V_T_Ln1_C4*C4_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C4+C4_Tcyt_Ln1_total+a_cell)*C4_Tcyt_Ln1_total/(C4_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p4_c5*(a_k_C5_death_Ln1+a_k_C5_therapy_Ln1)*x_V_T_Ln1_C5+p4_c5*k_c_t1*x_V_T_Ln1_C5*C5_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C5+C5_Tcyt_Ln1_total+a_cell)*C5_Tcyt_Ln1_total/(C5_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1))   # Data S1 Reactions row 772: null -> V_T_Ln1.P4
    r773 <- k_xp4_deg*x_V_T_Ln1_P4*vol_V_T_Ln1   # Data S1 Reactions row 773: V_T_Ln1.P4 -> null
    r774 <- k_p4_up*x_V_T_Ln1_APC*x_V_T_Ln1_P4*vol_V_T_Ln1   # Data S1 Reactions row 774: V_T_Ln1.P4 -> null
    r775 <- k_p4_up*a_cell*x_V_T_Ln1_P4*vol_v_e_ln1   # Data S1 Reactions row 775: null -> V_e_Ln1.P4
    r776 <- k_antigen4_deg*x_V_e_Ln1_P4*vol_v_e_ln1   # Data S1 Reactions row 776: V_e_Ln1.P4 -> V_e_Ln1.p4
    r777 <- k_epitope4_deg*x_V_e_Ln1_p4*vol_v_e_ln1   # Data S1 Reactions row 777: V_e_Ln1.p4 -> null
    r778 <- k_p4_on*x_V_e_Ln1_p4*x_A_e_Ln1_M1*vol_a_e_ln1   # Data S1 Reactions row 778: V_e_Ln1.p4 + A_e_Ln1.M1 -> A_e_Ln1.M1p4
    r779 <- k_p4_d1*k_p4_on*x_A_e_Ln1_M1p4*vol_a_e_ln1   # Data S1 Reactions row 779: A_e_Ln1.M1p4 -> V_e_Ln1.p4 + A_e_Ln1.M1
    r780 <- k_p4_d1*k_p4_on*x_A_s_Ln1_M1p4*vol_a_s_ln1   # Data S1 Reactions row 780: A_s_Ln1.M1p4 -> A_s_Ln1.M1
    r781 <- kexternalization_mhc*x_A_e_Ln1_M1p4*vol_a_e_ln1   # Data S1 Reactions row 781: A_e_Ln1.M1p4 -> A_s_Ln1.M1p4
    r782 <- n_t4_clones*(p4_c1*(a_k_C1_death_Ln2+a_k_C1_therapy_Ln2)*x_V_T_Ln2_C1+p4_c1*k_c_t1*x_V_T_Ln2_C1*C1_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C1+C1_Tcyt_Ln2_total+a_cell)*C1_Tcyt_Ln2_total/(C1_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p4_c2*(a_k_C2_death_Ln2+a_k_C2_therapy_Ln2)*x_V_T_Ln2_C2+p4_c2*k_c_t1*x_V_T_Ln2_C2*C2_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C2+C2_Tcyt_Ln2_total+a_cell)*C2_Tcyt_Ln2_total/(C2_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p4_c3*(a_k_C3_death_Ln2+a_k_C3_therapy_Ln2)*x_V_T_Ln2_C3+p4_c3*k_c_t1*x_V_T_Ln2_C3*C3_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C3+C3_Tcyt_Ln2_total+a_cell)*C3_Tcyt_Ln2_total/(C3_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p4_c4*(a_k_C4_death_Ln2+a_k_C4_therapy_Ln2)*x_V_T_Ln2_C4+p4_c4*k_c_t1*x_V_T_Ln2_C4*C4_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C4+C4_Tcyt_Ln2_total+a_cell)*C4_Tcyt_Ln2_total/(C4_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p4_c5*(a_k_C5_death_Ln2+a_k_C5_therapy_Ln2)*x_V_T_Ln2_C5+p4_c5*k_c_t1*x_V_T_Ln2_C5*C5_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C5+C5_Tcyt_Ln2_total+a_cell)*C5_Tcyt_Ln2_total/(C5_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2))   # Data S1 Reactions row 782: null -> V_T_Ln2.P4
    r783 <- k_xp4_deg*x_V_T_Ln2_P4*vol_V_T_Ln2   # Data S1 Reactions row 783: V_T_Ln2.P4 -> null
    r784 <- k_p4_up*x_V_T_Ln2_APC*x_V_T_Ln2_P4*vol_V_T_Ln2   # Data S1 Reactions row 784: V_T_Ln2.P4 -> null
    r785 <- k_p4_up*a_cell*x_V_T_Ln2_P4*vol_v_e_ln2   # Data S1 Reactions row 785: null -> V_e_Ln2.P4
    r786 <- k_antigen4_deg*x_V_e_Ln2_P4*vol_v_e_ln2   # Data S1 Reactions row 786: V_e_Ln2.P4 -> V_e_Ln2.p4
    r787 <- k_epitope4_deg*x_V_e_Ln2_p4*vol_v_e_ln2   # Data S1 Reactions row 787: V_e_Ln2.p4 -> null
    r788 <- k_p4_on*x_V_e_Ln2_p4*x_A_e_Ln2_M1*vol_a_e_ln2   # Data S1 Reactions row 788: V_e_Ln2.p4 + A_e_Ln2.M1 -> A_e_Ln2.M1p4
    r789 <- k_p4_d1*k_p4_on*x_A_e_Ln2_M1p4*vol_a_e_ln2   # Data S1 Reactions row 789: A_e_Ln2.M1p4 -> V_e_Ln2.p4 + A_e_Ln2.M1
    r790 <- k_p4_d1*k_p4_on*x_A_s_Ln2_M1p4*vol_a_s_ln2   # Data S1 Reactions row 790: A_s_Ln2.M1p4 -> A_s_Ln2.M1
    r791 <- kexternalization_mhc*x_A_e_Ln2_M1p4*vol_a_e_ln2   # Data S1 Reactions row 791: A_e_Ln2.M1p4 -> A_s_Ln2.M1p4
    r792 <- n_t4_clones*(p4_c1*(a_k_C1_death_other+a_k_C1_therapy_other)*x_V_T_other_C1+p4_c1*k_c_t1*x_V_T_other_C1*C1_Tcyt_other_total/(k_t_c*x_V_T_other_C1+C1_Tcyt_other_total+a_cell)*C1_Tcyt_other_total/(C1_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p4_c2*(a_k_C2_death_other+a_k_C2_therapy_other)*x_V_T_other_C2+p4_c2*k_c_t1*x_V_T_other_C2*C2_Tcyt_other_total/(k_t_c*x_V_T_other_C2+C2_Tcyt_other_total+a_cell)*C2_Tcyt_other_total/(C2_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p4_c3*(a_k_C3_death_other+a_k_C3_therapy_other)*x_V_T_other_C3+p4_c3*k_c_t1*x_V_T_other_C3*C3_Tcyt_other_total/(k_t_c*x_V_T_other_C3+C3_Tcyt_other_total+a_cell)*C3_Tcyt_other_total/(C3_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p4_c4*(a_k_C4_death_other+a_k_C4_therapy_other)*x_V_T_other_C4+p4_c4*k_c_t1*x_V_T_other_C4*C4_Tcyt_other_total/(k_t_c*x_V_T_other_C4+C4_Tcyt_other_total+a_cell)*C4_Tcyt_other_total/(C4_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p4_c5*(a_k_C5_death_other+a_k_C5_therapy_other)*x_V_T_other_C5+p4_c5*k_c_t1*x_V_T_other_C5*C5_Tcyt_other_total/(k_t_c*x_V_T_other_C5+C5_Tcyt_other_total+a_cell)*C5_Tcyt_other_total/(C5_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other))   # Data S1 Reactions row 792: null -> V_T_other.P4
    r793 <- k_xp4_deg*x_V_T_other_P4*vol_V_T_other   # Data S1 Reactions row 793: V_T_other.P4 -> null
    r794 <- k_p4_up*x_V_T_other_APC*x_V_T_other_P4*vol_V_T_other   # Data S1 Reactions row 794: V_T_other.P4 -> null
    r795 <- k_p4_up*a_cell*x_V_T_other_P4*vol_v_e_other   # Data S1 Reactions row 795: null -> V_e_other.P4
    r796 <- k_antigen4_deg*x_V_e_other_P4*vol_v_e_other   # Data S1 Reactions row 796: V_e_other.P4 -> V_e_other.p4
    r797 <- k_epitope4_deg*x_V_e_other_p4*vol_v_e_other   # Data S1 Reactions row 797: V_e_other.p4 -> null
    r798 <- k_p4_on*x_V_e_other_p4*x_A_e_other_M1*vol_a_e_other   # Data S1 Reactions row 798: V_e_other.p4 + A_e_other.M1 -> A_e_other.M1p4
    r799 <- k_p4_d1*k_p4_on*x_A_e_other_M1p4*vol_a_e_other   # Data S1 Reactions row 799: A_e_other.M1p4 -> V_e_other.p4 + A_e_other.M1
    r800 <- k_p4_d1*k_p4_on*x_A_s_other_M1p4*vol_a_s_other   # Data S1 Reactions row 800: A_s_other.M1p4 -> A_s_other.M1
    r801 <- kexternalization_mhc*x_A_e_other_M1p4*vol_a_e_other   # Data S1 Reactions row 801: A_e_other.M1p4 -> A_s_other.M1p4
    r802 <- n_t5_clones*(p5_c1*(a_k_C1_death+a_k_C1_therapy)*x_V_T_C1+p5_c1*k_c_t1*x_V_T_C1*C1_Tcyt_total/(k_t_c*x_V_T_C1+C1_Tcyt_total+a_cell)*C1_Tcyt_total/(C1_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p5_c2*(a_k_C2_death+a_k_C2_therapy)*x_V_T_C2+p5_c2*k_c_t1*x_V_T_C2*C2_Tcyt_total/(k_t_c*x_V_T_C2+C2_Tcyt_total+a_cell)*C2_Tcyt_total/(C2_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p5_c3*(a_k_C3_death+a_k_C3_therapy)*x_V_T_C3+p5_c3*k_c_t1*x_V_T_C3*C3_Tcyt_total/(k_t_c*x_V_T_C3+C3_Tcyt_total+a_cell)*C3_Tcyt_total/(C3_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p5_c4*(a_k_C4_death+a_k_C4_therapy)*x_V_T_C4+p5_c4*k_c_t1*x_V_T_C4*C4_Tcyt_total/(k_t_c*x_V_T_C4+C4_Tcyt_total+a_cell)*C4_Tcyt_total/(C4_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p5_c5*(a_k_C5_death+a_k_C5_therapy)*x_V_T_C5+p5_c5*k_c_t1*x_V_T_C5*C5_Tcyt_total/(k_t_c*x_V_T_C5+C5_Tcyt_total+a_cell)*C5_Tcyt_total/(C5_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC))   # Data S1 Reactions row 802: null -> V_T.P5
    r803 <- k_xp5_deg*x_V_T_P5*vol_V_T   # Data S1 Reactions row 803: V_T.P5 -> null
    r804 <- k_p5_up*x_V_T_APC*x_V_T_P5*vol_V_T   # Data S1 Reactions row 804: V_T.P5 -> null
    r805 <- k_p5_up*a_cell*x_V_T_P5*vol_v_e   # Data S1 Reactions row 805: null -> V_e.P5
    r806 <- k_antigen5_deg*x_V_e_P5*vol_v_e   # Data S1 Reactions row 806: V_e.P5 -> V_e.p5
    r807 <- k_epitope5_deg*x_V_e_p5*vol_v_e   # Data S1 Reactions row 807: V_e.p5 -> null
    r808 <- k_p5_on*x_V_e_p5*x_A_e_M1*vol_a_e   # Data S1 Reactions row 808: V_e.p5 + A_e.M1 -> A_e.M1p5
    r809 <- k_p5_d1*k_p5_on*x_A_e_M1p5*vol_a_e   # Data S1 Reactions row 809: A_e.M1p5 -> V_e.p5 + A_e.M1
    r810 <- k_p5_d1*k_p5_on*x_A_s_M1p5*vol_a_s   # Data S1 Reactions row 810: A_s.M1p5 -> A_s.M1
    r811 <- kexternalization_mhc*x_A_e_M1p5*vol_a_e   # Data S1 Reactions row 811: A_e.M1p5 -> A_s.M1p5
    r812 <- n_t5_clones*(p5_c1*(a_k_C1_death_Ln1+a_k_C1_therapy_Ln1)*x_V_T_Ln1_C1+p5_c1*k_c_t1*x_V_T_Ln1_C1*C1_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C1+C1_Tcyt_Ln1_total+a_cell)*C1_Tcyt_Ln1_total/(C1_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p5_c2*(a_k_C2_death_Ln1+a_k_C2_therapy_Ln1)*x_V_T_Ln1_C2+p5_c2*k_c_t1*x_V_T_Ln1_C2*C2_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C2+C2_Tcyt_Ln1_total+a_cell)*C2_Tcyt_Ln1_total/(C2_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p5_c3*(a_k_C3_death_Ln1+a_k_C3_therapy_Ln1)*x_V_T_Ln1_C3+p5_c3*k_c_t1*x_V_T_Ln1_C3*C3_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C3+C3_Tcyt_Ln1_total+a_cell)*C3_Tcyt_Ln1_total/(C3_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p5_c4*(a_k_C4_death_Ln1+a_k_C4_therapy_Ln1)*x_V_T_Ln1_C4+p5_c4*k_c_t1*x_V_T_Ln1_C4*C4_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C4+C4_Tcyt_Ln1_total+a_cell)*C4_Tcyt_Ln1_total/(C4_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p5_c5*(a_k_C5_death_Ln1+a_k_C5_therapy_Ln1)*x_V_T_Ln1_C5+p5_c5*k_c_t1*x_V_T_Ln1_C5*C5_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C5+C5_Tcyt_Ln1_total+a_cell)*C5_Tcyt_Ln1_total/(C5_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1))   # Data S1 Reactions row 812: null -> V_T_Ln1.P5
    r813 <- k_xp5_deg*x_V_T_Ln1_P5*vol_V_T_Ln1   # Data S1 Reactions row 813: V_T_Ln1.P5 -> null
    r814 <- k_p5_up*x_V_T_Ln1_APC*x_V_T_Ln1_P5*vol_V_T_Ln1   # Data S1 Reactions row 814: V_T_Ln1.P5 -> null
    r815 <- k_p5_up*a_cell*x_V_T_Ln1_P5*vol_v_e_ln1   # Data S1 Reactions row 815: null -> V_e_Ln1.P5
    r816 <- k_antigen5_deg*x_V_e_Ln1_P5*vol_v_e_ln1   # Data S1 Reactions row 816: V_e_Ln1.P5 -> V_e_Ln1.p5
    r817 <- k_epitope5_deg*x_V_e_Ln1_p5*vol_v_e_ln1   # Data S1 Reactions row 817: V_e_Ln1.p5 -> null
    r818 <- k_p5_on*x_V_e_Ln1_p5*x_A_e_Ln1_M1*vol_a_e_ln1   # Data S1 Reactions row 818: V_e_Ln1.p5 + A_e_Ln1.M1 -> A_e_Ln1.M1p5
    r819 <- k_p5_d1*k_p5_on*x_A_e_Ln1_M1p5*vol_a_e_ln1   # Data S1 Reactions row 819: A_e_Ln1.M1p5 -> V_e_Ln1.p5 + A_e_Ln1.M1
    r820 <- k_p5_d1*k_p5_on*x_A_s_Ln1_M1p5*vol_a_s_ln1   # Data S1 Reactions row 820: A_s_Ln1.M1p5 -> A_s_Ln1.M1
    r821 <- kexternalization_mhc*x_A_e_Ln1_M1p5*vol_a_e_ln1   # Data S1 Reactions row 821: A_e_Ln1.M1p5 -> A_s_Ln1.M1p5
    r822 <- n_t5_clones*(p5_c1*(a_k_C1_death_Ln2+a_k_C1_therapy_Ln2)*x_V_T_Ln2_C1+p5_c1*k_c_t1*x_V_T_Ln2_C1*C1_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C1+C1_Tcyt_Ln2_total+a_cell)*C1_Tcyt_Ln2_total/(C1_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p5_c2*(a_k_C2_death_Ln2+a_k_C2_therapy_Ln2)*x_V_T_Ln2_C2+p5_c2*k_c_t1*x_V_T_Ln2_C2*C2_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C2+C2_Tcyt_Ln2_total+a_cell)*C2_Tcyt_Ln2_total/(C2_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p5_c3*(a_k_C3_death_Ln2+a_k_C3_therapy_Ln2)*x_V_T_Ln2_C3+p5_c3*k_c_t1*x_V_T_Ln2_C3*C3_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C3+C3_Tcyt_Ln2_total+a_cell)*C3_Tcyt_Ln2_total/(C3_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p5_c4*(a_k_C4_death_Ln2+a_k_C4_therapy_Ln2)*x_V_T_Ln2_C4+p5_c4*k_c_t1*x_V_T_Ln2_C4*C4_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C4+C4_Tcyt_Ln2_total+a_cell)*C4_Tcyt_Ln2_total/(C4_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p5_c5*(a_k_C5_death_Ln2+a_k_C5_therapy_Ln2)*x_V_T_Ln2_C5+p5_c5*k_c_t1*x_V_T_Ln2_C5*C5_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C5+C5_Tcyt_Ln2_total+a_cell)*C5_Tcyt_Ln2_total/(C5_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2))   # Data S1 Reactions row 822: null -> V_T_Ln2.P5
    r823 <- k_xp5_deg*x_V_T_Ln2_P5*vol_V_T_Ln2   # Data S1 Reactions row 823: V_T_Ln2.P5 -> null
    r824 <- k_p5_up*x_V_T_Ln2_APC*x_V_T_Ln2_P5*vol_V_T_Ln2   # Data S1 Reactions row 824: V_T_Ln2.P5 -> null
    r825 <- k_p5_up*a_cell*x_V_T_Ln2_P5*vol_v_e_ln2   # Data S1 Reactions row 825: null -> V_e_Ln2.P5
    r826 <- k_antigen5_deg*x_V_e_Ln2_P5*vol_v_e_ln2   # Data S1 Reactions row 826: V_e_Ln2.P5 -> V_e_Ln2.p5
    r827 <- k_epitope5_deg*x_V_e_Ln2_p5*vol_v_e_ln2   # Data S1 Reactions row 827: V_e_Ln2.p5 -> null
    r828 <- k_p5_on*x_V_e_Ln2_p5*x_A_e_Ln2_M1*vol_a_e_ln2   # Data S1 Reactions row 828: V_e_Ln2.p5 + A_e_Ln2.M1 -> A_e_Ln2.M1p5
    r829 <- k_p5_d1*k_p5_on*x_A_e_Ln2_M1p5*vol_a_e_ln2   # Data S1 Reactions row 829: A_e_Ln2.M1p5 -> V_e_Ln2.p5 + A_e_Ln2.M1
    r830 <- k_p5_d1*k_p5_on*x_A_s_Ln2_M1p5*vol_a_s_ln2   # Data S1 Reactions row 830: A_s_Ln2.M1p5 -> A_s_Ln2.M1
    r831 <- kexternalization_mhc*x_A_e_Ln2_M1p5*vol_a_e_ln2   # Data S1 Reactions row 831: A_e_Ln2.M1p5 -> A_s_Ln2.M1p5
    r832 <- n_t5_clones*(p5_c1*(a_k_C1_death_other+a_k_C1_therapy_other)*x_V_T_other_C1+p5_c1*k_c_t1*x_V_T_other_C1*C1_Tcyt_other_total/(k_t_c*x_V_T_other_C1+C1_Tcyt_other_total+a_cell)*C1_Tcyt_other_total/(C1_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p5_c2*(a_k_C2_death_other+a_k_C2_therapy_other)*x_V_T_other_C2+p5_c2*k_c_t1*x_V_T_other_C2*C2_Tcyt_other_total/(k_t_c*x_V_T_other_C2+C2_Tcyt_other_total+a_cell)*C2_Tcyt_other_total/(C2_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p5_c3*(a_k_C3_death_other+a_k_C3_therapy_other)*x_V_T_other_C3+p5_c3*k_c_t1*x_V_T_other_C3*C3_Tcyt_other_total/(k_t_c*x_V_T_other_C3+C3_Tcyt_other_total+a_cell)*C3_Tcyt_other_total/(C3_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p5_c4*(a_k_C4_death_other+a_k_C4_therapy_other)*x_V_T_other_C4+p5_c4*k_c_t1*x_V_T_other_C4*C4_Tcyt_other_total/(k_t_c*x_V_T_other_C4+C4_Tcyt_other_total+a_cell)*C4_Tcyt_other_total/(C4_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p5_c5*(a_k_C5_death_other+a_k_C5_therapy_other)*x_V_T_other_C5+p5_c5*k_c_t1*x_V_T_other_C5*C5_Tcyt_other_total/(k_t_c*x_V_T_other_C5+C5_Tcyt_other_total+a_cell)*C5_Tcyt_other_total/(C5_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other))   # Data S1 Reactions row 832: null -> V_T_other.P5
    r833 <- k_xp5_deg*x_V_T_other_P5*vol_V_T_other   # Data S1 Reactions row 833: V_T_other.P5 -> null
    r834 <- k_p5_up*x_V_T_other_APC*x_V_T_other_P5*vol_V_T_other   # Data S1 Reactions row 834: V_T_other.P5 -> null
    r835 <- k_p5_up*a_cell*x_V_T_other_P5*vol_v_e_other   # Data S1 Reactions row 835: null -> V_e_other.P5
    r836 <- k_antigen5_deg*x_V_e_other_P5*vol_v_e_other   # Data S1 Reactions row 836: V_e_other.P5 -> V_e_other.p5
    r837 <- k_epitope5_deg*x_V_e_other_p5*vol_v_e_other   # Data S1 Reactions row 837: V_e_other.p5 -> null
    r838 <- k_p5_on*x_V_e_other_p5*x_A_e_other_M1*vol_a_e_other   # Data S1 Reactions row 838: V_e_other.p5 + A_e_other.M1 -> A_e_other.M1p5
    r839 <- k_p5_d1*k_p5_on*x_A_e_other_M1p5*vol_a_e_other   # Data S1 Reactions row 839: A_e_other.M1p5 -> V_e_other.p5 + A_e_other.M1
    r840 <- k_p5_d1*k_p5_on*x_A_s_other_M1p5*vol_a_s_other   # Data S1 Reactions row 840: A_s_other.M1p5 -> A_s_other.M1
    r841 <- kexternalization_mhc*x_A_e_other_M1p5*vol_a_e_other   # Data S1 Reactions row 841: A_e_other.M1p5 -> A_s_other.M1p5
    r842 <- n_t6_clones*(p6_c1*(a_k_C1_death+a_k_C1_therapy)*x_V_T_C1+p6_c1*k_c_t1*x_V_T_C1*C1_Tcyt_total/(k_t_c*x_V_T_C1+C1_Tcyt_total+a_cell)*C1_Tcyt_total/(C1_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p6_c2*(a_k_C2_death+a_k_C2_therapy)*x_V_T_C2+p6_c2*k_c_t1*x_V_T_C2*C2_Tcyt_total/(k_t_c*x_V_T_C2+C2_Tcyt_total+a_cell)*C2_Tcyt_total/(C2_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p6_c3*(a_k_C3_death+a_k_C3_therapy)*x_V_T_C3+p6_c3*k_c_t1*x_V_T_C3*C3_Tcyt_total/(k_t_c*x_V_T_C3+C3_Tcyt_total+a_cell)*C3_Tcyt_total/(C3_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p6_c4*(a_k_C4_death+a_k_C4_therapy)*x_V_T_C4+p6_c4*k_c_t1*x_V_T_C4*C4_Tcyt_total/(k_t_c*x_V_T_C4+C4_Tcyt_total+a_cell)*C4_Tcyt_total/(C4_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p6_c5*(a_k_C5_death+a_k_C5_therapy)*x_V_T_C5+p6_c5*k_c_t1*x_V_T_C5*C5_Tcyt_total/(k_t_c*x_V_T_C5+C5_Tcyt_total+a_cell)*C5_Tcyt_total/(C5_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC))   # Data S1 Reactions row 842: null -> V_T.P6
    r843 <- k_xp6_deg*x_V_T_P6*vol_V_T   # Data S1 Reactions row 843: V_T.P6 -> null
    r844 <- k_p6_up*x_V_T_APC*x_V_T_P6*vol_V_T   # Data S1 Reactions row 844: V_T.P6 -> null
    r845 <- k_p6_up*a_cell*x_V_T_P6*vol_v_e   # Data S1 Reactions row 845: null -> V_e.P6
    r846 <- k_antigen6_deg*x_V_e_P6*vol_v_e   # Data S1 Reactions row 846: V_e.P6 -> V_e.p6
    r847 <- k_epitope6_deg*x_V_e_p6*vol_v_e   # Data S1 Reactions row 847: V_e.p6 -> null
    r848 <- k_p6_on*x_V_e_p6*x_A_e_M1*vol_a_e   # Data S1 Reactions row 848: V_e.p6 + A_e.M1 -> A_e.M1p6
    r849 <- k_p6_d1*k_p6_on*x_A_e_M1p6*vol_a_e   # Data S1 Reactions row 849: A_e.M1p6 -> V_e.p6 + A_e.M1
    r850 <- k_p6_d1*k_p6_on*x_A_s_M1p6*vol_a_s   # Data S1 Reactions row 850: A_s.M1p6 -> A_s.M1
    r851 <- kexternalization_mhc*x_A_e_M1p6*vol_a_e   # Data S1 Reactions row 851: A_e.M1p6 -> A_s.M1p6
    r852 <- n_t6_clones*(p6_c1*(a_k_C1_death_Ln1+a_k_C1_therapy_Ln1)*x_V_T_Ln1_C1+p6_c1*k_c_t1*x_V_T_Ln1_C1*C1_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C1+C1_Tcyt_Ln1_total+a_cell)*C1_Tcyt_Ln1_total/(C1_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p6_c2*(a_k_C2_death_Ln1+a_k_C2_therapy_Ln1)*x_V_T_Ln1_C2+p6_c2*k_c_t1*x_V_T_Ln1_C2*C2_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C2+C2_Tcyt_Ln1_total+a_cell)*C2_Tcyt_Ln1_total/(C2_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p6_c3*(a_k_C3_death_Ln1+a_k_C3_therapy_Ln1)*x_V_T_Ln1_C3+p6_c3*k_c_t1*x_V_T_Ln1_C3*C3_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C3+C3_Tcyt_Ln1_total+a_cell)*C3_Tcyt_Ln1_total/(C3_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p6_c4*(a_k_C4_death_Ln1+a_k_C4_therapy_Ln1)*x_V_T_Ln1_C4+p6_c4*k_c_t1*x_V_T_Ln1_C4*C4_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C4+C4_Tcyt_Ln1_total+a_cell)*C4_Tcyt_Ln1_total/(C4_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p6_c5*(a_k_C5_death_Ln1+a_k_C5_therapy_Ln1)*x_V_T_Ln1_C5+p6_c5*k_c_t1*x_V_T_Ln1_C5*C5_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C5+C5_Tcyt_Ln1_total+a_cell)*C5_Tcyt_Ln1_total/(C5_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1))   # Data S1 Reactions row 852: null -> V_T_Ln1.P6
    r853 <- k_xp6_deg*x_V_T_Ln1_P6*vol_V_T_Ln1   # Data S1 Reactions row 853: V_T_Ln1.P6 -> null
    r854 <- k_p6_up*x_V_T_Ln1_APC*x_V_T_Ln1_P6*vol_V_T_Ln1   # Data S1 Reactions row 854: V_T_Ln1.P6 -> null
    r855 <- k_p6_up*a_cell*x_V_T_Ln1_P6*vol_v_e_ln1   # Data S1 Reactions row 855: null -> V_e_Ln1.P6
    r856 <- k_antigen6_deg*x_V_e_Ln1_P6*vol_v_e_ln1   # Data S1 Reactions row 856: V_e_Ln1.P6 -> V_e_Ln1.p6
    r857 <- k_epitope6_deg*x_V_e_Ln1_p6*vol_v_e_ln1   # Data S1 Reactions row 857: V_e_Ln1.p6 -> null
    r858 <- k_p6_on*x_V_e_Ln1_p6*x_A_e_Ln1_M1*vol_a_e_ln1   # Data S1 Reactions row 858: V_e_Ln1.p6 + A_e_Ln1.M1 -> A_e_Ln1.M1p6
    r859 <- k_p6_d1*k_p6_on*x_A_e_Ln1_M1p6*vol_a_e_ln1   # Data S1 Reactions row 859: A_e_Ln1.M1p6 -> V_e_Ln1.p6 + A_e_Ln1.M1
    r860 <- k_p6_d1*k_p6_on*x_A_s_Ln1_M1p6*vol_a_s_ln1   # Data S1 Reactions row 860: A_s_Ln1.M1p6 -> A_s_Ln1.M1
    r861 <- kexternalization_mhc*x_A_e_Ln1_M1p6*vol_a_e_ln1   # Data S1 Reactions row 861: A_e_Ln1.M1p6 -> A_s_Ln1.M1p6
    r862 <- n_t6_clones*(p6_c1*(a_k_C1_death_Ln2+a_k_C1_therapy_Ln2)*x_V_T_Ln2_C1+p6_c1*k_c_t1*x_V_T_Ln2_C1*C1_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C1+C1_Tcyt_Ln2_total+a_cell)*C1_Tcyt_Ln2_total/(C1_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p6_c2*(a_k_C2_death_Ln2+a_k_C2_therapy_Ln2)*x_V_T_Ln2_C2+p6_c2*k_c_t1*x_V_T_Ln2_C2*C2_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C2+C2_Tcyt_Ln2_total+a_cell)*C2_Tcyt_Ln2_total/(C2_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p6_c3*(a_k_C3_death_Ln2+a_k_C3_therapy_Ln2)*x_V_T_Ln2_C3+p6_c3*k_c_t1*x_V_T_Ln2_C3*C3_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C3+C3_Tcyt_Ln2_total+a_cell)*C3_Tcyt_Ln2_total/(C3_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p6_c4*(a_k_C4_death_Ln2+a_k_C4_therapy_Ln2)*x_V_T_Ln2_C4+p6_c4*k_c_t1*x_V_T_Ln2_C4*C4_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C4+C4_Tcyt_Ln2_total+a_cell)*C4_Tcyt_Ln2_total/(C4_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p6_c5*(a_k_C5_death_Ln2+a_k_C5_therapy_Ln2)*x_V_T_Ln2_C5+p6_c5*k_c_t1*x_V_T_Ln2_C5*C5_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C5+C5_Tcyt_Ln2_total+a_cell)*C5_Tcyt_Ln2_total/(C5_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2))   # Data S1 Reactions row 862: null -> V_T_Ln2.P6
    r863 <- k_xp6_deg*x_V_T_Ln2_P6*vol_V_T_Ln2   # Data S1 Reactions row 863: V_T_Ln2.P6 -> null
    r864 <- k_p6_up*x_V_T_Ln2_APC*x_V_T_Ln2_P6*vol_V_T_Ln2   # Data S1 Reactions row 864: V_T_Ln2.P6 -> null
    r865 <- k_p6_up*a_cell*x_V_T_Ln2_P6*vol_v_e_ln2   # Data S1 Reactions row 865: null -> V_e_Ln2.P6
    r866 <- k_antigen6_deg*x_V_e_Ln2_P6*vol_v_e_ln2   # Data S1 Reactions row 866: V_e_Ln2.P6 -> V_e_Ln2.p6
    r867 <- k_epitope6_deg*x_V_e_Ln2_p6*vol_v_e_ln2   # Data S1 Reactions row 867: V_e_Ln2.p6 -> null
    r868 <- k_p6_on*x_V_e_Ln2_p6*x_A_e_Ln2_M1*vol_a_e_ln2   # Data S1 Reactions row 868: V_e_Ln2.p6 + A_e_Ln2.M1 -> A_e_Ln2.M1p6
    r869 <- k_p6_d1*k_p6_on*x_A_e_Ln2_M1p6*vol_a_e_ln2   # Data S1 Reactions row 869: A_e_Ln2.M1p6 -> V_e_Ln2.p6 + A_e_Ln2.M1
    r870 <- k_p6_d1*k_p6_on*x_A_s_Ln2_M1p6*vol_a_s_ln2   # Data S1 Reactions row 870: A_s_Ln2.M1p6 -> A_s_Ln2.M1
    r871 <- kexternalization_mhc*x_A_e_Ln2_M1p6*vol_a_e_ln2   # Data S1 Reactions row 871: A_e_Ln2.M1p6 -> A_s_Ln2.M1p6
    r872 <- n_t6_clones*(p6_c1*(a_k_C1_death_other+a_k_C1_therapy_other)*x_V_T_other_C1+p6_c1*k_c_t1*x_V_T_other_C1*C1_Tcyt_other_total/(k_t_c*x_V_T_other_C1+C1_Tcyt_other_total+a_cell)*C1_Tcyt_other_total/(C1_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p6_c2*(a_k_C2_death_other+a_k_C2_therapy_other)*x_V_T_other_C2+p6_c2*k_c_t1*x_V_T_other_C2*C2_Tcyt_other_total/(k_t_c*x_V_T_other_C2+C2_Tcyt_other_total+a_cell)*C2_Tcyt_other_total/(C2_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p6_c3*(a_k_C3_death_other+a_k_C3_therapy_other)*x_V_T_other_C3+p6_c3*k_c_t1*x_V_T_other_C3*C3_Tcyt_other_total/(k_t_c*x_V_T_other_C3+C3_Tcyt_other_total+a_cell)*C3_Tcyt_other_total/(C3_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p6_c4*(a_k_C4_death_other+a_k_C4_therapy_other)*x_V_T_other_C4+p6_c4*k_c_t1*x_V_T_other_C4*C4_Tcyt_other_total/(k_t_c*x_V_T_other_C4+C4_Tcyt_other_total+a_cell)*C4_Tcyt_other_total/(C4_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p6_c5*(a_k_C5_death_other+a_k_C5_therapy_other)*x_V_T_other_C5+p6_c5*k_c_t1*x_V_T_other_C5*C5_Tcyt_other_total/(k_t_c*x_V_T_other_C5+C5_Tcyt_other_total+a_cell)*C5_Tcyt_other_total/(C5_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other))   # Data S1 Reactions row 872: null -> V_T_other.P6
    r873 <- k_xp6_deg*x_V_T_other_P6*vol_V_T_other   # Data S1 Reactions row 873: V_T_other.P6 -> null
    r874 <- k_p6_up*x_V_T_other_APC*x_V_T_other_P6*vol_V_T_other   # Data S1 Reactions row 874: V_T_other.P6 -> null
    r875 <- k_p6_up*a_cell*x_V_T_other_P6*vol_v_e_other   # Data S1 Reactions row 875: null -> V_e_other.P6
    r876 <- k_antigen6_deg*x_V_e_other_P6*vol_v_e_other   # Data S1 Reactions row 876: V_e_other.P6 -> V_e_other.p6
    r877 <- k_epitope6_deg*x_V_e_other_p6*vol_v_e_other   # Data S1 Reactions row 877: V_e_other.p6 -> null
    r878 <- k_p6_on*x_V_e_other_p6*x_A_e_other_M1*vol_a_e_other   # Data S1 Reactions row 878: V_e_other.p6 + A_e_other.M1 -> A_e_other.M1p6
    r879 <- k_p6_d1*k_p6_on*x_A_e_other_M1p6*vol_a_e_other   # Data S1 Reactions row 879: A_e_other.M1p6 -> V_e_other.p6 + A_e_other.M1
    r880 <- k_p6_d1*k_p6_on*x_A_s_other_M1p6*vol_a_s_other   # Data S1 Reactions row 880: A_s_other.M1p6 -> A_s_other.M1
    r881 <- kexternalization_mhc*x_A_e_other_M1p6*vol_a_e_other   # Data S1 Reactions row 881: A_e_other.M1p6 -> A_s_other.M1p6
    r882 <- n_t7_clones*(p7_c1*(a_k_C1_death+a_k_C1_therapy)*x_V_T_C1+p7_c1*k_c_t1*x_V_T_C1*C1_Tcyt_total/(k_t_c*x_V_T_C1+C1_Tcyt_total+a_cell)*C1_Tcyt_total/(C1_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p7_c2*(a_k_C2_death+a_k_C2_therapy)*x_V_T_C2+p7_c2*k_c_t1*x_V_T_C2*C2_Tcyt_total/(k_t_c*x_V_T_C2+C2_Tcyt_total+a_cell)*C2_Tcyt_total/(C2_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p7_c3*(a_k_C3_death+a_k_C3_therapy)*x_V_T_C3+p7_c3*k_c_t1*x_V_T_C3*C3_Tcyt_total/(k_t_c*x_V_T_C3+C3_Tcyt_total+a_cell)*C3_Tcyt_total/(C3_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p7_c4*(a_k_C4_death+a_k_C4_therapy)*x_V_T_C4+p7_c4*k_c_t1*x_V_T_C4*C4_Tcyt_total/(k_t_c*x_V_T_C4+C4_Tcyt_total+a_cell)*C4_Tcyt_total/(C4_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p7_c5*(a_k_C5_death+a_k_C5_therapy)*x_V_T_C5+p7_c5*k_c_t1*x_V_T_C5*C5_Tcyt_total/(k_t_c*x_V_T_C5+C5_Tcyt_total+a_cell)*C5_Tcyt_total/(C5_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC))   # Data S1 Reactions row 882: null -> V_T.P7
    r883 <- k_xp7_deg*x_V_T_P7*vol_V_T   # Data S1 Reactions row 883: V_T.P7 -> null
    r884 <- k_p7_up*x_V_T_APC*x_V_T_P7*vol_V_T   # Data S1 Reactions row 884: V_T.P7 -> null
    r885 <- k_p7_up*a_cell*x_V_T_P7*vol_v_e   # Data S1 Reactions row 885: null -> V_e.P7
    r886 <- k_antigen7_deg*x_V_e_P7*vol_v_e   # Data S1 Reactions row 886: V_e.P7 -> V_e.p7
    r887 <- k_epitope7_deg*x_V_e_p7*vol_v_e   # Data S1 Reactions row 887: V_e.p7 -> null
    r888 <- k_p7_on*x_V_e_p7*x_A_e_M1*vol_a_e   # Data S1 Reactions row 888: V_e.p7 + A_e.M1 -> A_e.M1p7
    r889 <- k_p7_d1*k_p7_on*x_A_e_M1p7*vol_a_e   # Data S1 Reactions row 889: A_e.M1p7 -> V_e.p7 + A_e.M1
    r890 <- k_p7_d1*k_p7_on*x_A_s_M1p7*vol_a_s   # Data S1 Reactions row 890: A_s.M1p7 -> A_s.M1
    r891 <- kexternalization_mhc*x_A_e_M1p7*vol_a_e   # Data S1 Reactions row 891: A_e.M1p7 -> A_s.M1p7
    r892 <- n_t7_clones*(p7_c1*(a_k_C1_death_Ln1+a_k_C1_therapy_Ln1)*x_V_T_Ln1_C1+p7_c1*k_c_t1*x_V_T_Ln1_C1*C1_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C1+C1_Tcyt_Ln1_total+a_cell)*C1_Tcyt_Ln1_total/(C1_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p7_c2*(a_k_C2_death_Ln1+a_k_C2_therapy_Ln1)*x_V_T_Ln1_C2+p7_c2*k_c_t1*x_V_T_Ln1_C2*C2_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C2+C2_Tcyt_Ln1_total+a_cell)*C2_Tcyt_Ln1_total/(C2_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p7_c3*(a_k_C3_death_Ln1+a_k_C3_therapy_Ln1)*x_V_T_Ln1_C3+p7_c3*k_c_t1*x_V_T_Ln1_C3*C3_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C3+C3_Tcyt_Ln1_total+a_cell)*C3_Tcyt_Ln1_total/(C3_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p7_c4*(a_k_C4_death_Ln1+a_k_C4_therapy_Ln1)*x_V_T_Ln1_C4+p7_c4*k_c_t1*x_V_T_Ln1_C4*C4_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C4+C4_Tcyt_Ln1_total+a_cell)*C4_Tcyt_Ln1_total/(C4_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p7_c5*(a_k_C5_death_Ln1+a_k_C5_therapy_Ln1)*x_V_T_Ln1_C5+p7_c5*k_c_t1*x_V_T_Ln1_C5*C5_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C5+C5_Tcyt_Ln1_total+a_cell)*C5_Tcyt_Ln1_total/(C5_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1))   # Data S1 Reactions row 892: null -> V_T_Ln1.P7
    r893 <- k_xp7_deg*x_V_T_Ln1_P7*vol_V_T_Ln1   # Data S1 Reactions row 893: V_T_Ln1.P7 -> null
    r894 <- k_p7_up*x_V_T_Ln1_APC*x_V_T_Ln1_P7*vol_V_T_Ln1   # Data S1 Reactions row 894: V_T_Ln1.P7 -> null
    r895 <- k_p7_up*a_cell*x_V_T_Ln1_P7*vol_v_e_ln1   # Data S1 Reactions row 895: null -> V_e_Ln1.P7
    r896 <- k_antigen7_deg*x_V_e_Ln1_P7*vol_v_e_ln1   # Data S1 Reactions row 896: V_e_Ln1.P7 -> V_e_Ln1.p7
    r897 <- k_epitope7_deg*x_V_e_Ln1_p7*vol_v_e_ln1   # Data S1 Reactions row 897: V_e_Ln1.p7 -> null
    r898 <- k_p7_on*x_V_e_Ln1_p7*x_A_e_Ln1_M1*vol_a_e_ln1   # Data S1 Reactions row 898: V_e_Ln1.p7 + A_e_Ln1.M1 -> A_e_Ln1.M1p7
    r899 <- k_p7_d1*k_p7_on*x_A_e_Ln1_M1p7*vol_a_e_ln1   # Data S1 Reactions row 899: A_e_Ln1.M1p7 -> V_e_Ln1.p7 + A_e_Ln1.M1
    r900 <- k_p7_d1*k_p7_on*x_A_s_Ln1_M1p7*vol_a_s_ln1   # Data S1 Reactions row 900: A_s_Ln1.M1p7 -> A_s_Ln1.M1
    r901 <- kexternalization_mhc*x_A_e_Ln1_M1p7*vol_a_e_ln1   # Data S1 Reactions row 901: A_e_Ln1.M1p7 -> A_s_Ln1.M1p7
    r902 <- n_t7_clones*(p7_c1*(a_k_C1_death_Ln2+a_k_C1_therapy_Ln2)*x_V_T_Ln2_C1+p7_c1*k_c_t1*x_V_T_Ln2_C1*C1_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C1+C1_Tcyt_Ln2_total+a_cell)*C1_Tcyt_Ln2_total/(C1_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p7_c2*(a_k_C2_death_Ln2+a_k_C2_therapy_Ln2)*x_V_T_Ln2_C2+p7_c2*k_c_t1*x_V_T_Ln2_C2*C2_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C2+C2_Tcyt_Ln2_total+a_cell)*C2_Tcyt_Ln2_total/(C2_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p7_c3*(a_k_C3_death_Ln2+a_k_C3_therapy_Ln2)*x_V_T_Ln2_C3+p7_c3*k_c_t1*x_V_T_Ln2_C3*C3_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C3+C3_Tcyt_Ln2_total+a_cell)*C3_Tcyt_Ln2_total/(C3_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p7_c4*(a_k_C4_death_Ln2+a_k_C4_therapy_Ln2)*x_V_T_Ln2_C4+p7_c4*k_c_t1*x_V_T_Ln2_C4*C4_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C4+C4_Tcyt_Ln2_total+a_cell)*C4_Tcyt_Ln2_total/(C4_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p7_c5*(a_k_C5_death_Ln2+a_k_C5_therapy_Ln2)*x_V_T_Ln2_C5+p7_c5*k_c_t1*x_V_T_Ln2_C5*C5_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C5+C5_Tcyt_Ln2_total+a_cell)*C5_Tcyt_Ln2_total/(C5_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2))   # Data S1 Reactions row 902: null -> V_T_Ln2.P7
    r903 <- k_xp7_deg*x_V_T_Ln2_P7*vol_V_T_Ln2   # Data S1 Reactions row 903: V_T_Ln2.P7 -> null
    r904 <- k_p7_up*x_V_T_Ln2_APC*x_V_T_Ln2_P7*vol_V_T_Ln2   # Data S1 Reactions row 904: V_T_Ln2.P7 -> null
    r905 <- k_p7_up*a_cell*x_V_T_Ln2_P7*vol_v_e_ln2   # Data S1 Reactions row 905: null -> V_e_Ln2.P7
    r906 <- k_antigen7_deg*x_V_e_Ln2_P7*vol_v_e_ln2   # Data S1 Reactions row 906: V_e_Ln2.P7 -> V_e_Ln2.p7
    r907 <- k_epitope7_deg*x_V_e_Ln2_p7*vol_v_e_ln2   # Data S1 Reactions row 907: V_e_Ln2.p7 -> null
    r908 <- k_p7_on*x_V_e_Ln2_p7*x_A_e_Ln2_M1*vol_a_e_ln2   # Data S1 Reactions row 908: V_e_Ln2.p7 + A_e_Ln2.M1 -> A_e_Ln2.M1p7
    r909 <- k_p7_d1*k_p7_on*x_A_e_Ln2_M1p7*vol_a_e_ln2   # Data S1 Reactions row 909: A_e_Ln2.M1p7 -> V_e_Ln2.p7 + A_e_Ln2.M1
    r910 <- k_p7_d1*k_p7_on*x_A_s_Ln2_M1p7*vol_a_s_ln2   # Data S1 Reactions row 910: A_s_Ln2.M1p7 -> A_s_Ln2.M1
    r911 <- kexternalization_mhc*x_A_e_Ln2_M1p7*vol_a_e_ln2   # Data S1 Reactions row 911: A_e_Ln2.M1p7 -> A_s_Ln2.M1p7
    r912 <- n_t7_clones*(p7_c1*(a_k_C1_death_other+a_k_C1_therapy_other)*x_V_T_other_C1+p7_c1*k_c_t1*x_V_T_other_C1*C1_Tcyt_other_total/(k_t_c*x_V_T_other_C1+C1_Tcyt_other_total+a_cell)*C1_Tcyt_other_total/(C1_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p7_c2*(a_k_C2_death_other+a_k_C2_therapy_other)*x_V_T_other_C2+p7_c2*k_c_t1*x_V_T_other_C2*C2_Tcyt_other_total/(k_t_c*x_V_T_other_C2+C2_Tcyt_other_total+a_cell)*C2_Tcyt_other_total/(C2_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p7_c3*(a_k_C3_death_other+a_k_C3_therapy_other)*x_V_T_other_C3+p7_c3*k_c_t1*x_V_T_other_C3*C3_Tcyt_other_total/(k_t_c*x_V_T_other_C3+C3_Tcyt_other_total+a_cell)*C3_Tcyt_other_total/(C3_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p7_c4*(a_k_C4_death_other+a_k_C4_therapy_other)*x_V_T_other_C4+p7_c4*k_c_t1*x_V_T_other_C4*C4_Tcyt_other_total/(k_t_c*x_V_T_other_C4+C4_Tcyt_other_total+a_cell)*C4_Tcyt_other_total/(C4_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p7_c5*(a_k_C5_death_other+a_k_C5_therapy_other)*x_V_T_other_C5+p7_c5*k_c_t1*x_V_T_other_C5*C5_Tcyt_other_total/(k_t_c*x_V_T_other_C5+C5_Tcyt_other_total+a_cell)*C5_Tcyt_other_total/(C5_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other))   # Data S1 Reactions row 912: null -> V_T_other.P7
    r913 <- k_xp7_deg*x_V_T_other_P7*vol_V_T_other   # Data S1 Reactions row 913: V_T_other.P7 -> null
    r914 <- k_p7_up*x_V_T_other_APC*x_V_T_other_P7*vol_V_T_other   # Data S1 Reactions row 914: V_T_other.P7 -> null
    r915 <- k_p7_up*a_cell*x_V_T_other_P7*vol_v_e_other   # Data S1 Reactions row 915: null -> V_e_other.P7
    r916 <- k_antigen7_deg*x_V_e_other_P7*vol_v_e_other   # Data S1 Reactions row 916: V_e_other.P7 -> V_e_other.p7
    r917 <- k_epitope7_deg*x_V_e_other_p7*vol_v_e_other   # Data S1 Reactions row 917: V_e_other.p7 -> null
    r918 <- k_p7_on*x_V_e_other_p7*x_A_e_other_M1*vol_a_e_other   # Data S1 Reactions row 918: V_e_other.p7 + A_e_other.M1 -> A_e_other.M1p7
    r919 <- k_p7_d1*k_p7_on*x_A_e_other_M1p7*vol_a_e_other   # Data S1 Reactions row 919: A_e_other.M1p7 -> V_e_other.p7 + A_e_other.M1
    r920 <- k_p7_d1*k_p7_on*x_A_s_other_M1p7*vol_a_s_other   # Data S1 Reactions row 920: A_s_other.M1p7 -> A_s_other.M1
    r921 <- kexternalization_mhc*x_A_e_other_M1p7*vol_a_e_other   # Data S1 Reactions row 921: A_e_other.M1p7 -> A_s_other.M1p7
    r922 <- n_t8_clones*(p8_c1*(a_k_C1_death+a_k_C1_therapy)*x_V_T_C1+p8_c1*k_c_t1*x_V_T_C1*C1_Tcyt_total/(k_t_c*x_V_T_C1+C1_Tcyt_total+a_cell)*C1_Tcyt_total/(C1_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p8_c2*(a_k_C2_death+a_k_C2_therapy)*x_V_T_C2+p8_c2*k_c_t1*x_V_T_C2*C2_Tcyt_total/(k_t_c*x_V_T_C2+C2_Tcyt_total+a_cell)*C2_Tcyt_total/(C2_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p8_c3*(a_k_C3_death+a_k_C3_therapy)*x_V_T_C3+p8_c3*k_c_t1*x_V_T_C3*C3_Tcyt_total/(k_t_c*x_V_T_C3+C3_Tcyt_total+a_cell)*C3_Tcyt_total/(C3_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p8_c4*(a_k_C4_death+a_k_C4_therapy)*x_V_T_C4+p8_c4*k_c_t1*x_V_T_C4*C4_Tcyt_total/(k_t_c*x_V_T_C4+C4_Tcyt_total+a_cell)*C4_Tcyt_total/(C4_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC)+p8_c5*(a_k_C5_death+a_k_C5_therapy)*x_V_T_C5+p8_c5*k_c_t1*x_V_T_C5*C5_Tcyt_total/(k_t_c*x_V_T_C5+C5_Tcyt_total+a_cell)*C5_Tcyt_total/(C5_Tcyt_total+k_t_treg*Tregs_+a_cell)*(1-H_TGFb_Teff)*(1-H_PD1_C1)*(1-H_MDSC))   # Data S1 Reactions row 922: null -> V_T.P8
    r923 <- k_xp8_deg*x_V_T_P8*vol_V_T   # Data S1 Reactions row 923: V_T.P8 -> null
    r924 <- k_p8_up*x_V_T_APC*x_V_T_P8*vol_V_T   # Data S1 Reactions row 924: V_T.P8 -> null
    r925 <- k_p8_up*a_cell*x_V_T_P8*vol_v_e   # Data S1 Reactions row 925: null -> V_e.P8
    r926 <- k_antigen8_deg*x_V_e_P8*vol_v_e   # Data S1 Reactions row 926: V_e.P8 -> V_e.p8
    r927 <- k_epitope8_deg*x_V_e_p8*vol_v_e   # Data S1 Reactions row 927: V_e.p8 -> null
    r928 <- k_p8_on*x_V_e_p8*x_A_e_M1*vol_a_e   # Data S1 Reactions row 928: V_e.p8 + A_e.M1 -> A_e.M1p8
    r929 <- k_p8_d1*k_p8_on*x_A_e_M1p8*vol_a_e   # Data S1 Reactions row 929: A_e.M1p8 -> V_e.p8 + A_e.M1
    r930 <- k_p8_d1*k_p8_on*x_A_s_M1p8*vol_a_s   # Data S1 Reactions row 930: A_s.M1p8 -> A_s.M1
    r931 <- kexternalization_mhc*x_A_e_M1p8*vol_a_e   # Data S1 Reactions row 931: A_e.M1p8 -> A_s.M1p8
    r932 <- n_t8_clones*(p8_c1*(a_k_C1_death_Ln1+a_k_C1_therapy_Ln1)*x_V_T_Ln1_C1+p8_c1*k_c_t1*x_V_T_Ln1_C1*C1_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C1+C1_Tcyt_Ln1_total+a_cell)*C1_Tcyt_Ln1_total/(C1_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p8_c2*(a_k_C2_death_Ln1+a_k_C2_therapy_Ln1)*x_V_T_Ln1_C2+p8_c2*k_c_t1*x_V_T_Ln1_C2*C2_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C2+C2_Tcyt_Ln1_total+a_cell)*C2_Tcyt_Ln1_total/(C2_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p8_c3*(a_k_C3_death_Ln1+a_k_C3_therapy_Ln1)*x_V_T_Ln1_C3+p8_c3*k_c_t1*x_V_T_Ln1_C3*C3_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C3+C3_Tcyt_Ln1_total+a_cell)*C3_Tcyt_Ln1_total/(C3_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p8_c4*(a_k_C4_death_Ln1+a_k_C4_therapy_Ln1)*x_V_T_Ln1_C4+p8_c4*k_c_t1*x_V_T_Ln1_C4*C4_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C4+C4_Tcyt_Ln1_total+a_cell)*C4_Tcyt_Ln1_total/(C4_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1)+p8_c5*(a_k_C5_death_Ln1+a_k_C5_therapy_Ln1)*x_V_T_Ln1_C5+p8_c5*k_c_t1*x_V_T_Ln1_C5*C5_Tcyt_Ln1_total/(k_t_c*x_V_T_Ln1_C5+C5_Tcyt_Ln1_total+a_cell)*C5_Tcyt_Ln1_total/(C5_Tcyt_Ln1_total+k_t_treg*Tregs__Ln1+a_cell)*(1-H_TGFb_Teff_Ln1)*(1-H_PD1_C1_Ln1)*(1-H_MDSC_Ln1))   # Data S1 Reactions row 932: null -> V_T_Ln1.P8
    r933 <- k_xp8_deg*x_V_T_Ln1_P8*vol_V_T_Ln1   # Data S1 Reactions row 933: V_T_Ln1.P8 -> null
    r934 <- k_p8_up*x_V_T_Ln1_APC*x_V_T_Ln1_P8*vol_V_T_Ln1   # Data S1 Reactions row 934: V_T_Ln1.P8 -> null
    r935 <- k_p8_up*a_cell*x_V_T_Ln1_P8*vol_v_e_ln1   # Data S1 Reactions row 935: null -> V_e_Ln1.P8
    r936 <- k_antigen8_deg*x_V_e_Ln1_P8*vol_v_e_ln1   # Data S1 Reactions row 936: V_e_Ln1.P8 -> V_e_Ln1.p8
    r937 <- k_epitope8_deg*x_V_e_Ln1_p8*vol_v_e_ln1   # Data S1 Reactions row 937: V_e_Ln1.p8 -> null
    r938 <- k_p8_on*x_V_e_Ln1_p8*x_A_e_Ln1_M1*vol_a_e_ln1   # Data S1 Reactions row 938: V_e_Ln1.p8 + A_e_Ln1.M1 -> A_e_Ln1.M1p8
    r939 <- k_p8_d1*k_p8_on*x_A_e_Ln1_M1p8*vol_a_e_ln1   # Data S1 Reactions row 939: A_e_Ln1.M1p8 -> V_e_Ln1.p8 + A_e_Ln1.M1
    r940 <- k_p8_d1*k_p8_on*x_A_s_Ln1_M1p8*vol_a_s_ln1   # Data S1 Reactions row 940: A_s_Ln1.M1p8 -> A_s_Ln1.M1
    r941 <- kexternalization_mhc*x_A_e_Ln1_M1p8*vol_a_e_ln1   # Data S1 Reactions row 941: A_e_Ln1.M1p8 -> A_s_Ln1.M1p8
    r942 <- n_t8_clones*(p8_c1*(a_k_C1_death_Ln2+a_k_C1_therapy_Ln2)*x_V_T_Ln2_C1+p8_c1*k_c_t1*x_V_T_Ln2_C1*C1_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C1+C1_Tcyt_Ln2_total+a_cell)*C1_Tcyt_Ln2_total/(C1_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p8_c2*(a_k_C2_death_Ln2+a_k_C2_therapy_Ln2)*x_V_T_Ln2_C2+p8_c2*k_c_t1*x_V_T_Ln2_C2*C2_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C2+C2_Tcyt_Ln2_total+a_cell)*C2_Tcyt_Ln2_total/(C2_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p8_c3*(a_k_C3_death_Ln2+a_k_C3_therapy_Ln2)*x_V_T_Ln2_C3+p8_c3*k_c_t1*x_V_T_Ln2_C3*C3_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C3+C3_Tcyt_Ln2_total+a_cell)*C3_Tcyt_Ln2_total/(C3_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p8_c4*(a_k_C4_death_Ln2+a_k_C4_therapy_Ln2)*x_V_T_Ln2_C4+p8_c4*k_c_t1*x_V_T_Ln2_C4*C4_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C4+C4_Tcyt_Ln2_total+a_cell)*C4_Tcyt_Ln2_total/(C4_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2)+p8_c5*(a_k_C5_death_Ln2+a_k_C5_therapy_Ln2)*x_V_T_Ln2_C5+p8_c5*k_c_t1*x_V_T_Ln2_C5*C5_Tcyt_Ln2_total/(k_t_c*x_V_T_Ln2_C5+C5_Tcyt_Ln2_total+a_cell)*C5_Tcyt_Ln2_total/(C5_Tcyt_Ln2_total+k_t_treg*Tregs__Ln2+a_cell)*(1-H_TGFb_Teff_Ln2)*(1-H_PD1_C1_Ln2)*(1-H_MDSC_Ln2))   # Data S1 Reactions row 942: null -> V_T_Ln2.P8
    r943 <- k_xp8_deg*x_V_T_Ln2_P8*vol_V_T_Ln2   # Data S1 Reactions row 943: V_T_Ln2.P8 -> null
    r944 <- k_p8_up*x_V_T_Ln2_APC*x_V_T_Ln2_P8*vol_V_T_Ln2   # Data S1 Reactions row 944: V_T_Ln2.P8 -> null
    r945 <- k_p8_up*a_cell*x_V_T_Ln2_P8*vol_v_e_ln2   # Data S1 Reactions row 945: null -> V_e_Ln2.P8
    r946 <- k_antigen8_deg*x_V_e_Ln2_P8*vol_v_e_ln2   # Data S1 Reactions row 946: V_e_Ln2.P8 -> V_e_Ln2.p8
    r947 <- k_epitope8_deg*x_V_e_Ln2_p8*vol_v_e_ln2   # Data S1 Reactions row 947: V_e_Ln2.p8 -> null
    r948 <- k_p8_on*x_V_e_Ln2_p8*x_A_e_Ln2_M1*vol_a_e_ln2   # Data S1 Reactions row 948: V_e_Ln2.p8 + A_e_Ln2.M1 -> A_e_Ln2.M1p8
    r949 <- k_p8_d1*k_p8_on*x_A_e_Ln2_M1p8*vol_a_e_ln2   # Data S1 Reactions row 949: A_e_Ln2.M1p8 -> V_e_Ln2.p8 + A_e_Ln2.M1
    r950 <- k_p8_d1*k_p8_on*x_A_s_Ln2_M1p8*vol_a_s_ln2   # Data S1 Reactions row 950: A_s_Ln2.M1p8 -> A_s_Ln2.M1
    r951 <- kexternalization_mhc*x_A_e_Ln2_M1p8*vol_a_e_ln2   # Data S1 Reactions row 951: A_e_Ln2.M1p8 -> A_s_Ln2.M1p8
    r952 <- n_t8_clones*(p8_c1*(a_k_C1_death_other+a_k_C1_therapy_other)*x_V_T_other_C1+p8_c1*k_c_t1*x_V_T_other_C1*C1_Tcyt_other_total/(k_t_c*x_V_T_other_C1+C1_Tcyt_other_total+a_cell)*C1_Tcyt_other_total/(C1_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p8_c2*(a_k_C2_death_other+a_k_C2_therapy_other)*x_V_T_other_C2+p8_c2*k_c_t1*x_V_T_other_C2*C2_Tcyt_other_total/(k_t_c*x_V_T_other_C2+C2_Tcyt_other_total+a_cell)*C2_Tcyt_other_total/(C2_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p8_c3*(a_k_C3_death_other+a_k_C3_therapy_other)*x_V_T_other_C3+p8_c3*k_c_t1*x_V_T_other_C3*C3_Tcyt_other_total/(k_t_c*x_V_T_other_C3+C3_Tcyt_other_total+a_cell)*C3_Tcyt_other_total/(C3_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p8_c4*(a_k_C4_death_other+a_k_C4_therapy_other)*x_V_T_other_C4+p8_c4*k_c_t1*x_V_T_other_C4*C4_Tcyt_other_total/(k_t_c*x_V_T_other_C4+C4_Tcyt_other_total+a_cell)*C4_Tcyt_other_total/(C4_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other)+p8_c5*(a_k_C5_death_other+a_k_C5_therapy_other)*x_V_T_other_C5+p8_c5*k_c_t1*x_V_T_other_C5*C5_Tcyt_other_total/(k_t_c*x_V_T_other_C5+C5_Tcyt_other_total+a_cell)*C5_Tcyt_other_total/(C5_Tcyt_other_total+k_t_treg*Tregs__other+a_cell)*(1-H_TGFb_Teff_other)*(1-H_PD1_C1_other)*(1-H_MDSC_other))   # Data S1 Reactions row 952: null -> V_T_other.P8
    r953 <- k_xp8_deg*x_V_T_other_P8*vol_V_T_other   # Data S1 Reactions row 953: V_T_other.P8 -> null
    r954 <- k_p8_up*x_V_T_other_APC*x_V_T_other_P8*vol_V_T_other   # Data S1 Reactions row 954: V_T_other.P8 -> null
    r955 <- k_p8_up*a_cell*x_V_T_other_P8*vol_v_e_other   # Data S1 Reactions row 955: null -> V_e_other.P8
    r956 <- k_antigen8_deg*x_V_e_other_P8*vol_v_e_other   # Data S1 Reactions row 956: V_e_other.P8 -> V_e_other.p8
    r957 <- k_epitope8_deg*x_V_e_other_p8*vol_v_e_other   # Data S1 Reactions row 957: V_e_other.p8 -> null
    r958 <- k_p8_on*x_V_e_other_p8*x_A_e_other_M1*vol_a_e_other   # Data S1 Reactions row 958: V_e_other.p8 + A_e_other.M1 -> A_e_other.M1p8
    r959 <- k_p8_d1*k_p8_on*x_A_e_other_M1p8*vol_a_e_other   # Data S1 Reactions row 959: A_e_other.M1p8 -> V_e_other.p8 + A_e_other.M1
    r960 <- k_p8_d1*k_p8_on*x_A_s_other_M1p8*vol_a_s_other   # Data S1 Reactions row 960: A_s_other.M1p8 -> A_s_other.M1
    r961 <- kexternalization_mhc*x_A_e_other_M1p8*vol_a_e_other   # Data S1 Reactions row 961: A_e_other.M1p8 -> A_s_other.M1p8
    r962 <- k_cl_apd1*x_V_C_aPD1   # Data S1 Reactions row 962: V_C.aPD1 -> null
    r963 <- q_P_aPD1*(x_V_C_aPD1/f_volume_available_c_apd1-x_V_P_aPD1/f_volume_available_p_apd1)   # Data S1 Reactions row 963: V_C.aPD1 <-> V_P.aPD1
    r964 <- q_T_aPD1*(x_V_C_aPD1/f_volume_available_c_apd1-x_V_T_aPD1/f_volume_available_t_apd1)   # Data S1 Reactions row 964: V_C.aPD1 <-> V_T.aPD1
    r965 <- q_LD_aPD1*vol_V_T*x_V_T_aPD1/f_volume_available_t_apd1   # Data S1 Reactions row 965: V_T.aPD1 -> V_LN.aPD1
    r966 <- q_T_aPD1*(x_V_C_aPD1/f_volume_available_c_apd1-x_V_T_Ln1_aPD1/f_volume_available_t_apd1)   # Data S1 Reactions row 966: V_C.aPD1 <-> V_T_Ln1.aPD1
    r967 <- q_LD_aPD1*vol_V_T_Ln1*x_V_T_Ln1_aPD1/f_volume_available_t_apd1   # Data S1 Reactions row 967: V_T_Ln1.aPD1 -> V_LN_Ln1.aPD1
    r968 <- q_T_aPD1*(x_V_C_aPD1/f_volume_available_c_apd1-x_V_T_Ln2_aPD1/f_volume_available_t_apd1)   # Data S1 Reactions row 968: V_C.aPD1 <-> V_T_Ln2.aPD1
    r969 <- q_LD_aPD1*vol_V_T_Ln2*x_V_T_Ln2_aPD1/f_volume_available_t_apd1   # Data S1 Reactions row 969: V_T_Ln2.aPD1 -> V_LN_Ln1.aPD1
    r970 <- q_T_aPD1*(x_V_C_aPD1/f_volume_available_c_apd1-x_V_T_other_aPD1/f_volume_available_t_apd1)   # Data S1 Reactions row 970: V_C.aPD1 <-> V_T_other.aPD1
    r971 <- q_LD_aPD1*vol_V_T_other*x_V_T_other_aPD1/f_volume_available_t_apd1   # Data S1 Reactions row 971: V_T_other.aPD1 -> V_LN_Ln2.aPD1
    r972 <- q_lymph_node_apd1*(x_V_C_aPD1/f_volume_available_c_apd1-x_V_LN_aPD1/f_volume_available_ln_apd1)   # Data S1 Reactions row 972: V_C.aPD1 <-> V_LN.aPD1
    r973 <- q_LD_aPD1*vol_V_T*x_V_LN_aPD1/f_volume_available_ln_apd1   # Data S1 Reactions row 973: V_LN.aPD1 -> V_C.aPD1
    r974 <- q_lymph_node_apd1*(x_V_C_aPD1/f_volume_available_c_apd1-x_V_LN_Ln1_aPD1/f_volume_available_ln_apd1)   # Data S1 Reactions row 974: V_C.aPD1 <-> V_LN_Ln1.aPD1
    r975 <- q_LD_aPD1*vol_V_T_Ln1*x_V_LN_Ln1_aPD1/f_volume_available_ln_apd1   # Data S1 Reactions row 975: V_LN_Ln1.aPD1 -> V_C.aPD1
    r976 <- q_lymph_node_apd1*(x_V_C_aPD1/f_volume_available_c_apd1-x_V_LN_Ln2_aPD1/f_volume_available_ln_apd1)   # Data S1 Reactions row 976: V_C.aPD1 <-> V_LN_Ln2.aPD1
    r977 <- q_LD_aPD1*vol_V_T_Ln2*x_V_LN_Ln2_aPD1/f_volume_available_ln_apd1   # Data S1 Reactions row 977: V_LN_Ln2.aPD1 -> V_C.aPD1
    r978 <- k_cl_apdl1*x_V_C_aPDL1   # Data S1 Reactions row 978: V_C.aPDL1 -> null
    r979 <- q_P_aPDL1*(x_V_C_aPDL1/f_volume_available_c_apdl1-x_V_P_aPDL1/f_volume_available_p_apdl1)   # Data S1 Reactions row 979: V_C.aPDL1 <-> V_P.aPDL1
    r980 <- q_T_aPDL1*(x_V_C_aPDL1/f_volume_available_c_apdl1-x_V_T_aPDL1/f_volume_available_t_apdl1)   # Data S1 Reactions row 980: V_C.aPDL1 <-> V_T.aPDL1
    r981 <- q_LD_aPDL1*vol_V_T*x_V_T_aPDL1/f_volume_available_t_apdl1   # Data S1 Reactions row 981: V_T.aPDL1 -> V_LN.aPDL1
    r982 <- q_T_aPDL1*(x_V_C_aPDL1/f_volume_available_c_apdl1-x_V_T_Ln1_aPDL1/f_volume_available_t_apdl1)   # Data S1 Reactions row 982: V_C.aPDL1 <-> V_T_Ln1.aPDL1
    r983 <- q_LD_aPDL1*vol_V_T_Ln1*x_V_T_Ln1_aPDL1/f_volume_available_t_apdl1   # Data S1 Reactions row 983: V_T_Ln1.aPDL1 -> V_LN_Ln1.aPDL1
    r984 <- q_T_aPDL1*(x_V_C_aPDL1/f_volume_available_c_apdl1-x_V_T_Ln2_aPDL1/f_volume_available_t_apdl1)   # Data S1 Reactions row 984: V_C.aPDL1 <-> V_T_Ln2.aPDL1
    r985 <- q_LD_aPDL1*vol_V_T_Ln2*x_V_T_Ln2_aPDL1/f_volume_available_t_apdl1   # Data S1 Reactions row 985: V_T_Ln2.aPDL1 -> V_LN_Ln1.aPDL1
    r986 <- q_T_aPDL1*(x_V_C_aPDL1/f_volume_available_c_apdl1-x_V_T_other_aPDL1/f_volume_available_t_apdl1)   # Data S1 Reactions row 986: V_C.aPDL1 <-> V_T_other.aPDL1
    r987 <- q_LD_aPDL1*vol_V_T_other*x_V_T_other_aPDL1/f_volume_available_t_apdl1   # Data S1 Reactions row 987: V_T_other.aPDL1 -> V_LN_Ln2.aPDL1
    r988 <- q_lymph_node_apdl1*(x_V_C_aPDL1/f_volume_available_c_apdl1-x_V_LN_aPDL1/f_volume_available_ln_apdl1)   # Data S1 Reactions row 988: V_C.aPDL1 <-> V_LN.aPDL1
    r989 <- q_LD_aPDL1*vol_V_T*x_V_LN_aPDL1/f_volume_available_ln_apdl1   # Data S1 Reactions row 989: V_LN.aPDL1 -> V_C.aPDL1
    r990 <- q_lymph_node_apdl1*(x_V_C_aPDL1/f_volume_available_c_apdl1-x_V_LN_Ln1_aPDL1/f_volume_available_ln_apdl1)   # Data S1 Reactions row 990: V_C.aPDL1 <-> V_LN_Ln1.aPDL1
    r991 <- q_LD_aPDL1*vol_V_T_Ln1*x_V_LN_Ln1_aPDL1/f_volume_available_ln_apdl1   # Data S1 Reactions row 991: V_LN_Ln1.aPDL1 -> V_C.aPDL1
    r992 <- q_lymph_node_apdl1*(x_V_C_aPDL1/f_volume_available_c_apdl1-x_V_LN_Ln2_aPDL1/f_volume_available_ln_apdl1)   # Data S1 Reactions row 992: V_C.aPDL1 <-> V_LN_Ln2.aPDL1
    r993 <- q_LD_aPDL1*vol_V_T_Ln2*x_V_LN_Ln2_aPDL1/f_volume_available_ln_apdl1   # Data S1 Reactions row 993: V_LN_Ln2.aPDL1 -> V_C.aPDL1
    r994 <- k_cl_actla4*x_V_C_aCTLA4   # Data S1 Reactions row 994: V_C.aCTLA4 -> null
    r995 <- q_P_aCTLA4*(x_V_C_aCTLA4/f_volume_available_c_actla4-x_V_P_aCTLA4/f_volume_available_p_actla4)   # Data S1 Reactions row 995: V_C.aCTLA4 <-> V_P.aCTLA4
    r996 <- q_T_aCTLA4*(x_V_C_aCTLA4/f_volume_available_c_actla4-x_V_T_aCTLA4/f_volume_available_t_actla4)   # Data S1 Reactions row 996: V_C.aCTLA4 <-> V_T.aCTLA4
    r997 <- q_LD_aCTLA4*vol_V_T*x_V_T_aCTLA4/f_volume_available_t_actla4   # Data S1 Reactions row 997: V_T.aCTLA4 -> V_LN.aCTLA4
    r998 <- q_T_aCTLA4*(x_V_C_aCTLA4/f_volume_available_c_actla4-x_V_T_Ln1_aCTLA4/f_volume_available_t_actla4)   # Data S1 Reactions row 998: V_C.aCTLA4 <-> V_T_Ln1.aCTLA4
    r999 <- q_LD_aCTLA4*vol_V_T_Ln1*x_V_T_Ln1_aCTLA4/f_volume_available_t_actla4   # Data S1 Reactions row 999: V_T_Ln1.aCTLA4 -> V_LN_Ln1.aCTLA4
    r1000 <- q_T_aCTLA4*(x_V_C_aCTLA4/f_volume_available_c_actla4-x_V_T_Ln2_aCTLA4/f_volume_available_t_actla4)   # Data S1 Reactions row 1000: V_C.aCTLA4 <-> V_T_Ln2.aCTLA4
    r1001 <- q_LD_aCTLA4*vol_V_T_Ln2*x_V_T_Ln2_aCTLA4/f_volume_available_t_actla4   # Data S1 Reactions row 1001: V_T_Ln2.aCTLA4 -> V_LN_Ln1.aCTLA4
    r1002 <- q_T_aCTLA4*(x_V_C_aCTLA4/f_volume_available_c_actla4-x_V_T_other_aCTLA4/f_volume_available_t_actla4)   # Data S1 Reactions row 1002: V_C.aCTLA4 <-> V_T_other.aCTLA4
    r1003 <- q_LD_aCTLA4*vol_V_T_other*x_V_T_other_aCTLA4/f_volume_available_t_actla4   # Data S1 Reactions row 1003: V_T_other.aCTLA4 -> V_LN_Ln2.aCTLA4
    r1004 <- q_lymph_node_actla4*(x_V_C_aCTLA4/f_volume_available_c_actla4-x_V_LN_aCTLA4/f_volume_available_ln_actla4)   # Data S1 Reactions row 1004: V_C.aCTLA4 <-> V_LN.aCTLA4
    r1005 <- q_LD_aCTLA4*vol_V_T*x_V_LN_aCTLA4/f_volume_available_ln_actla4   # Data S1 Reactions row 1005: V_LN.aCTLA4 -> V_C.aCTLA4
    r1006 <- q_lymph_node_actla4*(x_V_C_aCTLA4/f_volume_available_c_actla4-x_V_LN_Ln1_aCTLA4/f_volume_available_ln_actla4)   # Data S1 Reactions row 1006: V_C.aCTLA4 <-> V_LN_Ln1.aCTLA4
    r1007 <- q_LD_aCTLA4*vol_V_T_Ln1*x_V_LN_Ln1_aCTLA4/f_volume_available_ln_actla4   # Data S1 Reactions row 1007: V_LN_Ln1.aCTLA4 -> V_C.aCTLA4
    r1008 <- q_lymph_node_actla4*(x_V_C_aCTLA4/f_volume_available_c_actla4-x_V_LN_Ln2_aCTLA4/f_volume_available_ln_actla4)   # Data S1 Reactions row 1008: V_C.aCTLA4 <-> V_LN_Ln2.aCTLA4
    r1009 <- q_LD_aCTLA4*vol_V_T_Ln2*x_V_LN_Ln2_aCTLA4/f_volume_available_ln_actla4   # Data S1 Reactions row 1009: V_LN_Ln2.aCTLA4 -> V_C.aCTLA4
    r1010 <- k_out_pdl1*x_V_T_IFNg/(x_V_T_IFNg+a_IFNg_50_ind)*(1-x_syn_T_C1_PDL1_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell))   # Data S1 Reactions row 1010: null -> syn_T_C1.PDL1
    r1011 <- k_out_pdl1*r_pdl2c1*x_V_T_IFNg/(x_V_T_IFNg+a_IFNg_50_ind)*(1-x_syn_T_C1_PDL2_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell*r_pdl2c1))   # Data S1 Reactions row 1011: null -> syn_T_C1.PDL2
    r1012 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell-x_syn_T_C1_PDL1_total))*vol_syn_t_c1   # Data S1 Reactions row 1012: null -> syn_T_C1.PDL1
    r1013 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell*r_pdl2c1-x_syn_T_C1_PDL2_total))*vol_syn_t_c1   # Data S1 Reactions row 1013: null -> syn_T_C1.PDL2
    r1014 <- (kon_pd1_pdl1*x_syn_T_C1_PD1*x_syn_T_C1_PDL1-koff_pd1_pdl1*x_syn_T_C1_PD1_PDL1)*vol_syn_t_c1   # Data S1 Reactions row 1014: syn_T_C1.PD1 + syn_T_C1.PDL1 <-> syn_T_C1.PD1_PDL1
    r1015 <- (kon_pd1_pdl2*x_syn_T_C1_PD1*x_syn_T_C1_PDL2-koff_pd1_pdl2*x_syn_T_C1_PD1_PDL2)*vol_syn_t_c1   # Data S1 Reactions row 1015: syn_T_C1.PD1 + syn_T_C1.PDL2 <-> syn_T_C1.PD1_PDL2
    r1016 <- (2*kon_pd1_apd1*(x_syn_T_C1_PD1*x_V_T_aPD1/f_volume_available_t_apd1)-koff_pd1_apd1*x_syn_T_C1_PD1_aPD1)*vol_syn_t_c1   # Data S1 Reactions row 1016: syn_T_C1.PD1 <-> syn_T_C1.PD1_aPD1
    r1017 <- (crossarm_efficiency_pd1_apd1*kon_pd1_apd1*(x_syn_T_C1_PD1*x_syn_T_C1_PD1_aPD1)-2*koff_pd1_apd1*x_syn_T_C1_PD1_aPD1_PD1)*vol_syn_t_c1   # Data S1 Reactions row 1017: syn_T_C1.PD1_aPD1 + syn_T_C1.PD1 <-> syn_T_C1.PD1_aPD1_PD1
    r1018 <- (2*kon_pdl1_apdl1*(x_syn_T_C1_PDL1*x_V_T_aPDL1/f_volume_available_t_apdl1)-koff_pdl1_apdl1*x_syn_T_C1_PDL1_aPDL1)*vol_syn_t_c1   # Data S1 Reactions row 1018: syn_T_C1.PDL1 <-> syn_T_C1.PDL1_aPDL1
    r1019 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_T_C1_PDL1*x_syn_T_C1_PDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_T_C1_PDL1_aPDL1_PDL1)*vol_syn_t_c1   # Data S1 Reactions row 1019: syn_T_C1.PDL1_aPDL1 + syn_T_C1.PDL1 <-> syn_T_C1.PDL1_aPDL1_PDL1
    r1020 <- (2*kon_cd28_cd80*x_syn_T_C1_CD28*x_syn_T_C1_CD80-koff_cd28_cd80*x_syn_T_C1_CD28_CD80)*vol_syn_t_c1   # Data S1 Reactions row 1020: syn_T_C1.CD28 + syn_T_C1.CD80 <-> syn_T_C1.CD28_CD80
    r1021 <- (kon_cd28_cd80*x_syn_T_C1_CD28*x_syn_T_C1_CD28_CD80-2*koff_cd28_cd80*x_syn_T_C1_CD28_CD80_CD28)*vol_syn_t_c1   # Data S1 Reactions row 1021: syn_T_C1.CD28_CD80 + syn_T_C1.CD28 <-> syn_T_C1.CD28_CD80_CD28
    r1022 <- (kon_cd28_cd86*x_syn_T_C1_CD28*x_syn_T_C1_CD86-koff_cd28_cd86*x_syn_T_C1_CD28_CD86)*vol_syn_t_c1   # Data S1 Reactions row 1022: syn_T_C1.CD28 + syn_T_C1.CD86 <-> syn_T_C1.CD28_CD86
    r1023 <- (4*kon_ctla4_cd80*x_syn_T_C1_CTLA4*x_syn_T_C1_CD80-koff_ctla4_cd80*x_syn_T_C1_CD80_CTLA4)*vol_syn_t_c1   # Data S1 Reactions row 1023: syn_T_C1.CTLA4 + syn_T_C1.CD80 <-> syn_T_C1.CD80_CTLA4
    r1024 <- (2*kon_ctla4_cd80*x_syn_T_C1_CTLA4*x_syn_T_C1_CD80_CTLA4-2*koff_ctla4_cd80*x_syn_T_C1_CTLA4_CD80_CTLA4)*vol_syn_t_c1   # Data S1 Reactions row 1024: syn_T_C1.CTLA4 + syn_T_C1.CD80_CTLA4 <-> syn_T_C1.CTLA4_CD80_CTLA4
    r1025 <- (4*kon_ctla4_cd80*x_syn_T_C1_CD80*x_syn_T_C1_CTLA4_CD80_CTLA4-koff_ctla4_cd80*x_syn_T_C1_CD80_CTLA4_CD80_CTLA4)*vol_syn_t_c1   # Data S1 Reactions row 1025: syn_T_C1.CD80 + syn_T_C1.CTLA4_CD80_CTLA4 <-> syn_T_C1.CD80_CTLA4_CD80_CTLA4
    r1026 <- (2*kon_ctla4_cd80*x_syn_T_C1_CD80_CTLA4*x_syn_T_C1_CD80-2*koff_ctla4_cd80*x_syn_T_C1_CD80_CTLA4_CD80)*vol_syn_t_c1   # Data S1 Reactions row 1026: syn_T_C1.CD80_CTLA4 + syn_T_C1.CD80 <-> syn_T_C1.CD80_CTLA4_CD80
    r1027 <- (4*kon_ctla4_cd80*x_syn_T_C1_CTLA4*x_syn_T_C1_CD80_CTLA4_CD80-koff_ctla4_cd80*x_syn_T_C1_CD80_CTLA4_CD80_CTLA4)*vol_syn_t_c1   # Data S1 Reactions row 1027: syn_T_C1.CTLA4 + syn_T_C1.CD80_CTLA4_CD80 <-> syn_T_C1.CD80_CTLA4_CD80_CTLA4
    r1028 <- (2*kon_ctla4_cd86*x_syn_T_C1_CTLA4*x_syn_T_C1_CD86-koff_ctla4_cd86*x_syn_T_C1_CD86_CTLA4)*vol_syn_t_c1   # Data S1 Reactions row 1028: syn_T_C1.CTLA4 + syn_T_C1.CD86 <-> syn_T_C1.CD86_CTLA4
    r1029 <- (kon_ctla4_cd86*x_syn_T_C1_CD86_CTLA4*x_syn_T_C1_CD86-2*koff_ctla4_cd86*x_syn_T_C1_CD86_CTLA4_CD86)*vol_syn_t_c1   # Data S1 Reactions row 1029: syn_T_C1.CD86_CTLA4 + syn_T_C1.CD86 <-> syn_T_C1.CD86_CTLA4_CD86
    r1030 <- (4*kon_ctla4_actla4*(x_syn_T_C1_CTLA4*x_V_T_aCTLA4/f_volume_available_t_actla4)-koff_ctla4_actla4*x_syn_T_C1_CTLA4_aCTLA4)*vol_syn_t_c1   # Data S1 Reactions row 1030: syn_T_C1.CTLA4 <-> syn_T_C1.CTLA4_aCTLA4
    r1031 <- (2*crossarm_efficiency_ctla4_actla4*kon_ctla4_actla4*(x_syn_T_C1_CTLA4*x_syn_T_C1_CTLA4_aCTLA4)-2*koff_ctla4_actla4*x_syn_T_C1_CTLA4_aCTLA4_CTLA4)*vol_syn_t_c1   # Data S1 Reactions row 1031: syn_T_C1.CTLA4_aCTLA4 + syn_T_C1.CTLA4 <-> syn_T_C1.CTLA4_aCTLA4_CTLA4
    r1032 <- (kon_cd80_cd80*x_syn_T_C1_CD80m*x_syn_T_C1_CD80m-koff_cd80_cd80*x_syn_T_C1_CD80)*vol_syn_t_c1   # Data S1 Reactions row 1032: syn_T_C1.CD80m + syn_T_C1.CD80m <-> syn_T_C1.CD80
    r1033 <- (kon_cd80_pdl1*x_syn_T_C1_CD80m*x_syn_T_C1_PDL1-koff_cd80_pdl1*x_syn_T_C1_PDL1_CD80)*vol_syn_t_c1   # Data S1 Reactions row 1033: syn_T_C1.CD80m + syn_T_C1.PDL1 <-> syn_T_C1.PDL1_CD80
    r1034 <- (kon_cd28_cd80*x_syn_T_C1_PDL1_CD80*x_syn_T_C1_CD28-koff_cd28_cd80*x_syn_T_C1_PDL1_CD80_CD28)*vol_syn_t_c1   # Data S1 Reactions row 1034: syn_T_C1.PDL1_CD80 + syn_T_C1.CD28 <-> syn_T_C1.PDL1_CD80_CD28
    r1035 <- (2*kon_ctla4_cd80*x_syn_T_C1_PDL1_CD80*x_syn_T_C1_CTLA4-koff_ctla4_cd80*x_syn_T_C1_PDL1_CD80_CTLA4)*vol_syn_t_c1   # Data S1 Reactions row 1035: syn_T_C1.PDL1_CD80 + syn_T_C1.CTLA4 <-> syn_T_C1.PDL1_CD80_CTLA4
    r1036 <- (2*kon_pdl1_apdl1*(x_syn_T_C1_TPDL1*x_V_T_aPDL1/f_volume_available_t_apdl1)-koff_pdl1_apdl1*x_syn_T_C1_TPDL1_aPDL1)*vol_syn_t_c1   # Data S1 Reactions row 1036: syn_T_C1.TPDL1 <-> syn_T_C1.TPDL1_aPDL1
    r1037 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_T_C1_TPDL1*x_syn_T_C1_TPDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_T_C1_TPDL1_aPDL1_TPDL1)*vol_syn_t_c1   # Data S1 Reactions row 1037: syn_T_C1.TPDL1_aPDL1 + syn_T_C1.TPDL1 <-> syn_T_C1.TPDL1_aPDL1_TPDL1
    r1038 <- k_out_pdl1*x_V_T_Ln1_IFNg/(x_V_T_Ln1_IFNg+a_IFNg_50_ind)*(1-x_syn_T_C1_Ln1_PDL1_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell))   # Data S1 Reactions row 1038: null -> syn_T_C1_Ln1.PDL1
    r1039 <- k_out_pdl1*r_pdl2c1*x_V_T_Ln1_IFNg/(x_V_T_Ln1_IFNg+a_IFNg_50_ind)*(1-x_syn_T_C1_Ln1_PDL2_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell*r_pdl2c1))   # Data S1 Reactions row 1039: null -> syn_T_C1_Ln1.PDL2
    r1040 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell-x_syn_T_C1_Ln1_PDL1_total))*vol_syn_t_c1_ln1   # Data S1 Reactions row 1040: null -> syn_T_C1_Ln1.PDL1
    r1041 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell*r_pdl2c1-x_syn_T_C1_Ln1_PDL2_total))*vol_syn_t_c1_ln1   # Data S1 Reactions row 1041: null -> syn_T_C1_Ln1.PDL2
    r1042 <- (kon_pd1_pdl1*x_syn_T_C1_Ln1_PD1*x_syn_T_C1_Ln1_PDL1-koff_pd1_pdl1*x_syn_T_C1_Ln1_PD1_PDL1)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1042: syn_T_C1_Ln1.PD1 + syn_T_C1_Ln1.PDL1 <-> syn_T_C1_Ln1.PD1_PDL1
    r1043 <- (kon_pd1_pdl2*x_syn_T_C1_Ln1_PD1*x_syn_T_C1_Ln1_PDL2-koff_pd1_pdl2*x_syn_T_C1_Ln1_PD1_PDL2)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1043: syn_T_C1_Ln1.PD1 + syn_T_C1_Ln1.PDL2 <-> syn_T_C1_Ln1.PD1_PDL2
    r1044 <- (2*kon_pd1_apd1*(x_syn_T_C1_Ln1_PD1*x_V_T_Ln1_aPD1/f_volume_available_t_apd1)-koff_pd1_apd1*x_syn_T_C1_Ln1_PD1_aPD1)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1044: syn_T_C1_Ln1.PD1 <-> syn_T_C1_Ln1.PD1_aPD1
    r1045 <- (crossarm_efficiency_pd1_apd1*kon_pd1_apd1*(x_syn_T_C1_Ln1_PD1*x_syn_T_C1_Ln1_PD1_aPD1)-2*koff_pd1_apd1*x_syn_T_C1_Ln1_PD1_aPD1_PD1)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1045: syn_T_C1_Ln1.PD1_aPD1 + syn_T_C1_Ln1.PD1 <-> syn_T_C1_Ln1.PD1_aPD1_PD1
    r1046 <- (2*kon_pdl1_apdl1*(x_syn_T_C1_Ln1_PDL1*x_V_T_Ln1_aPDL1/f_volume_available_t_apdl1)-koff_pdl1_apdl1*x_syn_T_C1_Ln1_PDL1_aPDL1)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1046: syn_T_C1_Ln1.PDL1 <-> syn_T_C1_Ln1.PDL1_aPDL1
    r1047 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_T_C1_Ln1_PDL1*x_syn_T_C1_Ln1_PDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_T_C1_Ln1_PDL1_aPDL1_PDL1)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1047: syn_T_C1_Ln1.PDL1_aPDL1 + syn_T_C1_Ln1.PDL1 <-> syn_T_C1_Ln1.PDL1_aPDL1_PDL1
    r1048 <- (2*kon_cd28_cd80*x_syn_T_C1_Ln1_CD28*x_syn_T_C1_Ln1_CD80-koff_cd28_cd80*x_syn_T_C1_Ln1_CD28_CD80)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1048: syn_T_C1_Ln1.CD28 + syn_T_C1_Ln1.CD80 <-> syn_T_C1_Ln1.CD28_CD80
    r1049 <- (kon_cd28_cd80*x_syn_T_C1_Ln1_CD28*x_syn_T_C1_Ln1_CD28_CD80-2*koff_cd28_cd80*x_syn_T_C1_Ln1_CD28_CD80_CD28)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1049: syn_T_C1_Ln1.CD28_CD80 + syn_T_C1_Ln1.CD28 <-> syn_T_C1_Ln1.CD28_CD80_CD28
    r1050 <- (kon_cd28_cd86*x_syn_T_C1_Ln1_CD28*x_syn_T_C1_Ln1_CD86-koff_cd28_cd86*x_syn_T_C1_Ln1_CD28_CD86)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1050: syn_T_C1_Ln1.CD28 + syn_T_C1_Ln1.CD86 <-> syn_T_C1_Ln1.CD28_CD86
    r1051 <- (4*kon_ctla4_cd80*x_syn_T_C1_Ln1_CTLA4*x_syn_T_C1_Ln1_CD80-koff_ctla4_cd80*x_syn_T_C1_Ln1_CD80_CTLA4)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1051: syn_T_C1_Ln1.CTLA4 + syn_T_C1_Ln1.CD80 <-> syn_T_C1_Ln1.CD80_CTLA4
    r1052 <- (2*kon_ctla4_cd80*x_syn_T_C1_Ln1_CTLA4*x_syn_T_C1_Ln1_CD80_CTLA4-2*koff_ctla4_cd80*x_syn_T_C1_Ln1_CTLA4_CD80_CTLA4)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1052: syn_T_C1_Ln1.CTLA4 + syn_T_C1_Ln1.CD80_CTLA4 <-> syn_T_C1_Ln1.CTLA4_CD80_CTLA4
    r1053 <- (4*kon_ctla4_cd80*x_syn_T_C1_Ln1_CD80*x_syn_T_C1_Ln1_CTLA4_CD80_CTLA4-koff_ctla4_cd80*x_syn_T_C1_Ln1_CD80_CTLA4_CD80_CTLA4)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1053: syn_T_C1_Ln1.CD80 + syn_T_C1_Ln1.CTLA4_CD80_CTLA4 <-> syn_T_C1_Ln1.CD80_CTLA4_CD80_CTLA4
    r1054 <- (2*kon_ctla4_cd80*x_syn_T_C1_Ln1_CD80_CTLA4*x_syn_T_C1_Ln1_CD80-2*koff_ctla4_cd80*x_syn_T_C1_Ln1_CD80_CTLA4_CD80)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1054: syn_T_C1_Ln1.CD80_CTLA4 + syn_T_C1_Ln1.CD80 <-> syn_T_C1_Ln1.CD80_CTLA4_CD80
    r1055 <- (4*kon_ctla4_cd80*x_syn_T_C1_Ln1_CTLA4*x_syn_T_C1_Ln1_CD80_CTLA4_CD80-koff_ctla4_cd80*x_syn_T_C1_Ln1_CD80_CTLA4_CD80_CTLA4)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1055: syn_T_C1_Ln1.CTLA4 + syn_T_C1_Ln1.CD80_CTLA4_CD80 <-> syn_T_C1_Ln1.CD80_CTLA4_CD80_CTLA4
    r1056 <- (2*kon_ctla4_cd86*x_syn_T_C1_Ln1_CTLA4*x_syn_T_C1_Ln1_CD86-koff_ctla4_cd86*x_syn_T_C1_Ln1_CD86_CTLA4)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1056: syn_T_C1_Ln1.CTLA4 + syn_T_C1_Ln1.CD86 <-> syn_T_C1_Ln1.CD86_CTLA4
    r1057 <- (kon_ctla4_cd86*x_syn_T_C1_Ln1_CD86_CTLA4*x_syn_T_C1_Ln1_CD86-2*koff_ctla4_cd86*x_syn_T_C1_Ln1_CD86_CTLA4_CD86)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1057: syn_T_C1_Ln1.CD86_CTLA4 + syn_T_C1_Ln1.CD86 <-> syn_T_C1_Ln1.CD86_CTLA4_CD86
    r1058 <- (4*kon_ctla4_actla4*(x_syn_T_C1_Ln1_CTLA4*x_V_T_Ln1_aCTLA4/f_volume_available_t_actla4)-koff_ctla4_actla4*x_syn_T_C1_Ln1_CTLA4_aCTLA4)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1058: syn_T_C1_Ln1.CTLA4 <-> syn_T_C1_Ln1.CTLA4_aCTLA4
    r1059 <- (2*crossarm_efficiency_ctla4_actla4*kon_ctla4_actla4*(x_syn_T_C1_Ln1_CTLA4*x_syn_T_C1_Ln1_CTLA4_aCTLA4)-2*koff_ctla4_actla4*x_syn_T_C1_Ln1_CTLA4_aCTLA4_CTLA4)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1059: syn_T_C1_Ln1.CTLA4_aCTLA4 + syn_T_C1_Ln1.CTLA4 <-> syn_T_C1_Ln1.CTLA4_aCTLA4_CTLA4
    r1060 <- (kon_cd80_cd80*x_syn_T_C1_Ln1_CD80m*x_syn_T_C1_Ln1_CD80m-koff_cd80_cd80*x_syn_T_C1_Ln1_CD80)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1060: syn_T_C1_Ln1.CD80m + syn_T_C1_Ln1.CD80m <-> syn_T_C1_Ln1.CD80
    r1061 <- (kon_cd80_pdl1*x_syn_T_C1_Ln1_CD80m*x_syn_T_C1_Ln1_PDL1-koff_cd80_pdl1*x_syn_T_C1_Ln1_PDL1_CD80)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1061: syn_T_C1_Ln1.CD80m + syn_T_C1_Ln1.PDL1 <-> syn_T_C1_Ln1.PDL1_CD80
    r1062 <- (kon_cd28_cd80*x_syn_T_C1_Ln1_PDL1_CD80*x_syn_T_C1_Ln1_CD28-koff_cd28_cd80*x_syn_T_C1_Ln1_PDL1_CD80_CD28)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1062: syn_T_C1_Ln1.PDL1_CD80 + syn_T_C1_Ln1.CD28 <-> syn_T_C1_Ln1.PDL1_CD80_CD28
    r1063 <- (2*kon_ctla4_cd80*x_syn_T_C1_Ln1_PDL1_CD80*x_syn_T_C1_Ln1_CTLA4-koff_ctla4_cd80*x_syn_T_C1_Ln1_PDL1_CD80_CTLA4)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1063: syn_T_C1_Ln1.PDL1_CD80 + syn_T_C1_Ln1.CTLA4 <-> syn_T_C1_Ln1.PDL1_CD80_CTLA4
    r1064 <- (2*kon_pdl1_apdl1*(x_syn_T_C1_Ln1_TPDL1*x_V_T_Ln1_aPDL1/f_volume_available_t_apdl1)-koff_pdl1_apdl1*x_syn_T_C1_Ln1_TPDL1_aPDL1)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1064: syn_T_C1_Ln1.TPDL1 <-> syn_T_C1_Ln1.TPDL1_aPDL1
    r1065 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_T_C1_Ln1_TPDL1*x_syn_T_C1_Ln1_TPDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_T_C1_Ln1_TPDL1_aPDL1_TPDL1)*vol_syn_t_c1_ln1   # Data S1 Reactions row 1065: syn_T_C1_Ln1.TPDL1_aPDL1 + syn_T_C1_Ln1.TPDL1 <-> syn_T_C1_Ln1.TPDL1_aPDL1_TPDL1
    r1066 <- k_out_pdl1*x_V_T_Ln2_IFNg/(x_V_T_Ln2_IFNg+a_IFNg_50_ind)*(1-x_syn_T_C1_Ln2_PDL1_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell))   # Data S1 Reactions row 1066: null -> syn_T_C1_Ln2.PDL1
    r1067 <- k_out_pdl1*r_pdl2c1*x_V_T_Ln2_IFNg/(x_V_T_Ln2_IFNg+a_IFNg_50_ind)*(1-x_syn_T_C1_Ln2_PDL2_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell*r_pdl2c1))   # Data S1 Reactions row 1067: null -> syn_T_C1_Ln2.PDL2
    r1068 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell-x_syn_T_C1_Ln2_PDL1_total))*vol_syn_t_c1_ln2   # Data S1 Reactions row 1068: null -> syn_T_C1_Ln2.PDL1
    r1069 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell*r_pdl2c1-x_syn_T_C1_Ln2_PDL2_total))*vol_syn_t_c1_ln2   # Data S1 Reactions row 1069: null -> syn_T_C1_Ln2.PDL2
    r1070 <- (kon_pd1_pdl1*x_syn_T_C1_Ln2_PD1*x_syn_T_C1_Ln2_PDL1-koff_pd1_pdl1*x_syn_T_C1_Ln2_PD1_PDL1)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1070: syn_T_C1_Ln2.PD1 + syn_T_C1_Ln2.PDL1 <-> syn_T_C1_Ln2.PD1_PDL1
    r1071 <- (kon_pd1_pdl2*x_syn_T_C1_Ln2_PD1*x_syn_T_C1_Ln2_PDL2-koff_pd1_pdl2*x_syn_T_C1_Ln2_PD1_PDL2)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1071: syn_T_C1_Ln2.PD1 + syn_T_C1_Ln2.PDL2 <-> syn_T_C1_Ln2.PD1_PDL2
    r1072 <- (2*kon_pd1_apd1*(x_syn_T_C1_Ln2_PD1*x_V_T_Ln2_aPD1/f_volume_available_t_apd1)-koff_pd1_apd1*x_syn_T_C1_Ln2_PD1_aPD1)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1072: syn_T_C1_Ln2.PD1 <-> syn_T_C1_Ln2.PD1_aPD1
    r1073 <- (crossarm_efficiency_pd1_apd1*kon_pd1_apd1*(x_syn_T_C1_Ln2_PD1*x_syn_T_C1_Ln2_PD1_aPD1)-2*koff_pd1_apd1*x_syn_T_C1_Ln2_PD1_aPD1_PD1)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1073: syn_T_C1_Ln2.PD1_aPD1 + syn_T_C1_Ln2.PD1 <-> syn_T_C1_Ln2.PD1_aPD1_PD1
    r1074 <- (2*kon_pdl1_apdl1*(x_syn_T_C1_Ln2_PDL1*x_V_T_Ln2_aPDL1/f_volume_available_t_apdl1)-koff_pdl1_apdl1*x_syn_T_C1_Ln2_PDL1_aPDL1)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1074: syn_T_C1_Ln2.PDL1 <-> syn_T_C1_Ln2.PDL1_aPDL1
    r1075 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_T_C1_Ln2_PDL1*x_syn_T_C1_Ln2_PDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_T_C1_Ln2_PDL1_aPDL1_PDL1)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1075: syn_T_C1_Ln2.PDL1_aPDL1 + syn_T_C1_Ln2.PDL1 <-> syn_T_C1_Ln2.PDL1_aPDL1_PDL1
    r1076 <- (2*kon_cd28_cd80*x_syn_T_C1_Ln2_CD28*x_syn_T_C1_Ln2_CD80-koff_cd28_cd80*x_syn_T_C1_Ln2_CD28_CD80)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1076: syn_T_C1_Ln2.CD28 + syn_T_C1_Ln2.CD80 <-> syn_T_C1_Ln2.CD28_CD80
    r1077 <- (kon_cd28_cd80*x_syn_T_C1_Ln2_CD28*x_syn_T_C1_Ln2_CD28_CD80-2*koff_cd28_cd80*x_syn_T_C1_Ln2_CD28_CD80_CD28)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1077: syn_T_C1_Ln2.CD28_CD80 + syn_T_C1_Ln2.CD28 <-> syn_T_C1_Ln2.CD28_CD80_CD28
    r1078 <- (kon_cd28_cd86*x_syn_T_C1_Ln2_CD28*x_syn_T_C1_Ln2_CD86-koff_cd28_cd86*x_syn_T_C1_Ln2_CD28_CD86)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1078: syn_T_C1_Ln2.CD28 + syn_T_C1_Ln2.CD86 <-> syn_T_C1_Ln2.CD28_CD86
    r1079 <- (4*kon_ctla4_cd80*x_syn_T_C1_Ln2_CTLA4*x_syn_T_C1_Ln2_CD80-koff_ctla4_cd80*x_syn_T_C1_Ln2_CD80_CTLA4)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1079: syn_T_C1_Ln2.CTLA4 + syn_T_C1_Ln2.CD80 <-> syn_T_C1_Ln2.CD80_CTLA4
    r1080 <- (2*kon_ctla4_cd80*x_syn_T_C1_Ln2_CTLA4*x_syn_T_C1_Ln2_CD80_CTLA4-2*koff_ctla4_cd80*x_syn_T_C1_Ln2_CTLA4_CD80_CTLA4)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1080: syn_T_C1_Ln2.CTLA4 + syn_T_C1_Ln2.CD80_CTLA4 <-> syn_T_C1_Ln2.CTLA4_CD80_CTLA4
    r1081 <- (4*kon_ctla4_cd80*x_syn_T_C1_Ln2_CD80*x_syn_T_C1_Ln2_CTLA4_CD80_CTLA4-koff_ctla4_cd80*x_syn_T_C1_Ln2_CD80_CTLA4_CD80_CTLA4)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1081: syn_T_C1_Ln2.CD80 + syn_T_C1_Ln2.CTLA4_CD80_CTLA4 <-> syn_T_C1_Ln2.CD80_CTLA4_CD80_CTLA4
    r1082 <- (2*kon_ctla4_cd80*x_syn_T_C1_Ln2_CD80_CTLA4*x_syn_T_C1_Ln2_CD80-2*koff_ctla4_cd80*x_syn_T_C1_Ln2_CD80_CTLA4_CD80)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1082: syn_T_C1_Ln2.CD80_CTLA4 + syn_T_C1_Ln2.CD80 <-> syn_T_C1_Ln2.CD80_CTLA4_CD80
    r1083 <- (4*kon_ctla4_cd80*x_syn_T_C1_Ln2_CTLA4*x_syn_T_C1_Ln2_CD80_CTLA4_CD80-koff_ctla4_cd80*x_syn_T_C1_Ln2_CD80_CTLA4_CD80_CTLA4)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1083: syn_T_C1_Ln2.CTLA4 + syn_T_C1_Ln2.CD80_CTLA4_CD80 <-> syn_T_C1_Ln2.CD80_CTLA4_CD80_CTLA4
    r1084 <- (2*kon_ctla4_cd86*x_syn_T_C1_Ln2_CTLA4*x_syn_T_C1_Ln2_CD86-koff_ctla4_cd86*x_syn_T_C1_Ln2_CD86_CTLA4)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1084: syn_T_C1_Ln2.CTLA4 + syn_T_C1_Ln2.CD86 <-> syn_T_C1_Ln2.CD86_CTLA4
    r1085 <- (kon_ctla4_cd86*x_syn_T_C1_Ln2_CD86_CTLA4*x_syn_T_C1_Ln2_CD86-2*koff_ctla4_cd86*x_syn_T_C1_Ln2_CD86_CTLA4_CD86)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1085: syn_T_C1_Ln2.CD86_CTLA4 + syn_T_C1_Ln2.CD86 <-> syn_T_C1_Ln2.CD86_CTLA4_CD86
    r1086 <- (4*kon_ctla4_actla4*(x_syn_T_C1_Ln2_CTLA4*x_V_T_Ln2_aCTLA4/f_volume_available_t_actla4)-koff_ctla4_actla4*x_syn_T_C1_Ln2_CTLA4_aCTLA4)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1086: syn_T_C1_Ln2.CTLA4 <-> syn_T_C1_Ln2.CTLA4_aCTLA4
    r1087 <- (2*crossarm_efficiency_ctla4_actla4*kon_ctla4_actla4*(x_syn_T_C1_Ln2_CTLA4*x_syn_T_C1_Ln2_CTLA4_aCTLA4)-2*koff_ctla4_actla4*x_syn_T_C1_Ln2_CTLA4_aCTLA4_CTLA4)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1087: syn_T_C1_Ln2.CTLA4_aCTLA4 + syn_T_C1_Ln2.CTLA4 <-> syn_T_C1_Ln2.CTLA4_aCTLA4_CTLA4
    r1088 <- (kon_cd80_cd80*x_syn_T_C1_Ln2_CD80m*x_syn_T_C1_Ln2_CD80m-koff_cd80_cd80*x_syn_T_C1_Ln2_CD80)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1088: syn_T_C1_Ln2.CD80m + syn_T_C1_Ln2.CD80m <-> syn_T_C1_Ln2.CD80
    r1089 <- (kon_cd80_pdl1*x_syn_T_C1_Ln2_CD80m*x_syn_T_C1_Ln2_PDL1-koff_cd80_pdl1*x_syn_T_C1_Ln2_PDL1_CD80)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1089: syn_T_C1_Ln2.CD80m + syn_T_C1_Ln2.PDL1 <-> syn_T_C1_Ln2.PDL1_CD80
    r1090 <- (kon_cd28_cd80*x_syn_T_C1_Ln2_PDL1_CD80*x_syn_T_C1_Ln2_CD28-koff_cd28_cd80*x_syn_T_C1_Ln2_PDL1_CD80_CD28)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1090: syn_T_C1_Ln2.PDL1_CD80 + syn_T_C1_Ln2.CD28 <-> syn_T_C1_Ln2.PDL1_CD80_CD28
    r1091 <- (2*kon_ctla4_cd80*x_syn_T_C1_Ln2_PDL1_CD80*x_syn_T_C1_Ln2_CTLA4-koff_ctla4_cd80*x_syn_T_C1_Ln2_PDL1_CD80_CTLA4)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1091: syn_T_C1_Ln2.PDL1_CD80 + syn_T_C1_Ln2.CTLA4 <-> syn_T_C1_Ln2.PDL1_CD80_CTLA4
    r1092 <- (2*kon_pdl1_apdl1*(x_syn_T_C1_Ln2_TPDL1*x_V_T_Ln2_aPDL1/f_volume_available_t_apdl1)-koff_pdl1_apdl1*x_syn_T_C1_Ln2_TPDL1_aPDL1)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1092: syn_T_C1_Ln2.TPDL1 <-> syn_T_C1_Ln2.TPDL1_aPDL1
    r1093 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_T_C1_Ln2_TPDL1*x_syn_T_C1_Ln2_TPDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_T_C1_Ln2_TPDL1_aPDL1_TPDL1)*vol_syn_t_c1_ln2   # Data S1 Reactions row 1093: syn_T_C1_Ln2.TPDL1_aPDL1 + syn_T_C1_Ln2.TPDL1 <-> syn_T_C1_Ln2.TPDL1_aPDL1_TPDL1
    r1094 <- k_out_pdl1*x_V_T_other_IFNg/(x_V_T_other_IFNg+a_IFNg_50_ind)*(1-x_syn_T_C1_other_PDL1_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell))   # Data S1 Reactions row 1094: null -> syn_T_C1_other.PDL1
    r1095 <- k_out_pdl1*r_pdl2c1*x_V_T_other_IFNg/(x_V_T_other_IFNg+a_IFNg_50_ind)*(1-x_syn_T_C1_other_PDL2_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell*r_pdl2c1))   # Data S1 Reactions row 1095: null -> syn_T_C1_other.PDL2
    r1096 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell-x_syn_T_C1_other_PDL1_total))*vol_syn_t_c1_other   # Data S1 Reactions row 1096: null -> syn_T_C1_other.PDL1
    r1097 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell*r_pdl2c1-x_syn_T_C1_other_PDL2_total))*vol_syn_t_c1_other   # Data S1 Reactions row 1097: null -> syn_T_C1_other.PDL2
    r1098 <- (kon_pd1_pdl1*x_syn_T_C1_other_PD1*x_syn_T_C1_other_PDL1-koff_pd1_pdl1*x_syn_T_C1_other_PD1_PDL1)*vol_syn_t_c1_other   # Data S1 Reactions row 1098: syn_T_C1_other.PD1 + syn_T_C1_other.PDL1 <-> syn_T_C1_other.PD1_PDL1
    r1099 <- (kon_pd1_pdl2*x_syn_T_C1_other_PD1*x_syn_T_C1_other_PDL2-koff_pd1_pdl2*x_syn_T_C1_other_PD1_PDL2)*vol_syn_t_c1_other   # Data S1 Reactions row 1099: syn_T_C1_other.PD1 + syn_T_C1_other.PDL2 <-> syn_T_C1_other.PD1_PDL2
    r1100 <- (2*kon_pd1_apd1*(x_syn_T_C1_other_PD1*x_V_T_other_aPD1/f_volume_available_t_apd1)-koff_pd1_apd1*x_syn_T_C1_other_PD1_aPD1)*vol_syn_t_c1_other   # Data S1 Reactions row 1100: syn_T_C1_other.PD1 <-> syn_T_C1_other.PD1_aPD1
    r1101 <- (crossarm_efficiency_pd1_apd1*kon_pd1_apd1*(x_syn_T_C1_other_PD1*x_syn_T_C1_other_PD1_aPD1)-2*koff_pd1_apd1*x_syn_T_C1_other_PD1_aPD1_PD1)*vol_syn_t_c1_other   # Data S1 Reactions row 1101: syn_T_C1_other.PD1_aPD1 + syn_T_C1_other.PD1 <-> syn_T_C1_other.PD1_aPD1_PD1
    r1102 <- (2*kon_pdl1_apdl1*(x_syn_T_C1_other_PDL1*x_V_T_other_aPDL1/f_volume_available_t_apdl1)-koff_pdl1_apdl1*x_syn_T_C1_other_PDL1_aPDL1)*vol_syn_t_c1_other   # Data S1 Reactions row 1102: syn_T_C1_other.PDL1 <-> syn_T_C1_other.PDL1_aPDL1
    r1103 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_T_C1_other_PDL1*x_syn_T_C1_other_PDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_T_C1_other_PDL1_aPDL1_PDL1)*vol_syn_t_c1_other   # Data S1 Reactions row 1103: syn_T_C1_other.PDL1_aPDL1 + syn_T_C1_other.PDL1 <-> syn_T_C1_other.PDL1_aPDL1_PDL1
    r1104 <- (2*kon_cd28_cd80*x_syn_T_C1_other_CD28*x_syn_T_C1_other_CD80-koff_cd28_cd80*x_syn_T_C1_other_CD28_CD80)*vol_syn_t_c1_other   # Data S1 Reactions row 1104: syn_T_C1_other.CD28 + syn_T_C1_other.CD80 <-> syn_T_C1_other.CD28_CD80
    r1105 <- (kon_cd28_cd80*x_syn_T_C1_other_CD28*x_syn_T_C1_other_CD28_CD80-2*koff_cd28_cd80*x_syn_T_C1_other_CD28_CD80_CD28)*vol_syn_t_c1_other   # Data S1 Reactions row 1105: syn_T_C1_other.CD28_CD80 + syn_T_C1_other.CD28 <-> syn_T_C1_other.CD28_CD80_CD28
    r1106 <- (kon_cd28_cd86*x_syn_T_C1_other_CD28*x_syn_T_C1_other_CD86-koff_cd28_cd86*x_syn_T_C1_other_CD28_CD86)*vol_syn_t_c1_other   # Data S1 Reactions row 1106: syn_T_C1_other.CD28 + syn_T_C1_other.CD86 <-> syn_T_C1_other.CD28_CD86
    r1107 <- (4*kon_ctla4_cd80*x_syn_T_C1_other_CTLA4*x_syn_T_C1_other_CD80-koff_ctla4_cd80*x_syn_T_C1_other_CD80_CTLA4)*vol_syn_t_c1_other   # Data S1 Reactions row 1107: syn_T_C1_other.CTLA4 + syn_T_C1_other.CD80 <-> syn_T_C1_other.CD80_CTLA4
    r1108 <- (2*kon_ctla4_cd80*x_syn_T_C1_other_CTLA4*x_syn_T_C1_other_CD80_CTLA4-2*koff_ctla4_cd80*x_syn_T_C1_other_CTLA4_CD80_CTLA4)*vol_syn_t_c1_other   # Data S1 Reactions row 1108: syn_T_C1_other.CTLA4 + syn_T_C1_other.CD80_CTLA4 <-> syn_T_C1_other.CTLA4_CD80_CTLA4
    r1109 <- (4*kon_ctla4_cd80*x_syn_T_C1_other_CD80*x_syn_T_C1_other_CTLA4_CD80_CTLA4-koff_ctla4_cd80*x_syn_T_C1_other_CD80_CTLA4_CD80_CTLA4)*vol_syn_t_c1_other   # Data S1 Reactions row 1109: syn_T_C1_other.CD80 + syn_T_C1_other.CTLA4_CD80_CTLA4 <-> syn_T_C1_other.CD80_CTLA4_CD80_CTLA4
    r1110 <- (2*kon_ctla4_cd80*x_syn_T_C1_other_CD80_CTLA4*x_syn_T_C1_other_CD80-2*koff_ctla4_cd80*x_syn_T_C1_other_CD80_CTLA4_CD80)*vol_syn_t_c1_other   # Data S1 Reactions row 1110: syn_T_C1_other.CD80_CTLA4 + syn_T_C1_other.CD80 <-> syn_T_C1_other.CD80_CTLA4_CD80
    r1111 <- (4*kon_ctla4_cd80*x_syn_T_C1_other_CTLA4*x_syn_T_C1_other_CD80_CTLA4_CD80-koff_ctla4_cd80*x_syn_T_C1_other_CD80_CTLA4_CD80_CTLA4)*vol_syn_t_c1_other   # Data S1 Reactions row 1111: syn_T_C1_other.CTLA4 + syn_T_C1_other.CD80_CTLA4_CD80 <-> syn_T_C1_other.CD80_CTLA4_CD80_CTLA4
    r1112 <- (2*kon_ctla4_cd86*x_syn_T_C1_other_CTLA4*x_syn_T_C1_other_CD86-koff_ctla4_cd86*x_syn_T_C1_other_CD86_CTLA4)*vol_syn_t_c1_other   # Data S1 Reactions row 1112: syn_T_C1_other.CTLA4 + syn_T_C1_other.CD86 <-> syn_T_C1_other.CD86_CTLA4
    r1113 <- (kon_ctla4_cd86*x_syn_T_C1_other_CD86_CTLA4*x_syn_T_C1_other_CD86-2*koff_ctla4_cd86*x_syn_T_C1_other_CD86_CTLA4_CD86)*vol_syn_t_c1_other   # Data S1 Reactions row 1113: syn_T_C1_other.CD86_CTLA4 + syn_T_C1_other.CD86 <-> syn_T_C1_other.CD86_CTLA4_CD86
    r1114 <- (4*kon_ctla4_actla4*(x_syn_T_C1_other_CTLA4*x_V_T_other_aCTLA4/f_volume_available_t_actla4)-koff_ctla4_actla4*x_syn_T_C1_other_CTLA4_aCTLA4)*vol_syn_t_c1_other   # Data S1 Reactions row 1114: syn_T_C1_other.CTLA4 <-> syn_T_C1_other.CTLA4_aCTLA4
    r1115 <- (2*crossarm_efficiency_ctla4_actla4*kon_ctla4_actla4*(x_syn_T_C1_other_CTLA4*x_syn_T_C1_other_CTLA4_aCTLA4)-2*koff_ctla4_actla4*x_syn_T_C1_other_CTLA4_aCTLA4_CTLA4)*vol_syn_t_c1_other   # Data S1 Reactions row 1115: syn_T_C1_other.CTLA4_aCTLA4 + syn_T_C1_other.CTLA4 <-> syn_T_C1_other.CTLA4_aCTLA4_CTLA4
    r1116 <- (kon_cd80_cd80*x_syn_T_C1_other_CD80m*x_syn_T_C1_other_CD80m-koff_cd80_cd80*x_syn_T_C1_other_CD80)*vol_syn_t_c1_other   # Data S1 Reactions row 1116: syn_T_C1_other.CD80m + syn_T_C1_other.CD80m <-> syn_T_C1_other.CD80
    r1117 <- (kon_cd80_pdl1*x_syn_T_C1_other_CD80m*x_syn_T_C1_other_PDL1-koff_cd80_pdl1*x_syn_T_C1_other_PDL1_CD80)*vol_syn_t_c1_other   # Data S1 Reactions row 1117: syn_T_C1_other.CD80m + syn_T_C1_other.PDL1 <-> syn_T_C1_other.PDL1_CD80
    r1118 <- (kon_cd28_cd80*x_syn_T_C1_other_PDL1_CD80*x_syn_T_C1_other_CD28-koff_cd28_cd80*x_syn_T_C1_other_PDL1_CD80_CD28)*vol_syn_t_c1_other   # Data S1 Reactions row 1118: syn_T_C1_other.PDL1_CD80 + syn_T_C1_other.CD28 <-> syn_T_C1_other.PDL1_CD80_CD28
    r1119 <- (2*kon_ctla4_cd80*x_syn_T_C1_other_PDL1_CD80*x_syn_T_C1_other_CTLA4-koff_ctla4_cd80*x_syn_T_C1_other_PDL1_CD80_CTLA4)*vol_syn_t_c1_other   # Data S1 Reactions row 1119: syn_T_C1_other.PDL1_CD80 + syn_T_C1_other.CTLA4 <-> syn_T_C1_other.PDL1_CD80_CTLA4
    r1120 <- (2*kon_pdl1_apdl1*(x_syn_T_C1_other_TPDL1*x_V_T_other_aPDL1/f_volume_available_t_apdl1)-koff_pdl1_apdl1*x_syn_T_C1_other_TPDL1_aPDL1)*vol_syn_t_c1_other   # Data S1 Reactions row 1120: syn_T_C1_other.TPDL1 <-> syn_T_C1_other.TPDL1_aPDL1
    r1121 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_T_C1_other_TPDL1*x_syn_T_C1_other_TPDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_T_C1_other_TPDL1_aPDL1_TPDL1)*vol_syn_t_c1_other   # Data S1 Reactions row 1121: syn_T_C1_other.TPDL1_aPDL1 + syn_T_C1_other.TPDL1 <-> syn_T_C1_other.TPDL1_aPDL1_TPDL1
    r1122 <- k_out_pdl1*x_V_T_IFNg/(x_V_T_IFNg+a_IFNg_50_ind)*(1-x_syn_T_APC_PDL1_total/(apc_pdl1_base*r_pdl1_ifng/a_cancer_cell))   # Data S1 Reactions row 1122: null -> syn_T_APC.PDL1
    r1123 <- k_out_pdl1*r_pdl2apc*x_V_T_IFNg/(x_V_T_IFNg+a_IFNg_50_ind)*(1-x_syn_T_APC_PDL2_total/(apc_pdl1_base*r_pdl1_ifng/a_cancer_cell*r_pdl2apc))   # Data S1 Reactions row 1123: null -> syn_T_APC.PDL2
    r1124 <- (k_in_pdl1*(apc_pdl1_base/a_cancer_cell-x_syn_T_APC_PDL1_total))*vol_syn_t_apc   # Data S1 Reactions row 1124: null -> syn_T_APC.PDL1
    r1125 <- (k_in_pdl1*(apc_pdl1_base/a_cancer_cell*r_pdl2apc-x_syn_T_APC_PDL2_total))*vol_syn_t_apc   # Data S1 Reactions row 1125: null -> syn_T_APC.PDL2
    r1126 <- (kon_pd1_pdl1*x_syn_T_APC_PD1*x_syn_T_APC_PDL1-koff_pd1_pdl1*x_syn_T_APC_PD1_PDL1)*vol_syn_t_apc   # Data S1 Reactions row 1126: syn_T_APC.PD1 + syn_T_APC.PDL1 <-> syn_T_APC.PD1_PDL1
    r1127 <- (kon_pd1_pdl2*x_syn_T_APC_PD1*x_syn_T_APC_PDL2-koff_pd1_pdl2*x_syn_T_APC_PD1_PDL2)*vol_syn_t_apc   # Data S1 Reactions row 1127: syn_T_APC.PD1 + syn_T_APC.PDL2 <-> syn_T_APC.PD1_PDL2
    r1128 <- (2*kon_pd1_apd1*(x_syn_T_APC_PD1*x_V_LN_aPD1/f_volume_available_ln_apd1)-koff_pd1_apd1*x_syn_T_APC_PD1_aPD1)*vol_syn_t_apc   # Data S1 Reactions row 1128: syn_T_APC.PD1 <-> syn_T_APC.PD1_aPD1
    r1129 <- (crossarm_efficiency_pd1_apd1*kon_pd1_apd1*(x_syn_T_APC_PD1*x_syn_T_APC_PD1_aPD1)-2*koff_pd1_apd1*x_syn_T_APC_PD1_aPD1_PD1)*vol_syn_t_apc   # Data S1 Reactions row 1129: syn_T_APC.PD1_aPD1 + syn_T_APC.PD1 <-> syn_T_APC.PD1_aPD1_PD1
    r1130 <- (2*kon_pdl1_apdl1*(x_syn_T_APC_PDL1*x_V_LN_aPDL1/f_volume_available_ln_apdl1)-koff_pdl1_apdl1*x_syn_T_APC_PDL1_aPDL1)*vol_syn_t_apc   # Data S1 Reactions row 1130: syn_T_APC.PDL1 <-> syn_T_APC.PDL1_aPDL1
    r1131 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_T_APC_PDL1*x_syn_T_APC_PDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_T_APC_PDL1_aPDL1_PDL1)*vol_syn_t_apc   # Data S1 Reactions row 1131: syn_T_APC.PDL1_aPDL1 + syn_T_APC.PDL1 <-> syn_T_APC.PDL1_aPDL1_PDL1
    r1132 <- (2*kon_cd28_cd80*x_syn_T_APC_CD28*x_syn_T_APC_CD80-koff_cd28_cd80*x_syn_T_APC_CD28_CD80)*vol_syn_t_apc   # Data S1 Reactions row 1132: syn_T_APC.CD28 + syn_T_APC.CD80 <-> syn_T_APC.CD28_CD80
    r1133 <- (kon_cd28_cd80*x_syn_T_APC_CD28*x_syn_T_APC_CD28_CD80-2*koff_cd28_cd80*x_syn_T_APC_CD28_CD80_CD28)*vol_syn_t_apc   # Data S1 Reactions row 1133: syn_T_APC.CD28_CD80 + syn_T_APC.CD28 <-> syn_T_APC.CD28_CD80_CD28
    r1134 <- (kon_cd28_cd86*x_syn_T_APC_CD28*x_syn_T_APC_CD86-koff_cd28_cd86*x_syn_T_APC_CD28_CD86)*vol_syn_t_apc   # Data S1 Reactions row 1134: syn_T_APC.CD28 + syn_T_APC.CD86 <-> syn_T_APC.CD28_CD86
    r1135 <- (4*kon_ctla4_cd80*x_syn_T_APC_CTLA4*x_syn_T_APC_CD80-koff_ctla4_cd80*x_syn_T_APC_CD80_CTLA4)*vol_syn_t_apc   # Data S1 Reactions row 1135: syn_T_APC.CTLA4 + syn_T_APC.CD80 <-> syn_T_APC.CD80_CTLA4
    r1136 <- (2*kon_ctla4_cd80*x_syn_T_APC_CTLA4*x_syn_T_APC_CD80_CTLA4-2*koff_ctla4_cd80*x_syn_T_APC_CTLA4_CD80_CTLA4)*vol_syn_t_apc   # Data S1 Reactions row 1136: syn_T_APC.CTLA4 + syn_T_APC.CD80_CTLA4 <-> syn_T_APC.CTLA4_CD80_CTLA4
    r1137 <- (4*kon_ctla4_cd80*x_syn_T_APC_CD80*x_syn_T_APC_CTLA4_CD80_CTLA4-koff_ctla4_cd80*x_syn_T_APC_CD80_CTLA4_CD80_CTLA4)*vol_syn_t_apc   # Data S1 Reactions row 1137: syn_T_APC.CD80 + syn_T_APC.CTLA4_CD80_CTLA4 <-> syn_T_APC.CD80_CTLA4_CD80_CTLA4
    r1138 <- (2*kon_ctla4_cd80*x_syn_T_APC_CD80_CTLA4*x_syn_T_APC_CD80-2*koff_ctla4_cd80*x_syn_T_APC_CD80_CTLA4_CD80)*vol_syn_t_apc   # Data S1 Reactions row 1138: syn_T_APC.CD80_CTLA4 + syn_T_APC.CD80 <-> syn_T_APC.CD80_CTLA4_CD80
    r1139 <- (4*kon_ctla4_cd80*x_syn_T_APC_CTLA4*x_syn_T_APC_CD80_CTLA4_CD80-koff_ctla4_cd80*x_syn_T_APC_CD80_CTLA4_CD80_CTLA4)*vol_syn_t_apc   # Data S1 Reactions row 1139: syn_T_APC.CTLA4 + syn_T_APC.CD80_CTLA4_CD80 <-> syn_T_APC.CD80_CTLA4_CD80_CTLA4
    r1140 <- (2*kon_ctla4_cd86*x_syn_T_APC_CTLA4*x_syn_T_APC_CD86-koff_ctla4_cd86*x_syn_T_APC_CD86_CTLA4)*vol_syn_t_apc   # Data S1 Reactions row 1140: syn_T_APC.CTLA4 + syn_T_APC.CD86 <-> syn_T_APC.CD86_CTLA4
    r1141 <- (kon_ctla4_cd86*x_syn_T_APC_CD86_CTLA4*x_syn_T_APC_CD86-2*koff_ctla4_cd86*x_syn_T_APC_CD86_CTLA4_CD86)*vol_syn_t_apc   # Data S1 Reactions row 1141: syn_T_APC.CD86_CTLA4 + syn_T_APC.CD86 <-> syn_T_APC.CD86_CTLA4_CD86
    r1142 <- (4*kon_ctla4_actla4*(x_syn_T_APC_CTLA4*x_V_LN_aCTLA4/f_volume_available_ln_actla4)-koff_ctla4_actla4*x_syn_T_APC_CTLA4_aCTLA4)*vol_syn_t_apc   # Data S1 Reactions row 1142: syn_T_APC.CTLA4 <-> syn_T_APC.CTLA4_aCTLA4
    r1143 <- (2*crossarm_efficiency_ctla4_actla4*kon_ctla4_actla4*(x_syn_T_APC_CTLA4*x_syn_T_APC_CTLA4_aCTLA4)-2*koff_ctla4_actla4*x_syn_T_APC_CTLA4_aCTLA4_CTLA4)*vol_syn_t_apc   # Data S1 Reactions row 1143: syn_T_APC.CTLA4_aCTLA4 + syn_T_APC.CTLA4 <-> syn_T_APC.CTLA4_aCTLA4_CTLA4
    r1144 <- (kon_cd80_cd80*x_syn_T_APC_CD80m*x_syn_T_APC_CD80m-koff_cd80_cd80*x_syn_T_APC_CD80)*vol_syn_t_apc   # Data S1 Reactions row 1144: syn_T_APC.CD80m + syn_T_APC.CD80m <-> syn_T_APC.CD80
    r1145 <- (kon_cd80_pdl1*x_syn_T_APC_CD80m*x_syn_T_APC_PDL1-koff_cd80_pdl1*x_syn_T_APC_PDL1_CD80)*vol_syn_t_apc   # Data S1 Reactions row 1145: syn_T_APC.CD80m + syn_T_APC.PDL1 <-> syn_T_APC.PDL1_CD80
    r1146 <- (kon_cd28_cd80*x_syn_T_APC_PDL1_CD80*x_syn_T_APC_CD28-koff_cd28_cd80*x_syn_T_APC_PDL1_CD80_CD28)*vol_syn_t_apc   # Data S1 Reactions row 1146: syn_T_APC.PDL1_CD80 + syn_T_APC.CD28 <-> syn_T_APC.PDL1_CD80_CD28
    r1147 <- (2*kon_ctla4_cd80*x_syn_T_APC_PDL1_CD80*x_syn_T_APC_CTLA4-koff_ctla4_cd80*x_syn_T_APC_PDL1_CD80_CTLA4)*vol_syn_t_apc   # Data S1 Reactions row 1147: syn_T_APC.PDL1_CD80 + syn_T_APC.CTLA4 <-> syn_T_APC.PDL1_CD80_CTLA4
    r1148 <- (2*kon_pdl1_apdl1*(x_syn_T_APC_TPDL1*x_V_LN_aPDL1/f_volume_available_ln_apdl1)-koff_pdl1_apdl1*x_syn_T_APC_TPDL1_aPDL1)*vol_syn_t_apc   # Data S1 Reactions row 1148: syn_T_APC.TPDL1 <-> syn_T_APC.TPDL1_aPDL1
    r1149 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_T_APC_TPDL1*x_syn_T_APC_TPDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_T_APC_TPDL1_aPDL1_TPDL1)*vol_syn_t_apc   # Data S1 Reactions row 1149: syn_T_APC.TPDL1_aPDL1 + syn_T_APC.TPDL1 <-> syn_T_APC.TPDL1_aPDL1_TPDL1
    r1150 <- k_out_pdl1*x_V_T_Ln1_IFNg/(x_V_T_Ln1_IFNg+a_IFNg_50_ind)*(1-x_syn_T_APC_Ln1_PDL1_total/(apc_pdl1_base*r_pdl1_ifng/a_cancer_cell))   # Data S1 Reactions row 1150: null -> syn_T_APC_Ln1.PDL1
    r1151 <- k_out_pdl1*r_pdl2apc*x_V_T_Ln1_IFNg/(x_V_T_Ln1_IFNg+a_IFNg_50_ind)*(1-x_syn_T_APC_Ln1_PDL2_total/(apc_pdl1_base*r_pdl1_ifng/a_cancer_cell*r_pdl2apc))   # Data S1 Reactions row 1151: null -> syn_T_APC_Ln1.PDL2
    r1152 <- (k_in_pdl1*(apc_pdl1_base/a_cancer_cell-x_syn_T_APC_Ln1_PDL1_total))*vol_syn_t_apc_ln1   # Data S1 Reactions row 1152: null -> syn_T_APC_Ln1.PDL1
    r1153 <- (k_in_pdl1*(apc_pdl1_base/a_cancer_cell*r_pdl2apc-x_syn_T_APC_Ln1_PDL2_total))*vol_syn_t_apc_ln1   # Data S1 Reactions row 1153: null -> syn_T_APC_Ln1.PDL2
    r1154 <- (kon_pd1_pdl1*x_syn_T_APC_Ln1_PD1*x_syn_T_APC_Ln1_PDL1-koff_pd1_pdl1*x_syn_T_APC_Ln1_PD1_PDL1)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1154: syn_T_APC_Ln1.PD1 + syn_T_APC_Ln1.PDL1 <-> syn_T_APC_Ln1.PD1_PDL1
    r1155 <- (kon_pd1_pdl2*x_syn_T_APC_Ln1_PD1*x_syn_T_APC_Ln1_PDL2-koff_pd1_pdl2*x_syn_T_APC_Ln1_PD1_PDL2)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1155: syn_T_APC_Ln1.PD1 + syn_T_APC_Ln1.PDL2 <-> syn_T_APC_Ln1.PD1_PDL2
    r1156 <- (2*kon_pd1_apd1*(x_syn_T_APC_Ln1_PD1*x_V_LN_Ln1_aPD1/f_volume_available_ln_apd1)-koff_pd1_apd1*x_syn_T_APC_Ln1_PD1_aPD1)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1156: syn_T_APC_Ln1.PD1 <-> syn_T_APC_Ln1.PD1_aPD1
    r1157 <- (crossarm_efficiency_pd1_apd1*kon_pd1_apd1*(x_syn_T_APC_Ln1_PD1*x_syn_T_APC_Ln1_PD1_aPD1)-2*koff_pd1_apd1*x_syn_T_APC_Ln1_PD1_aPD1_PD1)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1157: syn_T_APC_Ln1.PD1_aPD1 + syn_T_APC_Ln1.PD1 <-> syn_T_APC_Ln1.PD1_aPD1_PD1
    r1158 <- (2*kon_pdl1_apdl1*(x_syn_T_APC_Ln1_PDL1*x_V_LN_Ln1_aPDL1/f_volume_available_ln_apdl1)-koff_pdl1_apdl1*x_syn_T_APC_Ln1_PDL1_aPDL1)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1158: syn_T_APC_Ln1.PDL1 <-> syn_T_APC_Ln1.PDL1_aPDL1
    r1159 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_T_APC_Ln1_PDL1*x_syn_T_APC_Ln1_PDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_T_APC_Ln1_PDL1_aPDL1_PDL1)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1159: syn_T_APC_Ln1.PDL1_aPDL1 + syn_T_APC_Ln1.PDL1 <-> syn_T_APC_Ln1.PDL1_aPDL1_PDL1
    r1160 <- (2*kon_cd28_cd80*x_syn_T_APC_Ln1_CD28*x_syn_T_APC_Ln1_CD80-koff_cd28_cd80*x_syn_T_APC_Ln1_CD28_CD80)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1160: syn_T_APC_Ln1.CD28 + syn_T_APC_Ln1.CD80 <-> syn_T_APC_Ln1.CD28_CD80
    r1161 <- (kon_cd28_cd80*x_syn_T_APC_Ln1_CD28*x_syn_T_APC_Ln1_CD28_CD80-2*koff_cd28_cd80*x_syn_T_APC_Ln1_CD28_CD80_CD28)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1161: syn_T_APC_Ln1.CD28_CD80 + syn_T_APC_Ln1.CD28 <-> syn_T_APC_Ln1.CD28_CD80_CD28
    r1162 <- (kon_cd28_cd86*x_syn_T_APC_Ln1_CD28*x_syn_T_APC_Ln1_CD86-koff_cd28_cd86*x_syn_T_APC_Ln1_CD28_CD86)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1162: syn_T_APC_Ln1.CD28 + syn_T_APC_Ln1.CD86 <-> syn_T_APC_Ln1.CD28_CD86
    r1163 <- (4*kon_ctla4_cd80*x_syn_T_APC_Ln1_CTLA4*x_syn_T_APC_Ln1_CD80-koff_ctla4_cd80*x_syn_T_APC_Ln1_CD80_CTLA4)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1163: syn_T_APC_Ln1.CTLA4 + syn_T_APC_Ln1.CD80 <-> syn_T_APC_Ln1.CD80_CTLA4
    r1164 <- (2*kon_ctla4_cd80*x_syn_T_APC_Ln1_CTLA4*x_syn_T_APC_Ln1_CD80_CTLA4-2*koff_ctla4_cd80*x_syn_T_APC_Ln1_CTLA4_CD80_CTLA4)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1164: syn_T_APC_Ln1.CTLA4 + syn_T_APC_Ln1.CD80_CTLA4 <-> syn_T_APC_Ln1.CTLA4_CD80_CTLA4
    r1165 <- (4*kon_ctla4_cd80*x_syn_T_APC_Ln1_CD80*x_syn_T_APC_Ln1_CTLA4_CD80_CTLA4-koff_ctla4_cd80*x_syn_T_APC_Ln1_CD80_CTLA4_CD80_CTLA4)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1165: syn_T_APC_Ln1.CD80 + syn_T_APC_Ln1.CTLA4_CD80_CTLA4 <-> syn_T_APC_Ln1.CD80_CTLA4_CD80_CTLA4
    r1166 <- (2*kon_ctla4_cd80*x_syn_T_APC_Ln1_CD80_CTLA4*x_syn_T_APC_Ln1_CD80-2*koff_ctla4_cd80*x_syn_T_APC_Ln1_CD80_CTLA4_CD80)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1166: syn_T_APC_Ln1.CD80_CTLA4 + syn_T_APC_Ln1.CD80 <-> syn_T_APC_Ln1.CD80_CTLA4_CD80
    r1167 <- (4*kon_ctla4_cd80*x_syn_T_APC_Ln1_CTLA4*x_syn_T_APC_Ln1_CD80_CTLA4_CD80-koff_ctla4_cd80*x_syn_T_APC_Ln1_CD80_CTLA4_CD80_CTLA4)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1167: syn_T_APC_Ln1.CTLA4 + syn_T_APC_Ln1.CD80_CTLA4_CD80 <-> syn_T_APC_Ln1.CD80_CTLA4_CD80_CTLA4
    r1168 <- (2*kon_ctla4_cd86*x_syn_T_APC_Ln1_CTLA4*x_syn_T_APC_Ln1_CD86-koff_ctla4_cd86*x_syn_T_APC_Ln1_CD86_CTLA4)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1168: syn_T_APC_Ln1.CTLA4 + syn_T_APC_Ln1.CD86 <-> syn_T_APC_Ln1.CD86_CTLA4
    r1169 <- (kon_ctla4_cd86*x_syn_T_APC_Ln1_CD86_CTLA4*x_syn_T_APC_Ln1_CD86-2*koff_ctla4_cd86*x_syn_T_APC_Ln1_CD86_CTLA4_CD86)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1169: syn_T_APC_Ln1.CD86_CTLA4 + syn_T_APC_Ln1.CD86 <-> syn_T_APC_Ln1.CD86_CTLA4_CD86
    r1170 <- (4*kon_ctla4_actla4*(x_syn_T_APC_Ln1_CTLA4*x_V_LN_Ln1_aCTLA4/f_volume_available_ln_actla4)-koff_ctla4_actla4*x_syn_T_APC_Ln1_CTLA4_aCTLA4)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1170: syn_T_APC_Ln1.CTLA4 <-> syn_T_APC_Ln1.CTLA4_aCTLA4
    r1171 <- (2*crossarm_efficiency_ctla4_actla4*kon_ctla4_actla4*(x_syn_T_APC_Ln1_CTLA4*x_syn_T_APC_Ln1_CTLA4_aCTLA4)-2*koff_ctla4_actla4*x_syn_T_APC_Ln1_CTLA4_aCTLA4_CTLA4)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1171: syn_T_APC_Ln1.CTLA4_aCTLA4 + syn_T_APC_Ln1.CTLA4 <-> syn_T_APC_Ln1.CTLA4_aCTLA4_CTLA4
    r1172 <- (kon_cd80_cd80*x_syn_T_APC_Ln1_CD80m*x_syn_T_APC_Ln1_CD80m-koff_cd80_cd80*x_syn_T_APC_Ln1_CD80)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1172: syn_T_APC_Ln1.CD80m + syn_T_APC_Ln1.CD80m <-> syn_T_APC_Ln1.CD80
    r1173 <- (kon_cd80_pdl1*x_syn_T_APC_Ln1_CD80m*x_syn_T_APC_Ln1_PDL1-koff_cd80_pdl1*x_syn_T_APC_Ln1_PDL1_CD80)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1173: syn_T_APC_Ln1.CD80m + syn_T_APC_Ln1.PDL1 <-> syn_T_APC_Ln1.PDL1_CD80
    r1174 <- (kon_cd28_cd80*x_syn_T_APC_Ln1_PDL1_CD80*x_syn_T_APC_Ln1_CD28-koff_cd28_cd80*x_syn_T_APC_Ln1_PDL1_CD80_CD28)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1174: syn_T_APC_Ln1.PDL1_CD80 + syn_T_APC_Ln1.CD28 <-> syn_T_APC_Ln1.PDL1_CD80_CD28
    r1175 <- (2*kon_ctla4_cd80*x_syn_T_APC_Ln1_PDL1_CD80*x_syn_T_APC_Ln1_CTLA4-koff_ctla4_cd80*x_syn_T_APC_Ln1_PDL1_CD80_CTLA4)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1175: syn_T_APC_Ln1.PDL1_CD80 + syn_T_APC_Ln1.CTLA4 <-> syn_T_APC_Ln1.PDL1_CD80_CTLA4
    r1176 <- (2*kon_pdl1_apdl1*(x_syn_T_APC_Ln1_TPDL1*x_V_LN_Ln1_aPDL1/f_volume_available_ln_apdl1)-koff_pdl1_apdl1*x_syn_T_APC_Ln1_TPDL1_aPDL1)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1176: syn_T_APC_Ln1.TPDL1 <-> syn_T_APC_Ln1.TPDL1_aPDL1
    r1177 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_T_APC_Ln1_TPDL1*x_syn_T_APC_Ln1_TPDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_T_APC_Ln1_TPDL1_aPDL1_TPDL1)*vol_syn_t_apc_ln1   # Data S1 Reactions row 1177: syn_T_APC_Ln1.TPDL1_aPDL1 + syn_T_APC_Ln1.TPDL1 <-> syn_T_APC_Ln1.TPDL1_aPDL1_TPDL1
    r1178 <- k_out_pdl1*x_V_T_Ln2_IFNg/(x_V_T_Ln2_IFNg+a_IFNg_50_ind)*(1-x_syn_T_APC_Ln2_PDL1_total/(apc_pdl1_base*r_pdl1_ifng/a_cancer_cell))   # Data S1 Reactions row 1178: null -> syn_T_APC_Ln2.PDL1
    r1179 <- k_out_pdl1*r_pdl2apc*x_V_T_Ln2_IFNg/(x_V_T_Ln2_IFNg+a_IFNg_50_ind)*(1-x_syn_T_APC_Ln2_PDL2_total/(apc_pdl1_base*r_pdl1_ifng/a_cancer_cell*r_pdl2apc))   # Data S1 Reactions row 1179: null -> syn_T_APC_Ln2.PDL2
    r1180 <- (k_in_pdl1*(apc_pdl1_base/a_cancer_cell-x_syn_T_APC_Ln2_PDL1_total))*vol_syn_t_apc_ln2   # Data S1 Reactions row 1180: null -> syn_T_APC_Ln2.PDL1
    r1181 <- (k_in_pdl1*(apc_pdl1_base/a_cancer_cell*r_pdl2apc-x_syn_T_APC_Ln2_PDL2_total))*vol_syn_t_apc_ln2   # Data S1 Reactions row 1181: null -> syn_T_APC_Ln2.PDL2
    r1182 <- (kon_pd1_pdl1*x_syn_T_APC_Ln2_PD1*x_syn_T_APC_Ln2_PDL1-koff_pd1_pdl1*x_syn_T_APC_Ln2_PD1_PDL1)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1182: syn_T_APC_Ln2.PD1 + syn_T_APC_Ln2.PDL1 <-> syn_T_APC_Ln2.PD1_PDL1
    r1183 <- (kon_pd1_pdl2*x_syn_T_APC_Ln2_PD1*x_syn_T_APC_Ln2_PDL2-koff_pd1_pdl2*x_syn_T_APC_Ln2_PD1_PDL2)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1183: syn_T_APC_Ln2.PD1 + syn_T_APC_Ln2.PDL2 <-> syn_T_APC_Ln2.PD1_PDL2
    r1184 <- (2*kon_pd1_apd1*(x_syn_T_APC_Ln2_PD1*x_V_LN_Ln2_aPD1/f_volume_available_ln_apd1)-koff_pd1_apd1*x_syn_T_APC_Ln2_PD1_aPD1)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1184: syn_T_APC_Ln2.PD1 <-> syn_T_APC_Ln2.PD1_aPD1
    r1185 <- (crossarm_efficiency_pd1_apd1*kon_pd1_apd1*(x_syn_T_APC_Ln2_PD1*x_syn_T_APC_Ln2_PD1_aPD1)-2*koff_pd1_apd1*x_syn_T_APC_Ln2_PD1_aPD1_PD1)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1185: syn_T_APC_Ln2.PD1_aPD1 + syn_T_APC_Ln2.PD1 <-> syn_T_APC_Ln2.PD1_aPD1_PD1
    r1186 <- (2*kon_pdl1_apdl1*(x_syn_T_APC_Ln2_PDL1*x_V_LN_Ln2_aPDL1/f_volume_available_ln_apdl1)-koff_pdl1_apdl1*x_syn_T_APC_Ln2_PDL1_aPDL1)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1186: syn_T_APC_Ln2.PDL1 <-> syn_T_APC_Ln2.PDL1_aPDL1
    r1187 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_T_APC_Ln2_PDL1*x_syn_T_APC_Ln2_PDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_T_APC_Ln2_PDL1_aPDL1_PDL1)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1187: syn_T_APC_Ln2.PDL1_aPDL1 + syn_T_APC_Ln2.PDL1 <-> syn_T_APC_Ln2.PDL1_aPDL1_PDL1
    r1188 <- (2*kon_cd28_cd80*x_syn_T_APC_Ln2_CD28*x_syn_T_APC_Ln2_CD80-koff_cd28_cd80*x_syn_T_APC_Ln2_CD28_CD80)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1188: syn_T_APC_Ln2.CD28 + syn_T_APC_Ln2.CD80 <-> syn_T_APC_Ln2.CD28_CD80
    r1189 <- (kon_cd28_cd80*x_syn_T_APC_Ln2_CD28*x_syn_T_APC_Ln2_CD28_CD80-2*koff_cd28_cd80*x_syn_T_APC_Ln2_CD28_CD80_CD28)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1189: syn_T_APC_Ln2.CD28_CD80 + syn_T_APC_Ln2.CD28 <-> syn_T_APC_Ln2.CD28_CD80_CD28
    r1190 <- (kon_cd28_cd86*x_syn_T_APC_Ln2_CD28*x_syn_T_APC_Ln2_CD86-koff_cd28_cd86*x_syn_T_APC_Ln2_CD28_CD86)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1190: syn_T_APC_Ln2.CD28 + syn_T_APC_Ln2.CD86 <-> syn_T_APC_Ln2.CD28_CD86
    r1191 <- (4*kon_ctla4_cd80*x_syn_T_APC_Ln2_CTLA4*x_syn_T_APC_Ln2_CD80-koff_ctla4_cd80*x_syn_T_APC_Ln2_CD80_CTLA4)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1191: syn_T_APC_Ln2.CTLA4 + syn_T_APC_Ln2.CD80 <-> syn_T_APC_Ln2.CD80_CTLA4
    r1192 <- (2*kon_ctla4_cd80*x_syn_T_APC_Ln2_CTLA4*x_syn_T_APC_Ln2_CD80_CTLA4-2*koff_ctla4_cd80*x_syn_T_APC_Ln2_CTLA4_CD80_CTLA4)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1192: syn_T_APC_Ln2.CTLA4 + syn_T_APC_Ln2.CD80_CTLA4 <-> syn_T_APC_Ln2.CTLA4_CD80_CTLA4
    r1193 <- (4*kon_ctla4_cd80*x_syn_T_APC_Ln2_CD80*x_syn_T_APC_Ln2_CTLA4_CD80_CTLA4-koff_ctla4_cd80*x_syn_T_APC_Ln2_CD80_CTLA4_CD80_CTLA4)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1193: syn_T_APC_Ln2.CD80 + syn_T_APC_Ln2.CTLA4_CD80_CTLA4 <-> syn_T_APC_Ln2.CD80_CTLA4_CD80_CTLA4
    r1194 <- (2*kon_ctla4_cd80*x_syn_T_APC_Ln2_CD80_CTLA4*x_syn_T_APC_Ln2_CD80-2*koff_ctla4_cd80*x_syn_T_APC_Ln2_CD80_CTLA4_CD80)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1194: syn_T_APC_Ln2.CD80_CTLA4 + syn_T_APC_Ln2.CD80 <-> syn_T_APC_Ln2.CD80_CTLA4_CD80
    r1195 <- (4*kon_ctla4_cd80*x_syn_T_APC_Ln2_CTLA4*x_syn_T_APC_Ln2_CD80_CTLA4_CD80-koff_ctla4_cd80*x_syn_T_APC_Ln2_CD80_CTLA4_CD80_CTLA4)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1195: syn_T_APC_Ln2.CTLA4 + syn_T_APC_Ln2.CD80_CTLA4_CD80 <-> syn_T_APC_Ln2.CD80_CTLA4_CD80_CTLA4
    r1196 <- (2*kon_ctla4_cd86*x_syn_T_APC_Ln2_CTLA4*x_syn_T_APC_Ln2_CD86-koff_ctla4_cd86*x_syn_T_APC_Ln2_CD86_CTLA4)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1196: syn_T_APC_Ln2.CTLA4 + syn_T_APC_Ln2.CD86 <-> syn_T_APC_Ln2.CD86_CTLA4
    r1197 <- (kon_ctla4_cd86*x_syn_T_APC_Ln2_CD86_CTLA4*x_syn_T_APC_Ln2_CD86-2*koff_ctla4_cd86*x_syn_T_APC_Ln2_CD86_CTLA4_CD86)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1197: syn_T_APC_Ln2.CD86_CTLA4 + syn_T_APC_Ln2.CD86 <-> syn_T_APC_Ln2.CD86_CTLA4_CD86
    r1198 <- (4*kon_ctla4_actla4*(x_syn_T_APC_Ln2_CTLA4*x_V_LN_Ln2_aCTLA4/f_volume_available_ln_actla4)-koff_ctla4_actla4*x_syn_T_APC_Ln2_CTLA4_aCTLA4)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1198: syn_T_APC_Ln2.CTLA4 <-> syn_T_APC_Ln2.CTLA4_aCTLA4
    r1199 <- (2*crossarm_efficiency_ctla4_actla4*kon_ctla4_actla4*(x_syn_T_APC_Ln2_CTLA4*x_syn_T_APC_Ln2_CTLA4_aCTLA4)-2*koff_ctla4_actla4*x_syn_T_APC_Ln2_CTLA4_aCTLA4_CTLA4)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1199: syn_T_APC_Ln2.CTLA4_aCTLA4 + syn_T_APC_Ln2.CTLA4 <-> syn_T_APC_Ln2.CTLA4_aCTLA4_CTLA4
    r1200 <- (kon_cd80_cd80*x_syn_T_APC_Ln2_CD80m*x_syn_T_APC_Ln2_CD80m-koff_cd80_cd80*x_syn_T_APC_Ln2_CD80)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1200: syn_T_APC_Ln2.CD80m + syn_T_APC_Ln2.CD80m <-> syn_T_APC_Ln2.CD80
    r1201 <- (kon_cd80_pdl1*x_syn_T_APC_Ln2_CD80m*x_syn_T_APC_Ln2_PDL1-koff_cd80_pdl1*x_syn_T_APC_Ln2_PDL1_CD80)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1201: syn_T_APC_Ln2.CD80m + syn_T_APC_Ln2.PDL1 <-> syn_T_APC_Ln2.PDL1_CD80
    r1202 <- (kon_cd28_cd80*x_syn_T_APC_Ln2_PDL1_CD80*x_syn_T_APC_Ln2_CD28-koff_cd28_cd80*x_syn_T_APC_Ln2_PDL1_CD80_CD28)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1202: syn_T_APC_Ln2.PDL1_CD80 + syn_T_APC_Ln2.CD28 <-> syn_T_APC_Ln2.PDL1_CD80_CD28
    r1203 <- (2*kon_ctla4_cd80*x_syn_T_APC_Ln2_PDL1_CD80*x_syn_T_APC_Ln2_CTLA4-koff_ctla4_cd80*x_syn_T_APC_Ln2_PDL1_CD80_CTLA4)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1203: syn_T_APC_Ln2.PDL1_CD80 + syn_T_APC_Ln2.CTLA4 <-> syn_T_APC_Ln2.PDL1_CD80_CTLA4
    r1204 <- (2*kon_pdl1_apdl1*(x_syn_T_APC_Ln2_TPDL1*x_V_LN_Ln2_aPDL1/f_volume_available_ln_apdl1)-koff_pdl1_apdl1*x_syn_T_APC_Ln2_TPDL1_aPDL1)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1204: syn_T_APC_Ln2.TPDL1 <-> syn_T_APC_Ln2.TPDL1_aPDL1
    r1205 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_T_APC_Ln2_TPDL1*x_syn_T_APC_Ln2_TPDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_T_APC_Ln2_TPDL1_aPDL1_TPDL1)*vol_syn_t_apc_ln2   # Data S1 Reactions row 1205: syn_T_APC_Ln2.TPDL1_aPDL1 + syn_T_APC_Ln2.TPDL1 <-> syn_T_APC_Ln2.TPDL1_aPDL1_TPDL1
    r1206 <- k_t0_death*x_V_C_Th   # Data S1 Reactions row 1206: V_C.Th -> null
    r1207 <- k_t0_death*x_V_P_Th   # Data S1 Reactions row 1207: V_P.Th -> null
    r1208 <- q_T0_P_in*x_V_C_Th   # Data S1 Reactions row 1208: V_C.Th -> V_P.Th
    r1209 <- q_T0_P_out*x_V_P_Th   # Data S1 Reactions row 1209: V_P.Th -> V_C.Th
    r1210 <- k_th_act*H_APCh*H_P1*x_V_LN_nT0   # Data S1 Reactions row 1210: V_LN.nT0 -> null
    r1211 <- k_th_act*H_APCh*H_P1*x_V_LN_nT0*n_t1_clones   # Data S1 Reactions row 1211: null -> V_LN.aTh
    r1212 <- k_th_act*H_APCh_Ln1*H_P1_Ln1*x_V_LN_Ln1_nT0   # Data S1 Reactions row 1212: V_LN_Ln1.nT0 -> null
    r1213 <- k_th_act*H_APCh_Ln1*H_P1_Ln1*x_V_LN_Ln1_nT0*n_t1_clones   # Data S1 Reactions row 1213: null -> V_LN_Ln1.aTh
    r1214 <- k_th_act*H_APCh_Ln2*H_P1_Ln2*x_V_LN_Ln1_nT0   # Data S1 Reactions row 1214: V_LN_Ln1.nT0 -> null
    r1215 <- k_th_act*H_APCh_Ln2*H_P1_Ln2*x_V_LN_Ln1_nT0*n_t1_clones   # Data S1 Reactions row 1215: null -> V_LN_Ln1.aTh
    r1216 <- k_th_act*H_APCh_other*H_P1_other*x_V_LN_Ln2_nT0   # Data S1 Reactions row 1216: V_LN_Ln2.nT0 -> null
    r1217 <- k_th_act*H_APCh_other*H_P1_other*x_V_LN_Ln2_nT0*n_t1_clones   # Data S1 Reactions row 1217: null -> V_LN_Ln2.aTh
    r1218 <- k_t0_pro/N_aTh*x_V_LN_aTh   # Data S1 Reactions row 1218: V_LN.aTh -> null
    r1219 <- k_t0_pro/N_aTh*2^N_aTh*x_V_LN_aTh   # Data S1 Reactions row 1219: null -> V_LN.Th
    r1220 <- k_t0_death*x_V_LN_Th   # Data S1 Reactions row 1220: V_LN.Th -> null
    r1221 <- k_t0_lymph_node_out*x_V_LN_Th   # Data S1 Reactions row 1221: V_LN.Th -> V_C.Th
    r1222 <- k_il2_sec*x_V_LN_aTh   # Data S1 Reactions row 1222: null -> V_LN.IL2
    r1223 <- k_t0_pro/N_aTh_Ln1*x_V_LN_Ln1_aTh   # Data S1 Reactions row 1223: V_LN_Ln1.aTh -> null
    r1224 <- k_t0_pro/N_aTh_Ln1*2^N_aTh_Ln1*x_V_LN_Ln1_aTh   # Data S1 Reactions row 1224: null -> V_LN_Ln1.Th
    r1225 <- k_t0_death*x_V_LN_Ln1_Th   # Data S1 Reactions row 1225: V_LN_Ln1.Th -> null
    r1226 <- k_t0_lymph_node_out*x_V_LN_Ln1_Th   # Data S1 Reactions row 1226: V_LN_Ln1.Th -> V_C.Th
    r1227 <- k_il2_sec*x_V_LN_Ln1_aTh   # Data S1 Reactions row 1227: null -> V_LN_Ln1.IL2
    r1228 <- k_t0_pro/N_aTh_Ln2*x_V_LN_Ln2_aTh   # Data S1 Reactions row 1228: V_LN_Ln2.aTh -> null
    r1229 <- k_t0_pro/N_aTh_Ln2*2^N_aTh_Ln2*x_V_LN_Ln2_aTh   # Data S1 Reactions row 1229: null -> V_LN_Ln2.Th
    r1230 <- k_t0_death*x_V_LN_Ln2_Th   # Data S1 Reactions row 1230: V_LN_Ln2.Th -> null
    r1231 <- k_t0_lymph_node_out*x_V_LN_Ln2_Th   # Data S1 Reactions row 1231: V_LN_Ln2.Th -> V_C.Th
    r1232 <- k_il2_sec*x_V_LN_Ln2_aTh   # Data S1 Reactions row 1232: null -> V_LN_Ln2.IL2
    r1233 <- k_th_treg*x_V_T_Th*H_TGFb*H_ArgI_Treg   # Data S1 Reactions row 1233: V_T.Th -> V_T.T0
    r1234 <- k_t0_death*x_V_T_Th   # Data S1 Reactions row 1234: V_T.Th -> V_T.Th_exh
    r1235 <- k_cell_clear*x_V_T_Th*(a_Kc_rec/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 1235: V_T.Th -> V_T.Th_exh
    r1236 <- q_T0_T_in*vol_V_T*x_V_C_Th*(C_total^2/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 1236: V_C.Th -> V_T.Th
    r1237 <- k_tgfb_deg*(a_TGFbase-x_V_T_TGFb)*vol_V_T   # Data S1 Reactions row 1237: null -> V_T.TGFb
    r1238 <- k_tgfb_tsec*x_V_T_T0   # Data S1 Reactions row 1238: null -> V_T.TGFb
    r1239 <- k_ifng_sec*x_V_T_Th   # Data S1 Reactions row 1239: null -> V_T.IFNg
    r1240 <- (k_ifng_deg*x_V_T_IFNg)*vol_V_T   # Data S1 Reactions row 1240: V_T.IFNg -> null
    r1241 <- k_th_treg*x_V_T_Ln1_Th*H_TGFb_Ln1*H_ArgI_Treg_Ln1   # Data S1 Reactions row 1241: V_T_Ln1.Th -> V_T_Ln1.T0
    r1242 <- k_t0_death*x_V_T_Ln1_Th   # Data S1 Reactions row 1242: V_T_Ln1.Th -> V_T_Ln1.Th_exh
    r1243 <- k_cell_clear*x_V_T_Ln1_Th*(a_Kc_rec/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 1243: V_T_Ln1.Th -> V_T_Ln1.Th_exh
    r1244 <- q_T0_T_in*vol_V_T_Ln1*x_V_C_Th*(C_Ln1_total^2/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 1244: V_C.Th -> V_T_Ln1.Th
    r1245 <- k_tgfb_deg*(a_TGFbase-x_V_T_Ln1_TGFb)*vol_V_T_Ln1   # Data S1 Reactions row 1245: null -> V_T_Ln1.TGFb
    r1246 <- k_tgfb_tsec*x_V_T_Ln1_T0   # Data S1 Reactions row 1246: null -> V_T_Ln1.TGFb
    r1247 <- k_ifng_sec*x_V_T_Ln1_Th   # Data S1 Reactions row 1247: null -> V_T_Ln1.IFNg
    r1248 <- (k_ifng_deg*x_V_T_Ln1_IFNg)*vol_V_T_Ln1   # Data S1 Reactions row 1248: V_T_Ln1.IFNg -> null
    r1249 <- k_th_treg*x_V_T_Ln2_Th*H_TGFb_Ln2*H_ArgI_Treg_Ln2   # Data S1 Reactions row 1249: V_T_Ln2.Th -> V_T_Ln2.T0
    r1250 <- k_t0_death*x_V_T_Ln2_Th   # Data S1 Reactions row 1250: V_T_Ln2.Th -> V_T_Ln2.Th_exh
    r1251 <- k_cell_clear*x_V_T_Ln2_Th*(a_Kc_rec/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 1251: V_T_Ln2.Th -> V_T_Ln2.Th_exh
    r1252 <- q_T0_T_in*vol_V_T_Ln2*x_V_C_Th*(C_Ln2_total^2/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 1252: V_C.Th -> V_T_Ln2.Th
    r1253 <- k_tgfb_deg*(a_TGFbase-x_V_T_Ln2_TGFb)*vol_V_T_Ln2   # Data S1 Reactions row 1253: null -> V_T_Ln2.TGFb
    r1254 <- k_tgfb_tsec*x_V_T_Ln2_T0   # Data S1 Reactions row 1254: null -> V_T_Ln2.TGFb
    r1255 <- k_ifng_sec*x_V_T_Ln2_Th   # Data S1 Reactions row 1255: null -> V_T_Ln2.IFNg
    r1256 <- (k_ifng_deg*x_V_T_Ln2_IFNg)*vol_V_T_Ln2   # Data S1 Reactions row 1256: V_T_Ln2.IFNg -> null
    r1257 <- k_th_treg*x_V_T_other_Th*H_TGFb_other*H_ArgI_Treg_other   # Data S1 Reactions row 1257: V_T_other.Th -> V_T_other.T0
    r1258 <- k_t0_death*x_V_T_other_Th   # Data S1 Reactions row 1258: V_T_other.Th -> V_T_other.Th_exh
    r1259 <- k_cell_clear*x_V_T_other_Th*(a_Kc_rec/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 1259: V_T_other.Th -> V_T_other.Th_exh
    r1260 <- q_T0_T_in*vol_V_T_other*x_V_C_Th*(C_other_total^2/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 1260: V_C.Th -> V_T_other.Th
    r1261 <- k_tgfb_deg*(a_TGFbase-x_V_T_other_TGFb)*vol_V_T_other   # Data S1 Reactions row 1261: null -> V_T_other.TGFb
    r1262 <- k_tgfb_tsec*x_V_T_other_T0   # Data S1 Reactions row 1262: null -> V_T_other.TGFb
    r1263 <- k_ifng_sec*x_V_T_other_Th   # Data S1 Reactions row 1263: null -> V_T_other.IFNg
    r1264 <- (k_ifng_deg*x_V_T_other_IFNg)*vol_V_T_other   # Data S1 Reactions row 1264: V_T_other.IFNg -> null
    r1265 <- k_mdsc_mig*vol_V_T*(x_V_T_CCL2/(x_V_T_CCL2+a_CCL2_50))   # Data S1 Reactions row 1265: null -> V_T.MDSC
    r1266 <- k_mdsc_death*x_V_T_MDSC   # Data S1 Reactions row 1266: V_T.MDSC -> null
    r1267 <- k_cell_clear*x_V_T_MDSC*(a_Kc_rec/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 1267: V_T.MDSC -> null
    r1268 <- k_ccl2_sec*C_total   # Data S1 Reactions row 1268: null -> V_T.CCL2
    r1269 <- (k_ccl2_deg*x_V_T_CCL2)*vol_V_T   # Data S1 Reactions row 1269: V_T.CCL2 -> null
    r1270 <- (k_no_deg*x_V_T_NO)*vol_V_T   # Data S1 Reactions row 1270: V_T.NO -> null
    r1271 <- (k_argi_deg*x_V_T_ArgI)*vol_V_T   # Data S1 Reactions row 1271: V_T.ArgI -> null
    r1272 <- k_no_sec*x_V_T_MDSC   # Data S1 Reactions row 1272: null -> V_T.NO
    r1273 <- k_argi_sec*x_V_T_MDSC   # Data S1 Reactions row 1273: null -> V_T.ArgI
    r1274 <- k_mdsc_mig_ln1*vol_V_T_Ln1*(x_V_T_Ln1_CCL2/(x_V_T_Ln1_CCL2+a_CCL2_50))   # Data S1 Reactions row 1274: null -> V_T_Ln1.MDSC
    r1275 <- k_mdsc_death*x_V_T_Ln1_MDSC   # Data S1 Reactions row 1275: V_T_Ln1.MDSC -> null
    r1276 <- k_cell_clear*x_V_T_Ln1_MDSC*(a_Kc_rec/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 1276: V_T_Ln1.MDSC -> null
    r1277 <- k_ccl2_sec*C_Ln1_total   # Data S1 Reactions row 1277: null -> V_T_Ln1.CCL2
    r1278 <- (k_ccl2_deg*x_V_T_Ln1_CCL2)*vol_V_T_Ln1   # Data S1 Reactions row 1278: V_T_Ln1.CCL2 -> null
    r1279 <- (k_no_deg*x_V_T_Ln1_NO)*vol_V_T_Ln1   # Data S1 Reactions row 1279: V_T_Ln1.NO -> null
    r1280 <- (k_argi_deg*x_V_T_Ln1_ArgI)*vol_V_T_Ln1   # Data S1 Reactions row 1280: V_T_Ln1.ArgI -> null
    r1281 <- k_no_sec*x_V_T_Ln1_MDSC   # Data S1 Reactions row 1281: null -> V_T_Ln1.NO
    r1282 <- k_argi_sec*x_V_T_Ln1_MDSC   # Data S1 Reactions row 1282: null -> V_T_Ln1.ArgI
    r1283 <- k_mdsc_mig_ln2*vol_V_T_Ln2*(x_V_T_Ln2_CCL2/(x_V_T_Ln2_CCL2+a_CCL2_50))   # Data S1 Reactions row 1283: null -> V_T_Ln2.MDSC
    r1284 <- k_mdsc_death*x_V_T_Ln2_MDSC   # Data S1 Reactions row 1284: V_T_Ln2.MDSC -> null
    r1285 <- k_cell_clear*x_V_T_Ln2_MDSC*(a_Kc_rec/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 1285: V_T_Ln2.MDSC -> null
    r1286 <- k_ccl2_sec*C_Ln2_total   # Data S1 Reactions row 1286: null -> V_T_Ln2.CCL2
    r1287 <- (k_ccl2_deg*x_V_T_Ln2_CCL2)*vol_V_T_Ln2   # Data S1 Reactions row 1287: V_T_Ln2.CCL2 -> null
    r1288 <- (k_no_deg*x_V_T_Ln2_NO)*vol_V_T_Ln2   # Data S1 Reactions row 1288: V_T_Ln2.NO -> null
    r1289 <- (k_argi_deg*x_V_T_Ln2_ArgI)*vol_V_T_Ln2   # Data S1 Reactions row 1289: V_T_Ln2.ArgI -> null
    r1290 <- k_no_sec*x_V_T_Ln2_MDSC   # Data S1 Reactions row 1290: null -> V_T_Ln2.NO
    r1291 <- k_argi_sec*x_V_T_Ln2_MDSC   # Data S1 Reactions row 1291: null -> V_T_Ln2.ArgI
    r1292 <- k_mdsc_mig_other*vol_V_T_other*(x_V_T_other_CCL2/(x_V_T_other_CCL2+a_CCL2_50))   # Data S1 Reactions row 1292: null -> V_T_other.MDSC
    r1293 <- k_mdsc_death*x_V_T_other_MDSC   # Data S1 Reactions row 1293: V_T_other.MDSC -> null
    r1294 <- k_cell_clear*x_V_T_other_MDSC*(a_Kc_rec/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 1294: V_T_other.MDSC -> null
    r1295 <- k_ccl2_sec*C_other_total   # Data S1 Reactions row 1295: null -> V_T_other.CCL2
    r1296 <- (k_ccl2_deg*x_V_T_other_CCL2)*vol_V_T_other   # Data S1 Reactions row 1296: V_T_other.CCL2 -> null
    r1297 <- (k_no_deg*x_V_T_other_NO)*vol_V_T_other   # Data S1 Reactions row 1297: V_T_other.NO -> null
    r1298 <- (k_argi_deg*x_V_T_other_ArgI)*vol_V_T_other   # Data S1 Reactions row 1298: V_T_other.ArgI -> null
    r1299 <- k_no_sec*x_V_T_other_MDSC   # Data S1 Reactions row 1299: null -> V_T_other.NO
    r1300 <- k_argi_sec*x_V_T_other_MDSC   # Data S1 Reactions row 1300: null -> V_T_other.ArgI
    r1301 <- k_mac_mig*vol_V_T*(x_V_T_CCL2/(x_V_T_CCL2+a_CCL2_50))   # Data S1 Reactions row 1301: null -> V_T.Mac_M1
    r1302 <- k_cell_clear*x_V_T_Mac_M1*(a_Kc_rec/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 1302: V_T.Mac_M1 -> null
    r1303 <- k_cell_clear*x_V_T_Mac_M2*(a_Kc_rec/(C_total^2+a_Kc_rec))   # Data S1 Reactions row 1303: V_T.Mac_M2 -> null
    r1304 <- k_mac_death*x_V_T_Mac_M1   # Data S1 Reactions row 1304: V_T.Mac_M1 -> null
    r1305 <- k_mac_death*x_V_T_Mac_M2   # Data S1 Reactions row 1305: V_T.Mac_M2 -> null
    r1306 <- k_il12_sec*x_V_T_mAPC   # Data S1 Reactions row 1306: null -> V_T.IL12
    r1307 <- k_il12_msec*x_V_T_Mac_M1   # Data S1 Reactions row 1307: null -> V_T.IL12
    r1308 <- (k_il12_deg*x_V_T_IL12)*vol_V_T   # Data S1 Reactions row 1308: V_T.IL12 -> null
    r1309 <- k_tgfb_msec*x_V_T_Mac_M2   # Data S1 Reactions row 1309: null -> V_T.TGFb
    r1310 <- k_vas_msec*x_V_T_Mac_M2   # Data S1 Reactions row 1310: null -> V_T.c_vas
    r1311 <- k_il10_sec*x_V_T_Mac_M2   # Data S1 Reactions row 1311: null -> V_T.IL10
    r1312 <- (k_il10_deg*x_V_T_IL10)*vol_V_T   # Data S1 Reactions row 1312: V_T.IL10 -> null
    r1313 <- k_m2_pol*x_V_T_Mac_M1*(x_V_T_TGFb/(x_V_T_TGFb+a_TGFb_50)+x_V_T_IL10/(x_V_T_IL10+a_IL10_50))   # Data S1 Reactions row 1313: V_T.Mac_M1 -> V_T.Mac_M2
    r1314 <- k_m1_pol*x_V_T_Mac_M2*(x_V_T_IL12/(x_V_T_IL12+a_IL12_50)+x_V_T_IFNg/(x_V_T_IFNg+a_IFNg_50))   # Data S1 Reactions row 1314: V_T.Mac_M2 -> V_T.Mac_M1
    r1315 <- k_mac_mig_ln1*vol_V_T_Ln1*(x_V_T_Ln1_CCL2/(x_V_T_Ln1_CCL2+a_CCL2_50))   # Data S1 Reactions row 1315: null -> V_T_Ln1.Mac_M1
    r1316 <- k_cell_clear*x_V_T_Ln1_Mac_M1*(a_Kc_rec/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 1316: V_T_Ln1.Mac_M1 -> null
    r1317 <- k_cell_clear*x_V_T_Ln1_Mac_M2*(a_Kc_rec/(C_Ln1_total^2+a_Kc_rec))   # Data S1 Reactions row 1317: V_T_Ln1.Mac_M2 -> null
    r1318 <- k_mac_death*x_V_T_Ln1_Mac_M1   # Data S1 Reactions row 1318: V_T_Ln1.Mac_M1 -> null
    r1319 <- k_mac_death*x_V_T_Ln1_Mac_M2   # Data S1 Reactions row 1319: V_T_Ln1.Mac_M2 -> null
    r1320 <- k_il12_sec*x_V_T_Ln1_mAPC   # Data S1 Reactions row 1320: null -> V_T_Ln1.IL12
    r1321 <- k_il12_msec*x_V_T_Ln1_Mac_M1   # Data S1 Reactions row 1321: null -> V_T_Ln1.IL12
    r1322 <- (k_il12_deg*x_V_T_Ln1_IL12)*vol_V_T_Ln1   # Data S1 Reactions row 1322: V_T_Ln1.IL12 -> null
    r1323 <- k_tgfb_msec*x_V_T_Ln1_Mac_M2   # Data S1 Reactions row 1323: null -> V_T_Ln1.TGFb
    r1324 <- k_vas_msec*x_V_T_Ln1_Mac_M2   # Data S1 Reactions row 1324: null -> V_T_Ln1.c_vas
    r1325 <- k_il10_sec*x_V_T_Ln1_Mac_M2   # Data S1 Reactions row 1325: null -> V_T_Ln1.IL10
    r1326 <- (k_il10_deg*x_V_T_Ln1_IL10)*vol_V_T_Ln1   # Data S1 Reactions row 1326: V_T_Ln1.IL10 -> null
    r1327 <- k_m2_pol_ln1*x_V_T_Ln1_Mac_M1*(x_V_T_Ln1_TGFb/(x_V_T_Ln1_TGFb+a_TGFb_50)+x_V_T_Ln1_IL10/(x_V_T_Ln1_IL10+a_IL10_50))   # Data S1 Reactions row 1327: V_T_Ln1.Mac_M1 -> V_T_Ln1.Mac_M2
    r1328 <- k_m1_pol*x_V_T_Ln1_Mac_M2*(x_V_T_Ln1_IL12/(x_V_T_Ln1_IL12+a_IL12_50)+x_V_T_Ln1_IFNg/(x_V_T_Ln1_IFNg+a_IFNg_50))   # Data S1 Reactions row 1328: V_T_Ln1.Mac_M2 -> V_T_Ln1.Mac_M1
    r1329 <- k_mac_mig_ln2*vol_V_T_Ln2*(x_V_T_Ln2_CCL2/(x_V_T_Ln2_CCL2+a_CCL2_50))   # Data S1 Reactions row 1329: null -> V_T_Ln2.Mac_M1
    r1330 <- k_cell_clear*x_V_T_Ln2_Mac_M1*(a_Kc_rec/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 1330: V_T_Ln2.Mac_M1 -> null
    r1331 <- k_cell_clear*x_V_T_Ln2_Mac_M2*(a_Kc_rec/(C_Ln2_total^2+a_Kc_rec))   # Data S1 Reactions row 1331: V_T_Ln2.Mac_M2 -> null
    r1332 <- k_mac_death*x_V_T_Ln2_Mac_M1   # Data S1 Reactions row 1332: V_T_Ln2.Mac_M1 -> null
    r1333 <- k_mac_death*x_V_T_Ln2_Mac_M2   # Data S1 Reactions row 1333: V_T_Ln2.Mac_M2 -> null
    r1334 <- k_il12_sec*x_V_T_Ln2_mAPC   # Data S1 Reactions row 1334: null -> V_T_Ln2.IL12
    r1335 <- k_il12_msec*x_V_T_Ln2_Mac_M1   # Data S1 Reactions row 1335: null -> V_T_Ln2.IL12
    r1336 <- (k_il12_deg*x_V_T_Ln2_IL12)*vol_V_T_Ln2   # Data S1 Reactions row 1336: V_T_Ln2.IL12 -> null
    r1337 <- k_tgfb_msec*x_V_T_Ln2_Mac_M2   # Data S1 Reactions row 1337: null -> V_T_Ln2.TGFb
    r1338 <- k_vas_msec*x_V_T_Ln2_Mac_M2   # Data S1 Reactions row 1338: null -> V_T_Ln2.c_vas
    r1339 <- k_il10_sec*x_V_T_Ln2_Mac_M2   # Data S1 Reactions row 1339: null -> V_T_Ln2.IL10
    r1340 <- (k_il10_deg*x_V_T_Ln2_IL10)*vol_V_T_Ln2   # Data S1 Reactions row 1340: V_T_Ln2.IL10 -> null
    r1341 <- k_m2_pol_ln2*x_V_T_Ln2_Mac_M1*(x_V_T_Ln2_TGFb/(x_V_T_Ln2_TGFb+a_TGFb_50)+x_V_T_Ln2_IL10/(x_V_T_Ln2_IL10+a_IL10_50))   # Data S1 Reactions row 1341: V_T_Ln2.Mac_M1 -> V_T_Ln2.Mac_M2
    r1342 <- k_m1_pol*x_V_T_Ln2_Mac_M2*(x_V_T_Ln2_IL12/(x_V_T_Ln2_IL12+a_IL12_50)+x_V_T_Ln2_IFNg/(x_V_T_Ln2_IFNg+a_IFNg_50))   # Data S1 Reactions row 1342: V_T_Ln2.Mac_M2 -> V_T_Ln2.Mac_M1
    r1343 <- k_mac_mig_other*vol_V_T_other*(x_V_T_other_CCL2/(x_V_T_other_CCL2+a_CCL2_50))   # Data S1 Reactions row 1343: null -> V_T_other.Mac_M1
    r1344 <- k_cell_clear*x_V_T_other_Mac_M1*(a_Kc_rec/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 1344: V_T_other.Mac_M1 -> null
    r1345 <- k_cell_clear*x_V_T_other_Mac_M2*(a_Kc_rec/(C_other_total^2+a_Kc_rec))   # Data S1 Reactions row 1345: V_T_other.Mac_M2 -> null
    r1346 <- k_mac_death*x_V_T_other_Mac_M1   # Data S1 Reactions row 1346: V_T_other.Mac_M1 -> null
    r1347 <- k_mac_death*x_V_T_other_Mac_M2   # Data S1 Reactions row 1347: V_T_other.Mac_M2 -> null
    r1348 <- k_il12_sec*x_V_T_other_mAPC   # Data S1 Reactions row 1348: null -> V_T_other.IL12
    r1349 <- k_il12_msec*x_V_T_other_Mac_M1   # Data S1 Reactions row 1349: null -> V_T_other.IL12
    r1350 <- (k_il12_deg*x_V_T_other_IL12)*vol_V_T_other   # Data S1 Reactions row 1350: V_T_other.IL12 -> null
    r1351 <- k_tgfb_msec*x_V_T_other_Mac_M2   # Data S1 Reactions row 1351: null -> V_T_other.TGFb
    r1352 <- k_vas_msec*x_V_T_other_Mac_M2   # Data S1 Reactions row 1352: null -> V_T_other.c_vas
    r1353 <- k_il10_sec*x_V_T_other_Mac_M2   # Data S1 Reactions row 1353: null -> V_T_other.IL10
    r1354 <- (k_il10_deg*x_V_T_other_IL10)*vol_V_T_other   # Data S1 Reactions row 1354: V_T_other.IL10 -> null
    r1355 <- k_m2_pol_other*x_V_T_other_Mac_M1*(x_V_T_other_TGFb/(x_V_T_other_TGFb+a_TGFb_50)+x_V_T_other_IL10/(x_V_T_other_IL10+a_IL10_50))   # Data S1 Reactions row 1355: V_T_other.Mac_M1 -> V_T_other.Mac_M2
    r1356 <- k_m1_pol*x_V_T_other_Mac_M2*(x_V_T_other_IL12/(x_V_T_other_IL12+a_IL12_50)+x_V_T_other_IFNg/(x_V_T_other_IFNg+a_IFNg_50))   # Data S1 Reactions row 1356: V_T_other.Mac_M2 -> V_T_other.Mac_M1
    r1357 <- k_out_pdl1*x_V_T_IFNg/(x_V_T_IFNg+a_IFNg_50_ind)*(1-x_syn_M_C_PDL1_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell))   # Data S1 Reactions row 1357: null -> syn_M_C.PDL1
    r1358 <- k_out_pdl1*r_pdl2c1*x_V_T_IFNg/(x_V_T_IFNg+a_IFNg_50_ind)*(1-x_syn_M_C_PDL2_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell*r_pdl2c1))   # Data S1 Reactions row 1358: null -> syn_M_C.PDL2
    r1359 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell-x_syn_M_C_PDL1_total))*vol_syn_m_c   # Data S1 Reactions row 1359: null -> syn_M_C.PDL1
    r1360 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell*r_pdl2c1-x_syn_M_C_PDL2_total))*vol_syn_m_c   # Data S1 Reactions row 1360: null -> syn_M_C.PDL2
    r1361 <- (kon_cd47_sirpa*x_syn_M_C_CD47*x_syn_M_C_SIRPa-koff_cd47_sirpa*x_syn_M_C_CD47_SIRPa)*vol_syn_m_c   # Data S1 Reactions row 1361: syn_M_C.CD47 + syn_M_C.SIRPa <-> syn_M_C.CD47_SIRPa
    r1362 <- (kon_pd1_pdl1*x_syn_M_C_PD1*x_syn_M_C_PDL1-koff_pd1_pdl1*x_syn_M_C_PD1_PDL1)*vol_syn_m_c   # Data S1 Reactions row 1362: syn_M_C.PD1 + syn_M_C.PDL1 <-> syn_M_C.PD1_PDL1
    r1363 <- (kon_pd1_pdl2*x_syn_M_C_PD1*x_syn_M_C_PDL2-koff_pd1_pdl2*x_syn_M_C_PD1_PDL2)*vol_syn_m_c   # Data S1 Reactions row 1363: syn_M_C.PD1 + syn_M_C.PDL2 <-> syn_M_C.PD1_PDL2
    r1364 <- (2*kon_pd1_apd1*(x_syn_M_C_PD1*x_V_T_aPD1/f_volume_available_t_apd1)-koff_pd1_apd1*x_syn_M_C_PD1_aPD1)*vol_syn_m_c   # Data S1 Reactions row 1364: syn_M_C.PD1 <-> syn_M_C.PD1_aPD1
    r1365 <- (crossarm_efficiency_pd1_apd1*kon_pd1_apd1*(x_syn_M_C_PD1*x_syn_M_C_PD1_aPD1)-2*koff_pd1_apd1*x_syn_M_C_PD1_aPD1_PD1)*vol_syn_m_c   # Data S1 Reactions row 1365: syn_M_C.PD1_aPD1 + syn_M_C.PD1 <-> syn_M_C.PD1_aPD1_PD1
    r1366 <- (2*kon_pdl1_apdl1*(x_syn_M_C_PDL1*x_V_T_aPDL1/f_volume_available_t_apdl1)-koff_pdl1_apdl1*x_syn_M_C_PDL1_aPDL1)*vol_syn_m_c   # Data S1 Reactions row 1366: syn_M_C.PDL1 <-> syn_M_C.PDL1_aPDL1
    r1367 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_M_C_PDL1*x_syn_M_C_PDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_M_C_PDL1_aPDL1_PDL1)*vol_syn_m_c   # Data S1 Reactions row 1367: syn_M_C.PDL1_aPDL1 + syn_M_C.PDL1 <-> syn_M_C.PDL1_aPDL1_PDL1
    r1368 <- (kon_cd80_cd80*x_syn_M_C_CD80m*x_syn_M_C_CD80m-koff_cd80_cd80*x_syn_M_C_CD80)*vol_syn_m_c   # Data S1 Reactions row 1368: syn_M_C.CD80m + syn_M_C.CD80m <-> syn_M_C.CD80
    r1369 <- (kon_cd80_pdl1*x_syn_M_C_CD80m*x_syn_M_C_PDL1-koff_cd80_pdl1*x_syn_M_C_PDL1_CD80)*vol_syn_m_c   # Data S1 Reactions row 1369: syn_M_C.CD80m + syn_M_C.PDL1 <-> syn_M_C.PDL1_CD80
    r1370 <- k_out_pdl1*x_V_T_Ln1_IFNg/(x_V_T_Ln1_IFNg+a_IFNg_50_ind)*(1-x_syn_M_C_Ln1_PDL1_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell))   # Data S1 Reactions row 1370: null -> syn_M_C_Ln1.PDL1
    r1371 <- k_out_pdl1*r_pdl2c1*x_V_T_Ln1_IFNg/(x_V_T_Ln1_IFNg+a_IFNg_50_ind)*(1-x_syn_M_C_Ln1_PDL2_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell*r_pdl2c1))   # Data S1 Reactions row 1371: null -> syn_M_C_Ln1.PDL2
    r1372 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell-x_syn_M_C_Ln1_PDL1_total))*vol_syn_m_c_ln1   # Data S1 Reactions row 1372: null -> syn_M_C_Ln1.PDL1
    r1373 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell*r_pdl2c1-x_syn_M_C_Ln1_PDL2_total))*vol_syn_m_c_ln1   # Data S1 Reactions row 1373: null -> syn_M_C_Ln1.PDL2
    r1374 <- (kon_cd47_sirpa*x_syn_M_C_Ln1_CD47*x_syn_M_C_Ln1_SIRPa-koff_cd47_sirpa*x_syn_M_C_Ln1_CD47_SIRPa)*vol_syn_m_c_ln1   # Data S1 Reactions row 1374: syn_M_C_Ln1.CD47 + syn_M_C_Ln1.SIRPa <-> syn_M_C_Ln1.CD47_SIRPa
    r1375 <- (kon_pd1_pdl1*x_syn_M_C_Ln1_PD1*x_syn_M_C_Ln1_PDL1-koff_pd1_pdl1*x_syn_M_C_Ln1_PD1_PDL1)*vol_syn_m_c_ln1   # Data S1 Reactions row 1375: syn_M_C_Ln1.PD1 + syn_M_C_Ln1.PDL1 <-> syn_M_C_Ln1.PD1_PDL1
    r1376 <- (kon_pd1_pdl2*x_syn_M_C_Ln1_PD1*x_syn_M_C_Ln1_PDL2-koff_pd1_pdl2*x_syn_M_C_Ln1_PD1_PDL2)*vol_syn_m_c_ln1   # Data S1 Reactions row 1376: syn_M_C_Ln1.PD1 + syn_M_C_Ln1.PDL2 <-> syn_M_C_Ln1.PD1_PDL2
    r1377 <- (2*kon_pd1_apd1*(x_syn_M_C_Ln1_PD1*x_V_T_Ln1_aPD1/f_volume_available_t_apd1)-koff_pd1_apd1*x_syn_M_C_Ln1_PD1_aPD1)*vol_syn_m_c_ln1   # Data S1 Reactions row 1377: syn_M_C_Ln1.PD1 <-> syn_M_C_Ln1.PD1_aPD1
    r1378 <- (crossarm_efficiency_pd1_apd1*kon_pd1_apd1*(x_syn_M_C_Ln1_PD1*x_syn_M_C_Ln1_PD1_aPD1)-2*koff_pd1_apd1*x_syn_M_C_Ln1_PD1_aPD1_PD1)*vol_syn_m_c_ln1   # Data S1 Reactions row 1378: syn_M_C_Ln1.PD1_aPD1 + syn_M_C_Ln1.PD1 <-> syn_M_C_Ln1.PD1_aPD1_PD1
    r1379 <- (2*kon_pdl1_apdl1*(x_syn_M_C_Ln1_PDL1*x_V_T_Ln1_aPDL1/f_volume_available_t_apdl1)-koff_pdl1_apdl1*x_syn_M_C_Ln1_PDL1_aPDL1)*vol_syn_m_c_ln1   # Data S1 Reactions row 1379: syn_M_C_Ln1.PDL1 <-> syn_M_C_Ln1.PDL1_aPDL1
    r1380 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_M_C_Ln1_PDL1*x_syn_M_C_Ln1_PDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_M_C_Ln1_PDL1_aPDL1_PDL1)*vol_syn_m_c_ln1   # Data S1 Reactions row 1380: syn_M_C_Ln1.PDL1_aPDL1 + syn_M_C_Ln1.PDL1 <-> syn_M_C_Ln1.PDL1_aPDL1_PDL1
    r1381 <- (kon_cd80_cd80*x_syn_M_C_Ln1_CD80m*x_syn_M_C_Ln1_CD80m-koff_cd80_cd80*x_syn_M_C_Ln1_CD80)*vol_syn_m_c_ln1   # Data S1 Reactions row 1381: syn_M_C_Ln1.CD80m + syn_M_C_Ln1.CD80m <-> syn_M_C_Ln1.CD80
    r1382 <- (kon_cd80_pdl1*x_syn_M_C_Ln1_CD80m*x_syn_M_C_Ln1_PDL1-koff_cd80_pdl1*x_syn_M_C_Ln1_PDL1_CD80)*vol_syn_m_c_ln1   # Data S1 Reactions row 1382: syn_M_C_Ln1.CD80m + syn_M_C_Ln1.PDL1 <-> syn_M_C_Ln1.PDL1_CD80
    r1383 <- k_out_pdl1*x_V_T_Ln2_IFNg/(x_V_T_Ln2_IFNg+a_IFNg_50_ind)*(1-x_syn_M_C_Ln2_PDL1_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell))   # Data S1 Reactions row 1383: null -> syn_M_C_Ln2.PDL1
    r1384 <- k_out_pdl1*r_pdl2c1*x_V_T_Ln2_IFNg/(x_V_T_Ln2_IFNg+a_IFNg_50_ind)*(1-x_syn_M_C_Ln2_PDL2_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell*r_pdl2c1))   # Data S1 Reactions row 1384: null -> syn_M_C_Ln2.PDL2
    r1385 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell-x_syn_M_C_Ln2_PDL1_total))*vol_syn_m_c_ln2   # Data S1 Reactions row 1385: null -> syn_M_C_Ln2.PDL1
    r1386 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell*r_pdl2c1-x_syn_M_C_Ln2_PDL2_total))*vol_syn_m_c_ln2   # Data S1 Reactions row 1386: null -> syn_M_C_Ln2.PDL2
    r1387 <- (kon_cd47_sirpa*x_syn_M_C_Ln2_CD47*x_syn_M_C_Ln2_SIRPa-koff_cd47_sirpa*x_syn_M_C_Ln2_CD47_SIRPa)*vol_syn_m_c_ln2   # Data S1 Reactions row 1387: syn_M_C_Ln2.CD47 + syn_M_C_Ln2.SIRPa <-> syn_M_C_Ln2.CD47_SIRPa
    r1388 <- (kon_pd1_pdl1*x_syn_M_C_Ln2_PD1*x_syn_M_C_Ln2_PDL1-koff_pd1_pdl1*x_syn_M_C_Ln2_PD1_PDL1)*vol_syn_m_c_ln2   # Data S1 Reactions row 1388: syn_M_C_Ln2.PD1 + syn_M_C_Ln2.PDL1 <-> syn_M_C_Ln2.PD1_PDL1
    r1389 <- (kon_pd1_pdl2*x_syn_M_C_Ln2_PD1*x_syn_M_C_Ln2_PDL2-koff_pd1_pdl2*x_syn_M_C_Ln2_PD1_PDL2)*vol_syn_m_c_ln2   # Data S1 Reactions row 1389: syn_M_C_Ln2.PD1 + syn_M_C_Ln2.PDL2 <-> syn_M_C_Ln2.PD1_PDL2
    r1390 <- (2*kon_pd1_apd1*(x_syn_M_C_Ln2_PD1*x_V_T_Ln2_aPD1/f_volume_available_t_apd1)-koff_pd1_apd1*x_syn_M_C_Ln2_PD1_aPD1)*vol_syn_m_c_ln2   # Data S1 Reactions row 1390: syn_M_C_Ln2.PD1 <-> syn_M_C_Ln2.PD1_aPD1
    r1391 <- (crossarm_efficiency_pd1_apd1*kon_pd1_apd1*(x_syn_M_C_Ln2_PD1*x_syn_M_C_Ln2_PD1_aPD1)-2*koff_pd1_apd1*x_syn_M_C_Ln2_PD1_aPD1_PD1)*vol_syn_m_c_ln2   # Data S1 Reactions row 1391: syn_M_C_Ln2.PD1_aPD1 + syn_M_C_Ln2.PD1 <-> syn_M_C_Ln2.PD1_aPD1_PD1
    r1392 <- (2*kon_pdl1_apdl1*(x_syn_M_C_Ln2_PDL1*x_V_T_Ln2_aPDL1/f_volume_available_t_apdl1)-koff_pdl1_apdl1*x_syn_M_C_Ln2_PDL1_aPDL1)*vol_syn_m_c_ln2   # Data S1 Reactions row 1392: syn_M_C_Ln2.PDL1 <-> syn_M_C_Ln2.PDL1_aPDL1
    r1393 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_M_C_Ln2_PDL1*x_syn_M_C_Ln2_PDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_M_C_Ln2_PDL1_aPDL1_PDL1)*vol_syn_m_c_ln2   # Data S1 Reactions row 1393: syn_M_C_Ln2.PDL1_aPDL1 + syn_M_C_Ln2.PDL1 <-> syn_M_C_Ln2.PDL1_aPDL1_PDL1
    r1394 <- (kon_cd80_cd80*x_syn_M_C_Ln2_CD80m*x_syn_M_C_Ln2_CD80m-koff_cd80_cd80*x_syn_M_C_Ln2_CD80)*vol_syn_m_c_ln2   # Data S1 Reactions row 1394: syn_M_C_Ln2.CD80m + syn_M_C_Ln2.CD80m <-> syn_M_C_Ln2.CD80
    r1395 <- (kon_cd80_pdl1*x_syn_M_C_Ln2_CD80m*x_syn_M_C_Ln2_PDL1-koff_cd80_pdl1*x_syn_M_C_Ln2_PDL1_CD80)*vol_syn_m_c_ln2   # Data S1 Reactions row 1395: syn_M_C_Ln2.CD80m + syn_M_C_Ln2.PDL1 <-> syn_M_C_Ln2.PDL1_CD80
    r1396 <- k_out_pdl1*x_V_T_other_IFNg/(x_V_T_other_IFNg+a_IFNg_50_ind)*(1-x_syn_M_C_other_PDL1_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell))   # Data S1 Reactions row 1396: null -> syn_M_C_other.PDL1
    r1397 <- k_out_pdl1*r_pdl2c1*x_V_T_other_IFNg/(x_V_T_other_IFNg+a_IFNg_50_ind)*(1-x_syn_M_C_other_PDL2_total/(c1_pdl1_base*r_pdl1_ifng/a_cancer_cell*r_pdl2c1))   # Data S1 Reactions row 1397: null -> syn_M_C_other.PDL2
    r1398 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell-x_syn_M_C_other_PDL1_total))*vol_syn_m_c_other   # Data S1 Reactions row 1398: null -> syn_M_C_other.PDL1
    r1399 <- (k_in_pdl1*(c1_pdl1_base/a_cancer_cell*r_pdl2c1-x_syn_M_C_other_PDL2_total))*vol_syn_m_c_other   # Data S1 Reactions row 1399: null -> syn_M_C_other.PDL2
    r1400 <- (kon_cd47_sirpa*x_syn_M_C_other_CD47*x_syn_M_C_other_SIRPa-koff_cd47_sirpa*x_syn_M_C_other_CD47_SIRPa)*vol_syn_m_c_other   # Data S1 Reactions row 1400: syn_M_C_other.CD47 + syn_M_C_other.SIRPa <-> syn_M_C_other.CD47_SIRPa
    r1401 <- (kon_pd1_pdl1*x_syn_M_C_other_PD1*x_syn_M_C_other_PDL1-koff_pd1_pdl1*x_syn_M_C_other_PD1_PDL1)*vol_syn_m_c_other   # Data S1 Reactions row 1401: syn_M_C_other.PD1 + syn_M_C_other.PDL1 <-> syn_M_C_other.PD1_PDL1
    r1402 <- (kon_pd1_pdl2*x_syn_M_C_other_PD1*x_syn_M_C_other_PDL2-koff_pd1_pdl2*x_syn_M_C_other_PD1_PDL2)*vol_syn_m_c_other   # Data S1 Reactions row 1402: syn_M_C_other.PD1 + syn_M_C_other.PDL2 <-> syn_M_C_other.PD1_PDL2
    r1403 <- (2*kon_pd1_apd1*(x_syn_M_C_other_PD1*x_V_T_other_aPD1/f_volume_available_t_apd1)-koff_pd1_apd1*x_syn_M_C_other_PD1_aPD1)*vol_syn_m_c_other   # Data S1 Reactions row 1403: syn_M_C_other.PD1 <-> syn_M_C_other.PD1_aPD1
    r1404 <- (crossarm_efficiency_pd1_apd1*kon_pd1_apd1*(x_syn_M_C_other_PD1*x_syn_M_C_other_PD1_aPD1)-2*koff_pd1_apd1*x_syn_M_C_other_PD1_aPD1_PD1)*vol_syn_m_c_other   # Data S1 Reactions row 1404: syn_M_C_other.PD1_aPD1 + syn_M_C_other.PD1 <-> syn_M_C_other.PD1_aPD1_PD1
    r1405 <- (2*kon_pdl1_apdl1*(x_syn_M_C_other_PDL1*x_V_T_other_aPDL1/f_volume_available_t_apdl1)-koff_pdl1_apdl1*x_syn_M_C_other_PDL1_aPDL1)*vol_syn_m_c_other   # Data S1 Reactions row 1405: syn_M_C_other.PDL1 <-> syn_M_C_other.PDL1_aPDL1
    r1406 <- (crossarm_efficiency_pdl1_apdl1*kon_pdl1_apdl1*(x_syn_M_C_other_PDL1*x_syn_M_C_other_PDL1_aPDL1)-2*koff_pdl1_apdl1*x_syn_M_C_other_PDL1_aPDL1_PDL1)*vol_syn_m_c_other   # Data S1 Reactions row 1406: syn_M_C_other.PDL1_aPDL1 + syn_M_C_other.PDL1 <-> syn_M_C_other.PDL1_aPDL1_PDL1
    r1407 <- (kon_cd80_cd80*x_syn_M_C_other_CD80m*x_syn_M_C_other_CD80m-koff_cd80_cd80*x_syn_M_C_other_CD80)*vol_syn_m_c_other   # Data S1 Reactions row 1407: syn_M_C_other.CD80m + syn_M_C_other.CD80m <-> syn_M_C_other.CD80
    r1408 <- (kon_cd80_pdl1*x_syn_M_C_other_CD80m*x_syn_M_C_other_PDL1-koff_cd80_pdl1*x_syn_M_C_other_PDL1_CD80)*vol_syn_m_c_other   # Data S1 Reactions row 1408: syn_M_C_other.CD80m + syn_M_C_other.PDL1 <-> syn_M_C_other.PDL1_CD80
    r1409 <- k_m1_phago*x_V_T_C1*x_V_T_Mac_M1/(x_V_T_Mac_M1+k_mac_c*x_V_T_C1+a_cell)*(1-H_Mac_C)*(1-H_IL10_phago)   # Data S1 Reactions row 1409: V_T.C1 -> V_T.C_x
    r1410 <- k_m1_phago*x_V_T_C2*x_V_T_Mac_M1/(x_V_T_Mac_M1+k_mac_c*x_V_T_C2+a_cell)*(1-H_Mac_C)*(1-H_IL10_phago)   # Data S1 Reactions row 1410: V_T.C2 -> V_T.C_x
    r1411 <- k_m1_phago*x_V_T_C3*x_V_T_Mac_M1/(x_V_T_Mac_M1+k_mac_c*x_V_T_C3+a_cell)*(1-H_Mac_C)*(1-H_IL10_phago)   # Data S1 Reactions row 1411: V_T.C3 -> V_T.C_x
    r1412 <- k_m1_phago*x_V_T_C4*x_V_T_Mac_M1/(x_V_T_Mac_M1+k_mac_c*x_V_T_C4+a_cell)*(1-H_Mac_C)*(1-H_IL10_phago)   # Data S1 Reactions row 1412: V_T.C4 -> V_T.C_x
    r1413 <- k_m1_phago*x_V_T_C5*x_V_T_Mac_M1/(x_V_T_Mac_M1+k_mac_c*x_V_T_C5+a_cell)*(1-H_Mac_C)*(1-H_IL10_phago)   # Data S1 Reactions row 1413: V_T.C5 -> V_T.C_x
    r1414 <- k_m1_phago*x_V_T_Ln1_C1*x_V_T_Ln1_Mac_M1/(x_V_T_Ln1_Mac_M1+k_mac_c*x_V_T_Ln1_C1+a_cell)*(1-H_Mac_C_Ln1)*(1-H_IL10_phago_Ln1)   # Data S1 Reactions row 1414: V_T_Ln1.C1 -> V_T_Ln1.C_x
    r1415 <- k_m1_phago*x_V_T_Ln1_C2*x_V_T_Ln1_Mac_M1/(x_V_T_Ln1_Mac_M1+k_mac_c*x_V_T_Ln1_C2+a_cell)*(1-H_Mac_C_Ln1)*(1-H_IL10_phago_Ln1)   # Data S1 Reactions row 1415: V_T_Ln1.C2 -> V_T_Ln1.C_x
    r1416 <- k_m1_phago*x_V_T_Ln1_C3*x_V_T_Ln1_Mac_M1/(x_V_T_Ln1_Mac_M1+k_mac_c*x_V_T_Ln1_C3+a_cell)*(1-H_Mac_C_Ln1)*(1-H_IL10_phago_Ln1)   # Data S1 Reactions row 1416: V_T_Ln1.C3 -> V_T_Ln1.C_x
    r1417 <- k_m1_phago*x_V_T_Ln1_C4*x_V_T_Ln1_Mac_M1/(x_V_T_Ln1_Mac_M1+k_mac_c*x_V_T_Ln1_C4+a_cell)*(1-H_Mac_C_Ln1)*(1-H_IL10_phago_Ln1)   # Data S1 Reactions row 1417: V_T_Ln1.C4 -> V_T_Ln1.C_x
    r1418 <- k_m1_phago*x_V_T_Ln1_C5*x_V_T_Ln1_Mac_M1/(x_V_T_Ln1_Mac_M1+k_mac_c*x_V_T_Ln1_C5+a_cell)*(1-H_Mac_C_Ln1)*(1-H_IL10_phago_Ln1)   # Data S1 Reactions row 1418: V_T_Ln1.C5 -> V_T_Ln1.C_x
    r1419 <- k_m1_phago*x_V_T_Ln2_C1*x_V_T_Ln2_Mac_M1/(x_V_T_Ln2_Mac_M1+k_mac_c*x_V_T_Ln2_C1+a_cell)*(1-H_Mac_C_Ln2)*(1-H_IL10_phago_Ln2)   # Data S1 Reactions row 1419: V_T_Ln2.C1 -> V_T_Ln2.C_x
    r1420 <- k_m1_phago*x_V_T_Ln2_C2*x_V_T_Ln2_Mac_M1/(x_V_T_Ln2_Mac_M1+k_mac_c*x_V_T_Ln2_C2+a_cell)*(1-H_Mac_C_Ln2)*(1-H_IL10_phago_Ln2)   # Data S1 Reactions row 1420: V_T_Ln2.C2 -> V_T_Ln2.C_x
    r1421 <- k_m1_phago*x_V_T_Ln2_C3*x_V_T_Ln2_Mac_M1/(x_V_T_Ln2_Mac_M1+k_mac_c*x_V_T_Ln2_C3+a_cell)*(1-H_Mac_C_Ln2)*(1-H_IL10_phago_Ln2)   # Data S1 Reactions row 1421: V_T_Ln2.C3 -> V_T_Ln2.C_x
    r1422 <- k_m1_phago*x_V_T_Ln2_C4*x_V_T_Ln2_Mac_M1/(x_V_T_Ln2_Mac_M1+k_mac_c*x_V_T_Ln2_C4+a_cell)*(1-H_Mac_C_Ln2)*(1-H_IL10_phago_Ln2)   # Data S1 Reactions row 1422: V_T_Ln2.C4 -> V_T_Ln2.C_x
    r1423 <- k_m1_phago*x_V_T_Ln2_C5*x_V_T_Ln2_Mac_M1/(x_V_T_Ln2_Mac_M1+k_mac_c*x_V_T_Ln2_C5+a_cell)*(1-H_Mac_C_Ln2)*(1-H_IL10_phago_Ln2)   # Data S1 Reactions row 1423: V_T_Ln2.C5 -> V_T_Ln2.C_x
    r1424 <- k_m1_phago*x_V_T_other_C1*x_V_T_other_Mac_M1/(x_V_T_other_Mac_M1+k_mac_c*x_V_T_other_C1+a_cell)*(1-H_Mac_C_other)*(1-H_IL10_phago_other)   # Data S1 Reactions row 1424: V_T_other.C1 -> V_T_other.C_x
    r1425 <- k_m1_phago*x_V_T_other_C2*x_V_T_other_Mac_M1/(x_V_T_other_Mac_M1+k_mac_c*x_V_T_other_C2+a_cell)*(1-H_Mac_C_other)*(1-H_IL10_phago_other)   # Data S1 Reactions row 1425: V_T_other.C2 -> V_T_other.C_x
    r1426 <- k_m1_phago*x_V_T_other_C3*x_V_T_other_Mac_M1/(x_V_T_other_Mac_M1+k_mac_c*x_V_T_other_C3+a_cell)*(1-H_Mac_C_other)*(1-H_IL10_phago_other)   # Data S1 Reactions row 1426: V_T_other.C3 -> V_T_other.C_x
    r1427 <- k_m1_phago*x_V_T_other_C4*x_V_T_other_Mac_M1/(x_V_T_other_Mac_M1+k_mac_c*x_V_T_other_C4+a_cell)*(1-H_Mac_C_other)*(1-H_IL10_phago_other)   # Data S1 Reactions row 1427: V_T_other.C4 -> V_T_other.C_x
    r1428 <- k_m1_phago*x_V_T_other_C5*x_V_T_other_Mac_M1/(x_V_T_other_Mac_M1+k_mac_c*x_V_T_other_C5+a_cell)*(1-H_Mac_C_other)*(1-H_IL10_phago_other)   # Data S1 Reactions row 1428: V_T_other.C5 -> V_T_other.C_x

    # ---------- ODEs ----------
    # Reset events (Data S1 Events 42-65): a cancer clone that falls below 0.5
    # cell is set to 0.01 cell, and the carrying capacity K is set to 0.01 cell
    # when the tumour's C_total falls below 0.5 cell. rxode2 has no state events,
    # so each event is an 'armed' state that charges towards 1 while the trigger
    # quantity is above 0.5 cell and discharges (rate k_floor_arm) below it. On a
    # downward crossing the still-charged arm switches on a fast drain
    # (k_floor_reset) that takes the state to 0.01 cell before the arm empties;
    # afterwards the state evolves freely, as after SimBiology's reset. A quantity
    # that starts below 0.5 cell (an unseeded metastasis) is never armed, matching
    # SimBiology, which fires an event only on a false-to-true trigger transition.
    d/dt(q_V_C_nT0) <- r69-r72-r73+r74-r89+r90-r107+r108-r125+r126
    d/dt(q_V_C_T0) <- -r75-r77+r78+r94+r112+r130-r143-r146-r149-r152
    d/dt(q_V_C_nT1) <- r153-r156-r157+r158-r257+r258-r301+r302-r345+r346
    d/dt(q_V_C_T1) <- -r159-r161+r162+r262+r306+r350-r391-r431-r471-r511
    d/dt(q_V_C_T2) <- -r163-r165+r166+r266+r310+r354-r396-r436-r476-r516
    d/dt(q_V_C_T3) <- -r167-r169+r170+r270+r314+r358-r401-r441-r481-r521
    d/dt(q_V_C_T4) <- -r171-r173+r174+r274+r318+r362-r406-r446-r486-r526
    d/dt(q_V_C_T5) <- -r175-r177+r178+r278+r322+r366-r411-r451-r491-r531
    d/dt(q_V_C_T6) <- -r179-r181+r182+r282+r326+r370-r416-r456-r496-r536
    d/dt(q_V_C_T7) <- -r183-r185+r186+r286+r330+r374-r421-r461-r501-r541
    d/dt(q_V_C_T8) <- -r187-r189+r190+r290+r334+r378-r426-r466-r506-r546
    d/dt(q_V_C_aPD1) <- -r962-r963-r964-r966-r968-r970-r972+r973-r974+r975-r976+r977
    d/dt(q_V_C_aPDL1) <- -r978-r979-r980-r982-r984-r986-r988+r989-r990+r991-r992+r993
    d/dt(q_V_C_aCTLA4) <- -r994-r995-r996-r998-r1000-r1002-r1004+r1005-r1006+r1007-r1008+r1009
    d/dt(q_V_C_Th) <- -r1206-r1208+r1209+r1221+r1226+r1231-r1236-r1244-r1252-r1260
    d/dt(q_V_P_nT0) <- r70-r71+r73-r74
    d/dt(q_V_P_T0) <- -r76+r77-r78
    d/dt(q_V_P_nT1) <- r154-r155+r157-r158
    d/dt(q_V_P_T1) <- -r160+r161-r162
    d/dt(q_V_P_T2) <- -r164+r165-r166
    d/dt(q_V_P_T3) <- -r168+r169-r170
    d/dt(q_V_P_T4) <- -r172+r173-r174
    d/dt(q_V_P_T5) <- -r176+r177-r178
    d/dt(q_V_P_T6) <- -r180+r181-r182
    d/dt(q_V_P_T7) <- -r184+r185-r186
    d/dt(q_V_P_T8) <- -r188+r189-r190
    d/dt(q_V_P_aPD1) <- r963
    d/dt(q_V_P_aPDL1) <- r979
    d/dt(q_V_P_aCTLA4) <- r995
    d/dt(q_V_P_Th) <- -r1207+r1208-r1209
    d/dt(q_V_T_C_x) <- -r1+r18+r20+r22+r24+r26+r547+r548+r549+r550+r551+r1409+r1410+r1411+r1412+r1413
    d/dt(q_V_T_T1_exh) <- -r2+r387+r388+r389+r390+r392+r393+r394+r395+r397+r398+r399+r400+r402+r403+r404+r405+r407+r408+r409+r410+r412+r413+r414+r415+r417+r418+r419+r420+r422+r423+r424+r425
    d/dt(q_V_T_Th_exh) <- -r3+r1234+r1235
    n_q_V_T_C1 <- r17-r18-r547-r1409
    d/dt(q_V_T_C1) <- n_q_V_T_C1 - k_floor_reset*arm_V_T_C1*(q_V_T_C1 < 0.5)*(q_V_T_C1 > 0.01)*(q_V_T_C1 - 0.01)   # Data S1 Event: 'V_T.C1 < 0.5*cell' -> 'V_T.C1 = 0.01*cell'
    d/dt(arm_V_T_C1) <- k_floor_arm*((q_V_T_C1 > 0.5) - arm_V_T_C1)
    if (init_rules == 1) {
      arm_V_T_C1(0) <- (ncells_c1 > 0.5)
    }
    n_q_V_T_C2 <- r19-r20-r548-r1410
    d/dt(q_V_T_C2) <- n_q_V_T_C2 - k_floor_reset*arm_V_T_C2*(q_V_T_C2 < 0.5)*(q_V_T_C2 > 0.01)*(q_V_T_C2 - 0.01)   # Data S1 Event: 'V_T.C2 < 0.5*cell' -> 'V_T.C2 = 0.01*cell'
    d/dt(arm_V_T_C2) <- k_floor_arm*((q_V_T_C2 > 0.5) - arm_V_T_C2)
    if (init_rules == 1) {
      arm_V_T_C2(0) <- (ncells_c2 > 0.5)
    }
    n_q_V_T_C3 <- r21-r22-r549-r1411
    d/dt(q_V_T_C3) <- n_q_V_T_C3 - k_floor_reset*arm_V_T_C3*(q_V_T_C3 < 0.5)*(q_V_T_C3 > 0.01)*(q_V_T_C3 - 0.01)   # Data S1 Event: 'V_T.C3 < 0.5*cell' -> 'V_T.C3 = 0.01*cell'
    d/dt(arm_V_T_C3) <- k_floor_arm*((q_V_T_C3 > 0.5) - arm_V_T_C3)
    if (init_rules == 1) {
      arm_V_T_C3(0) <- (ncells_c3 > 0.5)
    }
    n_q_V_T_C4 <- r23-r24-r550-r1412
    d/dt(q_V_T_C4) <- n_q_V_T_C4 - k_floor_reset*arm_V_T_C4*(q_V_T_C4 < 0.5)*(q_V_T_C4 > 0.01)*(q_V_T_C4 - 0.01)   # Data S1 Event: 'V_T.C4 < 0.5*cell' -> 'V_T.C4 = 0.01*cell'
    d/dt(arm_V_T_C4) <- k_floor_arm*((q_V_T_C4 > 0.5) - arm_V_T_C4)
    if (init_rules == 1) {
      arm_V_T_C4(0) <- (ncells_c4 > 0.5)
    }
    n_q_V_T_C5 <- r25-r26-r551-r1413
    d/dt(q_V_T_C5) <- n_q_V_T_C5 - k_floor_reset*arm_V_T_C5*(q_V_T_C5 < 0.5)*(q_V_T_C5 > 0.01)*(q_V_T_C5 - 0.01)   # Data S1 Event: 'V_T.C5 < 0.5*cell' -> 'V_T.C5 = 0.01*cell'
    d/dt(arm_V_T_C5) <- k_floor_arm*((q_V_T_C5 > 0.5) - arm_V_T_C5)
    if (init_rules == 1) {
      arm_V_T_C5(0) <- (ncells_c5 > 0.5)
    }
    n_q_V_T_K <- r15-r16
    d/dt(q_V_T_K) <- n_q_V_T_K - k_floor_reset*arm_V_T_K*(C_total < 0.5)*(q_V_T_K > 0.01)*(q_V_T_K - 0.01)   # Data S1 Event: 'C_total < 0.5*cell' -> 'V_T.K = 0.01*cell'
    d/dt(arm_V_T_K) <- k_floor_arm*((C_total > 0.5) - arm_V_T_K)
    if (init_rules == 1) {
      arm_V_T_K(0) <- (ncells_c1 + ncells_c2 + ncells_c3 + ncells_c4 + ncells_c5 > 0.5)
    }
    d/dt(q_V_T_c_vas) <- r13-r14+r1310
    d/dt(q_V_T_T0) <- -r141-r142+r143+r1233
    d/dt(q_V_T_T1) <- -r387-r388-r389-r390+r391
    d/dt(q_V_T_T2) <- -r392-r393-r394-r395+r396
    d/dt(q_V_T_T3) <- -r397-r398-r399-r400+r401
    d/dt(q_V_T_T4) <- -r402-r403-r404-r405+r406
    d/dt(q_V_T_T5) <- -r407-r408-r409-r410+r411
    d/dt(q_V_T_T6) <- -r412-r413-r414-r415+r416
    d/dt(q_V_T_T7) <- -r417-r418-r419-r420+r421
    d/dt(q_V_T_T8) <- -r422-r423-r424-r425+r426
    d/dt(q_V_T_APC) <- r567-r568
    d/dt(q_V_T_mAPC) <- r568-r569-r570
    d/dt(q_V_T_c) <- r571+r572
    d/dt(q_V_T_P0) <- r602-r603-r604
    d/dt(q_V_T_P1) <- r642-r643-r644
    d/dt(q_V_T_P2) <- r682-r683-r684
    d/dt(q_V_T_P3) <- r722-r723-r724
    d/dt(q_V_T_P4) <- r762-r763-r764
    d/dt(q_V_T_P5) <- r802-r803-r804
    d/dt(q_V_T_P6) <- r842-r843-r844
    d/dt(q_V_T_P7) <- r882-r883-r884
    d/dt(q_V_T_P8) <- r922-r923-r924
    d/dt(q_V_T_aPD1) <- r964-r965
    d/dt(q_V_T_aPDL1) <- r980-r981
    d/dt(q_V_T_aCTLA4) <- r996-r997
    d/dt(q_V_T_Th) <- -r1233-r1234-r1235+r1236
    d/dt(q_V_T_TGFb) <- r1237+r1238+r1309
    d/dt(q_V_T_IFNg) <- r1239-r1240
    d/dt(q_V_T_MDSC) <- r1265-r1266-r1267
    d/dt(q_V_T_NO) <- -r1270+r1272
    d/dt(q_V_T_ArgI) <- -r1271+r1273
    d/dt(q_V_T_CCL2) <- r1268-r1269
    d/dt(q_V_T_Mac_M1) <- r1301-r1302-r1304-r1313+r1314
    d/dt(q_V_T_Mac_M2) <- -r1303-r1305+r1313-r1314
    d/dt(q_V_T_IL12) <- r1306+r1307-r1308
    d/dt(q_V_T_IL10) <- r1311-r1312
    d/dt(q_V_T_Ln1_C_x) <- -r4+r32+r34+r36+r38+r40+r552+r553+r554+r555+r556+r1414+r1415+r1416+r1417+r1418
    d/dt(q_V_T_Ln1_T1_exh) <- -r5+r427+r428+r429+r430+r432+r433+r434+r435+r437+r438+r439+r440+r442+r443+r444+r445+r447+r448+r449+r450+r452+r453+r454+r455+r457+r458+r459+r460+r462+r463+r464+r465
    d/dt(q_V_T_Ln1_Th_exh) <- -r6+r1242+r1243
    n_q_V_T_Ln1_C1 <- r31-r32-r552-r1414
    d/dt(q_V_T_Ln1_C1) <- n_q_V_T_Ln1_C1 - k_floor_reset*arm_V_T_Ln1_C1*(q_V_T_Ln1_C1 < 0.5)*(q_V_T_Ln1_C1 > 0.01)*(q_V_T_Ln1_C1 - 0.01)   # Data S1 Event: 'V_T_Ln1.C1 < 0.5*cell' -> 'V_T_Ln1.C1 = 0.01*cell'
    d/dt(arm_V_T_Ln1_C1) <- k_floor_arm*((q_V_T_Ln1_C1 > 0.5) - arm_V_T_Ln1_C1)
    n_q_V_T_Ln1_C2 <- r33-r34-r553-r1415
    d/dt(q_V_T_Ln1_C2) <- n_q_V_T_Ln1_C2 - k_floor_reset*arm_V_T_Ln1_C2*(q_V_T_Ln1_C2 < 0.5)*(q_V_T_Ln1_C2 > 0.01)*(q_V_T_Ln1_C2 - 0.01)   # Data S1 Event: 'V_T_Ln1.C2 < 0.5*cell' -> 'V_T_Ln1.C2 = 0.01*cell'
    d/dt(arm_V_T_Ln1_C2) <- k_floor_arm*((q_V_T_Ln1_C2 > 0.5) - arm_V_T_Ln1_C2)
    n_q_V_T_Ln1_C3 <- r35-r36-r554-r1416
    d/dt(q_V_T_Ln1_C3) <- n_q_V_T_Ln1_C3 - k_floor_reset*arm_V_T_Ln1_C3*(q_V_T_Ln1_C3 < 0.5)*(q_V_T_Ln1_C3 > 0.01)*(q_V_T_Ln1_C3 - 0.01)   # Data S1 Event: 'V_T_Ln1.C3 < 0.5*cell' -> 'V_T_Ln1.C3 = 0.01*cell'
    d/dt(arm_V_T_Ln1_C3) <- k_floor_arm*((q_V_T_Ln1_C3 > 0.5) - arm_V_T_Ln1_C3)
    n_q_V_T_Ln1_C4 <- r37-r38-r555-r1417
    d/dt(q_V_T_Ln1_C4) <- n_q_V_T_Ln1_C4 - k_floor_reset*arm_V_T_Ln1_C4*(q_V_T_Ln1_C4 < 0.5)*(q_V_T_Ln1_C4 > 0.01)*(q_V_T_Ln1_C4 - 0.01)   # Data S1 Event: 'V_T_Ln1.C4 < 0.5*cell' -> 'V_T_Ln1.C4 = 0.01*cell'
    d/dt(arm_V_T_Ln1_C4) <- k_floor_arm*((q_V_T_Ln1_C4 > 0.5) - arm_V_T_Ln1_C4)
    n_q_V_T_Ln1_C5 <- r39-r40-r556-r1418
    d/dt(q_V_T_Ln1_C5) <- n_q_V_T_Ln1_C5 - k_floor_reset*arm_V_T_Ln1_C5*(q_V_T_Ln1_C5 < 0.5)*(q_V_T_Ln1_C5 > 0.01)*(q_V_T_Ln1_C5 - 0.01)   # Data S1 Event: 'V_T_Ln1.C5 < 0.5*cell' -> 'V_T_Ln1.C5 = 0.01*cell'
    d/dt(arm_V_T_Ln1_C5) <- k_floor_arm*((q_V_T_Ln1_C5 > 0.5) - arm_V_T_Ln1_C5)
    n_q_V_T_Ln1_K <- r29-r30
    d/dt(q_V_T_Ln1_K) <- n_q_V_T_Ln1_K - k_floor_reset*arm_V_T_Ln1_K*(C_Ln1_total < 0.5)*(q_V_T_Ln1_K > 0.01)*(q_V_T_Ln1_K - 0.01)   # Data S1 Event: 'C_total_Ln1 < 0.5*cell' -> 'V_T_Ln1.K = 0.01*cell'
    d/dt(arm_V_T_Ln1_K) <- k_floor_arm*((C_Ln1_total > 0.5) - arm_V_T_Ln1_K)
    d/dt(q_V_T_Ln1_c_vas) <- r27-r28+r1324
    d/dt(q_V_T_Ln1_T0) <- -r144-r145+r146+r1241
    d/dt(q_V_T_Ln1_T1) <- -r427-r428-r429-r430+r431
    d/dt(q_V_T_Ln1_T2) <- -r432-r433-r434-r435+r436
    d/dt(q_V_T_Ln1_T3) <- -r437-r438-r439-r440+r441
    d/dt(q_V_T_Ln1_T4) <- -r442-r443-r444-r445+r446
    d/dt(q_V_T_Ln1_T5) <- -r447-r448-r449-r450+r451
    d/dt(q_V_T_Ln1_T6) <- -r452-r453-r454-r455+r456
    d/dt(q_V_T_Ln1_T7) <- -r457-r458-r459-r460+r461
    d/dt(q_V_T_Ln1_T8) <- -r462-r463-r464-r465+r466
    d/dt(q_V_T_Ln1_APC) <- r573-r574
    d/dt(q_V_T_Ln1_mAPC) <- r574-r575-r576
    d/dt(q_V_T_Ln1_c) <- r577+r578
    d/dt(q_V_T_Ln1_P0) <- r612-r613-r614
    d/dt(q_V_T_Ln1_P1) <- r652-r653-r654
    d/dt(q_V_T_Ln1_P2) <- r692-r693-r694
    d/dt(q_V_T_Ln1_P3) <- r732-r733-r734
    d/dt(q_V_T_Ln1_P4) <- r772-r773-r774
    d/dt(q_V_T_Ln1_P5) <- r812-r813-r814
    d/dt(q_V_T_Ln1_P6) <- r852-r853-r854
    d/dt(q_V_T_Ln1_P7) <- r892-r893-r894
    d/dt(q_V_T_Ln1_P8) <- r932-r933-r934
    d/dt(q_V_T_Ln1_aPD1) <- r966-r967
    d/dt(q_V_T_Ln1_aPDL1) <- r982-r983
    d/dt(q_V_T_Ln1_aCTLA4) <- r998-r999
    d/dt(q_V_T_Ln1_Th) <- -r1241-r1242-r1243+r1244
    d/dt(q_V_T_Ln1_TGFb) <- r1245+r1246+r1323
    d/dt(q_V_T_Ln1_IFNg) <- r1247-r1248
    d/dt(q_V_T_Ln1_MDSC) <- r1274-r1275-r1276
    d/dt(q_V_T_Ln1_NO) <- -r1279+r1281
    d/dt(q_V_T_Ln1_ArgI) <- -r1280+r1282
    d/dt(q_V_T_Ln1_CCL2) <- r1277-r1278
    d/dt(q_V_T_Ln1_Mac_M1) <- r1315-r1316-r1318-r1327+r1328
    d/dt(q_V_T_Ln1_Mac_M2) <- -r1317-r1319+r1327-r1328
    d/dt(q_V_T_Ln1_IL12) <- r1320+r1321-r1322
    d/dt(q_V_T_Ln1_IL10) <- r1325-r1326
    d/dt(q_V_T_Ln2_C_x) <- -r7+r46+r48+r50+r52+r54+r557+r558+r559+r560+r561+r1419+r1420+r1421+r1422+r1423
    d/dt(q_V_T_Ln2_T1_exh) <- -r8+r467+r468+r469+r470+r472+r473+r474+r475+r477+r478+r479+r480+r482+r483+r484+r485+r487+r488+r489+r490+r492+r493+r494+r495+r497+r498+r499+r500+r502+r503+r504+r505
    d/dt(q_V_T_Ln2_Th_exh) <- -r9+r1250+r1251
    n_q_V_T_Ln2_C1 <- r45-r46-r557-r1419
    d/dt(q_V_T_Ln2_C1) <- n_q_V_T_Ln2_C1 - k_floor_reset*arm_V_T_Ln2_C1*(q_V_T_Ln2_C1 < 0.5)*(q_V_T_Ln2_C1 > 0.01)*(q_V_T_Ln2_C1 - 0.01)   # Data S1 Event: 'V_T_Ln2.C1 < 0.5*cell' -> 'V_T_Ln2.C1 = 0.01*cell'
    d/dt(arm_V_T_Ln2_C1) <- k_floor_arm*((q_V_T_Ln2_C1 > 0.5) - arm_V_T_Ln2_C1)
    n_q_V_T_Ln2_C2 <- r47-r48-r558-r1420
    d/dt(q_V_T_Ln2_C2) <- n_q_V_T_Ln2_C2 - k_floor_reset*arm_V_T_Ln2_C2*(q_V_T_Ln2_C2 < 0.5)*(q_V_T_Ln2_C2 > 0.01)*(q_V_T_Ln2_C2 - 0.01)   # Data S1 Event: 'V_T_Ln2.C2 < 0.5*cell' -> 'V_T_Ln2.C2 = 0.01*cell'
    d/dt(arm_V_T_Ln2_C2) <- k_floor_arm*((q_V_T_Ln2_C2 > 0.5) - arm_V_T_Ln2_C2)
    n_q_V_T_Ln2_C3 <- r49-r50-r559-r1421
    d/dt(q_V_T_Ln2_C3) <- n_q_V_T_Ln2_C3 - k_floor_reset*arm_V_T_Ln2_C3*(q_V_T_Ln2_C3 < 0.5)*(q_V_T_Ln2_C3 > 0.01)*(q_V_T_Ln2_C3 - 0.01)   # Data S1 Event: 'V_T_Ln2.C3 < 0.5*cell' -> 'V_T_Ln2.C3 = 0.01*cell'
    d/dt(arm_V_T_Ln2_C3) <- k_floor_arm*((q_V_T_Ln2_C3 > 0.5) - arm_V_T_Ln2_C3)
    n_q_V_T_Ln2_C4 <- r51-r52-r560-r1422
    d/dt(q_V_T_Ln2_C4) <- n_q_V_T_Ln2_C4 - k_floor_reset*arm_V_T_Ln2_C4*(q_V_T_Ln2_C4 < 0.5)*(q_V_T_Ln2_C4 > 0.01)*(q_V_T_Ln2_C4 - 0.01)   # Data S1 Event: 'V_T_Ln2.C4 < 0.5*cell' -> 'V_T_Ln2.C4 = 0.01*cell'
    d/dt(arm_V_T_Ln2_C4) <- k_floor_arm*((q_V_T_Ln2_C4 > 0.5) - arm_V_T_Ln2_C4)
    n_q_V_T_Ln2_C5 <- r53-r54-r561-r1423
    d/dt(q_V_T_Ln2_C5) <- n_q_V_T_Ln2_C5 - k_floor_reset*arm_V_T_Ln2_C5*(q_V_T_Ln2_C5 < 0.5)*(q_V_T_Ln2_C5 > 0.01)*(q_V_T_Ln2_C5 - 0.01)   # Data S1 Event: 'V_T_Ln2.C5 < 0.5*cell' -> 'V_T_Ln2.C5 = 0.01*cell'
    d/dt(arm_V_T_Ln2_C5) <- k_floor_arm*((q_V_T_Ln2_C5 > 0.5) - arm_V_T_Ln2_C5)
    n_q_V_T_Ln2_K <- r43-r44
    d/dt(q_V_T_Ln2_K) <- n_q_V_T_Ln2_K - k_floor_reset*arm_V_T_Ln2_K*(C_Ln2_total < 0.5)*(q_V_T_Ln2_K > 0.01)*(q_V_T_Ln2_K - 0.01)   # Data S1 Event: 'C_total_Ln2 < 0.5*cell' -> 'V_T_Ln2.K = 0.01*cell'
    d/dt(arm_V_T_Ln2_K) <- k_floor_arm*((C_Ln2_total > 0.5) - arm_V_T_Ln2_K)
    d/dt(q_V_T_Ln2_c_vas) <- r41-r42+r1338
    d/dt(q_V_T_Ln2_T0) <- -r147-r148+r149+r1249
    d/dt(q_V_T_Ln2_T1) <- -r467-r468-r469-r470+r471
    d/dt(q_V_T_Ln2_T2) <- -r472-r473-r474-r475+r476
    d/dt(q_V_T_Ln2_T3) <- -r477-r478-r479-r480+r481
    d/dt(q_V_T_Ln2_T4) <- -r482-r483-r484-r485+r486
    d/dt(q_V_T_Ln2_T5) <- -r487-r488-r489-r490+r491
    d/dt(q_V_T_Ln2_T6) <- -r492-r493-r494-r495+r496
    d/dt(q_V_T_Ln2_T7) <- -r497-r498-r499-r500+r501
    d/dt(q_V_T_Ln2_T8) <- -r502-r503-r504-r505+r506
    d/dt(q_V_T_Ln2_APC) <- r579-r580
    d/dt(q_V_T_Ln2_mAPC) <- r580-r581-r582
    d/dt(q_V_T_Ln2_c) <- r583+r584
    d/dt(q_V_T_Ln2_P0) <- r622-r623-r624
    d/dt(q_V_T_Ln2_P1) <- r662-r663-r664
    d/dt(q_V_T_Ln2_P2) <- r702-r703-r704
    d/dt(q_V_T_Ln2_P3) <- r742-r743-r744
    d/dt(q_V_T_Ln2_P4) <- r782-r783-r784
    d/dt(q_V_T_Ln2_P5) <- r822-r823-r824
    d/dt(q_V_T_Ln2_P6) <- r862-r863-r864
    d/dt(q_V_T_Ln2_P7) <- r902-r903-r904
    d/dt(q_V_T_Ln2_P8) <- r942-r943-r944
    d/dt(q_V_T_Ln2_aPD1) <- r968-r969
    d/dt(q_V_T_Ln2_aPDL1) <- r984-r985
    d/dt(q_V_T_Ln2_aCTLA4) <- r1000-r1001
    d/dt(q_V_T_Ln2_Th) <- -r1249-r1250-r1251+r1252
    d/dt(q_V_T_Ln2_TGFb) <- r1253+r1254+r1337
    d/dt(q_V_T_Ln2_IFNg) <- r1255-r1256
    d/dt(q_V_T_Ln2_MDSC) <- r1283-r1284-r1285
    d/dt(q_V_T_Ln2_NO) <- -r1288+r1290
    d/dt(q_V_T_Ln2_ArgI) <- -r1289+r1291
    d/dt(q_V_T_Ln2_CCL2) <- r1286-r1287
    d/dt(q_V_T_Ln2_Mac_M1) <- r1329-r1330-r1332-r1341+r1342
    d/dt(q_V_T_Ln2_Mac_M2) <- -r1331-r1333+r1341-r1342
    d/dt(q_V_T_Ln2_IL12) <- r1334+r1335-r1336
    d/dt(q_V_T_Ln2_IL10) <- r1339-r1340
    d/dt(q_V_T_other_C_x) <- -r10+r60+r62+r64+r66+r68+r562+r563+r564+r565+r566+r1424+r1425+r1426+r1427+r1428
    d/dt(q_V_T_other_T1_exh) <- -r11+r507+r508+r509+r510+r512+r513+r514+r515+r517+r518+r519+r520+r522+r523+r524+r525+r527+r528+r529+r530+r532+r533+r534+r535+r537+r538+r539+r540+r542+r543+r544+r545
    d/dt(q_V_T_other_Th_exh) <- -r12+r1258+r1259
    n_q_V_T_other_C1 <- r59-r60-r562-r1424
    d/dt(q_V_T_other_C1) <- n_q_V_T_other_C1 - k_floor_reset*arm_V_T_other_C1*(q_V_T_other_C1 < 0.5)*(q_V_T_other_C1 > 0.01)*(q_V_T_other_C1 - 0.01)   # Data S1 Event: 'V_T_other.C1 < 0.5*cell' -> 'V_T_other.C1 = 0.01*cell'
    d/dt(arm_V_T_other_C1) <- k_floor_arm*((q_V_T_other_C1 > 0.5) - arm_V_T_other_C1)
    n_q_V_T_other_C2 <- r61-r62-r563-r1425
    d/dt(q_V_T_other_C2) <- n_q_V_T_other_C2 - k_floor_reset*arm_V_T_other_C2*(q_V_T_other_C2 < 0.5)*(q_V_T_other_C2 > 0.01)*(q_V_T_other_C2 - 0.01)   # Data S1 Event: 'V_T_other.C2 < 0.5*cell' -> 'V_T_other.C2 = 0.01*cell'
    d/dt(arm_V_T_other_C2) <- k_floor_arm*((q_V_T_other_C2 > 0.5) - arm_V_T_other_C2)
    n_q_V_T_other_C3 <- r63-r64-r564-r1426
    d/dt(q_V_T_other_C3) <- n_q_V_T_other_C3 - k_floor_reset*arm_V_T_other_C3*(q_V_T_other_C3 < 0.5)*(q_V_T_other_C3 > 0.01)*(q_V_T_other_C3 - 0.01)   # Data S1 Event: 'V_T_other.C3 < 0.5*cell' -> 'V_T_other.C3 = 0.01*cell'
    d/dt(arm_V_T_other_C3) <- k_floor_arm*((q_V_T_other_C3 > 0.5) - arm_V_T_other_C3)
    n_q_V_T_other_C4 <- r65-r66-r565-r1427
    d/dt(q_V_T_other_C4) <- n_q_V_T_other_C4 - k_floor_reset*arm_V_T_other_C4*(q_V_T_other_C4 < 0.5)*(q_V_T_other_C4 > 0.01)*(q_V_T_other_C4 - 0.01)   # Data S1 Event: 'V_T_other.C4 < 0.5*cell' -> 'V_T_other.C4 = 0.01*cell'
    d/dt(arm_V_T_other_C4) <- k_floor_arm*((q_V_T_other_C4 > 0.5) - arm_V_T_other_C4)
    n_q_V_T_other_C5 <- r67-r68-r566-r1428
    d/dt(q_V_T_other_C5) <- n_q_V_T_other_C5 - k_floor_reset*arm_V_T_other_C5*(q_V_T_other_C5 < 0.5)*(q_V_T_other_C5 > 0.01)*(q_V_T_other_C5 - 0.01)   # Data S1 Event: 'V_T_other.C5 < 0.5*cell' -> 'V_T_other.C5 = 0.01*cell'
    d/dt(arm_V_T_other_C5) <- k_floor_arm*((q_V_T_other_C5 > 0.5) - arm_V_T_other_C5)
    n_q_V_T_other_K <- r57-r58
    d/dt(q_V_T_other_K) <- n_q_V_T_other_K - k_floor_reset*arm_V_T_other_K*(C_other_total < 0.5)*(q_V_T_other_K > 0.01)*(q_V_T_other_K - 0.01)   # Data S1 Event: 'C_total_other < 0.5*cell' -> 'V_T_other.K = 0.01*cell'
    d/dt(arm_V_T_other_K) <- k_floor_arm*((C_other_total > 0.5) - arm_V_T_other_K)
    d/dt(q_V_T_other_c_vas) <- r55-r56+r1352
    d/dt(q_V_T_other_T0) <- -r150-r151+r152+r1257
    d/dt(q_V_T_other_T1) <- -r507-r508-r509-r510+r511
    d/dt(q_V_T_other_T2) <- -r512-r513-r514-r515+r516
    d/dt(q_V_T_other_T3) <- -r517-r518-r519-r520+r521
    d/dt(q_V_T_other_T4) <- -r522-r523-r524-r525+r526
    d/dt(q_V_T_other_T5) <- -r527-r528-r529-r530+r531
    d/dt(q_V_T_other_T6) <- -r532-r533-r534-r535+r536
    d/dt(q_V_T_other_T7) <- -r537-r538-r539-r540+r541
    d/dt(q_V_T_other_T8) <- -r542-r543-r544-r545+r546
    d/dt(q_V_T_other_APC) <- r585-r586
    d/dt(q_V_T_other_mAPC) <- r586-r587-r588
    d/dt(q_V_T_other_c) <- r589+r590
    d/dt(q_V_T_other_P0) <- r632-r633-r634
    d/dt(q_V_T_other_P1) <- r672-r673-r674
    d/dt(q_V_T_other_P2) <- r712-r713-r714
    d/dt(q_V_T_other_P3) <- r752-r753-r754
    d/dt(q_V_T_other_P4) <- r792-r793-r794
    d/dt(q_V_T_other_P5) <- r832-r833-r834
    d/dt(q_V_T_other_P6) <- r872-r873-r874
    d/dt(q_V_T_other_P7) <- r912-r913-r914
    d/dt(q_V_T_other_P8) <- r952-r953-r954
    d/dt(q_V_T_other_aPD1) <- r970-r971
    d/dt(q_V_T_other_aPDL1) <- r986-r987
    d/dt(q_V_T_other_aCTLA4) <- r1002-r1003
    d/dt(q_V_T_other_Th) <- -r1257-r1258-r1259+r1260
    d/dt(q_V_T_other_TGFb) <- r1261+r1262+r1351
    d/dt(q_V_T_other_IFNg) <- r1263-r1264
    d/dt(q_V_T_other_MDSC) <- r1292-r1293-r1294
    d/dt(q_V_T_other_NO) <- -r1297+r1299
    d/dt(q_V_T_other_ArgI) <- -r1298+r1300
    d/dt(q_V_T_other_CCL2) <- r1295-r1296
    d/dt(q_V_T_other_Mac_M1) <- r1343-r1344-r1346-r1355+r1356
    d/dt(q_V_T_other_Mac_M2) <- -r1345-r1347+r1355-r1356
    d/dt(q_V_T_other_IL12) <- r1348+r1349-r1350
    d/dt(q_V_T_other_IL10) <- r1353-r1354
    d/dt(q_V_LN_nT0) <- -r79-r87+r88+r89-r90-r1210
    d/dt(q_V_LN_aT0) <- r80-r91
    d/dt(q_V_LN_T0) <- r92-r93-r94
    d/dt(q_V_LN_IL2) <- -r95-r96-r97-r98-r99-r100-r101-r102-r103-r104+r291+r292+r293+r294+r295+r296+r297+r298+r1222
    d/dt(q_V_LN_nT1) <- -r191-r193-r195-r197-r199-r201-r203-r205+r255-r256+r257-r258
    d/dt(q_V_LN_aT1) <- r192-r259
    d/dt(q_V_LN_T1) <- r260-r261-r262
    d/dt(q_V_LN_aT2) <- r194-r263
    d/dt(q_V_LN_T2) <- r264-r265-r266
    d/dt(q_V_LN_aT3) <- r196-r267
    d/dt(q_V_LN_T3) <- r268-r269-r270
    d/dt(q_V_LN_aT4) <- r198-r271
    d/dt(q_V_LN_T4) <- r272-r273-r274
    d/dt(q_V_LN_aT5) <- r200-r275
    d/dt(q_V_LN_T5) <- r276-r277-r278
    d/dt(q_V_LN_aT6) <- r202-r279
    d/dt(q_V_LN_T6) <- r280-r281-r282
    d/dt(q_V_LN_aT7) <- r204-r283
    d/dt(q_V_LN_T7) <- r284-r285-r286
    d/dt(q_V_LN_aT8) <- r206-r287
    d/dt(q_V_LN_T8) <- r288-r289-r290
    d/dt(q_V_LN_mAPC) <- r569-r594
    d/dt(q_V_LN_APC) <- r591
    d/dt(q_V_LN_aPD1) <- r965+r972-r973
    d/dt(q_V_LN_aPDL1) <- r981+r988-r989
    d/dt(q_V_LN_aCTLA4) <- r997+r1004-r1005
    d/dt(q_V_LN_aTh) <- r1211-r1218
    d/dt(q_V_LN_Th) <- r1219-r1220-r1221
    d/dt(q_V_LN_Ln1_nT0) <- -r81-r83-r105+r106+r107-r108-r1212-r1214
    d/dt(q_V_LN_Ln1_aT0) <- r82+r84-r109
    d/dt(q_V_LN_Ln1_T0) <- r110-r111-r112
    d/dt(q_V_LN_Ln1_IL2) <- -r113-r114-r115-r116-r117-r118-r119-r120-r121-r122+r335+r336+r337+r338+r339+r340+r341+r342+r1227
    d/dt(q_V_LN_Ln1_nT1) <- -r207-r209-r211-r213-r215-r217-r219-r221-r223-r225-r227-r229-r231-r233-r235-r237+r299-r300+r301-r302
    d/dt(q_V_LN_Ln1_aT1) <- r208+r224-r303
    d/dt(q_V_LN_Ln1_T1) <- r304-r305-r306
    d/dt(q_V_LN_Ln1_aT2) <- r210+r226-r307
    d/dt(q_V_LN_Ln1_T2) <- r308-r309-r310
    d/dt(q_V_LN_Ln1_aT3) <- r212+r228-r311
    d/dt(q_V_LN_Ln1_T3) <- r312-r313-r314
    d/dt(q_V_LN_Ln1_aT4) <- r214+r230-r315
    d/dt(q_V_LN_Ln1_T4) <- r316-r317-r318
    d/dt(q_V_LN_Ln1_aT5) <- r216+r232-r319
    d/dt(q_V_LN_Ln1_T5) <- r320-r321-r322
    d/dt(q_V_LN_Ln1_aT6) <- r218+r234-r323
    d/dt(q_V_LN_Ln1_T6) <- r324-r325-r326
    d/dt(q_V_LN_Ln1_aT7) <- r220+r236-r327
    d/dt(q_V_LN_Ln1_T7) <- r328-r329-r330
    d/dt(q_V_LN_Ln1_aT8) <- r222+r238-r331
    d/dt(q_V_LN_Ln1_T8) <- r332-r333-r334
    d/dt(q_V_LN_Ln1_mAPC_Ln1) <- r575-r595
    d/dt(q_V_LN_Ln1_mAPC_Ln2) <- r581-r596
    d/dt(q_V_LN_Ln1_APC) <- r592
    d/dt(q_V_LN_Ln1_aPD1) <- r967+r969+r974-r975
    d/dt(q_V_LN_Ln1_aPDL1) <- r983+r985+r990-r991
    d/dt(q_V_LN_Ln1_aCTLA4) <- r999+r1001+r1006-r1007
    d/dt(q_V_LN_Ln1_aTh) <- r1213+r1215-r1223
    d/dt(q_V_LN_Ln1_Th) <- r1224-r1225-r1226
    d/dt(q_V_LN_Ln2_nT0) <- -r85-r123+r124+r125-r126-r1216
    d/dt(q_V_LN_Ln2_aT0) <- r86-r127
    d/dt(q_V_LN_Ln2_T0) <- r128-r129-r130
    d/dt(q_V_LN_Ln2_IL2) <- -r131-r132-r133-r134-r135-r136-r137-r138-r139-r140+r379+r380+r381+r382+r383+r384+r385+r386+r1232
    d/dt(q_V_LN_Ln2_nT1) <- -r239-r241-r243-r245-r247-r249-r251-r253+r343-r344+r345-r346
    d/dt(q_V_LN_Ln2_aT1) <- r240-r347
    d/dt(q_V_LN_Ln2_T1) <- r348-r349-r350
    d/dt(q_V_LN_Ln2_aT2) <- r242-r351
    d/dt(q_V_LN_Ln2_T2) <- r352-r353-r354
    d/dt(q_V_LN_Ln2_aT3) <- r244-r355
    d/dt(q_V_LN_Ln2_T3) <- r356-r357-r358
    d/dt(q_V_LN_Ln2_aT4) <- r246-r359
    d/dt(q_V_LN_Ln2_T4) <- r360-r361-r362
    d/dt(q_V_LN_Ln2_aT5) <- r248-r363
    d/dt(q_V_LN_Ln2_T5) <- r364-r365-r366
    d/dt(q_V_LN_Ln2_aT6) <- r250-r367
    d/dt(q_V_LN_Ln2_T6) <- r368-r369-r370
    d/dt(q_V_LN_Ln2_aT7) <- r252-r371
    d/dt(q_V_LN_Ln2_T7) <- r372-r373-r374
    d/dt(q_V_LN_Ln2_aT8) <- r254-r375
    d/dt(q_V_LN_Ln2_T8) <- r376-r377-r378
    d/dt(q_V_LN_Ln2_mAPC_other) <- r587-r597
    d/dt(q_V_LN_Ln2_APC) <- r593
    d/dt(q_V_LN_Ln2_aPD1) <- r971+r976-r977
    d/dt(q_V_LN_Ln2_aPDL1) <- r987+r992-r993
    d/dt(q_V_LN_Ln2_aCTLA4) <- r1003+r1008-r1009
    d/dt(q_V_LN_Ln2_aTh) <- r1217-r1228
    d/dt(q_V_LN_Ln2_Th) <- r1229-r1230-r1231
    d/dt(c_V_e_P0) <- (r605-r606)/vol_v_e
    d/dt(c_V_e_p0) <- (r606-r607-r608+r609)/vol_v_e
    d/dt(c_V_e_P1) <- (r645-r646)/vol_v_e
    d/dt(c_V_e_p1) <- (r646-r647-r648+r649)/vol_v_e
    d/dt(c_V_e_P2) <- (r685-r686)/vol_v_e
    d/dt(c_V_e_p2) <- (r686-r687-r688+r689)/vol_v_e
    d/dt(c_V_e_P3) <- (r725-r726)/vol_v_e
    d/dt(c_V_e_p3) <- (r726-r727-r728+r729)/vol_v_e
    d/dt(c_V_e_P4) <- (r765-r766)/vol_v_e
    d/dt(c_V_e_p4) <- (r766-r767-r768+r769)/vol_v_e
    d/dt(c_V_e_P5) <- (r805-r806)/vol_v_e
    d/dt(c_V_e_p5) <- (r806-r807-r808+r809)/vol_v_e
    d/dt(c_V_e_P6) <- (r845-r846)/vol_v_e
    d/dt(c_V_e_p6) <- (r846-r847-r848+r849)/vol_v_e
    d/dt(c_V_e_P7) <- (r885-r886)/vol_v_e
    d/dt(c_V_e_p7) <- (r886-r887-r888+r889)/vol_v_e
    d/dt(c_V_e_P8) <- (r925-r926)/vol_v_e
    d/dt(c_V_e_p8) <- (r926-r927-r928+r929)/vol_v_e
    d/dt(c_A_e_M1) <- (-r598-r608+r609-r648+r649-r688+r689-r728+r729-r768+r769-r808+r809-r848+r849-r888+r889-r928+r929)*(avogadro_per_nmol*1e-10)/vol_a_e
    d/dt(c_A_e_M1p0) <- (r608-r609-r611)*(avogadro_per_nmol*1e-10)/vol_a_e
    d/dt(c_A_e_M1p1) <- (r648-r649-r651)*(avogadro_per_nmol*1e-10)/vol_a_e
    d/dt(c_A_e_M1p2) <- (r688-r689-r691)*(avogadro_per_nmol*1e-10)/vol_a_e
    d/dt(c_A_e_M1p3) <- (r728-r729-r731)*(avogadro_per_nmol*1e-10)/vol_a_e
    d/dt(c_A_e_M1p4) <- (r768-r769-r771)*(avogadro_per_nmol*1e-10)/vol_a_e
    d/dt(c_A_e_M1p5) <- (r808-r809-r811)*(avogadro_per_nmol*1e-10)/vol_a_e
    d/dt(c_A_e_M1p6) <- (r848-r849-r851)*(avogadro_per_nmol*1e-10)/vol_a_e
    d/dt(c_A_e_M1p7) <- (r888-r889-r891)*(avogadro_per_nmol*1e-10)/vol_a_e
    d/dt(c_A_e_M1p8) <- (r928-r929-r931)*(avogadro_per_nmol*1e-10)/vol_a_e
    d/dt(c_A_s_M1) <- (r598+r610+r650+r690+r730+r770+r810+r850+r890+r930)*(avogadro_per_nmol*1e-10)/vol_a_s
    d/dt(c_A_s_M1p0) <- (-r610+r611)*(avogadro_per_nmol*1e-10)/vol_a_s
    d/dt(c_A_s_M1p1) <- (-r650+r651)*(avogadro_per_nmol*1e-10)/vol_a_s
    d/dt(c_A_s_M1p2) <- (-r690+r691)*(avogadro_per_nmol*1e-10)/vol_a_s
    d/dt(c_A_s_M1p3) <- (-r730+r731)*(avogadro_per_nmol*1e-10)/vol_a_s
    d/dt(c_A_s_M1p4) <- (-r770+r771)*(avogadro_per_nmol*1e-10)/vol_a_s
    d/dt(c_A_s_M1p5) <- (-r810+r811)*(avogadro_per_nmol*1e-10)/vol_a_s
    d/dt(c_A_s_M1p6) <- (-r850+r851)*(avogadro_per_nmol*1e-10)/vol_a_s
    d/dt(c_A_s_M1p7) <- (-r890+r891)*(avogadro_per_nmol*1e-10)/vol_a_s
    d/dt(c_A_s_M1p8) <- (-r930+r931)*(avogadro_per_nmol*1e-10)/vol_a_s
    d/dt(c_V_e_Ln1_P0) <- (r615-r616)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_p0) <- (r616-r617-r618+r619)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_P1) <- (r655-r656)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_p1) <- (r656-r657-r658+r659)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_P2) <- (r695-r696)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_p2) <- (r696-r697-r698+r699)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_P3) <- (r735-r736)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_p3) <- (r736-r737-r738+r739)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_P4) <- (r775-r776)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_p4) <- (r776-r777-r778+r779)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_P5) <- (r815-r816)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_p5) <- (r816-r817-r818+r819)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_P6) <- (r855-r856)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_p6) <- (r856-r857-r858+r859)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_P7) <- (r895-r896)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_p7) <- (r896-r897-r898+r899)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_P8) <- (r935-r936)/vol_v_e_ln1
    d/dt(c_V_e_Ln1_p8) <- (r936-r937-r938+r939)/vol_v_e_ln1
    d/dt(c_A_e_Ln1_M1) <- (-r599-r618+r619-r658+r659-r698+r699-r738+r739-r778+r779-r818+r819-r858+r859-r898+r899-r938+r939)*(avogadro_per_nmol*1e-10)/vol_a_e_ln1
    d/dt(c_A_e_Ln1_M1p0) <- (r618-r619-r621)*(avogadro_per_nmol*1e-10)/vol_a_e_ln1
    d/dt(c_A_e_Ln1_M1p1) <- (r658-r659-r661)*(avogadro_per_nmol*1e-10)/vol_a_e_ln1
    d/dt(c_A_e_Ln1_M1p2) <- (r698-r699-r701)*(avogadro_per_nmol*1e-10)/vol_a_e_ln1
    d/dt(c_A_e_Ln1_M1p3) <- (r738-r739-r741)*(avogadro_per_nmol*1e-10)/vol_a_e_ln1
    d/dt(c_A_e_Ln1_M1p4) <- (r778-r779-r781)*(avogadro_per_nmol*1e-10)/vol_a_e_ln1
    d/dt(c_A_e_Ln1_M1p5) <- (r818-r819-r821)*(avogadro_per_nmol*1e-10)/vol_a_e_ln1
    d/dt(c_A_e_Ln1_M1p6) <- (r858-r859-r861)*(avogadro_per_nmol*1e-10)/vol_a_e_ln1
    d/dt(c_A_e_Ln1_M1p7) <- (r898-r899-r901)*(avogadro_per_nmol*1e-10)/vol_a_e_ln1
    d/dt(c_A_e_Ln1_M1p8) <- (r938-r939-r941)*(avogadro_per_nmol*1e-10)/vol_a_e_ln1
    d/dt(c_A_s_Ln1_M1) <- (r599+r620+r660+r700+r740+r780+r820+r860+r900+r940)*(avogadro_per_nmol*1e-10)/vol_a_s_ln1
    d/dt(c_A_s_Ln1_M1p0) <- (-r620+r621)*(avogadro_per_nmol*1e-10)/vol_a_s_ln1
    d/dt(c_A_s_Ln1_M1p1) <- (-r660+r661)*(avogadro_per_nmol*1e-10)/vol_a_s_ln1
    d/dt(c_A_s_Ln1_M1p2) <- (-r700+r701)*(avogadro_per_nmol*1e-10)/vol_a_s_ln1
    d/dt(c_A_s_Ln1_M1p3) <- (-r740+r741)*(avogadro_per_nmol*1e-10)/vol_a_s_ln1
    d/dt(c_A_s_Ln1_M1p4) <- (-r780+r781)*(avogadro_per_nmol*1e-10)/vol_a_s_ln1
    d/dt(c_A_s_Ln1_M1p5) <- (-r820+r821)*(avogadro_per_nmol*1e-10)/vol_a_s_ln1
    d/dt(c_A_s_Ln1_M1p6) <- (-r860+r861)*(avogadro_per_nmol*1e-10)/vol_a_s_ln1
    d/dt(c_A_s_Ln1_M1p7) <- (-r900+r901)*(avogadro_per_nmol*1e-10)/vol_a_s_ln1
    d/dt(c_A_s_Ln1_M1p8) <- (-r940+r941)*(avogadro_per_nmol*1e-10)/vol_a_s_ln1
    d/dt(c_V_e_Ln2_P0) <- (r625-r626)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_p0) <- (r626-r627-r628+r629)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_P1) <- (r665-r666)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_p1) <- (r666-r667-r668+r669)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_P2) <- (r705-r706)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_p2) <- (r706-r707-r708+r709)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_P3) <- (r745-r746)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_p3) <- (r746-r747-r748+r749)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_P4) <- (r785-r786)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_p4) <- (r786-r787-r788+r789)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_P5) <- (r825-r826)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_p5) <- (r826-r827-r828+r829)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_P6) <- (r865-r866)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_p6) <- (r866-r867-r868+r869)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_P7) <- (r905-r906)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_p7) <- (r906-r907-r908+r909)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_P8) <- (r945-r946)/vol_v_e_ln2
    d/dt(c_V_e_Ln2_p8) <- (r946-r947-r948+r949)/vol_v_e_ln2
    d/dt(c_A_e_Ln2_M1) <- (-r600-r628+r629-r668+r669-r708+r709-r748+r749-r788+r789-r828+r829-r868+r869-r908+r909-r948+r949)*(avogadro_per_nmol*1e-10)/vol_a_e_ln2
    d/dt(c_A_e_Ln2_M1p0) <- (r628-r629-r631)*(avogadro_per_nmol*1e-10)/vol_a_e_ln2
    d/dt(c_A_e_Ln2_M1p1) <- (r668-r669-r671)*(avogadro_per_nmol*1e-10)/vol_a_e_ln2
    d/dt(c_A_e_Ln2_M1p2) <- (r708-r709-r711)*(avogadro_per_nmol*1e-10)/vol_a_e_ln2
    d/dt(c_A_e_Ln2_M1p3) <- (r748-r749-r751)*(avogadro_per_nmol*1e-10)/vol_a_e_ln2
    d/dt(c_A_e_Ln2_M1p4) <- (r788-r789-r791)*(avogadro_per_nmol*1e-10)/vol_a_e_ln2
    d/dt(c_A_e_Ln2_M1p5) <- (r828-r829-r831)*(avogadro_per_nmol*1e-10)/vol_a_e_ln2
    d/dt(c_A_e_Ln2_M1p6) <- (r868-r869-r871)*(avogadro_per_nmol*1e-10)/vol_a_e_ln2
    d/dt(c_A_e_Ln2_M1p7) <- (r908-r909-r911)*(avogadro_per_nmol*1e-10)/vol_a_e_ln2
    d/dt(c_A_e_Ln2_M1p8) <- (r948-r949-r951)*(avogadro_per_nmol*1e-10)/vol_a_e_ln2
    d/dt(c_A_s_Ln2_M1) <- (r600+r630+r670+r710+r750+r790+r830+r870+r910+r950)*(avogadro_per_nmol*1e-10)/vol_a_s_ln2
    d/dt(c_A_s_Ln2_M1p0) <- (-r630+r631)*(avogadro_per_nmol*1e-10)/vol_a_s_ln2
    d/dt(c_A_s_Ln2_M1p1) <- (-r670+r671)*(avogadro_per_nmol*1e-10)/vol_a_s_ln2
    d/dt(c_A_s_Ln2_M1p2) <- (-r710+r711)*(avogadro_per_nmol*1e-10)/vol_a_s_ln2
    d/dt(c_A_s_Ln2_M1p3) <- (-r750+r751)*(avogadro_per_nmol*1e-10)/vol_a_s_ln2
    d/dt(c_A_s_Ln2_M1p4) <- (-r790+r791)*(avogadro_per_nmol*1e-10)/vol_a_s_ln2
    d/dt(c_A_s_Ln2_M1p5) <- (-r830+r831)*(avogadro_per_nmol*1e-10)/vol_a_s_ln2
    d/dt(c_A_s_Ln2_M1p6) <- (-r870+r871)*(avogadro_per_nmol*1e-10)/vol_a_s_ln2
    d/dt(c_A_s_Ln2_M1p7) <- (-r910+r911)*(avogadro_per_nmol*1e-10)/vol_a_s_ln2
    d/dt(c_A_s_Ln2_M1p8) <- (-r950+r951)*(avogadro_per_nmol*1e-10)/vol_a_s_ln2
    d/dt(c_V_e_other_P0) <- (r635-r636)/vol_v_e_other
    d/dt(c_V_e_other_p0) <- (r636-r637-r638+r639)/vol_v_e_other
    d/dt(c_V_e_other_P1) <- (r675-r676)/vol_v_e_other
    d/dt(c_V_e_other_p1) <- (r676-r677-r678+r679)/vol_v_e_other
    d/dt(c_V_e_other_P2) <- (r715-r716)/vol_v_e_other
    d/dt(c_V_e_other_p2) <- (r716-r717-r718+r719)/vol_v_e_other
    d/dt(c_V_e_other_P3) <- (r755-r756)/vol_v_e_other
    d/dt(c_V_e_other_p3) <- (r756-r757-r758+r759)/vol_v_e_other
    d/dt(c_V_e_other_P4) <- (r795-r796)/vol_v_e_other
    d/dt(c_V_e_other_p4) <- (r796-r797-r798+r799)/vol_v_e_other
    d/dt(c_V_e_other_P5) <- (r835-r836)/vol_v_e_other
    d/dt(c_V_e_other_p5) <- (r836-r837-r838+r839)/vol_v_e_other
    d/dt(c_V_e_other_P6) <- (r875-r876)/vol_v_e_other
    d/dt(c_V_e_other_p6) <- (r876-r877-r878+r879)/vol_v_e_other
    d/dt(c_V_e_other_P7) <- (r915-r916)/vol_v_e_other
    d/dt(c_V_e_other_p7) <- (r916-r917-r918+r919)/vol_v_e_other
    d/dt(c_V_e_other_P8) <- (r955-r956)/vol_v_e_other
    d/dt(c_V_e_other_p8) <- (r956-r957-r958+r959)/vol_v_e_other
    d/dt(c_A_e_other_M1) <- (-r601-r638+r639-r678+r679-r718+r719-r758+r759-r798+r799-r838+r839-r878+r879-r918+r919-r958+r959)*(avogadro_per_nmol*1e-10)/vol_a_e_other
    d/dt(c_A_e_other_M1p0) <- (r638-r639-r641)*(avogadro_per_nmol*1e-10)/vol_a_e_other
    d/dt(c_A_e_other_M1p1) <- (r678-r679-r681)*(avogadro_per_nmol*1e-10)/vol_a_e_other
    d/dt(c_A_e_other_M1p2) <- (r718-r719-r721)*(avogadro_per_nmol*1e-10)/vol_a_e_other
    d/dt(c_A_e_other_M1p3) <- (r758-r759-r761)*(avogadro_per_nmol*1e-10)/vol_a_e_other
    d/dt(c_A_e_other_M1p4) <- (r798-r799-r801)*(avogadro_per_nmol*1e-10)/vol_a_e_other
    d/dt(c_A_e_other_M1p5) <- (r838-r839-r841)*(avogadro_per_nmol*1e-10)/vol_a_e_other
    d/dt(c_A_e_other_M1p6) <- (r878-r879-r881)*(avogadro_per_nmol*1e-10)/vol_a_e_other
    d/dt(c_A_e_other_M1p7) <- (r918-r919-r921)*(avogadro_per_nmol*1e-10)/vol_a_e_other
    d/dt(c_A_e_other_M1p8) <- (r958-r959-r961)*(avogadro_per_nmol*1e-10)/vol_a_e_other
    d/dt(c_A_s_other_M1) <- (r601+r640+r680+r720+r760+r800+r840+r880+r920+r960)*(avogadro_per_nmol*1e-10)/vol_a_s_other
    d/dt(c_A_s_other_M1p0) <- (-r640+r641)*(avogadro_per_nmol*1e-10)/vol_a_s_other
    d/dt(c_A_s_other_M1p1) <- (-r680+r681)*(avogadro_per_nmol*1e-10)/vol_a_s_other
    d/dt(c_A_s_other_M1p2) <- (-r720+r721)*(avogadro_per_nmol*1e-10)/vol_a_s_other
    d/dt(c_A_s_other_M1p3) <- (-r760+r761)*(avogadro_per_nmol*1e-10)/vol_a_s_other
    d/dt(c_A_s_other_M1p4) <- (-r800+r801)*(avogadro_per_nmol*1e-10)/vol_a_s_other
    d/dt(c_A_s_other_M1p5) <- (-r840+r841)*(avogadro_per_nmol*1e-10)/vol_a_s_other
    d/dt(c_A_s_other_M1p6) <- (-r880+r881)*(avogadro_per_nmol*1e-10)/vol_a_s_other
    d/dt(c_A_s_other_M1p7) <- (-r920+r921)*(avogadro_per_nmol*1e-10)/vol_a_s_other
    d/dt(c_A_s_other_M1p8) <- (-r960+r961)*(avogadro_per_nmol*1e-10)/vol_a_s_other
    d/dt(c_syn_T_C1_PD1_PDL1) <- (r1014)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_PD1_PDL2) <- (r1015)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_PD1) <- (-r1014-r1015-r1016-r1017)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_PDL1) <- (r1010+r1012-r1014-r1018-r1019-r1033)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_PDL2) <- (r1011+r1013-r1015)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_PD1_aPD1) <- (r1016-r1017)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_PD1_aPD1_PD1) <- (r1017)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_PDL1_aPDL1) <- (r1018-r1019)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_PDL1_aPDL1_PDL1) <- (r1019)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_TPDL1) <- (-r1036-r1037)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_TPDL1_aPDL1) <- (r1036-r1037)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_TPDL1_aPDL1_TPDL1) <- (r1037)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CD28_CD80) <- (r1020-r1021)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CD28_CD80_CD28) <- (r1021)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CD28_CD86) <- (r1022)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CD80_CTLA4) <- (r1023-r1024-r1026)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CD80_CTLA4_CD80) <- (r1026-r1027)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CTLA4_CD80_CTLA4) <- (r1024-r1025)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CD80_CTLA4_CD80_CTLA4) <- (r1025+r1027)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CD86_CTLA4) <- (r1028-r1029)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CD86_CTLA4_CD86) <- (r1029)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_PDL1_CD80) <- (r1033-r1034-r1035)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_PDL1_CD80_CD28) <- (r1034)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_PDL1_CD80_CTLA4) <- (r1035)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CD28) <- (-r1020-r1021-r1022-r1034)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CTLA4) <- (-r1023-r1024-r1027-r1028-r1030-r1031-r1035)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CD80) <- (-r1020-r1023-r1025-r1026+r1032)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CD80m) <- (-r1032-r1032-r1033)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CD86) <- (-r1022-r1028-r1029)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CTLA4_aCTLA4) <- (r1030-r1031)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_CTLA4_aCTLA4_CTLA4) <- (r1031)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1
    d/dt(c_syn_T_C1_Ln1_PD1_PDL1) <- (r1042)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_PD1_PDL2) <- (r1043)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_PD1) <- (-r1042-r1043-r1044-r1045)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_PDL1) <- (r1038+r1040-r1042-r1046-r1047-r1061)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_PDL2) <- (r1039+r1041-r1043)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_PD1_aPD1) <- (r1044-r1045)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_PD1_aPD1_PD1) <- (r1045)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_PDL1_aPDL1) <- (r1046-r1047)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_PDL1_aPDL1_PDL1) <- (r1047)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_TPDL1) <- (-r1064-r1065)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_TPDL1_aPDL1) <- (r1064-r1065)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_TPDL1_aPDL1_TPDL1) <- (r1065)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CD28_CD80) <- (r1048-r1049)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CD28_CD80_CD28) <- (r1049)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CD28_CD86) <- (r1050)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CD80_CTLA4) <- (r1051-r1052-r1054)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CD80_CTLA4_CD80) <- (r1054-r1055)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CTLA4_CD80_CTLA4) <- (r1052-r1053)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CD80_CTLA4_CD80_CTLA4) <- (r1053+r1055)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CD86_CTLA4) <- (r1056-r1057)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CD86_CTLA4_CD86) <- (r1057)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_PDL1_CD80) <- (r1061-r1062-r1063)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_PDL1_CD80_CD28) <- (r1062)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_PDL1_CD80_CTLA4) <- (r1063)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CD28) <- (-r1048-r1049-r1050-r1062)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CTLA4) <- (-r1051-r1052-r1055-r1056-r1058-r1059-r1063)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CD80) <- (-r1048-r1051-r1053-r1054+r1060)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CD80m) <- (-r1060-r1060-r1061)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CD86) <- (-r1050-r1056-r1057)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CTLA4_aCTLA4) <- (r1058-r1059)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln1_CTLA4_aCTLA4_CTLA4) <- (r1059)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln1
    d/dt(c_syn_T_C1_Ln2_PD1_PDL1) <- (r1070)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_PD1_PDL2) <- (r1071)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_PD1) <- (-r1070-r1071-r1072-r1073)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_PDL1) <- (r1066+r1068-r1070-r1074-r1075-r1089)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_PDL2) <- (r1067+r1069-r1071)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_PD1_aPD1) <- (r1072-r1073)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_PD1_aPD1_PD1) <- (r1073)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_PDL1_aPDL1) <- (r1074-r1075)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_PDL1_aPDL1_PDL1) <- (r1075)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_TPDL1) <- (-r1092-r1093)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_TPDL1_aPDL1) <- (r1092-r1093)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_TPDL1_aPDL1_TPDL1) <- (r1093)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CD28_CD80) <- (r1076-r1077)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CD28_CD80_CD28) <- (r1077)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CD28_CD86) <- (r1078)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CD80_CTLA4) <- (r1079-r1080-r1082)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CD80_CTLA4_CD80) <- (r1082-r1083)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CTLA4_CD80_CTLA4) <- (r1080-r1081)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CD80_CTLA4_CD80_CTLA4) <- (r1081+r1083)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CD86_CTLA4) <- (r1084-r1085)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CD86_CTLA4_CD86) <- (r1085)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_PDL1_CD80) <- (r1089-r1090-r1091)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_PDL1_CD80_CD28) <- (r1090)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_PDL1_CD80_CTLA4) <- (r1091)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CD28) <- (-r1076-r1077-r1078-r1090)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CTLA4) <- (-r1079-r1080-r1083-r1084-r1086-r1087-r1091)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CD80) <- (-r1076-r1079-r1081-r1082+r1088)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CD80m) <- (-r1088-r1088-r1089)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CD86) <- (-r1078-r1084-r1085)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CTLA4_aCTLA4) <- (r1086-r1087)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_Ln2_CTLA4_aCTLA4_CTLA4) <- (r1087)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_ln2
    d/dt(c_syn_T_C1_other_PD1_PDL1) <- (r1098)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_PD1_PDL2) <- (r1099)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_PD1) <- (-r1098-r1099-r1100-r1101)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_PDL1) <- (r1094+r1096-r1098-r1102-r1103-r1117)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_PDL2) <- (r1095+r1097-r1099)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_PD1_aPD1) <- (r1100-r1101)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_PD1_aPD1_PD1) <- (r1101)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_PDL1_aPDL1) <- (r1102-r1103)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_PDL1_aPDL1_PDL1) <- (r1103)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_TPDL1) <- (-r1120-r1121)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_TPDL1_aPDL1) <- (r1120-r1121)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_TPDL1_aPDL1_TPDL1) <- (r1121)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CD28_CD80) <- (r1104-r1105)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CD28_CD80_CD28) <- (r1105)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CD28_CD86) <- (r1106)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CD80_CTLA4) <- (r1107-r1108-r1110)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CD80_CTLA4_CD80) <- (r1110-r1111)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CTLA4_CD80_CTLA4) <- (r1108-r1109)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CD80_CTLA4_CD80_CTLA4) <- (r1109+r1111)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CD86_CTLA4) <- (r1112-r1113)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CD86_CTLA4_CD86) <- (r1113)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_PDL1_CD80) <- (r1117-r1118-r1119)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_PDL1_CD80_CD28) <- (r1118)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_PDL1_CD80_CTLA4) <- (r1119)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CD28) <- (-r1104-r1105-r1106-r1118)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CTLA4) <- (-r1107-r1108-r1111-r1112-r1114-r1115-r1119)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CD80) <- (-r1104-r1107-r1109-r1110+r1116)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CD80m) <- (-r1116-r1116-r1117)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CD86) <- (-r1106-r1112-r1113)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CTLA4_aCTLA4) <- (r1114-r1115)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_C1_other_CTLA4_aCTLA4_CTLA4) <- (r1115)*(avogadro_per_nmol*1e-10)/vol_syn_t_c1_other
    d/dt(c_syn_T_APC_PD1_PDL1) <- (r1126)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_PD1_PDL2) <- (r1127)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_PD1) <- (-r1126-r1127-r1128-r1129)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_PDL1) <- (r1122+r1124-r1126-r1130-r1131-r1145)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_PDL2) <- (r1123+r1125-r1127)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_PD1_aPD1) <- (r1128-r1129)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_PD1_aPD1_PD1) <- (r1129)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_PDL1_aPDL1) <- (r1130-r1131)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_PDL1_aPDL1_PDL1) <- (r1131)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_TPDL1) <- (-r1148-r1149)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_TPDL1_aPDL1) <- (r1148-r1149)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_TPDL1_aPDL1_TPDL1) <- (r1149)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CD28_CD80) <- (r1132-r1133)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CD28_CD80_CD28) <- (r1133)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CD28_CD86) <- (r1134)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CD80_CTLA4) <- (r1135-r1136-r1138)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CD80_CTLA4_CD80) <- (r1138-r1139)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CTLA4_CD80_CTLA4) <- (r1136-r1137)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CD80_CTLA4_CD80_CTLA4) <- (r1137+r1139)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CD86_CTLA4) <- (r1140-r1141)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CD86_CTLA4_CD86) <- (r1141)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_PDL1_CD80) <- (r1145-r1146-r1147)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_PDL1_CD80_CD28) <- (r1146)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_PDL1_CD80_CTLA4) <- (r1147)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CD28) <- (-r1132-r1133-r1134-r1146)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CTLA4) <- (-r1135-r1136-r1139-r1140-r1142-r1143-r1147)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CD80) <- (-r1132-r1135-r1137-r1138+r1144)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CD80m) <- (-r1144-r1144-r1145)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CD86) <- (-r1134-r1140-r1141)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CTLA4_aCTLA4) <- (r1142-r1143)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_CTLA4_aCTLA4_CTLA4) <- (r1143)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc
    d/dt(c_syn_T_APC_Ln1_PD1_PDL1) <- (r1154)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_PD1_PDL2) <- (r1155)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_PD1) <- (-r1154-r1155-r1156-r1157)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_PDL1) <- (r1150+r1152-r1154-r1158-r1159-r1173)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_PDL2) <- (r1151+r1153-r1155)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_PD1_aPD1) <- (r1156-r1157)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_PD1_aPD1_PD1) <- (r1157)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_PDL1_aPDL1) <- (r1158-r1159)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_PDL1_aPDL1_PDL1) <- (r1159)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_TPDL1) <- (-r1176-r1177)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_TPDL1_aPDL1) <- (r1176-r1177)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_TPDL1_aPDL1_TPDL1) <- (r1177)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CD28_CD80) <- (r1160-r1161)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CD28_CD80_CD28) <- (r1161)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CD28_CD86) <- (r1162)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CD80_CTLA4) <- (r1163-r1164-r1166)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CD80_CTLA4_CD80) <- (r1166-r1167)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CTLA4_CD80_CTLA4) <- (r1164-r1165)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CD80_CTLA4_CD80_CTLA4) <- (r1165+r1167)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CD86_CTLA4) <- (r1168-r1169)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CD86_CTLA4_CD86) <- (r1169)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_PDL1_CD80) <- (r1173-r1174-r1175)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_PDL1_CD80_CD28) <- (r1174)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_PDL1_CD80_CTLA4) <- (r1175)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CD28) <- (-r1160-r1161-r1162-r1174)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CTLA4) <- (-r1163-r1164-r1167-r1168-r1170-r1171-r1175)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CD80) <- (-r1160-r1163-r1165-r1166+r1172)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CD80m) <- (-r1172-r1172-r1173)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CD86) <- (-r1162-r1168-r1169)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CTLA4_aCTLA4) <- (r1170-r1171)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln1_CTLA4_aCTLA4_CTLA4) <- (r1171)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln1
    d/dt(c_syn_T_APC_Ln2_PD1_PDL1) <- (r1182)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_PD1_PDL2) <- (r1183)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_PD1) <- (-r1182-r1183-r1184-r1185)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_PDL1) <- (r1178+r1180-r1182-r1186-r1187-r1201)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_PDL2) <- (r1179+r1181-r1183)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_PD1_aPD1) <- (r1184-r1185)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_PD1_aPD1_PD1) <- (r1185)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_PDL1_aPDL1) <- (r1186-r1187)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_PDL1_aPDL1_PDL1) <- (r1187)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_TPDL1) <- (-r1204-r1205)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_TPDL1_aPDL1) <- (r1204-r1205)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_TPDL1_aPDL1_TPDL1) <- (r1205)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CD28_CD80) <- (r1188-r1189)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CD28_CD80_CD28) <- (r1189)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CD28_CD86) <- (r1190)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CD80_CTLA4) <- (r1191-r1192-r1194)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CD80_CTLA4_CD80) <- (r1194-r1195)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CTLA4_CD80_CTLA4) <- (r1192-r1193)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CD80_CTLA4_CD80_CTLA4) <- (r1193+r1195)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CD86_CTLA4) <- (r1196-r1197)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CD86_CTLA4_CD86) <- (r1197)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_PDL1_CD80) <- (r1201-r1202-r1203)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_PDL1_CD80_CD28) <- (r1202)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_PDL1_CD80_CTLA4) <- (r1203)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CD28) <- (-r1188-r1189-r1190-r1202)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CTLA4) <- (-r1191-r1192-r1195-r1196-r1198-r1199-r1203)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CD80) <- (-r1188-r1191-r1193-r1194+r1200)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CD80m) <- (-r1200-r1200-r1201)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CD86) <- (-r1190-r1196-r1197)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CTLA4_aCTLA4) <- (r1198-r1199)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_T_APC_Ln2_CTLA4_aCTLA4_CTLA4) <- (r1199)*(avogadro_per_nmol*1e-10)/vol_syn_t_apc_ln2
    d/dt(c_syn_M_C_CD47) <- (-r1361)*(avogadro_per_nmol*1e-10)/vol_syn_m_c
    d/dt(c_syn_M_C_SIRPa) <- (-r1361)*(avogadro_per_nmol*1e-10)/vol_syn_m_c
    d/dt(c_syn_M_C_CD47_SIRPa) <- (r1361)*(avogadro_per_nmol*1e-10)/vol_syn_m_c
    d/dt(c_syn_M_C_PD1_PDL1) <- (r1362)*(avogadro_per_nmol*1e-10)/vol_syn_m_c
    d/dt(c_syn_M_C_PD1_PDL2) <- (r1363)*(avogadro_per_nmol*1e-10)/vol_syn_m_c
    d/dt(c_syn_M_C_PD1) <- (-r1362-r1363-r1364-r1365)*(avogadro_per_nmol*1e-10)/vol_syn_m_c
    d/dt(c_syn_M_C_PDL1) <- (r1357+r1359-r1362-r1366-r1367-r1369)*(avogadro_per_nmol*1e-10)/vol_syn_m_c
    d/dt(c_syn_M_C_PDL2) <- (r1358+r1360-r1363)*(avogadro_per_nmol*1e-10)/vol_syn_m_c
    d/dt(c_syn_M_C_PD1_aPD1) <- (r1364-r1365)*(avogadro_per_nmol*1e-10)/vol_syn_m_c
    d/dt(c_syn_M_C_PD1_aPD1_PD1) <- (r1365)*(avogadro_per_nmol*1e-10)/vol_syn_m_c
    d/dt(c_syn_M_C_PDL1_aPDL1) <- (r1366-r1367)*(avogadro_per_nmol*1e-10)/vol_syn_m_c
    d/dt(c_syn_M_C_PDL1_aPDL1_PDL1) <- (r1367)*(avogadro_per_nmol*1e-10)/vol_syn_m_c
    d/dt(c_syn_M_C_PDL1_CD80) <- (r1369)*(avogadro_per_nmol*1e-10)/vol_syn_m_c
    d/dt(c_syn_M_C_CD80) <- (r1368)*(avogadro_per_nmol*1e-10)/vol_syn_m_c
    d/dt(c_syn_M_C_CD80m) <- (-r1368-r1368-r1369)*(avogadro_per_nmol*1e-10)/vol_syn_m_c
    d/dt(c_syn_M_C_Ln1_CD47) <- (-r1374)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln1
    d/dt(c_syn_M_C_Ln1_SIRPa) <- (-r1374)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln1
    d/dt(c_syn_M_C_Ln1_CD47_SIRPa) <- (r1374)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln1
    d/dt(c_syn_M_C_Ln1_PD1_PDL1) <- (r1375)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln1
    d/dt(c_syn_M_C_Ln1_PD1_PDL2) <- (r1376)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln1
    d/dt(c_syn_M_C_Ln1_PD1) <- (-r1375-r1376-r1377-r1378)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln1
    d/dt(c_syn_M_C_Ln1_PDL1) <- (r1370+r1372-r1375-r1379-r1380-r1382)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln1
    d/dt(c_syn_M_C_Ln1_PDL2) <- (r1371+r1373-r1376)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln1
    d/dt(c_syn_M_C_Ln1_PD1_aPD1) <- (r1377-r1378)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln1
    d/dt(c_syn_M_C_Ln1_PD1_aPD1_PD1) <- (r1378)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln1
    d/dt(c_syn_M_C_Ln1_PDL1_aPDL1) <- (r1379-r1380)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln1
    d/dt(c_syn_M_C_Ln1_PDL1_aPDL1_PDL1) <- (r1380)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln1
    d/dt(c_syn_M_C_Ln1_PDL1_CD80) <- (r1382)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln1
    d/dt(c_syn_M_C_Ln1_CD80) <- (r1381)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln1
    d/dt(c_syn_M_C_Ln1_CD80m) <- (-r1381-r1381-r1382)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln1
    d/dt(c_syn_M_C_Ln2_CD47) <- (-r1387)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln2
    d/dt(c_syn_M_C_Ln2_SIRPa) <- (-r1387)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln2
    d/dt(c_syn_M_C_Ln2_CD47_SIRPa) <- (r1387)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln2
    d/dt(c_syn_M_C_Ln2_PD1_PDL1) <- (r1388)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln2
    d/dt(c_syn_M_C_Ln2_PD1_PDL2) <- (r1389)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln2
    d/dt(c_syn_M_C_Ln2_PD1) <- (-r1388-r1389-r1390-r1391)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln2
    d/dt(c_syn_M_C_Ln2_PDL1) <- (r1383+r1385-r1388-r1392-r1393-r1395)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln2
    d/dt(c_syn_M_C_Ln2_PDL2) <- (r1384+r1386-r1389)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln2
    d/dt(c_syn_M_C_Ln2_PD1_aPD1) <- (r1390-r1391)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln2
    d/dt(c_syn_M_C_Ln2_PD1_aPD1_PD1) <- (r1391)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln2
    d/dt(c_syn_M_C_Ln2_PDL1_aPDL1) <- (r1392-r1393)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln2
    d/dt(c_syn_M_C_Ln2_PDL1_aPDL1_PDL1) <- (r1393)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln2
    d/dt(c_syn_M_C_Ln2_PDL1_CD80) <- (r1395)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln2
    d/dt(c_syn_M_C_Ln2_CD80) <- (r1394)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln2
    d/dt(c_syn_M_C_Ln2_CD80m) <- (-r1394-r1394-r1395)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_ln2
    d/dt(c_syn_M_C_other_CD47) <- (-r1400)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_other
    d/dt(c_syn_M_C_other_SIRPa) <- (-r1400)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_other
    d/dt(c_syn_M_C_other_CD47_SIRPa) <- (r1400)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_other
    d/dt(c_syn_M_C_other_PD1_PDL1) <- (r1401)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_other
    d/dt(c_syn_M_C_other_PD1_PDL2) <- (r1402)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_other
    d/dt(c_syn_M_C_other_PD1) <- (-r1401-r1402-r1403-r1404)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_other
    d/dt(c_syn_M_C_other_PDL1) <- (r1396+r1398-r1401-r1405-r1406-r1408)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_other
    d/dt(c_syn_M_C_other_PDL2) <- (r1397+r1399-r1402)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_other
    d/dt(c_syn_M_C_other_PD1_aPD1) <- (r1403-r1404)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_other
    d/dt(c_syn_M_C_other_PD1_aPD1_PD1) <- (r1404)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_other
    d/dt(c_syn_M_C_other_PDL1_aPDL1) <- (r1405-r1406)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_other
    d/dt(c_syn_M_C_other_PDL1_aPDL1_PDL1) <- (r1406)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_other
    d/dt(c_syn_M_C_other_PDL1_CD80) <- (r1408)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_other
    d/dt(c_syn_M_C_other_CD80) <- (r1407)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_other
    d/dt(c_syn_M_C_other_CD80m) <- (-r1407-r1407-r1408)*(avogadro_per_nmol*1e-10)/vol_syn_m_c_other

    # ---------- metastasis seeding (Data S1 Events 1-18) ----------
    # start_<met> is the authors' switch that turns on cancer-cell growth once the
    # metastasis is seeded. It is a latched state: a unit dose at time 0, lagged to
    # delay_<met> and scaled by seeding, sets it to 1, and the same lagged dose
    # into each clone adds ncells_<clone>_<met> cells.
    d/dt(start_Ln1) <- 0
    d/dt(start_Ln2) <- 0
    d/dt(start_other) <- 0
    f(start_Ln1) <- seeding
    alag(start_Ln1) <- delay_ln1
    f(q_V_T_Ln1_C1) <- seeding*ncells_c1_ln1
    alag(q_V_T_Ln1_C1) <- delay_ln1
    f(q_V_T_Ln1_C2) <- seeding*ncells_c2_ln1
    alag(q_V_T_Ln1_C2) <- delay_ln1
    f(q_V_T_Ln1_C3) <- seeding*ncells_c3_ln1
    alag(q_V_T_Ln1_C3) <- delay_ln1
    f(q_V_T_Ln1_C4) <- seeding*ncells_c4_ln1
    alag(q_V_T_Ln1_C4) <- delay_ln1
    f(q_V_T_Ln1_C5) <- seeding*ncells_c5_ln1
    alag(q_V_T_Ln1_C5) <- delay_ln1
    f(start_Ln2) <- seeding
    alag(start_Ln2) <- delay_ln2
    f(q_V_T_Ln2_C1) <- seeding*ncells_c1_ln2
    alag(q_V_T_Ln2_C1) <- delay_ln2
    f(q_V_T_Ln2_C2) <- seeding*ncells_c2_ln2
    alag(q_V_T_Ln2_C2) <- delay_ln2
    f(q_V_T_Ln2_C3) <- seeding*ncells_c3_ln2
    alag(q_V_T_Ln2_C3) <- delay_ln2
    f(q_V_T_Ln2_C4) <- seeding*ncells_c4_ln2
    alag(q_V_T_Ln2_C4) <- delay_ln2
    f(q_V_T_Ln2_C5) <- seeding*ncells_c5_ln2
    alag(q_V_T_Ln2_C5) <- delay_ln2
    f(start_other) <- seeding
    alag(start_other) <- delay_other
    f(q_V_T_other_C1) <- seeding*ncells_c1_other
    alag(q_V_T_other_C1) <- delay_other
    f(q_V_T_other_C2) <- seeding*ncells_c2_other
    alag(q_V_T_other_C2) <- delay_other
    f(q_V_T_other_C3) <- seeding*ncells_c3_other
    alag(q_V_T_other_C3) <- delay_other
    f(q_V_T_other_C4) <- seeding*ncells_c4_other
    alag(q_V_T_other_C4) <- delay_other
    f(q_V_T_other_C5) <- seeding*ncells_c5_other
    alag(q_V_T_other_C5) <- delay_other

    # ---------- outputs ----------
    # Tumour volumes (mL) and diameters (cm) of the spherical-tumour assumption
    # used for RECIST in responseStatus_mets.m.
    tumour_volume_primary_mL <- vol_V_T*1000
    tumour_diameter_primary_cm <- 2*(3*tumour_volume_primary_mL/(4*pi))^(1/3)
    tumour_volume_Ln1_mL <- vol_V_T_Ln1*1000
    tumour_diameter_Ln1_cm <- 2*(3*tumour_volume_Ln1_mL/(4*pi))^(1/3)
    tumour_volume_Ln2_mL <- vol_V_T_Ln2*1000
    tumour_diameter_Ln2_cm <- 2*(3*tumour_volume_Ln2_mL/(4*pi))^(1/3)
    tumour_volume_other_mL <- vol_V_T_other*1000
    tumour_diameter_other_cm <- 2*(3*tumour_volume_other_mL/(4*pi))^(1/3)
    # initial_met_diameter is held in dm like every other length; x10 gives cm
    met_target_reached <- (tumour_diameter_Ln1_cm >= 10*initial_met_diameter) + (tumour_diameter_Ln2_cm >= 10*initial_met_diameter) + (tumour_diameter_other_cm >= 10*initial_met_diameter) > 0
    # Pembrolizumab in the central compartment (nmol/L) and in plasma (Cc/gamma_C)
    Cc_pembro <- x_V_C_aPD1
    Cp_pembro <- x_V_C_aPD1/f_volume_available_c_apd1
    CD8_density_primary <- Tcyt_total/tumour_volume_primary_mL   # cell/mL
    CD8_density_Ln1 <- Tcyt_Ln1_total/tumour_volume_Ln1_mL   # cell/mL
    CD8_density_Ln2 <- Tcyt_Ln2_total/tumour_volume_Ln2_mL   # cell/mL
    CD8_density_other <- Tcyt_other_total/tumour_volume_other_mL   # cell/mL
  })
}
