Le_2021_methotrexate_doxorubicin_cisplatin_cluster2_qsp <- function() {
  description <- paste(
    "QSP. Quantitative systems pharmacology model of the osteosarcoma tumor",
    "microenvironment under chemotherapy with high-dose methotrexate (MTX),",
    "doxorubicin (DOX), and cisplatin (CDDP) for immune Cluster 2 (n = 56 TARGET tumors; largest cluster, lowest cytotoxic T-cell infiltration and highest steady-state cancer cell burden).",
    "Seventeen ODE states track 14 non-dimensionalized tumor-microenvironment",
    "species (naive and mature macrophages, naive/helper/regulatory/cytotoxic",
    "T cells, naive and activated dendritic cells, cancer cells, necrotic cells,",
    "IFN-gamma, cytokine groups mu1 [TGF-beta/IL-4/IL-10/IL-13] and mu2",
    "[IL-6/IL-17], and HMGB1) coupled to one-compartment first-order drug",
    "disposition states for MTX, DOX, and CDDP (dosed in mg into a 59.7 L",
    "reference adult body volume; BSA 1.9 m^2 converts mg/m^2 doses to mg).",
    "Supports the MAP (MTX+DOX+CDDP), AP (DOX+CDDP), and single-agent MTX",
    "regimens as well as DOX- and CDDP-resistant tumors (by overriding",
    "beta_dox_c and beta_cddp_c). Deterministic mechanism model: no",
    "inter-individual variability and no residual error. Companion cluster",
    "parameterizations are Le_2021_methotrexate_doxorubicin_cisplatin_cluster1_qsp and Le_2021_methotrexate_doxorubicin_cisplatin_cluster3_qsp.",
    sep = " "
  )
  reference <- paste(
    "Le T, Su S, Shahriyari L. Investigating Optimal Chemotherapy Options for",
    "Osteosarcoma Patients through a Mathematical Model. Cells.",
    "2021;10(8):2009. doi:10.3390/cells10082009. PMID: 34440778.",
    "PMCID: PMC8394778. Equations from Sections 2.1-2.4 (Eqs. 1-36) and",
    "Appendix A (Eqs. A1-A30); chemotherapy parameters from Table 2;",
    "cluster-specific immune-microenvironment parameters derived from the",
    "authors' published Python implementation and TARGET cluster inputs at",
    "https://github.com/ShahriyariLab/Investigating-optimal-chemotherapy-options-for-osteosarcoma-patients-through-a-data-driven-mathemati",
    "(qspmodel.py, chemo_qspmodel.py, input/TARGET_steady_states.csv,",
    "input/TARGET_avg_by_cluster.csv), extending Le T, Su S, Kirshtein A,",
    "Shahriyari L, Cancers 2021;13(10):2367 (doi:10.3390/cancers13102367).",
    sep = " "
  )
  vignette <- "Le_2021_methotrexate_doxorubicin_cisplatin_osteosarcoma"
  dosing <- c("mtx", "dox", "cddp")
  paper_specific_compartments <- c(
    "mn_bar",
    "m_bar",
    "tn_bar",
    "th_bar",
    "tr_bar",
    "tc_bar",
    "dn_bar",
    "d_bar",
    "cancer_bar",
    "necrotic_bar",
    "ifng_bar",
    "mu1_bar",
    "mu2_bar",
    "hmgb1_bar",
    "mtx",
    "dox",
    "cddp"
  )
  paper_specific_parameters <- c(
    "ksec_ifng_tcell_helper",
    "ksec_ifng_tcell_cytotoxic",
    "ksec_cytokine_suppressive_tcell_helper",
    "ksec_cytokine_suppressive_macrophage",
    "ksec_cytokine_suppressive_cancer",
    "ksec_cytokine_il6_il17_tcell_helper",
    "ksec_cytokine_il6_il17_macrophage",
    "ksec_cytokine_il6_il17_cancer",
    "ksec_hmgb1_macrophage",
    "ksec_hmgb1_dendritic",
    "ksec_hmgb1_necrotic",
    "ratio_m_mn",
    "ratio_th_tn",
    "ratio_tr_tn",
    "ratio_tc_tn",
    "ratio_d_dn",
    "sf_necrotic_natural_bar",
    "f_vuln",
    "cell_cycle_h",
    "k_cancer",
    "k_immune",
    "f_necrotic_chemo",
    "mn_ss",
    "ss_macrophage_mature",
    "tn_ss",
    "th_ss",
    "tr_ss",
    "tc_ss",
    "dn_ss",
    "ss_dendritic_activated",
    "cancer_ss",
    "necrotic_ss",
    "ifng_ss",
    "ss_cytokine_suppressive",
    "ss_cytokine_il6_il17",
    "hmgb1_ss"
  )

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "mg/L for tumor-site drug concentrations (Cc_mtx, Cc_dox, Cc_cddp); cells for dimensional cell observables (cancer_cells, necrotic_cells, etc.); unitless for non-dimensional ODE states"
  )
  covariateData <- list()
  compartmentData <- list(
    mn_bar = list(
      analyte = "naive macrophages and monocytes (M_N / M_N_inf)",
      units = "unitless",
      specimen = "tumor",
      verified = TRUE
    ),
    m_bar = list(
      analyte = "mature macrophages, M1 plus M2 (M / M_inf)",
      units = "unitless",
      specimen = "tumor",
      verified = TRUE
    ),
    tn_bar = list(analyte = "naive T cells (T_N / T_N_inf)", units = "unitless", specimen = "tumor", verified = TRUE),
    th_bar = list(analyte = "helper T cells (T_h / T_h_inf)", units = "unitless", specimen = "tumor", verified = TRUE),
    tr_bar = list(
      analyte = "regulatory T cells (T_r / T_r_inf)",
      units = "unitless",
      specimen = "tumor",
      verified = TRUE
    ),
    tc_bar = list(
      analyte = "cytotoxic cells, CD8+ T cells and NK cells (T_c / T_c_inf)",
      units = "unitless",
      specimen = "tumor",
      verified = TRUE
    ),
    dn_bar = list(
      analyte = "naive dendritic cells (D_N / D_N_inf)",
      units = "unitless",
      specimen = "tumor",
      verified = TRUE
    ),
    d_bar = list(
      analyte = "activated dendritic cells (D / D_inf)",
      units = "unitless",
      specimen = "tumor",
      verified = TRUE
    ),
    cancer_bar = list(
      analyte = "osteosarcoma cancer cells (C / C_inf)",
      units = "unitless",
      specimen = "tumor",
      verified = TRUE
    ),
    necrotic_bar = list(
      analyte = "necrotic tumor cells (N / N_inf)",
      units = "unitless",
      specimen = "tumor",
      verified = TRUE
    ),
    ifng_bar = list(
      analyte = "interferon-gamma (I_gamma / I_gamma_inf)",
      units = "unitless",
      specimen = "tumor",
      verified = TRUE
    ),
    mu1_bar = list(
      analyte = "cytokine group mu1: TGF-beta, IL-4, IL-10, IL-13 (mu1 / mu1_inf)",
      units = "unitless",
      specimen = "tumor",
      verified = TRUE
    ),
    mu2_bar = list(
      analyte = "cytokine group mu2: IL-6 and IL-17 (mu2 / mu2_inf)",
      units = "unitless",
      specimen = "tumor",
      verified = TRUE
    ),
    hmgb1_bar = list(
      analyte = "high mobility group box 1, HMGB1 (H / H_inf)",
      units = "unitless",
      specimen = "tumor",
      verified = TRUE
    ),
    mtx = list(
      analyte = "methotrexate amount in reference body volume",
      units = "mg",
      specimen = "tumor",
      verified = TRUE
    ),
    dox = list(
      analyte = "doxorubicin amount in reference body volume",
      units = "mg",
      specimen = "tumor",
      verified = TRUE
    ),
    cddp = list(
      analyte = "cisplatin amount in reference body volume",
      units = "mg",
      specimen = "tumor",
      verified = TRUE
    )
  )
  population <- list(
    species = "human",
    n_subjects = 56L,
    n_studies = 1L,
    age_range = "3.6-32.9 years",
    age_median = "14.8 years",
    sex_female_pct = 39.3,
    disease_state = "osteosarcoma (TARGET cohort, k-means immune clusters)",
    dose_range = "MAP: DOX 37.5 mg/m^2 + CDDP 60 mg/m^2 IV days 1-2 and MTX 12,000 mg/m^2 IV days 22 & 29 per 35-day cycle (2 neoadjuvant cycles); AP: DOX 25 mg/m^2 days 1-3 + CDDP 100 mg/m^2 day 1 per 21-day cycle (3 cycles); MTX alone: 10,000 mg/m^2 weekly (4 cycles); converted via BSA 1.9 m^2 and body volume 59.7 L",
    notes = "TARGET osteosarcoma dataset (88 total tumors deconvolved with CIBERSORTx B-mode into 3 immune clusters: Cluster 1 n=8, Cluster 2 n=56, Cluster 3 n=24). This file encodes Cluster 2 (n = 56 TARGET tumors; largest cluster, lowest cytotoxic T-cell infiltration and highest steady-state cancer cell burden). Demographics summarized from TARGET_clinical_data.csv and TARGET_all_patients_data.csv in the authors' GitHub repository."
  )
  ini({
    # ==========================================================================
    # Non-dimensional immune-tumor microenvironment parameters (Cluster 2)
    # Derived from steady-state system in qspmodel.py::OS_QSP_Functions.SS_system
    # using input/TARGET_steady_states.csv and input/TARGET_avg_by_cluster.csv.
    # ==========================================================================
    kact_macrophage_ifng <- fixed(0.0008423365626); label("Non-dimensional macrophage activation rate by IFN-gamma, lam_bar_MIg (1/day)") # qspmodel.py par[0], Cluster 2
    kact_macrophage_cytokine_suppressive <- fixed(0.01415766344); label("Non-dimensional macrophage activation rate by mu1, lam_bar_Mmu1 (1/day)") # qspmodel.py par[1], Cluster 2
    kact_tcell_helper_macrophage <- fixed(0.01926978325); label("Non-dimensional Th activation rate by macrophages, lam_bar_ThM (1/day)") # qspmodel.py par[2], Cluster 2
    kact_tcell_helper_dendritic <- fixed(7.377818189); label("Non-dimensional Th activation rate by dendritic cells, lam_bar_ThD (1/day)") # qspmodel.py par[3], Cluster 2
    kact_treg_cytokine_suppressive <- fixed(      0.063); label("Non-dimensional Treg activation rate by mu1, lam_bar_Trmu1 (1/day)") # qspmodel.py par[4], Cluster 2
    kact_tcell_cytotoxic_tcell_helper <- fixed(2.384643267); label("Non-dimensional Tc activation rate by Th, lam_bar_TcTh (1/day)") # qspmodel.py par[5], Cluster 2
    kact_tcell_cytotoxic_macrophage <- fixed(1.226269315); label("Non-dimensional Tc activation rate by macrophages, lam_bar_TcM (1/day)") # qspmodel.py par[6], Cluster 2
    kact_tcell_cytotoxic_dendritic <- fixed(9.390029916); label("Non-dimensional Tc activation rate by dendritic cells, lam_bar_TcD (1/day)") # qspmodel.py par[7], Cluster 2
    kact_dendritic_cancer <- fixed(0.4894207671); label("Non-dimensional dendritic cell activation rate by cancer cells, lam_bar_DC (1/day)") # qspmodel.py par[8], Cluster 2
    kact_dendritic_hmgb1 <- fixed(0.4262143511); label("Non-dimensional dendritic cell activation rate by HMGB1, lam_bar_DH (1/day)") # qspmodel.py par[9], Cluster 2
    kgrow_cancer_half <- fixed(    0.01662); label("Half of intrinsic cancer cell proliferation rate, par[10] (1/day)") # qspmodel.py par[10] = 0.01662 (multiplied by 2 in ODE)
    kgrow_cancer_cytokine_suppressive <- fixed(0.0003591034582); label("Non-dimensional cancer proliferation promotion by mu1, lam_bar_Cmu1 (1/day)") # qspmodel.py par[11], Cluster 2
    kgrow_cancer_cytokine_il6_il17 <- fixed(0.0006320730262); label("Non-dimensional cancer proliferation promotion by mu2, lam_bar_Cmu2 (1/day)") # qspmodel.py par[12], Cluster 2
    ksec_ifng_tcell_helper <- fixed(11.94556662); label("Non-dimensional IFN-gamma secretion rate by Th, lam_bar_IgTh (1/day)") # qspmodel.py par[13], Cluster 2
    ksec_ifng_tcell_cytotoxic <- fixed(21.32443338); label("Non-dimensional IFN-gamma secretion rate by Tc, lam_bar_IgTc (1/day)") # qspmodel.py par[14], Cluster 2
    ksec_cytokine_suppressive_tcell_helper <- fixed(114.9058301); label("Non-dimensional mu1 secretion rate by Th, lam_bar_mu1Th (1/day)") # qspmodel.py par[15], Cluster 2
    ksec_cytokine_suppressive_macrophage <- fixed(118.1774193); label("Non-dimensional mu1 secretion rate by macrophages, lam_bar_mu1M (1/day)") # qspmodel.py par[16], Cluster 2
    ksec_cytokine_suppressive_cancer <- fixed(254.3967505); label("Non-dimensional mu1 secretion rate by cancer cells, lam_bar_mu1C (1/day)") # qspmodel.py par[17], Cluster 2
    ksec_cytokine_il6_il17_tcell_helper <- fixed(0.6880555272); label("Non-dimensional mu2 secretion rate by Th, lam_bar_mu2Th (1/day)") # qspmodel.py par[18], Cluster 2
    ksec_cytokine_il6_il17_macrophage <- fixed(1.415291573); label("Non-dimensional mu2 secretion rate by macrophages, lam_bar_mu2M (1/day)") # qspmodel.py par[19], Cluster 2
    ksec_cytokine_il6_il17_cancer <- fixed(  3.0466529); label("Non-dimensional mu2 secretion rate by cancer cells, lam_bar_mu2C (1/day)") # qspmodel.py par[20], Cluster 2
    ksec_hmgb1_macrophage <- fixed(5.835506477); label("Non-dimensional HMGB1 secretion rate by macrophages, lam_bar_HM (1/day)") # qspmodel.py par[21], Cluster 2
    ksec_hmgb1_dendritic <- fixed(5.585598094); label("Non-dimensional HMGB1 secretion rate by dendritic cells, lam_bar_HD (1/day)") # qspmodel.py par[22], Cluster 2
    ksec_hmgb1_necrotic <- fixed(47.27889543); label("Non-dimensional HMGB1 release rate by necrotic cells, lam_bar_HN (1/day)") # qspmodel.py par[23], Cluster 2

    # Literature death/decay rates and non-dimensional inhibition rates
    kdeath_macrophage_naive <- fixed(      0.693); label("Natural death rate of naive macrophages, delta_MN (1/day)") # qspmodel.py globvals[0] = 0.693
    kdeath_macrophage <- fixed(      0.015); label("Natural death rate of mature macrophages, delta_M (1/day)") # qspmodel.py globvals[1] = 0.015
    kdeath_tcell_naive <- fixed(    0.00042); label("Natural death rate of naive T cells, delta_TN (1/day)") # qspmodel.py globvals[2] = 0.00042
    kdeath_tcell_helper_treg <- fixed(3.173168654); label("Non-dimensional Th inhibition rate by Treg, delta_bar_ThTr (1/day)") # qspmodel.py par[27], Cluster 2
    kdeath_tcell_helper_cytokine_suppressive <- fixed(3.992919318); label("Non-dimensional Th inhibition rate by mu1, delta_bar_Thmu1 (1/day)") # qspmodel.py par[28], Cluster 2
    kdeath_tcell_helper <- fixed(      0.231); label("Natural death rate of helper T cells, delta_Th (1/day)") # qspmodel.py globvals[3] = 0.231
    kdeath_treg <- fixed(      0.063); label("Natural death rate of regulatory T cells, delta_Tr (1/day)") # qspmodel.py globvals[4] = 0.063
    kdeath_tcell_cytotoxic_treg <- fixed(5.577084302); label("Non-dimensional Tc inhibition rate by Treg, delta_bar_TcTr (1/day)") # qspmodel.py par[31], Cluster 2
    kdeath_tcell_cytotoxic_cytokine_suppressive <- fixed(7.017858196); label("Non-dimensional Tc inhibition rate by mu1, delta_bar_Tcmu1 (1/day)") # qspmodel.py par[32], Cluster 2
    kdeath_tcell_cytotoxic <- fixed(      0.406); label("Natural death rate of cytotoxic cells, delta_Tc (1/day)") # qspmodel.py globvals[5] = 0.406
    kdeath_dendritic_naive <- fixed(      1.664); label("Natural death rate of naive dendritic cells, delta_DN (1/day)") # qspmodel.py globvals[6] = 1.664
    kdeath_dendritic_cancer <- fixed(0.6386351182); label("Non-dimensional dendritic cell death rate induced by cancer cells, delta_bar_DC (1/day)") # qspmodel.py par[35], Cluster 2
    kdeath_dendritic <- fixed(      0.277); label("Natural death rate of activated dendritic cells, delta_D (1/day)") # qspmodel.py globvals[7] = 0.277
    kkill_cancer_tcell_cytotoxic <- fixed(0.009657389749); label("Non-dimensional cancer killing rate by cytotoxic cells, delta_bar_CTc (1/day)") # qspmodel.py par[37], Cluster 2
    kkill_cancer_ifng <- fixed(0.006419198663); label("Non-dimensional cancer killing rate by IFN-gamma, delta_bar_CIg (1/day)") # qspmodel.py par[38], Cluster 2
    kdeath_cancer <- fixed(0.00103899983); label("Natural death rate of cancer cells, delta_C (1/day)") # qspmodel.py par[39], Cluster 2
    kdeg_necrotic <- fixed(0.4835960906); label("Clearance rate of necrotic cells, delta_N (1/day)") # qspmodel.py par[40], Cluster 2
    kdeg_ifng <- fixed(      33.27); label("Decay rate of IFN-gamma, delta_Ig (1/day)") # qspmodel.py globvals[8] = 33.27
    kdeg_cytokine_suppressive <- fixed(     487.48); label("Decay rate of cytokine group mu1, delta_mu1 (1/day)") # qspmodel.py globvals[9] = 487.48
    kdeg_cytokine_il6_il17 <- fixed(       5.15); label("Decay rate of cytokine group mu2, delta_mu2 (1/day)") # qspmodel.py globvals[10] = 5.15
    kdeg_hmgb1 <- fixed(       58.7); label("Decay rate of HMGB1, delta_H (1/day)") # qspmodel.py globvals[11] = 58.7

    # Naive-cell influx, carrying capacity, and steady-state stoichiometric ratios
    kprod_macrophage_naive <- fixed(0.7015081747); label("Non-dimensional influx rate of naive macrophages, A_bar_MN (1/day)") # qspmodel.py par[45], Cluster 2
    kprod_tcell_naive <- fixed(1.791749493); label("Non-dimensional influx rate of naive T cells, A_bar_TN (1/day)") # qspmodel.py par[46], Cluster 2
    kprod_dendritic_naive <- fixed(2.395794055); label("Non-dimensional influx rate of naive dendritic cells, A_bar_DN (1/day)") # qspmodel.py par[47], Cluster 2
    c0_bar <- fixed(          2); label("Non-dimensional cancer carrying capacity, C0 / C_inf (unitless)") # qspmodel.py par[48] = 2
    ratio_m_mn <- fixed(0.5672116437); label("Steady-state ratio M_inf / M_N_inf (unitless)") # qspmodel.py par[49], Cluster 2
    ratio_th_tn <- fixed(0.1884803066); label("Steady-state ratio T_h_inf / T_N_inf (unitless)") # qspmodel.py par[50], Cluster 2
    ratio_tr_tn <- fixed(0.08286428245); label("Steady-state ratio T_r_inf / T_N_inf (unitless)") # qspmodel.py par[51], Cluster 2
    ratio_tc_tn <- fixed(0.03014424792); label("Steady-state ratio T_c_inf / T_N_inf (unitless)") # qspmodel.py par[52], Cluster 2
    ratio_d_dn <- fixed(0.7992201702); label("Steady-state ratio D_inf / D_N_inf (unitless)") # qspmodel.py par[53], Cluster 2
    sf_necrotic_natural_bar <- fixed(28.25471633); label("Non-dimensional necrotic conversion ratio for drug-free death, 0.75 * C_inf / N_inf (unitless)") # qspmodel.py par[54], Cluster 2

    # ==========================================================================
    # Chemotherapy parameters (Table 2; Section 2.2.2; Section 2.3; chemo_qspmodel.py)
    # ==========================================================================
    v_body <- fixed(59.7); label("Reference adult male body volume for mg-to-mg/L conversion (L)") # Section 2.2.2, Eq. (30)
    f_vuln <- fixed(0.5); label("Initial fraction of cells in MTX-vulnerable cell-cycle phase, f (fraction)") # Table 2: f = 0.5
    cell_cycle_h <- fixed(16); label("Cell cycle duration used in published MTX phase factor, a (h)") # chemo_qspmodel.py / notebooks: a = 16 (Table 2 prints 0.6667 day)
    slope_effect_mtx_immune <- fixed(2.4780); label("Methotrexate efficacy coefficient on immune cells, beta_1 (L/mg)") # Table 2 & Eq. (31): beta_1 = 2.4780 L/mg
    slope_effect_dox_immune <- fixed(1.8328); label("Doxorubicin efficacy coefficient on immune cells, beta_2 (L/mg)") # Table 2 & Eq. (32): beta_2 = 1.8328 L/mg
    slope_effect_cddp_immune <- fixed(0.1467); label("Cisplatin efficacy coefficient on immune cells, beta_3 (L/mg)") # Table 2 & Eq. (33): beta_3 = 0.1467 L/mg
    slope_effect_mtx_cancer <- fixed(2.4780); label("Methotrexate efficacy coefficient on cancer cells, beta_1C (L/mg)") # Table 2 & chemo_resistant_dynamics.ipynb: 2.4780 L/mg
    slope_effect_dox_cancer <- fixed(1.8328); label("Doxorubicin efficacy coefficient on cancer cells, beta_2C; 0.2845 if DOX-resistant (L/mg)") # Table 2 (sensitive 1.8328); chemo_resistant_dynamics.ipynb (DOX-R 0.2845)
    slope_effect_cddp_cancer <- fixed(0.1467); label("Cisplatin efficacy coefficient on cancer cells, beta_3C; 0.0133 if CDDP-resistant (L/mg)") # Table 2 (sensitive 0.1467); chemo_resistant_dynamics.ipynb (CDDP-R 0.0133)
    k_cancer <- fixed(0.9); label("Chemotherapy-induced cancer cell death rate, K_C (1/day)") # Table 2: K_C = 0.9 /day
    k_immune <- fixed(0.6); label("Chemotherapy-induced immune cell death rate, K_MN..K_D (1/day)") # Table 2: K_MN..K_D = 0.6 /day
    emax_cddp_kkill_cancer <- fixed(1); label("Cisplatin enhancement factor for cytotoxic cancer killing, delta_CTcA3; assumed (unitless)") # Table 2 & Section 2.3: delta_CTcA3 = 1 (assumed)
    f_necrotic_chemo <- fixed(0.8); label("Fraction of chemo-killed cancer cells becoming necrotic, alpha_NCA; assumed (fraction)") # Table 2 & Section 2.3: alpha_NCA = 0.8 (assumed)
    kel_mtx <- fixed(1.4466); label("Methotrexate elimination rate constant, delta_A1 (1/day)") # Table 2 & Eq. (34): half-life 11.5 h -> 1.4466 /day
    kel_dox <- fixed(8.3178); label("Doxorubicin elimination rate constant, delta_A2 (1/day)") # Table 2 & Eq. (34): half-life 2 h -> 8.3178 /day
    kel_cddp <- fixed(39.9253); label("Cisplatin elimination rate constant, delta_A3 (1/day)") # Table 2 & Eq. (34): half-life 25 min -> 39.9253 /day

    # ==========================================================================
    # Dimensional steady-state scaling constants X_inf (Cluster 2)
    # From input/TARGET_steady_states.csv in the authors' GitHub repository.
    # ==========================================================================
    mn_ss <- fixed(32482621.21); label("Steady-state naive macrophage count, M_N_inf (cells)") # TARGET_steady_states.csv, Cluster 2
    ss_macrophage_mature <- fixed(18424520.97); label("Steady-state mature macrophage count, M_inf (cells)") # TARGET_steady_states.csv, Cluster 2
    tn_ss <- fixed(10466883.06); label("Steady-state naive T-cell count, T_N_inf (cells)") # TARGET_steady_states.csv, Cluster 2
    th_ss <- fixed(1972801.328); label("Steady-state helper T-cell count, T_h_inf (cells)") # TARGET_steady_states.csv, Cluster 2
    tr_ss <- fixed(867330.7539); label("Steady-state regulatory T-cell count, T_r_inf (cells)") # TARGET_steady_states.csv, Cluster 2
    tc_ss <- fixed(315516.3178); label("Steady-state cytotoxic cell count, T_c_inf (cells)") # TARGET_steady_states.csv, Cluster 2
    dn_ss <- fixed(892741.1336); label("Steady-state naive dendritic cell count, D_N_inf (cells)") # TARGET_steady_states.csv, Cluster 2
    ss_dendritic_activated <- fixed(713496.7208); label("Steady-state activated dendritic cell count, D_inf (cells)") # TARGET_steady_states.csv, Cluster 2
    cancer_ss <- fixed(1.603843356e+10); label("Steady-state cancer cell count, C_inf (cells)") # TARGET_steady_states.csv, Cluster 2
    necrotic_ss <- fixed(425728045.9); label("Steady-state necrotic cell count, N_inf (cells)") # TARGET_steady_states.csv, Cluster 2
    ifng_ss <- fixed(0.04851891117); label("Steady-state IFN-gamma level, I_gamma_inf (unitless)") # TARGET_steady_states.csv, Cluster 2
    ss_cytokine_suppressive <- fixed( 20.7135306); label("Steady-state cytokine group mu1 level, mu1_inf (unitless)") # TARGET_steady_states.csv, Cluster 2
    ss_cytokine_il6_il17 <- fixed(1.610956158); label("Steady-state cytokine group mu2 level, mu2_inf (unitless)") # TARGET_steady_states.csv, Cluster 2
    hmgb1_ss <- fixed(4.948465303); label("Steady-state HMGB1 level, H_inf (unitless)") # TARGET_steady_states.csv, Cluster 2
  })
  model({
    # Tumor-site drug concentrations (mg/L); Eqs. (25)-(27), (30)
    Cc_mtx <- mtx / v_body
    Cc_dox <- dox / v_body
    Cc_cddp <- cddp / v_body

    # Non-dimensional chemo-induced necrotic conversion ratio (Appendix A)
    alpha_nca_bar <- f_necrotic_chemo * cancer_ss / necrotic_ss

    # Methotrexate cell-cycle phase factor following authors' chemo_qspmodel.py:
    # tau = min(t, f * a), mtx_phase = f + 1/a - tau/a with a = 16 (see vignette Errata)
    tau_mtx <- min(t, f_vuln * cell_cycle_h)
    mtx_phase <- f_vuln + 1 / cell_cycle_h - tau_mtx / cell_cycle_h

    # Exponential saturation drug effects on immune cells and cancer cells
    eff_mtx_i <- (1 - exp(-slope_effect_mtx_immune * Cc_mtx)) * mtx_phase
    eff_dox_i <- 1 - exp(-slope_effect_dox_immune * Cc_dox)
    eff_cddp_i <- 1 - exp(-slope_effect_cddp_immune * Cc_cddp)
    eff_mtx_c <- (1 - exp(-slope_effect_mtx_cancer * Cc_mtx)) * mtx_phase
    eff_dox_c <- 1 - exp(-slope_effect_dox_cancer * Cc_dox)
    eff_cddp_c <- 1 - exp(-slope_effect_cddp_cancer * Cc_cddp)

    kill_immune <- k_immune * (eff_mtx_i + eff_dox_i + eff_cddp_i)
    kill_cancer <- k_cancer * (eff_mtx_c + eff_dox_c + eff_cddp_c)

    # Drug-free plus cisplatin-enhanced cytotoxic cancer-cell killing (Eqs. A26-A27)
    nat_cancer_kill <- kdeath_cancer + kkill_cancer_tcell_cytotoxic * (1 + emax_cddp_kkill_cancer * eff_cddp_c) * tc_bar + kkill_cancer_ifng * ifng_bar

    # Non-dimensional ODEs for immune cells, cancer cells, necrotic cells, cytokines
    # (Appendix A Eqs. A18-A27 and chemo_qspmodel.py)
    d/dt(mn_bar) <- kprod_macrophage_naive - kdeath_macrophage_naive * mn_bar -
      ratio_m_mn * mn_bar * (kact_macrophage_ifng * ifng_bar + kact_macrophage_cytokine_suppressive * mu1_bar) -
      kill_immune * mn_bar
    d/dt(m_bar) <- mn_bar * (kact_macrophage_ifng * ifng_bar + kact_macrophage_cytokine_suppressive * mu1_bar) -
      kdeath_macrophage * m_bar - kill_immune * m_bar
    d/dt(tn_bar) <- kprod_tcell_naive - kdeath_tcell_naive * tn_bar -
      ratio_th_tn * tn_bar * (kact_tcell_helper_macrophage * m_bar + kact_tcell_helper_dendritic * d_bar) -
      ratio_tc_tn * tn_bar * (kact_tcell_cytotoxic_macrophage * m_bar + kact_tcell_cytotoxic_tcell_helper * th_bar + kact_tcell_cytotoxic_dendritic * d_bar) -
      ratio_tr_tn * kact_treg_cytokine_suppressive * tn_bar * mu1_bar -
      kill_immune * tn_bar
    d/dt(th_bar) <- tn_bar * (kact_tcell_helper_macrophage * m_bar + kact_tcell_helper_dendritic * d_bar) -
      th_bar * (kdeath_tcell_helper + kdeath_tcell_helper_treg * tr_bar + kdeath_tcell_helper_cytokine_suppressive * mu1_bar) -
      kill_immune * th_bar
    d/dt(tr_bar) <- kact_treg_cytokine_suppressive * tn_bar * mu1_bar - kdeath_treg * tr_bar -
      kill_immune * tr_bar
    d/dt(tc_bar) <- tn_bar * (kact_tcell_cytotoxic_macrophage * m_bar + kact_tcell_cytotoxic_tcell_helper * th_bar + kact_tcell_cytotoxic_dendritic * d_bar) -
      tc_bar * (kdeath_tcell_cytotoxic + kdeath_tcell_cytotoxic_treg * tr_bar + kdeath_tcell_cytotoxic_cytokine_suppressive * mu1_bar) -
      kill_immune * tc_bar
    d/dt(dn_bar) <- kprod_dendritic_naive - kdeath_dendritic_naive * dn_bar -
      ratio_d_dn * dn_bar * (kact_dendritic_cancer * cancer_bar + kact_dendritic_hmgb1 * hmgb1_bar) -
      kill_immune * dn_bar
    d/dt(d_bar) <- dn_bar * (kact_dendritic_cancer * cancer_bar + kact_dendritic_hmgb1 * hmgb1_bar) -
      d_bar * (kdeath_dendritic + kdeath_dendritic_cancer * cancer_bar) - kill_immune * d_bar
    d/dt(cancer_bar) <- cancer_bar * (1 - cancer_bar / c0_bar) *
      (2 * kgrow_cancer_half + kgrow_cancer_cytokine_suppressive * mu1_bar + kgrow_cancer_cytokine_il6_il17 * mu2_bar) -
      nat_cancer_kill * cancer_bar - kill_cancer * cancer_bar
    d/dt(necrotic_bar) <- sf_necrotic_natural_bar * nat_cancer_kill * cancer_bar +
      alpha_nca_bar * kill_cancer * cancer_bar - kdeg_necrotic * necrotic_bar
    d/dt(ifng_bar) <- ksec_ifng_tcell_helper * th_bar + ksec_ifng_tcell_cytotoxic * tc_bar - kdeg_ifng * ifng_bar
    d/dt(mu1_bar) <- ksec_cytokine_suppressive_tcell_helper * th_bar + ksec_cytokine_suppressive_macrophage * m_bar +
      ksec_cytokine_suppressive_cancer * cancer_bar - kdeg_cytokine_suppressive * mu1_bar
    d/dt(mu2_bar) <- ksec_cytokine_il6_il17_tcell_helper * th_bar + ksec_cytokine_il6_il17_macrophage * m_bar +
      ksec_cytokine_il6_il17_cancer * cancer_bar - kdeg_cytokine_il6_il17 * mu2_bar
    d/dt(hmgb1_bar) <- ksec_hmgb1_macrophage * m_bar + ksec_hmgb1_dendritic * d_bar +
      ksec_hmgb1_necrotic * necrotic_bar - kdeg_hmgb1 * hmgb1_bar

    # One-compartment IV drug disposition (Eqs. 25-27; IV infusions entered via events)
    d/dt(mtx) <- -kel_mtx * mtx
    d/dt(dox) <- -kel_dox * dox
    d/dt(cddp) <- -kel_cddp * cddp

    # Default initial conditions: untreated large-tumor steady state (X_bar = 1)
    mn_bar(0) <- 1
    m_bar(0) <- 1
    tn_bar(0) <- 1
    th_bar(0) <- 1
    tr_bar(0) <- 1
    tc_bar(0) <- 1
    dn_bar(0) <- 1
    d_bar(0) <- 1
    cancer_bar(0) <- 1
    necrotic_bar(0) <- 1
    ifng_bar(0) <- 1
    mu1_bar(0) <- 1
    mu2_bar(0) <- 1
    hmgb1_bar(0) <- 1
    mtx(0) <- 0
    dox(0) <- 0
    cddp(0) <- 0

    # Dimensional cell-population and cytokine observables (Figures 3, 5-8; Tables 3-6)
    mn_cells <- mn_bar * mn_ss
    m_cells <- m_bar * ss_macrophage_mature
    tn_cells <- tn_bar * tn_ss
    th_cells <- th_bar * th_ss
    tr_cells <- tr_bar * tr_ss
    tc_cells <- tc_bar * tc_ss
    dn_cells <- dn_bar * dn_ss
    d_cells <- d_bar * ss_dendritic_activated
    cancer_cells <- cancer_bar * cancer_ss
    necrotic_cells <- necrotic_bar * necrotic_ss
    ifng_conc <- ifng_bar * ifng_ss
    mu1_conc <- mu1_bar * ss_cytokine_suppressive
    mu2_conc <- mu2_bar * ss_cytokine_il6_il17
    hmgb1_conc <- hmgb1_bar * hmgb1_ss
    cells_total <- mn_cells + m_cells + tn_cells + th_cells + tr_cells +
      tc_cells + dn_cells + d_cells + cancer_cells + necrotic_cells
  })
}
