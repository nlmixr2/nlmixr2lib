Miroshnichenko_2025_covid19_immune_qsp <- function() {
  description <- paste(
    "QSP (within-host immune response to SARS-CoV-2 infection). Modular",
    "four-compartment model (upper airways, lungs, and a draining lymph node for",
    "each) of the innate and adaptive immune response during moderate COVID-19,",
    "integrating a Marino-Kirschner-type innate/APC module with a Lee-type",
    "adaptive humoral and cellular module. 35 ODE states and 112 rate",
    "parameters: susceptible, exposed and infected airway/lung epithelium; free",
    "virus in the upper airways and lungs; resting and activated macrophages;",
    "immature and mature dendritic cells; naive and effector CD4+ (Th1, Tfh) and",
    "CD8+ (CTL) T cells; naive B and plasma cells; anti-spike IgA/IgG/IgM; and",
    "IL-2, IL-6, IL-12 and IFN-gamma. Virus migrates from the upper airways to",
    "the lungs; IFN-gamma inhibits epithelial infection and IL-6 inhibits",
    "CTL-mediated clearance. Delay differential equations carry the lag in",
    "dendritic-cell maturation and migration to the lymph node and in CTL",
    "migration to the epithelium (rxode2 delay()); solve with method = 'dop853'",
    "and a large maxsteps. Deterministic typical-value model: no between-subject",
    "variability and no residual error (Miroshnichenko 2025 propagate parameter",
    "uncertainty by Monte-Carlo sampling over the 95% CIs tabulated in Table S1,",
    "not by mixed-effects BSV). Time 0 is virus exposure with an infectious dose",
    "of 1000 virions in the upper airways. This parameter set is the MOPSO",
    "baseline (moderate COVID-19) and reproduces Figures 5 and 7. Severe and",
    "critical progressions are obtained by scaling the eight age-related efficacy",
    "processes of Table 3 and reducing the naive-lymphocyte counts (Table 4), as",
    "shown in the vignette. Flattened by the maintainers from the authors'",
    "deposited hierarchical SBML (File S4 .omex; BioModels MODEL2503040001)."
  )
  reference <- paste(
    "Miroshnichenko MI, Kolpakov FA, Akberdin IR. (2025). A Modular",
    "Mathematical Model of the Immune Response for Investigating the",
    "Pathogenesis of Infectious Diseases. Viruses 17(5):589.",
    "doi:10.3390/v17050589. Equations from File S1 (Mathematical Model",
    "Description) and the deposited SBML (File S4 .omex; BioModels",
    "MODEL2503040001); parameter values from Table S1; initial values from",
    "Table S2; experimental calibration data from Table S3."
  )
  vignette <- "Miroshnichenko_2025_covid19_immune"

  # Every state is a paper-specific immune/viral entity with no canonical
  # analogue in data-raw/registers/compartments/.
  paper_specific_compartments <- c(
    "EP_ua",
    "EPe_ua",
    "EPi_ua",
    "V_ua",
    "IDC_ua",
    "CTL_ua",
    "Bn_lnua",
    "Tn_lnua",
    "CTL_lnua",
    "MDC_lnua",
    "P_lnua",
    "Ig_lnua",
    "EP_lung",
    "EPe_lung",
    "EPi_lung",
    "V_lung",
    "IDC_lung",
    "Mr_lung",
    "Ma_lung",
    "CTL_lung",
    "Bn_ln",
    "Hn_ln",
    "Tn_ln",
    "CTL_ln",
    "Th1_ln",
    "Tfh_ln",
    "P_ln",
    "MDC_ln",
    "IgA_ln",
    "IgG_ln",
    "IgM_ln",
    "IL2_ln",
    "IL6_ln",
    "IL12_ln",
    "IFNg_ln"
  )
  paper_specific_parameters <- c(
    "a_b_p_lnl",
    "a_b_p_lnua",
    "a_cd4_tfh_lnl",
    "a_cd4_th1_lnl",
    "a_cd8_ctl_lnl",
    "a_cd8_ctl_lnua",
    "a_epe_epi_l",
    "a_epe_epi_ua",
    "a_ma_mr_l",
    "a_mr_ma_l",
    "b_0_lnl",
    "b_0_lnua",
    "cd4_0_lnl",
    "cd8_0_lnl",
    "cd8_0_lnua",
    "d_b_lnl",
    "d_b_lnua",
    "d_cd8_lnua",
    "d_ctl_l",
    "d_ctl_lnl",
    "d_ctl_lnua",
    "d_ctl_ua",
    "d_ep_i_l",
    "d_ep_i_ua",
    "d_ep_l",
    "d_ep_ua",
    "d_idc_l",
    "d_idc_ua",
    "d_ifn_lnl",
    "d_ig_lnua",
    "d_iga_lnl",
    "d_igg_lnl",
    "d_igm_lnl",
    "d_il12_lnl",
    "d_il2_lnl",
    "d_il6_lnl",
    "d_ma_l",
    "d_mdc_lnl",
    "d_mdc_lnua",
    "d_mr_l",
    "d_p_lnl",
    "d_p_lnua",
    "d_t_lnl",
    "d_tfh_lnl",
    "d_th1_lnl",
    "d_v_l",
    "d_v_ua",
    "ep_0_l",
    "ep_0_ua",
    "i_v_ep_l",
    "i_v_ep_ua",
    "idc_0_l",
    "idc_0_ua",
    "m_0_l",
    "m_ctl_lungs_l",
    "m_ctl_ua_ua",
    "m_idc_ln_lnl",
    "m_idc_ln_lnua",
    "m_v_lungs_l",
    "r_ifn_ctl_lnl",
    "r_ifn_th1_lnl",
    "r_ig_lnua",
    "r_iga_p_lnl",
    "r_igg_p_lnl",
    "r_igm_p_lnl",
    "r_il12_ma_lnl",
    "r_il12_mdc_lnl",
    "r_il2_tfh_lnl",
    "r_il2_th1_lnl",
    "r_il6_epi_lnl",
    "r_il6_ma_lnl",
    "r_v_epi_l",
    "r_v_epi_ua",
    "s_ifn_ep_inf_l",
    "s_ifn_mr_act_l",
    "s_il12_cd4_diff_lnl",
    "s_il2_t_diff_lnl",
    "s_il2_t_prol_lnl",
    "s_il6_cd4_diff_lnl",
    "s_il6_epi_elim_l",
    "s_il6_t_prol_lnl",
    "s_mdc_b_diff_lnua",
    "s_mdc_b_prol_lnl",
    "s_mdc_b_prol_lnua",
    "s_mdc_cd4_prol_lnl",
    "s_mdc_cd8_diff_lnua",
    "s_mdc_cd8_prol_lnl",
    "s_mdc_cd8_prol_lnua",
    "s_tfh_b_lnl",
    "s_v_idc_migr_lnl",
    "s_v_idc_migr_lnua",
    "s_v_idc_recr_l",
    "s_v_idc_recr_ua",
    "s_v_ifn_prod_lnl",
    "s_v_mr_act_l",
    "t_ctl_l",
    "t_ctl_ua",
    "t_idc_lnl",
    "v0_ua",
    "e_EPi_CTL_l",
    "e_V_IgA_l",
    "e_V_IgG_l",
    "e_V_IgM_l",
    "e_EPi_CTL_ua",
    "e_V_Ig_ua"
  )

  units <- list(
    time = "day",
    dosing = "no dosing (infection is seeded by the upper-airway virus initial condition V0_ua = 1000 virions)",
    concentration = "RNA copies/mL for virus; cells/mL for epithelial and immune cells; ug/mL for antibodies; pg/mL for cytokines"
  )

  covariateData <- list()

  # verified = TRUE -- each state checked against Miroshnichenko 2025 File S1
  # (equations), Table S2 (initial values) and the deposited SBML (File S4).
  compartmentData <- list(
    EP_ua = list(
      analyte = "healthy epithelial cells (upper airways)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    EPe_ua = list(
      analyte = "exposed (incubating) epithelial cells (upper airways)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    EPi_ua = list(
      analyte = "infected epithelial cells (upper airways)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    V_ua = list(
      analyte = "SARS-CoV-2 free virus (upper airways)",
      units = "RNA copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    IDC_ua = list(
      analyte = "immature dendritic cells (upper airways)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    CTL_ua = list(
      analyte = "cytotoxic T lymphocytes (CD8+) (upper airways)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    Bn_lnua = list(
      analyte = "naive B cells (upper-airway lymph node)",
      units = "cells/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    Tn_lnua = list(
      analyte = "naive CD8+ T cells (upper-airway lymph node)",
      units = "cells/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    CTL_lnua = list(
      analyte = "cytotoxic T lymphocytes (CD8+) (upper-airway lymph node)",
      units = "cells/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    MDC_lnua = list(
      analyte = "mature dendritic cells (upper-airway lymph node)",
      units = "cells/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    P_lnua = list(
      analyte = "plasma cells (upper-airway lymph node)",
      units = "cells/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    Ig_lnua = list(
      analyte = "anti-spike immunoglobulin (upper-airway lymph node)",
      units = "ug/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    EP_lung = list(
      analyte = "healthy epithelial cells (lungs)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    EPe_lung = list(
      analyte = "exposed (incubating) epithelial cells (lungs)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    EPi_lung = list(
      analyte = "infected epithelial cells (lungs)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    V_lung = list(
      analyte = "SARS-CoV-2 free virus (lungs)",
      units = "RNA copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    IDC_lung = list(
      analyte = "immature dendritic cells (lungs)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    Mr_lung = list(analyte = "resting macrophages (lungs)", units = "cells/mL", specimen = "tissue", verified = TRUE),
    Ma_lung = list(analyte = "activated macrophages (lungs)", units = "cells/mL", specimen = "tissue", verified = TRUE),
    CTL_lung = list(
      analyte = "cytotoxic T lymphocytes (CD8+) (lungs)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    Bn_ln = list(analyte = "naive B cells (lung lymph node)", units = "cells/mL", specimen = "lymph", verified = TRUE),
    Hn_ln = list(
      analyte = "naive CD4+ T helper cells (lung lymph node)",
      units = "cells/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    Tn_ln = list(
      analyte = "naive CD8+ T cells (lung lymph node)",
      units = "cells/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    CTL_ln = list(
      analyte = "cytotoxic T lymphocytes (CD8+) (lung lymph node)",
      units = "cells/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    Th1_ln = list(
      analyte = "T helper 1 cells (lung lymph node)",
      units = "cells/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    Tfh_ln = list(
      analyte = "T follicular helper cells (lung lymph node)",
      units = "cells/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    P_ln = list(analyte = "plasma cells (lung lymph node)", units = "cells/mL", specimen = "lymph", verified = TRUE),
    MDC_ln = list(
      analyte = "mature dendritic cells (lung lymph node)",
      units = "cells/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    IgA_ln = list(
      analyte = "anti-spike IgA antibody (lung lymph node)",
      units = "ug/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    IgG_ln = list(
      analyte = "anti-spike IgG antibody (lung lymph node)",
      units = "ug/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    IgM_ln = list(
      analyte = "anti-spike IgM antibody (lung lymph node)",
      units = "ug/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    IL2_ln = list(analyte = "interleukin-2 (lung lymph node)", units = "pg/mL", specimen = "lymph", verified = TRUE),
    IL6_ln = list(analyte = "interleukin-6 (lung lymph node)", units = "pg/mL", specimen = "lymph", verified = TRUE),
    IL12_ln = list(analyte = "interleukin-12 (lung lymph node)", units = "pg/mL", specimen = "lymph", verified = TRUE),
    IFNg_ln = list(analyte = "interferon gamma (lung lymph node)", units = "pg/mL", specimen = "lymph", verified = TRUE)
  )

  population <- list(
    species = "human",
    disease_state = paste(
      "Moderate COVID-19 in middle-aged adults (baseline MOPSO solution).",
      "Severe and critical progressions are produced by age-related immune",
      "efficacy decline (Tables 3 and 4)."
    ),
    age_range = "Middle-aged adults (immunosenescence modelled via the age-related efficacy vector).",
    notes = paste(
      "Calibrated to published time-series for moderate COVID-19: upper-airway",
      "viral load (Killingley 2022 human-challenge nasal RNA), lower-airway",
      "viral load (Wolfel 2020 sputum), anti-spike IgM/IgA/IgG, CD4+/CD8+ T",
      "cells (Bergamaschi 2021 and an HIV/SARS-CoV-2 coinfection control arm)",
      "and IL-6 (Table S3). An average 6-day incubation period is added to the",
      "experimental time axis. Model built in BioUML (JVODE solver) and",
      "reproduced in Julia; deposited as BioModels MODEL2503040001."
    )
  )

  ini({
    # ---- Lungs ----
    ep_0_l <- fixed(5.5E8)
    label("baseline/initial count EP_0 (cells/mL)")   # lungs; Table S1 / SBML Lungs_comp
    idc_0_l <- fixed(1200000.0)
    label("baseline/initial count IDC_0 (cells/mL)")   # lungs; Table S1 / SBML Lungs_comp
    m_0_l <- fixed(400000.0)
    label("baseline/initial count M_0 (cells/mL)")   # lungs; Table S1 / SBML Lungs_comp
    a_epe_epi_l <- fixed(0.64)
    label("transition/activation rate EPe to EPi (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    a_ma_mr_l <- fixed(0.36)
    label("transition/activation rate Ma to Mr (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    a_mr_ma_l <- fixed(3.61)
    label("transition/activation rate Mr to Ma (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    d_ctl_l <- fixed(0.05)
    label("degradation/death rate of CTL (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    d_ep_l <- fixed(0.005)
    label("degradation/death rate of EP (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    d_ep_i_l <- fixed(0.5)
    label("degradation/death rate of EP_i (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    d_idc_l <- fixed(0.13)
    label("degradation/death rate of IDC (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    d_ma_l <- fixed(0.3)
    label("degradation/death rate of Ma (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    d_mr_l <- fixed(0.02)
    label("degradation/death rate of Mr (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    d_v_l <- fixed(0.5)
    label("degradation/death rate of V (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    e_EPi_CTL_l <- fixed(0.00389)
    label("elimination rate of EPi by CTL (mL/cells/day)")   # lungs; Table S1 / SBML Lungs_comp
    e_V_IgA_l <- fixed(0.619)
    label("elimination rate of V by IgA (mL/ug/day)")   # lungs; Table S1 / SBML Lungs_comp
    e_V_IgG_l <- fixed(0.619)
    label("elimination rate of V by IgG (mL/ug/day)")   # lungs; Table S1 / SBML Lungs_comp
    e_V_IgM_l <- fixed(0.619)
    label("elimination rate of V by IgM (mL/ug/day)")   # lungs; Table S1 / SBML Lungs_comp
    i_v_ep_l <- fixed(1.189E-9)
    label("infection rate of epithelial cells by virus (mL/copies/day)")   # lungs; Table S1 / SBML Lungs_comp
    m_ctl_lungs_l <- fixed(0.018)
    label("migration rate CTL_lungs (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    m_v_lungs_l <- fixed(0.0749)
    label("migration rate V_lungs (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    kgrow_IDC_l <- fixed(0.146)
    label("proliferation/recruitment rate of IDC (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    kprod_Mr_l <- fixed(0.215)
    label("proliferation/recruitment rate of Mr (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    r_v_epi_l <- fixed(10.0)
    label("production rate of V by EPi (copies/cells/day)")   # lungs; Table S1 / SBML Lungs_comp
    s_ifn_ep_inf_l <- fixed(176.8)
    label("half-saturation constant IFN_EP_inf (pg/mL)")   # lungs; Table S1 / SBML Lungs_comp
    s_ifn_mr_act_l <- fixed(3.95)
    label("half-saturation constant IFN_Mr_act (pg/mL)")   # lungs; Table S1 / SBML Lungs_comp
    s_il6_epi_elim_l <- fixed(264.6)
    label("half-saturation constant IL6_EPi_elim (pg/mL)")   # lungs; Table S1 / SBML Lungs_comp
    s_v_idc_recr_l <- fixed(9.30004242E8)
    label("half-saturation constant V_IDC_recr (copies/mL)")   # lungs; Table S1 / SBML Lungs_comp
    s_v_mr_act_l <- fixed(1.834574981E9)
    label("half-saturation constant V_Mr_act (copies/mL)")   # lungs; Table S1 / SBML Lungs_comp
    t_ctl_l <- fixed(0.5)
    label("migration delay time for CTL (day) (day)")   # lungs; Table S1 / SBML Lungs_comp
    # ---- Lung lymph node ----
    b_0_lnl <- fixed(60000.0)
    label("baseline/initial count B_0 (cells/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    cd4_0_lnl <- fixed(100000.0)
    label("baseline/initial count CD4_0 (cells/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    cd8_0_lnl <- fixed(33000.0)
    label("baseline/initial count CD8_0 (cells/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    a_b_p_lnl <- fixed(0.82)
    label("transition/activation rate B to P (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    a_cd4_tfh_lnl <- fixed(0.386)
    label("transition/activation rate CD4 to Tfh (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    a_cd4_th1_lnl <- fixed(0.744)
    label("transition/activation rate CD4 to Th1 (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    a_cd8_ctl_lnl <- fixed(3.665)
    label("transition/activation rate CD8 to CTL (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_b_lnl <- fixed(0.008)
    label("degradation/death rate of B (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_ctl_lnl <- fixed(0.05)
    label("degradation/death rate of CTL (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_ifn_lnl <- fixed(4.0)
    label("degradation/death rate of IFN (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_il12_lnl <- fixed(1.4)
    label("degradation/death rate of IL12 (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_il2_lnl <- fixed(15.0)
    label("degradation/death rate of IL2 (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_il6_lnl <- fixed(1.0)
    label("degradation/death rate of IL6 (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_iga_lnl <- fixed(0.08)
    label("degradation/death rate of IgA (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_igg_lnl <- fixed(0.04)
    label("degradation/death rate of IgG (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_igm_lnl <- fixed(0.1)
    label("degradation/death rate of IgM (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_mdc_lnl <- fixed(0.5)
    label("degradation/death rate of MDC (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_p_lnl <- fixed(0.2)
    label("degradation/death rate of P (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_t_lnl <- fixed(0.008)
    label("degradation/death rate of T (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_tfh_lnl <- fixed(0.05)
    label("degradation/death rate of Tfh (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_th1_lnl <- fixed(0.05)
    label("degradation/death rate of Th1 (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    m_idc_ln_lnl <- fixed(1.942)
    label("migration rate IDC_ln (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    kgrow_B_lnl <- fixed(1.39)
    label("proliferation/recruitment rate of B (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    kgrow_CD4_lnl <- fixed(1.02)
    label("proliferation/recruitment rate of CD4 (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    kgrow_CD8_lnl <- fixed(3.94)
    label("proliferation/recruitment rate of CD8 (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_ifn_ctl_lnl <- fixed(0.0065)
    label("production rate of IFN by CTL (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_ifn_th1_lnl <- fixed(0.0037)
    label("production rate of IFN by Th1 (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_il12_mdc_lnl <- fixed(3.4E-5)
    label("production rate of IL12 by MDC (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_il12_ma_lnl <- fixed(8.0E-4)
    label("production rate of IL12 by Ma (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_il2_tfh_lnl <- fixed(2.8E-4)
    label("production rate of IL2 by Tfh (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_il2_th1_lnl <- fixed(1.7E-4)
    label("production rate of IL2 by Th1 (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_il6_epi_lnl <- fixed(8.436E-6)
    label("production rate of IL6 by EPi (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_il6_ma_lnl <- fixed(0.00295)
    label("production rate of IL6 by Ma (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_iga_p_lnl <- fixed(7.0E-6)
    label("production rate of IgA by P (ug/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_igg_p_lnl <- fixed(6.0E-6)
    label("production rate of IgG by P (ug/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_igm_p_lnl <- fixed(6.5E-6)
    label("production rate of IgM by P (ug/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_il12_cd4_diff_lnl <- fixed(4.219)
    label("half-saturation constant IL12_CD4_diff (pg/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_il2_t_diff_lnl <- fixed(18.34)
    label("half-saturation constant IL2_T_diff (pg/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_il2_t_prol_lnl <- fixed(17.6)
    label("half-saturation constant IL2_T_prol (pg/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_il6_cd4_diff_lnl <- fixed(4.49)
    label("half-saturation constant IL6_CD4_diff (pg/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_il6_t_prol_lnl <- fixed(797.0)
    label("half-saturation constant IL6_T_prol (pg/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_mdc_b_prol_lnl <- fixed(17600.0)
    label("half-saturation constant MDC_B_prol (cells/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_mdc_cd4_prol_lnl <- fixed(10717.0)
    label("half-saturation constant MDC_CD4_prol (cells/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_mdc_cd8_prol_lnl <- fixed(4400.0)
    label("half-saturation constant MDC_CD8_prol (cells/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_tfh_b_lnl <- fixed(220836.0)
    label("half-saturation constant Tfh_B (cells/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_v_idc_migr_lnl <- fixed(1.115765829E9)
    label("half-saturation constant V_IDC_migr (copies/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_v_ifn_prod_lnl <- fixed(7896730.0)
    label("half-saturation constant V_IFN_prod (copies/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    t_idc_lnl <- fixed(0.627)
    label("migration delay time for IDC (day) (day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    # ---- Upper-airway lymph node ----
    b_0_lnua <- fixed(33000.0)
    label("baseline/initial count B_0 (cells/mL)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    cd8_0_lnua <- fixed(16000.0)
    label("baseline/initial count CD8_0 (cells/mL)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    a_b_p_lnua <- fixed(5.298)
    label("transition/activation rate B to P (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    a_cd8_ctl_lnua <- fixed(17.64)
    label("transition/activation rate CD8 to CTL (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    d_b_lnua <- fixed(0.008)
    label("degradation/death rate of B (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    d_cd8_lnua <- fixed(0.008)
    label("degradation/death rate of CD8 (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    d_ctl_lnua <- fixed(0.05)
    label("degradation/death rate of CTL (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    d_ig_lnua <- fixed(0.025)
    label("degradation/death rate of Ig (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    d_mdc_lnua <- fixed(0.5)
    label("degradation/death rate of MDC (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    d_p_lnua <- fixed(0.2)
    label("degradation/death rate of P (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    m_idc_ln_lnua <- fixed(0.26)
    label("migration rate IDC_ln (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    kgrow_B_lnua <- fixed(4.782)
    label("proliferation/recruitment rate of B (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    kgrow_CD8_lnua <- fixed(11.37)
    label("proliferation/recruitment rate of CD8 (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    r_ig_lnua <- fixed(3.0E-5)
    label("r_Ig (ug/cells/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    s_mdc_b_diff_lnua <- fixed(7366940.0)
    label("half-saturation constant MDC_B_diff (cells/mL)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    s_mdc_b_prol_lnua <- fixed(7245592.0)
    label("half-saturation constant MDC_B_prol (cells/mL)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    s_mdc_cd8_diff_lnua <- fixed(8849339.0)
    label("half-saturation constant MDC_CD8_diff (cells/mL)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    s_mdc_cd8_prol_lnua <- fixed(7083024.0)
    label("half-saturation constant MDC_CD8_prol (cells/mL)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    s_v_idc_migr_lnua <- fixed(5000000.0)
    label("half-saturation constant V_IDC_migr (copies/mL)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    # ---- Upper airways ----
    ep_0_ua <- fixed(5500000.0)
    label("baseline/initial count EP_0 (cells/mL)")   # upper airways; Table S1 / SBML Upper_airways_comp
    idc_0_ua <- fixed(2500000.0)
    label("baseline/initial count IDC_0 (cells/mL)")   # upper airways; Table S1 / SBML Upper_airways_comp
    a_epe_epi_ua <- fixed(1.52)
    label("transition/activation rate EPe to EPi (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    d_ctl_ua <- fixed(0.05)
    label("degradation/death rate of CTL (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    d_ep_ua <- fixed(0.88)
    label("degradation/death rate of EP (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    d_ep_i_ua <- fixed(0.359)
    label("degradation/death rate of EP_i (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    d_idc_ua <- fixed(0.13)
    label("degradation/death rate of IDC (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    d_v_ua <- fixed(0.5)
    label("degradation/death rate of V (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    e_EPi_CTL_ua <- fixed(0.001)
    label("elimination rate of EPi by CTL (mL/cells/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    e_V_Ig_ua <- fixed(0.619)
    label("elimination rate of V by Ig (mL/ug/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    i_v_ep_ua <- fixed(1.29E-7)
    label("infection rate of epithelial cells by virus (mL/copies/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    m_ctl_ua_ua <- fixed(0.0126)
    label("migration rate CTL_ua (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    kgrow_IDC_ua <- fixed(0.18)
    label("proliferation/recruitment rate of IDC (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    r_v_epi_ua <- fixed(10.0)
    label("production rate of V by EPi (copies/cells/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    s_v_idc_recr_ua <- fixed(7639644.0)
    label("half-saturation constant V_IDC_recr (copies/mL)")   # upper airways; Table S1 / SBML Upper_airways_comp
    t_ctl_ua <- fixed(0.5)
    label("migration delay time for CTL (day) (day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    v0_ua <- fixed(1000)
    label("baseline/initial count V0 (copies/mL)")   # upper airways; Table S2 (initial value) / SBML Upper_airways_comp
  })
  model({
  EP_ua(0) <- ep_0_ua
  V_ua(0) <- v0_ua
  IDC_ua(0) <- idc_0_ua
  Bn_lnua(0) <- b_0_lnua
  Tn_lnua(0) <- cd8_0_lnua
  EP_lung(0) <- ep_0_l
  IDC_lung(0) <- idc_0_l
  Mr_lung(0) <- m_0_l
  Bn_ln(0) <- b_0_lnl
  Hn_ln(0) <- cd4_0_lnl
  Tn_ln(0) <- cd8_0_lnl

    # ---- ODEs (File S1; flattened from the deposited SBML, File S4) ----
    d/dt(EP_ua) <- - (d_ep_ua * EP_ua) - ((i_v_ep_ua * V_ua) * EP_ua) + (d_ep_ua * ep_0_ua)
    d/dt(EPe_ua) <- + ((i_v_ep_ua * V_ua) * EP_ua) - (a_epe_epi_ua * EPe_ua)
    d/dt(EPi_ua) <- + (a_epe_epi_ua * EPe_ua) - (d_ep_i_ua * EPi_ua) - ((e_EPi_CTL_ua * EPi_ua) * CTL_ua)
    d/dt(V_ua) <- - (m_v_lungs_l * V_ua) - (d_v_ua * V_ua) - ((e_V_Ig_ua * V_ua) * Ig_lnua) + (r_v_epi_ua * EPi_ua)
    d/dt(IDC_ua) <- - ((m_idc_ln_lnua * IDC_ua) * (V_ua / (V_ua + s_v_idc_migr_lnua))) - (d_idc_ua * IDC_ua) + ((kgrow_IDC_ua * IDC_ua) * (V_ua / (V_ua + s_v_idc_recr_ua))) + (d_idc_ua * idc_0_ua)
    d/dt(CTL_ua) <- - (d_ctl_ua * CTL_ua) + (m_ctl_ua_ua * delay(CTL_lnua, t_ctl_ua))
    d/dt(Bn_lnua) <- - (d_b_lnua * Bn_lnua) - ((a_b_p_lnua * Bn_lnua) * (MDC_lnua / (MDC_lnua + s_mdc_b_diff_lnua))) + ((kgrow_B_lnua * Bn_lnua) * (MDC_lnua / (MDC_lnua + s_mdc_b_prol_lnua))) + (d_b_lnua * b_0_lnua)
    d/dt(Tn_lnua) <- - (d_cd8_lnua * Tn_lnua) - ((a_cd8_ctl_lnua * Tn_lnua) * (MDC_lnua / (MDC_lnua + s_mdc_cd8_diff_lnua))) + ((kgrow_CD8_lnua * Tn_lnua) * (MDC_lnua / (MDC_lnua + s_mdc_cd8_prol_lnua))) + (d_cd8_lnua * cd8_0_lnua)
    d/dt(CTL_lnua) <- + ((a_cd8_ctl_lnua * Tn_lnua) * (MDC_lnua / (MDC_lnua + s_mdc_cd8_diff_lnua))) - (d_ctl_lnua * CTL_lnua)
    d/dt(MDC_lnua) <- + ((m_idc_ln_lnua * IDC_ua) * (V_ua / (V_ua + s_v_idc_migr_lnua))) - (d_mdc_lnua * MDC_lnua)
    d/dt(P_lnua) <- + ((a_b_p_lnua * Bn_lnua) * (MDC_lnua / (MDC_lnua + s_mdc_b_diff_lnua))) - (d_p_lnua * P_lnua)
    d/dt(Ig_lnua) <- - (d_ig_lnua * Ig_lnua) + (r_ig_lnua * P_lnua)
    d/dt(EP_lung) <- - (d_ep_l * EP_lung) - (((i_v_ep_l * EP_lung) * V_lung) * (s_ifn_ep_inf_l / (s_ifn_ep_inf_l + IFNg_ln))) + (d_ep_l * ep_0_l)
    d/dt(EPe_lung) <- + (((i_v_ep_l * EP_lung) * V_lung) * (s_ifn_ep_inf_l / (s_ifn_ep_inf_l + IFNg_ln))) - (a_epe_epi_l * EPe_lung)
    d/dt(EPi_lung) <- - (d_ep_i_l * EPi_lung) - (((e_EPi_CTL_l * EPi_lung) * CTL_lung) * (s_il6_epi_elim_l / (s_il6_epi_elim_l + IL6_ln))) + (a_epe_epi_l * EPe_lung)
    d/dt(V_lung) <- + (m_v_lungs_l * V_ua) - (V_lung * d_v_l) - ((((e_V_IgG_l * V_lung) * IgG_ln) + ((e_V_IgA_l * V_lung) * IgA_ln)) + ((e_V_IgM_l * V_lung) * IgM_ln)) + (r_v_epi_l * EPi_lung)
    d/dt(IDC_lung) <- - (d_idc_l * IDC_lung) + ((kgrow_IDC_l * IDC_lung) * (V_lung / (V_lung + s_v_idc_recr_l))) + (d_idc_l * idc_0_l) - ((m_idc_ln_lnl * delay(IDC_lung, t_idc_lnl)) * (delay(V_lung, t_idc_lnl) / (delay(V_lung, t_idc_lnl) + s_v_idc_migr_lnl)))
    d/dt(Mr_lung) <- + (a_ma_mr_l * Ma_lung) - (((a_mr_ma_l * Mr_lung) * (IFNg_ln / (IFNg_ln + s_ifn_mr_act_l))) * (V_lung / (V_lung + s_v_mr_act_l))) - (Mr_lung * d_mr_l) + (kprod_Mr_l * Ma_lung) + (m_0_l * d_mr_l)
    d/dt(Ma_lung) <- - (a_ma_mr_l * Ma_lung) - (d_ma_l * Ma_lung) + (((a_mr_ma_l * Mr_lung) * (IFNg_ln / (IFNg_ln + s_ifn_mr_act_l))) * (V_lung / (V_lung + s_v_mr_act_l)))
    d/dt(CTL_lung) <- - (d_ctl_l * CTL_lung) + (m_ctl_lungs_l * delay(CTL_ln, t_ctl_l))
    d/dt(Bn_ln) <- - (d_b_lnl * Bn_ln) - ((a_b_p_lnl * Bn_ln) * (Tfh_ln / (Tfh_ln + s_tfh_b_lnl))) + (((kgrow_B_lnl * Bn_ln) * (MDC_ln / (MDC_ln + s_mdc_b_prol_lnl))) * (Tfh_ln / (Tfh_ln + s_tfh_b_lnl))) + (d_b_lnl * b_0_lnl)
    d/dt(Hn_ln) <- - (d_t_lnl * Hn_ln) - ((a_cd4_th1_lnl * Hn_ln) * (IL12_ln / (IL12_ln + s_il12_cd4_diff_lnl))) - ((a_cd4_tfh_lnl * Hn_ln) * (IL6_ln / (IL6_ln + s_il6_cd4_diff_lnl))) + (((kgrow_CD4_lnl * Hn_ln) * (MDC_ln / (MDC_ln + s_mdc_cd4_prol_lnl))) * (s_il6_t_prol_lnl / (IL6_ln + s_il6_t_prol_lnl))) + (d_t_lnl * cd4_0_lnl)
    d/dt(Tn_ln) <- - (d_t_lnl * Tn_ln) - ((a_cd8_ctl_lnl * Tn_ln) * (IL2_ln / (IL2_ln + s_il2_t_diff_lnl))) + ((((kgrow_CD8_lnl * Tn_ln) * (MDC_ln / (MDC_ln + s_mdc_cd8_prol_lnl))) * (s_il6_t_prol_lnl / (IL6_ln + s_il6_t_prol_lnl))) * (IL2_ln / (IL2_ln + s_il2_t_prol_lnl))) + (d_t_lnl * cd8_0_lnl)
    d/dt(CTL_ln) <- + ((a_cd8_ctl_lnl * Tn_ln) * (IL2_ln / (IL2_ln + s_il2_t_diff_lnl))) - (d_ctl_lnl * CTL_ln)
    d/dt(Th1_ln) <- + ((a_cd4_th1_lnl * Hn_ln) * (IL12_ln / (IL12_ln + s_il12_cd4_diff_lnl))) - (d_th1_lnl * Th1_ln)
    d/dt(Tfh_ln) <- + ((a_cd4_tfh_lnl * Hn_ln) * (IL6_ln / (IL6_ln + s_il6_cd4_diff_lnl))) - (d_tfh_lnl * Tfh_ln)
    d/dt(P_ln) <- + ((a_b_p_lnl * Bn_ln) * (Tfh_ln / (Tfh_ln + s_tfh_b_lnl))) - (d_p_lnl * P_ln)
    d/dt(MDC_ln) <- + ((m_idc_ln_lnl * delay(IDC_lung, t_idc_lnl)) * (delay(V_lung, t_idc_lnl) / (delay(V_lung, t_idc_lnl) + s_v_idc_migr_lnl))) - (d_mdc_lnl * MDC_ln)
    d/dt(IgA_ln) <- - (d_iga_lnl * IgA_ln) + (r_iga_p_lnl * P_ln)
    d/dt(IgG_ln) <- - (d_igg_lnl * IgG_ln) + (r_igg_p_lnl * P_ln)
    d/dt(IgM_ln) <- - (d_igm_lnl * IgM_ln) + (r_igm_p_lnl * P_ln)
    d/dt(IL2_ln) <- - (d_il2_lnl * IL2_ln) + ((r_il2_th1_lnl * Th1_ln) + (r_il2_tfh_lnl * Tfh_ln))
    d/dt(IL6_ln) <- - (d_il6_lnl * IL6_ln) + ((r_il6_epi_lnl * EPi_lung) + (r_il6_ma_lnl * Ma_lung))
    d/dt(IL12_ln) <- - (d_il12_lnl * IL12_ln) + ((r_il12_ma_lnl * Ma_lung) + (r_il12_mdc_lnl * MDC_ln))
    d/dt(IFNg_ln) <- - (d_ifn_lnl * IFNg_ln) + (((r_ifn_th1_lnl * Th1_ln) * (V_lung / (V_lung + s_v_ifn_prod_lnl))) + ((r_ifn_ctl_lnl * CTL_ln) * (V_lung / (V_lung + s_v_ifn_prod_lnl))))

    # Derived outputs reported by Miroshnichenko 2025 (Section 3.3, Table 2).
    # Percent of lung alveolar epithelium still healthy; disease severity in
    # Table 2 is graded on this and on lung viral load and IL-6.
    healthy_epithelium_pct_lung <- 100 * EP_lung / ep_0_l
  })
}
