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
  # analogue in inst/references/compartment-names.md.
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
    "B_0_lnl",
    "B_0_lnua",
    "CD4_0_lnl",
    "CD8_0_lnl",
    "CD8_0_lnua",
    "EP_0_l",
    "EP_0_ua",
    "IDC_0_l",
    "IDC_0_ua",
    "M_0_l",
    "V0_ua",
    "a_B_P_lnl",
    "a_B_P_lnua",
    "a_CD4_Tfh_lnl",
    "a_CD4_Th1_lnl",
    "a_CD8_CTL_lnl",
    "a_CD8_CTL_lnua",
    "a_EPe_EPi_l",
    "a_EPe_EPi_ua",
    "a_Ma_Mr_l",
    "a_Mr_Ma_l",
    "d_B_lnl",
    "d_B_lnua",
    "d_CD8_lnua",
    "d_CTL_l",
    "d_CTL_lnl",
    "d_CTL_lnua",
    "d_CTL_ua",
    "d_EP_i_l",
    "d_EP_i_ua",
    "d_EP_l",
    "d_EP_ua",
    "d_IDC_l",
    "d_IDC_ua",
    "d_IFN_lnl",
    "d_IL12_lnl",
    "d_IL2_lnl",
    "d_IL6_lnl",
    "d_IgA_lnl",
    "d_IgG_lnl",
    "d_IgM_lnl",
    "d_Ig_lnua",
    "d_MDC_lnl",
    "d_MDC_lnua",
    "d_Ma_l",
    "d_Mr_l",
    "d_P_lnl",
    "d_P_lnua",
    "d_T_lnl",
    "d_Tfh_lnl",
    "d_Th1_lnl",
    "d_V_l",
    "d_V_ua",
    "i_V_EP_l",
    "i_V_EP_ua",
    "m_CTL_lungs_l",
    "m_CTL_ua_ua",
    "m_IDC_ln_lnl",
    "m_IDC_ln_lnua",
    "m_V_lungs_l",
    "r_IFN_CTL_lnl",
    "r_IFN_Th1_lnl",
    "r_IL12_MDC_lnl",
    "r_IL12_Ma_lnl",
    "r_IL2_Tfh_lnl",
    "r_IL2_Th1_lnl",
    "r_IL6_EPi_lnl",
    "r_IL6_Ma_lnl",
    "r_IgA_P_lnl",
    "r_IgG_P_lnl",
    "r_IgM_P_lnl",
    "r_Ig_lnua",
    "r_V_EPi_l",
    "r_V_EPi_ua",
    "s_IFN_EP_inf_l",
    "s_IFN_Mr_act_l",
    "s_IL12_CD4_diff_lnl",
    "s_IL2_T_diff_lnl",
    "s_IL2_T_prol_lnl",
    "s_IL6_CD4_diff_lnl",
    "s_IL6_EPi_elim_l",
    "s_IL6_T_prol_lnl",
    "s_MDC_B_diff_lnua",
    "s_MDC_B_prol_lnl",
    "s_MDC_B_prol_lnua",
    "s_MDC_CD4_prol_lnl",
    "s_MDC_CD8_diff_lnua",
    "s_MDC_CD8_prol_lnl",
    "s_MDC_CD8_prol_lnua",
    "s_Tfh_B_lnl",
    "s_V_IDC_migr_lnl",
    "s_V_IDC_migr_lnua",
    "s_V_IDC_recr_l",
    "s_V_IDC_recr_ua",
    "s_V_IFN_prod_lnl",
    "s_V_Mr_act_l",
    "t_CTL_l",
    "t_CTL_ua",
    "t_IDC_lnl"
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
    EP_0_l <- fixed(5.5E8)
    label("baseline/initial count EP_0 (cells/mL)")   # lungs; Table S1 / SBML Lungs_comp
    IDC_0_l <- fixed(1200000.0)
    label("baseline/initial count IDC_0 (cells/mL)")   # lungs; Table S1 / SBML Lungs_comp
    M_0_l <- fixed(400000.0)
    label("baseline/initial count M_0 (cells/mL)")   # lungs; Table S1 / SBML Lungs_comp
    a_EPe_EPi_l <- fixed(0.64)
    label("transition/activation rate EPe to EPi (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    a_Ma_Mr_l <- fixed(0.36)
    label("transition/activation rate Ma to Mr (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    a_Mr_Ma_l <- fixed(3.61)
    label("transition/activation rate Mr to Ma (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    d_CTL_l <- fixed(0.05)
    label("degradation/death rate of CTL (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    d_EP_l <- fixed(0.005)
    label("degradation/death rate of EP (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    d_EP_i_l <- fixed(0.5)
    label("degradation/death rate of EP_i (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    d_IDC_l <- fixed(0.13)
    label("degradation/death rate of IDC (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    d_Ma_l <- fixed(0.3)
    label("degradation/death rate of Ma (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    d_Mr_l <- fixed(0.02)
    label("degradation/death rate of Mr (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    d_V_l <- fixed(0.5)
    label("degradation/death rate of V (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    e_EPi_CTL_l <- fixed(0.00389)
    label("elimination rate of EPi by CTL (mL/cells/day)")   # lungs; Table S1 / SBML Lungs_comp
    e_V_IgA_l <- fixed(0.619)
    label("elimination rate of V by IgA (mL/ug/day)")   # lungs; Table S1 / SBML Lungs_comp
    e_V_IgG_l <- fixed(0.619)
    label("elimination rate of V by IgG (mL/ug/day)")   # lungs; Table S1 / SBML Lungs_comp
    e_V_IgM_l <- fixed(0.619)
    label("elimination rate of V by IgM (mL/ug/day)")   # lungs; Table S1 / SBML Lungs_comp
    i_V_EP_l <- fixed(1.189E-9)
    label("infection rate of epithelial cells by virus (mL/copies/day)")   # lungs; Table S1 / SBML Lungs_comp
    m_CTL_lungs_l <- fixed(0.018)
    label("migration rate CTL_lungs (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    m_V_lungs_l <- fixed(0.0749)
    label("migration rate V_lungs (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    p_IDC_l <- fixed(0.146)
    label("proliferation/recruitment rate of IDC (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    p_Mr_l <- fixed(0.215)
    label("proliferation/recruitment rate of Mr (1/day)")   # lungs; Table S1 / SBML Lungs_comp
    r_V_EPi_l <- fixed(10.0)
    label("production rate of V by EPi (copies/cells/day)")   # lungs; Table S1 / SBML Lungs_comp
    s_IFN_EP_inf_l <- fixed(176.8)
    label("half-saturation constant IFN_EP_inf (pg/mL)")   # lungs; Table S1 / SBML Lungs_comp
    s_IFN_Mr_act_l <- fixed(3.95)
    label("half-saturation constant IFN_Mr_act (pg/mL)")   # lungs; Table S1 / SBML Lungs_comp
    s_IL6_EPi_elim_l <- fixed(264.6)
    label("half-saturation constant IL6_EPi_elim (pg/mL)")   # lungs; Table S1 / SBML Lungs_comp
    s_V_IDC_recr_l <- fixed(9.30004242E8)
    label("half-saturation constant V_IDC_recr (copies/mL)")   # lungs; Table S1 / SBML Lungs_comp
    s_V_Mr_act_l <- fixed(1.834574981E9)
    label("half-saturation constant V_Mr_act (copies/mL)")   # lungs; Table S1 / SBML Lungs_comp
    t_CTL_l <- fixed(0.5)
    label("migration delay time for CTL (day) (day)")   # lungs; Table S1 / SBML Lungs_comp
    # ---- Lung lymph node ----
    B_0_lnl <- fixed(60000.0)
    label("baseline/initial count B_0 (cells/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    CD4_0_lnl <- fixed(100000.0)
    label("baseline/initial count CD4_0 (cells/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    CD8_0_lnl <- fixed(33000.0)
    label("baseline/initial count CD8_0 (cells/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    a_B_P_lnl <- fixed(0.82)
    label("transition/activation rate B to P (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    a_CD4_Tfh_lnl <- fixed(0.386)
    label("transition/activation rate CD4 to Tfh (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    a_CD4_Th1_lnl <- fixed(0.744)
    label("transition/activation rate CD4 to Th1 (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    a_CD8_CTL_lnl <- fixed(3.665)
    label("transition/activation rate CD8 to CTL (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_B_lnl <- fixed(0.008)
    label("degradation/death rate of B (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_CTL_lnl <- fixed(0.05)
    label("degradation/death rate of CTL (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_IFN_lnl <- fixed(4.0)
    label("degradation/death rate of IFN (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_IL12_lnl <- fixed(1.4)
    label("degradation/death rate of IL12 (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_IL2_lnl <- fixed(15.0)
    label("degradation/death rate of IL2 (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_IL6_lnl <- fixed(1.0)
    label("degradation/death rate of IL6 (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_IgA_lnl <- fixed(0.08)
    label("degradation/death rate of IgA (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_IgG_lnl <- fixed(0.04)
    label("degradation/death rate of IgG (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_IgM_lnl <- fixed(0.1)
    label("degradation/death rate of IgM (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_MDC_lnl <- fixed(0.5)
    label("degradation/death rate of MDC (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_P_lnl <- fixed(0.2)
    label("degradation/death rate of P (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_T_lnl <- fixed(0.008)
    label("degradation/death rate of T (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_Tfh_lnl <- fixed(0.05)
    label("degradation/death rate of Tfh (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    d_Th1_lnl <- fixed(0.05)
    label("degradation/death rate of Th1 (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    m_IDC_ln_lnl <- fixed(1.942)
    label("migration rate IDC_ln (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    p_B_lnl <- fixed(1.39)
    label("proliferation/recruitment rate of B (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    p_CD4_lnl <- fixed(1.02)
    label("proliferation/recruitment rate of CD4 (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    p_CD8_lnl <- fixed(3.94)
    label("proliferation/recruitment rate of CD8 (1/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_IFN_CTL_lnl <- fixed(0.0065)
    label("production rate of IFN by CTL (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_IFN_Th1_lnl <- fixed(0.0037)
    label("production rate of IFN by Th1 (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_IL12_MDC_lnl <- fixed(3.4E-5)
    label("production rate of IL12 by MDC (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_IL12_Ma_lnl <- fixed(8.0E-4)
    label("production rate of IL12 by Ma (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_IL2_Tfh_lnl <- fixed(2.8E-4)
    label("production rate of IL2 by Tfh (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_IL2_Th1_lnl <- fixed(1.7E-4)
    label("production rate of IL2 by Th1 (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_IL6_EPi_lnl <- fixed(8.436E-6)
    label("production rate of IL6 by EPi (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_IL6_Ma_lnl <- fixed(0.00295)
    label("production rate of IL6 by Ma (pg/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_IgA_P_lnl <- fixed(7.0E-6)
    label("production rate of IgA by P (ug/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_IgG_P_lnl <- fixed(6.0E-6)
    label("production rate of IgG by P (ug/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    r_IgM_P_lnl <- fixed(6.5E-6)
    label("production rate of IgM by P (ug/cells/day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_IL12_CD4_diff_lnl <- fixed(4.219)
    label("half-saturation constant IL12_CD4_diff (pg/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_IL2_T_diff_lnl <- fixed(18.34)
    label("half-saturation constant IL2_T_diff (pg/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_IL2_T_prol_lnl <- fixed(17.6)
    label("half-saturation constant IL2_T_prol (pg/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_IL6_CD4_diff_lnl <- fixed(4.49)
    label("half-saturation constant IL6_CD4_diff (pg/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_IL6_T_prol_lnl <- fixed(797.0)
    label("half-saturation constant IL6_T_prol (pg/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_MDC_B_prol_lnl <- fixed(17600.0)
    label("half-saturation constant MDC_B_prol (cells/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_MDC_CD4_prol_lnl <- fixed(10717.0)
    label("half-saturation constant MDC_CD4_prol (cells/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_MDC_CD8_prol_lnl <- fixed(4400.0)
    label("half-saturation constant MDC_CD8_prol (cells/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_Tfh_B_lnl <- fixed(220836.0)
    label("half-saturation constant Tfh_B (cells/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_V_IDC_migr_lnl <- fixed(1.115765829E9)
    label("half-saturation constant V_IDC_migr (copies/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    s_V_IFN_prod_lnl <- fixed(7896730.0)
    label("half-saturation constant V_IFN_prod (copies/mL)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    t_IDC_lnl <- fixed(0.627)
    label("migration delay time for IDC (day) (day)")   # lung lymph node; Table S1 / SBML Lymph_nodes_lungs_comp
    # ---- Upper-airway lymph node ----
    B_0_lnua <- fixed(33000.0)
    label("baseline/initial count B_0 (cells/mL)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    CD8_0_lnua <- fixed(16000.0)
    label("baseline/initial count CD8_0 (cells/mL)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    a_B_P_lnua <- fixed(5.298)
    label("transition/activation rate B to P (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    a_CD8_CTL_lnua <- fixed(17.64)
    label("transition/activation rate CD8 to CTL (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    d_B_lnua <- fixed(0.008)
    label("degradation/death rate of B (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    d_CD8_lnua <- fixed(0.008)
    label("degradation/death rate of CD8 (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    d_CTL_lnua <- fixed(0.05)
    label("degradation/death rate of CTL (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    d_Ig_lnua <- fixed(0.025)
    label("degradation/death rate of Ig (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    d_MDC_lnua <- fixed(0.5)
    label("degradation/death rate of MDC (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    d_P_lnua <- fixed(0.2)
    label("degradation/death rate of P (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    m_IDC_ln_lnua <- fixed(0.26)
    label("migration rate IDC_ln (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    p_B_lnua <- fixed(4.782)
    label("proliferation/recruitment rate of B (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    p_CD8_lnua <- fixed(11.37)
    label("proliferation/recruitment rate of CD8 (1/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    r_Ig_lnua <- fixed(3.0E-5)
    label("r_Ig (ug/cells/day)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    s_MDC_B_diff_lnua <- fixed(7366940.0)
    label("half-saturation constant MDC_B_diff (cells/mL)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    s_MDC_B_prol_lnua <- fixed(7245592.0)
    label("half-saturation constant MDC_B_prol (cells/mL)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    s_MDC_CD8_diff_lnua <- fixed(8849339.0)
    label("half-saturation constant MDC_CD8_diff (cells/mL)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    s_MDC_CD8_prol_lnua <- fixed(7083024.0)
    label("half-saturation constant MDC_CD8_prol (cells/mL)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    s_V_IDC_migr_lnua <- fixed(5000000.0)
    label("half-saturation constant V_IDC_migr (copies/mL)")   # UA lymph node; Table S1 / SBML Lymph_nodes_upper_airways_comp
    # ---- Upper airways ----
    EP_0_ua <- fixed(5500000.0)
    label("baseline/initial count EP_0 (cells/mL)")   # upper airways; Table S1 / SBML Upper_airways_comp
    IDC_0_ua <- fixed(2500000.0)
    label("baseline/initial count IDC_0 (cells/mL)")   # upper airways; Table S1 / SBML Upper_airways_comp
    a_EPe_EPi_ua <- fixed(1.52)
    label("transition/activation rate EPe to EPi (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    d_CTL_ua <- fixed(0.05)
    label("degradation/death rate of CTL (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    d_EP_ua <- fixed(0.88)
    label("degradation/death rate of EP (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    d_EP_i_ua <- fixed(0.359)
    label("degradation/death rate of EP_i (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    d_IDC_ua <- fixed(0.13)
    label("degradation/death rate of IDC (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    d_V_ua <- fixed(0.5)
    label("degradation/death rate of V (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    e_EPi_CTL_ua <- fixed(0.001)
    label("elimination rate of EPi by CTL (mL/cells/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    e_V_Ig_ua <- fixed(0.619)
    label("elimination rate of V by Ig (mL/ug/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    i_V_EP_ua <- fixed(1.29E-7)
    label("infection rate of epithelial cells by virus (mL/copies/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    m_CTL_ua_ua <- fixed(0.0126)
    label("migration rate CTL_ua (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    p_IDC_ua <- fixed(0.18)
    label("proliferation/recruitment rate of IDC (1/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    r_V_EPi_ua <- fixed(10.0)
    label("production rate of V by EPi (copies/cells/day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    s_V_IDC_recr_ua <- fixed(7639644.0)
    label("half-saturation constant V_IDC_recr (copies/mL)")   # upper airways; Table S1 / SBML Upper_airways_comp
    t_CTL_ua <- fixed(0.5)
    label("migration delay time for CTL (day) (day)")   # upper airways; Table S1 / SBML Upper_airways_comp
    V0_ua <- fixed(1000)
    label("baseline/initial count V0 (copies/mL)")   # upper airways; Table S2 (initial value) / SBML Upper_airways_comp
  })
  model({
  EP_ua(0) <- EP_0_ua
  V_ua(0) <- V0_ua
  IDC_ua(0) <- IDC_0_ua
  Bn_lnua(0) <- B_0_lnua
  Tn_lnua(0) <- CD8_0_lnua
  EP_lung(0) <- EP_0_l
  IDC_lung(0) <- IDC_0_l
  Mr_lung(0) <- M_0_l
  Bn_ln(0) <- B_0_lnl
  Hn_ln(0) <- CD4_0_lnl
  Tn_ln(0) <- CD8_0_lnl

    # ---- ODEs (File S1; flattened from the deposited SBML, File S4) ----
    d/dt(EP_ua) <- - (d_EP_ua * EP_ua) - ((i_V_EP_ua * V_ua) * EP_ua) + (d_EP_ua * EP_0_ua)
    d/dt(EPe_ua) <- + ((i_V_EP_ua * V_ua) * EP_ua) - (a_EPe_EPi_ua * EPe_ua)
    d/dt(EPi_ua) <- + (a_EPe_EPi_ua * EPe_ua) - (d_EP_i_ua * EPi_ua) - ((e_EPi_CTL_ua * EPi_ua) * CTL_ua)
    d/dt(V_ua) <- - (m_V_lungs_l * V_ua) - (d_V_ua * V_ua) - ((e_V_Ig_ua * V_ua) * Ig_lnua) + (r_V_EPi_ua * EPi_ua)
    d/dt(IDC_ua) <- - ((m_IDC_ln_lnua * IDC_ua) * (V_ua / (V_ua + s_V_IDC_migr_lnua))) - (d_IDC_ua * IDC_ua) + ((p_IDC_ua * IDC_ua) * (V_ua / (V_ua + s_V_IDC_recr_ua))) + (d_IDC_ua * IDC_0_ua)
    d/dt(CTL_ua) <- - (d_CTL_ua * CTL_ua) + (m_CTL_ua_ua * delay(CTL_lnua, t_CTL_ua))
    d/dt(Bn_lnua) <- - (d_B_lnua * Bn_lnua) - ((a_B_P_lnua * Bn_lnua) * (MDC_lnua / (MDC_lnua + s_MDC_B_diff_lnua))) + ((p_B_lnua * Bn_lnua) * (MDC_lnua / (MDC_lnua + s_MDC_B_prol_lnua))) + (d_B_lnua * B_0_lnua)
    d/dt(Tn_lnua) <- - (d_CD8_lnua * Tn_lnua) - ((a_CD8_CTL_lnua * Tn_lnua) * (MDC_lnua / (MDC_lnua + s_MDC_CD8_diff_lnua))) + ((p_CD8_lnua * Tn_lnua) * (MDC_lnua / (MDC_lnua + s_MDC_CD8_prol_lnua))) + (d_CD8_lnua * CD8_0_lnua)
    d/dt(CTL_lnua) <- + ((a_CD8_CTL_lnua * Tn_lnua) * (MDC_lnua / (MDC_lnua + s_MDC_CD8_diff_lnua))) - (d_CTL_lnua * CTL_lnua)
    d/dt(MDC_lnua) <- + ((m_IDC_ln_lnua * IDC_ua) * (V_ua / (V_ua + s_V_IDC_migr_lnua))) - (d_MDC_lnua * MDC_lnua)
    d/dt(P_lnua) <- + ((a_B_P_lnua * Bn_lnua) * (MDC_lnua / (MDC_lnua + s_MDC_B_diff_lnua))) - (d_P_lnua * P_lnua)
    d/dt(Ig_lnua) <- - (d_Ig_lnua * Ig_lnua) + (r_Ig_lnua * P_lnua)
    d/dt(EP_lung) <- - (d_EP_l * EP_lung) - (((i_V_EP_l * EP_lung) * V_lung) * (s_IFN_EP_inf_l / (s_IFN_EP_inf_l + IFNg_ln))) + (d_EP_l * EP_0_l)
    d/dt(EPe_lung) <- + (((i_V_EP_l * EP_lung) * V_lung) * (s_IFN_EP_inf_l / (s_IFN_EP_inf_l + IFNg_ln))) - (a_EPe_EPi_l * EPe_lung)
    d/dt(EPi_lung) <- - (d_EP_i_l * EPi_lung) - (((e_EPi_CTL_l * EPi_lung) * CTL_lung) * (s_IL6_EPi_elim_l / (s_IL6_EPi_elim_l + IL6_ln))) + (a_EPe_EPi_l * EPe_lung)
    d/dt(V_lung) <- + (m_V_lungs_l * V_ua) - (V_lung * d_V_l) - ((((e_V_IgG_l * V_lung) * IgG_ln) + ((e_V_IgA_l * V_lung) * IgA_ln)) + ((e_V_IgM_l * V_lung) * IgM_ln)) + (r_V_EPi_l * EPi_lung)
    d/dt(IDC_lung) <- - (d_IDC_l * IDC_lung) + ((p_IDC_l * IDC_lung) * (V_lung / (V_lung + s_V_IDC_recr_l))) + (d_IDC_l * IDC_0_l) - ((m_IDC_ln_lnl * delay(IDC_lung, t_IDC_lnl)) * (delay(V_lung, t_IDC_lnl) / (delay(V_lung, t_IDC_lnl) + s_V_IDC_migr_lnl)))
    d/dt(Mr_lung) <- + (a_Ma_Mr_l * Ma_lung) - (((a_Mr_Ma_l * Mr_lung) * (IFNg_ln / (IFNg_ln + s_IFN_Mr_act_l))) * (V_lung / (V_lung + s_V_Mr_act_l))) - (Mr_lung * d_Mr_l) + (p_Mr_l * Ma_lung) + (M_0_l * d_Mr_l)
    d/dt(Ma_lung) <- - (a_Ma_Mr_l * Ma_lung) - (d_Ma_l * Ma_lung) + (((a_Mr_Ma_l * Mr_lung) * (IFNg_ln / (IFNg_ln + s_IFN_Mr_act_l))) * (V_lung / (V_lung + s_V_Mr_act_l)))
    d/dt(CTL_lung) <- - (d_CTL_l * CTL_lung) + (m_CTL_lungs_l * delay(CTL_ln, t_CTL_l))
    d/dt(Bn_ln) <- - (d_B_lnl * Bn_ln) - ((a_B_P_lnl * Bn_ln) * (Tfh_ln / (Tfh_ln + s_Tfh_B_lnl))) + (((p_B_lnl * Bn_ln) * (MDC_ln / (MDC_ln + s_MDC_B_prol_lnl))) * (Tfh_ln / (Tfh_ln + s_Tfh_B_lnl))) + (d_B_lnl * B_0_lnl)
    d/dt(Hn_ln) <- - (d_T_lnl * Hn_ln) - ((a_CD4_Th1_lnl * Hn_ln) * (IL12_ln / (IL12_ln + s_IL12_CD4_diff_lnl))) - ((a_CD4_Tfh_lnl * Hn_ln) * (IL6_ln / (IL6_ln + s_IL6_CD4_diff_lnl))) + (((p_CD4_lnl * Hn_ln) * (MDC_ln / (MDC_ln + s_MDC_CD4_prol_lnl))) * (s_IL6_T_prol_lnl / (IL6_ln + s_IL6_T_prol_lnl))) + (d_T_lnl * CD4_0_lnl)
    d/dt(Tn_ln) <- - (d_T_lnl * Tn_ln) - ((a_CD8_CTL_lnl * Tn_ln) * (IL2_ln / (IL2_ln + s_IL2_T_diff_lnl))) + ((((p_CD8_lnl * Tn_ln) * (MDC_ln / (MDC_ln + s_MDC_CD8_prol_lnl))) * (s_IL6_T_prol_lnl / (IL6_ln + s_IL6_T_prol_lnl))) * (IL2_ln / (IL2_ln + s_IL2_T_prol_lnl))) + (d_T_lnl * CD8_0_lnl)
    d/dt(CTL_ln) <- + ((a_CD8_CTL_lnl * Tn_ln) * (IL2_ln / (IL2_ln + s_IL2_T_diff_lnl))) - (d_CTL_lnl * CTL_ln)
    d/dt(Th1_ln) <- + ((a_CD4_Th1_lnl * Hn_ln) * (IL12_ln / (IL12_ln + s_IL12_CD4_diff_lnl))) - (d_Th1_lnl * Th1_ln)
    d/dt(Tfh_ln) <- + ((a_CD4_Tfh_lnl * Hn_ln) * (IL6_ln / (IL6_ln + s_IL6_CD4_diff_lnl))) - (d_Tfh_lnl * Tfh_ln)
    d/dt(P_ln) <- + ((a_B_P_lnl * Bn_ln) * (Tfh_ln / (Tfh_ln + s_Tfh_B_lnl))) - (d_P_lnl * P_ln)
    d/dt(MDC_ln) <- + ((m_IDC_ln_lnl * delay(IDC_lung, t_IDC_lnl)) * (delay(V_lung, t_IDC_lnl) / (delay(V_lung, t_IDC_lnl) + s_V_IDC_migr_lnl))) - (d_MDC_lnl * MDC_ln)
    d/dt(IgA_ln) <- - (d_IgA_lnl * IgA_ln) + (r_IgA_P_lnl * P_ln)
    d/dt(IgG_ln) <- - (d_IgG_lnl * IgG_ln) + (r_IgG_P_lnl * P_ln)
    d/dt(IgM_ln) <- - (d_IgM_lnl * IgM_ln) + (r_IgM_P_lnl * P_ln)
    d/dt(IL2_ln) <- - (d_IL2_lnl * IL2_ln) + ((r_IL2_Th1_lnl * Th1_ln) + (r_IL2_Tfh_lnl * Tfh_ln))
    d/dt(IL6_ln) <- - (d_IL6_lnl * IL6_ln) + ((r_IL6_EPi_lnl * EPi_lung) + (r_IL6_Ma_lnl * Ma_lung))
    d/dt(IL12_ln) <- - (d_IL12_lnl * IL12_ln) + ((r_IL12_Ma_lnl * Ma_lung) + (r_IL12_MDC_lnl * MDC_ln))
    d/dt(IFNg_ln) <- - (d_IFN_lnl * IFNg_ln) + (((r_IFN_Th1_lnl * Th1_ln) * (V_lung / (V_lung + s_V_IFN_prod_lnl))) + ((r_IFN_CTL_lnl * CTL_ln) * (V_lung / (V_lung + s_V_IFN_prod_lnl))))

    # Derived outputs reported by Miroshnichenko 2025 (Section 3.3, Table 2).
    # Percent of lung alveolar epithelium still healthy; disease severity in
    # Table 2 is graded on this and on lung viral load and IL-6.
    healthy_epithelium_pct_lung <- 100 * EP_lung / EP_0_l
  })
}
