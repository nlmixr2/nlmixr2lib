Caruso_2020_eculizumab_qsp <- function() {
  description <- paste(
    "QSP. Quantitative systems pharmacology model of the human alternative",
    "complement pathway (AP), membrane attack complex (MAC)-mediated",
    "erythrocyte hemolysis, hematological biomarkers (hematocrit, hemoglobin,",
    "LDH), and anti-C5 inhibition by eculizumab in health and paroxysmal",
    "nocturnal hemoglobinuria (PNH). Encodes all six modules of Caruso et al.",
    "(2020): fluid-phase AP cascade, erythrocyte-surface AP activation and",
    "regulation (FH, FI, CR1, DAF, CD59, properdin, vitronectin, clusterin),",
    "Hill-type MAC hemolysis (Eq 1), in vivo complement and erythrocyte",
    "turnover (Eqs 2-3), hematological biomarkers (Eqs 4-6), and 1:1",
    "eculizumab-C5 binding with one-compartment linear eculizumab PK",
    "(reactions 224-226). Includes 95 active ODE states and 221 active",
    "reactions (3 unreachable zero-flux states from S1 Appendix omitted).",
    "Defaults to healthy human in vivo homeostasis; adjusting the module",
    "switches and regulator scaling parameters reproduces PNH type 2/3,",
    "clinical eculizumab treatment, and in vitro fluid-phase and hemolytic",
    "assays. Deterministic mechanistic model with no IIV or residual error.",
    sep = " "
  )
  reference <- paste(
    "Caruso A, Vollmer J, Machacek M, Kortvely E. Modeling the activation",
    "of the alternative complement pathway and its effects on hemolysis in",
    "health and disease. PLoS Comput Biol. 2020;16(10):e1008139.",
    "doi:10.1371/journal.pcbi.1008139. PMID: 33006965. PMCID: PMC7531836.",
    "Reactions from S1 Appendix (226 reactions); parameters from Table 1,",
    "Fig 2, Methods, and S2 Appendix (121 parameters); initial species",
    "concentrations from S2 Table; experimental assay conditions from S3",
    "Table. Extends the AP reaction network of Zewde et al. (2016) PLoS ONE",
    "11(3):e0152337.",
    sep = " "
  )
  vignette <- "Caruso_2020_eculizumab_qsp"
  dosing <- "eculizumab"
  paper_specific_parameters <- c(
    "B_init",
    "C3_init",
    "C5_init",
    "C6_init",
    "C7_init",
    "C8_init",
    "C9_init",
    "CD59_init",
    "CR1_init",
    "conc_rbc",
    "Cn_init",
    "DAF_init",
    "D_init",
    "H_LDH50",
    "H_init",
    "I_init",
    "K_C3_m_C3_H2OBb",
    "K_C3_m_C3bBb",
    "K_C3_m_C3bBbP",
    "K_C5_m_C3bBbC3b",
    "K_D_m_C3_H2OB",
    "K_D_m_C3bB",
    "K_FI_m_C3bH",
    "LDHmax",
    "MAC50",
    "MW_ecu",
    "N_h_e",
    "P_init",
    "Surface_init",
    "Vn_init",
    "ce_assay",
    "invivo_c3_scale",
    "invivo_surf_scale",
    "k_C3_cat_C3_H2OBb",
    "k_C3_cat_C3bBb",
    "k_C3_cat_C3bBbP",
    "k_C5_cat_C3bBbC3b",
    "k_D_cat_C3_H2OB",
    "k_D_cat_C3bB",
    "k_FI_cat_C3bH",
    "k_el_B",
    "k_el_Ba",
    "k_el_Bb",
    "k_el_C3",
    "k_el_C3a",
    "k_el_C3dg",
    "k_el_C5",
    "k_el_C5a",
    "k_el_C6",
    "k_el_C7",
    "k_el_C8",
    "k_el_C9",
    "k_el_Cn",
    "k_el_D",
    "k_el_H",
    "k_el_I",
    "k_el_P",
    "k_el_Vn",
    "k_el_ecu",
    "k_el_iC3b",
    "k_m_C3_H20B",
    "k_m_C3_H2OBb",
    "k_m_C3bB",
    "k_m_C3bBb",
    "k_m_C3bBbC3b",
    "k_m_C3bBbC3bC5bC6",
    "k_m_C3bBbC3bP",
    "k_m_C3bBbCR1_decay",
    "k_m_C3bBbDAF",
    "k_m_C3bBbDAF_decay",
    "k_m_C3bBbH_decay",
    "k_m_C3bBbP",
    "k_m_C3bCR1",
    "k_m_C3bH",
    "k_m_C3bP",
    "k_m_C5b",
    "k_m_C5b8",
    "k_m_C5b9",
    "k_m_CD59C5b9",
    "k_m_CnC5b7",
    "k_m_CnC5b8",
    "k_m_CnC5b9",
    "k_m_VnC5b7",
    "k_m_VnC5b8",
    "k_m_VnC5b9",
    "k_m_iC3bCR1",
    "k_m_iC3bP",
    "k_p_C3_H20",
    "k_p_C3_H20B",
    "k_p_C3bB",
    "k_p_C3bBbC3b",
    "k_p_C3bBbC3bC5bC6",
    "k_p_C3bBbDAF",
    "k_p_C3bCR1",
    "k_p_C3bH",
    "k_p_C3bH_surf",
    "k_p_C3bP",
    "k_p_C3b_surface",
    "k_p_C5b7",
    "k_p_C5b7_micelle",
    "k_p_C5b7_surface",
    "k_p_C5b8",
    "k_p_C5b9",
    "k_p_CD59C5b9",
    "k_p_CnC5b7",
    "k_p_CnC5b8",
    "k_p_CnC5b9",
    "k_p_VnC5b7",
    "k_p_VnC5b8",
    "k_p_VnC5b9",
    "k_p_fC3b",
    "k_p_hC3b",
    "k_p_iC3bCR1",
    "k_p_iC3bP",
    "k_pr_B",
    "k_pr_C3",
    "k_pr_C5",
    "k_pr_C6",
    "k_pr_C7",
    "k_pr_C8",
    "k_pr_C9",
    "k_pr_CD59",
    "k_pr_CR1",
    "k_pr_Cn",
    "k_pr_D",
    "k_pr_DAF",
    "k_pr_H",
    "k_pr_I",
    "k_pr_P",
    "k_pr_Vn",
    "k_pr_surface",
    "scale_cd59",
    "scale_cr1",
    "scale_daf",
    "serum_frac",
    "use_ecu",
    "use_surface",
    "use_turnover",
    "t_hemolysis"
  )
  units <- list(time = "s", dosing = "mg", concentration = "M")

  # All 95 active biochemical species of the alternative complement pathway
  # and eculizumab-C5 target engagement (S1 Appendix). Three unreachable
  # zero-flux legacy states from S1 Appendix (C3bBP_host, C3bBbC3bPC5_host,
  # C3bBbC3bC5_host; reactions 45, 50, 186, 189, 190) are omitted.
  paper_specific_compartments <- c(
    "eculizumab",
    "eculizumab_C5",
    "C3",
    "C5",
    "C6",
    "C7",
    "C8",
    "C9",
    "B",
    "D",
    "I",
    "P",
    "H",
    "Vn",
    "Cn",
    "CR1",
    "DAF",
    "CD59",
    "Surface_host",
    "MAC_host",
    "Ba",
    "Bb",
    "C3a",
    "C5a",
    "C5b",
    "C3_H2O_fluid",
    "C3_H2OB_fluid",
    "C3_H2OBb_fluid",
    "C3_H2OBbH_fluid",
    "C3_H2OCR1_fluid",
    "C3_H2OH_fluid",
    "C3b_fluid",
    "C3b_host",
    "C3bB_fluid",
    "C3bB_host",
    "C3bBb_fluid",
    "C3bBb_host",
    "C3bBbC3b_host",
    "C3bBbC3bC5b_host",
    "C3bBbC3bC5bC6_host",
    "C3bBbC3bCR1_host",
    "C3bBbC3bDAF_host",
    "C3bBbC3bH_host",
    "C3bBbC3bP_host",
    "C3bBbC3bPC5b_host",
    "C3bBbC3bPC5bC6_host",
    "C3bBbCR1_fluid",
    "C3bBbCR1_host",
    "C3bBbDAF_host",
    "C3bBbH_fluid",
    "C3bBbH_host",
    "C3bBbP_host",
    "C3bCR1_fluid",
    "C3bCR1_host",
    "C3bH_fluid",
    "C3bH_host",
    "C3dg_fluid",
    "C3dg_host",
    "C5b7_host",
    "C5b7_micelle",
    "C5b8_fluid",
    "C5b8_host",
    "C5b9_1_fluid",
    "C5b9_1_host",
    "C5b9_10_host",
    "C5b9_11_host",
    "C5b9_12_host",
    "C5b9_13_host",
    "C5b9_14_host",
    "C5b9_15_host",
    "C5b9_16_host",
    "C5b9_17_host",
    "C5b9_2_host",
    "C5b9_3_host",
    "C5b9_4_host",
    "C5b9_5_host",
    "C5b9_6_host",
    "C5b9_7_host",
    "C5b9_8_host",
    "C5b9_9_host",
    "CD59C5b9_1_host",
    "CnC5b7_fluid",
    "CnC5b8_fluid",
    "CnC5b9_1_fluid",
    "VnC5b7_fluid",
    "VnC5b8_fluid",
    "VnC5b9_1_fluid",
    "hC5b7_fluid",
    "iC3b_fluid",
    "iC3b_host",
    "iC3bCR1_fluid",
    "iC3bCR1_host",
    "iC3bP_host",
    "nfC3b",
    "nhC3b"
  )

  compartmentData <- list(
    eculizumab = list(
      analyte = "eculizumab (free anti-C5 monoclonal antibody)",
      units = "M",
      specimen = "serum",
      verified = TRUE
    ),
    eculizumab_C5 = list(analyte = "eculizumab-C5 complex", units = "M", specimen = "serum", verified = TRUE),
    C3 = list(analyte = "fluid-phase complement C3", units = "M", specimen = "serum", verified = TRUE),
    C5 = list(analyte = "fluid-phase complement C5", units = "M", specimen = "serum", verified = TRUE),
    C6 = list(analyte = "fluid-phase complement C6", units = "M", specimen = "serum", verified = TRUE),
    C7 = list(analyte = "fluid-phase complement C7", units = "M", specimen = "serum", verified = TRUE),
    C8 = list(analyte = "fluid-phase complement C8", units = "M", specimen = "serum", verified = TRUE),
    C9 = list(analyte = "fluid-phase complement C9", units = "M", specimen = "serum", verified = TRUE),
    B = list(analyte = "fluid-phase complement B", units = "M", specimen = "serum", verified = TRUE),
    D = list(analyte = "fluid-phase complement D", units = "M", specimen = "serum", verified = TRUE),
    I = list(analyte = "fluid-phase complement I", units = "M", specimen = "serum", verified = TRUE),
    P = list(analyte = "fluid-phase complement P", units = "M", specimen = "serum", verified = TRUE),
    H = list(analyte = "fluid-phase complement H", units = "M", specimen = "serum", verified = TRUE),
    Vn = list(analyte = "fluid-phase complement Vn", units = "M", specimen = "serum", verified = TRUE),
    Cn = list(analyte = "fluid-phase complement Cn", units = "M", specimen = "serum", verified = TRUE),
    CR1 = list(analyte = "erythrocyte membrane-bound CR1", units = "M", specimen = "blood cell", verified = TRUE),
    DAF = list(analyte = "erythrocyte membrane-bound DAF", units = "M", specimen = "blood cell", verified = TRUE),
    CD59 = list(analyte = "erythrocyte membrane-bound CD59", units = "M", specimen = "blood cell", verified = TRUE),
    Surface_host = list(
      analyte = "free erythrocyte membrane C3b binding sites",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    MAC_host = list(analyte = "erythrocyte membrane-bound MAC", units = "M", specimen = "blood cell", verified = TRUE),
    Ba = list(analyte = "fluid-phase complement Ba", units = "M", specimen = "serum", verified = TRUE),
    Bb = list(analyte = "fluid-phase complement Bb", units = "M", specimen = "serum", verified = TRUE),
    C3a = list(analyte = "fluid-phase complement C3a", units = "M", specimen = "serum", verified = TRUE),
    C5a = list(analyte = "fluid-phase complement C5a", units = "M", specimen = "serum", verified = TRUE),
    C5b = list(analyte = "fluid-phase complement C5b", units = "M", specimen = "serum", verified = TRUE),
    C3_H2O_fluid = list(analyte = "fluid-phase complement C3(H2O)", units = "M", specimen = "serum", verified = TRUE),
    C3_H2OB_fluid = list(analyte = "fluid-phase complement C3(H2O)B", units = "M", specimen = "serum", verified = TRUE),
    C3_H2OBb_fluid = list(
      analyte = "fluid-phase complement C3(H2O)Bb",
      units = "M",
      specimen = "serum",
      verified = TRUE
    ),
    C3_H2OBbH_fluid = list(
      analyte = "fluid-phase complement C3(H2O)BbH",
      units = "M",
      specimen = "serum",
      verified = TRUE
    ),
    C3_H2OCR1_fluid = list(
      analyte = "fluid-phase complement C3(H2O)CR1",
      units = "M",
      specimen = "serum",
      verified = TRUE
    ),
    C3_H2OH_fluid = list(analyte = "fluid-phase complement C3(H2O)H", units = "M", specimen = "serum", verified = TRUE),
    C3b_fluid = list(analyte = "fluid-phase complement C3b", units = "M", specimen = "serum", verified = TRUE),
    C3b_host = list(analyte = "erythrocyte membrane-bound C3b", units = "M", specimen = "blood cell", verified = TRUE),
    C3bB_fluid = list(analyte = "fluid-phase complement C3bB", units = "M", specimen = "serum", verified = TRUE),
    C3bB_host = list(
      analyte = "erythrocyte membrane-bound C3bB",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bBb_fluid = list(analyte = "fluid-phase complement C3bBb", units = "M", specimen = "serum", verified = TRUE),
    C3bBb_host = list(
      analyte = "erythrocyte membrane-bound C3bBb",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bBbC3b_host = list(
      analyte = "erythrocyte membrane-bound C3bBbC3b",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bBbC3bC5b_host = list(
      analyte = "erythrocyte membrane-bound C3bBbC3bC5b",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bBbC3bC5bC6_host = list(
      analyte = "erythrocyte membrane-bound C3bBbC3bC5bC6",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bBbC3bCR1_host = list(
      analyte = "erythrocyte membrane-bound C3bBbC3bCR1",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bBbC3bDAF_host = list(
      analyte = "erythrocyte membrane-bound C3bBbC3bDAF",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bBbC3bH_host = list(
      analyte = "erythrocyte membrane-bound C3bBbC3bH",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bBbC3bP_host = list(
      analyte = "erythrocyte membrane-bound C3bBbC3bP",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bBbC3bPC5b_host = list(
      analyte = "erythrocyte membrane-bound C3bBbC3bPC5b",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bBbC3bPC5bC6_host = list(
      analyte = "erythrocyte membrane-bound C3bBbC3bPC5bC6",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bBbCR1_fluid = list(
      analyte = "fluid-phase complement C3bBbCR1",
      units = "M",
      specimen = "serum",
      verified = TRUE
    ),
    C3bBbCR1_host = list(
      analyte = "erythrocyte membrane-bound C3bBbCR1",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bBbDAF_host = list(
      analyte = "erythrocyte membrane-bound C3bBbDAF",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bBbH_fluid = list(analyte = "fluid-phase complement C3bBbH", units = "M", specimen = "serum", verified = TRUE),
    C3bBbH_host = list(
      analyte = "erythrocyte membrane-bound C3bBbH",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bBbP_host = list(
      analyte = "erythrocyte membrane-bound C3bBbP",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bCR1_fluid = list(analyte = "fluid-phase complement C3bCR1", units = "M", specimen = "serum", verified = TRUE),
    C3bCR1_host = list(
      analyte = "erythrocyte membrane-bound C3bCR1",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3bH_fluid = list(analyte = "fluid-phase complement C3bH", units = "M", specimen = "serum", verified = TRUE),
    C3bH_host = list(
      analyte = "erythrocyte membrane-bound C3bH",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C3dg_fluid = list(analyte = "fluid-phase complement C3dg", units = "M", specimen = "serum", verified = TRUE),
    C3dg_host = list(
      analyte = "erythrocyte membrane-bound C3dg",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b7_host = list(
      analyte = "erythrocyte membrane-bound C5b7",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b7_micelle = list(
      analyte = "fluid-phase complement C5b7 micelle",
      units = "M",
      specimen = "serum",
      verified = TRUE
    ),
    C5b8_fluid = list(analyte = "fluid-phase complement C5b8", units = "M", specimen = "serum", verified = TRUE),
    C5b8_host = list(
      analyte = "erythrocyte membrane-bound C5b8",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_1_fluid = list(analyte = "fluid-phase complement C5b9_1", units = "M", specimen = "serum", verified = TRUE),
    C5b9_1_host = list(
      analyte = "erythrocyte membrane-bound C5b9_1",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_10_host = list(
      analyte = "erythrocyte membrane-bound C5b9_10",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_11_host = list(
      analyte = "erythrocyte membrane-bound C5b9_11",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_12_host = list(
      analyte = "erythrocyte membrane-bound C5b9_12",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_13_host = list(
      analyte = "erythrocyte membrane-bound C5b9_13",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_14_host = list(
      analyte = "erythrocyte membrane-bound C5b9_14",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_15_host = list(
      analyte = "erythrocyte membrane-bound C5b9_15",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_16_host = list(
      analyte = "erythrocyte membrane-bound C5b9_16",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_17_host = list(
      analyte = "erythrocyte membrane-bound C5b9_17",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_2_host = list(
      analyte = "erythrocyte membrane-bound C5b9_2",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_3_host = list(
      analyte = "erythrocyte membrane-bound C5b9_3",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_4_host = list(
      analyte = "erythrocyte membrane-bound C5b9_4",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_5_host = list(
      analyte = "erythrocyte membrane-bound C5b9_5",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_6_host = list(
      analyte = "erythrocyte membrane-bound C5b9_6",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_7_host = list(
      analyte = "erythrocyte membrane-bound C5b9_7",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_8_host = list(
      analyte = "erythrocyte membrane-bound C5b9_8",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    C5b9_9_host = list(
      analyte = "erythrocyte membrane-bound C5b9_9",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    CD59C5b9_1_host = list(
      analyte = "erythrocyte membrane-bound CD59C5b9_1",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    CnC5b7_fluid = list(analyte = "fluid-phase complement CnC5b7", units = "M", specimen = "serum", verified = TRUE),
    CnC5b8_fluid = list(analyte = "fluid-phase complement CnC5b8", units = "M", specimen = "serum", verified = TRUE),
    CnC5b9_1_fluid = list(
      analyte = "fluid-phase complement CnC5b9_1",
      units = "M",
      specimen = "serum",
      verified = TRUE
    ),
    VnC5b7_fluid = list(analyte = "fluid-phase complement VnC5b7", units = "M", specimen = "serum", verified = TRUE),
    VnC5b8_fluid = list(analyte = "fluid-phase complement VnC5b8", units = "M", specimen = "serum", verified = TRUE),
    VnC5b9_1_fluid = list(
      analyte = "fluid-phase complement VnC5b9_1",
      units = "M",
      specimen = "serum",
      verified = TRUE
    ),
    hC5b7_fluid = list(analyte = "fluid-phase complement hC5b7", units = "M", specimen = "serum", verified = TRUE),
    iC3b_fluid = list(analyte = "fluid-phase complement iC3b", units = "M", specimen = "serum", verified = TRUE),
    iC3b_host = list(
      analyte = "erythrocyte membrane-bound iC3b",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    iC3bCR1_fluid = list(analyte = "fluid-phase complement iC3bCR1", units = "M", specimen = "serum", verified = TRUE),
    iC3bCR1_host = list(
      analyte = "erythrocyte membrane-bound iC3bCR1",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    iC3bP_host = list(
      analyte = "erythrocyte membrane-bound iC3bP",
      units = "M",
      specimen = "blood cell",
      verified = TRUE
    ),
    nfC3b = list(analyte = "fluid-phase complement nfC3b", units = "M", specimen = "serum", verified = TRUE),
    nhC3b = list(analyte = "fluid-phase complement nhC3b", units = "M", specimen = "serum", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 15L,
    age_range = "not reported (physiological reference adult, 70 kg, 3 L plasma volume)",
    weight_median = "70 kg (S4 Table footnote a; S4 Appendix allometric scaling)",
    disease_state = "Healthy humans and paroxysmal nocturnal hemoglobinuria (PNH type 2 and type 3); also validated against in vitro fluid-phase human serum assays and human/rabbit erythrocyte hemolysis assays (S1 Table).",
    dose_range = "In vivo clinical PNH regimen: eculizumab 600 mg IV QW for 4 weeks, then 900 mg IV Q2W from week 5 (Choi et al. 2017; Fig 6B). In vitro titration: 0.01-3 uM eculizumab (Harder et al. 2017; Fig 6A).",
    regions = "Multicentre literature synthesis (15 published in vitro and clinical studies, S1 Table; clinical PNH cohort from Korea, Choi et al. 2017)",
    notes = paste(
      "Deterministic QSP model calibrated to 5 in vitro hemolytic datasets",
      "(rabbit and human erythrocytes; Fig 4A-D, Fig 5A, Table 1) and",
      "independently validated against fluid-phase activation (Fig 3),",
      "rabbit titration assays (Fig 4E-F), in vitro PNH lysis inhibition",
      "(Fig 6A), healthy/PNH hematological marker ranges (Table 2), and",
      "36-month hemoglobin recovery in eculizumab-treated PNH patients",
      "(Fig 6B). No individual-level IIV or residual-error parameters were",
      "estimated.",
      sep = " "
    )
  )

  ini({
    # =========================================================================
    # Parameters from S2 Appendix (118 active of 121; V = 3.0 L serum volume
    # used only for S4 Table unit conversions, and unused Zewde-2016 constants
    # k_p_C3bBP and k_m_C5b7 are documented in the vignette Source Trace),
    # plus Hill exponent from Fig 2 caption, eculizumab Vd and MW from Methods,
    # S2 Table baseline concentrations, and experimental-condition switches.
    # Unfixed entries (14 total) are parameters fitted in Caruso 2020;
    # fixed() wraps literature, physical, derived, and condition constants.
    # =========================================================================

    # --- S2 Appendix: physiological, physical, hemolysis & LDH parameters ---
    conc_rbc <- fixed(5.00000e+12); label("Concentration of erythrocytes (cells/L)") # S2 Appendix row 2 (Physiological value)
    vcell_rbc <- fixed(9.00000e-14); label("Mean corpuscular volume (L)") # S2 Appendix row 3 (Physiological value)
    N_h_e <- fixed(2.70000e+08); label("Number of hemoglobin molecules per erythrocyte (molecules/cell)") # S2 Appendix row 4 (Physiological value)
    mw_hemoglobin <- fixed(6.45000e+04); label("Molecular weight of hemoglobin (Da)") # S2 Appendix row 5 (Physiological value)
    avogadro <- fixed(6.02000e+23); label("Avogadro constant (1/mol)") # S2 Appendix row 6 (Physical constant)
    LDHmax <- 1.49500e+03; label("Maximal LDH level (U/L)") # S2 Appendix row 7 (S1 Figure)
    H_LDH50 <- 7.94000e+00; label("Hemoglobin level at half-maximal LDH levels (g/dL)") # S2 Appendix row 8 (S1 Figure)
    rbase_ldh <- 2.96000e+02; label("Baseline LDH level (U/L)") # S2 Appendix row 9 (S1 Figure)
    MAC50 <- 1.15000e+00; label("Number of MAC/cell resulting in 50% hemolysis (1/cell)") # S2 Appendix row 10 (Fig. 2, S3 Appendix)
    k_p_C3_H20 <- fixed(8.30000e-07); label("Hydrolysis of C3(H2O) (1/s)") # S2 Appendix row 11 ([1])
    k_p_C3_H20B <- fixed(2.13000e+05); label("Association of Factor B to C3(H2O) (1/(M*s))") # S2 Appendix row 12 ([2] (Estimation))
    k_m_C3_H20B <- fixed(1.55000e-01); label("Dissociation of complex C3(H2O)B (1/s)") # S2 Appendix row 13 ([2] (Estimation))
    k_p_C3bH <- fixed(1.10000e+06); label("Association of Factor H to C3(H2O) (1/(M*s))") # S2 Appendix row 14 ([3])
    k_m_C3bH <- fixed(5.90000e-02); label("Dissociation of Factor H complexes (1/s)") # S2 Appendix row 15 ([3])
    k_p_C3bH_surf <- fixed(1.10000e+06); label("Association of Factor H to surface bound proteins (1/(M*s))") # S2 Appendix row 16 ([3])
    k_p_C3bCR1 <- fixed(4.40000e+06); label("Association of CR1 to C3b (1/(M*s))") # S2 Appendix row 17 ([3])
    k_m_C3bCR1 <- fixed(5.70000e-02); label("Dissociation of CR1 complexes (1/s)") # S2 Appendix row 18 ([3])
    k_m_C3_H2OBb <- fixed(9.00000e-03); label("Dissociation of complex C3(H2O)Bb (1/s)") # S2 Appendix row 19 ([5])
    k_m_C3bBbH_decay <- fixed(7.70000e-02); label("Decay of C3 convertase by Factor H (1/s)") # S2 Appendix row 20 ([2] (Assumption))
    k_p_fC3b <- fixed(1.20000e+04); label("Association of nfC3b and nhC3b to water (1/s)") # S2 Appendix row 21 ([6])
    k_p_C3bB <- 2.22590e+05; label("Association of Factor B to C3b (1/(M*s))") # S2 Appendix row 22 (Estimation)
    k_m_C3bB <- fixed(1.55000e-01); label("Dissociation of complex C3bB (1/s)") # S2 Appendix row 23 ([7])
    k_m_C3bBb <- fixed(7.70000e-03); label("Dissociation of complex C3bBb (1/s)") # S2 Appendix row 24 ([5])
    k_m_C3bBbCR1_decay <- fixed(7.70000e-02); label("Decay of C3 convertase by inhibitor CR1 (1/s)") # S2 Appendix row 25 ([2] (Assumption))
    k_p_C3bBbC3b <- fixed(3.50000e+06); label("Association of C3b to C3bBb (1/(M*s))") # S2 Appendix row 26 ([8] (Optimization))
    k_m_C3bBbC3b <- fixed(3.80000e-03); label("Dissociation of complex C3bBbC3b (1/s)") # S2 Appendix row 27 ([9])
    k_m_C3bBbDAF_decay <- 2.27560e-03; label("Decay of C3 convertase by inhibitor DAF (1/s)") # S2 Appendix row 28 (Estimation)
    k_p_C3b_surface <- 2.16000e+09; label("Attachment of nfC3b to erythrocyte (1/(M*s))") # S2 Appendix row 29 (Estimation)
    k_p_hC3b <- fixed(2.67000e+04); label("Attachment of nhC3b to erythrocyte (1/(M*s))") # S2 Appendix row 30 ([2] (Calculated))
    k_p_C5b7_surface <- fixed(4.20000e+08); label("Attachment of C5b7 to erythrocyte (1/(M*s))") # S2 Appendix row 31 ([2] (calculated))
    k_p_C3bBbDAF <- 2.52950e+10; label("Association of DAF to C3 convertase on erythrocyte (1/(M*s))") # S2 Appendix row 32 (Estimation)
    k_p_iC3bCR1 <- fixed(2.00000e+03); label("Association of iC3b to CR1 (1/(M*s))") # S2 Appendix row 33 ([2] (Estimation))
    k_m_iC3bCR1 <- fixed(1.00000e-02); label("Dissociation of complex iC3bCR1 (1/s)") # S2 Appendix row 34 ([2] (Estimation))
    k_m_C5b <- fixed(3.80000e-02); label("Dissociation of complex C3bBbC3bC5b (1/s)") # S2 Appendix row 35 ([10])
    k_p_C5b7 <- fixed(7.30000e+05); label("Association of C7 to C3bBbC3bC5bC6 (1/(M*s))") # S2 Appendix row 36 ([8,11,12])
    k_p_C5b8 <- fixed(1.10000e+06); label("Association of C8 to C5b7 (1/(M*s))") # S2 Appendix row 38 ([8,11,12])
    k_m_C5b8 <- fixed(9.80000e-07); label("Dissociation of complex C5b8 (1/s)") # S2 Appendix row 39 ([8,11,12])
    k_p_C5b9 <- fixed(2.80000e+06); label("Association of C9 to C5b8 (1/(M*s))") # S2 Appendix row 40 ([8,11,12])
    k_m_C5b9 <- fixed(1.00000e-06); label("Dissociation of complex C5b9 (1/s)") # S2 Appendix row 41 ([8,11,12])
    k_p_CD59C5b9 <- 6.03000e+11; label("Association of CD59 to C5b9 (1/(M*s))") # S2 Appendix row 42 (Estimation)
    k_m_CD59C5b9 <- fixed(2.00000e-04); label("Dissociation of complex CD59C5b9 (1/s)") # S2 Appendix row 43 ([2] (Assumption))
    k_p_C3bBbC3bC5bC6 <- 7.74360e+04; label("Association of C6 to C3bBbC3bC5b (1/(M*s))") # S2 Appendix row 44 (Estimation)
    k_m_C3bBbC3bC5bC6 <- fixed(9.00000e-08); label("Dissociation of complex C3bBbC3bC5bC6 (1/s)") # S2 Appendix row 45 ([8,11])
    k_p_C5b7_micelle <- fixed(6.93000e+01); label("Formation of C5b7 micelle in fluid (1/s)") # S2 Appendix row 46 ([12])
    k_p_CnC5b7 <- fixed(4.10000e+05); label("Association of Cn to C5b7 (1/(M*s))") # S2 Appendix row 47 ([2] (Estimation))
    k_m_CnC5b7 <- fixed(4.00000e-03); label("Dissociation of complex CnC5b7 (1/s)") # S2 Appendix row 48 ([2] (Estimation))
    k_p_VnC5b7 <- fixed(2.40000e+05); label("Association of Vn to C5b7 (1/(M*s))") # S2 Appendix row 49 ([8,13])
    k_m_VnC5b7 <- fixed(2.00000e-03); label("Dissociation of complex VnC5b7 (1/s)") # S2 Appendix row 50 ([2] (Assumption))
    k_p_VnC5b8 <- fixed(1.10000e+06); label("Association of C8 to VnC5b7 (1/(M*s))") # S2 Appendix row 51 ([8,11,12])
    k_m_VnC5b8 <- fixed(9.80000e-07); label("Dissociation of complex VnC5b8 (1/s)") # S2 Appendix row 52 ([2] (Assumption))
    k_p_VnC5b9 <- fixed(2.80000e+06); label("Association of C9 to VnC5b8 (1/(M*s))") # S2 Appendix row 53 ([2] (Assumption))
    k_m_VnC5b9 <- fixed(1.00000e-06); label("Dissociation of complex VnC5b9 (1/s)") # S2 Appendix row 54 ([2] (Assumption))
    k_p_CnC5b8 <- fixed(1.10000e+06); label("Association of Cn to C5b8 (1/(M*s))") # S2 Appendix row 55 ([2] (Assumption))
    k_m_CnC5b8 <- fixed(7.30000e+05); label("Dissociation of complex CnC5b8 (1/s)") # S2 Appendix row 56 ([2] (Assumption))
    k_p_CnC5b9 <- fixed(2.80000e+06); label("Association of C9 to CnC5b8 (1/(M*s))") # S2 Appendix row 57 ([2] (Assumption))
    k_m_CnC5b9 <- fixed(1.00000e-06); label("Dissociation of complex CnC5b9 (1/s)") # S2 Appendix row 58 ([2] (Assumption))
    k_D_cat_C3_H2OB <- fixed(2.10000e+00); label("Activation of complex C3(H2O)B by enzyme Factor D (1/s)") # S2 Appendix row 59 ([2] (Estimation))
    K_D_m_C3_H2OB <- fixed(1.00000e-07); label("Activation of complex C3(H2O)B by enzyme Factor D (M)") # S2 Appendix row 60 ([2] (Estimation))
    k_D_cat_C3bB <- fixed(2.10000e+00); label("Activation of complex C3bB by enzyme Factor D (1/s)") # S2 Appendix row 61 ([8] (Optimization))
    K_D_m_C3bB <- fixed(1.00000e-07); label("Activation of complex C3bB by enzyme Factor D (M)") # S2 Appendix row 62 ([8] (Optimization))
    k_C3_cat_C3_H2OBb <- fixed(1.80000e+00); label("Cleavage of C3 by C3 convertase C3(H20)Bb (1/s)") # S2 Appendix row 63 ([2] (Estimation))
    K_C3_m_C3_H2OBb <- 4.19000e-06; label("Cleavage of C3 by C3 convertase C3(H20)Bb (M)") # S2 Appendix row 64 (Estimation)
    k_C3_cat_C3bBb <- fixed(1.80000e+00); label("Cleavage of C3 by C3 convertase C3bBb (1/s)") # S2 Appendix row 65 ([5])
    K_C3_m_C3bBb <- fixed(5.90000e-06); label("Cleavage of C3 by C3 convertase C3bBb (M)") # S2 Appendix row 66 ([5])
    k_FI_cat_C3bH <- fixed(1.30000e+00); label("Cleavage of C3b by inhibitor Factor I (1/s)") # S2 Appendix row 67 ([4])
    K_FI_m_C3bH <- fixed(2.50000e-07); label("Cleavage of C3b by inhibitor Factor I (M)") # S2 Appendix row 68 ([4])
    k_C5_cat_C3bBbC3b <- fixed(3.00000e-03); label("Cleavage of C5 by C5 convertase C3bBbC3b (1/s)") # S2 Appendix row 69 ([3,14-16])
    K_C5_m_C3bBbC3b <- fixed(1.60000e-08); label("Cleavage of C5 by C5 convertase C3bBbC3b (M)") # S2 Appendix row 70 ([3,14-16])
    k_p_C3bP <- 1.23700e+08; label("Association of P to C3b on cell (1/(M*s))") # S2 Appendix row 71 (Estimation)
    k_m_C3bP <- fixed(5.00000e-04); label("Dissociation of Properdin complexes (1/s)") # S2 Appendix row 72 ([17])
    k_m_C3bBbP <- fixed(7.70000e-04); label("Dissociation of complex C3bBbP (1/s)") # S2 Appendix row 74 ([17])
    k_p_iC3bP <- fixed(3.00000e+06); label("Association of Properdin to iC3b (1/(M*s))") # S2 Appendix row 75 ([8] (Optimization))
    k_m_iC3bP <- fixed(3.80000e-04); label("Dissociation of Properdin from iC3b (1/s)") # S2 Appendix row 76 ([17])
    k_C3_cat_C3bBbP <- fixed(3.10000e+00); label("Cleavage of C3 by C3 convertase C3bBbP (1/s)") # S2 Appendix row 77 ([8] (Optimization))
    K_C3_m_C3bBbP <- fixed(1.80000e-06); label("Cleavage of C3 by C3 convertase C3bBbP (M)") # S2 Appendix row 78 ([8] (Optimization))
    k_m_C3bBbDAF <- fixed(1.20000e-03); label("Dissociation of DAF complexes on cell (1/s)") # S2 Appendix row 79 ([18])
    k_m_C3bBbC3bP <- fixed(5.70000e-04); label("Decay of C3bBbC3bP on cell (1/s)") # S2 Appendix row 80 ([17])
    k_pr_surface <- fixed(1.61000e-12); label("Production of erythrocytes surface due to physiological turnover; S2 Appendix prints M-1 s-1 typo for M/s (M/s)") # S2 Appendix row 81 (Assumption of steady-state in vivo)
    kdeath_erythrocyte <- fixed(1.34000e-07); label("Physiological turnover of erythrocytes (1/s)") # S2 Appendix row 82 (Physiological half- live of 60 days)
    t_hemolysis <- 1.33060e+06; label("Hemolysis scaling coefficient (s)") # S2 Appendix row 83 (Derived from PNH patients)
    k_el_C3 <- fixed(4.61000e-06); label("Elimination of C3 (1/s)") # S2 Appendix row 84 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_C5 <- fixed(4.48000e-06); label("Elimination of C5 (1/s)") # S2 Appendix row 85 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_C6 <- fixed(9.52000e-06); label("Elimination of C6 (1/s)") # S2 Appendix row 86 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_C7 <- fixed(1.15000e-05); label("Elimination of C7 (1/s)") # S2 Appendix row 87 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_C8 <- fixed(5.88000e-06); label("Elimination of C8 (1/s)") # S2 Appendix row 88 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_C9 <- fixed(1.67000e-05); label("Elimination of C9 (1/s)") # S2 Appendix row 89 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_D <- fixed(6.54000e-05); label("Elimination of D (1/s)") # S2 Appendix row 90 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_B <- fixed(1.13000e-05); label("Elimination of B (1/s)") # S2 Appendix row 91 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_I <- fixed(1.22000e-05); label("Elimination of I (1/s)") # S2 Appendix row 92 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_P <- fixed(2.53000e-05); label("Elimination of Properdin (1/s)") # S2 Appendix row 93 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_H <- fixed(5.69000e-06); label("Elimination of H (1/s)") # S2 Appendix row 94 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_Vn <- fixed(1.54000e-05); label("Elimination of Vn (1/s)") # S2 Appendix row 95 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_Cn <- fixed(1.54000e-05); label("Elimination of Cn (1/s)") # S2 Appendix row 96 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_iC3b <- fixed(4.89000e-06); label("Elimination of iC3b (1/s)") # S2 Appendix row 97 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_Ba <- fixed(4.65000e-05); label("Elimination of Ba (1/s)") # S2 Appendix row 98 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_Bb <- fixed(2.12000e-05); label("Elimination of Bb (1/s)") # S2 Appendix row 99 (Calculated from MW (S4 Appendix, S4 Table))
    k_el_C3a <- fixed(1.27545e-04); label("Elimination of C3a (1/s)") # S2 Appendix row 100 ([19,20])
    k_el_C5a <- fixed(1.19766e-04); label("Elimination of C5a (1/s)") # S2 Appendix row 101 ([21,22])
    k_el_C3dg <- fixed(3.81000e-05); label("Elimination of C3dg (1/s)") # S2 Appendix row 102 ([19,23])
    k_pr_C3 <- fixed(4.40000e-11); label("Production of C3 (M/s)") # S2 Appendix row 103 (Derived based on in vivo steady-state)
    k_pr_C5 <- fixed(1.66000e-12); label("Production of C5 (M/s)") # S2 Appendix row 104 (Derived based on in vivo steady-state)
    k_pr_C6 <- fixed(4.77000e-12); label("Production of C6 (M/s)") # S2 Appendix row 105 (Derived based on in vivo steady-state)
    k_pr_C7 <- fixed(5.73000e-12); label("Production of C7 (M/s)") # S2 Appendix row 106 (Derived based on in vivo steady-state)
    k_pr_C8 <- fixed(2.11000e-12); label("Production of C8 (M/s)") # S2 Appendix row 107 (Derived based on in vivo steady-state)
    k_pr_C9 <- fixed(1.49000e-11); label("Production of C9 (M/s)") # S2 Appendix row 108 (Derived based on in vivo steady-state)
    k_pr_D <- fixed(5.33000e-12); label("Production of D (M/s)") # S2 Appendix row 109 (Derived based on in vivo steady-state)
    k_pr_B <- fixed(9.00000e-11); label("Production of B (M/s)") # S2 Appendix row 110 (Derived based on in vivo steady-state)
    k_pr_P <- fixed(1.19000e-11); label("Production of P (M/s)") # S2 Appendix row 111 (Derived based on in vivo steady-state)
    k_pr_I <- fixed(4.91000e-12); label("Production of I (M/s)") # S2 Appendix row 112 (Derived based on in vivo steady-state)
    k_pr_H <- fixed(1.83000e-11); label("Production of H (M/s)") # S2 Appendix row 113 (Derived based on in vivo steady-state)
    k_pr_Vn <- fixed(9.24000e-11); label("Production of Vn (M/s)") # S2 Appendix row 114 (Derived based on in vivo steady-state)
    k_pr_Cn <- fixed(6.62000e-12); label("Production of Cn (M/s)") # S2 Appendix row 115 (Derived based on in vivo steady-state)
    k_pr_CR1 <- fixed(1.11000e-15); label("Production of CR1 (M/s)") # S2 Appendix row 116 (Derived based on in vivo steady-state)
    k_pr_DAF <- fixed(3.61000e-15); label("Production of DAF (M/s)") # S2 Appendix row 117 (Derived based on in vivo steady-state)
    k_pr_CD59 <- fixed(2.81000e-14); label("Production of CD59 (M/s)") # S2 Appendix row 118 (Derived based on in vivo steady-state)
    kon_ecu <- fixed(2.31000e-04); label("kon of eculizumab (1/(nM*s))") # S2 Appendix row 119 (Typical mAb on- rate [24,25])
    koff_ecu <- fixed(2.78000e-05); label("koff of eculizumab (1/s)") # S2 Appendix row 120 (Derived from kon and KD [26])
    k_el_ecu <- fixed(5.94000e-07); label("Elimination of eculizumab (1/s)") # S2 Appendix row 121 ([27])

    # --- Additional model parameters from Main Text (Fig 2 & Methods) ---
    hill <- 1.60; label("Hill steepness coefficient gamma for MAC-mediated hemolysis (unitless)") # Eq 1 and Fig 2 caption: gamma = 1.60
    lvc <- fixed(log(6.5)); label("Volume of distribution of eculizumab (L)") # Methods (Eculizumab PK): Vd = 6.5 L [73]
    MW_ecu <- fixed(148); label("Molecular weight of eculizumab (kDa)") # Methods (Eculizumab PK): MW = 148 kDa [73]

    # --- S2 Table: baseline / 100% human serum initial concentrations (uM) ---
    C3_init <- fixed(5.40); label("Baseline serum C3 concentration (uM)") # S2 Table
    C5_init <- fixed(0.37); label("Baseline serum C5 concentration (uM)") # S2 Table
    C6_init <- fixed(0.50); label("Baseline serum C6 concentration (uM)") # S2 Table
    C7_init <- fixed(0.50); label("Baseline serum C7 concentration (uM)") # S2 Table
    C8_init <- fixed(0.36); label("Baseline serum C8 concentration (uM)") # S2 Table
    C9_init <- fixed(0.90); label("Baseline serum C9 concentration (uM)") # S2 Table
    B_init <- fixed(2.20); label("Baseline serum Factor B concentration (uM)") # S2 Table
    D_init <- fixed(0.083); label("Baseline serum Factor D concentration (uM)") # S2 Table
    I_init <- fixed(0.40); label("Baseline serum Factor I concentration (uM)") # S2 Table
    P_init <- fixed(0.47); label("Baseline serum properdin concentration (uM)") # S2 Table
    H_init <- fixed(3.20); label("Baseline serum Factor H concentration (uM)") # S2 Table
    CR1_init <- fixed(0.0083); label("Baseline erythrocyte CR1 concentration at 5e12 cells/L (uM)") # S2 Table
    DAF_init <- fixed(0.027); label("Baseline erythrocyte DAF concentration at 5e12 cells/L (uM)") # S2 Table
    Vn_init <- fixed(6.00); label("Baseline serum vitronectin concentration (uM)") # S2 Table
    Cn_init <- fixed(0.42); label("Baseline serum clusterin concentration (uM)") # S2 Table
    CD59_init <- fixed(0.21); label("Baseline erythrocyte CD59 concentration at 5e12 cells/L (uM)") # S2 Table
    Surface_init <- fixed(12.1); label("Baseline erythrocyte C3b binding sites at 5e12 cells/L (uM)") # S2 Table

    # --- Experimental-condition and module switches (default: healthy in vivo) ---
    use_surface <- fixed(1); label("Module 2 switch for erythrocyte surface reactions, 1 = on, 0 = fluid phase only (unitless)") # Methods (Model structure)
    use_turnover <- fixed(1); label("Module 4-5 switch for in vivo protein and erythrocyte turnover, 1 = in vivo, 0 = in vitro (unitless)") # Methods (Model structure)
    use_ecu <- fixed(1); label("Eculizumab binding and PK switch, reactions 224-226, 1 = on, 0 = off (unitless)") # Methods (Eculizumab PK)
    invivo_c3_scale <- fixed(1e-2); label("In vivo scaling factor on C3 tick-over k_p_C3_H20; 1e-2 in vivo, 1 in vitro (unitless)") # Methods (Module 4 and 5): decreased 10^2-fold in vivo
    invivo_surf_scale <- fixed(1e-5); label("In vivo scaling factor on C3b surface attachment k_p_C3b_surface; 1e-5 in vivo, 1 in vitro (unitless)") # Methods (Module 4 and 5): decreased 10^5-fold in vivo
    serum_frac <- fixed(1); label("Serum fraction relative to 100% human serum; 1 in vivo (fraction)") # Methods (Rabbit/Human erythrocyte lysis, S3 Table)
    ce_assay <- fixed(5e12); label("Initial erythrocyte concentration; 5e12 in vivo, assay-specific in vitro (cells/L)") # Methods (Module 6) and S3 Table
    scale_daf <- fixed(1); label("Relative DAF synthesis and baseline expression; 1 healthy, 0.1 PNH type 2, 0 PNH type 3 (fraction)") # Methods (Alternative pathway in PNH)
    scale_cd59 <- fixed(1); label("Relative CD59 synthesis and baseline expression; 1 healthy, 0.1 PNH type 2, 0 PNH type 3 (fraction)") # Methods (Alternative pathway in PNH)
    scale_cr1 <- fixed(1); label("Relative CR1 synthesis and baseline expression; 1 human, 0 rabbit or inhibited (fraction)") # Methods (Rabbit/Human erythrocyte lysis)
  })

  model({
    # =========================================================================
    # 1. Derived volumes, erythrocyte density, hemolysis (Eq 1), and turnover
    #    rate constant (Eqs 2-3)
    # =========================================================================
    vc <- exp(lvc)
    cell_scale <- ce_assay / conc_rbc

    # In vivo erythrocyte concentration tracks Surface_host relative to
    # healthy baseline (Surface_init = 12.1 uM = 12.1e-6 M at C_e = 5e12 cells/L);
    # in vitro assays hold erythrocyte concentration at ce_assay.
    surface_pos <- max(Surface_host, 1e-30)
    ce_curr <- use_turnover * (conc_rbc * surface_pos / (Surface_init * 1e-6)) + (1 - use_turnover) * ce_assay
    mac_pos <- max(MAC_host, 0)
    MAC_per_cell <- mac_pos * avogadro / max(ce_curr, 1)

    # Eq 1: MAC-mediated percent hemolysis (Hill function)
    H_pct <- ifelse(MAC_per_cell > 0, 100 / (1 + (MAC50 / MAC_per_cell)^hill), 0)

    # Eqs 2-3: Hemolysis-driven erythrocyte & surface-complex elimination rate
    k_H <- -log(max(1 - H_pct / 100, 1e-15)) / t_hemolysis
    k_el_S <- kdeath_erythrocyte + k_H

    # =========================================================================
    # 2. Biochemical reaction rates (S1 Appendix, 221 active of 226 reactions)
    #    R1-36: fluid-phase AP; R37-111: erythrocyte-membrane AP;
    #    R112-223: in vivo synthesis and degradation; R224-226: eculizumab.
    # =========================================================================
    r_1 <- C3 * (k_p_C3_H20 * invivo_c3_scale)
    r_2 <- k_p_C3_H20B * C3_H2O_fluid * B - k_m_C3_H20B * C3_H2OB_fluid
    r_3 <- k_p_C3bH * C3_H2O_fluid * H - k_m_C3bH * C3_H2OH_fluid
    r_4 <- k_p_C3bCR1 * C3_H2O_fluid * CR1 - k_m_C3bCR1 * C3_H2OCR1_fluid
    r_5 <- k_m_C3_H2OBb * C3_H2OBb_fluid
    r_6 <- k_m_C3bBbH_decay * C3_H2OBbH_fluid
    r_7 <- k_D_cat_C3_H2OB * D * C3_H2OB_fluid / (K_D_m_C3_H2OB + C3bB_fluid + C3_H2OB_fluid + C3bB_host)
    r_8 <- k_p_C3bH * C3_H2OBb_fluid * H
    r_9 <- k_p_fC3b * nfC3b
    r_10 <- k_p_fC3b * nhC3b
    r_11 <- k_p_C3bB * C3b_fluid * B - k_m_C3bB * C3bB_fluid
    r_12 <- k_p_C3bH * C3b_fluid * H - k_m_C3bH * C3bH_fluid
    r_13 <- k_p_C3bCR1 * C3b_fluid * CR1 - k_m_C3bCR1 * C3bCR1_fluid
    r_14 <- k_m_C3bBb * C3bBb_fluid
    r_15 <- k_m_C3bBbH_decay * C3bBbH_fluid
    r_16 <- k_m_C3bBbCR1_decay * C3bBbCR1_fluid
    r_17 <- k_D_cat_C3bB * D * C3bB_fluid / (K_D_m_C3bB + C3bB_fluid + C3_H2OB_fluid + C3bB_host)
    r_18 <- k_p_C3bH * H * C3bBb_fluid
    r_19 <- k_p_C3bCR1 * CR1 * C3bBb_fluid
    r_20 <- k_C3_cat_C3_H2OBb * C3 * C3_H2OBb_fluid / (K_C3_m_C3_H2OBb + C3)
    r_21 <- k_C3_cat_C3bBb * C3 * C3bBb_fluid / (K_C3_m_C3bBb + C3)
    r_22 <- k_FI_cat_C3bH * I * C3bH_fluid / (K_FI_m_C3bH + C3bH_fluid + C3bCR1_fluid + iC3bCR1_fluid + C3bH_host + C3bCR1_host + iC3bCR1_host)
    r_23 <- k_p_iC3bCR1 * iC3b_fluid * CR1 - k_m_iC3bCR1 * iC3bCR1_fluid
    r_24 <- k_FI_cat_C3bH * I * C3bCR1_fluid / (K_FI_m_C3bH + C3bH_fluid + C3bCR1_fluid + iC3bCR1_fluid + C3bH_host + C3bCR1_host + iC3bCR1_host)
    r_25 <- k_FI_cat_C3bH * I * iC3bCR1_fluid / (K_FI_m_C3bH + C3bH_fluid + C3bCR1_fluid + iC3bCR1_fluid + C3bH_host + C3bCR1_host + iC3bCR1_host)
    r_26 <- k_p_C5b7_micelle * hC5b7_fluid
    r_27 <- k_p_C5b8 * hC5b7_fluid * C8 - k_m_C5b8 * C5b8_fluid
    r_28 <- k_p_CnC5b7 * hC5b7_fluid * Cn - k_m_CnC5b7 * CnC5b7_fluid
    r_29 <- k_p_VnC5b7 * hC5b7_fluid * Vn - k_m_VnC5b7 * VnC5b7_fluid
    r_30 <- k_p_VnC5b8 * VnC5b7_fluid * C8 - k_m_VnC5b8 * VnC5b8_fluid
    r_31 <- k_p_VnC5b9 * VnC5b8_fluid * C9 - k_m_VnC5b9 * VnC5b9_1_fluid
    r_32 <- k_p_CnC5b8 * CnC5b7_fluid * C8 - k_m_CnC5b8 * CnC5b8_fluid
    r_33 <- k_p_CnC5b9 * CnC5b8_fluid * C9 - k_m_CnC5b9 * CnC5b9_1_fluid
    r_34 <- k_p_C5b9 * C5b8_fluid * C9 - k_m_C5b9 * C5b9_1_fluid
    r_35 <- k_m_C3bH * C3bBbH_fluid
    r_36 <- k_m_C3bCR1 * C3bBbCR1_fluid
    r_37 <- use_surface * (k_p_C3bBbC3b * C3b_fluid * C3bBb_host - k_m_C3bBbC3b * C3bBbC3b_host)
    r_38 <- use_surface * (k_m_C3bBbCR1_decay * C3bBbC3bCR1_host)
    r_39 <- use_surface * (k_m_C3bBbDAF_decay * C3bBbC3bDAF_host)
    r_40 <- use_surface * (k_m_C3bBbH_decay * C3bBbC3bH_host)
    r_41 <- use_surface * ((k_p_C3b_surface * invivo_surf_scale) * nfC3b * Surface_host)
    r_42 <- use_surface * (k_m_C3bBbP * C3bBbP_host)
    r_43 <- use_surface * (k_C3_cat_C3bBbP * C3 * C3bBbP_host / (K_C3_m_C3bBbP + C3))
    r_44 <- use_surface * (k_p_C3bBbC3b * C3bBbP_host * nhC3b)
    r_46 <- use_surface * (k_p_C3bP * C3bBb_host * P)
    r_47 <- use_surface * (k_p_C3bBbC3b * C3bBbP_host * C3b_fluid)
    r_48 <- use_surface * (k_p_iC3bP * iC3b_host * P - k_m_iC3bP * iC3bP_host)
    r_49 <- use_surface * (k_p_C3bP * C3bBbC3b_host * P - k_m_C3bP * C3bBbC3bP_host)
    r_51 <- use_surface * (k_m_C3bP * C3bBbC3bPC5b_host)
    r_52 <- use_surface * (k_m_C3bP * C3bBbC3bPC5bC6_host)
    r_53 <- use_surface * (k_p_C5b7 * C3bBbC3bPC5bC6_host * C7)
    r_54 <- use_surface * (k_m_C5b * C3bBbC3bPC5b_host)
    r_55 <- use_surface * (k_C5_cat_C3bBbC3b * C3bBbC3bP_host * C5 / (K_C5_m_C3bBbC3b + C5))
    r_56 <- use_surface * (k_p_C3bBbC3bC5bC6 * C3bBbC3bPC5b_host * C6 - k_m_C3bBbC3bC5bC6 * C3bBbC3bPC5bC6_host)
    r_57 <- use_surface * (k_C3_cat_C3bBb * C3 * C3bBb_host / (K_C3_m_C3bBb + C3))
    r_58 <- use_surface * (k_p_hC3b * nhC3b * Surface_host * 15.6)
    r_59 <- use_surface * (k_p_C3bBbC3b * nhC3b * C3bBb_host)
    r_60 <- use_surface * (k_p_C5b7_surface * hC5b7_fluid * Surface_host * 1.4)
    r_61 <- use_surface * (k_p_C3bCR1 * C3b_host * CR1 - k_m_C3bCR1 * C3bCR1_host)
    r_62 <- use_surface * (k_p_C3bH_surf * C3b_host * H - k_m_C3bH * C3bH_host)
    r_63 <- use_surface * (k_p_C3bB * C3b_host * B - k_m_C3bB * C3bB_host)
    r_64 <- use_surface * (k_m_C3bBbH_decay * C3bBbH_host)
    r_65 <- use_surface * (k_m_C3bBb * C3bBb_host)
    r_66 <- use_surface * (k_m_C3bBbCR1_decay * C3bBbCR1_host)
    r_67 <- use_surface * (k_m_C3bBbDAF_decay * C3bBbDAF_host)
    r_68 <- use_surface * (k_m_C3bBbC3b * C3bBbC3b_host)
    r_69 <- use_surface * (k_D_cat_C3bB * D * C3bB_host / (K_D_m_C3_H2OB + C3bB_fluid + C3_H2OB_fluid + C3bB_host))
    r_70 <- use_surface * (k_p_C3bH_surf * C3bBb_host * H)
    r_71 <- use_surface * (k_p_C3bCR1 * C3bBb_host * CR1)
    r_72 <- use_surface * (k_p_C3bBbDAF * C3bBb_host * DAF)
    r_73 <- use_surface * (k_FI_cat_C3bH * I * C3bCR1_host / (K_FI_m_C3bH + C3bH_fluid + C3bCR1_fluid + iC3bCR1_fluid + C3bH_host + C3bCR1_host + iC3bCR1_host))
    r_74 <- use_surface * (k_p_iC3bCR1 * iC3b_host * CR1 - k_m_iC3bCR1 * iC3bCR1_host)
    r_75 <- use_surface * (k_FI_cat_C3bH * I * C3bH_host / (K_FI_m_C3bH + C3bH_fluid + C3bCR1_fluid + iC3bCR1_fluid + C3bH_host + C3bCR1_host + iC3bCR1_host))
    r_76 <- use_surface * (k_FI_cat_C3bH * I * iC3bCR1_host / (K_FI_m_C3bH + C3bH_fluid + C3bCR1_fluid + iC3bCR1_fluid + C3bH_host + C3bCR1_host + iC3bCR1_host))
    r_77 <- use_surface * (k_p_C3bCR1 * C3bBbC3b_host * CR1)
    r_78 <- use_surface * (k_p_C3bBbDAF * C3bBbC3b_host * DAF)
    r_79 <- use_surface * (k_p_C3bH_surf * C3bBbC3b_host * H)
    r_80 <- use_surface * (k_m_C5b * C3bBbC3bC5b_host)
    r_81 <- use_surface * (k_p_C5b7 * C3bBbC3bC5bC6_host * C7)
    r_82 <- use_surface * (k_C5_cat_C3bBbC3b * C3bBbC3b_host * C5 / (K_C5_m_C3bBbC3b + C5))
    r_83 <- use_surface * (k_p_C3bBbC3bC5bC6 * C3bBbC3bC5b_host * C6 - k_m_C3bBbC3bC5bC6 * C3bBbC3bC5bC6_host)
    r_84 <- use_surface * (k_p_C5b8 * C5b7_host * C8)
    r_85 <- use_surface * (k_p_C5b9 * C5b8_host * C9)
    r_86 <- use_surface * (k_p_C5b9 * C5b9_1_host * C9)
    r_87 <- use_surface * (k_p_C5b9 * C5b9_2_host * C9)
    r_88 <- use_surface * (k_p_C5b9 * C5b9_3_host * C9)
    r_89 <- use_surface * (k_p_C5b9 * C5b9_4_host * C9)
    r_90 <- use_surface * (k_p_C5b9 * C5b9_5_host * C9)
    r_91 <- use_surface * (k_p_C5b9 * C5b9_6_host * C9)
    r_92 <- use_surface * (k_p_C5b9 * C5b9_7_host * C9)
    r_93 <- use_surface * (k_p_C5b9 * C5b9_8_host * C9)
    r_94 <- use_surface * (k_p_C5b9 * C5b9_9_host * C9)
    r_95 <- use_surface * (k_p_C5b9 * C5b9_10_host * C9)
    r_96 <- use_surface * (k_p_C5b9 * C5b9_11_host * C9)
    r_97 <- use_surface * (k_p_C5b9 * C5b9_12_host * C9)
    r_98 <- use_surface * (k_p_C5b9 * C5b9_13_host * C9)
    r_99 <- use_surface * (k_p_C5b9 * C5b9_14_host * C9)
    r_100 <- use_surface * (k_p_C5b9 * C5b9_15_host * C9)
    r_101 <- use_surface * (k_p_C5b9 * C5b9_16_host * C9)
    r_102 <- use_surface * (k_p_C5b9 * C5b9_17_host * C9)
    r_103 <- use_surface * (k_p_CD59C5b9 * C5b9_1_host * CD59 - k_m_CD59C5b9 * CD59C5b9_1_host)
    r_104 <- use_surface * (k_m_C3bH * C3bBbH_host)
    r_105 <- use_surface * (k_m_C3bH * C3bBbC3bH_host)
    r_106 <- use_surface * (k_m_C3bCR1 * C3bBbCR1_host)
    r_107 <- use_surface * (k_m_C3bCR1 * C3bBbC3bCR1_host)
    r_108 <- use_surface * (k_m_C3bBbDAF * C3bBbDAF_host)
    r_109 <- use_surface * (k_m_C3bBbDAF * C3bBbC3bDAF_host)
    r_110 <- use_surface * (k_m_C3bP * C3bBbP_host)
    r_111 <- use_surface * (k_m_C3bBbC3bP * C3bBbC3bP_host)
    r_112 <- use_turnover * (k_pr_surface)
    r_113 <- use_turnover * (Surface_host * k_el_S)
    r_114 <- use_turnover * (k_pr_C3)
    r_115 <- use_turnover * (k_pr_C5)
    r_116 <- use_turnover * (k_pr_C6)
    r_117 <- use_turnover * (k_pr_C7)
    r_118 <- use_turnover * (k_pr_C8)
    r_119 <- use_turnover * (k_pr_C9)
    r_120 <- use_turnover * (k_pr_B)
    r_121 <- use_turnover * (k_pr_D)
    r_122 <- use_turnover * (k_pr_P)
    r_123 <- use_turnover * (k_pr_I)
    r_124 <- use_turnover * (k_pr_H)
    r_125 <- use_turnover * (k_pr_Vn)
    r_126 <- use_turnover * (k_pr_Cn)
    r_127 <- use_turnover * (k_pr_CR1 * scale_cr1)
    r_128 <- use_turnover * (k_pr_DAF * scale_daf)
    r_129 <- use_turnover * (k_pr_CD59 * scale_cd59)
    r_130 <- use_turnover * (C3 * k_el_C3)
    r_131 <- use_turnover * (C5 * k_el_C5)
    r_132 <- use_turnover * (C6 * k_el_C6)
    r_133 <- use_turnover * (C7 * k_el_C7)
    r_134 <- use_turnover * (C8 * k_el_C8)
    r_135 <- use_turnover * (C9 * k_el_C9)
    r_136 <- use_turnover * (B * k_el_B)
    r_137 <- use_turnover * (D * k_el_D)
    r_138 <- use_turnover * (P * k_el_P)
    r_139 <- use_turnover * (I * k_el_I)
    r_140 <- use_turnover * (H * k_el_H)
    r_141 <- use_turnover * (Vn * k_el_Vn)
    r_142 <- use_turnover * (Cn * k_el_Cn)
    r_143 <- use_turnover * (CR1 * k_el_S)
    r_144 <- use_turnover * (CD59 * k_el_S)
    r_145 <- use_turnover * (DAF * k_el_S)
    r_146 <- use_turnover * (C3_H2O_fluid * k_el_C3)
    r_147 <- use_turnover * (C3_H2OB_fluid * k_el_C3)
    r_148 <- use_turnover * (C3_H2OH_fluid * k_el_C3)
    r_149 <- use_turnover * (C3_H2OCR1_fluid * k_el_S)
    r_150 <- use_turnover * (C3_H2OBb_fluid * k_el_C3)
    r_151 <- use_turnover * (C3_H2OBbH_fluid * k_el_C3)
    r_152 <- use_turnover * (C3b_fluid * k_el_C3)
    r_153 <- use_turnover * (C3bB_fluid * k_el_C3)
    r_154 <- use_turnover * (C3bH_fluid * k_el_C3)
    r_155 <- use_turnover * (C3bCR1_fluid * k_el_S)
    r_156 <- use_turnover * (C3bBb_fluid * k_el_C3)
    r_157 <- use_turnover * (C3bBbH_fluid * k_el_C3)
    r_158 <- use_turnover * (C3bBbCR1_fluid * k_el_S)
    r_159 <- use_turnover * (nfC3b * k_el_C3)
    r_160 <- use_turnover * (nhC3b * k_el_C3)
    r_161 <- use_turnover * (Ba * k_el_Ba)
    r_162 <- use_turnover * (Bb * k_el_Bb)
    r_163 <- use_turnover * (C3a * k_el_C3a)
    r_164 <- use_turnover * (C5a * k_el_C5a)
    r_165 <- use_turnover * (hC5b7_fluid * k_el_C5)
    r_166 <- use_turnover * (iC3b_fluid * k_el_iC3b)
    r_167 <- use_turnover * (iC3bCR1_fluid * k_el_S)
    r_168 <- use_turnover * (C3dg_fluid * k_el_C3dg)
    r_169 <- use_turnover * (C5b7_micelle * k_el_C5)
    r_170 <- use_turnover * (C5b8_fluid * k_el_C5)
    r_171 <- use_turnover * (CnC5b7_fluid * k_el_C5)
    r_172 <- use_turnover * (VnC5b7_fluid * k_el_C5)
    r_173 <- use_turnover * (VnC5b8_fluid * k_el_C5)
    r_174 <- use_turnover * (VnC5b9_1_fluid * k_el_C5)
    r_175 <- use_turnover * (CnC5b8_fluid * k_el_C5)
    r_176 <- use_turnover * (CnC5b9_1_fluid * k_el_C5)
    r_177 <- use_turnover * (C5b9_1_fluid * k_el_C5)
    r_178 <- use_turnover * (C3bBb_host * k_el_S)
    r_179 <- use_turnover * (C3bBbC3b_host * k_el_S)
    r_180 <- use_turnover * (C3bBbC3bCR1_host * k_el_S)
    r_181 <- use_turnover * (C3b_host * k_el_S)
    r_182 <- use_turnover * (C3bBbC3bDAF_host * k_el_S)
    r_183 <- use_turnover * (C3bBbC3bH_host * k_el_S)
    r_184 <- use_turnover * (C3bBbP_host * k_el_S)
    r_185 <- use_turnover * (C3bBbC3bP_host * k_el_S)
    r_187 <- use_turnover * (iC3b_host * k_el_S)
    r_188 <- use_turnover * (iC3bP_host * k_el_S)
    r_191 <- use_turnover * (C3bBbC3bPC5b_host * k_el_S)
    r_192 <- use_turnover * (C3bBbC3bC5b_host * k_el_S)
    r_193 <- use_turnover * (C3bBbC3bPC5bC6_host * k_el_S)
    r_194 <- use_turnover * (C3bBbC3bC5bC6_host * k_el_S)
    r_195 <- use_turnover * (C5b7_host * k_el_S)
    r_196 <- use_turnover * (C3bCR1_host * k_el_S)
    r_197 <- use_turnover * (C3bH_host * k_el_S)
    r_198 <- use_turnover * (C3bB_host * k_el_S)
    r_199 <- use_turnover * (C3bBbH_host * k_el_S)
    r_200 <- use_turnover * (C3bBbCR1_host * k_el_S)
    r_201 <- use_turnover * (C3bBbDAF_host * k_el_S)
    r_202 <- use_turnover * (iC3bCR1_host * k_el_S)
    r_203 <- use_turnover * (C3dg_host * k_el_S)
    r_204 <- use_turnover * (C5b8_host * k_el_S)
    r_205 <- use_turnover * (C5b9_1_host * k_el_S)
    r_206 <- use_turnover * (C5b9_2_host * k_el_S)
    r_207 <- use_turnover * (C5b9_3_host * k_el_S)
    r_208 <- use_turnover * (C5b9_4_host * k_el_S)
    r_209 <- use_turnover * (C5b9_5_host * k_el_S)
    r_210 <- use_turnover * (C5b9_6_host * k_el_S)
    r_211 <- use_turnover * (C5b9_7_host * k_el_S)
    r_212 <- use_turnover * (C5b9_8_host * k_el_S)
    r_213 <- use_turnover * (C5b9_9_host * k_el_S)
    r_214 <- use_turnover * (C5b9_10_host * k_el_S)
    r_215 <- use_turnover * (C5b9_11_host * k_el_S)
    r_216 <- use_turnover * (C5b9_12_host * k_el_S)
    r_217 <- use_turnover * (C5b9_13_host * k_el_S)
    r_218 <- use_turnover * (C5b9_14_host * k_el_S)
    r_219 <- use_turnover * (C5b9_15_host * k_el_S)
    r_220 <- use_turnover * (C5b9_16_host * k_el_S)
    r_221 <- use_turnover * (C5b9_17_host * k_el_S)
    r_222 <- use_turnover * (MAC_host * k_el_S)
    r_223 <- use_turnover * (CD59C5b9_1_host * k_el_S)
    r_224 <- use_ecu * (C5 * eculizumab * (kon_ecu * 1e9) - eculizumab_C5 * koff_ecu)
    r_225 <- use_ecu * (eculizumab * k_el_ecu)
    r_226 <- use_ecu * (eculizumab_C5 * k_el_ecu)

    # =========================================================================
    # 3. ODE system (95 active states, units: M = mol/L; time: s)
    # =========================================================================
    d/dt(eculizumab) <- - r_224 - r_225
    d/dt(eculizumab_C5) <- r_224 - r_226
    d/dt(C3) <- - r_1 - r_20 - r_21 - r_43 - r_57 + r_114 - r_130
    d/dt(C5) <- - r_55 - r_82 + r_115 - r_131 - r_224
    d/dt(C6) <- - r_56 - r_83 + r_116 - r_132
    d/dt(C7) <- - r_53 - r_81 + r_117 - r_133
    d/dt(C8) <- - r_27 - r_30 - r_32 - r_84 + r_118 - r_134
    d/dt(C9) <- - r_31 - r_33 - r_34 - r_85 - r_86 - r_87 - r_88 - r_89 - r_90 - r_91 - r_92 - r_93 - r_94 - r_95 - r_96 - r_97 - r_98 - r_99 - r_100 - r_101 - r_102 + r_119 - r_135
    d/dt(B) <- - r_2 - r_11 - r_63 + r_120 - r_136
    d/dt(D) <- r_121 - r_137
    d/dt(I) <- r_123 - r_139
    d/dt(P) <- r_42 - r_46 - r_48 - r_49 + r_51 + r_52 + r_110 + r_111 + r_122 - r_138
    d/dt(H) <- - r_3 + r_6 - r_8 - r_12 + r_15 - r_18 + r_22 + r_35 + r_40 - r_62 + r_64 - r_70 + r_75 - r_79 + r_104 + r_105 + r_124 - r_140
    d/dt(Vn) <- - r_29 + r_125 - r_141
    d/dt(Cn) <- - r_28 + r_126 - r_142
    d/dt(CR1) <- - r_4 - r_13 + r_16 - r_19 - r_23 + r_24 + r_25 + r_36 + r_38 - r_61 + r_66 - r_71 + r_73 - r_74 + r_76 - r_77 + r_106 + r_107 + r_127 - r_143
    d/dt(DAF) <- r_39 + r_67 - r_72 - r_78 + r_108 + r_109 + r_128 - r_145
    d/dt(CD59) <- - r_103 + r_129 - r_144
    d/dt(Surface_host) <- - r_41 - r_58 - 4 * r_60 + r_112 - r_113 + r_178 + r_179 + r_180 + r_181 + r_182 + r_183 + r_184 + r_185 + r_187 + r_188 + r_191 + r_192 + r_193 + r_194 + r_195 + r_196 + r_197 + r_198 + r_199 + r_200 + r_201 + r_202 + r_203 + r_204 + r_205 + r_206 + r_207 + r_208 + r_209 + r_210 + r_211 + r_212 + r_213 + r_214 + r_215 + r_216 + r_217 + r_218 + r_219 + r_220 + r_221 + r_222 + r_223
    d/dt(MAC_host) <- r_102 - r_222
    d/dt(Ba) <- r_7 + r_17 + r_69 - r_161
    d/dt(Bb) <- r_5 + r_6 + r_14 + r_15 + r_16 + r_38 + r_39 + r_40 + r_42 + r_64 + r_65 + r_66 + r_67 + r_68 + r_111 - r_162
    d/dt(C3a) <- r_20 + r_21 + r_43 + r_57 - r_163
    d/dt(C5a) <- r_55 + r_82 - r_164
    d/dt(C5b) <- r_54 + r_80
    d/dt(C3_H2O_fluid) <- r_1 - r_2 - r_3 - r_4 + r_5 + r_6 - r_146
    d/dt(C3_H2OB_fluid) <- r_2 - r_7 - r_147
    d/dt(C3_H2OBb_fluid) <- - r_5 + r_7 - r_8 - r_150
    d/dt(C3_H2OBbH_fluid) <- - r_6 + r_8 - r_151
    d/dt(C3_H2OCR1_fluid) <- r_4 - r_149
    d/dt(C3_H2OH_fluid) <- r_3 - r_148
    d/dt(C3b_fluid) <- r_9 + r_10 - r_11 - r_12 - r_13 + r_14 + r_15 + r_16 - r_37 + r_38 + r_39 + r_40 - r_47 + r_68 + r_111 - r_152
    d/dt(C3b_host) <- r_38 + r_39 + r_40 + r_41 + r_42 + r_58 - r_61 - r_62 - r_63 + r_64 + r_65 + r_66 + r_67 + r_68 + r_111 - r_181
    d/dt(C3bB_fluid) <- r_11 - r_17 - r_153
    d/dt(C3bB_host) <- r_63 - r_69 - r_198
    d/dt(C3bBb_fluid) <- - r_14 + r_17 - r_18 - r_19 + r_35 + r_36 - r_156
    d/dt(C3bBb_host) <- - r_37 - r_46 - r_59 - r_65 + r_69 - r_70 - r_71 - r_72 + r_104 + r_106 + r_108 + r_110 - r_178
    d/dt(C3bBbC3b_host) <- r_37 - r_49 + r_59 - r_68 - r_77 - r_78 - r_79 + r_80 + r_81 - r_82 + r_105 + r_107 + r_109 - r_179
    d/dt(C3bBbC3bC5b_host) <- r_51 - r_80 + r_82 - r_83 - r_192
    d/dt(C3bBbC3bC5bC6_host) <- r_52 - r_81 + r_83 - r_194
    d/dt(C3bBbC3bCR1_host) <- - r_38 + r_77 - r_107 - r_180
    d/dt(C3bBbC3bDAF_host) <- - r_39 + r_78 - r_109 - r_182
    d/dt(C3bBbC3bH_host) <- - r_40 + r_79 - r_105 - r_183
    d/dt(C3bBbC3bP_host) <- r_44 + r_47 + r_49 + r_53 + r_54 - r_55 - r_111 - r_185
    d/dt(C3bBbC3bPC5b_host) <- - r_51 - r_54 + r_55 - r_56 - r_191
    d/dt(C3bBbC3bPC5bC6_host) <- - r_52 - r_53 + r_56 - r_193
    d/dt(C3bBbCR1_fluid) <- - r_16 + r_19 - r_36 - r_158
    d/dt(C3bBbCR1_host) <- - r_66 + r_71 - r_106 - r_200
    d/dt(C3bBbDAF_host) <- - r_67 + r_72 - r_108 - r_201
    d/dt(C3bBbH_fluid) <- - r_15 + r_18 - r_35 - r_157
    d/dt(C3bBbH_host) <- - r_64 + r_70 - r_104 - r_199
    d/dt(C3bBbP_host) <- - r_42 - r_44 + r_46 - r_47 - r_110 - r_184
    d/dt(C3bCR1_fluid) <- r_13 - r_24 - r_155
    d/dt(C3bCR1_host) <- r_61 - r_73 - r_196
    d/dt(C3bH_fluid) <- r_12 - r_22 - r_154
    d/dt(C3bH_host) <- r_62 - r_75 - r_197
    d/dt(C3dg_fluid) <- r_25 - r_168
    d/dt(C3dg_host) <- r_76 - r_203
    d/dt(C5b7_host) <- r_60 - r_84 - r_195
    d/dt(C5b7_micelle) <- r_26 - r_169
    d/dt(C5b8_fluid) <- r_27 - r_34 - r_170
    d/dt(C5b8_host) <- r_84 - r_85 - r_204
    d/dt(C5b9_1_fluid) <- r_34 - r_177
    d/dt(C5b9_1_host) <- r_85 - r_86 - r_103 - r_205
    d/dt(C5b9_10_host) <- r_94 - r_95 - r_214
    d/dt(C5b9_11_host) <- r_95 - r_96 - r_215
    d/dt(C5b9_12_host) <- r_96 - r_97 - r_216
    d/dt(C5b9_13_host) <- r_97 - r_98 - r_217
    d/dt(C5b9_14_host) <- r_98 - r_99 - r_218
    d/dt(C5b9_15_host) <- r_99 - r_100 - r_219
    d/dt(C5b9_16_host) <- r_100 - r_101 - r_220
    d/dt(C5b9_17_host) <- r_101 - r_102 - r_221
    d/dt(C5b9_2_host) <- r_86 - r_87 - r_206
    d/dt(C5b9_3_host) <- r_87 - r_88 - r_207
    d/dt(C5b9_4_host) <- r_88 - r_89 - r_208
    d/dt(C5b9_5_host) <- r_89 - r_90 - r_209
    d/dt(C5b9_6_host) <- r_90 - r_91 - r_210
    d/dt(C5b9_7_host) <- r_91 - r_92 - r_211
    d/dt(C5b9_8_host) <- r_92 - r_93 - r_212
    d/dt(C5b9_9_host) <- r_93 - r_94 - r_213
    d/dt(CD59C5b9_1_host) <- r_103 - r_223
    d/dt(CnC5b7_fluid) <- r_28 - r_32 - r_171
    d/dt(CnC5b8_fluid) <- r_32 - r_33 - r_175
    d/dt(CnC5b9_1_fluid) <- r_33 - r_176
    d/dt(VnC5b7_fluid) <- r_29 - r_30 - r_172
    d/dt(VnC5b8_fluid) <- r_30 - r_31 - r_173
    d/dt(VnC5b9_1_fluid) <- r_31 - r_174
    d/dt(hC5b7_fluid) <- - r_26 - r_27 - r_28 - r_29 + r_53 - r_60 + r_81 - r_165
    d/dt(iC3b_fluid) <- r_22 - r_23 + r_24 - r_166
    d/dt(iC3b_host) <- - r_48 + r_73 - r_74 + r_75 - r_187
    d/dt(iC3bCR1_fluid) <- r_23 - r_25 - r_167
    d/dt(iC3bCR1_host) <- r_74 - r_76 - r_202
    d/dt(iC3bP_host) <- r_48 - r_188
    d/dt(nfC3b) <- - r_9 + r_20 + r_21 - r_41 - r_159
    d/dt(nhC3b) <- - r_10 + r_43 - r_44 + r_57 - r_58 - r_59 - r_160

    # =========================================================================
    # 4. Initial conditions (S2 Table uM -> M, scaled by serum_frac / cell_scale)
    # =========================================================================
    C3(0) <- C3_init * 1e-6 * serum_frac
    C5(0) <- C5_init * 1e-6 * serum_frac
    C6(0) <- C6_init * 1e-6 * serum_frac
    C7(0) <- C7_init * 1e-6 * serum_frac
    C8(0) <- C8_init * 1e-6 * serum_frac
    C9(0) <- C9_init * 1e-6 * serum_frac
    B(0) <- B_init * 1e-6 * serum_frac
    D(0) <- D_init * 1e-6 * serum_frac
    I(0) <- I_init * 1e-6 * serum_frac
    P(0) <- P_init * 1e-6 * serum_frac
    H(0) <- H_init * 1e-6 * serum_frac
    Vn(0) <- Vn_init * 1e-6 * serum_frac
    Cn(0) <- Cn_init * 1e-6 * serum_frac
    CR1(0) <- CR1_init * 1e-6 * cell_scale * scale_cr1 * use_surface
    DAF(0) <- DAF_init * 1e-6 * cell_scale * scale_daf * use_surface
    CD59(0) <- CD59_init * 1e-6 * cell_scale * scale_cd59 * use_surface
    Surface_host(0) <- Surface_init * 1e-6 * cell_scale * use_surface

    # =========================================================================
    # 5. Dosing unit conversion for IV eculizumab (mg -> M in Vd = vc = 6.5 L)
    #    amt [mg] * 1e-3 [g/mg] / (MW_ecu [kDa] * 1e3 [g/mol/kDa] * vc [L]) = mol/L (M)
    # =========================================================================
    f(eculizumab) <- 1e-6 / (MW_ecu * vc)

    # =========================================================================
    # 6. Observations and hematological biomarkers (Eqs 4-6)
    # =========================================================================
    Cc <- eculizumab                                      # free eculizumab concentration (M)
    Cc_uM <- eculizumab * 1e6                             # free eculizumab concentration (uM)
    C5_unbound_nM <- C5 * 1e9                                # free C5 concentration (nM)
    Hct <- ce_curr * vcell_rbc * 100                            # Eq 4: hematocrit (%)
    Ch <- ce_curr * N_h_e * mw_hemoglobin / avogadro / 10          # Eq 5: hemoglobin (g/dL; /10 converts g/L to g/dL)
    CLDH <- LDHmax / (1 + exp(Ch - H_LDH50)) + rbase_ldh       # Eq 6: lactate dehydrogenase (U/L)
  })
}
