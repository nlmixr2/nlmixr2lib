Anbari_2024_tebentafusp_qsp <- function() {
  description <- paste(
    "QSP. Quantitative systems pharmacology model of immuno-oncology (QSP-IO)",
    "for metastatic uveal melanoma treated with tebentafusp, a bispecific T",
    "cell engager bivalent for the melanocyte antigen gp100 on cancer cells and",
    "monovalent for CD3 on T cells. The Popel-lab QSP-IO platform (the T cell",
    "engager platform of Anbari 2023 with the helper T cell, MDSC and",
    "macrophage modules of Wang 2021) with a tebentafusp module. Four",
    "physiological compartments (central, peripheral, tumour, tumour-draining",
    "lymph node), APC endosomal and surface compartments, and five",
    "immunological-synapse compartments (T cell-cancer cell and T cell-APC",
    "checkpoint synapses, the macrophage-cancer cell synapse, and the",
    "gp100-tebentafusp-CD3 synapses of effector and regulatory T cells with",
    "cancer cells). Covers logistic tumour growth, naive and activated CD8+",
    "T cells, regulatory and helper CD4+ T cells, self- and neo-antigen",
    "release, uptake, processing and MHC presentation with TCR kinetic",
    "proofreading, PD-1/PD-L1/PD-L2 and CTLA-4/CD28/CD80/CD86 checkpoint",
    "binding, MDSC recruitment with arginase-I and nitric-oxide suppression,",
    "M1/M2 macrophages with CD47/SIRP-alpha control of phagocytosis, IL-2 /",
    "IL-10 / IL-12 / IFN-gamma / TGF-beta / CCL2, and the tebentafusp",
    "four-compartment PK with gp100-tebentafusp-CD3 trimer formation driving",
    "T cell-mediated cancer-cell killing. Dose tebentafusp (nmol) into",
    "q_V_C_teben. Deterministic mechanism model: virtual patients come from",
    "Latin hypercube sampling of the Supplementary Data 3 parameter",
    "distributions, not from estimated IIV, so no etas and no residual error",
    "are encoded.",
    sep = " "
  )
  reference <- paste(
    "Anbari S, Wang H, Arulraj T, Nickaeen M, Pilvankar M, Wang J, Hansel S,",
    "Popel AS. Identifying biomarkers for treatment of uveal melanoma by T cell",
    "engager using a QSP model. NPJ Syst Biol Appl. 2024;10:108.",
    "doi:10.1038/s41540-024-00434-5. Model structure and every value from",
    "Supplementary Data 1-6 (the SimBiology export of the model), with the",
    "reactions and the rule the export omits restored from the authors' MATLAB",
    "code (Mendeley Data, doi:10.17632/vfj4wrkkfs.1).",
    sep = " "
  )
  vignette <- "Anbari_2024_tebentafusp_qsp"

  # States keep the SimBiology export's compartment and species names
  # (q_<compartment>_<species>, an amount) so each one can be audited against
  # Supplementary Data 4; none is a reusable library compartment.
  paper_specific_compartments <- c(
    "q_V_C_nT0",
    "q_V_C_T0",
    "q_V_C_nT1",
    "q_V_C_T1",
    "q_V_C_teben",
    "q_V_C_Th",
    "q_V_P_nT0",
    "q_V_P_T0",
    "q_V_P_nT1",
    "q_V_P_T1",
    "q_V_P_teben",
    "q_V_P_Th",
    "q_V_T_C_x",
    "q_V_T_T1_exh",
    "q_V_T_Th_exh",
    "q_V_T_C1",
    "q_V_T_T0",
    "q_V_T_T1",
    "q_V_T_APC",
    "q_V_T_mAPC",
    "q_V_T_P0",
    "q_V_T_P1",
    "q_V_T_teben",
    "q_V_T_Th",
    "q_V_T_TGFb",
    "q_V_T_IFNg",
    "q_V_T_MDSC",
    "q_V_T_NO",
    "q_V_T_ArgI",
    "q_V_T_CCL2",
    "q_V_T_Mac_M1",
    "q_V_T_Mac_M2",
    "q_V_T_IL12",
    "q_V_T_IL10",
    "q_V_LN_nT0",
    "q_V_LN_aT0",
    "q_V_LN_T0",
    "q_V_LN_IL2",
    "q_V_LN_nT1",
    "q_V_LN_aT1",
    "q_V_LN_T1",
    "q_V_LN_APC",
    "q_V_LN_mAPC",
    "q_V_LN_teben",
    "q_V_LN_aTh",
    "q_V_LN_Th",
    "q_V_e_P0",
    "q_V_e_p0",
    "q_V_e_P1",
    "q_V_e_p1",
    "q_A_e_M1",
    "q_A_e_M1p0",
    "q_A_e_M1p1",
    "q_A_s_M1",
    "q_A_s_M1p0",
    "q_A_s_M1p1",
    "q_syn_T_C1_PD1_PDL1",
    "q_syn_T_C1_PD1_PDL2",
    "q_syn_T_C1_PD1",
    "q_syn_T_C1_PDL1",
    "q_syn_T_C1_PDL2",
    "q_syn_T_C1_CD28_CD80",
    "q_syn_T_C1_CD28_CD80_CD28",
    "q_syn_T_C1_CD28_CD86",
    "q_syn_T_C1_CD80_CTLA4",
    "q_syn_T_C1_CD80_CTLA4_CD80",
    "q_syn_T_C1_CTLA4_CD80_CTLA4",
    "q_syn_T_C1_CD80_CTLA4_CD80_CTLA4",
    "q_syn_T_C1_CD86_CTLA4",
    "q_syn_T_C1_CD86_CTLA4_CD86",
    "q_syn_T_C1_PDL1_CD80",
    "q_syn_T_C1_PDL1_CD80_CD28",
    "q_syn_T_C1_PDL1_CD80_CTLA4",
    "q_syn_T_C1_CD28",
    "q_syn_T_C1_CTLA4",
    "q_syn_T_C1_CD80",
    "q_syn_T_C1_CD80m",
    "q_syn_T_C1_CD86",
    "q_syn_T_APC_PD1_PDL1",
    "q_syn_T_APC_PD1_PDL2",
    "q_syn_T_APC_PD1",
    "q_syn_T_APC_PDL1",
    "q_syn_T_APC_PDL2",
    "q_syn_T_APC_CD28_CD80",
    "q_syn_T_APC_CD28_CD80_CD28",
    "q_syn_T_APC_CD28_CD86",
    "q_syn_T_APC_CD80_CTLA4",
    "q_syn_T_APC_CD80_CTLA4_CD80",
    "q_syn_T_APC_CTLA4_CD80_CTLA4",
    "q_syn_T_APC_CD80_CTLA4_CD80_CTLA4",
    "q_syn_T_APC_CD86_CTLA4",
    "q_syn_T_APC_CD86_CTLA4_CD86",
    "q_syn_T_APC_PDL1_CD80",
    "q_syn_T_APC_PDL1_CD80_CD28",
    "q_syn_T_APC_PDL1_CD80_CTLA4",
    "q_syn_T_APC_CD28",
    "q_syn_T_APC_CTLA4",
    "q_syn_T_APC_CD80",
    "q_syn_T_APC_CD80m",
    "q_syn_T_APC_CD86",
    "q_syn_M_C_CD47",
    "q_syn_M_C_SIRPa",
    "q_syn_M_C_CD47_SIRPa",
    "q_syn_M_C_PD1_PDL1",
    "q_syn_M_C_PD1_PDL2",
    "q_syn_M_C_PD1",
    "q_syn_M_C_PDL1",
    "q_syn_M_C_PDL2",
    "q_syn_M_C_PDL1_CD80",
    "q_syn_M_C_CD80",
    "q_syn_M_C_CD80m",
    "q_TCEsyn_T1_C1_gp100_teben",
    "q_TCEsyn_T1_C1_gp100_teben_CD3",
    "q_TCEsyn_T1_C1_CD3_teben",
    "q_TCEsyn_T1_C1_gp100",
    "q_TCEsyn_T1_C1_CD3",
    "q_TCEsyn_T0_C1_gp100_teben",
    "q_TCEsyn_T0_C1_gp100_teben_CD3",
    "q_TCEsyn_T0_C1_CD3_teben",
    "q_TCEsyn_T0_C1_gp100",
    "q_TCEsyn_T0_C1_CD3"
  )
  paper_specific_parameters <- c(
    "c1_gp100_total",
    "c_max",
    "gp100_cd3_50",
    "il12_50",
    "k_c_btreg",
    "k_cl_teben",
    "n_gp100_cd3",
    "a_cancer_cell_tcesyn",
    "vol_v_c",
    "vol_v_p",
    "k_m1p0_tcr_nonsignal",
    "k_m1p1_tcr_nonsignal",
    "unit_cell",
    "unit_day",
    "n_generations_tcr",
    "kexternalization_mhc"
  )

  units <- list(
    time = "unit_day",
    dosing = "nmol",
    concentration = "nmol/L"
  )
  dosing <- "q_V_C_teben"

  covariateData <- list()

  population <- list(
    species = "human (in silico virtual cohort)",
    n_subjects = 910L,
    disease_state = "metastatic uveal melanoma",
    dose_range = paste(
      "Tebentafusp intravenous 20 ug on day 1, 30 ug on day 8 and 68 ug weekly",
      "thereafter, the approved regimen of the phase 3 trial NCT03070392.",
      sep = " "
    ),
    notes = paste(
      "1,500 proposed virtual patients drawn by Latin hypercube sampling of the",
      "33 Supplementary Data 3 parameter distributions and grown from a small",
      "number of cancer cells to their sampled pre-treatment tumour diameter",
      "(log-normal, geometric mean 1 cm); screening on tumour diameter, blood",
      "and tumour T cell densities and the Teff:Treg ratio left 910. Parameters",
      "without a reported distribution were calibrated so that the simulated",
      "RECIST 1.1 response categories match the tebentafusp arm (n = 252) of",
      "NCT03070392. The tebentafusp PK parameters were fitted to the published",
      "plasma concentrations after a single 20 ug dose.",
      sep = " "
    )
  )

  compartmentData <- list(
    q_V_C_nT0 = list(analyte = "naive T0 cells", units = "unit_cell", specimen = "whole blood", verified = TRUE),
    q_V_C_T0 = list(analyte = "T0 cells", units = "unit_cell", specimen = "whole blood", verified = TRUE),
    q_V_C_nT1 = list(analyte = "naive T1 cells", units = "unit_cell", specimen = "whole blood", verified = TRUE),
    q_V_C_T1 = list(analyte = "T1 cells", units = "unit_cell", specimen = "whole blood", verified = TRUE),
    q_V_C_teben = list(analyte = "tebentafusp", units = "nmol", specimen = "plasma", verified = TRUE),
    q_V_C_Th = list(analyte = "Th cells", units = "unit_cell", specimen = "whole blood", verified = TRUE),
    q_V_P_nT0 = list(analyte = "naive T0 cells", units = "unit_cell", specimen = "tissue", verified = TRUE),
    q_V_P_T0 = list(analyte = "T0 cells", units = "unit_cell", specimen = "tissue", verified = TRUE),
    q_V_P_nT1 = list(analyte = "naive T1 cells", units = "unit_cell", specimen = "tissue", verified = TRUE),
    q_V_P_T1 = list(analyte = "T1 cells", units = "unit_cell", specimen = "tissue", verified = TRUE),
    q_V_P_teben = list(analyte = "tebentafusp", units = "nmol", specimen = "tissue", verified = TRUE),
    q_V_P_Th = list(analyte = "Th cells", units = "unit_cell", specimen = "tissue", verified = TRUE),
    q_V_T_C_x = list(analyte = "Dead cancer cells", units = "unit_cell", specimen = "tumor", verified = TRUE),
    q_V_T_T1_exh = list(
      analyte = "Exhausted CD8 effector T cells",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_Th_exh = list(
      analyte = "Exhausted CD4 effector T cells",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_C1 = list(analyte = "cancer cells", units = "unit_cell", specimen = "tumor", verified = TRUE),
    q_V_T_T0 = list(analyte = "T0 cells", units = "unit_cell", specimen = "tumor", verified = TRUE),
    q_V_T_T1 = list(analyte = "T1 cells", units = "unit_cell", specimen = "tumor", verified = TRUE),
    q_V_T_APC = list(
      analyte = "naive antigen presenting cells",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_mAPC = list(
      analyte = "mature antigen presenting cells",
      units = "unit_cell",
      specimen = "tumor",
      verified = TRUE
    ),
    q_V_T_P0 = list(analyte = "free antigen P0", units = "nmol", specimen = "tumor", verified = TRUE),
    q_V_T_P1 = list(analyte = "free antigen P1", units = "nmol", specimen = "tumor", verified = TRUE),
    q_V_T_teben = list(analyte = "tebentafusp", units = "nmol", specimen = "tumor", verified = TRUE),
    q_V_T_Th = list(analyte = "Th cells", units = "unit_cell", specimen = "tumor", verified = TRUE),
    q_V_T_TGFb = list(analyte = "TGFb", units = "nmol", specimen = "tumor", verified = TRUE),
    q_V_T_IFNg = list(analyte = "IFNg", units = "nmol", specimen = "tumor", verified = TRUE),
    q_V_T_MDSC = list(analyte = "MDSCs", units = "unit_cell", specimen = "tumor", verified = TRUE),
    q_V_T_NO = list(analyte = "NO", units = "nmol", specimen = "tumor", verified = TRUE),
    q_V_T_ArgI = list(analyte = "Arg I", units = "mU*L", specimen = "tumor", verified = TRUE),
    q_V_T_CCL2 = list(analyte = "CCL2", units = "nmol", specimen = "tumor", verified = TRUE),
    q_V_T_Mac_M1 = list(analyte = "M1 macrophage", units = "unit_cell", specimen = "tumor", verified = TRUE),
    q_V_T_Mac_M2 = list(analyte = "M2 macrophage", units = "unit_cell", specimen = "tumor", verified = TRUE),
    q_V_T_IL12 = list(analyte = "IL-12", units = "nmol", specimen = "tumor", verified = TRUE),
    q_V_T_IL10 = list(analyte = "IL-10", units = "nmol", specimen = "tumor", verified = TRUE),
    q_V_LN_nT0 = list(analyte = "naive T0 cells", units = "unit_cell", specimen = "tissue", verified = TRUE),
    q_V_LN_aT0 = list(analyte = "activated T0 cells", units = "unit_cell", specimen = "tissue", verified = TRUE),
    q_V_LN_T0 = list(analyte = "T0 cells", units = "unit_cell", specimen = "tissue", verified = TRUE),
    q_V_LN_IL2 = list(analyte = "IL2", units = "nmol", specimen = "tissue", verified = TRUE),
    q_V_LN_nT1 = list(analyte = "naive T1 cells", units = "unit_cell", specimen = "tissue", verified = TRUE),
    q_V_LN_aT1 = list(analyte = "activated T1 cells", units = "unit_cell", specimen = "tissue", verified = TRUE),
    q_V_LN_T1 = list(analyte = "T1 cells", units = "unit_cell", specimen = "tissue", verified = TRUE),
    q_V_LN_APC = list(
      analyte = "naive antigen presenting cells",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_mAPC = list(
      analyte = "mature antigen presenting cells",
      units = "unit_cell",
      specimen = "tissue",
      verified = TRUE
    ),
    q_V_LN_teben = list(analyte = "tebentafusp", units = "nmol", specimen = "tissue", verified = TRUE),
    q_V_LN_aTh = list(analyte = "activated Th cells", units = "unit_cell", specimen = "tissue", verified = TRUE),
    q_V_LN_Th = list(analyte = "Th cells", units = "unit_cell", specimen = "tissue", verified = TRUE),
    q_V_e_P0 = list(analyte = "antigen P0", units = "nmol", specimen = "endosome", verified = TRUE),
    q_V_e_p0 = list(analyte = "epitope P0", units = "nmol", specimen = "endosome", verified = TRUE),
    q_V_e_P1 = list(analyte = "antigen P1", units = "nmol", specimen = "endosome", verified = TRUE),
    q_V_e_p1 = list(analyte = "epitope P1", units = "nmol", specimen = "endosome", verified = TRUE),
    q_A_e_M1 = list(analyte = "MHC per area", units = "molecule", specimen = "endosome", verified = TRUE),
    q_A_e_M1p0 = list(analyte = "Antigen-MHC complex", units = "molecule", specimen = "endosome", verified = TRUE),
    q_A_e_M1p1 = list(analyte = "Antigen-MHC complex", units = "molecule", specimen = "endosome", verified = TRUE),
    q_A_s_M1 = list(analyte = "MHC per area", units = "molecule", specimen = "tissue", verified = TRUE),
    q_A_s_M1p0 = list(analyte = "Antigen-MHC complex", units = "molecule", specimen = "tissue", verified = TRUE),
    q_A_s_M1p1 = list(analyte = "Antigen-MHC complex", units = "molecule", specimen = "tissue", verified = TRUE),
    q_syn_T_C1_PD1_PDL1 = list(analyte = "PD1-PDL1 complex", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_T_C1_PD1_PDL2 = list(analyte = "PD1-PDL2 complex", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_T_C1_PD1 = list(analyte = "PD1", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_T_C1_PDL1 = list(analyte = "PDL1", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_T_C1_PDL2 = list(analyte = "PDL2", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_T_C1_CD28_CD80 = list(analyte = "CD28-CD80 complex", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_T_C1_CD28_CD80_CD28 = list(
      analyte = "CD28-CD80-CD28 complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_syn_T_C1_CD28_CD86 = list(analyte = "CD28-CD86 complex", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_T_C1_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4 complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_syn_T_C1_CD80_CTLA4_CD80 = list(
      analyte = "CD80-CTLA4-CD80 complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_syn_T_C1_CTLA4_CD80_CTLA4 = list(
      analyte = "CTLA4-CD80-CTLA4 complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_syn_T_C1_CD80_CTLA4_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4-CD80-CTLA4 complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_syn_T_C1_CD86_CTLA4 = list(
      analyte = "CD86-CTLA4 complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_syn_T_C1_CD86_CTLA4_CD86 = list(
      analyte = "CD86-CTLA4-CD86 complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_syn_T_C1_PDL1_CD80 = list(analyte = "PDL1-CD80 complex", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_T_C1_PDL1_CD80_CD28 = list(
      analyte = "PDL1-CD80-CD28 complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_syn_T_C1_PDL1_CD80_CTLA4 = list(
      analyte = "PDL1-CD80-CTLA4 complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_syn_T_C1_CD28 = list(analyte = "CD28", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_T_C1_CTLA4 = list(analyte = "CTLA4", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_T_C1_CD80 = list(analyte = "CD80 dimer", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_T_C1_CD80m = list(analyte = "CD80 monomer", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_T_C1_CD86 = list(analyte = "CD86", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_T_APC_PD1_PDL1 = list(analyte = "PD1-PDL1 complex", units = "molecule", specimen = "tissue", verified = TRUE),
    q_syn_T_APC_PD1_PDL2 = list(analyte = "PD1-PDL2 complex", units = "molecule", specimen = "tissue", verified = TRUE),
    q_syn_T_APC_PD1 = list(analyte = "PD1", units = "molecule", specimen = "tissue", verified = TRUE),
    q_syn_T_APC_PDL1 = list(analyte = "PDL1", units = "molecule", specimen = "tissue", verified = TRUE),
    q_syn_T_APC_PDL2 = list(analyte = "PDL2", units = "molecule", specimen = "tissue", verified = TRUE),
    q_syn_T_APC_CD28_CD80 = list(
      analyte = "CD28-CD80 complex",
      units = "molecule",
      specimen = "tissue",
      verified = TRUE
    ),
    q_syn_T_APC_CD28_CD80_CD28 = list(
      analyte = "CD28-CD80-CD28 complex",
      units = "molecule",
      specimen = "tissue",
      verified = TRUE
    ),
    q_syn_T_APC_CD28_CD86 = list(
      analyte = "CD28-CD86 complex",
      units = "molecule",
      specimen = "tissue",
      verified = TRUE
    ),
    q_syn_T_APC_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4 complex",
      units = "molecule",
      specimen = "tissue",
      verified = TRUE
    ),
    q_syn_T_APC_CD80_CTLA4_CD80 = list(
      analyte = "CD80-CTLA4-CD80 complex",
      units = "molecule",
      specimen = "tissue",
      verified = TRUE
    ),
    q_syn_T_APC_CTLA4_CD80_CTLA4 = list(
      analyte = "CTLA4-CD80-CTLA4 complex",
      units = "molecule",
      specimen = "tissue",
      verified = TRUE
    ),
    q_syn_T_APC_CD80_CTLA4_CD80_CTLA4 = list(
      analyte = "CD80-CTLA4-CD80-CTLA4 complex",
      units = "molecule",
      specimen = "tissue",
      verified = TRUE
    ),
    q_syn_T_APC_CD86_CTLA4 = list(
      analyte = "CD86-CTLA4 complex",
      units = "molecule",
      specimen = "tissue",
      verified = TRUE
    ),
    q_syn_T_APC_CD86_CTLA4_CD86 = list(
      analyte = "CD86-CTLA4-CD86 complex",
      units = "molecule",
      specimen = "tissue",
      verified = TRUE
    ),
    q_syn_T_APC_PDL1_CD80 = list(
      analyte = "PDL1-CD80 complex",
      units = "molecule",
      specimen = "tissue",
      verified = TRUE
    ),
    q_syn_T_APC_PDL1_CD80_CD28 = list(
      analyte = "PDL1-CD80-CD28 complex",
      units = "molecule",
      specimen = "tissue",
      verified = TRUE
    ),
    q_syn_T_APC_PDL1_CD80_CTLA4 = list(
      analyte = "PDL1-CD80-CTLA4 complex",
      units = "molecule",
      specimen = "tissue",
      verified = TRUE
    ),
    q_syn_T_APC_CD28 = list(analyte = "CD28", units = "molecule", specimen = "tissue", verified = TRUE),
    q_syn_T_APC_CTLA4 = list(analyte = "CTLA4", units = "molecule", specimen = "tissue", verified = TRUE),
    q_syn_T_APC_CD80 = list(analyte = "CD80 dimer", units = "molecule", specimen = "tissue", verified = TRUE),
    q_syn_T_APC_CD80m = list(analyte = "CD80 monomer", units = "molecule", specimen = "tissue", verified = TRUE),
    q_syn_T_APC_CD86 = list(analyte = "CD86", units = "molecule", specimen = "tissue", verified = TRUE),
    q_syn_M_C_CD47 = list(analyte = "CD47", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_M_C_SIRPa = list(analyte = "SIRPa", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_M_C_CD47_SIRPa = list(
      analyte = "CD47-SIRPa complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_syn_M_C_PD1_PDL1 = list(analyte = "PD1-PDL1 complex", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_M_C_PD1_PDL2 = list(analyte = "PD1-PDL2 complex", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_M_C_PD1 = list(analyte = "PD1", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_M_C_PDL1 = list(analyte = "PDL1", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_M_C_PDL2 = list(analyte = "PDL2", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_M_C_PDL1_CD80 = list(analyte = "PDL1-CD80 complex", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_M_C_CD80 = list(analyte = "CD80", units = "molecule", specimen = "tumor", verified = TRUE),
    q_syn_M_C_CD80m = list(analyte = "CD80 monomer", units = "molecule", specimen = "tumor", verified = TRUE),
    q_TCEsyn_T1_C1_gp100_teben = list(
      analyte = "gp100-teben-gp100 complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_TCEsyn_T1_C1_gp100_teben_CD3 = list(
      analyte = "gp100-teben-CD3 complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_TCEsyn_T1_C1_CD3_teben = list(
      analyte = "CD3-teben complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_TCEsyn_T1_C1_gp100 = list(analyte = "gp100", units = "molecule", specimen = "tumor", verified = TRUE),
    q_TCEsyn_T1_C1_CD3 = list(analyte = "CD3", units = "molecule", specimen = "tumor", verified = TRUE),
    q_TCEsyn_T0_C1_gp100_teben = list(
      analyte = "gp100-teben-gp100 complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_TCEsyn_T0_C1_gp100_teben_CD3 = list(
      analyte = "gp100-teben-CD3 complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_TCEsyn_T0_C1_CD3_teben = list(
      analyte = "CD3-teben complex",
      units = "molecule",
      specimen = "tumor",
      verified = TRUE
    ),
    q_TCEsyn_T0_C1_gp100 = list(analyte = "gp100", units = "molecule", specimen = "tumor", verified = TRUE),
    q_TCEsyn_T0_C1_CD3 = list(analyte = "CD3", units = "molecule", specimen = "tumor", verified = TRUE)
  )

  ini({
    # ---- compartment capacities (Supplementary Data 1) ----
    vol_v_c <- fixed(5.25); label("Capacity of compartment V_C (L)")  # Supplementary Data 1 (V_C = 5.25 liter)
    vol_v_p <- fixed(470); label("Capacity of compartment V_P (L)")  # Supplementary Data 1 (V_P = 470 liter)
    v_lymph_node_compartment <- fixed(0.00111264739814639); label("Capacity of compartment V_LN (L)")  # Supplementary Data 1 (V_LN = 1112.64739814639 millimeter^3)
    vol_v_e <- fixed(4e-16); label("Capacity of compartment V_e (L)")  # Supplementary Data 1 (V_e = 4e-16 litre)
    vol_a_e <- fixed(1.5e-09); label("Capacity of compartment A_e (dm^2)")  # Supplementary Data 1 (A_e = 15 micrometer^2)
    vol_a_s <- fixed(9e-08); label("Capacity of compartment A_s (dm^2)")  # Supplementary Data 1 (A_s = 900 micrometer^2)
    vol_syn_t_c1 <- fixed(3.78e-09); label("Capacity of compartment syn_T_C1 (dm^2)")  # Supplementary Data 1 (syn_T_C1 = 37.8 micrometer^2)
    vol_syn_t_apc <- fixed(3.78e-09); label("Capacity of compartment syn_T_APC (dm^2)")  # Supplementary Data 1 (syn_T_APC = 37.8 micrometer^2)
    vol_syn_m_c <- fixed(3.78e-09); label("Capacity of compartment syn_M_C (dm^2)")  # Supplementary Data 1 (syn_M_C = 37.8 micrometer^2)
    vol_tcesyn_t1_c1 <- fixed(7.56e-09); label("Capacity of compartment TCEsyn_T1_C1 (dm^2)")  # Supplementary Data 1 (TCEsyn_T1_C1 = 75.6 micrometer^2)
    vol_tcesyn_t0_c1 <- fixed(7.56e-09); label("Capacity of compartment TCEsyn_T0_C1 (dm^2)")  # Supplementary Data 1 (TCEsyn_T0_C1 = 75.6 micrometer^2)

    avogadro_per_nmol <- fixed(6.0221409e+14); label("Avogadro constant (molecule/nmol)")  # physical constant; bridges the nanomole-denominated binding constants to the molecule-denominated surface densities

    # ---- parameters (Supplementary Data 2), converted to day / L / dm^2 / nmol ----
    k_cell_clear <- fixed(0.1); label("Rate of dead cell clearance from tumour compartment estimated (1/day)")  # Supplementary Data 2 (k_cell_clear = 0.1 1/day)
    unit_cell <- fixed(1); label("unit parameter for calculation (cell)")  # Supplementary Data 2 (cell = 1 cell)
    unit_day <- fixed(1); label("unit parameter for calculation (day)")  # Supplementary Data 2 (day = 1 day)
    vol_cell <- fixed(2.57244078451444e-12); label("Average volume of cancer cell Volume of a cancer cell calculated based on can... (L/cell)")  # Supplementary Data 2 (vol_cell = 2572.44078451444 micrometer^3/cell)
    vol_tcell <- fixed(1.75015709799539e-13); label("Average volume of T cells Volume of a T cell calculated based on the average ... (L/cell)")  # Supplementary Data 2 (vol_Tcell = 175.015709799539 micrometer^3/cell)
    void_frac_tumor <- fixed(0.37); label("Void fraction of the tumor Finley 2012, PMID: 22547351 (unitless)")  # Supplementary Data 2 (Ve_T = 0.37 dimensionless)
    k_c1_growth <- fixed(0.002); label("Cancer cell growth rate char 1997, doi:10.1001/archopht.1997.01100160184007 (1/day)")  # Supplementary Data 2 (k_C1_growth = 0.002 1/day)
    c_max <- fixed(7.5e+10); label("Cancer cell capacity estimated (cell)")  # Supplementary Data 2 (C_max = 7.5e+10 cell)
    k_c1_death <- fixed(1e-04); label("Cancer cell death rate from innate immune cells Palsson 2013, PMID: 24074340 (1/day)")  # Supplementary Data 2 (k_C1_death = 1e-04 1/day)
    initial_tumour_diameter <- fixed(1.1); label("Pre-treatment tumor diameter Shields 2009, doi:10.1001/archophthalmol.2009.208 (cm)")  # Supplementary Data 2 (initial_tumour_diameter = 1.1 centimeter)
    div_t0 <- fixed(1160000); label("T Cell Diversity Robins 2009, PMID: 19706884 (unitless)")  # Supplementary Data 2 (div_T0 = 1160000 dimensionless)
    n_t0_clones <- fixed(17); label("Number of T cell clones estimated (unitless)")  # Supplementary Data 2 (n_T0_clones = 17 dimensionless)
    k_naive_t0_lymph_node_in <- fixed(0.1); label("Rate of naive T cell transport into the LN calculated based on the steady-sta... (1/day)")  # Supplementary Data 2 (q_nT0_LN_in = 0.1 1/day)
    k_t0_lymph_node_out <- fixed(24); label("Rate of activated T cell transport out of the LN De Boer and Perelson 1995, P... (1/day)")  # Supplementary Data 2 (q_T0_LN_out = 24 1/day)
    k_naive_t0_lymph_node_out <- fixed(2.88); label("Rate of naive T cell transport out of the LN Mandl 2012, PMID: 23071319 (1/day)")  # Supplementary Data 2 (q_nT0_LN_out = 2.88 1/day)
    k_t0_act <- fixed(5); label("T0 activation rate De Boer and Perelson 1995, PMID: 7475092; Robertson-Tessi ... (1/day)")  # Supplementary Data 2 (k_T0_act = 5 1/day)
    k_t0_pro <- fixed(1); label("T0 proliferation rate Marchingo 2014, PMID: 25430770 (1/day)")  # Supplementary Data 2 (k_T0_pro = 1 1/day)
    k_t0_death <- fixed(0.01); label("T0 death rate De Boer and Perelson 1995, PMID: 7475092 (1/day)")  # Supplementary Data 2 (k_T0_death = 0.01 1/day)
    q_T0_P_in <- fixed(39254.4); label("rate of T0 transport into the peripheral compartment calculated based on T ce... (1/day)")  # Supplementary Data 2 (q_T0_P_in = 27.26 1/minute)
    q_T0_P_out <- fixed(24); label("rate of T0 transport out of the peripheral compartment De Boer and Perelson 1... (1/day)")  # Supplementary Data 2 (q_T0_P_out = 24 1/day)
    q_T0_T_in <- fixed(208.8); label("rate of T0 transport into the tumor compartment calculated based on T cell tr... (1/(L*day))")  # Supplementary Data 2 (q_T0_T_in = 0.000145 1/(centimeter^3*minute))
    q_nT0_P_in <- fixed(2842.56); label("rate of nT0 transport into the peripheral compartment calculated based on T c... (1/day)")  # Supplementary Data 2 (q_nT0_P_in = 1.974 1/minute)
    q_nT0_P_out <- fixed(5.1); label("rate of nT0 transport out of the peripheral compartment calculated based on s... (1/day)")  # Supplementary Data 2 (q_nT0_P_out = 5.1 1/day)
    kin_naive_t0_thymus <- fixed(7e+07); label("Thymic output of nT0 Bains 2009, PMID: 19179300; Yeh 2017, PMID: 28912973 (cell/day)")  # Supplementary Data 2 (Q_nT0_thym = 7e+07 cell/day)
    k_nt0_pro <- fixed(3.2e+08); label("rate of nT0 proliferation Braber 2012, PMID: 22365666 (cell/day)")  # Supplementary Data 2 (k_nT0_pro = 3.2e+08 cell/day)
    km_nt0_pro <- fixed(1e+09); label("half-maximal peripheral proliferation of of nT0 Braber 2012, PMID: 22365666 (cell)")  # Supplementary Data 2 (K_nT0_pro = 1e+09 cell)
    k_nt0_death <- fixed(0.002); label("rate of nT0 death Braber 2012, PMID: 22365666 (1/day)")  # Supplementary Data 2 (k_nT0_death = 0.002 1/day)
    k_il2_deg <- fixed(288); label("rate of IL2 degradation Lotze 1985, PMID: 3871099 (1/day)")  # Supplementary Data 2 (k_IL2_deg = 0.2 1/minute)
    k_il2_cons <- fixed(0.000144); label("rate of IL2 consumption by T cells Lotze 1985, PMID: 3871099 (nmol/cell/day)")  # Supplementary Data 2 (k_IL2_cons = 6e-06 nanomole/cell/hour)
    k_il2_sec <- fixed(0.00072); label("rate of IL2 secretion from T cells Han 2012, PMID: 22160692; Thurley 2015, PM... (nmol/cell/day)")  # Supplementary Data 2 (k_IL2_sec = 3e-05 nanomole/cell/hour)
    il2_50 <- fixed(0.32); label("T cell activation half-maximal IL2 concentration Marchingo 2014, PMID: 25430770 (nM)")  # Supplementary Data 2 (IL2_50 = 0.32 nanomolarity)
    il2_50_treg <- fixed(0.32); label("Treg activation half-maximal IL2 concentration Wang and Smith 1987, PMID: 311... (nM)")  # Supplementary Data 2 (IL2_50_Treg = 0.32 nanomolarity)
    n_generations_tcr <- fixed(2); label("numer of activated T cell generation by TCR signaling onlyMarchingo 2014, PMI... (unitless)")  # Supplementary Data 2 (N0 = 2 dimensionless)
    n_il2_cd8 <- fixed(11); label("maximum number of activated T cell generations due to IL2 Marchingo 2014, PMI... (unitless)")  # Supplementary Data 2 (N_IL2_CD8 = 11 dimensionless)
    n_il2_cd4 <- fixed(8.5); label("maximum number of activated T cell generations due to IL2 Marchingo 2014, PMI... (unitless)")  # Supplementary Data 2 (N_IL2_CD4 = 8.5 dimensionless)
    k_treg <- fixed(0.1); label("Rate of T cell death by Tregs estimated (1/day)")  # Supplementary Data 2 (k_Treg = 0.1 1/day)
    div_t1 <- fixed(1110000); label("T Cell Diversity Robins 2009, PMID: 19706884 (unitless)")  # Supplementary Data 2 (div_T1 = 1110000 dimensionless)
    n_t1_clones <- fixed(17); label("Number of T cell clones bertrand 2016 doi: 10.1016/j.ajhg.2016.09.008. (unitless)")  # Supplementary Data 2 (n_T1_clones = 17 dimensionless)
    k_naive_t1_lymph_node_in <- fixed(0.076); label("Rate of naive T cell transport into the LN calculated based on the steady-sta... (1/day)")  # Supplementary Data 2 (q_nT1_LN_in = 0.076 1/day)
    k_t1_lymph_node_out <- fixed(24); label("Rate of activated T cell transport out of the LN De Boer and Perelson 1995, P... (1/day)")  # Supplementary Data 2 (q_T1_LN_out = 24 1/day)
    k_naive_t1_lymph_node_out <- fixed(1.8); label("Rate of naive T cell transport out of the LN Mandl 2012, PMID: 23071319 (1/day)")  # Supplementary Data 2 (q_nT1_LN_out = 1.8 1/day)
    k_t1_act <- fixed(23); label("T1 activation rate De Boer and Perelson 1995, PMID: 7475092; Robertson-Tessi ... (1/day)")  # Supplementary Data 2 (k_T1_act = 23 1/day)
    k_t1_pro <- fixed(1); label("T1 proliferation rate Marchingo 2014, PMID: 25430770 (1/day)")  # Supplementary Data 2 (k_T1_pro = 1 1/day)
    k_t1_death <- fixed(0.01); label("T1 death rate De Boer and Perelson 1995, PMID: 7475092 (1/day)")  # Supplementary Data 2 (k_T1_death = 0.01 1/day)
    q_T1_P_in <- fixed(39254.4); label("rate of T1 transport into the peripheral compartment calculated based on T ce... (1/day)")  # Supplementary Data 2 (q_T1_P_in = 27.26 1/minute)
    q_T1_P_out <- fixed(24); label("rate of T1 transport out of the peripheral compartment De Boer and Perelson 1... (1/day)")  # Supplementary Data 2 (q_T1_P_out = 24 1/day)
    q_T1_T_in <- fixed(208.8); label("rate of T1 transport into the tumor compartment calculated based on T cell tr... (1/(L*day))")  # Supplementary Data 2 (q_T1_T_in = 0.000145 1/(centimeter^3*minute))
    q_nT1_P_in <- fixed(2842.56); label("rate of nT1 transport into the peripheral compartment calculated based on T c... (1/day)")  # Supplementary Data 2 (q_nT1_P_in = 1.974 1/minute)
    q_nT1_P_out <- fixed(5.1); label("rate of nT1 transport out of the peripheral compartment calculated based on s... (1/day)")  # Supplementary Data 2 (q_nT1_P_out = 5.1 1/day)
    kin_naive_t1_thymus <- fixed(3.5e+07); label("Thymic output of nT1 Bains 2009, PMID: 19179300; Ye 2002, PMID: 11994448 (cell/day)")  # Supplementary Data 2 (Q_nT1_thym = 3.5e+07 cell/day)
    k_nt1_pro <- fixed(3.2e+08); label("rate of nT1 proliferation Braber 2012, PMID: 22365666 (cell/day)")  # Supplementary Data 2 (k_nT1_pro = 3.2e+08 cell/day)
    km_nt1_pro <- fixed(1e+09); label("half-maximal peripheral proliferation of of nT1 Braber 2012, PMID: 22365666 (cell)")  # Supplementary Data 2 (K_nT1_pro = 1e+09 cell)
    k_nt1_death <- fixed(0.002); label("rate of nT1 death Braber 2012, PMID: 22365666 (1/day)")  # Supplementary Data 2 (k_nT1_death = 0.002 1/day)
    kdeath_tcell_exhaustion <- fixed(0.1); label("Rate of T cell exhaustion by cancer cells estimated (1/day)")  # Supplementary Data 2 (k_T1 = 0.1 1/day)
    k_c_t1 <- fixed(0.9); label("Rate of cancer cell death by T cells Robertson-Tessi 2012, PMID: 22051568 (1/day)")  # Supplementary Data 2 (k_C_T1 = 0.9 1/day)
    k_t_c <- fixed(1.2); label("Dependence of Teff killing rate on Teff/C ratio Robertson-Tessi 2012, PMID: 2... (unitless)")  # Supplementary Data 2 (K_T_C = 1.2 dimensionless)
    k_t_treg <- fixed(11); label("Dependence of Teff killing rate on Teff/Treg ratio Robertson-Tessi 2012, PMID... (unitless)")  # Supplementary Data 2 (K_T_Treg = 11 dimensionless)
    k_apc_mat <- fixed(1.5); label("Maximum rate of APC maturation Chen 2014, PMID: 25184733 (1/day)")  # Supplementary Data 2 (k_APC_mat = 1.5 1/day)
    k_apc_mig <- fixed(4); label("Rate of APC migration Russo Halin 2016, PMID: 26876174 (1/day)")  # Supplementary Data 2 (k_APC_mig = 4 1/day)
    k_apc_death <- fixed(0.01); label("Rate of APC death Marino and Kirschner 2004, PMID: 15038983 (1/day)")  # Supplementary Data 2 (k_APC_death = 0.01 1/day)
    k_mapc_death <- fixed(0.02); label("Rate of mAPC deathMarino and Kirschner 2004, PMID: 15038983 (1/day)")  # Supplementary Data 2 (k_mAPC_death = 0.02 1/day)
    apc0_t <- fixed(4e+08); label("Steady state density of CD103+ APCs in the tumor, calculated to fit basal APC... (cell/L)")  # Supplementary Data 2 (APC0_T = 4e+05 cell/milliliter)
    apc0_ln <- fixed(1.2e+09); label("Steady state density of all APC subtypes in the LN Catron 2004, PMID: 1535794... (cell/L)")  # Supplementary Data 2 (APC0_LN = 1200000 cell/milliliter)
    n_sites_apc <- fixed(10); label("Maxium number of T Cells an APC can interact with De Boer and Perelson 1995, ... (unitless)")  # Supplementary Data 2 (n_sites_APC = 10 dimensionless)
    kint_mhc <- fixed(14.4); label("Rate of MHC internalization Chen 2014, PMID: 25184733 (1/day)")  # Supplementary Data 2 (kin = 14.4 1/day)
    kexternalization_mhc <- fixed(28.8); label("Rate of MHC externalization Chen 2014, PMID: 25184733 (1/day)")  # Supplementary Data 2 (kout = 28.8 1/day)
    k_p0_up <- fixed(14.4); label("Rate of antigen uptake by APCs Chen 2014, PMID: 25184733 (1/day/cell)")  # Supplementary Data 2 (k_P0_up = 14.4 1/day/cell)
    k_xp0_deg <- fixed(2); label("Rate of extracellular antigen degradation Palsson 2013, PMID: 24074340 (1/day)")  # Supplementary Data 2 (k_xP0_deg = 2 1/day)
    k_antigen0_deg <- fixed(17.28); label("Rate of endosomal antigen degradation Chen 2014, PMID: 25184733 (1/day)")  # Supplementary Data 2 (k_P0_deg = 17.28 1/day)
    k_epitope0_deg <- fixed(144); label("Rate of endosomal epitope degradation Chen 2014, PMID: 25184733 (1/day)")  # Supplementary Data 2 (k_p0_deg = 144 1/day)
    k_p0_on <- fixed(0.000144); label("Rate of antigen-MHC binding Agrawal and Linderman 1996, PMID: 8944895 (1/nM/day)")  # Supplementary Data 2 (k_P0_on = 144000 1/day/molarity)
    k_p0_d1 <- fixed(100); label("Antigen-MHC kd Stone 2015, PMID: 25618219 (nM)")  # Supplementary Data 2 (k_P0_d1 = 1e-07 molarity)
    p0_50 <- fixed(264550.264550265); label("calculated based on the number of molecules for half-maximal T cell activatio... (molecule/dm^2)")  # Supplementary Data 2 (p0_50 = 2.64550264550265e-05 molecule/micrometer^2)
    p0_c1 <- fixed(0.00054); label("Concentration of P0 in C1 estimated by 2.7e6 proteins/um^3 in a cancer cell M... (nmol/cell)")  # Supplementary Data 2 (P0_C1 = 5.4e-13 mole/cell)
    a_t_cell <- fixed(1.51310411930437e-08); label("Surface area of the T cell calculated based on the average T cell diameter Ch... (dm^2)")  # Supplementary Data 2 (A_Tcell = 151.310411930437 micrometer^2)
    a_cancer_cell <- fixed(9.0792027688745e-08); label("Surface area of the Cancer cell calculated based on the average cancer cell d... (dm^2)")  # Supplementary Data 2 (A_cell = 907.92027688745 micrometer^2)
    a_apc <- fixed(9e-08); label("Surface area of the APC Agrawal and Linderman 1996, PMID: 8944895 (dm^2)")  # Supplementary Data 2 (A_APC = 900 micrometer^2)
    k_m1p0_tcr_on <- fixed(8.64e-06); label("Rate of TCR binding to MHC-peptide complex Lever 2014, PMID: 25145757 (dm^2/molecule/day)")  # Supplementary Data 2 (k_M1p0_TCR_on = 1 1/(second*molecule/micrometer^2))
    k_m1p0_tcr_off <- fixed(86400); label("Rate of TCR unbinding from MHC-peptide complex Lever 2014, PMID: 25145757 (1/day)")  # Supplementary Data 2 (k_M1p0_TCR_off = 1 1/second)
    k_m1p0_tcr_p <- fixed(86400); label("Rate of MHC-peptide-TCR complex modification Lever 2014, PMID: 25145757 (1/day)")  # Supplementary Data 2 (k_M1p0_TCR_p = 1 1/second)
    k_m1p0_tcr_nonsignal <- fixed(7776); label("Rate of MHC-peptide-TCR complex with maximal modification that leads to non-s... (1/day)")  # Supplementary Data 2 (phi_M1p0_TCR = 0.09 1/second)
    n_m1p0_tcr <- fixed(10); label("Number of modifcation steps for MHC-peptide-TCR complex Lever 2014, PMID: 251... (unitless)")  # Supplementary Data 2 (N_M1p0_TCR = 10 dimensionless)
    tcr_p0_total <- fixed(1038130806703.61); label("Total number of TCR molecules per naive T cell calculated based on the number... (molecule/dm^2)")  # Supplementary Data 2 (TCR_p0_tot = 103.813080670361 molecule/micrometer^2)
    k_p1_up <- fixed(14.4); label("Rate of antigen uptake by APCs Chen 2014, PMID: 25184733 (1/day/cell)")  # Supplementary Data 2 (k_P1_up = 14.4 1/day/cell)
    k_xp1_deg <- fixed(2); label("Rate of extracellular antigen degradation Palsson 2013, PMID: 24074340 (1/day)")  # Supplementary Data 2 (k_xP1_deg = 2 1/day)
    k_antigen1_deg <- fixed(17.28); label("Rate of endosomal antigen degradation Chen 2014, PMID: 25184733 (1/day)")  # Supplementary Data 2 (k_P1_deg = 17.28 1/day)
    k_epitope1_deg <- fixed(144); label("Rate of endosomal epitope degradation Chen 2014, PMID: 25184733 (1/day)")  # Supplementary Data 2 (k_p1_deg = 144 1/day)
    k_p1_on <- fixed(0.000144); label("Rate of antigen-MHC binding Agrawal and Linderman 1996, PMID: 8944895 (1/nM/day)")  # Supplementary Data 2 (k_P1_on = 144000 1/day/molarity)
    k_p1_d1 <- fixed(10); label("Antigen-MHC kd Stone 2015, PMID: 25618219 (nM)")  # Supplementary Data 2 (k_P1_d1 = 1e-08 molarity)
    p1_50 <- fixed(264550.264550265); label("calculated based on the number of molecules for half-maximal T cell activatio... (molecule/dm^2)")  # Supplementary Data 2 (p1_50 = 2.64550264550265e-05 molecule/micrometer^2)
    p1_c1 <- fixed(0.00054); label("Concentration of P1 in C1 estimated by 2.7e6 proteins/um^3 in a cancer cell M... (nmol/cell)")  # Supplementary Data 2 (P1_C1 = 5.4e-13 mole/cell)
    k_m1p1_tcr_on <- fixed(8.64e-06); label("Rate of TCR binding to MHC-peptide complex Lever 2014, PMID: 25145757 (dm^2/molecule/day)")  # Supplementary Data 2 (k_M1p1_TCR_on = 1 1/(second*molecule/micrometer^2))
    k_m1p1_tcr_off <- fixed(86400); label("Rate of TCR unbinding from MHC-peptide complex Lever 2014, PMID: 25145757 (1/day)")  # Supplementary Data 2 (k_M1p1_TCR_off = 1 1/second)
    k_m1p1_tcr_p <- fixed(86400); label("Rate of MHC-peptide-TCR complex modification Lever 2014, PMID: 25145757 (1/day)")  # Supplementary Data 2 (k_M1p1_TCR_p = 1 1/second)
    k_m1p1_tcr_nonsignal <- fixed(7776); label("Rate of MHC-peptide-TCR complex with maximal modification that leads to non-s... (1/day)")  # Supplementary Data 2 (phi_M1p1_TCR = 0.09 1/second)
    n_m1p1_tcr <- fixed(10); label("Number of modifcation steps for MHC-peptide-TCR complex Lever 2014, PMID: 251... (unitless)")  # Supplementary Data 2 (N_M1p1_TCR = 10 dimensionless)
    tcr_p1_total <- fixed(1038130806703.61); label("Total number of TCR molecules per naive T cell calculated based on the number... (molecule/dm^2)")  # Supplementary Data 2 (TCR_p1_tot = 103.813080670361 molecule/micrometer^2)
    q_P_teben <- fixed(11.232); label("Volumetric flow rate of teben between central and peripheral compartmentWedde... (L/day)")  # Supplementary Data 2 (q_P_teben = 0.00013 liter/second)
    q_T_teben <- fixed(86.4); label("Volumetric flow rate of teben between central and tumor compartmentWeddell 20... (1/day)")  # Supplementary Data 2 (q_T_teben = 0.001 1/second)
    q_lymph_node_teben <- fixed(0.0002808); label("Volumetric flow rate of teben between central and TDLN compartmentMeijer 2017... (L/day)")  # Supplementary Data 2 (q_LN_teben = 3.25e-06 milliliter/second)
    q_LD_teben <- fixed(2.16); label("Rate of lymphatic drainage of teben from TDLN to central compartmentZhu 1996,... (1/day)")  # Supplementary Data 2 (q_LD_teben = 0.0015 1/minute)
    k_cl_teben <- fixed(9.95); label("Clearance rate of teben from central compartmentfitted to carvajal 2022; PMID... (L/day)")  # Supplementary Data 2 (k_cl_teben = 9.95 liter/day)
    f_volume_available_c_teben <- fixed(0.89); label("Volume fraction of interstitial space available to teben in central compartme... (unitless)")  # Supplementary Data 2 (gamma_C_teben = 0.89 dimensionless)
    f_volume_available_p_teben <- fixed(0.02); label("Volume fraction of interstitial space available to teben in peripheral compar... (unitless)")  # Supplementary Data 2 (gamma_P_teben = 0.02 dimensionless)
    f_volume_available_t_teben <- fixed(0.522); label("Volume fraction of interstitial space available to teben in tumor compartment... (unitless)")  # Supplementary Data 2 (gamma_T_teben = 0.522 dimensionless)
    f_volume_available_ln_teben <- fixed(0.2); label("Volume fraction of interstitial space available to teben in TDLN compartmentW... (unitless)")  # Supplementary Data 2 (gamma_LN_teben = 0.2 dimensionless)
    kon_pd1_pdl1 <- fixed(518400000); label("kon of PD1-PDL1 binding kon for PD1-PDL1 Cheng 2013, PMID: 23417675 (1/(nM*dm*day))")  # Supplementary Data 2 (kon_PD1_PDL1 = 0.06 1/(micromolarity*nanometer*second))
    k_out_pdl1 <- fixed(50000); label("Expression rate of PDL1 on tumor cells Mimura 2018, PMID: 29034543 (molecule/day)")  # Supplementary Data 2 (k_out_PDL1 = 50000 molecule/day)
    k_in_pdl1 <- fixed(1); label("Degradation rate of PDL1 on tumor cells Hsu 2018, PMID: 30442814 (1/day)")  # Supplementary Data 2 (k_in_PDL1 = 1 1/day)
    r_pdl1_ifng <- fixed(6); label("Number of folds increase of PDL1 expression by IFNg Shin 2017, PMID: 27903500 (unitless)")  # Supplementary Data 2 (r_PDL1_IFNg = 6 dimensionless)
    kon_pd1_pdl2 <- fixed(691200000); label("kon of PD1-PDL2 binding Cheng 2013, PMID: 23417675 (1/(nM*dm*day))")  # Supplementary Data 2 (kon_PD1_PDL2 = 0.08 1/(micromolarity*nanometer*second))
    kon_cd28_cd80 <- fixed(1.152e+09); label("kon of CD28-CD80 binding van der Merwe 1997, PMID: 9053440 (1/(nM*dm*day))")  # Supplementary Data 2 (kon_CD28_CD80 = 0.133333333333333 1/(micromolarity*nanometer*second))
    kon_cd28_cd86 <- fixed(4.032e+09); label("kon of CD28-CD86 binding Collins 2002, PMID: 12196291 (1/(nM*dm*day))")  # Supplementary Data 2 (kon_CD28_CD86 = 0.466666666666667 1/(micromolarity*nanometer*second))
    kon_ctla4_cd80 <- fixed(2.88e+09); label("kon of CTLA4-CD80 binding van der Merwe 1997, PMID: 9053440 (1/(nM*dm*day))")  # Supplementary Data 2 (kon_CTLA4_CD80 = 0.333333333333333 1/(micromolarity*nanometer*second))
    kon_ctla4_cd86 <- fixed(5.76e+09); label("kon of CTLA4-CD86 binding Jansson 2005, PMID: 16034096; Collins 2002, PMID: 1... (1/(nM*dm*day))")  # Supplementary Data 2 (kon_CTLA4_CD86 = 0.666666666666667 1/(micromolarity*nanometer*second))
    kon_cd80_pdl1 <- fixed(921600000); label("kon of CD80-PDL1 binding Cheng 2014, PMID: 23417675 (1/(nM*dm*day))")  # Supplementary Data 2 (kon_CD80_PDL1 = 0.106666666666667 1/(micromolarity*nanometer*second))
    kon_cd80_cd80 <- fixed(1699200); label("kon of CD80 self-association Ikemizu 2000, PMID: 10661405 (1/(nM*dm*day))")  # Supplementary Data 2 (kon_CD80_CD80 = 0.000196666666666667 1/(micromolarity*nanometer*second))
    koff_pd1_pdl1 <- fixed(127526.4); label("koff of PD1-PDL1 binding calculated based on the measured kd and kon Cheng 20... (1/day)")  # Supplementary Data 2 (koff_PD1_PDL1 = 1.476 1/second)
    koff_pd1_pdl2 <- fixed(47692.8); label("koff of PD1-PDL2 binding calculated based on the measured kd and kon Cheng 20... (1/day)")  # Supplementary Data 2 (koff_PD1_PDL2 = 0.552 1/second)
    koff_cd28_cd80 <- fixed(138240); label("koff of CD28-CD80 binding calculated based on the measured kd and kon van der... (1/day)")  # Supplementary Data 2 (koff_CD28_CD80 = 1.6 1/second)
    koff_cd28_cd86 <- fixed(2419200); label("koff of CD28-CD86 binding calculated based on the measured kd and kon Collins... (1/day)")  # Supplementary Data 2 (koff_CD28_CD86 = 28 1/second)
    koff_ctla4_cd80 <- fixed(36288); label("koff of CTLA4-CD80 binding calculated based on the measured kd and kon van de... (1/day)")  # Supplementary Data 2 (koff_CTLA4_CD80 = 0.42 1/second)
    koff_ctla4_cd86 <- fixed(449280); label("koff of CTLA4-CD86 binding calculated based on the measured kd and kon Jansso... (1/day)")  # Supplementary Data 2 (koff_CTLA4_CD86 = 5.2 1/second)
    koff_cd80_pdl1 <- fixed(519782.4); label("koff of CD80-PDL1 binding calculated based on the measured kd and kon Cheng 2... (1/day)")  # Supplementary Data 2 (koff_CD80_PDL1 = 6.016 1/second)
    koff_cd80_cd80 <- fixed(866.592); label("koff of CD80 self-association calculated based on the measured kd and kon Ike... (1/day)")  # Supplementary Data 2 (koff_CD80_CD80 = 0.01003 1/second)
    pd1_50 <- fixed(6e+10); label("PD1/PDL1 concentration for half-maximal T cell inactivation Jafarnejad 2019, ... (molecule/dm^2)")  # Supplementary Data 2 (PD1_50 = 6 molecule/micrometer^2)
    n_pd1 <- fixed(2); label("Hill coefficient for PD1/PDL1 half-maximal T cell inactivation estimated (unitless)")  # Supplementary Data 2 (n_PD1 = 2 dimensionless)
    cd28_cd8x_50 <- fixed(2e+12); label("CD28-CD80/CD28-CD86 concentration for half-maximal T cell co-estimulation est... (molecule/dm^2)")  # Supplementary Data 2 (CD28_CD8X_50 = 200 molecule/micrometer^2)
    n_cd28_cd8x <- fixed(2); label("Hill coefficient for CD28-CD80/CD28-CD86 half-maximal T cell co-estimulation ... (unitless)")  # Supplementary Data 2 (n_CD28_CD8X = 2 dimensionless)
    t_pd1_total <- fixed(6200); label("concentration of PD1 on T cells Cheng 2014, PMID: 23417675; Mkrtichyan 2012, ... (molecule)")  # Supplementary Data 2 (T_PD1_total = 6200 molecule)
    t_cd28_total <- fixed(184000); label("concentration of CD28 on T cells Jansson 2005, PMID: 16034096 (molecule)")  # Supplementary Data 2 (T_CD28_total = 184000 molecule)
    t_ctla4_syn <- fixed(8000); label("concentration of CTLA4 on T cells Jansson 2005, PMID: 16034096 (molecule)")  # Supplementary Data 2 (T_CTLA4_syn = 8000 molecule)
    c1_pdl1_base <- fixed(18000); label("baseline number of PDL1 molecules per C1 cell Basile1 2019 https://doi.org/10... (molecule)")  # Supplementary Data 2 (C1_PDL1_base = 18000 molecule)
    r_pdl2c1 <- fixed(0.07); label("PDL2/PDL1 molecule ratio on C1cell Cheng 2014, PMID: 23417675 (unitless)")  # Supplementary Data 2 (r_PDL2C1 = 0.07 dimensionless)
    c1_cd80_total <- fixed(80000); label("number of CD80 molecules per C1 cell Jansson 2005, PMID: 16034096 (molecule)")  # Supplementary Data 2 (C1_CD80_total = 80000 molecule)
    c1_cd86_total <- fixed(860000); label("number of CD86 molecules per C1 cell Jansson 2005, PMID: 16034096 (molecule)")  # Supplementary Data 2 (C1_CD86_total = 860000 molecule)
    apc_pdl1_base <- fixed(18000); label("baseline number of PDL1 molecules per APC cell Basile1 2019 https://doi.org/1... (molecule)")  # Supplementary Data 2 (APC_PDL1_base = 18000 molecule)
    r_pdl2apc <- fixed(0.07); label("PDL2/PDL1 molecule ratio on APCcell Cheng 2014, PMID: 23417675 (unitless)")  # Supplementary Data 2 (r_PDL2APC = 0.07 dimensionless)
    apc_cd80_total <- fixed(80000); label("number of CD80 molecules per APC cell Jansson 2005, PMID: 16034096 (molecule)")  # Supplementary Data 2 (APC_CD80_total = 80000 molecule)
    apc_cd86_total <- fixed(860000); label("number of CD86 molecules per APC cell Jansson 2005, PMID: 16034096 (molecule)")  # Supplementary Data 2 (APC_CD86_total = 860000 molecule)
    k_th_act <- fixed(10); label("Rate of T helper cell activation Robertson-Tessi 2012, PMID: 22051568 (1/day)")  # Supplementary Data 2 (k_Th_act = 10 1/day)
    k_th_treg <- fixed(0.022); label("Th differentiation rate to Treg Robertson-Tessi 2012, PMID: 22051568 (1/day)")  # Supplementary Data 2 (k_Th_Treg = 0.022 1/day)
    k_tgfb_tsec <- fixed(1.2e-10); label("TGF secretion rate by Treg Liyanage 2002, PMID: 12193750 (nmol/cell/day)")  # Supplementary Data 2 (k_TGFb_Tsec = 1.2e-10 nanomole/cell/day)
    k_tgfb_deg <- fixed(14.3); label("TGF degradtion rate Robertson-Tessi 2012, PMID: 22051568 (1/day)")  # Supplementary Data 2 (k_TGFb_deg = 14.3 1/day)
    tgfb_50 <- fixed(0.07); label("Half-Maximal TGFb level for Th-to-Treg differentiation / chemoresistance deve... (nM)")  # Supplementary Data 2 (TGFb_50 = 0.07 nanomolarity)
    tgfb_50_teff <- fixed(0.14); label("Half-Maximal TGFb level for CD8 T cell inhibition Robertson-Tessi 2012, PMID:... (nM)")  # Supplementary Data 2 (TGFb_50_Teff = 0.14 nanomolarity)
    kc_rec <- fixed(20200000); label("Half-Maximal cancer cell number for T cell recruitment Phillis 2006, PMID: 16... (cell^2)")  # Supplementary Data 2 (Kc_rec = 20200000 cell^2)
    tgfbase <- fixed(0.016); label("Baseline TGFb level in breast tumor Ivanovic 2003, PMID: 12751375; Manuyakorn... (nM)")  # Supplementary Data 2 (TGFbase = 0.016 nanomolarity)
    k_ifng_sec <- fixed(5e-13); label("IFNg secretion rate by T helper cell Autenshlyus 2021, PMID: 34059727; Borj 2... (nmol/cell/day)")  # Supplementary Data 2 (k_IFNg_sec = 5e-13 nanomole/cell/day)
    k_ifng_deg <- fixed(7.68); label("IFNg degradation rate Hofstra 1998, PMID: 9806748 (1/day)")  # Supplementary Data 2 (k_IFNg_deg = 7.68 1/day)
    ifng_50_ind <- fixed(0.00296); label("Half-Maximal IFNg level for PD-L1 induction Shin 2017, PMID: 27903500 (nM)")  # Supplementary Data 2 (IFNg_50_ind = 2.96 picomolarity)
    k_ccl2_sec <- fixed(1.7e-12); label("rate of CCL2 secretion Huang 2007, PMID: 17257744; Dutta 2018, PMID: 29594759 (nmol/cell/day)")  # Supplementary Data 2 (k_CCL2_sec = 1.7e-12 nanomole/cell/day)
    k_ccl2_deg <- fixed(1.44); label("rate of CCL2 degradation Tanimoto 2007, PMID: 18089573 (1/day)")  # Supplementary Data 2 (k_CCL2_deg = 0.06 1/hour)
    ccl2_50 <- fixed(0.23); label("Half-maximal CCL2 level of MDSC recruitment Opalek 2007, PMID: 17888174; Erns... (nM)")  # Supplementary Data 2 (CCL2_50 = 0.23 nanomolarity)
    k_mdsc_mig <- fixed(1.1e+07); label("Rate of MDSC recruitment into the tumor Diaz-Montero 2009, PMID: 18446337; Hu... (cell/L/day)")  # Supplementary Data 2 (k_MDSC_mig = 11000 cell/(milliliter*day))
    k_mdsc_death <- fixed(0.015); label("Rate of MDSC death Lai 2018, PMID: 29735668 (1/day)")  # Supplementary Data 2 (k_MDSC_death = 0.015 1/day)
    k_no_deg <- fixed(135); label("rate of NO degradation Hakim 1996, PMID: 8953625 (1/day)")  # Supplementary Data 2 (k_NO_deg = 135 1/day)
    k_argi_deg <- fixed(0.173); label("rate of ArgI degradation Schimke 1964, PMID: 14257612 (1/day)")  # Supplementary Data 2 (k_ArgI_deg = 0.173 1/day)
    k_no_sec <- fixed(4.8e-07); label("rate of NO secretion from MDSCs Serafini 2008, PMID: 18593947 (nmol/cell/day)")  # Supplementary Data 2 (k_NO_sec = 4.8e-07 nanomole/cell/day)
    k_argi_sec <- fixed(1.4e-08); label("rate of ArgI secretion Serafini 2008, PMID: 18593947 (mU*L/cell/day)")  # Supplementary Data 2 (k_ArgI_sec = 0.014 (mU*microliter)/cell/day)
    argi_50_teff <- fixed(61.7); label("rate of ArgI-induced T cell death Serafini 2008, PMID: 18593947 (mU)")  # Supplementary Data 2 (ArgI_50_Teff = 61.7 mU)
    no_50_teff <- fixed(0.75); label("rate of NO-induced T cell death Serafini 2008, PMID: 18593947 (nM)")  # Supplementary Data 2 (NO_50_Teff = 0.75 nanomolarity)
    argi_50_treg <- fixed(22.1); label("Half-maximal ArgI level of Treg expansion estimated based on Serafini 2008, P... (mU)")  # Supplementary Data 2 (ArgI_50_Treg = 22.1 mU)
    k_mac_mig <- fixed(1.7e+08); label("Recruitment rate of macrophage into tumor compartment Yang 2018, PMID: 30026826 (cell/L/day)")  # Supplementary Data 2 (k_Mac_mig = 170000 cell/(milliliter*day))
    k_mac_death <- fixed(0.02); label("Death rate of macrophages into tumor compartment Ginhoux 2016, PMID: 26982352 (1/day)")  # Supplementary Data 2 (k_Mac_death = 0.02 1/day)
    k_tgfb_msec <- fixed(2e-11); label("Secretion rate of TGFb by macrophage in tumor compartment Matsuo 2000, PMID: ... (nmol/cell/day)")  # Supplementary Data 2 (k_TGFb_Msec = 2e-11 nanomole/cell/day)
    k_il12_sec <- fixed(8.5e-12); label("Secretion rate of IL-12 by mAPC in tumor compartment Heufler 1996, PMID: 8605935 (nmol/cell/day)")  # Supplementary Data 2 (k_IL12_sec = 8.5e-12 nanomole/cell/day)
    k_il12_msec <- fixed(5e-13); label("Secretion rate of IL-12 by macrophage in tumor compartment Clough 2007, PMID:... (nmol/cell/day)")  # Supplementary Data 2 (k_IL12_Msec = 5e-13 nanomole/cell/day)
    k_il12_deg <- fixed(0.5544); label("Degradation rate of IL-12 in tumor compartment Carreno 2000, PMID: 10707873 (1/day)")  # Supplementary Data 2 (k_IL12_deg = 0.0231 1/hour)
    k_il10_sec <- fixed(3e-12); label("Secretion rate of IL-10 by macrophage in tumor compartment Autenshlyus 2021, ... (nmol/cell/day)")  # Supplementary Data 2 (k_IL10_sec = 3e-12 nanomole/cell/day)
    k_il10_deg <- fixed(4); label("Degradation rate of IL-10 in tumor compartment Saxena 2015, PMID: 25481648 (1/day)")  # Supplementary Data 2 (k_IL10_deg = 4 1/day)
    k_m2_pol <- fixed(0.4); label("Rate of M1 to M2 macrophage polarization estimated assuming that polarization... (1/day)")  # Supplementary Data 2 (k_M2_pol = 0.4 1/day)
    k_m1_pol <- fixed(0.001); label("Rate of M2 to M1 macrophage polarization estimated based on the M1/M2 ratio, ... (1/day)")  # Supplementary Data 2 (k_M1_pol = 0.001 1/day)
    il10_50 <- fixed(0.008); label("Half-maximal IL10 level for M1 to M2 polarization / maintaining Treg function... (nM)")  # Supplementary Data 2 (IL10_50 = 8 picomolarity)
    il12_50 <- fixed(0.00014); label("Half-maximal IL-12 level for M2 to M1 macrophage polarization Altan-Bonnet 20... (nM)")  # Supplementary Data 2 (IL12_50 = 0.14 picomolarity)
    ifng_50 <- fixed(0.0029); label("Half-maximal IFNg level for M2 to M1 macrophage polarization Altan-Bonnet 201... (nM)")  # Supplementary Data 2 (IFNg_50 = 2.9 picomolarity)
    k_m1_phago <- fixed(0.33); label("Rate of M1 macrophage-mediated killing of cancer cell Pan 2020, PMID: 33365025 (1/day)")  # Supplementary Data 2 (k_M1_phago = 0.33 1/day)
    vol_mcell <- fixed(4.84904826081585e-12); label("Volume of a single macrophage cell Volume of a macrophage calculated based on... (L/cell)")  # Supplementary Data 2 (vol_Mcell = 4849.04826081585 micrometer^3/cell)
    kon_cd47_sirpa <- fixed(9e+06); label("kon of CD47-SIRPa binding Hayes 2020, PMID: 31964705 (1/(nM*dm*day))")  # Supplementary Data 2 (kon_CD47_SIRPa = 0.0625 1/(micromolarity*minute*nanometer))
    koff_cd47_sirpa <- fixed(432); label("koff of CD47-SIRPa binding Hayes 2020, PMID: 31964705 (1/day)")  # Supplementary Data 2 (koff_CD47_SIRPa = 0.3 1/minute)
    sirpa_50 <- fixed(3.7e+11); label("SIRPa occupancy for half-maximal CD47/SIRPa inhibition on phagocytosis of can... (molecule/dm^2)")  # Supplementary Data 2 (SIRPa_50 = 37 molecule/micrometer^2)
    n_sirpa <- fixed(2); label("Hill coefficient for CD47/SIRPa inhibition on phagocytosis of cancer cells by... (unitless)")  # Supplementary Data 2 (n_SIRPa = 2 dimensionless)
    c_cd47 <- fixed(5e+12); label("CD47 expression on cancer cells Basile1 2019 https://doi.org/10.1371/ journal... (molecule/dm^2)")  # Supplementary Data 2 (C_CD47 = 500 molecule/micrometer^2)
    m_pd1_total <- fixed(12500); label("PD-1 expression on macrophages estimated based on PD-1 expression on T cell C... (molecule)")  # Supplementary Data 2 (M_PD1_total = 12500 molecule)
    m_sirpa <- fixed(1e+12); label("SIRPa expression on macrophages Subramanian 2006, PMID: 16291597 (molecule/dm^2)")  # Supplementary Data 2 (M_SIRPa = 100 molecule/micrometer^2)
    a_macrophage <- fixed(1.3854423602331e-07); label("Surface area of the macrophage calculated based on the average macrophage dia... (dm^2)")  # Supplementary Data 2 (A_Mcell = 1385.4423602331 micrometer^2)
    il10_50_phago <- fixed(0.27); label("Half-maximal IL-10 level for phagocytosis by macrophage Bian 2016, PMID: 2757... (nM)")  # Supplementary Data 2 (IL10_50_phago = 270 picomolarity)
    k_mac_c <- fixed(2); label("Association coefficient for macrophage and cancer cell estimated (unitless)")  # Supplementary Data 2 (K_Mac_C = 2 dimensionless)
    sa_tcell <- fixed(1.51310411930437e-08); label("Surface area of the T cell calculated based on the average T cell diameter Ch... (dm^2)")  # Supplementary Data 2 (SA_Tcell = 151.310411930437 micrometer^2)
    a_cancer_cell_tcesyn <- fixed(9.0792027688745e-08); label("Surface area of the Cancer cell calculated based on the average Cancer cell d... (dm^2)")  # Supplementary Data 2 (SA_cell = 907.92027688745 micrometer^2)
    kon_cd3_teben <- fixed(0.864); label("kon of CD3-teben binding kon for CD3-teben Weddell 2023, doi.org/10.1002/psp4... (1/nM/day)")  # Supplementary Data 2 (kon_CD3_teben = 1e-05 1/(nanomolarity*second))
    kon_gp100_teben <- fixed(864); label("kon of gp100-teben binding kon for CD3-teben Weddell 2023, doi.org/10.1002/ps... (1/nM/day)")  # Supplementary Data 2 (kon_gp100_teben = 0.01 1/(nanomolarity*second))
    kon_cd3_teben2 <- fixed(28800000); label("kon of CD3-teben binding kon for CD3-teben Weddell 2023, doi.org/10.1002/psp4... (1/(nM*dm*day))")  # Supplementary Data 2 (kon_CD3_teben2 = 3.33333333333333e-06 1/(nanometer*nanomolarity*second))
    kon_gp100_teben2 <- fixed(2.88e+10); label("kon of gp100-teben binding kon for CD3-teben Weddell 2023, doi.org/10.1002/ps... (1/(nM*dm*day))")  # Supplementary Data 2 (kon_gp100_teben2 = 0.00333333333333333 1/(nanometer*nanomolarity*second))
    koff_cd3_teben <- fixed(32.832); label("koff of CD3-teben binding calculated based on the measured kd and kon Weddell... (1/day)")  # Supplementary Data 2 (koff_CD3_teben = 0.00038 1/second)
    koff_gp100_teben <- fixed(20.736); label("koff of gp100-teben binding calculated based on the measured kd and kon Wedde... (1/day)")  # Supplementary Data 2 (koff_gp100_teben = 0.00024 1/second)
    gp100_cd3_50 <- fixed(1e+10); label("gp100/CD3 concentration for half-maximal T cell inactivation Jonathan 2016 (molecule/dm^2)")  # Supplementary Data 2 (gp100_CD3_50 = 1 molecule/micrometer^2)
    n_gp100_cd3 <- fixed(4); label("Hill coefficient for gp100/CD3 half-maximal T cell inactivation estimated! (unitless)")  # Supplementary Data 2 (n_gp100_CD3 = 4 dimensionless)
    t1_cd3_total <- fixed(1e+05); label("concentration of CD3 on T1 cells Weddell 2023, doi.org/10.1002/psp4.12928 (molecule)")  # Supplementary Data 2 (T1_CD3_total = 1e+05 molecule)
    c1_gp100_total <- fixed(1e+05); label("number of gp100 molecules per C1 cell Weddell 2023, doi.org/10.1002/psp4.12928 (molecule)")  # Supplementary Data 2 (C1_gp100_total = 1e+05 molecule)
    t0_cd3_total <- fixed(1e+05); label("concentration of CD3 on T0 cells Weddell 2023, doi.org/10.1002/psp4.12928 (molecule)")  # Supplementary Data 2 (T0_CD3_total = 1e+05 molecule)
    k_c_btcell <- fixed(10); label("Rate of cancer cell death by TCE activated T cells assumed (1/day)")  # Supplementary Data 2 (k_C_BTcell = 10 1/day)
    k_c_btreg <- fixed(10); label("Rate of cancer cell death by TCE activated Tregs assumed (1/day)")  # Supplementary Data 2 (k_C_BTreg = 10 1/day)
    k_treg_tce <- fixed(0.1); label("Rate of T cell death by TCE activated Tregs guess (1/day)")  # Supplementary Data 2 (k_Treg_TCE = 0.1 1/day)
  })

  model({
    x_V_C_nT0 <- q_V_C_nT0
    x_V_C_T0 <- q_V_C_T0
    x_V_C_nT1 <- q_V_C_nT1
    x_V_C_T1 <- q_V_C_T1
    x_V_C_teben <- q_V_C_teben/vol_v_c
    x_V_C_Th <- q_V_C_Th
    x_V_P_nT0 <- q_V_P_nT0
    x_V_P_T0 <- q_V_P_T0
    x_V_P_nT1 <- q_V_P_nT1
    x_V_P_T1 <- q_V_P_T1
    x_V_P_teben <- q_V_P_teben/vol_v_p
    x_V_P_Th <- q_V_P_Th
    x_V_T_C_x <- q_V_T_C_x
    x_V_T_T1_exh <- q_V_T_T1_exh
    x_V_T_Th_exh <- q_V_T_Th_exh
    x_V_T_C1 <- q_V_T_C1
    x_V_T_T0 <- q_V_T_T0
    x_V_T_T1 <- q_V_T_T1
    x_V_T_APC <- q_V_T_APC
    x_V_T_mAPC <- q_V_T_mAPC
    x_V_T_Th <- q_V_T_Th
    x_V_T_MDSC <- q_V_T_MDSC
    x_V_T_Mac_M1 <- q_V_T_Mac_M1
    x_V_T_Mac_M2 <- q_V_T_Mac_M2
    x_V_LN_nT0 <- q_V_LN_nT0
    x_V_LN_aT0 <- q_V_LN_aT0
    x_V_LN_T0 <- q_V_LN_T0
    x_V_LN_IL2 <- q_V_LN_IL2/v_lymph_node_compartment
    x_V_LN_nT1 <- q_V_LN_nT1
    x_V_LN_aT1 <- q_V_LN_aT1
    x_V_LN_T1 <- q_V_LN_T1
    x_V_LN_APC <- q_V_LN_APC
    x_V_LN_mAPC <- q_V_LN_mAPC
    x_V_LN_teben <- q_V_LN_teben/v_lymph_node_compartment
    x_V_LN_aTh <- q_V_LN_aTh
    x_V_LN_Th <- q_V_LN_Th
    x_V_e_P0 <- q_V_e_P0/vol_v_e
    x_V_e_p0 <- q_V_e_p0/vol_v_e
    x_V_e_P1 <- q_V_e_P1/vol_v_e
    x_V_e_p1 <- q_V_e_p1/vol_v_e
    x_A_e_M1 <- q_A_e_M1/vol_a_e
    x_A_e_M1p0 <- q_A_e_M1p0/vol_a_e
    x_A_e_M1p1 <- q_A_e_M1p1/vol_a_e
    x_A_s_M1 <- q_A_s_M1/vol_a_s
    x_A_s_M1p0 <- q_A_s_M1p0/vol_a_s
    x_A_s_M1p1 <- q_A_s_M1p1/vol_a_s
    x_syn_T_C1_PD1_PDL1 <- q_syn_T_C1_PD1_PDL1/vol_syn_t_c1
    x_syn_T_C1_PD1_PDL2 <- q_syn_T_C1_PD1_PDL2/vol_syn_t_c1
    x_syn_T_C1_PD1 <- q_syn_T_C1_PD1/vol_syn_t_c1
    x_syn_T_C1_PDL1 <- q_syn_T_C1_PDL1/vol_syn_t_c1
    x_syn_T_C1_PDL2 <- q_syn_T_C1_PDL2/vol_syn_t_c1
    x_syn_T_C1_CD28_CD80 <- q_syn_T_C1_CD28_CD80/vol_syn_t_c1
    x_syn_T_C1_CD28_CD80_CD28 <- q_syn_T_C1_CD28_CD80_CD28/vol_syn_t_c1
    x_syn_T_C1_CD28_CD86 <- q_syn_T_C1_CD28_CD86/vol_syn_t_c1
    x_syn_T_C1_CD80_CTLA4 <- q_syn_T_C1_CD80_CTLA4/vol_syn_t_c1
    x_syn_T_C1_CD80_CTLA4_CD80 <- q_syn_T_C1_CD80_CTLA4_CD80/vol_syn_t_c1
    x_syn_T_C1_CTLA4_CD80_CTLA4 <- q_syn_T_C1_CTLA4_CD80_CTLA4/vol_syn_t_c1
    x_syn_T_C1_CD80_CTLA4_CD80_CTLA4 <- q_syn_T_C1_CD80_CTLA4_CD80_CTLA4/vol_syn_t_c1
    x_syn_T_C1_CD86_CTLA4 <- q_syn_T_C1_CD86_CTLA4/vol_syn_t_c1
    x_syn_T_C1_CD86_CTLA4_CD86 <- q_syn_T_C1_CD86_CTLA4_CD86/vol_syn_t_c1
    x_syn_T_C1_PDL1_CD80 <- q_syn_T_C1_PDL1_CD80/vol_syn_t_c1
    x_syn_T_C1_PDL1_CD80_CD28 <- q_syn_T_C1_PDL1_CD80_CD28/vol_syn_t_c1
    x_syn_T_C1_PDL1_CD80_CTLA4 <- q_syn_T_C1_PDL1_CD80_CTLA4/vol_syn_t_c1
    x_syn_T_C1_CD28 <- q_syn_T_C1_CD28/vol_syn_t_c1
    x_syn_T_C1_CTLA4 <- q_syn_T_C1_CTLA4/vol_syn_t_c1
    x_syn_T_C1_CD80 <- q_syn_T_C1_CD80/vol_syn_t_c1
    x_syn_T_C1_CD80m <- q_syn_T_C1_CD80m/vol_syn_t_c1
    x_syn_T_C1_CD86 <- q_syn_T_C1_CD86/vol_syn_t_c1
    x_syn_T_APC_PD1_PDL1 <- q_syn_T_APC_PD1_PDL1/vol_syn_t_apc
    x_syn_T_APC_PD1_PDL2 <- q_syn_T_APC_PD1_PDL2/vol_syn_t_apc
    x_syn_T_APC_PD1 <- q_syn_T_APC_PD1/vol_syn_t_apc
    x_syn_T_APC_PDL1 <- q_syn_T_APC_PDL1/vol_syn_t_apc
    x_syn_T_APC_PDL2 <- q_syn_T_APC_PDL2/vol_syn_t_apc
    x_syn_T_APC_CD28_CD80 <- q_syn_T_APC_CD28_CD80/vol_syn_t_apc
    x_syn_T_APC_CD28_CD80_CD28 <- q_syn_T_APC_CD28_CD80_CD28/vol_syn_t_apc
    x_syn_T_APC_CD28_CD86 <- q_syn_T_APC_CD28_CD86/vol_syn_t_apc
    x_syn_T_APC_CD80_CTLA4 <- q_syn_T_APC_CD80_CTLA4/vol_syn_t_apc
    x_syn_T_APC_CD80_CTLA4_CD80 <- q_syn_T_APC_CD80_CTLA4_CD80/vol_syn_t_apc
    x_syn_T_APC_CTLA4_CD80_CTLA4 <- q_syn_T_APC_CTLA4_CD80_CTLA4/vol_syn_t_apc
    x_syn_T_APC_CD80_CTLA4_CD80_CTLA4 <- q_syn_T_APC_CD80_CTLA4_CD80_CTLA4/vol_syn_t_apc
    x_syn_T_APC_CD86_CTLA4 <- q_syn_T_APC_CD86_CTLA4/vol_syn_t_apc
    x_syn_T_APC_CD86_CTLA4_CD86 <- q_syn_T_APC_CD86_CTLA4_CD86/vol_syn_t_apc
    x_syn_T_APC_PDL1_CD80 <- q_syn_T_APC_PDL1_CD80/vol_syn_t_apc
    x_syn_T_APC_PDL1_CD80_CD28 <- q_syn_T_APC_PDL1_CD80_CD28/vol_syn_t_apc
    x_syn_T_APC_PDL1_CD80_CTLA4 <- q_syn_T_APC_PDL1_CD80_CTLA4/vol_syn_t_apc
    x_syn_T_APC_CD28 <- q_syn_T_APC_CD28/vol_syn_t_apc
    x_syn_T_APC_CTLA4 <- q_syn_T_APC_CTLA4/vol_syn_t_apc
    x_syn_T_APC_CD80 <- q_syn_T_APC_CD80/vol_syn_t_apc
    x_syn_T_APC_CD80m <- q_syn_T_APC_CD80m/vol_syn_t_apc
    x_syn_T_APC_CD86 <- q_syn_T_APC_CD86/vol_syn_t_apc
    x_syn_M_C_CD47 <- q_syn_M_C_CD47/vol_syn_m_c
    x_syn_M_C_SIRPa <- q_syn_M_C_SIRPa/vol_syn_m_c
    x_syn_M_C_CD47_SIRPa <- q_syn_M_C_CD47_SIRPa/vol_syn_m_c
    x_syn_M_C_PD1_PDL1 <- q_syn_M_C_PD1_PDL1/vol_syn_m_c
    x_syn_M_C_PD1_PDL2 <- q_syn_M_C_PD1_PDL2/vol_syn_m_c
    x_syn_M_C_PD1 <- q_syn_M_C_PD1/vol_syn_m_c
    x_syn_M_C_PDL1 <- q_syn_M_C_PDL1/vol_syn_m_c
    x_syn_M_C_PDL2 <- q_syn_M_C_PDL2/vol_syn_m_c
    x_syn_M_C_PDL1_CD80 <- q_syn_M_C_PDL1_CD80/vol_syn_m_c
    x_syn_M_C_CD80 <- q_syn_M_C_CD80/vol_syn_m_c
    x_syn_M_C_CD80m <- q_syn_M_C_CD80m/vol_syn_m_c
    x_TCEsyn_T1_C1_gp100_teben <- q_TCEsyn_T1_C1_gp100_teben/vol_tcesyn_t1_c1
    x_TCEsyn_T1_C1_gp100_teben_CD3 <- q_TCEsyn_T1_C1_gp100_teben_CD3/vol_tcesyn_t1_c1
    x_TCEsyn_T1_C1_CD3_teben <- q_TCEsyn_T1_C1_CD3_teben/vol_tcesyn_t1_c1
    x_TCEsyn_T1_C1_gp100 <- q_TCEsyn_T1_C1_gp100/vol_tcesyn_t1_c1
    x_TCEsyn_T1_C1_CD3 <- q_TCEsyn_T1_C1_CD3/vol_tcesyn_t1_c1
    x_TCEsyn_T0_C1_gp100_teben <- q_TCEsyn_T0_C1_gp100_teben/vol_tcesyn_t0_c1
    x_TCEsyn_T0_C1_gp100_teben_CD3 <- q_TCEsyn_T0_C1_gp100_teben_CD3/vol_tcesyn_t0_c1
    x_TCEsyn_T0_C1_CD3_teben <- q_TCEsyn_T0_C1_CD3_teben/vol_tcesyn_t0_c1
    x_TCEsyn_T0_C1_gp100 <- q_TCEsyn_T0_C1_gp100/vol_tcesyn_t0_c1
    x_TCEsyn_T0_C1_CD3 <- q_TCEsyn_T0_C1_CD3/vol_tcesyn_t0_c1
    v6 <- kin_naive_t0_thymus/div_t0   # Supplementary Data 5 R6: Thymic output of naive T cell to blood
    v30 <- kin_naive_t1_thymus/div_t1   # Supplementary Data 5 R30: Thymic output of naive T cell to blood
    C_total <- 0 * unit_cell + x_V_T_C1   # Supplementary Data 6 rule 2
    T_total <- 0 * unit_cell + x_V_T_T0 + x_V_T_T1 + x_V_T_Th   # Supplementary Data 6 rule 3
    T_LN_total <- 0 * unit_cell + x_V_LN_T0 + x_V_LN_T1 + x_V_LN_Th   # Supplementary Data 6 rule 4
    Tregs_ <- x_V_T_T0   # Supplementary Data 6 rule 7
    N_aT <- n_generations_tcr + n_il2_cd8 * x_V_LN_IL2/(il2_50 + x_V_LN_IL2)   # Supplementary Data 6 rule 8
    N_aT0 <- n_generations_tcr + n_il2_cd4 * x_V_LN_IL2/(il2_50 + x_V_LN_IL2)   # Supplementary Data 6 rule 9
    H_APC <- n_sites_apc * x_V_LN_mAPC/(n_sites_apc * x_V_LN_mAPC + x_V_LN_nT0 * n_t0_clones + unit_cell)   # APC_module.m (replaces the duplicated Supplementary Data 6 rule 10)
    H_mAPC <- n_sites_apc * x_V_LN_mAPC/(n_sites_apc * x_V_LN_mAPC + x_V_LN_nT1 * n_t1_clones + unit_cell)   # Supplementary Data 6 rule 11
    H_APCh <- n_sites_apc * x_V_LN_mAPC/(n_sites_apc * x_V_LN_mAPC + x_V_LN_nT0 * n_t1_clones + unit_cell)   # Supplementary Data 6 rule 12
    pTCR_p0_MHC_total <- k_m1p0_tcr_off/(k_m1p0_tcr_off + k_m1p0_tcr_nonsignal) * (k_m1p0_tcr_p/(k_m1p0_tcr_off + k_m1p0_tcr_p))^n_m1p0_tcr * (0.5 * (x_A_s_M1p0/n_t0_clones + tcr_p0_total + k_m1p0_tcr_off/k_m1p0_tcr_on - tcr_p0_total * sqrt(((x_A_s_M1p0/n_t0_clones + tcr_p0_total + k_m1p0_tcr_off/k_m1p0_tcr_on)/tcr_p0_total)^2 - 4 * x_A_s_M1p0/n_t0_clones/tcr_p0_total)))   # Supplementary Data 6 rule 13
    pTCR_p1_MHC_total <- k_m1p1_tcr_off/(k_m1p1_tcr_off + k_m1p1_tcr_nonsignal) * (k_m1p1_tcr_p/(k_m1p1_tcr_off + k_m1p1_tcr_p))^n_m1p1_tcr * (0.5 * (x_A_s_M1p1/n_t1_clones + tcr_p1_total + k_m1p1_tcr_off/k_m1p1_tcr_on - tcr_p1_total * sqrt(((x_A_s_M1p1/n_t1_clones + tcr_p1_total + k_m1p1_tcr_off/k_m1p1_tcr_on)/tcr_p1_total)^2 - 4 * x_A_s_M1p1/n_t1_clones/tcr_p1_total)))   # Supplementary Data 6 rule 15
    x_syn_T_C1_PDL1_total <- x_syn_T_C1_PDL1 + x_syn_T_C1_PD1_PDL1 + x_syn_T_C1_PDL1_CD80 + x_syn_T_C1_PDL1_CD80_CD28 + x_syn_T_C1_PDL1_CD80_CTLA4   # Supplementary Data 6 rule 23
    x_syn_T_C1_PDL2_total <- x_syn_T_C1_PD1_PDL2 + x_syn_T_C1_PDL2   # Supplementary Data 6 rule 24
    H_PD1_C1 <- ((x_syn_T_C1_PD1_PDL1 + x_syn_T_C1_PD1_PDL2)/pd1_50)^n_pd1/(((x_syn_T_C1_PD1_PDL1 + x_syn_T_C1_PD1_PDL2)/pd1_50)^n_pd1 + 1)   # Supplementary Data 6 rule 27
    H_CD28_C1 <- ((x_syn_T_C1_CD28_CD80 + x_syn_T_C1_CD28_CD86 + 2 * x_syn_T_C1_CD28_CD80_CD28 + x_syn_T_C1_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x/(((x_syn_T_C1_CD28_CD80 + x_syn_T_C1_CD28_CD86 + 2 * x_syn_T_C1_CD28_CD80_CD28 + x_syn_T_C1_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x + 1)   # Supplementary Data 6 rule 28
    x_syn_T_APC_PDL1_total <- x_syn_T_APC_PDL1 + x_syn_T_APC_PD1_PDL1 + x_syn_T_APC_PDL1_CD80 + x_syn_T_APC_PDL1_CD80_CD28 + x_syn_T_APC_PDL1_CD80_CTLA4   # Supplementary Data 6 rule 35
    x_syn_T_APC_PDL2_total <- x_syn_T_APC_PD1_PDL2 + x_syn_T_APC_PDL2   # Supplementary Data 6 rule 36
    H_PD1_APC <- ((x_syn_T_APC_PD1_PDL1 + x_syn_T_APC_PD1_PDL2)/pd1_50)^n_pd1/(((x_syn_T_APC_PD1_PDL1 + x_syn_T_APC_PD1_PDL2)/pd1_50)^n_pd1 + 1)   # Supplementary Data 6 rule 39
    H_CD28_APC <- ((x_syn_T_APC_CD28_CD80 + x_syn_T_APC_CD28_CD86 + 2 * x_syn_T_APC_CD28_CD80_CD28 + x_syn_T_APC_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x/(((x_syn_T_APC_CD28_CD80 + x_syn_T_APC_CD28_CD86 + 2 * x_syn_T_APC_CD28_CD80_CD28 + x_syn_T_APC_PDL1_CD80_CD28)/cd28_cd8x_50)^n_cd28_cd8x + 1)   # Supplementary Data 6 rule 40
    N_aTh <- n_generations_tcr + n_il2_cd4 * x_V_LN_IL2/(il2_50 + x_V_LN_IL2)   # Supplementary Data 6 rule 43
    x_syn_M_C_PDL1_total <- x_syn_M_C_PDL1 + x_syn_M_C_PD1_PDL1 + x_syn_M_C_PDL1_CD80   # Supplementary Data 6 rule 53
    x_syn_M_C_PDL2_total <- x_syn_M_C_PD1_PDL2 + x_syn_M_C_PDL2   # Supplementary Data 6 rule 54
    H_SIRPa <- (x_syn_M_C_CD47_SIRPa/sirpa_50)^n_sirpa/((x_syn_M_C_CD47_SIRPa/sirpa_50)^n_sirpa + 1)   # Supplementary Data 6 rule 56
    H_PD1_M <- ((x_syn_M_C_PD1_PDL1 + x_syn_M_C_PD1_PDL2)/pd1_50)^n_pd1/(((x_syn_M_C_PD1_PDL1 + x_syn_M_C_PD1_PDL2)/pd1_50)^n_pd1 + 1)   # Supplementary Data 6 rule 57
    M_total <- x_V_T_Mac_M1 + x_V_T_Mac_M2   # Supplementary Data 6 rule 59
    H_gp100_C1_T1 <- ((x_TCEsyn_T1_C1_gp100_teben_CD3)/gp100_cd3_50)^n_gp100_cd3/(((x_TCEsyn_T1_C1_gp100_teben_CD3)/gp100_cd3_50)^n_gp100_cd3 + 1)   # Supplementary Data 6 rule 65
    H_gp100_C1_T0 <- ((x_TCEsyn_T0_C1_gp100_teben_CD3)/gp100_cd3_50)^n_gp100_cd3/(((x_TCEsyn_T0_C1_gp100_teben_CD3)/gp100_cd3_50)^n_gp100_cd3 + 1)   # Supplementary Data 6 rule 68
    v1 <- k_cell_clear * x_V_T_C_x   # Supplementary Data 5 R1: Clearance of dead cancer cells from tumor
    v2 <- k_cell_clear * x_V_T_T1_exh   # Supplementary Data 5 R2: Clearance of exhausted CD8 T cells from tumor
    v3 <- k_cell_clear * x_V_T_Th_exh   # Supplementary Data 5 R3: Clearance of exhausted CD4 T cells from tumor
    v5 <- k_c1_death * x_V_T_C1   # Supplementary Data 5 R5: Cancer cell death
    v7 <- k_nt0_pro/div_t0 * x_V_P_nT0/(km_nt0_pro/div_t0 + x_V_P_nT0)   # Supplementary Data 5 R7: Naive T cell proliferation in the peripheral compartment
    v8 <- k_nt0_pro/div_t0 * x_V_LN_nT0/(km_nt0_pro/div_t0 + x_V_LN_nT0)   # Supplementary Data 5 R8: Naive T cell proliferation in the TDLN compartment
    v9 <- k_nt0_death * x_V_P_nT0   # Supplementary Data 5 R9: Naive T cell death in the peripheral compartment
    v10 <- k_nt0_death * x_V_C_nT0   # Supplementary Data 5 R10: Naive T cell death in the central compartment
    v11 <- k_nt0_death * x_V_LN_nT0   # Supplementary Data 5 R11: Naive T cell death in the TDLN compartment
    v12 <- q_nT0_P_in * x_V_C_nT0   # Supplementary Data 5 R12: Naive T cell entry into the peripheral compartment
    v13 <- q_nT0_P_out * x_V_P_nT0   # Supplementary Data 5 R13: Naive T cell exit from the peripheral compartment
    v14 <- k_naive_t0_lymph_node_in * x_V_C_nT0   # Supplementary Data 5 R14: Naive T cell entry into the lymph node
    v15 <- k_naive_t0_lymph_node_out * x_V_LN_nT0   # Supplementary Data 5 R15: Naive T cell exit from the lymph node
    v18 <- k_t0_death * x_V_C_T0   # Supplementary Data 5 R18: T cell death in the central compartment
    v19 <- k_t0_death * x_V_P_T0   # Supplementary Data 5 R19: T cell death in the peripheral compartment
    v20 <- k_t0_death * x_V_LN_T0   # Supplementary Data 5 R20: T cell death in the lymph node compartment
    v21 <- k_t0_death * x_V_T_T0   # Supplementary Data 5 R21: T cell death in the tumor compartment
    v23 <- q_T0_P_in * x_V_C_T0   # Supplementary Data 5 R23: T cell transport into the peripheral compartment
    v24 <- q_T0_P_out * x_V_P_T0   # Supplementary Data 5 R24: T cell transport out of the peripheral compartment
    v26 <- k_t0_lymph_node_out * x_V_LN_T0   # Supplementary Data 5 R26: T cell transport out of the lymph node compartment
    v27 <- k_il2_deg * x_V_LN_IL2 * v_lymph_node_compartment   # Supplementary Data 5 R27: IL2 degradation
    v28 <- k_il2_cons * x_V_LN_T1 * x_V_LN_IL2/(il2_50 + x_V_LN_IL2)   # Supplementary Data 5 R28: IL2 consumption by T cells
    v29 <- k_il2_cons * x_V_LN_T0 * x_V_LN_IL2/(il2_50_treg + x_V_LN_IL2)   # Supplementary Data 5 R29: IL2 consumption by Tregs
    v31 <- k_nt1_pro/div_t1 * x_V_P_nT1/(km_nt1_pro/div_t1 + x_V_P_nT1)   # Supplementary Data 5 R31: Naive T cell proliferation in the peripheral compartment
    v32 <- k_nt1_pro/div_t1 * x_V_LN_nT1/(km_nt1_pro/div_t1 + x_V_LN_nT1)   # Supplementary Data 5 R32: Naive T cell proliferation in the TDLN compartment
    v33 <- k_nt1_death * x_V_P_nT1   # Supplementary Data 5 R33: Naive T cell death in the peripheral compartment
    v34 <- k_nt1_death * x_V_C_nT1   # Supplementary Data 5 R34: Naive T cell death in the central compartment
    v35 <- k_nt1_death * x_V_LN_nT1   # Supplementary Data 5 R35: Naive T cell death in the TDLN compartment
    v36 <- q_nT1_P_in * x_V_C_nT1   # Supplementary Data 5 R36: Naive T cell entry into the peripheral compartment
    v37 <- q_nT1_P_out * x_V_P_nT1   # Supplementary Data 5 R37: Naive T cell exit from the peripheral compartment
    v38 <- k_naive_t1_lymph_node_in * x_V_C_nT1   # Supplementary Data 5 R38: Naive T cell entry into the lymph node
    v39 <- k_naive_t1_lymph_node_out * x_V_LN_nT1   # Supplementary Data 5 R39: Naive T cell exit from the lymph node
    v42 <- k_t1_death * x_V_C_T1   # Supplementary Data 5 R42: T cell death in the central compartment
    v43 <- k_t1_death * x_V_P_T1   # Supplementary Data 5 R43: T cell death in the peripheral compartment
    v44 <- k_t1_death * x_V_LN_T1   # Supplementary Data 5 R44: T cell death in the lymph node compartment
    v45 <- k_t1_death * x_V_T_T1   # Supplementary Data 5 R45: T cell death in the tumor compartment
    v49 <- q_T1_P_in * x_V_C_T1   # Supplementary Data 5 R49: T cell transport into the peripheral compartment
    v50 <- q_T1_P_out * x_V_P_T1   # Supplementary Data 5 R50: T cell transport out of the peripheral compartment
    v52 <- k_t1_lymph_node_out * x_V_LN_T1   # Supplementary Data 5 R52: T cell transport out of the lymph node compartment
    v53 <- k_il2_sec * x_V_LN_aT1   # Supplementary Data 5 R53: IL2 secretion from activated T cells
    v56 <- k_apc_death * (apc0_ln * v_lymph_node_compartment - x_V_LN_APC)   # Supplementary Data 5 R56: APC recruitment/death in LN
    v58 <- k_apc_mig * x_V_T_mAPC   # Supplementary Data 5 R58: APC migration to the lymph node
    v59 <- k_mapc_death * x_V_T_mAPC   # Supplementary Data 5 R59: mAPC death in the tumour
    v60 <- k_mapc_death * x_V_LN_mAPC   # Supplementary Data 5 R60: mAPC death in the lymph node
    v61 <- kexternalization_mhc * x_A_e_M1 * vol_a_e - kint_mhc * x_A_s_M1 * vol_a_s   # Supplementary Data 5 R61: MHC translocation
    v65 <- k_antigen0_deg * x_V_e_P0 * vol_v_e   # Supplementary Data 5 R65: Antigen degradation in APC endosomes
    v66 <- k_epitope0_deg * x_V_e_p0 * vol_v_e   # Supplementary Data 5 R66: Epitope degradation in APC endosomes
    v67 <- k_p0_on * x_V_e_p0 * x_A_e_M1 * vol_a_e   # Supplementary Data 5 R67: Antigen-MHC binding in endosome
    v68 <- k_p0_d1 * k_p0_on * x_A_e_M1p0 * vol_a_e   # Supplementary Data 5 R68: Antigen-MHC unbinding in endosome
    v69 <- k_p0_d1 * k_p0_on * x_A_s_M1p0 * vol_a_s   # Supplementary Data 5 R69: Antigen-MHC unbinding on APC surface
    v70 <- kexternalization_mhc * x_A_e_M1p0 * vol_a_e   # Supplementary Data 5 R70: Antigen-MHC translocation
    v74 <- k_antigen1_deg * x_V_e_P1 * vol_v_e   # Supplementary Data 5 R74: Antigen degradation in APC endosomes
    v75 <- k_epitope1_deg * x_V_e_p1 * vol_v_e   # Supplementary Data 5 R75: Epitope degradation in APC endosomes
    v76 <- k_p1_on * x_V_e_p1 * x_A_e_M1 * vol_a_e   # Supplementary Data 5 R76: Antigen-MHC binding in endosome
    v77 <- k_p1_d1 * k_p1_on * x_A_e_M1p1 * vol_a_e   # Supplementary Data 5 R77: Antigen-MHC unbinding in endosome
    v78 <- k_p1_d1 * k_p1_on * x_A_s_M1p1 * vol_a_s   # Supplementary Data 5 R78: Antigen-MHC unbinding on APC surface
    v79 <- kexternalization_mhc * x_A_e_M1p1 * vol_a_e   # Supplementary Data 5 R79: Antigen-MHC translocation
    v80 <- q_P_teben * (x_V_C_teben/f_volume_available_c_teben - x_V_P_teben/f_volume_available_p_teben)   # Supplementary Data 5 R80: teben diffusive transport to peripheral compartment
    v82 <- q_lymph_node_teben * (x_V_C_teben/f_volume_available_c_teben - x_V_LN_teben/f_volume_available_ln_teben)   # Supplementary Data 5 R82: teben diffusive transport to lymph node compartment
    v85 <- k_cl_teben * x_V_C_teben   # Supplementary Data 5 R85: Drug clearance from central compartment
    v88 <- (kon_pd1_pdl1 * (x_syn_T_C1_PD1) * (x_syn_T_C1_PDL1))/avogadro_per_nmol - koff_pd1_pdl1 * x_syn_T_C1_PD1_PDL1   # Supplementary Data 5 R88: binding and unbinding of PD1 PDL1 in synapse
    v89 <- (kon_pd1_pdl2 * (x_syn_T_C1_PD1) * (x_syn_T_C1_PDL2))/avogadro_per_nmol - koff_pd1_pdl2 * x_syn_T_C1_PD1_PDL2   # Supplementary Data 5 R89: binding and unbinding of PD1 PDL2 in synapse
    v90 <- (2 * kon_cd28_cd80 * (x_syn_T_C1_CD28) * (x_syn_T_C1_CD80))/avogadro_per_nmol - koff_cd28_cd80 * x_syn_T_C1_CD28_CD80   # Supplementary Data 5 R90: binding and unbinding of CD28 and CD80 in synapse
    v91 <- (kon_cd28_cd80 * (x_syn_T_C1_CD28) * (x_syn_T_C1_CD28_CD80))/avogadro_per_nmol - 2 * koff_cd28_cd80 * x_syn_T_C1_CD28_CD80_CD28   # Supplementary Data 5 R91: binding and unbinding of CD28-CD80 and CD28 in synapse
    v92 <- (kon_cd28_cd86 * (x_syn_T_C1_CD28) * (x_syn_T_C1_CD86))/avogadro_per_nmol - koff_cd28_cd86 * x_syn_T_C1_CD28_CD86   # Supplementary Data 5 R92: binding and unbinding of CD28 and CD86 in synapse
    v93 <- (4 * kon_ctla4_cd80 * (x_syn_T_C1_CTLA4) * (x_syn_T_C1_CD80))/avogadro_per_nmol - koff_ctla4_cd80 * x_syn_T_C1_CD80_CTLA4   # Supplementary Data 5 R93: binding and unbinding of CTLA4 and CD80 in synapse
    v94 <- (2 * kon_ctla4_cd80 * (x_syn_T_C1_CTLA4) * (x_syn_T_C1_CD80_CTLA4))/avogadro_per_nmol - 2 * koff_ctla4_cd80 * x_syn_T_C1_CTLA4_CD80_CTLA4   # Supplementary Data 5 R94: binding and unbinding of CTLA4 and CD80-CTLA4 in synapse
    v95 <- (4 * kon_ctla4_cd80 * (x_syn_T_C1_CD80) * (x_syn_T_C1_CTLA4_CD80_CTLA4))/avogadro_per_nmol - koff_ctla4_cd80 * x_syn_T_C1_CD80_CTLA4_CD80_CTLA4   # Supplementary Data 5 R95: binding and unbinding of CD80 and CTLA4-CD80-CTLA4 in synapse
    v96 <- (2 * kon_ctla4_cd80 * (x_syn_T_C1_CD80_CTLA4) * (x_syn_T_C1_CD80))/avogadro_per_nmol - 2 * koff_ctla4_cd80 * x_syn_T_C1_CD80_CTLA4_CD80   # Supplementary Data 5 R96: binding and unbinding of CD80-CTLA4 and CD80 in synapse
    v97 <- (4 * kon_ctla4_cd80 * (x_syn_T_C1_CTLA4) * (x_syn_T_C1_CD80_CTLA4_CD80))/avogadro_per_nmol - koff_ctla4_cd80 * x_syn_T_C1_CD80_CTLA4_CD80_CTLA4   # Supplementary Data 5 R97: binding and unbinding of CTLA4 and CD80-CTLA4-CD80 in synapse
    v98 <- (2 * kon_ctla4_cd86 * (x_syn_T_C1_CTLA4) * (x_syn_T_C1_CD86))/avogadro_per_nmol - koff_ctla4_cd86 * x_syn_T_C1_CD86_CTLA4   # Supplementary Data 5 R98: binding and unbinding of CTLA4 and CD86 in synapse
    v99 <- (kon_ctla4_cd86 * (x_syn_T_C1_CD86_CTLA4) * (x_syn_T_C1_CD86))/avogadro_per_nmol - 2 * koff_ctla4_cd86 * x_syn_T_C1_CD86_CTLA4_CD86   # Supplementary Data 5 R99: binding and unbinding of CD86-CTLA4 and CD86 in synapse
    v100 <- (kon_cd80_cd80 * (x_syn_T_C1_CD80m) * (x_syn_T_C1_CD80m))/avogadro_per_nmol - koff_cd80_cd80 * x_syn_T_C1_CD80   # Supplementary Data 5 R100: self-association and dissociation of CD80 monomers in synapse
    v101 <- (kon_cd80_pdl1 * (x_syn_T_C1_CD80m) * (x_syn_T_C1_PDL1))/avogadro_per_nmol - koff_cd80_pdl1 * x_syn_T_C1_PDL1_CD80   # Supplementary Data 5 R101: binding and unbinding of CD80 and PDL1 in synapse
    v102 <- (kon_cd28_cd80 * (x_syn_T_C1_PDL1_CD80) * (x_syn_T_C1_CD28))/avogadro_per_nmol - koff_cd28_cd80 * x_syn_T_C1_PDL1_CD80_CD28   # Supplementary Data 5 R102: binding and unbinding of PDL1-CD80 and CD28 in synapse
    v103 <- (2 * kon_ctla4_cd80 * (x_syn_T_C1_PDL1_CD80) * (x_syn_T_C1_CTLA4))/avogadro_per_nmol - koff_ctla4_cd80 * x_syn_T_C1_PDL1_CD80_CTLA4   # Supplementary Data 5 R103: binding and unbinding of PDL1-CD80 and CTLA4 in synapse
    v108 <- (kon_pd1_pdl1 * (x_syn_T_APC_PD1) * (x_syn_T_APC_PDL1))/avogadro_per_nmol - koff_pd1_pdl1 * x_syn_T_APC_PD1_PDL1   # Supplementary Data 5 R108: binding and unbinding of PD1 PDL1 in synapse
    v109 <- (kon_pd1_pdl2 * (x_syn_T_APC_PD1) * (x_syn_T_APC_PDL2))/avogadro_per_nmol - koff_pd1_pdl2 * x_syn_T_APC_PD1_PDL2   # Supplementary Data 5 R109: binding and unbinding of PD1 PDL2 in synapse
    v110 <- (2 * kon_cd28_cd80 * (x_syn_T_APC_CD28) * (x_syn_T_APC_CD80))/avogadro_per_nmol - koff_cd28_cd80 * x_syn_T_APC_CD28_CD80   # Supplementary Data 5 R110: binding and unbinding of CD28 and CD80 in synapse
    v111 <- (kon_cd28_cd80 * (x_syn_T_APC_CD28) * (x_syn_T_APC_CD28_CD80))/avogadro_per_nmol - 2 * koff_cd28_cd80 * x_syn_T_APC_CD28_CD80_CD28   # Supplementary Data 5 R111: binding and unbinding of CD28-CD80 and CD28 in synapse
    v112 <- (kon_cd28_cd86 * (x_syn_T_APC_CD28) * (x_syn_T_APC_CD86))/avogadro_per_nmol - koff_cd28_cd86 * x_syn_T_APC_CD28_CD86   # Supplementary Data 5 R112: binding and unbinding of CD28 and CD86 in synapse
    v113 <- (4 * kon_ctla4_cd80 * (x_syn_T_APC_CTLA4) * (x_syn_T_APC_CD80))/avogadro_per_nmol - koff_ctla4_cd80 * x_syn_T_APC_CD80_CTLA4   # Supplementary Data 5 R113: binding and unbinding of CTLA4 and CD80 in synapse
    v114 <- (2 * kon_ctla4_cd80 * (x_syn_T_APC_CTLA4) * (x_syn_T_APC_CD80_CTLA4))/avogadro_per_nmol - 2 * koff_ctla4_cd80 * x_syn_T_APC_CTLA4_CD80_CTLA4   # Supplementary Data 5 R114: binding and unbinding of CTLA4 and CD80-CTLA4 in synapse
    v115 <- (4 * kon_ctla4_cd80 * (x_syn_T_APC_CD80) * (x_syn_T_APC_CTLA4_CD80_CTLA4))/avogadro_per_nmol - koff_ctla4_cd80 * x_syn_T_APC_CD80_CTLA4_CD80_CTLA4   # Supplementary Data 5 R115: binding and unbinding of CD80 and CTLA4-CD80-CTLA4 in synapse
    v116 <- (2 * kon_ctla4_cd80 * (x_syn_T_APC_CD80_CTLA4) * (x_syn_T_APC_CD80))/avogadro_per_nmol - 2 * koff_ctla4_cd80 * x_syn_T_APC_CD80_CTLA4_CD80   # Supplementary Data 5 R116: binding and unbinding of CD80-CTLA4 and CD80 in synapse
    v117 <- (4 * kon_ctla4_cd80 * (x_syn_T_APC_CTLA4) * (x_syn_T_APC_CD80_CTLA4_CD80))/avogadro_per_nmol - koff_ctla4_cd80 * x_syn_T_APC_CD80_CTLA4_CD80_CTLA4   # Supplementary Data 5 R117: binding and unbinding of CTLA4 and CD80-CTLA4-CD80 in synapse
    v118 <- (2 * kon_ctla4_cd86 * (x_syn_T_APC_CTLA4) * (x_syn_T_APC_CD86))/avogadro_per_nmol - koff_ctla4_cd86 * x_syn_T_APC_CD86_CTLA4   # Supplementary Data 5 R118: binding and unbinding of CTLA4 and CD86 in synapse
    v119 <- (kon_ctla4_cd86 * (x_syn_T_APC_CD86_CTLA4) * (x_syn_T_APC_CD86))/avogadro_per_nmol - 2 * koff_ctla4_cd86 * x_syn_T_APC_CD86_CTLA4_CD86   # Supplementary Data 5 R119: binding and unbinding of CD86-CTLA4 and CD86 in synapse
    v120 <- (kon_cd80_cd80 * (x_syn_T_APC_CD80m) * (x_syn_T_APC_CD80m))/avogadro_per_nmol - koff_cd80_cd80 * x_syn_T_APC_CD80   # Supplementary Data 5 R120: self-association and dissociation of CD80 monomers in synapse
    v121 <- (kon_cd80_pdl1 * (x_syn_T_APC_CD80m) * (x_syn_T_APC_PDL1))/avogadro_per_nmol - koff_cd80_pdl1 * x_syn_T_APC_PDL1_CD80   # Supplementary Data 5 R121: binding and unbinding of CD80 and PDL1 in synapse
    v122 <- (kon_cd28_cd80 * (x_syn_T_APC_PDL1_CD80) * (x_syn_T_APC_CD28))/avogadro_per_nmol - koff_cd28_cd80 * x_syn_T_APC_PDL1_CD80_CD28   # Supplementary Data 5 R122: binding and unbinding of PDL1-CD80 and CD28 in synapse
    v123 <- (2 * kon_ctla4_cd80 * (x_syn_T_APC_PDL1_CD80) * (x_syn_T_APC_CTLA4))/avogadro_per_nmol - koff_ctla4_cd80 * x_syn_T_APC_PDL1_CD80_CTLA4   # Supplementary Data 5 R123: binding and unbinding of PDL1-CD80 and CTLA4 in synapse
    v127 <- k_t0_death * x_V_C_Th   # Supplementary Data 5 R127: T cell death in the central compartment
    v128 <- k_t0_death * x_V_P_Th   # Supplementary Data 5 R128: T cell death in the peripheral compartment
    v129 <- k_t0_death * x_V_LN_Th   # Supplementary Data 5 R129: T cell death in the lymph node compartment
    v130 <- k_t0_death * x_V_T_Th   # Supplementary Data 5 R130: T cell death in the tumor compartment
    v132 <- q_T0_P_in * x_V_C_Th   # Supplementary Data 5 R132: T cell transport into the peripheral compartment
    v133 <- q_T0_P_out * x_V_P_Th   # Supplementary Data 5 R133: T cell transport out of the peripheral compartment
    v135 <- k_t0_lymph_node_out * x_V_LN_Th   # Supplementary Data 5 R135: T cell transport out of the lymph node compartment
    v136 <- k_il2_sec * x_V_LN_aTh   # Supplementary Data 5 R136: IL2 secretion from activated T cells
    v138 <- k_tgfb_tsec * x_V_T_T0   # Supplementary Data 5 R138: TGFb secretion from activated T cells in tumor
    v139 <- k_ifng_sec * x_V_T_Th   # Supplementary Data 5 R139: IFNg secretion from T helper cells in tumor
    v144 <- k_mdsc_death * x_V_T_MDSC   # Supplementary Data 5 R144: MDSC death in the tumor compartment
    v148 <- k_no_sec * x_V_T_MDSC   # Supplementary Data 5 R148: NO secretion from MDSC
    v149 <- k_argi_sec * x_V_T_MDSC   # Supplementary Data 5 R149: ArgI secretion from MDSC
    v153 <- k_mac_death * x_V_T_Mac_M1   # Supplementary Data 5 R153: Death of macrophage in tumor
    v154 <- k_mac_death * x_V_T_Mac_M2   # Supplementary Data 5 R154: Death of macrophage in tumor
    v155 <- k_il12_sec * x_V_T_mAPC   # Supplementary Data 5 R155: Secretion of IL-12 by APC in the tumor
    v156 <- k_il12_msec * x_V_T_Mac_M1   # Supplementary Data 5 R156: Secretion of IL-12 by macrophage in tumor
    v158 <- k_tgfb_msec * x_V_T_Mac_M2   # Supplementary Data 5 R158: Secretion of TGFb by macrophage in tumor
    v159 <- k_il10_sec * x_V_T_Mac_M2   # Supplementary Data 5 R159: Secretion of IL-10 by macrophage in tumor
    v167 <- (kon_pd1_pdl1 * (x_syn_M_C_PD1) * (x_syn_M_C_PDL1))/avogadro_per_nmol - koff_pd1_pdl1 * x_syn_M_C_PD1_PDL1   # Supplementary Data 5 R167: binding and unbinding of PD1 PDL1 in synapse
    v168 <- (kon_pd1_pdl2 * (x_syn_M_C_PD1) * (x_syn_M_C_PDL2))/avogadro_per_nmol - koff_pd1_pdl2 * x_syn_M_C_PD1_PDL2   # Supplementary Data 5 R168: binding and unbinding of PD1 PDL2 in synapse
    v169 <- (kon_cd80_cd80 * (x_syn_M_C_CD80m) * (x_syn_M_C_CD80m))/avogadro_per_nmol - koff_cd80_cd80 * x_syn_M_C_CD80   # Supplementary Data 5 R169: self-association and dissociation of CD80 monomers in synapse
    v170 <- (kon_cd80_pdl1 * (x_syn_M_C_CD80m) * (x_syn_M_C_PDL1))/avogadro_per_nmol - koff_cd80_pdl1 * x_syn_M_C_PDL1_CD80   # Supplementary Data 5 R170: binding and unbinding of CD80 and PDL1 in synapse
    v173 <- (1e-04 * kon_cd3_teben2 * (x_TCEsyn_T1_C1_CD3 * x_TCEsyn_T1_C1_gp100_teben))/avogadro_per_nmol - koff_cd3_teben * x_TCEsyn_T1_C1_gp100_teben_CD3   # Supplementary Data 5 R173: binding and unbinding of CD3 to gp100_teben on in synapse
    v175 <- (1e-04 * kon_gp100_teben2 * (x_TCEsyn_T1_C1_CD3_teben) * (x_TCEsyn_T1_C1_gp100))/avogadro_per_nmol - koff_gp100_teben * x_TCEsyn_T1_C1_gp100_teben_CD3   # Supplementary Data 5 R175: binding and unbinding of gp100 to CD3_teben on in synapse
    v177 <- (1e-04 * kon_cd3_teben2 * (x_TCEsyn_T0_C1_CD3 * x_TCEsyn_T0_C1_gp100_teben))/avogadro_per_nmol - koff_cd3_teben * x_TCEsyn_T0_C1_gp100_teben_CD3   # Supplementary Data 5 R177: binding and unbinding of CD3 to gp100_teben on in synapse
    v179 <- (1e-04 * kon_gp100_teben2 * (x_TCEsyn_T0_C1_CD3_teben) * (x_TCEsyn_T0_C1_gp100))/avogadro_per_nmol - koff_gp100_teben * x_TCEsyn_T0_C1_gp100_teben_CD3   # Supplementary Data 5 R179: binding and unbinding of gp100 to CD3_teben on in synapse
    vc11 <- (kon_cd47_sirpa * (x_syn_M_C_CD47) * (x_syn_M_C_SIRPa))/avogadro_per_nmol - koff_cd47_sirpa * x_syn_M_C_CD47_SIRPa   # restored from phagocytosis_module.m: binding and unbinding of CD47 and SIRPa in synapse
    H_P0 <- pTCR_p0_MHC_total/(pTCR_p0_MHC_total + p0_50)   # Supplementary Data 6 rule 14
    H_P1 <- pTCR_p1_MHC_total/(pTCR_p1_MHC_total + p1_50)   # Supplementary Data 6 rule 16
    H_Mac_C <- 1 - (1 - H_SIRPa) * (1 - H_PD1_M)   # Supplementary Data 6 rule 58
    vol_V_T <- (((x_V_T_C_x + C_total) * vol_cell + (x_V_T_T1_exh + x_V_T_Th_exh + T_total) * vol_tcell)/void_frac_tumor + M_total * vol_mcell/void_frac_tumor)   # Supplementary Data 6 rule 1
    k_C1_therapy <- 0/unit_day + k_c_btcell * x_V_T_T1/(k_t_c * x_V_T_C1 + x_V_T_T1 + unit_cell) * x_V_T_T1/(x_V_T_T1 + k_t_treg * Tregs_ + unit_cell) * H_gp100_C1_T1 + k_c_btreg * x_V_T_T1/(k_t_c * x_V_T_C1 + x_V_T_C1 + unit_cell) * x_V_T_C1/(x_V_T_C1 + k_t_treg * Tregs_ + unit_cell) * H_gp100_C1_T0   # Supplementary Data 6 rule 6
    v4 <- k_c1_growth * x_V_T_C1 * (1 - C_total/c_max)   # Supplementary Data 5 R4: Cancer cell growth
    v17 <- k_t0_pro/N_aT0 * 2^(N_aT0) * x_V_LN_aT0   # Supplementary Data 5 R17: aT0 cell proliferation
    v22 <- k_cell_clear * x_V_T_T0 * (kc_rec/(C_total^2 + kc_rec))   # Supplementary Data 5 R22: T cell clearance upon antigen clearance
    v41 <- k_t1_pro/N_aT * 2^(N_aT) * x_V_LN_aT1   # Supplementary Data 5 R41: aT1 cell proliferation
    v46 <- k_cell_clear * x_V_T_T1 * (kc_rec/(C_total^2 + kc_rec))   # Supplementary Data 5 R46: T cell clearance upon antigen clearance
    v48 <- kdeath_tcell_exhaustion * x_V_T_T1 * C_total/(C_total + x_V_T_T1 + unit_cell) * H_PD1_C1   # Supplementary Data 5 R48: T cell death from cancer
    v106 <- k_in_pdl1 * (apc_pdl1_base/a_cancer_cell - x_syn_T_APC_PDL1_total)   # Supplementary Data 5 R106: Translocation of PDL1 between cell surface and cytoplasm
    v107 <- k_in_pdl1 * (apc_pdl1_base/a_cancer_cell * r_pdl2apc - x_syn_T_APC_PDL2_total)   # Supplementary Data 5 R107: Translocation of PDL2 between cell surface and cytoplasm
    v124 <- (k_t0_pro/N_aTh) * x_V_LN_aTh   # Supplementary Data 5 R124, reactant side per Th_module.m: aTh cell proliferation
    v125 <- (k_t0_pro/N_aTh) * 2^N_aTh * x_V_LN_aTh   # Supplementary Data 5 R125: aTh cell proliferation
    v131 <- k_cell_clear * x_V_T_Th * (kc_rec/(C_total^2 + kc_rec))   # Supplementary Data 5 R131: T cell clearance upon antigen clearance
    v141 <- k_ccl2_sec * C_total   # Supplementary Data 5 R141: CCL2 secretion by MDSCs and cancer cells
    v145 <- k_cell_clear * x_V_T_MDSC * (kc_rec/(C_total^2 + kc_rec))   # Supplementary Data 5 R145: MDSC death upon tumor eradication
    v151 <- k_cell_clear * x_V_T_Mac_M1 * (kc_rec/(C_total^2 + kc_rec))   # Supplementary Data 5 R151: Macrophage death upon tumor eradication
    v152 <- k_cell_clear * x_V_T_Mac_M2 * (kc_rec/(C_total^2 + kc_rec))   # Supplementary Data 5 R152: Macrophage death upon tumor eradication
    v165 <- k_in_pdl1 * (c1_pdl1_base/a_cancer_cell - x_syn_M_C_PDL1_total)   # Supplementary Data 5 R165: Translocation of PDL1 between cell surface and cytoplasm
    v166 <- k_in_pdl1 * (c1_pdl1_base/a_cancer_cell * r_pdl2c1 - x_syn_M_C_PDL2_total)   # Supplementary Data 5 R166: Translocation of PDL2 between cell surface and cytoplasm
    v180 <- k_treg_tce * x_V_T_T1 * Tregs_/(x_V_T_T1 + Tregs_ + unit_cell) * H_gp100_C1_T0   # Supplementary Data 5 R180: TCEs mediated T cell death from Tregs
    v181 <- k_c_btcell * x_V_T_T1 * x_V_T_C1/(k_t_c * x_V_T_C1 + x_V_T_T1 + unit_cell) * x_V_T_T1/(x_V_T_T1 + k_t_treg * Tregs_ + unit_cell) * H_gp100_C1_T1 + k_c_btreg * x_V_T_T1 * x_V_T_C1/(k_t_c * x_V_T_C1 + x_V_T_C1 + unit_cell) * x_V_T_C1/(x_V_T_C1 + k_t_treg * Tregs_ + unit_cell) * H_gp100_C1_T0   # Supplementary Data 5 R181: TCEs Mediated Cancer cell killing by T cells
    vc2 <- k_t0_pro/N_aT0 * x_V_LN_aT0   # restored from Treg_module.m: aT0 cell proliferation aT0 consumed
    vc4 <- k_t1_pro/N_aT * x_V_LN_aT1   # restored from Teff_module.m: aT1 cell proliferation aT1 consumed
    vc9 <- k_in_pdl1 * (c1_pdl1_base/a_cancer_cell - x_syn_T_C1_PDL1_total)   # restored from checkpoint_module.m: Translocation of PDL1 between cell surface and cytoplasm
    vc10 <- k_in_pdl1 * (c1_pdl1_base/a_cancer_cell * r_pdl2c1 - x_syn_T_C1_PDL2_total)   # restored from checkpoint_module.m: Translocation of PDL2 between cell surface and cytoplasm
    x_V_T_P0 <- q_V_T_P0/vol_V_T
    x_V_T_P1 <- q_V_T_P1/vol_V_T
    x_V_T_teben <- q_V_T_teben/vol_V_T
    x_V_T_TGFb <- q_V_T_TGFb/vol_V_T
    x_V_T_IFNg <- q_V_T_IFNg/vol_V_T
    x_V_T_NO <- q_V_T_NO/vol_V_T
    x_V_T_ArgI <- q_V_T_ArgI/vol_V_T
    x_V_T_CCL2 <- q_V_T_CCL2/vol_V_T
    x_V_T_IL12 <- q_V_T_IL12/vol_V_T
    x_V_T_IL10 <- q_V_T_IL10/vol_V_T
    v16 <- k_t0_act * H_APC * H_P0 * x_V_LN_nT0 * n_t0_clones   # Supplementary Data 5 R16: Naive T cell activation
    v25 <- q_T0_T_in * vol_V_T * x_V_C_T0 * (C_total^2/(C_total^2 + kc_rec))   # Supplementary Data 5 R25: T cell transport into the tumor compartment
    v40 <- k_t1_act * H_mAPC * H_P1 * x_V_LN_nT1 * n_t1_clones   # Supplementary Data 5 R40: Naive T cell activation
    v51 <- q_T1_T_in * vol_V_T * x_V_C_T1 * (C_total^2/(C_total^2 + kc_rec))   # Supplementary Data 5 R51: T cell transport into the tumor compartment
    v55 <- k_apc_death * (apc0_t * vol_V_T - x_V_T_APC)   # Supplementary Data 5 R55: APC recruitment/death in the tumour
    v84 <- q_LD_teben * vol_V_T * x_V_LN_teben/f_volume_available_ln_teben   # Supplementary Data 5 R84: teben convective transport from lymph node to central
    v134 <- q_T0_T_in * vol_V_T * x_V_C_Th * (C_total^2/(C_total^2 + kc_rec))   # Supplementary Data 5 R134: T cell transport into the tumor compartment
    vc1 <- k_t0_act * H_APC * H_P0 * x_V_LN_nT0   # restored from Treg_module.m: Naive T cell activation nT0 consumed
    vc3 <- k_t1_act * H_mAPC * H_P1 * x_V_LN_nT1   # restored from Teff_module.m: Naive T cell activation nT1 consumed
    vc5 <- k_th_act * H_APCh * H_P1 * x_V_LN_nT0   # restored from Th_module.m: Naive T cell activation into helper T cells nT0 consumed
    vc6 <- k_th_act * H_APCh * H_P1 * x_V_LN_nT0 * n_t1_clones   # restored from Th_module.m: Naive T cell activation into helper T cells
    H_TGFb <- x_V_T_TGFb/(x_V_T_TGFb + tgfb_50)   # Supplementary Data 6 rule 41
    H_TGFb_Teff <- x_V_T_TGFb/(x_V_T_TGFb + tgfb_50_teff)   # Supplementary Data 6 rule 42
    H_NO <- x_V_T_NO/(no_50_teff + x_V_T_NO)   # Supplementary Data 6 rule 44
    H_ArgI_Teff <- x_V_T_ArgI/(argi_50_teff + x_V_T_ArgI)   # Supplementary Data 6 rule 45
    H_ArgI_Treg <- x_V_T_ArgI/(argi_50_treg + x_V_T_ArgI)   # Supplementary Data 6 rule 46
    H_IL10 <- x_V_T_IL10/(il10_50 + x_V_T_IL10)   # Supplementary Data 6 rule 60
    H_IL10_phago <- x_V_T_IL10/(il10_50_phago + x_V_T_IL10)   # Supplementary Data 6 rule 61
    H_IL12 <- x_V_T_IL12/(il12_50 + x_V_T_IL12)   # Supplementary Data 6 rule 62
    v63 <- k_xp0_deg * x_V_T_P0 * vol_V_T   # Supplementary Data 5 R63: Free antigen degradation
    v64 <- k_p0_up * unit_cell * x_V_T_P0 * vol_v_e   # Supplementary Data 5 R64: Antigen uptake by mature antigen presenting cells
    v72 <- k_xp1_deg * x_V_T_P1 * vol_V_T   # Supplementary Data 5 R72: Free antigen degradation
    v73 <- k_p1_up * unit_cell * x_V_T_P1 * vol_v_e   # Supplementary Data 5 R73: Antigen uptake by mature antigen presenting cells
    v81 <- q_T_teben * (x_V_C_teben/f_volume_available_c_teben - x_V_T_teben/f_volume_available_t_teben)   # Supplementary Data 5 R81: teben diffusive transport to tumor compartment
    v83 <- q_LD_teben * vol_V_T * x_V_T_teben/f_volume_available_t_teben   # Supplementary Data 5 R83: teben convective transport from tumor to lymph node
    v86 <- k_out_pdl1 * x_V_T_IFNg/(x_V_T_IFNg + ifng_50_ind) * (1 - x_syn_T_C1_PDL1_total/(c1_pdl1_base * r_pdl1_ifng/a_cancer_cell))   # Supplementary Data 5 R86: Translocation of PDL1 between cell surface and cytoplasm
    v87 <- k_out_pdl1 * r_pdl2c1 * x_V_T_IFNg/(x_V_T_IFNg + ifng_50_ind) * (1 - x_syn_T_C1_PDL2_total/(c1_pdl1_base * r_pdl1_ifng/a_cancer_cell * r_pdl2c1))   # Supplementary Data 5 R87: Translocation of PDL2 between cell surface and cytoplasm
    v104 <- k_out_pdl1 * x_V_T_IFNg/(x_V_T_IFNg + ifng_50_ind) * (1 - x_syn_T_APC_PDL1_total/(apc_pdl1_base * r_pdl1_ifng/a_cancer_cell))   # Supplementary Data 5 R104: Translocation of PDL1 between cell surface and cytoplasm
    v105 <- k_out_pdl1 * r_pdl2apc * x_V_T_IFNg/(x_V_T_IFNg + ifng_50_ind) * (1 - x_syn_T_APC_PDL2_total/(apc_pdl1_base * r_pdl1_ifng/a_cancer_cell * r_pdl2apc))   # Supplementary Data 5 R105: Translocation of PDL2 between cell surface and cytoplasm
    v137 <- k_tgfb_deg * (tgfbase - x_V_T_TGFb) * vol_V_T   # Supplementary Data 5 R137: TGFb secretion by triple-negative breast cancer cells
    v140 <- k_ifng_deg * x_V_T_IFNg   # Supplementary Data 5 R140: IFNg degradtion in tumor
    v142 <- k_ccl2_deg * x_V_T_CCL2   # Supplementary Data 5 R142: CCL2 degradation
    v143 <- k_mdsc_mig * vol_V_T * (x_V_T_CCL2/(x_V_T_CCL2 + ccl2_50))   # Supplementary Data 5 R143: Recruitment of macrophage to tumor
    v146 <- k_no_deg * x_V_T_NO   # Supplementary Data 5 R146: NO degradation
    v147 <- k_argi_deg * x_V_T_ArgI   # Supplementary Data 5 R147: ArgI degradation
    v150 <- k_mac_mig * vol_V_T * (x_V_T_CCL2/(x_V_T_CCL2 + ccl2_50))   # Supplementary Data 5 R150: Recruitment of pro-inflammatory M1 macrophage to tumor
    v157 <- k_il12_deg * x_V_T_IL12   # Supplementary Data 5 R157: Degradation of IL-12 in tumor
    v160 <- k_il10_deg * x_V_T_IL10   # Supplementary Data 5 R160: Degradation of IL-10 in tumor
    v161 <- k_m2_pol * x_V_T_Mac_M1 * (x_V_T_TGFb/(x_V_T_TGFb + tgfb_50) + x_V_T_IL10/(x_V_T_IL10 + il10_50))   # Supplementary Data 5 R161: M1 to M2 macrophage polarization in tumor
    v162 <- k_m1_pol * x_V_T_Mac_M2 * (x_V_T_IL12/(x_V_T_IL12 + il12_50) + x_V_T_IFNg/(x_V_T_IFNg + ifng_50))   # Supplementary Data 5 R162: M2 to M1 macrophage polarization in tumor
    v163 <- k_out_pdl1 * x_V_T_IFNg/(x_V_T_IFNg + ifng_50_ind) * (1 - x_syn_M_C_PDL1_total/(c1_pdl1_base * r_pdl1_ifng/a_cancer_cell))   # Supplementary Data 5 R163: Translocation of PDL1 between cell surface and cytoplasm
    v164 <- k_out_pdl1 * r_pdl2c1 * x_V_T_IFNg/(x_V_T_IFNg + ifng_50_ind) * (1 - x_syn_M_C_PDL2_total/(c1_pdl1_base * r_pdl1_ifng/a_cancer_cell * r_pdl2c1))   # Supplementary Data 5 R164: Translocation of PDL2 between cell surface and cytoplasm
    v172 <- kon_gp100_teben * (x_TCEsyn_T1_C1_gp100 * x_V_T_teben) - koff_gp100_teben * x_TCEsyn_T1_C1_gp100_teben   # Supplementary Data 5 R172: binding and unbinding of gp100 to teben on surface in synapse
    v174 <- kon_cd3_teben * (x_TCEsyn_T1_C1_CD3 * x_V_T_teben) - koff_cd3_teben * x_TCEsyn_T1_C1_CD3_teben   # Supplementary Data 5 R174: binding and unbinding of CD3 to teben on surface in synapse
    v176 <- kon_gp100_teben * (x_TCEsyn_T0_C1_gp100 * x_V_T_teben) - koff_gp100_teben * x_TCEsyn_T0_C1_gp100_teben   # Supplementary Data 5 R176: binding and unbinding of gp100 to teben on surface in synapse
    v178 <- kon_cd3_teben * (x_TCEsyn_T0_C1_CD3 * x_V_T_teben) - koff_cd3_teben * x_TCEsyn_T0_C1_CD3_teben   # Supplementary Data 5 R178: binding and unbinding of CD3 to teben on surface in synapse
    vc7 <- k_p0_up * x_V_T_APC * x_V_T_P0 * vol_V_T   # restored from antigen_module.m: Antigen uptake by mature antigen presenting cells P0 consumed
    vc8 <- k_p1_up * x_V_T_APC * x_V_T_P1 * vol_V_T   # restored from antigen_module.m: Antigen uptake by mature antigen presenting cells P1 consumed
    H_MDSC <- 1 - (1 - H_NO) * (1 - H_ArgI_Teff)   # Supplementary Data 6 rule 47
    v47 <- k_treg * x_V_T_T1 * Tregs_/(x_V_T_T1 + Tregs_ + unit_cell) * H_IL10   # Supplementary Data 5 R47: T cell death from Tregs
    v57 <- k_apc_mat * x_V_T_APC * H_IL12 * (1 - H_IL10)   # Supplementary Data 5 R57: APC maturation in the tumour
    v126 <- k_th_treg * x_V_T_Th * H_TGFb * H_ArgI_Treg   # Supplementary Data 5 R126: Differentiation between Treg and Th Cells
    v171 <- k_m1_phago * x_V_T_C1 * x_V_T_Mac_M1/(x_V_T_Mac_M1 + k_mac_c * x_V_T_C1 + unit_cell) * (1 - H_Mac_C) * (1 - H_IL10_phago)   # Supplementary Data 5 R171: M1 macrophage-mediated killing of cancer cell
    R_Tcell <- 0 * unit_cell/unit_day + (k_c1_death + k_C1_therapy) * x_V_T_C1 + k_c_t1 * x_V_T_C1 * x_V_T_T1/(k_t_c * x_V_T_C1 + x_V_T_T1 + unit_cell) * x_V_T_T1/(x_V_T_T1 + k_t_treg * Tregs_ + unit_cell) * (1 - H_TGFb_Teff) * (1 - H_PD1_C1) * (1 - H_MDSC) + k_m1_phago * x_V_T_C1 * x_V_T_Mac_M1/(x_V_T_Mac_M1 + k_mac_c * x_V_T_C1 + unit_cell) * (1 - H_Mac_C) * (1 - H_IL10_phago) + k_c_btcell * x_V_T_T1 * x_V_T_C1/(k_t_c * x_V_T_C1 + x_V_T_T1 + unit_cell) * x_V_T_T1/(x_V_T_T1 + k_t_treg * Tregs_ + unit_cell) * H_gp100_C1_T1 + k_c_btreg * x_V_T_T1 *     x_V_T_C1/(k_t_c * x_V_T_C1 + x_V_T_C1 + unit_cell) * x_V_T_C1/(x_V_T_C1 + k_t_treg * Tregs_ + unit_cell) * H_gp100_C1_T0   # Supplementary Data 6 rule 5
    v54 <- k_c_t1 * x_V_T_C1 * x_V_T_T1/(k_t_c * x_V_T_C1 + x_V_T_T1 + unit_cell) * x_V_T_T1/(x_V_T_T1 + k_t_treg * Tregs_ + unit_cell) * (1 - H_TGFb_Teff) * (1 - H_PD1_C1) * (1 - H_MDSC)   # Supplementary Data 5 R54: Cancer cell killing by T cells
    v62 <- n_t0_clones * (p0_c1 * (k_c1_death + k_C1_therapy) * x_V_T_C1 + p0_c1 * k_c_t1 * x_V_T_C1 * x_V_T_T1/(k_t_c * x_V_T_C1 + x_V_T_T1 + unit_cell) * x_V_T_T1/(x_V_T_T1 + k_t_treg * Tregs_ + unit_cell) * (1 - H_TGFb_Teff) * (1 - H_PD1_C1) * (1 - H_MDSC))   # Supplementary Data 5 R62: Antigen deposition from dying cancer cells
    v71 <- n_t1_clones * (p1_c1 * (k_c1_death + k_C1_therapy) * x_V_T_C1 + p1_c1 * k_c_t1 * x_V_T_C1 * x_V_T_T1/(k_t_c * x_V_T_C1 + x_V_T_T1 + unit_cell) * x_V_T_T1/(x_V_T_T1 + k_t_treg * Tregs_ + unit_cell) * (1 - H_TGFb_Teff) * (1 - H_PD1_C1) * (1 - H_MDSC))   # Supplementary Data 5 R71: Antigen deposition from dying cancer cells

    # ---------- ODEs (states are AMOUNTS: nmol, molecule, cell, mU*L) ----------
    d/dt(q_V_C_nT0) <- +v6-v10-v12+v13-v14+v15
    d/dt(q_V_C_T0) <- -v18-v23+v24-v25+v26
    d/dt(q_V_C_nT1) <- +v30-v34-v36+v37-v38+v39
    d/dt(q_V_C_T1) <- -v42-v49+v50-v51+v52
    d/dt(q_V_C_teben) <- -v80-v81*vol_V_T-v82+v84-v85
    d/dt(q_V_C_Th) <- -v127-v132+v133-v134+v135
    d/dt(q_V_P_nT0) <- +v7-v9+v12-v13
    d/dt(q_V_P_T0) <- -v19+v23-v24
    d/dt(q_V_P_nT1) <- +v31-v33+v36-v37
    d/dt(q_V_P_T1) <- -v43+v49-v50
    d/dt(q_V_P_teben) <- +v80
    d/dt(q_V_P_Th) <- -v128+v132-v133
    d/dt(q_V_T_C_x) <- -v1+v5+v54+v171+v181
    d/dt(q_V_T_T1_exh) <- -v2+v45+v46+v47+v48+v180
    d/dt(q_V_T_Th_exh) <- -v3+v130+v131
    d/dt(q_V_T_C1) <- +v4-v5-v54-v171-v181
    d/dt(q_V_T_T0) <- -v21-v22+v25+v126
    d/dt(q_V_T_T1) <- -v45-v46-v47-v48+v51-v180
    d/dt(q_V_T_APC) <- +v55-v57
    d/dt(q_V_T_mAPC) <- +v57-v58-v59
    d/dt(q_V_T_P0) <- +v62-v63-vc7
    d/dt(q_V_T_P1) <- +v71-v72-vc8
    d/dt(q_V_T_teben) <- +v81*vol_V_T-v83
    d/dt(q_V_T_Th) <- -v126-v130-v131+v134
    d/dt(q_V_T_TGFb) <- +v137+v138+v158
    d/dt(q_V_T_IFNg) <- +v139-v140*vol_V_T
    d/dt(q_V_T_MDSC) <- +v143-v144-v145
    d/dt(q_V_T_NO) <- -v146*vol_V_T+v148
    d/dt(q_V_T_ArgI) <- -v147*vol_V_T+v149
    d/dt(q_V_T_CCL2) <- +v141-v142*vol_V_T
    d/dt(q_V_T_Mac_M1) <- +v150-v151-v153-v161+v162
    d/dt(q_V_T_Mac_M2) <- -v152-v154+v161-v162
    d/dt(q_V_T_IL12) <- +v155+v156-v157*vol_V_T
    d/dt(q_V_T_IL10) <- +v159-v160*vol_V_T
    d/dt(q_V_LN_nT0) <- +v8-v11+v14-v15-vc1-vc5
    d/dt(q_V_LN_aT0) <- +v16-vc2
    d/dt(q_V_LN_T0) <- +v17-v20-v26
    d/dt(q_V_LN_IL2) <- -v27-v28-v29+v53+v136
    d/dt(q_V_LN_nT1) <- +v32-v35+v38-v39-vc3
    d/dt(q_V_LN_aT1) <- +v40-vc4
    d/dt(q_V_LN_T1) <- +v41-v44-v52
    d/dt(q_V_LN_APC) <- +v56
    d/dt(q_V_LN_mAPC) <- +v58-v60
    d/dt(q_V_LN_teben) <- +v82+v83-v84
    d/dt(q_V_LN_aTh) <- -v124+vc6
    d/dt(q_V_LN_Th) <- +v125-v129-v135
    d/dt(q_V_e_P0) <- +v64-v65
    d/dt(q_V_e_p0) <- +v65-v66-v67/avogadro_per_nmol+v68/avogadro_per_nmol
    d/dt(q_V_e_P1) <- +v73-v74
    d/dt(q_V_e_p1) <- +v74-v75-v76/avogadro_per_nmol+v77/avogadro_per_nmol
    d/dt(q_A_e_M1) <- -v61-v67+v68-v76+v77
    d/dt(q_A_e_M1p0) <- +v67-v68-v70
    d/dt(q_A_e_M1p1) <- +v76-v77-v79
    d/dt(q_A_s_M1) <- +v61+v69+v78
    d/dt(q_A_s_M1p0) <- -v69+v70
    d/dt(q_A_s_M1p1) <- -v78+v79
    d/dt(q_syn_T_C1_PD1_PDL1) <- +v88*vol_syn_t_c1
    d/dt(q_syn_T_C1_PD1_PDL2) <- +v89*vol_syn_t_c1
    d/dt(q_syn_T_C1_PD1) <- -v88*vol_syn_t_c1-v89*vol_syn_t_c1
    d/dt(q_syn_T_C1_PDL1) <- +v86-v88*vol_syn_t_c1-v101*vol_syn_t_c1+vc9*vol_syn_t_c1
    d/dt(q_syn_T_C1_PDL2) <- +v87-v89*vol_syn_t_c1+vc10*vol_syn_t_c1
    d/dt(q_syn_T_C1_CD28_CD80) <- +v90*vol_syn_t_c1-v91*vol_syn_t_c1
    d/dt(q_syn_T_C1_CD28_CD80_CD28) <- +v91*vol_syn_t_c1
    d/dt(q_syn_T_C1_CD28_CD86) <- +v92*vol_syn_t_c1
    d/dt(q_syn_T_C1_CD80_CTLA4) <- +v93*vol_syn_t_c1-v94*vol_syn_t_c1-v96*vol_syn_t_c1
    d/dt(q_syn_T_C1_CD80_CTLA4_CD80) <- +v96*vol_syn_t_c1-v97*vol_syn_t_c1
    d/dt(q_syn_T_C1_CTLA4_CD80_CTLA4) <- +v94*vol_syn_t_c1-v95*vol_syn_t_c1
    d/dt(q_syn_T_C1_CD80_CTLA4_CD80_CTLA4) <- +v95*vol_syn_t_c1+v97*vol_syn_t_c1
    d/dt(q_syn_T_C1_CD86_CTLA4) <- +v98*vol_syn_t_c1-v99*vol_syn_t_c1
    d/dt(q_syn_T_C1_CD86_CTLA4_CD86) <- +v99*vol_syn_t_c1
    d/dt(q_syn_T_C1_PDL1_CD80) <- +v101*vol_syn_t_c1-v102*vol_syn_t_c1-v103*vol_syn_t_c1
    d/dt(q_syn_T_C1_PDL1_CD80_CD28) <- +v102*vol_syn_t_c1
    d/dt(q_syn_T_C1_PDL1_CD80_CTLA4) <- +v103*vol_syn_t_c1
    d/dt(q_syn_T_C1_CD28) <- -v90*vol_syn_t_c1-v91*vol_syn_t_c1-v92*vol_syn_t_c1-v102*vol_syn_t_c1
    d/dt(q_syn_T_C1_CTLA4) <- -v93*vol_syn_t_c1-v94*vol_syn_t_c1-v97*vol_syn_t_c1-v98*vol_syn_t_c1-v103*vol_syn_t_c1
    d/dt(q_syn_T_C1_CD80) <- -v90*vol_syn_t_c1-v93*vol_syn_t_c1-v95*vol_syn_t_c1-v96*vol_syn_t_c1+v100*vol_syn_t_c1
    d/dt(q_syn_T_C1_CD80m) <- -2*v100*vol_syn_t_c1-v101*vol_syn_t_c1
    d/dt(q_syn_T_C1_CD86) <- -v92*vol_syn_t_c1-v98*vol_syn_t_c1-v99*vol_syn_t_c1
    d/dt(q_syn_T_APC_PD1_PDL1) <- +v108*vol_syn_t_apc
    d/dt(q_syn_T_APC_PD1_PDL2) <- +v109*vol_syn_t_apc
    d/dt(q_syn_T_APC_PD1) <- -v108*vol_syn_t_apc-v109*vol_syn_t_apc
    d/dt(q_syn_T_APC_PDL1) <- +v104+v106*vol_syn_t_apc-v108*vol_syn_t_apc-v121*vol_syn_t_apc
    d/dt(q_syn_T_APC_PDL2) <- +v105+v107*vol_syn_t_apc-v109*vol_syn_t_apc
    d/dt(q_syn_T_APC_CD28_CD80) <- +v110*vol_syn_t_apc-v111*vol_syn_t_apc
    d/dt(q_syn_T_APC_CD28_CD80_CD28) <- +v111*vol_syn_t_apc
    d/dt(q_syn_T_APC_CD28_CD86) <- +v112*vol_syn_t_apc
    d/dt(q_syn_T_APC_CD80_CTLA4) <- +v113*vol_syn_t_apc-v114*vol_syn_t_apc-v116*vol_syn_t_apc
    d/dt(q_syn_T_APC_CD80_CTLA4_CD80) <- +v116*vol_syn_t_apc-v117*vol_syn_t_apc
    d/dt(q_syn_T_APC_CTLA4_CD80_CTLA4) <- +v114*vol_syn_t_apc-v115*vol_syn_t_apc
    d/dt(q_syn_T_APC_CD80_CTLA4_CD80_CTLA4) <- +v115*vol_syn_t_apc+v117*vol_syn_t_apc
    d/dt(q_syn_T_APC_CD86_CTLA4) <- +v118*vol_syn_t_apc-v119*vol_syn_t_apc
    d/dt(q_syn_T_APC_CD86_CTLA4_CD86) <- +v119*vol_syn_t_apc
    d/dt(q_syn_T_APC_PDL1_CD80) <- +v121*vol_syn_t_apc-v122*vol_syn_t_apc-v123*vol_syn_t_apc
    d/dt(q_syn_T_APC_PDL1_CD80_CD28) <- +v122*vol_syn_t_apc
    d/dt(q_syn_T_APC_PDL1_CD80_CTLA4) <- +v123*vol_syn_t_apc
    d/dt(q_syn_T_APC_CD28) <- -v110*vol_syn_t_apc-v111*vol_syn_t_apc-v112*vol_syn_t_apc-v122*vol_syn_t_apc
    d/dt(q_syn_T_APC_CTLA4) <- -v113*vol_syn_t_apc-v114*vol_syn_t_apc-v117*vol_syn_t_apc-v118*vol_syn_t_apc-v123*vol_syn_t_apc
    d/dt(q_syn_T_APC_CD80) <- -v110*vol_syn_t_apc-v113*vol_syn_t_apc-v115*vol_syn_t_apc-v116*vol_syn_t_apc+v120*vol_syn_t_apc
    d/dt(q_syn_T_APC_CD80m) <- -2*v120*vol_syn_t_apc-v121*vol_syn_t_apc
    d/dt(q_syn_T_APC_CD86) <- -v112*vol_syn_t_apc-v118*vol_syn_t_apc-v119*vol_syn_t_apc
    d/dt(q_syn_M_C_CD47) <- -vc11*vol_syn_m_c
    d/dt(q_syn_M_C_SIRPa) <- -vc11*vol_syn_m_c
    d/dt(q_syn_M_C_CD47_SIRPa) <- +vc11*vol_syn_m_c
    d/dt(q_syn_M_C_PD1_PDL1) <- +v167*vol_syn_m_c
    d/dt(q_syn_M_C_PD1_PDL2) <- +v168*vol_syn_m_c
    d/dt(q_syn_M_C_PD1) <- -v167*vol_syn_m_c-v168*vol_syn_m_c
    d/dt(q_syn_M_C_PDL1) <- +v163+v165*vol_syn_m_c-v167*vol_syn_m_c-v170*vol_syn_m_c
    d/dt(q_syn_M_C_PDL2) <- +v164+v166*vol_syn_m_c-v168*vol_syn_m_c
    d/dt(q_syn_M_C_PDL1_CD80) <- +v170*vol_syn_m_c
    d/dt(q_syn_M_C_CD80) <- +v169*vol_syn_m_c
    d/dt(q_syn_M_C_CD80m) <- -2*v169*vol_syn_m_c-v170*vol_syn_m_c
    d/dt(q_TCEsyn_T1_C1_gp100_teben) <- +v172*vol_tcesyn_t1_c1-v173*vol_tcesyn_t1_c1
    d/dt(q_TCEsyn_T1_C1_gp100_teben_CD3) <- +v173*vol_tcesyn_t1_c1+v175*vol_tcesyn_t1_c1
    d/dt(q_TCEsyn_T1_C1_CD3_teben) <- +v174*vol_tcesyn_t1_c1-v175*vol_tcesyn_t1_c1
    d/dt(q_TCEsyn_T1_C1_gp100) <- -v172*vol_tcesyn_t1_c1-v175*vol_tcesyn_t1_c1
    d/dt(q_TCEsyn_T1_C1_CD3) <- -v173*vol_tcesyn_t1_c1-v174*vol_tcesyn_t1_c1
    d/dt(q_TCEsyn_T0_C1_gp100_teben) <- +v176*vol_tcesyn_t0_c1-v177*vol_tcesyn_t0_c1
    d/dt(q_TCEsyn_T0_C1_gp100_teben_CD3) <- +v177*vol_tcesyn_t0_c1+v179*vol_tcesyn_t0_c1
    d/dt(q_TCEsyn_T0_C1_CD3_teben) <- +v178*vol_tcesyn_t0_c1-v179*vol_tcesyn_t0_c1
    d/dt(q_TCEsyn_T0_C1_gp100) <- -v176*vol_tcesyn_t0_c1-v179*vol_tcesyn_t0_c1
    d/dt(q_TCEsyn_T0_C1_CD3) <- -v177*vol_tcesyn_t0_c1-v178*vol_tcesyn_t0_c1

    # ---------- initial conditions (Supplementary Data 4 initial values and the Supplementary Data 6 initialAssignment rules; all other states start at 0) ----------
    # V_T(0) = 4700000*vol_cell/Ve_T: the V_T rule evaluated at the initial cancer-cell count
    q_V_C_nT0(0) <- 3706.89655172414   # Supplementary Data 4 (V_C.nT0 = 3706.89655172414 cell)
    q_V_C_nT1(0) <- 2274.774775   # Supplementary Data 4 (V_C.nT1 = 2274.774775 cell)
    q_V_P_nT0(0) <- 185344.827586207   # Supplementary Data 4 (V_P.nT0 = 185344.827586207 cell)
    q_V_P_nT1(0) <- 113738.738738739   # Supplementary Data 4 (V_P.nT1 = 113738.738738739 cell)
    q_V_T_C1(0) <- 4700000   # Supplementary Data 4 (V_T.C1 = 4700000 cell)
    q_V_T_P0(0) <- 1e-09*(4700000*vol_cell/void_frac_tumor)   # Supplementary Data 4 (V_T.P0 = 1e-18 molarity)
    q_V_T_P1(0) <- 1e-09*(4700000*vol_cell/void_frac_tumor)   # Supplementary Data 4 (V_T.P1 = 1e-18 molarity)
    q_V_LN_nT0(0) <- 155.689655172414   # Supplementary Data 4 (V_LN.nT0 = 155.689655172414 cell)
    q_V_LN_IL2(0) <- 0.00019*v_lymph_node_compartment   # Supplementary Data 4 (V_LN.IL2 = 0.00019 nanomolarity)
    q_V_LN_nT1(0) <- 113.738738738739   # Supplementary Data 4 (V_LN.nT1 = 113.738738738739 cell)
    q_V_e_P0(0) <- 1e-09*vol_v_e   # Supplementary Data 4 (V_e.P0 = 1e-18 molarity)
    q_V_e_p0(0) <- 1e-09*vol_v_e   # Supplementary Data 4 (V_e.p0 = 1e-18 molarity)
    q_V_e_P1(0) <- 1e-09*vol_v_e   # Supplementary Data 4 (V_e.P1 = 1e-18 molarity)
    q_V_e_p1(0) <- 1e-09*vol_v_e   # Supplementary Data 4 (V_e.p1 = 1e-18 molarity)
    q_A_e_M1(0) <- 21857923497267.8*vol_a_e   # Supplementary Data 4 (A_e.M1 = 2185.79234972678 molecule/micrometer^2)
    q_A_e_M1p0(0) <- 10000*vol_a_e   # Supplementary Data 4 (A_e.M1p0 = 1e-06 molecule/micrometer^2)
    q_A_e_M1p1(0) <- 10000*vol_a_e   # Supplementary Data 4 (A_e.M1p1 = 1e-06 molecule/micrometer^2)
    q_A_s_M1(0) <- 10000*vol_a_s   # Supplementary Data 4 (A_s.M1 = 1e-06 molecule/micrometer^2)
    q_A_s_M1p0(0) <- 10000*vol_a_s   # Supplementary Data 4 (A_s.M1p0 = 1e-06 molecule/micrometer^2)
    q_A_s_M1p1(0) <- 10000*vol_a_s   # Supplementary Data 4 (A_s.M1p1 = 1e-06 molecule/micrometer^2)
    q_syn_T_C1_PD1(0) <- (t_pd1_total/a_t_cell)*vol_syn_t_c1   # Supplementary Data 6 initialAssignment (syn_T_C1.PD1 = T_PD1_total /A_Tcell)
    q_syn_T_C1_PDL1(0) <- (c1_pdl1_base/a_cancer_cell)*vol_syn_t_c1   # Supplementary Data 6 initialAssignment (syn_T_C1.PDL1 = C1_PDL1_base /A_cell)
    q_syn_T_C1_PDL2(0) <- (c1_pdl1_base * r_pdl2c1/a_cancer_cell)*vol_syn_t_c1   # Supplementary Data 6 initialAssignment (syn_T_C1.PDL2 = C1_PDL1_base*r_PDL2C1 /A_cell)
    q_syn_T_C1_CD28(0) <- (t_cd28_total/a_t_cell)*vol_syn_t_c1   # Supplementary Data 6 initialAssignment (syn_T_C1.CD28 = T_CD28_total /A_Tcell)
    q_syn_T_C1_CTLA4(0) <- (t_ctla4_syn/a_t_cell)*vol_syn_t_c1   # Supplementary Data 6 initialAssignment (syn_T_C1.CTLA4 = T_CTLA4_syn /A_Tcell)
    q_syn_T_C1_CD80(0) <- (c1_cd80_total/a_cancer_cell)*vol_syn_t_c1   # Supplementary Data 6 initialAssignment (syn_T_C1.CD80 = C1_CD80_total /A_cell)
    q_syn_T_C1_CD86(0) <- (c1_cd86_total/a_cancer_cell)*vol_syn_t_c1   # Supplementary Data 6 initialAssignment (syn_T_C1.CD86 = C1_CD86_total /A_cell)
    q_syn_T_APC_PD1(0) <- (t_pd1_total/a_t_cell)*vol_syn_t_apc   # Supplementary Data 6 initialAssignment (syn_T_APC.PD1 = T_PD1_total /A_Tcell)
    q_syn_T_APC_PDL1(0) <- (apc_pdl1_base/a_apc)*vol_syn_t_apc   # Supplementary Data 6 initialAssignment (syn_T_APC.PDL1 = APC_PDL1_base /A_APC)
    q_syn_T_APC_PDL2(0) <- (apc_pdl1_base * r_pdl2apc/a_apc)*vol_syn_t_apc   # Supplementary Data 6 initialAssignment (syn_T_APC.PDL2 = APC_PDL1_base*r_PDL2APC /A_APC)
    q_syn_T_APC_CD28(0) <- (t_cd28_total/a_t_cell)*vol_syn_t_apc   # Supplementary Data 6 initialAssignment (syn_T_APC.CD28 = T_CD28_total /A_Tcell)
    q_syn_T_APC_CTLA4(0) <- (t_ctla4_syn/a_t_cell)*vol_syn_t_apc   # Supplementary Data 6 initialAssignment (syn_T_APC.CTLA4 = T_CTLA4_syn /A_Tcell)
    q_syn_T_APC_CD80(0) <- (apc_cd80_total/a_apc)*vol_syn_t_apc   # Supplementary Data 6 initialAssignment (syn_T_APC.CD80 = APC_CD80_total /A_APC)
    q_syn_T_APC_CD86(0) <- (apc_cd86_total/a_apc)*vol_syn_t_apc   # Supplementary Data 6 initialAssignment (syn_T_APC.CD86 = APC_CD86_total /A_APC)
    q_syn_M_C_CD47(0) <- (c_cd47)*vol_syn_m_c   # Supplementary Data 6 initialAssignment (syn_M_C.CD47 = C_CD47)
    q_syn_M_C_SIRPa(0) <- (m_sirpa)*vol_syn_m_c   # Supplementary Data 6 initialAssignment (syn_M_C.SIRPa = M_SIRPa)
    q_syn_M_C_PD1(0) <- (m_pd1_total/a_macrophage)*vol_syn_m_c   # Supplementary Data 6 initialAssignment (syn_M_C.PD1 = M_PD1_total /A_Mcell)
    q_syn_M_C_PDL1(0) <- (c1_pdl1_base/a_cancer_cell)*vol_syn_m_c   # Supplementary Data 6 initialAssignment (syn_M_C.PDL1 = C1_PDL1_base /A_cell)
    q_syn_M_C_PDL2(0) <- (c1_pdl1_base * r_pdl2c1/a_cancer_cell)*vol_syn_m_c   # Supplementary Data 6 initialAssignment (syn_M_C.PDL2 = C1_PDL1_base*r_PDL2C1 /A_cell)
    q_syn_M_C_CD80(0) <- (c1_cd80_total/a_cancer_cell)*vol_syn_m_c   # Supplementary Data 6 initialAssignment (syn_M_C.CD80 = C1_CD80_total/A_cell)
    q_TCEsyn_T1_C1_gp100(0) <- (c1_gp100_total/a_cancer_cell_tcesyn)*vol_tcesyn_t1_c1   # Supplementary Data 6 initialAssignment (TCEsyn_T1_C1.gp100 = C1_gp100_total /SA_cell)
    q_TCEsyn_T1_C1_CD3(0) <- (t1_cd3_total/sa_tcell)*vol_tcesyn_t1_c1   # Supplementary Data 6 initialAssignment (TCEsyn_T1_C1.CD3 = T1_CD3_total /SA_Tcell)
    q_TCEsyn_T0_C1_gp100(0) <- (c1_gp100_total/a_cancer_cell_tcesyn)*vol_tcesyn_t0_c1   # Supplementary Data 6 initialAssignment (TCEsyn_T0_C1.gp100 = C1_gp100_total /SA_cell)
    q_TCEsyn_T0_C1_CD3(0) <- (t0_cd3_total/sa_tcell)*vol_tcesyn_t0_c1   # Supplementary Data 6 initialAssignment (TCEsyn_T0_C1.CD3 = T0_CD3_total /SA_Tcell)

    # ---------- outputs ----------
    # tumour diameter (cm) of the spherical tumour of volume V_T (L = 1000 cm^3), the RECIST 1.1 size
    tumour_diameter <- 2*(3*1000*vol_V_T/(4*pi))^(1/3)
    tumour_diameter_ratio <- tumour_diameter/initial_tumour_diameter
    # free tebentafusp concentration in the central (plasma) compartment (nmol/L)
    Cc <- x_V_C_teben
  })
}
