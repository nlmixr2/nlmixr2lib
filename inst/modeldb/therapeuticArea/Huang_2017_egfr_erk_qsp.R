Huang_2017_egfr_erk_qsp <- function() {
  description <- paste(
    "QSP. In silico (human cancer cell EGFR-ERK signaling network).",
    "Mass-action ODE model of the drug-targeted EGFR-ERK pathway",
    "(Huang 2017, extending Hornberg 2005 with the ERK-CDC25C-EGFR",
    "negative feedback loop, BRaf-CRaf heterodimer bypass signaling,",
    "and reversible target binding of EGFR, BRaf, and MEK inhibitors).",
    "Encodes all 126 molecular species and 190 elementary reactions",
    "from Supplementary Table S1 (plus four running-integral states",
    "for 2-hour AUC readouts of ppERK and free EGFR, BRaf, and MEK).",
    "Time is in seconds; extracellular EGF and inhibitor inputs are in",
    "molar (M, clamped); intracellular species are in molecules/cell.",
    "Deterministic model (no inter-individual variability or residual",
    "error) for predicting single-agent GI50 and Chou-Talalay drug",
    "combination index (CI) and isobolograms for EGFR-MEK, EGFR-BRaf,",
    "and BRaf-MEK inhibitor pairs.",
    sep = " "
  )
  reference <- paste(
    "Huang L, Jiang Y, Chen Y (2017). Predicting Drug Combination Index",
    "and Simulating the Network-Regulation Dynamics by Mathematical",
    "Modeling of Drug-Targeted EGFR-ERK Signaling Pathway.",
    "Sci Rep 7:40752. doi:10.1038/srep40752. PMCID PMC5244366.",
    "All 126 species initial conditions, kinetic rate constants, and",
    "190 elementary reactions are transcribed from Supplementary",
    "Tables S1a, S1b, and S1c.",
    sep = " "
  )
  vignette <- "Huang_2017_egfr_erk_qsp"
  paper_specific_parameters <- c(
    "braf_0",
    "cdc25c_0",
    "drug1_0",
    "drug2_0",
    "drug3_0",
    "egf0",
    "egfr_0",
    "erk_0",
    "gap_0",
    "grb2_0",
    "grb2_sos_0",
    "kon_egf_egfri",
    "kon_erk_pp_sos",
    "kon_erk_pp_sosi",
    "kon_sos",
    "kon_ras_gtp_gdp_complex",
    "kon_ras_gtp",
    "ksyn_basal",
    "kon_sos_shc",
    "kon_ras_gtp_raf",
    "kon_craf_braf_drug3",
    "k_phosphorylation_egfr",
    "kon_gap_ras_gtp",
    "kon_shcp_grb2_sos",
    "kon_grb2_sos_gap",
    "kon_sos_grb2",
    "k_shcp_shc",
    "kon_shcp",
    "kon_prot",
    "kon_sos_shcp_grb2",
    "kon_drug1_mek",
    "kon_drug2_egfr",
    "kon_drug3_braf",
    "kon_phosphatase1_raf",
    "kon_raf_mek",
    "kon_raf_mek_product",
    "kon_mek_erk",
    "kon_phosphatase3_erk_pp",
    "k_internalization_egfr",
    "kdeg_egfri",
    "kdeg_egfi",
    "kon_gap",
    "kon_cdc25c_erk_pp",
    "kon_cdc25cp_erk_pp",
    "kon_cdc25cp_egfr_dimer_p",
    "kon_cdc25cp_egfr_dimer",
    "koff_egf_egfr",
    "koff_egf_egfri",
    "koff_erk_pp_sos",
    "k_phosphorylation_sos",
    "kdeg_egfr",
    "k_prot_proti",
    "koff_sos",
    "koff_ras_gdp",
    "koff_ras_gtp_gdp_complex",
    "koff_egfr_dimer",
    "koff_ras_gtp",
    "koff_ras_gdp_gtp_complex",
    "kdeg_gap",
    "kdeg_grb2",
    "kdeg_sos",
    "kdeg_ras_gdp",
    "k_dephosphorylation_shc",
    "kdeg_grb2_sos",
    "kdeg_shc",
    "koff_sos_shc",
    "koff_ras_gtp_raf",
    "koff_craf_braf_drug3",
    "koff_raf",
    "koff_shcp_grb2_sos",
    "koff_grb2_sos",
    "koff_grb2_sos_gap",
    "koff_sos_grb2",
    "k_shc_shcp",
    "koff_shcp",
    "koff_prot",
    "koff_sos_shcp_grb2",
    "koff_drug1_mek",
    "koff_drug2_egfr",
    "koff_drug3_braf",
    "koff_grb2_sos_shcp",
    "koff_phosphatase1_rafp",
    "koff_phosphatase1_raf",
    "koff_mek_erk",
    "koff_raf_mek_product",
    "koff_raf_mek_pp",
    "koff_phosphatase2_mek_pp",
    "koff_phosphatase2_mek_product",
    "koff_proti",
    "koff_phosphatase2_mek_p",
    "koff_raf_mek",
    "koff_mek_erk_p",
    "koff_mek_erk_pp",
    "koff_phosphatase3_erk_pp",
    "koff_phosphatase3_erk_product",
    "koff_phosphatase3_erk_p",
    "ksyn_egfri",
    "ksyn_egfi",
    "koff_grb2",
    "koff_gap",
    "koff_cdc25c_erk_pp",
    "koff_cdc25cp_erk_pp",
    "koff_cdc25cp_egfr_dimer_p",
    "koff_cdc25cp_egfr_dimer",
    "phosphatase1_0",
    "phosphatase2_0",
    "phosphatase3_0",
    "prot_0",
    "ras_gdp_0",
    "shc_0",
    "sos_0",
    "k_recycling_egfr",
    "k_proti_prot",
    "k_dephosphorylation_egfr",
    "k_phosphorylation_shc"
  )
  units <- list(time = "s", dosing = "M", concentration = "molecules/cell")

  # Clamped extracellular inputs (EGF and the three kinase inhibitors)
  # may be set via the scenario parameters egf0 / drug1_0 / drug2_0 /
  # drug3_0 or dosed at t = 0 into the corresponding input states.
  dosing <- c("egf", "drug1", "drug2", "drug3")

  covariateData <- list()
  covariatesDataExcluded <- list()

  # All 126 molecular species from Supplementary Table S1a (mapped to
  # lowercase ASCII snake_case identifiers) plus four running-integral
  # bookkeeping states for 2-hour AUC readouts (IC50 and GI50).
  paper_specific_compartments <- c(
    "egf",
    "egfr",
    "egf_egfr",
    "egf_egfr2",
    "egf_egfrp2",
    "egfri",
    "egf_egfrp2_gap_grb2_prot",
    "egf_egfrip2",
    "proti",
    "egf_egfri",
    "egf_egfri2",
    "prot",
    "gap",
    "egf_egfrp2_gap",
    "egfi",
    "egf_egfrip2_gap",
    "egf_egfrip2_gap_grb2",
    "egf_egfrip2_gap_grb2_sos",
    "egf_egfrip2_gap_grb2_sos_ras_gdp",
    "egf_egfrip2_gap_grb2_sos_ras_gtp",
    "grb2",
    "egf_egfrp2_gap_grb2",
    "sos",
    "egf_egfrp2_gap_grb2_sos",
    "ras_gdp",
    "egf_egfrp2_gap_grb2_sos_ras_gdp",
    "ras_gtp",
    "egf_egfrp2_gap_grb2_sos_ras_gtp",
    "grb2_sos",
    "shc",
    "egf_egfrp2_gap_shc",
    "egf_egfrp2_gap_shcp",
    "egf_egfrp2_gap_shcp_grb2",
    "egf_egfrp2_gap_shcp_grb2_sos",
    "egf_egfrp2_gap_shcp_grb2_sos_ras_gdp",
    "egf_egfrp2_gap_shcp_grb2_sos_ras_gtp",
    "shcp_grb2_sos",
    "shcp_grb2",
    "shcp",
    "braf",
    "braf_ras_gtp",
    "ras_gtpp",
    "phosphatase1",
    "brafp",
    "brafp_phosphatase1",
    "mek",
    "mek_brafp",
    "mek_p",
    "mek_p_brafp",
    "mek_pp",
    "mek_pp_phosphatase2",
    "phosphatase2",
    "mek_p_phosphatase2",
    "erk",
    "erk_mek_pp",
    "erk_p",
    "erk_p_mek_pp",
    "erk_pp",
    "phosphatase3",
    "erk_pp_phosphatase3",
    "erk_p_phosphatase3",
    "egf_egfrip2_gap_shc",
    "egf_egfrip2_gap_shcp",
    "egf_egfrip2_gap_shcp_grb2",
    "egf_egfrip2_gap_shcp_grb2_sos",
    "egf_egfrip2_gap_shcp_grb2_sos_ras_gdp",
    "egf_egfrip2_gap_shcp_grb2_sos_ras_gtp",
    "ras_gtpi",
    "braf_ras_gtpi",
    "ras_gtpip",
    "brafip",
    "brafip_phosphatase1",
    "mek_brafip",
    "meki_p",
    "mek_p_brafip",
    "meki_pp",
    "meki_pp_phosphatase2",
    "meki_p_phosphatase2",
    "erki_meki_pp",
    "erki_p",
    "erki_p_meki_pp",
    "erki_pp",
    "erki_pp_phosphatase3",
    "erki_p_phosphatase3",
    "egf_egfrp2_gap_grb2_sos_prot",
    "egf_egfrp2_gap_grb2_sos_ras_gdp_prot",
    "egf_egfrp2_gap_grb2_sos_ras_gtp_prot",
    "egf_egfrp2_gap_shcp_grb2_prot",
    "egf_egfrp2_gap_shcp_grb2_sos_prot",
    "egf_egfrp2_gap_shcp_grb2_sos_ras_gdp_prot",
    "egf_egfrp2_gap_shcp_grb2_sos_ras_gtp_prot",
    "egf_egfrp2_gap_grb2_sos_erk_pp",
    "egf_egfrip2_gap_grb2_sos_erki_pp",
    "egf_egfrp2_gap_shcp_grb2_sos_erk_pp",
    "egf_egfrip2_gap_shcp_grb2_sos_erki_pp",
    "sos_erk_pp",
    "sos_erki_pp",
    "sosi",
    "gap_ras_gtp",
    "gap_ras_gtpi",
    "gap_ras_gtpp",
    "gap_ras_gtpip",
    "drug1",
    "drug2",
    "drug3",
    "mek_drug1",
    "egfr_drug2",
    "braf_drug3",
    "cdc25c",
    "cdc25cp",
    "cdc25c_erk_pp",
    "egf_egfrp2_cdc25cp",
    "craf",
    "braf_craf_ras_gtp",
    "crafp",
    "crafp_phosphatase1",
    "mek_crafp",
    "mek_p_crafp",
    "braf_craf_ras_gtpi",
    "crafip",
    "crafip_phosphatase1",
    "mek_crafip",
    "mek_p_crafip",
    "braf_drug3_ras_gtp",
    "brafp_drug3",
    "braf_drug3_craf_ras_gtp",
    "auc_pperk",
    "auc_egfr",
    "auc_braf",
    "auc_mek"
  )

  compartmentData <- list(
    egf = list(
      analyte = "epidermal growth factor (extracellular ligand, clamped input)",
      units = "M",
      specimen = "not applicable",
      verified = TRUE
    ),
    egfr = list(
      analyte = "EGFR-ERK pathway molecular species 'EGFR'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfr = list(
      analyte = "EGFR-ERK pathway molecular species 'EGF-EGFR'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfr2 = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR)2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2 = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egfri = list(
      analyte = "EGFR-ERK pathway molecular species 'EGFRi'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_grb2_prot = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-Grb2-Prot'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrip2 = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFRi*)2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    proti = list(
      analyte = "EGFR-ERK pathway molecular species 'Proti'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfri = list(
      analyte = "EGFR-ERK pathway molecular species 'EGF-EGFRi'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfri2 = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFRi)2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    prot = list(
      analyte = "EGFR-ERK pathway molecular species 'Prot'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    gap = list(
      analyte = "EGFR-ERK pathway molecular species 'GAP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egfi = list(
      analyte = "EGFR-ERK pathway molecular species 'EGFi'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrip2_gap = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFRi*)2-GAP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrip2_gap_grb2 = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFRi*)2-GAP-Grb2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrip2_gap_grb2_sos = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFRi*)2-GAP-Grb2-Sos'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrip2_gap_grb2_sos_ras_gdp = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFRi*)2-GAP-Grb2-Sos-Ras-GDP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrip2_gap_grb2_sos_ras_gtp = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFRi*)2-GAP-Grb2-Sos-Ras-GTP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    grb2 = list(
      analyte = "EGFR-ERK pathway molecular species 'Grb2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_grb2 = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-Grb2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    sos = list(
      analyte = "EGFR-ERK pathway molecular species 'Sos'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_grb2_sos = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-Grb2-Sos'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    ras_gdp = list(
      analyte = "EGFR-ERK pathway molecular species 'Ras-GDP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_grb2_sos_ras_gdp = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GDP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    ras_gtp = list(
      analyte = "EGFR-ERK pathway molecular species 'Ras-GTP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_grb2_sos_ras_gtp = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GTP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    grb2_sos = list(
      analyte = "EGFR-ERK pathway molecular species 'Grb2-Sos'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    shc = list(
      analyte = "EGFR-ERK pathway molecular species 'Shc'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_shc = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-SHC'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_shcp = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-SHC*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_shcp_grb2 = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-SHC*-Grb2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_shcp_grb2_sos = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-SHC*-Grb2-Sos'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_shcp_grb2_sos_ras_gdp = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GDP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_shcp_grb2_sos_ras_gtp = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GTP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    shcp_grb2_sos = list(
      analyte = "EGFR-ERK pathway molecular species 'Shc*-Grb2-Sos'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    shcp_grb2 = list(
      analyte = "EGFR-ERK pathway molecular species 'Shc*-Grb2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    shcp = list(
      analyte = "EGFR-ERK pathway molecular species 'Shc*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    braf = list(
      analyte = "EGFR-ERK pathway molecular species 'BRaf'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    braf_ras_gtp = list(
      analyte = "EGFR-ERK pathway molecular species 'BRaf-Ras-GTP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    ras_gtpp = list(
      analyte = "EGFR-ERK pathway molecular species 'Ras-GTP*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    phosphatase1 = list(
      analyte = "EGFR-ERK pathway molecular species 'Phosphatase1'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    brafp = list(
      analyte = "EGFR-ERK pathway molecular species 'BRaf*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    brafp_phosphatase1 = list(
      analyte = "EGFR-ERK pathway molecular species 'BRaf*-phosphatase1'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    mek = list(
      analyte = "EGFR-ERK pathway molecular species 'MEK'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    mek_brafp = list(
      analyte = "EGFR-ERK pathway molecular species 'MEK-BRaf*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    mek_p = list(
      analyte = "EGFR-ERK pathway molecular species 'MEK-P'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    mek_p_brafp = list(
      analyte = "EGFR-ERK pathway molecular species 'MEK-P-BRaf*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    mek_pp = list(
      analyte = "EGFR-ERK pathway molecular species 'MEK-PP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    mek_pp_phosphatase2 = list(
      analyte = "EGFR-ERK pathway molecular species 'MEK-PP-phosphatase2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    phosphatase2 = list(
      analyte = "EGFR-ERK pathway molecular species 'phosphatase2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    mek_p_phosphatase2 = list(
      analyte = "EGFR-ERK pathway molecular species 'MEK-P-phosphatase2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    erk = list(
      analyte = "EGFR-ERK pathway molecular species 'ERK'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    erk_mek_pp = list(
      analyte = "EGFR-ERK pathway molecular species 'ERK-MEK-PP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    erk_p = list(
      analyte = "EGFR-ERK pathway molecular species 'ERK-P'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    erk_p_mek_pp = list(
      analyte = "EGFR-ERK pathway molecular species 'ERK-P-MEK-PP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    erk_pp = list(
      analyte = "EGFR-ERK pathway molecular species 'ERK-PP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    phosphatase3 = list(
      analyte = "EGFR-ERK pathway molecular species 'phosphatase3'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    erk_pp_phosphatase3 = list(
      analyte = "EGFR-ERK pathway molecular species 'ERK-PP-phosphatase3'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    erk_p_phosphatase3 = list(
      analyte = "EGFR-ERK pathway molecular species 'ERK-P-phosphatase3'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrip2_gap_shc = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFRi*)2-GAP-SHC'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrip2_gap_shcp = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFRi*)2-GAP-SHC*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrip2_gap_shcp_grb2 = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFRi*)2-GAP-SHC*-Grb2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrip2_gap_shcp_grb2_sos = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrip2_gap_shcp_grb2_sos_ras_gdp = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos-Ras-GDP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrip2_gap_shcp_grb2_sos_ras_gtp = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos-Ras-GTP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    ras_gtpi = list(
      analyte = "EGFR-ERK pathway molecular species 'Ras-GTPi'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    braf_ras_gtpi = list(
      analyte = "EGFR-ERK pathway molecular species 'BRaf-Ras-GTPi'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    ras_gtpip = list(
      analyte = "EGFR-ERK pathway molecular species 'Ras-GTPi*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    brafip = list(
      analyte = "EGFR-ERK pathway molecular species 'BRafi*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    brafip_phosphatase1 = list(
      analyte = "EGFR-ERK pathway molecular species 'BRafi*-phosphatase1'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    mek_brafip = list(
      analyte = "EGFR-ERK pathway molecular species 'MEK-BRafi*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    meki_p = list(
      analyte = "EGFR-ERK pathway molecular species 'MEKi-P'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    mek_p_brafip = list(
      analyte = "EGFR-ERK pathway molecular species 'MEK-P-BRafi*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    meki_pp = list(
      analyte = "EGFR-ERK pathway molecular species 'MEKi-PP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    meki_pp_phosphatase2 = list(
      analyte = "EGFR-ERK pathway molecular species 'MEKi-PP-phosphatase2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    meki_p_phosphatase2 = list(
      analyte = "EGFR-ERK pathway molecular species 'MEKi-P-phosphatase2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    erki_meki_pp = list(
      analyte = "EGFR-ERK pathway molecular species 'ERKi-MEKi-PP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    erki_p = list(
      analyte = "EGFR-ERK pathway molecular species 'ERKi-P'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    erki_p_meki_pp = list(
      analyte = "EGFR-ERK pathway molecular species 'ERKi-P-MEKi-PP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    erki_pp = list(
      analyte = "EGFR-ERK pathway molecular species 'ERKi-PP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    erki_pp_phosphatase3 = list(
      analyte = "EGFR-ERK pathway molecular species 'ERKi-PP-phosphatase3'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    erki_p_phosphatase3 = list(
      analyte = "EGFR-ERK pathway molecular species 'ERKi-P-phosphatase3'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_grb2_sos_prot = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-Grb2-Sos-Prot'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_grb2_sos_ras_gdp_prot = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GDP-Prot'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_grb2_sos_ras_gtp_prot = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GTP-Prot'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_shcp_grb2_prot = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-SHC*-Grb2-Prot'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_shcp_grb2_sos_prot = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Prot'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_shcp_grb2_sos_ras_gdp_prot = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GDP-Prot'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_shcp_grb2_sos_ras_gtp_prot = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GTP-Prot'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_grb2_sos_erk_pp = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-Grb2-Sos-ERK-PP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrip2_gap_grb2_sos_erki_pp = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFRi*)2-GAP-Grb2-Sos-ERKi-PP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_gap_shcp_grb2_sos_erk_pp = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-ERK-PP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrip2_gap_shcp_grb2_sos_erki_pp = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos-ERKi-PP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    sos_erk_pp = list(
      analyte = "EGFR-ERK pathway molecular species 'Sos-ERK-PP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    sos_erki_pp = list(
      analyte = "EGFR-ERK pathway molecular species 'Sos-ERKi-PP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    sosi = list(
      analyte = "EGFR-ERK pathway molecular species 'Sosi'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    gap_ras_gtp = list(
      analyte = "EGFR-ERK pathway molecular species 'GAP-Ras-GTP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    gap_ras_gtpi = list(
      analyte = "EGFR-ERK pathway molecular species 'GAP-Ras-GTPi'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    gap_ras_gtpp = list(
      analyte = "EGFR-ERK pathway molecular species 'GAP-Ras-GTP*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    gap_ras_gtpip = list(
      analyte = "EGFR-ERK pathway molecular species 'GAP-Ras-GTPi*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    drug1 = list(
      analyte = "MEK inhibitor (extracellular drug concentration, clamped input)",
      units = "M",
      specimen = "not applicable",
      verified = TRUE
    ),
    drug2 = list(
      analyte = "EGFR inhibitor (extracellular drug concentration, clamped input)",
      units = "M",
      specimen = "not applicable",
      verified = TRUE
    ),
    drug3 = list(
      analyte = "BRaf inhibitor (extracellular drug concentration, clamped input)",
      units = "M",
      specimen = "not applicable",
      verified = TRUE
    ),
    mek_drug1 = list(
      analyte = "EGFR-ERK pathway molecular species 'MEK-Drug1'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egfr_drug2 = list(
      analyte = "EGFR-ERK pathway molecular species 'EGFR-Drug2'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    braf_drug3 = list(
      analyte = "EGFR-ERK pathway molecular species 'BRaf-Drug3'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    cdc25c = list(
      analyte = "EGFR-ERK pathway molecular species 'CDC25C'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    cdc25cp = list(
      analyte = "EGFR-ERK pathway molecular species 'CDC25C*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    cdc25c_erk_pp = list(
      analyte = "EGFR-ERK pathway molecular species 'CDC25C-ERK-PP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfrp2_cdc25cp = list(
      analyte = "EGFR-ERK pathway molecular species '(EGF-EGFR*)2-CDC25C*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    craf = list(
      analyte = "EGFR-ERK pathway molecular species 'CRaf'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    braf_craf_ras_gtp = list(
      analyte = "EGFR-ERK pathway molecular species 'BRaf-CRaf-Ras-GTP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    crafp = list(
      analyte = "EGFR-ERK pathway molecular species 'CRaf*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    crafp_phosphatase1 = list(
      analyte = "EGFR-ERK pathway molecular species 'CRaf*-phosphatase1'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    mek_crafp = list(
      analyte = "EGFR-ERK pathway molecular species 'MEK-CRaf*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    mek_p_crafp = list(
      analyte = "EGFR-ERK pathway molecular species 'MEK-P-CRaf*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    braf_craf_ras_gtpi = list(
      analyte = "EGFR-ERK pathway molecular species 'BRaf-CRaf-Ras-GTPi'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    crafip = list(
      analyte = "EGFR-ERK pathway molecular species 'CRafi*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    crafip_phosphatase1 = list(
      analyte = "EGFR-ERK pathway molecular species 'CRafi*-phosphatase1'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    mek_crafip = list(
      analyte = "EGFR-ERK pathway molecular species 'MEK-CRafi*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    mek_p_crafip = list(
      analyte = "EGFR-ERK pathway molecular species 'MEK-P-CRafi*'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    braf_drug3_ras_gtp = list(
      analyte = "EGFR-ERK pathway molecular species 'BRaf-Drug3-Ras-GTP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    brafp_drug3 = list(
      analyte = "EGFR-ERK pathway molecular species 'BRaf*-Drug3'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    braf_drug3_craf_ras_gtp = list(
      analyte = "EGFR-ERK pathway molecular species 'BRaf-Drug3-CRaf-Ras-GTP'",
      units = "molecules/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    auc_pperk = list(
      analyte = "running 2-hour integral of active doubly phosphorylated ERK (ERK-PP + ERKi-PP)",
      units = "molecules*s/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    auc_egfr = list(
      analyte = "running 2-hour integral of free surface EGFR",
      units = "molecules*s/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    auc_braf = list(
      analyte = "running 2-hour integral of free BRaf",
      units = "molecules*s/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    auc_mek = list(
      analyte = "running 2-hour integral of free MEK",
      units = "molecules*s/cell",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in silico (human cancer cell EGFR-ERK signaling network)",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = "EGFR-ERK-driven solid tumors (NSCLC, melanoma, thyroid, gastric, colon, and pancreatic cancer cell lines used for benchmark comparison)",
    dose_range = "8 nM EGF stimulation; single-agent and pairwise EGFR, BRaf, and MEK inhibitor concentrations from 0.001 nM to 10 uM (1e-12 to 1e-5 M) over 0-7200 s (2 h)",
    regions = "Not applicable (mechanistic in silico pathway model)",
    notes = paste(
      "Deterministic mass-action QSP model with no subject cohort, no",
      "inter-individual variability, and no residual error. Basal",
      "signaling parameters extend Hornberg et al. (2005) with the",
      "ERK-CDC25C-EGFR feedback loop and BRaf-CRaf dimer bypass.",
      "Drug-target dissociation constants were set to 0.01 1/s and",
      "association constants calibrated to representative potent",
      "inhibitor IC50 values (10 nM EGFR, 30 nM BRaf, 15 nM MEK).",
      sep = " "
    )
  )

  ini({
    # ---- 1. Scenario input concentrations (Table S1a Input = 1; unfixed user inputs) ----
    egf0 <- 8e-9; label("Extracellular EGF stimulus concentration (M)") # Table S1a 'EGF' = 8.00E-09
    drug1_0 <- 0; label("Extracellular MEK inhibitor concentration, Drug1 (M)") # Table S1a 'Drug1' = 0.00E+00
    drug2_0 <- 0; label("Extracellular EGFR inhibitor concentration, Drug2 (M)") # Table S1a 'Drug2' = 0.00E+00
    drug3_0 <- 0; label("Extracellular BRaf inhibitor concentration, Drug3 (M)") # Table S1a 'Drug3' = 0.00E+00

    # ---- 2. Non-zero initial intracellular protein abundances (Table S1a; literature constants) ----
    egfr_0 <- fixed(5e4); label("Initial intracellular EGFR abundance (molecules/cell)") # Table S1a 'EGFR' = 5.00E+04
    prot_0 <- fixed(8.1e4); label("Initial intracellular Prot abundance (molecules/cell)") # Table S1a 'Prot' = 8.10E+04
    gap_0 <- fixed(1.2e4); label("Initial intracellular GAP abundance (molecules/cell)") # Table S1a 'GAP' = 1.20E+04
    grb2_0 <- fixed(1.1e4); label("Initial intracellular Grb2 abundance (molecules/cell)") # Table S1a 'Grb2' = 1.10E+04
    sos_0 <- fixed(2.63e4); label("Initial intracellular Sos abundance (molecules/cell)") # Table S1a 'Sos' = 2.63E+04
    ras_gdp_0 <- fixed(7.2e4); label("Initial intracellular Ras-GDP abundance (molecules/cell)") # Table S1a 'Ras-GDP' = 7.20E+04
    grb2_sos_0 <- fixed(4e4); label("Initial intracellular Grb2-Sos abundance (molecules/cell)") # Table S1a 'Grb2-Sos' = 4.00E+04
    shc_0 <- fixed(1.01e5); label("Initial intracellular Shc abundance (molecules/cell)") # Table S1a 'Shc' = 1.01E+05
    braf_0 <- fixed(4e4); label("Initial intracellular BRaf abundance (molecules/cell)") # Table S1a 'BRaf' = 4.00E+04
    phosphatase1_0 <- fixed(4e4); label("Initial intracellular Phosphatase1 abundance (molecules/cell)") # Table S1a 'Phosphatase1' = 4.00E+04
    mek_0 <- fixed(2.1e7); label("Initial intracellular MEK abundance (molecules/cell)") # Table S1a 'MEK' = 2.10E+07
    phosphatase2_0 <- fixed(4e4); label("Initial intracellular phosphatase2 abundance (molecules/cell)") # Table S1a 'phosphatase2' = 4.00E+04
    erk_0 <- fixed(2.21e7); label("Initial intracellular ERK abundance (molecules/cell)") # Table S1a 'ERK' = 2.21E+07
    phosphatase3_0 <- fixed(1e7); label("Initial intracellular phosphatase3 abundance (molecules/cell)") # Table S1a 'phosphatase3' = 1.00E+07
    cdc25c_0 <- fixed(2.21e7); label("Initial intracellular CDC25C abundance (molecules/cell)") # Table S1a 'CDC25C' = 2.21E+07
    craf_0 <- fixed(4e3); label("Initial intracellular CRaf abundance (molecules/cell)") # Table S1a 'CRaf' = 4.00E+03

    # ---- 3. Drug-target binding association rate constants calibrated to median IC50s (Table S1b) ----
    kon_drug1_mek <- 8.5114e5; label("MEK inhibitor (Drug1) association rate constant with MEK (1/(M*s))") # Table S1b 'k401' = 8.5114E+05
    kon_drug2_egfr <- 2.3392e9; label("EGFR inhibitor (Drug2) association rate constant with EGFR (1/(M*s))") # Table S1b 'k402' = 2.3392E+09
    kon_drug3_braf <- 1.9055e5; label("BRaf inhibitor (Drug3) association rate constant with BRaf (1/(M*s))") # Table S1b 'k403' = 1.9055E+05

    # ---- 4. Signaling and drug-dissociation kinetic constants (Table S1b; 116 active literature/fixed constants) ----
    # Note: k13 and k21 are stored on the log scale (lk13, lk21) to avoid
    # colliding with canonical PK micro-constant names; four unused zero
    # placeholders in Table S1b (k0, kd0, k63, kd16) are omitted.
    kon_egf_egfr <- fixed(3e7); label("EGF association rate constant with surface EGFR (1/(M*s))") # Table S1b 'k1' = 3.00E+07
    koff_egf_egfr <- fixed(3.84e-3); label("EGF dissociation rate constant from EGF-EGFR (1/s)") # Table S1b 'kd1' = 3.84E-03
    kon_egf_egfri <- fixed(5.43e-2); label("Forward rate constant k10b (EGFRi + EGFi -> EGF-EGFRi) (cell/(molecules*s))") # Table S1b 'k10b' = 5.43E-02
    koff_egf_egfri <- fixed(1.1e-2); label("Reverse rate constant kd10 (EGF-EGFRi -> EGFRi + EGFi) (1/s)") # Table S1b 'kd10' = 1.10E-02
    kon_egfr_dimer <- fixed(1.66e-5); label("Forward rate constant k2 (e.g., EGF-EGFR + EGF-EGFR -> (EGF-EGFR)2; 2 reactions) (cell/(molecules*s))") # Table S1b 'k2' = 1.66E-05
    koff_egfr_dimer <- fixed(1e-1); label("Reverse rate constant kd2 (e.g., (EGF-EGFR)2 -> EGF-EGFR + EGF-EGFR; 2 reactions) (1/s)") # Table S1b 'kd2' = 1.00E-01
    k_phosphorylation_egfr <- fixed(1); label("Forward rate constant k3 (e.g., (EGF-EGFR)2 -> (EGF-EGFR*)2; 2 reactions) (1/s)") # Table S1b 'k3' = 1.00E+00
    k_dephosphorylation_egfr <- fixed(1e-2); label("Reverse rate constant kd3 (e.g., (EGF-EGFR*)2 -> (EGF-EGFR)2; 2 reactions) (1/s)") # Table S1b 'kd3' = 1.00E-02
    kon_prot <- fixed(1.73e-7); label("Forward rate constant k4 (e.g., (EGF-EGFR*)2-GAP-Grb2 + Prot -> (EGF-EGFR*)2-GAP-Grb2-Prot; 8 reactions) (cell/(molecules*s))") # Table S1b 'k4' = 1.73E-07
    koff_prot <- fixed(1.66e-3); label("Reverse rate constant kd4 (e.g., (EGF-EGFR*)2-GAP-Grb2-Prot -> (EGF-EGFR*)2-GAP-Grb2 + Prot; 8 reactions) (1/s)") # Table S1b 'kd4' = 1.66E-03
    koff_proti <- fixed(1.48e-2); label("Reverse rate constant kd5 (e.g., (EGF-EGFR*)2-GAP-Grb2-Prot -> (EGF-EGFRi*)2-GAP-Grb2 + Proti; 8 reactions) (1/s)") # Table S1b 'kd5' = 1.48E-02
    kon_proti <- fixed(0); label("Forward rate constant k5 (e.g., (EGF-EGFRi*)2-GAP-Grb2 + Proti -> (EGF-EGFR*)2-GAP-Grb2-Prot; 8 reactions) (cell/(molecules*s))") # Table S1b 'k5' = 0.00E+00
    k_internalization_egfr <- fixed(5e-4); label("Forward rate constant k6 (e.g., EGFR -> EGFRi; 13 reactions) (1/s)") # Table S1b 'k6' = 5.00E-04
    k_recycling_egfr <- fixed(5e-3); label("Reverse rate constant kd6 (e.g., EGFRi -> EGFR; 13 reactions) (1/s)") # Table S1b 'kd6' = 5.00E-03
    kon_gap <- fixed(1.66e-6); label("Forward rate constant k8 (e.g., (EGF-EGFRi*)2 + GAP -> (EGF-EGFRi*)2-GAP; 2 reactions) (cell/(molecules*s))") # Table S1b 'k8' = 1.66E-06
    koff_gap <- fixed(2e-1); label("Reverse rate constant kd8 (e.g., (EGF-EGFRi*)2-GAP -> (EGF-EGFRi*)2 + GAP; 2 reactions) (1/s)") # Table S1b 'kd8' = 2.00E-01
    lksyn_egfr <- fixed(log(2.17)); label("Zero-order surface EGFR synthesis rate constant, k13 (molecules/cell/s)") # Table S1b 'k13' = 2.17E+00
    kdeg_egfr <- fixed(0); label("Surface EGFR basal loss rate constant (1/s)") # Table S1b 'kd13' = 0.00E+00
    k_proti_prot <- fixed(1e4); label("Forward rate constant k15 (Proti -> Prot) (1/s)") # Table S1b 'k15' = 1.00E+04
    k_prot_proti <- fixed(0); label("Reverse rate constant kd15 (Prot -> Proti) (1/s)") # Table S1b 'kd15' = 0.00E+00
    kon_grb2 <- fixed(1.66e-5); label("Forward rate constant k16 (e.g., Grb2 + (EGF-EGFR*)2-GAP -> (EGF-EGFR*)2-GAP-Grb2; 5 reactions) (cell/(molecules*s))") # Table S1b 'k16' = 1.66E-05
    kon_sos <- fixed(1.66e-5); label("Forward rate constant k17 (e.g., Sos + (EGF-EGFR*)2-GAP-Grb2 -> (EGF-EGFR*)2-GAP-Grb2-Sos; 2 reactions) (cell/(molecules*s))") # Table S1b 'k17' = 1.66E-05
    koff_sos <- fixed(6e-2); label("Reverse rate constant kd17 (e.g., (EGF-EGFR*)2-GAP-Grb2-Sos -> Sos + (EGF-EGFR*)2-GAP-Grb2; 2 reactions) (1/s)") # Table S1b 'kd17' = 6.00E-02
    kon_ras_gdp <- fixed(2.5e-5); label("Forward rate constant k18 (e.g., Ras-GDP + (EGF-EGFR*)2-GAP-Grb2-Sos -> (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GDP; 4 reactions) (cell/(molecules*s))") # Table S1b 'k18' = 2.50E-05
    koff_ras_gdp <- fixed(1.3); label("Reverse rate constant kd18 (e.g., (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GDP -> Ras-GDP + (EGF-EGFR*)2-GAP-Grb2-Sos; 4 reactions) (1/s)") # Table S1b 'kd18' = 1.30E+00
    kon_ras_gtp_gdp_complex <- fixed(1.66e-7); label("Forward rate constant k19 (e.g., Ras-GTP + (EGF-EGFR*)2-GAP-Grb2-Sos -> (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GDP; 4 reactions) (cell/(molecules*s))") # Table S1b 'k19' = 1.66E-07
    koff_ras_gtp_gdp_complex <- fixed(5e-1); label("Reverse rate constant kd19 (e.g., (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GDP -> Ras-GTP + (EGF-EGFR*)2-GAP-Grb2-Sos; 4 reactions) (1/s)") # Table S1b 'kd19' = 5.00E-01
    kon_ras_gtp <- fixed(3.5e-6); label("Forward rate constant k20 (e.g., (EGF-EGFR*)2-GAP-Grb2-Sos + Ras-GTP* -> (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GTP; 4 reactions) (cell/(molecules*s))") # Table S1b 'k20' = 3.50E-06
    koff_ras_gtp <- fixed(4e-1); label("Reverse rate constant kd20 (e.g., (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GTP -> (EGF-EGFR*)2-GAP-Grb2-Sos + Ras-GTP*; 8 reactions) (1/s)") # Table S1b 'kd20' = 4.00E-01
    lkon_ras_gdp_gtp_complex <- fixed(log(3.66e-7)); label("Catalytic conversion rate constant of Ras-GDP via Sos complex, k21 (cell/(molecules*s))") # Table S1b 'k21' = 3.66E-07
    koff_ras_gdp_gtp_complex <- fixed(2.3e-2); label("Reverse rate constant kd21 (e.g., (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GTP -> (EGF-EGFR*)2-GAP-Grb2-Sos + Ras-GDP; 8 reactions) (1/s)") # Table S1b 'kd21' = 2.30E-02
    kon_shc <- fixed(3.5e-5); label("Forward rate constant k22 (e.g., Shc + (EGF-EGFR*)2-GAP -> (EGF-EGFR*)2-GAP-SHC; 2 reactions) (cell/(molecules*s))") # Table S1b 'k22' = 3.50E-05
    koff_shc <- fixed(1e-1); label("Reverse rate constant kd22 (e.g., (EGF-EGFR*)2-GAP-SHC -> Shc + (EGF-EGFR*)2-GAP; 2 reactions) (1/s)") # Table S1b 'kd22' = 1.00E-01
    k_phosphorylation_shc <- fixed(6); label("Forward rate constant k23 (e.g., (EGF-EGFR*)2-GAP-SHC -> (EGF-EGFR*)2-GAP-SHC*; 2 reactions) (1/s)") # Table S1b 'k23' = 6.00E+00
    k_dephosphorylation_shc <- fixed(6e-2); label("Reverse rate constant kd23 (e.g., (EGF-EGFR*)2-GAP-SHC* -> (EGF-EGFR*)2-GAP-SHC; 2 reactions) (1/s)") # Table S1b 'kd23' = 6.00E-02
    koff_grb2_shc <- fixed(5.5e-1); label("Reverse rate constant kd24 (e.g., (EGF-EGFR*)2-GAP-SHC*-Grb2 -> Grb2 + (EGF-EGFR*)2-GAP-SHC*; 3 reactions) (1/s)") # Table S1b 'kd24' = 5.50E-01
    kon_sos_shc <- fixed(1.66e-5); label("Forward rate constant k25 (e.g., Sos + (EGF-EGFR*)2-GAP-SHC*-Grb2 -> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos; 2 reactions) (cell/(molecules*s))") # Table S1b 'k25' = 1.66E-05
    koff_sos_shc <- fixed(2.14e-2); label("Reverse rate constant kd25 (e.g., (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos -> Sos + (EGF-EGFR*)2-GAP-SHC*-Grb2; 2 reactions) (1/s)") # Table S1b 'kd25' = 2.14E-02
    kon_ras_gtp_raf <- fixed(1.66e-6); label("Forward rate constant k28 (e.g., Ras-GTP + BRaf -> BRaf-Ras-GTP; 5 reactions) (cell/(molecules*s))") # Table S1b 'k28' = 1.66E-06
    koff_ras_gtp_raf <- fixed(5.3e-3); label("Reverse rate constant kd28 (e.g., BRaf-Ras-GTP -> Ras-GTP + BRaf; 5 reactions) (1/s)") # Table S1b 'kd28' = 5.30E-03
    kon_raf <- fixed(1.17e-6); label("Forward rate constant k29 (e.g., Ras-GTP* + BRaf* -> BRaf-Ras-GTP; 6 reactions) (cell/(molecules*s))") # Table S1b 'k29' = 1.17E-06
    koff_raf <- fixed(1); label("Reverse rate constant kd29 (e.g., BRaf-Ras-GTP -> Ras-GTP* + BRaf*; 6 reactions) (1/s)") # Table S1b 'kd29' = 1.00E+00
    koff_shcp_grb2_sos <- fixed(1e-1); label("Reverse rate constant kd32 (e.g., (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos -> (EGF-EGFR*)2-GAP + Shc*-Grb2-Sos; 2 reactions) (1/s)") # Table S1b 'kd32' = 1.00E-01
    kon_shcp_grb2_sos <- fixed(4e-7); label("Forward rate constant k32 (e.g., (EGF-EGFR*)2-GAP + Shc*-Grb2-Sos -> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos; 2 reactions) (cell/(molecules*s))") # Table S1b 'k32' = 4.00E-07
    koff_grb2_sos <- fixed(2e-1); label("Reverse rate constant kd33 (Shc*-Grb2-Sos -> Shc* + Grb2-Sos) (1/s)") # Table S1b 'kd33' = 2.00E-01
    kon_grb2_sos <- fixed(3.5e-5); label("Forward rate constant k33 (Shc* + Grb2-Sos -> Shc*-Grb2-Sos) (cell/(molecules*s))") # Table S1b 'k33' = 3.50E-05
    koff_grb2_sos_gap <- fixed(3e-2); label("Reverse rate constant kd34 (e.g., (EGF-EGFR*)2-GAP-Grb2-Sos -> (EGF-EGFR*)2-GAP + Grb2-Sos; 2 reactions) (1/s)") # Table S1b 'kd34' = 3.00E-02
    kon_grb2_sos_gap <- fixed(7.5e-6); label("Forward rate constant k34 (e.g., (EGF-EGFR*)2-GAP + Grb2-Sos -> (EGF-EGFR*)2-GAP-Grb2-Sos; 2 reactions) (cell/(molecules*s))") # Table S1b 'k34' = 7.50E-06
    koff_sos_grb2 <- fixed(1.5e-3); label("Reverse rate constant kd35 (Grb2-Sos -> Sos + Grb2) (1/s)") # Table S1b 'kd35' = 1.50E-03
    kon_sos_grb2 <- fixed(7.5e-6); label("Forward rate constant k35 (Sos + Grb2 -> Grb2-Sos) (cell/(molecules*s))") # Table S1b 'k35' = 7.50E-06
    k_shcp_shc <- fixed(5e-3); label("Forward rate constant k36 (Shc* -> Shc) (1/s)") # Table S1b 'k36' = 5.00E-03
    k_shc_shcp <- fixed(0); label("Reverse rate constant kd36 (Shc -> Shc*) (1/s)") # Table S1b 'kd36' = 0.00E+00
    koff_shcp <- fixed(3e-1); label("Reverse rate constant kd37 (e.g., (EGF-EGFR*)2-GAP-SHC* -> (EGF-EGFR*)2-GAP + Shc*; 4 reactions) (1/s)") # Table S1b 'kd37' = 3.00E-01
    kon_shcp <- fixed(1.5e-6); label("Forward rate constant k37 (e.g., (EGF-EGFR*)2-GAP + Shc* -> (EGF-EGFR*)2-GAP-SHC*; 4 reactions) (cell/(molecules*s))") # Table S1b 'k37' = 1.50E-06
    kon_sos_shcp_grb2 <- fixed(5e-5); label("Forward rate constant k40 (Sos + Shc*-Grb2 -> Shc*-Grb2-Sos) (cell/(molecules*s))") # Table S1b 'k40' = 5.00E-05
    koff_sos_shcp_grb2 <- fixed(6.4e-2); label("Reverse rate constant kd40 (Shc*-Grb2-Sos -> Sos + Shc*-Grb2) (1/s)") # Table S1b 'kd40' = 6.40E-02
    kon_grb2_sos_shcp <- fixed(5e-5); label("Forward rate constant k41 (e.g., Grb2-Sos + (EGF-EGFR*)2-GAP-SHC* -> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos; 2 reactions) (cell/(molecules*s))") # Table S1b 'k41' = 5.00E-05
    koff_grb2_sos_shcp <- fixed(4.29e-2); label("Reverse rate constant kd41 (e.g., (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos -> Grb2-Sos + (EGF-EGFR*)2-GAP-SHC*; 2 reactions) (1/s)") # Table S1b 'kd41' = 4.29E-02
    kon_phosphatase1_rafp <- fixed(1.18e-4); label("Forward rate constant k42 (e.g., Phosphatase1 + BRaf* -> BRaf*-phosphatase1; 4 reactions) (cell/(molecules*s))") # Table S1b 'k42' = 1.18E-04
    koff_phosphatase1_rafp <- fixed(2e-1); label("Reverse rate constant kd42 (e.g., BRaf*-phosphatase1 -> Phosphatase1 + BRaf*; 4 reactions) (1/s)") # Table S1b 'kd42' = 2.00E-01
    koff_phosphatase1_raf <- fixed(1); label("Reverse rate constant kd43 (e.g., BRaf*-phosphatase1 -> BRaf + Phosphatase1; 4 reactions) (1/s)") # Table S1b 'kd43' = 1.00E+00
    kon_phosphatase1_raf <- fixed(0); label("Forward rate constant k43 (e.g., BRaf + Phosphatase1 -> BRaf*-phosphatase1; 4 reactions) (cell/(molecules*s))") # Table S1b 'k43' = 0.00E+00
    koff_mek_erk <- fixed(1.83e-2); label("Reverse rate constant kd44 (e.g., ERK-MEK-PP -> ERK + MEK-PP; 4 reactions) (1/s)") # Table S1b 'kd44' = 1.83E-02
    koff_raf_mek_product <- fixed(3.5); label("Reverse rate constant kd45 (e.g., MEK-BRaf* -> MEK-P + BRaf*; 4 reactions) (1/s)") # Table S1b 'kd45' = 3.50E+00
    kon_raf_mek_product <- fixed(0); label("Forward rate constant k45 (e.g., MEK-P + BRaf* -> MEK-BRaf*; 4 reactions) (cell/(molecules*s))") # Table S1b 'k45' = 0.00E+00
    koff_raf_mek_pp <- fixed(2.9); label("Reverse rate constant kd47 (e.g., MEK-P-BRaf* -> MEK-PP + BRaf*; 4 reactions) (1/s)") # Table S1b 'kd47' = 2.90E+00
    kon_raf_mek_pp <- fixed(0); label("Forward rate constant k47 (e.g., MEK-PP + BRaf* -> MEK-P-BRaf*; 4 reactions) (cell/(molecules*s))") # Table S1b 'k47' = 0.00E+00
    kon_phosphatase2_mek_pp <- fixed(2.38e-5); label("Forward rate constant k48 (e.g., MEK-PP + phosphatase2 -> MEK-PP-phosphatase2; 2 reactions) (cell/(molecules*s))") # Table S1b 'k48' = 2.38E-05
    koff_phosphatase2_mek_pp <- fixed(8e-1); label("Reverse rate constant kd48 (e.g., MEK-PP-phosphatase2 -> MEK-PP + phosphatase2; 2 reactions) (1/s)") # Table S1b 'kd48' = 8.00E-01
    koff_phosphatase2_mek_product <- fixed(5.8e-2); label("Reverse rate constant kd49 (e.g., MEK-PP-phosphatase2 -> MEK-P + phosphatase2; 4 reactions) (1/s)") # Table S1b 'kd49' = 5.80E-02
    kon_phosphatase2_mek_product <- fixed(0); label("Forward rate constant k49 (e.g., MEK-P + phosphatase2 -> MEK-PP-phosphatase2; 4 reactions) (cell/(molecules*s))") # Table S1b 'k49' = 0.00E+00
    kon_phosphatase2_mek_p <- fixed(4.5e-7); label("Forward rate constant k50 (e.g., phosphatase2 + MEK-P -> MEK-P-phosphatase2; 2 reactions) (cell/(molecules*s))") # Table S1b 'k50' = 4.50E-07
    koff_phosphatase2_mek_p <- fixed(5e-1); label("Reverse rate constant kd50 (e.g., MEK-P-phosphatase2 -> phosphatase2 + MEK-P; 2 reactions) (1/s)") # Table S1b 'kd50' = 5.00E-01
    koff_raf_mek <- fixed(3.3e-2); label("Reverse rate constant kd52 (e.g., MEK-BRaf* -> MEK + BRaf*; 8 reactions) (1/s)") # Table S1b 'kd52' = 3.30E-02
    koff_mek_erk_p <- fixed(1.6e1); label("Reverse rate constant kd53 (e.g., ERK-MEK-PP -> MEK-PP + ERK-P; 2 reactions) (1/s)") # Table S1b 'kd53' = 1.60E+01
    kon_mek_erk_p <- fixed(0); label("Forward rate constant k53 (e.g., MEK-PP + ERK-P -> ERK-MEK-PP; 2 reactions) (cell/(molecules*s))") # Table S1b 'k53' = 0.00E+00
    koff_mek_erk_pp <- fixed(5.7); label("Reverse rate constant kd55 (e.g., ERK-P-MEK-PP -> ERK-PP + MEK-PP; 2 reactions) (1/s)") # Table S1b 'kd55' = 5.70E+00
    kon_mek_erk_pp <- fixed(0); label("Forward rate constant k55 (e.g., ERK-PP + MEK-PP -> ERK-P-MEK-PP; 2 reactions) (cell/(molecules*s))") # Table S1b 'k55' = 0.00E+00
    koff_phosphatase3_erk_pp <- fixed(6e-1); label("Reverse rate constant kd56 (e.g., ERK-PP-phosphatase3 -> ERK-PP + phosphatase3; 2 reactions) (1/s)") # Table S1b 'kd56' = 6.00E-01
    kon_phosphatase3_erk_pp <- fixed(2.35e-5); label("Forward rate constant k56 (e.g., ERK-PP + phosphatase3 -> ERK-PP-phosphatase3; 2 reactions) (cell/(molecules*s))") # Table S1b 'k56' = 2.35E-05
    koff_phosphatase3_erk_product <- fixed(2.46e-1); label("Reverse rate constant kd57 (e.g., ERK-PP-phosphatase3 -> ERK-P + phosphatase3; 4 reactions) (1/s)") # Table S1b 'kd57' = 2.46E-01
    kon_phosphatase3_erk_product <- fixed(0); label("Forward rate constant k57 (e.g., ERK-P + phosphatase3 -> ERK-PP-phosphatase3; 4 reactions) (cell/(molecules*s))") # Table S1b 'k57' = 0.00E+00
    kon_phosphatase3_erk_p <- fixed(8.33e-6); label("Forward rate constant k58 (e.g., phosphatase3 + ERK-P -> ERK-P-phosphatase3; 2 reactions) (cell/(molecules*s))") # Table S1b 'k58' = 8.33E-06
    koff_phosphatase3_erk_p <- fixed(5e-1); label("Reverse rate constant kd58 (e.g., ERK-P-phosphatase3 -> phosphatase3 + ERK-P; 2 reactions) (1/s)") # Table S1b 'kd58' = 5.00E-01
    kon_mek_erk <- fixed(8.91e-5); label("Forward rate constant k52 (e.g., ERK + MEK-PP -> ERK-MEK-PP; 4 reactions) (cell/(molecules*s))") # Table S1b 'k52' = 8.91E-05
    kon_raf_mek <- fixed(1.96e-5); label("Forward rate constant k44 (e.g., MEK + BRaf* -> MEK-BRaf*; 8 reactions) (cell/(molecules*s))") # Table S1b 'k44' = 1.96E-05
    kdeg_egfri <- fixed(5.5e-3); label("Forward rate constant k60 (e.g., EGFRi -> degradation; 13 reactions) (1/s)") # Table S1b 'k60' = 5.50E-03
    ksyn_egfri <- fixed(0); label("Reverse rate constant kd60 (e.g., synthesis -> EGFRi; 13 reactions) (molecules/cell/s)") # Table S1b 'kd60' = 0.00E+00
    kdeg_egfi <- fixed(6.7e-4); label("Forward rate constant k61 (EGFi -> degradation) (1/s)") # Table S1b 'k61' = 6.70E-04
    ksyn_egfi <- fixed(0); label("Reverse rate constant kd61 (synthesis -> EGFi) (molecules/cell/s)") # Table S1b 'kd61' = 0.00E+00
    koff_grb2 <- fixed(2.75e-1); label("Reverse rate constant kd63 (e.g., (EGF-EGFR*)2-GAP-Grb2 -> Grb2 + (EGF-EGFR*)2-GAP; 2 reactions) (1/s)") # Table S1b 'kd63' = 2.75E-01
    kon_erk_pp_sos <- fixed(1.66e-7); label("Forward rate constant k126 (e.g., ERK-PP + (EGF-EGFR*)2-GAP-Grb2-Sos -> (EGF-EGFR*)2-GAP-Grb2-Sos-ERK-PP; 6 reactions) (cell/(molecules*s))") # Table S1b 'k126' = 1.66E-07
    koff_erk_pp_sos <- fixed(2); label("Reverse rate constant kd126 (e.g., (EGF-EGFR*)2-GAP-Grb2-Sos-ERK-PP -> ERK-PP + (EGF-EGFR*)2-GAP-Grb2-Sos; 6 reactions) (1/s)") # Table S1b 'kd126' = 2.00E+00
    k_phosphorylation_sos <- fixed(1e-4); label("Reverse rate constant kd127 (e.g., (EGF-EGFR*)2-GAP-Grb2-Sos-ERK-PP -> ERK-PP; 6 reactions) (1/s)") # Table S1b 'kd127' = 1.00E-04
    kon_erk_pp_sosi <- fixed(0); label("Reverse re-association constant for ERK-PP feedback complex release (inactive at 0) (1/s)") # Table S1b 'k127' = 0.00E+00
    ksyn_basal <- fixed(2.17); label("Zero-order basal synthesis rate constant for GAP, Grb2, Sos, Ras-GDP, Shc, and Grb2-Sos (molecules/cell/s)") # Table S1b 'k200' = 2.17E+00
    kdeg_gap <- fixed(1.81e-4); label("Forward rate constant kd214 (GAP -> degradation) (1/s)") # Table S1b 'kd214' = 1.81E-04
    kdeg_grb2 <- fixed(1.97e-4); label("Forward rate constant kd222 (Grb2 -> degradation) (1/s)") # Table S1b 'kd222' = 1.97E-04
    kdeg_sos <- fixed(8.25e-5); label("Forward rate constant kd224 (Sos -> degradation) (1/s)") # Table S1b 'kd224' = 8.25E-05
    kdeg_ras_gdp <- fixed(3.01e-5); label("Forward rate constant kd226 (Ras-GDP -> degradation) (1/s)") # Table S1b 'kd226' = 3.01E-05
    kdeg_shc <- fixed(3e-5); label("Forward rate constant kd231 (Shc -> degradation) (1/s)") # Table S1b 'kd231' = 3.00E-05
    kdeg_grb2_sos <- fixed(5.43e-5); label("Forward rate constant kd230 (Grb2-Sos -> degradation) (1/s)") # Table S1b 'kd230' = 5.43E-05
    kon_gap_ras_gtp <- fixed(1e-7); label("Forward rate constant k300 (e.g., GAP + Ras-GTP -> GAP-Ras-GTP; 5 reactions) (cell/(molecules*s))") # Table S1b 'k300' = 1.00E-07
    koff_drug1_mek <- fixed(1e-2); label("MEK inhibitor (Drug1) dissociation rate constant from MEK-Drug1 (1/s)") # Table S1b 'kd401' = 1.00E-02
    koff_drug2_egfr <- fixed(1e-2); label("EGFR inhibitor (Drug2) dissociation rate constant from EGFR-Drug2 (1/s)") # Table S1b 'kd402' = 1.00E-02
    koff_drug3_braf <- fixed(1e-2); label("BRaf inhibitor (Drug3) dissociation rate constant from BRaf-Drug3 (1/s)") # Table S1b 'kd403' = 1.00E-02
    kon_cdc25c_erk_pp <- fixed(8.91e-10); label("Forward rate constant kadd1 (CDC25C + ERK-PP -> CDC25C-ERK-PP) (cell/(molecules*s))") # Table S1b 'kadd1' = 8.91E-10
    kon_cdc25cp_erk_pp <- fixed(1.6); label("Forward rate constant kadd2 (CDC25C* + ERK-PP -> CDC25C-ERK-PP) (cell/(molecules*s))") # Table S1b 'kadd2' = 1.60E+00
    kon_cdc25cp_egfr_dimer_p <- fixed(8.33e-11); label("Forward rate constant kadd3 ((EGF-EGFR*)2 + CDC25C* -> (EGF-EGFR*)2-CDC25C*) (cell/(molecules*s))") # Table S1b 'kadd3' = 8.33E-11
    kon_cdc25cp_egfr_dimer <- fixed(2.46e-2); label("Forward rate constant kadd4 ((EGF-EGFR)2 + CDC25C* -> (EGF-EGFR*)2-CDC25C*) (cell/(molecules*s))") # Table S1b 'kadd4' = 2.46E-02
    koff_cdc25c_erk_pp <- fixed(1.83e-2); label("Reverse rate constant kdadd1 (CDC25C-ERK-PP -> CDC25C + ERK-PP) (1/s)") # Table S1b 'kdadd1' = 1.83E-02
    koff_cdc25cp_erk_pp <- fixed(1.6e1); label("Reverse rate constant kdadd2 (CDC25C-ERK-PP -> CDC25C* + ERK-PP) (1/s)") # Table S1b 'kdadd2' = 1.60E+01
    koff_cdc25cp_egfr_dimer_p <- fixed(5e-1); label("Reverse rate constant kdadd3 ((EGF-EGFR*)2-CDC25C* -> (EGF-EGFR*)2 + CDC25C*) (1/s)") # Table S1b 'kdadd3' = 5.00E-01
    koff_cdc25cp_egfr_dimer <- fixed(2.46e-1); label("Reverse rate constant kdadd4 ((EGF-EGFR*)2-CDC25C* -> (EGF-EGFR)2 + CDC25C*) (1/s)") # Table S1b 'kdadd4' = 2.46E-01
    kon_craf_braf_drug3 <- fixed(1.66e-8); label("Forward rate constant k288 (BRaf-Drug3-Ras-GTP + CRaf -> BRaf-Drug3-CRaf-Ras-GTP) (cell/(molecules*s))") # Table S1b 'k288' = 1.66E-08
    koff_craf_braf_drug3 <- fixed(5.3e-3); label("Reverse rate constant kd288 (BRaf-Drug3-CRaf-Ras-GTP -> BRaf-Drug3-Ras-GTP + CRaf) (1/s)") # Table S1b 'kd288' = 5.30E-03
  })

  model({
    # Back-transform log-stored kinetic constants
    ksyn_egfr <- exp(lksyn_egfr)
    kon_ras_gdp_gtp_complex <- exp(lkon_ras_gdp_gtp_complex)

    # ---- Initial conditions (Table S1a) ----
    egf(0) <- egf0
    drug1(0) <- drug1_0
    drug2(0) <- drug2_0
    drug3(0) <- drug3_0
    egfr(0) <- egfr_0
    prot(0) <- prot_0
    gap(0) <- gap_0
    grb2(0) <- grb2_0
    sos(0) <- sos_0
    ras_gdp(0) <- ras_gdp_0
    grb2_sos(0) <- grb2_sos_0
    shc(0) <- shc_0
    braf(0) <- braf_0
    phosphatase1(0) <- phosphatase1_0
    mek(0) <- mek_0
    phosphatase2(0) <- phosphatase2_0
    erk(0) <- erk_0
    phosphatase3(0) <- phosphatase3_0
    cdc25c(0) <- cdc25c_0
    craf(0) <- craf_0

    # ---- Elementary mass-action reaction rates (Table S1c, R1-R190; molecules/cell/s) ----
    v1 <- kon_drug1_mek * mek * drug1 - koff_drug1_mek * mek_drug1 # Table S1c R1: MEK + Drug1 <-> MEK-Drug1
    v2 <- kon_drug2_egfr * egfr * drug2 - koff_drug2_egfr * egfr_drug2 # Table S1c R2: EGFR + Drug2 <-> EGFR-Drug2
    v3 <- kon_drug3_braf * braf * drug3 - koff_drug3_braf * braf_drug3 # Table S1c R3: BRaf + Drug3 <-> BRaf-Drug3
    v4 <- kdeg_gap * gap - ksyn_basal # Table S1c R4: GAP + 0 <-> 0
    v5 <- kdeg_grb2 * grb2 - ksyn_basal # Table S1c R5: Grb2 + 0 <-> 0
    v6 <- kdeg_sos * sos - ksyn_basal # Table S1c R6: Sos + 0 <-> 0
    v7 <- kdeg_ras_gdp * ras_gdp - ksyn_basal # Table S1c R7: Ras-GDP + 0 <-> 0
    v8 <- kdeg_shc * shc - ksyn_basal # Table S1c R8: Shc + 0 <-> 0
    v9 <- kdeg_grb2_sos * grb2_sos - ksyn_basal # Table S1c R9: Grb2-Sos + 0 <-> 0
    v10 <- kdeg_egfri * egfri - ksyn_egfri # Table S1c R10: EGFRi + 0 <-> 0
    v11 <- kdeg_egfi * egfi - ksyn_egfi # Table S1c R11: EGFi + 0 <-> 0
    v12 <- kdeg_egfri * egf_egfrip2 - ksyn_egfri # Table S1c R12: (EGF-EGFRi*)2 + 0 <-> 0
    v13 <- kdeg_egfri * egf_egfrip2_gap - ksyn_egfri # Table S1c R13: (EGF-EGFRi*)2-GAP + 0 <-> 0
    v14 <- kdeg_egfri * egf_egfrip2_gap_grb2 - ksyn_egfri # Table S1c R14: (EGF-EGFRi*)2-GAP-Grb2 + 0 <-> 0
    v15 <- kdeg_egfri * egf_egfrip2_gap_grb2_sos - ksyn_egfri # Table S1c R15: (EGF-EGFRi*)2-GAP-Grb2-Sos + 0 <-> 0
    v16 <- kdeg_egfri * egf_egfrip2_gap_grb2_sos_ras_gdp - ksyn_egfri # Table S1c R16: (EGF-EGFRi*)2-GAP-Grb2-Sos-Ras-GDP + 0 <-> 0
    v17 <- kdeg_egfri * egf_egfrip2_gap_grb2_sos_ras_gtp - ksyn_egfri # Table S1c R17: (EGF-EGFRi*)2-GAP-Grb2-Sos-Ras-GTP + 0 <-> 0
    v18 <- kdeg_egfri * egf_egfrip2_gap_shc - ksyn_egfri # Table S1c R18: (EGF-EGFRi*)2-GAP-SHC + 0 <-> 0
    v19 <- kdeg_egfri * egf_egfrip2_gap_shcp - ksyn_egfri # Table S1c R19: (EGF-EGFRi*)2-GAP-SHC* + 0 <-> 0
    v20 <- kdeg_egfri * egf_egfrip2_gap_shcp_grb2 - ksyn_egfri # Table S1c R20: (EGF-EGFRi*)2-GAP-SHC*-Grb2 + 0 <-> 0
    v21 <- kdeg_egfri * egf_egfrip2_gap_shcp_grb2_sos - ksyn_egfri # Table S1c R21: (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos + 0 <-> 0
    v22 <- kdeg_egfri * egf_egfrip2_gap_shcp_grb2_sos_ras_gdp - ksyn_egfri # Table S1c R22: (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos-Ras-GDP + 0 <-> 0
    v23 <- kdeg_egfri * egf_egfrip2_gap_shcp_grb2_sos_ras_gtp - ksyn_egfri # Table S1c R23: (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos-Ras-GTP + 0 <-> 0
    v24 <- kon_phosphatase3_erk_pp * erk_pp * phosphatase3 - koff_phosphatase3_erk_pp * erk_pp_phosphatase3 # Table S1c R24: ERK-PP + phosphatase3 <-> ERK-PP-phosphatase3
    v25 <- kon_phosphatase3_erk_product * erk_p * phosphatase3 - koff_phosphatase3_erk_product * erk_pp_phosphatase3 # Table S1c R25: ERK-P + phosphatase3 <-> ERK-PP-phosphatase3
    v26 <- kon_phosphatase3_erk_p * phosphatase3 * erk_p - koff_phosphatase3_erk_p * erk_p_phosphatase3 # Table S1c R26: phosphatase3 + ERK-P <-> ERK-P-phosphatase3
    v27 <- kon_phosphatase3_erk_product * erk * phosphatase3 - koff_phosphatase3_erk_product * erk_p_phosphatase3 # Table S1c R27: ERK + phosphatase3 <-> ERK-P-phosphatase3
    v28 <- kon_phosphatase3_erk_pp * erki_pp * phosphatase3 - koff_phosphatase3_erk_pp * erki_pp_phosphatase3 # Table S1c R28: ERKi-PP + phosphatase3 <-> ERKi-PP-phosphatase3
    v29 <- kon_phosphatase3_erk_product * erki_p * phosphatase3 - koff_phosphatase3_erk_product * erki_pp_phosphatase3 # Table S1c R29: ERKi-P + phosphatase3 <-> ERKi-PP-phosphatase3
    v30 <- kon_phosphatase3_erk_p * phosphatase3 * erki_p - koff_phosphatase3_erk_p * erki_p_phosphatase3 # Table S1c R30: phosphatase3 + ERKi-P <-> ERKi-P-phosphatase3
    v31 <- kon_phosphatase3_erk_product * erk * phosphatase3 - koff_phosphatase3_erk_product * erki_p_phosphatase3 # Table S1c R31: ERK + phosphatase3 <-> ERKi-P-phosphatase3
    v32 <- kon_mek_erk * erk * mek_pp - koff_mek_erk * erk_mek_pp # Table S1c R32: ERK + MEK-PP <-> ERK-MEK-PP
    v33 <- kon_mek_erk_p * mek_pp * erk_p - koff_mek_erk_p * erk_mek_pp # Table S1c R33: MEK-PP + ERK-P <-> ERK-MEK-PP
    v34 <- kon_mek_erk * mek_pp * erk_p - koff_mek_erk * erk_p_mek_pp # Table S1c R34: MEK-PP + ERK-P <-> ERK-P-MEK-PP
    v35 <- kon_mek_erk_pp * erk_pp * mek_pp - koff_mek_erk_pp * erk_p_mek_pp # Table S1c R35: ERK-PP + MEK-PP <-> ERK-P-MEK-PP
    v36 <- kon_mek_erk * erk * meki_pp - koff_mek_erk * erki_meki_pp # Table S1c R36: ERK + MEKi-PP <-> ERKi-MEKi-PP
    v37 <- kon_mek_erk_p * erki_p * meki_pp - koff_mek_erk_p * erki_meki_pp # Table S1c R37: ERKi-P + MEKi-PP <-> ERKi-MEKi-PP
    v38 <- kon_mek_erk * meki_pp * erki_p - koff_mek_erk * erki_p_meki_pp # Table S1c R38: MEKi-PP + ERKi-P <-> ERKi-P-MEKi-PP
    v39 <- kon_mek_erk_pp * erki_pp * meki_pp - koff_mek_erk_pp * erki_p_meki_pp # Table S1c R39: ERKi-PP + MEKi-PP <-> ERKi-P-MEKi-PP
    v40 <- kon_prot * egf_egfrp2_gap_grb2 * prot - koff_prot * egf_egfrp2_gap_grb2_prot # Table S1c R40: (EGF-EGFR*)2-GAP-Grb2 + Prot <-> (EGF-EGFR*)2-GAP-Grb2-Prot
    v41 <- kon_proti * egf_egfrip2_gap_grb2 * proti - koff_proti * egf_egfrp2_gap_grb2_prot # Table S1c R41: (EGF-EGFRi*)2-GAP-Grb2 + Proti <-> (EGF-EGFR*)2-GAP-Grb2-Prot
    v42 <- k_internalization_egfr * egfr - k_recycling_egfr * egfri # Table S1c R42: EGFR + 0 <-> EGFRi
    v43 <- k_internalization_egfr * egf_egfrp2 - k_recycling_egfr * egf_egfrip2 # Table S1c R43: (EGF-EGFR*)2 + 0 <-> (EGF-EGFRi*)2
    v44 <- k_internalization_egfr * egf_egfrp2_gap_grb2 - k_recycling_egfr * egf_egfrip2_gap_grb2 # Table S1c R44: (EGF-EGFR*)2-GAP-Grb2 + 0 <-> (EGF-EGFRi*)2-GAP-Grb2
    v45 <- k_proti_prot * proti - k_prot_proti * prot # Table S1c R45: Proti + 0 <-> Prot
    v46 <- k_internalization_egfr * egf_egfrp2_gap - k_recycling_egfr * egf_egfrip2_gap # Table S1c R46: (EGF-EGFR*)2-GAP + 0 <-> (EGF-EGFRi*)2-GAP
    v47 <- k_internalization_egfr * egf_egfrp2_gap_shc - k_recycling_egfr * egf_egfrip2_gap_shc # Table S1c R47: (EGF-EGFR*)2-GAP-SHC + 0 <-> (EGF-EGFRi*)2-GAP-SHC
    v48 <- k_internalization_egfr * egf_egfrp2_gap_shcp - k_recycling_egfr * egf_egfrip2_gap_shcp # Table S1c R48: (EGF-EGFR*)2-GAP-SHC* + 0 <-> (EGF-EGFRi*)2-GAP-SHC*
    v49 <- k_internalization_egfr * egf_egfrp2_gap_grb2_sos - k_recycling_egfr * egf_egfrip2_gap_grb2_sos # Table S1c R49: (EGF-EGFR*)2-GAP-Grb2-Sos + 0 <-> (EGF-EGFRi*)2-GAP-Grb2-Sos
    v50 <- kon_prot * egf_egfrp2_gap_grb2_sos * prot - koff_prot * egf_egfrp2_gap_grb2_sos_prot # Table S1c R50: (EGF-EGFR*)2-GAP-Grb2-Sos + Prot <-> (EGF-EGFR*)2-GAP-Grb2-Sos-Prot
    v51 <- kon_proti * proti * egf_egfrip2_gap_grb2_sos - koff_proti * egf_egfrp2_gap_grb2_sos_prot # Table S1c R51: Proti + (EGF-EGFRi*)2-GAP-Grb2-Sos <-> (EGF-EGFR*)2-GAP-Grb2-Sos-Prot
    v52 <- k_internalization_egfr * egf_egfrp2_gap_grb2_sos_ras_gdp - k_recycling_egfr * egf_egfrip2_gap_grb2_sos_ras_gdp # Table S1c R52: (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GDP + 0 <-> (EGF-EGFRi*)2-GAP-Grb2-Sos-Ras-GDP
    v53 <- kon_prot * egf_egfrp2_gap_grb2_sos_ras_gdp * prot - koff_prot * egf_egfrp2_gap_grb2_sos_ras_gdp_prot # Table S1c R53: (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GDP + Prot <-> (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GDP-Prot
    v54 <- kon_proti * proti * egf_egfrip2_gap_grb2_sos_ras_gdp - koff_proti * egf_egfrp2_gap_grb2_sos_ras_gdp_prot # Table S1c R54: Proti + (EGF-EGFRi*)2-GAP-Grb2-Sos-Ras-GDP <-> (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GDP-Prot
    v55 <- k_internalization_egfr * egf_egfrp2_gap_grb2_sos_ras_gtp - k_recycling_egfr * egf_egfrip2_gap_grb2_sos_ras_gtp # Table S1c R55: (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GTP + 0 <-> (EGF-EGFRi*)2-GAP-Grb2-Sos-Ras-GTP
    v56 <- kon_prot * egf_egfrp2_gap_grb2_sos_ras_gtp * prot - koff_prot * egf_egfrp2_gap_grb2_sos_ras_gtp_prot # Table S1c R56: (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GTP + Prot <-> (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GTP-Prot
    v57 <- kon_proti * proti * egf_egfrip2_gap_grb2_sos_ras_gtp - koff_proti * egf_egfrp2_gap_grb2_sos_ras_gtp_prot # Table S1c R57: Proti + (EGF-EGFRi*)2-GAP-Grb2-Sos-Ras-GTP <-> (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GTP-Prot
    v58 <- k_internalization_egfr * egf_egfrp2_gap_shcp_grb2 - k_recycling_egfr * egf_egfrip2_gap_shcp_grb2 # Table S1c R58: (EGF-EGFR*)2-GAP-SHC*-Grb2 + 0 <-> (EGF-EGFRi*)2-GAP-SHC*-Grb2
    v59 <- kon_prot * egf_egfrp2_gap_shcp_grb2 * prot - koff_prot * egf_egfrp2_gap_shcp_grb2_prot # Table S1c R59: (EGF-EGFR*)2-GAP-SHC*-Grb2 + Prot <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Prot
    v60 <- kon_proti * proti * egf_egfrip2_gap_shcp_grb2 - koff_proti * egf_egfrp2_gap_shcp_grb2_prot # Table S1c R60: Proti + (EGF-EGFRi*)2-GAP-SHC*-Grb2 <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Prot
    v61 <- k_internalization_egfr * egf_egfrp2_gap_shcp_grb2_sos - k_recycling_egfr * egf_egfrip2_gap_shcp_grb2_sos # Table S1c R61: (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos + 0 <-> (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos
    v62 <- kon_prot * egf_egfrp2_gap_shcp_grb2_sos * prot - koff_prot * egf_egfrp2_gap_shcp_grb2_sos_prot # Table S1c R62: (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos + Prot <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Prot
    v63 <- kon_proti * proti * egf_egfrip2_gap_shcp_grb2_sos - koff_proti * egf_egfrp2_gap_shcp_grb2_sos_prot # Table S1c R63: Proti + (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Prot
    v64 <- k_internalization_egfr * egf_egfrp2_gap_shcp_grb2_sos_ras_gdp - k_recycling_egfr * egf_egfrip2_gap_shcp_grb2_sos_ras_gdp # Table S1c R64: (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GDP + 0 <-> (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos-Ras-GDP
    v65 <- kon_prot * egf_egfrp2_gap_shcp_grb2_sos_ras_gdp * prot - koff_prot * egf_egfrp2_gap_shcp_grb2_sos_ras_gdp_prot # Table S1c R65: (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GDP + Prot <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GDP-Prot
    v66 <- kon_proti * proti * egf_egfrip2_gap_shcp_grb2_sos_ras_gdp - koff_proti * egf_egfrp2_gap_shcp_grb2_sos_ras_gdp_prot # Table S1c R66: Proti + (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos-Ras-GDP <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GDP-Prot
    v67 <- k_internalization_egfr * egf_egfrp2_gap_shcp_grb2_sos_ras_gtp - k_recycling_egfr * egf_egfrip2_gap_shcp_grb2_sos_ras_gtp # Table S1c R67: (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GTP + 0 <-> (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos-Ras-GTP
    v68 <- kon_prot * egf_egfrp2_gap_shcp_grb2_sos_ras_gtp * prot - koff_prot * egf_egfrp2_gap_shcp_grb2_sos_ras_gtp_prot # Table S1c R68: (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GTP + Prot <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GTP-Prot
    v69 <- kon_proti * egf_egfrip2_gap_shcp_grb2_sos_ras_gtp * proti - koff_proti * egf_egfrp2_gap_shcp_grb2_sos_ras_gtp_prot # Table S1c R69: (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos-Ras-GTP + Proti <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GTP-Prot
    v70 <- kon_phosphatase2_mek_pp * mek_pp * phosphatase2 - koff_phosphatase2_mek_pp * mek_pp_phosphatase2 # Table S1c R70: MEK-PP + phosphatase2 <-> MEK-PP-phosphatase2
    v71 <- kon_phosphatase2_mek_product * mek_p * phosphatase2 - koff_phosphatase2_mek_product * mek_pp_phosphatase2 # Table S1c R71: MEK-P + phosphatase2 <-> MEK-PP-phosphatase2
    v72 <- kon_phosphatase2_mek_p * phosphatase2 * mek_p - koff_phosphatase2_mek_p * mek_p_phosphatase2 # Table S1c R72: phosphatase2 + MEK-P <-> MEK-P-phosphatase2
    v73 <- kon_phosphatase2_mek_product * mek * phosphatase2 - koff_phosphatase2_mek_product * mek_p_phosphatase2 # Table S1c R73: MEK + phosphatase2 <-> MEK-P-phosphatase2
    v74 <- kon_phosphatase2_mek_pp * meki_pp * phosphatase2 - koff_phosphatase2_mek_pp * meki_pp_phosphatase2 # Table S1c R74: MEKi-PP + phosphatase2 <-> MEKi-PP-phosphatase2
    v75 <- kon_phosphatase2_mek_product * meki_p * phosphatase2 - koff_phosphatase2_mek_product * meki_pp_phosphatase2 # Table S1c R75: MEKi-P + phosphatase2 <-> MEKi-PP-phosphatase2
    v76 <- kon_phosphatase2_mek_p * phosphatase2 * meki_p - koff_phosphatase2_mek_p * meki_p_phosphatase2 # Table S1c R76: phosphatase2 + MEKi-P <-> MEKi-P-phosphatase2
    v77 <- kon_phosphatase2_mek_product * mek * phosphatase2 - koff_phosphatase2_mek_product * meki_p_phosphatase2 # Table S1c R77: MEK + phosphatase2 <-> MEKi-P-phosphatase2
    v78 <- kon_erk_pp_sos * erk_pp * egf_egfrp2_gap_grb2_sos - koff_erk_pp_sos * egf_egfrp2_gap_grb2_sos_erk_pp # Table S1c R78: ERK-PP + (EGF-EGFR*)2-GAP-Grb2-Sos <-> (EGF-EGFR*)2-GAP-Grb2-Sos-ERK-PP
    v79 <- kon_erk_pp_sos * erki_pp * egf_egfrip2_gap_grb2_sos - koff_erk_pp_sos * egf_egfrip2_gap_grb2_sos_erki_pp # Table S1c R79: ERKi-PP + (EGF-EGFRi*)2-GAP-Grb2-Sos <-> (EGF-EGFRi*)2-GAP-Grb2-Sos-ERKi-PP
    v80 <- kon_erk_pp_sos * erk_pp * egf_egfrp2_gap_shcp_grb2_sos - koff_erk_pp_sos * egf_egfrp2_gap_shcp_grb2_sos_erk_pp # Table S1c R80: ERK-PP + (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-ERK-PP
    v81 <- kon_erk_pp_sos * erki_pp * egf_egfrip2_gap_shcp_grb2_sos - koff_erk_pp_sos * egf_egfrip2_gap_shcp_grb2_sos_erki_pp # Table S1c R81: ERKi-PP + (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos <-> (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos-ERKi-PP
    v82 <- kon_erk_pp_sos * erk_pp * sos - koff_erk_pp_sos * sos_erk_pp # Table S1c R82: ERK-PP + Sos <-> Sos-ERK-PP
    v83 <- kon_erk_pp_sos * erki_pp * sos - koff_erk_pp_sos * sos_erki_pp # Table S1c R83: ERKi-PP + Sos <-> Sos-ERKi-PP
    v84 <- kon_erk_pp_sosi * erk_pp - k_phosphorylation_sos * egf_egfrp2_gap_grb2_sos_erk_pp # Table S1c R84: ERK-PP + 0 <-> (EGF-EGFR*)2-GAP-Grb2-Sos-ERK-PP
    v85 <- kon_erk_pp_sosi * erk_pp - k_phosphorylation_sos * egf_egfrp2_gap_shcp_grb2_sos_erk_pp # Table S1c R85: ERK-PP + 0 <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-ERK-PP
    v86 <- kon_erk_pp_sosi * erk_pp * sosi - k_phosphorylation_sos * sos_erk_pp # Table S1c R86: ERK-PP + Sosi <-> Sos-ERK-PP
    v87 <- kon_erk_pp_sosi * erki_pp - k_phosphorylation_sos * egf_egfrip2_gap_grb2_sos_erki_pp # Table S1c R87: ERKi-PP + 0 <-> (EGF-EGFRi*)2-GAP-Grb2-Sos-ERKi-PP
    v88 <- kon_erk_pp_sosi * erki_pp - k_phosphorylation_sos * egf_egfrip2_gap_shcp_grb2_sos_erki_pp # Table S1c R88: ERKi-PP + 0 <-> (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos-ERKi-PP
    v89 <- kon_erk_pp_sosi * erki_pp * sosi - k_phosphorylation_sos * sos_erki_pp # Table S1c R89: ERKi-PP + Sosi <-> Sos-ERKi-PP
    v90 <- kon_phosphatase1_rafp * phosphatase1 * brafp - koff_phosphatase1_rafp * brafp_phosphatase1 # Table S1c R90: Phosphatase1 + BRaf* <-> BRaf*-phosphatase1
    v91 <- kon_phosphatase1_raf * braf * phosphatase1 - koff_phosphatase1_raf * brafp_phosphatase1 # Table S1c R91: BRaf + Phosphatase1 <-> BRaf*-phosphatase1
    v92 <- kon_phosphatase1_rafp * phosphatase1 * brafip - koff_phosphatase1_rafp * brafip_phosphatase1 # Table S1c R92: Phosphatase1 + BRafi* <-> BRafi*-phosphatase1
    v93 <- kon_phosphatase1_raf * braf * phosphatase1 - koff_phosphatase1_raf * brafip_phosphatase1 # Table S1c R93: BRaf + Phosphatase1 <-> BRafi*-phosphatase1
    v94 <- kon_raf_mek * mek * brafp - koff_raf_mek * mek_brafp # Table S1c R94: MEK + BRaf* <-> MEK-BRaf*
    v95 <- kon_raf_mek_product * mek_p * brafp - koff_raf_mek_product * mek_brafp # Table S1c R95: MEK-P + BRaf* <-> MEK-BRaf*
    v96 <- kon_raf_mek * mek_p * brafp - koff_raf_mek * mek_p_brafp # Table S1c R96: MEK-P + BRaf* <-> MEK-P-BRaf*
    v97 <- kon_raf_mek_pp * mek_pp * brafp - koff_raf_mek_pp * mek_p_brafp # Table S1c R97: MEK-PP + BRaf* <-> MEK-P-BRaf*
    v98 <- kon_raf_mek * mek * brafip - koff_raf_mek * mek_brafip # Table S1c R98: MEK + BRafi* <-> MEK-BRafi*
    v99 <- kon_raf_mek_product * meki_p * brafip - koff_raf_mek_product * mek_brafip # Table S1c R99: MEKi-P + BRafi* <-> MEK-BRafi*
    v100 <- kon_raf_mek * brafip * meki_p - koff_raf_mek * mek_p_brafip # Table S1c R100: BRafi* + MEKi-P <-> MEK-P-BRafi*
    v101 <- kon_raf_mek_pp * brafip * meki_pp - koff_raf_mek_pp * mek_p_brafip # Table S1c R101: BRafi* + MEKi-PP <-> MEK-P-BRafi*
    v102 <- kon_phosphatase1_rafp * phosphatase1 * crafp - koff_phosphatase1_rafp * crafp_phosphatase1 # Table S1c R102: Phosphatase1 + CRaf* <-> CRaf*-phosphatase1
    v103 <- kon_phosphatase1_raf * craf * phosphatase1 - koff_phosphatase1_raf * crafp_phosphatase1 # Table S1c R103: CRaf + Phosphatase1 <-> CRaf*-phosphatase1
    v104 <- kon_phosphatase1_rafp * phosphatase1 * crafip - koff_phosphatase1_rafp * crafip_phosphatase1 # Table S1c R104: Phosphatase1 + CRafi* <-> CRafi*-phosphatase1
    v105 <- kon_phosphatase1_raf * craf * phosphatase1 - koff_phosphatase1_raf * crafip_phosphatase1 # Table S1c R105: CRaf + Phosphatase1 <-> CRafi*-phosphatase1
    v106 <- kon_raf_mek * mek * crafp - koff_raf_mek * mek_crafp # Table S1c R106: MEK + CRaf* <-> MEK-CRaf*
    v107 <- kon_raf_mek_product * mek_p * crafp - koff_raf_mek_product * mek_crafp # Table S1c R107: MEK-P + CRaf* <-> MEK-CRaf*
    v108 <- kon_raf_mek * mek_p * crafp - koff_raf_mek * mek_p_crafp # Table S1c R108: MEK-P + CRaf* <-> MEK-P-CRaf*
    v109 <- kon_raf_mek_pp * mek_pp * crafp - koff_raf_mek_pp * mek_p_crafp # Table S1c R109: MEK-PP + CRaf* <-> MEK-P-CRaf*
    v110 <- kon_raf_mek * mek * crafip - koff_raf_mek * mek_crafip # Table S1c R110: MEK + CRafi* <-> MEK-CRafi*
    v111 <- kon_raf_mek_product * meki_p * crafip - koff_raf_mek_product * mek_crafip # Table S1c R111: MEKi-P + CRafi* <-> MEK-CRafi*
    v112 <- kon_raf_mek * crafip * meki_p - koff_raf_mek * mek_p_crafip # Table S1c R112: CRafi* + MEKi-P <-> MEK-P-CRafi*
    v113 <- kon_raf_mek_pp * crafip * meki_pp - koff_raf_mek_pp * mek_p_crafip # Table S1c R113: CRafi* + MEKi-PP <-> MEK-P-CRafi*
    v114 <- kon_ras_gtp_raf * ras_gtp * braf - koff_ras_gtp_raf * braf_ras_gtp # Table S1c R114: Ras-GTP + BRaf <-> BRaf-Ras-GTP
    v115 <- kon_raf * ras_gtpp * brafp - koff_raf * braf_ras_gtp # Table S1c R115: Ras-GTP* + BRaf* <-> BRaf-Ras-GTP
    v116 <- kon_ras_gtp_raf * braf_ras_gtp * craf - koff_ras_gtp_raf * braf_craf_ras_gtp # Table S1c R116: BRaf-Ras-GTP + CRaf <-> BRaf-CRaf-Ras-GTP
    v117 <- kon_raf * braf_ras_gtp * crafp - koff_raf * braf_craf_ras_gtp # Table S1c R117: BRaf-Ras-GTP + CRaf* <-> BRaf-CRaf-Ras-GTP
    v118 <- kon_ras_gtp_raf * ras_gtpi * braf - koff_ras_gtp_raf * braf_ras_gtpi # Table S1c R118: Ras-GTPi + BRaf <-> BRaf-Ras-GTPi
    v119 <- kon_raf * ras_gtpip * brafip - koff_raf * braf_ras_gtpi # Table S1c R119: Ras-GTPi* + BRafi* <-> BRaf-Ras-GTPi
    v120 <- kon_ras_gtp_raf * braf_ras_gtpi * craf - koff_ras_gtp_raf * braf_craf_ras_gtpi # Table S1c R120: BRaf-Ras-GTPi + CRaf <-> BRaf-CRaf-Ras-GTPi
    v121 <- kon_raf * braf_ras_gtpi * crafip - koff_raf * braf_craf_ras_gtpi # Table S1c R121: BRaf-Ras-GTPi + CRafi* <-> BRaf-CRaf-Ras-GTPi
    v122 <- kon_ras_gtp_raf * ras_gtp * braf_drug3 - koff_ras_gtp_raf * braf_drug3_ras_gtp # Table S1c R122: Ras-GTP + BRaf-Drug3 <-> BRaf-Drug3-Ras-GTP
    v123 <- kon_raf * ras_gtpp * brafp_drug3 - koff_raf * braf_drug3_ras_gtp # Table S1c R123: Ras-GTP* + BRaf*-Drug3 <-> BRaf-Drug3-Ras-GTP
    v124 <- kon_craf_braf_drug3 * braf_drug3_ras_gtp * craf - koff_craf_braf_drug3 * braf_drug3_craf_ras_gtp # Table S1c R124: BRaf-Drug3-Ras-GTP + CRaf <-> BRaf-Drug3-CRaf-Ras-GTP
    v125 <- kon_raf * braf_ras_gtp * crafp - koff_raf * braf_drug3_craf_ras_gtp # Table S1c R125: BRaf-Ras-GTP + CRaf* <-> BRaf-Drug3-CRaf-Ras-GTP
    v126 <- kon_ras_gdp * ras_gdp * egf_egfrp2_gap_grb2_sos - koff_ras_gdp * egf_egfrp2_gap_grb2_sos_ras_gdp # Table S1c R126: Ras-GDP + (EGF-EGFR*)2-GAP-Grb2-Sos <-> (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GDP
    v127 <- kon_ras_gtp_gdp_complex * ras_gtp * egf_egfrp2_gap_grb2_sos - koff_ras_gtp_gdp_complex * egf_egfrp2_gap_grb2_sos_ras_gdp # Table S1c R127: Ras-GTP + (EGF-EGFR*)2-GAP-Grb2-Sos <-> (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GDP
    v128 <- kon_ras_gdp * ras_gdp * egf_egfrp2_gap_shcp_grb2_sos - koff_ras_gdp * egf_egfrp2_gap_shcp_grb2_sos_ras_gdp # Table S1c R128: Ras-GDP + (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GDP
    v129 <- kon_ras_gtp_gdp_complex * egf_egfrp2_gap_shcp_grb2_sos * ras_gtp - koff_ras_gtp_gdp_complex * egf_egfrp2_gap_shcp_grb2_sos_ras_gdp # Table S1c R129: (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos + Ras-GTP <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GDP
    v130 <- kon_ras_gdp * ras_gdp * egf_egfrip2_gap_grb2_sos - koff_ras_gdp * egf_egfrip2_gap_grb2_sos_ras_gdp # Table S1c R130: Ras-GDP + (EGF-EGFRi*)2-GAP-Grb2-Sos <-> (EGF-EGFRi*)2-GAP-Grb2-Sos-Ras-GDP
    v131 <- kon_ras_gtp_gdp_complex * ras_gtpi * egf_egfrip2_gap_grb2_sos - koff_ras_gtp_gdp_complex * egf_egfrip2_gap_grb2_sos_ras_gdp # Table S1c R131: Ras-GTPi + (EGF-EGFRi*)2-GAP-Grb2-Sos <-> (EGF-EGFRi*)2-GAP-Grb2-Sos-Ras-GDP
    v132 <- kon_ras_gdp * ras_gdp * egf_egfrip2_gap_shcp_grb2_sos - koff_ras_gdp * egf_egfrip2_gap_shcp_grb2_sos_ras_gdp # Table S1c R132: Ras-GDP + (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos <-> (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos-Ras-GDP
    v133 <- kon_ras_gtp_gdp_complex * egf_egfrip2_gap_shcp_grb2_sos * ras_gtpi - koff_ras_gtp_gdp_complex * egf_egfrip2_gap_shcp_grb2_sos_ras_gdp # Table S1c R133: (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos + Ras-GTPi <-> (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos-Ras-GDP
    v134 <- kon_gap * egf_egfrip2 * gap - koff_gap * egf_egfrip2_gap # Table S1c R134: (EGF-EGFRi*)2 + GAP <-> (EGF-EGFRi*)2-GAP
    v135 <- kon_ras_gtp * egf_egfrp2_gap_grb2_sos * ras_gtpp - koff_ras_gtp * egf_egfrp2_gap_grb2_sos_ras_gtp # Table S1c R135: (EGF-EGFR*)2-GAP-Grb2-Sos + Ras-GTP* <-> (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GTP
    v136 <- kon_ras_gdp_gtp_complex * egf_egfrp2_gap_grb2_sos * ras_gdp - koff_ras_gdp_gtp_complex * egf_egfrp2_gap_grb2_sos_ras_gtp # Table S1c R136: (EGF-EGFR*)2-GAP-Grb2-Sos + Ras-GDP <-> (EGF-EGFR*)2-GAP-Grb2-Sos-Ras-GTP
    v137 <- kon_ras_gtp * egf_egfrp2_gap_shcp_grb2_sos * ras_gtpp - koff_ras_gtp * egf_egfrp2_gap_shcp_grb2_sos_ras_gtp # Table S1c R137: (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos + Ras-GTP* <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GTP
    v138 <- kon_ras_gdp_gtp_complex * egf_egfrp2_gap_shcp_grb2_sos * ras_gdp - koff_ras_gdp_gtp_complex * egf_egfrp2_gap_shcp_grb2_sos_ras_gtp # Table S1c R138: (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos + Ras-GDP <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos-Ras-GTP
    v139 <- kon_ras_gtp * ras_gtpip * egf_egfrip2_gap_grb2_sos - koff_ras_gtp * egf_egfrip2_gap_grb2_sos_ras_gtp # Table S1c R139: Ras-GTPi* + (EGF-EGFRi*)2-GAP-Grb2-Sos <-> (EGF-EGFRi*)2-GAP-Grb2-Sos-Ras-GTP
    v140 <- kon_ras_gdp_gtp_complex * egf_egfrip2_gap_grb2_sos * ras_gdp - koff_ras_gdp_gtp_complex * egf_egfrip2_gap_grb2_sos_ras_gtp # Table S1c R140: (EGF-EGFRi*)2-GAP-Grb2-Sos + Ras-GDP <-> (EGF-EGFRi*)2-GAP-Grb2-Sos-Ras-GTP
    v141 <- kon_ras_gtp * ras_gtpip * egf_egfrip2_gap_shcp_grb2_sos - koff_ras_gtp * egf_egfrip2_gap_shcp_grb2_sos_ras_gtp # Table S1c R141: Ras-GTPi* + (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos <-> (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos-Ras-GTP
    v142 <- kon_ras_gdp_gtp_complex * egf_egfrip2_gap_shcp_grb2_sos * ras_gdp - koff_ras_gdp_gtp_complex * egf_egfrip2_gap_shcp_grb2_sos_ras_gtp # Table S1c R142: (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos + Ras-GDP <-> (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos-Ras-GTP
    v143 <- kon_egf_egfr * egf * egfr - koff_egf_egfr * egf_egfr # Table S1c R143: EGF + EGFR <-> EGF-EGFR
    v144 <- kon_egfr_dimer * egf_egfr * egf_egfr - koff_egfr_dimer * egf_egfr2 # Table S1c R144: EGF-EGFR + EGF-EGFR <-> (EGF-EGFR)2
    v145 <- k_phosphorylation_egfr * egf_egfr2 - k_dephosphorylation_egfr * egf_egfrp2 # Table S1c R145: (EGF-EGFR)2 + 0 <-> (EGF-EGFR*)2
    v146 <- kon_cdc25c_erk_pp * cdc25c * erk_pp - koff_cdc25c_erk_pp * cdc25c_erk_pp # Table S1c R146: CDC25C + ERK-PP <-> CDC25C-ERK-PP
    v147 <- kon_cdc25cp_erk_pp * cdc25cp * erk_pp - koff_cdc25cp_erk_pp * cdc25c_erk_pp # Table S1c R147: CDC25C* + ERK-PP <-> CDC25C-ERK-PP
    v148 <- kon_cdc25cp_egfr_dimer_p * egf_egfrp2 * cdc25cp - koff_cdc25cp_egfr_dimer_p * egf_egfrp2_cdc25cp # Table S1c R148: (EGF-EGFR*)2 + CDC25C* <-> (EGF-EGFR*)2-CDC25C*
    v149 <- kon_cdc25cp_egfr_dimer * egf_egfr2 * cdc25cp - koff_cdc25cp_egfr_dimer * egf_egfrp2_cdc25cp # Table S1c R149: (EGF-EGFR)2 + CDC25C* <-> (EGF-EGFR*)2-CDC25C*
    v150 <- kon_egf_egfri * egfri * egfi - koff_egf_egfri * egf_egfri # Table S1c R150: EGFRi + EGFi <-> EGF-EGFRi
    v151 <- kon_egfr_dimer * egf_egfri * egf_egfri - koff_egfr_dimer * egf_egfri2 # Table S1c R151: EGF-EGFRi + EGF-EGFRi <-> (EGF-EGFRi)2
    v152 <- k_phosphorylation_egfr * egf_egfri2 - k_dephosphorylation_egfr * egf_egfrip2 # Table S1c R152: (EGF-EGFRi)2 + 0 <-> (EGF-EGFRi*)2
    v153 <- ksyn_egfr - kdeg_egfr * egfr # Table S1c R153: 0 + 0 <-> EGFR
    v154 <- kon_gap * egf_egfrp2 * gap - koff_gap * egf_egfrp2_gap # Table S1c R154: (EGF-EGFR*)2 + GAP <-> (EGF-EGFR*)2-GAP
    v155 <- kon_grb2 * grb2 * egf_egfrp2_gap - koff_grb2 * egf_egfrp2_gap_grb2 # Table S1c R155: Grb2 + (EGF-EGFR*)2-GAP <-> (EGF-EGFR*)2-GAP-Grb2
    v156 <- kon_sos * sos * egf_egfrp2_gap_grb2 - koff_sos * egf_egfrp2_gap_grb2_sos # Table S1c R156: Sos + (EGF-EGFR*)2-GAP-Grb2 <-> (EGF-EGFR*)2-GAP-Grb2-Sos
    v157 <- kon_shc * shc * egf_egfrp2_gap - koff_shc * egf_egfrp2_gap_shc # Table S1c R157: Shc + (EGF-EGFR*)2-GAP <-> (EGF-EGFR*)2-GAP-SHC
    v158 <- k_phosphorylation_shc * egf_egfrp2_gap_shc - k_dephosphorylation_shc * egf_egfrp2_gap_shcp # Table S1c R158: (EGF-EGFR*)2-GAP-SHC + 0 <-> (EGF-EGFR*)2-GAP-SHC*
    v159 <- kon_grb2 * grb2 * egf_egfrp2_gap_shcp - koff_grb2_shc * egf_egfrp2_gap_shcp_grb2 # Table S1c R159: Grb2 + (EGF-EGFR*)2-GAP-SHC* <-> (EGF-EGFR*)2-GAP-SHC*-Grb2
    v160 <- kon_sos_shc * sos * egf_egfrp2_gap_shcp_grb2 - koff_sos_shc * egf_egfrp2_gap_shcp_grb2_sos # Table S1c R160: Sos + (EGF-EGFR*)2-GAP-SHC*-Grb2 <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos
    v161 <- kon_shcp_grb2_sos * egf_egfrp2_gap * shcp_grb2_sos - koff_shcp_grb2_sos * egf_egfrp2_gap_shcp_grb2_sos # Table S1c R161: (EGF-EGFR*)2-GAP + Shc*-Grb2-Sos <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos
    v162 <- kon_grb2_sos * shcp * grb2_sos - koff_grb2_sos * shcp_grb2_sos # Table S1c R162: Shc* + Grb2-Sos <-> Shc*-Grb2-Sos
    v163 <- kon_grb2_sos_gap * egf_egfrp2_gap * grb2_sos - koff_grb2_sos_gap * egf_egfrp2_gap_grb2_sos # Table S1c R163: (EGF-EGFR*)2-GAP + Grb2-Sos <-> (EGF-EGFR*)2-GAP-Grb2-Sos
    v164 <- kon_sos_grb2 * sos * grb2 - koff_sos_grb2 * grb2_sos # Table S1c R164: Sos + Grb2 <-> Grb2-Sos
    v165 <- k_shcp_shc * shcp - k_shc_shcp * shc # Table S1c R165: Shc* + 0 <-> Shc
    v166 <- kon_shcp * egf_egfrp2_gap * shcp - koff_shcp * egf_egfrp2_gap_shcp # Table S1c R166: (EGF-EGFR*)2-GAP + Shc* <-> (EGF-EGFR*)2-GAP-SHC*
    v167 <- kon_grb2 * grb2 * shcp - koff_grb2_shc * shcp_grb2 # Table S1c R167: Grb2 + Shc* <-> Shc*-Grb2
    v168 <- kon_shcp * egf_egfrp2_gap * shcp_grb2 - koff_shcp * egf_egfrp2_gap_shcp_grb2 # Table S1c R168: (EGF-EGFR*)2-GAP + Shc*-Grb2 <-> (EGF-EGFR*)2-GAP-SHC*-Grb2
    v169 <- kon_sos_shcp_grb2 * sos * shcp_grb2 - koff_sos_shcp_grb2 * shcp_grb2_sos # Table S1c R169: Sos + Shc*-Grb2 <-> Shc*-Grb2-Sos
    v170 <- kon_grb2_sos_shcp * grb2_sos * egf_egfrp2_gap_shcp - koff_grb2_sos_shcp * egf_egfrp2_gap_shcp_grb2_sos # Table S1c R170: Grb2-Sos + (EGF-EGFR*)2-GAP-SHC* <-> (EGF-EGFR*)2-GAP-SHC*-Grb2-Sos
    v171 <- kon_grb2 * egf_egfrip2_gap * grb2 - koff_grb2 * egf_egfrip2_gap_grb2 # Table S1c R171: (EGF-EGFRi*)2-GAP + Grb2 <-> (EGF-EGFRi*)2-GAP-Grb2
    v172 <- kon_sos * sos * egf_egfrip2_gap_grb2 - koff_sos * egf_egfrip2_gap_grb2_sos # Table S1c R172: Sos + (EGF-EGFRi*)2-GAP-Grb2 <-> (EGF-EGFRi*)2-GAP-Grb2-Sos
    v173 <- kon_shc * shc * egf_egfrip2_gap - koff_shc * egf_egfrip2_gap_shc # Table S1c R173: Shc + (EGF-EGFRi*)2-GAP <-> (EGF-EGFRi*)2-GAP-SHC
    v174 <- k_phosphorylation_shc * egf_egfrip2_gap_shc - k_dephosphorylation_shc * egf_egfrip2_gap_shcp # Table S1c R174: (EGF-EGFRi*)2-GAP-SHC + 0 <-> (EGF-EGFRi*)2-GAP-SHC*
    v175 <- kon_grb2 * grb2 * egf_egfrip2_gap_shcp - koff_grb2_shc * egf_egfrip2_gap_shcp_grb2 # Table S1c R175: Grb2 + (EGF-EGFRi*)2-GAP-SHC* <-> (EGF-EGFRi*)2-GAP-SHC*-Grb2
    v176 <- kon_sos_shc * sos * egf_egfrip2_gap_shcp_grb2 - koff_sos_shc * egf_egfrip2_gap_shcp_grb2_sos # Table S1c R176: Sos + (EGF-EGFRi*)2-GAP-SHC*-Grb2 <-> (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos
    v177 <- kon_shcp_grb2_sos * egf_egfrip2_gap * shcp_grb2_sos - koff_shcp_grb2_sos * egf_egfrip2_gap_shcp_grb2_sos # Table S1c R177: (EGF-EGFRi*)2-GAP + Shc*-Grb2-Sos <-> (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos
    v178 <- kon_grb2_sos_gap * egf_egfrip2_gap * grb2_sos - koff_grb2_sos_gap * egf_egfrip2_gap_grb2_sos # Table S1c R178: (EGF-EGFRi*)2-GAP + Grb2-Sos <-> (EGF-EGFRi*)2-GAP-Grb2-Sos
    v179 <- kon_shcp * egf_egfrip2_gap * shcp - koff_shcp * egf_egfrip2_gap_shcp # Table S1c R179: (EGF-EGFRi*)2-GAP + Shc* <-> (EGF-EGFRi*)2-GAP-SHC*
    v180 <- kon_shcp * egf_egfrip2_gap * shcp_grb2 - koff_shcp * egf_egfrip2_gap_shcp_grb2 # Table S1c R180: (EGF-EGFRi*)2-GAP + Shc*-Grb2 <-> (EGF-EGFRi*)2-GAP-SHC*-Grb2
    v181 <- kon_grb2_sos_shcp * grb2_sos * egf_egfrip2_gap_shcp - koff_grb2_sos_shcp * egf_egfrip2_gap_shcp_grb2_sos # Table S1c R181: Grb2-Sos + (EGF-EGFRi*)2-GAP-SHC* <-> (EGF-EGFRi*)2-GAP-SHC*-Grb2-Sos
    v182 <- kon_gap_ras_gtp * gap * ras_gtp - koff_ras_gtp * gap_ras_gtp # Table S1c R182: GAP + Ras-GTP <-> GAP-Ras-GTP
    v183 <- -koff_ras_gdp_gtp_complex * gap_ras_gtp # Table S1c R183: GAP + Ras-GDP <-> GAP-Ras-GTP
    v184 <- kon_gap_ras_gtp * gap * ras_gtpi - koff_ras_gtp * gap_ras_gtpi # Table S1c R184: GAP + Ras-GTPi <-> GAP-Ras-GTPi
    v185 <- -koff_ras_gdp_gtp_complex * gap_ras_gtpi # Table S1c R185: GAP + Ras-GDP <-> GAP-Ras-GTPi
    v186 <- kon_gap_ras_gtp * gap * ras_gtpp - koff_ras_gtp * gap_ras_gtpp # Table S1c R186: GAP + Ras-GTP* <-> GAP-Ras-GTP*
    v187 <- -koff_ras_gdp_gtp_complex * gap_ras_gtpp # Table S1c R187: GAP + Ras-GDP <-> GAP-Ras-GTP*
    v188 <- kon_gap_ras_gtp * gap * ras_gtpip - koff_ras_gtp * gap_ras_gtpip # Table S1c R188: GAP + Ras-GTPi* <-> GAP-Ras-GTPi*
    v189 <- -koff_ras_gdp_gtp_complex * gap_ras_gtpip # Table S1c R189: GAP + Ras-GDP <-> GAP-Ras-GTPi*
    v190 <- kon_gap_ras_gtp * sosi * ras_gdp # Table S1c R190: Sosi + Ras-GDP <-> Sos

    # ---- ODE system (126 molecular species; inputs clamped at d/dt = 0) ----
    d/dt(egf) <- 0
    d/dt(egfr) <- -v2 - v42 - v143 + v153
    d/dt(egf_egfr) <- v143 - 2 * v144
    d/dt(egf_egfr2) <- v144 - v145 - v149
    d/dt(egf_egfrp2) <- -v43 + v145 - v148 - v154
    d/dt(egfri) <- -v10 + v42 - v150
    d/dt(egf_egfrp2_gap_grb2_prot) <- v40 + v41
    d/dt(egf_egfrip2) <- -v12 + v43 - v134 + v152
    d/dt(proti) <- -v41 - v45 - v51 - v54 - v57 - v60 - v63 - v66 - v69
    d/dt(egf_egfri) <- v150 - 2 * v151
    d/dt(egf_egfri2) <- v151 - v152
    d/dt(prot) <- -v40 + v45 - v50 - v53 - v56 - v59 - v62 - v65 - v68
    d/dt(gap) <- -v4 - v134 - v154 - v182 - v183 - v184 - v185 - v186 - v187 - v188 - v189
    d/dt(egf_egfrp2_gap) <- -v46 + v154 - v155 - v157 - v161 - v163 - v166 - v168
    d/dt(egfi) <- -v11 - v150
    d/dt(egf_egfrip2_gap) <- -v13 + v46 + v134 - v171 - v173 - v177 - v178 - v179 - v180
    d/dt(egf_egfrip2_gap_grb2) <- -v14 - v41 + v44 + v171 - v172
    d/dt(egf_egfrip2_gap_grb2_sos) <- -v15 + v49 - v51 - v79 - v130 - v131 - v139 - v140 + v172 + v178
    d/dt(egf_egfrip2_gap_grb2_sos_ras_gdp) <- -v16 + v52 - v54 + v130 + v131
    d/dt(egf_egfrip2_gap_grb2_sos_ras_gtp) <- -v17 + v55 - v57 + v139 + v140
    d/dt(grb2) <- -v5 - v155 - v159 - v164 - v167 - v171 - v175
    d/dt(egf_egfrp2_gap_grb2) <- -v40 - v44 + v155 - v156
    d/dt(sos) <- -v6 - v82 - v83 - v156 - v160 - v164 - v169 - v172 - v176 + v190
    d/dt(egf_egfrp2_gap_grb2_sos) <- -v49 - v50 - v78 - v126 - v127 - v135 - v136 + v156 + v163
    d/dt(ras_gdp) <- -v7 - v126 - v128 - v130 - v132 - v136 - v138 - v140 - v142 - v183 - v185 - v187 - v189 - v190
    d/dt(egf_egfrp2_gap_grb2_sos_ras_gdp) <- -v52 - v53 + v126 + v127
    d/dt(ras_gtp) <- -v114 - v122 - v127 - v129 - v182
    d/dt(egf_egfrp2_gap_grb2_sos_ras_gtp) <- -v55 - v56 + v135 + v136
    d/dt(grb2_sos) <- -v9 - v162 - v163 + v164 - v170 - v178 - v181
    d/dt(shc) <- -v8 - v157 + v165 - v173
    d/dt(egf_egfrp2_gap_shc) <- -v47 + v157 - v158
    d/dt(egf_egfrp2_gap_shcp) <- -v48 + v158 - v159 + v166 - v170
    d/dt(egf_egfrp2_gap_shcp_grb2) <- -v58 - v59 + v159 - v160 + v168
    d/dt(egf_egfrp2_gap_shcp_grb2_sos) <- -v61 - v62 - v80 - v128 - v129 - v137 - v138 + v160 + v161 + v170
    d/dt(egf_egfrp2_gap_shcp_grb2_sos_ras_gdp) <- -v64 - v65 + v128 + v129
    d/dt(egf_egfrp2_gap_shcp_grb2_sos_ras_gtp) <- -v67 - v68 + v137 + v138
    d/dt(shcp_grb2_sos) <- -v161 + v162 + v169 - v177
    d/dt(shcp_grb2) <- v167 - v168 - v169 - v180
    d/dt(shcp) <- -v162 - v165 - v166 - v167 - v179
    d/dt(braf) <- -v3 - v91 - v93 - v114 - v118
    d/dt(braf_ras_gtp) <- v114 + v115 - v116 - v117 - v125
    d/dt(ras_gtpp) <- -v115 - v123 - v135 - v137 - v186
    d/dt(phosphatase1) <- -v90 - v91 - v92 - v93 - v102 - v103 - v104 - v105
    d/dt(brafp) <- -v90 - v94 - v95 - v96 - v97 - v115
    d/dt(brafp_phosphatase1) <- v90 + v91
    d/dt(mek) <- -v1 - v73 - v77 - v94 - v98 - v106 - v110
    d/dt(mek_brafp) <- v94 + v95
    d/dt(mek_p) <- -v71 - v72 - v95 - v96 - v107 - v108
    d/dt(mek_p_brafp) <- v96 + v97
    d/dt(mek_pp) <- -v32 - v33 - v34 - v35 - v70 - v97 - v109
    d/dt(mek_pp_phosphatase2) <- v70 + v71
    d/dt(phosphatase2) <- -v70 - v71 - v72 - v73 - v74 - v75 - v76 - v77
    d/dt(mek_p_phosphatase2) <- v72 + v73
    d/dt(erk) <- -v27 - v31 - v32 - v36
    d/dt(erk_mek_pp) <- v32 + v33
    d/dt(erk_p) <- -v25 - v26 - v33 - v34
    d/dt(erk_p_mek_pp) <- v34 + v35
    d/dt(erk_pp) <- -v24 - v35 - v78 - v80 - v82 - v84 - v85 - v86 - v146 - v147
    d/dt(phosphatase3) <- -v24 - v25 - v26 - v27 - v28 - v29 - v30 - v31
    d/dt(erk_pp_phosphatase3) <- v24 + v25
    d/dt(erk_p_phosphatase3) <- v26 + v27
    d/dt(egf_egfrip2_gap_shc) <- -v18 + v47 + v173 - v174
    d/dt(egf_egfrip2_gap_shcp) <- -v19 + v48 + v174 - v175 + v179 - v181
    d/dt(egf_egfrip2_gap_shcp_grb2) <- -v20 + v58 - v60 + v175 - v176 + v180
    d/dt(egf_egfrip2_gap_shcp_grb2_sos) <- -v21 + v61 - v63 - v81 - v132 - v133 - v141 - v142 + v176 + v177 + v181
    d/dt(egf_egfrip2_gap_shcp_grb2_sos_ras_gdp) <- -v22 + v64 - v66 + v132 + v133
    d/dt(egf_egfrip2_gap_shcp_grb2_sos_ras_gtp) <- -v23 + v67 - v69 + v141 + v142
    d/dt(ras_gtpi) <- -v118 - v131 - v133 - v184
    d/dt(braf_ras_gtpi) <- v118 + v119 - v120 - v121
    d/dt(ras_gtpip) <- -v119 - v139 - v141 - v188
    d/dt(brafip) <- -v92 - v98 - v99 - v100 - v101 - v119
    d/dt(brafip_phosphatase1) <- v92 + v93
    d/dt(mek_brafip) <- v98 + v99
    d/dt(meki_p) <- -v75 - v76 - v99 - v100 - v111 - v112
    d/dt(mek_p_brafip) <- v100 + v101
    d/dt(meki_pp) <- -v36 - v37 - v38 - v39 - v74 - v101 - v113
    d/dt(meki_pp_phosphatase2) <- v74 + v75
    d/dt(meki_p_phosphatase2) <- v76 + v77
    d/dt(erki_meki_pp) <- v36 + v37
    d/dt(erki_p) <- -v29 - v30 - v37 - v38
    d/dt(erki_p_meki_pp) <- v38 + v39
    d/dt(erki_pp) <- -v28 - v39 - v79 - v81 - v83 - v87 - v88 - v89
    d/dt(erki_pp_phosphatase3) <- v28 + v29
    d/dt(erki_p_phosphatase3) <- v30 + v31
    d/dt(egf_egfrp2_gap_grb2_sos_prot) <- v50 + v51
    d/dt(egf_egfrp2_gap_grb2_sos_ras_gdp_prot) <- v53 + v54
    d/dt(egf_egfrp2_gap_grb2_sos_ras_gtp_prot) <- v56 + v57
    d/dt(egf_egfrp2_gap_shcp_grb2_prot) <- v59 + v60
    d/dt(egf_egfrp2_gap_shcp_grb2_sos_prot) <- v62 + v63
    d/dt(egf_egfrp2_gap_shcp_grb2_sos_ras_gdp_prot) <- v65 + v66
    d/dt(egf_egfrp2_gap_shcp_grb2_sos_ras_gtp_prot) <- v68 + v69
    d/dt(egf_egfrp2_gap_grb2_sos_erk_pp) <- v78 + v84
    d/dt(egf_egfrip2_gap_grb2_sos_erki_pp) <- v79 + v87
    d/dt(egf_egfrp2_gap_shcp_grb2_sos_erk_pp) <- v80 + v85
    d/dt(egf_egfrip2_gap_shcp_grb2_sos_erki_pp) <- v81 + v88
    d/dt(sos_erk_pp) <- v82 + v86
    d/dt(sos_erki_pp) <- v83 + v89
    d/dt(sosi) <- -v86 - v89 - v190
    d/dt(gap_ras_gtp) <- v182 + v183
    d/dt(gap_ras_gtpi) <- v184 + v185
    d/dt(gap_ras_gtpp) <- v186 + v187
    d/dt(gap_ras_gtpip) <- v188 + v189
    d/dt(drug1) <- 0
    d/dt(drug2) <- 0
    d/dt(drug3) <- 0
    d/dt(mek_drug1) <- v1
    d/dt(egfr_drug2) <- v2
    d/dt(braf_drug3) <- v3 - v122
    d/dt(cdc25c) <- -v146
    d/dt(cdc25cp) <- -v147 - v148 - v149
    d/dt(cdc25c_erk_pp) <- v146 + v147
    d/dt(egf_egfrp2_cdc25cp) <- v148 + v149
    d/dt(craf) <- -v103 - v105 - v116 - v120 - v124
    d/dt(braf_craf_ras_gtp) <- v116 + v117
    d/dt(crafp) <- -v102 - v106 - v107 - v108 - v109 - v117 - v125
    d/dt(crafp_phosphatase1) <- v102 + v103
    d/dt(mek_crafp) <- v106 + v107
    d/dt(mek_p_crafp) <- v108 + v109
    d/dt(braf_craf_ras_gtpi) <- v120 + v121
    d/dt(crafip) <- -v104 - v110 - v111 - v112 - v113 - v121
    d/dt(crafip_phosphatase1) <- v104 + v105
    d/dt(mek_crafip) <- v110 + v111
    d/dt(mek_p_crafip) <- v112 + v113
    d/dt(braf_drug3_ras_gtp) <- v122 + v123 - v124
    d/dt(brafp_drug3) <- -v123
    d/dt(braf_drug3_craf_ras_gtp) <- v124 + v125

    # ---- Outputs and running 2-hour AUC integrals ----
    # Active doubly phosphorylated ERK (Table S1a column 'ERK-PP' = 1)
    ppERK <- erk_pp + erki_pp
    d/dt(auc_pperk) <- ppERK
    d/dt(auc_egfr) <- egfr
    d/dt(auc_braf) <- braf
    d/dt(auc_mek) <- mek
  })
}
