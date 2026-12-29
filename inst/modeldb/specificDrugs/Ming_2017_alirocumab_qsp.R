Ming_2017_alirocumab_qsp <- function() {
  description <- paste(
    "QSP. Ming 2017 whole-body cholesterol metabolism and lipid-lowering",
    "therapy quantitative systems pharmacology platform (52-ODE lipid and",
    "PK/PD module, 178 calibrated parameters) representing hepatic,",
    "peripheral, gastrointestinal and plasma lipoprotein homeostasis, LDLR",
    "trafficking, SREBP-2 transcriptional feedback, reverse cholesterol",
    "transport, and four lipid-lowering therapies: alirocumab (bivalent",
    "anti-PCSK9 mAb TMDD PK), atorvastatin (parent + active metabolite),",
    "ezetimibe (with glucuronidation and enterohepatic recycling), and",
    "fibrate. Default ini() values reproduce baseline virtual patient VP0",
    "(statin-naive non-familial hypercholesterolemia); Table 1 overrides",
    "define virtual patients VP1-VP4. Deterministic: calibrated without IIV",
    "or residual error. CETP_pl = 100 nmol is omitted from Supplementary",
    "Table 1 and back-solved to reproduce all 35 plasma lipid and PCSK9",
    "entries of Table 2 and Figures 4-5. The exploratory 22-ODE plaque",
    "dynamics module is omitted because four plaque ODEs omit their",
    "regulatory equations and the conserved endothelial cell pool is",
    "unreported; see the vignette Errata.",
    sep = " "
  )
  reference <- paste(
    "Ming JE, Abrams RE, Bartlett DW, Tao M, Nguyen T, Surks H, Kudrycki K,",
    "Kadambi A, Friedrich CM, Djebli N, Goebel B, Koszycki A, Varshnaya M,",
    "Elassal J, Banerjee P, Sasiela WJ, Reed MJ, Barrett JS, Azer K (2017).",
    "A Quantitative Systems Pharmacology Platform to Investigate the Impact of",
    "Alirocumab and Cholesterol-Lowering Therapies on Lipid Profiles and",
    "Plaque Characteristics. Gene Regulation and Systems Biology",
    "11:1177625017710941. doi:10.1177/1177625017710941. PMID: 28804243.",
    "PMCID: PMC5484552. Model equations from Supplementary Material 1",
    "(Equations_v2.pdf); parameter values from Table 1 and Supplementary",
    "Material 2 (SuppTable_Params.pdf, Supplementary Table 1).",
    sep = " "
  )
  vignette <- "Ming_2017_alirocumab_qsp"

  # Every ODE state is a paper-mechanistic lipid metabolism, LDLR/PCSK9/SREBP-2
  # trafficking, or multi-drug PK species using the source's Equations_v2.pdf
  # state identifiers verbatim so Table 1 and Supplementary Table 1 map 1:1.
  paper_specific_compartments <- c(
    "LDLR_ic_H",
    "LDLR_cs_H",
    "LDL_LDLR_cs_H",
    "LDL_LDLR_en_H",
    "LDLR_en_H",
    "PC9_LDLR_cs_H",
    "PC9_LDLR_en_H",
    "LDL_en_H",
    "PCSK9_en_H",
    "PCSK9_ic_H",
    "LDLR_ic_P",
    "LDLR_cs_P",
    "LDL_LDLR_cs_P",
    "LDL_LDLR_en_P",
    "LDLR_en_P",
    "PC9_LDLR_cs_P",
    "PC9_LDLR_en_P",
    "LDL_en_P",
    "PCSK9_en_P",
    "SREBP_ic_H",
    "SREBP_nu_H",
    "SREBP_ic_P",
    "SREBP_nu_P",
    "Chol_ic_H",
    "Chol_ic_P",
    "Food_gi",
    "Chol_gi",
    "Chyl_gi",
    "Chyl_ly",
    "VLDL_pl",
    "LDL_pl",
    "HDL_pl",
    "ApoA1_ic_H",
    "ApoA1_pl",
    "ApoB_ic_H",
    "ApoB_pl",
    "PCSK9_pl",
    "MAb_sc",
    "MAb_pl",
    "MAb_PCSK9_pl",
    "MAb_PC9_2_pl",
    "Statin_gi",
    "Statin_pl",
    "StatinM_pl",
    "Statin_pc",
    "Ezet_gi",
    "Ezet_pl",
    "Ezet_gluc_pl",
    "Ezet_ehc",
    "Fibrate_gi",
    "Fibrate_pl",
    "Fibrate_pc"
  )

  paper_specific_parameters <- c(
    "volume_pl",
    "volume_en_H",
    "volume_en_P",
    "Chol_MW",
    "ApoB_MW",
    "ApoA1_MW",
    "chol_per_LDL_particle",
    "chol_per_VLDL_particle",
    "chol_per_HDL_particle",
    "mealdaily_chol_amount",
    "mealdaily_duration",
    "Food_to_Chyl_gi_absorption_rate_k",
    "Food_gi_excretion_rate_k",
    "biliary_chol_secretion_rate_k",
    "bileacid_chol_secretion_rate_k",
    "bileacid_chol_absorption_rate_k",
    "Chol_gi_excretion_rate_k",
    "Chol_to_Chyl_gi_absorption_rate_k",
    "Chyl_ly_release_rate_k",
    "Chyl_ly_uptake_rate_k",
    "Chol_ic_H_base",
    "Chol_er_H_base",
    "Chol_ic_P_base",
    "Chol_er_P_base",
    "Chol_er_exp",
    "Chol_SREBP_Imax",
    "Chol_SREBP_nh",
    "Chol_ic_H_production_rate_k",
    "Chol_ic_P_production_rate_k",
    "Chol_ic_P_elimination_rate_k",
    "Chol_ic_P_to_HDL_pl_rate_k",
    "SREBP_ic_H_production_rate_k",
    "SREBP_ic_H_degradation_rate_k",
    "SREBP_ic_to_nu_H_activation_rate_k",
    "SREBP_nu_H_degradation_rate_k",
    "SREBP_ic_P_production_rate_k",
    "SREBP_ic_P_degradation_rate_k",
    "SREBP_ic_to_nu_P_activation_rate_k",
    "SREBP_nu_P_degradation_rate_k",
    "SREBP_Chol_EC50",
    "SREBP_Chol_nh",
    "SREBP_LDLR_EC50",
    "SREBP_LDLR_nh",
    "SREBP_PCSK9_EC50",
    "SREBP_PCSK9_nh",
    "LDLR_ic_H_production_rate_k",
    "LDLR_ic_to_cs_H_trafficking_rate_k",
    "LDLR_H_internalization_rate_k",
    "LDLR_H_recycling_rate_k",
    "LDLR_internalization_fraction_H",
    "LDLR_en_H_degradation_rate_k",
    "LDL_LDLR_H_internalization_rate_k",
    "LDL_en_to_Chol_ic_H_rate_k",
    "PCSK9_LDLR_H_internalization_rate_k",
    "PC9_LDLR_en_H_degradation_rate_k",
    "PCSK9_en_H_degradation_rate_k",
    "PCSK9_pl_H_uptake_rate_k",
    "LDLR_ic_P_production_rate_k",
    "LDLR_ic_to_cs_P_trafficking_rate_k",
    "LDLR_P_internalization_rate_k",
    "LDLR_P_recycling_rate_k",
    "LDLR_internalization_fraction_P",
    "LDLR_en_P_degradation_rate_k",
    "LDL_LDLR_P_internalization_rate_k",
    "LDL_en_to_Chol_ic_P_rate_k",
    "PC9_LDLR_P_internalization_rate_k",
    "PC9_LDLR_en_P_degradation_rate_k",
    "PCSK9_en_P_degradation_rate_k",
    "PCSK9_pl_P_uptake_rate_k",
    "LDL_LDLR_pl_association_rate_k",
    "LDL_LDLR_pl_Kd",
    "LDL_LDLR_en_association_rate_k",
    "LDL_LDLR_en_Kd",
    "PCSK9_LDLR_pl_association_rate_k",
    "PCSK9_LDLR_pl_Kd",
    "PCSK9_LDLR_en_association_rate_k",
    "PCSK9_LDLR_en_Kd",
    "PCSK9_ic_H_production_rate_k",
    "PCSK9_ic_H_to_pl_release_rate_k",
    "PCSK9_pl_clearance_rate_k",
    "VLDL_pl_production_rate_k",
    "VLDL_to_LDL_conversion_rate_k",
    "VLDL_pl_H_uptake_rate_k",
    "VLDL_pl_H_LDLRuptake_rate_k",
    "VLDL_pl_P_uptake_rate_k",
    "VLDL_pl_P_LDLRuptake_rate_k",
    "LDL_pl_LDLRind_H_uptake_rate_k",
    "LDL_pl_LDLRind_P_uptake_rate_k",
    "HDL_pl_uptake_rate_k",
    "HDL_to_LDL_exchange_rate_k",
    "HDL_to_VLDL_exchange_rate_k",
    "ApoA1_ic_H_production_rate_k",
    "ApoA1_ic_H_to_pl_release_rate_k",
    "ApoA1_pl_clearance_rate_k",
    "ApoA1_RCT_EC50",
    "ApoA1_RCT_nh",
    "ApoB_ic_H_production_rate_k",
    "ApoB_ic_H_to_pl_release_rate_k",
    "ApoB_pl_clearance_rate_k",
    "ApoB_VLDL_EC50",
    "ApoB_VLDL_nh",
    "ApoB_HDL_LDL_EC50",
    "ApoB_HDL_LDL_nh",
    "ApoB_HDL_VLDL_EC50",
    "ApoB_HDL_VLDL_nh",
    "weight_ApoB_HDL_LDL",
    "weight_ApoB_HDL_VLDL",
    "weight_CETP_HDL_LDL",
    "weight_CETP_HDL_VLDL",
    "CETP_pl",
    "CETP_HDL_LDL_EC50",
    "CETP_HDL_LDL_nh",
    "CETP_HDL_VLDL_EC50",
    "CETP_HDL_VLDL_nh",
    "MAb_MW",
    "MAb_F",
    "MAb_Ka",
    "MAb_kel",
    "MAb_Vd",
    "MAb_PCSK9_association_rate_k",
    "MAb_PCSK9_Kd",
    "MAb_PCSK9_kel",
    "MAb_PC9_2_association_rate_k",
    "MAb_PC9_2_Kd",
    "MAb_PC9_2_kel",
    "Statin_MW",
    "Statin_F",
    "Statin_Ka",
    "Statin_kel",
    "Statin_kmet",
    "Statin_Vd",
    "Statin_pl_to_pc_rate_k",
    "Statin_pc_to_pl_rate_k",
    "StatinM_kel",
    "StatinM_Vd",
    "Statin_Chol_Imax",
    "Statin_Chol_H_IC50",
    "Statin_Chol_P_IC50",
    "Statin_Chol_nh",
    "Statin_ApoA1_Emax",
    "Statin_ApoA1_EC50",
    "Statin_ApoA1_nh",
    "Ezet_MW",
    "Ezet_F",
    "Ezet_Ka",
    "Ezet_kel",
    "Ezet_Vd",
    "ezet_frac_gluc",
    "ezet_frac_ehc",
    "Ezet_ehc_to_gi_rate_k",
    "Ezet_gluc_kel",
    "Ezet_gluc_Vd",
    "ezet_gluc_frac_ehc",
    "Ezet_Chyl_Imax",
    "Ezet_Chyl_IC50",
    "Ezet_Chyl_nh",
    "Fibrate_MW",
    "Fibrate_F",
    "Fibrate_Ka",
    "Fibrate_kel",
    "Fibrate_Vd",
    "Fibrate_pl_to_pc_rate_k",
    "Fibrate_pc_to_pl_rate_k",
    "Fibrate_ApoA1_Emax",
    "Fibrate_ApoA1_EC50",
    "Fibrate_ApoA1_nh",
    "Fibrate_bile_Emax",
    "Fibrate_bile_EC50",
    "Fibrate_bile_nh",
    "Fibrate_CETP_Imax",
    "Fibrate_CETP_IC50",
    "Fibrate_CETP_nh",
    "Fibrate_LDL_Imax",
    "Fibrate_LDL_IC50",
    "Fibrate_LDL_nh",
    "Fibrate_LPL_Emax",
    "Fibrate_LPL_EC50",
    "Fibrate_LPL_nh"
  )

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = paste(
      "mg/dL for LDL-C, HDL-C, VLDL-C, total cholesterol and non-HDL-C;",
      "g/L for apoB and apoA1; nmol/L for free and total PCSK9;",
      "mg/L (ug/mL) for free and total alirocumab;",
      "umol/L for statin, ezetimibe and fibrate",
      sep = " "
    )
  )
  dosing <- c("MAb_sc", "Statin_gi", "Ezet_gi", "Fibrate_gi")

  compartmentData <- list(
    LDLR_ic_H = list(
      analyte = "hepatic intracellular LDL receptor",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    LDLR_cs_H = list(
      analyte = "hepatic cell-surface free LDL receptor",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    LDL_LDLR_cs_H = list(
      analyte = "hepatic cell-surface LDL-LDLR complex",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    LDL_LDLR_en_H = list(
      analyte = "hepatic endosomal LDL-LDLR complex",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    LDLR_en_H = list(
      analyte = "hepatic endosomal free LDL receptor",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    PC9_LDLR_cs_H = list(
      analyte = "hepatic cell-surface PCSK9-LDLR complex",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    PC9_LDLR_en_H = list(
      analyte = "hepatic endosomal PCSK9-LDLR complex",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    LDL_en_H = list(
      analyte = "hepatic endosomal free LDL particles",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    PCSK9_en_H = list(analyte = "hepatic endosomal free PCSK9", units = "nmol", specimen = "endosome", verified = TRUE),
    PCSK9_ic_H = list(analyte = "hepatic intracellular PCSK9", units = "nmol", specimen = "tissue", verified = TRUE),
    LDLR_ic_P = list(
      analyte = "peripheral intracellular LDL receptor",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    LDLR_cs_P = list(
      analyte = "peripheral cell-surface free LDL receptor",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    LDL_LDLR_cs_P = list(
      analyte = "peripheral cell-surface LDL-LDLR complex",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    LDL_LDLR_en_P = list(
      analyte = "peripheral endosomal LDL-LDLR complex",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    LDLR_en_P = list(
      analyte = "peripheral endosomal free LDL receptor",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    PC9_LDLR_cs_P = list(
      analyte = "peripheral cell-surface PCSK9-LDLR complex",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    PC9_LDLR_en_P = list(
      analyte = "peripheral endosomal PCSK9-LDLR complex",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    LDL_en_P = list(
      analyte = "peripheral endosomal free LDL particles",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    PCSK9_en_P = list(
      analyte = "peripheral endosomal free PCSK9",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    SREBP_ic_H = list(
      analyte = "hepatic intracellular inactive SREBP-2",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    SREBP_nu_H = list(analyte = "hepatic nuclear active SREBP-2", units = "nmol", specimen = "tissue", verified = TRUE),
    SREBP_ic_P = list(
      analyte = "peripheral intracellular inactive SREBP-2",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    SREBP_nu_P = list(
      analyte = "peripheral nuclear active SREBP-2",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Chol_ic_H = list(
      analyte = "hepatic intracellular cholesterol",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Chol_ic_P = list(
      analyte = "peripheral intracellular cholesterol",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Food_gi = list(
      analyte = "dietary cholesterol in GI tract",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    Chol_gi = list(
      analyte = "biliary and enterohepatic cholesterol in GI tract",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    Chyl_gi = list(
      analyte = "chylomicron cholesterol in GI enterocytes",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Chyl_ly = list(analyte = "chylomicron cholesterol in lymph", units = "nmol", specimen = "lymph", verified = TRUE),
    VLDL_pl = list(analyte = "plasma VLDL particles", units = "nmol", specimen = "plasma", verified = TRUE),
    LDL_pl = list(analyte = "plasma LDL particles", units = "nmol", specimen = "plasma", verified = TRUE),
    HDL_pl = list(analyte = "plasma HDL particles", units = "nmol", specimen = "plasma", verified = TRUE),
    ApoA1_ic_H = list(
      analyte = "hepatic intracellular apolipoprotein A1",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ApoA1_pl = list(analyte = "plasma apolipoprotein A1", units = "nmol", specimen = "plasma", verified = TRUE),
    ApoB_ic_H = list(
      analyte = "hepatic intracellular apolipoprotein B-100",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ApoB_pl = list(analyte = "plasma apolipoprotein B-100", units = "nmol", specimen = "plasma", verified = TRUE),
    PCSK9_pl = list(analyte = "plasma free PCSK9", units = "nmol", specimen = "plasma", verified = TRUE),
    MAb_sc = list(
      analyte = "alirocumab in subcutaneous depot",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    MAb_pl = list(analyte = "free alirocumab in plasma", units = "nmol", specimen = "plasma", verified = TRUE),
    MAb_PCSK9_pl = list(
      analyte = "alirocumab-PCSK9 1:1 complex in plasma",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    MAb_PC9_2_pl = list(
      analyte = "alirocumab-PCSK9 1:2 complex in plasma",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    Statin_gi = list(
      analyte = "atorvastatin in GI depot",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    Statin_pl = list(analyte = "atorvastatin parent in plasma", units = "nmol", specimen = "plasma", verified = TRUE),
    StatinM_pl = list(
      analyte = "atorvastatin active metabolite in plasma",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    Statin_pc = list(
      analyte = "atorvastatin in peripheral compartment",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Ezet_gi = list(
      analyte = "ezetimibe in GI depot",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    Ezet_pl = list(analyte = "ezetimibe parent in plasma", units = "nmol", specimen = "plasma", verified = TRUE),
    Ezet_gluc_pl = list(
      analyte = "ezetimibe-glucuronide in plasma",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    Ezet_ehc = list(
      analyte = "ezetimibe in enterohepatic circulation",
      units = "nmol",
      specimen = "bile",
      verified = TRUE
    ),
    Fibrate_gi = list(
      analyte = "fibrate in GI depot",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    Fibrate_pl = list(analyte = "fibrate in plasma", units = "nmol", specimen = "plasma", verified = TRUE),
    Fibrate_pc = list(
      analyte = "fibrate in peripheral compartment",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = paste(
      "Non-familial hypercholesterolemia (statin-naive baseline VP0",
      "calibrated to Roth et al. 2012 phase 3 trial; representative statin",
      "responder/nonresponder VP1/VP2 and alirocumab responder/nonresponder",
      "VP3/VP4 virtual patients calibrated to Stein et al. 2012 phase 1 trial",
      "and published statin, ezetimibe and fibrate clinical studies)",
      sep = " "
    ),
    dose_range = paste(
      "Alirocumab 50-150 mg SC (days 1, 29 and 43, or Q2W);",
      "atorvastatin 10-80 mg PO QD; ezetimibe PO QD; fibrate PO QD",
      sep = " "
    ),
    notes = paste(
      "Virtual patient QSP platform (VP0 baseline plus VP1-VP4 phenotype",
      "parameterizations in Table 1; baseline characteristics in Table 2).",
      "Calibrated to published clinical trial mean profiles in JDesigner and",
      "simulated in MATLAB SimBiology R2016a; no between-subject variability",
      "or residual error is reported.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # All 178 parameters for the 52-ODE lipid metabolism and
    # drug PK/PD module (VP0 baseline parameterization). Time is in HOURS.
    #
    # All parameters are calibrated (deterministic QSP platform, no SE/RSE,
    # no IIV, no residual error) and therefore wrapped in fixed().
    # Parameters are kept on their natural published scale so Table 1 VP1-VP4
    # overrides can be supplied directly by their published names, and because
    # six rate constants are published as exactly 0.
    #
    # Source: Supplementary Table 1 (SuppTable_Params.pdf) and main-text
    # Table 1 (VP0 column). CETP_pl = 100 nmol is omitted from Supplementary
    # Table 1 and back-solved from CETP_HDL_*_EC50 = 100 nmol and Table 2.
    # =====================================================================

    # --- Volumes, molecular weights, particle stoichiometries and diet ---
    volume_pl <- fixed(2.75); label("Volume of plasma (L)") # Supp Table 1; ref Wikipedia
    volume_en_H <- fixed(0.03); label("Total endosomal volume of hepatocytes (L)") # Supp Table 1; ref (Imamura et al. 1991, Marbet et al. 2006)
    volume_en_P <- fixed(0.02); label("Total endosomal volume of peripheral cells (L)") # Supp Table 1; ref (Aird 2005, Levine and Chain 1992)
    Chol_MW <- fixed(386.65); label("Molecular weight of cholesterol (g/mol)") # Supp Table 1; ref Wikipedia
    ApoB_MW <- fixed(515000); label("Molecular weight of ApoB (g/mol)") # Supp Table 1; ref (Kovar and Havel 2002)
    ApoA1_MW <- fixed(28000); label("Molecular weight of ApoA1 (g/mol)") # Supp Table 1; ref Wikipedia
    chol_per_LDL_particle <- fixed(1750); label("Average number of cholesterol molecules per LDL particle (unitless)") # Supp Table 1
    chol_per_VLDL_particle <- fixed(1750); label("Average number of cholesterol molecules per VLDL particle (unitless)") # Supp Table 1
    chol_per_HDL_particle <- fixed(75); label("Average number of cholesterol molecules per HDL particle (unitless)") # Supp Table 1
    mealdaily_chol_amount <- fixed(300); label("Average total daily cholesterol intake (mg)") # Supp Table 1; ref Approximate range of 300-600 mg/day on Western diet
    mealdaily_duration <- fixed(24); label("Duration for the averaged meal over the course of a day, set equal to 24 hours (h)") # Supp Table 1

    # --- GI cholesterol, chylomicron and enterohepatic circulation ---
    Food_to_Chyl_gi_absorption_rate_k <- fixed(0.693); label("Rate constant for dietary cholesterol absorption and chylomicron formation (1/h)") # Supp Table 1
    Food_gi_excretion_rate_k <- fixed(0.693); label("Rate constant for excretion of dietary cholesterol from the body (1/h)") # Supp Table 1; ref (McAuley et al. 2012)
    biliary_chol_secretion_rate_k <- fixed(0.000718); label("Rate constant for secretion of biliary cholesterol into the GI tract (1/h)") # Supp Table 1; ref (McAuley et al. 2012)
    bileacid_chol_secretion_rate_k <- fixed(0.0143); label("Rate constant for bile acid secretion into the GI tract (1/h)") # Table 1 [VP0] & Supp Table 1; ref (McAuley et al. 2012)
    bileacid_chol_absorption_rate_k <- fixed(0.272); label("Rate constant for reabsorption of bile acids from the GI tract through EHC (1/h)") # Supp Table 1; ref (McAuley et al. 2012)
    Chol_gi_excretion_rate_k <- fixed(0.01035); label("Rate constant for non-dietary cholesterol excretion from the body (1/h)") # Supp Table 1; ref (McAuley et al. 2012)
    Chol_to_Chyl_gi_absorption_rate_k <- fixed(0.00695); label("Rate constant for non-dietary cholesterol absorption and chylomicron formation (1/h)") # Supp Table 1; ref (McAuley et al. 2012)
    Chyl_ly_release_rate_k <- fixed(0.347); label("Rate constant for chylomicron release into the lymph (1/h)") # Supp Table 1
    Chyl_ly_uptake_rate_k <- fixed(0.347); label("Rate constant for uptake of chylomicron remnants by hepatocytes (1/h)") # Supp Table 1

    # --- Intracellular cholesterol and SREBP-2 regulation ---
    Chol_ic_H_base <- fixed(180000000); label("Baseline intracellular cholesterol level in hepatocytes (nmol)") # Supp Table 1
    Chol_er_H_base <- fixed(1800000); label("Baseline intracellular ER cholesterol level in the hepatocytes (nmol)") # Supp Table 1; ref (McAuley et al. 2012)
    Chol_ic_P_base <- fixed(170000000); label("Baseline intracellular cholesterol level in peripheral cells (nmol)") # Supp Table 1; ref (McAuley et al. 2012)
    Chol_er_P_base <- fixed(1700000); label("Baseline intracellular ER cholesterol level in peripheral cells (nmol)") # Supp Table 1; ref (McAuley et al. 2012)
    Chol_er_exp <- fixed(10); label("Exponential power for the amplification of ER cholesterol changes relative to total cellular cholesterol changes (unitless)") # Supp Table 1; ref (Lange et al. 1999)
    Chol_SREBP_Imax <- fixed(1); label("Maximum relative inhibition of SREBP activation by intracellular ER cholesterol levels (unitless)") # Supp Table 1
    Chol_SREBP_nh <- fixed(5); label("Hill coefficient for the impact of intracellular ER cholesterol levels on SREBP activation (unitless)") # Supp Table 1; ref (Radhakrishnan et al. 2008)
    Chol_ic_H_production_rate_k <- fixed(70000); label("Rate of cholesterol production by hepatocytes (nmol/h)") # Table 1 [VP0] & Supp Table 1; ref (McAuley et al. 2012)
    Chol_ic_P_production_rate_k <- fixed(150000); label("Rate of cholesterol production by peripheral cells (nmol/h)") # Supp Table 1; ref (McAuley et al. 2012)
    Chol_ic_P_elimination_rate_k <- fixed(0); label("Rate constant for elimination of cholesterol in the peripheral cells (1/h)") # Supp Table 1; ref (McAuley et al. 2012)
    Chol_ic_P_to_HDL_pl_rate_k <- fixed(0.00093); label("Rate constant for the transfer of cholesterol from peripheral cells to HDL through RCT (1/h)") # Supp Table 1; ref (McAuley et al. 2012)
    SREBP_ic_H_production_rate_k <- fixed(7.62); label("SREBP production rate in the ER of hepatocytes (nmol/h)") # Supp Table 1
    SREBP_ic_H_degradation_rate_k <- fixed(0.693); label("Rate constant for the intracellular degradation of (1/h)") # Supp Table 1; ref Assume 1-hour half- life
    SREBP_ic_to_nu_H_activation_rate_k <- fixed(0.0693); label("Rate constant for the maximum activation and nuclear translocation of SREBP in hepatocytes (1/h)") # Supp Table 1; ref Assume slower rate for translocation of the active form to the nucleus
    SREBP_nu_H_degradation_rate_k <- fixed(0.693); label("Rate constant for the degradation of nuclear SREBP in hepatocytes (1/h)") # Supp Table 1; ref Assume 1-hour half- life
    SREBP_ic_P_production_rate_k <- fixed(7.62); label("SREBP production rate in the ER of peripheral cells (nmol/h)") # Supp Table 1; ref Calculated from mass balance
    SREBP_ic_P_degradation_rate_k <- fixed(0.693); label("Rate constant for the intracellular degradation of SREBP in peripheral cells (1/h)") # Supp Table 1; ref Assume 1-hour half- life
    SREBP_ic_to_nu_P_activation_rate_k <- fixed(0.0693); label("Rate constant for the maximum activation and nuclear translocation of SREBP in peripheral cells (1/h)") # Supp Table 1; ref Assume slower rate for translocation of the active form to the nucleus
    SREBP_nu_P_degradation_rate_k <- fixed(0.693); label("Rate constant for the degradation of nuclear SREBP in peripheral cells (1/h)") # Supp Table 1; ref Assume 1-hour half- life
    SREBP_Chol_EC50 <- fixed(0.55); label("Nuclear SREBP level that leads to half-maximal activation of cholesterol synthesis (nmol)") # Supp Table 1; ref Fit to provide appropriate relative increase in SREBP activation following intracellular (ER) cholesterol level changes
    SREBP_Chol_nh <- fixed(4); label("Hill coefficient for the effect of SREBP on cholesterol synthesis (unitless)") # Supp Table 1; ref Switch-like regulation
    SREBP_LDLR_EC50 <- fixed(0.55); label("Level of activated SREBP resulting in half-maximal activation of LDLR production (nmol)") # Supp Table 1; ref Fit to provide appropriate relative increase in SREBP activation following intracellular (ER) cholesterol level changes
    SREBP_LDLR_nh <- fixed(4); label("Hill coefficient for the impact of activated SREBP on LDLR production (unitless)") # Table 1 [VP0] & Supp Table 1; ref Switch-like regulation
    SREBP_PCSK9_EC50 <- fixed(0.55); label("Level of activated SREBP resulting in half-maximal activation of PCSK9 production by hepatocytes (nmol)") # Supp Table 1; ref Fit to provide appropriate relative increase in SREBP activation following intracellular (ER) cholesterol level changes
    SREBP_PCSK9_nh <- fixed(4); label("Hill coefficient for the impact of activated SREBP on PCSK9 production by hepatocytes (unitless)") # Table 1 [VP0] & Supp Table 1

    # --- Hepatocyte and peripheral LDLR / LDL / PCSK9 trafficking ---
    LDLR_ic_H_production_rate_k <- fixed(2); label("Maximum LDLR production rate by hepatocytes (nmol/h)") # Table 1 [VP0] & Supp Table 1; ref (Brown and Goldstein 1986)
    LDLR_ic_to_cs_H_trafficking_rate_k <- fixed(0.2); label("Rate constant for the trafficking of newly synthesized LDLR to the surface of hepatocytes (1/h)") # Supp Table 1
    LDLR_H_internalization_rate_k <- fixed(8.3); label("Rate constant for constitutive internalization of LDLR by hepatocytes (1/h)") # Supp Table 1; ref (Brown and Goldstein 1986)
    LDLR_H_recycling_rate_k <- fixed(8.3); label("Rate constant for constitutive endosomal recycling of LDLR back to the hepatocyte cell surface (1/h)") # Supp Table 1; ref (Brown and Goldstein 1986)
    LDLR_internalization_fraction_H <- fixed(1); label("Fraction of hepatocyte surface LDLR receptors available for internalization (fraction)") # Supp Table 1
    LDLR_en_H_degradation_rate_k <- fixed(0.035); label("Rate constant for the degradation of internalized LDLR in hepatocytes (1/h)") # Table 1 [VP0] & Supp Table 1; ref (Brown and Goldstein 1986)
    LDL_LDLR_H_internalization_rate_k <- fixed(8.3); label("Rate constant for LDL-LDLR complex internalization by hepatocytes (1/h)") # Supp Table 1; ref (Brown and Goldstein 1986)
    LDL_en_to_Chol_ic_H_rate_k <- fixed(8.3); label("Rate constant for release of LDLR-internalized cholesterol from the endosomal pathway in hepatocytes (1/h)") # Supp Table 1; ref (Brown and Goldstein 1986)
    PCSK9_LDLR_H_internalization_rate_k <- fixed(8.3); label("Rate constant for internalization of the PCSK9-LDLR complex by hepatocytes (1/h)") # Supp Table 1; ref (Brown and Goldstein 1986)
    PC9_LDLR_en_H_degradation_rate_k <- fixed(0.2); label("Rate constant for the lysosomal degradation of the PCSK9-LDLR complex in hepatocytes (1/h)") # Supp Table 1
    PCSK9_en_H_degradation_rate_k <- fixed(0.2); label("Rate constant for the lysosomal degradation of PCSK9 in hepatocytes (1/h)") # Supp Table 1
    PCSK9_pl_H_uptake_rate_k <- fixed(0); label("Rate constant for PCSK9 uptake by hepatocytes (1/h)") # Supp Table 1
    LDLR_ic_P_production_rate_k <- fixed(0.7); label("Maximum LDLR production rate by peripheral cells (nmol/h)") # Table 1 [VP0] & Supp Table 1; ref (Brown and Goldstein 1986)
    LDLR_ic_to_cs_P_trafficking_rate_k <- fixed(0.2); label("Rate constant for the trafficking of newly synthesized LDLR to the surface of peripheral cells (1/h)") # Supp Table 1
    LDLR_P_internalization_rate_k <- fixed(8.3); label("Rate constant for constitutive internalization of LDLR by peripheral cells (1/h)") # Supp Table 1; ref (Brown and Goldstein 1986)
    LDLR_P_recycling_rate_k <- fixed(8.3); label("Rate constant for constitutive endosomal recycling of LDLR back to the peripheral cell surface (1/h)") # Supp Table 1; ref (Brown and Goldstein 1986)
    LDLR_internalization_fraction_P <- fixed(1); label("Fraction of peripheral surface LDLR receptors available for internalization (fraction)") # Supp Table 1
    LDLR_en_P_degradation_rate_k <- fixed(0.035); label("Rate constant for the degradation of internalized LDLR in peripheral cells (1/h)") # Table 1 [VP0] & Supp Table 1; ref (Brown and Goldstein 1986)
    LDL_LDLR_P_internalization_rate_k <- fixed(8.3); label("Rate constant for LDL-LDLR complex internalization by peripheral cells (1/h)") # Supp Table 1; ref (Brown and Goldstein 1986)
    LDL_en_to_Chol_ic_P_rate_k <- fixed(8.3); label("Rate constant for release of LDLR-internalized cholesterol from the endosomal pathway in peripheral cells (1/h)") # Supp Table 1; ref (Brown and Goldstein 1986)
    PC9_LDLR_P_internalization_rate_k <- fixed(8.3); label("Rate constant for internalization of the PCSK9-LDLR complex by peripheral cells (1/h)") # Supp Table 1; ref (Brown and Goldstein 1986)
    PC9_LDLR_en_P_degradation_rate_k <- fixed(0.2); label("Rate constant for the lysosomal degradation of the PCSK9-LDLR complex in peripheral cells (1/h)") # Supp Table 1
    PCSK9_en_P_degradation_rate_k <- fixed(0.2); label("Rate constant for the lysosomal degradation of PCSK9 in peripheral cells (1/h)") # Supp Table 1
    PCSK9_pl_P_uptake_rate_k <- fixed(0); label("Rate constant for PCSK9 uptake by peripheral cells (1/h)") # Supp Table 1
    LDL_LDLR_pl_association_rate_k <- fixed(0.36); label("Association rate constant for the LDL and LDLR binding interaction in the plasma environment (L/(nmol*h))") # Supp Table 1
    LDL_LDLR_pl_Kd <- fixed(2000); label("Equilibrium dissociation rate constant for the LDL and LDLR binding interaction in the plasma environment (nmol/L)") # Supp Table 1
    LDL_LDLR_en_association_rate_k <- fixed(0.36); label("Association rate constant for the LDL and LDLR binding (L/(nmol*h))") # Supp Table 1
    LDL_LDLR_en_Kd <- fixed(4000); label("Equilibrium dissociation rate constant for the LDL and LDLR binding interaction in the endosome (nmol/L)") # Supp Table 1
    PCSK9_LDLR_pl_association_rate_k <- fixed(0.36); label("Association rate constant for the interaction between PCSK9 and LDLR in the plasma environment (L/(nmol*h))") # Supp Table 1
    PCSK9_LDLR_pl_Kd <- fixed(350); label("Equilibrium dissociation rate constant for the interaction between PCSK9 and LDLR in the plasma environment (nmol/L)") # Table 1 [VP0] & Supp Table 1; ref (Cunningha m et al. 2007, Piper et al. 2007)
    PCSK9_LDLR_en_association_rate_k <- fixed(0.36); label("Association rate constant for the interaction between PCSK9 and LDLR in the endosome (L/(nmol*h))") # Supp Table 1
    PCSK9_LDLR_en_Kd <- fixed(10); label("Equilibrium dissociation rate constant for the interaction between PCSK9 and LDLR (nmol/L)") # Table 1 [VP0] & Supp Table 1; ref (Cunningha m et al. 2007, Piper
    PCSK9_ic_H_production_rate_k <- fixed(3.5); label("Maximum PCSK9 production rate by hepatocytes (nmol/h)") # Table 1 [VP0] & Supp Table 1; ref (Konrad, Troutt, and Cao 2011)
    PCSK9_ic_H_to_pl_release_rate_k <- fixed(0.2); label("Rate constant for the release of PCSK9 from hepatocytes (1/h)") # Supp Table 1
    PCSK9_pl_clearance_rate_k <- fixed(0.1); label("Rate constant for the clearance of PCSK9 from the plasma (1/h)") # Table 1 [VP0] & Supp Table 1; ref (Grefhorst et al. 2008, Konrad, Troutt, and Cao 2011, Tavori et al. 2013)

    # --- Plasma lipoproteins, ApoA1, ApoB and CETP exchange ---
    VLDL_pl_production_rate_k <- fixed(0.0006); label("Rate constant for the production and secretion of ApoB-containing VLDL particles from hepatocytes (1/h)") # Supp Table 1; ref (McAuley et al. 2012)
    VLDL_to_LDL_conversion_rate_k <- fixed(0.0711); label("Rate constant for the conversion of VLDL to LDL by lipases (1/h)") # Supp Table 1; ref (McAuley et al. 2012)
    VLDL_pl_H_uptake_rate_k <- fixed(0.00196); label("Rate constant for LDLR-independent VLDL uptake by hepatocytes (1/h)") # Supp Table 1; ref (McAuley et al. 2012)
    VLDL_pl_H_LDLRuptake_rate_k <- fixed(0.000899); label("Rate constant for LDLR-dependent VLDL uptake by hepatocytes (1/(nmol*h))") # Supp Table 1; ref (McAuley et al. 2012)
    VLDL_pl_P_uptake_rate_k <- fixed(0); label("Rate constant for LDLR-independent VLDL uptake by peripheral cells (1/h)") # Supp Table 1; ref (McAuley et al. 2012)
    VLDL_pl_P_LDLRuptake_rate_k <- fixed(0); label("Rate constant for LDLR-dependent VLDL uptake by peripheral cells (1/(nmol*h))") # Supp Table 1; ref (McAuley et al. 2012)
    LDL_pl_LDLRind_H_uptake_rate_k <- fixed(0.00034); label("Rate constant for the LDLR-independent uptake of LDL by hepatocytes (1/h)") # Supp Table 1; ref (McAuley et al. 2012)
    LDL_pl_LDLRind_P_uptake_rate_k <- fixed(0.00034); label("Rate constant for the LDLR-independent uptake of LDL by peripheral cells (1/h)") # Supp Table 1; ref (McAuley et al. 2012)
    HDL_pl_uptake_rate_k <- fixed(0.0132); label("Rate constant for HDL uptake (1/h)") # Supp Table 1; ref (McAuley et al. 2012)
    HDL_to_LDL_exchange_rate_k <- fixed(0.0017); label("Rate constant for the exchange of cholesterol from HDL to LDL (1/h)") # Table 1 [VP0] & Supp Table 1; ref (McAuley et al. 2012)
    HDL_to_VLDL_exchange_rate_k <- fixed(0.0158); label("Rate constant for the exchange of cholesterol from HDL to VLDL (1/h)") # Table 1 [VP0] & Supp Table 1; ref (McAuley et al. 2012)
    ApoA1_ic_H_production_rate_k <- fixed(372); label("Rate constant for ApoA1 production by hepatocytes (nmol/h)") # Supp Table 1 [printed unit '1/hour' is dimensionally nmol/h]
    ApoA1_ic_H_to_pl_release_rate_k <- fixed(0.000594); label("Rate constant for the release of ApoA1 from hepatocytes into the plasma (1/h)") # Supp Table 1
    ApoA1_pl_clearance_rate_k <- fixed(0.00238); label("Rate constant for the clearance of ApoA1 from the plasma (1/h)") # Supp Table 1; ref (Blum 1982, Fidge et al. 1980)
    ApoA1_RCT_EC50 <- fixed(150000); label("ApoA1 plasma level that results in half-maximal activation of RCT (nmol)") # Supp Table 1
    ApoA1_RCT_nh <- fixed(1); label("Hill coefficient for the impact of ApoA1 plasma levels on RCT (unitless)") # Supp Table 1
    ApoB_ic_H_production_rate_k <- fixed(80); label("Maximum production rate of ApoB by hepatocytes (nmol/h)") # Supp Table 1
    ApoB_ic_H_to_pl_release_rate_k <- fixed(0.000125); label("Rate constant for the release of ApoB from hepatocytes into the plasma (1/h)") # Supp Table 1
    ApoB_pl_clearance_rate_k <- fixed(0); label("Rate constant for the non-LDLR-mediated clearance of ApoB from the plasma (1/h)") # Supp Table 1
    ApoB_VLDL_EC50 <- fixed(20000); label("ApoB level that results in half-maximal activation of VLDL production and secretion by hepatocytes (nmol)") # Supp Table 1
    ApoB_VLDL_nh <- fixed(2); label("Hill coefficient for the impact of ApoB levels on VLDL production and secretion by hepatocytes (unitless)") # Supp Table 1
    ApoB_HDL_LDL_EC50 <- fixed(1000); label("Plasma ApoB level that results in half-maximal activation of the transfer of cholesterol from HDL to LDL particles (nmol)") # Supp Table 1
    ApoB_HDL_LDL_nh <- fixed(1); label("Hill coefficient for the effect of plasma ApoB level on the transfer of cholesterol from HDL to LDL particles (unitless)") # Supp Table 1
    ApoB_HDL_VLDL_EC50 <- fixed(1000); label("Plasma ApoB level that results in half-maximal activation of the transfer of cholesterol from HDL to VLDL particles (nmol)") # Supp Table 1
    ApoB_HDL_VLDL_nh <- fixed(1); label("Hill coefficient for the effect of plasma ApoB level on the transfer of cholesterol from HDL to VLDL particles (unitless)") # Supp Table 1
    weight_ApoB_HDL_LDL <- fixed(1); label("Weighting factor controlling the relative contribution of ApoB on the transfer of cholesterol from HDL to LDL particles (unitless)") # Supp Table 1
    weight_ApoB_HDL_VLDL <- fixed(1); label("Weighting factor controlling the relative contribution of ApoB on the transfer of cholesterol from HDL to VLDL particles (unitless)") # Supp Table 1
    weight_CETP_HDL_LDL <- fixed(1); label("Weighting factor controlling the relative contribution of CETP on the transfer of cholesterol from HDL to LDL particles (unitless)") # Supp Table 1
    weight_CETP_HDL_VLDL <- fixed(1); label("Weighting factor controlling the relative contribution of CETP on the transfer of cholesterol from HDL to VLDL particles (unitless)") # Supp Table 1
    CETP_pl <- fixed(100); label("Plasma CETP amount; not published, back-solved (nmol)") # not printed in Supp Table 1; set equal to CETP_HDL_*_EC50 = 100 nmol and verified against Table 2
    CETP_HDL_LDL_EC50 <- fixed(100); label("Plasma CETP level that results in half-maximal activation of the transfer of cholesterol from HDL to LDL particles (nmol)") # Supp Table 1
    CETP_HDL_LDL_nh <- fixed(1); label("Hill coefficient for the effect of plasma CETP level on the transfer of cholesterol from HDL to LDL particles (unitless)") # Supp Table 1
    CETP_HDL_VLDL_EC50 <- fixed(100); label("Plasma CETP level that results in half-maximal activation of the transfer of cholesterol from HDL to VLDL particles (nmol)") # Supp Table 1
    CETP_HDL_VLDL_nh <- fixed(1); label("Hill coefficient for the effect of plasma CETP level on the transfer of cholesterol from HDL to VLDL particles (unitless)") # Supp Table 1

    # --- Alirocumab (anti-PCSK9 mAb) TMDD PK ---
    MAb_MW <- fixed(146000); label("Molecular weight of the anti-PCSK9 MAb (g/mol)") # Supp Table 1; ref Wikipedia
    MAb_F <- fixed(0.6); label("Fractional bioavailability of the MAb following subcutaneous administration (unitless)") # Supp Table 1; ref Clinical data indicate range from 0.6-0.86
    MAb_Ka <- fixed(0.025); label("Rate constant for absorption of the MAb from the subcutaneous space into the plasma (1/h)") # Supp Table 1; ref Fit to alirocumab clinical PK data
    MAb_kel <- fixed(0.00125); label("Rate constant for elimination of the MAb from the plasma (1/h)") # Supp Table 1; ref Fit to alirocumab clinical PK data
    MAb_Vd <- fixed(6); label("Volume of distribution (L)") # Supp Table 1
    MAb_PCSK9_association_rate_k <- fixed(0.36); label("Association rate constant for the binding interaction between the anti-PCSK9 MAb and PCSK9 in plasma (L/(nmol*h))") # Supp Table 1
    MAb_PCSK9_Kd <- fixed(0.6); label("Equilibrium dissociation rate constant for the binding interaction between the anti- PCSK9 MAb and PCSK9 in plasma (nmol/L)") # Supp Table 1; ref Alirocumab investigator brochure
    MAb_PCSK9_kel <- fixed(0.0025); label("Rate constant for elimination of the MAb-PCSK9 immune complex from plasma (1/h)") # Supp Table 1
    MAb_PC9_2_association_rate_k <- fixed(0.36); label("Association rate constant for the binding interaction between a second PCSK9 molecule and anti-PCSK9 mAb-PCSK9 immune complexes in plasma (L/(nmol*h))") # Supp Table 1
    MAb_PC9_2_Kd <- fixed(0.6); label("Equilibrium dissociation rate constant for the binding interaction between a second PCSK9 molecule and anti-PCSK9 mAb- PCSK9 immune complexes in plasma (nmol/L)") # Supp Table 1; ref Alirocumab investigator brochure
    MAb_PC9_2_kel <- fixed(0.0075); label("Rate constant for elimination of the MAb-PCSK9[2] immune complex from plasma (1/h)") # Supp Table 1

    # --- Statin (atorvastatin) PK and PD ---
    Statin_MW <- fixed(1209.42); label("Molecular weight of the statin (g/mol)") # Supp Table 1
    Statin_F <- fixed(0.14); label("Fractional bioavailability of the statin following oral administration (unitless)") # Supp Table 1; ref (Bellosta et al. 2004)
    Statin_Ka <- fixed(1); label("Rate constant for absorption of the statin from the GI tract into the plasma (1/h)") # Supp Table 1; ref Atorvastati n package insert, (Bellosta et al. 2004)
    Statin_kel <- fixed(0.1); label("Rate constant for elimination of the statin from the plasma (1/h)") # Supp Table 1; ref (Vaughan and Gotto 2004)
    Statin_kmet <- fixed(1.25); label("Rate constant for metabolite formation of the statin (1/h)") # Supp Table 1
    Statin_Vd <- fixed(30); label("Volume of distribution (L)") # Supp Table 1
    Statin_pl_to_pc_rate_k <- fixed(3.33); label("Rate constant for the transport of the statin from the plasma to the peripheral compartment (1/h)") # Supp Table 1
    Statin_pc_to_pl_rate_k <- fixed(0.333); label("Rate constant for the transport of the statin from the peripheral compartment to the plasma (1/h)") # Supp Table 1
    StatinM_kel <- fixed(0.5); label("Rate constant for elimination of the active statin metabolite from the plasma (1/h)") # Supp Table 1
    StatinM_Vd <- fixed(75); label("Volume of distribution for the statin metabolite (L)") # Supp Table 1
    Statin_Chol_Imax <- fixed(1); label("Maximum relative inhibition of cholesterol synthesis by statin treatment (unitless)") # Supp Table 1
    Statin_Chol_H_IC50 <- fixed(0.008); label("Plasma statin concentration that leads to half-maximal inhibition of hepatic cholesterol synthesis (umol/L)") # Supp Table 1; ref (Istvan and Deisenhofe r 2001)
    Statin_Chol_P_IC50 <- fixed(0.08); label("Plasma statin concentration that leads to half-maximal inhibition of peripheral cholesterol synthesis (umol/L)") # Supp Table 1; ref (Istvan and Deisenhofe r 2001)
    Statin_Chol_nh <- fixed(0.5); label("Hill coefficient for the effect of statin treatment on cholesterol synthesis (unitless)") # Supp Table 1
    Statin_ApoA1_Emax <- fixed(0.05); label("Maximum relative increase in ApoA1 production by hepatocytes due to statin treatment (unitless)") # Supp Table 1
    Statin_ApoA1_EC50 <- fixed(0.008); label("Statin concentration resulting in half-maximal enhancement of ApoA1 production by hepatocytes (umol/L)") # Supp Table 1; ref (Istvan and Deisenhofe r 2001)
    Statin_ApoA1_nh <- fixed(1); label("Hill coefficient for the impact of statin treatment on ApoA1 production by hepatocytes (unitless)") # Supp Table 1

    # --- Ezetimibe PK and PD ---
    Ezet_MW <- fixed(409.4); label("Molecular weight of ezetimibe (g/mol)") # Supp Table 1; ref Wikipedia
    Ezet_F <- fixed(0.8); label("Fractional bioavailability of ezetimibe following oral administration (unitless)") # Supp Table 1
    Ezet_Ka <- fixed(0.7); label("Rate constant for absorption of ezetimibe from the GI tract into the plasma (1/h)") # Supp Table 1
    Ezet_kel <- fixed(0.1); label("Rate constant for the elimination of ezetimibe from the plasma (1/h)") # Supp Table 1
    Ezet_Vd <- fixed(300); label("Volume of distribution (L)") # Supp Table 1
    ezet_frac_gluc <- fixed(0.9); label("Fraction of ezetimibe conjugated to glucuronide (unitless)") # Supp Table 1
    ezet_frac_ehc <- fixed(0.9); label("Fraction of the cleared ezetimibe that undergoes hepatobiliary excretion (unitless)") # Supp Table 1
    Ezet_ehc_to_gi_rate_k <- fixed(4); label("Rate constant for the deglucuronidation of ezetimibe within the GI tract, resulting in additional ezetimibe available for reabsorption within the intestine (1/h)") # Supp Table 1
    Ezet_gluc_kel <- fixed(0.4); label("Rate constant for the elimination of ezetimibe-glucuronide from the plasma (1/h)") # Supp Table 1
    Ezet_gluc_Vd <- fixed(120); label("Volume of distribution for the ezetimibe-glucuronide conjugate (L)") # Supp Table 1
    ezet_gluc_frac_ehc <- fixed(0.7); label("Fraction of the cleared ezetimibe-glucuronide that undergoes hepatobiliary excretion (unitless)") # Supp Table 1
    Ezet_Chyl_Imax <- fixed(1); label("Maximum relative inhibition of cholesterol absorption for incorporation into chylomicrons (unitless)") # Supp Table 1
    Ezet_Chyl_IC50 <- fixed(0.01); label("Ezetimibe concentration that leads to a half-maximal decrease in cholesterol absorption (umol/L)") # Supp Table 1
    Ezet_Chyl_nh <- fixed(1); label("Hill coefficient for the impact of ezetimibe on cholesterol absorption for incorporation into chylomicrons (unitless)") # Supp Table 1

    # --- Fibrate PK and PD ---
    Fibrate_MW <- fixed(360.83); label("Molecular weight of the fibrate (g/mol)") # Supp Table 1; ref Wikipedia
    Fibrate_F <- fixed(0.75); label("Fractional bioavailability of the fibrate following oral administration (unitless)") # Supp Table 1
    Fibrate_Ka <- fixed(0.4); label("Rate constant for absorption of the fibrate from the GI tract into the plasma (1/h)") # Supp Table 1
    Fibrate_kel <- fixed(0.07); label("Rate constant for the elimination of the fibrate from the plasma (1/h)") # Supp Table 1
    Fibrate_Vd <- fixed(10); label("Volume of distribution (L)") # Supp Table 1
    Fibrate_pl_to_pc_rate_k <- fixed(0.1); label("Rate constant for the transport of the fibrate from the plasma to the peripheral compartment (1/h)") # Supp Table 1
    Fibrate_pc_to_pl_rate_k <- fixed(0.1); label("Rate constant for the transport of the fibrate from the peripheral compartment to the plasma (1/h)") # Supp Table 1
    Fibrate_ApoA1_Emax <- fixed(0.25); label("Maximum relative increase in ApoA1 production by hepatocytes due to fibrate treatment (unitless)") # Supp Table 1
    Fibrate_ApoA1_EC50 <- fixed(15); label("Fibrate concentration resulting in half-maximal enhancement of ApoA1 production by hepatocytes (umol/L)") # Supp Table 1
    Fibrate_ApoA1_nh <- fixed(1); label("Hill coefficient for the impact of fibrate treatment on ApoA1 production by hepatocytes (unitless)") # Supp Table 1
    Fibrate_bile_Emax <- fixed(0.2); label("Maximum relative increase in cholesterol excretion into the bile by fibrate (unitless)") # Supp Table 1
    Fibrate_bile_EC50 <- fixed(15); label("Fibrate concentration resulting in half-maximal enhancement of cholesterol excretion into the bile (umol/L)") # Supp Table 1
    Fibrate_bile_nh <- fixed(1); label("Hill coefficient for the impact of fibrate treatment on cholesterol excretion into the bile (unitless)") # Supp Table 1
    Fibrate_CETP_Imax <- fixed(0.2); label("Maximum relative decrease in CETP activity by fibrate (unitless)") # Supp Table 1
    Fibrate_CETP_IC50 <- fixed(15); label("Fibrate concentration that leads to a half-maximal inhibition of CETP activity (umol/L)") # Supp Table 1
    Fibrate_CETP_nh <- fixed(1); label("Hill coefficient for the impact of fibrate on CETP activity (unitless)") # Supp Table 1
    Fibrate_LDL_Imax <- fixed(0.05); label("Maximum relative decrease in LDL_LDLR_pl_Kd [affinity enhancement] from fibrate interaction with LDL (unitless)") # Supp Table 1
    Fibrate_LDL_IC50 <- fixed(15); label("Fibrate concentration that leads to a half-maximal decrease in LDL_LDLR_pl_Kd (umol/L)") # Supp Table 1
    Fibrate_LDL_nh <- fixed(1); label("Hill coefficient for the impact of fibrate on the affinity of LDL for LDLR (unitless)") # Supp Table 1
    Fibrate_LPL_Emax <- fixed(1); label("Maximum relative increase in lipoprotein lipase activity by fibrate (unitless)") # Supp Table 1
    Fibrate_LPL_EC50 <- fixed(15); label("Fibrate concentration resulting in half-maximal enhancement of lipoprotein lipase activity (umol/L)") # Supp Table 1
    Fibrate_LPL_nh <- fixed(1); label("Hill coefficient for the impact of fibrate treatment on lipoprotein lipase activity (unitless)") # Supp Table 1
  })

  model({
    # =====================================================================
    # 1. Unit conversions (Supplementary Table 1):
    #      convert_L_to_dL = 10 dL/L
    #      convert_ng_to_mg = 1e-6 mg/ng
    #      convert_nM_to_uM = 0.001 uM/nM
    #      convert_nmol_to_mmol = 1e-6 mmol/nmol
    #      convert_nmol_to_mol = 1e-9 mol/nmol
    #    Dose unit conversion (mg -> nmol) via f() on the four drug depots;
    #    bioavailability (MAb_F, Statin_F, Ezet_F, Fibrate_F) enters inside
    #    the absorption ODEs exactly as written in Equations_v2.pdf.
    # =====================================================================
    f(MAb_sc) <- 1e6 / MAb_MW
    f(Statin_gi) <- 1e6 / Statin_MW
    f(Ezet_gi) <- 1e6 / Ezet_MW
    f(Fibrate_gi) <- 1e6 / Fibrate_MW

    # =====================================================================
    # 2. Drug concentrations (Equations_v2.pdf, p. 16)
    # =====================================================================
    Conc_MAb_unbound <- MAb_MW * 1e-6 * MAb_pl / MAb_Vd
    Conc_MAb_total <- MAb_MW * 1e-6 * (MAb_pl + MAb_PCSK9_pl + MAb_PC9_2_pl) / MAb_Vd
    Conc_Statin <- 0.001 * (Statin_pl / Statin_Vd + StatinM_pl / StatinM_Vd)
    Conc_Ezet <- 0.001 * (Ezet_pl / Ezet_Vd + Ezet_gluc_pl / Ezet_gluc_Vd)
    Conc_Fibrate <- 0.001 * Fibrate_pl / Fibrate_Vd

    # Non-negative guards for fractional-exponent Hill terms (Statin_Chol_nh = 0.5
    # produces NaN under tiny negative numerical undershoot during liblsoda steps)
    c_stat_pos <- max(Conc_Statin, 0)
    c_ezet_pos <- max(Conc_Ezet, 0)
    c_fib_pos <- max(Conc_Fibrate, 0)
    srebp_H_pos <- max(SREBP_nu_H, 0)
    srebp_P_pos <- max(SREBP_nu_P, 0)
    apoa1_pos <- max(ApoA1_pl, 0)
    apob_ic_pos <- max(ApoB_ic_H, 0)
    apob_pl_pos <- max(ApoB_pl, 0)
    cetp_pos <- max(CETP_pl, 0)

    # =====================================================================
    # 3. Continuous daily dietary cholesterol intake (nmol/h)
    #    (switch_indiv_meals_on = 0 default; mealdaily_chol_amount = 300 mg
    #    over mealdaily_duration = 24 h)
    # =====================================================================
    Food_cholesterol <- mealdaily_chol_amount * 1e6 / (Chol_MW * mealdaily_duration)

    # =====================================================================
    # 4. Endoplasmic reticulum cholesterol amplification (Equations_v2.pdf,
    #    p. 17; verified against Figure 3A).
    #    CORRECTED typesetting: printed as e^((Chol_ic - base)/base)^exp,
    #    missing parentheses around e^(...); the exponential fit of Fig 3A is
    #    base * exp(Chol_er_exp * (Chol_ic - base) / base).
    # =====================================================================
    Chol_er_H <- Chol_er_H_base * exp(Chol_er_exp * (Chol_ic_H - Chol_ic_H_base) / Chol_ic_H_base)
    Chol_er_P <- Chol_er_P_base * exp(Chol_er_exp * (Chol_ic_P - Chol_ic_P_base) / Chol_ic_P_base)

    # =====================================================================
    # 5. Pharmacodynamic and regulatory Hill functions
    #    CORRECTED typesetting: in Equations_v2.pdf (pp. 1, 3-5, 11), Word's
    #    equation editor shifted '+ 1' or '- 1' inside several fraction
    #    denominators, and duplicated Fibrate_LDL_Imax once in d(LDLR_cs_P)/dt.
    #    Each modifier below restores the unambiguous (1 +/- Emax/Imax * Hill)
    #    form, matching the uncorrupted equations on pp. 4-5 and 11-13.
    # =====================================================================
    fib_ldl_mod <- 1 - Fibrate_LDL_Imax * c_fib_pos^Fibrate_LDL_nh /
      (c_fib_pos^Fibrate_LDL_nh + Fibrate_LDL_IC50^Fibrate_LDL_nh)
    fib_bile_mod <- 1 + Fibrate_bile_Emax * c_fib_pos^Fibrate_bile_nh /
      (c_fib_pos^Fibrate_bile_nh + Fibrate_bile_EC50^Fibrate_bile_nh)
    fib_lpl_mod <- 1 + Fibrate_LPL_Emax * c_fib_pos^Fibrate_LPL_nh /
      (c_fib_pos^Fibrate_LPL_nh + Fibrate_LPL_EC50^Fibrate_LPL_nh)
    fib_cetp_mod <- 1 - Fibrate_CETP_Imax * c_fib_pos^Fibrate_CETP_nh /
      (c_fib_pos^Fibrate_CETP_nh + Fibrate_CETP_IC50^Fibrate_CETP_nh)
    fib_apoa1_mod <- Fibrate_ApoA1_Emax * c_fib_pos^Fibrate_ApoA1_nh /
      (c_fib_pos^Fibrate_ApoA1_nh + Fibrate_ApoA1_EC50^Fibrate_ApoA1_nh)
    stat_apoa1_mod <- Statin_ApoA1_Emax * c_stat_pos^Statin_ApoA1_nh /
      (c_stat_pos^Statin_ApoA1_nh + Statin_ApoA1_EC50^Statin_ApoA1_nh)
    stat_chol_H_mod <- 1 - Statin_Chol_Imax * c_stat_pos^Statin_Chol_nh /
      (Statin_Chol_H_IC50^Statin_Chol_nh + c_stat_pos^Statin_Chol_nh)
    stat_chol_P_mod <- 1 - Statin_Chol_Imax * c_stat_pos^Statin_Chol_nh /
      (Statin_Chol_P_IC50^Statin_Chol_nh + c_stat_pos^Statin_Chol_nh)
    ezet_chyl_mod <- 1 - Ezet_Chyl_Imax * c_ezet_pos^Ezet_Chyl_nh /
      (c_ezet_pos^Ezet_Chyl_nh + Ezet_Chyl_IC50^Ezet_Chyl_nh)

    srebp_er_H_mod <- 1 - Chol_SREBP_Imax * Chol_er_H^Chol_SREBP_nh /
      (Chol_er_H^Chol_SREBP_nh + Chol_er_H_base^Chol_SREBP_nh)
    srebp_er_P_mod <- 1 - Chol_SREBP_Imax * Chol_er_P^Chol_SREBP_nh /
      (Chol_er_P^Chol_SREBP_nh + Chol_er_P_base^Chol_SREBP_nh)

    srebp_chol_H <- srebp_H_pos^SREBP_Chol_nh /
      (srebp_H_pos^SREBP_Chol_nh + SREBP_Chol_EC50^SREBP_Chol_nh)
    srebp_chol_P <- srebp_P_pos^SREBP_Chol_nh /
      (srebp_P_pos^SREBP_Chol_nh + SREBP_Chol_EC50^SREBP_Chol_nh)
    srebp_ldlr_H <- srebp_H_pos^SREBP_LDLR_nh /
      (srebp_H_pos^SREBP_LDLR_nh + SREBP_LDLR_EC50^SREBP_LDLR_nh)
    srebp_ldlr_P <- srebp_P_pos^SREBP_LDLR_nh /
      (srebp_P_pos^SREBP_LDLR_nh + SREBP_LDLR_EC50^SREBP_LDLR_nh)
    srebp_pcsk9_H <- srebp_H_pos^SREBP_PCSK9_nh /
      (srebp_H_pos^SREBP_PCSK9_nh + SREBP_PCSK9_EC50^SREBP_PCSK9_nh)

    apoa1_rct <- apoa1_pos^ApoA1_RCT_nh /
      (apoa1_pos^ApoA1_RCT_nh + ApoA1_RCT_EC50^ApoA1_RCT_nh)
    apob_vldl <- apob_ic_pos^ApoB_VLDL_nh /
      (apob_ic_pos^ApoB_VLDL_nh + ApoB_VLDL_EC50^ApoB_VLDL_nh)
    apob_hdl_ldl <- apob_pl_pos^ApoB_HDL_LDL_nh /
      (apob_pl_pos^ApoB_HDL_LDL_nh + ApoB_HDL_LDL_EC50^ApoB_HDL_LDL_nh)
    apob_hdl_vldl <- apob_pl_pos^ApoB_HDL_VLDL_nh /
      (apob_pl_pos^ApoB_HDL_VLDL_nh + ApoB_HDL_VLDL_EC50^ApoB_HDL_VLDL_nh)
    cetp_hdl_ldl <- cetp_pos^CETP_HDL_LDL_nh /
      (cetp_pos^CETP_HDL_LDL_nh + CETP_HDL_LDL_EC50^CETP_HDL_LDL_nh)
    cetp_hdl_vldl <- cetp_pos^CETP_HDL_VLDL_nh /
      (cetp_pos^CETP_HDL_VLDL_nh + CETP_HDL_VLDL_EC50^CETP_HDL_VLDL_nh)

    # Shared lipoprotein exchange and secretion fluxes
    hdl_to_ldl_flux <- HDL_pl * HDL_to_LDL_exchange_rate_k *
      weight_CETP_HDL_LDL * weight_ApoB_HDL_LDL *
      fib_cetp_mod * apob_hdl_ldl * cetp_hdl_ldl
    hdl_to_vldl_flux <- HDL_pl * HDL_to_VLDL_exchange_rate_k *
      weight_CETP_HDL_VLDL * weight_ApoB_HDL_VLDL *
      fib_cetp_mod * apob_hdl_vldl * cetp_hdl_vldl
    vldl_prod_chol <- Chol_ic_H * VLDL_pl_production_rate_k * apob_vldl

    # =====================================================================
    # 6. Hepatocyte LDLR and PCSK9 trafficking (10 ODEs; Equations_v2.pdf,
    #    pp. 1-3). Note: d(LDLR_cs_H)/dt uses LDLR_H_internalization_rate_k
    #    for mass balance with d(LDLR_en_H)/dt (Equations_v2.pdf p. 1 prints
    #    LDL_LDLR_H_internalization_rate_k; both equal 8.3 1/h).
    # =====================================================================
    d/dt(LDLR_ic_H) <- LDLR_ic_H_production_rate_k * srebp_ldlr_H -
      LDLR_ic_H * LDLR_ic_to_cs_H_trafficking_rate_k

    d/dt(LDLR_cs_H) <- LDLR_ic_H * LDLR_ic_to_cs_H_trafficking_rate_k -
      LDL_pl * LDLR_cs_H * LDL_LDLR_pl_association_rate_k / volume_pl -
      LDLR_cs_H * PCSK9_pl * PCSK9_LDLR_pl_association_rate_k / volume_pl -
      LDLR_cs_H * LDLR_internalization_fraction_H * LDLR_H_internalization_rate_k +
      LDLR_en_H * LDLR_H_recycling_rate_k +
      LDL_LDLR_cs_H * LDL_LDLR_pl_Kd * LDL_LDLR_pl_association_rate_k * fib_ldl_mod +
      PC9_LDLR_cs_H * PCSK9_LDLR_pl_Kd * PCSK9_LDLR_pl_association_rate_k

    d/dt(LDL_LDLR_cs_H) <- LDL_pl * LDLR_cs_H * LDL_LDLR_pl_association_rate_k / volume_pl -
      LDL_LDLR_cs_H * LDLR_internalization_fraction_H * LDL_LDLR_H_internalization_rate_k -
      LDL_LDLR_cs_H * LDL_LDLR_pl_Kd * LDL_LDLR_pl_association_rate_k * fib_ldl_mod

    d/dt(LDL_LDLR_en_H) <- LDL_LDLR_cs_H * LDLR_internalization_fraction_H * LDL_LDLR_H_internalization_rate_k -
      LDL_LDLR_en_H * LDL_LDLR_en_Kd * LDL_LDLR_en_association_rate_k +
      LDL_en_H * LDLR_en_H * LDL_LDLR_en_association_rate_k / volume_en_H

    d/dt(LDLR_en_H) <- LDLR_cs_H * LDLR_H_internalization_rate_k * LDLR_internalization_fraction_H -
      LDLR_en_H * LDLR_H_recycling_rate_k +
      PC9_LDLR_en_H * PCSK9_LDLR_en_Kd * PCSK9_LDLR_en_association_rate_k +
      LDL_LDLR_en_H * LDL_LDLR_en_Kd * LDL_LDLR_en_association_rate_k -
      LDLR_en_H * LDLR_en_H_degradation_rate_k -
      LDL_en_H * LDLR_en_H * LDL_LDLR_en_association_rate_k / volume_en_H -
      LDLR_en_H * PCSK9_en_H * PCSK9_LDLR_en_association_rate_k / volume_en_H

    d/dt(PC9_LDLR_cs_H) <- LDLR_cs_H * PCSK9_pl * PCSK9_LDLR_pl_association_rate_k / volume_pl -
      LDLR_internalization_fraction_H * PC9_LDLR_cs_H * PCSK9_LDLR_H_internalization_rate_k -
      PC9_LDLR_cs_H * PCSK9_LDLR_pl_Kd * PCSK9_LDLR_pl_association_rate_k

    d/dt(PC9_LDLR_en_H) <- LDLR_internalization_fraction_H * PC9_LDLR_cs_H * PCSK9_LDLR_H_internalization_rate_k -
      PC9_LDLR_en_H * PCSK9_LDLR_en_Kd * PCSK9_LDLR_en_association_rate_k +
      LDLR_en_H * PCSK9_en_H * PCSK9_LDLR_en_association_rate_k / volume_en_H -
      PC9_LDLR_en_H * PC9_LDLR_en_H_degradation_rate_k

    d/dt(LDL_en_H) <- LDL_LDLR_en_H * LDL_LDLR_en_Kd * LDL_LDLR_en_association_rate_k -
      LDL_en_H * LDLR_en_H * LDL_LDLR_en_association_rate_k / volume_en_H -
      LDL_en_H * LDL_en_to_Chol_ic_H_rate_k

    d/dt(PCSK9_en_H) <- PC9_LDLR_en_H * PCSK9_LDLR_en_Kd * PCSK9_LDLR_en_association_rate_k -
      PCSK9_en_H * PCSK9_en_H_degradation_rate_k -
      LDLR_en_H * PCSK9_en_H * PCSK9_LDLR_en_association_rate_k / volume_en_H +
      PCSK9_pl * PCSK9_pl_H_uptake_rate_k

    d/dt(PCSK9_ic_H) <- PCSK9_ic_H_production_rate_k * srebp_pcsk9_H -
      PCSK9_ic_H * PCSK9_ic_H_to_pl_release_rate_k

    # =====================================================================
    # 7. Peripheral LDLR and PCSK9 trafficking (9 ODEs; Equations_v2.pdf,
    #    pp. 11-12). CORRECTED typesetting: d(LDLR_en_P)/dt restores the
    #    sign of endosomal PCSK9-LDLR association (mass balance with
    #    d(PC9_LDLR_en_P)/dt and symmetry with d(LDLR_en_H)/dt), and
    #    d(PCSK9_en_P)/dt restores the omitted '=' sign.
    # =====================================================================
    d/dt(LDLR_ic_P) <- LDLR_ic_P_production_rate_k * srebp_ldlr_P -
      LDLR_ic_P * LDLR_ic_to_cs_P_trafficking_rate_k

    d/dt(LDLR_cs_P) <- LDLR_ic_P * LDLR_ic_to_cs_P_trafficking_rate_k -
      LDLR_cs_P * LDLR_P_internalization_rate_k * LDLR_internalization_fraction_P +
      LDLR_en_P * LDLR_P_recycling_rate_k -
      LDL_pl * LDLR_cs_P * LDL_LDLR_pl_association_rate_k / volume_pl -
      LDLR_cs_P * PCSK9_pl * PCSK9_LDLR_pl_association_rate_k / volume_pl +
      LDL_LDLR_cs_P * LDL_LDLR_pl_Kd * LDL_LDLR_pl_association_rate_k * fib_ldl_mod +
      PC9_LDLR_cs_P * PCSK9_LDLR_pl_Kd * PCSK9_LDLR_pl_association_rate_k

    d/dt(LDL_LDLR_cs_P) <- LDL_pl * LDLR_cs_P * LDL_LDLR_pl_association_rate_k / volume_pl -
      LDL_LDLR_cs_P * LDL_LDLR_pl_Kd * LDL_LDLR_pl_association_rate_k * fib_ldl_mod -
      LDL_LDLR_cs_P * LDLR_internalization_fraction_P * LDL_LDLR_P_internalization_rate_k

    d/dt(LDL_LDLR_en_P) <- LDL_en_P * LDLR_en_P * LDL_LDLR_en_association_rate_k / volume_en_P -
      LDL_LDLR_en_P * LDL_LDLR_en_Kd * LDL_LDLR_en_association_rate_k +
      LDL_LDLR_cs_P * LDLR_internalization_fraction_P * LDL_LDLR_P_internalization_rate_k

    d/dt(LDLR_en_P) <- LDLR_cs_P * LDLR_P_internalization_rate_k * LDLR_internalization_fraction_P -
      LDLR_en_P * LDLR_P_recycling_rate_k -
      LDL_en_P * LDLR_en_P * LDL_LDLR_en_association_rate_k / volume_en_P -
      LDLR_en_P * PCSK9_en_P * PCSK9_LDLR_en_association_rate_k / volume_en_P +
      LDL_LDLR_en_P * LDL_LDLR_en_Kd * LDL_LDLR_en_association_rate_k +
      PC9_LDLR_en_P * PCSK9_LDLR_en_Kd * PCSK9_LDLR_en_association_rate_k -
      LDLR_en_P * LDLR_en_P_degradation_rate_k

    d/dt(PC9_LDLR_cs_P) <- LDLR_cs_P * PCSK9_pl * PCSK9_LDLR_pl_association_rate_k / volume_pl -
      PC9_LDLR_cs_P * PCSK9_LDLR_pl_Kd * PCSK9_LDLR_pl_association_rate_k -
      LDLR_internalization_fraction_P * PC9_LDLR_cs_P * PC9_LDLR_P_internalization_rate_k

    d/dt(PC9_LDLR_en_P) <- LDLR_en_P * PCSK9_en_P * PCSK9_LDLR_en_association_rate_k / volume_en_P -
      PC9_LDLR_en_P * PCSK9_LDLR_en_Kd * PCSK9_LDLR_en_association_rate_k +
      LDLR_internalization_fraction_P * PC9_LDLR_cs_P * PC9_LDLR_P_internalization_rate_k -
      PC9_LDLR_en_P * PC9_LDLR_en_P_degradation_rate_k

    d/dt(LDL_en_P) <- -LDL_en_P * LDLR_en_P * LDL_LDLR_en_association_rate_k / volume_en_P +
      LDL_LDLR_en_P * LDL_LDLR_en_Kd * LDL_LDLR_en_association_rate_k -
      LDL_en_P * LDL_en_to_Chol_ic_P_rate_k

    d/dt(PCSK9_en_P) <- -LDLR_en_P * PCSK9_en_P * PCSK9_LDLR_en_association_rate_k / volume_en_P +
      PC9_LDLR_en_P * PCSK9_LDLR_en_Kd * PCSK9_LDLR_en_association_rate_k -
      PCSK9_en_P * PCSK9_en_P_degradation_rate_k +
      PCSK9_pl * PCSK9_pl_P_uptake_rate_k

    # =====================================================================
    # 8. SREBP-2 transcriptional feedback (4 ODEs; Equations_v2.pdf,
    #    pp. 4, 12-13)
    # =====================================================================
    d/dt(SREBP_ic_H) <- SREBP_ic_H_production_rate_k -
      SREBP_ic_H * SREBP_ic_H_degradation_rate_k -
      SREBP_ic_H * SREBP_ic_to_nu_H_activation_rate_k * srebp_er_H_mod

    d/dt(SREBP_nu_H) <- SREBP_ic_H * SREBP_ic_to_nu_H_activation_rate_k * srebp_er_H_mod -
      SREBP_nu_H * SREBP_nu_H_degradation_rate_k

    d/dt(SREBP_ic_P) <- SREBP_ic_P_production_rate_k -
      SREBP_ic_P * SREBP_ic_P_degradation_rate_k -
      SREBP_ic_P * SREBP_ic_to_nu_P_activation_rate_k * srebp_er_P_mod

    d/dt(SREBP_nu_P) <- SREBP_ic_P * SREBP_ic_to_nu_P_activation_rate_k * srebp_er_P_mod -
      SREBP_nu_P * SREBP_nu_P_degradation_rate_k

    # =====================================================================
    # 9. Intracellular cholesterol, GI tract and lymph (6 ODEs;
    #    Equations_v2.pdf, pp. 3-5, 14)
    # =====================================================================
    d/dt(Chol_ic_H) <- -Chol_ic_H * (biliary_chol_secretion_rate_k + bileacid_chol_secretion_rate_k) * fib_bile_mod +
      Chyl_ly * Chyl_ly_uptake_rate_k +
      Chol_ic_H_production_rate_k * srebp_chol_H * stat_chol_H_mod +
      Chol_gi * bileacid_chol_absorption_rate_k +
      HDL_pl * HDL_pl_uptake_rate_k * chol_per_HDL_particle -
      vldl_prod_chol +
      LDL_en_H * LDL_en_to_Chol_ic_H_rate_k * chol_per_LDL_particle +
      chol_per_VLDL_particle * (VLDL_pl * VLDL_pl_H_uptake_rate_k +
        LDLR_cs_H * LDLR_internalization_fraction_H * VLDL_pl * VLDL_pl_H_LDLRuptake_rate_k) +
      LDL_pl * LDL_pl_LDLRind_H_uptake_rate_k * chol_per_LDL_particle

    d/dt(Chol_ic_P) <- Chol_ic_P_production_rate_k * srebp_chol_P * stat_chol_P_mod -
      Chol_ic_P * Chol_ic_P_elimination_rate_k +
      LDL_en_P * LDL_en_to_Chol_ic_P_rate_k * chol_per_LDL_particle -
      Chol_ic_P * Chol_ic_P_to_HDL_pl_rate_k * apoa1_rct +
      chol_per_VLDL_particle * (VLDL_pl * VLDL_pl_P_uptake_rate_k +
        LDLR_cs_P * LDLR_internalization_fraction_P * VLDL_pl * VLDL_pl_P_LDLRuptake_rate_k) +
      LDL_pl * LDL_pl_LDLRind_P_uptake_rate_k * chol_per_LDL_particle

    d/dt(Food_gi) <- -Food_gi * Food_to_Chyl_gi_absorption_rate_k * ezet_chyl_mod -
      Food_gi * Food_gi_excretion_rate_k +
      Food_cholesterol

    d/dt(Chol_gi) <- Chol_ic_H * (biliary_chol_secretion_rate_k + bileacid_chol_secretion_rate_k) * fib_bile_mod -
      Chol_gi * Chol_gi_excretion_rate_k -
      Chol_gi * Chol_to_Chyl_gi_absorption_rate_k * ezet_chyl_mod -
      Chol_gi * bileacid_chol_absorption_rate_k

    d/dt(Chyl_gi) <- Food_gi * Food_to_Chyl_gi_absorption_rate_k * ezet_chyl_mod -
      Chyl_gi * Chyl_ly_release_rate_k +
      Chol_gi * Chol_to_Chyl_gi_absorption_rate_k * ezet_chyl_mod

    d/dt(Chyl_ly) <- Chyl_gi * Chyl_ly_release_rate_k -
      Chyl_ly * Chyl_ly_uptake_rate_k

    # =====================================================================
    # 10. Plasma lipoproteins, ApoA1, ApoB and PCSK9 (8 ODEs;
    #     Equations_v2.pdf, pp. 2-6, 15). Plaque exchange terms in LDL_pl
    #     and HDL_pl are omitted with the 22-ODE plaque module.
    # =====================================================================
    d/dt(VLDL_pl) <- vldl_prod_chol / chol_per_VLDL_particle -
      VLDL_pl * VLDL_to_LDL_conversion_rate_k * fib_lpl_mod -
      VLDL_pl * VLDL_pl_H_uptake_rate_k -
      LDLR_cs_H * LDLR_internalization_fraction_H * VLDL_pl * VLDL_pl_H_LDLRuptake_rate_k -
      VLDL_pl * VLDL_pl_P_uptake_rate_k -
      LDLR_cs_P * LDLR_internalization_fraction_P * VLDL_pl * VLDL_pl_P_LDLRuptake_rate_k +
      hdl_to_vldl_flux * chol_per_HDL_particle / chol_per_VLDL_particle

    d/dt(LDL_pl) <- -LDL_pl * LDLR_cs_H * LDL_LDLR_pl_association_rate_k / volume_pl +
      LDL_LDLR_cs_H * LDL_LDLR_pl_Kd * LDL_LDLR_pl_association_rate_k * fib_ldl_mod -
      LDL_pl * LDLR_cs_P * LDL_LDLR_pl_association_rate_k / volume_pl +
      LDL_LDLR_cs_P * LDL_LDLR_pl_Kd * LDL_LDLR_pl_association_rate_k * fib_ldl_mod +
      VLDL_pl * VLDL_to_LDL_conversion_rate_k * chol_per_VLDL_particle / chol_per_LDL_particle * fib_lpl_mod +
      hdl_to_ldl_flux * chol_per_HDL_particle / chol_per_LDL_particle -
      LDL_pl * LDL_pl_LDLRind_H_uptake_rate_k -
      LDL_pl * LDL_pl_LDLRind_P_uptake_rate_k

    d/dt(HDL_pl) <- -HDL_pl * HDL_pl_uptake_rate_k -
      hdl_to_ldl_flux +
      Chol_ic_P * Chol_ic_P_to_HDL_pl_rate_k * apoa1_rct / chol_per_HDL_particle -
      hdl_to_vldl_flux

    d/dt(ApoA1_ic_H) <- ApoA1_ic_H_production_rate_k * (fib_apoa1_mod + stat_apoa1_mod + 1) -
      ApoA1_ic_H * ApoA1_ic_H_to_pl_release_rate_k

    d/dt(ApoA1_pl) <- ApoA1_ic_H * ApoA1_ic_H_to_pl_release_rate_k -
      ApoA1_pl * ApoA1_pl_clearance_rate_k

    d/dt(ApoB_ic_H) <- ApoB_ic_H_production_rate_k * (LDL_pl / ApoB_pl) -
      ApoB_ic_H * ApoB_ic_H_to_pl_release_rate_k * ((LDL_pl + VLDL_pl) / ApoB_pl) -
      vldl_prod_chol / chol_per_VLDL_particle

    d/dt(ApoB_pl) <- ApoB_ic_H * ApoB_ic_H_to_pl_release_rate_k * ((LDL_pl + VLDL_pl) / ApoB_pl) +
      vldl_prod_chol / chol_per_VLDL_particle -
      VLDL_pl * VLDL_pl_H_uptake_rate_k -
      VLDL_pl * VLDL_pl_P_uptake_rate_k -
      ApoB_pl * ApoB_pl_clearance_rate_k -
      LDL_pl * LDL_pl_LDLRind_H_uptake_rate_k -
      LDL_pl * LDL_pl_LDLRind_P_uptake_rate_k -
      LDL_LDLR_cs_H * LDLR_internalization_fraction_H * LDL_LDLR_H_internalization_rate_k -
      LDL_LDLR_cs_P * LDLR_internalization_fraction_P * LDL_LDLR_P_internalization_rate_k -
      LDLR_cs_H * LDLR_internalization_fraction_H * VLDL_pl * VLDL_pl_H_LDLRuptake_rate_k -
      LDLR_cs_P * LDLR_internalization_fraction_P * VLDL_pl * VLDL_pl_P_LDLRuptake_rate_k

    d/dt(PCSK9_pl) <- -LDLR_cs_H * PCSK9_pl * PCSK9_LDLR_pl_association_rate_k / volume_pl -
      MAb_pl * MAb_PCSK9_association_rate_k * PCSK9_pl / MAb_Vd +
      MAb_PCSK9_Kd * MAb_PCSK9_pl * MAb_PCSK9_association_rate_k +
      PC9_LDLR_cs_H * PCSK9_LDLR_pl_Kd * PCSK9_LDLR_pl_association_rate_k +
      PCSK9_ic_H * PCSK9_ic_H_to_pl_release_rate_k -
      LDLR_cs_P * PCSK9_pl * PCSK9_LDLR_pl_association_rate_k / volume_pl +
      PC9_LDLR_cs_P * PCSK9_LDLR_pl_Kd * PCSK9_LDLR_pl_association_rate_k -
      PCSK9_pl * PCSK9_pl_clearance_rate_k -
      MAb_PCSK9_pl * MAb_PC9_2_association_rate_k * PCSK9_pl / MAb_Vd +
      MAb_PC9_2_Kd * MAb_PC9_2_pl * MAb_PC9_2_association_rate_k -
      PCSK9_pl * PCSK9_pl_H_uptake_rate_k -
      PCSK9_pl * PCSK9_pl_P_uptake_rate_k

    # =====================================================================
    # 11. Drug pharmacokinetics (15 ODEs; Equations_v2.pdf, pp. 1-3, 13-15)
    # =====================================================================
    # Alirocumab bivalent TMDD (4 ODEs)
    d/dt(MAb_sc) <- -MAb_Ka * MAb_sc
    d/dt(MAb_pl) <- -MAb_pl * MAb_PCSK9_association_rate_k * PCSK9_pl / MAb_Vd +
      MAb_PCSK9_Kd * MAb_PCSK9_pl * MAb_PCSK9_association_rate_k -
      MAb_pl * MAb_kel +
      MAb_F * MAb_Ka * MAb_sc
    d/dt(MAb_PCSK9_pl) <- MAb_pl * MAb_PCSK9_association_rate_k * PCSK9_pl / MAb_Vd -
      MAb_PCSK9_pl * MAb_PCSK9_kel -
      MAb_PCSK9_Kd * MAb_PCSK9_pl * MAb_PCSK9_association_rate_k -
      MAb_PCSK9_pl * MAb_PC9_2_association_rate_k * PCSK9_pl / MAb_Vd +
      MAb_PC9_2_Kd * MAb_PC9_2_pl * MAb_PC9_2_association_rate_k
    d/dt(MAb_PC9_2_pl) <- -MAb_PC9_2_pl * MAb_PC9_2_kel +
      MAb_PCSK9_pl * MAb_PC9_2_association_rate_k * PCSK9_pl / MAb_Vd -
      MAb_PC9_2_Kd * MAb_PC9_2_pl * MAb_PC9_2_association_rate_k

    # Statin (atorvastatin parent + peripheral + active metabolite; 4 ODEs)
    d/dt(Statin_gi) <- -Statin_Ka * Statin_gi
    d/dt(Statin_pl) <- Statin_F * Statin_Ka * Statin_gi -
      Statin_pl * Statin_kel -
      Statin_pl * Statin_kmet -
      Statin_pl * Statin_pl_to_pc_rate_k +
      Statin_pc * Statin_pc_to_pl_rate_k
    d/dt(StatinM_pl) <- Statin_pl * Statin_kmet - StatinM_pl * StatinM_kel
    d/dt(Statin_pc) <- Statin_pl * Statin_pl_to_pc_rate_k - Statin_pc * Statin_pc_to_pl_rate_k

    # Ezetimibe (parent + glucuronide + enterohepatic circulation; 4 ODEs)
    d/dt(Ezet_gi) <- -Ezet_Ka * Ezet_gi + Ezet_ehc * Ezet_ehc_to_gi_rate_k
    d/dt(Ezet_pl) <- Ezet_F * Ezet_Ka * Ezet_gi * (1 - ezet_frac_gluc) -
      Ezet_pl * Ezet_kel
    d/dt(Ezet_gluc_pl) <- -Ezet_gluc_pl * Ezet_gluc_kel +
      Ezet_F * Ezet_Ka * Ezet_gi * ezet_frac_gluc
    d/dt(Ezet_ehc) <- Ezet_pl * Ezet_kel * ezet_frac_ehc -
      Ezet_ehc * Ezet_ehc_to_gi_rate_k +
      Ezet_gluc_pl * Ezet_gluc_kel * ezet_gluc_frac_ehc

    # Fibrate (2-compartment oral PK; 3 ODEs)
    d/dt(Fibrate_gi) <- -Fibrate_Ka * Fibrate_gi
    d/dt(Fibrate_pl) <- Fibrate_F * Fibrate_Ka * Fibrate_gi -
      Fibrate_pl * Fibrate_kel -
      Fibrate_pl * Fibrate_pl_to_pc_rate_k +
      Fibrate_pc * Fibrate_pc_to_pl_rate_k
    d/dt(Fibrate_pc) <- Fibrate_pl * Fibrate_pl_to_pc_rate_k -
      Fibrate_pc * Fibrate_pc_to_pl_rate_k

    # =====================================================================
    # 12. Initial conditions for the 37 endogenous states: exact untreated
    #     VP0 steady state (Table 2 baseline; not tabulated in the source).
    #     All 15 drug states initialize to 0.
    # =====================================================================
    LDLR_ic_H(0) <- 4.1769954282286
    LDLR_cs_H(0) <- 5.8244631696606
    LDL_LDLR_cs_H(0) <- 6.1575818664791
    LDL_LDLR_en_H(0) <- 0.64781124497777
    LDLR_en_H(0) <- 11.932988771619
    PC9_LDLR_cs_H(0) <- 0.051594227725659
    PC9_LDLR_en_H(0) <- 2.0887223932001
    LDL_en_H(0) <- 6.1575818664791
    PCSK9_en_H(0) <- 0.052438057414811
    PCSK9_ic_H(0) <- 7.3097419994
    LDLR_ic_P(0) <- 1.2003319274043
    LDLR_cs_P(0) <- 1.6994906190775
    LDL_LDLR_cs_P(0) <- 1.7966896370456
    LDL_LDLR_en_P(0) <- 0.088563820827007
    LDLR_en_P(0) <- 3.4823110137089
    PC9_LDLR_cs_P(0) <- 0.01505441848702
    PC9_LDLR_en_P(0) <- 0.59092750000487
    LDL_en_P(0) <- 1.7966896370456
    PCSK9_en_P(0) <- 0.033830867206482
    SREBP_ic_H(0) <- 10.489506234381
    SREBP_nu_H(0) <- 0.50616476128951
    SREBP_ic_P(0) <- 10.528181625746
    SREBP_nu_P(0) <- 0.46748936992459
    Chol_ic_H(0) <- 180251469.53995
    Chol_ic_P(0) <- 170764310.20026
    Food_gi(0) <- 23325.382177057
    Chol_gi(0) <- 9357126.0613584
    Chyl_gi(0) <- 233995.7232713
    Chyl_ly(0) <- 233995.7232713
    VLDL_pl(0) <- 961.84578574952
    LDL_pl(0) <- 5881.5906397705
    HDL_pl(0) <- 52148.135911098
    ApoA1_ic_H(0) <- 626262.62626263
    ApoA1_pl(0) <- 156302.5210084
    ApoB_ic_H(0) <- 120153.10070681
    ApoB_pl(0) <- 6115.3846669443
    PCSK9_pl(0) <- 9.0876463631476

    # =====================================================================
    # 13. Calculated lipid and PCSK9 readouts (Equations_v2.pdf, p. 16,
    #     and Figure 2A). Conc_Chol_Tot includes VLDL_pl (clipped at the
    #     right margin on p. 16 but confirmed by Figure 2A and Table 2).
    # =====================================================================
    Conc_PCSK9 <- PCSK9_pl / volume_pl
    Conc_PC9_Tot <- (PCSK9_pl + MAb_PCSK9_pl + MAb_PC9_2_pl) / volume_pl
    Conc_LDL <- 1e-6 * Chol_MW * chol_per_LDL_particle * LDL_pl / (volume_pl * 10)
    Conc_HDL <- 1e-6 * Chol_MW * chol_per_HDL_particle * HDL_pl / (volume_pl * 10)
    Conc_VLDL <- 1e-6 * Chol_MW * chol_per_VLDL_particle * VLDL_pl / (volume_pl * 10)
    Conc_Chol_Tot <- Conc_LDL + Conc_HDL + Conc_VLDL
    Conc_NonHDL <- Conc_LDL + Conc_VLDL
    Conc_ApoB <- ApoB_MW * ApoB_pl * 1e-9 / volume_pl
    Conc_ApoA1 <- ApoA1_MW * ApoA1_pl * 1e-9 / volume_pl
  })
}
