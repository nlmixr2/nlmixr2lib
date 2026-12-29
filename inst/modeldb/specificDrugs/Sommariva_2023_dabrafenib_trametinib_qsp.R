Sommariva_2023_dabrafenib_trametinib_qsp <- function() {
  description <- paste(
    "In silico (human colorectal cancer cell). QSP. Mass-action chemical reaction",
    "network (CR-CRN) of G1-S signal transduction in colorectal cancer cells",
    "(416 ODE states: 411 dynamic intracellular signaling proteins/complexes across",
    "10 pathways plus 5 drug/drug-target states; 8 constant boundary inputs; 860",
    "reactions). Simulates physiological homeostasis, partial and complete KRAS",
    "gain-of-function (GoF) mutations (via kras_gof_scale in [0, 1]), PTEN",
    "loss-of-function (LoF) mutations (via pten_lof_scale in [0, 1]), their",
    "combination, and targeted inhibition of B-Raf by dabrafenib (DBF, with",
    "optional first-order degradation kdeg_dbf) and allosteric inhibition of",
    "p-p-MEK by trametinib (TMT), singly or in concurrent/staggered combination.",
    "Deterministic mechanism model with no IIV and no residual error. Doses are",
    "initial intracellular concentrations (nM) into DBF and/or TMT.",
    sep = " "
  )
  reference <- paste(
    "Sommariva S, Berra S, Biddau G, Caviglia G, Benvenuto F, Piana M.",
    "In-silico modelling of the mitogen-activated protein kinase (MAPK) pathway",
    "in colorectal cancer: mutations and targeted therapy. Front Syst Biol.",
    "2023;3:1207898. doi:10.3389/fsysb.2023.1207898.",
    "Base 419-species / 851-reaction CR-CRN (Tortolina et al. 2015; Castagnino",
    "et al. 2016; Sommariva et al. 2021a, 2021b) and drug-addition modules taken",
    "from the authors' published GitHub deposit https://github.com/theMIDAgroup/CRC_CRN",
    "(data/CRC_CRN_nodrug_complete.mat, data/DBF/, data/DBF_deg/, data/TMT/,",
    "funcs/f_define_mutated_condition.m, funcs/f_add_drug_Raf_from_file.m, test_MAPK/).",
    sep = " "
  )
  vignette <- "Sommariva_2023_dabrafenib_trametinib_qsp"
  units <- list(time = "s", dosing = "nM", concentration = "nM")
  dosing <- c("DBF", "TMT")
  paper_specific_compartments <- c(
    "R",
    "Rl",
    "Rl2",
    "Rl2P",
    "PLCy",
    "RP_PL",
    "RP_PLP",
    "PLCyP",
    "Grb",
    "RP_G",
    "SOS",
    "RP_G_S",
    "G_S",
    "Shc",
    "RP_Sh",
    "RP_ShP",
    "ShP",
    "RP_ShP_G",
    "ShP_G",
    "RP_ShP_G_S",
    "ShP_G_S",
    "Ras_GDP",
    "Ras",
    "Ras_GTP",
    "RP_ShP_G_S_Ras_GDP",
    "RP_ShP_G_S_Ras",
    "RP_ShP_G_S_Ras_GTP",
    "RP_G_S_Ras_GDP",
    "RP_G_S_Ras",
    "RP_G_S_Ras_GTP",
    "Raf",
    "Raf_Ras_GTP",
    "Raf_star",
    "Pase1",
    "Raf_star_Pase1",
    "MEK",
    "MEK_Raf_star",
    "MEKP",
    "MEKP_Raf_star",
    "MEKPP",
    "Pase2",
    "MEKPP_Pase2",
    "MEKP_Pase2",
    "ERK",
    "ERK_MEKPP",
    "ERKP",
    "ERKP_MEKPP",
    "ERKPP",
    "Pase3",
    "ERKPP_Pase3",
    "ERKP_Pase3",
    "GAP",
    "RP_GAP",
    "RP_GAP_Ras_GTP",
    "RP_ShP_G_S_ERKPP",
    "SOSP",
    "RP_G_S_ERKPP",
    "Pase5",
    "SOSP_Pase5",
    "RP_G_GAB",
    "GAB",
    "RP_ShP_G_GAB",
    "RP_G_GABP",
    "RP_ShP_G_GABP",
    "RP_G_GABP_PK",
    "RP_ShP_G_GABP_PK",
    "RP_G_GABP_PKP",
    "RP_ShP_G_GABP_PKP",
    "RP_ShP_G_GABP_GAP",
    "RP_G_GABP_GAP",
    "RP_G_GABP_GAP_Ras_GTP",
    "RP_ShP_G_GABP_GAP_Ras_GTP",
    "RP_PK",
    "RP_PKP",
    "PKP",
    "PIP3",
    "PTEN",
    "PIP2",
    "PKP_PIP2",
    "PhoA",
    "RP_ShP_G_GABP_PhoA",
    "RP_G_GABP_PhoA",
    "RP_G_GABP_PKP_PIP2",
    "RP_ShP_G_GABP_PKP_PIP2",
    "GABP",
    "GABP_PhoA",
    "AKT",
    "AKT_PIP3",
    "GAB_PIP3",
    "GABP_PIP3",
    "RP_G_GAB_PIP3",
    "RP_ShP_G_GAB_PIP3",
    "PDK1",
    "AKT_PIP3_PDK1",
    "AKTP",
    "TAKT",
    "AKTP_TAKT",
    "GSK",
    "GSKP",
    "PhoB",
    "PKP_PhoB",
    "RP_G_GABP_PKP_PhoB",
    "RP_ShP_G_GABP_PKP_PhoB",
    "RP_PKP_PIP2",
    "GSKP_PhoC",
    "PhoC",
    "PI3K",
    "Raf_star2",
    "Raf_star_AKTP",
    "Raf_star2_Pase1",
    "AKTP_GSK",
    "APC",
    "BetaCatenin",
    "PhoE",
    "R_R",
    "Rl_R",
    "RlP_RP",
    "RP_RP",
    "RP",
    "RP_R",
    "PTP",
    "ERB",
    "R_ERB",
    "Rl_ERB",
    "RlP_ERBP",
    "RP_ERBP",
    "ERBP",
    "R_ERBP",
    "RlP",
    "RP_ERB",
    "ERBP_ERB",
    "ERBP_ERBP",
    "ERB_ERB",
    "PTP1E",
    "PTP1E_ShP",
    "PaseX",
    "PLCyP_PaseX",
    "ERBP_PL",
    "ERBP_PLP",
    "ERBP_G",
    "ERBP_G_S",
    "ERBP_Sh",
    "ERBP_ShP",
    "ERBP_ShP_G",
    "ERBP_ShP_G_S",
    "ERBP_ShP_G_S_Ras",
    "ERBP_ShP_G_S_Ras_GTP",
    "ERBP_G_S_Ras_GDP",
    "ERBP_G_S_Ras",
    "ERBP_G_S_Ras_GTP",
    "ERBP_GAP",
    "ERBP_GAP_Ras_GTP",
    "ERBP_ShP_G_S_ERKPP",
    "ERBP_G_S_ERKPP",
    "ERBP_G_GAB",
    "ERBP_ShP_G_GAB",
    "ERBP_G_GABP",
    "ERBP_ShP_G_GABP",
    "ERBP_G_GABP_PK",
    "ERBP_G_GABP_PKP",
    "ERBP_ShP_G_GABP_PK",
    "ERBP_ShP_G_GABP_PKP",
    "ERBP_ShP_G_GABP_GAP",
    "ERBP_G_GABP_GAP",
    "ERBP_G_GABP_GAP_Ras_GTP",
    "ERBP_ShP_G_GABP_GAP_Ras_GTP",
    "ERBP_PK",
    "ERBP_PKP",
    "ERBP_ShP_G_GABP_PhoA",
    "ERBP_G_GABP_PhoA",
    "ERBP_G_GABP_PKP_PIP2",
    "ERBP_ShP_G_GABP_PKP_PIP2",
    "ERBP_G_GABP_PKP_PIP3",
    "ERBP_ShP_G_GABP_PKP_PIP3",
    "ERBP_G_GAB_PIP3",
    "ERBP_ShP_G_GAB_PIP3",
    "ERBP_G_GABP_PKP_PhoB",
    "ERBP_ShP_G_GABP_PKP_PhoB",
    "ERBP_PKP_PIP2",
    "ERBP_ShP_G_S_Ras_GDP",
    "ERB3P",
    "ERB3P_PL",
    "ERB3P_PLP",
    "ERB3P_G",
    "ERB3P_G_S",
    "ERB3P_Sh",
    "ERB3P_ShP",
    "ERB3P_ShP_G",
    "ERB3P_ShP_G_S",
    "ERB3P_Sh_G_S_Ras_GDP",
    "ERB3P_Sh_G_S_Ras",
    "ERB3P_Sh_G_S_Ras_GTP",
    "ERB3P_G_S_Ras_GDP",
    "ERB3P_G_S_Ras",
    "ERB3P_G_S_Ras_GTP",
    "ERB3P_GAP",
    "ERB3P_GAP_Ras_GTP",
    "ERB3P_Sh_G_S_ERKPP",
    "ERB3P_G_S_ERKPP",
    "ERB3P_G_GAB",
    "ERB3P_ShP_G_GAB",
    "ERB3P_G_GABP",
    "ERB3P_ShP_G_GABP",
    "ERB3P_G_GABP_PK",
    "ERB3P_G_GABP_PKP",
    "ERB3P_ShP_G_GABP_PK",
    "ERB3P_ShP_G_GABP_PKP",
    "ERB3P_ShP_G_GABP_GAP",
    "ERB3P_G_GABP_GAP",
    "ERB3P_G_GABP_GAP_Ras_GTP",
    "ERB3P_ShP_G_GABP_GAP_Ras_GTP",
    "ERB3P_PK",
    "ERB3P_PKP",
    "ERB3P_ShP_G_GABP_PhoA",
    "ERB3P_G_GABP_PhoA",
    "ERB3P_G_GABP_PKP_PIP2",
    "ERB3P_ShP_G_GABP_PKP_PIP2",
    "ERB3P_G_GAB_PIP3",
    "ERB3P_ShP_G_GAB_PIP3",
    "ERB3P_G_GABP_PKP_PhoB",
    "ERB3P_ShP_G_GABP_PKP_PhoB",
    "ERB3P_PKP_PIP2",
    "ERB3",
    "R_ERB3",
    "Rl_ERB3",
    "RlP_ERB3P",
    "RP_ERB3P",
    "R_ERB3P",
    "RP_ERB3",
    "ERB3_ERB3",
    "ERB3P_ERB",
    "ERB3P_ERB3P",
    "ERB3_ERB",
    "EGF_ERB3_ERB",
    "ERB3_ERBP",
    "ERB3P_ERBP",
    "EGF_ERB3",
    "EGF_ERB3_R",
    "EGF_ERB3_RP",
    "EGF_ERB3P_RP",
    "EGF_ERB3P",
    "EGF_ERB3_ERBP",
    "EGF_ERB3P_ERBP",
    "EGF_ERB3_ERB3",
    "ERB3P_ERB3",
    "Rl_ERB3P",
    "ERBP_PKP_PhoB",
    "ERB3P_PKP_PhoB",
    "RP_PKP_PhoB",
    "Cadh",
    "BetaCatenin_Cadh",
    "BetaCatenin_Cadh_PTP",
    "Cadh_PTP",
    "BetaCatenin_Cadh_RP",
    "BetaCateninY654",
    "BetaCateninY654_Cadh_PTP",
    "BetaCatenin_Cadh_ERBP",
    "DIMTGF",
    "DIMTBRII",
    "DIMTGF_DIMTBRII",
    "DIMTBRI",
    "DIMTGF_DIMTBRII_DIMTBRI",
    "DIMTGF_DIMTBRII_DIMTBRIP",
    "PP1C",
    "SMADII",
    "DIMTGF_DIMTBRII_DIMTBRIP_SMADII",
    "TBRI",
    "TBRII",
    "SMADIIP",
    "SMADIII",
    "DIMTGF_DIMTBRII_DIMTBRIP_SMADIII",
    "SMADIIIP",
    "TAK",
    "DIMTGF_DIMTBRII_DIMTBRIP_TAK",
    "TAKP",
    "NLK",
    "NLKP",
    "TCFLEF",
    "NLKP_TCFLEF",
    "TCFLEFP",
    "Pase8",
    "TCFLEFP_Pase8",
    "Pase9",
    "TAKP_Pase9",
    "NLKP_Pase10",
    "Pase10",
    "SMAD4",
    "SMADIIP_SMAD4",
    "SMADIIIP_SMAD4",
    "PP1A",
    "TCFLEF_BetaCatenin",
    "TFBS",
    "SMADIIIP_PP1A",
    "SMADIIP_PP1A",
    "TCFLEF_BetaCateninY654",
    "TCFLEF_BetaCateninY654_TFBS",
    "TCFLEF_BetaCatenin_TFBS",
    "DIMTBRIP",
    "DIMTBRIP_PP1C",
    "SMADIIP_SMAD4_TFBSI",
    "SMADIIIP_SMAD4_TFBSI",
    "Ras_GTP_PK",
    "Ras_GTP_PKP",
    "Ras_GTP_PKP_PIP2",
    "Ras_GTP_PKP_PhoB",
    "AP1",
    "ERKPP_AP1",
    "AP1P",
    "Pase12",
    "AP1P_Pase12",
    "TFBSII",
    "AP1_TFBSII",
    "AP1P_TFBSII",
    "FRZ",
    "WNT_FRZ",
    "LRP6",
    "WNT_FRZ_LRP6",
    "DVL",
    "WNT_FRZ_LRP6_DVL",
    "AXN",
    "AXN_GSK",
    "AXNP_GSK",
    "AXNP_GSK_APC",
    "AXNP_GSK_APCP",
    "WNT_FRZ_LRP6_DVL_GSK",
    "WNT_FRZ_LRP6P_DVL_GSK",
    "WNT_FRZ_LRP6P_DVL_GSK_AXN",
    "AXNP_GSK_APCP_BetaCatenin",
    "BetaCateninP",
    "WNT_FRZ_LRP6P_DVL_GSK_PhoE",
    "AXNP_GSK_PhoE",
    "BetaCateninP_PhoE",
    "AXNP",
    "AXNP_PhoE",
    "APCP",
    "APCP_PhoE",
    "PIP2_PLCyP",
    "IP3",
    "DAG",
    "PKC",
    "DAG_PKC",
    "WNT_FRZ_LRP6_TAK",
    "TAB",
    "TAKP_TAB",
    "TAKP_TAB_NLK",
    "GROUCHO",
    "GROUCHO_TCFLEF",
    "GROUCHO_TCFLEF_TFBS",
    "APC_BetaCatenin",
    "TFBSI",
    "SMAD4_TCFLEF",
    "SMAD4_TCFLEF_TFBS",
    "DAG_PKC_Raf",
    "AXNP_GSK_BetaCatenin",
    "G_S_ERKPP",
    "MDM2",
    "AKTP_MDM2",
    "MDM2P",
    "TP53",
    "MDM2P_TP53",
    "TP53U",
    "Pho13",
    "TFBSIV",
    "TP53_TFBSIV",
    "RP_ShP_G_GABP_ERKPP",
    "RP_G_GABP_ERKPP",
    "ERBP_ShP_G_GABP_ERKPP",
    "ERBP_G_GABP_ERKPP",
    "ERB3P_G_GABP_ERKPP",
    "ERB3P_ShP_G_GABP_ERKPP",
    "GABP_ERKPP",
    "GABPP",
    "GABPP_PhoA",
    "MDM2P_Pho13",
    "ARF",
    "ARF_MDM2",
    "CYCLIND1",
    "CDK4",
    "CYCLIND1_CDK4",
    "CYCLINE",
    "CDK2",
    "CYCLINE_CDK2",
    "RB",
    "CYCLIND1_CDK4_RB",
    "RBP",
    "E2F",
    "DP1",
    "E2F_DP1",
    "E2F_DP1_RB",
    "CYCLINE_CDK2_RBP",
    "RBPP",
    "Pho14",
    "RBPP_Pho14",
    "RBP_Pho14",
    "TFBSV",
    "E2F_DP1_RB_TFBSV",
    "E2F_DP1_TFBSV",
    "P16",
    "CYCLIND1_CDK4_P16",
    "Pho16",
    "CDC25C",
    "CDC25C_ERKPP",
    "CDC25CP",
    "CDC25CP_Pho16",
    "CDC25CP_ERB3P",
    "CDC25CP_ERB3P_ERB3P",
    "CDC25CP_ERBP",
    "CDC25CP_ERBP_ERBP",
    "CDC25CP_RP",
    "CDC25CP_RP_RP",
    "PIP3_PTEN",
    "DBF",
    "DBF_Raf",
    "TMT",
    "TMT_MEKPP",
    "TMT_ERK_MEKPP"
  )
  paper_specific_parameters <- c(
    "c100",
    "c101",
    "c102f",
    "c102r",
    "c103f",
    "c103r",
    "c104",
    "c105",
    "c10f",
    "c10r",
    "c110f",
    "c110r",
    "c111f",
    "c111r",
    "c112f",
    "c112r",
    "c113",
    "c114f",
    "c114r",
    "c115f",
    "c115r",
    "c116f",
    "c116r",
    "c117f",
    "c117r",
    "c119f",
    "c119r",
    "c11f",
    "c11r",
    "c120",
    "c123",
    "c124f",
    "c124r",
    "c129f",
    "c129r",
    "c12f",
    "c12r",
    "c130",
    "c135f",
    "c135r",
    "c136",
    "c137f",
    "c137r",
    "c138",
    "c139f",
    "c139r",
    "c13f",
    "c13r",
    "c140",
    "c143f",
    "c143r",
    "c146f",
    "c146r",
    "c147f",
    "c148f",
    "c148r",
    "c149f",
    "c149r",
    "c14f",
    "c14r",
    "k_rp_sh_rp_shp",
    "c150",
    "c151f",
    "c151r",
    "c152",
    "c156f",
    "c156r",
    "c157f",
    "c157r",
    "c158",
    "c159f",
    "c159r",
    "c160",
    "c16f",
    "c16r",
    "c170f",
    "c170r",
    "c171",
    "c17f",
    "c17r",
    "c181f",
    "c181r",
    "c182f",
    "c182r",
    "c183f",
    "c183r",
    "c184f",
    "c185f",
    "c185r",
    "c186f",
    "c187f",
    "c187r",
    "c189f",
    "c189r",
    "c18f",
    "c18r",
    "c190f",
    "c190r",
    "c191f",
    "c192f",
    "c192r",
    "c193f",
    "c194f",
    "c194r",
    "c195f",
    "c195r",
    "c196f",
    "c197f",
    "c197r",
    "c198f",
    "c198r",
    "c199f",
    "c199r",
    "c19f",
    "c19r",
    "c1f",
    "c1r",
    "c200f",
    "c200r",
    "c201f",
    "c202f",
    "c202r",
    "c203f",
    "c203r",
    "c204f",
    "c205f",
    "c205r",
    "c206f",
    "c207f",
    "c207f_n",
    "c207r",
    "c208f",
    "c208f_n",
    "c208r",
    "c209f",
    "c209r",
    "c20f",
    "c20r",
    "c210f",
    "c210r",
    "c211f",
    "c211r",
    "c212f",
    "c213f",
    "c213r",
    "c214f",
    "c214r",
    "c215f",
    "c215r",
    "c216f",
    "c217f",
    "c217r",
    "c218f",
    "c218r",
    "c219f",
    "c21f",
    "c21r",
    "c220f",
    "c220r",
    "c221f",
    "c221r",
    "c223f",
    "c223r",
    "c224f",
    "c224r",
    "c226f",
    "c227f",
    "c227r",
    "c227r_n",
    "c228f",
    "c229f",
    "c229r",
    "c22f",
    "c22r",
    "c230f",
    "c230r",
    "c232f",
    "c232r",
    "c233f",
    "c233r",
    "c234f",
    "c234r",
    "c235f",
    "c235r",
    "c236f",
    "c237f",
    "c237r",
    "c238f",
    "c238r",
    "c239f",
    "c239r",
    "c240f",
    "c240r",
    "c241f",
    "c242f",
    "c242r",
    "c243f",
    "c243r",
    "c244f",
    "c244r",
    "c245f",
    "c246f",
    "c246r",
    "c247f",
    "c247r",
    "c248f",
    "c248r",
    "c24f",
    "c24r",
    "c252f",
    "c252r",
    "c253f",
    "c253r",
    "c254f",
    "c254r",
    "c255f",
    "c256f",
    "c256r",
    "c257f",
    "c258f",
    "c258r",
    "c259f",
    "c259r",
    "c25f",
    "c25r",
    "c260f",
    "c261f",
    "c261r",
    "c262f",
    "c262r",
    "c263f",
    "c264f",
    "c264r",
    "c265f",
    "c266f",
    "c266r",
    "c267f",
    "c268f",
    "c269f",
    "c269r",
    "c26f",
    "c26r",
    "c270f",
    "c270r",
    "c271f",
    "c271r",
    "c272f",
    "c272r",
    "c273f",
    "c274f",
    "c274r",
    "c275f",
    "c276f",
    "c276r",
    "c277f",
    "c277r",
    "c278f",
    "c27f",
    "c27r",
    "c28",
    "c29f",
    "c29r",
    "c2f",
    "c2r",
    "c30f",
    "c30r",
    "c31f",
    "c31r",
    "c32f",
    "c32r",
    "c33f",
    "c33r",
    "c34f",
    "c34r",
    "c35f",
    "c35r",
    "c36f",
    "c36r",
    "c37f",
    "c37r",
    "c38f",
    "c38r",
    "c39f",
    "c39r",
    "c3f",
    "c40f",
    "c41f",
    "c41r",
    "c42",
    "c43f",
    "c43r",
    "c44",
    "c45f",
    "c45r",
    "c46",
    "c47f",
    "c47r",
    "c48",
    "c480f",
    "c480r",
    "c481f",
    "c481r",
    "c482f",
    "c482r",
    "c483",
    "c486f",
    "c486r",
    "c487f",
    "c487r",
    "c488f",
    "c488r",
    "c489",
    "c490f",
    "c490r",
    "c491",
    "c492f",
    "c492r",
    "c493",
    "c496f",
    "c496r",
    "c497",
    "c498f",
    "c498r",
    "c499",
    "c49f",
    "c49r",
    "c500f",
    "c500r",
    "c501",
    "c502f",
    "c502r",
    "c503",
    "c504f",
    "c504r",
    "c505f",
    "c505r",
    "c510f",
    "c510r",
    "c511f",
    "c511r",
    "c512",
    "c513f",
    "c514",
    "c514r",
    "c515f",
    "c515r",
    "c516f",
    "c516r",
    "c517f",
    "c517r",
    "c518f",
    "c518r",
    "c519f",
    "c519r",
    "c51f",
    "c51r",
    "c52",
    "c520",
    "c521f",
    "c521r",
    "c522f",
    "c522r",
    "c523f",
    "c523r",
    "c524",
    "c525f",
    "c525r",
    "c526f",
    "c526r",
    "c527",
    "c528",
    "c529",
    "c530f",
    "c530r",
    "c531",
    "c532f",
    "c532r",
    "c533f",
    "c533r",
    "c534f",
    "c534r",
    "c535f",
    "c535r",
    "c536f",
    "c536r",
    "c537f",
    "c537r",
    "c538",
    "c539f",
    "c539r",
    "c53f",
    "c53r",
    "c54",
    "c540",
    "c541f",
    "c541r",
    "c542",
    "c543f",
    "c543r",
    "c544f",
    "c544r",
    "c545",
    "c546",
    "c547",
    "c548f",
    "c548r",
    "c549",
    "c550f",
    "c550r",
    "c551",
    "c552f",
    "c552r",
    "c553",
    "c554f",
    "c554r",
    "c555f",
    "c555r",
    "c556",
    "c557f",
    "c557r",
    "c558f",
    "c558r",
    "c559",
    "c55f",
    "c55r",
    "c56",
    "c560",
    "c561f",
    "c561r",
    "c562",
    "c563f",
    "c563r",
    "c565",
    "c566",
    "c567f",
    "c567r",
    "c568",
    "c569f",
    "c569r",
    "c570",
    "c571f",
    "c571r",
    "c572f",
    "c572r",
    "c573",
    "c578f",
    "c578r",
    "c579f",
    "c579r",
    "c57f",
    "c57r",
    "c58",
    "c581f",
    "c581r",
    "c582f",
    "c582r",
    "c583f",
    "c583r",
    "c584",
    "c587",
    "c591",
    "c593f",
    "c593r",
    "c594",
    "c596f",
    "c596r",
    "c597",
    "c598f",
    "c598r",
    "c599",
    "c59f",
    "c59r",
    "c5f",
    "c5r",
    "c600f",
    "c600r",
    "c601",
    "c601u",
    "c602",
    "c603f",
    "c603r",
    "c604",
    "c605f",
    "c605r",
    "c606f",
    "c606r",
    "c607",
    "c608f",
    "c608r",
    "c609",
    "c60f",
    "c60r",
    "c61",
    "c610f",
    "c610r",
    "c611",
    "c612f",
    "c612r",
    "c613",
    "c614f",
    "c614r",
    "c615",
    "c616f",
    "c616r",
    "c617",
    "c618f",
    "c618r",
    "c619f",
    "c619r",
    "c620",
    "c621",
    "c622f",
    "c622r",
    "c623f",
    "c623r",
    "c624f",
    "c624r",
    "c625f",
    "c625r",
    "c626f",
    "c626r",
    "c627f",
    "c627r",
    "c628",
    "c629f",
    "c629r",
    "c630",
    "c631f",
    "c631r",
    "c632",
    "c633f",
    "c633r",
    "c634",
    "c635f",
    "c635r",
    "c636f",
    "c636r",
    "c637f",
    "c637r",
    "c642f",
    "c642r",
    "c643",
    "c644f",
    "c644r",
    "c645",
    "c6f",
    "c70f",
    "c70r",
    "c71",
    "c72f",
    "c72r",
    "c73",
    "c74f",
    "c74r",
    "c75",
    "c76f",
    "c76r",
    "c77f",
    "c77r",
    "c78",
    "c79",
    "c7f",
    "c7r",
    "c80f",
    "c80r",
    "c81f",
    "c81r",
    "c82",
    "c83",
    "c84f",
    "c84r",
    "c85f",
    "c85r",
    "c86f",
    "c86r",
    "c87",
    "c88f",
    "c88r",
    "c89",
    "c90f",
    "c90r",
    "c91",
    "c92f",
    "c92r",
    "c93f",
    "c93r",
    "c94",
    "c95f",
    "c95r",
    "c96",
    "c98f",
    "c98r",
    "c99f",
    "c99r",
    "c_a_185f",
    "c_a_185r",
    "c_a_186f",
    "c_a_187f",
    "c_a_187r",
    "c_a_190f",
    "c_a_190r",
    "c_a_191f",
    "c_a_191r",
    "c_a_192f",
    "c_a_192r",
    "c_a_194f",
    "c_a_194r",
    "c_a_195",
    "c_a_196f",
    "c_a_196r",
    "c_a_197f",
    "c_a_197r",
    "c_a_198f",
    "c_a_198r",
    "c_a_199f",
    "c_a_199r",
    "c_a_200f",
    "c_a_200r",
    "c_a_205f",
    "c_a_205r",
    "c_a_209f",
    "c_a_209r",
    "c_a_210f",
    "c_a_210r",
    "c_a_211f",
    "c_a_211r",
    "c_a_212f",
    "c_a_212r",
    "c_a_213f",
    "c_a_213r",
    "c_a_214f",
    "c_a_214r",
    "c_a_215f",
    "c_a_215r",
    "c_a_216f",
    "c_a_216r",
    "c_a_217f",
    "c_a_217r",
    "c_a_218f",
    "c_a_218r",
    "c_a_239f",
    "c_a_239r",
    "c_a_240f",
    "c_a_240r",
    "c_a_241",
    "c_a_250f",
    "c_a_250r",
    "c_a_251",
    "c_a_252f",
    "c_a_252r",
    "c_a_253",
    "c_a_256f",
    "c_a_256r",
    "c_a_257f",
    "c_a_257r",
    "c_a_258",
    "c_a_259",
    "c_a_260f",
    "c_a_260r",
    "c_a_261f",
    "c_a_261r",
    "c_a_262",
    "c_a_263",
    "c_a_264f",
    "c_a_264r",
    "c_a_265f",
    "c_a_265r",
    "c_a_266f",
    "c_a_266r",
    "c_a_267",
    "c_a_268f",
    "c_a_268r",
    "c_a_269",
    "c_a_270f",
    "c_a_270r",
    "c_a_271f",
    "c_a_272f",
    "c_a_272r",
    "c_a_278f",
    "c_a_278r",
    "c_a_279f",
    "c_a_279r",
    "c_a_280",
    "c_a_281",
    "c_a_282f",
    "c_a_282r",
    "c_a_283f",
    "c_a_283r",
    "c_a_284",
    "c_a_285",
    "c_a_288f",
    "c_a_288r",
    "c_a_289f",
    "c_a_289r",
    "c_a_290f",
    "c_a_290r",
    "c_a_291f",
    "c_a_291r",
    "c_a_297f",
    "c_a_297r",
    "c_a_299f",
    "c_a_299r",
    "c_a_300",
    "c_a_317f",
    "c_a_317r",
    "c_a_318",
    "c_a_319f",
    "c_a_319r",
    "c_a_320",
    "c_a_323f",
    "c_a_323r",
    "c_a_326f",
    "c_a_326r",
    "c_a_327f",
    "c_a_328f",
    "c_a_328r",
    "c_a_329f",
    "c_a_329r",
    "c_a_330",
    "c_a_336f",
    "c_a_336r",
    "c_b_185f",
    "c_b_185r",
    "c_b_186f",
    "c_b_187f",
    "c_b_187r",
    "c_b_190f",
    "c_b_190r",
    "c_b_191f",
    "c_b_191r",
    "c_b_192f",
    "c_b_192r",
    "c_b_194f",
    "c_b_194r",
    "c_b_195f",
    "c_b_196f",
    "c_b_196r",
    "c_b_197f",
    "c_b_197r",
    "c_b_198f",
    "c_b_198r",
    "c_b_199f",
    "c_b_199r",
    "c_b_200f",
    "c_b_200r",
    "c_b_205f",
    "c_b_205r",
    "c_b_209f",
    "c_b_209r",
    "c_b_210f",
    "c_b_210r",
    "c_b_211f",
    "c_b_211r",
    "c_b_212f",
    "c_b_212r",
    "c_b_213f",
    "c_b_213r",
    "c_b_214f",
    "c_b_214r",
    "c_b_215f",
    "c_b_215r",
    "c_b_216f",
    "c_b_216r",
    "c_b_217f",
    "c_b_217r",
    "c_b_218f",
    "c_b_218r",
    "c_b_239f",
    "c_b_239r",
    "c_b_240f",
    "c_b_240r",
    "c_b_241",
    "c_b_250f",
    "c_b_250r",
    "c_b_251",
    "c_b_252f",
    "c_b_252r",
    "c_b_253",
    "c_b_256f",
    "c_b_256r",
    "c_b_257f",
    "c_b_257r",
    "c_b_258",
    "c_b_259",
    "c_b_260f",
    "c_b_260r",
    "c_b_261f",
    "c_b_261r",
    "c_b_262",
    "c_b_263",
    "c_b_264f",
    "c_b_264r",
    "c_b_265f",
    "c_b_265r",
    "c_b_266f",
    "c_b_266r",
    "c_b_267f",
    "c_b_268f",
    "c_b_268r",
    "c_b_269",
    "c_b_270f",
    "c_b_270r",
    "c_b_271f",
    "c_b_272f",
    "c_b_272r",
    "c_b_278f",
    "c_b_278r",
    "c_b_279f",
    "c_b_279r",
    "c_b_280",
    "c_b_281",
    "c_b_282f",
    "c_b_282r",
    "c_b_283f",
    "c_b_283r",
    "c_b_284",
    "c_b_285",
    "c_b_290f",
    "c_b_290r",
    "c_b_291f",
    "c_b_291r",
    "c_b_297f",
    "c_b_297r",
    "c_b_299f",
    "c_b_299r",
    "c_b_300",
    "c_b_317f",
    "c_b_317r",
    "c_b_318",
    "c_b_319f",
    "c_b_319r",
    "c_b_320",
    "c_b_323f",
    "c_b_323r",
    "c_b_326f",
    "c_b_326r",
    "c_b_327f",
    "c_b_328f",
    "c_b_328r",
    "c_b_329f",
    "c_b_329r",
    "c_b_330",
    "c_b_336f",
    "c_b_336r",
    "cbcy_deg",
    "init_akt",
    "init_ap1",
    "init_apc",
    "init_arf",
    "init_axn",
    "init_beta_catenin_generator",
    "init_cadh",
    "init_cdc25c",
    "init_cdk2",
    "init_cdk4",
    "init_cyclind1",
    "init_cycline",
    "init_dp1",
    "init_dvl",
    "init_e2f",
    "init_egf",
    "init_erb",
    "init_erb3",
    "init_erk",
    "init_frz",
    "init_gab",
    "init_gap",
    "init_gdp",
    "init_grb",
    "init_groucho",
    "init_gsk",
    "init_gtp",
    "init_lrp6",
    "init_mdm2",
    "init_mek",
    "init_nlk",
    "init_p16",
    "init_pase1",
    "init_pase10",
    "init_pase12",
    "init_pase2",
    "init_pase3",
    "init_pase5",
    "init_pase8",
    "init_pase9",
    "init_pasex",
    "init_pdk1",
    "init_pho13",
    "init_pho14",
    "init_pho16",
    "init_phoa",
    "init_phob",
    "init_phoc",
    "init_phoe",
    "init_pi3k",
    "init_pip2_generator",
    "init_pkc",
    "init_plcy",
    "init_pp1a",
    "init_pp1c",
    "init_pten",
    "init_ptp",
    "init_ptp1e",
    "init_r",
    "init_raf",
    "init_ras",
    "init_rb",
    "init_shc",
    "init_smad4",
    "init_smadii",
    "init_smadiii",
    "init_sos",
    "init_tab",
    "init_tak",
    "init_takt",
    "init_tbri",
    "init_tbrii",
    "init_tcflef",
    "init_tfbs",
    "init_tfbsi",
    "init_tfbsii",
    "init_tfbsiv",
    "init_tfbsv",
    "init_tgf",
    "init_tp53_generator",
    "init_wnt",
    "kb_erk_tmt_mekpp",
    "kb_tmt_erk_mekpp",
    "kb_tmt_mekpp",
    "kdf",
    "koff_braf",
    "kf_erk_tmt_mekpp",
    "kf_erkpp_ap1_528",
    "kf_rasgtppkp_phob_528",
    "kf_tmt_erk_mekpp",
    "kf_tmt_mekpp",
    "kr_erkpp_ap1_528",
    "kr_rasgtppkp_phob_528",
    "kras_gof_scale",
    "pten_lof_scale",
    "tp53_deg"
  )

  covariateData <- list()
  compartmentData <- list(
    R = list(analyte = "epidermal growth factor receptor (EGFR)", units = "nM", specimen = "tumor", verified = TRUE),
    Rl = list(analyte = "CR-CRN intracellular signaling species Rl", units = "nM", specimen = "tumor", verified = TRUE),
    Rl2 = list(
      analyte = "CR-CRN intracellular signaling species Rl2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Rl2P = list(
      analyte = "CR-CRN intracellular signaling species Rl2P",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PLCy = list(
      analyte = "CR-CRN intracellular signaling species PLCy",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_PL = list(
      analyte = "CR-CRN intracellular signaling species RP_PL",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_PLP = list(
      analyte = "CR-CRN intracellular signaling species RP_PLP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PLCyP = list(
      analyte = "CR-CRN intracellular signaling species PLCyP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Grb = list(
      analyte = "CR-CRN intracellular signaling species Grb",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G = list(
      analyte = "CR-CRN intracellular signaling species RP_G",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    SOS = list(
      analyte = "CR-CRN intracellular signaling species SOS",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_S = list(
      analyte = "CR-CRN intracellular signaling species RP_G_S",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    G_S = list(
      analyte = "CR-CRN intracellular signaling species G_S",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Shc = list(
      analyte = "CR-CRN intracellular signaling species Shc",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_Sh = list(
      analyte = "CR-CRN intracellular signaling species RP_Sh",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ShP = list(
      analyte = "CR-CRN intracellular signaling species ShP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ShP_G = list(
      analyte = "CR-CRN intracellular signaling species ShP_G",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G_S = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_S",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ShP_G_S = list(
      analyte = "CR-CRN intracellular signaling species ShP_G_S",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Ras_GDP = list(analyte = "inactive GDP-bound K-Ras", units = "nM", specimen = "tumor", verified = TRUE),
    Ras = list(analyte = "free K-Ras protein", units = "nM", specimen = "tumor", verified = TRUE),
    Ras_GTP = list(analyte = "active GTP-bound K-Ras", units = "nM", specimen = "tumor", verified = TRUE),
    RP_ShP_G_S_Ras_GDP = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_S_Ras_GDP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G_S_Ras = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_S_Ras",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G_S_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_S_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_S_Ras_GDP = list(
      analyte = "CR-CRN intracellular signaling species RP_G_S_Ras_GDP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_S_Ras = list(
      analyte = "CR-CRN intracellular signaling species RP_G_S_Ras",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_S_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species RP_G_S_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Raf = list(analyte = "inactive B-Raf kinase", units = "nM", specimen = "tumor", verified = TRUE),
    Raf_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species Raf_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Raf_star = list(
      analyte = "active phosphorylated B-Raf (p-B-Raf; Raf* in MATLAB code)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Pase1 = list(analyte = "B-Raf phosphatase (Pase1)", units = "nM", specimen = "tumor", verified = TRUE),
    Raf_star_Pase1 = list(
      analyte = "CR-CRN intracellular signaling species Raf*_Pase1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    MEK = list(analyte = "inactive MEK kinase", units = "nM", specimen = "tumor", verified = TRUE),
    MEK_Raf_star = list(
      analyte = "CR-CRN intracellular signaling species MEK_Raf*",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    MEKP = list(analyte = "singly phosphorylated MEK (p-MEK)", units = "nM", specimen = "tumor", verified = TRUE),
    MEKP_Raf_star = list(
      analyte = "CR-CRN intracellular signaling species MEKP_Raf*",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    MEKPP = list(
      analyte = "doubly phosphorylated active MEK (p-p-MEK)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Pase2 = list(analyte = "MEK phosphatase (Pase2)", units = "nM", specimen = "tumor", verified = TRUE),
    MEKPP_Pase2 = list(
      analyte = "CR-CRN intracellular signaling species MEKPP_Pase2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    MEKP_Pase2 = list(
      analyte = "CR-CRN intracellular signaling species MEKP_Pase2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERK = list(analyte = "inactive ERK kinase", units = "nM", specimen = "tumor", verified = TRUE),
    ERK_MEKPP = list(analyte = "ERK complex with active p-p-MEK", units = "nM", specimen = "tumor", verified = TRUE),
    ERKP = list(analyte = "singly phosphorylated ERK (p-ERK)", units = "nM", specimen = "tumor", verified = TRUE),
    ERKP_MEKPP = list(
      analyte = "CR-CRN intracellular signaling species ERKP_MEKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERKPP = list(
      analyte = "doubly phosphorylated active ERK (p-p-ERK)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Pase3 = list(analyte = "ERK phosphatase (Pase3)", units = "nM", specimen = "tumor", verified = TRUE),
    ERKPP_Pase3 = list(
      analyte = "active p-p-ERK complex with Pase3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERKP_Pase3 = list(
      analyte = "CR-CRN intracellular signaling species ERKP_Pase3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    GAP = list(
      analyte = "CR-CRN intracellular signaling species GAP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_GAP = list(
      analyte = "CR-CRN intracellular signaling species RP_GAP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_GAP_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species RP_GAP_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G_S_ERKPP = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_S_ERKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    SOSP = list(
      analyte = "CR-CRN intracellular signaling species SOSP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_S_ERKPP = list(
      analyte = "CR-CRN intracellular signaling species RP_G_S_ERKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Pase5 = list(
      analyte = "CR-CRN intracellular signaling species Pase5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    SOSP_Pase5 = list(
      analyte = "CR-CRN intracellular signaling species SOSP_Pase5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_GAB = list(
      analyte = "CR-CRN intracellular signaling species RP_G_GAB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    GAB = list(
      analyte = "CR-CRN intracellular signaling species GAB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G_GAB = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_GAB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_GABP = list(
      analyte = "CR-CRN intracellular signaling species RP_G_GABP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G_GABP = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_GABP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_GABP_PK = list(
      analyte = "CR-CRN intracellular signaling species RP_G_GABP_PK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G_GABP_PK = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_GABP_PK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_GABP_PKP = list(
      analyte = "CR-CRN intracellular signaling species RP_G_GABP_PKP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G_GABP_PKP = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_GABP_PKP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G_GABP_GAP = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_GABP_GAP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_GABP_GAP = list(
      analyte = "CR-CRN intracellular signaling species RP_G_GABP_GAP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_GABP_GAP_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species RP_G_GABP_GAP_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G_GABP_GAP_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_GABP_GAP_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_PK = list(
      analyte = "CR-CRN intracellular signaling species RP_PK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_PKP = list(
      analyte = "CR-CRN intracellular signaling species RP_PKP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PKP = list(
      analyte = "CR-CRN intracellular signaling species PKP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PIP3 = list(
      analyte = "CR-CRN intracellular signaling species PIP3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PTEN = list(analyte = "PTEN dual protein/lipid phosphatase", units = "nM", specimen = "tumor", verified = TRUE),
    PIP2 = list(
      analyte = "CR-CRN intracellular signaling species PIP2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PKP_PIP2 = list(
      analyte = "CR-CRN intracellular signaling species PKP_PIP2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PhoA = list(
      analyte = "CR-CRN intracellular signaling species PhoA",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G_GABP_PhoA = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_GABP_PhoA",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_GABP_PhoA = list(
      analyte = "CR-CRN intracellular signaling species RP_G_GABP_PhoA",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_GABP_PKP_PIP2 = list(
      analyte = "CR-CRN intracellular signaling species RP_G_GABP_PKP_PIP2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G_GABP_PKP_PIP2 = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_GABP_PKP_PIP2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    GABP = list(
      analyte = "CR-CRN intracellular signaling species GABP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    GABP_PhoA = list(
      analyte = "CR-CRN intracellular signaling species GABP_PhoA",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AKT = list(analyte = "AKT serine/threonine kinase", units = "nM", specimen = "tumor", verified = TRUE),
    AKT_PIP3 = list(
      analyte = "CR-CRN intracellular signaling species AKT_PIP3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    GAB_PIP3 = list(
      analyte = "CR-CRN intracellular signaling species GAB_PIP3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    GABP_PIP3 = list(
      analyte = "CR-CRN intracellular signaling species GABP_PIP3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_GAB_PIP3 = list(
      analyte = "CR-CRN intracellular signaling species RP_G_GAB_PIP3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G_GAB_PIP3 = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_GAB_PIP3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PDK1 = list(
      analyte = "CR-CRN intracellular signaling species PDK1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AKT_PIP3_PDK1 = list(
      analyte = "CR-CRN intracellular signaling species AKT_PIP3_PDK1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AKTP = list(
      analyte = "CR-CRN intracellular signaling species AKTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TAKT = list(
      analyte = "CR-CRN intracellular signaling species TAKT",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AKTP_TAKT = list(
      analyte = "CR-CRN intracellular signaling species AKTP_TAKT",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    GSK = list(
      analyte = "CR-CRN intracellular signaling species GSK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    GSKP = list(
      analyte = "CR-CRN intracellular signaling species GSKP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PhoB = list(
      analyte = "CR-CRN intracellular signaling species PhoB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PKP_PhoB = list(
      analyte = "CR-CRN intracellular signaling species PKP_PhoB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_GABP_PKP_PhoB = list(
      analyte = "CR-CRN intracellular signaling species RP_G_GABP_PKP_PhoB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G_GABP_PKP_PhoB = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_GABP_PKP_PhoB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_PKP_PIP2 = list(
      analyte = "CR-CRN intracellular signaling species RP_PKP_PIP2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    GSKP_PhoC = list(
      analyte = "CR-CRN intracellular signaling species GSKP_PhoC",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PhoC = list(
      analyte = "CR-CRN intracellular signaling species PhoC",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PI3K = list(analyte = "phosphoinositide 3-kinase (PI3K)", units = "nM", specimen = "tumor", verified = TRUE),
    Raf_star2 = list(
      analyte = "doubly modified B-Raf (Raf** in MATLAB code)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Raf_star_AKTP = list(
      analyte = "CR-CRN intracellular signaling species Raf*_AKTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Raf_star2_Pase1 = list(
      analyte = "CR-CRN intracellular signaling species Raf**_Pase1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AKTP_GSK = list(
      analyte = "CR-CRN intracellular signaling species AKTP_GSK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    APC = list(analyte = "adenomatous polyposis coli (APC) protein", units = "nM", specimen = "tumor", verified = TRUE),
    BetaCatenin = list(
      analyte = "CR-CRN intracellular signaling species BetaCatenin",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PhoE = list(
      analyte = "CR-CRN intracellular signaling species PhoE",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    R_R = list(
      analyte = "CR-CRN intracellular signaling species R_R",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Rl_R = list(
      analyte = "CR-CRN intracellular signaling species Rl_R",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RlP_RP = list(
      analyte = "CR-CRN intracellular signaling species RlP_RP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_RP = list(
      analyte = "CR-CRN intracellular signaling species RP_RP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP = list(analyte = "CR-CRN intracellular signaling species RP", units = "nM", specimen = "tumor", verified = TRUE),
    RP_R = list(
      analyte = "CR-CRN intracellular signaling species RP_R",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PTP = list(
      analyte = "CR-CRN intracellular signaling species PTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB = list(
      analyte = "CR-CRN intracellular signaling species ERB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    R_ERB = list(
      analyte = "CR-CRN intracellular signaling species R_ERB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Rl_ERB = list(
      analyte = "CR-CRN intracellular signaling species Rl_ERB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RlP_ERBP = list(
      analyte = "CR-CRN intracellular signaling species RlP_ERBP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ERBP = list(
      analyte = "CR-CRN intracellular signaling species RP_ERBP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP = list(
      analyte = "CR-CRN intracellular signaling species ERBP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    R_ERBP = list(
      analyte = "CR-CRN intracellular signaling species R_ERBP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RlP = list(
      analyte = "CR-CRN intracellular signaling species RlP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ERB = list(
      analyte = "CR-CRN intracellular signaling species RP_ERB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ERB = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ERB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ERBP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ERBP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB_ERB = list(
      analyte = "CR-CRN intracellular signaling species ERB_ERB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PTP1E = list(
      analyte = "CR-CRN intracellular signaling species PTP1E",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PTP1E_ShP = list(
      analyte = "CR-CRN intracellular signaling species PTP1E_ShP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PaseX = list(
      analyte = "CR-CRN intracellular signaling species PaseX",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PLCyP_PaseX = list(
      analyte = "CR-CRN intracellular signaling species PLCyP_PaseX",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_PL = list(
      analyte = "CR-CRN intracellular signaling species ERBP_PL",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_PLP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_PLP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_S = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_S",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_Sh = list(
      analyte = "CR-CRN intracellular signaling species ERBP_Sh",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_S = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_S",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_S_Ras = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_S_Ras",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_S_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_S_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_S_Ras_GDP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_S_Ras_GDP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_S_Ras = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_S_Ras",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_S_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_S_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_GAP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_GAP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_GAP_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_GAP_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_S_ERKPP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_S_ERKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_S_ERKPP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_S_ERKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_GAB = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_GAB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_GAB = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_GAB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_GABP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_GABP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_GABP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_GABP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_GABP_PK = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_GABP_PK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_GABP_PKP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_GABP_PKP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_GABP_PK = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_GABP_PK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_GABP_PKP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_GABP_PKP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_GABP_GAP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_GABP_GAP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_GABP_GAP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_GABP_GAP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_GABP_GAP_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_GABP_GAP_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_GABP_GAP_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_GABP_GAP_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_PK = list(
      analyte = "CR-CRN intracellular signaling species ERBP_PK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_PKP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_PKP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_GABP_PhoA = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_GABP_PhoA",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_GABP_PhoA = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_GABP_PhoA",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_GABP_PKP_PIP2 = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_GABP_PKP_PIP2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_GABP_PKP_PIP2 = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_GABP_PKP_PIP2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_GABP_PKP_PIP3 = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_GABP_PKP_PIP3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_GABP_PKP_PIP3 = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_GABP_PKP_PIP3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_GAB_PIP3 = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_GAB_PIP3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_GAB_PIP3 = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_GAB_PIP3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_GABP_PKP_PhoB = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_GABP_PKP_PhoB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_GABP_PKP_PhoB = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_GABP_PKP_PhoB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_PKP_PIP2 = list(
      analyte = "CR-CRN intracellular signaling species ERBP_PKP_PIP2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_S_Ras_GDP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_S_Ras_GDP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P = list(
      analyte = "CR-CRN intracellular signaling species ERB3P",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_PL = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_PL",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_PLP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_PLP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_S = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_S",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_Sh = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_Sh",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ShP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ShP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ShP_G = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ShP_G",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ShP_G_S = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ShP_G_S",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_Sh_G_S_Ras_GDP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_Sh_G_S_Ras_GDP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_Sh_G_S_Ras = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_Sh_G_S_Ras",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_Sh_G_S_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_Sh_G_S_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_S_Ras_GDP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_S_Ras_GDP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_S_Ras = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_S_Ras",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_S_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_S_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_GAP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_GAP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_GAP_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_GAP_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_Sh_G_S_ERKPP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_Sh_G_S_ERKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_S_ERKPP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_S_ERKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_GAB = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_GAB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ShP_G_GAB = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ShP_G_GAB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_GABP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_GABP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ShP_G_GABP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ShP_G_GABP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_GABP_PK = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_GABP_PK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_GABP_PKP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_GABP_PKP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ShP_G_GABP_PK = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ShP_G_GABP_PK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ShP_G_GABP_PKP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ShP_G_GABP_PKP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ShP_G_GABP_GAP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ShP_G_GABP_GAP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_GABP_GAP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_GABP_GAP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_GABP_GAP_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_GABP_GAP_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ShP_G_GABP_GAP_Ras_GTP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ShP_G_GABP_GAP_Ras_GTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_PK = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_PK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_PKP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_PKP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ShP_G_GABP_PhoA = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ShP_G_GABP_PhoA",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_GABP_PhoA = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_GABP_PhoA",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_GABP_PKP_PIP2 = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_GABP_PKP_PIP2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ShP_G_GABP_PKP_PIP2 = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ShP_G_GABP_PKP_PIP2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_GAB_PIP3 = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_GAB_PIP3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ShP_G_GAB_PIP3 = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ShP_G_GAB_PIP3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_GABP_PKP_PhoB = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_GABP_PKP_PhoB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ShP_G_GABP_PKP_PhoB = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ShP_G_GABP_PKP_PhoB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_PKP_PIP2 = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_PKP_PIP2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3 = list(
      analyte = "CR-CRN intracellular signaling species ERB3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    R_ERB3 = list(
      analyte = "CR-CRN intracellular signaling species R_ERB3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Rl_ERB3 = list(
      analyte = "CR-CRN intracellular signaling species Rl_ERB3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RlP_ERB3P = list(
      analyte = "CR-CRN intracellular signaling species RlP_ERB3P",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ERB3P = list(
      analyte = "CR-CRN intracellular signaling species RP_ERB3P",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    R_ERB3P = list(
      analyte = "CR-CRN intracellular signaling species R_ERB3P",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ERB3 = list(
      analyte = "CR-CRN intracellular signaling species RP_ERB3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3_ERB3 = list(
      analyte = "CR-CRN intracellular signaling species ERB3_ERB3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ERB = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ERB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ERB3P = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ERB3P",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3_ERB = list(
      analyte = "CR-CRN intracellular signaling species ERB3_ERB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    EGF_ERB3_ERB = list(
      analyte = "CR-CRN intracellular signaling species EGF_ERB3_ERB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3_ERBP = list(
      analyte = "CR-CRN intracellular signaling species ERB3_ERBP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ERBP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ERBP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    EGF_ERB3 = list(
      analyte = "CR-CRN intracellular signaling species EGF_ERB3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    EGF_ERB3_R = list(
      analyte = "CR-CRN intracellular signaling species EGF_ERB3_R",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    EGF_ERB3_RP = list(
      analyte = "CR-CRN intracellular signaling species EGF_ERB3_RP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    EGF_ERB3P_RP = list(
      analyte = "CR-CRN intracellular signaling species EGF_ERB3P_RP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    EGF_ERB3P = list(
      analyte = "CR-CRN intracellular signaling species EGF_ERB3P",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    EGF_ERB3_ERBP = list(
      analyte = "CR-CRN intracellular signaling species EGF_ERB3_ERBP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    EGF_ERB3P_ERBP = list(
      analyte = "CR-CRN intracellular signaling species EGF_ERB3P_ERBP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    EGF_ERB3_ERB3 = list(
      analyte = "CR-CRN intracellular signaling species EGF_ERB3_ERB3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ERB3 = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ERB3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Rl_ERB3P = list(
      analyte = "CR-CRN intracellular signaling species Rl_ERB3P",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_PKP_PhoB = list(
      analyte = "CR-CRN intracellular signaling species ERBP_PKP_PhoB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_PKP_PhoB = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_PKP_PhoB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_PKP_PhoB = list(
      analyte = "CR-CRN intracellular signaling species RP_PKP_PhoB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Cadh = list(
      analyte = "CR-CRN intracellular signaling species Cadh",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    BetaCatenin_Cadh = list(
      analyte = "CR-CRN intracellular signaling species BetaCatenin_Cadh",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    BetaCatenin_Cadh_PTP = list(
      analyte = "CR-CRN intracellular signaling species BetaCatenin_Cadh_PTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Cadh_PTP = list(
      analyte = "CR-CRN intracellular signaling species Cadh_PTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    BetaCatenin_Cadh_RP = list(
      analyte = "CR-CRN intracellular signaling species BetaCatenin_Cadh_RP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    BetaCateninY654 = list(
      analyte = "CR-CRN intracellular signaling species BetaCateninY654",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    BetaCateninY654_Cadh_PTP = list(
      analyte = "CR-CRN intracellular signaling species BetaCateninY654_Cadh_PTP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    BetaCatenin_Cadh_ERBP = list(
      analyte = "CR-CRN intracellular signaling species BetaCatenin_Cadh_ERBP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DIMTGF = list(
      analyte = "CR-CRN intracellular signaling species DIMTGF",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DIMTBRII = list(
      analyte = "CR-CRN intracellular signaling species DIMTBRII",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DIMTGF_DIMTBRII = list(
      analyte = "CR-CRN intracellular signaling species DIMTGF_DIMTBRII",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DIMTBRI = list(
      analyte = "CR-CRN intracellular signaling species DIMTBRI",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DIMTGF_DIMTBRII_DIMTBRI = list(
      analyte = "CR-CRN intracellular signaling species DIMTGF_DIMTBRII_DIMTBRI",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DIMTGF_DIMTBRII_DIMTBRIP = list(
      analyte = "CR-CRN intracellular signaling species DIMTGF_DIMTBRII_DIMTBRIP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PP1C = list(
      analyte = "CR-CRN intracellular signaling species PP1C",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    SMADII = list(
      analyte = "CR-CRN intracellular signaling species SMADII",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DIMTGF_DIMTBRII_DIMTBRIP_SMADII = list(
      analyte = "CR-CRN intracellular signaling species DIMTGF_DIMTBRII_DIMTBRIP_SMADII",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TBRI = list(
      analyte = "CR-CRN intracellular signaling species TBRI",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TBRII = list(
      analyte = "CR-CRN intracellular signaling species TBRII",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    SMADIIP = list(
      analyte = "CR-CRN intracellular signaling species SMADIIP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    SMADIII = list(
      analyte = "CR-CRN intracellular signaling species SMADIII",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DIMTGF_DIMTBRII_DIMTBRIP_SMADIII = list(
      analyte = "CR-CRN intracellular signaling species DIMTGF_DIMTBRII_DIMTBRIP_SMADIII",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    SMADIIIP = list(
      analyte = "CR-CRN intracellular signaling species SMADIIIP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TAK = list(
      analyte = "CR-CRN intracellular signaling species TAK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DIMTGF_DIMTBRII_DIMTBRIP_TAK = list(
      analyte = "CR-CRN intracellular signaling species DIMTGF_DIMTBRII_DIMTBRIP_TAK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TAKP = list(
      analyte = "CR-CRN intracellular signaling species TAKP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    NLK = list(
      analyte = "CR-CRN intracellular signaling species NLK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    NLKP = list(
      analyte = "CR-CRN intracellular signaling species NLKP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TCFLEF = list(
      analyte = "CR-CRN intracellular signaling species TCFLEF",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    NLKP_TCFLEF = list(
      analyte = "CR-CRN intracellular signaling species NLKP_TCFLEF",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TCFLEFP = list(
      analyte = "CR-CRN intracellular signaling species TCFLEFP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Pase8 = list(
      analyte = "CR-CRN intracellular signaling species Pase8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TCFLEFP_Pase8 = list(
      analyte = "CR-CRN intracellular signaling species TCFLEFP_Pase8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Pase9 = list(
      analyte = "CR-CRN intracellular signaling species Pase9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TAKP_Pase9 = list(
      analyte = "CR-CRN intracellular signaling species TAKP_Pase9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    NLKP_Pase10 = list(
      analyte = "CR-CRN intracellular signaling species NLKP_Pase10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Pase10 = list(
      analyte = "CR-CRN intracellular signaling species Pase10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    SMAD4 = list(analyte = "SMAD family member 4 (SMAD4)", units = "nM", specimen = "tumor", verified = TRUE),
    SMADIIP_SMAD4 = list(
      analyte = "CR-CRN intracellular signaling species SMADIIP_SMAD4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    SMADIIIP_SMAD4 = list(
      analyte = "CR-CRN intracellular signaling species SMADIIIP_SMAD4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PP1A = list(
      analyte = "CR-CRN intracellular signaling species PP1A",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TCFLEF_BetaCatenin = list(
      analyte = "CR-CRN intracellular signaling species TCFLEF_BetaCatenin",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TFBS = list(
      analyte = "CR-CRN intracellular signaling species TFBS",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    SMADIIIP_PP1A = list(
      analyte = "CR-CRN intracellular signaling species SMADIIIP_PP1A",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    SMADIIP_PP1A = list(
      analyte = "CR-CRN intracellular signaling species SMADIIP_PP1A",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TCFLEF_BetaCateninY654 = list(
      analyte = "CR-CRN intracellular signaling species TCFLEF_BetaCateninY654",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TCFLEF_BetaCateninY654_TFBS = list(
      analyte = "CR-CRN intracellular signaling species TCFLEF_BetaCateninY654_TFBS",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TCFLEF_BetaCatenin_TFBS = list(
      analyte = "CR-CRN intracellular signaling species TCFLEF_BetaCatenin_TFBS",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DIMTBRIP = list(
      analyte = "CR-CRN intracellular signaling species DIMTBRIP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DIMTBRIP_PP1C = list(
      analyte = "CR-CRN intracellular signaling species DIMTBRIP_PP1C",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    SMADIIP_SMAD4_TFBSI = list(
      analyte = "CR-CRN intracellular signaling species SMADIIP_SMAD4_TFBSI",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    SMADIIIP_SMAD4_TFBSI = list(
      analyte = "CR-CRN intracellular signaling species SMADIIIP_SMAD4_TFBSI",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Ras_GTP_PK = list(
      analyte = "CR-CRN intracellular signaling species Ras_GTP_PK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Ras_GTP_PKP = list(
      analyte = "CR-CRN intracellular signaling species Ras_GTP_PKP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Ras_GTP_PKP_PIP2 = list(
      analyte = "CR-CRN intracellular signaling species Ras_GTP_PKP_PIP2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Ras_GTP_PKP_PhoB = list(
      analyte = "CR-CRN intracellular signaling species Ras_GTP_PKP_PhoB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AP1 = list(
      analyte = "CR-CRN intracellular signaling species AP1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERKPP_AP1 = list(
      analyte = "CR-CRN intracellular signaling species ERKPP_AP1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AP1P = list(
      analyte = "CR-CRN intracellular signaling species AP1P",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Pase12 = list(
      analyte = "CR-CRN intracellular signaling species Pase12",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AP1P_Pase12 = list(
      analyte = "CR-CRN intracellular signaling species AP1P_Pase12",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TFBSII = list(
      analyte = "CR-CRN intracellular signaling species TFBSII",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AP1_TFBSII = list(
      analyte = "CR-CRN intracellular signaling species AP1_TFBSII",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AP1P_TFBSII = list(
      analyte = "CR-CRN intracellular signaling species AP1P_TFBSII",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    FRZ = list(
      analyte = "CR-CRN intracellular signaling species FRZ",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    WNT_FRZ = list(
      analyte = "CR-CRN intracellular signaling species WNT_FRZ",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    LRP6 = list(
      analyte = "CR-CRN intracellular signaling species LRP6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    WNT_FRZ_LRP6 = list(
      analyte = "CR-CRN intracellular signaling species WNT_FRZ_LRP6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DVL = list(
      analyte = "CR-CRN intracellular signaling species DVL",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    WNT_FRZ_LRP6_DVL = list(
      analyte = "CR-CRN intracellular signaling species WNT_FRZ_LRP6_DVL",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AXN = list(
      analyte = "CR-CRN intracellular signaling species AXN",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AXN_GSK = list(
      analyte = "CR-CRN intracellular signaling species AXN_GSK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AXNP_GSK = list(
      analyte = "CR-CRN intracellular signaling species AXNP_GSK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AXNP_GSK_APC = list(
      analyte = "CR-CRN intracellular signaling species AXNP_GSK_APC",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AXNP_GSK_APCP = list(
      analyte = "CR-CRN intracellular signaling species AXNP_GSK_APCP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    WNT_FRZ_LRP6_DVL_GSK = list(
      analyte = "CR-CRN intracellular signaling species WNT_FRZ_LRP6_DVL_GSK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    WNT_FRZ_LRP6P_DVL_GSK = list(
      analyte = "CR-CRN intracellular signaling species WNT_FRZ_LRP6P_DVL_GSK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    WNT_FRZ_LRP6P_DVL_GSK_AXN = list(
      analyte = "CR-CRN intracellular signaling species WNT_FRZ_LRP6P_DVL_GSK_AXN",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AXNP_GSK_APCP_BetaCatenin = list(
      analyte = "CR-CRN intracellular signaling species AXNP_GSK_APCP_BetaCatenin",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    BetaCateninP = list(
      analyte = "CR-CRN intracellular signaling species BetaCateninP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    WNT_FRZ_LRP6P_DVL_GSK_PhoE = list(
      analyte = "CR-CRN intracellular signaling species WNT_FRZ_LRP6P_DVL_GSK_PhoE",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AXNP_GSK_PhoE = list(
      analyte = "CR-CRN intracellular signaling species AXNP_GSK_PhoE",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    BetaCateninP_PhoE = list(
      analyte = "CR-CRN intracellular signaling species BetaCateninP_PhoE",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AXNP = list(
      analyte = "CR-CRN intracellular signaling species AXNP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AXNP_PhoE = list(
      analyte = "CR-CRN intracellular signaling species AXNP_PhoE",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    APCP = list(
      analyte = "CR-CRN intracellular signaling species APCP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    APCP_PhoE = list(
      analyte = "CR-CRN intracellular signaling species APCP_PhoE",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PIP2_PLCyP = list(
      analyte = "CR-CRN intracellular signaling species PIP2_PLCyP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    IP3 = list(
      analyte = "CR-CRN intracellular signaling species IP3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DAG = list(
      analyte = "CR-CRN intracellular signaling species DAG",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PKC = list(
      analyte = "CR-CRN intracellular signaling species PKC",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DAG_PKC = list(
      analyte = "CR-CRN intracellular signaling species DAG_PKC",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    WNT_FRZ_LRP6_TAK = list(
      analyte = "CR-CRN intracellular signaling species WNT_FRZ_LRP6_TAK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TAB = list(
      analyte = "CR-CRN intracellular signaling species TAB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TAKP_TAB = list(
      analyte = "CR-CRN intracellular signaling species TAKP_TAB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TAKP_TAB_NLK = list(
      analyte = "CR-CRN intracellular signaling species TAKP_TAB_NLK",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    GROUCHO = list(
      analyte = "CR-CRN intracellular signaling species GROUCHO",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    GROUCHO_TCFLEF = list(
      analyte = "CR-CRN intracellular signaling species GROUCHO_TCFLEF",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    GROUCHO_TCFLEF_TFBS = list(
      analyte = "CR-CRN intracellular signaling species GROUCHO_TCFLEF_TFBS",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    APC_BetaCatenin = list(
      analyte = "CR-CRN intracellular signaling species APC_BetaCatenin",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TFBSI = list(
      analyte = "CR-CRN intracellular signaling species TFBSI",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    SMAD4_TCFLEF = list(
      analyte = "CR-CRN intracellular signaling species SMAD4_TCFLEF",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    SMAD4_TCFLEF_TFBS = list(
      analyte = "CR-CRN intracellular signaling species SMAD4_TCFLEF_TFBS",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DAG_PKC_Raf = list(
      analyte = "CR-CRN intracellular signaling species DAG_PKC_Raf",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AXNP_GSK_BetaCatenin = list(
      analyte = "CR-CRN intracellular signaling species AXNP_GSK_BetaCatenin",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    G_S_ERKPP = list(
      analyte = "CR-CRN intracellular signaling species G_S_ERKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    MDM2 = list(
      analyte = "CR-CRN intracellular signaling species MDM2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    AKTP_MDM2 = list(
      analyte = "CR-CRN intracellular signaling species AKTP_MDM2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    MDM2P = list(
      analyte = "CR-CRN intracellular signaling species MDM2P",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TP53 = list(analyte = "TP53 tumor suppressor protein", units = "nM", specimen = "tumor", verified = TRUE),
    MDM2P_TP53 = list(
      analyte = "CR-CRN intracellular signaling species MDM2P_TP53",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TP53U = list(
      analyte = "CR-CRN intracellular signaling species TP53U",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Pho13 = list(
      analyte = "CR-CRN intracellular signaling species Pho13",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TFBSIV = list(
      analyte = "CR-CRN intracellular signaling species TFBSIV",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TP53_TFBSIV = list(
      analyte = "CR-CRN intracellular signaling species TP53_TFBSIV",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_ShP_G_GABP_ERKPP = list(
      analyte = "CR-CRN intracellular signaling species RP_ShP_G_GABP_ERKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RP_G_GABP_ERKPP = list(
      analyte = "CR-CRN intracellular signaling species RP_G_GABP_ERKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_ShP_G_GABP_ERKPP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_ShP_G_GABP_ERKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERBP_G_GABP_ERKPP = list(
      analyte = "CR-CRN intracellular signaling species ERBP_G_GABP_ERKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_G_GABP_ERKPP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_G_GABP_ERKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ERB3P_ShP_G_GABP_ERKPP = list(
      analyte = "CR-CRN intracellular signaling species ERB3P_ShP_G_GABP_ERKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    GABP_ERKPP = list(
      analyte = "CR-CRN intracellular signaling species GABP_ERKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    GABPP = list(
      analyte = "CR-CRN intracellular signaling species GABPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    GABPP_PhoA = list(
      analyte = "CR-CRN intracellular signaling species GABPP_PhoA",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    MDM2P_Pho13 = list(
      analyte = "CR-CRN intracellular signaling species MDM2P_Pho13",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ARF = list(
      analyte = "CR-CRN intracellular signaling species ARF",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ARF_MDM2 = list(
      analyte = "CR-CRN intracellular signaling species ARF_MDM2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CYCLIND1 = list(
      analyte = "CR-CRN intracellular signaling species CYCLIND1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CDK4 = list(
      analyte = "CR-CRN intracellular signaling species CDK4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CYCLIND1_CDK4 = list(
      analyte = "CR-CRN intracellular signaling species CYCLIND1_CDK4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CYCLINE = list(
      analyte = "CR-CRN intracellular signaling species CYCLINE",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CDK2 = list(
      analyte = "CR-CRN intracellular signaling species CDK2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CYCLINE_CDK2 = list(
      analyte = "CR-CRN intracellular signaling species CYCLINE_CDK2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RB = list(analyte = "CR-CRN intracellular signaling species RB", units = "nM", specimen = "tumor", verified = TRUE),
    CYCLIND1_CDK4_RB = list(
      analyte = "CR-CRN intracellular signaling species CYCLIND1_CDK4_RB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RBP = list(
      analyte = "CR-CRN intracellular signaling species RBP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    E2F = list(
      analyte = "CR-CRN intracellular signaling species E2F",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    DP1 = list(
      analyte = "CR-CRN intracellular signaling species DP1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    E2F_DP1 = list(
      analyte = "CR-CRN intracellular signaling species E2F_DP1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    E2F_DP1_RB = list(
      analyte = "CR-CRN intracellular signaling species E2F_DP1_RB",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CYCLINE_CDK2_RBP = list(
      analyte = "CR-CRN intracellular signaling species CYCLINE_CDK2_RBP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RBPP = list(
      analyte = "CR-CRN intracellular signaling species RBPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Pho14 = list(
      analyte = "CR-CRN intracellular signaling species Pho14",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RBPP_Pho14 = list(
      analyte = "CR-CRN intracellular signaling species RBPP_Pho14",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    RBP_Pho14 = list(
      analyte = "CR-CRN intracellular signaling species RBP_Pho14",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TFBSV = list(
      analyte = "CR-CRN intracellular signaling species TFBSV",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    E2F_DP1_RB_TFBSV = list(
      analyte = "CR-CRN intracellular signaling species E2F_DP1_RB_TFBSV",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    E2F_DP1_TFBSV = list(
      analyte = "CR-CRN intracellular signaling species E2F_DP1_TFBSV",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    P16 = list(
      analyte = "CR-CRN intracellular signaling species P16",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CYCLIND1_CDK4_P16 = list(
      analyte = "CR-CRN intracellular signaling species CYCLIND1_CDK4_P16",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    Pho16 = list(
      analyte = "CR-CRN intracellular signaling species Pho16",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CDC25C = list(
      analyte = "cell division cycle 25C phosphatase (CDC25C)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CDC25C_ERKPP = list(
      analyte = "CR-CRN intracellular signaling species CDC25C_ERKPP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CDC25CP = list(
      analyte = "CR-CRN intracellular signaling species CDC25CP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CDC25CP_Pho16 = list(
      analyte = "CR-CRN intracellular signaling species CDC25CP_Pho16",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CDC25CP_ERB3P = list(
      analyte = "CR-CRN intracellular signaling species CDC25CP_ERB3P",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CDC25CP_ERB3P_ERB3P = list(
      analyte = "CR-CRN intracellular signaling species CDC25CP_ERB3P_ERB3P",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CDC25CP_ERBP = list(
      analyte = "CR-CRN intracellular signaling species CDC25CP_ERBP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CDC25CP_ERBP_ERBP = list(
      analyte = "CR-CRN intracellular signaling species CDC25CP_ERBP_ERBP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CDC25CP_RP = list(
      analyte = "CR-CRN intracellular signaling species CDC25CP_RP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    CDC25CP_RP_RP = list(
      analyte = "CR-CRN intracellular signaling species CDC25CP_RP_RP",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    PIP3_PTEN = list(analyte = "PIP3-PTEN complex", units = "nM", specimen = "tumor", verified = TRUE),
    DBF = list(analyte = "free dabrafenib", units = "nM", specimen = "tumor", verified = TRUE),
    DBF_Raf = list(analyte = "dabrafenib-B-Raf inactive complex", units = "nM", specimen = "tumor", verified = TRUE),
    TMT = list(analyte = "free trametinib", units = "nM", specimen = "tumor", verified = TRUE),
    TMT_MEKPP = list(
      analyte = "trametinib-p-p-MEK allosteric complex",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    TMT_ERK_MEKPP = list(
      analyte = "inert ternary trametinib-ERK-p-p-MEK complex",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    )
  )
  population <- list(
    species = "human (in silico colorectal cancer cell, G1-S transition phase)",
    n_subjects = NA_integer_,
    disease_state = "colorectal cancer (physiological, KRAS GoF, PTEN LoF, and combined mutations)",
    dose_range = "dabrafenib 0-100 nM; trametinib 0-2000 nM (single-agent and combination)",
    notes = paste(
      "Deterministic single-cell in silico chemical reaction network (CR-CRN) of G1-S",
      "signal transduction in colorectal cells (419 base species: 411 dynamic",
      "proteins/complexes and 8 constant boundary inputs; 851 base reactions plus",
      "3 DBF and 6 TMT reactions). Not fitted to clinical subjects; base network",
      "parameters are from Tortolina et al. (2015), Castagnino et al. (2016), and",
      "Sommariva et al. (2021a, 2021b), and drug parameters from Hamis et al. (2021)",
      "and Anderson et al. (2019), as deposited at https://github.com/theMIDAgroup/CRC_CRN.",
      sep = " "
    )
  )

  ini({
    # Mutation scaling factors and optional dabrafenib degradation switch
    kras_gof_scale <- fixed(1); label("KRAS GoF deactivation rate scaling factor; 1 physiological, 0.6/0.3 partial GoF, 0 complete GoF (fraction)") # Supplement Appendix S2 Table S1 and f_define_mutated_condition.m
    pten_lof_scale <- fixed(1); label("PTEN LoF initial concentration scaling factor; 1 physiological, 0 complete LoF (fraction)") # Section 2, Section 3.1, and f_define_mutated_condition.m
    kdeg_dbf <- fixed(0); label("First-order dabrafenib degradation rate constant; 0 without degradation, 5.79e-6 with degradation (1/s)") # Supplement Appendix S1 (5.79e-6 1/s from Anderson et al. 2019; 0 in Figs 3, 5, 6; 5.79e-6 in Figs 7, 8)

    # Dabrafenib (DBF) and trametinib (TMT) binding rate constants
    kdf <- fixed(0.000106); label("Dabrafenib-B-Raf association rate constant (1/(nM*s))") # Supplement Appendix S1 kdf = 0.106e-3 nM^-1 s^-1 (Hamis et al. 2021); main_NLPC_DBF_effects.m k1_drug
    koff_braf <- fixed(5.93e-05); label("Dabrafenib-B-Raf dissociation rate constant (1/s)") # Supplement Appendix S1 kdr = 0.593e-4 s^-1 (Hamis et al. 2021); main_NLPC_DBF_effects.m k2_drug
    kf_tmt_mekpp <- fixed(0.000106); label("Trametinib-p-p-MEK association rate constant (1/(nM*s))") # Supplement Appendix S1 kf = 0.106e-3 nM^-1 s^-1 (Hamis et al. 2021); f_add_drug_Raf_from_file.m cd_3
    kb_tmt_mekpp <- fixed(0.0012296); label("Trametinib-p-p-MEK dissociation rate constant (1/s)") # Supplement Appendix S1 kb = 0.12296e-2 s^-1 (Hamis et al. 2021); f_add_drug_Raf_from_file.m cd_4
    kf_tmt_erk_mekpp <- fixed(0.0012296); label("Trametinib binding to ERK-p-p-MEK association rate constant; published MATLAB code value (1/(nM*s))") # Published MATLAB code f_add_drug_Raf_from_file.m line 81 evaluates cd_4 = 1.2296e-3; Supplement Appendix S1 prints kf = 0.106e-3
    kb_tmt_erk_mekpp <- fixed(0.0012296); label("Trametinib-ERK-p-p-MEK dissociation to TMT and ERK-p-p-MEK rate constant (1/s)") # Supplement Appendix S1 kb = 0.12296e-2 s^-1; f_add_drug_Raf_from_file.m cd_4
    kf_erk_tmt_mekpp <- fixed(0.000106); label("ERK binding to TMT-p-p-MEK association rate constant; published MATLAB code value (1/(nM*s))") # Published MATLAB code f_add_drug_Raf_from_file.m line 81 evaluates cd_5 = 0.106e-3; Supplement Appendix S1 prints k83 = 0.01
    kb_erk_tmt_mekpp <- fixed(0.0012296); label("TMT-ERK-p-p-MEK dissociation to ERK and TMT-p-p-MEK rate constant; published MATLAB code value (1/s)") # Published MATLAB code f_add_drug_Raf_from_file.m line 89 evaluates cd_4 = 1.2296e-3; Supplement Appendix S1 prints k84 = 0.0033

    # Base CR-CRN kinetic rate constants (851 reactions; CRC_CRN_nodrug_complete.mat CMIM.rates)
    c1f <- fixed(0.01); label("CR-CRN rate constant c1f for R + EGF <-> Rl (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 1
    c1r <- fixed(1); label("CR-CRN rate constant c1r for R + EGF <-> Rl (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 2
    c2f <- fixed(0.01); label("CR-CRN rate constant c2f for Rl + Rl <-> Rl2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 3
    c2r <- fixed(0.1); label("CR-CRN rate constant c2r for Rl + Rl <-> Rl2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 4
    c3f <- fixed(1); label("CR-CRN rate constant c3f for Rl2 -> Rl2P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 5
    c5f <- fixed(0.06); label("CR-CRN rate constant c5f for RP + PLCy <-> RP_PL (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 6
    c5r <- fixed(0.2); label("CR-CRN rate constant c5r for RP + PLCy <-> RP_PL (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 7
    c6f <- fixed(1); label("CR-CRN rate constant c6f for RP_PL -> RP_PLP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 8
    c7f <- fixed(0.3); label("CR-CRN rate constant c7f for RP_PLP <-> RP + PLCyP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 9
    c7r <- fixed(0.006); label("CR-CRN rate constant c7r for RP_PLP <-> RP + PLCyP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 10
    c10f <- fixed(0.0015); label("CR-CRN rate constant c10f for RP + Grb <-> RP_G (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 11
    c10r <- fixed(0.2); label("CR-CRN rate constant c10r for RP + Grb <-> RP_G (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 12
    c11f <- fixed(0.01); label("CR-CRN rate constant c11f for RP_G + SOS <-> RP_G_S (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 13
    c11r <- fixed(0.06); label("CR-CRN rate constant c11r for RP_G + SOS <-> RP_G_S (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 14
    c12f <- fixed(0.15); label("CR-CRN rate constant c12f for RP_G_S <-> RP + G_S (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 15
    c12r <- fixed(0.0028); label("CR-CRN rate constant c12r for RP_G_S <-> RP + G_S (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 16
    c13f <- fixed(0.0015); label("CR-CRN rate constant c13f for G_S <-> Grb + SOS (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 17
    c13r <- fixed(0.0001); label("CR-CRN rate constant c13r for G_S <-> Grb + SOS (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 18
    c14f <- fixed(0.09); label("CR-CRN rate constant c14f for RP + Shc <-> RP_Sh (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 19
    c14r <- fixed(0.6); label("CR-CRN rate constant c14r for RP + Shc <-> RP_Sh (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 20
    k_rp_sh_rp_shp <- fixed(6); label("CR-CRN rate constant c15 for RP_Sh -> RP_ShP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 21
    c16f <- fixed(0.3); label("CR-CRN rate constant c16f for RP_ShP <-> ShP + RP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 22
    c16r <- fixed(0.0009); label("CR-CRN rate constant c16r for RP_ShP <-> ShP + RP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 23
    c17f <- fixed(0.003); label("CR-CRN rate constant c17f for RP_ShP + Grb <-> RP_ShP_G (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 24
    c17r <- fixed(0.1); label("CR-CRN rate constant c17r for RP_ShP + Grb <-> RP_ShP_G (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 25
    c18f <- fixed(0.3); label("CR-CRN rate constant c18f for RP_ShP_G <-> RP + ShP_G (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 26
    c18r <- fixed(0.0009); label("CR-CRN rate constant c18r for RP_ShP_G <-> RP + ShP_G (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 27
    c19f <- fixed(0.01); label("CR-CRN rate constant c19f for RP_ShP_G + SOS <-> RP_ShP_G_S (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 28
    c19r <- fixed(0.0214); label("CR-CRN rate constant c19r for RP_ShP_G + SOS <-> RP_ShP_G_S (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 29
    c20f <- fixed(0.12); label("CR-CRN rate constant c20f for RP_ShP_G_S <-> ShP_G_S + RP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 30
    c20r <- fixed(0.00024); label("CR-CRN rate constant c20r for RP_ShP_G_S <-> ShP_G_S + RP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 31
    c21f <- fixed(0.03); label("CR-CRN rate constant c21f for ShP_G + SOS <-> ShP_G_S (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 32
    c21r <- fixed(0.064); label("CR-CRN rate constant c21r for ShP_G + SOS <-> ShP_G_S (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 33
    c22f <- fixed(0.003); label("CR-CRN rate constant c22f for ShP + Grb <-> ShP_G (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 34
    c22r <- fixed(0.1); label("CR-CRN rate constant c22r for ShP + Grb <-> ShP_G (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 35
    c24f <- fixed(0.1); label("CR-CRN rate constant c24f for ShP_G_S <-> ShP + G_S (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 36
    c24r <- fixed(0.021); label("CR-CRN rate constant c24r for ShP_G_S <-> ShP + G_S (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 37
    c25f <- fixed(0.009); label("CR-CRN rate constant c25f for RP_ShP + G_S <-> RP_ShP_G_S (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 38
    c25r <- fixed(0.0429); label("CR-CRN rate constant c25r for RP_ShP + G_S <-> RP_ShP_G_S (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 39
    c26f <- fixed(5.4e-06); label("CR-CRN rate constant c26f for Ras_GDP <-> Ras + GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 40
    c26r <- fixed(0.00027); label("CR-CRN rate constant c26r for Ras_GDP <-> Ras + GDP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 41
    c27f <- fixed(0.078); label("CR-CRN rate constant c27f for Ras + GTP <-> Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 42
    c27r <- fixed(0.00078); label("CR-CRN rate constant c27r for Ras + GTP <-> Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 43
    c28 <- fixed(1e-05); label("CR-CRN rate constant c28 for Ras_GTP -> Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 44 [KRAS GoF scaled]
    c29f <- fixed(0.00475); label("CR-CRN rate constant c29f for RP_ShP_G_S + Ras_GDP <-> RP_ShP_G_S_Ras_GDP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 45
    c29r <- fixed(0.76); label("CR-CRN rate constant c29r for RP_ShP_G_S + Ras_GDP <-> RP_ShP_G_S_Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 46
    c30f <- fixed(46.5); label("CR-CRN rate constant c30f for RP_ShP_G_S_Ras_GDP <-> RP_ShP_G_S_Ras + GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 47
    c30r <- fixed(0.093); label("CR-CRN rate constant c30r for RP_ShP_G_S_Ras_GDP <-> RP_ShP_G_S_Ras + GDP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 48
    c31f <- fixed(0.003); label("CR-CRN rate constant c31f for RP_ShP_G_S_Ras + GTP <-> RP_ShP_G_S_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 49
    c31r <- fixed(2.4); label("CR-CRN rate constant c31r for RP_ShP_G_S_Ras + GTP <-> RP_ShP_G_S_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 50
    c32f <- fixed(806.4); label("CR-CRN rate constant c32f for RP_ShP_G_S_Ras_GTP <-> RP_ShP_G_S + Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 51
    c32r <- fixed(1.575); label("CR-CRN rate constant c32r for RP_ShP_G_S_Ras_GTP <-> RP_ShP_G_S + Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 52
    c33f <- fixed(0.15625); label("CR-CRN rate constant c33f for RP_ShP_G_S + Ras <-> RP_ShP_G_S_Ras (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 53
    c33r <- fixed(0.001); label("CR-CRN rate constant c33r for RP_ShP_G_S + Ras <-> RP_ShP_G_S_Ras (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 54
    c34f <- fixed(0.0075); label("CR-CRN rate constant c34f for RP_G_S + Ras_GDP <-> RP_G_S_Ras_GDP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 55
    c34r <- fixed(1.2); label("CR-CRN rate constant c34r for RP_G_S + Ras_GDP <-> RP_G_S_Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 56
    c35f <- fixed(50); label("CR-CRN rate constant c35f for RP_G_S_Ras_GDP <-> RP_G_S_Ras + GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 57
    c35r <- fixed(0.1); label("CR-CRN rate constant c35r for RP_G_S_Ras_GDP <-> RP_G_S_Ras + GDP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 58
    c36f <- fixed(0.1); label("CR-CRN rate constant c36f for RP_G_S_Ras + GTP <-> RP_G_S_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 59
    c36r <- fixed(80); label("CR-CRN rate constant c36r for RP_G_S_Ras + GTP <-> RP_G_S_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 60
    c37f <- fixed(640); label("CR-CRN rate constant c37f for RP_G_S_Ras_GTP <-> RP_G_S + Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 61
    c37r <- fixed(1.25); label("CR-CRN rate constant c37r for RP_G_S_Ras_GTP <-> RP_G_S + Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 62
    c38f <- fixed(0.25); label("CR-CRN rate constant c38f for RP_G_S + Ras <-> RP_G_S_Ras (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 63
    c38r <- fixed(0.0016); label("CR-CRN rate constant c38r for RP_G_S + Ras <-> RP_G_S_Ras (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 64
    c39f <- fixed(0.01); label("CR-CRN rate constant c39f for Raf + Ras_GTP <-> Raf_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 65
    c39r <- fixed(0.0053); label("CR-CRN rate constant c39r for Raf + Ras_GTP <-> Raf_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 66
    c40f <- fixed(1); label("CR-CRN rate constant c40f for Raf_Ras_GTP -> [Raf*] + Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 67
    c41f <- fixed(0.0717); label("CR-CRN rate constant c41f for [Raf*] + Pase1 <-> [Raf*_Pase1] (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 68
    c41r <- fixed(0.2); label("CR-CRN rate constant c41r for [Raf*] + Pase1 <-> [Raf*_Pase1] (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 69
    c42 <- fixed(1); label("CR-CRN rate constant c42 for [Raf*_Pase1] -> Raf + Pase1 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 70
    c43f <- fixed(0.01); label("CR-CRN rate constant c43f for MEK + [Raf*] <-> [MEK_Raf*] (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 71
    c43r <- fixed(0.1); label("CR-CRN rate constant c43r for MEK + [Raf*] <-> [MEK_Raf*] (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 72
    c44 <- fixed(1); label("CR-CRN rate constant c44 for [MEK_Raf*] -> [Raf*] + MEKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 73
    c45f <- fixed(0.01); label("CR-CRN rate constant c45f for MEKP + [Raf*] <-> [MEKP_Raf*] (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 74
    c45r <- fixed(0.1); label("CR-CRN rate constant c45r for MEKP + [Raf*] <-> [MEKP_Raf*] (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 75
    c46 <- fixed(1); label("CR-CRN rate constant c46 for [MEKP_Raf*] -> MEKPP + [Raf*] (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 76
    c47f <- fixed(0.01); label("CR-CRN rate constant c47f for MEKPP + Pase2 <-> MEKPP_Pase2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 77
    c47r <- fixed(0.1); label("CR-CRN rate constant c47r for MEKPP + Pase2 <-> MEKPP_Pase2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 78
    c48 <- fixed(0.1); label("CR-CRN rate constant c48 for MEKPP_Pase2 -> MEKP + Pase2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 79
    c49f <- fixed(0.01); label("CR-CRN rate constant c49f for MEKP + Pase2 <-> MEKP_Pase2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 80
    c49r <- fixed(0.1); label("CR-CRN rate constant c49r for MEKP + Pase2 <-> MEKP_Pase2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 81
    c50 <- fixed(0.1); label("CR-CRN rate constant c50 for MEKP_Pase2 -> MEK + Pase2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 82
    c51f <- fixed(0.01); label("CR-CRN rate constant c51f for ERK + MEKPP <-> ERK_MEKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 83
    c51r <- fixed(0.0033); label("CR-CRN rate constant c51r for ERK + MEKPP <-> ERK_MEKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 84
    c52 <- fixed(16); label("CR-CRN rate constant c52 for ERK_MEKPP -> ERKP + MEKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 85
    c53f <- fixed(0.01); label("CR-CRN rate constant c53f for ERKP + MEKPP <-> ERKP_MEKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 86
    c53r <- fixed(0.0033); label("CR-CRN rate constant c53r for ERKP + MEKPP <-> ERKP_MEKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 87
    c54 <- fixed(5.7); label("CR-CRN rate constant c54 for ERKP_MEKPP -> ERKPP + MEKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 88
    c55f <- fixed(0.0145); label("CR-CRN rate constant c55f for ERKPP + Pase3 <-> ERKPP_Pase3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 89
    c55r <- fixed(0.6); label("CR-CRN rate constant c55r for ERKPP + Pase3 <-> ERKPP_Pase3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 90
    c56 <- fixed(0.27); label("CR-CRN rate constant c56 for ERKPP_Pase3 -> ERKP + Pase3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 91
    c57f <- fixed(0.05); label("CR-CRN rate constant c57f for ERKP + Pase3 <-> ERKP_Pase3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 92
    c57r <- fixed(0.5); label("CR-CRN rate constant c57r for ERKP + Pase3 <-> ERKP_Pase3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 93
    c58 <- fixed(0.3); label("CR-CRN rate constant c58 for ERKP_Pase3 -> ERK + Pase3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 94
    c59f <- fixed(0.083); label("CR-CRN rate constant c59f for GAP + RP <-> RP_GAP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 95
    c59r <- fixed(0.15); label("CR-CRN rate constant c59r for GAP + RP <-> RP_GAP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 96
    c60f <- fixed(0.01); label("CR-CRN rate constant c60f for Ras_GTP + RP_GAP <-> RP_GAP_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 97 [KRAS GoF scaled]
    c60r <- fixed(0.03); label("CR-CRN rate constant c60r for Ras_GTP + RP_GAP <-> RP_GAP_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 98
    c61 <- fixed(1.494); label("CR-CRN rate constant c61 for RP_GAP_Ras_GTP -> RP_GAP + Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 99 [KRAS GoF scaled]
    c70f <- fixed(0.01); label("CR-CRN rate constant c70f for RP_ShP_G_S + ERKPP <-> RP_ShP_G_S_ERKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 100
    c70r <- fixed(0.033); label("CR-CRN rate constant c70r for RP_ShP_G_S + ERKPP <-> RP_ShP_G_S_ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 101
    c71 <- fixed(1); label("CR-CRN rate constant c71 for RP_ShP_G_S_ERKPP -> RP_ShP_G + ERKPP + SOSP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 102
    c72f <- fixed(0.01); label("CR-CRN rate constant c72f for RP_G_S + ERKPP <-> RP_G_S_ERKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 103
    c72r <- fixed(0.033); label("CR-CRN rate constant c72r for RP_G_S + ERKPP <-> RP_G_S_ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 104
    c73 <- fixed(1); label("CR-CRN rate constant c73 for RP_G_S_ERKPP -> RP_G + SOSP + ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 105
    c74f <- fixed(0.01); label("CR-CRN rate constant c74f for SOSP + Pase5 <-> SOSP_Pase5 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 106
    c74r <- fixed(0.1); label("CR-CRN rate constant c74r for SOSP + Pase5 <-> SOSP_Pase5 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 107
    c75 <- fixed(1); label("CR-CRN rate constant c75 for SOSP_Pase5 -> SOS + Pase5 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 108
    c76f <- fixed(0.01); label("CR-CRN rate constant c76f for RP_G + GAB <-> RP_G_GAB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 109
    c76r <- fixed(1); label("CR-CRN rate constant c76r for RP_G + GAB <-> RP_G_GAB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 110
    c77f <- fixed(0.01); label("CR-CRN rate constant c77f for RP_ShP_G + GAB <-> RP_ShP_G_GAB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 111
    c77r <- fixed(1); label("CR-CRN rate constant c77r for RP_ShP_G + GAB <-> RP_ShP_G_GAB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 112
    c78 <- fixed(0.05); label("CR-CRN rate constant c78 for RP_G_GAB -> RP_G_GABP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 113
    c79 <- fixed(0.05); label("CR-CRN rate constant c79 for RP_ShP_G_GAB -> RP_ShP_G_GABP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 114
    c80f <- fixed(0.01); label("CR-CRN rate constant c80f for RP_G_GABP + PI3K <-> RP_G_GABP_PK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 115
    c80r <- fixed(1); label("CR-CRN rate constant c80r for RP_G_GABP + PI3K <-> RP_G_GABP_PK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 116
    c82 <- fixed(1); label("CR-CRN rate constant c82 for RP_G_GABP_PK -> RP_G_GABP_PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 117
    c81f <- fixed(0.01); label("CR-CRN rate constant c81f for RP_ShP_G_GABP + PI3K <-> RP_ShP_G_GABP_PK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 118
    c81r <- fixed(1); label("CR-CRN rate constant c81r for RP_ShP_G_GABP + PI3K <-> RP_ShP_G_GABP_PK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 119
    c83 <- fixed(1); label("CR-CRN rate constant c83 for RP_ShP_G_GABP_PK -> RP_ShP_G_GABP_PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 120
    c84f <- fixed(0.083); label("CR-CRN rate constant c84f for RP_ShP_G_GABP + GAP <-> RP_ShP_G_GABP_GAP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 121
    c84r <- fixed(0.15); label("CR-CRN rate constant c84r for RP_ShP_G_GABP + GAP <-> RP_ShP_G_GABP_GAP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 122
    c85f <- fixed(0.083); label("CR-CRN rate constant c85f for RP_G_GABP + GAP <-> RP_G_GABP_GAP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 123
    c85r <- fixed(0.15); label("CR-CRN rate constant c85r for RP_G_GABP + GAP <-> RP_G_GABP_GAP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 124
    c86f <- fixed(0.6225); label("CR-CRN rate constant c86f for RP_G_GABP_GAP + Ras_GTP <-> RP_G_GABP_GAP_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 125 [KRAS GoF scaled]
    c86r <- fixed(0.3); label("CR-CRN rate constant c86r for RP_G_GABP_GAP + Ras_GTP <-> RP_G_GABP_GAP_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 126
    c87 <- fixed(1.494); label("CR-CRN rate constant c87 for RP_G_GABP_GAP_Ras_GTP -> RP_G_GABP_GAP + Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 127 [KRAS GoF scaled]
    c88f <- fixed(0.6225); label("CR-CRN rate constant c88f for RP_ShP_G_GABP_GAP + Ras_GTP <-> RP_ShP_G_GABP_GAP_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 128 [KRAS GoF scaled]
    c88r <- fixed(0.3); label("CR-CRN rate constant c88r for RP_ShP_G_GABP_GAP + Ras_GTP <-> RP_ShP_G_GABP_GAP_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 129
    c89 <- fixed(1.494); label("CR-CRN rate constant c89 for RP_ShP_G_GABP_GAP_Ras_GTP -> RP_ShP_G_GABP_GAP + Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 130 [KRAS GoF scaled]
    c90f <- fixed(0.01); label("CR-CRN rate constant c90f for RP + PI3K <-> RP_PK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 131
    c90r <- fixed(1); label("CR-CRN rate constant c90r for RP + PI3K <-> RP_PK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 132
    c91 <- fixed(1); label("CR-CRN rate constant c91 for RP_PK -> RP_PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 133
    c92r <- fixed(0.1); label("CR-CRN rate constant c92r for RP + PKP <-> RP_PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 134
    c92f <- fixed(0.01); label("CR-CRN rate constant c92f for RP + PKP <-> RP_PKP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 135
    c93f <- fixed(0.01); label("CR-CRN rate constant c93f for PIP3 + PTEN <-> PIP3_PTEN (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 136
    c93r <- fixed(0.01); label("CR-CRN rate constant c93r for PIP3 + PTEN <-> PIP3_PTEN (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 137
    c94 <- fixed(20); label("CR-CRN rate constant c94 for PIP3_PTEN -> PIP2 + PTEN (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 138
    c95f <- fixed(0.01); label("CR-CRN rate constant c95f for PKP + PIP2 <-> PKP_PIP2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 139
    c95r <- fixed(0.035); label("CR-CRN rate constant c95r for PKP + PIP2 <-> PKP_PIP2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 140
    c96 <- fixed(2.5); label("CR-CRN rate constant c96 for PKP_PIP2 -> PKP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 141
    c98f <- fixed(0.001); label("CR-CRN rate constant c98f for RP_ShP_G_GABP + PhoA <-> RP_ShP_G_GABP_PhoA (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 142
    c98r <- fixed(0.1); label("CR-CRN rate constant c98r for RP_ShP_G_GABP + PhoA <-> RP_ShP_G_GABP_PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 143
    c100 <- fixed(0.03); label("CR-CRN rate constant c100 for RP_ShP_G_GABP_PhoA -> RP_ShP_G_GAB + PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 144
    c99f <- fixed(0.001); label("CR-CRN rate constant c99f for RP_G_GABP + PhoA <-> RP_G_GABP_PhoA (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 145
    c99r <- fixed(0.1); label("CR-CRN rate constant c99r for RP_G_GABP + PhoA <-> RP_G_GABP_PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 146
    c101 <- fixed(0.03); label("CR-CRN rate constant c101 for RP_G_GABP_PhoA -> RP_G_GAB + PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 147
    c102f <- fixed(6.25); label("CR-CRN rate constant c102f for RP_G_GABP_PKP + PIP2 <-> RP_G_GABP_PKP_PIP2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 148
    c102r <- fixed(3.5); label("CR-CRN rate constant c102r for RP_G_GABP_PKP + PIP2 <-> RP_G_GABP_PKP_PIP2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 149
    c103f <- fixed(6.25); label("CR-CRN rate constant c103f for RP_ShP_G_GABP_PKP + PIP2 <-> RP_ShP_G_GABP_PKP_PIP2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 150
    c103r <- fixed(3.5); label("CR-CRN rate constant c103r for RP_ShP_G_GABP_PKP + PIP2 <-> RP_ShP_G_GABP_PKP_PIP2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 151
    c104 <- fixed(25); label("CR-CRN rate constant c104 for RP_G_GABP_PKP_PIP2 -> RP_G_GABP_PKP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 152
    c105 <- fixed(25); label("CR-CRN rate constant c105 for RP_ShP_G_GABP_PKP_PIP2 -> RP_ShP_G_GABP_PKP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 153
    c110r <- fixed(1); label("CR-CRN rate constant c110r for RP_ShP_G + GABP <-> RP_ShP_G_GABP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 154
    c110f <- fixed(0.01); label("CR-CRN rate constant c110f for RP_ShP_G + GABP <-> RP_ShP_G_GABP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 155
    c111r <- fixed(1); label("CR-CRN rate constant c111r for RP_G + GABP <-> RP_G_GABP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 156
    c111f <- fixed(0.01); label("CR-CRN rate constant c111f for RP_G + GABP <-> RP_G_GABP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 157
    c112f <- fixed(0.001); label("CR-CRN rate constant c112f for GABP + PhoA <-> GABP_PhoA (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 158
    c112r <- fixed(0.1); label("CR-CRN rate constant c112r for GABP + PhoA <-> GABP_PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 159
    c113 <- fixed(0.03); label("CR-CRN rate constant c113 for GABP_PhoA -> GAB + PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 160
    c114f <- fixed(0.01); label("CR-CRN rate constant c114f for AKT + PIP3 <-> AKT_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 161
    c114r <- fixed(10); label("CR-CRN rate constant c114r for AKT + PIP3 <-> AKT_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 162
    c115f <- fixed(0.01); label("CR-CRN rate constant c115f for GAB + PIP3 <-> GAB_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 163
    c115r <- fixed(3); label("CR-CRN rate constant c115r for GAB + PIP3 <-> GAB_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 164
    c116f <- fixed(0.01); label("CR-CRN rate constant c116f for GABP + PIP3 <-> GABP_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 165
    c116r <- fixed(3); label("CR-CRN rate constant c116r for GABP + PIP3 <-> GABP_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 166
    c117f <- fixed(2.5); label("CR-CRN rate constant c117f for RP_G + GAB_PIP3 <-> RP_G_GAB_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 167
    c117r <- fixed(1); label("CR-CRN rate constant c117r for RP_G + GAB_PIP3 <-> RP_G_GAB_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 168
    c119r <- fixed(1); label("CR-CRN rate constant c119r for RP_ShP_G + GAB_PIP3 <-> RP_ShP_G_GAB_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 169
    c119f <- fixed(2.5); label("CR-CRN rate constant c119f for RP_ShP_G + GAB_PIP3 <-> RP_ShP_G_GAB_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 170
    c120 <- fixed(0.01); label("CR-CRN rate constant c120 for RP_ShP_G_GAB_PIP3 -> RP_ShP_G_GABP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 171
    c124f <- fixed(0.01); label("CR-CRN rate constant c124f for AKT_PIP3 + PDK1 <-> AKT_PIP3_PDK1 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 172
    c124r <- fixed(0.1); label("CR-CRN rate constant c124r for AKT_PIP3 + PDK1 <-> AKT_PIP3_PDK1 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 173
    c123 <- fixed(5); label("CR-CRN rate constant c123 for AKT_PIP3_PDK1 -> AKTP + PIP3 + PDK1 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 174
    c129f <- fixed(0.01); label("CR-CRN rate constant c129f for AKTP + TAKT <-> AKTP_TAKT (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 175
    c129r <- fixed(1); label("CR-CRN rate constant c129r for AKTP + TAKT <-> AKTP_TAKT (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 176
    c130 <- fixed(1); label("CR-CRN rate constant c130 for AKTP_TAKT -> AKT + TAKT (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 177
    c135f <- fixed(0.01); label("CR-CRN rate constant c135f for PKP + PhoB <-> PKP_PhoB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 178
    c135r <- fixed(1); label("CR-CRN rate constant c135r for PKP + PhoB <-> PKP_PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 179
    c136 <- fixed(0.5); label("CR-CRN rate constant c136 for PKP_PhoB -> PI3K + PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 180
    c137f <- fixed(0.001); label("CR-CRN rate constant c137f for RP_G_GABP_PKP + PhoB <-> RP_G_GABP_PKP_PhoB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 181
    c137r <- fixed(0.038); label("CR-CRN rate constant c137r for RP_G_GABP_PKP + PhoB <-> RP_G_GABP_PKP_PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 182
    c138 <- fixed(0.595); label("CR-CRN rate constant c138 for RP_G_GABP_PKP_PhoB -> RP_G_GABP_PK + PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 183
    c139f <- fixed(0.001); label("CR-CRN rate constant c139f for RP_ShP_G_GABP_PKP + PhoB <-> RP_ShP_G_GABP_PKP_PhoB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 184
    c139r <- fixed(0.038); label("CR-CRN rate constant c139r for RP_ShP_G_GABP_PKP + PhoB <-> RP_ShP_G_GABP_PKP_PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 185
    c140 <- fixed(0.595); label("CR-CRN rate constant c140 for RP_ShP_G_GABP_PKP_PhoB -> RP_ShP_G_GABP_PK + PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 186
    c143f <- fixed(2.5); label("CR-CRN rate constant c143f for RP_ShP_G_GAB + PIP3 <-> RP_ShP_G_GAB_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 187
    c143r <- fixed(1); label("CR-CRN rate constant c143r for RP_ShP_G_GAB + PIP3 <-> RP_ShP_G_GAB_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 188
    c146f <- fixed(6.25); label("CR-CRN rate constant c146f for RP_PKP + PIP2 <-> RP_PKP_PIP2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 189
    c146r <- fixed(3.5); label("CR-CRN rate constant c146r for RP_PKP + PIP2 <-> RP_PKP_PIP2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 190
    c147f <- fixed(2.5); label("CR-CRN rate constant c147f for RP_PKP_PIP2 -> RP_PKP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 191
    c148f <- fixed(5); label("CR-CRN rate constant c148f for RP_ShP_G_GABP_PKP <-> RP_ShP_G_GABP + PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 192
    c148r <- fixed(0.05); label("CR-CRN rate constant c148r for RP_ShP_G_GABP_PKP <-> RP_ShP_G_GABP + PKP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 193
    c149f <- fixed(5); label("CR-CRN rate constant c149f for RP_G_GABP_PKP <-> RP_G_GABP + PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 194
    c149r <- fixed(0.05); label("CR-CRN rate constant c149r for RP_G_GABP_PKP <-> RP_G_GABP + PKP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 195
    c150 <- fixed(0.01); label("CR-CRN rate constant c150 for RP_G_GAB_PIP3 -> RP_G_GABP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 196
    c151f <- fixed(0.01); label("CR-CRN rate constant c151f for GSKP + PhoC <-> GSKP_PhoC (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 197
    c151r <- fixed(5); label("CR-CRN rate constant c151r for GSKP + PhoC <-> GSKP_PhoC (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 198
    c152 <- fixed(0.1); label("CR-CRN rate constant c152 for GSKP_PhoC -> GSK + PhoC (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 199
    c156f <- fixed(1); label("CR-CRN rate constant c156f for RP_G_GAB + PIP3 <-> RP_G_GAB_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 200
    c156r <- fixed(2.5); label("CR-CRN rate constant c156r for RP_G_GAB + PIP3 <-> RP_G_GAB_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 201
    c157f <- fixed(0.01); label("CR-CRN rate constant c157f for [Raf*] + AKTP <-> [Raf*_AKTP] (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 202
    c157r <- fixed(0.033); label("CR-CRN rate constant c157r for [Raf*] + AKTP <-> [Raf*_AKTP] (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 203
    c158 <- fixed(5.7); label("CR-CRN rate constant c158 for [Raf*_AKTP] -> [Raf**] + AKTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 204
    c159f <- fixed(0.0717); label("CR-CRN rate constant c159f for [Raf**] + Pase1 <-> [Raf**_Pase1] (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 205
    c159r <- fixed(0.2); label("CR-CRN rate constant c159r for [Raf**] + Pase1 <-> [Raf**_Pase1] (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 206
    c160 <- fixed(1); label("CR-CRN rate constant c160 for [Raf**_Pase1] -> [Raf*] + Pase1 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 207
    c170f <- fixed(0.01); label("CR-CRN rate constant c170f for AKTP + GSK <-> AKTP_GSK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 208
    c170r <- fixed(0.1); label("CR-CRN rate constant c170r for AKTP + GSK <-> AKTP_GSK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 209
    c171 <- fixed(1); label("CR-CRN rate constant c171 for AKTP_GSK -> AKTP + GSKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 210
    c181f <- fixed(0.0001); label("CR-CRN rate constant c181f for R + R <-> R_R (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 211
    c181r <- fixed(0.1); label("CR-CRN rate constant c181r for R + R <-> R_R (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 212
    c182f <- fixed(0.0001); label("CR-CRN rate constant c182f for EGF + R_R <-> Rl_R (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 213
    c182r <- fixed(1); label("CR-CRN rate constant c182r for EGF + R_R <-> Rl_R (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 214
    c183f <- fixed(0.001); label("CR-CRN rate constant c183f for Rl + R <-> Rl_R (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 215
    c183r <- fixed(0.1); label("CR-CRN rate constant c183r for Rl + R <-> Rl_R (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 216
    c184f <- fixed(1); label("CR-CRN rate constant c184f for Rl_R -> RlP_RP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 217
    c185f <- fixed(0.1); label("CR-CRN rate constant c185f for RlP_RP <-> EGF + RP_RP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 218
    c185r <- fixed(0.01); label("CR-CRN rate constant c185r for RlP_RP <-> EGF + RP_RP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 219
    c186f <- fixed(0.1); label("CR-CRN rate constant c186f for RP_RP <-> RP + RP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 220
    c187r <- fixed(0.01); label("CR-CRN rate constant c187r for RP_RP <-> RP + RP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 221
    c187f <- fixed(1); label("CR-CRN rate constant c187f for RP_R -> RP_RP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 222
    c189f <- fixed(0.001); label("CR-CRN rate constant c189f for RP + R <-> RP_R (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 223
    c189r <- fixed(0.1); label("CR-CRN rate constant c189r for RP + R <-> RP_R (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 224
    c190f <- fixed(0.01); label("CR-CRN rate constant c190f for CDC25CP + RP <-> CDC25CP_RP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 225
    c190r <- fixed(0.1); label("CR-CRN rate constant c190r for CDC25CP + RP <-> CDC25CP_RP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 226
    c191f <- fixed(1); label("CR-CRN rate constant c191f for CDC25CP_RP -> CDC25CP + R (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 227
    c192f <- fixed(0.01); label("CR-CRN rate constant c192f for CDC25CP + RP_RP <-> CDC25CP_RP_RP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 228
    c192r <- fixed(0.1); label("CR-CRN rate constant c192r for CDC25CP + RP_RP <-> CDC25CP_RP_RP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 229
    c193f <- fixed(0.5); label("CR-CRN rate constant c193f for CDC25CP_RP_RP -> CDC25CP + R_R (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 230
    c194f <- fixed(0.001); label("CR-CRN rate constant c194f for R + ERB <-> R_ERB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 231
    c194r <- fixed(0.1); label("CR-CRN rate constant c194r for R + ERB <-> R_ERB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 232
    c195f <- fixed(0.01); label("CR-CRN rate constant c195f for R_ERB + EGF <-> Rl_ERB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 233
    c195r <- fixed(0.1); label("CR-CRN rate constant c195r for R_ERB + EGF <-> Rl_ERB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 234
    c196f <- fixed(1); label("CR-CRN rate constant c196f for Rl_ERB -> RlP_ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 235
    c197f <- fixed(0.1); label("CR-CRN rate constant c197f for RlP_ERBP <-> EGF + RP_ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 236
    c197r <- fixed(0.01); label("CR-CRN rate constant c197r for RlP_ERBP <-> EGF + RP_ERBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 237
    c198f <- fixed(0.1); label("CR-CRN rate constant c198f for RP_ERBP <-> RP + ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 238
    c198r <- fixed(0.01); label("CR-CRN rate constant c198r for RP_ERBP <-> RP + ERBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 239
    c199f <- fixed(0.01); label("CR-CRN rate constant c199f for Rl + ERB <-> Rl_ERB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 240
    c199r <- fixed(0.1); label("CR-CRN rate constant c199r for Rl + ERB <-> Rl_ERB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 241
    c200f <- fixed(0.001); label("CR-CRN rate constant c200f for R + ERBP <-> R_ERBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 242
    c200r <- fixed(0.1); label("CR-CRN rate constant c200r for R + ERBP <-> R_ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 243
    c201f <- fixed(1); label("CR-CRN rate constant c201f for R_ERBP -> RP_ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 244
    c202f <- fixed(0.1); label("CR-CRN rate constant c202f for RlP_ERBP <-> RlP + ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 245
    c202r <- fixed(0.01); label("CR-CRN rate constant c202r for RlP_ERBP <-> RlP + ERBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 246
    c203f <- fixed(0.01); label("CR-CRN rate constant c203f for RP + ERB <-> RP_ERB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 247
    c203r <- fixed(0.1); label("CR-CRN rate constant c203r for RP + ERB <-> RP_ERB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 248
    c204f <- fixed(1); label("CR-CRN rate constant c204f for RP_ERB -> RP_ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 249
    c205f <- fixed(0.01); label("CR-CRN rate constant c205f for ERBP + ERB <-> ERBP_ERB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 250
    c205r <- fixed(0.1); label("CR-CRN rate constant c205r for ERBP + ERB <-> ERBP_ERB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 251
    c207f <- fixed(0.1); label("CR-CRN rate constant c207f for ERBP_ERBP <-> ERBP + ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 252
    c207r <- fixed(0.01); label("CR-CRN rate constant c207r for ERBP_ERBP <-> ERBP + ERBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 253
    c208f <- fixed(0.01); label("CR-CRN rate constant c208f for ERB + ERB <-> ERB_ERB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 254
    c209r <- fixed(0.1); label("CR-CRN rate constant c209r for ERB + ERB <-> ERB_ERB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 255
    c206f <- fixed(1); label("CR-CRN rate constant c206f for ERBP_ERB -> ERBP_ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 256
    c207f_n <- fixed(0.01); label("CR-CRN rate constant c207f_n for CDC25CP + ERBP <-> CDC25CP_ERBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 257
    c208r <- fixed(0.1); label("CR-CRN rate constant c208r for CDC25CP + ERBP <-> CDC25CP_ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 258
    c208f_n <- fixed(0.5); label("CR-CRN rate constant c208f_n for CDC25CP_ERBP -> CDC25CP + ERB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 259
    c210f <- fixed(0.01); label("CR-CRN rate constant c210f for ShP + PTP1E <-> PTP1E_ShP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 260
    c210r <- fixed(0.1); label("CR-CRN rate constant c210r for ShP + PTP1E <-> PTP1E_ShP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 261
    c209f <- fixed(0.005); label("CR-CRN rate constant c209f for PTP1E_ShP -> PTP1E + Shc (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 262
    c211f <- fixed(0.01); label("CR-CRN rate constant c211f for PLCyP + PaseX <-> PLCyP_PaseX (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 263
    c211r <- fixed(0.1); label("CR-CRN rate constant c211r for PLCyP + PaseX <-> PLCyP_PaseX (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 264
    c212f <- fixed(0.01); label("CR-CRN rate constant c212f for PLCyP_PaseX -> PLCy + PaseX (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 265
    c213f <- fixed(0.1); label("CR-CRN rate constant c213f for Rl2P <-> RlP + RlP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 266
    c213r <- fixed(0.01); label("CR-CRN rate constant c213r for Rl2P <-> RlP + RlP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 267
    c214f <- fixed(0.1); label("CR-CRN rate constant c214f for RlP <-> EGF + RP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 268
    c214r <- fixed(0.01); label("CR-CRN rate constant c214r for RlP <-> EGF + RP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 269
    c215f <- fixed(0.01); label("CR-CRN rate constant c215f for CDC25CP + ERBP_ERBP <-> CDC25CP_ERBP_ERBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 270
    c215r <- fixed(0.1); label("CR-CRN rate constant c215r for CDC25CP + ERBP_ERBP <-> CDC25CP_ERBP_ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 271
    c216f <- fixed(0.5); label("CR-CRN rate constant c216f for CDC25CP_ERBP_ERBP -> CDC25CP + ERB_ERB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 272
    c_a_185f <- fixed(0.06); label("CR-CRN rate constant c_a_185f for ERBP + PLCy <-> ERBP_PL (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 273
    c_a_185r <- fixed(0.2); label("CR-CRN rate constant c_a_185r for ERBP + PLCy <-> ERBP_PL (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 274
    c_a_186f <- fixed(1); label("CR-CRN rate constant c_a_186f for ERBP_PL -> ERBP_PLP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 275
    c_a_187f <- fixed(0.3); label("CR-CRN rate constant c_a_187f for ERBP_PLP <-> ERBP + PLCyP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 276
    c_a_187r <- fixed(0.006); label("CR-CRN rate constant c_a_187r for ERBP_PLP <-> ERBP + PLCyP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 277
    c_a_190f <- fixed(0.0015); label("CR-CRN rate constant c_a_190f for ERBP + Grb <-> ERBP_G (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 278
    c_a_190r <- fixed(0.2); label("CR-CRN rate constant c_a_190r for ERBP + Grb <-> ERBP_G (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 279
    c_a_191f <- fixed(0.01); label("CR-CRN rate constant c_a_191f for ERBP_G + SOS <-> ERBP_G_S (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 280
    c_a_191r <- fixed(0.06); label("CR-CRN rate constant c_a_191r for ERBP_G + SOS <-> ERBP_G_S (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 281
    c_a_192f <- fixed(0.15); label("CR-CRN rate constant c_a_192f for ERBP_G_S <-> ERBP + G_S (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 282
    c_a_192r <- fixed(0.0028); label("CR-CRN rate constant c_a_192r for ERBP_G_S <-> ERBP + G_S (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 283
    c_a_194f <- fixed(0.09); label("CR-CRN rate constant c_a_194f for ERBP + Shc <-> ERBP_Sh (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 284
    c_a_194r <- fixed(0.6); label("CR-CRN rate constant c_a_194r for ERBP + Shc <-> ERBP_Sh (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 285
    c_a_195 <- fixed(6); label("CR-CRN rate constant c_a_195 for ERBP_Sh -> ERBP_ShP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 286
    c_a_196f <- fixed(0.3); label("CR-CRN rate constant c_a_196f for ERBP_ShP <-> ShP + ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 287
    c_a_196r <- fixed(0.0009); label("CR-CRN rate constant c_a_196r for ERBP_ShP <-> ShP + ERBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 288
    c_a_197f <- fixed(0.003); label("CR-CRN rate constant c_a_197f for ERBP_ShP + Grb <-> ERBP_ShP_G (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 289
    c_a_197r <- fixed(0.1); label("CR-CRN rate constant c_a_197r for ERBP_ShP + Grb <-> ERBP_ShP_G (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 290
    c_a_198f <- fixed(0.3); label("CR-CRN rate constant c_a_198f for ERBP_ShP_G <-> ERBP + ShP_G (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 291
    c_a_198r <- fixed(0.0009); label("CR-CRN rate constant c_a_198r for ERBP_ShP_G <-> ERBP + ShP_G (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 292
    c_a_199f <- fixed(0.01); label("CR-CRN rate constant c_a_199f for ERBP_ShP_G + SOS <-> ERBP_ShP_G_S (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 293
    c_a_199r <- fixed(0.0214); label("CR-CRN rate constant c_a_199r for ERBP_ShP_G + SOS <-> ERBP_ShP_G_S (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 294
    c_a_200f <- fixed(0.12); label("CR-CRN rate constant c_a_200f for ERBP_ShP_G_S <-> ShP_G_S + ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 295
    c_a_200r <- fixed(0.00024); label("CR-CRN rate constant c_a_200r for ERBP_ShP_G_S <-> ShP_G_S + ERBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 296
    c_a_205f <- fixed(0.009); label("CR-CRN rate constant c_a_205f for ERBP_ShP + G_S <-> ERBP_ShP_G_S (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 297
    c_a_205r <- fixed(0.0429); label("CR-CRN rate constant c_a_205r for ERBP_ShP + G_S <-> ERBP_ShP_G_S (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 298
    c_a_209f <- fixed(0.00475); label("CR-CRN rate constant c_a_209f for ERBP_ShP_G_S + Ras_GDP <-> ERBP_ShP_G_S_Ras_GDP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 299
    c_a_209r <- fixed(0.76); label("CR-CRN rate constant c_a_209r for ERBP_ShP_G_S + Ras_GDP <-> ERBP_ShP_G_S_Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 300
    c_a_210f <- fixed(46.5); label("CR-CRN rate constant c_a_210f for ERBP_ShP_G_S_Ras_GDP <-> ERBP_ShP_G_S_Ras + GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 301
    c_a_210r <- fixed(0.093); label("CR-CRN rate constant c_a_210r for ERBP_ShP_G_S_Ras_GDP <-> ERBP_ShP_G_S_Ras + GDP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 302
    c_a_211f <- fixed(0.003); label("CR-CRN rate constant c_a_211f for ERBP_ShP_G_S_Ras + GTP <-> ERBP_ShP_G_S_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 303
    c_a_211r <- fixed(2.4); label("CR-CRN rate constant c_a_211r for ERBP_ShP_G_S_Ras + GTP <-> ERBP_ShP_G_S_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 304
    c_a_212f <- fixed(806.4); label("CR-CRN rate constant c_a_212f for ERBP_ShP_G_S_Ras_GTP <-> ERBP_ShP_G_S + Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 305
    c_a_212r <- fixed(1.575); label("CR-CRN rate constant c_a_212r for ERBP_ShP_G_S_Ras_GTP <-> ERBP_ShP_G_S + Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 306
    c_a_213f <- fixed(0.15625); label("CR-CRN rate constant c_a_213f for ERBP_ShP_G_S + Ras <-> ERBP_ShP_G_S_Ras (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 307
    c_a_213r <- fixed(0.001); label("CR-CRN rate constant c_a_213r for ERBP_ShP_G_S + Ras <-> ERBP_ShP_G_S_Ras (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 308
    c_a_214f <- fixed(0.0075); label("CR-CRN rate constant c_a_214f for ERBP_G_S + Ras_GDP <-> ERBP_G_S_Ras_GDP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 309
    c_a_214r <- fixed(1.2); label("CR-CRN rate constant c_a_214r for ERBP_G_S + Ras_GDP <-> ERBP_G_S_Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 310
    c_a_215f <- fixed(50); label("CR-CRN rate constant c_a_215f for ERBP_G_S_Ras_GDP <-> ERBP_G_S_Ras + GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 311
    c_a_215r <- fixed(0.1); label("CR-CRN rate constant c_a_215r for ERBP_G_S_Ras_GDP <-> ERBP_G_S_Ras + GDP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 312
    c_a_216f <- fixed(0.1); label("CR-CRN rate constant c_a_216f for ERBP_G_S_Ras + GTP <-> ERBP_G_S_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 313
    c_a_216r <- fixed(80); label("CR-CRN rate constant c_a_216r for ERBP_G_S_Ras + GTP <-> ERBP_G_S_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 314
    c_a_217f <- fixed(640); label("CR-CRN rate constant c_a_217f for ERBP_G_S_Ras_GTP <-> ERBP_G_S + Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 315
    c_a_217r <- fixed(1.25); label("CR-CRN rate constant c_a_217r for ERBP_G_S_Ras_GTP <-> ERBP_G_S + Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 316
    c_a_218f <- fixed(0.25); label("CR-CRN rate constant c_a_218f for ERBP_G_S + Ras <-> ERBP_G_S_Ras (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 317
    c_a_218r <- fixed(0.0016); label("CR-CRN rate constant c_a_218r for ERBP_G_S + Ras <-> ERBP_G_S_Ras (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 318
    c_a_239f <- fixed(0.083); label("CR-CRN rate constant c_a_239f for GAP + ERBP <-> ERBP_GAP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 319
    c_a_239r <- fixed(0.15); label("CR-CRN rate constant c_a_239r for GAP + ERBP <-> ERBP_GAP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 320
    c_a_240f <- fixed(0.01); label("CR-CRN rate constant c_a_240f for Ras_GTP + ERBP_GAP <-> ERBP_GAP_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 321 [KRAS GoF scaled]
    c_a_240r <- fixed(0.03); label("CR-CRN rate constant c_a_240r for Ras_GTP + ERBP_GAP <-> ERBP_GAP_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 322
    c_a_241 <- fixed(1.494); label("CR-CRN rate constant c_a_241 for ERBP_GAP_Ras_GTP -> ERBP_GAP + Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 323 [KRAS GoF scaled]
    c_a_250f <- fixed(0.01); label("CR-CRN rate constant c_a_250f for ERBP_ShP_G_S + ERKPP <-> ERBP_ShP_G_S_ERKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 324
    c_a_250r <- fixed(0.033); label("CR-CRN rate constant c_a_250r for ERBP_ShP_G_S + ERKPP <-> ERBP_ShP_G_S_ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 325
    c_a_251 <- fixed(1); label("CR-CRN rate constant c_a_251 for ERBP_ShP_G_S_ERKPP -> ERBP_ShP_G + ERKPP + SOSP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 326
    c_a_252f <- fixed(0.01); label("CR-CRN rate constant c_a_252f for ERBP_G_S + ERKPP <-> ERBP_G_S_ERKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 327
    c_a_252r <- fixed(0.033); label("CR-CRN rate constant c_a_252r for ERBP_G_S + ERKPP <-> ERBP_G_S_ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 328
    c_a_253 <- fixed(1); label("CR-CRN rate constant c_a_253 for ERBP_G_S_ERKPP -> ERBP_G + SOSP + ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 329
    c_a_256f <- fixed(0.01); label("CR-CRN rate constant c_a_256f for ERBP_G + GAB <-> ERBP_G_GAB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 330
    c_a_256r <- fixed(1); label("CR-CRN rate constant c_a_256r for ERBP_G + GAB <-> ERBP_G_GAB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 331
    c_a_257f <- fixed(0.01); label("CR-CRN rate constant c_a_257f for ERBP_ShP_G + GAB <-> ERBP_ShP_G_GAB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 332
    c_a_257r <- fixed(1); label("CR-CRN rate constant c_a_257r for ERBP_ShP_G + GAB <-> ERBP_ShP_G_GAB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 333
    c_a_258 <- fixed(0.05); label("CR-CRN rate constant c_a_258 for ERBP_G_GAB -> ERBP_G_GABP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 334
    c_a_259 <- fixed(0.05); label("CR-CRN rate constant c_a_259 for ERBP_ShP_G_GAB -> ERBP_ShP_G_GABP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 335
    c_a_260f <- fixed(0.01); label("CR-CRN rate constant c_a_260f for ERBP_G_GABP + PI3K <-> ERBP_G_GABP_PK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 336
    c_a_260r <- fixed(1); label("CR-CRN rate constant c_a_260r for ERBP_G_GABP + PI3K <-> ERBP_G_GABP_PK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 337
    c_a_262 <- fixed(1); label("CR-CRN rate constant c_a_262 for ERBP_G_GABP_PK -> ERBP_G_GABP_PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 338
    c_a_261f <- fixed(0.01); label("CR-CRN rate constant c_a_261f for ERBP_ShP_G_GABP + PI3K <-> ERBP_ShP_G_GABP_PK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 339
    c_a_261r <- fixed(1); label("CR-CRN rate constant c_a_261r for ERBP_ShP_G_GABP + PI3K <-> ERBP_ShP_G_GABP_PK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 340
    c_a_263 <- fixed(1); label("CR-CRN rate constant c_a_263 for ERBP_ShP_G_GABP_PK -> ERBP_ShP_G_GABP_PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 341
    c_a_264f <- fixed(0.083); label("CR-CRN rate constant c_a_264f for ERBP_ShP_G_GABP + GAP <-> ERBP_ShP_G_GABP_GAP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 342
    c_a_264r <- fixed(0.15); label("CR-CRN rate constant c_a_264r for ERBP_ShP_G_GABP + GAP <-> ERBP_ShP_G_GABP_GAP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 343
    c_a_265f <- fixed(0.083); label("CR-CRN rate constant c_a_265f for ERBP_G_GABP + GAP <-> ERBP_G_GABP_GAP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 344
    c_a_265r <- fixed(0.15); label("CR-CRN rate constant c_a_265r for ERBP_G_GABP + GAP <-> ERBP_G_GABP_GAP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 345
    c_a_266f <- fixed(0.6225); label("CR-CRN rate constant c_a_266f for ERBP_G_GABP_GAP + Ras_GTP <-> ERBP_G_GABP_GAP_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 346 [KRAS GoF scaled]
    c_a_266r <- fixed(0.3); label("CR-CRN rate constant c_a_266r for ERBP_G_GABP_GAP + Ras_GTP <-> ERBP_G_GABP_GAP_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 347
    c_a_267 <- fixed(1.494); label("CR-CRN rate constant c_a_267 for ERBP_G_GABP_GAP_Ras_GTP -> ERBP_G_GABP_GAP + Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 348 [KRAS GoF scaled]
    c_a_268f <- fixed(0.6225); label("CR-CRN rate constant c_a_268f for ERBP_ShP_G_GABP_GAP + Ras_GTP <-> ERBP_ShP_G_GABP_GAP_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 349 [KRAS GoF scaled]
    c_a_268r <- fixed(0.3); label("CR-CRN rate constant c_a_268r for ERBP_ShP_G_GABP_GAP + Ras_GTP <-> ERBP_ShP_G_GABP_GAP_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 350
    c_a_269 <- fixed(1.494); label("CR-CRN rate constant c_a_269 for ERBP_ShP_G_GABP_GAP_Ras_GTP -> ERBP_ShP_G_GABP_GAP + Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 351 [KRAS GoF scaled]
    c_a_270f <- fixed(0.01); label("CR-CRN rate constant c_a_270f for ERBP + PI3K <-> ERBP_PK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 352
    c_a_270r <- fixed(1); label("CR-CRN rate constant c_a_270r for ERBP + PI3K <-> ERBP_PK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 353
    c_a_271f <- fixed(1); label("CR-CRN rate constant c_a_271f for ERBP_PK -> ERBP_PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 354
    c_a_272r <- fixed(0.01); label("CR-CRN rate constant c_a_272r for ERBP + PKP <-> ERBP_PKP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 355
    c_a_272f <- fixed(0.1); label("CR-CRN rate constant c_a_272f for ERBP + PKP <-> ERBP_PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 356
    c_a_278f <- fixed(0.001); label("CR-CRN rate constant c_a_278f for ERBP_ShP_G_GABP + PhoA <-> ERBP_ShP_G_GABP_PhoA (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 357
    c_a_278r <- fixed(0.1); label("CR-CRN rate constant c_a_278r for ERBP_ShP_G_GABP + PhoA <-> ERBP_ShP_G_GABP_PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 358
    c_a_280 <- fixed(0.03); label("CR-CRN rate constant c_a_280 for ERBP_ShP_G_GABP_PhoA -> ERBP_ShP_G_GAB + PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 359
    c_a_279f <- fixed(0.001); label("CR-CRN rate constant c_a_279f for ERBP_G_GABP + PhoA <-> ERBP_G_GABP_PhoA (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 360
    c_a_279r <- fixed(0.1); label("CR-CRN rate constant c_a_279r for ERBP_G_GABP + PhoA <-> ERBP_G_GABP_PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 361
    c_a_281 <- fixed(0.03); label("CR-CRN rate constant c_a_281 for ERBP_G_GABP_PhoA -> ERBP_G_GAB + PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 362
    c_a_282f <- fixed(6.25); label("CR-CRN rate constant c_a_282f for ERBP_G_GABP_PKP + PIP2 <-> ERBP_G_GABP_PKP_PIP2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 363
    c_a_282r <- fixed(3.5); label("CR-CRN rate constant c_a_282r for ERBP_G_GABP_PKP + PIP2 <-> ERBP_G_GABP_PKP_PIP2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 364
    c_a_283f <- fixed(6.25); label("CR-CRN rate constant c_a_283f for ERBP_ShP_G_GABP_PKP + PIP2 <-> ERBP_ShP_G_GABP_PKP_PIP2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 365
    c_a_283r <- fixed(3.5); label("CR-CRN rate constant c_a_283r for ERBP_ShP_G_GABP_PKP + PIP2 <-> ERBP_ShP_G_GABP_PKP_PIP2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 366
    c_a_284 <- fixed(25); label("CR-CRN rate constant c_a_284 for ERBP_G_GABP_PKP_PIP2 -> ERBP_G_GABP_PKP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 367
    c_a_285 <- fixed(25); label("CR-CRN rate constant c_a_285 for ERBP_ShP_G_GABP_PKP_PIP2 -> ERBP_ShP_G_GABP_PKP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 368
    c_a_288f <- fixed(25); label("CR-CRN rate constant c_a_288f for ERBP_G_GABP_PKP + PIP3 <-> ERBP_G_GABP_PKP_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 369
    c_a_288r <- fixed(3); label("CR-CRN rate constant c_a_288r for ERBP_G_GABP_PKP + PIP3 <-> ERBP_G_GABP_PKP_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 370
    c_a_289f <- fixed(25); label("CR-CRN rate constant c_a_289f for ERBP_ShP_G_GABP_PKP + PIP3 <-> ERBP_ShP_G_GABP_PKP_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 371
    c_a_289r <- fixed(3); label("CR-CRN rate constant c_a_289r for ERBP_ShP_G_GABP_PKP + PIP3 <-> ERBP_ShP_G_GABP_PKP_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 372
    c_a_290r <- fixed(0.01); label("CR-CRN rate constant c_a_290r for ERBP_ShP_G + GABP <-> ERBP_ShP_G_GABP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 373
    c_a_290f <- fixed(1); label("CR-CRN rate constant c_a_290f for ERBP_ShP_G + GABP <-> ERBP_ShP_G_GABP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 374
    c_a_291r <- fixed(0.01); label("CR-CRN rate constant c_a_291r for ERBP_G + GABP <-> ERBP_G_GABP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 375
    c_a_291f <- fixed(1); label("CR-CRN rate constant c_a_291f for ERBP_G + GABP <-> ERBP_G_GABP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 376
    c_a_297f <- fixed(2.5); label("CR-CRN rate constant c_a_297f for ERBP_G + GAB_PIP3 <-> ERBP_G_GAB_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 377
    c_a_297r <- fixed(1); label("CR-CRN rate constant c_a_297r for ERBP_G + GAB_PIP3 <-> ERBP_G_GAB_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 378
    c_a_299r <- fixed(2.5); label("CR-CRN rate constant c_a_299r for ERBP_ShP_G + GAB_PIP3 <-> ERBP_ShP_G_GAB_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 379
    c_a_299f <- fixed(1); label("CR-CRN rate constant c_a_299f for ERBP_ShP_G + GAB_PIP3 <-> ERBP_ShP_G_GAB_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 380
    c_a_300 <- fixed(0.01); label("CR-CRN rate constant c_a_300 for ERBP_ShP_G_GAB_PIP3 -> ERBP_ShP_G_GABP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 381
    c_a_317f <- fixed(0.001); label("CR-CRN rate constant c_a_317f for ERBP_G_GABP_PKP + PhoB <-> ERBP_G_GABP_PKP_PhoB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 382
    c_a_317r <- fixed(0.038); label("CR-CRN rate constant c_a_317r for ERBP_G_GABP_PKP + PhoB <-> ERBP_G_GABP_PKP_PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 383
    c_a_318 <- fixed(0.595); label("CR-CRN rate constant c_a_318 for ERBP_G_GABP_PKP_PhoB -> ERBP_G_GABP_PK + PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 384
    c_a_319f <- fixed(0.001); label("CR-CRN rate constant c_a_319f for ERBP_ShP_G_GABP_PKP + PhoB <-> ERBP_ShP_G_GABP_PKP_PhoB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 385
    c_a_319r <- fixed(0.038); label("CR-CRN rate constant c_a_319r for ERBP_ShP_G_GABP_PKP + PhoB <-> ERBP_ShP_G_GABP_PKP_PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 386
    c_a_320 <- fixed(0.595); label("CR-CRN rate constant c_a_320 for ERBP_ShP_G_GABP_PKP_PhoB -> ERBP_ShP_G_GABP_PK + PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 387
    c_a_323f <- fixed(2.5); label("CR-CRN rate constant c_a_323f for ERBP_ShP_G_GAB + PIP3 <-> ERBP_ShP_G_GAB_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 388
    c_a_323r <- fixed(1); label("CR-CRN rate constant c_a_323r for ERBP_ShP_G_GAB + PIP3 <-> ERBP_ShP_G_GAB_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 389
    c_a_326f <- fixed(6.25); label("CR-CRN rate constant c_a_326f for ERBP_PKP + PIP2 <-> ERBP_PKP_PIP2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 390
    c_a_326r <- fixed(3.5); label("CR-CRN rate constant c_a_326r for ERBP_PKP + PIP2 <-> ERBP_PKP_PIP2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 391
    c_a_327f <- fixed(2.5); label("CR-CRN rate constant c_a_327f for ERBP_PKP_PIP2 -> ERBP_PKP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 392
    c_a_328f <- fixed(5); label("CR-CRN rate constant c_a_328f for ERBP_ShP_G_GABP_PKP <-> ERBP_ShP_G_GABP + PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 393
    c_a_328r <- fixed(0.05); label("CR-CRN rate constant c_a_328r for ERBP_ShP_G_GABP_PKP <-> ERBP_ShP_G_GABP + PKP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 394
    c_a_329f <- fixed(5); label("CR-CRN rate constant c_a_329f for ERBP_G_GABP_PKP <-> ERBP_G_GABP + PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 395
    c_a_329r <- fixed(0.05); label("CR-CRN rate constant c_a_329r for ERBP_G_GABP_PKP <-> ERBP_G_GABP + PKP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 396
    c_a_330 <- fixed(0.01); label("CR-CRN rate constant c_a_330 for ERBP_G_GAB_PIP3 -> ERBP_G_GABP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 397
    c_a_336f <- fixed(1); label("CR-CRN rate constant c_a_336f for ERBP_G_GAB + PIP3 <-> ERBP_G_GAB_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 398
    c_a_336r <- fixed(2.5); label("CR-CRN rate constant c_a_336r for ERBP_G_GAB + PIP3 <-> ERBP_G_GAB_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 399
    c_b_185f <- fixed(0.06); label("CR-CRN rate constant c_b_185f for ERB3P + PLCy <-> ERB3P_PL (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 400
    c_b_185r <- fixed(0.2); label("CR-CRN rate constant c_b_185r for ERB3P + PLCy <-> ERB3P_PL (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 401
    c_b_186f <- fixed(1); label("CR-CRN rate constant c_b_186f for ERB3P_PL -> ERB3P_PLP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 402
    c_b_187f <- fixed(0.3); label("CR-CRN rate constant c_b_187f for ERB3P_PLP <-> ERB3P + PLCyP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 403
    c_b_187r <- fixed(0.006); label("CR-CRN rate constant c_b_187r for ERB3P_PLP <-> ERB3P + PLCyP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 404
    c_b_190f <- fixed(0.0015); label("CR-CRN rate constant c_b_190f for ERB3P + Grb <-> ERB3P_G (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 405
    c_b_190r <- fixed(0.2); label("CR-CRN rate constant c_b_190r for ERB3P + Grb <-> ERB3P_G (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 406
    c_b_191f <- fixed(0.01); label("CR-CRN rate constant c_b_191f for ERB3P_G + SOS <-> ERB3P_G_S (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 407
    c_b_191r <- fixed(0.06); label("CR-CRN rate constant c_b_191r for ERB3P_G + SOS <-> ERB3P_G_S (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 408
    c_b_192f <- fixed(0.15); label("CR-CRN rate constant c_b_192f for ERB3P_G_S <-> ERB3P + G_S (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 409
    c_b_192r <- fixed(0.0028); label("CR-CRN rate constant c_b_192r for ERB3P_G_S <-> ERB3P + G_S (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 410
    c_b_194f <- fixed(0.09); label("CR-CRN rate constant c_b_194f for ERB3P + Shc <-> ERB3P_Sh (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 411
    c_b_194r <- fixed(0.6); label("CR-CRN rate constant c_b_194r for ERB3P + Shc <-> ERB3P_Sh (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 412
    c_b_195f <- fixed(6); label("CR-CRN rate constant c_b_195f for ERB3P_Sh -> ERB3P_ShP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 413
    c_b_196f <- fixed(0.3); label("CR-CRN rate constant c_b_196f for ERB3P_ShP <-> ShP + ERB3P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 414
    c_b_196r <- fixed(0.0009); label("CR-CRN rate constant c_b_196r for ERB3P_ShP <-> ShP + ERB3P (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 415
    c_b_197f <- fixed(0.003); label("CR-CRN rate constant c_b_197f for ERB3P_ShP + Grb <-> ERB3P_ShP_G (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 416
    c_b_197r <- fixed(0.1); label("CR-CRN rate constant c_b_197r for ERB3P_ShP + Grb <-> ERB3P_ShP_G (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 417
    c_b_198f <- fixed(0.3); label("CR-CRN rate constant c_b_198f for ERB3P_ShP_G <-> ERB3P + ShP_G (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 418
    c_b_198r <- fixed(0.0009); label("CR-CRN rate constant c_b_198r for ERB3P_ShP_G <-> ERB3P + ShP_G (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 419
    c_b_199f <- fixed(0.01); label("CR-CRN rate constant c_b_199f for ERB3P_ShP_G + SOS <-> ERB3P_ShP_G_S (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 420
    c_b_199r <- fixed(0.0214); label("CR-CRN rate constant c_b_199r for ERB3P_ShP_G + SOS <-> ERB3P_ShP_G_S (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 421
    c_b_200f <- fixed(0.12); label("CR-CRN rate constant c_b_200f for ERB3P_ShP_G_S <-> ShP_G_S + ERB3P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 422
    c_b_200r <- fixed(0.00024); label("CR-CRN rate constant c_b_200r for ERB3P_ShP_G_S <-> ShP_G_S + ERB3P (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 423
    c_b_205f <- fixed(0.009); label("CR-CRN rate constant c_b_205f for ERB3P_ShP + G_S <-> ERB3P_ShP_G_S (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 424
    c_b_205r <- fixed(0.0429); label("CR-CRN rate constant c_b_205r for ERB3P_ShP + G_S <-> ERB3P_ShP_G_S (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 425
    c_b_209f <- fixed(0.00475); label("CR-CRN rate constant c_b_209f for ERB3P_ShP_G_S + Ras_GDP <-> ERB3P_Sh_G_S_Ras_GDP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 426
    c_b_209r <- fixed(0.76); label("CR-CRN rate constant c_b_209r for ERB3P_ShP_G_S + Ras_GDP <-> ERB3P_Sh_G_S_Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 427
    c_b_210f <- fixed(46.5); label("CR-CRN rate constant c_b_210f for ERB3P_Sh_G_S_Ras_GDP <-> ERB3P_Sh_G_S_Ras + GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 428
    c_b_210r <- fixed(0.093); label("CR-CRN rate constant c_b_210r for ERB3P_Sh_G_S_Ras_GDP <-> ERB3P_Sh_G_S_Ras + GDP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 429
    c_b_211f <- fixed(0.003); label("CR-CRN rate constant c_b_211f for ERB3P_Sh_G_S_Ras + GTP <-> ERB3P_Sh_G_S_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 430
    c_b_211r <- fixed(2.4); label("CR-CRN rate constant c_b_211r for ERB3P_Sh_G_S_Ras + GTP <-> ERB3P_Sh_G_S_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 431
    c_b_212f <- fixed(806.4); label("CR-CRN rate constant c_b_212f for ERB3P_Sh_G_S_Ras_GTP <-> ERB3P_ShP_G_S + Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 432
    c_b_212r <- fixed(1.575); label("CR-CRN rate constant c_b_212r for ERB3P_Sh_G_S_Ras_GTP <-> ERB3P_ShP_G_S + Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 433
    c_b_213f <- fixed(0.15625); label("CR-CRN rate constant c_b_213f for ERB3P_ShP_G_S + Ras <-> ERB3P_Sh_G_S_Ras (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 434
    c_b_213r <- fixed(0.001); label("CR-CRN rate constant c_b_213r for ERB3P_ShP_G_S + Ras <-> ERB3P_Sh_G_S_Ras (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 435
    c_b_214f <- fixed(0.0075); label("CR-CRN rate constant c_b_214f for ERB3P_G_S + Ras_GDP <-> ERB3P_G_S_Ras_GDP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 436
    c_b_214r <- fixed(1.2); label("CR-CRN rate constant c_b_214r for ERB3P_G_S + Ras_GDP <-> ERB3P_G_S_Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 437
    c_b_215f <- fixed(50); label("CR-CRN rate constant c_b_215f for ERB3P_G_S_Ras_GDP <-> ERB3P_G_S_Ras + GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 438
    c_b_215r <- fixed(0.1); label("CR-CRN rate constant c_b_215r for ERB3P_G_S_Ras_GDP <-> ERB3P_G_S_Ras + GDP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 439
    c_b_216f <- fixed(0.1); label("CR-CRN rate constant c_b_216f for ERB3P_G_S_Ras + GTP <-> ERB3P_G_S_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 440
    c_b_216r <- fixed(80); label("CR-CRN rate constant c_b_216r for ERB3P_G_S_Ras + GTP <-> ERB3P_G_S_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 441
    c_b_217f <- fixed(640); label("CR-CRN rate constant c_b_217f for ERB3P_G_S_Ras_GTP <-> ERB3P_G_S + Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 442
    c_b_217r <- fixed(1.25); label("CR-CRN rate constant c_b_217r for ERB3P_G_S_Ras_GTP <-> ERB3P_G_S + Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 443
    c_b_218f <- fixed(0.25); label("CR-CRN rate constant c_b_218f for ERB3P_G_S + Ras <-> ERB3P_G_S_Ras (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 444
    c_b_218r <- fixed(0.0016); label("CR-CRN rate constant c_b_218r for ERB3P_G_S + Ras <-> ERB3P_G_S_Ras (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 445
    c_b_239f <- fixed(0.083); label("CR-CRN rate constant c_b_239f for GAP + ERB3P <-> ERB3P_GAP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 446
    c_b_239r <- fixed(0.15); label("CR-CRN rate constant c_b_239r for GAP + ERB3P <-> ERB3P_GAP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 447
    c_b_240f <- fixed(0.01); label("CR-CRN rate constant c_b_240f for Ras_GTP + ERB3P_GAP <-> ERB3P_GAP_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 448 [KRAS GoF scaled]
    c_b_240r <- fixed(0.03); label("CR-CRN rate constant c_b_240r for Ras_GTP + ERB3P_GAP <-> ERB3P_GAP_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 449
    c_b_241 <- fixed(1.494); label("CR-CRN rate constant c_b_241 for ERB3P_GAP_Ras_GTP -> ERB3P_GAP + Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 450 [KRAS GoF scaled]
    c_b_250f <- fixed(0.01); label("CR-CRN rate constant c_b_250f for ERB3P_ShP_G_S + ERKPP <-> ERB3P_Sh_G_S_ERKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 451
    c_b_250r <- fixed(0.033); label("CR-CRN rate constant c_b_250r for ERB3P_ShP_G_S + ERKPP <-> ERB3P_Sh_G_S_ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 452
    c_b_251 <- fixed(1); label("CR-CRN rate constant c_b_251 for ERB3P_Sh_G_S_ERKPP -> ERB3P_ShP_G + ERKPP + SOSP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 453
    c_b_252f <- fixed(0.01); label("CR-CRN rate constant c_b_252f for ERB3P_G_S + ERKPP <-> ERB3P_G_S_ERKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 454
    c_b_252r <- fixed(0.033); label("CR-CRN rate constant c_b_252r for ERB3P_G_S + ERKPP <-> ERB3P_G_S_ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 455
    c_b_253 <- fixed(1); label("CR-CRN rate constant c_b_253 for ERB3P_G_S_ERKPP -> ERB3P_G + SOSP + ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 456
    c_b_256f <- fixed(0.01); label("CR-CRN rate constant c_b_256f for ERB3P_G + GAB <-> ERB3P_G_GAB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 457
    c_b_256r <- fixed(1); label("CR-CRN rate constant c_b_256r for ERB3P_G + GAB <-> ERB3P_G_GAB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 458
    c_b_257f <- fixed(0.01); label("CR-CRN rate constant c_b_257f for ERB3P_ShP_G + GAB <-> ERB3P_ShP_G_GAB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 459
    c_b_257r <- fixed(1); label("CR-CRN rate constant c_b_257r for ERB3P_ShP_G + GAB <-> ERB3P_ShP_G_GAB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 460
    c_b_258 <- fixed(0.05); label("CR-CRN rate constant c_b_258 for ERB3P_G_GAB -> ERB3P_G_GABP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 461
    c_b_259 <- fixed(0.05); label("CR-CRN rate constant c_b_259 for ERB3P_ShP_G_GAB -> ERB3P_ShP_G_GABP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 462
    c_b_260f <- fixed(0.01); label("CR-CRN rate constant c_b_260f for ERB3P_G_GABP + PI3K <-> ERB3P_G_GABP_PK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 463
    c_b_260r <- fixed(1); label("CR-CRN rate constant c_b_260r for ERB3P_G_GABP + PI3K <-> ERB3P_G_GABP_PK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 464
    c_b_262 <- fixed(1); label("CR-CRN rate constant c_b_262 for ERB3P_G_GABP_PK -> ERB3P_G_GABP_PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 465
    c_b_261f <- fixed(0.01); label("CR-CRN rate constant c_b_261f for ERB3P_ShP_G_GABP + PI3K <-> ERB3P_ShP_G_GABP_PK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 466
    c_b_261r <- fixed(1); label("CR-CRN rate constant c_b_261r for ERB3P_ShP_G_GABP + PI3K <-> ERB3P_ShP_G_GABP_PK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 467
    c_b_263 <- fixed(1); label("CR-CRN rate constant c_b_263 for ERB3P_ShP_G_GABP_PK -> ERB3P_ShP_G_GABP_PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 468
    c_b_264f <- fixed(0.083); label("CR-CRN rate constant c_b_264f for ERB3P_ShP_G_GABP + GAP <-> ERB3P_ShP_G_GABP_GAP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 469
    c_b_264r <- fixed(0.15); label("CR-CRN rate constant c_b_264r for ERB3P_ShP_G_GABP + GAP <-> ERB3P_ShP_G_GABP_GAP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 470
    c_b_265f <- fixed(0.083); label("CR-CRN rate constant c_b_265f for ERB3P_G_GABP + GAP <-> ERB3P_G_GABP_GAP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 471
    c_b_265r <- fixed(0.15); label("CR-CRN rate constant c_b_265r for ERB3P_G_GABP + GAP <-> ERB3P_G_GABP_GAP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 472
    c_b_266f <- fixed(0.6225); label("CR-CRN rate constant c_b_266f for ERB3P_G_GABP_GAP + Ras_GTP <-> ERB3P_G_GABP_GAP_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 473 [KRAS GoF scaled]
    c_b_266r <- fixed(0.3); label("CR-CRN rate constant c_b_266r for ERB3P_G_GABP_GAP + Ras_GTP <-> ERB3P_G_GABP_GAP_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 474
    c_b_267f <- fixed(1.494); label("CR-CRN rate constant c_b_267f for ERB3P_G_GABP_GAP_Ras_GTP -> ERB3P_G_GABP_GAP + Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 475 [KRAS GoF scaled]
    c_b_268f <- fixed(0.6225); label("CR-CRN rate constant c_b_268f for ERB3P_ShP_G_GABP_GAP + Ras_GTP <-> ERB3P_ShP_G_GABP_GAP_Ras_GTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 476 [KRAS GoF scaled]
    c_b_268r <- fixed(0.3); label("CR-CRN rate constant c_b_268r for ERB3P_ShP_G_GABP_GAP + Ras_GTP <-> ERB3P_ShP_G_GABP_GAP_Ras_GTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 477
    c_b_269 <- fixed(1.494); label("CR-CRN rate constant c_b_269 for ERB3P_ShP_G_GABP_GAP_Ras_GTP -> ERB3P_ShP_G_GABP_GAP + Ras_GDP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 478 [KRAS GoF scaled]
    c_b_270f <- fixed(0.01); label("CR-CRN rate constant c_b_270f for ERB3P + PI3K <-> ERB3P_PK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 479
    c_b_270r <- fixed(1); label("CR-CRN rate constant c_b_270r for ERB3P + PI3K <-> ERB3P_PK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 480
    c_b_271f <- fixed(1); label("CR-CRN rate constant c_b_271f for ERB3P_PK -> ERB3P_PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 481
    c_b_272r <- fixed(0.01); label("CR-CRN rate constant c_b_272r for ERB3P + PKP <-> ERB3P_PKP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 482
    c_b_272f <- fixed(0.1); label("CR-CRN rate constant c_b_272f for ERB3P + PKP <-> ERB3P_PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 483
    c_b_278f <- fixed(0.001); label("CR-CRN rate constant c_b_278f for ERB3P_ShP_G_GABP + PhoA <-> ERB3P_ShP_G_GABP_PhoA (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 484
    c_b_278r <- fixed(0.1); label("CR-CRN rate constant c_b_278r for ERB3P_ShP_G_GABP + PhoA <-> ERB3P_ShP_G_GABP_PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 485
    c_b_280 <- fixed(0.03); label("CR-CRN rate constant c_b_280 for ERB3P_ShP_G_GABP_PhoA -> ERB3P_ShP_G_GAB + PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 486
    c_b_279f <- fixed(0.001); label("CR-CRN rate constant c_b_279f for ERB3P_G_GABP + PhoA <-> ERB3P_G_GABP_PhoA (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 487
    c_b_279r <- fixed(0.1); label("CR-CRN rate constant c_b_279r for ERB3P_G_GABP + PhoA <-> ERB3P_G_GABP_PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 488
    c_b_281 <- fixed(0.03); label("CR-CRN rate constant c_b_281 for ERB3P_G_GABP_PhoA -> ERB3P_G_GAB + PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 489
    c_b_282f <- fixed(6.25); label("CR-CRN rate constant c_b_282f for ERB3P_G_GABP_PKP + PIP2 <-> ERB3P_G_GABP_PKP_PIP2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 490
    c_b_282r <- fixed(3.5); label("CR-CRN rate constant c_b_282r for ERB3P_G_GABP_PKP + PIP2 <-> ERB3P_G_GABP_PKP_PIP2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 491
    c_b_283f <- fixed(6.25); label("CR-CRN rate constant c_b_283f for ERB3P_ShP_G_GABP_PKP + PIP2 <-> ERB3P_ShP_G_GABP_PKP_PIP2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 492
    c_b_283r <- fixed(3.5); label("CR-CRN rate constant c_b_283r for ERB3P_ShP_G_GABP_PKP + PIP2 <-> ERB3P_ShP_G_GABP_PKP_PIP2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 493
    c_b_284 <- fixed(25); label("CR-CRN rate constant c_b_284 for ERB3P_G_GABP_PKP_PIP2 -> ERB3P_G_GABP_PKP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 494
    c_b_285 <- fixed(25); label("CR-CRN rate constant c_b_285 for ERB3P_ShP_G_GABP_PKP_PIP2 -> ERB3P_ShP_G_GABP_PKP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 495
    c_b_290r <- fixed(0.01); label("CR-CRN rate constant c_b_290r for ERB3P_ShP_G + GABP <-> ERB3P_ShP_G_GABP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 496
    c_b_290f <- fixed(1); label("CR-CRN rate constant c_b_290f for ERB3P_ShP_G + GABP <-> ERB3P_ShP_G_GABP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 497
    c_b_291r <- fixed(0.01); label("CR-CRN rate constant c_b_291r for ERB3P_G + GABP <-> ERB3P_G_GABP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 498
    c_b_291f <- fixed(1); label("CR-CRN rate constant c_b_291f for ERB3P_G + GABP <-> ERB3P_G_GABP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 499
    c_b_297f <- fixed(2.5); label("CR-CRN rate constant c_b_297f for ERB3P_G + GAB_PIP3 <-> ERB3P_G_GAB_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 500
    c_b_297r <- fixed(1); label("CR-CRN rate constant c_b_297r for ERB3P_G + GAB_PIP3 <-> ERB3P_G_GAB_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 501
    c_b_299r <- fixed(2.5); label("CR-CRN rate constant c_b_299r for ERB3P_ShP_G + GAB_PIP3 <-> ERB3P_ShP_G_GAB_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 502
    c_b_299f <- fixed(1); label("CR-CRN rate constant c_b_299f for ERB3P_ShP_G + GAB_PIP3 <-> ERB3P_ShP_G_GAB_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 503
    c_b_300 <- fixed(0.01); label("CR-CRN rate constant c_b_300 for ERB3P_ShP_G_GAB_PIP3 -> ERB3P_ShP_G_GABP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 504
    c_b_317f <- fixed(0.001); label("CR-CRN rate constant c_b_317f for ERB3P_G_GABP_PKP + PhoB <-> ERB3P_G_GABP_PKP_PhoB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 505
    c_b_317r <- fixed(0.038); label("CR-CRN rate constant c_b_317r for ERB3P_G_GABP_PKP + PhoB <-> ERB3P_G_GABP_PKP_PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 506
    c_b_318 <- fixed(0.595); label("CR-CRN rate constant c_b_318 for ERB3P_G_GABP_PKP_PhoB -> ERB3P_G_GABP_PK + PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 507
    c_b_319f <- fixed(0.001); label("CR-CRN rate constant c_b_319f for ERB3P_ShP_G_GABP_PKP + PhoB <-> ERB3P_ShP_G_GABP_PKP_PhoB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 508
    c_b_319r <- fixed(0.038); label("CR-CRN rate constant c_b_319r for ERB3P_ShP_G_GABP_PKP + PhoB <-> ERB3P_ShP_G_GABP_PKP_PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 509
    c_b_320 <- fixed(0.595); label("CR-CRN rate constant c_b_320 for ERB3P_ShP_G_GABP_PKP_PhoB -> ERB3P_ShP_G_GABP_PK + PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 510
    c_b_323f <- fixed(2.5); label("CR-CRN rate constant c_b_323f for ERB3P_ShP_G_GAB + PIP3 <-> ERB3P_ShP_G_GAB_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 511
    c_b_323r <- fixed(1); label("CR-CRN rate constant c_b_323r for ERB3P_ShP_G_GAB + PIP3 <-> ERB3P_ShP_G_GAB_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 512
    c_b_326f <- fixed(6.25); label("CR-CRN rate constant c_b_326f for ERB3P_PKP + PIP2 <-> ERB3P_PKP_PIP2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 513
    c_b_326r <- fixed(3.5); label("CR-CRN rate constant c_b_326r for ERB3P_PKP + PIP2 <-> ERB3P_PKP_PIP2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 514
    c_b_327f <- fixed(2.5); label("CR-CRN rate constant c_b_327f for ERB3P_PKP_PIP2 -> ERB3P_PKP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 515
    c_b_328f <- fixed(5); label("CR-CRN rate constant c_b_328f for ERB3P_ShP_G_GABP_PKP <-> ERB3P_ShP_G_GABP + PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 516
    c_b_328r <- fixed(0.05); label("CR-CRN rate constant c_b_328r for ERB3P_ShP_G_GABP_PKP <-> ERB3P_ShP_G_GABP + PKP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 517
    c_b_329f <- fixed(5); label("CR-CRN rate constant c_b_329f for ERB3P_G_GABP_PKP <-> ERB3P_G_GABP + PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 518
    c_b_329r <- fixed(0.05); label("CR-CRN rate constant c_b_329r for ERB3P_G_GABP_PKP <-> ERB3P_G_GABP + PKP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 519
    c_b_330 <- fixed(0.01); label("CR-CRN rate constant c_b_330 for ERB3P_G_GAB_PIP3 -> ERB3P_G_GABP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 520
    c_b_336f <- fixed(1); label("CR-CRN rate constant c_b_336f for ERB3P_G_GAB + PIP3 <-> ERB3P_G_GAB_PIP3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 521
    c_b_336r <- fixed(2.5); label("CR-CRN rate constant c_b_336r for ERB3P_G_GAB + PIP3 <-> ERB3P_G_GAB_PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 522
    c217f <- fixed(0.0001); label("CR-CRN rate constant c217f for R + ERB3 <-> R_ERB3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 523
    c217r <- fixed(0.1); label("CR-CRN rate constant c217r for R + ERB3 <-> R_ERB3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 524
    c218f <- fixed(0.0001); label("CR-CRN rate constant c218f for EGF + R_ERB3 <-> Rl_ERB3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 525
    c218r <- fixed(0.1); label("CR-CRN rate constant c218r for EGF + R_ERB3 <-> Rl_ERB3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 526
    c219f <- fixed(1); label("CR-CRN rate constant c219f for Rl_ERB3 -> RlP_ERB3P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 527
    c220f <- fixed(0.1); label("CR-CRN rate constant c220f for RlP_ERB3P <-> EGF + RP_ERB3P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 528
    c220r <- fixed(0.01); label("CR-CRN rate constant c220r for RlP_ERB3P <-> EGF + RP_ERB3P (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 529
    c221f <- fixed(0.1); label("CR-CRN rate constant c221f for RP_ERB3P <-> RP + ERB3P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 530
    c221r <- fixed(0.01); label("CR-CRN rate constant c221r for RP_ERB3P <-> RP + ERB3P (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 531
    c223f <- fixed(0.001); label("CR-CRN rate constant c223f for Rl + ERB3 <-> Rl_ERB3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 532
    c223r <- fixed(0.1); label("CR-CRN rate constant c223r for Rl + ERB3 <-> Rl_ERB3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 533
    c224f <- fixed(0.001); label("CR-CRN rate constant c224f for ERB3P + R <-> R_ERB3P (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 534
    c224r <- fixed(0.1); label("CR-CRN rate constant c224r for ERB3P + R <-> R_ERB3P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 535
    c226f <- fixed(0.1); label("CR-CRN rate constant c226f for RlP_ERB3P <-> RlP + ERB3P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 536
    c227r_n <- fixed(0.01); label("CR-CRN rate constant c227r_n for RlP_ERB3P <-> RlP + ERB3P (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 537
    c227f <- fixed(0.001); label("CR-CRN rate constant c227f for RP + ERB3 <-> RP_ERB3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 538
    c227r <- fixed(0.1); label("CR-CRN rate constant c227r for RP + ERB3 <-> RP_ERB3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 539
    c228f <- fixed(1); label("CR-CRN rate constant c228f for RP_ERB3 -> RP_ERB3P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 540
    c229f <- fixed(0.0001); label("CR-CRN rate constant c229f for ERB3 + ERB3 <-> ERB3_ERB3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 541
    c229r <- fixed(0.1); label("CR-CRN rate constant c229r for ERB3 + ERB3 <-> ERB3_ERB3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 542
    c230f <- fixed(0.01); label("CR-CRN rate constant c230f for ERB3P + ERB <-> ERB3P_ERB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 543
    c230r <- fixed(0.1); label("CR-CRN rate constant c230r for ERB3P + ERB <-> ERB3P_ERB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 544
    c232f <- fixed(0.1); label("CR-CRN rate constant c232f for ERB3P_ERB3P <-> ERB3P + ERB3P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 545
    c232r <- fixed(0.01); label("CR-CRN rate constant c232r for ERB3P_ERB3P <-> ERB3P + ERB3P (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 546
    c233f <- fixed(0.001); label("CR-CRN rate constant c233f for ERB3 + ERB <-> ERB3_ERB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 547
    c233r <- fixed(0.1); label("CR-CRN rate constant c233r for ERB3 + ERB <-> ERB3_ERB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 548
    c234f <- fixed(0.0001); label("CR-CRN rate constant c234f for EGF + ERB3_ERB <-> EGF_ERB3_ERB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 549
    c234r <- fixed(0.1); label("CR-CRN rate constant c234r for EGF + ERB3_ERB <-> EGF_ERB3_ERB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 550
    c235f <- fixed(0.001); label("CR-CRN rate constant c235f for ERB3 + ERBP <-> ERB3_ERBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 551
    c235r <- fixed(0.1); label("CR-CRN rate constant c235r for ERB3 + ERBP <-> ERB3_ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 552
    c236f <- fixed(1); label("CR-CRN rate constant c236f for ERB3_ERBP -> ERB3P_ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 553
    c237f <- fixed(0.1); label("CR-CRN rate constant c237f for ERB3P_ERBP <-> ERB3P + ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 554
    c237r <- fixed(0.001); label("CR-CRN rate constant c237r for ERB3P_ERBP <-> ERB3P + ERBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 555
    c238f <- fixed(0.0001); label("CR-CRN rate constant c238f for EGF + ERB3 <-> EGF_ERB3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 556
    c238r <- fixed(0.1); label("CR-CRN rate constant c238r for EGF + ERB3 <-> EGF_ERB3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 557
    c239f <- fixed(0.0001); label("CR-CRN rate constant c239f for EGF_ERB3 + R <-> EGF_ERB3_R (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 558
    c239r <- fixed(0.1); label("CR-CRN rate constant c239r for EGF_ERB3 + R <-> EGF_ERB3_R (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 559
    c240f <- fixed(0.0001); label("CR-CRN rate constant c240f for EGF_ERB3 + RP <-> EGF_ERB3_RP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 560
    c240r <- fixed(0.1); label("CR-CRN rate constant c240r for EGF_ERB3 + RP <-> EGF_ERB3_RP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 561
    c241f <- fixed(1); label("CR-CRN rate constant c241f for EGF_ERB3_RP -> EGF_ERB3P_RP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 562
    c242f <- fixed(0.1); label("CR-CRN rate constant c242f for EGF_ERB3P_RP <-> EGF + RP_ERB3P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 563
    c242r <- fixed(0.0001); label("CR-CRN rate constant c242r for EGF_ERB3P_RP <-> EGF + RP_ERB3P (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 564
    c243f <- fixed(0.1); label("CR-CRN rate constant c243f for EGF_ERB3P_RP <-> EGF_ERB3P + RP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 565
    c243r <- fixed(0.0001); label("CR-CRN rate constant c243r for EGF_ERB3P_RP <-> EGF_ERB3P + RP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 566
    c244f <- fixed(0.0001); label("CR-CRN rate constant c244f for EGF_ERB3 + ERBP <-> EGF_ERB3_ERBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 567
    c244r <- fixed(0.1); label("CR-CRN rate constant c244r for EGF_ERB3 + ERBP <-> EGF_ERB3_ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 568
    c245f <- fixed(1); label("CR-CRN rate constant c245f for EGF_ERB3_ERBP -> EGF_ERB3P_ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 569
    c246f <- fixed(0.1); label("CR-CRN rate constant c246f for EGF_ERB3P_ERBP <-> EGF + ERB3P_ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 570
    c246r <- fixed(0.0001); label("CR-CRN rate constant c246r for EGF_ERB3P_ERBP <-> EGF + ERB3P_ERBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 571
    c247f <- fixed(0.0001); label("CR-CRN rate constant c247f for EGF_ERB3 + ERB <-> EGF_ERB3_ERB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 572
    c247r <- fixed(0.1); label("CR-CRN rate constant c247r for EGF_ERB3 + ERB <-> EGF_ERB3_ERB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 573
    c248f <- fixed(0.1); label("CR-CRN rate constant c248f for EGF_ERB3P_ERBP <-> EGF_ERB3P + ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 574
    c248r <- fixed(0.0001); label("CR-CRN rate constant c248r for EGF_ERB3P_ERBP <-> EGF_ERB3P + ERBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 575
    c252f <- fixed(0.0001); label("CR-CRN rate constant c252f for EGF_ERB3 + ERB3 <-> EGF_ERB3_ERB3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 576
    c252r <- fixed(0.1); label("CR-CRN rate constant c252r for EGF_ERB3 + ERB3 <-> EGF_ERB3_ERB3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 577
    c253f <- fixed(0.0001); label("CR-CRN rate constant c253f for EGF + ERB3_ERB3 <-> EGF_ERB3_ERB3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 578
    c253r <- fixed(0.1); label("CR-CRN rate constant c253r for EGF + ERB3_ERB3 <-> EGF_ERB3_ERB3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 579
    c254f <- fixed(0.01); label("CR-CRN rate constant c254f for CDC25CP + ERB3P <-> CDC25CP_ERB3P (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 580
    c254r <- fixed(0.1); label("CR-CRN rate constant c254r for CDC25CP + ERB3P <-> CDC25CP_ERB3P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 581
    c255f <- fixed(0.5); label("CR-CRN rate constant c255f for CDC25CP_ERB3P -> CDC25CP + ERB3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 582
    c256f <- fixed(0.01); label("CR-CRN rate constant c256f for CDC25CP + ERB3P_ERB3P <-> CDC25CP_ERB3P_ERB3P (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 583
    c256r <- fixed(0.1); label("CR-CRN rate constant c256r for CDC25CP + ERB3P_ERB3P <-> CDC25CP_ERB3P_ERB3P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 584
    c257f <- fixed(0.5); label("CR-CRN rate constant c257f for CDC25CP_ERB3P_ERB3P -> CDC25CP + ERB3_ERB3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 585
    c258f <- fixed(0.001); label("CR-CRN rate constant c258f for ERB3P + ERB3 <-> ERB3P_ERB3 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 586
    c258r <- fixed(0.1); label("CR-CRN rate constant c258r for ERB3P + ERB3 <-> ERB3P_ERB3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 587
    c259f <- fixed(0.01); label("CR-CRN rate constant c259f for R_ERB3P + EGF <-> Rl_ERB3P (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 588
    c259r <- fixed(0.1); label("CR-CRN rate constant c259r for R_ERB3P + EGF <-> Rl_ERB3P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 589
    c260f <- fixed(1); label("CR-CRN rate constant c260f for Rl_ERB3P -> RlP_ERB3P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 590
    c261f <- fixed(0.1); label("CR-CRN rate constant c261f for RP_ERB3P <-> ERB3P + RP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 591
    c261r <- fixed(0.01); label("CR-CRN rate constant c261r for RP_ERB3P <-> ERB3P + RP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 592
    c262f <- fixed(0.001); label("CR-CRN rate constant c262f for ERBP_PKP + PhoB <-> ERBP_PKP_PhoB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 593
    c262r <- fixed(0.038); label("CR-CRN rate constant c262r for ERBP_PKP + PhoB <-> ERBP_PKP_PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 594
    c263f <- fixed(0.595); label("CR-CRN rate constant c263f for ERBP_PKP_PhoB -> ERBP_PK + PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 595
    c264f <- fixed(0.001); label("CR-CRN rate constant c264f for ERB3P_PKP + PhoB <-> ERB3P_PKP_PhoB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 596
    c264r <- fixed(0.038); label("CR-CRN rate constant c264r for ERB3P_PKP + PhoB <-> ERB3P_PKP_PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 597
    c265f <- fixed(0.595); label("CR-CRN rate constant c265f for ERB3P_PKP_PhoB -> ERB3P_PK + PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 598
    c266f <- fixed(0.001); label("CR-CRN rate constant c266f for RP_PKP + PhoB <-> RP_PKP_PhoB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 599
    c266r <- fixed(0.038); label("CR-CRN rate constant c266r for RP_PKP + PhoB <-> RP_PKP_PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 600
    c267f <- fixed(0.595); label("CR-CRN rate constant c267f for RP_PKP_PhoB -> RP_PK + PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 601
    c268f <- fixed(1); label("CR-CRN rate constant c268f for ERB_ERB -> ERBP_ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 602
    c269f <- fixed(0.01); label("CR-CRN rate constant c269f for BetaCatenin + Cadh <-> BetaCatenin_Cadh (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 603
    c269r <- fixed(0.01); label("CR-CRN rate constant c269r for BetaCatenin + Cadh <-> BetaCatenin_Cadh (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 604
    c270f <- fixed(0.01); label("CR-CRN rate constant c270f for BetaCatenin_Cadh + PTP <-> BetaCatenin_Cadh_PTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 605
    c270r <- fixed(1); label("CR-CRN rate constant c270r for BetaCatenin_Cadh + PTP <-> BetaCatenin_Cadh_PTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 606
    c271f <- fixed(0.01); label("CR-CRN rate constant c271f for Cadh + PTP <-> Cadh_PTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 607
    c271r <- fixed(1); label("CR-CRN rate constant c271r for Cadh + PTP <-> Cadh_PTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 608
    c272f <- fixed(2.5); label("CR-CRN rate constant c272f for BetaCatenin_Cadh + RP <-> BetaCatenin_Cadh_RP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 609
    c272r <- fixed(1); label("CR-CRN rate constant c272r for BetaCatenin_Cadh + RP <-> BetaCatenin_Cadh_RP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 610
    c273f <- fixed(1); label("CR-CRN rate constant c273f for BetaCatenin_Cadh_RP -> BetaCateninY654 + Cadh + RP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 611
    c274f <- fixed(0.01); label("CR-CRN rate constant c274f for Cadh_PTP + BetaCateninY654 <-> BetaCateninY654_Cadh_PTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 612
    c274r <- fixed(0.1); label("CR-CRN rate constant c274r for Cadh_PTP + BetaCateninY654 <-> BetaCateninY654_Cadh_PTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 613
    c275f <- fixed(1); label("CR-CRN rate constant c275f for BetaCateninY654_Cadh_PTP -> BetaCatenin + Cadh_PTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 614
    c276f <- fixed(0.1); label("CR-CRN rate constant c276f for BetaCatenin_Cadh_PTP <-> BetaCatenin + Cadh_PTP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 615
    c276r <- fixed(0.01); label("CR-CRN rate constant c276r for BetaCatenin_Cadh_PTP <-> BetaCatenin + Cadh_PTP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 616
    c277f <- fixed(2.5); label("CR-CRN rate constant c277f for BetaCatenin_Cadh + ERBP <-> BetaCatenin_Cadh_ERBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 617
    c277r <- fixed(1); label("CR-CRN rate constant c277r for BetaCatenin_Cadh + ERBP <-> BetaCatenin_Cadh_ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 618
    c278f <- fixed(1); label("CR-CRN rate constant c278f for BetaCatenin_Cadh_ERBP -> BetaCateninY654 + Cadh + ERBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 619
    c480f <- fixed(0.01); label("CR-CRN rate constant c480f for TGF + TGF <-> DIMTGF (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 620
    c480r <- fixed(0.01); label("CR-CRN rate constant c480r for TGF + TGF <-> DIMTGF (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 621
    c481f <- fixed(0.01); label("CR-CRN rate constant C481F for DIMTGF + DIMTBRII <-> DIMTGF_DIMTBRII (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 622
    c481r <- fixed(0.03); label("CR-CRN rate constant C481R for DIMTGF + DIMTBRII <-> DIMTGF_DIMTBRII (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 623
    c482f <- fixed(0.01); label("CR-CRN rate constant C482F for DIMTGF_DIMTBRII + DIMTBRI <-> DIMTGF_DIMTBRII_DIMTBRI (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 624
    c482r <- fixed(0.01); label("CR-CRN rate constant C482R for DIMTGF_DIMTBRII + DIMTBRI <-> DIMTGF_DIMTBRII_DIMTBRI (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 625
    c483 <- fixed(0.1); label("CR-CRN rate constant C483 for DIMTGF_DIMTBRII_DIMTBRI -> DIMTGF_DIMTBRII_DIMTBRIP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 626
    c486f <- fixed(0.01); label("CR-CRN rate constant C486F for DIMTGF_DIMTBRII_DIMTBRIP + SMADII <-> DIMTGF_DIMTBRII_DIMTBRIP_SMADII (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 627
    c486r <- fixed(10); label("CR-CRN rate constant C486R for DIMTGF_DIMTBRII_DIMTBRIP + SMADII <-> DIMTGF_DIMTBRII_DIMTBRIP_SMADII (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 628
    c487f <- fixed(0.01); label("CR-CRN rate constant C487F for TBRI + TBRI <-> DIMTBRI (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 629
    c487r <- fixed(0.1); label("CR-CRN rate constant C487R for TBRI + TBRI <-> DIMTBRI (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 630
    c488f <- fixed(0.01); label("CR-CRN rate constant C488F for TBRII + TBRII <-> DIMTBRII (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 631
    c488r <- fixed(0.1); label("CR-CRN rate constant C488R for TBRII + TBRII <-> DIMTBRII (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 632
    c489 <- fixed(1); label("CR-CRN rate constant C489 for DIMTGF_DIMTBRII_DIMTBRIP_SMADII -> DIMTGF_DIMTBRII_DIMTBRIP + SMADIIP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 633
    c490f <- fixed(0.01); label("CR-CRN rate constant C490F for DIMTGF_DIMTBRII_DIMTBRIP + SMADIII <-> DIMTGF_DIMTBRII_DIMTBRIP_SMADIII (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 634
    c490r <- fixed(10); label("CR-CRN rate constant C490R for DIMTGF_DIMTBRII_DIMTBRIP + SMADIII <-> DIMTGF_DIMTBRII_DIMTBRIP_SMADIII (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 635
    c491 <- fixed(1); label("CR-CRN rate constant C491 for DIMTGF_DIMTBRII_DIMTBRIP_SMADIII -> DIMTGF_DIMTBRII_DIMTBRIP + SMADIIIP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 636
    c492f <- fixed(0.01); label("CR-CRN rate constant C492F for DIMTGF_DIMTBRII_DIMTBRIP + TAK <-> DIMTGF_DIMTBRII_DIMTBRIP_TAK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 637
    c492r <- fixed(0.01); label("CR-CRN rate constant C492R for DIMTGF_DIMTBRII_DIMTBRIP + TAK <-> DIMTGF_DIMTBRII_DIMTBRIP_TAK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 638
    c493 <- fixed(10); label("CR-CRN rate constant C493 for DIMTGF_DIMTBRII_DIMTBRIP_TAK -> DIMTGF_DIMTBRII_DIMTBRIP + TAKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 639
    c496f <- fixed(0.01); label("CR-CRN rate constant C496F for NLKP + TCFLEF <-> NLKP_TCFLEF (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 640
    c496r <- fixed(1); label("CR-CRN rate constant C496R for NLKP + TCFLEF <-> NLKP_TCFLEF (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 641
    c497 <- fixed(1); label("CR-CRN rate constant C497 for NLKP_TCFLEF -> NLKP + TCFLEFP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 642
    c498f <- fixed(0.01); label("CR-CRN rate constant C498F for TCFLEFP + Pase8 <-> TCFLEFP_Pase8 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 643
    c498r <- fixed(1); label("CR-CRN rate constant C498R for TCFLEFP + Pase8 <-> TCFLEFP_Pase8 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 644
    c499 <- fixed(0.1); label("CR-CRN rate constant C499 for TCFLEFP_Pase8 -> TCFLEF + Pase8 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 645
    c500f <- fixed(0.01); label("CR-CRN rate constant C500F for TAKP + Pase9 <-> TAKP_Pase9 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 646
    c500r <- fixed(1); label("CR-CRN rate constant C500R for TAKP + Pase9 <-> TAKP_Pase9 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 647
    c501 <- fixed(0.1); label("CR-CRN rate constant C501 for TAKP_Pase9 -> TAK + Pase9 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 648
    c502f <- fixed(0.01); label("CR-CRN rate constant C502F for NLKP + Pase10 <-> NLKP_Pase10 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 649
    c502r <- fixed(1); label("CR-CRN rate constant C502R for NLKP + Pase10 <-> NLKP_Pase10 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 650
    c503 <- fixed(0.1); label("CR-CRN rate constant C503 for NLKP_Pase10 -> NLK + Pase10 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 651
    c504f <- fixed(0.01); label("CR-CRN rate constant C504F for SMADIIP + SMAD4 <-> SMADIIP_SMAD4 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 652
    c504r <- fixed(0.01); label("CR-CRN rate constant C504R for SMADIIP + SMAD4 <-> SMADIIP_SMAD4 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 653
    c505f <- fixed(0.01); label("CR-CRN rate constant C505F for SMADIIIP + SMAD4 <-> SMADIIIP_SMAD4 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 654
    c505r <- fixed(0.01); label("CR-CRN rate constant C505R for SMADIIIP + SMAD4 <-> SMADIIIP_SMAD4 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 655
    c510f <- fixed(0.01); label("CR-CRN rate constant C510F for TCFLEF + BetaCatenin <-> TCFLEF_BetaCatenin (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 656
    c510r <- fixed(10); label("CR-CRN rate constant C510R for TCFLEF + BetaCatenin <-> TCFLEF_BetaCatenin (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 657
    c511f <- fixed(0.01); label("CR-CRN rate constant C511F for SMADIIIP + PP1A <-> SMADIIIP_PP1A (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 658
    c511r <- fixed(10); label("CR-CRN rate constant C511R for SMADIIIP + PP1A <-> SMADIIIP_PP1A (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 659
    c512 <- fixed(0.1); label("CR-CRN rate constant C512 for SMADIIIP_PP1A -> SMADIII + PP1A (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 660
    c513f <- fixed(0.01); label("CR-CRN rate constant C513F for SMADIIP + PP1A <-> SMADIIP_PP1A (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 661
    c514r <- fixed(10); label("CR-CRN rate constant C514R for SMADIIP + PP1A <-> SMADIIP_PP1A (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 662
    c514 <- fixed(0.1); label("CR-CRN rate constant C514 for SMADIIP_PP1A -> SMADII + PP1A (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 663
    c515f <- fixed(0.01); label("CR-CRN rate constant C515F for TCFLEF + BetaCateninY654 <-> TCFLEF_BetaCateninY654 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 664
    c515r <- fixed(10); label("CR-CRN rate constant C515R for TCFLEF + BetaCateninY654 <-> TCFLEF_BetaCateninY654 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 665
    c516f <- fixed(0.01); label("CR-CRN rate constant C516F for TCFLEF_BetaCateninY654 + TFBS <-> TCFLEF_BetaCateninY654_TFBS (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 666
    c516r <- fixed(0.01); label("CR-CRN rate constant C516R for TCFLEF_BetaCateninY654 + TFBS <-> TCFLEF_BetaCateninY654_TFBS (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 667
    c517f <- fixed(0.01); label("CR-CRN rate constant C517F for TCFLEF_BetaCatenin + TFBS <-> TCFLEF_BetaCatenin_TFBS (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 668
    c517r <- fixed(0.02); label("CR-CRN rate constant C517R for TCFLEF_BetaCatenin + TFBS <-> TCFLEF_BetaCatenin_TFBS (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 669
    c518f <- fixed(0.01); label("CR-CRN rate constant C518F for DIMTGF_DIMTBRII + DIMTBRIP <-> DIMTGF_DIMTBRII_DIMTBRIP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 670
    c518r <- fixed(0.1); label("CR-CRN rate constant C518R for DIMTGF_DIMTBRII + DIMTBRIP <-> DIMTGF_DIMTBRII_DIMTBRIP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 671
    c519f <- fixed(0.01); label("CR-CRN rate constant C519F for DIMTBRIP + PP1C <-> DIMTBRIP_PP1C (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 672
    c519r <- fixed(1); label("CR-CRN rate constant C519R for DIMTBRIP + PP1C <-> DIMTBRIP_PP1C (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 673
    c520 <- fixed(0.5); label("CR-CRN rate constant C520 for DIMTBRIP_PP1C -> DIMTBRI + PP1C (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 674
    c521f <- fixed(0.01); label("CR-CRN rate constant C521F for SMADIIP_SMAD4 + TFBSI <-> SMADIIP_SMAD4_TFBSI (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 675
    c521r <- fixed(0.1); label("CR-CRN rate constant C521R for SMADIIP_SMAD4 + TFBSI <-> SMADIIP_SMAD4_TFBSI (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 676
    c522f <- fixed(0.01); label("CR-CRN rate constant C522F for SMADIIIP_SMAD4 + TFBSI <-> SMADIIIP_SMAD4_TFBSI (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 677
    c522r <- fixed(0.1); label("CR-CRN rate constant C522R for SMADIIIP_SMAD4 + TFBSI <-> SMADIIIP_SMAD4_TFBSI (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 678
    c523f <- fixed(0.001); label("CR-CRN rate constant C523F for Ras_GTP + PI3K <-> Ras_GTP_PK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 679
    c523r <- fixed(15); label("CR-CRN rate constant C523R for Ras_GTP + PI3K <-> Ras_GTP_PK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 680
    c524 <- fixed(0.1); label("CR-CRN rate constant C524 for Ras_GTP_PK -> Ras_GTP_PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 681
    c525r <- fixed(15); label("CR-CRN rate constant C525R for Ras_GTP_PKP <-> Ras_GTP + PKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 682
    c525f <- fixed(0.001); label("CR-CRN rate constant C525F for Ras_GTP_PKP <-> Ras_GTP + PKP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 683
    c526f <- fixed(0.625); label("CR-CRN rate constant C526F for Ras_GTP_PKP + PIP2 <-> Ras_GTP_PKP_PIP2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 684
    c526r <- fixed(10); label("CR-CRN rate constant C526R for Ras_GTP_PKP + PIP2 <-> Ras_GTP_PKP_PIP2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 685
    kf_rasgtppkp_phob_528 <- fixed(0.01); label("CR-CRN rate constant C528F for Ras_GTP_PKP + PhoB <-> Ras_GTP_PKP_PhoB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 686
    kr_rasgtppkp_phob_528 <- fixed(1); label("CR-CRN rate constant C528R for Ras_GTP_PKP + PhoB <-> Ras_GTP_PKP_PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 687
    c528 <- fixed(0.5); label("CR-CRN rate constant C528 for Ras_GTP_PKP_PhoB -> Ras_GTP + PI3K + PhoB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 688
    c527 <- fixed(2.5); label("CR-CRN rate constant C527 for Ras_GTP_PKP_PIP2 -> Ras_GTP_PKP + PIP3 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 689
    kf_erkpp_ap1_528 <- fixed(0.01); label("CR-CRN rate constant c528f for ERKPP + AP1 <-> ERKPP_AP1 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 690
    kr_erkpp_ap1_528 <- fixed(10); label("CR-CRN rate constant c528r for ERKPP + AP1 <-> ERKPP_AP1 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 691
    c529 <- fixed(1); label("CR-CRN rate constant c529 for ERKPP_AP1 -> ERKPP + AP1P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 692
    c530f <- fixed(0.01); label("CR-CRN rate constant c530f for AP1P + Pase12 <-> AP1P_Pase12 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 693
    c530r <- fixed(0.1); label("CR-CRN rate constant c530r for AP1P + Pase12 <-> AP1P_Pase12 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 694
    c531 <- fixed(1); label("CR-CRN rate constant c531 for AP1P_Pase12 -> AP1 + Pase12 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 695
    c532f <- fixed(0.01); label("CR-CRN rate constant c532f for AP1 + TFBSII <-> AP1_TFBSII (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 696
    c532r <- fixed(7); label("CR-CRN rate constant c532r for AP1 + TFBSII <-> AP1_TFBSII (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 697
    c533f <- fixed(0.01); label("CR-CRN rate constant c533f for AP1P + TFBSII <-> AP1P_TFBSII (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 698
    c533r <- fixed(0.35); label("CR-CRN rate constant c533r for AP1P + TFBSII <-> AP1P_TFBSII (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 699
    c534f <- fixed(0.01); label("CR-CRN rate constant c534f for WNT + FRZ <-> WNT_FRZ (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 700
    c534r <- fixed(0.04); label("CR-CRN rate constant c534r for WNT + FRZ <-> WNT_FRZ (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 701
    c535f <- fixed(0.01); label("CR-CRN rate constant c535f for WNT_FRZ + LRP6 <-> WNT_FRZ_LRP6 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 702
    c535r <- fixed(0.04); label("CR-CRN rate constant c535r for WNT_FRZ + LRP6 <-> WNT_FRZ_LRP6 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 703
    c536f <- fixed(0.01); label("CR-CRN rate constant c536f for WNT_FRZ_LRP6 + DVL <-> WNT_FRZ_LRP6_DVL (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 704
    c536r <- fixed(0.04); label("CR-CRN rate constant c536r for WNT_FRZ_LRP6 + DVL <-> WNT_FRZ_LRP6_DVL (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 705
    c537f <- fixed(0.01); label("CR-CRN rate constant c537f for AXN + GSK <-> AXN_GSK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 706
    c537r <- fixed(0.1); label("CR-CRN rate constant c537r for AXN + GSK <-> AXN_GSK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 707
    c538 <- fixed(1); label("CR-CRN rate constant c538 for AXN_GSK -> AXNP_GSK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 708
    c539f <- fixed(0.01); label("CR-CRN rate constant c539f for AXNP_GSK + APC <-> AXNP_GSK_APC (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 709
    c539r <- fixed(0.1); label("CR-CRN rate constant c539r for AXNP_GSK + APC <-> AXNP_GSK_APC (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 710
    c540 <- fixed(1); label("CR-CRN rate constant c540 for AXNP_GSK_APC -> AXNP_GSK_APCP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 711
    c541f <- fixed(0.01); label("CR-CRN rate constant c541f for WNT_FRZ_LRP6_DVL + GSK <-> WNT_FRZ_LRP6_DVL_GSK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 712
    c541r <- fixed(0.04); label("CR-CRN rate constant c541r for WNT_FRZ_LRP6_DVL + GSK <-> WNT_FRZ_LRP6_DVL_GSK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 713
    c542 <- fixed(1); label("CR-CRN rate constant c542 for WNT_FRZ_LRP6_DVL_GSK -> WNT_FRZ_LRP6P_DVL_GSK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 714
    c543f <- fixed(0.01); label("CR-CRN rate constant c543f for WNT_FRZ_LRP6P_DVL_GSK + AXN <-> WNT_FRZ_LRP6P_DVL_GSK_AXN (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 715
    c543r <- fixed(0.04); label("CR-CRN rate constant c543r for WNT_FRZ_LRP6P_DVL_GSK + AXN <-> WNT_FRZ_LRP6P_DVL_GSK_AXN (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 716
    c544f <- fixed(0.01); label("CR-CRN rate constant c544f for AXNP_GSK_APCP + BetaCatenin <-> AXNP_GSK_APCP_BetaCatenin (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 717
    c544r <- fixed(0.1); label("CR-CRN rate constant c544r for AXNP_GSK_APCP + BetaCatenin <-> AXNP_GSK_APCP_BetaCatenin (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 718
    c545 <- fixed(1); label("CR-CRN rate constant c545 for AXNP_GSK_APCP_BetaCatenin -> AXNP_GSK_APCP + BetaCateninP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 719
    c546 <- fixed(1); label("CR-CRN rate constant c546 for BetaCateninP -> null (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 720
    c547 <- fixed(0.05); label("CR-CRN rate constant c547 for BetaCatenin_generator -> BetaCatenin (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 721
    c548f <- fixed(0.01); label("CR-CRN rate constant c548f for WNT_FRZ_LRP6P_DVL_GSK + PhoE <-> WNT_FRZ_LRP6P_DVL_GSK_PhoE (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 722
    c548r <- fixed(0.1); label("CR-CRN rate constant c548r for WNT_FRZ_LRP6P_DVL_GSK + PhoE <-> WNT_FRZ_LRP6P_DVL_GSK_PhoE (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 723
    c549 <- fixed(0.5); label("CR-CRN rate constant c549 for WNT_FRZ_LRP6P_DVL_GSK_PhoE -> WNT_FRZ_LRP6_DVL + GSK + PhoE (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 724
    c550f <- fixed(0.01); label("CR-CRN rate constant c550f for AXNP_GSK + PhoE <-> AXNP_GSK_PhoE (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 725
    c550r <- fixed(0.1); label("CR-CRN rate constant c550r for AXNP_GSK + PhoE <-> AXNP_GSK_PhoE (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 726
    c551 <- fixed(0.5); label("CR-CRN rate constant c551 for AXNP_GSK_PhoE -> AXN + GSK + PhoE (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 727
    c552f <- fixed(0.01); label("CR-CRN rate constant c552f for BetaCateninP + PhoE <-> BetaCateninP_PhoE (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 728
    c552r <- fixed(0.1); label("CR-CRN rate constant c552r for BetaCateninP + PhoE <-> BetaCateninP_PhoE (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 729
    c553 <- fixed(1); label("CR-CRN rate constant c553 for BetaCateninP_PhoE -> BetaCatenin + PhoE (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 730
    c554r <- fixed(0.1); label("CR-CRN rate constant c554r for AXNP_GSK <-> AXNP + GSK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 731
    c554f <- fixed(0.01); label("CR-CRN rate constant c554f for AXNP_GSK <-> AXNP + GSK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 732
    c555f <- fixed(0.01); label("CR-CRN rate constant c555f for AXNP + PhoE <-> AXNP_PhoE (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 733
    c555r <- fixed(0.1); label("CR-CRN rate constant c555r for AXNP + PhoE <-> AXNP_PhoE (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 734
    c556 <- fixed(1); label("CR-CRN rate constant c556 for AXNP_PhoE -> AXN + PhoE (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 735
    c557r <- fixed(0.1); label("CR-CRN rate constant c557r for AXNP_GSK_APCP <-> AXNP_GSK + APCP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 736
    c557f <- fixed(0.01); label("CR-CRN rate constant c557f for AXNP_GSK_APCP <-> AXNP_GSK + APCP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 737
    c558f <- fixed(0.01); label("CR-CRN rate constant c558f for APCP + PhoE <-> APCP_PhoE (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 738
    c558r <- fixed(0.1); label("CR-CRN rate constant c558r for APCP + PhoE <-> APCP_PhoE (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 739
    c559 <- fixed(1); label("CR-CRN rate constant c559 for APCP_PhoE -> APC + PhoE (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 740
    c560 <- fixed(10); label("CR-CRN rate constant c560 for PIP2_generator -> PIP2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 741
    c561f <- fixed(0.01); label("CR-CRN rate constant c561f for PIP2 + PLCyP <-> PIP2_PLCyP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 742
    c561r <- fixed(10); label("CR-CRN rate constant c561r for PIP2 + PLCyP <-> PIP2_PLCyP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 743
    c562 <- fixed(0.001); label("CR-CRN rate constant c562 for PIP2_PLCyP -> IP3 + DAG + PLCyP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 744
    c563f <- fixed(0.01); label("CR-CRN rate constant c563f for DAG + PKC <-> DAG_PKC (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 745
    c563r <- fixed(0.1); label("CR-CRN rate constant c563r for DAG + PKC <-> DAG_PKC (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 746
    c565 <- fixed(1e-05); label("CR-CRN rate constant c565 for IP3 -> null (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 747
    c566 <- fixed(1e-05); label("CR-CRN rate constant c566 for DAG -> null (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 748
    c567f <- fixed(0.01); label("CR-CRN rate constant c567f for DAG_PKC + Raf <-> DAG_PKC_Raf (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 749
    c567r <- fixed(0.1); label("CR-CRN rate constant c567r for DAG_PKC + Raf <-> DAG_PKC_Raf (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 750
    c568 <- fixed(10); label("CR-CRN rate constant c568 for DAG_PKC_Raf -> DAG + PKC + [Raf*] (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 751
    c569f <- fixed(0.01); label("CR-CRN rate constant c569f for WNT_FRZ_LRP6 + TAK <-> WNT_FRZ_LRP6_TAK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 752
    c569r <- fixed(10); label("CR-CRN rate constant c569r for WNT_FRZ_LRP6 + TAK <-> WNT_FRZ_LRP6_TAK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 753
    c570 <- fixed(0.1); label("CR-CRN rate constant c570 for WNT_FRZ_LRP6_TAK -> WNT_FRZ_LRP6 + TAKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 754
    c571f <- fixed(0.01); label("CR-CRN rate constant c571f for TAKP + TAB <-> TAKP_TAB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 755
    c571r <- fixed(10); label("CR-CRN rate constant c571r for TAKP + TAB <-> TAKP_TAB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 756
    c572f <- fixed(0.01); label("CR-CRN rate constant c572f for TAKP_TAB + NLK <-> TAKP_TAB_NLK (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 757
    c572r <- fixed(10); label("CR-CRN rate constant c572r for TAKP_TAB + NLK <-> TAKP_TAB_NLK (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 758
    c573 <- fixed(1); label("CR-CRN rate constant c573 for TAKP_TAB_NLK -> TAKP_TAB + NLKP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 759
    c578f <- fixed(0.01); label("CR-CRN rate constant c578f for GROUCHO + TCFLEF <-> GROUCHO_TCFLEF (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 760
    c578r <- fixed(10); label("CR-CRN rate constant c578r for GROUCHO + TCFLEF <-> GROUCHO_TCFLEF (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 761
    c579f <- fixed(0.01); label("CR-CRN rate constant c579f for GROUCHO_TCFLEF + TFBS <-> GROUCHO_TCFLEF_TFBS (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 762
    c579r <- fixed(1); label("CR-CRN rate constant c579r for GROUCHO_TCFLEF + TFBS <-> GROUCHO_TCFLEF_TFBS (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 763
    c581f <- fixed(0.01); label("CR-CRN rate constant c581f for APC + BetaCatenin <-> APC_BetaCatenin (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 764
    c581r <- fixed(12); label("CR-CRN rate constant c581r for APC + BetaCatenin <-> APC_BetaCatenin (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 765
    c582f <- fixed(0.01); label("CR-CRN rate constant c582f for SMAD4 + TCFLEF <-> SMAD4_TCFLEF (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 766
    c582r <- fixed(1); label("CR-CRN rate constant c582r for SMAD4 + TCFLEF <-> SMAD4_TCFLEF (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 767
    c583f <- fixed(0.01); label("CR-CRN rate constant c583f for SMAD4_TCFLEF + TFBS <-> SMAD4_TCFLEF_TFBS (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 768
    c583r <- fixed(1); label("CR-CRN rate constant c583r for SMAD4_TCFLEF + TFBS <-> SMAD4_TCFLEF_TFBS (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 769
    c584 <- fixed(0.0004); label("CR-CRN rate constant c584 for PIP2 -> null (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 770
    c587 <- fixed(1e-07); label("CR-CRN rate constant c587 for BetaCatenin -> null (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 771
    c591 <- fixed(0.0001); label("CR-CRN rate constant c591 for PIP3 -> null (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 772
    c593f <- fixed(0.01); label("CR-CRN rate constant c593f for AXNP_GSK + BetaCatenin <-> AXNP_GSK_BetaCatenin (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 773
    c593r <- fixed(10000); label("CR-CRN rate constant c593r for AXNP_GSK + BetaCatenin <-> AXNP_GSK_BetaCatenin (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 774
    c594 <- fixed(1); label("CR-CRN rate constant c594 for AXNP_GSK_BetaCatenin -> AXNP_GSK + BetaCateninP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 775
    c596f <- fixed(0.01); label("CR-CRN rate constant c596f for G_S + ERKPP <-> G_S_ERKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 776
    c596r <- fixed(0.033); label("CR-CRN rate constant c596r for G_S + ERKPP <-> G_S_ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 777
    c597 <- fixed(1); label("CR-CRN rate constant c597 for G_S_ERKPP -> Grb + SOSP + ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 778
    c598f <- fixed(0.01); label("CR-CRN rate constant c598f for AKTP + MDM2 <-> AKTP_MDM2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 779
    c598r <- fixed(0.1); label("CR-CRN rate constant c598r for AKTP + MDM2 <-> AKTP_MDM2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 780
    c599 <- fixed(0.1); label("CR-CRN rate constant c599 for AKTP_MDM2 -> AKTP + MDM2P (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 781
    c600f <- fixed(0.01); label("CR-CRN rate constant c600f for MDM2P + TP53 <-> MDM2P_TP53 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 782
    c600r <- fixed(0.1); label("CR-CRN rate constant c600r for MDM2P + TP53 <-> MDM2P_TP53 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 783
    c601 <- fixed(1); label("CR-CRN rate constant c601 for MDM2P_TP53 -> MDM2P + TP53U (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 784
    c601u <- fixed(1); label("CR-CRN rate constant c601U for TP53U -> null (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 785
    c602 <- fixed(0.05); label("CR-CRN rate constant c602 for TP53_generator -> TP53 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 786
    c603f <- fixed(0.01); label("CR-CRN rate constant c603f for MDM2P + Pho13 <-> MDM2P_Pho13 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 787
    c603r <- fixed(0.1); label("CR-CRN rate constant c603r for MDM2P + Pho13 <-> MDM2P_Pho13 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 788
    c604 <- fixed(1); label("CR-CRN rate constant c604 for MDM2P_Pho13 -> MDM2 + Pho13 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 789
    c605f <- fixed(0.01); label("CR-CRN rate constant c605f for TP53 + TFBSIV <-> TP53_TFBSIV (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 790
    c605r <- fixed(0.1); label("CR-CRN rate constant c605r for TP53 + TFBSIV <-> TP53_TFBSIV (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 791
    c606f <- fixed(0.01); label("CR-CRN rate constant c606f for RP_ShP_G_GABP + ERKPP <-> RP_ShP_G_GABP_ERKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 792
    c606r <- fixed(0.1); label("CR-CRN rate constant c606r for RP_ShP_G_GABP + ERKPP <-> RP_ShP_G_GABP_ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 793
    c607 <- fixed(1); label("CR-CRN rate constant c607 for RP_ShP_G_GABP_ERKPP -> RP_ShP_G + GABPP + ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 794
    c608f <- fixed(0.01); label("CR-CRN rate constant c608f for RP_G_GABP + ERKPP <-> RP_G_GABP_ERKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 795
    c608r <- fixed(0.1); label("CR-CRN rate constant c608r for RP_G_GABP + ERKPP <-> RP_G_GABP_ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 796
    c609 <- fixed(1); label("CR-CRN rate constant c609 for RP_G_GABP_ERKPP -> RP_G + GABPP + ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 797
    c610f <- fixed(0.01); label("CR-CRN rate constant c610f for ERBP_ShP_G_GABP + ERKPP <-> ERBP_ShP_G_GABP_ERKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 798
    c610r <- fixed(0.1); label("CR-CRN rate constant c610r for ERBP_ShP_G_GABP + ERKPP <-> ERBP_ShP_G_GABP_ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 799
    c611 <- fixed(1); label("CR-CRN rate constant c611 for ERBP_ShP_G_GABP_ERKPP -> ERBP_ShP_G + GABPP + ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 800
    c612f <- fixed(0.01); label("CR-CRN rate constant c612f for ERBP_G_GABP + ERKPP <-> ERBP_G_GABP_ERKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 801
    c612r <- fixed(0.1); label("CR-CRN rate constant c612r for ERBP_G_GABP + ERKPP <-> ERBP_G_GABP_ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 802
    c613 <- fixed(1); label("CR-CRN rate constant c613 for ERBP_G_GABP_ERKPP -> ERBP_G + GABPP + ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 803
    c614f <- fixed(0.01); label("CR-CRN rate constant c614f for ERB3P_G_GABP + ERKPP <-> ERB3P_G_GABP_ERKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 804
    c614r <- fixed(0.1); label("CR-CRN rate constant c614r for ERB3P_G_GABP + ERKPP <-> ERB3P_G_GABP_ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 805
    c615 <- fixed(1); label("CR-CRN rate constant c615 for ERB3P_G_GABP_ERKPP -> ERB3P_G + GABPP + ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 806
    c616f <- fixed(0.01); label("CR-CRN rate constant c616f for ERB3P_ShP_G_GABP + ERKPP <-> ERB3P_ShP_G_GABP_ERKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 807
    c616r <- fixed(0.1); label("CR-CRN rate constant c616r for ERB3P_ShP_G_GABP + ERKPP <-> ERB3P_ShP_G_GABP_ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 808
    c617 <- fixed(1); label("CR-CRN rate constant c617 for ERB3P_ShP_G_GABP_ERKPP -> ERB3P_ShP_G + GABPP + ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 809
    c618f <- fixed(0.01); label("CR-CRN rate constant c618f for GABP + ERKPP <-> GABP_ERKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 810
    c618r <- fixed(0.1); label("CR-CRN rate constant c618r for GABP + ERKPP <-> GABP_ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 811
    c619f <- fixed(0.01); label("CR-CRN rate constant c619f for GABPP + PhoA <-> GABPP_PhoA (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 812
    c619r <- fixed(0.1); label("CR-CRN rate constant c619r for GABPP + PhoA <-> GABPP_PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 813
    c620 <- fixed(1); label("CR-CRN rate constant c620 for GABPP_PhoA -> GABP + PhoA (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 814
    c621 <- fixed(1); label("CR-CRN rate constant c621 for GABP_ERKPP -> GABPP + ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 815
    c622f <- fixed(0.01); label("CR-CRN rate constant c622f for ARF + MDM2 <-> ARF_MDM2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 816
    c622r <- fixed(0.001); label("CR-CRN rate constant c622r for ARF + MDM2 <-> ARF_MDM2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 817
    c623f <- fixed(0.01); label("CR-CRN rate constant c623f for CYCLIND1 + CDK4 <-> CYCLIND1_CDK4 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 818
    c623r <- fixed(0.1); label("CR-CRN rate constant c623r for CYCLIND1 + CDK4 <-> CYCLIND1_CDK4 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 819
    c624f <- fixed(0.01); label("CR-CRN rate constant c624f for CYCLINE + CDK2 <-> CYCLINE_CDK2 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 820
    c624r <- fixed(0.1); label("CR-CRN rate constant c624r for CYCLINE + CDK2 <-> CYCLINE_CDK2 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 821
    c625f <- fixed(0.01); label("CR-CRN rate constant c625f for E2F + DP1 <-> E2F_DP1 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 822
    c625r <- fixed(0.1); label("CR-CRN rate constant c625r for E2F + DP1 <-> E2F_DP1 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 823
    c626f <- fixed(0.01); label("CR-CRN rate constant c626f for E2F_DP1 + RB <-> E2F_DP1_RB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 824
    c626r <- fixed(0.1); label("CR-CRN rate constant c626r for E2F_DP1 + RB <-> E2F_DP1_RB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 825
    c627f <- fixed(0.01); label("CR-CRN rate constant c627f for CYCLIND1_CDK4 + RB <-> CYCLIND1_CDK4_RB (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 826
    c627r <- fixed(0.1); label("CR-CRN rate constant c627r for CYCLIND1_CDK4 + RB <-> CYCLIND1_CDK4_RB (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 827
    c628 <- fixed(1); label("CR-CRN rate constant c628 for CYCLIND1_CDK4_RB -> CYCLIND1_CDK4 + RBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 828
    c629f <- fixed(0.01); label("CR-CRN rate constant c629f for CYCLINE_CDK2 + RBP <-> CYCLINE_CDK2_RBP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 829
    c629r <- fixed(0.1); label("CR-CRN rate constant c629r for CYCLINE_CDK2 + RBP <-> CYCLINE_CDK2_RBP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 830
    c630 <- fixed(1); label("CR-CRN rate constant c630 for CYCLINE_CDK2_RBP -> CYCLINE_CDK2 + RBPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 831
    c631f <- fixed(0.01); label("CR-CRN rate constant c631f for RBPP + Pho14 <-> RBPP_Pho14 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 832
    c631r <- fixed(0.1); label("CR-CRN rate constant c631r for RBPP + Pho14 <-> RBPP_Pho14 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 833
    c632 <- fixed(1); label("CR-CRN rate constant c632 for RBPP_Pho14 -> RBP + Pho14 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 834
    c633f <- fixed(0.01); label("CR-CRN rate constant c633f for RBP + Pho14 <-> RBP_Pho14 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 835
    c633r <- fixed(0.1); label("CR-CRN rate constant c633r for RBP + Pho14 <-> RBP_Pho14 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 836
    c634 <- fixed(1); label("CR-CRN rate constant c634 for RBP_Pho14 -> RB + Pho14 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 837
    c635f <- fixed(0.01); label("CR-CRN rate constant c635f for E2F_DP1_RB + TFBSV <-> E2F_DP1_RB_TFBSV (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 838
    c635r <- fixed(0.1); label("CR-CRN rate constant c635r for E2F_DP1_RB + TFBSV <-> E2F_DP1_RB_TFBSV (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 839
    c636f <- fixed(0.01); label("CR-CRN rate constant c636f for E2F_DP1 + TFBSV <-> E2F_DP1_TFBSV (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 840
    c636r <- fixed(0.1); label("CR-CRN rate constant c636r for E2F_DP1 + TFBSV <-> E2F_DP1_TFBSV (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 841
    c637f <- fixed(0.01); label("CR-CRN rate constant c637f for CYCLIND1_CDK4 + P16 <-> CYCLIND1_CDK4_P16 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 842
    c637r <- fixed(0.1); label("CR-CRN rate constant c637r for CYCLIND1_CDK4 + P16 <-> CYCLIND1_CDK4_P16 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 843
    c642f <- fixed(0.01); label("CR-CRN rate constant c642f for CDC25C + ERKPP <-> CDC25C_ERKPP (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 844
    c642r <- fixed(0.01); label("CR-CRN rate constant c642r for CDC25C + ERKPP <-> CDC25C_ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 845
    c643 <- fixed(10); label("CR-CRN rate constant c643 for CDC25C_ERKPP -> CDC25CP + ERKPP (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 846
    c644f <- fixed(0.01); label("CR-CRN rate constant c644f for CDC25CP + Pho16 <-> CDC25CP_Pho16 (1/(nM*s))") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 847
    c644r <- fixed(10); label("CR-CRN rate constant c644r for CDC25CP + Pho16 <-> CDC25CP_Pho16 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 848
    c645 <- fixed(0.1); label("CR-CRN rate constant c645 for CDC25CP_Pho16 -> CDC25C + Pho16 (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 849
    cbcy_deg <- fixed(5.79e-06); label("CR-CRN rate constant cbcy_deg for BetaCateninY654 -> null (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 850
    tp53_deg <- fixed(5.79e-06); label("CR-CRN rate constant tp53_deg for TP53 -> null (1/s)") # CRC_CRN_nodrug_complete.mat CMIM.rates idx 851

    # Base CR-CRN nonzero physiological initial and constant boundary concentrations (81 species)
    init_r <- fixed(100); label("Physiological initial concentration of R (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 1
    init_egf <- fixed(0.01); label("Constant boundary concentration of EGF (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 2
    init_plcy <- fixed(105); label("Physiological initial concentration of PLCy (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 6
    init_grb <- fixed(85); label("Physiological initial concentration of Grb (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 10
    init_sos <- fixed(10); label("Physiological initial concentration of SOS (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 12
    init_shc <- fixed(100); label("Physiological initial concentration of Shc (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 15
    init_ras <- fixed(85); label("Physiological initial concentration of Ras (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 24
    init_gdp <- fixed(500); label("Constant boundary concentration of GDP (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 25
    init_gtp <- fixed(10000); label("Constant boundary concentration of GTP (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 26
    init_raf <- fixed(50); label("Physiological initial concentration of Raf (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 34
    init_pase1 <- fixed(50); label("Physiological initial concentration of Pase1 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 37
    init_mek <- fixed(200); label("Physiological initial concentration of MEK (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 39
    init_pase2 <- fixed(50); label("Physiological initial concentration of Pase2 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 44
    init_erk <- fixed(200); label("Physiological initial concentration of ERK (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 47
    init_pase3 <- fixed(100); label("Physiological initial concentration of Pase3 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 52
    init_gap <- fixed(12); label("Physiological initial concentration of GAP (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 55
    init_pase5 <- fixed(50); label("Physiological initial concentration of Pase5 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 61
    init_gab <- fixed(50); label("Physiological initial concentration of GAB (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 64
    init_pten <- fixed(50); label("Physiological initial concentration of PTEN (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 80
    init_phoa <- fixed(100); label("Physiological initial concentration of PhoA (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 83
    init_akt <- fixed(100); label("Physiological initial concentration of AKT (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 90
    init_pdk1 <- fixed(100); label("Physiological initial concentration of PDK1 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 96
    init_takt <- fixed(50); label("Physiological initial concentration of TAKT (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 99
    init_gsk <- fixed(50); label("Physiological initial concentration of GSK (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 101
    init_phob <- fixed(50); label("Physiological initial concentration of PhoB (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 103
    init_phoc <- fixed(20); label("Physiological initial concentration of PhoC (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 109
    init_pi3k <- fixed(200); label("Physiological initial concentration of PI3K (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 110
    init_apc <- fixed(100); label("Physiological initial concentration of APC (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 115
    init_phoe <- fixed(10); label("Physiological initial concentration of PhoE (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 117
    init_ptp <- fixed(100); label("Physiological initial concentration of PTP (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 124
    init_erb <- fixed(1); label("Physiological initial concentration of ERB (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 125
    init_ptp1e <- fixed(50); label("Physiological initial concentration of PTP1E (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 137
    init_pasex <- fixed(50); label("Physiological initial concentration of PaseX (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 139
    init_erb3 <- fixed(1); label("Physiological initial concentration of ERB3 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 226
    init_cadh <- fixed(50); label("Physiological initial concentration of Cadh (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 253
    init_tgf <- fixed(0.01); label("Constant boundary concentration of TGF (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 261
    init_pp1c <- fixed(10); label("Physiological initial concentration of PP1C (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 268
    init_smadii <- fixed(25); label("Physiological initial concentration of SMADII (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 269
    init_tbri <- fixed(100); label("Physiological initial concentration of TBRI (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 271
    init_tbrii <- fixed(100); label("Physiological initial concentration of TBRII (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 272
    init_smadiii <- fixed(5); label("Physiological initial concentration of SMADIII (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 274
    init_tak <- fixed(25); label("Physiological initial concentration of TAK (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 277
    init_nlk <- fixed(50); label("Physiological initial concentration of NLK (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 280
    init_tcflef <- fixed(15); label("Physiological initial concentration of TCFLEF (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 282
    init_pase8 <- fixed(10); label("Physiological initial concentration of Pase8 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 285
    init_pase9 <- fixed(10); label("Physiological initial concentration of Pase9 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 287
    init_pase10 <- fixed(10); label("Physiological initial concentration of Pase10 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 290
    init_smad4 <- fixed(25); label("Physiological initial concentration of SMAD4 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 291
    init_pp1a <- fixed(10); label("Physiological initial concentration of PP1A (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 294
    init_tfbs <- fixed(0.00166); label("Physiological initial concentration of TFBS (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 296
    init_ap1 <- fixed(10); label("Physiological initial concentration of AP1 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 310
    init_pase12 <- fixed(20); label("Physiological initial concentration of Pase12 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 313
    init_tfbsii <- fixed(0.00083); label("Physiological initial concentration of TFBSII (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 315
    init_wnt <- fixed(0.01); label("Constant boundary concentration of WNT (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 318
    init_frz <- fixed(100); label("Physiological initial concentration of FRZ (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 319
    init_lrp6 <- fixed(100); label("Physiological initial concentration of LRP6 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 321
    init_dvl <- fixed(100); label("Physiological initial concentration of DVL (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 323
    init_axn <- fixed(0.02); label("Physiological initial concentration of AXN (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 325
    init_beta_catenin_generator <- fixed(0.01); label("Constant boundary concentration of BetaCatenin_generator (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 335
    init_pip2_generator <- fixed(0.01); label("Constant boundary concentration of PIP2_generator (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 343
    init_pkc <- fixed(50); label("Physiological initial concentration of PKC (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 347
    init_tab <- fixed(25); label("Physiological initial concentration of TAB (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 350
    init_groucho <- fixed(25); label("Physiological initial concentration of GROUCHO (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 353
    init_tfbsi <- fixed(0.00083); label("Physiological initial concentration of TFBSI (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 357
    init_mdm2 <- fixed(10); label("Physiological initial concentration of MDM2 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 363
    init_tp53_generator <- fixed(0.1); label("Constant boundary concentration of TP53_generator (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 369
    init_pho13 <- fixed(50); label("Physiological initial concentration of Pho13 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 370
    init_tfbsiv <- fixed(0.00083); label("Physiological initial concentration of TFBSIV (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 371
    init_arf <- fixed(10); label("Physiological initial concentration of ARF (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 383
    init_cyclind1 <- fixed(10); label("Physiological initial concentration of CYCLIND1 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 385
    init_cdk4 <- fixed(10); label("Physiological initial concentration of CDK4 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 386
    init_cycline <- fixed(10); label("Physiological initial concentration of CYCLINE (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 388
    init_cdk2 <- fixed(10); label("Physiological initial concentration of CDK2 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 389
    init_rb <- fixed(10); label("Physiological initial concentration of RB (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 391
    init_e2f <- fixed(10); label("Physiological initial concentration of E2F (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 394
    init_dp1 <- fixed(10); label("Physiological initial concentration of DP1 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 395
    init_pho14 <- fixed(10); label("Physiological initial concentration of Pho14 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 400
    init_tfbsv <- fixed(0.000834); label("Physiological initial concentration of TFBSV (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 403
    init_p16 <- fixed(10); label("Physiological initial concentration of P16 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 406
    init_pho16 <- fixed(5); label("Physiological initial concentration of Pho16 (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 408
    init_cdc25c <- fixed(50); label("Physiological initial concentration of CDC25C (nM)") # CRC_CRN_nodrug_complete.mat CMIM.species idx 409
  })

  model({
    # Constant boundary species (is_constant == 1 in CRC_CRN_nodrug_complete.mat)
    EGF <- init_egf
    GDP <- init_gdp
    GTP <- init_gtp
    TGF <- init_tgf
    WNT <- init_wnt
    BetaCatenin_generator <- init_beta_catenin_generator
    PIP2_generator <- init_pip2_generator
    TP53_generator <- init_tp53_generator

    # Base CR-CRN mass-action reaction fluxes (851 fluxes; f_odefun_MIM.m)
    v_1 <- c1f * R * EGF
    v_2 <- c1r * Rl
    v_3 <- c2f * Rl * Rl
    v_4 <- c2r * Rl2
    v_5 <- c3f * Rl2
    v_6 <- c5f * RP * PLCy
    v_7 <- c5r * RP_PL
    v_8 <- c6f * RP_PL
    v_9 <- c7f * RP_PLP
    v_10 <- c7r * RP * PLCyP
    v_11 <- c10f * RP * Grb
    v_12 <- c10r * RP_G
    v_13 <- c11f * RP_G * SOS
    v_14 <- c11r * RP_G_S
    v_15 <- c12f * RP_G_S
    v_16 <- c12r * RP * G_S
    v_17 <- c13f * G_S
    v_18 <- c13r * Grb * SOS
    v_19 <- c14f * RP * Shc
    v_20 <- c14r * RP_Sh
    v_21 <- k_rp_sh_rp_shp * RP_Sh
    v_22 <- c16f * RP_ShP
    v_23 <- c16r * ShP * RP
    v_24 <- c17f * RP_ShP * Grb
    v_25 <- c17r * RP_ShP_G
    v_26 <- c18f * RP_ShP_G
    v_27 <- c18r * RP * ShP_G
    v_28 <- c19f * RP_ShP_G * SOS
    v_29 <- c19r * RP_ShP_G_S
    v_30 <- c20f * RP_ShP_G_S
    v_31 <- c20r * ShP_G_S * RP
    v_32 <- c21f * ShP_G * SOS
    v_33 <- c21r * ShP_G_S
    v_34 <- c22f * ShP * Grb
    v_35 <- c22r * ShP_G
    v_36 <- c24f * ShP_G_S
    v_37 <- c24r * ShP * G_S
    v_38 <- c25f * RP_ShP * G_S
    v_39 <- c25r * RP_ShP_G_S
    v_40 <- c26f * Ras_GDP
    v_41 <- c26r * Ras * GDP
    v_42 <- c27f * Ras * GTP
    v_43 <- c27r * Ras_GTP
    v_44 <- (kras_gof_scale * c28) * Ras_GTP
    v_45 <- c29f * RP_ShP_G_S * Ras_GDP
    v_46 <- c29r * RP_ShP_G_S_Ras_GDP
    v_47 <- c30f * RP_ShP_G_S_Ras_GDP
    v_48 <- c30r * RP_ShP_G_S_Ras * GDP
    v_49 <- c31f * RP_ShP_G_S_Ras * GTP
    v_50 <- c31r * RP_ShP_G_S_Ras_GTP
    v_51 <- c32f * RP_ShP_G_S_Ras_GTP
    v_52 <- c32r * RP_ShP_G_S * Ras_GTP
    v_53 <- c33f * RP_ShP_G_S * Ras
    v_54 <- c33r * RP_ShP_G_S_Ras
    v_55 <- c34f * RP_G_S * Ras_GDP
    v_56 <- c34r * RP_G_S_Ras_GDP
    v_57 <- c35f * RP_G_S_Ras_GDP
    v_58 <- c35r * RP_G_S_Ras * GDP
    v_59 <- c36f * RP_G_S_Ras * GTP
    v_60 <- c36r * RP_G_S_Ras_GTP
    v_61 <- c37f * RP_G_S_Ras_GTP
    v_62 <- c37r * RP_G_S * Ras_GTP
    v_63 <- c38f * RP_G_S * Ras
    v_64 <- c38r * RP_G_S_Ras
    v_65 <- c39f * Raf * Ras_GTP
    v_66 <- c39r * Raf_Ras_GTP
    v_67 <- c40f * Raf_Ras_GTP
    v_68 <- c41f * Raf_star * Pase1
    v_69 <- c41r * Raf_star_Pase1
    v_70 <- c42 * Raf_star_Pase1
    v_71 <- c43f * MEK * Raf_star
    v_72 <- c43r * MEK_Raf_star
    v_73 <- c44 * MEK_Raf_star
    v_74 <- c45f * MEKP * Raf_star
    v_75 <- c45r * MEKP_Raf_star
    v_76 <- c46 * MEKP_Raf_star
    v_77 <- c47f * MEKPP * Pase2
    v_78 <- c47r * MEKPP_Pase2
    v_79 <- c48 * MEKPP_Pase2
    v_80 <- c49f * MEKP * Pase2
    v_81 <- c49r * MEKP_Pase2
    v_82 <- c50 * MEKP_Pase2
    v_83 <- c51f * ERK * MEKPP
    v_84 <- c51r * ERK_MEKPP
    v_85 <- c52 * ERK_MEKPP
    v_86 <- c53f * ERKP * MEKPP
    v_87 <- c53r * ERKP_MEKPP
    v_88 <- c54 * ERKP_MEKPP
    v_89 <- c55f * ERKPP * Pase3
    v_90 <- c55r * ERKPP_Pase3
    v_91 <- c56 * ERKPP_Pase3
    v_92 <- c57f * ERKP * Pase3
    v_93 <- c57r * ERKP_Pase3
    v_94 <- c58 * ERKP_Pase3
    v_95 <- c59f * GAP * RP
    v_96 <- c59r * RP_GAP
    v_97 <- (kras_gof_scale * c60f) * Ras_GTP * RP_GAP
    v_98 <- c60r * RP_GAP_Ras_GTP
    v_99 <- (kras_gof_scale * c61) * RP_GAP_Ras_GTP
    v_100 <- c70f * RP_ShP_G_S * ERKPP
    v_101 <- c70r * RP_ShP_G_S_ERKPP
    v_102 <- c71 * RP_ShP_G_S_ERKPP
    v_103 <- c72f * RP_G_S * ERKPP
    v_104 <- c72r * RP_G_S_ERKPP
    v_105 <- c73 * RP_G_S_ERKPP
    v_106 <- c74f * SOSP * Pase5
    v_107 <- c74r * SOSP_Pase5
    v_108 <- c75 * SOSP_Pase5
    v_109 <- c76f * RP_G * GAB
    v_110 <- c76r * RP_G_GAB
    v_111 <- c77f * RP_ShP_G * GAB
    v_112 <- c77r * RP_ShP_G_GAB
    v_113 <- c78 * RP_G_GAB
    v_114 <- c79 * RP_ShP_G_GAB
    v_115 <- c80f * RP_G_GABP * PI3K
    v_116 <- c80r * RP_G_GABP_PK
    v_117 <- c82 * RP_G_GABP_PK
    v_118 <- c81f * RP_ShP_G_GABP * PI3K
    v_119 <- c81r * RP_ShP_G_GABP_PK
    v_120 <- c83 * RP_ShP_G_GABP_PK
    v_121 <- c84f * RP_ShP_G_GABP * GAP
    v_122 <- c84r * RP_ShP_G_GABP_GAP
    v_123 <- c85f * RP_G_GABP * GAP
    v_124 <- c85r * RP_G_GABP_GAP
    v_125 <- (kras_gof_scale * c86f) * RP_G_GABP_GAP * Ras_GTP
    v_126 <- c86r * RP_G_GABP_GAP_Ras_GTP
    v_127 <- (kras_gof_scale * c87) * RP_G_GABP_GAP_Ras_GTP
    v_128 <- (kras_gof_scale * c88f) * RP_ShP_G_GABP_GAP * Ras_GTP
    v_129 <- c88r * RP_ShP_G_GABP_GAP_Ras_GTP
    v_130 <- (kras_gof_scale * c89) * RP_ShP_G_GABP_GAP_Ras_GTP
    v_131 <- c90f * RP * PI3K
    v_132 <- c90r * RP_PK
    v_133 <- c91 * RP_PK
    v_134 <- c92f * RP * PKP
    v_135 <- c92r * RP_PKP
    v_136 <- c93f * PIP3 * PTEN
    v_137 <- c93r * PIP3_PTEN
    v_138 <- c94 * PIP3_PTEN
    v_139 <- c95f * PKP * PIP2
    v_140 <- c95r * PKP_PIP2
    v_141 <- c96 * PKP_PIP2
    v_142 <- c98f * RP_ShP_G_GABP * PhoA
    v_143 <- c98r * RP_ShP_G_GABP_PhoA
    v_144 <- c100 * RP_ShP_G_GABP_PhoA
    v_145 <- c99f * RP_G_GABP * PhoA
    v_146 <- c99r * RP_G_GABP_PhoA
    v_147 <- c101 * RP_G_GABP_PhoA
    v_148 <- c102f * RP_G_GABP_PKP * PIP2
    v_149 <- c102r * RP_G_GABP_PKP_PIP2
    v_150 <- c103f * RP_ShP_G_GABP_PKP * PIP2
    v_151 <- c103r * RP_ShP_G_GABP_PKP_PIP2
    v_152 <- c104 * RP_G_GABP_PKP_PIP2
    v_153 <- c105 * RP_ShP_G_GABP_PKP_PIP2
    v_154 <- c110f * RP_ShP_G * GABP
    v_155 <- c110r * RP_ShP_G_GABP
    v_156 <- c111f * RP_G * GABP
    v_157 <- c111r * RP_G_GABP
    v_158 <- c112f * GABP * PhoA
    v_159 <- c112r * GABP_PhoA
    v_160 <- c113 * GABP_PhoA
    v_161 <- c114f * AKT * PIP3
    v_162 <- c114r * AKT_PIP3
    v_163 <- c115f * GAB * PIP3
    v_164 <- c115r * GAB_PIP3
    v_165 <- c116f * GABP * PIP3
    v_166 <- c116r * GABP_PIP3
    v_167 <- c117f * RP_G * GAB_PIP3
    v_168 <- c117r * RP_G_GAB_PIP3
    v_169 <- c119f * RP_ShP_G * GAB_PIP3
    v_170 <- c119r * RP_ShP_G_GAB_PIP3
    v_171 <- c120 * RP_ShP_G_GAB_PIP3
    v_172 <- c124f * AKT_PIP3 * PDK1
    v_173 <- c124r * AKT_PIP3_PDK1
    v_174 <- c123 * AKT_PIP3_PDK1
    v_175 <- c129f * AKTP * TAKT
    v_176 <- c129r * AKTP_TAKT
    v_177 <- c130 * AKTP_TAKT
    v_178 <- c135f * PKP * PhoB
    v_179 <- c135r * PKP_PhoB
    v_180 <- c136 * PKP_PhoB
    v_181 <- c137f * RP_G_GABP_PKP * PhoB
    v_182 <- c137r * RP_G_GABP_PKP_PhoB
    v_183 <- c138 * RP_G_GABP_PKP_PhoB
    v_184 <- c139f * RP_ShP_G_GABP_PKP * PhoB
    v_185 <- c139r * RP_ShP_G_GABP_PKP_PhoB
    v_186 <- c140 * RP_ShP_G_GABP_PKP_PhoB
    v_187 <- c143f * RP_ShP_G_GAB * PIP3
    v_188 <- c143r * RP_ShP_G_GAB_PIP3
    v_189 <- c146f * RP_PKP * PIP2
    v_190 <- c146r * RP_PKP_PIP2
    v_191 <- c147f * RP_PKP_PIP2
    v_192 <- c148f * RP_ShP_G_GABP_PKP
    v_193 <- c148r * RP_ShP_G_GABP * PKP
    v_194 <- c149f * RP_G_GABP_PKP
    v_195 <- c149r * RP_G_GABP * PKP
    v_196 <- c150 * RP_G_GAB_PIP3
    v_197 <- c151f * GSKP * PhoC
    v_198 <- c151r * GSKP_PhoC
    v_199 <- c152 * GSKP_PhoC
    v_200 <- c156f * RP_G_GAB * PIP3
    v_201 <- c156r * RP_G_GAB_PIP3
    v_202 <- c157f * Raf_star * AKTP
    v_203 <- c157r * Raf_star_AKTP
    v_204 <- c158 * Raf_star_AKTP
    v_205 <- c159f * Raf_star2 * Pase1
    v_206 <- c159r * Raf_star2_Pase1
    v_207 <- c160 * Raf_star2_Pase1
    v_208 <- c170f * AKTP * GSK
    v_209 <- c170r * AKTP_GSK
    v_210 <- c171 * AKTP_GSK
    v_211 <- c181f * R * R
    v_212 <- c181r * R_R
    v_213 <- c182f * EGF * R_R
    v_214 <- c182r * Rl_R
    v_215 <- c183f * Rl * R
    v_216 <- c183r * Rl_R
    v_217 <- c184f * Rl_R
    v_218 <- c185f * RlP_RP
    v_219 <- c185r * EGF * RP_RP
    v_220 <- c186f * RP_RP
    v_221 <- c187r * RP * RP
    v_222 <- c187f * RP_R
    v_223 <- c189f * RP * R
    v_224 <- c189r * RP_R
    v_225 <- c190f * CDC25CP * RP
    v_226 <- c190r * CDC25CP_RP
    v_227 <- c191f * CDC25CP_RP
    v_228 <- c192f * CDC25CP * RP_RP
    v_229 <- c192r * CDC25CP_RP_RP
    v_230 <- c193f * CDC25CP_RP_RP
    v_231 <- c194f * R * ERB
    v_232 <- c194r * R_ERB
    v_233 <- c195f * R_ERB * EGF
    v_234 <- c195r * Rl_ERB
    v_235 <- c196f * Rl_ERB
    v_236 <- c197f * RlP_ERBP
    v_237 <- c197r * EGF * RP_ERBP
    v_238 <- c198f * RP_ERBP
    v_239 <- c198r * RP * ERBP
    v_240 <- c199f * Rl * ERB
    v_241 <- c199r * Rl_ERB
    v_242 <- c200f * R * ERBP
    v_243 <- c200r * R_ERBP
    v_244 <- c201f * R_ERBP
    v_245 <- c202f * RlP_ERBP
    v_246 <- c202r * RlP * ERBP
    v_247 <- c203f * RP * ERB
    v_248 <- c203r * RP_ERB
    v_249 <- c204f * RP_ERB
    v_250 <- c205f * ERBP * ERB
    v_251 <- c205r * ERBP_ERB
    v_252 <- c207f * ERBP_ERBP
    v_253 <- c207r * ERBP * ERBP
    v_254 <- c208f * ERB * ERB
    v_255 <- c209r * ERB_ERB
    v_256 <- c206f * ERBP_ERB
    v_257 <- c207f_n * CDC25CP * ERBP
    v_258 <- c208r * CDC25CP_ERBP
    v_259 <- c208f_n * CDC25CP_ERBP
    v_260 <- c210f * ShP * PTP1E
    v_261 <- c210r * PTP1E_ShP
    v_262 <- c209f * PTP1E_ShP
    v_263 <- c211f * PLCyP * PaseX
    v_264 <- c211r * PLCyP_PaseX
    v_265 <- c212f * PLCyP_PaseX
    v_266 <- c213f * Rl2P
    v_267 <- c213r * RlP * RlP
    v_268 <- c214f * RlP
    v_269 <- c214r * EGF * RP
    v_270 <- c215f * CDC25CP * ERBP_ERBP
    v_271 <- c215r * CDC25CP_ERBP_ERBP
    v_272 <- c216f * CDC25CP_ERBP_ERBP
    v_273 <- c_a_185f * ERBP * PLCy
    v_274 <- c_a_185r * ERBP_PL
    v_275 <- c_a_186f * ERBP_PL
    v_276 <- c_a_187f * ERBP_PLP
    v_277 <- c_a_187r * ERBP * PLCyP
    v_278 <- c_a_190f * ERBP * Grb
    v_279 <- c_a_190r * ERBP_G
    v_280 <- c_a_191f * ERBP_G * SOS
    v_281 <- c_a_191r * ERBP_G_S
    v_282 <- c_a_192f * ERBP_G_S
    v_283 <- c_a_192r * ERBP * G_S
    v_284 <- c_a_194f * ERBP * Shc
    v_285 <- c_a_194r * ERBP_Sh
    v_286 <- c_a_195 * ERBP_Sh
    v_287 <- c_a_196f * ERBP_ShP
    v_288 <- c_a_196r * ShP * ERBP
    v_289 <- c_a_197f * ERBP_ShP * Grb
    v_290 <- c_a_197r * ERBP_ShP_G
    v_291 <- c_a_198f * ERBP_ShP_G
    v_292 <- c_a_198r * ERBP * ShP_G
    v_293 <- c_a_199f * ERBP_ShP_G * SOS
    v_294 <- c_a_199r * ERBP_ShP_G_S
    v_295 <- c_a_200f * ERBP_ShP_G_S
    v_296 <- c_a_200r * ShP_G_S * ERBP
    v_297 <- c_a_205f * ERBP_ShP * G_S
    v_298 <- c_a_205r * ERBP_ShP_G_S
    v_299 <- c_a_209f * ERBP_ShP_G_S * Ras_GDP
    v_300 <- c_a_209r * ERBP_ShP_G_S_Ras_GDP
    v_301 <- c_a_210f * ERBP_ShP_G_S_Ras_GDP
    v_302 <- c_a_210r * ERBP_ShP_G_S_Ras * GDP
    v_303 <- c_a_211f * ERBP_ShP_G_S_Ras * GTP
    v_304 <- c_a_211r * ERBP_ShP_G_S_Ras_GTP
    v_305 <- c_a_212f * ERBP_ShP_G_S_Ras_GTP
    v_306 <- c_a_212r * ERBP_ShP_G_S * Ras_GTP
    v_307 <- c_a_213f * ERBP_ShP_G_S * Ras
    v_308 <- c_a_213r * ERBP_ShP_G_S_Ras
    v_309 <- c_a_214f * ERBP_G_S * Ras_GDP
    v_310 <- c_a_214r * ERBP_G_S_Ras_GDP
    v_311 <- c_a_215f * ERBP_G_S_Ras_GDP
    v_312 <- c_a_215r * ERBP_G_S_Ras * GDP
    v_313 <- c_a_216f * ERBP_G_S_Ras * GTP
    v_314 <- c_a_216r * ERBP_G_S_Ras_GTP
    v_315 <- c_a_217f * ERBP_G_S_Ras_GTP
    v_316 <- c_a_217r * ERBP_G_S * Ras_GTP
    v_317 <- c_a_218f * ERBP_G_S * Ras
    v_318 <- c_a_218r * ERBP_G_S_Ras
    v_319 <- c_a_239f * GAP * ERBP
    v_320 <- c_a_239r * ERBP_GAP
    v_321 <- (kras_gof_scale * c_a_240f) * Ras_GTP * ERBP_GAP
    v_322 <- c_a_240r * ERBP_GAP_Ras_GTP
    v_323 <- (kras_gof_scale * c_a_241) * ERBP_GAP_Ras_GTP
    v_324 <- c_a_250f * ERBP_ShP_G_S * ERKPP
    v_325 <- c_a_250r * ERBP_ShP_G_S_ERKPP
    v_326 <- c_a_251 * ERBP_ShP_G_S_ERKPP
    v_327 <- c_a_252f * ERBP_G_S * ERKPP
    v_328 <- c_a_252r * ERBP_G_S_ERKPP
    v_329 <- c_a_253 * ERBP_G_S_ERKPP
    v_330 <- c_a_256f * ERBP_G * GAB
    v_331 <- c_a_256r * ERBP_G_GAB
    v_332 <- c_a_257f * ERBP_ShP_G * GAB
    v_333 <- c_a_257r * ERBP_ShP_G_GAB
    v_334 <- c_a_258 * ERBP_G_GAB
    v_335 <- c_a_259 * ERBP_ShP_G_GAB
    v_336 <- c_a_260f * ERBP_G_GABP * PI3K
    v_337 <- c_a_260r * ERBP_G_GABP_PK
    v_338 <- c_a_262 * ERBP_G_GABP_PK
    v_339 <- c_a_261f * ERBP_ShP_G_GABP * PI3K
    v_340 <- c_a_261r * ERBP_ShP_G_GABP_PK
    v_341 <- c_a_263 * ERBP_ShP_G_GABP_PK
    v_342 <- c_a_264f * ERBP_ShP_G_GABP * GAP
    v_343 <- c_a_264r * ERBP_ShP_G_GABP_GAP
    v_344 <- c_a_265f * ERBP_G_GABP * GAP
    v_345 <- c_a_265r * ERBP_G_GABP_GAP
    v_346 <- (kras_gof_scale * c_a_266f) * ERBP_G_GABP_GAP * Ras_GTP
    v_347 <- c_a_266r * ERBP_G_GABP_GAP_Ras_GTP
    v_348 <- (kras_gof_scale * c_a_267) * ERBP_G_GABP_GAP_Ras_GTP
    v_349 <- (kras_gof_scale * c_a_268f) * ERBP_ShP_G_GABP_GAP * Ras_GTP
    v_350 <- c_a_268r * ERBP_ShP_G_GABP_GAP_Ras_GTP
    v_351 <- (kras_gof_scale * c_a_269) * ERBP_ShP_G_GABP_GAP_Ras_GTP
    v_352 <- c_a_270f * ERBP * PI3K
    v_353 <- c_a_270r * ERBP_PK
    v_354 <- c_a_271f * ERBP_PK
    v_355 <- c_a_272r * ERBP * PKP
    v_356 <- c_a_272f * ERBP_PKP
    v_357 <- c_a_278f * ERBP_ShP_G_GABP * PhoA
    v_358 <- c_a_278r * ERBP_ShP_G_GABP_PhoA
    v_359 <- c_a_280 * ERBP_ShP_G_GABP_PhoA
    v_360 <- c_a_279f * ERBP_G_GABP * PhoA
    v_361 <- c_a_279r * ERBP_G_GABP_PhoA
    v_362 <- c_a_281 * ERBP_G_GABP_PhoA
    v_363 <- c_a_282f * ERBP_G_GABP_PKP * PIP2
    v_364 <- c_a_282r * ERBP_G_GABP_PKP_PIP2
    v_365 <- c_a_283f * ERBP_ShP_G_GABP_PKP * PIP2
    v_366 <- c_a_283r * ERBP_ShP_G_GABP_PKP_PIP2
    v_367 <- c_a_284 * ERBP_G_GABP_PKP_PIP2
    v_368 <- c_a_285 * ERBP_ShP_G_GABP_PKP_PIP2
    v_369 <- c_a_288f * ERBP_G_GABP_PKP * PIP3
    v_370 <- c_a_288r * ERBP_G_GABP_PKP_PIP3
    v_371 <- c_a_289f * ERBP_ShP_G_GABP_PKP * PIP3
    v_372 <- c_a_289r * ERBP_ShP_G_GABP_PKP_PIP3
    v_373 <- c_a_290r * ERBP_ShP_G * GABP
    v_374 <- c_a_290f * ERBP_ShP_G_GABP
    v_375 <- c_a_291r * ERBP_G * GABP
    v_376 <- c_a_291f * ERBP_G_GABP
    v_377 <- c_a_297f * ERBP_G * GAB_PIP3
    v_378 <- c_a_297r * ERBP_G_GAB_PIP3
    v_379 <- c_a_299r * ERBP_ShP_G * GAB_PIP3
    v_380 <- c_a_299f * ERBP_ShP_G_GAB_PIP3
    v_381 <- c_a_300 * ERBP_ShP_G_GAB_PIP3
    v_382 <- c_a_317f * ERBP_G_GABP_PKP * PhoB
    v_383 <- c_a_317r * ERBP_G_GABP_PKP_PhoB
    v_384 <- c_a_318 * ERBP_G_GABP_PKP_PhoB
    v_385 <- c_a_319f * ERBP_ShP_G_GABP_PKP * PhoB
    v_386 <- c_a_319r * ERBP_ShP_G_GABP_PKP_PhoB
    v_387 <- c_a_320 * ERBP_ShP_G_GABP_PKP_PhoB
    v_388 <- c_a_323f * ERBP_ShP_G_GAB * PIP3
    v_389 <- c_a_323r * ERBP_ShP_G_GAB_PIP3
    v_390 <- c_a_326f * ERBP_PKP * PIP2
    v_391 <- c_a_326r * ERBP_PKP_PIP2
    v_392 <- c_a_327f * ERBP_PKP_PIP2
    v_393 <- c_a_328f * ERBP_ShP_G_GABP_PKP
    v_394 <- c_a_328r * ERBP_ShP_G_GABP * PKP
    v_395 <- c_a_329f * ERBP_G_GABP_PKP
    v_396 <- c_a_329r * ERBP_G_GABP * PKP
    v_397 <- c_a_330 * ERBP_G_GAB_PIP3
    v_398 <- c_a_336f * ERBP_G_GAB * PIP3
    v_399 <- c_a_336r * ERBP_G_GAB_PIP3
    v_400 <- c_b_185f * ERB3P * PLCy
    v_401 <- c_b_185r * ERB3P_PL
    v_402 <- c_b_186f * ERB3P_PL
    v_403 <- c_b_187f * ERB3P_PLP
    v_404 <- c_b_187r * ERB3P * PLCyP
    v_405 <- c_b_190f * ERB3P * Grb
    v_406 <- c_b_190r * ERB3P_G
    v_407 <- c_b_191f * ERB3P_G * SOS
    v_408 <- c_b_191r * ERB3P_G_S
    v_409 <- c_b_192f * ERB3P_G_S
    v_410 <- c_b_192r * ERB3P * G_S
    v_411 <- c_b_194f * ERB3P * Shc
    v_412 <- c_b_194r * ERB3P_Sh
    v_413 <- c_b_195f * ERB3P_Sh
    v_414 <- c_b_196f * ERB3P_ShP
    v_415 <- c_b_196r * ShP * ERB3P
    v_416 <- c_b_197f * ERB3P_ShP * Grb
    v_417 <- c_b_197r * ERB3P_ShP_G
    v_418 <- c_b_198f * ERB3P_ShP_G
    v_419 <- c_b_198r * ERB3P * ShP_G
    v_420 <- c_b_199f * ERB3P_ShP_G * SOS
    v_421 <- c_b_199r * ERB3P_ShP_G_S
    v_422 <- c_b_200f * ERB3P_ShP_G_S
    v_423 <- c_b_200r * ShP_G_S * ERB3P
    v_424 <- c_b_205f * ERB3P_ShP * G_S
    v_425 <- c_b_205r * ERB3P_ShP_G_S
    v_426 <- c_b_209f * ERB3P_ShP_G_S * Ras_GDP
    v_427 <- c_b_209r * ERB3P_Sh_G_S_Ras_GDP
    v_428 <- c_b_210f * ERB3P_Sh_G_S_Ras_GDP
    v_429 <- c_b_210r * ERB3P_Sh_G_S_Ras * GDP
    v_430 <- c_b_211f * ERB3P_Sh_G_S_Ras * GTP
    v_431 <- c_b_211r * ERB3P_Sh_G_S_Ras_GTP
    v_432 <- c_b_212f * ERB3P_Sh_G_S_Ras_GTP
    v_433 <- c_b_212r * ERB3P_ShP_G_S * Ras_GTP
    v_434 <- c_b_213f * ERB3P_ShP_G_S * Ras
    v_435 <- c_b_213r * ERB3P_Sh_G_S_Ras
    v_436 <- c_b_214f * ERB3P_G_S * Ras_GDP
    v_437 <- c_b_214r * ERB3P_G_S_Ras_GDP
    v_438 <- c_b_215f * ERB3P_G_S_Ras_GDP
    v_439 <- c_b_215r * ERB3P_G_S_Ras * GDP
    v_440 <- c_b_216f * ERB3P_G_S_Ras * GTP
    v_441 <- c_b_216r * ERB3P_G_S_Ras_GTP
    v_442 <- c_b_217f * ERB3P_G_S_Ras_GTP
    v_443 <- c_b_217r * ERB3P_G_S * Ras_GTP
    v_444 <- c_b_218f * ERB3P_G_S * Ras
    v_445 <- c_b_218r * ERB3P_G_S_Ras
    v_446 <- c_b_239f * GAP * ERB3P
    v_447 <- c_b_239r * ERB3P_GAP
    v_448 <- (kras_gof_scale * c_b_240f) * Ras_GTP * ERB3P_GAP
    v_449 <- c_b_240r * ERB3P_GAP_Ras_GTP
    v_450 <- (kras_gof_scale * c_b_241) * ERB3P_GAP_Ras_GTP
    v_451 <- c_b_250f * ERB3P_ShP_G_S * ERKPP
    v_452 <- c_b_250r * ERB3P_Sh_G_S_ERKPP
    v_453 <- c_b_251 * ERB3P_Sh_G_S_ERKPP
    v_454 <- c_b_252f * ERB3P_G_S * ERKPP
    v_455 <- c_b_252r * ERB3P_G_S_ERKPP
    v_456 <- c_b_253 * ERB3P_G_S_ERKPP
    v_457 <- c_b_256f * ERB3P_G * GAB
    v_458 <- c_b_256r * ERB3P_G_GAB
    v_459 <- c_b_257f * ERB3P_ShP_G * GAB
    v_460 <- c_b_257r * ERB3P_ShP_G_GAB
    v_461 <- c_b_258 * ERB3P_G_GAB
    v_462 <- c_b_259 * ERB3P_ShP_G_GAB
    v_463 <- c_b_260f * ERB3P_G_GABP * PI3K
    v_464 <- c_b_260r * ERB3P_G_GABP_PK
    v_465 <- c_b_262 * ERB3P_G_GABP_PK
    v_466 <- c_b_261f * ERB3P_ShP_G_GABP * PI3K
    v_467 <- c_b_261r * ERB3P_ShP_G_GABP_PK
    v_468 <- c_b_263 * ERB3P_ShP_G_GABP_PK
    v_469 <- c_b_264f * ERB3P_ShP_G_GABP * GAP
    v_470 <- c_b_264r * ERB3P_ShP_G_GABP_GAP
    v_471 <- c_b_265f * ERB3P_G_GABP * GAP
    v_472 <- c_b_265r * ERB3P_G_GABP_GAP
    v_473 <- (kras_gof_scale * c_b_266f) * ERB3P_G_GABP_GAP * Ras_GTP
    v_474 <- c_b_266r * ERB3P_G_GABP_GAP_Ras_GTP
    v_475 <- (kras_gof_scale * c_b_267f) * ERB3P_G_GABP_GAP_Ras_GTP
    v_476 <- (kras_gof_scale * c_b_268f) * ERB3P_ShP_G_GABP_GAP * Ras_GTP
    v_477 <- c_b_268r * ERB3P_ShP_G_GABP_GAP_Ras_GTP
    v_478 <- (kras_gof_scale * c_b_269) * ERB3P_ShP_G_GABP_GAP_Ras_GTP
    v_479 <- c_b_270f * ERB3P * PI3K
    v_480 <- c_b_270r * ERB3P_PK
    v_481 <- c_b_271f * ERB3P_PK
    v_482 <- c_b_272r * ERB3P * PKP
    v_483 <- c_b_272f * ERB3P_PKP
    v_484 <- c_b_278f * ERB3P_ShP_G_GABP * PhoA
    v_485 <- c_b_278r * ERB3P_ShP_G_GABP_PhoA
    v_486 <- c_b_280 * ERB3P_ShP_G_GABP_PhoA
    v_487 <- c_b_279f * ERB3P_G_GABP * PhoA
    v_488 <- c_b_279r * ERB3P_G_GABP_PhoA
    v_489 <- c_b_281 * ERB3P_G_GABP_PhoA
    v_490 <- c_b_282f * ERB3P_G_GABP_PKP * PIP2
    v_491 <- c_b_282r * ERB3P_G_GABP_PKP_PIP2
    v_492 <- c_b_283f * ERB3P_ShP_G_GABP_PKP * PIP2
    v_493 <- c_b_283r * ERB3P_ShP_G_GABP_PKP_PIP2
    v_494 <- c_b_284 * ERB3P_G_GABP_PKP_PIP2
    v_495 <- c_b_285 * ERB3P_ShP_G_GABP_PKP_PIP2
    v_496 <- c_b_290r * ERB3P_ShP_G * GABP
    v_497 <- c_b_290f * ERB3P_ShP_G_GABP
    v_498 <- c_b_291r * ERB3P_G * GABP
    v_499 <- c_b_291f * ERB3P_G_GABP
    v_500 <- c_b_297f * ERB3P_G * GAB_PIP3
    v_501 <- c_b_297r * ERB3P_G_GAB_PIP3
    v_502 <- c_b_299r * ERB3P_ShP_G * GAB_PIP3
    v_503 <- c_b_299f * ERB3P_ShP_G_GAB_PIP3
    v_504 <- c_b_300 * ERB3P_ShP_G_GAB_PIP3
    v_505 <- c_b_317f * ERB3P_G_GABP_PKP * PhoB
    v_506 <- c_b_317r * ERB3P_G_GABP_PKP_PhoB
    v_507 <- c_b_318 * ERB3P_G_GABP_PKP_PhoB
    v_508 <- c_b_319f * ERB3P_ShP_G_GABP_PKP * PhoB
    v_509 <- c_b_319r * ERB3P_ShP_G_GABP_PKP_PhoB
    v_510 <- c_b_320 * ERB3P_ShP_G_GABP_PKP_PhoB
    v_511 <- c_b_323f * ERB3P_ShP_G_GAB * PIP3
    v_512 <- c_b_323r * ERB3P_ShP_G_GAB_PIP3
    v_513 <- c_b_326f * ERB3P_PKP * PIP2
    v_514 <- c_b_326r * ERB3P_PKP_PIP2
    v_515 <- c_b_327f * ERB3P_PKP_PIP2
    v_516 <- c_b_328f * ERB3P_ShP_G_GABP_PKP
    v_517 <- c_b_328r * ERB3P_ShP_G_GABP * PKP
    v_518 <- c_b_329f * ERB3P_G_GABP_PKP
    v_519 <- c_b_329r * ERB3P_G_GABP * PKP
    v_520 <- c_b_330 * ERB3P_G_GAB_PIP3
    v_521 <- c_b_336f * ERB3P_G_GAB * PIP3
    v_522 <- c_b_336r * ERB3P_G_GAB_PIP3
    v_523 <- c217f * R * ERB3
    v_524 <- c217r * R_ERB3
    v_525 <- c218f * EGF * R_ERB3
    v_526 <- c218r * Rl_ERB3
    v_527 <- c219f * Rl_ERB3
    v_528 <- c220f * RlP_ERB3P
    v_529 <- c220r * EGF * RP_ERB3P
    v_530 <- c221f * RP_ERB3P
    v_531 <- c221r * RP * ERB3P
    v_532 <- c223f * Rl * ERB3
    v_533 <- c223r * Rl_ERB3
    v_534 <- c224f * ERB3P * R
    v_535 <- c224r * R_ERB3P
    v_536 <- c226f * RlP_ERB3P
    v_537 <- c227r_n * RlP * ERB3P
    v_538 <- c227f * RP * ERB3
    v_539 <- c227r * RP_ERB3
    v_540 <- c228f * RP_ERB3
    v_541 <- c229f * ERB3 * ERB3
    v_542 <- c229r * ERB3_ERB3
    v_543 <- c230f * ERB3P * ERB
    v_544 <- c230r * ERB3P_ERB
    v_545 <- c232f * ERB3P_ERB3P
    v_546 <- c232r * ERB3P * ERB3P
    v_547 <- c233f * ERB3 * ERB
    v_548 <- c233r * ERB3_ERB
    v_549 <- c234f * EGF * ERB3_ERB
    v_550 <- c234r * EGF_ERB3_ERB
    v_551 <- c235f * ERB3 * ERBP
    v_552 <- c235r * ERB3_ERBP
    v_553 <- c236f * ERB3_ERBP
    v_554 <- c237f * ERB3P_ERBP
    v_555 <- c237r * ERB3P * ERBP
    v_556 <- c238f * EGF * ERB3
    v_557 <- c238r * EGF_ERB3
    v_558 <- c239f * EGF_ERB3 * R
    v_559 <- c239r * EGF_ERB3_R
    v_560 <- c240f * EGF_ERB3 * RP
    v_561 <- c240r * EGF_ERB3_RP
    v_562 <- c241f * EGF_ERB3_RP
    v_563 <- c242f * EGF_ERB3P_RP
    v_564 <- c242r * EGF * RP_ERB3P
    v_565 <- c243f * EGF_ERB3P_RP
    v_566 <- c243r * EGF_ERB3P * RP
    v_567 <- c244f * EGF_ERB3 * ERBP
    v_568 <- c244r * EGF_ERB3_ERBP
    v_569 <- c245f * EGF_ERB3_ERBP
    v_570 <- c246f * EGF_ERB3P_ERBP
    v_571 <- c246r * EGF * ERB3P_ERBP
    v_572 <- c247f * EGF_ERB3 * ERB
    v_573 <- c247r * EGF_ERB3_ERB
    v_574 <- c248f * EGF_ERB3P_ERBP
    v_575 <- c248r * EGF_ERB3P * ERBP
    v_576 <- c252f * EGF_ERB3 * ERB3
    v_577 <- c252r * EGF_ERB3_ERB3
    v_578 <- c253f * EGF * ERB3_ERB3
    v_579 <- c253r * EGF_ERB3_ERB3
    v_580 <- c254f * CDC25CP * ERB3P
    v_581 <- c254r * CDC25CP_ERB3P
    v_582 <- c255f * CDC25CP_ERB3P
    v_583 <- c256f * CDC25CP * ERB3P_ERB3P
    v_584 <- c256r * CDC25CP_ERB3P_ERB3P
    v_585 <- c257f * CDC25CP_ERB3P_ERB3P
    v_586 <- c258f * ERB3P * ERB3
    v_587 <- c258r * ERB3P_ERB3
    v_588 <- c259f * R_ERB3P * EGF
    v_589 <- c259r * Rl_ERB3P
    v_590 <- c260f * Rl_ERB3P
    v_591 <- c261f * RP_ERB3P
    v_592 <- c261r * ERB3P * RP
    v_593 <- c262f * ERBP_PKP * PhoB
    v_594 <- c262r * ERBP_PKP_PhoB
    v_595 <- c263f * ERBP_PKP_PhoB
    v_596 <- c264f * ERB3P_PKP * PhoB
    v_597 <- c264r * ERB3P_PKP_PhoB
    v_598 <- c265f * ERB3P_PKP_PhoB
    v_599 <- c266f * RP_PKP * PhoB
    v_600 <- c266r * RP_PKP_PhoB
    v_601 <- c267f * RP_PKP_PhoB
    v_602 <- c268f * ERB_ERB
    v_603 <- c269f * BetaCatenin * Cadh
    v_604 <- c269r * BetaCatenin_Cadh
    v_605 <- c270f * BetaCatenin_Cadh * PTP
    v_606 <- c270r * BetaCatenin_Cadh_PTP
    v_607 <- c271f * Cadh * PTP
    v_608 <- c271r * Cadh_PTP
    v_609 <- c272f * BetaCatenin_Cadh * RP
    v_610 <- c272r * BetaCatenin_Cadh_RP
    v_611 <- c273f * BetaCatenin_Cadh_RP
    v_612 <- c274f * Cadh_PTP * BetaCateninY654
    v_613 <- c274r * BetaCateninY654_Cadh_PTP
    v_614 <- c275f * BetaCateninY654_Cadh_PTP
    v_615 <- c276f * BetaCatenin_Cadh_PTP
    v_616 <- c276r * BetaCatenin * Cadh_PTP
    v_617 <- c277f * BetaCatenin_Cadh * ERBP
    v_618 <- c277r * BetaCatenin_Cadh_ERBP
    v_619 <- c278f * BetaCatenin_Cadh_ERBP
    v_620 <- c480f * TGF * TGF
    v_621 <- c480r * DIMTGF
    v_622 <- c481f * DIMTGF * DIMTBRII
    v_623 <- c481r * DIMTGF_DIMTBRII
    v_624 <- c482f * DIMTGF_DIMTBRII * DIMTBRI
    v_625 <- c482r * DIMTGF_DIMTBRII_DIMTBRI
    v_626 <- c483 * DIMTGF_DIMTBRII_DIMTBRI
    v_627 <- c486f * DIMTGF_DIMTBRII_DIMTBRIP * SMADII
    v_628 <- c486r * DIMTGF_DIMTBRII_DIMTBRIP_SMADII
    v_629 <- c487f * TBRI * TBRI
    v_630 <- c487r * DIMTBRI
    v_631 <- c488f * TBRII * TBRII
    v_632 <- c488r * DIMTBRII
    v_633 <- c489 * DIMTGF_DIMTBRII_DIMTBRIP_SMADII
    v_634 <- c490f * DIMTGF_DIMTBRII_DIMTBRIP * SMADIII
    v_635 <- c490r * DIMTGF_DIMTBRII_DIMTBRIP_SMADIII
    v_636 <- c491 * DIMTGF_DIMTBRII_DIMTBRIP_SMADIII
    v_637 <- c492f * DIMTGF_DIMTBRII_DIMTBRIP * TAK
    v_638 <- c492r * DIMTGF_DIMTBRII_DIMTBRIP_TAK
    v_639 <- c493 * DIMTGF_DIMTBRII_DIMTBRIP_TAK
    v_640 <- c496f * NLKP * TCFLEF
    v_641 <- c496r * NLKP_TCFLEF
    v_642 <- c497 * NLKP_TCFLEF
    v_643 <- c498f * TCFLEFP * Pase8
    v_644 <- c498r * TCFLEFP_Pase8
    v_645 <- c499 * TCFLEFP_Pase8
    v_646 <- c500f * TAKP * Pase9
    v_647 <- c500r * TAKP_Pase9
    v_648 <- c501 * TAKP_Pase9
    v_649 <- c502f * NLKP * Pase10
    v_650 <- c502r * NLKP_Pase10
    v_651 <- c503 * NLKP_Pase10
    v_652 <- c504f * SMADIIP * SMAD4
    v_653 <- c504r * SMADIIP_SMAD4
    v_654 <- c505f * SMADIIIP * SMAD4
    v_655 <- c505r * SMADIIIP_SMAD4
    v_656 <- c510f * TCFLEF * BetaCatenin
    v_657 <- c510r * TCFLEF_BetaCatenin
    v_658 <- c511f * SMADIIIP * PP1A
    v_659 <- c511r * SMADIIIP_PP1A
    v_660 <- c512 * SMADIIIP_PP1A
    v_661 <- c513f * SMADIIP * PP1A
    v_662 <- c514r * SMADIIP_PP1A
    v_663 <- c514 * SMADIIP_PP1A
    v_664 <- c515f * TCFLEF * BetaCateninY654
    v_665 <- c515r * TCFLEF_BetaCateninY654
    v_666 <- c516f * TCFLEF_BetaCateninY654 * TFBS
    v_667 <- c516r * TCFLEF_BetaCateninY654_TFBS
    v_668 <- c517f * TCFLEF_BetaCatenin * TFBS
    v_669 <- c517r * TCFLEF_BetaCatenin_TFBS
    v_670 <- c518f * DIMTGF_DIMTBRII * DIMTBRIP
    v_671 <- c518r * DIMTGF_DIMTBRII_DIMTBRIP
    v_672 <- c519f * DIMTBRIP * PP1C
    v_673 <- c519r * DIMTBRIP_PP1C
    v_674 <- c520 * DIMTBRIP_PP1C
    v_675 <- c521f * SMADIIP_SMAD4 * TFBSI
    v_676 <- c521r * SMADIIP_SMAD4_TFBSI
    v_677 <- c522f * SMADIIIP_SMAD4 * TFBSI
    v_678 <- c522r * SMADIIIP_SMAD4_TFBSI
    v_679 <- c523f * Ras_GTP * PI3K
    v_680 <- c523r * Ras_GTP_PK
    v_681 <- c524 * Ras_GTP_PK
    v_682 <- c525r * Ras_GTP_PKP
    v_683 <- c525f * Ras_GTP * PKP
    v_684 <- c526f * Ras_GTP_PKP * PIP2
    v_685 <- c526r * Ras_GTP_PKP_PIP2
    v_686 <- kf_rasgtppkp_phob_528 * Ras_GTP_PKP * PhoB
    v_687 <- kr_rasgtppkp_phob_528 * Ras_GTP_PKP_PhoB
    v_688 <- c528 * Ras_GTP_PKP_PhoB
    v_689 <- c527 * Ras_GTP_PKP_PIP2
    v_690 <- kf_erkpp_ap1_528 * ERKPP * AP1
    v_691 <- kr_erkpp_ap1_528 * ERKPP_AP1
    v_692 <- c529 * ERKPP_AP1
    v_693 <- c530f * AP1P * Pase12
    v_694 <- c530r * AP1P_Pase12
    v_695 <- c531 * AP1P_Pase12
    v_696 <- c532f * AP1 * TFBSII
    v_697 <- c532r * AP1_TFBSII
    v_698 <- c533f * AP1P * TFBSII
    v_699 <- c533r * AP1P_TFBSII
    v_700 <- c534f * WNT * FRZ
    v_701 <- c534r * WNT_FRZ
    v_702 <- c535f * WNT_FRZ * LRP6
    v_703 <- c535r * WNT_FRZ_LRP6
    v_704 <- c536f * WNT_FRZ_LRP6 * DVL
    v_705 <- c536r * WNT_FRZ_LRP6_DVL
    v_706 <- c537f * AXN * GSK
    v_707 <- c537r * AXN_GSK
    v_708 <- c538 * AXN_GSK
    v_709 <- c539f * AXNP_GSK * APC
    v_710 <- c539r * AXNP_GSK_APC
    v_711 <- c540 * AXNP_GSK_APC
    v_712 <- c541f * WNT_FRZ_LRP6_DVL * GSK
    v_713 <- c541r * WNT_FRZ_LRP6_DVL_GSK
    v_714 <- c542 * WNT_FRZ_LRP6_DVL_GSK
    v_715 <- c543f * WNT_FRZ_LRP6P_DVL_GSK * AXN
    v_716 <- c543r * WNT_FRZ_LRP6P_DVL_GSK_AXN
    v_717 <- c544f * AXNP_GSK_APCP * BetaCatenin
    v_718 <- c544r * AXNP_GSK_APCP_BetaCatenin
    v_719 <- c545 * AXNP_GSK_APCP_BetaCatenin
    v_720 <- c546 * BetaCateninP
    v_721 <- c547 * BetaCatenin_generator
    v_722 <- c548f * WNT_FRZ_LRP6P_DVL_GSK * PhoE
    v_723 <- c548r * WNT_FRZ_LRP6P_DVL_GSK_PhoE
    v_724 <- c549 * WNT_FRZ_LRP6P_DVL_GSK_PhoE
    v_725 <- c550f * AXNP_GSK * PhoE
    v_726 <- c550r * AXNP_GSK_PhoE
    v_727 <- c551 * AXNP_GSK_PhoE
    v_728 <- c552f * BetaCateninP * PhoE
    v_729 <- c552r * BetaCateninP_PhoE
    v_730 <- c553 * BetaCateninP_PhoE
    v_731 <- c554r * AXNP_GSK
    v_732 <- c554f * AXNP * GSK
    v_733 <- c555f * AXNP * PhoE
    v_734 <- c555r * AXNP_PhoE
    v_735 <- c556 * AXNP_PhoE
    v_736 <- c557r * AXNP_GSK_APCP
    v_737 <- c557f * AXNP_GSK * APCP
    v_738 <- c558f * APCP * PhoE
    v_739 <- c558r * APCP_PhoE
    v_740 <- c559 * APCP_PhoE
    v_741 <- c560 * PIP2_generator
    v_742 <- c561f * PIP2 * PLCyP
    v_743 <- c561r * PIP2_PLCyP
    v_744 <- c562 * PIP2_PLCyP
    v_745 <- c563f * DAG * PKC
    v_746 <- c563r * DAG_PKC
    v_747 <- c565 * IP3
    v_748 <- c566 * DAG
    v_749 <- c567f * DAG_PKC * Raf
    v_750 <- c567r * DAG_PKC_Raf
    v_751 <- c568 * DAG_PKC_Raf
    v_752 <- c569f * WNT_FRZ_LRP6 * TAK
    v_753 <- c569r * WNT_FRZ_LRP6_TAK
    v_754 <- c570 * WNT_FRZ_LRP6_TAK
    v_755 <- c571f * TAKP * TAB
    v_756 <- c571r * TAKP_TAB
    v_757 <- c572f * TAKP_TAB * NLK
    v_758 <- c572r * TAKP_TAB_NLK
    v_759 <- c573 * TAKP_TAB_NLK
    v_760 <- c578f * GROUCHO * TCFLEF
    v_761 <- c578r * GROUCHO_TCFLEF
    v_762 <- c579f * GROUCHO_TCFLEF * TFBS
    v_763 <- c579r * GROUCHO_TCFLEF_TFBS
    v_764 <- c581f * APC * BetaCatenin
    v_765 <- c581r * APC_BetaCatenin
    v_766 <- c582f * SMAD4 * TCFLEF
    v_767 <- c582r * SMAD4_TCFLEF
    v_768 <- c583f * SMAD4_TCFLEF * TFBS
    v_769 <- c583r * SMAD4_TCFLEF_TFBS
    v_770 <- c584 * PIP2
    v_771 <- c587 * BetaCatenin
    v_772 <- c591 * PIP3
    v_773 <- c593f * AXNP_GSK * BetaCatenin
    v_774 <- c593r * AXNP_GSK_BetaCatenin
    v_775 <- c594 * AXNP_GSK_BetaCatenin
    v_776 <- c596f * G_S * ERKPP
    v_777 <- c596r * G_S_ERKPP
    v_778 <- c597 * G_S_ERKPP
    v_779 <- c598f * AKTP * MDM2
    v_780 <- c598r * AKTP_MDM2
    v_781 <- c599 * AKTP_MDM2
    v_782 <- c600f * MDM2P * TP53
    v_783 <- c600r * MDM2P_TP53
    v_784 <- c601 * MDM2P_TP53
    v_785 <- c601u * TP53U
    v_786 <- c602 * TP53_generator
    v_787 <- c603f * MDM2P * Pho13
    v_788 <- c603r * MDM2P_Pho13
    v_789 <- c604 * MDM2P_Pho13
    v_790 <- c605f * TP53 * TFBSIV
    v_791 <- c605r * TP53_TFBSIV
    v_792 <- c606f * RP_ShP_G_GABP * ERKPP
    v_793 <- c606r * RP_ShP_G_GABP_ERKPP
    v_794 <- c607 * RP_ShP_G_GABP_ERKPP
    v_795 <- c608f * RP_G_GABP * ERKPP
    v_796 <- c608r * RP_G_GABP_ERKPP
    v_797 <- c609 * RP_G_GABP_ERKPP
    v_798 <- c610f * ERBP_ShP_G_GABP * ERKPP
    v_799 <- c610r * ERBP_ShP_G_GABP_ERKPP
    v_800 <- c611 * ERBP_ShP_G_GABP_ERKPP
    v_801 <- c612f * ERBP_G_GABP * ERKPP
    v_802 <- c612r * ERBP_G_GABP_ERKPP
    v_803 <- c613 * ERBP_G_GABP_ERKPP
    v_804 <- c614f * ERB3P_G_GABP * ERKPP
    v_805 <- c614r * ERB3P_G_GABP_ERKPP
    v_806 <- c615 * ERB3P_G_GABP_ERKPP
    v_807 <- c616f * ERB3P_ShP_G_GABP * ERKPP
    v_808 <- c616r * ERB3P_ShP_G_GABP_ERKPP
    v_809 <- c617 * ERB3P_ShP_G_GABP_ERKPP
    v_810 <- c618f * GABP * ERKPP
    v_811 <- c618r * GABP_ERKPP
    v_812 <- c619f * GABPP * PhoA
    v_813 <- c619r * GABPP_PhoA
    v_814 <- c620 * GABPP_PhoA
    v_815 <- c621 * GABP_ERKPP
    v_816 <- c622f * ARF * MDM2
    v_817 <- c622r * ARF_MDM2
    v_818 <- c623f * CYCLIND1 * CDK4
    v_819 <- c623r * CYCLIND1_CDK4
    v_820 <- c624f * CYCLINE * CDK2
    v_821 <- c624r * CYCLINE_CDK2
    v_822 <- c625f * E2F * DP1
    v_823 <- c625r * E2F_DP1
    v_824 <- c626f * E2F_DP1 * RB
    v_825 <- c626r * E2F_DP1_RB
    v_826 <- c627f * CYCLIND1_CDK4 * RB
    v_827 <- c627r * CYCLIND1_CDK4_RB
    v_828 <- c628 * CYCLIND1_CDK4_RB
    v_829 <- c629f * CYCLINE_CDK2 * RBP
    v_830 <- c629r * CYCLINE_CDK2_RBP
    v_831 <- c630 * CYCLINE_CDK2_RBP
    v_832 <- c631f * RBPP * Pho14
    v_833 <- c631r * RBPP_Pho14
    v_834 <- c632 * RBPP_Pho14
    v_835 <- c633f * RBP * Pho14
    v_836 <- c633r * RBP_Pho14
    v_837 <- c634 * RBP_Pho14
    v_838 <- c635f * E2F_DP1_RB * TFBSV
    v_839 <- c635r * E2F_DP1_RB_TFBSV
    v_840 <- c636f * E2F_DP1 * TFBSV
    v_841 <- c636r * E2F_DP1_TFBSV
    v_842 <- c637f * CYCLIND1_CDK4 * P16
    v_843 <- c637r * CYCLIND1_CDK4_P16
    v_844 <- c642f * CDC25C * ERKPP
    v_845 <- c642r * CDC25C_ERKPP
    v_846 <- c643 * CDC25C_ERKPP
    v_847 <- c644f * CDC25CP * Pho16
    v_848 <- c644r * CDC25CP_Pho16
    v_849 <- c645 * CDC25CP_Pho16
    v_850 <- cbcy_deg * BetaCateninY654
    v_851 <- tp53_deg * TP53

    # Dabrafenib (DBF) and trametinib (TMT) mass-action fluxes (Supplement Appendix S1; f_add_drug_Raf_from_file.m)
    v_dbf_f <- kdf * Raf * DBF
    v_dbf_r <- koff_braf * DBF_Raf
    v_dbf_deg <- kdeg_dbf * DBF
    v_tmt1_f <- kf_tmt_mekpp * MEKPP * TMT
    v_tmt1_r <- kb_tmt_mekpp * TMT_MEKPP
    v_tmt2_f <- kf_tmt_erk_mekpp * ERK_MEKPP * TMT
    v_tmt2_r <- kb_tmt_erk_mekpp * TMT_ERK_MEKPP
    v_tmt3_f <- kf_erk_tmt_mekpp * TMT_MEKPP * ERK
    v_tmt3_r <- kb_erk_tmt_mekpp * TMT_ERK_MEKPP

    # ODEs for the 411 dynamic physiological CR-CRN species (dX/dt = S * v)
    d/dt(R) <- - v_1 + v_2 - 2 * v_211 + 2 * v_212 - v_215 + v_216 - v_223 + v_224 + v_227 - v_231 + v_232 - v_242 + v_243 - v_523 + v_524 - v_534 + v_535 - v_558 + v_559
    d/dt(Rl) <- v_1 - v_2 - 2 * v_3 + 2 * v_4 - v_215 + v_216 - v_240 + v_241 - v_532 + v_533
    d/dt(Rl2) <- v_3 - v_4 - v_5
    d/dt(Rl2P) <- v_5 - v_266 + v_267
    d/dt(PLCy) <- - v_6 + v_7 + v_265 - v_273 + v_274 - v_400 + v_401
    d/dt(RP_PL) <- v_6 - v_7 - v_8
    d/dt(RP_PLP) <- v_8 - v_9 + v_10
    d/dt(PLCyP) <- v_9 - v_10 - v_263 + v_264 + v_276 - v_277 + v_403 - v_404 - v_742 + v_743 + v_744
    d/dt(Grb) <- - v_11 + v_12 + v_17 - v_18 - v_24 + v_25 - v_34 + v_35 - v_278 + v_279 - v_289 + v_290 - v_405 + v_406 - v_416 + v_417 + v_778
    d/dt(RP_G) <- v_11 - v_12 - v_13 + v_14 + v_105 - v_109 + v_110 - v_156 + v_157 - v_167 + v_168 + v_797
    d/dt(SOS) <- - v_13 + v_14 + v_17 - v_18 - v_28 + v_29 - v_32 + v_33 + v_108 - v_280 + v_281 - v_293 + v_294 - v_407 + v_408 - v_420 + v_421
    d/dt(RP_G_S) <- v_13 - v_14 - v_15 + v_16 - v_55 + v_56 + v_61 - v_62 - v_63 + v_64 - v_103 + v_104
    d/dt(G_S) <- v_15 - v_16 - v_17 + v_18 + v_36 - v_37 - v_38 + v_39 + v_282 - v_283 - v_297 + v_298 + v_409 - v_410 - v_424 + v_425 - v_776 + v_777
    d/dt(Shc) <- - v_19 + v_20 + v_262 - v_284 + v_285 - v_411 + v_412
    d/dt(RP_Sh) <- v_19 - v_20 - v_21
    d/dt(RP_ShP) <- v_21 - v_22 + v_23 - v_24 + v_25 - v_38 + v_39
    d/dt(ShP) <- v_22 - v_23 - v_34 + v_35 + v_36 - v_37 - v_260 + v_261 + v_287 - v_288 + v_414 - v_415
    d/dt(RP_ShP_G) <- v_24 - v_25 - v_26 + v_27 - v_28 + v_29 + v_102 - v_111 + v_112 - v_154 + v_155 - v_169 + v_170 + v_794
    d/dt(ShP_G) <- v_26 - v_27 - v_32 + v_33 + v_34 - v_35 + v_291 - v_292 + v_418 - v_419
    d/dt(RP_ShP_G_S) <- v_28 - v_29 - v_30 + v_31 + v_38 - v_39 - v_45 + v_46 + v_51 - v_52 - v_53 + v_54 - v_100 + v_101
    d/dt(ShP_G_S) <- v_30 - v_31 + v_32 - v_33 - v_36 + v_37 + v_295 - v_296 + v_422 - v_423
    d/dt(Ras_GDP) <- - v_40 + v_41 + v_44 - v_45 + v_46 - v_55 + v_56 + v_99 + v_127 + v_130 - v_299 + v_300 - v_309 + v_310 + v_323 + v_348 + v_351 - v_426 + v_427 - v_436 + v_437 + v_450 + v_475 + v_478
    d/dt(Ras) <- v_40 - v_41 - v_42 + v_43 - v_53 + v_54 - v_63 + v_64 - v_307 + v_308 - v_317 + v_318 - v_434 + v_435 - v_444 + v_445
    d/dt(Ras_GTP) <- v_42 - v_43 - v_44 + v_51 - v_52 + v_61 - v_62 - v_65 + v_66 + v_67 - v_97 + v_98 - v_125 + v_126 - v_128 + v_129 + v_305 - v_306 + v_315 - v_316 - v_321 + v_322 - v_346 + v_347 - v_349 + v_350 + v_432 - v_433 + v_442 - v_443 - v_448 + v_449 - v_473 + v_474 - v_476 + v_477 - v_679 + v_680 + v_682 - v_683 + v_688
    d/dt(RP_ShP_G_S_Ras_GDP) <- v_45 - v_46 - v_47 + v_48
    d/dt(RP_ShP_G_S_Ras) <- v_47 - v_48 - v_49 + v_50 + v_53 - v_54
    d/dt(RP_ShP_G_S_Ras_GTP) <- v_49 - v_50 - v_51 + v_52
    d/dt(RP_G_S_Ras_GDP) <- v_55 - v_56 - v_57 + v_58
    d/dt(RP_G_S_Ras) <- v_57 - v_58 - v_59 + v_60 + v_63 - v_64
    d/dt(RP_G_S_Ras_GTP) <- v_59 - v_60 - v_61 + v_62
    d/dt(Raf) <- - v_65 + v_66 + v_70 - v_749 + v_750 - v_dbf_f + v_dbf_r
    d/dt(Raf_Ras_GTP) <- v_65 - v_66 - v_67
    d/dt(Raf_star) <- v_67 - v_68 + v_69 - v_71 + v_72 + v_73 - v_74 + v_75 + v_76 - v_202 + v_203 + v_207 + v_751
    d/dt(Pase1) <- - v_68 + v_69 + v_70 - v_205 + v_206 + v_207
    d/dt(Raf_star_Pase1) <- v_68 - v_69 - v_70
    d/dt(MEK) <- - v_71 + v_72 + v_82
    d/dt(MEK_Raf_star) <- v_71 - v_72 - v_73
    d/dt(MEKP) <- v_73 - v_74 + v_75 + v_79 - v_80 + v_81
    d/dt(MEKP_Raf_star) <- v_74 - v_75 - v_76
    d/dt(MEKPP) <- v_76 - v_77 + v_78 - v_83 + v_84 + v_85 - v_86 + v_87 + v_88 - v_tmt1_f + v_tmt1_r
    d/dt(Pase2) <- - v_77 + v_78 + v_79 - v_80 + v_81 + v_82
    d/dt(MEKPP_Pase2) <- v_77 - v_78 - v_79
    d/dt(MEKP_Pase2) <- v_80 - v_81 - v_82
    d/dt(ERK) <- - v_83 + v_84 + v_94 - v_tmt3_f + v_tmt3_r
    d/dt(ERK_MEKPP) <- v_83 - v_84 - v_85 - v_tmt2_f + v_tmt2_r
    d/dt(ERKP) <- v_85 - v_86 + v_87 + v_91 - v_92 + v_93
    d/dt(ERKP_MEKPP) <- v_86 - v_87 - v_88
    d/dt(ERKPP) <- v_88 - v_89 + v_90 - v_100 + v_101 + v_102 - v_103 + v_104 + v_105 - v_324 + v_325 + v_326 - v_327 + v_328 + v_329 - v_451 + v_452 + v_453 - v_454 + v_455 + v_456 - v_690 + v_691 + v_692 - v_776 + v_777 + v_778 - v_792 + v_793 + v_794 - v_795 + v_796 + v_797 - v_798 + v_799 + v_800 - v_801 + v_802 + v_803 - v_804 + v_805 + v_806 - v_807 + v_808 + v_809 - v_810 + v_811 + v_815 - v_844 + v_845 + v_846
    d/dt(Pase3) <- - v_89 + v_90 + v_91 - v_92 + v_93 + v_94
    d/dt(ERKPP_Pase3) <- v_89 - v_90 - v_91
    d/dt(ERKP_Pase3) <- v_92 - v_93 - v_94
    d/dt(GAP) <- - v_95 + v_96 - v_121 + v_122 - v_123 + v_124 - v_319 + v_320 - v_342 + v_343 - v_344 + v_345 - v_446 + v_447 - v_469 + v_470 - v_471 + v_472
    d/dt(RP_GAP) <- v_95 - v_96 - v_97 + v_98 + v_99
    d/dt(RP_GAP_Ras_GTP) <- v_97 - v_98 - v_99
    d/dt(RP_ShP_G_S_ERKPP) <- v_100 - v_101 - v_102
    d/dt(SOSP) <- v_102 + v_105 - v_106 + v_107 + v_326 + v_329 + v_453 + v_456 + v_778
    d/dt(RP_G_S_ERKPP) <- v_103 - v_104 - v_105
    d/dt(Pase5) <- - v_106 + v_107 + v_108
    d/dt(SOSP_Pase5) <- v_106 - v_107 - v_108
    d/dt(RP_G_GAB) <- v_109 - v_110 - v_113 + v_147 - v_200 + v_201
    d/dt(GAB) <- - v_109 + v_110 - v_111 + v_112 + v_160 - v_163 + v_164 - v_330 + v_331 - v_332 + v_333 - v_457 + v_458 - v_459 + v_460
    d/dt(RP_ShP_G_GAB) <- v_111 - v_112 - v_114 + v_144 - v_187 + v_188
    d/dt(RP_G_GABP) <- v_113 - v_115 + v_116 - v_123 + v_124 - v_145 + v_146 + v_156 - v_157 + v_194 - v_195 + v_196 - v_795 + v_796
    d/dt(RP_ShP_G_GABP) <- v_114 - v_118 + v_119 - v_121 + v_122 - v_142 + v_143 + v_154 - v_155 + v_171 + v_192 - v_193 - v_792 + v_793
    d/dt(RP_G_GABP_PK) <- v_115 - v_116 - v_117 + v_183
    d/dt(RP_ShP_G_GABP_PK) <- v_118 - v_119 - v_120 + v_186
    d/dt(RP_G_GABP_PKP) <- v_117 - v_148 + v_149 + v_152 - v_181 + v_182 - v_194 + v_195
    d/dt(RP_ShP_G_GABP_PKP) <- v_120 - v_150 + v_151 + v_153 - v_184 + v_185 - v_192 + v_193
    d/dt(RP_ShP_G_GABP_GAP) <- v_121 - v_122 - v_128 + v_129 + v_130
    d/dt(RP_G_GABP_GAP) <- v_123 - v_124 - v_125 + v_126 + v_127
    d/dt(RP_G_GABP_GAP_Ras_GTP) <- v_125 - v_126 - v_127
    d/dt(RP_ShP_G_GABP_GAP_Ras_GTP) <- v_128 - v_129 - v_130
    d/dt(RP_PK) <- v_131 - v_132 - v_133 + v_601
    d/dt(RP_PKP) <- v_133 + v_134 - v_135 - v_189 + v_190 + v_191 - v_599 + v_600
    d/dt(PKP) <- - v_134 + v_135 - v_139 + v_140 + v_141 - v_178 + v_179 + v_192 - v_193 + v_194 - v_195 - v_355 + v_356 + v_393 - v_394 + v_395 - v_396 - v_482 + v_483 + v_516 - v_517 + v_518 - v_519 + v_682 - v_683
    d/dt(PIP3) <- - v_136 + v_137 + v_141 + v_152 + v_153 - v_161 + v_162 - v_163 + v_164 - v_165 + v_166 + v_171 + v_174 - v_187 + v_188 + v_191 + v_196 - v_200 + v_201 + v_367 + v_368 - v_369 + v_370 - v_371 + v_372 + v_381 - v_388 + v_389 + v_392 + v_397 - v_398 + v_399 + v_494 + v_495 + v_504 - v_511 + v_512 + v_515 + v_520 - v_521 + v_522 + v_689 - v_772
    d/dt(PTEN) <- - v_136 + v_137 + v_138
    d/dt(PIP2) <- v_138 - v_139 + v_140 - v_148 + v_149 - v_150 + v_151 - v_189 + v_190 - v_363 + v_364 - v_365 + v_366 - v_390 + v_391 - v_490 + v_491 - v_492 + v_493 - v_513 + v_514 - v_684 + v_685 + v_741 - v_742 + v_743 - v_770
    d/dt(PKP_PIP2) <- v_139 - v_140 - v_141
    d/dt(PhoA) <- - v_142 + v_143 + v_144 - v_145 + v_146 + v_147 - v_158 + v_159 + v_160 - v_357 + v_358 + v_359 - v_360 + v_361 + v_362 - v_484 + v_485 + v_486 - v_487 + v_488 + v_489 - v_812 + v_813 + v_814
    d/dt(RP_ShP_G_GABP_PhoA) <- v_142 - v_143 - v_144
    d/dt(RP_G_GABP_PhoA) <- v_145 - v_146 - v_147
    d/dt(RP_G_GABP_PKP_PIP2) <- v_148 - v_149 - v_152
    d/dt(RP_ShP_G_GABP_PKP_PIP2) <- v_150 - v_151 - v_153
    d/dt(GABP) <- - v_154 + v_155 - v_156 + v_157 - v_158 + v_159 - v_165 + v_166 - v_373 + v_374 - v_375 + v_376 - v_496 + v_497 - v_498 + v_499 - v_810 + v_811 + v_814
    d/dt(GABP_PhoA) <- v_158 - v_159 - v_160
    d/dt(AKT) <- - v_161 + v_162 + v_177
    d/dt(AKT_PIP3) <- v_161 - v_162 - v_172 + v_173
    d/dt(GAB_PIP3) <- v_163 - v_164 - v_167 + v_168 - v_169 + v_170 - v_377 + v_378 - v_379 + v_380 - v_500 + v_501 - v_502 + v_503
    d/dt(GABP_PIP3) <- v_165 - v_166
    d/dt(RP_G_GAB_PIP3) <- v_167 - v_168 - v_196 + v_200 - v_201
    d/dt(RP_ShP_G_GAB_PIP3) <- v_169 - v_170 - v_171 + v_187 - v_188
    d/dt(PDK1) <- - v_172 + v_173 + v_174
    d/dt(AKT_PIP3_PDK1) <- v_172 - v_173 - v_174
    d/dt(AKTP) <- v_174 - v_175 + v_176 - v_202 + v_203 + v_204 - v_208 + v_209 + v_210 - v_779 + v_780 + v_781
    d/dt(TAKT) <- - v_175 + v_176 + v_177
    d/dt(AKTP_TAKT) <- v_175 - v_176 - v_177
    d/dt(GSK) <- v_199 - v_208 + v_209 - v_706 + v_707 - v_712 + v_713 + v_724 + v_727 + v_731 - v_732
    d/dt(GSKP) <- - v_197 + v_198 + v_210
    d/dt(PhoB) <- - v_178 + v_179 + v_180 - v_181 + v_182 + v_183 - v_184 + v_185 + v_186 - v_382 + v_383 + v_384 - v_385 + v_386 + v_387 - v_505 + v_506 + v_507 - v_508 + v_509 + v_510 - v_593 + v_594 + v_595 - v_596 + v_597 + v_598 - v_599 + v_600 + v_601 - v_686 + v_687 + v_688
    d/dt(PKP_PhoB) <- v_178 - v_179 - v_180
    d/dt(RP_G_GABP_PKP_PhoB) <- v_181 - v_182 - v_183
    d/dt(RP_ShP_G_GABP_PKP_PhoB) <- v_184 - v_185 - v_186
    d/dt(RP_PKP_PIP2) <- v_189 - v_190 - v_191
    d/dt(GSKP_PhoC) <- v_197 - v_198 - v_199
    d/dt(PhoC) <- - v_197 + v_198 + v_199
    d/dt(PI3K) <- - v_115 + v_116 - v_118 + v_119 - v_131 + v_132 + v_180 - v_336 + v_337 - v_339 + v_340 - v_352 + v_353 - v_463 + v_464 - v_466 + v_467 - v_479 + v_480 - v_679 + v_680 + v_688
    d/dt(Raf_star2) <- v_204 - v_205 + v_206
    d/dt(Raf_star_AKTP) <- v_202 - v_203 - v_204
    d/dt(Raf_star2_Pase1) <- v_205 - v_206 - v_207
    d/dt(AKTP_GSK) <- v_208 - v_209 - v_210
    d/dt(APC) <- - v_709 + v_710 + v_740 - v_764 + v_765
    d/dt(BetaCatenin) <- - v_603 + v_604 + v_614 + v_615 - v_616 - v_656 + v_657 - v_717 + v_718 + v_721 + v_730 - v_764 + v_765 - v_771 - v_773 + v_774
    d/dt(PhoE) <- - v_722 + v_723 + v_724 - v_725 + v_726 + v_727 - v_728 + v_729 + v_730 - v_733 + v_734 + v_735 - v_738 + v_739 + v_740
    d/dt(R_R) <- v_211 - v_212 - v_213 + v_214 + v_230
    d/dt(Rl_R) <- v_213 - v_214 + v_215 - v_216 - v_217
    d/dt(RlP_RP) <- v_217 - v_218 + v_219
    d/dt(RP_RP) <- v_218 - v_219 - v_220 + v_221 + v_222 - v_228 + v_229
    d/dt(RP) <- - v_6 + v_7 + v_9 - v_10 - v_11 + v_12 + v_15 - v_16 - v_19 + v_20 + v_22 - v_23 + v_26 - v_27 + v_30 - v_31 - v_95 + v_96 - v_131 + v_132 - v_134 + v_135 + 2 * v_220 - 2 * v_221 - v_223 + v_224 - v_225 + v_226 + v_238 - v_239 - v_247 + v_248 + v_268 - v_269 + v_530 - v_531 - v_538 + v_539 - v_560 + v_561 + v_565 - v_566 + v_591 - v_592 - v_609 + v_610 + v_611
    d/dt(RP_R) <- - v_222 + v_223 - v_224
    d/dt(PTP) <- - v_605 + v_606 - v_607 + v_608
    d/dt(ERB) <- - v_231 + v_232 - v_240 + v_241 - v_247 + v_248 - v_250 + v_251 - 2 * v_254 + 2 * v_255 + v_259 - v_543 + v_544 - v_547 + v_548 - v_572 + v_573
    d/dt(R_ERB) <- v_231 - v_232 - v_233 + v_234
    d/dt(Rl_ERB) <- v_233 - v_234 - v_235 + v_240 - v_241
    d/dt(RlP_ERBP) <- v_235 - v_236 + v_237 - v_245 + v_246
    d/dt(RP_ERBP) <- v_236 - v_237 - v_238 + v_239 + v_244 + v_249
    d/dt(ERBP) <- v_238 - v_239 - v_242 + v_243 + v_245 - v_246 - v_250 + v_251 + 2 * v_252 - 2 * v_253 - v_257 + v_258 - v_273 + v_274 + v_276 - v_277 - v_278 + v_279 + v_282 - v_283 - v_284 + v_285 + v_287 - v_288 + v_291 - v_292 + v_295 - v_296 - v_319 + v_320 - v_352 + v_353 - v_355 + v_356 - v_551 + v_552 + v_554 - v_555 - v_567 + v_568 + v_574 - v_575 - v_617 + v_618 + v_619
    d/dt(R_ERBP) <- v_242 - v_243 - v_244
    d/dt(RlP) <- v_245 - v_246 + 2 * v_266 - 2 * v_267 - v_268 + v_269 + v_536 - v_537
    d/dt(RP_ERB) <- v_247 - v_248 - v_249
    d/dt(ERBP_ERB) <- v_250 - v_251 - v_256
    d/dt(ERBP_ERBP) <- - v_252 + v_253 + v_256 - v_270 + v_271 + v_602
    d/dt(ERB_ERB) <- v_254 - v_255 + v_272 - v_602
    d/dt(PTP1E) <- - v_260 + v_261 + v_262
    d/dt(PTP1E_ShP) <- v_260 - v_261 - v_262
    d/dt(PaseX) <- - v_263 + v_264 + v_265
    d/dt(PLCyP_PaseX) <- v_263 - v_264 - v_265
    d/dt(ERBP_PL) <- v_273 - v_274 - v_275
    d/dt(ERBP_PLP) <- v_275 - v_276 + v_277
    d/dt(ERBP_G) <- v_278 - v_279 - v_280 + v_281 + v_329 - v_330 + v_331 - v_375 + v_376 - v_377 + v_378 + v_803
    d/dt(ERBP_G_S) <- v_280 - v_281 - v_282 + v_283 - v_309 + v_310 + v_315 - v_316 - v_317 + v_318 - v_327 + v_328
    d/dt(ERBP_Sh) <- v_284 - v_285 - v_286
    d/dt(ERBP_ShP) <- v_286 - v_287 + v_288 - v_289 + v_290 - v_297 + v_298
    d/dt(ERBP_ShP_G) <- v_289 - v_290 - v_291 + v_292 - v_293 + v_294 + v_326 - v_332 + v_333 - v_373 + v_374 - v_379 + v_380 + v_800
    d/dt(ERBP_ShP_G_S) <- v_293 - v_294 - v_295 + v_296 + v_297 - v_298 - v_299 + v_300 + v_305 - v_306 - v_307 + v_308 - v_324 + v_325
    d/dt(ERBP_ShP_G_S_Ras) <- v_301 - v_302 - v_303 + v_304 + v_307 - v_308
    d/dt(ERBP_ShP_G_S_Ras_GTP) <- v_303 - v_304 - v_305 + v_306
    d/dt(ERBP_G_S_Ras_GDP) <- v_309 - v_310 - v_311 + v_312
    d/dt(ERBP_G_S_Ras) <- v_311 - v_312 - v_313 + v_314 + v_317 - v_318
    d/dt(ERBP_G_S_Ras_GTP) <- v_313 - v_314 - v_315 + v_316
    d/dt(ERBP_GAP) <- v_319 - v_320 - v_321 + v_322 + v_323
    d/dt(ERBP_GAP_Ras_GTP) <- v_321 - v_322 - v_323
    d/dt(ERBP_ShP_G_S_ERKPP) <- v_324 - v_325 - v_326
    d/dt(ERBP_G_S_ERKPP) <- v_327 - v_328 - v_329
    d/dt(ERBP_G_GAB) <- v_330 - v_331 - v_334 + v_362 - v_398 + v_399
    d/dt(ERBP_ShP_G_GAB) <- v_332 - v_333 - v_335 + v_359 - v_388 + v_389
    d/dt(ERBP_G_GABP) <- v_334 - v_336 + v_337 - v_344 + v_345 - v_360 + v_361 + v_375 - v_376 + v_395 - v_396 + v_397 - v_801 + v_802
    d/dt(ERBP_ShP_G_GABP) <- v_335 - v_339 + v_340 - v_342 + v_343 - v_357 + v_358 + v_373 - v_374 + v_381 + v_393 - v_394 - v_798 + v_799
    d/dt(ERBP_G_GABP_PK) <- v_336 - v_337 - v_338 + v_384
    d/dt(ERBP_G_GABP_PKP) <- v_338 - v_363 + v_364 + v_367 - v_369 + v_370 - v_382 + v_383 - v_395 + v_396
    d/dt(ERBP_ShP_G_GABP_PK) <- v_339 - v_340 - v_341 + v_387
    d/dt(ERBP_ShP_G_GABP_PKP) <- v_341 - v_365 + v_366 + v_368 - v_371 + v_372 - v_385 + v_386 - v_393 + v_394
    d/dt(ERBP_ShP_G_GABP_GAP) <- v_342 - v_343 - v_349 + v_350 + v_351
    d/dt(ERBP_G_GABP_GAP) <- v_344 - v_345 - v_346 + v_347 + v_348
    d/dt(ERBP_G_GABP_GAP_Ras_GTP) <- v_346 - v_347 - v_348
    d/dt(ERBP_ShP_G_GABP_GAP_Ras_GTP) <- v_349 - v_350 - v_351
    d/dt(ERBP_PK) <- v_352 - v_353 - v_354 + v_595
    d/dt(ERBP_PKP) <- v_354 + v_355 - v_356 - v_390 + v_391 + v_392 - v_593 + v_594
    d/dt(ERBP_ShP_G_GABP_PhoA) <- v_357 - v_358 - v_359
    d/dt(ERBP_G_GABP_PhoA) <- v_360 - v_361 - v_362
    d/dt(ERBP_G_GABP_PKP_PIP2) <- v_363 - v_364 - v_367
    d/dt(ERBP_ShP_G_GABP_PKP_PIP2) <- v_365 - v_366 - v_368
    d/dt(ERBP_G_GABP_PKP_PIP3) <- v_369 - v_370
    d/dt(ERBP_ShP_G_GABP_PKP_PIP3) <- v_371 - v_372
    d/dt(ERBP_G_GAB_PIP3) <- v_377 - v_378 - v_397 + v_398 - v_399
    d/dt(ERBP_ShP_G_GAB_PIP3) <- v_379 - v_380 - v_381 + v_388 - v_389
    d/dt(ERBP_G_GABP_PKP_PhoB) <- v_382 - v_383 - v_384
    d/dt(ERBP_ShP_G_GABP_PKP_PhoB) <- v_385 - v_386 - v_387
    d/dt(ERBP_PKP_PIP2) <- v_390 - v_391 - v_392
    d/dt(ERBP_ShP_G_S_Ras_GDP) <- v_299 - v_300 - v_301 + v_302
    d/dt(ERB3P) <- - v_400 + v_401 + v_403 - v_404 - v_405 + v_406 + v_409 - v_410 - v_411 + v_412 + v_414 - v_415 + v_418 - v_419 + v_422 - v_423 - v_446 + v_447 - v_479 + v_480 - v_482 + v_483 + v_530 - v_531 - v_534 + v_535 + v_536 - v_537 - v_543 + v_544 + 2 * v_545 - 2 * v_546 + v_554 - v_555 - v_580 + v_581 - v_586 + v_587 + v_591 - v_592
    d/dt(ERB3P_PL) <- v_400 - v_401 - v_402
    d/dt(ERB3P_PLP) <- v_402 - v_403 + v_404
    d/dt(ERB3P_G) <- v_405 - v_406 - v_407 + v_408 + v_456 - v_457 + v_458 - v_498 + v_499 - v_500 + v_501 + v_806
    d/dt(ERB3P_G_S) <- v_407 - v_408 - v_409 + v_410 - v_436 + v_437 + v_442 - v_443 - v_444 + v_445 - v_454 + v_455
    d/dt(ERB3P_Sh) <- v_411 - v_412 - v_413
    d/dt(ERB3P_ShP) <- v_413 - v_414 + v_415 - v_416 + v_417 - v_424 + v_425
    d/dt(ERB3P_ShP_G) <- v_416 - v_417 - v_418 + v_419 - v_420 + v_421 + v_453 - v_459 + v_460 - v_496 + v_497 - v_502 + v_503 + v_809
    d/dt(ERB3P_ShP_G_S) <- v_420 - v_421 - v_422 + v_423 + v_424 - v_425 - v_426 + v_427 + v_432 - v_433 - v_434 + v_435 - v_451 + v_452
    d/dt(ERB3P_Sh_G_S_Ras_GDP) <- v_426 - v_427 - v_428 + v_429
    d/dt(ERB3P_Sh_G_S_Ras) <- v_428 - v_429 - v_430 + v_431 + v_434 - v_435
    d/dt(ERB3P_Sh_G_S_Ras_GTP) <- v_430 - v_431 - v_432 + v_433
    d/dt(ERB3P_G_S_Ras_GDP) <- v_436 - v_437 - v_438 + v_439
    d/dt(ERB3P_G_S_Ras) <- v_438 - v_439 - v_440 + v_441 + v_444 - v_445
    d/dt(ERB3P_G_S_Ras_GTP) <- v_440 - v_441 - v_442 + v_443
    d/dt(ERB3P_GAP) <- v_446 - v_447 - v_448 + v_449 + v_450
    d/dt(ERB3P_GAP_Ras_GTP) <- v_448 - v_449 - v_450
    d/dt(ERB3P_Sh_G_S_ERKPP) <- v_451 - v_452 - v_453
    d/dt(ERB3P_G_S_ERKPP) <- v_454 - v_455 - v_456
    d/dt(ERB3P_G_GAB) <- v_457 - v_458 - v_461 + v_489 - v_521 + v_522
    d/dt(ERB3P_ShP_G_GAB) <- v_459 - v_460 - v_462 + v_486 - v_511 + v_512
    d/dt(ERB3P_G_GABP) <- v_461 - v_463 + v_464 - v_471 + v_472 - v_487 + v_488 + v_498 - v_499 + v_518 - v_519 + v_520 - v_804 + v_805
    d/dt(ERB3P_ShP_G_GABP) <- v_462 - v_466 + v_467 - v_469 + v_470 - v_484 + v_485 + v_496 - v_497 + v_504 + v_516 - v_517 - v_807 + v_808
    d/dt(ERB3P_G_GABP_PK) <- v_463 - v_464 - v_465 + v_507
    d/dt(ERB3P_G_GABP_PKP) <- v_465 - v_490 + v_491 + v_494 - v_505 + v_506 - v_518 + v_519
    d/dt(ERB3P_ShP_G_GABP_PK) <- v_466 - v_467 - v_468 + v_510
    d/dt(ERB3P_ShP_G_GABP_PKP) <- v_468 - v_492 + v_493 + v_495 - v_508 + v_509 - v_516 + v_517
    d/dt(ERB3P_ShP_G_GABP_GAP) <- v_469 - v_470 - v_476 + v_477 + v_478
    d/dt(ERB3P_G_GABP_GAP) <- v_471 - v_472 - v_473 + v_474 + v_475
    d/dt(ERB3P_G_GABP_GAP_Ras_GTP) <- v_473 - v_474 - v_475
    d/dt(ERB3P_ShP_G_GABP_GAP_Ras_GTP) <- v_476 - v_477 - v_478
    d/dt(ERB3P_PK) <- v_479 - v_480 - v_481 + v_598
    d/dt(ERB3P_PKP) <- v_481 + v_482 - v_483 - v_513 + v_514 + v_515 - v_596 + v_597
    d/dt(ERB3P_ShP_G_GABP_PhoA) <- v_484 - v_485 - v_486
    d/dt(ERB3P_G_GABP_PhoA) <- v_487 - v_488 - v_489
    d/dt(ERB3P_G_GABP_PKP_PIP2) <- v_490 - v_491 - v_494
    d/dt(ERB3P_ShP_G_GABP_PKP_PIP2) <- v_492 - v_493 - v_495
    d/dt(ERB3P_G_GAB_PIP3) <- v_500 - v_501 - v_520 + v_521 - v_522
    d/dt(ERB3P_ShP_G_GAB_PIP3) <- v_502 - v_503 - v_504 + v_511 - v_512
    d/dt(ERB3P_G_GABP_PKP_PhoB) <- v_505 - v_506 - v_507
    d/dt(ERB3P_ShP_G_GABP_PKP_PhoB) <- v_508 - v_509 - v_510
    d/dt(ERB3P_PKP_PIP2) <- v_513 - v_514 - v_515
    d/dt(ERB3) <- - v_523 + v_524 - v_532 + v_533 - v_538 + v_539 - 2 * v_541 + 2 * v_542 - v_547 + v_548 - v_551 + v_552 - v_556 + v_557 - v_576 + v_577 + v_582 - v_586 + v_587
    d/dt(R_ERB3) <- v_523 - v_524 - v_525 + v_526
    d/dt(Rl_ERB3) <- v_525 - v_526 - v_527 + v_532 - v_533
    d/dt(RlP_ERB3P) <- v_527 - v_528 + v_529 - v_536 + v_537 + v_590
    d/dt(RP_ERB3P) <- v_528 - v_529 - v_530 + v_531 + v_540 + v_563 - v_564 - v_591 + v_592
    d/dt(R_ERB3P) <- v_534 - v_535 - v_588 + v_589
    d/dt(RP_ERB3) <- v_538 - v_539 - v_540
    d/dt(ERB3_ERB3) <- v_541 - v_542 - v_578 + v_579 + v_585
    d/dt(ERB3P_ERB) <- v_543 - v_544
    d/dt(ERB3P_ERB3P) <- - v_545 + v_546 - v_583 + v_584
    d/dt(ERB3_ERB) <- v_547 - v_548 - v_549 + v_550
    d/dt(EGF_ERB3_ERB) <- v_549 - v_550 + v_572 - v_573
    d/dt(ERB3_ERBP) <- v_551 - v_552 - v_553
    d/dt(ERB3P_ERBP) <- v_553 - v_554 + v_555 + v_570 - v_571
    d/dt(EGF_ERB3) <- v_556 - v_557 - v_558 + v_559 - v_560 + v_561 - v_567 + v_568 - v_572 + v_573 - v_576 + v_577
    d/dt(EGF_ERB3_R) <- v_558 - v_559
    d/dt(EGF_ERB3_RP) <- v_560 - v_561 - v_562
    d/dt(EGF_ERB3P_RP) <- v_562 - v_563 + v_564 - v_565 + v_566
    d/dt(EGF_ERB3P) <- v_565 - v_566 + v_574 - v_575
    d/dt(EGF_ERB3_ERBP) <- v_567 - v_568 - v_569
    d/dt(EGF_ERB3P_ERBP) <- v_569 - v_570 + v_571 - v_574 + v_575
    d/dt(EGF_ERB3_ERB3) <- v_576 - v_577 + v_578 - v_579
    d/dt(ERB3P_ERB3) <- v_586 - v_587
    d/dt(Rl_ERB3P) <- v_588 - v_589 - v_590
    d/dt(ERBP_PKP_PhoB) <- v_593 - v_594 - v_595
    d/dt(ERB3P_PKP_PhoB) <- v_596 - v_597 - v_598
    d/dt(RP_PKP_PhoB) <- v_599 - v_600 - v_601
    d/dt(Cadh) <- - v_603 + v_604 - v_607 + v_608 + v_611 + v_619
    d/dt(BetaCatenin_Cadh) <- v_603 - v_604 - v_605 + v_606 - v_609 + v_610 - v_617 + v_618
    d/dt(BetaCatenin_Cadh_PTP) <- v_605 - v_606 - v_615 + v_616
    d/dt(Cadh_PTP) <- v_607 - v_608 - v_612 + v_613 + v_614 + v_615 - v_616
    d/dt(BetaCatenin_Cadh_RP) <- v_609 - v_610 - v_611
    d/dt(BetaCateninY654) <- v_611 - v_612 + v_613 + v_619 - v_664 + v_665 - v_850
    d/dt(BetaCateninY654_Cadh_PTP) <- v_612 - v_613 - v_614
    d/dt(BetaCatenin_Cadh_ERBP) <- v_617 - v_618 - v_619
    d/dt(DIMTGF) <- v_620 - v_621 - v_622 + v_623
    d/dt(DIMTBRII) <- - v_622 + v_623 + v_631 - v_632
    d/dt(DIMTGF_DIMTBRII) <- v_622 - v_623 - v_624 + v_625 - v_670 + v_671
    d/dt(DIMTBRI) <- - v_624 + v_625 + v_629 - v_630 + v_674
    d/dt(DIMTGF_DIMTBRII_DIMTBRI) <- v_624 - v_625 - v_626
    d/dt(DIMTGF_DIMTBRII_DIMTBRIP) <- v_626 - v_627 + v_628 + v_633 - v_634 + v_635 + v_636 - v_637 + v_638 + v_639 + v_670 - v_671
    d/dt(PP1C) <- - v_672 + v_673 + v_674
    d/dt(SMADII) <- - v_627 + v_628 + v_663
    d/dt(DIMTGF_DIMTBRII_DIMTBRIP_SMADII) <- v_627 - v_628 - v_633
    d/dt(TBRI) <- - 2 * v_629 + 2 * v_630
    d/dt(TBRII) <- - 2 * v_631 + 2 * v_632
    d/dt(SMADIIP) <- v_633 - v_652 + v_653 - v_661 + v_662
    d/dt(SMADIII) <- - v_634 + v_635 + v_660
    d/dt(DIMTGF_DIMTBRII_DIMTBRIP_SMADIII) <- v_634 - v_635 - v_636
    d/dt(SMADIIIP) <- v_636 - v_654 + v_655 - v_658 + v_659
    d/dt(TAK) <- - v_637 + v_638 + v_648 - v_752 + v_753
    d/dt(DIMTGF_DIMTBRII_DIMTBRIP_TAK) <- v_637 - v_638 - v_639
    d/dt(TAKP) <- v_639 - v_646 + v_647 + v_754 - v_755 + v_756
    d/dt(NLK) <- v_651 - v_757 + v_758
    d/dt(NLKP) <- - v_640 + v_641 + v_642 - v_649 + v_650 + v_759
    d/dt(TCFLEF) <- - v_640 + v_641 + v_645 - v_656 + v_657 - v_664 + v_665 - v_760 + v_761 - v_766 + v_767
    d/dt(NLKP_TCFLEF) <- v_640 - v_641 - v_642
    d/dt(TCFLEFP) <- v_642 - v_643 + v_644
    d/dt(Pase8) <- - v_643 + v_644 + v_645
    d/dt(TCFLEFP_Pase8) <- v_643 - v_644 - v_645
    d/dt(Pase9) <- - v_646 + v_647 + v_648
    d/dt(TAKP_Pase9) <- v_646 - v_647 - v_648
    d/dt(NLKP_Pase10) <- v_649 - v_650 - v_651
    d/dt(Pase10) <- - v_649 + v_650 + v_651
    d/dt(SMAD4) <- - v_652 + v_653 - v_654 + v_655 - v_766 + v_767
    d/dt(SMADIIP_SMAD4) <- v_652 - v_653 - v_675 + v_676
    d/dt(SMADIIIP_SMAD4) <- v_654 - v_655 - v_677 + v_678
    d/dt(PP1A) <- - v_658 + v_659 + v_660 - v_661 + v_662 + v_663
    d/dt(TCFLEF_BetaCatenin) <- v_656 - v_657 - v_668 + v_669
    d/dt(TFBS) <- - v_666 + v_667 - v_668 + v_669 - v_762 + v_763 - v_768 + v_769
    d/dt(SMADIIIP_PP1A) <- v_658 - v_659 - v_660
    d/dt(SMADIIP_PP1A) <- v_661 - v_662 - v_663
    d/dt(TCFLEF_BetaCateninY654) <- v_664 - v_665 - v_666 + v_667
    d/dt(TCFLEF_BetaCateninY654_TFBS) <- v_666 - v_667
    d/dt(TCFLEF_BetaCatenin_TFBS) <- v_668 - v_669
    d/dt(DIMTBRIP) <- - v_670 + v_671 - v_672 + v_673
    d/dt(DIMTBRIP_PP1C) <- v_672 - v_673 - v_674
    d/dt(SMADIIP_SMAD4_TFBSI) <- v_675 - v_676
    d/dt(SMADIIIP_SMAD4_TFBSI) <- v_677 - v_678
    d/dt(Ras_GTP_PK) <- v_679 - v_680 - v_681
    d/dt(Ras_GTP_PKP) <- v_681 - v_682 + v_683 - v_684 + v_685 - v_686 + v_687 + v_689
    d/dt(Ras_GTP_PKP_PIP2) <- v_684 - v_685 - v_689
    d/dt(Ras_GTP_PKP_PhoB) <- v_686 - v_687 - v_688
    d/dt(AP1) <- - v_690 + v_691 + v_695 - v_696 + v_697
    d/dt(ERKPP_AP1) <- v_690 - v_691 - v_692
    d/dt(AP1P) <- v_692 - v_693 + v_694 - v_698 + v_699
    d/dt(Pase12) <- - v_693 + v_694 + v_695
    d/dt(AP1P_Pase12) <- v_693 - v_694 - v_695
    d/dt(TFBSII) <- - v_696 + v_697 - v_698 + v_699
    d/dt(AP1_TFBSII) <- v_696 - v_697
    d/dt(AP1P_TFBSII) <- v_698 - v_699
    d/dt(FRZ) <- - v_700 + v_701
    d/dt(WNT_FRZ) <- v_700 - v_701 - v_702 + v_703
    d/dt(LRP6) <- - v_702 + v_703
    d/dt(WNT_FRZ_LRP6) <- v_702 - v_703 - v_704 + v_705 - v_752 + v_753 + v_754
    d/dt(DVL) <- - v_704 + v_705
    d/dt(WNT_FRZ_LRP6_DVL) <- v_704 - v_705 - v_712 + v_713 + v_724
    d/dt(AXN) <- - v_706 + v_707 - v_715 + v_716 + v_727 + v_735
    d/dt(AXN_GSK) <- v_706 - v_707 - v_708
    d/dt(AXNP_GSK) <- v_708 - v_709 + v_710 - v_725 + v_726 - v_731 + v_732 + v_736 - v_737 - v_773 + v_774 + v_775
    d/dt(AXNP_GSK_APC) <- v_709 - v_710 - v_711
    d/dt(AXNP_GSK_APCP) <- v_711 - v_717 + v_718 + v_719 - v_736 + v_737
    d/dt(WNT_FRZ_LRP6_DVL_GSK) <- v_712 - v_713 - v_714
    d/dt(WNT_FRZ_LRP6P_DVL_GSK) <- v_714 - v_715 + v_716 - v_722 + v_723
    d/dt(WNT_FRZ_LRP6P_DVL_GSK_AXN) <- v_715 - v_716
    d/dt(AXNP_GSK_APCP_BetaCatenin) <- v_717 - v_718 - v_719
    d/dt(BetaCateninP) <- v_719 - v_720 - v_728 + v_729 + v_775
    d/dt(WNT_FRZ_LRP6P_DVL_GSK_PhoE) <- v_722 - v_723 - v_724
    d/dt(AXNP_GSK_PhoE) <- v_725 - v_726 - v_727
    d/dt(BetaCateninP_PhoE) <- v_728 - v_729 - v_730
    d/dt(AXNP) <- v_731 - v_732 - v_733 + v_734
    d/dt(AXNP_PhoE) <- v_733 - v_734 - v_735
    d/dt(APCP) <- v_736 - v_737 - v_738 + v_739
    d/dt(APCP_PhoE) <- v_738 - v_739 - v_740
    d/dt(PIP2_PLCyP) <- v_742 - v_743 - v_744
    d/dt(IP3) <- v_744 - v_747
    d/dt(DAG) <- v_744 - v_745 + v_746 - v_748 + v_751
    d/dt(PKC) <- - v_745 + v_746 + v_751
    d/dt(DAG_PKC) <- v_745 - v_746 - v_749 + v_750
    d/dt(WNT_FRZ_LRP6_TAK) <- v_752 - v_753 - v_754
    d/dt(TAB) <- - v_755 + v_756
    d/dt(TAKP_TAB) <- v_755 - v_756 - v_757 + v_758 + v_759
    d/dt(TAKP_TAB_NLK) <- v_757 - v_758 - v_759
    d/dt(GROUCHO) <- - v_760 + v_761
    d/dt(GROUCHO_TCFLEF) <- v_760 - v_761 - v_762 + v_763
    d/dt(GROUCHO_TCFLEF_TFBS) <- v_762 - v_763
    d/dt(APC_BetaCatenin) <- v_764 - v_765
    d/dt(TFBSI) <- - v_675 + v_676 - v_677 + v_678
    d/dt(SMAD4_TCFLEF) <- v_766 - v_767 - v_768 + v_769
    d/dt(SMAD4_TCFLEF_TFBS) <- v_768 - v_769
    d/dt(DAG_PKC_Raf) <- v_749 - v_750 - v_751
    d/dt(AXNP_GSK_BetaCatenin) <- v_773 - v_774 - v_775
    d/dt(G_S_ERKPP) <- v_776 - v_777 - v_778
    d/dt(MDM2) <- - v_779 + v_780 + v_789 - v_816 + v_817
    d/dt(AKTP_MDM2) <- v_779 - v_780 - v_781
    d/dt(MDM2P) <- v_781 - v_782 + v_783 + v_784 - v_787 + v_788
    d/dt(TP53) <- - v_782 + v_783 + v_786 - v_790 + v_791 - v_851
    d/dt(MDM2P_TP53) <- v_782 - v_783 - v_784
    d/dt(TP53U) <- v_784 - v_785
    d/dt(Pho13) <- - v_787 + v_788 + v_789
    d/dt(TFBSIV) <- - v_790 + v_791
    d/dt(TP53_TFBSIV) <- v_790 - v_791
    d/dt(RP_ShP_G_GABP_ERKPP) <- v_792 - v_793 - v_794
    d/dt(RP_G_GABP_ERKPP) <- v_795 - v_796 - v_797
    d/dt(ERBP_ShP_G_GABP_ERKPP) <- v_798 - v_799 - v_800
    d/dt(ERBP_G_GABP_ERKPP) <- v_801 - v_802 - v_803
    d/dt(ERB3P_G_GABP_ERKPP) <- v_804 - v_805 - v_806
    d/dt(ERB3P_ShP_G_GABP_ERKPP) <- v_807 - v_808 - v_809
    d/dt(GABP_ERKPP) <- v_810 - v_811 - v_815
    d/dt(GABPP) <- v_794 + v_797 + v_800 + v_803 + v_806 + v_809 - v_812 + v_813 + v_815
    d/dt(GABPP_PhoA) <- v_812 - v_813 - v_814
    d/dt(MDM2P_Pho13) <- v_787 - v_788 - v_789
    d/dt(ARF) <- - v_816 + v_817
    d/dt(ARF_MDM2) <- v_816 - v_817
    d/dt(CYCLIND1) <- - v_818 + v_819
    d/dt(CDK4) <- - v_818 + v_819
    d/dt(CYCLIND1_CDK4) <- v_818 - v_819 - v_826 + v_827 + v_828 - v_842 + v_843
    d/dt(CYCLINE) <- - v_820 + v_821
    d/dt(CDK2) <- - v_820 + v_821
    d/dt(CYCLINE_CDK2) <- v_820 - v_821 - v_829 + v_830 + v_831
    d/dt(RB) <- - v_824 + v_825 - v_826 + v_827 + v_837
    d/dt(CYCLIND1_CDK4_RB) <- v_826 - v_827 - v_828
    d/dt(RBP) <- v_828 - v_829 + v_830 + v_834 - v_835 + v_836
    d/dt(E2F) <- - v_822 + v_823
    d/dt(DP1) <- - v_822 + v_823
    d/dt(E2F_DP1) <- v_822 - v_823 - v_824 + v_825 - v_840 + v_841
    d/dt(E2F_DP1_RB) <- v_824 - v_825 - v_838 + v_839
    d/dt(CYCLINE_CDK2_RBP) <- v_829 - v_830 - v_831
    d/dt(RBPP) <- v_831 - v_832 + v_833
    d/dt(Pho14) <- - v_832 + v_833 + v_834 - v_835 + v_836 + v_837
    d/dt(RBPP_Pho14) <- v_832 - v_833 - v_834
    d/dt(RBP_Pho14) <- v_835 - v_836 - v_837
    d/dt(TFBSV) <- - v_838 + v_839 - v_840 + v_841
    d/dt(E2F_DP1_RB_TFBSV) <- v_838 - v_839
    d/dt(E2F_DP1_TFBSV) <- v_840 - v_841
    d/dt(P16) <- - v_842 + v_843
    d/dt(CYCLIND1_CDK4_P16) <- v_842 - v_843
    d/dt(Pho16) <- - v_847 + v_848 + v_849
    d/dt(CDC25C) <- - v_844 + v_845 + v_849
    d/dt(CDC25C_ERKPP) <- v_844 - v_845 - v_846
    d/dt(CDC25CP) <- - v_225 + v_226 + v_227 - v_228 + v_229 + v_230 - v_257 + v_258 + v_259 - v_270 + v_271 + v_272 - v_580 + v_581 + v_582 - v_583 + v_584 + v_585 + v_846 - v_847 + v_848
    d/dt(CDC25CP_Pho16) <- v_847 - v_848 - v_849
    d/dt(CDC25CP_ERB3P) <- v_580 - v_581 - v_582
    d/dt(CDC25CP_ERB3P_ERB3P) <- v_583 - v_584 - v_585
    d/dt(CDC25CP_ERBP) <- v_257 - v_258 - v_259
    d/dt(CDC25CP_ERBP_ERBP) <- v_270 - v_271 - v_272
    d/dt(CDC25CP_RP) <- v_225 - v_226 - v_227
    d/dt(CDC25CP_RP_RP) <- v_228 - v_229 - v_230
    d/dt(PIP3_PTEN) <- v_136 - v_137 - v_138

    # ODEs for the 5 drug and drug-target complex species
    d/dt(DBF) <- -v_dbf_f + v_dbf_r - v_dbf_deg
    d/dt(DBF_Raf) <- v_dbf_f - v_dbf_r
    d/dt(TMT) <- -v_tmt1_f + v_tmt1_r - v_tmt2_f + v_tmt2_r
    d/dt(TMT_MEKPP) <- v_tmt1_f - v_tmt1_r - v_tmt3_f + v_tmt3_r
    d/dt(TMT_ERK_MEKPP) <- v_tmt2_f - v_tmt2_r + v_tmt3_f - v_tmt3_r

    # Nonzero initial conditions for dynamic species (remaining 343 dynamic species start at 0)
    R(0) <- init_r
    PLCy(0) <- init_plcy
    Grb(0) <- init_grb
    SOS(0) <- init_sos
    Shc(0) <- init_shc
    Ras(0) <- init_ras
    Raf(0) <- init_raf
    Pase1(0) <- init_pase1
    MEK(0) <- init_mek
    Pase2(0) <- init_pase2
    ERK(0) <- init_erk
    Pase3(0) <- init_pase3
    GAP(0) <- init_gap
    Pase5(0) <- init_pase5
    GAB(0) <- init_gab
    PTEN(0) <- pten_lof_scale * init_pten
    PhoA(0) <- init_phoa
    AKT(0) <- init_akt
    PDK1(0) <- init_pdk1
    TAKT(0) <- init_takt
    GSK(0) <- init_gsk
    PhoB(0) <- init_phob
    PhoC(0) <- init_phoc
    PI3K(0) <- init_pi3k
    APC(0) <- init_apc
    PhoE(0) <- init_phoe
    PTP(0) <- init_ptp
    ERB(0) <- init_erb
    PTP1E(0) <- init_ptp1e
    PaseX(0) <- init_pasex
    ERB3(0) <- init_erb3
    Cadh(0) <- init_cadh
    PP1C(0) <- init_pp1c
    SMADII(0) <- init_smadii
    TBRI(0) <- init_tbri
    TBRII(0) <- init_tbrii
    SMADIII(0) <- init_smadiii
    TAK(0) <- init_tak
    NLK(0) <- init_nlk
    TCFLEF(0) <- init_tcflef
    Pase8(0) <- init_pase8
    Pase9(0) <- init_pase9
    Pase10(0) <- init_pase10
    SMAD4(0) <- init_smad4
    PP1A(0) <- init_pp1a
    TFBS(0) <- init_tfbs
    AP1(0) <- init_ap1
    Pase12(0) <- init_pase12
    TFBSII(0) <- init_tfbsii
    FRZ(0) <- init_frz
    LRP6(0) <- init_lrp6
    DVL(0) <- init_dvl
    AXN(0) <- init_axn
    PKC(0) <- init_pkc
    TAB(0) <- init_tab
    GROUCHO(0) <- init_groucho
    TFBSI(0) <- init_tfbsi
    MDM2(0) <- init_mdm2
    Pho13(0) <- init_pho13
    TFBSIV(0) <- init_tfbsiv
    ARF(0) <- init_arf
    CYCLIND1(0) <- init_cyclind1
    CDK4(0) <- init_cdk4
    CYCLINE(0) <- init_cycline
    CDK2(0) <- init_cdk2
    RB(0) <- init_rb
    E2F(0) <- init_e2f
    DP1(0) <- init_dp1
    Pho14(0) <- init_pho14
    TFBSV(0) <- init_tfbsv
    P16(0) <- init_p16
    Pho16(0) <- init_pho16
    CDC25C(0) <- init_cdc25c

    # Key derived observables
    ERK_frac_act <- ERKPP / init_erk
  })
}
