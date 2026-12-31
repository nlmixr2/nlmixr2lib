FeleParanj_2024_lu177psma_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, MATLAB SimBiology). Physiologically based",
    "radiopharmacokinetic (PBRPK) model of a 177Lu-labelled PSMA-targeting",
    "ligand in a virtual man with metastatic prostate cancer, extending the",
    "Kletting 2016 177Lu-PSMA I&T structure with ligand binding to serum",
    "albumin. Labelled (hot) and unlabelled (cold) ligand compete for the",
    "same finite pool of PSMA binding sites in nine receptor-positive regions",
    "(two tumour lesions, a lumped tumour remainder, salivary glands, liver,",
    "spleen, GI tract, prostate and kidneys; vascular, interstitial,",
    "receptor-bound and internalised sub-compartments) and 177Lu decay",
    "converts a hot molecule into a cold one in place. Every vascular space,",
    "the arteries, the veins and the tumour interstitium also carry free",
    "albumin and the hot- and cold-ligand-albumin complexes; complexes are",
    "not filtered and cannot bind PSMA, and only in tumours do albumin and",
    "complexes cross into the interstitium. The kidneys filter free ligand",
    "into a tubular space, excrete 96 percent and return the rest through a",
    "tubular-cell pool. Eight receptor-negative tissues carry vascular and",
    "interstitial spaces. 183 ODE states; amounts in nmol, time in minutes.",
    "A deterministic simulation model with no estimated parameters: the",
    "shipped values are the authors' baseline virtual patient with albumin",
    "binding switched off.",
    sep = " "
  )
  reference <- paste(
    "Fele-Paranj A, Saboury B, Uribe C, Rahmim A. Physiologically based",
    "radiopharmacokinetic (PBRPK) modeling to simulate and analyze",
    "radiopharmaceutical therapies: studies of non-linearities, multi-bolus",
    "injections, and albumin binding. EJNMMI Radiopharm Chem. 2024;9:6.",
    "doi:10.1186/s41181-023-00236-w.",
    sep = " "
  )
  vignette <- "FeleParanj_2024_lu177psma_pbpk"
  dosing <- c("pven_lab", "pven_unl")
  units <- list(time = "min", dosing = "nmol", concentration = "nmol/L")

  paper_specific_compartment_pattern <-
    "^(pv|pint|rp|pintern|pintra|part|pven|pvalb|pintalb|partalb|pvenalb|alb|urine|cleared)_"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales eight ICRP Reference Man organ volumes, each written in",
        "Additional file 1 S.4 as coefficient * bodyWeight/71, and sets the",
        "rest-of-body volume V_Rest = bodyWeight - sum of organ volumes",
        "(density 1 kg/L). The authors' baseline virtual patient has",
        "bodyWeight = 100 kg (S.4 parameter table)."
      ),
      source_name = "bodyWeight"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sets the serum volume V_p = 2.8 * (1 - hematocrit) * bodySurfaceArea",
        "(S.4 initial assignment 117), hence the total serum flow F = 1.23 * V_p",
        "and every vascular sub-volume written as a fraction of V_p.",
        "Baseline virtual patient: 1.9 m^2."
      ),
      source_name = "bodySurfaceArea"
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as the fraction hematocrit = HCT/100. Sets V_p and the vascular",
        "fractions of the tumours, salivary glands and prostate and the",
        "prostate perfusion density f_Prostate = 0.18 * (1 - hematocrit).",
        "Baseline virtual patient: 0.4 (40 %).",
        "Units: volume fraction x 100."
      ),
      source_name = "hematocrit"
    ),
    TER_MAG3 = list(
      description = "Tubular extraction rate measured by 99mTc-MAG3 renography",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Converted to the glomerular filtration rate GFR = TER_Kidney / 3 *",
        "201/151 (S.4 initial assignment 115; the upstream Kletting 2016",
        "conversion is 20/15) and scaled by the sieving ratio phi = 0.66.",
        "The SimBiology parameter TER_Kidney is in L/min; baseline virtual",
        "patient 0.2 L/min = 200 mL/min."
      ),
      source_name = "TER_Kidney"
    ),
    ORGVOL_KIDNEY = list(
      description = "Measured total kidney volume",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "SimBiology compartment Kidney (L). Split into vascular (5.5 %),",
        "interstitial (15 %) and tubular-cell (two thirds of the remainder)",
        "sub-volumes. Baseline virtual patient 0.311 L = 311 mL."
      ),
      source_name = "Kidney"
    ),
    ORGVOL_SALGLAND = list(
      description = "Measured total salivary gland volume",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "SimBiology compartment SG (L). Baseline virtual patient",
        "0.021 L = 21 mL."
      ),
      source_name = "SG"
    ),
    ORGVOL_TUMOR1 = list(
      description = "Volume of explicitly modelled tumour lesion 1",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "SimBiology parameter Tumor1Volume (L) times Tumor1VolumeCoeff (1).",
        "Tumour 1 is the lesion whose volume and receptor density the paper",
        "sweeps and whose absorbed dose the figures report as 'tumor dose'.",
        "Baseline virtual patient 0.01 L = 10 mL; the albumin study used",
        "0.005 L = 5 mL."
      ),
      source_name = "Tumor1Volume"
    ),
    ORGVOL_TUMOR2 = list(
      description = "Volume of explicitly modelled tumour lesion 2",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "SimBiology compartment Tumor2 (L). Baseline virtual patient",
        "0.34 L = 340 mL; the albumin study used 0.005 L = 5 mL."
      ),
      source_name = "Tumor2"
    )
  )

  paper_specific_parameters <- c(
    "conc_alb",
    "kps_brain",
    "kps_tumor1",
    "kps_tumor2",
    "kps_tumorrest",
    "kpsalb_tumor1",
    "kpsalb_tumor2",
    "kpsalb_tumorrest",
    "r0_tumorrest",
    "kps_muscle",
    "kps_prostate",
    "ratio_sieving_ligand_edta",
    "f_excreted_filtered"
  )

  compartmentData <- list(
    pv_tumor2_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_tumor2_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_tumor2_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_tumor2_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_tumor2 = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_tumor2_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tumor", verified = TRUE),
    pint_tumor2_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tumor", verified = TRUE),
    pintalb_tumor2_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    pintalb_tumor2_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    alb_pint_tumor2 = list(analyte = "albumin (free)", units = "nmol", specimen = "tumor", verified = TRUE),
    rp_tumor2_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tumor", verified = TRUE),
    rp_tumor2_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tumor", verified = TRUE),
    pintern_tumor2_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_tumor2_unl = list(
      analyte = "PSMA ligand (unlabelled)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    part_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    part_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    partalb_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    partalb_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_part = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pven_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pven_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvenalb_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvenalb_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pven = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_tumor1_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_tumor1_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_tumor1_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_tumor1_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_tumor1 = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_tumor1_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tumor", verified = TRUE),
    pint_tumor1_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tumor", verified = TRUE),
    pintalb_tumor1_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    pintalb_tumor1_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    alb_pint_tumor1 = list(analyte = "albumin (free)", units = "nmol", specimen = "tumor", verified = TRUE),
    rp_tumor1_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tumor", verified = TRUE),
    rp_tumor1_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tumor", verified = TRUE),
    pintern_tumor1_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_tumor1_unl = list(
      analyte = "PSMA ligand (unlabelled)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    pv_kidney_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_kidney_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_kidney_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_kidney_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_kidney = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_kidney_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_kidney_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_kidney_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_kidney_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_kidney_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_kidney_unl = list(
      analyte = "PSMA ligand (unlabelled)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    pv_heart_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_heart_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_heart_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_heart_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_heart = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_heart_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_heart_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pv_salgland_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_salgland_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_salgland_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_salgland_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_salgland = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_salgland_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_salgland_unl = list(
      analyte = "PSMA ligand (unlabelled)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    rp_salgland_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_salgland_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_salgland_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    pintern_salgland_unl = list(
      analyte = "PSMA ligand (unlabelled)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    pv_bone_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_bone_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_bone_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_bone_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_bone = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_bone_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_bone_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pv_tumorrest_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_tumorrest_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_tumorrest_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_tumorrest_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_tumorrest = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_tumorrest_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tumor", verified = TRUE),
    pint_tumorrest_unl = list(
      analyte = "PSMA ligand (unlabelled)",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    pintalb_tumorrest_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    pintalb_tumorrest_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    alb_pint_tumorrest = list(analyte = "albumin (free)", units = "nmol", specimen = "tumor", verified = TRUE),
    rp_tumorrest_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tumor", verified = TRUE),
    rp_tumorrest_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tumor", verified = TRUE),
    pintern_tumorrest_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    pintern_tumorrest_unl = list(
      analyte = "PSMA ligand (unlabelled)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    pv_spleen_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_spleen_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_spleen_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_spleen_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_spleen = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_spleen_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_spleen_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_spleen_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_spleen_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_spleen_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_spleen_unl = list(
      analyte = "PSMA ligand (unlabelled)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    pv_liver_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_liver_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_liver_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_liver_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_liver = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_liver_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_liver_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_liver_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_liver_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_liver_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_liver_unl = list(
      analyte = "PSMA ligand (unlabelled)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    pv_prostate_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_prostate_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_prostate_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_prostate_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_prostate = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_prostate_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_prostate_unl = list(
      analyte = "PSMA ligand (unlabelled)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    rp_prostate_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_prostate_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_prostate_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    pintern_prostate_unl = list(
      analyte = "PSMA ligand (unlabelled)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    pv_gi_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_gi_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_gi_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_gi_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_gi = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_gi_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_gi_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_gi_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_gi_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_gi_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_gi_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pv_rest_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_rest_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_rest_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_rest_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_rest = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_rest_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_rest_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pv_skin_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_skin_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_skin_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_skin_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_skin = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_skin_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_skin_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pv_muscle_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_muscle_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_muscle_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_muscle_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_muscle = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_muscle_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_muscle_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pv_brain_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_brain_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_brain_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_brain_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_brain = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_brain_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_brain_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pv_redmarrow_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_redmarrow_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_redmarrow_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_redmarrow_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_redmarrow = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_redmarrow_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_redmarrow_unl = list(
      analyte = "PSMA ligand (unlabelled)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    pv_lungs_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_lungs_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_lungs_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_lungs_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_lungs = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_lungs_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_lungs_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pv_adipose_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "serum", verified = TRUE),
    pv_adipose_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pvalb_adipose_lab = list(
      analyte = "[177Lu]Lu-PSMA ligand-albumin complex",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    pvalb_adipose_unl = list(
      analyte = "PSMA ligand-albumin complex (unlabelled ligand)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    alb_pv_adipose = list(analyte = "albumin (free)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_adipose_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_adipose_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pintra_kidney_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "tissue", verified = TRUE),
    pintra_kidney_unl = list(
      analyte = "PSMA ligand (unlabelled)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    urine_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "urine", verified = TRUE),
    urine_unl = list(analyte = "PSMA ligand (unlabelled)", units = "nmol", specimen = "urine", verified = TRUE),
    cleared_lab = list(analyte = "[177Lu]Lu-PSMA ligand", units = "nmol", specimen = "not applicable", verified = TRUE),
    cleared_unl = list(
      analyte = "PSMA ligand (unlabelled)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 0,
    n_studies = 0,
    sex_female_pct = 0,
    disease_state = paste(
      "virtual patients with metastatic, PSMA-expressing prostate cancer",
      "treated with a 177Lu-labelled PSMA ligand; no clinical data were fitted"
    ),
    dose_range = paste(
      "simulation study: 5-100 nmol labelled plus 25-800 nmol unlabelled",
      "ligand (hot/cold competition), 10 nmol labelled plus 100 nmol",
      "unlabelled ligand given as 1-10 equal boluses 10-1000 min apart",
      "(multi-bolus study) or as one bolus (albumin study); infused into the",
      "veins at 100 nmol/min"
    ),
    notes = paste(
      "Population-average physiology (ICRP Reference Man organ volumes and",
      "flow fractions) inherited from Kletting 2016. The baseline virtual",
      "patient is the authors' 'Patient2PaperFitParameters' parameter set: the",
      "kidney volume, salivary-gland volume, body surface area and TER of",
      "Kletting 2016 patient 2, with tumour volumes of 10 and 340 mL, body",
      "weight 100 kg and hematocrit 0.4. Virtual patients vary the tumour-1",
      "volume (40-2100 mL) and PSMA density (10-890 nmol/L), and the",
      "albumin study varies the ligand-albumin dissociation constant (5 to",
      "1e5 or 1e7 nmol/L).",
      sep = " "
    )
  )

  ini({
    # ---- Decay and PSMA binding (Additional file 1, S.4 parameter table) ----
    kdecay_physical <- fixed(7.15e-5) ; label("Physical decay rate of 177Lu (1/min)") # S.4 parameter 1 lambdaPhys = 7.15e-05 1/minute
    kon        <- fixed(0.046)   ; label("Association rate of ligand onto PSMA (L/nmol/min)") # S.4 parameter 4 k_on = 0.046
    koff       <- fixed(0.368)   ; label("Dissociation rate of ligand from PSMA (1/min)") # S.4 parameter 5 k_off = 0.368 (K_D = 8 nmol/L)

    # ---- Albumin binding (off in the shipped baseline) ---------------------
    conc_alb  <- fixed(0)  ; label("Albumin concentration in every albumin-bearing space (nmol/L)") # S.4 parameter 135 AlbuminDen = 0 (albumin off); albumin study 1000 nmol/L (project variant AlbuminStudyParams_KdSweep)
    kd_alb    <- fixed(1)  ; label("Ligand-albumin dissociation constant (nmol/L)") # S.4 parameter 136 K_D_Alb = 1; swept 5 to 1e7 in the albumin study (Table 3, Figs 9-11)
    koff_alb  <- fixed(10) ; label("Ligand-albumin dissociation rate (1/min)") # project variant AlbuminStudyParams_KdSweep k_off_toAlb = 10 (S.4 prints 0 with albumin off)
    kpsalb_tumor1    <- fixed(0) ; label("Albumin permeability density, tumour 1 (1/min)") # S.4 parameter 112 kPSAlb_Tumor1 = 0; albumin study 0.1
    kpsalb_tumor2    <- fixed(0) ; label("Albumin permeability density, tumour 2 (1/min)") # S.4 parameter 113 kPSAlb_Tumor2 = 0; albumin study 0.1
    kpsalb_tumorrest <- fixed(0) ; label("Albumin permeability density, tumour remainder (1/min)") # S.4 parameter 114 kPSAlb_TumorRest = 0; albumin study 0.6

    # ---- Internalisation and release ----------------------------------------
    kint_tumor1    <- fixed(0.001)   ; label("Internalisation rate, tumour 1 and every normal tissue (1/min)") # S.4 parameter 13 lambdaIntern_Tumor1 = 0.001; IAs 100, 101, 109, 132 copy it to liver, spleen, kidney and lambdaIntern_Normal
    kint_tumor2    <- fixed(0.001)   ; label("Internalisation rate, tumour 2 (1/min)") # S.4 parameter 20 lambdaIntern_Tumor2 = 0.001
    kint_tumorrest <- fixed(0.001)   ; label("Internalisation rate, tumour remainder (1/min)") # S.4 parameter 27 lambdaIntern_TumorRest = 0.001
    krel_tumor1    <- fixed(1.5e-4)  ; label("Release rate, tumour 1 (1/min)") # S.4 parameter 14 lambdaRel_Tumor1 = 0.00015
    krel_tumor2    <- fixed(1.5e-4)  ; label("Release rate, tumour 2 (1/min)") # S.4 parameter 21 lambdaRel_Tumor2 = 0.00015
    krel_salgland  <- fixed(4.2e-4)  ; label("Release rate, salivary glands (1/min)") # S.4 parameter 34 lambdaRel_SG = 0.00042
    krel_kidney    <- fixed(2.9e-4)  ; label("Release rate, kidneys, liver, spleen, GI and prostate (1/min)") # S.4 parameter 82 lambdaRel_Kidney = 0.00029; IAs 102, 103, 106-108 copy it

    # ---- PSMA binding-site densities and the tumour remainder ----------------
    rdens_tumor1    <- fixed(57)  ; label("PSMA binding-site density, tumour 1 (nmol/L)") # S.4 parameter 11 Rden_Tumor1 = 57
    rdens_tumor2    <- fixed(19)  ; label("PSMA binding-site density, tumour 2 (nmol/L)") # S.4 parameter 18 Rden_Tumor2 = 19
    rdens_tumorrest <- fixed(266) ; label("PSMA binding-site density, tumour remainder (nmol/L)") # S.4 parameter 25 Rden_TumorRest = 266
    r0_tumorrest    <- fixed(13)  ; label("PSMA binding-site amount, tumour remainder (nmol)") # S.4 parameter 26 R0_TumorRest = 13; sets V_TumorRest = 13/266 L (IA 43)
    rdens_kidney    <- fixed(14)  ; label("PSMA binding-site density, kidneys (nmol/L)") # S.4 parameter 79 Rden_Kidney = 14
    rdens_salgland  <- fixed(38)  ; label("PSMA binding-site density, salivary glands (nmol/L)") # S.4 parameter 31 Rden_SG = 38

    # ---- Perfusion densities (per unit organ volume) -------------------------
    q_tumor1_density   <- fixed(0.5)   ; label("Serum flow density, tumour 1 and tumour remainder (1/min)") # S.4 parameter 118 f_Tumor1 = 0.5; IA 38 also uses it for the tumour remainder
    q_tumor2_density   <- fixed(0.5)   ; label("Serum flow density, tumour 2 (1/min)") # S.4 parameter 119 f_Tumor2 = 0.5
    fperf_salgland <- fixed(0.074) ; label("Serum flow density, salivary glands (1/min)") # S.4 parameter 116 f_SG = 0.074
    q_prostate_density <- fixed(0.18)  ; label("Serum flow density, prostate, before the (1 - hematocrit) factor (1/min)") # S.4 IA 129 f_Prostate = 0.18 * (1 - hematocrit)

    # ---- Permeability-surface-area densities (per unit organ volume) ---------
    kps_tumor1    <- fixed(0.6)  ; label("Ligand permeability density, tumour 1 (1/min)") # S.4 parameter 95 kPS_Tumor1 = 0.6
    kps_tumor2    <- fixed(0.6)  ; label("Ligand permeability density, tumour 2 (1/min)") # S.4 parameter 96 kPS_Tumor2 = 0.6
    kps_tumorrest <- fixed(0.6)  ; label("Ligand permeability density, tumour remainder (1/min)") # S.4 parameter 97 kPS_TumorRest = 0.6
    kps_muscle    <- fixed(0.02) ; label("Ligand permeability density, muscle-like tissue (1/min)") # S.4 parameter 104 kPS_Muscle = 0.02; IAs 118-128 set the other tissues from it
    kps_prostate  <- fixed(0.1)  ; label("Ligand permeability density, prostate (1/min)") # S.4 IA 133 kPS_Prostate = 0.1
    kps_brain     <- fixed(0)    ; label("Ligand permeability density, brain (1/min)") # S.4 parameter 106 kPS_Brain = 0

    # ---- Renal handling ------------------------------------------------------
    ratio_sieving_ligand_edta <- fixed(0.66) ; label("Ratio of sieving coefficients, ligand to 51Cr-EDTA (unitless)") # S.4 parameter 84 phi = 0.66
    f_excreted_filtered    <- fixed(0.96) ; label("Excreted fraction of the filtered load (unitless)") # S.4 parameter 85 f_exc = 0.96
  })

  model({
    # =====================================================================
    # 1. Anatomy and physiology: Additional file 1 S.4 'Initial Assignments'
    #    (IA n). Volumes in L, flows and PS products in L/min, amounts in nmol,
    #    time in min. The SimBiology names are given in comments.
    # =====================================================================
    hct_frac <- HCT / 100                   # hematocrit
    vserum   <- 2.8 * (1 - hct_frac) * BSA  # V_p, IA 117
    fserum   <- vserum * 1.23               # F, IA 116

    # ---- Total organ volumes -------------------------------------------------
    vtot_kidney    <- ORGVOL_KIDNEY / 1000    # Kidney
    vtot_salgland  <- ORGVOL_SALGLAND / 1000  # SG
    vtot_tumor1    <- ORGVOL_TUMOR1 / 1000    # Tumor1, IA 134
    vtot_tumor2    <- ORGVOL_TUMOR2 / 1000    # Tumor2
    vtot_tumorrest <- r0_tumorrest / rdens_tumorrest # TumorRest, IA 43
    vtot_spleen    <- 0.183                   # IA 46
    vtot_liver     <- 1.91                    # IA 51
    vtot_prostate  <- 0.016 * WT / 71         # IA 54
    vtot_gi        <- (0.385 + 0.548 + 0.104 + 0.15) * WT / 71 # IA 57
    vtot_muscle    <- 30.078 * WT / 71        # IA 63
    vtot_skin      <- 3.408 * WT / 71         # IA 66
    vtot_brain     <- 1.45 * WT / 71          # IA 69
    vtot_lungs     <- 1 * WT / 71             # IA 72
    vtot_heart     <- 0.341 * WT / 71         # IA 75
    vtot_redmarrow <- 1.1 * WT / 71           # IA 84
    vtot_bone      <- 10.165 * WT / 71 - vtot_redmarrow # IA 78
    vtot_adipose   <- 13.465 * WT / 71        # IA 81
    vtot_rest <- WT - (vtot_lungs + vtot_brain + vtot_heart + vtot_bone +
      vtot_redmarrow + vtot_adipose + vtot_skin + vtot_gi + vtot_muscle +
      vtot_liver + vtot_kidney + vtot_spleen + vtot_prostate + vtot_salgland) # IA 60

    # ---- Vascular (serum) sub-volumes ----------------------------------------
    vv_tumor1    <- 0.05 * (1 - hct_frac) * vtot_tumor1     # IA 39
    vv_tumor2    <- 0.05 * (1 - hct_frac) * vtot_tumor2     # IA 41
    vv_tumorrest <- 0.05 * (1 - hct_frac) * vtot_tumorrest  # IA 44
    vv_spleen    <- 0.12 * vtot_spleen                      # IA 47
    vv_salgland  <- 0.03 * (1 - hct_frac) * vtot_salgland   # IA 49
    vv_liver     <- 0.085 * vtot_liver                      # IA 52
    vv_prostate  <- 0.004 * (1 - hct_frac) * vtot_prostate  # IA 55
    vv_gi        <- 0.076 * vserum                          # IA 59
    vv_muscle    <- 0.14 * vserum                           # IA 64
    vv_skin      <- 0.03 * vserum                           # IA 67
    vv_brain     <- 0.012 * vserum                          # IA 70
    vv_lungs     <- 0.105 * vserum                          # IA 73
    vv_heart     <- 0.01 * vserum                           # IA 76
    vv_redmarrow <- 0.04 * vserum                           # IA 85
    vv_bone      <- 0.07 * vserum - vv_redmarrow            # IA 79
    vv_adipose   <- 0.05 * vserum                           # IA 82
    vv_kidney    <- 0.055 * vtot_kidney                     # IA 88
    vv_art       <- 0.06 * vserum + 0.045 * vserum          # Art, IA 136
    vv_ven       <- 0.18 * vserum + 0.045 * vserum          # Vein, IA 137
    # RestVas, IA 62. The arterial and venous pools are not subtracted.
    vv_rest <- vserum - (vv_lungs + vv_brain + vv_heart + vv_bone +
      vv_redmarrow + vv_adipose + vv_skin + vv_gi + vv_muscle + vv_liver +
      vv_kidney + vv_spleen + vv_prostate + vv_salgland)

    # ---- Interstitial and other sub-volumes -----------------------------------
    vi_tumor1    <- 0.38 * vtot_tumor1      # IA 40
    vi_tumor2    <- 0.38 * vtot_tumor2      # IA 42
    vi_tumorrest <- 0.38 * vtot_tumorrest   # IA 45
    vi_spleen    <- 0.2 * vtot_spleen       # IA 48
    vi_salgland  <- 0.23 * vtot_salgland    # IA 50
    vi_liver     <- 0.2 * vtot_liver        # IA 53
    vi_prostate  <- 0.25 * vtot_prostate    # IA 56
    vi_gi        <- 8.8 * vv_gi             # IA 58
    vi_rest      <- 4.1 * vv_rest           # IA 61
    vi_muscle    <- 5.9 * vv_muscle         # IA 65
    vi_skin      <- 8.9 * vv_skin           # IA 68
    vi_brain     <- 1                       # IA 71, BrainInt = 1 L
    vi_lungs     <- 5.5 * vv_lungs          # IA 74
    vi_heart     <- 3.7 * vv_heart          # IA 77
    vi_bone      <- 8.4 * vv_bone           # IA 80
    vi_adipose   <- 15.5 * vv_adipose       # IA 83
    vi_redmarrow <- 3.7 * vv_redmarrow      # IA 86
    vi_kidney    <- 0.15 * vtot_kidney      # IA 89
    # KidneyIntera, IA 87: the tubular-cell space; it is not referenced by
    # any rate law (see vintern_kidney) and is kept for reference.
    vintra_kidney <- (vtot_kidney - vi_kidney - vv_kidney) * 2 / 3
    # KidneyIntern is a 1 L placeholder compartment (S.4 compartment 17); the
    # tubular-cell return rate law divides by it (S.4 reactions 360-361).
    vintern_kidney <- 1

    # ---- Serum flows -----------------------------------------------------------
    fq_muscle    <- 0.17 * fserum           # IA 21
    fq_gi        <- 0.16 * fserum           # IA 22
    fq_skin      <- 0.05 * fserum           # IA 23
    fq_adipose   <- 0.05 * fserum           # IA 24
    fq_redmarrow <- 0.03 * fserum           # IA 25
    fq_bone      <- 0.05 * fserum           # IA 26
    fq_heart     <- 0.04 * fserum           # IA 27
    fq_brain     <- 0.12 * fserum           # IA 28
    fq_liver     <- 0.065 * fserum          # IA 33
    fq_spleen    <- 0.03 * fserum           # IA 34
    fq_kidney    <- 0.19 * fserum           # IA 35
    fq_prostate  <- q_prostate_density * (1 - hct_frac) * vtot_prostate # IA 31 and 129
    fq_salgland  <- fperf_salgland * vtot_salgland                  # IA 32
    fq_tumor1    <- q_tumor1_density * vtot_tumor1                      # IA 36
    fq_tumor2    <- q_tumor2_density * vtot_tumor2                      # IA 37
    fq_tumorrest <- q_tumor1_density * r0_tumorrest / rdens_tumorrest   # IA 38
    fq_rest <- fserum - (fq_brain + fq_heart + fq_bone + fq_redmarrow +
      fq_adipose + fq_skin + fq_gi + fq_muscle + fq_liver + fq_kidney +
      fq_spleen + fq_prostate + fq_salgland)  # IA 29
    fq_lungs <- fserum                          # IA 114

    # ---- Permeability-surface-area products (IAs 1-20 and 118-128) -----------
    kps_liver <- kps_muscle * 100
    ps_tumor1    <- kps_tumor1 * vtot_tumor1
    ps_tumor2    <- kps_tumor2 * vtot_tumor2
    ps_tumorrest <- kps_tumorrest * vtot_tumorrest
    ps_salgland  <- kps_muscle * 100 * vtot_salgland
    ps_liver     <- kps_liver * vtot_liver
    ps_spleen    <- kps_liver * vtot_spleen
    ps_prostate  <- kps_prostate * vtot_prostate
    ps_gi        <- kps_muscle * vtot_gi
    ps_rest      <- kps_muscle * vtot_rest
    ps_muscle    <- kps_muscle * vtot_muscle
    ps_redmarrow <- kps_liver * vtot_redmarrow
    ps_adipose   <- kps_muscle * vtot_adipose
    ps_bone      <- kps_muscle * vtot_bone
    ps_heart     <- kps_muscle * vtot_heart
    ps_lungs     <- kps_muscle * 100 * vtot_lungs
    ps_brain     <- kps_brain * vtot_brain
    ps_skin      <- kps_muscle * vtot_skin
    psalb_tumor1    <- kpsalb_tumor1 * vtot_tumor1        # IA 2
    psalb_tumor2    <- kpsalb_tumor2 * vtot_tumor2        # IA 4
    psalb_tumorrest <- kpsalb_tumorrest * vtot_tumorrest  # IA 6

    # ---- Renal filtration --------------------------------------------------------
    gfr <- (TER_MAG3 / 1000) / 3 * 201 / 151  # IA 115

    # ---- PSMA binding-site amounts, R0 = density * total volume (IAs 90-97, 110-113)
    rdens_prostate <- 0.1 * rdens_tumorrest
    rdens_liver    <- 0.05 * rdens_prostate
    rdens_spleen   <- 0.02 * rdens_prostate
    rdens_gi       <- 0.06 * rdens_prostate
    r0_tumor1    <- rdens_tumor1 * vtot_tumor1
    r0_tumor2    <- rdens_tumor2 * vtot_tumor2
    r0_kidney    <- rdens_kidney * vtot_kidney
    r0_spleen    <- rdens_spleen * vtot_spleen
    r0_prostate  <- rdens_prostate * vtot_prostate
    r0_gi        <- rdens_gi * vtot_gi
    r0_salgland  <- rdens_salgland * vtot_salgland
    r0_liver     <- rdens_liver * vtot_liver

    # ---- Rate constants copied between regions (IAs 98-109, 132, 161) --------
    krel_tumorrest <- (krel_tumor1 + krel_tumor2) / 2
    kint_salgland  <- kint_tumor1
    kint_liver     <- kint_tumor1
    kint_spleen    <- kint_tumor1
    kint_prostate  <- kint_tumor1
    kint_gi        <- kint_tumor1
    kint_kidney    <- kint_tumor1
    krel_liver     <- krel_kidney
    krel_spleen    <- krel_kidney
    krel_prostate  <- krel_kidney
    krel_gi        <- krel_kidney
    kon_alb <- koff_alb / kd_alb

    # ---- Free PSMA binding sites (S.4 'Repeated Assignments' 1-9) -----------
    tumor1_target_unbound    <- r0_tumor1 - rp_tumor1_lab - rp_tumor1_unl
    tumor2_target_unbound    <- r0_tumor2 - rp_tumor2_lab - rp_tumor2_unl
    tumorrest_target_unbound <- r0_tumorrest - rp_tumorrest_lab - rp_tumorrest_unl
    salgland_target_unbound  <- r0_salgland - rp_salgland_lab - rp_salgland_unl
    liver_target_unbound     <- r0_liver - rp_liver_lab - rp_liver_unl
    spleen_target_unbound    <- r0_spleen - rp_spleen_lab - rp_spleen_unl
    gi_target_unbound        <- r0_gi - rp_gi_lab - rp_gi_unl
    prostate_target_unbound  <- r0_prostate - rp_prostate_lab - rp_prostate_unl
    kidney_target_unbound    <- r0_kidney - rp_kidney_lab - rp_kidney_unl

    # =====================================================================
    # 2. ODE system: Additional file 1 S.4 'Reactions' 1-410, mass-action
    #    rate laws as printed (amounts in nmol, each concentration written as
    #    amount / volume). Suffix _lab is the 177Lu-labelled (hot) ligand,
    #    _unl the unlabelled (cold) ligand; pvalb_/pintalb_/partalb_/pvenalb_
    #    are the ligand-albumin complexes and alb_ the free albumin. Each
    #    bracketed term is one reaction.
    # =====================================================================
    # Tumor2Vas (S.4 reactions 1, 2, 3, ...)
    d/dt(pv_tumor2_lab) <- - (kdecay_physical * pv_tumor2_lab) -
      (kon_alb * pv_tumor2_lab * alb_pv_tumor2 / vv_tumor2 - koff_alb * pvalb_tumor2_lab) -
      (ps_tumor2 / vv_tumor2 * pv_tumor2_lab - ps_tumor2 / vi_tumor2 * pint_tumor2_lab) +
      (fq_tumor2 / vv_art * part_lab) - (fq_tumor2 / vv_tumor2 * pv_tumor2_lab)
    d/dt(pv_tumor2_unl) <- (kdecay_physical * pv_tumor2_lab) -
      (kon_alb * pv_tumor2_unl * alb_pv_tumor2 / vv_tumor2 - koff_alb * pvalb_tumor2_unl) -
      (ps_tumor2 / vv_tumor2 * pv_tumor2_unl - ps_tumor2 / vi_tumor2 * pint_tumor2_unl) +
      (fq_tumor2 / vv_art * part_unl) - (fq_tumor2 / vv_tumor2 * pv_tumor2_unl)
    d/dt(pvalb_tumor2_lab) <- (kon_alb * pv_tumor2_lab * alb_pv_tumor2 / vv_tumor2 - koff_alb * pvalb_tumor2_lab) -
      (kdecay_physical * pvalb_tumor2_lab) - (psalb_tumor2 / vv_tumor2 * pvalb_tumor2_lab) +
      (fq_tumor2 / vv_art * partalb_lab) - (fq_tumor2 / vv_tumor2 * pvalb_tumor2_lab)
    d/dt(pvalb_tumor2_unl) <- (kdecay_physical * pvalb_tumor2_lab) +
      (kon_alb * pv_tumor2_unl * alb_pv_tumor2 / vv_tumor2 - koff_alb * pvalb_tumor2_unl) -
      (psalb_tumor2 / vv_tumor2 * pvalb_tumor2_unl) + (fq_tumor2 / vv_art * partalb_unl) -
      (fq_tumor2 / vv_tumor2 * pvalb_tumor2_unl)
    d/dt(alb_pv_tumor2) <- - (kon_alb * pv_tumor2_lab * alb_pv_tumor2 / vv_tumor2 - koff_alb * pvalb_tumor2_lab) -
      (kon_alb * pv_tumor2_unl * alb_pv_tumor2 / vv_tumor2 - koff_alb * pvalb_tumor2_unl) +
      (fq_tumor2 / vv_art * alb_part) - (fq_tumor2 / vv_tumor2 * alb_pv_tumor2) -
      (psalb_tumor2 / vv_tumor2 * alb_pv_tumor2 - psalb_tumor2 / vi_tumor2 * alb_pint_tumor2)
    # Tumor2Int (S.4 reactions 5, 6, 7, ...)
    d/dt(pint_tumor2_lab) <- (ps_tumor2 / vv_tumor2 * pv_tumor2_lab - ps_tumor2 / vi_tumor2 * pint_tumor2_lab) -
      (kon / vi_tumor2 * pint_tumor2_lab * tumor2_target_unbound - koff * rp_tumor2_lab) -
      (kdecay_physical * pint_tumor2_lab) -
      (kon_alb * pint_tumor2_lab * alb_pint_tumor2 / vi_tumor2 - koff_alb * pintalb_tumor2_lab)
    d/dt(pint_tumor2_unl) <- (ps_tumor2 / vv_tumor2 * pv_tumor2_unl - ps_tumor2 / vi_tumor2 * pint_tumor2_unl) -
      (kon / vi_tumor2 * pint_tumor2_unl * tumor2_target_unbound - koff * rp_tumor2_unl) +
      (kdecay_physical * pint_tumor2_lab) -
      (kon_alb * pint_tumor2_unl * alb_pint_tumor2 / vi_tumor2 - koff_alb * pintalb_tumor2_unl)
    d/dt(pintalb_tumor2_lab) <- (psalb_tumor2 / vv_tumor2 * pvalb_tumor2_lab) +
      (kon_alb * pint_tumor2_lab * alb_pint_tumor2 / vi_tumor2 - koff_alb * pintalb_tumor2_lab) -
      (kdecay_physical * pintalb_tumor2_lab)
    d/dt(pintalb_tumor2_unl) <- (psalb_tumor2 / vv_tumor2 * pvalb_tumor2_unl) +
      (kdecay_physical * pintalb_tumor2_lab) +
      (kon_alb * pint_tumor2_unl * alb_pint_tumor2 / vi_tumor2 - koff_alb * pintalb_tumor2_unl)
    d/dt(alb_pint_tumor2) <- - (kon_alb * pint_tumor2_lab * alb_pint_tumor2 / vi_tumor2 - koff_alb * pintalb_tumor2_lab) -
      (kon_alb * pint_tumor2_unl * alb_pint_tumor2 / vi_tumor2 - koff_alb * pintalb_tumor2_unl) +
      (psalb_tumor2 / vv_tumor2 * alb_pv_tumor2 - psalb_tumor2 / vi_tumor2 * alb_pint_tumor2)
    # Tumor2Bound (S.4 reactions 9, 10, 11, ...)
    d/dt(rp_tumor2_lab) <- (kon / vi_tumor2 * pint_tumor2_lab * tumor2_target_unbound - koff * rp_tumor2_lab) -
      (kint_tumor2 * rp_tumor2_lab) - (kdecay_physical * rp_tumor2_lab)
    d/dt(rp_tumor2_unl) <- (kon / vi_tumor2 * pint_tumor2_unl * tumor2_target_unbound - koff * rp_tumor2_unl) -
      (kint_tumor2 * rp_tumor2_unl) + (kdecay_physical * rp_tumor2_lab)
    # Tumor2Intern (S.4 reactions 11, 12, 26, ...)
    d/dt(pintern_tumor2_lab) <- (kint_tumor2 * rp_tumor2_lab) - (kdecay_physical * pintern_tumor2_lab) -
      (krel_tumor2 * pintern_tumor2_lab)
    d/dt(pintern_tumor2_unl) <- (kint_tumor2 * rp_tumor2_unl) + (kdecay_physical * pintern_tumor2_lab) -
      (krel_tumor2 * pintern_tumor2_unl)
    # Art (S.4 reactions 13, 14, 15, ...)
    d/dt(part_lab) <- - (fq_tumor2 / vv_art * part_lab) - (kdecay_physical * part_lab) -
      (kon_alb * part_lab * alb_part / vv_art - koff_alb * partalb_lab) - (fq_tumor1 / vv_art * part_lab) -
      (fq_kidney / vv_art * part_lab) - (fq_heart / vv_art * part_lab) - (fq_salgland / vv_art * part_lab) -
      (fq_bone / vv_art * part_lab) - (fq_tumorrest / vv_art * part_lab) - (fq_spleen / vv_art * part_lab) -
      (fq_liver / vv_art * part_lab) - (fq_prostate / vv_art * part_lab) - (fq_gi / vv_art * part_lab) -
      (fq_rest / vv_art * part_lab) - (fq_skin / vv_art * part_lab) - (fq_muscle / vv_art * part_lab) -
      (fq_brain / vv_art * part_lab) - (fq_redmarrow / vv_art * part_lab) +
      (fq_lungs / vv_lungs * pv_lungs_lab) - (fq_adipose / vv_art * part_lab)
    d/dt(part_unl) <- - (fq_tumor2 / vv_art * part_unl) + (kdecay_physical * part_lab) -
      (kon_alb * part_unl * alb_part / vv_art - koff_alb * partalb_unl) - (fq_tumor1 / vv_art * part_unl) -
      (fq_kidney / vv_art * part_unl) - (fq_heart / vv_art * part_unl) - (fq_salgland / vv_art * part_unl) -
      (fq_bone / vv_art * part_unl) - (fq_tumorrest / vv_art * part_unl) - (fq_spleen / vv_art * part_unl) -
      (fq_liver / vv_art * part_unl) - (fq_prostate / vv_art * part_unl) - (fq_gi / vv_art * part_unl) -
      (fq_rest / vv_art * part_unl) - (fq_skin / vv_art * part_unl) - (fq_muscle / vv_art * part_unl) -
      (fq_brain / vv_art * part_unl) - (fq_redmarrow / vv_art * part_unl) +
      (fq_lungs / vv_lungs * pv_lungs_unl) - (fq_adipose / vv_art * part_unl)
    d/dt(partalb_lab) <- - (fq_tumor2 / vv_art * partalb_lab) +
      (kon_alb * part_lab * alb_part / vv_art - koff_alb * partalb_lab) - (kdecay_physical * partalb_lab) -
      (fq_tumor1 / vv_art * partalb_lab) - (fq_kidney / vv_art * partalb_lab) -
      (fq_heart / vv_art * partalb_lab) - (fq_salgland / vv_art * partalb_lab) -
      (fq_bone / vv_art * partalb_lab) - (fq_tumorrest / vv_art * partalb_lab) -
      (fq_spleen / vv_art * partalb_lab) - (fq_liver / vv_art * partalb_lab) -
      (fq_prostate / vv_art * partalb_lab) - (fq_gi / vv_art * partalb_lab) - (fq_rest / vv_art * partalb_lab) -
      (fq_skin / vv_art * partalb_lab) - (fq_muscle / vv_art * partalb_lab) -
      (fq_brain / vv_art * partalb_lab) - (fq_redmarrow / vv_art * partalb_lab) +
      (fq_lungs / vv_lungs * pvalb_lungs_lab) - (fq_adipose / vv_art * partalb_lab)
    d/dt(partalb_unl) <- - (fq_tumor2 / vv_art * partalb_unl) + (kdecay_physical * partalb_lab) +
      (kon_alb * part_unl * alb_part / vv_art - koff_alb * partalb_unl) - (fq_tumor1 / vv_art * partalb_unl) -
      (fq_kidney / vv_art * partalb_unl) - (fq_heart / vv_art * partalb_unl) -
      (fq_salgland / vv_art * partalb_unl) - (fq_bone / vv_art * partalb_unl) -
      (fq_tumorrest / vv_art * partalb_unl) - (fq_spleen / vv_art * partalb_unl) -
      (fq_liver / vv_art * partalb_unl) - (fq_prostate / vv_art * partalb_unl) -
      (fq_gi / vv_art * partalb_unl) - (fq_rest / vv_art * partalb_unl) - (fq_skin / vv_art * partalb_unl) -
      (fq_muscle / vv_art * partalb_unl) - (fq_brain / vv_art * partalb_unl) -
      (fq_redmarrow / vv_art * partalb_unl) + (fq_lungs / vv_lungs * pvalb_lungs_unl) -
      (fq_adipose / vv_art * partalb_unl)
    d/dt(alb_part) <- - (kon_alb * part_lab * alb_part / vv_art - koff_alb * partalb_lab) -
      (kon_alb * part_unl * alb_part / vv_art - koff_alb * partalb_unl) - (fq_tumor2 / vv_art * alb_part) -
      (fq_tumor1 / vv_art * alb_part) - (fq_kidney / vv_art * alb_part) - (fq_spleen / vv_art * alb_part) -
      (fq_prostate / vv_art * alb_part) - (fq_gi / vv_art * alb_part) - (fq_skin / vv_art * alb_part) -
      (fq_brain / vv_art * alb_part) + (fq_lungs / vv_lungs * alb_pv_lungs) - (fq_heart / vv_art * alb_part) -
      (fq_bone / vv_art * alb_part) - (fq_adipose / vv_art * alb_part) - (fq_redmarrow / vv_art * alb_part) -
      (fq_muscle / vv_art * alb_part) - (fq_rest / vv_art * alb_part) - (fq_liver / vv_art * alb_part) -
      (fq_salgland / vv_art * alb_part) - (fq_tumorrest / vv_art * alb_part)
    # Vein (S.4 reactions 17, 18, 19, ...)
    d/dt(pven_lab) <- (fq_tumor2 / vv_tumor2 * pv_tumor2_lab) - (kdecay_physical * pven_lab) -
      (kon_alb * pven_lab * alb_pven / vv_ven - koff_alb * pvenalb_lab) +
      (fq_tumor1 / vv_tumor1 * pv_tumor1_lab) + (fq_kidney / vv_kidney * pv_kidney_lab) +
      (fq_heart / vv_heart * pv_heart_lab) + (fq_salgland / vv_salgland * pv_salgland_lab) +
      (fq_bone / vv_bone * pv_bone_lab) + (fq_tumorrest / vv_tumorrest * pv_tumorrest_lab) +
      (fq_liver / vv_liver * pv_liver_lab) + (fq_prostate / vv_prostate * pv_prostate_lab) +
      (fq_rest / vv_rest * pv_rest_lab) + (fq_skin / vv_skin * pv_skin_lab) +
      (fq_muscle / vv_muscle * pv_muscle_lab) + (fq_brain / vv_brain * pv_brain_lab) +
      (fq_redmarrow / vv_redmarrow * pv_redmarrow_lab) - (fq_lungs / vv_ven * pven_lab) +
      (fq_adipose / vv_adipose * pv_adipose_lab)
    d/dt(pven_unl) <- (fq_tumor2 / vv_tumor2 * pv_tumor2_unl) + (kdecay_physical * pven_lab) -
      (kon_alb * pven_unl * alb_pven / vv_ven - koff_alb * pvenalb_unl) +
      (fq_tumor1 / vv_tumor1 * pv_tumor1_unl) + (fq_kidney / vv_kidney * pv_kidney_unl) +
      (fq_heart / vv_heart * pv_heart_unl) + (fq_salgland / vv_salgland * pv_salgland_unl) +
      (fq_bone / vv_bone * pv_bone_unl) + (fq_tumorrest / vv_tumorrest * pv_tumorrest_unl) +
      (fq_liver / vv_liver * pv_liver_unl) + (fq_prostate / vv_prostate * pv_prostate_unl) +
      (fq_rest / vv_rest * pv_rest_unl) + (fq_skin / vv_skin * pv_skin_unl) +
      (fq_muscle / vv_muscle * pv_muscle_unl) + (fq_brain / vv_brain * pv_brain_unl) +
      (fq_redmarrow / vv_redmarrow * pv_redmarrow_unl) - (fq_lungs / vv_ven * pven_unl) +
      (fq_adipose / vv_adipose * pv_adipose_unl)
    d/dt(pvenalb_lab) <- (fq_tumor2 / vv_tumor2 * pvalb_tumor2_lab) +
      (kon_alb * pven_lab * alb_pven / vv_ven - koff_alb * pvenalb_lab) - (kdecay_physical * pvenalb_lab) +
      (fq_tumor1 / vv_tumor1 * pvalb_tumor1_lab) + (fq_kidney / vv_kidney * pvalb_kidney_lab) +
      (fq_heart / vv_heart * pvalb_heart_lab) + (fq_salgland / vv_salgland * pvalb_salgland_lab) +
      (fq_bone / vv_bone * pvalb_bone_lab) + (fq_tumorrest / vv_tumorrest * pvalb_tumorrest_lab) +
      (fq_liver / vv_liver * pvalb_liver_lab) + (fq_prostate / vv_prostate * pvalb_prostate_lab) +
      (fq_rest / vv_rest * pvalb_rest_lab) + (fq_skin / vv_skin * pvalb_skin_lab) +
      (fq_muscle / vv_muscle * pvalb_muscle_lab) + (fq_brain / vv_brain * pvalb_brain_lab) +
      (fq_redmarrow / vv_redmarrow * pvalb_redmarrow_lab) - (fq_lungs / vv_ven * pvenalb_lab) +
      (fq_adipose / vv_adipose * pvalb_adipose_lab)
    d/dt(pvenalb_unl) <- (fq_tumor2 / vv_tumor2 * pvalb_tumor2_unl) + (kdecay_physical * pvenalb_lab) +
      (kon_alb * pven_unl * alb_pven / vv_ven - koff_alb * pvenalb_unl) +
      (fq_tumor1 / vv_tumor1 * pvalb_tumor1_unl) + (fq_kidney / vv_kidney * pvalb_kidney_unl) +
      (fq_heart / vv_heart * pvalb_heart_unl) + (fq_salgland / vv_salgland * pvalb_salgland_unl) +
      (fq_bone / vv_bone * pvalb_bone_unl) + (fq_tumorrest / vv_tumorrest * pvalb_tumorrest_unl) +
      (fq_liver / vv_liver * pvalb_liver_unl) + (fq_prostate / vv_prostate * pvalb_prostate_unl) +
      (fq_rest / vv_rest * pvalb_rest_unl) + (fq_skin / vv_skin * pvalb_skin_unl) +
      (fq_muscle / vv_muscle * pvalb_muscle_unl) + (fq_brain / vv_brain * pvalb_brain_unl) +
      (fq_redmarrow / vv_redmarrow * pvalb_redmarrow_unl) - (fq_lungs / vv_ven * pvenalb_unl) +
      (fq_adipose / vv_adipose * pvalb_adipose_unl)
    d/dt(alb_pven) <- - (kon_alb * pven_lab * alb_pven / vv_ven - koff_alb * pvenalb_lab) -
      (kon_alb * pven_unl * alb_pven / vv_ven - koff_alb * pvenalb_unl) +
      (fq_tumor1 / vv_tumor1 * alb_pv_tumor1) + (fq_tumor2 / vv_tumor2 * alb_pv_tumor2) +
      (fq_kidney / vv_kidney * alb_pv_kidney) + (fq_spleen / vv_spleen * alb_pv_spleen) +
      (fq_prostate / vv_prostate * alb_pv_prostate) + (fq_gi / vv_gi * alb_pv_gi) +
      (fq_skin / vv_skin * alb_pv_skin) + (fq_brain / vv_brain * alb_pv_brain) -
      (fq_lungs / vv_ven * alb_pven) + (fq_heart / vv_heart * alb_pv_heart) +
      (fq_bone / vv_bone * alb_pv_bone) + (fq_adipose / vv_adipose * alb_pv_adipose) +
      (fq_redmarrow / vv_redmarrow * alb_pv_redmarrow) + (fq_muscle / vv_muscle * alb_pv_muscle) +
      (fq_rest / vv_rest * alb_pv_rest) + (fq_liver / vv_liver * alb_pv_liver) +
      (fq_salgland / vv_salgland * alb_pv_salgland) + (fq_tumorrest / vv_tumorrest * alb_pv_tumorrest)
    # Tumor1Vas (S.4 reactions 37, 38, 39, ...)
    d/dt(pv_tumor1_lab) <- - (kdecay_physical * pv_tumor1_lab) -
      (kon_alb * pv_tumor1_lab * alb_pv_tumor1 / vv_tumor1 - koff_alb * pvalb_tumor1_lab) -
      (ps_tumor1 / vv_tumor1 * pv_tumor1_lab - ps_tumor1 / vi_tumor1 * pint_tumor1_lab) +
      (fq_tumor1 / vv_art * part_lab) - (fq_tumor1 / vv_tumor1 * pv_tumor1_lab)
    d/dt(pv_tumor1_unl) <- (kdecay_physical * pv_tumor1_lab) -
      (kon_alb * pv_tumor1_unl * alb_pv_tumor1 / vv_tumor1 - koff_alb * pvalb_tumor1_unl) -
      (ps_tumor1 / vv_tumor1 * pv_tumor1_unl - ps_tumor1 / vi_tumor1 * pint_tumor1_unl) +
      (fq_tumor1 / vv_art * part_unl) - (fq_tumor1 / vv_tumor1 * pv_tumor1_unl)
    d/dt(pvalb_tumor1_lab) <- (kon_alb * pv_tumor1_lab * alb_pv_tumor1 / vv_tumor1 - koff_alb * pvalb_tumor1_lab) -
      (kdecay_physical * pvalb_tumor1_lab) -
      (psalb_tumor1 / vv_tumor1 * pvalb_tumor1_lab - psalb_tumor1 / vi_tumor1 * pintalb_tumor1_lab) +
      (fq_tumor1 / vv_art * partalb_lab) - (fq_tumor1 / vv_tumor1 * pvalb_tumor1_lab)
    d/dt(pvalb_tumor1_unl) <- (kdecay_physical * pvalb_tumor1_lab) +
      (kon_alb * pv_tumor1_unl * alb_pv_tumor1 / vv_tumor1 - koff_alb * pvalb_tumor1_unl) -
      (psalb_tumor1 / vv_tumor1 * pvalb_tumor1_unl - psalb_tumor1 / vi_tumor1 * pintalb_tumor1_unl) +
      (fq_tumor1 / vv_art * partalb_unl) - (fq_tumor1 / vv_tumor1 * pvalb_tumor1_unl)
    d/dt(alb_pv_tumor1) <- - (kon_alb * pv_tumor1_lab * alb_pv_tumor1 / vv_tumor1 - koff_alb * pvalb_tumor1_lab) -
      (kon_alb * pv_tumor1_unl * alb_pv_tumor1 / vv_tumor1 - koff_alb * pvalb_tumor1_unl) +
      (fq_tumor1 / vv_art * alb_part) - (fq_tumor1 / vv_tumor1 * alb_pv_tumor1) -
      (psalb_tumor1 / vv_tumor1 * alb_pv_tumor1 - psalb_tumor1 / vi_tumor1 * alb_pint_tumor1)
    # Tumor1Int (S.4 reactions 41, 42, 43, ...)
    d/dt(pint_tumor1_lab) <- (ps_tumor1 / vv_tumor1 * pv_tumor1_lab - ps_tumor1 / vi_tumor1 * pint_tumor1_lab) -
      (kon / vi_tumor1 * pint_tumor1_lab * tumor1_target_unbound - koff * rp_tumor1_lab) -
      (kdecay_physical * pint_tumor1_lab) -
      (kon_alb * pint_tumor1_lab * alb_pint_tumor1 / vi_tumor1 - koff_alb * pintalb_tumor1_lab)
    d/dt(pint_tumor1_unl) <- (ps_tumor1 / vv_tumor1 * pv_tumor1_unl - ps_tumor1 / vi_tumor1 * pint_tumor1_unl) -
      (kon / vi_tumor1 * tumor1_target_unbound * pint_tumor1_unl - koff * rp_tumor1_unl) +
      (kdecay_physical * pint_tumor1_lab) -
      (kon_alb * pint_tumor1_unl * alb_pint_tumor1 / vi_tumor1 - koff_alb * pintalb_tumor1_unl)
    d/dt(pintalb_tumor1_lab) <- (psalb_tumor1 / vv_tumor1 * pvalb_tumor1_lab - psalb_tumor1 / vi_tumor1 * pintalb_tumor1_lab) +
      (kon_alb * pint_tumor1_lab * alb_pint_tumor1 / vi_tumor1 - koff_alb * pintalb_tumor1_lab) -
      (kdecay_physical * pintalb_tumor1_lab)
    d/dt(pintalb_tumor1_unl) <- (psalb_tumor1 / vv_tumor1 * pvalb_tumor1_unl - psalb_tumor1 / vi_tumor1 * pintalb_tumor1_unl) +
      (kdecay_physical * pintalb_tumor1_lab) +
      (kon_alb * pint_tumor1_unl * alb_pint_tumor1 / vi_tumor1 - koff_alb * pintalb_tumor1_unl)
    d/dt(alb_pint_tumor1) <- - (kon_alb * pint_tumor1_lab * alb_pint_tumor1 / vi_tumor1 - koff_alb * pintalb_tumor1_lab) -
      (kon_alb * pint_tumor1_unl * alb_pint_tumor1 / vi_tumor1 - koff_alb * pintalb_tumor1_unl) +
      (psalb_tumor1 / vv_tumor1 * alb_pv_tumor1 - psalb_tumor1 / vi_tumor1 * alb_pint_tumor1)
    # Tumor1Bound (S.4 reactions 45, 46, 47, ...)
    d/dt(rp_tumor1_lab) <- (kon / vi_tumor1 * pint_tumor1_lab * tumor1_target_unbound - koff * rp_tumor1_lab) -
      (kint_tumor1 * rp_tumor1_lab) - (kdecay_physical * rp_tumor1_lab)
    d/dt(rp_tumor1_unl) <- (kon / vi_tumor1 * tumor1_target_unbound * pint_tumor1_unl - koff * rp_tumor1_unl) -
      (kint_tumor1 * rp_tumor1_unl) + (kdecay_physical * rp_tumor1_lab)
    # Tumor1Intern (S.4 reactions 47, 48, 62, ...)
    d/dt(pintern_tumor1_lab) <- (kint_tumor1 * rp_tumor1_lab) - (kdecay_physical * pintern_tumor1_lab) -
      (krel_tumor1 * pintern_tumor1_lab)
    d/dt(pintern_tumor1_unl) <- (kint_tumor1 * rp_tumor1_unl) + (kdecay_physical * pintern_tumor1_lab) -
      (krel_tumor1 * pintern_tumor1_unl)
    # KidneyVas (S.4 reactions 65, 66, 67, ...)
    d/dt(pv_kidney_lab) <- - (kdecay_physical * pv_kidney_lab) -
      (kon_alb * pv_kidney_lab * alb_pv_kidney / vv_kidney - koff_alb * pvalb_kidney_lab) +
      (fq_kidney / vv_art * part_lab) - (fq_kidney / vv_kidney * pv_kidney_lab) -
      (gfr * ratio_sieving_ligand_edta / vv_kidney * pv_kidney_lab) +
      (gfr * ratio_sieving_ligand_edta * (1 - f_excreted_filtered) / vintern_kidney * pintra_kidney_lab)
    d/dt(pv_kidney_unl) <- (kdecay_physical * pv_kidney_lab) -
      (kon_alb * pv_kidney_unl * alb_pv_kidney / vv_kidney - koff_alb * pvalb_kidney_unl) +
      (fq_kidney / vv_art * part_unl) - (fq_kidney / vv_kidney * pv_kidney_unl) -
      (gfr * ratio_sieving_ligand_edta / vv_kidney * pv_kidney_unl) +
      (gfr * ratio_sieving_ligand_edta * (1 - f_excreted_filtered) / vintern_kidney * pintra_kidney_unl)
    d/dt(pvalb_kidney_lab) <- (kon_alb * pv_kidney_lab * alb_pv_kidney / vv_kidney - koff_alb * pvalb_kidney_lab) -
      (kdecay_physical * pvalb_kidney_lab) + (fq_kidney / vv_art * partalb_lab) -
      (fq_kidney / vv_kidney * pvalb_kidney_lab)
    d/dt(pvalb_kidney_unl) <- (kdecay_physical * pvalb_kidney_lab) +
      (kon_alb * pv_kidney_unl * alb_pv_kidney / vv_kidney - koff_alb * pvalb_kidney_unl) +
      (fq_kidney / vv_art * partalb_unl) - (fq_kidney / vv_kidney * pvalb_kidney_unl)
    d/dt(alb_pv_kidney) <- - (kon_alb * pv_kidney_lab * alb_pv_kidney / vv_kidney - koff_alb * pvalb_kidney_lab) -
      (kon_alb * pv_kidney_unl * alb_pv_kidney / vv_kidney - koff_alb * pvalb_kidney_unl) +
      (fq_kidney / vv_art * alb_part) - (fq_kidney / vv_kidney * alb_pv_kidney)
    # KidneyInt (S.4 reactions 69, 70, 81, ...)
    d/dt(pint_kidney_lab) <- - (kon / vi_kidney * pint_kidney_lab * kidney_target_unbound - koff * rp_kidney_lab) -
      (kdecay_physical * pint_kidney_lab) + (gfr * ratio_sieving_ligand_edta / vv_kidney * pv_kidney_lab) -
      (gfr * ratio_sieving_ligand_edta * (1 - f_excreted_filtered) / vi_kidney * pint_kidney_lab) -
      (gfr * ratio_sieving_ligand_edta * f_excreted_filtered / vi_kidney * pint_kidney_lab)
    d/dt(pint_kidney_unl) <- - (kon / vi_kidney * pint_kidney_unl * kidney_target_unbound - koff * rp_kidney_unl) +
      (kdecay_physical * pint_kidney_lab) + (gfr * ratio_sieving_ligand_edta / vv_kidney * pv_kidney_unl) -
      (gfr * ratio_sieving_ligand_edta * (1 - f_excreted_filtered) / vi_kidney * pint_kidney_unl) -
      (gfr * ratio_sieving_ligand_edta * f_excreted_filtered / vi_kidney * pint_kidney_unl)
    # KidneyBound (S.4 reactions 69, 70, 71, ...)
    d/dt(rp_kidney_lab) <- (kon / vi_kidney * pint_kidney_lab * kidney_target_unbound - koff * rp_kidney_lab) -
      (kint_kidney * rp_kidney_lab) - (kdecay_physical * rp_kidney_lab)
    d/dt(rp_kidney_unl) <- (kon / vi_kidney * pint_kidney_unl * kidney_target_unbound - koff * rp_kidney_unl) -
      (kint_kidney * rp_kidney_unl) + (kdecay_physical * rp_kidney_lab)
    # KidneyIntern (S.4 reactions 71, 72, 83, ...)
    d/dt(pintern_kidney_lab) <- (kint_kidney * rp_kidney_lab) - (kdecay_physical * pintern_kidney_lab) -
      (krel_kidney * pintern_kidney_lab)
    d/dt(pintern_kidney_unl) <- (kint_kidney * rp_kidney_unl) + (kdecay_physical * pintern_kidney_lab) -
      (krel_kidney * pintern_kidney_unl)
    # HeartVas (S.4 reactions 86, 87, 88, ...)
    d/dt(pv_heart_lab) <- - (kdecay_physical * pv_heart_lab) -
      (kon_alb * pv_heart_lab * alb_pv_heart / vv_heart - koff_alb * pvalb_heart_lab) -
      (ps_heart / vv_heart * pv_heart_lab - ps_heart / vi_heart * pint_heart_lab) +
      (fq_heart / vv_art * part_lab) - (fq_heart / vv_heart * pv_heart_lab)
    d/dt(pv_heart_unl) <- (kdecay_physical * pv_heart_lab) -
      (kon_alb * pv_heart_unl * alb_pv_heart / vv_heart - koff_alb * pvalb_heart_unl) -
      (ps_heart / vv_heart * pv_heart_unl - ps_heart / vi_heart * pint_heart_unl) +
      (fq_heart / vv_art * part_unl) - (fq_heart / vv_heart * pv_heart_unl)
    d/dt(pvalb_heart_lab) <- (kon_alb * pv_heart_lab * alb_pv_heart / vv_heart - koff_alb * pvalb_heart_lab) -
      (kdecay_physical * pvalb_heart_lab) + (fq_heart / vv_art * partalb_lab) -
      (fq_heart / vv_heart * pvalb_heart_lab)
    d/dt(pvalb_heart_unl) <- (kdecay_physical * pvalb_heart_lab) +
      (kon_alb * pv_heart_unl * alb_pv_heart / vv_heart - koff_alb * pvalb_heart_unl) +
      (fq_heart / vv_art * partalb_unl) - (fq_heart / vv_heart * pvalb_heart_unl)
    d/dt(alb_pv_heart) <- - (kon_alb * pv_heart_lab * alb_pv_heart / vv_heart - koff_alb * pvalb_heart_lab) -
      (kon_alb * pv_heart_unl * alb_pv_heart / vv_heart - koff_alb * pvalb_heart_unl) +
      (fq_heart / vv_art * alb_part) - (fq_heart / vv_heart * alb_pv_heart)
    # HeartInt (S.4 reactions 90, 91, 100, ...)
    d/dt(pint_heart_lab) <- (ps_heart / vv_heart * pv_heart_lab - ps_heart / vi_heart * pint_heart_lab) -
      (kdecay_physical * pint_heart_lab)
    d/dt(pint_heart_unl) <- (ps_heart / vv_heart * pv_heart_unl - ps_heart / vi_heart * pint_heart_unl) +
      (kdecay_physical * pint_heart_lab)
    # SGVas (S.4 reactions 101, 102, 103, ...)
    d/dt(pv_salgland_lab) <- - (kdecay_physical * pv_salgland_lab) -
      (kon_alb * pv_salgland_lab * alb_pv_salgland / vv_salgland - koff_alb * pvalb_salgland_lab) -
      (ps_salgland / vv_salgland * pv_salgland_lab - ps_salgland / vi_salgland * pint_salgland_lab) +
      (fq_salgland / vv_art * part_lab) - (fq_salgland / vv_salgland * pv_salgland_lab)
    d/dt(pv_salgland_unl) <- (kdecay_physical * pv_salgland_lab) -
      (kon_alb * pv_salgland_unl * alb_pv_salgland / vv_salgland - koff_alb * pvalb_salgland_unl) -
      (ps_salgland / vv_salgland * pv_salgland_unl - ps_salgland / vi_salgland * pint_salgland_unl) +
      (fq_salgland / vv_art * part_unl) - (fq_salgland / vv_salgland * pv_salgland_unl)
    d/dt(pvalb_salgland_lab) <- (kon_alb * pv_salgland_lab * alb_pv_salgland / vv_salgland - koff_alb * pvalb_salgland_lab) -
      (kdecay_physical * pvalb_salgland_lab) + (fq_salgland / vv_art * partalb_lab) -
      (fq_salgland / vv_salgland * pvalb_salgland_lab)
    d/dt(pvalb_salgland_unl) <- (kdecay_physical * pvalb_salgland_lab) +
      (kon_alb * pv_salgland_unl * alb_pv_salgland / vv_salgland - koff_alb * pvalb_salgland_unl) +
      (fq_salgland / vv_art * partalb_unl) - (fq_salgland / vv_salgland * pvalb_salgland_unl)
    d/dt(alb_pv_salgland) <- - (kon_alb * pv_salgland_lab * alb_pv_salgland / vv_salgland - koff_alb * pvalb_salgland_lab) -
      (kon_alb * pv_salgland_unl * alb_pv_salgland / vv_salgland - koff_alb * pvalb_salgland_unl) +
      (fq_salgland / vv_art * alb_part) - (fq_salgland / vv_salgland * alb_pv_salgland)
    # SGInt (S.4 reactions 105, 106, 107, ...)
    d/dt(pint_salgland_lab) <- (ps_salgland / vv_salgland * pv_salgland_lab - ps_salgland / vi_salgland * pint_salgland_lab) -
      (kon / vi_salgland * pint_salgland_lab * salgland_target_unbound - koff * rp_salgland_lab) -
      (kdecay_physical * pint_salgland_lab)
    d/dt(pint_salgland_unl) <- (ps_salgland / vv_salgland * pv_salgland_unl - ps_salgland / vi_salgland * pint_salgland_unl) -
      (kon / vi_salgland * pint_salgland_unl * salgland_target_unbound - koff * rp_salgland_unl) +
      (kdecay_physical * pint_salgland_lab)
    # SGBound (S.4 reactions 107, 108, 109, ...)
    d/dt(rp_salgland_lab) <- (kon / vi_salgland * pint_salgland_lab * salgland_target_unbound - koff * rp_salgland_lab) -
      (kint_salgland * rp_salgland_lab) - (kdecay_physical * rp_salgland_lab)
    d/dt(rp_salgland_unl) <- (kon / vi_salgland * pint_salgland_unl * salgland_target_unbound - koff * rp_salgland_unl) -
      (kint_salgland * rp_salgland_unl) + (kdecay_physical * rp_salgland_lab)
    # SGIntern (S.4 reactions 109, 110, 121, ...)
    d/dt(pintern_salgland_lab) <- (kint_salgland * rp_salgland_lab) - (kdecay_physical * pintern_salgland_lab) -
      (krel_salgland * pintern_salgland_lab)
    d/dt(pintern_salgland_unl) <- (kint_salgland * rp_salgland_unl) + (kdecay_physical * pintern_salgland_lab) -
      (krel_salgland * pintern_salgland_unl)
    # BoneVas (S.4 reactions 124, 125, 126, ...)
    d/dt(pv_bone_lab) <- - (kdecay_physical * pv_bone_lab) -
      (kon_alb * pv_bone_lab * alb_pv_bone / vv_bone - koff_alb * pvalb_bone_lab) -
      (ps_bone / vv_bone * pv_bone_lab - ps_bone / vi_bone * pint_bone_lab) + (fq_bone / vv_art * part_lab) -
      (fq_bone / vv_bone * pv_bone_lab)
    d/dt(pv_bone_unl) <- (kdecay_physical * pv_bone_lab) -
      (kon_alb * pv_bone_unl * alb_pv_bone / vv_bone - koff_alb * pvalb_bone_unl) -
      (ps_bone / vv_bone * pv_bone_unl - ps_bone / vi_bone * pint_bone_unl) + (fq_bone / vv_art * part_unl) -
      (fq_bone / vv_bone * pv_bone_unl)
    d/dt(pvalb_bone_lab) <- (kon_alb * pv_bone_lab * alb_pv_bone / vv_bone - koff_alb * pvalb_bone_lab) -
      (kdecay_physical * pvalb_bone_lab) + (fq_bone / vv_art * partalb_lab) - (fq_bone / vv_bone * pvalb_bone_lab)
    d/dt(pvalb_bone_unl) <- (kdecay_physical * pvalb_bone_lab) +
      (kon_alb * pv_bone_unl * alb_pv_bone / vv_bone - koff_alb * pvalb_bone_unl) +
      (fq_bone / vv_art * partalb_unl) - (fq_bone / vv_bone * pvalb_bone_unl)
    d/dt(alb_pv_bone) <- - (kon_alb * pv_bone_lab * alb_pv_bone / vv_bone - koff_alb * pvalb_bone_lab) -
      (kon_alb * pv_bone_unl * alb_pv_bone / vv_bone - koff_alb * pvalb_bone_unl) +
      (fq_bone / vv_art * alb_part) - (fq_bone / vv_bone * alb_pv_bone)
    # BoneInt (S.4 reactions 128, 129, 138, ...)
    d/dt(pint_bone_lab) <- (ps_bone / vv_bone * pv_bone_lab - ps_bone / vi_bone * pint_bone_lab) -
      (kdecay_physical * pint_bone_lab)
    d/dt(pint_bone_unl) <- (ps_bone / vv_bone * pv_bone_unl - ps_bone / vi_bone * pint_bone_unl) +
      (kdecay_physical * pint_bone_lab)
    # TumorRestVas (S.4 reactions 139, 140, 141, ...)
    d/dt(pv_tumorrest_lab) <- - (kdecay_physical * pv_tumorrest_lab) -
      (kon_alb * pv_tumorrest_lab * alb_pv_tumorrest / vv_tumorrest - koff_alb * pvalb_tumorrest_lab) -
      (ps_tumorrest / vv_tumorrest * pv_tumorrest_lab - ps_tumorrest / vi_tumorrest * pint_tumorrest_lab) +
      (fq_tumorrest / vv_art * part_lab) - (fq_tumorrest / vv_tumorrest * pv_tumorrest_lab)
    d/dt(pv_tumorrest_unl) <- (kdecay_physical * pv_tumorrest_lab) -
      (kon_alb * pv_tumorrest_unl * alb_pv_tumorrest / vv_tumorrest - koff_alb * pvalb_tumorrest_unl) -
      (ps_tumorrest / vv_tumorrest * pv_tumorrest_unl - ps_tumorrest / vi_tumorrest * pint_tumorrest_unl) +
      (fq_tumorrest / vv_art * part_unl) - (fq_tumorrest / vv_tumorrest * pv_tumorrest_unl)
    d/dt(pvalb_tumorrest_lab) <- (kon_alb * pv_tumorrest_lab * alb_pv_tumorrest / vv_tumorrest - koff_alb * pvalb_tumorrest_lab) -
      (kdecay_physical * pvalb_tumorrest_lab) -
      (psalb_tumorrest / vv_tumorrest * pvalb_tumorrest_lab - psalb_tumorrest / vi_tumorrest * pintalb_tumorrest_lab) +
      (fq_tumorrest / vv_art * partalb_lab) - (fq_tumorrest / vv_tumorrest * pvalb_tumorrest_lab)
    d/dt(pvalb_tumorrest_unl) <- (kdecay_physical * pvalb_tumorrest_lab) +
      (kon_alb * pv_tumorrest_unl * alb_pv_tumorrest / vv_tumorrest - koff_alb * pvalb_tumorrest_unl) -
      (psalb_tumorrest / vv_tumorrest * pvalb_tumorrest_unl - psalb_tumorrest / vi_tumorrest * pintalb_tumorrest_unl) +
      (fq_tumorrest / vv_art * partalb_unl) - (fq_tumorrest / vv_tumorrest * pvalb_tumorrest_unl)
    d/dt(alb_pv_tumorrest) <- - (kon_alb * pv_tumorrest_lab * alb_pv_tumorrest / vv_tumorrest - koff_alb * pvalb_tumorrest_lab) -
      (kon_alb * pv_tumorrest_unl * alb_pv_tumorrest / vv_tumorrest - koff_alb * pvalb_tumorrest_unl) +
      (fq_tumorrest / vv_art * alb_part) - (fq_tumorrest / vv_tumorrest * alb_pv_tumorrest) -
      (psalb_tumorrest / vv_tumorrest * alb_pv_tumorrest - psalb_tumorrest / vi_tumorrest * alb_pint_tumorrest)
    # TumorRestInt (S.4 reactions 143, 144, 145, ...)
    d/dt(pint_tumorrest_lab) <- (ps_tumorrest / vv_tumorrest * pv_tumorrest_lab - ps_tumorrest / vi_tumorrest * pint_tumorrest_lab) -
      (kon / vi_tumorrest * pint_tumorrest_lab * tumorrest_target_unbound - koff * rp_tumorrest_lab) -
      (kdecay_physical * pint_tumorrest_lab) -
      (kon_alb * pint_tumorrest_lab * alb_pint_tumorrest / vi_tumorrest - koff_alb * pintalb_tumorrest_lab)
    d/dt(pint_tumorrest_unl) <- (ps_tumorrest / vv_tumorrest * pv_tumorrest_unl - ps_tumorrest / vi_tumorrest * pint_tumorrest_unl) -
      (kon / vi_tumorrest * pint_tumorrest_unl * tumorrest_target_unbound - koff * rp_tumorrest_unl) +
      (kdecay_physical * pint_tumorrest_lab) -
      (kon_alb * pint_tumorrest_unl * alb_pint_tumorrest / vi_tumorrest - koff_alb * pintalb_tumorrest_unl)
    d/dt(pintalb_tumorrest_lab) <- (psalb_tumorrest / vv_tumorrest * pvalb_tumorrest_lab - psalb_tumorrest / vi_tumorrest * pintalb_tumorrest_lab) +
      (kon_alb * pint_tumorrest_lab * alb_pint_tumorrest / vi_tumorrest - koff_alb * pintalb_tumorrest_lab) -
      (kdecay_physical * pintalb_tumorrest_lab)
    d/dt(pintalb_tumorrest_unl) <- (psalb_tumorrest / vv_tumorrest * pvalb_tumorrest_unl - psalb_tumorrest / vi_tumorrest * pintalb_tumorrest_unl) +
      (kdecay_physical * pintalb_tumorrest_lab) +
      (kon_alb * pint_tumorrest_unl * alb_pint_tumorrest / vi_tumorrest - koff_alb * pintalb_tumorrest_unl)
    d/dt(alb_pint_tumorrest) <- - (kon_alb * pint_tumorrest_lab * alb_pint_tumorrest / vi_tumorrest - koff_alb * pintalb_tumorrest_lab) -
      (kon_alb * pint_tumorrest_unl * alb_pint_tumorrest / vi_tumorrest - koff_alb * pintalb_tumorrest_unl) +
      (psalb_tumorrest / vv_tumorrest * alb_pv_tumorrest - psalb_tumorrest / vi_tumorrest * alb_pint_tumorrest)
    # TumorRestBound (S.4 reactions 147, 148, 149, ...)
    d/dt(rp_tumorrest_lab) <- (kon / vi_tumorrest * pint_tumorrest_lab * tumorrest_target_unbound - koff * rp_tumorrest_lab) -
      (kint_tumorrest * rp_tumorrest_lab) - (kdecay_physical * rp_tumorrest_lab)
    d/dt(rp_tumorrest_unl) <- (kon / vi_tumorrest * pint_tumorrest_unl * tumorrest_target_unbound - koff * rp_tumorrest_unl) -
      (kint_tumorrest * rp_tumorrest_unl) + (kdecay_physical * rp_tumorrest_lab)
    # TumorRestIntern (S.4 reactions 149, 150, 164, ...)
    d/dt(pintern_tumorrest_lab) <- (kint_tumorrest * rp_tumorrest_lab) - (kdecay_physical * pintern_tumorrest_lab) -
      (krel_tumorrest * pintern_tumorrest_lab)
    d/dt(pintern_tumorrest_unl) <- (kint_tumorrest * rp_tumorrest_unl) + (kdecay_physical * pintern_tumorrest_lab) -
      (krel_tumorrest * pintern_tumorrest_unl)
    # SpleenVas (S.4 reactions 167, 168, 169, ...)
    d/dt(pv_spleen_lab) <- - (kdecay_physical * pv_spleen_lab) -
      (kon_alb * pv_spleen_lab * alb_pv_spleen / vv_spleen - koff_alb * pvalb_spleen_lab) -
      (ps_spleen / vv_spleen * pv_spleen_lab - ps_spleen / vi_spleen * pint_spleen_lab) +
      (fq_spleen / vv_art * part_lab) - (fq_spleen / vv_spleen * pv_spleen_lab)
    d/dt(pv_spleen_unl) <- (kdecay_physical * pv_spleen_lab) -
      (kon_alb * pv_spleen_unl * alb_pv_spleen / vv_spleen - koff_alb * pvalb_spleen_unl) -
      (ps_spleen / vv_spleen * pv_spleen_unl - ps_spleen / vi_spleen * pint_spleen_unl) +
      (fq_spleen / vv_art * part_unl) - (fq_spleen / vv_spleen * pv_spleen_unl)
    d/dt(pvalb_spleen_lab) <- (kon_alb * pv_spleen_lab * alb_pv_spleen / vv_spleen - koff_alb * pvalb_spleen_lab) -
      (kdecay_physical * pvalb_spleen_lab) + (fq_spleen / vv_art * partalb_lab) -
      (fq_spleen / vv_spleen * pvalb_spleen_lab)
    d/dt(pvalb_spleen_unl) <- (kdecay_physical * pvalb_spleen_lab) +
      (kon_alb * pv_spleen_unl * alb_pv_spleen / vv_spleen - koff_alb * pvalb_spleen_unl) +
      (fq_spleen / vv_art * partalb_unl) - (fq_spleen / vv_spleen * pvalb_spleen_unl)
    d/dt(alb_pv_spleen) <- - (kon_alb * pv_spleen_lab * alb_pv_spleen / vv_spleen - koff_alb * pvalb_spleen_lab) -
      (kon_alb * pv_spleen_unl * alb_pv_spleen / vv_spleen - koff_alb * pvalb_spleen_unl) +
      (fq_spleen / vv_art * alb_part) - (fq_spleen / vv_spleen * alb_pv_spleen)
    # SpleenInt (S.4 reactions 171, 172, 173, ...)
    d/dt(pint_spleen_lab) <- (ps_spleen / vv_spleen * pv_spleen_lab - ps_spleen / vi_spleen * pint_spleen_lab) -
      (kon / vi_spleen * pint_spleen_lab * spleen_target_unbound - koff * rp_spleen_lab) -
      (kdecay_physical * pint_spleen_lab)
    d/dt(pint_spleen_unl) <- (ps_spleen / vv_spleen * pv_spleen_unl - ps_spleen / vi_spleen * pint_spleen_unl) -
      (kon / vi_spleen * pint_spleen_unl * spleen_target_unbound - koff * rp_spleen_unl) +
      (kdecay_physical * pint_spleen_lab)
    # SpleenBound (S.4 reactions 173, 174, 175, ...)
    d/dt(rp_spleen_lab) <- (kon / vi_spleen * pint_spleen_lab * spleen_target_unbound - koff * rp_spleen_lab) -
      (kint_spleen * rp_spleen_lab) - (kdecay_physical * rp_spleen_lab)
    d/dt(rp_spleen_unl) <- (kon / vi_spleen * pint_spleen_unl * spleen_target_unbound - koff * rp_spleen_unl) -
      (kint_spleen * rp_spleen_unl) + (kdecay_physical * rp_spleen_lab)
    # SpleenIntern (S.4 reactions 175, 176, 183, ...)
    d/dt(pintern_spleen_lab) <- (kint_spleen * rp_spleen_lab) - (kdecay_physical * pintern_spleen_lab) -
      (krel_spleen * pintern_spleen_lab)
    d/dt(pintern_spleen_unl) <- (kint_spleen * rp_spleen_unl) + (kdecay_physical * pintern_spleen_lab) -
      (krel_spleen * pintern_spleen_unl)
    # LiverVas (S.4 reactions 186, 187, 188, ...)
    d/dt(pv_liver_lab) <- - (kdecay_physical * pv_liver_lab) -
      (kon_alb * pv_liver_lab * alb_pv_liver / vv_liver - koff_alb * pvalb_liver_lab) -
      (ps_liver / vv_liver * pv_liver_lab - ps_liver / vi_liver * pint_liver_lab) +
      (fq_liver / vv_art * part_lab) - (fq_liver / vv_liver * pv_liver_lab) +
      (fq_spleen / vv_spleen * pv_spleen_lab) + (fq_gi / vv_gi * pv_gi_lab)
    d/dt(pv_liver_unl) <- (kdecay_physical * pv_liver_lab) -
      (kon_alb * pv_liver_unl * alb_pv_liver / vv_liver - koff_alb * pvalb_liver_unl) -
      (ps_liver / vv_liver * pv_liver_unl - ps_liver / vi_liver * pint_liver_unl) +
      (fq_liver / vv_art * part_unl) - (fq_liver / vv_liver * pv_liver_unl) +
      (fq_spleen / vv_spleen * pv_spleen_unl) + (fq_gi / vv_gi * pv_gi_unl)
    d/dt(pvalb_liver_lab) <- (kon_alb * pv_liver_lab * alb_pv_liver / vv_liver - koff_alb * pvalb_liver_lab) -
      (kdecay_physical * pvalb_liver_lab) + (fq_liver / vv_art * partalb_lab) -
      (fq_liver / vv_liver * pvalb_liver_lab) + (fq_spleen / vv_spleen * pvalb_spleen_lab) +
      (fq_gi / vv_gi * pvalb_gi_lab)
    d/dt(pvalb_liver_unl) <- (kdecay_physical * pvalb_liver_lab) +
      (kon_alb * pv_liver_unl * alb_pv_liver / vv_liver - koff_alb * pvalb_liver_unl) +
      (fq_liver / vv_art * partalb_unl) - (fq_liver / vv_liver * pvalb_liver_unl) +
      (fq_spleen / vv_spleen * pvalb_spleen_unl) + (fq_gi / vv_gi * pvalb_gi_unl)
    d/dt(alb_pv_liver) <- - (kon_alb * pv_liver_lab * alb_pv_liver / vv_liver - koff_alb * pvalb_liver_lab) -
      (kon_alb * pv_liver_unl * alb_pv_liver / vv_liver - koff_alb * pvalb_liver_unl) +
      (fq_liver / vv_art * alb_part) - (fq_liver / vv_liver * alb_pv_liver)
    # LiverInt (S.4 reactions 190, 191, 192, ...)
    d/dt(pint_liver_lab) <- (ps_liver / vv_liver * pv_liver_lab - ps_liver / vi_liver * pint_liver_lab) -
      (kon / vi_liver * pint_liver_lab * liver_target_unbound - koff * rp_liver_lab) - (kdecay_physical * pint_liver_lab)
    d/dt(pint_liver_unl) <- (ps_liver / vv_liver * pv_liver_unl - ps_liver / vi_liver * pint_liver_unl) -
      (kon / vi_liver * pint_liver_unl * liver_target_unbound - koff * rp_liver_unl) + (kdecay_physical * pint_liver_lab)
    # LiverBound (S.4 reactions 192, 193, 194, ...)
    d/dt(rp_liver_lab) <- (kon / vi_liver * pint_liver_lab * liver_target_unbound - koff * rp_liver_lab) -
      (kint_liver * rp_liver_lab) - (kdecay_physical * rp_liver_lab)
    d/dt(rp_liver_unl) <- (kon / vi_liver * pint_liver_unl * liver_target_unbound - koff * rp_liver_unl) -
      (kint_liver * rp_liver_unl) + (kdecay_physical * rp_liver_lab)
    # LiverIntern (S.4 reactions 194, 195, 206, ...)
    d/dt(pintern_liver_lab) <- (kint_liver * rp_liver_lab) - (kdecay_physical * pintern_liver_lab) -
      (krel_liver * pintern_liver_lab)
    d/dt(pintern_liver_unl) <- (kint_liver * rp_liver_unl) + (kdecay_physical * pintern_liver_lab) -
      (krel_liver * pintern_liver_unl)
    # ProstateVas (S.4 reactions 209, 210, 211, ...)
    d/dt(pv_prostate_lab) <- - (kdecay_physical * pv_prostate_lab) -
      (kon_alb * pv_prostate_lab * alb_pv_prostate / vv_prostate - koff_alb * pvalb_prostate_lab) -
      (ps_prostate / vv_prostate * pv_prostate_lab - ps_prostate / vi_prostate * pint_prostate_lab) +
      (fq_prostate / vv_art * part_lab) - (fq_prostate / vv_prostate * pv_prostate_lab)
    d/dt(pv_prostate_unl) <- (kdecay_physical * pv_prostate_lab) -
      (kon_alb * pv_prostate_unl * alb_pv_prostate / vv_prostate - koff_alb * pvalb_prostate_unl) -
      (ps_prostate / vv_prostate * pv_prostate_unl - ps_prostate / vi_prostate * pint_prostate_unl) +
      (fq_prostate / vv_art * part_unl) - (fq_prostate / vv_prostate * pv_prostate_unl)
    d/dt(pvalb_prostate_lab) <- (kon_alb * pv_prostate_lab * alb_pv_prostate / vv_prostate - koff_alb * pvalb_prostate_lab) -
      (kdecay_physical * pvalb_prostate_lab) + (fq_prostate / vv_art * partalb_lab) -
      (fq_prostate / vv_prostate * pvalb_prostate_lab)
    d/dt(pvalb_prostate_unl) <- (kdecay_physical * pvalb_prostate_lab) +
      (kon_alb * pv_prostate_unl * alb_pv_prostate / vv_prostate - koff_alb * pvalb_prostate_unl) +
      (fq_prostate / vv_art * partalb_unl) - (fq_prostate / vv_prostate * pvalb_prostate_unl)
    d/dt(alb_pv_prostate) <- - (kon_alb * pv_prostate_lab * alb_pv_prostate / vv_prostate - koff_alb * pvalb_prostate_lab) -
      (kon_alb * pv_prostate_unl * alb_pv_prostate / vv_prostate - koff_alb * pvalb_prostate_unl) +
      (fq_prostate / vv_art * alb_part) - (fq_prostate / vv_prostate * alb_pv_prostate)
    # ProstateInt (S.4 reactions 213, 214, 215, ...)
    d/dt(pint_prostate_lab) <- (ps_prostate / vv_prostate * pv_prostate_lab - ps_prostate / vi_prostate * pint_prostate_lab) -
      (kon / vi_prostate * pint_prostate_lab * prostate_target_unbound - koff * rp_prostate_lab) -
      (kdecay_physical * pint_prostate_lab)
    d/dt(pint_prostate_unl) <- (ps_prostate / vv_prostate * pv_prostate_unl - ps_prostate / vi_prostate * pint_prostate_unl) -
      (kon / vi_prostate * pint_prostate_unl * prostate_target_unbound - koff * rp_prostate_unl) +
      (kdecay_physical * pint_prostate_lab)
    # ProstateBound (S.4 reactions 215, 216, 217, ...)
    d/dt(rp_prostate_lab) <- (kon / vi_prostate * pint_prostate_lab * prostate_target_unbound - koff * rp_prostate_lab) -
      (kint_prostate * rp_prostate_lab) - (kdecay_physical * rp_prostate_lab)
    d/dt(rp_prostate_unl) <- (kon / vi_prostate * pint_prostate_unl * prostate_target_unbound - koff * rp_prostate_unl) -
      (kint_prostate * rp_prostate_unl) + (kdecay_physical * rp_prostate_lab)
    # ProstateIntern (S.4 reactions 217, 218, 229, ...)
    d/dt(pintern_prostate_lab) <- (kint_prostate * rp_prostate_lab) - (kdecay_physical * pintern_prostate_lab) -
      (krel_prostate * pintern_prostate_lab)
    d/dt(pintern_prostate_unl) <- (kint_prostate * rp_prostate_unl) + (kdecay_physical * pintern_prostate_lab) -
      (krel_prostate * pintern_prostate_unl)
    # GIVas (S.4 reactions 232, 233, 234, ...)
    d/dt(pv_gi_lab) <- - (kdecay_physical * pv_gi_lab) -
      (kon_alb * pv_gi_lab * alb_pv_gi / vv_gi - koff_alb * pvalb_gi_lab) -
      (ps_gi / vv_gi * pv_gi_lab - ps_gi / vi_gi * pint_gi_lab) + (fq_gi / vv_art * part_lab) -
      (fq_gi / vv_gi * pv_gi_lab)
    d/dt(pv_gi_unl) <- (kdecay_physical * pv_gi_lab) -
      (kon_alb * pv_gi_unl * alb_pv_gi / vv_gi - koff_alb * pvalb_gi_unl) -
      (ps_gi / vv_gi * pv_gi_unl - ps_gi / vi_gi * pint_gi_unl) + (fq_gi / vv_art * part_unl) -
      (fq_gi / vv_gi * pv_gi_unl)
    d/dt(pvalb_gi_lab) <- (kon_alb * pv_gi_lab * alb_pv_gi / vv_gi - koff_alb * pvalb_gi_lab) -
      (kdecay_physical * pvalb_gi_lab) + (fq_gi / vv_art * partalb_lab) - (fq_gi / vv_gi * pvalb_gi_lab)
    d/dt(pvalb_gi_unl) <- (kdecay_physical * pvalb_gi_lab) +
      (kon_alb * pv_gi_unl * alb_pv_gi / vv_gi - koff_alb * pvalb_gi_unl) + (fq_gi / vv_art * partalb_unl) -
      (fq_gi / vv_gi * pvalb_gi_unl)
    d/dt(alb_pv_gi) <- - (kon_alb * pv_gi_lab * alb_pv_gi / vv_gi - koff_alb * pvalb_gi_lab) -
      (kon_alb * pv_gi_unl * alb_pv_gi / vv_gi - koff_alb * pvalb_gi_unl) + (fq_gi / vv_art * alb_part) -
      (fq_gi / vv_gi * alb_pv_gi)
    # GIInt (S.4 reactions 236, 237, 238, ...)
    d/dt(pint_gi_lab) <- (ps_gi / vv_gi * pv_gi_lab - ps_gi / vi_gi * pint_gi_lab) -
      (kon / vi_gi * pint_gi_lab * gi_target_unbound - koff * rp_gi_lab) - (kdecay_physical * pint_gi_lab)
    d/dt(pint_gi_unl) <- (ps_gi / vv_gi * pv_gi_unl - ps_gi / vi_gi * pint_gi_unl) -
      (kon / vi_gi * pint_gi_unl * gi_target_unbound - koff * rp_gi_unl) + (kdecay_physical * pint_gi_lab)
    # GIBound (S.4 reactions 238, 239, 240, ...)
    d/dt(rp_gi_lab) <- (kon / vi_gi * pint_gi_lab * gi_target_unbound - koff * rp_gi_lab) - (kint_gi * rp_gi_lab) -
      (kdecay_physical * rp_gi_lab)
    d/dt(rp_gi_unl) <- (kon / vi_gi * pint_gi_unl * gi_target_unbound - koff * rp_gi_unl) - (kint_gi * rp_gi_unl) +
      (kdecay_physical * rp_gi_lab)
    # GIIntern (S.4 reactions 240, 241, 248, ...)
    d/dt(pintern_gi_lab) <- (kint_gi * rp_gi_lab) - (kdecay_physical * pintern_gi_lab) - (krel_gi * pintern_gi_lab)
    d/dt(pintern_gi_unl) <- (kint_gi * rp_gi_unl) + (kdecay_physical * pintern_gi_lab) - (krel_gi * pintern_gi_unl)
    # RestVas (S.4 reactions 251, 252, 253, ...)
    d/dt(pv_rest_lab) <- - (kdecay_physical * pv_rest_lab) -
      (kon_alb * pv_rest_lab * alb_pv_rest / vv_rest - koff_alb * pvalb_rest_lab) -
      (ps_rest / vv_rest * pv_rest_lab - ps_rest / vi_rest * pint_rest_lab) + (fq_rest / vv_art * part_lab) -
      (fq_rest / vv_rest * pv_rest_lab)
    d/dt(pv_rest_unl) <- (kdecay_physical * pv_rest_lab) -
      (kon_alb * pv_rest_unl * alb_pv_rest / vv_rest - koff_alb * pvalb_rest_unl) -
      (ps_rest / vv_rest * pv_rest_unl - ps_rest / vi_rest * pint_rest_unl) + (fq_rest / vv_art * part_unl) -
      (fq_rest / vv_rest * pv_rest_unl)
    d/dt(pvalb_rest_lab) <- (kon_alb * pv_rest_lab * alb_pv_rest / vv_rest - koff_alb * pvalb_rest_lab) -
      (kdecay_physical * pvalb_rest_lab) + (fq_rest / vv_art * partalb_lab) - (fq_rest / vv_rest * pvalb_rest_lab)
    d/dt(pvalb_rest_unl) <- (kdecay_physical * pvalb_rest_lab) +
      (kon_alb * pv_rest_unl * alb_pv_rest / vv_rest - koff_alb * pvalb_rest_unl) +
      (fq_rest / vv_art * partalb_unl) - (fq_rest / vv_rest * pvalb_rest_unl)
    d/dt(alb_pv_rest) <- - (kon_alb * pv_rest_lab * alb_pv_rest / vv_rest - koff_alb * pvalb_rest_lab) -
      (kon_alb * pv_rest_unl * alb_pv_rest / vv_rest - koff_alb * pvalb_rest_unl) +
      (fq_rest / vv_art * alb_part) - (fq_rest / vv_rest * alb_pv_rest)
    # RestInt (S.4 reactions 255, 256, 265, ...)
    d/dt(pint_rest_lab) <- (ps_rest / vv_rest * pv_rest_lab - ps_rest / vi_rest * pint_rest_lab) -
      (kdecay_physical * pint_rest_lab)
    d/dt(pint_rest_unl) <- (ps_rest / vv_rest * pv_rest_unl - ps_rest / vi_rest * pint_rest_unl) +
      (kdecay_physical * pint_rest_lab)
    # SkinVas (S.4 reactions 266, 267, 268, ...)
    d/dt(pv_skin_lab) <- - (kdecay_physical * pv_skin_lab) -
      (kon_alb * pv_skin_lab * alb_pv_skin / vv_skin - koff_alb * pvalb_skin_lab) -
      (ps_skin / vv_skin * pv_skin_lab - ps_skin / vv_skin * pint_skin_lab) + (fq_skin / vv_art * part_lab) -
      (fq_skin / vv_skin * pv_skin_lab)
    d/dt(pv_skin_unl) <- (kdecay_physical * pv_skin_lab) -
      (kon_alb * pv_skin_unl * alb_pv_skin / vv_skin - koff_alb * pvalb_skin_unl) -
      (ps_skin / vv_skin * pv_skin_unl - ps_skin / vi_skin * pint_skin_unl) + (fq_skin / vv_art * part_unl) -
      (fq_skin / vv_skin * pv_skin_unl)
    d/dt(pvalb_skin_lab) <- (kon_alb * pv_skin_lab * alb_pv_skin / vv_skin - koff_alb * pvalb_skin_lab) -
      (kdecay_physical * pvalb_skin_lab) + (fq_skin / vv_art * partalb_lab) - (fq_skin / vv_skin * pvalb_skin_lab)
    d/dt(pvalb_skin_unl) <- (kdecay_physical * pvalb_skin_lab) +
      (kon_alb * pv_skin_unl * alb_pv_skin / vv_skin - koff_alb * pvalb_skin_unl) +
      (fq_skin / vv_art * partalb_unl) - (fq_skin / vv_skin * pvalb_skin_unl)
    d/dt(alb_pv_skin) <- - (kon_alb * pv_skin_lab * alb_pv_skin / vv_skin - koff_alb * pvalb_skin_lab) -
      (kon_alb * pv_skin_unl * alb_pv_skin / vv_skin - koff_alb * pvalb_skin_unl) +
      (fq_skin / vv_art * alb_part) - (fq_skin / vv_skin * alb_pv_skin)
    # SkinInt (S.4 reactions 270, 271, 280, ...)
    d/dt(pint_skin_lab) <- (ps_skin / vv_skin * pv_skin_lab - ps_skin / vv_skin * pint_skin_lab) -
      (kdecay_physical * pint_skin_lab)
    d/dt(pint_skin_unl) <- (ps_skin / vv_skin * pv_skin_unl - ps_skin / vi_skin * pint_skin_unl) +
      (kdecay_physical * pint_skin_lab)
    # MuscleVas (S.4 reactions 281, 282, 283, ...)
    d/dt(pv_muscle_lab) <- - (kdecay_physical * pv_muscle_lab) -
      (kon_alb * pv_muscle_lab * alb_pv_muscle / vv_muscle - koff_alb * pvalb_muscle_lab) -
      (ps_muscle / vv_muscle * pv_muscle_lab - ps_muscle / vi_muscle * pint_muscle_lab) +
      (fq_muscle / vv_art * part_lab) - (fq_muscle / vv_muscle * pv_muscle_lab)
    d/dt(pv_muscle_unl) <- (kdecay_physical * pv_muscle_lab) -
      (kon_alb * pv_muscle_unl * alb_pv_muscle / vv_muscle - koff_alb * pvalb_muscle_unl) -
      (ps_muscle / vv_muscle * pv_muscle_unl - ps_muscle / vi_muscle * pint_muscle_unl) +
      (fq_muscle / vv_art * part_unl) - (fq_muscle / vv_muscle * pv_muscle_unl)
    d/dt(pvalb_muscle_lab) <- (kon_alb * pv_muscle_lab * alb_pv_muscle / vv_muscle - koff_alb * pvalb_muscle_lab) -
      (kdecay_physical * pvalb_muscle_lab) + (fq_muscle / vv_art * partalb_lab) -
      (fq_muscle / vv_muscle * pvalb_muscle_lab)
    d/dt(pvalb_muscle_unl) <- (kdecay_physical * pvalb_muscle_lab) +
      (kon_alb * pv_muscle_unl * alb_pv_muscle / vv_muscle - koff_alb * pvalb_muscle_unl) +
      (fq_muscle / vv_art * partalb_unl) - (fq_muscle / vv_muscle * pvalb_muscle_unl)
    d/dt(alb_pv_muscle) <- - (kon_alb * pv_muscle_lab * alb_pv_muscle / vv_muscle - koff_alb * pvalb_muscle_lab) -
      (kon_alb * pv_muscle_unl * alb_pv_muscle / vv_muscle - koff_alb * pvalb_muscle_unl) +
      (fq_muscle / vv_art * alb_part) - (fq_muscle / vv_muscle * alb_pv_muscle)
    # MuscleInt (S.4 reactions 285, 286, 295, ...)
    d/dt(pint_muscle_lab) <- (ps_muscle / vv_muscle * pv_muscle_lab - ps_muscle / vi_muscle * pint_muscle_lab) -
      (kdecay_physical * pint_muscle_lab)
    d/dt(pint_muscle_unl) <- (ps_muscle / vv_muscle * pv_muscle_unl - ps_muscle / vi_muscle * pint_muscle_unl) +
      (kdecay_physical * pint_muscle_lab)
    # BrainVas (S.4 reactions 296, 297, 298, ...)
    d/dt(pv_brain_lab) <- - (kdecay_physical * pv_brain_lab) -
      (kon_alb * pv_brain_lab * alb_pv_brain / vv_brain - koff_alb * pvalb_brain_lab) -
      (ps_brain / vv_brain * pv_brain_lab - ps_brain / vi_brain * pint_brain_lab) +
      (fq_brain / vv_art * part_lab) - (fq_brain / vv_brain * pv_brain_lab)
    d/dt(pv_brain_unl) <- (kdecay_physical * pv_brain_lab) -
      (kon_alb * pv_brain_unl * alb_pv_brain / vv_brain - koff_alb * pvalb_brain_unl) -
      (ps_brain / vv_brain * pv_brain_unl - ps_brain / vi_brain * pint_brain_unl) +
      (fq_brain / vv_art * part_unl) - (fq_brain / vv_brain * pv_brain_unl)
    d/dt(pvalb_brain_lab) <- (kon_alb * pv_brain_lab * alb_pv_brain / vv_brain - koff_alb * pvalb_brain_lab) -
      (kdecay_physical * pvalb_brain_lab) + (fq_brain / vv_art * partalb_lab) -
      (fq_brain / vv_brain * pvalb_brain_lab)
    d/dt(pvalb_brain_unl) <- (kdecay_physical * pvalb_brain_lab) +
      (kon_alb * pv_brain_unl * alb_pv_brain / vv_brain - koff_alb * pvalb_brain_unl) +
      (fq_brain / vv_art * partalb_unl) - (fq_brain / vv_brain * pvalb_brain_unl)
    d/dt(alb_pv_brain) <- - (kon_alb * pv_brain_lab * alb_pv_brain / vv_brain - koff_alb * pvalb_brain_lab) -
      (kon_alb * pv_brain_unl * alb_pv_brain / vv_brain - koff_alb * pvalb_brain_unl) +
      (fq_brain / vv_art * alb_part) - (fq_brain / vv_brain * alb_pv_brain)
    # BrainInt (S.4 reactions 300, 301, 310, ...)
    d/dt(pint_brain_lab) <- (ps_brain / vv_brain * pv_brain_lab - ps_brain / vi_brain * pint_brain_lab) -
      (kdecay_physical * pint_brain_lab)
    d/dt(pint_brain_unl) <- (ps_brain / vv_brain * pv_brain_unl - ps_brain / vi_brain * pint_brain_unl) +
      (kdecay_physical * pint_brain_lab)
    # RedMarrowVas (S.4 reactions 311, 312, 313, ...)
    d/dt(pv_redmarrow_lab) <- - (kdecay_physical * pv_redmarrow_lab) -
      (kon_alb * pv_redmarrow_lab * alb_pv_redmarrow / vv_redmarrow - koff_alb * pvalb_redmarrow_lab) -
      (ps_redmarrow / vv_redmarrow * pv_redmarrow_lab - ps_redmarrow / vi_redmarrow * pint_redmarrow_lab) +
      (fq_redmarrow / vv_art * part_lab) - (fq_redmarrow / vv_redmarrow * pv_redmarrow_lab)
    d/dt(pv_redmarrow_unl) <- (kdecay_physical * pv_redmarrow_lab) -
      (kon_alb * pv_redmarrow_unl * alb_pv_redmarrow / vv_redmarrow - koff_alb * pvalb_redmarrow_unl) -
      (ps_redmarrow / vv_redmarrow * pv_redmarrow_unl - ps_redmarrow / vi_redmarrow * pint_redmarrow_unl) +
      (fq_redmarrow / vv_art * part_unl) - (fq_redmarrow / vv_redmarrow * pv_redmarrow_unl)
    d/dt(pvalb_redmarrow_lab) <- (kon_alb * pv_redmarrow_lab * alb_pv_redmarrow / vv_redmarrow - koff_alb * pvalb_redmarrow_lab) -
      (kdecay_physical * pvalb_redmarrow_lab) + (fq_redmarrow / vv_art * partalb_lab) -
      (fq_redmarrow / vv_redmarrow * pvalb_redmarrow_lab)
    d/dt(pvalb_redmarrow_unl) <- (kdecay_physical * pvalb_redmarrow_lab) +
      (kon_alb * pv_redmarrow_unl * alb_pv_redmarrow / vv_redmarrow - koff_alb * pvalb_redmarrow_unl) +
      (fq_redmarrow / vv_art * partalb_unl) - (fq_redmarrow / vv_redmarrow * pvalb_redmarrow_unl)
    d/dt(alb_pv_redmarrow) <- - (kon_alb * pv_redmarrow_lab * alb_pv_redmarrow / vv_redmarrow - koff_alb * pvalb_redmarrow_lab) -
      (kon_alb * pv_redmarrow_unl * alb_pv_redmarrow / vv_redmarrow - koff_alb * pvalb_redmarrow_unl) +
      (fq_redmarrow / vv_art * alb_part) - (fq_redmarrow / vv_redmarrow * alb_pv_redmarrow)
    # RedMarrowInt (S.4 reactions 315, 316, 325, ...)
    d/dt(pint_redmarrow_lab) <- (ps_redmarrow / vv_redmarrow * pv_redmarrow_lab - ps_redmarrow / vi_redmarrow * pint_redmarrow_lab) -
      (kdecay_physical * pint_redmarrow_lab)
    d/dt(pint_redmarrow_unl) <- (ps_redmarrow / vv_redmarrow * pv_redmarrow_unl - ps_redmarrow / vi_redmarrow * pint_redmarrow_unl) +
      (kdecay_physical * pint_redmarrow_lab)
    # LungsVas (S.4 reactions 326, 327, 328, ...)
    d/dt(pv_lungs_lab) <- - (kdecay_physical * pv_lungs_lab) -
      (kon_alb * pv_lungs_lab * alb_pv_lungs / vv_lungs - koff_alb * pvalb_lungs_lab) -
      (ps_lungs / vv_lungs * pv_lungs_lab - ps_lungs / vi_lungs * pint_lungs_lab) -
      (fq_lungs / vv_lungs * pv_lungs_lab) + (fq_lungs / vv_ven * pven_lab)
    d/dt(pv_lungs_unl) <- (kdecay_physical * pv_lungs_lab) -
      (kon_alb * pv_lungs_unl * alb_pv_lungs / vv_lungs - koff_alb * pvalb_lungs_unl) -
      (ps_lungs / vv_lungs * pv_lungs_unl - ps_lungs / vi_lungs * pint_lungs_unl) -
      (fq_lungs / vv_lungs * pv_lungs_unl) + (fq_lungs / vv_ven * pven_unl)
    d/dt(pvalb_lungs_lab) <- (kon_alb * pv_lungs_lab * alb_pv_lungs / vv_lungs - koff_alb * pvalb_lungs_lab) -
      (kdecay_physical * pvalb_lungs_lab) - (fq_lungs / vv_lungs * pvalb_lungs_lab) +
      (fq_lungs / vv_ven * pvenalb_lab)
    d/dt(pvalb_lungs_unl) <- (kdecay_physical * pvalb_lungs_lab) +
      (kon_alb * pv_lungs_unl * alb_pv_lungs / vv_lungs - koff_alb * pvalb_lungs_unl) -
      (fq_lungs / vv_lungs * pvalb_lungs_unl) + (fq_lungs / vv_ven * pvenalb_unl)
    d/dt(alb_pv_lungs) <- - (kon_alb * pv_lungs_lab * alb_pv_lungs / vv_lungs - koff_alb * pvalb_lungs_lab) -
      (kon_alb * pv_lungs_unl * alb_pv_lungs / vv_lungs - koff_alb * pvalb_lungs_unl) +
      (fq_lungs / vv_ven * alb_pven) - (fq_lungs / vv_lungs * alb_pv_lungs)
    # LungsInt (S.4 reactions 330, 331, 340, ...)
    d/dt(pint_lungs_lab) <- (ps_lungs / vv_lungs * pv_lungs_lab - ps_lungs / vi_lungs * pint_lungs_lab) -
      (kdecay_physical * pint_lungs_lab)
    d/dt(pint_lungs_unl) <- (ps_lungs / vv_lungs * pv_lungs_unl - ps_lungs / vi_lungs * pint_lungs_unl) +
      (kdecay_physical * pint_lungs_lab)
    # AdiposeVas (S.4 reactions 341, 342, 343, ...)
    d/dt(pv_adipose_lab) <- - (kdecay_physical * pv_adipose_lab) -
      (kon_alb * pv_adipose_lab * alb_pv_adipose / vv_adipose - koff_alb * pvalb_adipose_lab) -
      (ps_adipose / vv_adipose * pv_adipose_lab - ps_adipose / vi_adipose * pint_adipose_lab) +
      (fq_adipose / vv_art * part_lab) - (fq_adipose / vv_adipose * pv_adipose_lab)
    d/dt(pv_adipose_unl) <- (kdecay_physical * pv_adipose_lab) -
      (kon_alb * pv_adipose_unl * alb_pv_adipose / vv_adipose - koff_alb * pvalb_adipose_unl) -
      (ps_adipose / vv_adipose * pv_adipose_unl - ps_adipose / vi_adipose * pint_adipose_unl) +
      (fq_adipose / vv_art * part_unl) - (fq_adipose / vv_adipose * pv_adipose_unl)
    d/dt(pvalb_adipose_lab) <- (kon_alb * pv_adipose_lab * alb_pv_adipose / vv_adipose - koff_alb * pvalb_adipose_lab) -
      (kdecay_physical * pvalb_adipose_lab) + (fq_adipose / vv_art * partalb_lab) -
      (fq_adipose / vv_adipose * pvalb_adipose_lab)
    d/dt(pvalb_adipose_unl) <- (kdecay_physical * pvalb_adipose_lab) +
      (kon_alb * pv_adipose_unl * alb_pv_adipose / vv_adipose - koff_alb * pvalb_adipose_unl) +
      (fq_adipose / vv_art * partalb_unl) - (fq_adipose / vv_adipose * pvalb_adipose_unl)
    d/dt(alb_pv_adipose) <- - (kon_alb * pv_adipose_lab * alb_pv_adipose / vv_adipose - koff_alb * pvalb_adipose_lab) -
      (kon_alb * pv_adipose_unl * alb_pv_adipose / vv_adipose - koff_alb * pvalb_adipose_unl) +
      (fq_adipose / vv_art * alb_part) - (fq_adipose / vv_adipose * alb_pv_adipose)
    # AdiposeInt (S.4 reactions 345, 346, 355, ...)
    d/dt(pint_adipose_lab) <- (ps_adipose / vv_adipose * pv_adipose_lab - ps_adipose / vi_adipose * pint_adipose_lab) -
      (kdecay_physical * pint_adipose_lab)
    d/dt(pint_adipose_unl) <- (ps_adipose / vv_adipose * pv_adipose_unl - ps_adipose / vi_adipose * pint_adipose_unl) +
      (kdecay_physical * pint_adipose_lab)
    # KidneyIntera (S.4 reactions 358, 359, 360, ...)
    d/dt(pintra_kidney_lab) <- (gfr * ratio_sieving_ligand_edta * (1 - f_excreted_filtered) / vi_kidney * pint_kidney_lab) -
      (gfr * ratio_sieving_ligand_edta * (1 - f_excreted_filtered) / vintern_kidney * pintra_kidney_lab)
    d/dt(pintra_kidney_unl) <- (gfr * ratio_sieving_ligand_edta * (1 - f_excreted_filtered) / vi_kidney * pint_kidney_unl) -
      (gfr * ratio_sieving_ligand_edta * (1 - f_excreted_filtered) / vintern_kidney * pintra_kidney_unl)

    # Initial free albumin, AlbuminDen * volume (S.4 IAs 138-160).
    alb_pv_tumor2(0) <- conc_alb * vv_tumor2
    alb_pint_tumor2(0) <- conc_alb * vi_tumor2
    alb_part(0) <- conc_alb * vv_art
    alb_pven(0) <- conc_alb * vv_ven
    alb_pv_tumor1(0) <- conc_alb * vv_tumor1
    alb_pint_tumor1(0) <- conc_alb * vi_tumor1
    alb_pv_kidney(0) <- conc_alb * vv_kidney
    alb_pv_heart(0) <- conc_alb * vv_heart
    alb_pv_salgland(0) <- conc_alb * vv_salgland
    alb_pv_bone(0) <- conc_alb * vv_bone
    alb_pv_tumorrest(0) <- conc_alb * vv_tumorrest
    alb_pint_tumorrest(0) <- conc_alb * vi_tumorrest
    alb_pv_spleen(0) <- conc_alb * vv_spleen
    alb_pv_liver(0) <- conc_alb * vv_liver
    alb_pv_prostate(0) <- conc_alb * vv_prostate
    alb_pv_gi(0) <- conc_alb * vv_gi
    alb_pv_rest(0) <- conc_alb * vv_rest
    alb_pv_skin(0) <- conc_alb * vv_skin
    alb_pv_muscle(0) <- conc_alb * vv_muscle
    alb_pv_brain(0) <- conc_alb * vv_brain
    alb_pv_redmarrow(0) <- conc_alb * vv_redmarrow
    alb_pv_lungs(0) <- conc_alb * vv_lungs
    alb_pv_adipose(0) <- conc_alb * vv_adipose

    # Bookkeeping sinks, not in the SimBiology model: the reactions that send
    # ligand to 'null' (renal excretion, S.4 reactions 362-363; release of
    # internalised ligand) are accumulated here, with 177Lu decay continuing,
    # so that total ligand is conserved. They feed back into nothing.
    d/dt(urine_lab) <- gfr * ratio_sieving_ligand_edta * f_excreted_filtered / vi_kidney * pint_kidney_lab - kdecay_physical * urine_lab
    d/dt(urine_unl) <- gfr * ratio_sieving_ligand_edta * f_excreted_filtered / vi_kidney * pint_kidney_unl + kdecay_physical * urine_lab
    d/dt(cleared_lab) <- krel_tumor2 * pintern_tumor2_lab + krel_tumor1 * pintern_tumor1_lab + krel_kidney * pintern_kidney_lab +
      krel_salgland * pintern_salgland_lab + krel_tumorrest * pintern_tumorrest_lab + krel_spleen * pintern_spleen_lab +
      krel_liver * pintern_liver_lab + krel_prostate * pintern_prostate_lab + krel_gi * pintern_gi_lab - kdecay_physical * cleared_lab
    d/dt(cleared_unl) <- krel_tumor2 * pintern_tumor2_unl + krel_tumor1 * pintern_tumor1_unl + krel_kidney * pintern_kidney_unl +
      krel_salgland * pintern_salgland_unl + krel_tumorrest * pintern_tumorrest_unl + krel_spleen * pintern_spleen_unl +
      krel_liver * pintern_liver_unl + krel_prostate * pintern_prostate_unl + krel_gi * pintern_gi_unl + kdecay_physical * cleared_lab

    # =====================================================================
    # 3. Outputs. The S.4 'Observables' for the labelled ligand per region,
    #    as used for the time-integrated activities and absorbed doses.
    # =====================================================================
    tumor1_lab_total <- pv_tumor1_lab + pint_tumor1_lab + rp_tumor1_lab +
      pintern_tumor1_lab + pvalb_tumor1_lab + pintalb_tumor1_lab   # Tumor1_TotalHot = TumorTotalHot
    tumor2_lab_total <- pv_tumor2_lab + pint_tumor2_lab + rp_tumor2_lab +
      pintern_tumor2_lab + pvalb_tumor2_lab + pintalb_tumor2_lab   # Tumor2_TotalHot
    kidney_lab_total <- pv_kidney_lab + pint_kidney_lab + rp_kidney_lab +
      pintern_kidney_lab                                           # KidneyTotalHot (tubular-cell pool excluded)
    salgland_lab_total <- pv_salgland_lab + pint_salgland_lab + rp_salgland_lab +
      pintern_salgland_lab                                         # SGTotalHot
    liver_lab_total <- pv_liver_lab + pint_liver_lab + rp_liver_lab + pintern_liver_lab       # LiverTotalHot
    spleen_lab_total <- pv_spleen_lab + pint_spleen_lab + rp_spleen_lab + pintern_spleen_lab  # SpleenTotalHot
    prostate_lab_total <- pv_prostate_lab + pint_prostate_lab + rp_prostate_lab +
      pintern_prostate_lab                                         # ProstateTotalHot
    redmarrow_lab_total <- pv_redmarrow_lab + pint_redmarrow_lab     # RedMarrowTotalHot
    blood_lab_total <- pven_lab + pvenalb_lab                        # HotStuffBlood
    # Venous serum concentration of labelled ligand, free plus albumin-bound.
    Cc <- blood_lab_total / vv_ven
    # Fraction of PSMA sites occupied (labelled plus unlabelled) in tumour 1.
    occ_tumor1 <- (rp_tumor1_lab + rp_tumor1_unl) / r0_tumor1
  })
}
