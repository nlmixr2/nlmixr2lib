Miyazawa_2024_ugt1a1Mrna_rat_qsp <- function() {
  description <- paste(
    "Preclinical (rat). QSP (minimal PBPK-QSP, MATLAB SimBiology).",
    "Platform minimal physiologically based pharmacokinetic and quantitative",
    "systems pharmacology model of lipid nanoparticle (LNP)-encapsulated",
    "human UGT1A1 mRNA tissue disposition, endosomal escape, LNP recycling,",
    "protein translation, and downstream bilirubin glucuronidation calibrated",
    "to Gunn rat Crigler-Najjar syndrome data (Apgar et al. 2018).",
    "Seven major compartments (venous blood, arterial blood, lung, portal",
    "organs, liver, other organs, lymph node) subdivided into vascular,",
    "interstitial, phagocytic macrophage, Kupffer cell, and hepatocyte",
    "sub-compartments, tracking intact LNP-mRNA, recycled LNPp-mRNA (and",
    "recycled-endosome intermediates), escaped cytosolic mRNA, translated",
    "UGT1A1 protein, and hepatocyte indirect/monoglucuronide/diglucuronide",
    "bilirubin (67 physiological states plus 2 cumulative AUC integrators",
    "exported verbatim from DataSheet2.xlsx). Organ volumes scale linearly",
    "and plasma/lymphatic flows scale with power 0.75 from a 280 g reference",
    "rat via canonical body weight WT (kg). Default recycling parameters",
    "match DataSheet2.xlsx (krecycle_base = 5 1/h, f_p = 0.05; Figs. 7C and",
    "8); set krecycle_base = 0 for the no-recycling calibration/validation",
    "mode (Figs. 3-6). Deterministic typical-value simulator: no fitted",
    "inter-individual variability or residual error.",
    sep = " "
  )
  reference <- paste(
    "Miyazawa K, Liu Y, Bazzazi H (2024).",
    "Development of a minimal PBPK-QSP modeling platform for LNP-mRNA based",
    "therapeutics to study tissue disposition and protein expression dynamics.",
    "Front. Nanotechnol. 6:1330406. doi:10.3389/fnano.2024.1330406.",
    "Supplementary material: DataSheet1.docx (Tables S1-S6, Figs. S1-S10;",
    "doi:10.3389/fnano.2024.1330406.s001) and DataSheet2.xlsx (complete",
    "MATLAB SimBiology ODEs, reactions, rules, and parameters;",
    "doi:10.3389/fnano.2024.1330406.s002).",
    "Calibration data from Apgar et al. (2018) doi:10.1002/psp4.12301;",
    "280 g reference rat physiology from Shah and Betts (2012) and Kumar et al. (2023).",
    "No erratum or corrigendum was located as of 2026-12-19.",
    sep = " "
  )
  vignette <- "Miyazawa_2024_ugt1a1Mrna_rat_qsp"
  dosing <- "lnp_venous"
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "nmol/L",
    amount = "nmol",
    weight = "kg"
  )

  # All 67 physiological states and 2 cumulative AUC states from DataSheet2.xlsx
  # (Sheet 'Equations'). Every physiological state holds a molar amount (nmol).
  paper_specific_compartments <- c(
    "lnp_venous",
    "lnpp_venous",
    "lnp_venous_mac",
    "mrna_venous",
    "ugt_venous",
    "lnpp_venous_mac",
    "lnpp_endo_venous",
    "lnp_lung_vas",
    "lnpp_lung_vas",
    "lnp_lung_isf",
    "lnpp_lung_isf",
    "lnp_lung_mac",
    "mrna_lung",
    "ugt_lung",
    "lnpp_lung_mac",
    "lnpp_endo_lung",
    "lnp_arterial",
    "lnpp_arterial",
    "lnp_arterial_mac",
    "mrna_arterial",
    "ugt_arterial",
    "lnpp_arterial_mac",
    "lnpp_endo_arterial",
    "lnp_po_vas",
    "lnpp_po_vas",
    "lnp_po_isf",
    "lnpp_po_isf",
    "lnp_po_mac",
    "mrna_po",
    "ugt_po",
    "lnpp_po_mac",
    "lnpp_endo_po",
    "lnp_liver_vas",
    "lnpp_liver_vas",
    "lnp_liver_kupffer",
    "mrna_kupffer",
    "ugt_kupffer",
    "lnpp_liver_kupffer",
    "lnpp_endo_kupffer",
    "lnp_liver_isf",
    "lnpp_liver_isf",
    "lnp_liver_hep",
    "mrna_hep",
    "ugt_hep",
    "bil",
    "ugt_bil",
    "bil_mg",
    "ugt_bil_mg",
    "bil_dg",
    "lnpp_hep",
    "lnpp_endo_hep",
    "lnp_oo_vas",
    "lnpp_oo_vas",
    "lnp_oo_isf",
    "lnpp_oo_isf",
    "lnp_oo_mac",
    "mrna_oo",
    "ugt_oo",
    "lnpp_oo_mac",
    "lnpp_endo_oo",
    "lnp_ln",
    "lnpp_ln",
    "lnp_ln_mac",
    "mrna_ln",
    "ugt_ln",
    "lnpp_ln_mac",
    "lnpp_endo_ln",
    "ugt_auc",
    "mrna_auc"
  )
  paper_specific_parameters <- c(
    "bil_ic",
    "f_ibil0",
    "f_p",
    "jin",
    "kescape",
    "koff_bil",
    "kon_bil",
    "krecycle_base",
    "ktranslate",
    "l_ln_ref",
    "l_po_ref",
    "liver_mass_ref",
    "q_lymph_liver_ref",
    "q_lymph_lung_ref",
    "q_lymph_other_ref",
    "v_arterial_mac_ref",
    "v_ln_mac_ref",
    "v_lung_isf_ref",
    "v_lung_mac_ref",
    "v_lung_vascular_ref",
    "v_lymph_node_ref",
    "v_oo_mac_ref",
    "v_other_interstitial_ref",
    "v_other_vascular_ref",
    "v_po_isf_ref",
    "v_po_mac_ref",
    "v_po_vas_ref",
    "v_venous_mac_ref"
  )

  compartmentData <- list(
    # Venous blood
    lnp_venous = list(analyte = "LNP-encapsulated UGT1A1 mRNA", units = "nmol", specimen = "plasma", verified = TRUE),
    lnpp_venous = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    lnp_venous_mac = list(
      analyte = "LNP-encapsulated UGT1A1 mRNA (venous macrophage endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    mrna_venous = list(
      analyte = "escaped cytosolic UGT1A1 mRNA (venous macrophage)",
      units = "nmol",
      specimen = "blood cell",
      verified = TRUE
    ),
    ugt_venous = list(
      analyte = "UGT1A1 protein (venous macrophage)",
      units = "nmol",
      specimen = "blood cell",
      verified = TRUE
    ),
    lnpp_venous_mac = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA (venous macrophage endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    lnpp_endo_venous = list(
      analyte = "LNP-mRNA in recycling endosome (venous macrophage)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),

    # Lung
    lnp_lung_vas = list(analyte = "LNP-encapsulated UGT1A1 mRNA", units = "nmol", specimen = "plasma", verified = TRUE),
    lnpp_lung_vas = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    lnp_lung_isf = list(
      analyte = "LNP-encapsulated UGT1A1 mRNA (lung interstitium)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    lnpp_lung_isf = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA (lung interstitium)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    lnp_lung_mac = list(
      analyte = "LNP-encapsulated UGT1A1 mRNA (lung macrophage endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    mrna_lung = list(
      analyte = "escaped cytosolic UGT1A1 mRNA (lung macrophage)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ugt_lung = list(analyte = "UGT1A1 protein (lung macrophage)", units = "nmol", specimen = "tissue", verified = TRUE),
    lnpp_lung_mac = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA (lung macrophage endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    lnpp_endo_lung = list(
      analyte = "LNP-mRNA in recycling endosome (lung macrophage)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),

    # Arterial blood
    lnp_arterial = list(analyte = "LNP-encapsulated UGT1A1 mRNA", units = "nmol", specimen = "plasma", verified = TRUE),
    lnpp_arterial = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    lnp_arterial_mac = list(
      analyte = "LNP-encapsulated UGT1A1 mRNA (arterial macrophage endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    mrna_arterial = list(
      analyte = "escaped cytosolic UGT1A1 mRNA (arterial macrophage)",
      units = "nmol",
      specimen = "blood cell",
      verified = TRUE
    ),
    ugt_arterial = list(
      analyte = "UGT1A1 protein (arterial macrophage)",
      units = "nmol",
      specimen = "blood cell",
      verified = TRUE
    ),
    lnpp_arterial_mac = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA (arterial macrophage endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    lnpp_endo_arterial = list(
      analyte = "LNP-mRNA in recycling endosome (arterial macrophage)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),

    # Portal organs (small intestine, large intestine, spleen, pancreas)
    lnp_po_vas = list(analyte = "LNP-encapsulated UGT1A1 mRNA", units = "nmol", specimen = "plasma", verified = TRUE),
    lnpp_po_vas = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    lnp_po_isf = list(
      analyte = "LNP-encapsulated UGT1A1 mRNA (portal organs interstitium)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    lnpp_po_isf = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA (portal organs interstitium)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    lnp_po_mac = list(
      analyte = "LNP-encapsulated UGT1A1 mRNA (portal organs macrophage endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    mrna_po = list(
      analyte = "escaped cytosolic UGT1A1 mRNA (portal organs macrophage)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ugt_po = list(
      analyte = "UGT1A1 protein (portal organs macrophage)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    lnpp_po_mac = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA (portal organs macrophage endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    lnpp_endo_po = list(
      analyte = "LNP-mRNA in recycling endosome (portal organs macrophage)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),

    # Liver (vascular, Kupffer cells, interstitium, hepatocytes, bilirubin pathway)
    lnp_liver_vas = list(
      analyte = "LNP-encapsulated UGT1A1 mRNA",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    lnpp_liver_vas = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    lnp_liver_kupffer = list(
      analyte = "LNP-encapsulated UGT1A1 mRNA (Kupffer cell endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    mrna_kupffer = list(
      analyte = "escaped cytosolic UGT1A1 mRNA (Kupffer cell)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ugt_kupffer = list(analyte = "UGT1A1 protein (Kupffer cell)", units = "nmol", specimen = "tissue", verified = TRUE),
    lnpp_liver_kupffer = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA (Kupffer cell endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    lnpp_endo_kupffer = list(
      analyte = "LNP-mRNA in recycling endosome (Kupffer cell)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    lnp_liver_isf = list(
      analyte = "LNP-encapsulated UGT1A1 mRNA (liver interstitium)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    lnpp_liver_isf = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA (liver interstitium)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    lnp_liver_hep = list(
      analyte = "LNP-encapsulated UGT1A1 mRNA (hepatocyte endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    mrna_hep = list(
      analyte = "escaped cytosolic UGT1A1 mRNA (hepatocyte)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ugt_hep = list(analyte = "free UGT1A1 protein (hepatocyte)", units = "nmol", specimen = "tissue", verified = TRUE),
    bil = list(
      analyte = "indirect (unconjugated) bilirubin (hepatocyte)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ugt_bil = list(
      analyte = "UGT1A1-bilirubin enzyme-substrate complex (hepatocyte)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    bil_mg = list(
      analyte = "bilirubin monoglucuronide (hepatocyte)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ugt_bil_mg = list(
      analyte = "UGT1A1-bilirubin monoglucuronide complex (hepatocyte)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    bil_dg = list(
      analyte = "bilirubin diglucuronide (hepatocyte)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    lnpp_hep = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA (hepatocyte endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    lnpp_endo_hep = list(
      analyte = "LNP-mRNA in recycling endosome (hepatocyte)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),

    # Other organs (heart, kidney, muscle, skin, brain, adipose, thymus, bone, other)
    lnp_oo_vas = list(analyte = "LNP-encapsulated UGT1A1 mRNA", units = "nmol", specimen = "plasma", verified = TRUE),
    lnpp_oo_vas = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    lnp_oo_isf = list(
      analyte = "LNP-encapsulated UGT1A1 mRNA (other organs interstitium)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    lnpp_oo_isf = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA (other organs interstitium)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    lnp_oo_mac = list(
      analyte = "LNP-encapsulated UGT1A1 mRNA (other organs macrophage endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    mrna_oo = list(
      analyte = "escaped cytosolic UGT1A1 mRNA (other organs macrophage)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ugt_oo = list(
      analyte = "UGT1A1 protein (other organs macrophage)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    lnpp_oo_mac = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA (other organs macrophage endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    lnpp_endo_oo = list(
      analyte = "LNP-mRNA in recycling endosome (other organs macrophage)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),

    # Lymph node
    lnp_ln = list(analyte = "LNP-encapsulated UGT1A1 mRNA", units = "nmol", specimen = "lymph", verified = TRUE),
    lnpp_ln = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA",
      units = "nmol",
      specimen = "lymph",
      verified = TRUE
    ),
    lnp_ln_mac = list(
      analyte = "LNP-encapsulated UGT1A1 mRNA (lymph node macrophage endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    mrna_ln = list(
      analyte = "escaped cytosolic UGT1A1 mRNA (lymph node macrophage)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ugt_ln = list(
      analyte = "UGT1A1 protein (lymph node macrophage)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    lnpp_ln_mac = list(
      analyte = "recycled LNPp-encapsulated UGT1A1 mRNA (lymph node macrophage endosome)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    lnpp_endo_ln = list(
      analyte = "LNP-mRNA in recycling endosome (lymph node macrophage)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),

    # Cumulative AUC integrators from SimBiology Output compartment
    ugt_auc = list(
      analyte = "hepatocyte UGT1A1 protein cumulative AUC",
      units = "nmol*h",
      specimen = "not applicable",
      verified = TRUE
    ),
    mrna_auc = list(
      analyte = "hepatocyte UGT1A1 mRNA cumulative AUC",
      units = "nmol*h",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Converted inside model() to grams (WT * 1000) and scaled against the",
        "280 g reference rat (SF = WT * 1000 / 280; volumes * SF, flows * SF^0.75).",
        "Published cohorts: 0.084 kg (84 g juvenile Gunn rat, Fig. 3A-F),",
        "0.139 kg (139 g adult Gunn rat, Fig. 3G-I, Figs. 4-8, DataSheet2.xlsx default),",
        "0.195 kg (195 g adult Gunn rat, Fig. S3), and 0.280 kg (reference rat)."
      ),
      source_name = "BW"
    )
  )

  population <- list(
    species = "rat (Gunn rat, Crigler-Najjar syndrome model)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "0.084 kg (juvenile), 0.139 kg (adult, Q2W/Q4W/bolus), 0.195 kg (adult validation, Fig. S3); physiological reference 0.280 kg (Shah and Betts 2012)",
    disease_state = "Crigler-Najjar syndrome type 1 (UGT1A1-deficient hyperbilirubinemic Gunn rat)",
    dose_range = "0.1, 0.2, 0.3, and 0.5 mg/kg IV bolus (single dose, Q2W, and Q4W); virtual-cohort dose sweep up to 25 mg/kg Q1W/Q2W/Q4W",
    notes = paste(
      "Calibrated to published juvenile and adult Gunn rat PK/PD datasets from",
      "Apgar et al. (2018, PMC6391595): 0.3 mg/kg single IV bolus in 84 g juvenile",
      "rats (72 h plasma mRNA, liver mRNA, liver UGT1A1 protein, and bilirubin),",
      "luciferase control adult rats (bilirubin synthesis), and 0.5 mg/kg single",
      "IV bolus in 139 g adult rats (32-day bilirubin). Validated against 0.1,",
      "0.2, and 0.5 mg/kg Q2W/Q4W/bolus adult rat datasets (Figs. 3, S3-S5).",
      "Baseline total bilirubin is 500 nmol in adult rats (DataSheet2.xlsx Bil_IC),",
      "310 nmol in juvenile rats (Fig. 3D), and 647 nmol in Fig. S3 adult rats,",
      "split 85% indirect (unconjugated) and 15% direct (monoglucuronide)."
    )
  )

  ini({
    # ========================================================================
    # 1. Nine estimated kinetic parameters (Table 1, Table S5, Table S6,
    #    and DataSheet2.xlsx Sheet 'Parameters'). Fitted sequentially on
    #    natural scale via MATLAB fminunc; no random effects were estimated.
    # ========================================================================
    jin <- 0.0017 ; label("LNP vascular-to-interstitial transfer rate (L/h)")                    # Table 1, Table S5, Table S6 (SE 0.00032), DataSheet2.xlsx Jin
    kup <- 0.9063 ; label("Cellular LNP uptake rate constant per cell volume (1/h)")             # Table S5, Table S6 (SE 0.1), DataSheet2.xlsx kup (Table 1: 0.91)
    kescape <- 0.0056 ; label("Endosomal mRNA escape rate constant (1/h)")                       # Table 1, Table S5, Table S6 (SE 0.012), DataSheet2.xlsx kescape
    kdeg_endo <- 1.6486 ; label("Endosomal LNP degradation rate constant (1/h)")                 # Table S5, Table S6 (SE 0.82), DataSheet2.xlsx kdeg_Endo (Table 1: 1.65)
    kdeg_mrna_hep <- 0.1232 ; label("Escaped mRNA degradation rate in hepatocytes and venous macrophages (1/h)") # Table S5, Table S6 (SE 0.433), DataSheet2.xlsx kdeg_mRNA_Hep/Venous (Table 1: 0.12)
    ktranslate <- 61540 ; label("mRNA-to-UGT1A1 translation rate constant (1/h)")                # Table 1, Table S5, Table S6 (SE 8321), DataSheet2.xlsx ktranslate
    kdeg_ugt <- 0.0189 ; label("UGT1A1 protein degradation rate constant (1/h)")                 # Table S5, Table S6 (SE 0.005), DataSheet2.xlsx kdeg_UGT (Table 1: 0.019)
    ksyn_bil <- 6.4912 ; label("Zero-order hepatocyte bilirubin synthesis rate (nmol/h)")        # DataSheet2.xlsx ksyn (Table S6: 6.4884, SE 0.2669; Table 1/S5: 6.49)
    kdeg_bil_fast <- 0.31 ; label("Conjugated (MG and DG) bilirubin degradation rate constant (1/h)") # Table 1, Table S6 (SE 0.04), DataSheet2.xlsx kdeg_Bil_fast (Table S5 typo: 0.2483)

    # ========================================================================
    # 2. Literature-fixed kinetic, recycling, and bilirubin-pathway constants
    #    (Table S5 and DataSheet2.xlsx Sheet 'Parameters').
    # ========================================================================
    sigma_i <- fixed(0.2) ; label("Interstitial lymphatic reflection coefficient (unitless)")    # Table S5 Sigma_i, DataSheet2.xlsx sigma_i (Shah and Betts 2012)
    kdeg_mrna_other <- fixed(0.0385) ; label("Escaped mRNA degradation rate in non-hepatocyte/non-venous cells (1/h)") # DataSheet2.xlsx kdeg_mRNA_Lung/Arterial/PO/OO/Kupffer/LN
    kdeg_endop <- fixed(1.6486) ; label("Endosomal degradation rate constant of recycled LNPp (1/h)") # DataSheet2.xlsx kdeg_Endop
    kdeg_lnpp_sys <- fixed(0) ; label("Systemic vascular degradation rate constant of recycled LNPp (1/h)") # DataSheet2.xlsx kdeg_LNPp_sys
    kon_bil <- fixed(3.6) ; label("UGT1A1-bilirubin association rate constant (1/(nM*h))")       # Table S5 Kon_Bil, DataSheet2.xlsx kon
    koff_bil <- fixed(932) ; label("UGT1A1-bilirubin dissociation rate constant (1/h)")          # Table S5 Koff_Bil, DataSheet2.xlsx koff
    kcat_bil <- fixed(3.96) ; label("UGT1A1 bilirubin glucuronidation catalytic rate constant (1/h)") # Table S5 Kcat_Bil, DataSheet2.xlsx kcat
    kdeg_bil_slow <- fixed(0.0126) ; label("Unconjugated bilirubin slow degradation rate constant (1/h)") # Table S5 Kdeg_Bil_slow, DataSheet2.xlsx kdeg_Bil_slow
    bil_ic <- fixed(500) ; label("Initial total bilirubin amount in hepatocytes (nmol)")         # DataSheet2.xlsx Bil_IC (adult baseline; 310 juvenile Fig. 3D, 647 Fig. S3)
    f_ibil0 <- fixed(0.85) ; label("Initial indirect bilirubin fraction of total baseline bilirubin (fraction)") # Methods p. 4 and DataSheet2.xlsx Rules R46/R77 (15% direct)
    krecycle_base <- fixed(5) ; label("Endosomal recycling and exocytosis rate constant; set to 0 to disable recycling (1/h)") # DataSheet2.xlsx krecycle_base; Figs. 7C and 8 (0 in Figs. 3-6)
    f_p <- fixed(0.05) ; label("Transport and uptake scaling factor for recycled LNPp (unitless)") # DataSheet2.xlsx f_p; Figs. 7C and 8

    # ========================================================================
    # 3. Body-weight scaling anchors and 280 g reference rat physiology
    #    (Methods 'Body weight scaling', Tables S1-S4, DataSheet2.xlsx).
    # ========================================================================
    bw_ref <- fixed(280) ; label("Reference rat body weight for physiological scaling (g)")      # Methods p. 4 and DataSheet2.xlsx Rule R47 (Shah and Betts 2012)
    e_wt_vol <- fixed(1) ; label("Body-weight scaling exponent for organ volumes (unitless)")    # Methods p. 4, V_new = V * (BW / 280)
    e_wt_flow <- fixed(0.75) ; label("Body-weight scaling exponent for plasma and lymph flows (unitless)") # Methods p. 4, Q_new = Q * (BW / 280)^0.75
    liver_mass_ref <- fixed(15.7) ; label("Reference 280 g rat liver mass for liver mRNA readout (g)") # DataSheet2.xlsx Rule R29 (15.7 * BW / 280)

    # Reference compartment volumes (L) at 280 g rat (DataSheet2.xlsx Parameters R52-R70)
    v_venous_ref <- fixed(9.06e-3) ; label("Reference venous plasma volume at 280 g (L)")        # DataSheet2.xlsx Vol_Venous_base
    v_venous_mac_ref <- fixed(1.812e-4) ; label("Reference venous macrophage volume at 280 g (L)") # DataSheet2.xlsx Vol_Venous_mac_base
    v_lung_vascular_ref <- fixed(2.31e-4) ; label("Reference lung vascular volume at 280 g (L)")      # DataSheet2.xlsx Vol_Lung_vascular_base
    v_lung_isf_ref <- fixed(2.63e-4) ; label("Reference lung interstitial volume at 280 g (L)")  # DataSheet2.xlsx Vol_Lung_interstitial_base
    v_lung_mac_ref <- fixed(2.84e-5) ; label("Reference lung macrophage volume at 280 g (L)")    # DataSheet2.xlsx Vol_Lung_mac_base
    v_arterial_ref <- fixed(2.265e-3) ; label("Reference arterial plasma volume at 280 g (L)")   # DataSheet2.xlsx Vol_Arterial_base
    v_arterial_mac_ref <- fixed(4.53e-5) ; label("Reference arterial macrophage volume at 280 g (L)") # DataSheet2.xlsx Vol_Arterial_mac_base
    v_po_vas_ref <- fixed(5.15e-4) ; label("Reference portal organs vascular volume at 280 g (L)") # DataSheet2.xlsx Vol_PO_vascular_base
    v_po_isf_ref <- fixed(2.094e-3) ; label("Reference portal organs interstitial volume at 280 g (L)") # DataSheet2.xlsx Vol_PO_interstitial_base
    v_po_mac_ref <- fixed(7.55e-4) ; label("Reference portal organs macrophage volume at 280 g (L)") # DataSheet2.xlsx Vol_PO_mac_base
    v_other_vascular_ref <- fixed(5.858e-3) ; label("Reference other organs vascular volume at 280 g (L)") # DataSheet2.xlsx Vol_OO_vascular_base
    v_other_interstitial_ref <- fixed(4.38e-2) ; label("Reference other organs interstitial volume at 280 g (L)") # DataSheet2.xlsx Vol_OO_interstitial_base
    v_oo_mac_ref <- fixed(4.61e-3) ; label("Reference other organs macrophage volume at 280 g (L)") # DataSheet2.xlsx Vol_OO_mac_base
    v_liver_vascular_ref <- fixed(1.34e-3) ; label("Reference liver vascular volume at 280 g (L)")    # DataSheet2.xlsx Vol_Liver_vascular_base
    v_liver_kupffer_ref <- fixed(1.07e-3) ; label("Reference liver Kupffer cell volume at 280 g (L)") # DataSheet2.xlsx Vol_Liver_Kupffer_base
    v_liver_isf_ref <- fixed(2.56e-3) ; label("Reference liver interstitial volume at 280 g (L)") # DataSheet2.xlsx Vol_Liver_interstitial_base
    v_liver_hep_ref <- fixed(8.025e-3) ; label("Reference liver hepatocyte volume at 280 g (L)") # DataSheet2.xlsx Vol_Liver_Hep_base
    v_lymph_node_ref <- fixed(1.15e-3) ; label("Reference lymph node fluid volume at 280 g (L)")         # DataSheet2.xlsx Vol_LN_base
    v_ln_mac_ref <- fixed(4.6e-5) ; label("Reference lymph node macrophage volume at 280 g (L)") # DataSheet2.xlsx Vol_LN_mac_base

    # Reference plasma and lymphatic flows (L/h) at 280 g rat (DataSheet2.xlsx Parameters R72-R80)
    q_lung_ref <- fixed(2.945) ; label("Reference lung plasma flow at 280 g (L/h)")              # DataSheet2.xlsx Q_Lung_base
    q_lymph_lung_ref <- fixed(5.89e-3) ; label("Reference lung lymphatic flow at 280 g (L/h)")         # DataSheet2.xlsx L_Lung_base
    q_po_ref <- fixed(0.7984) ; label("Reference portal organs plasma flow at 280 g (L/h)")      # DataSheet2.xlsx Q_PO_base
    l_po_ref <- fixed(1.5968e-3) ; label("Reference portal organs lymphatic flow at 280 g (L/h)") # DataSheet2.xlsx L_PO_base
    q_other_ref <- fixed(2.1089) ; label("Reference other organs plasma flow at 280 g (L/h)")       # DataSheet2.xlsx Q_OO_base
    q_lymph_other_ref <- fixed(4.2178e-3) ; label("Reference other organs lymphatic flow at 280 g (L/h)") # DataSheet2.xlsx L_OO_base
    q_liver_ref <- fixed(2.11e-2) ; label("Reference hepatic arterial plasma flow at 280 g (L/h)") # DataSheet2.xlsx Q_Liver_base
    q_lymph_liver_ref <- fixed(4.22e-5) ; label("Reference liver lymphatic flow at 280 g (L/h)")       # DataSheet2.xlsx L_Liver_base
    l_ln_ref <- fixed(1.15e-3) ; label("Reference lymph node outflow to venous blood at 280 g (L/h)") # DataSheet2.xlsx L_LN_base
  })

  model({
    # ========================================================================
    # 1. Body-weight scaling from the 280 g reference rat (DataSheet2.xlsx
    #    Rules R47-R75). WT is supplied in kg and converted to grams.
    # ========================================================================
    sf <- (WT * 1000) / bw_ref
    sf_vol <- sf^e_wt_vol
    sf_flow <- sf^e_wt_flow

    v_venous <- v_venous_ref * sf_vol
    v_venous_mac <- v_venous_mac_ref * sf_vol
    v_lung_vas <- v_lung_vascular_ref * sf_vol
    v_lung_isf <- v_lung_isf_ref * sf_vol
    v_lung_mac <- v_lung_mac_ref * sf_vol
    v_arterial <- v_arterial_ref * sf_vol
    v_arterial_mac <- v_arterial_mac_ref * sf_vol
    v_po_vas <- v_po_vas_ref * sf_vol
    v_po_isf <- v_po_isf_ref * sf_vol
    v_po_mac <- v_po_mac_ref * sf_vol
    v_oo_vas <- v_other_vascular_ref * sf_vol
    v_oo_isf <- v_other_interstitial_ref * sf_vol
    v_oo_mac <- v_oo_mac_ref * sf_vol
    v_liver_vas <- v_liver_vascular_ref * sf_vol
    v_liver_kupffer <- v_liver_kupffer_ref * sf_vol
    v_liver_isf <- v_liver_isf_ref * sf_vol
    v_liver_hep <- v_liver_hep_ref * sf_vol
    v_ln <- v_lymph_node_ref * sf_vol
    v_ln_mac <- v_ln_mac_ref * sf_vol

    q_lung <- q_lung_ref * sf_flow
    l_lung <- q_lymph_lung_ref * sf_flow
    q_po <- q_po_ref * sf_flow
    l_po <- l_po_ref * sf_flow
    q_oo <- q_other_ref * sf_flow
    l_oo <- q_lymph_other_ref * sf_flow
    q_liver <- q_liver_ref * sf_flow
    l_liver <- q_lymph_liver_ref * sf_flow
    l_ln <- l_ln_ref * sf_flow

    # ========================================================================
    # 2. Derived transport, uptake, and recycling rates (DataSheet2.xlsx
    #    Rules R97-R100, R111-R114, R116-R117, R126).
    # ========================================================================
    jinp <- jin * f_p
    kupp <- kup * f_p
    krecycle <- krecycle_base
    krecycle_endo <- krecycle_base

    # ========================================================================
    # 3. Sub-compartment concentrations (nmol/L = nM).
    # ========================================================================
    c_lnp_venous <- lnp_venous / v_venous
    c_lnp_lung_vas <- lnp_lung_vas / v_lung_vas
    c_lnp_lung_isf <- lnp_lung_isf / v_lung_isf
    c_lnp_arterial <- lnp_arterial / v_arterial
    c_lnp_po_vas <- lnp_po_vas / v_po_vas
    c_lnp_po_isf <- lnp_po_isf / v_po_isf
    c_lnp_liver_vas <- lnp_liver_vas / v_liver_vas
    c_lnp_liver_isf <- lnp_liver_isf / v_liver_isf
    c_lnp_oo_vas <- lnp_oo_vas / v_oo_vas
    c_lnp_oo_isf <- lnp_oo_isf / v_oo_isf
    c_lnp_ln <- lnp_ln / v_ln

    c_lnpp_venous <- lnpp_venous / v_venous
    c_lnpp_lung_vas <- lnpp_lung_vas / v_lung_vas
    c_lnpp_lung_isf <- lnpp_lung_isf / v_lung_isf
    c_lnpp_arterial <- lnpp_arterial / v_arterial
    c_lnpp_po_vas <- lnpp_po_vas / v_po_vas
    c_lnpp_po_isf <- lnpp_po_isf / v_po_isf
    c_lnpp_liver_vas <- lnpp_liver_vas / v_liver_vas
    c_lnpp_liver_isf <- lnpp_liver_isf / v_liver_isf
    c_lnpp_oo_vas <- lnpp_oo_vas / v_oo_vas
    c_lnpp_oo_isf <- lnpp_oo_isf / v_oo_isf
    c_lnpp_ln <- lnpp_ln / v_ln

    c_ugt_hep <- ugt_hep / v_liver_hep
    c_bil <- bil / v_liver_hep
    c_bil_mg <- bil_mg / v_liver_hep

    # ========================================================================
    # 4. Reaction fluxes (nmol/h), matching DataSheet2.xlsx Reactions 1-147.
    # ========================================================================
    # Intact LNP cellular uptake and transvascular transport (R1-R11)
    r1 <- kup * v_venous_mac * c_lnp_venous
    r2 <- jin * c_lnp_lung_vas
    r3 <- kup * v_lung_mac * c_lnp_lung_isf
    r4 <- kup * v_arterial_mac * c_lnp_arterial
    r5 <- jin * c_lnp_po_vas
    r6 <- kup * v_po_mac * c_lnp_po_isf
    r7 <- jin * c_lnp_liver_vas
    r8 <- kup * v_liver_kupffer * c_lnp_liver_vas
    r9 <- kup * v_liver_hep * c_lnp_liver_isf
    r10 <- jin * c_lnp_oo_vas
    r11 <- kup * v_oo_mac * c_lnp_oo_isf

    # Intact LNP vascular convective and lymphatic flows (R12-R25)
    r12 <- q_lung * c_lnp_venous
    r13 <- l_lung * (1 - sigma_i) * c_lnp_lung_isf
    r14 <- (q_lung - l_lung) * c_lnp_lung_vas
    r15 <- q_po * c_lnp_arterial
    r16 <- l_po * (1 - sigma_i) * c_lnp_po_isf
    r17 <- q_liver * c_lnp_arterial
    r18 <- l_liver * (1 - sigma_i) * c_lnp_liver_isf
    r19 <- (q_po - l_po) * c_lnp_po_vas
    r20 <- (q_liver - l_liver + q_po - l_po) * c_lnp_liver_vas
    r21 <- q_oo * c_lnp_arterial
    r22 <- l_oo * (1 - sigma_i) * c_lnp_oo_isf
    r23 <- (q_oo - l_oo) * c_lnp_oo_vas
    r24 <- kup * v_ln_mac * c_lnp_ln
    r25 <- l_ln * c_lnp_ln

    # Intact LNP endosomal mRNA escape (R26-R33)
    r26 <- kescape * lnp_venous_mac
    r27 <- kescape * lnp_lung_mac
    r28 <- kescape * lnp_arterial_mac
    r29 <- kescape * lnp_po_mac
    r30 <- kescape * lnp_oo_mac
    r31 <- kescape * lnp_liver_hep
    r32 <- kescape * lnp_liver_kupffer
    r33 <- kescape * lnp_ln_mac

    # Intact LNP endosomal degradation (R34-R40, R47)
    r34 <- kdeg_endo * lnp_venous_mac
    r35 <- kdeg_endo * lnp_lung_mac
    r36 <- kdeg_endo * lnp_arterial_mac
    r37 <- kdeg_endo * lnp_po_mac
    r38 <- kdeg_endo * lnp_oo_mac
    r39 <- kdeg_endo * lnp_liver_hep
    r40 <- kdeg_endo * lnp_ln_mac
    r47 <- kdeg_endo * lnp_liver_kupffer

    # Escaped cytosolic mRNA degradation (R41-R46, R48-R49)
    r41 <- kdeg_mrna_hep * mrna_venous
    r42 <- kdeg_mrna_other * mrna_lung
    r43 <- kdeg_mrna_other * mrna_arterial
    r44 <- kdeg_mrna_other * mrna_po
    r45 <- kdeg_mrna_other * mrna_oo
    r46 <- kdeg_mrna_hep * mrna_hep
    r48 <- kdeg_mrna_other * mrna_kupffer
    r49 <- kdeg_mrna_other * mrna_ln

    # mRNA translation to UGT1A1 protein (R50-R57)
    r50 <- ktranslate * mrna_venous
    r51 <- ktranslate * mrna_lung
    r52 <- ktranslate * mrna_arterial
    r53 <- ktranslate * mrna_po
    r54 <- ktranslate * mrna_oo
    r55 <- ktranslate * mrna_kupffer
    r56 <- ktranslate * mrna_hep
    r57 <- ktranslate * mrna_ln

    # UGT1A1 protein degradation (R58-R65)
    r58 <- kdeg_ugt * ugt_venous
    r59 <- kdeg_ugt * ugt_lung
    r60 <- kdeg_ugt * ugt_arterial
    r61 <- kdeg_ugt * ugt_po
    r62 <- kdeg_ugt * ugt_oo
    r63 <- kdeg_ugt * ugt_hep
    r64 <- kdeg_ugt * ugt_kupffer
    r65 <- kdeg_ugt * ugt_ln

    # Hepatocyte bilirubin synthesis, glucuronidation, and clearance (R66-R75)
    r66 <- kon_bil * c_bil * c_ugt_hep * v_liver_hep - koff_bil * ugt_bil
    r67 <- kcat_bil * ugt_bil
    r68 <- kon_bil * c_bil_mg * c_ugt_hep * v_liver_hep - koff_bil * ugt_bil_mg
    r69 <- kcat_bil * ugt_bil_mg
    r70 <- kdeg_bil_slow * bil
    r71 <- kdeg_bil_fast * bil_mg
    r72 <- kdeg_bil_fast * bil_dg
    r73 <- ksyn_bil
    r74 <- kdeg_ugt * ugt_bil
    r75 <- kdeg_ugt * ugt_bil_mg

    # Recycled LNPp re-uptake, escape, transport, and degradation (R76-R147)
    r76 <- krecycle_endo * lnp_liver_hep
    r77 <- kupp * v_liver_hep * c_lnpp_liver_isf
    r78 <- kescape * lnpp_hep
    r80 <- kupp * v_ln_mac * c_lnpp_ln
    r81 <- kescape * lnpp_ln_mac
    r83 <- kupp * v_venous_mac * c_lnpp_venous
    r84 <- kescape * lnpp_venous_mac
    r86 <- kupp * v_lung_mac * c_lnpp_lung_isf
    r87 <- kescape * lnpp_lung_mac
    r89 <- kupp * v_arterial_mac * c_lnpp_arterial
    r90 <- kescape * lnpp_arterial_mac
    r92 <- kupp * v_po_mac * c_lnpp_po_isf
    r93 <- kescape * lnpp_po_mac
    r95 <- kupp * v_oo_mac * c_lnpp_oo_isf
    r96 <- kescape * lnpp_oo_mac
    r97 <- l_liver * (1 - sigma_i) * c_lnpp_liver_isf
    r98 <- l_ln * c_lnpp_ln
    r99 <- q_lung * c_lnpp_venous
    r100 <- jinp * c_lnpp_lung_vas
    r101 <- (q_lung - l_lung) * c_lnpp_lung_vas
    r102 <- kdeg_lnpp_sys * lnpp_venous
    r103 <- q_po * c_lnpp_arterial
    r104 <- (q_po - l_po) * c_lnpp_po_vas
    r105 <- jinp * c_lnpp_liver_vas
    r106 <- kupp * v_liver_kupffer * c_lnpp_liver_vas
    r107 <- kescape * lnpp_liver_kupffer
    r109 <- (q_liver - l_liver + q_po - l_po) * c_lnpp_liver_vas
    r110 <- q_liver * c_lnpp_arterial
    r111 <- jinp * c_lnpp_oo_vas
    r112 <- q_oo * c_lnpp_arterial
    r113 <- (q_oo - l_oo) * c_lnpp_oo_vas
    r114 <- l_po * (1 - sigma_i) * c_lnpp_po_isf
    r115 <- l_oo * (1 - sigma_i) * c_lnpp_oo_isf
    r116 <- l_lung * (1 - sigma_i) * c_lnpp_lung_isf
    r117 <- jinp * c_lnpp_po_vas
    r118 <- kdeg_endop * lnpp_hep
    r119 <- kdeg_endop * lnpp_venous_mac
    r120 <- kdeg_endop * lnpp_lung_mac
    r121 <- kdeg_endop * lnpp_arterial_mac
    r122 <- kdeg_endop * lnpp_oo_mac
    r123 <- kdeg_endop * lnpp_po_mac
    r124 <- kdeg_endop * lnpp_liver_kupffer
    r125 <- kdeg_endop * lnpp_ln_mac
    r126 <- kdeg_lnpp_sys * lnpp_lung_vas
    r127 <- kdeg_lnpp_sys * lnpp_arterial
    r128 <- kdeg_lnpp_sys * lnpp_po_vas
    r129 <- kdeg_lnpp_sys * lnpp_liver_vas
    r130 <- kdeg_lnpp_sys * lnpp_oo_vas
    r131 <- kdeg_lnpp_sys * lnpp_ln
    r132 <- krecycle * lnpp_endo_hep
    r134 <- krecycle_endo * lnp_liver_kupffer
    r135 <- krecycle * lnpp_endo_kupffer
    r136 <- krecycle_endo * lnp_venous_mac
    r137 <- krecycle * lnpp_endo_venous
    r138 <- krecycle_endo * lnp_lung_mac
    r139 <- krecycle * lnpp_endo_lung
    r140 <- krecycle_endo * lnp_arterial_mac
    r141 <- krecycle * lnpp_endo_arterial
    r142 <- krecycle_endo * lnp_po_mac
    r143 <- krecycle * lnpp_endo_po
    r144 <- krecycle_endo * lnp_oo_mac
    r145 <- krecycle * lnpp_endo_oo
    r146 <- krecycle_endo * lnp_ln_mac
    r147 <- krecycle * lnpp_endo_ln

    # ========================================================================
    # 5. ODE system (DataSheet2.xlsx Sheet 'Equations', all 69 ODEs).
    # ========================================================================
    # Venous blood
    d/dt(lnp_venous) <- -r1 - r12 + r20 + r23 + r25
    d/dt(lnpp_venous) <- -r83 + r98 - r99 + r109 + r113 - r102 + r137
    d/dt(lnp_venous_mac) <- r1 - r26 - r34 - r136
    d/dt(mrna_venous) <- r26 - r41 + r84
    d/dt(ugt_venous) <- r50 - r58
    d/dt(lnpp_venous_mac) <- r83 - r84 - r119
    d/dt(lnpp_endo_venous) <- r136 - r137

    # Lung
    d/dt(lnp_lung_vas) <- -r2 + r12 - r14
    d/dt(lnpp_lung_vas) <- r99 - r100 - r101 - r126
    d/dt(lnp_lung_isf) <- r2 - r3 - r13
    d/dt(lnpp_lung_isf) <- -r86 + r100 - r116 + r139
    d/dt(lnp_lung_mac) <- r3 - r27 - r35 - r138
    d/dt(mrna_lung) <- r27 - r42 + r87
    d/dt(ugt_lung) <- r51 - r59
    d/dt(lnpp_lung_mac) <- r86 - r87 - r120
    d/dt(lnpp_endo_lung) <- r138 - r139

    # Arterial blood
    d/dt(lnp_arterial) <- -r4 + r14 - r15 - r17 - r21
    d/dt(lnpp_arterial) <- -r89 + r101 - r103 - r110 - r112 - r127 + r141
    d/dt(lnp_arterial_mac) <- r4 - r28 - r36 - r140
    d/dt(mrna_arterial) <- r28 - r43 + r90
    d/dt(ugt_arterial) <- r52 - r60
    d/dt(lnpp_arterial_mac) <- r89 - r90 - r121
    d/dt(lnpp_endo_arterial) <- r140 - r141

    # Portal organs
    d/dt(lnp_po_vas) <- -r5 + r15 - r19
    d/dt(lnpp_po_vas) <- r103 - r104 - r117 - r128
    d/dt(lnp_po_isf) <- r5 - r6 - r16
    d/dt(lnpp_po_isf) <- -r92 - r114 + r117 + r143
    d/dt(lnp_po_mac) <- r6 - r29 - r37 - r142
    d/dt(mrna_po) <- r29 - r44 + r93
    d/dt(ugt_po) <- r53 - r61
    d/dt(lnpp_po_mac) <- r92 - r93 - r123
    d/dt(lnpp_endo_po) <- r142 - r143

    # Liver (vascular, Kupffer cells, interstitium, hepatocytes, bilirubin)
    d/dt(lnp_liver_vas) <- -r7 - r8 + r17 + r19 - r20
    d/dt(lnpp_liver_vas) <- r104 - r105 - r106 - r109 + r110 - r129 + r135
    d/dt(lnp_liver_kupffer) <- r8 - r32 - r47 - r134
    d/dt(mrna_kupffer) <- r32 - r48 + r107
    d/dt(ugt_kupffer) <- r55 - r64
    d/dt(lnpp_liver_kupffer) <- r106 - r107 - r124
    d/dt(lnpp_endo_kupffer) <- r134 - r135

    d/dt(lnp_liver_isf) <- r7 - r9 - r18
    d/dt(lnpp_liver_isf) <- -r77 - r97 + r105 + r132
    d/dt(lnp_liver_hep) <- r9 - r31 - r39 - r76
    d/dt(mrna_hep) <- r31 - r46 + r78
    d/dt(ugt_hep) <- r56 - r63 - r66 + r67 - r68 + r69
    d/dt(bil) <- -r66 - r70 + r73 + r74
    d/dt(ugt_bil) <- r66 - r67 - r74
    d/dt(bil_mg) <- r67 - r68 - r71 + r75
    d/dt(ugt_bil_mg) <- r68 - r69 - r75
    d/dt(bil_dg) <- r69 - r72
    d/dt(lnpp_hep) <- r77 - r78 - r118
    d/dt(lnpp_endo_hep) <- r76 - r132

    # Other organs
    d/dt(lnp_oo_vas) <- -r10 + r21 - r23
    d/dt(lnpp_oo_vas) <- -r111 + r112 - r113 - r130
    d/dt(lnp_oo_isf) <- r10 - r11 - r22
    d/dt(lnpp_oo_isf) <- -r95 + r111 - r115 + r145
    d/dt(lnp_oo_mac) <- r11 - r30 - r38 - r144
    d/dt(mrna_oo) <- r30 - r45 + r96
    d/dt(ugt_oo) <- r54 - r62
    d/dt(lnpp_oo_mac) <- r95 - r96 - r122
    d/dt(lnpp_endo_oo) <- r144 - r145

    # Lymph node
    d/dt(lnp_ln) <- r13 + r16 + r18 + r22 - r24 - r25
    d/dt(lnpp_ln) <- -r80 + r97 - r98 + r114 + r115 + r116 - r131 + r147
    d/dt(lnp_ln_mac) <- r24 - r33 - r40 - r146
    d/dt(mrna_ln) <- r33 - r49 + r81
    d/dt(ugt_ln) <- r57 - r65
    d/dt(lnpp_ln_mac) <- r80 - r81 - r125
    d/dt(lnpp_endo_ln) <- r146 - r147

    # Initial bilirubin split: 85% indirect (bil), 15% direct (bil_mg)
    bil(0) <- bil_ic * f_ibil0
    bil_mg(0) <- bil_ic * (1 - f_ibil0)

    # ========================================================================
    # 6. Readout observables (DataSheet2.xlsx Rules R29, R30, R44, R45,
    #    R76, R78, R115, R118) and cumulative AUC integrators (R69, R70).
    # ========================================================================
    totalHepUgt <- ugt_hep + ugt_bil + ugt_bil_mg
    totalHepMrna <- lnp_liver_hep + mrna_hep + lnpp_hep
    d/dt(ugt_auc) <- totalHepUgt
    d/dt(mrna_auc) <- totalHepMrna

    # Venous plasma total LNP-mRNA concentration (nmol/L = nM)
    Cc <- c_lnp_venous + c_lnpp_venous

    # Published figure readouts (exact DataSheet2.xlsx algebraic rules)
    plasmaMrna <- lnp_venous + lnp_venous_mac + mrna_venous + lnpp_venous + lnpp_venous_mac
    totalLiverMrna <- (
      lnp_liver_vas + lnp_liver_kupffer + mrna_kupffer +
        lnp_liver_isf + lnp_liver_hep + mrna_hep + lnpp_endo_hep
    ) / (liver_mass_ref * sf)
    totalUgt <- totalHepUgt + ugt_kupffer
    totalBil <- bil + ugt_bil + bil_mg + ugt_bil_mg + bil_dg
    totalIbil <- bil + ugt_bil
    totalDbil <- totalBil - totalIbil
  })
}
