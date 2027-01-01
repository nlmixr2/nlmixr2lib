Kletting_2019_lu177psmaIT_pbpkpd <- function() {
  description <- paste(
    "PBPK/PD (whole-body, SAAM II / PopKinetics). Physiologically based",
    "pharmacokinetic / pharmacodynamic model of the PSMA-targeting",
    "radioligand [177Lu]Lu-PSMA I&T in men with metastatic",
    "castration-resistant prostate cancer, built to predict the",
    "PSMA-positive tumour volume 6 weeks after therapy from a",
    "pretherapeutic 68Ga-PSMA PET/CT. The PBPK layer carries labelled and",
    "unlabelled peptide in two parallel circulations with identical",
    "physiology, coupled by competition for the same finite pool of PSMA",
    "binding sites and by physical decay, which converts a labelled molecule",
    "into an unlabelled one in place. Nine PSMA-positive regions (two",
    "delineated tumour lesions, a lumped tumour remainder, the salivary and",
    "lacrimal glands, liver, spleen, GI tract plus pancreas, prostate and",
    "kidneys) carry vascular, interstitial, receptor-bound and internalised",
    "sub-compartments; the kidneys add glomerular filtration, tubular",
    "excretion and an unspecific proximal-tubular-cell pool, with an",
    "age-dependent renal serum flow. The PD layer lets each tumour grow",
    "exponentially from the PET/CT date (bone and soft-tissue net growth",
    "rates) and shrink by the linear-quadratic surviving fraction",
    "exp(-alpha * BED), where the biologically effective dose is",
    "accumulated from the self-dose rate with the Lea-Catcheside factor;",
    "the shrinking volume feeds back on the tumour sub-volumes, perfusion",
    "and binding-site number. The shipped values are the population means",
    "of the leave-one-out jackknife populations of the 12 PSA-positive",
    "patients, with the population SDs encoded as log-normal IIV. Amounts",
    "are nmol, time is minutes from the pretherapeutic PET/CT, and doses",
    "are in Gy.",
    sep = " "
  )
  reference <- paste(
    "Kletting P, Thieme A, Eberhardt N, Rinscheid A, D'Alessandria C,",
    "Allmann J, Wester HJ, Tauber R, Beer AJ, Glatting G, Eiber M. Modeling",
    "and Predicting Tumor Response in Radioligand Therapy. J Nucl Med.",
    "2019;60(1):65-70. doi:10.2967/jnumed.118.210377. The filtration",
    "fraction and the per-patient measurements used in the validation",
    "article are from the companion analysis of the same 13 patients:",
    "Begum NJ, Thieme A, Eberhardt N, Tauber R, D'Alessandria C, Beer AJ,",
    "Glatting G, Eiber M, Kletting P. The Effect of Total Tumor Volume on",
    "the Biologically Effective Dose to Tumor and Kidneys for 177Lu-Labeled",
    "PSMA Peptides. J Nucl Med. 2018;59(6):929-933.",
    "doi:10.2967/jnumed.117.203505.",
    sep = " "
  )
  vignette <- "Kletting_2019_lu177psmaIT_pbpkpd"
  dosing <- c("pven_lab", "pven_unl")
  units <- list(time = "min", dosing = "nmol", concentration = "nmol/L")

  paper_specific_compartment_pattern <- "^(pv|pint|rp|pintern|pintra|part|pven|pprp|urine|cleared|absdose|repair|lqint)_"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales ten ICRP Reference Man organ volumes, each written in",
        "Supplemental Table A1 as coefficient * BW/71, and sets the",
        "rest-of-body volume V_REST = V_BW - sum of organ volumes (1 mL = 1 g).",
        "Listed as measured; per-patient values are not published."
      ),
      source_name = "BW"
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as the fraction H = HCT/100 (Supplemental Table A1 carries H",
        "as unity). Sets the total serum volume V_P = 2.8*(1-H)*BSA and hence",
        "the total serum flow and every vascular sub-volume, the renal serum",
        "flow F_K = f_K*V_K,total*(1-H), and v_TU,v = 0.05*(1-H), f_PRO =",
        "0.18*(1-H), V_PRO,v = 0.004*(1-H)*V_PRO,total and V_SAL,v =",
        "0.03*(1-H)*V_SAL,total. Listed as measured; per-patient values are",
        "not published. Units: volume fraction x 100."
      ),
      source_name = "H"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sets the total serum volume V_P = 2.8*(1-H)*BSA. Cohort 2.0 +/- 0.12",
        "m^2 (Methods); per-patient values in Begum 2018 Supplemental Table",
        "B1. Used directly rather than recomputed with the Du Bois formula",
        "that Supplemental Table A1 also lists, because body height and",
        "weight are not published."
      ),
      source_name = "BSA"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sets the age-dependent renal serum flow density f_K = f_K,C -",
        "0.026*Age (mL/min/g) of Supplemental Table A1. Cohort 70 +/- 6",
        "years (Methods); per-patient values in Begum 2018 Supplemental",
        "Table B1."
      ),
      source_name = "Age"
    ),
    ORGVOL_KIDNEY = list(
      description = "Measured total kidney volume",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "CT-measured, left plus right kidney (Supplemental Table A1,",
        "V_K,total). Split into vascular (5.5 percent), interstitial (15",
        "percent) and intracellular-tubular (two thirds of the remainder)",
        "sub-volumes; also sets the renal serum flow and the kidney",
        "self-dose factor S_K<-K = 4.82e-6*0.299/V_K,total (Supplemental",
        "Table A2). Per-patient values in Begum 2018 Supplemental Table B1",
        "(233-400 mL)."
      ),
      source_name = "V_K,total"
    ),
    ORGVOL_SALGLAND = list(
      description = "Measured total volume of the parotid, submandibular and lacrimal glands",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sum of the CT-measured parotid, submandibular and lacrimal gland",
        "volumes (V_SAL,total + V_SUB,total + V_LAC,total of Supplemental",
        "Table A1). The source carries the three glands as separate",
        "compartments, but every one of their volumes, flows,",
        "permeability-surface products and binding sites is the same",
        "multiple of the gland volume with the same release and",
        "internalisation rates, so the three behave identically per unit",
        "volume and are lumped exactly into one compartment. Parotid and",
        "submandibular volumes per patient are in Begum 2018 Supplemental",
        "Table B1; lacrimal volumes are not published."
      ),
      source_name = "V_SAL,total + V_SUB,total + V_LAC,total"
    ),
    ORGVOL_LIVER = list(
      description = "Measured total liver volume",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "CT-measured (Supplemental Table A1, V_L,total); per-patient values",
        "are not published."
      ),
      source_name = "V_L,total"
    ),
    ORGVOL_SPLEEN = list(
      description = "Measured total spleen volume",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "CT-measured (Supplemental Table A1, V_S,total); per-patient values",
        "are not published."
      ),
      source_name = "V_S,total"
    ),
    ORGVOL_TUMOR1 = list(
      description = "Measured volume of explicitly modelled tumour lesion 1 at the pretherapeutic PET/CT",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "V_TU,total,0 of Eq. 1: PET/CT volume of the lesion at time zero",
        "(20-50 percent SUVmax isocontour matched to CT). The model grows",
        "and shrinks it from there. Table 1 'Before therapy' (0.33-81 mL)."
      ),
      source_name = "V_TU,total,0 (tumour 1)"
    ),
    ORGVOL_TUMOR2 = list(
      description = "Measured volume of explicitly modelled tumour lesion 2 at the pretherapeutic PET/CT",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "V_TU,total,0 of Eq. 1 for the second lesion; Table 1 'Before",
        "therapy' (1.2-92 mL)."
      ),
      source_name = "V_TU,total,0 (tumour 2)"
    ),
    ORGVOL_TUMORREST = list(
      description = "Volume of the lumped remaining-tumour-lesion compartment at the pretherapeutic PET/CT",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "V_TU,Rest,total,0 = x_v * V_VOI,TU,Rest (Supplemental Table A1):",
        "the PET/CT volume of all other lesions summed slice by slice (15-20",
        "percent SUVmax threshold) times the per-patient ratio x_v between",
        "actual and PET volume derived from lesions 1 and 2 (Supplement B,",
        "Eq. B.3: 0.34-0.72). Supply the product. The PET volumes are in",
        "Begum 2018 Supplemental Table B1."
      ),
      source_name = "x_v * V_VOI,TU,Rest"
    )
  )

  paper_specific_parameters <- c(
    "kps_salgland",
    "krepair_kidney",
    "krepair_tumor",
    "lrdens_kidney",
    "lrdens_tumor1",
    "lrdens_tumor2",
    "rfrac_gi",
    "rfrac_liver",
    "rfrac_prostate",
    "rfrac_spleen",
    "rfrac_tumorrest",
    "f_filtration",
    "ratio_sieving_ligand_edta",
    "kbind_serum_protein",
    "f_excreted_filtered"
  )

  compartmentData <- list(
    pv_tumor1_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_tumor2_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_tumorrest_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_salgland_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_liver_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_spleen_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_gi_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_prostate_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_kidney_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_muscle_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_lungs_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_bone_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_redmarrow_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_skin_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_adipose_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_heart_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_rest_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pv_brain_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pint_tumor1_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tumor", verified = TRUE),
    pint_tumor2_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tumor", verified = TRUE),
    pint_tumorrest_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tumor", verified = TRUE),
    pint_salgland_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_liver_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_spleen_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_gi_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_prostate_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_kidney_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_muscle_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_lungs_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_bone_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_redmarrow_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_skin_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_adipose_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_heart_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_rest_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_tumor1_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tumor", verified = TRUE),
    pintern_tumor1_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tumor", verified = TRUE),
    rp_tumor2_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tumor", verified = TRUE),
    pintern_tumor2_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tumor", verified = TRUE),
    rp_tumorrest_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tumor", verified = TRUE),
    pintern_tumorrest_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tumor", verified = TRUE),
    rp_salgland_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_salgland_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_liver_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_liver_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_spleen_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_spleen_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_gi_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_gi_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_prostate_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_prostate_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_kidney_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_kidney_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    pintra_kidney_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "tissue", verified = TRUE),
    part_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pven_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    pprp_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "serum", verified = TRUE),
    urine_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "urine", verified = TRUE),
    cleared_lab = list(analyte = "[177Lu]Lu-PSMA I&T", units = "nmol", specimen = "not applicable", verified = TRUE),
    pv_tumor1_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_tumor2_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_tumorrest_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_salgland_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_liver_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_spleen_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_gi_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_prostate_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_kidney_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_muscle_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_lungs_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_bone_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_redmarrow_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_skin_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_adipose_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_heart_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_rest_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pv_brain_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pint_tumor1_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tumor", verified = TRUE),
    pint_tumor2_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tumor", verified = TRUE),
    pint_tumorrest_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tumor", verified = TRUE),
    pint_salgland_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_liver_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_spleen_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_gi_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_prostate_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_kidney_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_muscle_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_lungs_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_bone_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_redmarrow_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_skin_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_adipose_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_heart_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pint_rest_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_tumor1_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tumor", verified = TRUE),
    pintern_tumor1_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tumor", verified = TRUE),
    rp_tumor2_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tumor", verified = TRUE),
    pintern_tumor2_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tumor", verified = TRUE),
    rp_tumorrest_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tumor", verified = TRUE),
    pintern_tumorrest_unl = list(
      analyte = "PSMA I&T (unlabelled)",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    rp_salgland_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_salgland_unl = list(
      analyte = "PSMA I&T (unlabelled)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    rp_liver_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_liver_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_spleen_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_spleen_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_gi_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_gi_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    rp_prostate_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_prostate_unl = list(
      analyte = "PSMA I&T (unlabelled)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    rp_kidney_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pintern_kidney_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    pintra_kidney_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "tissue", verified = TRUE),
    part_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pven_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    pprp_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "serum", verified = TRUE),
    urine_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "urine", verified = TRUE),
    cleared_unl = list(analyte = "PSMA I&T (unlabelled)", units = "nmol", specimen = "not applicable", verified = TRUE),
    absdose_tumor1 = list(
      analyte = "absorbed dose from [177Lu]Lu-PSMA I&T",
      units = "Gy",
      specimen = "tumor",
      verified = TRUE
    ),
    repair_tumor1 = list(
      analyte = "repair-weighted absorbed dose (Lea-Catcheside inner integral)",
      units = "Gy",
      specimen = "tumor",
      verified = TRUE
    ),
    lqint_tumor1 = list(
      analyte = "Lea-Catcheside double integral",
      units = "Gy^2",
      specimen = "tumor",
      verified = TRUE
    ),
    absdose_tumor2 = list(
      analyte = "absorbed dose from [177Lu]Lu-PSMA I&T",
      units = "Gy",
      specimen = "tumor",
      verified = TRUE
    ),
    repair_tumor2 = list(
      analyte = "repair-weighted absorbed dose (Lea-Catcheside inner integral)",
      units = "Gy",
      specimen = "tumor",
      verified = TRUE
    ),
    lqint_tumor2 = list(
      analyte = "Lea-Catcheside double integral",
      units = "Gy^2",
      specimen = "tumor",
      verified = TRUE
    ),
    absdose_tumorrest = list(
      analyte = "absorbed dose from [177Lu]Lu-PSMA I&T",
      units = "Gy",
      specimen = "tumor",
      verified = TRUE
    ),
    repair_tumorrest = list(
      analyte = "repair-weighted absorbed dose (Lea-Catcheside inner integral)",
      units = "Gy",
      specimen = "tumor",
      verified = TRUE
    ),
    lqint_tumorrest = list(
      analyte = "Lea-Catcheside double integral",
      units = "Gy^2",
      specimen = "tumor",
      verified = TRUE
    ),
    absdose_kidney = list(
      analyte = "absorbed dose from [177Lu]Lu-PSMA I&T",
      units = "Gy",
      specimen = "tissue",
      verified = TRUE
    ),
    repair_kidney = list(
      analyte = "repair-weighted absorbed dose (Lea-Catcheside inner integral)",
      units = "Gy",
      specimen = "tissue",
      verified = TRUE
    ),
    lqint_kidney = list(
      analyte = "Lea-Catcheside double integral",
      units = "Gy^2",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 13,
    n_studies = 1,
    age_range = "70 +/- 6 years (mean +/- SD)",
    sex_female_pct = 0,
    disease_state = paste(
      "metastatic castration-resistant prostate cancer, first cycle of",
      "177Lu-PSMA I&T radioligand therapy; 12 PSA-positive patients form the",
      "final population (patient 7, PSA-negative, was excluded after the",
      "jackknife showed it shifted the population values)"
    ),
    dose_range = paste(
      "therapy: 91.0 +/- 5.0 nmol PSMA I&T labelled with 7.3 +/- 0.3 GBq",
      "177Lu, 20 min intravenous infusion; pretherapeutic PET/CT: 1.6 +/- 0.3",
      "nmol PSMA-HBED-CC with 115 +/- 16 MBq 68Ga, bolus, 8-63 days before",
      "therapy"
    ),
    regions = "Germany (Klinikum rechts der Isar, Technische Universitaet Muenchen)",
    notes = paste(
      "Body surface area 2.0 +/- 0.12 m^2. 26 analysed lesions (20 bone, 6",
      "soft tissue: lymph node, liver, lung), two per patient except patient",
      "10 (Table 1). Data: pretherapeutic PET/CT activity concentrations of",
      "kidneys and two lesions, planar whole-body scintigraphy at 3-5 time",
      "points to 7 days (Supplemental Table B1), and PET/CT tumour volumes",
      "before and 38-42 days after therapy.",
      sep = " "
    )
  )

  ini({
    # ---- Binding, internalisation, protein binding, decay (Supplemental Table A1) ----
    kon        <- fixed(0.046)    ; label("Association rate onto PSMA (L/nmol/min)")           # Supplemental Table A1, k_on = 0.046 l/nmol/min
    kd         <- fixed(1)        ; label("PSMA dissociation constant (nmol/L)")               # Supplemental Table A1, K_D = 1 nmol/l; k_off = K_D * k_on
    kint       <- fixed(0.001)    ; label("Internalisation rate, all PSMA-positive regions (1/min)") # Supplemental Table A1, lambda_TU,int = 0.001 /min; every other organ set equal to it
    kbind_serum_protein        <- fixed(4.7e-4)   ; label("Binding rate of peptide to serum protein (1/min)")  # Supplemental Table A1, k_PR = 4.7e-4 /min
    kdecay_physical <- fixed(7.15e-5)  ; label("Physical decay rate of the label, 177Lu (1/min)")   # Supplemental Table A1, lambda_phy = 7.15e-5 (177Lu) / 1.03e-2 (68Ga) /min

    # ---- Fitted PK parameters: jackknife population means (Supplemental Table C1) ----
    lrdens_kidney  <- log(16)     ; label("PSMA binding-site density, kidneys (nmol/L)")          # Supplemental Table C1, [R_K,0] = 16 +/- 4.3 nmol/l
    lrdens_tumor1  <- log(45)     ; label("PSMA binding-site density, tumour lesion 1 (nmol/L)")  # Supplemental Table C1, [R_TU,0] = 45 +/- 28 nmol/l
    lrdens_tumor2  <- log(45)     ; label("PSMA binding-site density, tumour lesion 2 (nmol/L)")  # Supplemental Table C1, [R_TU,0] = 45 +/- 28 nmol/l
    lkrel_kidney   <- log(2.2e-4) ; label("Release rate, kidneys and PSMA-positive normal tissue (1/min)") # Supplemental Table C1, lambda_K,release = 2.2e-4 +/- 6.0e-5 /min
    lkrel_tumor1   <- log(1.4e-4) ; label("Release rate, tumour lesion 1 (1/min)")               # Supplemental Table C1, lambda_TU,release = 1.4e-4 +/- 6.0e-5 /min
    lkrel_tumor2   <- log(1.4e-4) ; label("Release rate, tumour lesion 2 (1/min)")               # Supplemental Table C1, lambda_TU,release = 1.4e-4 +/- 6.0e-5 /min
    lq_tumor1_density    <- log(0.14) ; label("Serum flow density, tumour lesion 1 (mL/min/g)")      # Supplemental Table C1, f_TU,0 = 0.14 +/- 0.12 ml/min/g
    lq_tumor2_density    <- log(0.14) ; label("Serum flow density, tumour lesion 2 (mL/min/g)")      # Supplemental Table C1, f_TU,0 = 0.14 +/- 0.12 ml/min/g
    lq_tumor_rest_density <- log(0.06) ; label("Serum flow density, tumour remainder (mL/min/g)")     # Supplemental Table C1, f_TU,Rest = 0.06 +/- 0.034 ml/min/g
    lq_kidney_density    <- log(4.0)  ; label("Age-independent kidney blood flow density f_K,C (mL/min/g)") # Supplemental Table C1, f_K,C = 4.0 +/- 0.39 ml/min/g

    # ---- Radiobiology (Tumor Effect Model; Table 2; Supplemental Table A2) ----
    lradiosensitivity_linear_tumor <- log(0.0172) ; label("Radiosensitivity of PSMA-positive tumour cells alpha_TU (1/Gy)") # Results and Table 2, alpha_TU = 0.0172 +/- 0.0084 /Gy (PSA-positive population)
    abratio_tumor  <- fixed(1.49)    ; label("Tumour alpha/beta ratio (Gy)")                       # Tumor Effect Model text and Supplemental Table A2, alpha/beta_TU = 1.49 Gy
    krepair_tumor  <- fixed(log(2) / 60 / 1.9) ; label("Tumour sublethal-damage repair rate mu_TU (1/min)") # Supplemental Table A2, mu_TU = ln(2)/60/1.9 /min (text: 0.0061 /min)
    abratio_kidney <- fixed(2.5)     ; label("Kidney alpha/beta ratio (Gy)")                       # Supplemental Table A2, alpha/beta_K = 2.5 Gy
    krepair_kidney <- fixed(log(2) / 60 / 2.8) ; label("Kidney sublethal-damage repair rate mu_K (1/min)") # Supplemental Table A2, mu_K = ln(2)/60/2.8 /min
    kgrow_tumor1    <- fixed(5.12e-6) ; label("Net growth rate, tumour lesion 1; bone value (1/min)")   # Supplemental Table A1, lambda_g bone 5.12e-6 /min (text 5.1e-6); soft tissue 3.85e-6
    kgrow_tumor2    <- fixed(5.12e-6) ; label("Net growth rate, tumour lesion 2; bone value (1/min)")   # Supplemental Table A1, lambda_g bone 5.12e-6 /min (text 5.1e-6); soft tissue 3.85e-6
    kgrow_tumorrest <- fixed(5.12e-6) ; label("Net growth rate, tumour remainder (1/min)")              # Supplemental Table A1, V_TU,Rest,total: 'lambda_g for bone was used'

    # ---- Fixed physiology (Supplemental Table A1) ----
    rdens_salgland <- fixed(42)    ; label("PSMA binding-site density, salivary and lacrimal glands (nmol/L)") # Supplemental Table A1, [R_SAL,0] = 42; [R_LAC,0] = [R_SUB,0] = [R_SAL,0]
    krel_salgland  <- fixed(3.7e-4) ; label("Release rate, salivary and lacrimal glands (1/min)")  # Supplemental Table A1, lambda_SAL,release = 0.00037 /min
    rfrac_tumorrest <- fixed(1)    ; label("Ratio of tumour-remainder to mean lesion binding-site density x_r (unitless)") # Supplemental Table A1, x_r = 1
    rfrac_prostate <- fixed(0.1)   ; label("Prostate binding-site density relative to the tumour remainder (unitless)") # Supplemental Table A1 prints '[R_TU,Rest,0] 110'; read as 1/10, the factor of the cited source (Kletting 2016)
    rfrac_liver    <- fixed(0.05)  ; label("Liver binding-site density relative to prostate (unitless)") # Supplemental Table A1, [R_L,0] = [R_PRO,0] * 0.05
    rfrac_spleen   <- fixed(0.2)   ; label("Spleen binding-site density relative to kidneys (unitless)") # Supplemental Table A1, [R_S,0] = [R_K,0] * 0.2
    rfrac_gi       <- fixed(0.06)  ; label("GI plus pancreas binding-site density relative to prostate (unitless)") # Supplemental Table A1, [R_GI,0] = [R_PRO,0] * 0.06
    q_prostate_density <- fixed(0.18)  ; label("Serum flow density, prostate, before the (1-H) factor (mL/min/g)") # Supplemental Table A1, f_PRO = 0.18*(1-H)
    fperf_salgland <- fixed(0.16)  ; label("Serum flow density, salivary and lacrimal glands (mL/min/g)") # Supplemental Table A1, f_SAL = 0.16; f_LAC = f_SUB = f_SAL
    ps_tumor_density      <- fixed(0.6)   ; label("Permeability-surface density, tumour lesions and remainder (mL/min/g)") # Supplemental Table A1, k_TU = 0.6; k_TU,Rest = k_TU
    ps_muscle_density     <- fixed(0.02)  ; label("Permeability-surface density, muscle-like tissue (mL/min/g)") # Supplemental Table A1, k_MUS = 0.02; k_GI, k_SKIN, k_ADI, k_HRT, k_BONE, k_REST set equal to it
    ps_liver_density      <- fixed(2)     ; label("Permeability-surface density, liver-like tissue (mL/min/g)") # Supplemental Table A1, k_L = k_MUS*100; k_S = k_L, k_LU = k_MUS*100, k_RM = k_L
    ps_prostate_density   <- fixed(0.1)   ; label("Permeability-surface density, prostate (mL/min/g)")  # Supplemental Table A1, k_PRO = 0.1
    kps_salgland   <- fixed(0.4)   ; label("Permeability-surface density, salivary and lacrimal glands (mL/min/g)") # Supplemental Table A1, k_SAL = 0.4; k_LAC = k_SUB = k_SAL

    # ---- Renal handling ----
    ratio_sieving_ligand_edta <- fixed(0.66) ; label("Ratio of sieving coefficients, PSMA I&T to 51Cr-EDTA (unitless)") # Supplemental Table A1, phi_Therapy = 0.66 (phi_PET = 0.75)
    f_excreted_filtered    <- fixed(0.96) ; label("Tubular excretion fraction of the filtered load (unitless)")      # Supplemental Table A1, f_ex = 0.96
    f_filtration      <- fixed(0.18) ; label("Filtered fraction of the renal serum flow x_k (unitless)")        # Supplemental Table A1 lists x_k as fitted but Table C1 omits it; Begum 2018 Supplemental Table C1, x_k = 0.18 (fixed), same 13 patients

    # ---- Between-patient variability. Supplemental Table C1 and Table 2 give
    # each fitted parameter as population mean +/- SD; encoded log-normal
    # with omega^2 = log(1 + (SD/mean)^2). Each lesion draws its own value.
    etalrdens_kidney    ~ 0.0698   # Table C1: 4.3/16 = 26.9% -> log(1 + 0.269^2)
    etalrdens_tumor1    ~ 0.3268   # Table C1: 28/45 = 62.2% -> log(1 + 0.622^2)
    etalrdens_tumor2    ~ 0.3268   # Table C1: 28/45 = 62.2% -> log(1 + 0.622^2)
    etalkrel_kidney     ~ 0.0718   # Table C1: 6.0e-5/2.2e-4 = 27.3% -> log(1 + 0.273^2)
    etalkrel_tumor1     ~ 0.1686   # Table C1: 6.0e-5/1.4e-4 = 42.9% -> log(1 + 0.429^2)
    etalkrel_tumor2     ~ 0.1686   # Table C1: 6.0e-5/1.4e-4 = 42.9% -> log(1 + 0.429^2)
    etalq_tumor1_density    ~ 0.5508   # Table C1: 0.12/0.14 = 85.7% -> log(1 + 0.857^2)
    etalq_tumor2_density    ~ 0.5508   # Table C1: 0.12/0.14 = 85.7% -> log(1 + 0.857^2)
    etalq_tumor_rest_density ~ 0.2784   # Table C1: 0.034/0.06 = 56.7% -> log(1 + 0.567^2)
    etalq_kidney_density    ~ 0.00946  # Table C1: 0.39/4.0 = 9.75% -> log(1 + 0.0975^2)
    etalradiosensitivity_linear_tumor     ~ 0.2139   # Table 2 / Results: 0.0084/0.0172 = 48.8% -> log(1 + 0.488^2)
  })

  model({
    # =====================================================================
    # 1. Individual fitted parameters.
    # =====================================================================
    rdens_kidney    <- exp(lrdens_kidney + etalrdens_kidney)
    rdens_tumor1    <- exp(lrdens_tumor1 + etalrdens_tumor1)
    rdens_tumor2    <- exp(lrdens_tumor2 + etalrdens_tumor2)
    krel_kidney     <- exp(lkrel_kidney + etalkrel_kidney)
    krel_tumor1     <- exp(lkrel_tumor1 + etalkrel_tumor1)
    krel_tumor2     <- exp(lkrel_tumor2 + etalkrel_tumor2)
    q_tumor1_density    <- exp(lq_tumor1_density + etalq_tumor1_density)
    q_tumor2_density    <- exp(lq_tumor2_density + etalq_tumor2_density)
    q_tumor_rest_density <- exp(lq_tumor_rest_density + etalq_tumor_rest_density)
    fperf_kidney_c  <- exp(lq_kidney_density + etalq_kidney_density)
    radiosensitivity_linear_tumor     <- exp(lradiosensitivity_linear_tumor + etalradiosensitivity_linear_tumor)

    # =====================================================================
    # 2. Tumour volumes (Eq. 1; Supplemental Table A1). Time zero is the
    #    pretherapeutic PET/CT. Each lesion grows exponentially and is
    #    reduced by the linear-quadratic surviving fraction exp(-alpha*BED);
    #    the time-varying volume sets the lesion's sub-volumes, perfusion,
    #    permeability-surface product and binding-site number.
    # =====================================================================
    bed_tumor1    <- absdose_tumor1 + 2 * lqint_tumor1 / abratio_tumor       # Eq. 2 with Eq. 3, written as Supplement A Eq. 18
    bed_tumor2    <- absdose_tumor2 + 2 * lqint_tumor2 / abratio_tumor
    bed_tumorrest <- absdose_tumorrest + 2 * lqint_tumorrest / abratio_tumor
    bed_kidney    <- absdose_kidney + 2 * lqint_kidney / abratio_kidney      # Supplement A Eq. 18
    vtot_tumor1    <- ORGVOL_TUMOR1 / 1000 * exp(kgrow_tumor1 * t - radiosensitivity_linear_tumor * bed_tumor1)
    vtot_tumor2    <- ORGVOL_TUMOR2 / 1000 * exp(kgrow_tumor2 * t - radiosensitivity_linear_tumor * bed_tumor2)
    vtot_tumorrest <- ORGVOL_TUMORREST / 1000 * exp(kgrow_tumorrest * t - radiosensitivity_linear_tumor * bed_tumorrest)
    Vtumor1    <- 1000 * vtot_tumor1     # mL
    Vtumor2    <- 1000 * vtot_tumor2     # mL
    Vtumorrest <- 1000 * vtot_tumorrest  # mL

    # =====================================================================
    # 3. Anatomy and physiology (Supplemental Table A1). Volumes in L, flows
    #    in L/min, amounts in nmol. Densities are in mL/min/g with
    #    rho = 1 g/mL, so a flow or PS product in L/min is the density times
    #    the organ volume in L.
    # =====================================================================
    hct_frac <- HCT / 100
    vserum   <- 2.8 * (1 - hct_frac) * BSA     # V_P
    fserum   <- vserum * 1.23                  # F, footnote b (6500/5300 mL/min per mL)

    vtot_kidney     <- ORGVOL_KIDNEY / 1000
    vtot_salgland   <- ORGVOL_SALGLAND / 1000
    vtot_liver      <- ORGVOL_LIVER / 1000
    vtot_spleen     <- ORGVOL_SPLEEN / 1000
    vtot_prostate   <- 0.016  * WT / 71
    vtot_lungs      <- 1      * WT / 71
    vtot_muscle     <- 30.078 * WT / 71
    vtot_gi         <- (0.385 + 0.548 + 0.104 + 0.15) * WT / 71  # GI plus pancreas
    vtot_skin       <- 3.408  * WT / 71
    vtot_adipose    <- 13.465 * WT / 71
    vtot_redmarrow  <- 1.1    * WT / 71
    vtot_bone       <- 10.165 * WT / 71 - vtot_redmarrow
    vtot_heart      <- 0.341  * WT / 71
    vtot_brain      <- 1.45   * WT / 71
    # V_REST,total = V_BW - sum of V_i,total, i = all organs except tumour
    vtot_rest <- WT -
      vtot_salgland -
      vtot_liver -
      vtot_spleen -
      vtot_gi -
      vtot_prostate -
      vtot_kidney -
      vtot_muscle -
      vtot_lungs -
      vtot_bone -
      vtot_redmarrow -
      vtot_skin -
      vtot_adipose -
      vtot_heart -
      vtot_brain

    # ---- Vascular (serum) sub-volumes ----
    vv_lungs     <- 0.105 * vserum
    vv_muscle    <- 0.14  * vserum
    vv_gi        <- 0.076 * vserum
    vv_skin      <- 0.03  * vserum
    vv_adipose   <- 0.05  * vserum
    vv_redmarrow <- 0.04  * vserum
    vv_bone      <- 0.07  * vserum - vv_redmarrow
    vv_heart     <- 0.01  * vserum
    vv_brain     <- 0.012 * vserum
    vv_art       <- 0.105 * vserum            # 0.06 arterial plus half the cardiac serum
    vv_ven       <- 0.225 * vserum            # 0.18 venous plus half the cardiac serum
    vv_liver     <- 0.085 * vtot_liver
    vv_spleen    <- 0.12  * vtot_spleen
    vv_kidney    <- 0.055 * vtot_kidney
    vv_prostate  <- 0.004 * (1 - hct_frac) * vtot_prostate
    vv_salgland  <- 0.03  * (1 - hct_frac) * vtot_salgland
    vv_tumor1    <- 0.05  * (1 - hct_frac) * vtot_tumor1     # v_TU,v
    vv_tumor2    <- 0.05  * (1 - hct_frac) * vtot_tumor2
    vv_tumorrest <- 0.05  * (1 - hct_frac) * vtot_tumorrest
    # V_REST,v = V_P - sum of V_i,v, i = all organs except tumour; the
    # arterial and venous pools are part of V_P.
    vv_rest <- vserum - vv_art - vv_ven -
      vv_salgland -
      vv_liver -
      vv_spleen -
      vv_gi -
      vv_prostate -
      vv_kidney -
      vv_muscle -
      vv_lungs -
      vv_bone -
      vv_redmarrow -
      vv_skin -
      vv_adipose -
      vv_heart -
      vv_brain

    # ---- Interstitial sub-volumes ----
    vi_liver      <- 0.2  * vtot_liver
    vi_spleen     <- 0.2  * vtot_spleen
    vi_kidney     <- 0.15 * vtot_kidney
    vi_prostate   <- 0.25 * vtot_prostate
    vi_salgland   <- 0.23 * vtot_salgland
    vi_tumor1     <- 0.38 * vtot_tumor1       # v_TU,int
    vi_tumor2     <- 0.38 * vtot_tumor2
    vi_tumorrest  <- 0.38 * vtot_tumorrest
    vi_lungs      <- vv_lungs      * 5.5      # alpha_LU
    vi_muscle     <- vv_muscle     * 5.9      # alpha_MUS
    vi_gi         <- vv_gi         * 8.8      # alpha_GI
    vi_skin       <- vv_skin       * 8.9      # alpha_SKIN
    vi_adipose    <- vv_adipose    * 15.5     # alpha_ADI
    vi_redmarrow  <- vv_redmarrow  * 3.7      # alpha_RM
    vi_bone       <- vv_bone       * 8.4      # alpha_BONE
    vi_heart      <- vv_heart      * 3.7      # alpha_HRT
    vi_rest       <- vv_rest       * 4.1      # alpha_REST
    vintra_kidney <- (vtot_kidney - vi_kidney - vv_kidney) * 2 / 3  # footnote d

    # ---- Serum flows ----
    q_kidney_density  <- fperf_kidney_c - 0.026 * AGE                   # f_K = f_K,C - 0.026*Age
    fq_kidney     <- q_kidney_density * vtot_kidney * (1 - hct_frac)    # F_K = f_K*V_K,total*(1-H)
    fq_liver      <- 0.065  * fserum
    fq_spleen     <- 0.03   * fserum
    fq_muscle     <- 0.17   * fserum
    fq_gi         <- 0.16   * fserum
    fq_skin       <- 0.05   * fserum
    fq_adipose    <- 0.05   * fserum
    fq_redmarrow  <- 0.03   * fserum
    fq_bone       <- 0.05   * fserum
    fq_heart      <- 0.04   * fserum
    fq_brain      <- 0.12   * fserum
    fq_prostate   <- q_prostate_density * (1 - hct_frac) * vtot_prostate  # f_PRO * V_PRO,total
    fq_salgland   <- fperf_salgland * vtot_salgland                   # f_SAL * V_SAL,total
    fq_tumor1     <- q_tumor1_density * vtot_tumor1                       # f_TU * V_TU,total
    fq_tumor2     <- q_tumor2_density * vtot_tumor2
    fq_tumorrest  <- q_tumor_rest_density * vtot_tumorrest                 # f_TU,Rest * V_TU,Rest,total
    # F_REST = F - sum of F_i, i = all organs except tumour
    fq_rest <- fserum - fq_prostate - fq_salgland -
      fq_liver -
      fq_spleen -
      fq_kidney -
      fq_muscle -
      fq_gi -
      fq_skin -
      fq_adipose -
      fq_redmarrow -
      fq_bone -
      fq_heart -
      fq_brain
    # F_TOTAL = F + F_TU,1 + F_TU,2 + F_TU,REST
    fq_total <- fserum + fq_tumor1 + fq_tumor2 + fq_tumorrest

    # ---- Permeability-surface-area products, PS_i = k_i * V_i,total ----
    ps_tumor1     <- ps_tumor_density    * vtot_tumor1
    ps_tumor2     <- ps_tumor_density    * vtot_tumor2
    ps_tumorrest  <- ps_tumor_density    * vtot_tumorrest
    ps_salgland   <- kps_salgland * vtot_salgland
    ps_liver      <- ps_liver_density    * vtot_liver
    ps_spleen     <- ps_liver_density    * vtot_spleen
    ps_lungs      <- ps_liver_density    * vtot_lungs
    ps_redmarrow  <- ps_liver_density    * vtot_redmarrow
    ps_prostate   <- ps_prostate_density * vtot_prostate
    ps_gi         <- ps_muscle_density   * vtot_gi
    ps_muscle     <- ps_muscle_density   * vtot_muscle
    ps_skin       <- ps_muscle_density   * vtot_skin
    ps_adipose    <- ps_muscle_density   * vtot_adipose
    ps_heart      <- ps_muscle_density   * vtot_heart
    ps_bone       <- ps_muscle_density   * vtot_bone
    ps_rest       <- ps_muscle_density   * vtot_rest
    # Brain PS = 0: no interstitial state.

    # ---- Renal filtration and excretion ----
    gfr    <- fq_kidney * f_filtration                   # GFR = F_K * x_k
    f_fil  <- gfr * ratio_sieving_ligand_edta                    # F_fil = GFR * phi
    f_exc  <- f_fil * f_excreted_filtered                     # F_ex = F_fil * f_ex
    f_reab <- f_fil - f_exc                    # returned to the vasculature via the tubular cells

    # ---- Binding-site densities and numbers, R_i,0 = [R_i,0] * V_i,total ----
    rdens_tumorrest <- rfrac_tumorrest * (rdens_tumor1 + rdens_tumor2) / 2
    rdens_prostate  <- rdens_tumorrest * rfrac_prostate
    rdens_liver     <- rdens_prostate * rfrac_liver
    rdens_spleen    <- rdens_kidney * rfrac_spleen
    rdens_gi        <- rdens_prostate * rfrac_gi
    r0_tumor1     <- rdens_tumor1     * vtot_tumor1
    r0_tumor2     <- rdens_tumor2     * vtot_tumor2
    r0_tumorrest  <- rdens_tumorrest  * vtot_tumorrest
    r0_salgland   <- rdens_salgland   * vtot_salgland
    r0_liver      <- rdens_liver      * vtot_liver
    r0_spleen     <- rdens_spleen     * vtot_spleen
    r0_gi         <- rdens_gi         * vtot_gi
    r0_prostate   <- rdens_prostate   * vtot_prostate
    r0_kidney     <- rdens_kidney     * vtot_kidney

    # ---- Rate constants ----
    koff <- kd * kon                                    # k_off = K_D * k_on
    krel_tumorrest <- (krel_tumor1 + krel_tumor2) / 2   # lambda_TU,Rest,release
    krel_liver     <- krel_kidney                       # lambda_L,release = lambda_K,release
    krel_spleen    <- krel_kidney                       # lambda_S,release = lambda_K,release
    krel_gi        <- krel_kidney                       # lambda_NT,release = lambda_K,release
    krel_prostate  <- krel_kidney

    # =====================================================================
    # 4. ODE system. Supplement A Eqs 1-13. Each state exists twice: _lab is
    #    radiolabelled [177Lu]Lu-PSMA I&T and _unl is unlabelled peptide.
    #    Physical decay (lambda_phy) is the only coupling between the two
    #    circulations: it removes labelled peptide from a state and creates
    #    unlabelled peptide in the SAME state.
    # =====================================================================

    # ---------------------------------------------------------------------
    # Radiolabelled circulation
    # ---------------------------------------------------------------------

    # Free binding sites, Supplement A Eq 1: R_0,i = R_i + RP_i + RP*_i.
    # The pool is shared, so labelled and unlabelled peptide compete.
    tumor1_target_unbound     <- r0_tumor1 - rp_tumor1_lab - rp_tumor1_unl
    tumor2_target_unbound     <- r0_tumor2 - rp_tumor2_lab - rp_tumor2_unl
    tumorrest_target_unbound  <- r0_tumorrest - rp_tumorrest_lab - rp_tumorrest_unl
    salgland_target_unbound   <- r0_salgland - rp_salgland_lab - rp_salgland_unl
    liver_target_unbound      <- r0_liver - rp_liver_lab - rp_liver_unl
    spleen_target_unbound     <- r0_spleen - rp_spleen_lab - rp_spleen_unl
    gi_target_unbound         <- r0_gi - rp_gi_lab - rp_gi_unl
    prostate_target_unbound   <- r0_prostate - rp_prostate_lab - rp_prostate_unl
    kidney_target_unbound     <- r0_kidney - rp_kidney_lab - rp_kidney_unl

    # Arteries, Supplement A Eq 8. The printed outflow term multiplies P_i,v where P_ART is
    # meant, and the printed inflow uses F; F_TOTAL is used for both so that the
    # arterial outflow to every organ (tumours included) balances the inflow.
    d/dt(part_lab) <- fq_total * (pv_lungs_lab / vv_lungs - part_lab / vv_art) - kdecay_physical * part_lab

    # Veins, Supplement A Eq 7, plus the outflow to the lungs that the printed equation
    # omits (F_TOTAL, as in Supplement A Eq 5). Spleen and GI drain into the liver rather than
    # into the veins, so the liver returns F_L + F_S + F_GI (Supplemental Figure B2).
    d/dt(pven_lab) <- - kbind_serum_protein * pven_lab - fq_total * pven_lab / vv_ven +
      (fq_liver + fq_spleen + fq_gi) * pv_liver_lab / vv_liver +
      fq_tumor1 * pv_tumor1_lab / vv_tumor1 +
      fq_tumor2 * pv_tumor2_lab / vv_tumor2 +
      fq_tumorrest * pv_tumorrest_lab / vv_tumorrest +
      fq_salgland * pv_salgland_lab / vv_salgland +
      fq_prostate * pv_prostate_lab / vv_prostate +
      fq_kidney * pv_kidney_lab / vv_kidney +
      fq_muscle * pv_muscle_lab / vv_muscle +
      fq_bone * pv_bone_lab / vv_bone +
      fq_redmarrow * pv_redmarrow_lab / vv_redmarrow +
      fq_skin * pv_skin_lab / vv_skin +
      fq_adipose * pv_adipose_lab / vv_adipose +
      fq_heart * pv_heart_lab / vv_heart +
      fq_rest * pv_rest_lab / vv_rest +
      fq_brain * pv_brain_lab / vv_brain - kdecay_physical * pven_lab

    # Peptide bound to serum protein, Supplement A Eq 13
    d/dt(pprp_lab) <- kbind_serum_protein * pven_lab - kdecay_physical * pprp_lab

    # Free peptide, vascular spaces
    d/dt(pv_tumor1_lab) <- ps_tumor1 * (pint_tumor1_lab / vi_tumor1 - pv_tumor1_lab / vv_tumor1) +
      fq_tumor1 * (part_lab / vv_art - pv_tumor1_lab / vv_tumor1) - kdecay_physical * pv_tumor1_lab
    d/dt(pv_tumor2_lab) <- ps_tumor2 * (pint_tumor2_lab / vi_tumor2 - pv_tumor2_lab / vv_tumor2) +
      fq_tumor2 * (part_lab / vv_art - pv_tumor2_lab / vv_tumor2) - kdecay_physical * pv_tumor2_lab
    d/dt(pv_tumorrest_lab) <- ps_tumorrest * (pint_tumorrest_lab / vi_tumorrest - pv_tumorrest_lab / vv_tumorrest) +
      fq_tumorrest * (part_lab / vv_art - pv_tumorrest_lab / vv_tumorrest) - kdecay_physical * pv_tumorrest_lab
    d/dt(pv_salgland_lab) <- ps_salgland * (pint_salgland_lab / vi_salgland - pv_salgland_lab / vv_salgland) +
      fq_salgland * (part_lab / vv_art - pv_salgland_lab / vv_salgland) - kdecay_physical * pv_salgland_lab
    # Liver, Supplement A Eq 4 with the triple inflow of Supplemental Figure B2: arterial,
    # splenic and gastrointestinal.
    d/dt(pv_liver_lab) <- ps_liver * (pint_liver_lab / vi_liver - pv_liver_lab / vv_liver) +
      fq_liver * part_lab / vv_art + fq_spleen * pv_spleen_lab / vv_spleen +
      fq_gi * pv_gi_lab / vv_gi -
      (fq_liver + fq_spleen + fq_gi) * pv_liver_lab / vv_liver - kdecay_physical * pv_liver_lab
    d/dt(pv_spleen_lab) <- ps_spleen * (pint_spleen_lab / vi_spleen - pv_spleen_lab / vv_spleen) +
      fq_spleen * (part_lab / vv_art - pv_spleen_lab / vv_spleen) - kdecay_physical * pv_spleen_lab
    d/dt(pv_gi_lab) <- ps_gi * (pint_gi_lab / vi_gi - pv_gi_lab / vv_gi) +
      fq_gi * (part_lab / vv_art - pv_gi_lab / vv_gi) - kdecay_physical * pv_gi_lab
    d/dt(pv_prostate_lab) <- ps_prostate * (pint_prostate_lab / vi_prostate - pv_prostate_lab / vv_prostate) +
      fq_prostate * (part_lab / vv_art - pv_prostate_lab / vv_prostate) - kdecay_physical * pv_prostate_lab
    # Kidneys, Supplement A Eq 6: filtration leaves the vasculature and the
    # intratubular cells return the non-excreted fraction.
    d/dt(pv_kidney_lab) <- - pv_kidney_lab / vv_kidney * (f_fil + fq_kidney) +
      fq_kidney * part_lab / vv_art + f_reab * pintra_kidney_lab / vintra_kidney - kdecay_physical * pv_kidney_lab
    d/dt(pv_muscle_lab) <- ps_muscle * (pint_muscle_lab / vi_muscle - pv_muscle_lab / vv_muscle) +
      fq_muscle * (part_lab / vv_art - pv_muscle_lab / vv_muscle) - kdecay_physical * pv_muscle_lab
    # Lungs, Supplement A Eq 5: perfused from the veins at F_TOTAL, drained to the arteries.
    d/dt(pv_lungs_lab) <- ps_lungs * (pint_lungs_lab / vi_lungs - pv_lungs_lab / vv_lungs) +
      fq_total * (pven_lab / vv_ven - pv_lungs_lab / vv_lungs) - kdecay_physical * pv_lungs_lab
    d/dt(pv_bone_lab) <- ps_bone * (pint_bone_lab / vi_bone - pv_bone_lab / vv_bone) +
      fq_bone * (part_lab / vv_art - pv_bone_lab / vv_bone) - kdecay_physical * pv_bone_lab
    d/dt(pv_redmarrow_lab) <- ps_redmarrow * (pint_redmarrow_lab / vi_redmarrow - pv_redmarrow_lab / vv_redmarrow) +
      fq_redmarrow * (part_lab / vv_art - pv_redmarrow_lab / vv_redmarrow) - kdecay_physical * pv_redmarrow_lab
    d/dt(pv_skin_lab) <- ps_skin * (pint_skin_lab / vi_skin - pv_skin_lab / vv_skin) +
      fq_skin * (part_lab / vv_art - pv_skin_lab / vv_skin) - kdecay_physical * pv_skin_lab
    d/dt(pv_adipose_lab) <- ps_adipose * (pint_adipose_lab / vi_adipose - pv_adipose_lab / vv_adipose) +
      fq_adipose * (part_lab / vv_art - pv_adipose_lab / vv_adipose) - kdecay_physical * pv_adipose_lab
    d/dt(pv_heart_lab) <- ps_heart * (pint_heart_lab / vi_heart - pv_heart_lab / vv_heart) +
      fq_heart * (part_lab / vv_art - pv_heart_lab / vv_heart) - kdecay_physical * pv_heart_lab
    d/dt(pv_rest_lab) <- ps_rest * (pint_rest_lab / vi_rest - pv_rest_lab / vv_rest) +
      fq_rest * (part_lab / vv_art - pv_rest_lab / vv_rest) - kdecay_physical * pv_rest_lab
    # Brain, Supplement A Eq 4 with PS = 0: no interstitial exchange.
    d/dt(pv_brain_lab) <- fq_brain * (part_lab / vv_art - pv_brain_lab / vv_brain) - kdecay_physical * pv_brain_lab

    # Free peptide, interstitial spaces
    d/dt(pint_tumor1_lab) <- - kon * pint_tumor1_lab * tumor1_target_unbound / vi_tumor1 + koff * rp_tumor1_lab +
      ps_tumor1 * (pv_tumor1_lab / vv_tumor1 - pint_tumor1_lab / vi_tumor1) - kdecay_physical * pint_tumor1_lab
    d/dt(pint_tumor2_lab) <- - kon * pint_tumor2_lab * tumor2_target_unbound / vi_tumor2 + koff * rp_tumor2_lab +
      ps_tumor2 * (pv_tumor2_lab / vv_tumor2 - pint_tumor2_lab / vi_tumor2) - kdecay_physical * pint_tumor2_lab
    d/dt(pint_tumorrest_lab) <- - kon * pint_tumorrest_lab * tumorrest_target_unbound / vi_tumorrest + koff * rp_tumorrest_lab +
      ps_tumorrest * (pv_tumorrest_lab / vv_tumorrest - pint_tumorrest_lab / vi_tumorrest) - kdecay_physical * pint_tumorrest_lab
    d/dt(pint_salgland_lab) <- - kon * pint_salgland_lab * salgland_target_unbound / vi_salgland + koff * rp_salgland_lab +
      ps_salgland * (pv_salgland_lab / vv_salgland - pint_salgland_lab / vi_salgland) - kdecay_physical * pint_salgland_lab
    d/dt(pint_liver_lab) <- - kon * pint_liver_lab * liver_target_unbound / vi_liver + koff * rp_liver_lab +
      ps_liver * (pv_liver_lab / vv_liver - pint_liver_lab / vi_liver) - kdecay_physical * pint_liver_lab
    d/dt(pint_spleen_lab) <- - kon * pint_spleen_lab * spleen_target_unbound / vi_spleen + koff * rp_spleen_lab +
      ps_spleen * (pv_spleen_lab / vv_spleen - pint_spleen_lab / vi_spleen) - kdecay_physical * pint_spleen_lab
    d/dt(pint_gi_lab) <- - kon * pint_gi_lab * gi_target_unbound / vi_gi + koff * rp_gi_lab +
      ps_gi * (pv_gi_lab / vv_gi - pint_gi_lab / vi_gi) - kdecay_physical * pint_gi_lab
    d/dt(pint_prostate_lab) <- - kon * pint_prostate_lab * prostate_target_unbound / vi_prostate + koff * rp_prostate_lab +
      ps_prostate * (pv_prostate_lab / vv_prostate - pint_prostate_lab / vi_prostate) - kdecay_physical * pint_prostate_lab
    # Kidneys, Supplement A Eq 9: fed by glomerular filtration, not by PS.
    d/dt(pint_kidney_lab) <- - kon * pint_kidney_lab * kidney_target_unbound / vi_kidney +
      koff * rp_kidney_lab +
      f_fil * (pv_kidney_lab / vv_kidney - pint_kidney_lab / vi_kidney) - kdecay_physical * pint_kidney_lab
    d/dt(pint_muscle_lab) <- ps_muscle * (pv_muscle_lab / vv_muscle - pint_muscle_lab / vi_muscle) - kdecay_physical * pint_muscle_lab
    d/dt(pint_lungs_lab) <- ps_lungs * (pv_lungs_lab / vv_lungs - pint_lungs_lab / vi_lungs) - kdecay_physical * pint_lungs_lab
    d/dt(pint_bone_lab) <- ps_bone * (pv_bone_lab / vv_bone - pint_bone_lab / vi_bone) - kdecay_physical * pint_bone_lab
    d/dt(pint_redmarrow_lab) <- ps_redmarrow * (pv_redmarrow_lab / vv_redmarrow - pint_redmarrow_lab / vi_redmarrow) - kdecay_physical * pint_redmarrow_lab
    d/dt(pint_skin_lab) <- ps_skin * (pv_skin_lab / vv_skin - pint_skin_lab / vi_skin) - kdecay_physical * pint_skin_lab
    d/dt(pint_adipose_lab) <- ps_adipose * (pv_adipose_lab / vv_adipose - pint_adipose_lab / vi_adipose) - kdecay_physical * pint_adipose_lab
    d/dt(pint_heart_lab) <- ps_heart * (pv_heart_lab / vv_heart - pint_heart_lab / vi_heart) - kdecay_physical * pint_heart_lab
    d/dt(pint_rest_lab) <- ps_rest * (pv_rest_lab / vv_rest - pint_rest_lab / vi_rest) - kdecay_physical * pint_rest_lab

    # Unspecific uptake into the proximal tubular cells, Supplement A Eq 12
    d/dt(pintra_kidney_lab) <- f_reab * (pint_kidney_lab / vi_kidney - pintra_kidney_lab / vintra_kidney) - kdecay_physical * pintra_kidney_lab

    # Cumulative urinary excretion (bookkeeping state, not in the paper; it
    # collects the excreted fraction f_ex of the filtered load so that mass
    # balance can be checked).
    d/dt(urine_lab) <- f_exc * pint_kidney_lab / vi_kidney - kdecay_physical * urine_lab

    # Cumulative peptide lost by release from the internalised pool. Supplement A Eq 2
    # gives release no destination compartment, so released peptide and 177Lu
    # leave the body. Bookkeeping state, not in the paper; it closes the mass
    # balance exactly.
    d/dt(cleared_lab) <-
      krel_tumor1 * pintern_tumor1_lab + krel_tumor2 * pintern_tumor2_lab +
      krel_tumorrest * pintern_tumorrest_lab + krel_salgland * pintern_salgland_lab +
      krel_liver * pintern_liver_lab + krel_spleen * pintern_spleen_lab +
      krel_gi * pintern_gi_lab + krel_prostate * pintern_prostate_lab +
      krel_kidney * pintern_kidney_lab - kdecay_physical * cleared_lab

    # Peptide bound to PSMA on the cell surface, Supplement A Eq 3
    d/dt(rp_tumor1_lab) <- kon * pint_tumor1_lab * tumor1_target_unbound / vi_tumor1 -
      (koff + kint) * rp_tumor1_lab - kdecay_physical * rp_tumor1_lab
    d/dt(rp_tumor2_lab) <- kon * pint_tumor2_lab * tumor2_target_unbound / vi_tumor2 -
      (koff + kint) * rp_tumor2_lab - kdecay_physical * rp_tumor2_lab
    d/dt(rp_tumorrest_lab) <- kon * pint_tumorrest_lab * tumorrest_target_unbound / vi_tumorrest -
      (koff + kint) * rp_tumorrest_lab - kdecay_physical * rp_tumorrest_lab
    d/dt(rp_salgland_lab) <- kon * pint_salgland_lab * salgland_target_unbound / vi_salgland -
      (koff + kint) * rp_salgland_lab - kdecay_physical * rp_salgland_lab
    d/dt(rp_liver_lab) <- kon * pint_liver_lab * liver_target_unbound / vi_liver -
      (koff + kint) * rp_liver_lab - kdecay_physical * rp_liver_lab
    d/dt(rp_spleen_lab) <- kon * pint_spleen_lab * spleen_target_unbound / vi_spleen -
      (koff + kint) * rp_spleen_lab - kdecay_physical * rp_spleen_lab
    d/dt(rp_gi_lab) <- kon * pint_gi_lab * gi_target_unbound / vi_gi -
      (koff + kint) * rp_gi_lab - kdecay_physical * rp_gi_lab
    d/dt(rp_prostate_lab) <- kon * pint_prostate_lab * prostate_target_unbound / vi_prostate -
      (koff + kint) * rp_prostate_lab - kdecay_physical * rp_prostate_lab
    d/dt(rp_kidney_lab) <- kon * pint_kidney_lab * kidney_target_unbound / vi_kidney -
      (koff + kint) * rp_kidney_lab - kdecay_physical * rp_kidney_lab

    # Internalised peptide, Supplement A Eq 2. Released peptide and free 177Lu are
    # assumed cleared from the body directly, so release is a pure sink.
    d/dt(pintern_tumor1_lab) <- kint * rp_tumor1_lab - krel_tumor1 * pintern_tumor1_lab - kdecay_physical * pintern_tumor1_lab
    d/dt(pintern_tumor2_lab) <- kint * rp_tumor2_lab - krel_tumor2 * pintern_tumor2_lab - kdecay_physical * pintern_tumor2_lab
    d/dt(pintern_tumorrest_lab) <- kint * rp_tumorrest_lab - krel_tumorrest * pintern_tumorrest_lab - kdecay_physical * pintern_tumorrest_lab
    d/dt(pintern_salgland_lab) <- kint * rp_salgland_lab - krel_salgland * pintern_salgland_lab - kdecay_physical * pintern_salgland_lab
    d/dt(pintern_liver_lab) <- kint * rp_liver_lab - krel_liver * pintern_liver_lab - kdecay_physical * pintern_liver_lab
    d/dt(pintern_spleen_lab) <- kint * rp_spleen_lab - krel_spleen * pintern_spleen_lab - kdecay_physical * pintern_spleen_lab
    d/dt(pintern_gi_lab) <- kint * rp_gi_lab - krel_gi * pintern_gi_lab - kdecay_physical * pintern_gi_lab
    d/dt(pintern_prostate_lab) <- kint * rp_prostate_lab - krel_prostate * pintern_prostate_lab - kdecay_physical * pintern_prostate_lab
    d/dt(pintern_kidney_lab) <- kint * rp_kidney_lab - krel_kidney * pintern_kidney_lab - kdecay_physical * pintern_kidney_lab

    # ---------------------------------------------------------------------
    # Unlabelled circulation
    # ---------------------------------------------------------------------

    # Arteries, Supplement A Eq 8. The printed outflow term multiplies P_i,v where P_ART is
    # meant, and the printed inflow uses F; F_TOTAL is used for both so that the
    # arterial outflow to every organ (tumours included) balances the inflow.
    d/dt(part_unl) <- fq_total * (pv_lungs_unl / vv_lungs - part_unl / vv_art) + kdecay_physical * part_lab

    # Veins, Supplement A Eq 7, plus the outflow to the lungs that the printed equation
    # omits (F_TOTAL, as in Supplement A Eq 5). Spleen and GI drain into the liver rather than
    # into the veins, so the liver returns F_L + F_S + F_GI (Supplemental Figure B2).
    d/dt(pven_unl) <- - kbind_serum_protein * pven_unl - fq_total * pven_unl / vv_ven +
      (fq_liver + fq_spleen + fq_gi) * pv_liver_unl / vv_liver +
      fq_tumor1 * pv_tumor1_unl / vv_tumor1 +
      fq_tumor2 * pv_tumor2_unl / vv_tumor2 +
      fq_tumorrest * pv_tumorrest_unl / vv_tumorrest +
      fq_salgland * pv_salgland_unl / vv_salgland +
      fq_prostate * pv_prostate_unl / vv_prostate +
      fq_kidney * pv_kidney_unl / vv_kidney +
      fq_muscle * pv_muscle_unl / vv_muscle +
      fq_bone * pv_bone_unl / vv_bone +
      fq_redmarrow * pv_redmarrow_unl / vv_redmarrow +
      fq_skin * pv_skin_unl / vv_skin +
      fq_adipose * pv_adipose_unl / vv_adipose +
      fq_heart * pv_heart_unl / vv_heart +
      fq_rest * pv_rest_unl / vv_rest +
      fq_brain * pv_brain_unl / vv_brain + kdecay_physical * pven_lab

    # Peptide bound to serum protein, Supplement A Eq 13
    d/dt(pprp_unl) <- kbind_serum_protein * pven_unl + kdecay_physical * pprp_lab

    # Free peptide, vascular spaces
    d/dt(pv_tumor1_unl) <- ps_tumor1 * (pint_tumor1_unl / vi_tumor1 - pv_tumor1_unl / vv_tumor1) +
      fq_tumor1 * (part_unl / vv_art - pv_tumor1_unl / vv_tumor1) + kdecay_physical * pv_tumor1_lab
    d/dt(pv_tumor2_unl) <- ps_tumor2 * (pint_tumor2_unl / vi_tumor2 - pv_tumor2_unl / vv_tumor2) +
      fq_tumor2 * (part_unl / vv_art - pv_tumor2_unl / vv_tumor2) + kdecay_physical * pv_tumor2_lab
    d/dt(pv_tumorrest_unl) <- ps_tumorrest * (pint_tumorrest_unl / vi_tumorrest - pv_tumorrest_unl / vv_tumorrest) +
      fq_tumorrest * (part_unl / vv_art - pv_tumorrest_unl / vv_tumorrest) + kdecay_physical * pv_tumorrest_lab
    d/dt(pv_salgland_unl) <- ps_salgland * (pint_salgland_unl / vi_salgland - pv_salgland_unl / vv_salgland) +
      fq_salgland * (part_unl / vv_art - pv_salgland_unl / vv_salgland) + kdecay_physical * pv_salgland_lab
    # Liver, Supplement A Eq 4 with the triple inflow of Supplemental Figure B2: arterial,
    # splenic and gastrointestinal.
    d/dt(pv_liver_unl) <- ps_liver * (pint_liver_unl / vi_liver - pv_liver_unl / vv_liver) +
      fq_liver * part_unl / vv_art + fq_spleen * pv_spleen_unl / vv_spleen +
      fq_gi * pv_gi_unl / vv_gi -
      (fq_liver + fq_spleen + fq_gi) * pv_liver_unl / vv_liver + kdecay_physical * pv_liver_lab
    d/dt(pv_spleen_unl) <- ps_spleen * (pint_spleen_unl / vi_spleen - pv_spleen_unl / vv_spleen) +
      fq_spleen * (part_unl / vv_art - pv_spleen_unl / vv_spleen) + kdecay_physical * pv_spleen_lab
    d/dt(pv_gi_unl) <- ps_gi * (pint_gi_unl / vi_gi - pv_gi_unl / vv_gi) +
      fq_gi * (part_unl / vv_art - pv_gi_unl / vv_gi) + kdecay_physical * pv_gi_lab
    d/dt(pv_prostate_unl) <- ps_prostate * (pint_prostate_unl / vi_prostate - pv_prostate_unl / vv_prostate) +
      fq_prostate * (part_unl / vv_art - pv_prostate_unl / vv_prostate) + kdecay_physical * pv_prostate_lab
    # Kidneys, Supplement A Eq 6: filtration leaves the vasculature and the
    # intratubular cells return the non-excreted fraction.
    d/dt(pv_kidney_unl) <- - pv_kidney_unl / vv_kidney * (f_fil + fq_kidney) +
      fq_kidney * part_unl / vv_art + f_reab * pintra_kidney_unl / vintra_kidney + kdecay_physical * pv_kidney_lab
    d/dt(pv_muscle_unl) <- ps_muscle * (pint_muscle_unl / vi_muscle - pv_muscle_unl / vv_muscle) +
      fq_muscle * (part_unl / vv_art - pv_muscle_unl / vv_muscle) + kdecay_physical * pv_muscle_lab
    # Lungs, Supplement A Eq 5: perfused from the veins at F_TOTAL, drained to the arteries.
    d/dt(pv_lungs_unl) <- ps_lungs * (pint_lungs_unl / vi_lungs - pv_lungs_unl / vv_lungs) +
      fq_total * (pven_unl / vv_ven - pv_lungs_unl / vv_lungs) + kdecay_physical * pv_lungs_lab
    d/dt(pv_bone_unl) <- ps_bone * (pint_bone_unl / vi_bone - pv_bone_unl / vv_bone) +
      fq_bone * (part_unl / vv_art - pv_bone_unl / vv_bone) + kdecay_physical * pv_bone_lab
    d/dt(pv_redmarrow_unl) <- ps_redmarrow * (pint_redmarrow_unl / vi_redmarrow - pv_redmarrow_unl / vv_redmarrow) +
      fq_redmarrow * (part_unl / vv_art - pv_redmarrow_unl / vv_redmarrow) + kdecay_physical * pv_redmarrow_lab
    d/dt(pv_skin_unl) <- ps_skin * (pint_skin_unl / vi_skin - pv_skin_unl / vv_skin) +
      fq_skin * (part_unl / vv_art - pv_skin_unl / vv_skin) + kdecay_physical * pv_skin_lab
    d/dt(pv_adipose_unl) <- ps_adipose * (pint_adipose_unl / vi_adipose - pv_adipose_unl / vv_adipose) +
      fq_adipose * (part_unl / vv_art - pv_adipose_unl / vv_adipose) + kdecay_physical * pv_adipose_lab
    d/dt(pv_heart_unl) <- ps_heart * (pint_heart_unl / vi_heart - pv_heart_unl / vv_heart) +
      fq_heart * (part_unl / vv_art - pv_heart_unl / vv_heart) + kdecay_physical * pv_heart_lab
    d/dt(pv_rest_unl) <- ps_rest * (pint_rest_unl / vi_rest - pv_rest_unl / vv_rest) +
      fq_rest * (part_unl / vv_art - pv_rest_unl / vv_rest) + kdecay_physical * pv_rest_lab
    # Brain, Supplement A Eq 4 with PS = 0: no interstitial exchange.
    d/dt(pv_brain_unl) <- fq_brain * (part_unl / vv_art - pv_brain_unl / vv_brain) + kdecay_physical * pv_brain_lab

    # Free peptide, interstitial spaces
    d/dt(pint_tumor1_unl) <- - kon * pint_tumor1_unl * tumor1_target_unbound / vi_tumor1 + koff * rp_tumor1_unl +
      ps_tumor1 * (pv_tumor1_unl / vv_tumor1 - pint_tumor1_unl / vi_tumor1) + kdecay_physical * pint_tumor1_lab
    d/dt(pint_tumor2_unl) <- - kon * pint_tumor2_unl * tumor2_target_unbound / vi_tumor2 + koff * rp_tumor2_unl +
      ps_tumor2 * (pv_tumor2_unl / vv_tumor2 - pint_tumor2_unl / vi_tumor2) + kdecay_physical * pint_tumor2_lab
    d/dt(pint_tumorrest_unl) <- - kon * pint_tumorrest_unl * tumorrest_target_unbound / vi_tumorrest + koff * rp_tumorrest_unl +
      ps_tumorrest * (pv_tumorrest_unl / vv_tumorrest - pint_tumorrest_unl / vi_tumorrest) + kdecay_physical * pint_tumorrest_lab
    d/dt(pint_salgland_unl) <- - kon * pint_salgland_unl * salgland_target_unbound / vi_salgland + koff * rp_salgland_unl +
      ps_salgland * (pv_salgland_unl / vv_salgland - pint_salgland_unl / vi_salgland) + kdecay_physical * pint_salgland_lab
    d/dt(pint_liver_unl) <- - kon * pint_liver_unl * liver_target_unbound / vi_liver + koff * rp_liver_unl +
      ps_liver * (pv_liver_unl / vv_liver - pint_liver_unl / vi_liver) + kdecay_physical * pint_liver_lab
    d/dt(pint_spleen_unl) <- - kon * pint_spleen_unl * spleen_target_unbound / vi_spleen + koff * rp_spleen_unl +
      ps_spleen * (pv_spleen_unl / vv_spleen - pint_spleen_unl / vi_spleen) + kdecay_physical * pint_spleen_lab
    d/dt(pint_gi_unl) <- - kon * pint_gi_unl * gi_target_unbound / vi_gi + koff * rp_gi_unl +
      ps_gi * (pv_gi_unl / vv_gi - pint_gi_unl / vi_gi) + kdecay_physical * pint_gi_lab
    d/dt(pint_prostate_unl) <- - kon * pint_prostate_unl * prostate_target_unbound / vi_prostate + koff * rp_prostate_unl +
      ps_prostate * (pv_prostate_unl / vv_prostate - pint_prostate_unl / vi_prostate) + kdecay_physical * pint_prostate_lab
    # Kidneys, Supplement A Eq 9: fed by glomerular filtration, not by PS.
    d/dt(pint_kidney_unl) <- - kon * pint_kidney_unl * kidney_target_unbound / vi_kidney +
      koff * rp_kidney_unl +
      f_fil * (pv_kidney_unl / vv_kidney - pint_kidney_unl / vi_kidney) + kdecay_physical * pint_kidney_lab
    d/dt(pint_muscle_unl) <- ps_muscle * (pv_muscle_unl / vv_muscle - pint_muscle_unl / vi_muscle) + kdecay_physical * pint_muscle_lab
    d/dt(pint_lungs_unl) <- ps_lungs * (pv_lungs_unl / vv_lungs - pint_lungs_unl / vi_lungs) + kdecay_physical * pint_lungs_lab
    d/dt(pint_bone_unl) <- ps_bone * (pv_bone_unl / vv_bone - pint_bone_unl / vi_bone) + kdecay_physical * pint_bone_lab
    d/dt(pint_redmarrow_unl) <- ps_redmarrow * (pv_redmarrow_unl / vv_redmarrow - pint_redmarrow_unl / vi_redmarrow) + kdecay_physical * pint_redmarrow_lab
    d/dt(pint_skin_unl) <- ps_skin * (pv_skin_unl / vv_skin - pint_skin_unl / vi_skin) + kdecay_physical * pint_skin_lab
    d/dt(pint_adipose_unl) <- ps_adipose * (pv_adipose_unl / vv_adipose - pint_adipose_unl / vi_adipose) + kdecay_physical * pint_adipose_lab
    d/dt(pint_heart_unl) <- ps_heart * (pv_heart_unl / vv_heart - pint_heart_unl / vi_heart) + kdecay_physical * pint_heart_lab
    d/dt(pint_rest_unl) <- ps_rest * (pv_rest_unl / vv_rest - pint_rest_unl / vi_rest) + kdecay_physical * pint_rest_lab

    # Unspecific uptake into the proximal tubular cells, Supplement A Eq 12
    d/dt(pintra_kidney_unl) <- f_reab * (pint_kidney_unl / vi_kidney - pintra_kidney_unl / vintra_kidney) + kdecay_physical * pintra_kidney_lab

    # Cumulative urinary excretion (bookkeeping state, not in the paper; it
    # collects the excreted fraction f_ex of the filtered load so that mass
    # balance can be checked).
    d/dt(urine_unl) <- f_exc * pint_kidney_unl / vi_kidney + kdecay_physical * urine_lab

    # Cumulative peptide lost by release from the internalised pool. Supplement A Eq 2
    # gives release no destination compartment, so released peptide and 177Lu
    # leave the body. Bookkeeping state, not in the paper; it closes the mass
    # balance exactly.
    d/dt(cleared_unl) <-
      krel_tumor1 * pintern_tumor1_unl + krel_tumor2 * pintern_tumor2_unl +
      krel_tumorrest * pintern_tumorrest_unl + krel_salgland * pintern_salgland_unl +
      krel_liver * pintern_liver_unl + krel_spleen * pintern_spleen_unl +
      krel_gi * pintern_gi_unl + krel_prostate * pintern_prostate_unl +
      krel_kidney * pintern_kidney_unl + kdecay_physical * cleared_lab

    # Peptide bound to PSMA on the cell surface, Supplement A Eq 3
    d/dt(rp_tumor1_unl) <- kon * pint_tumor1_unl * tumor1_target_unbound / vi_tumor1 -
      (koff + kint) * rp_tumor1_unl + kdecay_physical * rp_tumor1_lab
    d/dt(rp_tumor2_unl) <- kon * pint_tumor2_unl * tumor2_target_unbound / vi_tumor2 -
      (koff + kint) * rp_tumor2_unl + kdecay_physical * rp_tumor2_lab
    d/dt(rp_tumorrest_unl) <- kon * pint_tumorrest_unl * tumorrest_target_unbound / vi_tumorrest -
      (koff + kint) * rp_tumorrest_unl + kdecay_physical * rp_tumorrest_lab
    d/dt(rp_salgland_unl) <- kon * pint_salgland_unl * salgland_target_unbound / vi_salgland -
      (koff + kint) * rp_salgland_unl + kdecay_physical * rp_salgland_lab
    d/dt(rp_liver_unl) <- kon * pint_liver_unl * liver_target_unbound / vi_liver -
      (koff + kint) * rp_liver_unl + kdecay_physical * rp_liver_lab
    d/dt(rp_spleen_unl) <- kon * pint_spleen_unl * spleen_target_unbound / vi_spleen -
      (koff + kint) * rp_spleen_unl + kdecay_physical * rp_spleen_lab
    d/dt(rp_gi_unl) <- kon * pint_gi_unl * gi_target_unbound / vi_gi -
      (koff + kint) * rp_gi_unl + kdecay_physical * rp_gi_lab
    d/dt(rp_prostate_unl) <- kon * pint_prostate_unl * prostate_target_unbound / vi_prostate -
      (koff + kint) * rp_prostate_unl + kdecay_physical * rp_prostate_lab
    d/dt(rp_kidney_unl) <- kon * pint_kidney_unl * kidney_target_unbound / vi_kidney -
      (koff + kint) * rp_kidney_unl + kdecay_physical * rp_kidney_lab

    # Internalised peptide, Supplement A Eq 2. Released peptide and free 177Lu are
    # assumed cleared from the body directly, so release is a pure sink.
    d/dt(pintern_tumor1_unl) <- kint * rp_tumor1_unl - krel_tumor1 * pintern_tumor1_unl + kdecay_physical * pintern_tumor1_lab
    d/dt(pintern_tumor2_unl) <- kint * rp_tumor2_unl - krel_tumor2 * pintern_tumor2_unl + kdecay_physical * pintern_tumor2_lab
    d/dt(pintern_tumorrest_unl) <- kint * rp_tumorrest_unl - krel_tumorrest * pintern_tumorrest_unl + kdecay_physical * pintern_tumorrest_lab
    d/dt(pintern_salgland_unl) <- kint * rp_salgland_unl - krel_salgland * pintern_salgland_unl + kdecay_physical * pintern_salgland_lab
    d/dt(pintern_liver_unl) <- kint * rp_liver_unl - krel_liver * pintern_liver_unl + kdecay_physical * pintern_liver_lab
    d/dt(pintern_spleen_unl) <- kint * rp_spleen_unl - krel_spleen * pintern_spleen_unl + kdecay_physical * pintern_spleen_lab
    d/dt(pintern_gi_unl) <- kint * rp_gi_unl - krel_gi * pintern_gi_unl + kdecay_physical * pintern_gi_lab
    d/dt(pintern_prostate_unl) <- kint * rp_prostate_unl - krel_prostate * pintern_prostate_unl + kdecay_physical * pintern_prostate_lab
    d/dt(pintern_kidney_unl) <- kint * rp_kidney_unl - krel_kidney * pintern_kidney_unl + kdecay_physical * pintern_kidney_lab

    # =====================================================================
    # 5. Dosimetry (Eqs. 3-5; Supplement A Eqs. 14-18; Supplemental Table
    #    A2). Self-dose only, from the labelled peptide in the region's own
    #    compartments (protein-bound serum peptide neglected, Supplement B).
    # =====================================================================
    # Activity per nmol of labelled peptide, A = lambda * N: lambda_phy in
    # 1/min, Avogadro's number, 1e-9 mol/nmol, 1e-6 MBq/Bq (MBq/nmol).
    asp_label <- kdecay_physical / 60 * 6.02214076e23 * 1e-9 * 1e-6
    act_tumor1    <- (pv_tumor1_lab + pint_tumor1_lab + rp_tumor1_lab + pintern_tumor1_lab) * asp_label
    act_tumor2    <- (pv_tumor2_lab + pint_tumor2_lab + rp_tumor2_lab + pintern_tumor2_lab) * asp_label
    act_tumorrest <- (pv_tumorrest_lab + pint_tumorrest_lab + rp_tumorrest_lab + pintern_tumorrest_lab) * asp_label
    act_kidney    <- (pv_kidney_lab + pint_kidney_lab + rp_kidney_lab + pintern_kidney_lab + pintra_kidney_lab) * asp_label

    # Tumour dose factor: sphere fit to OLINDA/EXM 177Lu unit-density
    # spheres, S = 82.81/m + 1.21/m^(2/3) - 0.11/m^(1/3) with m the mass in
    # g (Supplemental Table A2, footnote a). Its value at 1 g (83.9) is the
    # 177Lu non-penetrating energy per decay deposited in 1 g in mGy/(MBq*h),
    # so it is converted to Gy/(MBq*min). The dose factors are constant
    # during therapy (Tumor Effect Model), evaluated at the lesion volume at
    # the start of the therapy infusion (exponential growth since the PET/CT).
    tther_start <- tfirst(pven_lab)
    tther <- tther_start
    if (is.na(tther_start)) tther <- t
    mass_tumor1    <- ORGVOL_TUMOR1 * exp(kgrow_tumor1 * tther)
    mass_tumor2    <- ORGVOL_TUMOR2 * exp(kgrow_tumor2 * tther)
    mass_tumorrest <- ORGVOL_TUMORREST * exp(kgrow_tumorrest * tther)
    s_tumor1    <- (82.81 / mass_tumor1 + 1.21 / mass_tumor1^(2 / 3) - 0.11 / mass_tumor1^(1 / 3)) / 1000 / 60
    s_tumor2    <- (82.81 / mass_tumor2 + 1.21 / mass_tumor2^(2 / 3) - 0.11 / mass_tumor2^(1 / 3)) / 1000 / 60
    s_tumorrest <- (82.81 / mass_tumorrest + 1.21 / mass_tumorrest^(2 / 3) - 0.11 / mass_tumorrest^(1 / 3)) / 1000 / 60
    # Kidney dose factor, Gy/(MBq*min), scaled from the 299 g reference
    # kidney to the measured kidney volume (Supplemental Table A2).
    s_kidney <- 4.82e-6 * 0.299 / vtot_kidney

    # Absorbed dose rates (Eq. 4), Gy/min
    doserate_tumor1    <- act_tumor1 * s_tumor1
    doserate_tumor2    <- act_tumor2 * s_tumor2
    doserate_tumorrest <- act_tumorrest * s_tumorrest
    doserate_kidney    <- act_kidney * s_kidney

    # Absorbed dose (Eq. 5): absdose = integral of the dose rate.
    # Lea-Catcheside factor (Eq. 3): repair = integral over w of
    # Ddot(w)*exp(-mu*(t - w)), and lqint = integral of Ddot(t)*repair(t),
    # so G*D^2 = 2*lqint and BED = D + 2*lqint/(alpha/beta) (Eq. 2).
    d/dt(absdose_tumor1)    <- doserate_tumor1
    d/dt(repair_tumor1)     <- doserate_tumor1 - krepair_tumor * repair_tumor1
    d/dt(lqint_tumor1)      <- doserate_tumor1 * repair_tumor1
    d/dt(absdose_tumor2)    <- doserate_tumor2
    d/dt(repair_tumor2)     <- doserate_tumor2 - krepair_tumor * repair_tumor2
    d/dt(lqint_tumor2)      <- doserate_tumor2 * repair_tumor2
    d/dt(absdose_tumorrest) <- doserate_tumorrest
    d/dt(repair_tumorrest)  <- doserate_tumorrest - krepair_tumor * repair_tumorrest
    d/dt(lqint_tumorrest)   <- doserate_tumorrest * repair_tumorrest
    d/dt(absdose_kidney)    <- doserate_kidney
    d/dt(repair_kidney)     <- doserate_kidney - krepair_kidney * repair_kidney
    d/dt(lqint_kidney)      <- doserate_kidney * repair_kidney

    # =====================================================================
    # 6. Outputs.
    # =====================================================================
    # Labelled-peptide content of each region (nmol): the tumour and kidney
    # sums are the dosimetry activities above divided by asp_label.
    Ptumor1    <- act_tumor1 / asp_label
    Ptumor2    <- act_tumor2 / asp_label
    Ptumorrest <- act_tumorrest / asp_label
    Pkidney    <- act_kidney / asp_label
    Psalgland  <- pv_salgland_lab + pint_salgland_lab + rp_salgland_lab + pintern_salgland_lab
    # Labelled peptide in the body: every labelled state except the
    # cumulative urine and release sinks.
    Pbody <- pven_lab + part_lab + pprp_lab + pintra_kidney_lab +
      pv_tumor1_lab + pv_tumor2_lab + pv_tumorrest_lab +
      pv_salgland_lab + pv_liver_lab + pv_spleen_lab +
      pv_gi_lab + pv_prostate_lab + pv_kidney_lab +
      pv_muscle_lab + pv_lungs_lab + pv_bone_lab +
      pv_redmarrow_lab + pv_skin_lab + pv_adipose_lab +
      pv_heart_lab + pv_rest_lab + pv_brain_lab +
      pint_tumor1_lab + pint_tumor2_lab + pint_tumorrest_lab +
      pint_salgland_lab + pint_liver_lab + pint_spleen_lab +
      pint_gi_lab + pint_prostate_lab + pint_kidney_lab +
      pint_muscle_lab + pint_lungs_lab + pint_bone_lab +
      pint_redmarrow_lab + pint_skin_lab + pint_adipose_lab +
      pint_heart_lab + pint_rest_lab + rp_tumor1_lab +
      rp_tumor2_lab + rp_tumorrest_lab + rp_salgland_lab +
      rp_liver_lab + rp_spleen_lab + rp_gi_lab +
      rp_prostate_lab + rp_kidney_lab + pintern_tumor1_lab +
      pintern_tumor2_lab + pintern_tumorrest_lab + pintern_salgland_lab +
      pintern_liver_lab + pintern_spleen_lab + pintern_gi_lab +
      pintern_prostate_lab + pintern_kidney_lab
    Cc <- pven_lab / vv_ven
    # Fraction of PSMA sites occupied (labelled plus unlabelled) in the two lesions.
    occ_tumor1 <- (rp_tumor1_lab + rp_tumor1_unl) / r0_tumor1
    occ_tumor2 <- (rp_tumor2_lab + rp_tumor2_unl) / r0_tumor2
  })
}
