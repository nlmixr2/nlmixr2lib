Hadjigeorgiou_2026_abscopal_mouse_qsp <- function() {
  description <- paste(
    "PBPK-QSP. Preclinical (mouse). Whole-body physiologically based",
    "pharmacokinetic and quantitative systems pharmacology model of localized",
    "radiotherapy and the abscopal effect in mice bearing bilateral",
    "subcutaneous flank B16F10GP melanoma tumors (T1 local, T2 distant).",
    "Tracks 6 circulating immune cell populations (dendritic cells, M1/M2",
    "macrophages, regulatory T cells, effector CD8+ T cells, and",
    "antigen-presenting cells) across blood circulation and 12 anatomical",
    "compartments (10 organs plus 2 growing tumors, each split into vascular",
    "and extravascular sub-compartments), naive CD8+ T cells in lymph nodes,",
    "viable and dead tumor cells in both tumors, and dynamic extravascular",
    "tumor volumes (157 ODEs total). Radiotherapy acts via linear-quadratic",
    "cell killing on T1 (10 Gy on day 10) and optionally on tumor-draining",
    "lymph nodes (3 Gy on days 10, 13, and 16), controlled by fixed scenario",
    "switches rt_tumor_on and rt_ln_on (defaulting to untreated Control).",
    "Deterministic QSP model calibrated by 50-replicate bootstrap genetic",
    "algorithm optimization; no IIV or residual error is encoded. Parameter",
    "defaults use the peak-probability estimates of Supplementary Table 2",
    "and the physiological constants of Supplementary Table 3 and the",
    "authors' Zenodo COMSOL script. Solve with method = 'cvode',",
    "rtol = 1e-8, atol = 1e-12, and evid = 2 events spanning the 5-minute",
    "radiotherapy pulses.",
    sep = " "
  )
  reference <- paste(
    "Hadjigeorgiou AG, Roussakis Y, Zamboglou C, Stylianopoulos T (2026).",
    "Mechanistic mathematical modeling of abscopal effect reveals mechanisms",
    "of off-target tumor response. Front Immunol 17:1769229.",
    "doi:10.3389/fimmu.2026.1769229. PMID: 41918750; PMCID: PMC13033604.",
    "Model equations and fixed physiological parameters from Supplementary",
    "Material (Equations 1-8, Supplementary Tables 1-3) and the authors'",
    "Zenodo deposit (doi:10.5281/zenodo.18624161, Abscopal_model.pdf and",
    "bootstrap_optimum_parameters.csv).",
    sep = " "
  )
  vignette <- "Hadjigeorgiou_2026_abscopal_mouse_qsp"

  units <- list(
    time = "day",
    dosing = "none (radiotherapy scenario switches rt_tumor_on and rt_ln_on; dose_radio in Gy)",
    concentration = "cm^3 (tumor volume) and cells/cm^3 (immune cell density)"
  )

  covariateData <- list()

  # All 157 ODE states represent paper-mechanistic PBPK-QSP immune-cell
  # populations, tumor cell counts, and tumor interstitial volumes across
  # 10 organs, blood, and 2 bilateral tumors; none maps to a canonical
  # small-molecule PK compartment role.
  compartmentData <- list(
    dc_v_blood = list(
      analyte = "free circulating dendritic cells (DC) in blood circulation",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    dc_v_bone = list(
      analyte = "dendritic cells (DC) in bone marrow vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    dc_i_bone = list(
      analyte = "dendritic cells (DC) in bone marrow extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    dc_v_heart = list(
      analyte = "dendritic cells (DC) in heart vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    dc_i_heart = list(
      analyte = "dendritic cells (DC) in heart extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    dc_v_kidney = list(
      analyte = "dendritic cells (DC) in kidney vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    dc_i_kidney = list(
      analyte = "dendritic cells (DC) in kidney extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    dc_v_liver = list(
      analyte = "dendritic cells (DC) in liver vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    dc_i_liver = list(
      analyte = "dendritic cells (DC) in liver extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    dc_v_lung = list(
      analyte = "dendritic cells (DC) in lung vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    dc_i_lung = list(
      analyte = "dendritic cells (DC) in lung extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    dc_v_muscle = list(
      analyte = "dendritic cells (DC) in muscle vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    dc_i_muscle = list(
      analyte = "dendritic cells (DC) in muscle extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    dc_v_skin = list(
      analyte = "dendritic cells (DC) in skin vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    dc_i_skin = list(
      analyte = "dendritic cells (DC) in skin extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    dc_v_spleen = list(
      analyte = "dendritic cells (DC) in spleen vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    dc_i_spleen = list(
      analyte = "dendritic cells (DC) in spleen extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    dc_v_gi = list(
      analyte = "dendritic cells (DC) in gastrointestinal tract vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    dc_i_gi = list(
      analyte = "dendritic cells (DC) in gastrointestinal tract extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    dc_v_lnode = list(
      analyte = "dendritic cells (DC) in lymph nodes vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    dc_i_lnode = list(
      analyte = "dendritic cells (DC) in lymph nodes extravascular space",
      units = "cells/cm^3",
      specimen = "lymph",
      verified = TRUE
    ),
    apc_v_blood = list(
      analyte = "free circulating antigen-presenting cells (APC) in blood circulation",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    apc_v_bone = list(
      analyte = "antigen-presenting cells (APC) in bone marrow vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    apc_i_bone = list(
      analyte = "antigen-presenting cells (APC) in bone marrow extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    apc_v_heart = list(
      analyte = "antigen-presenting cells (APC) in heart vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    apc_i_heart = list(
      analyte = "antigen-presenting cells (APC) in heart extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    apc_v_kidney = list(
      analyte = "antigen-presenting cells (APC) in kidney vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    apc_i_kidney = list(
      analyte = "antigen-presenting cells (APC) in kidney extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    apc_v_liver = list(
      analyte = "antigen-presenting cells (APC) in liver vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    apc_i_liver = list(
      analyte = "antigen-presenting cells (APC) in liver extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    apc_v_lung = list(
      analyte = "antigen-presenting cells (APC) in lung vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    apc_i_lung = list(
      analyte = "antigen-presenting cells (APC) in lung extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    apc_v_muscle = list(
      analyte = "antigen-presenting cells (APC) in muscle vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    apc_i_muscle = list(
      analyte = "antigen-presenting cells (APC) in muscle extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    apc_v_skin = list(
      analyte = "antigen-presenting cells (APC) in skin vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    apc_i_skin = list(
      analyte = "antigen-presenting cells (APC) in skin extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    apc_v_spleen = list(
      analyte = "antigen-presenting cells (APC) in spleen vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    apc_i_spleen = list(
      analyte = "antigen-presenting cells (APC) in spleen extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    apc_v_gi = list(
      analyte = "antigen-presenting cells (APC) in gastrointestinal tract vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    apc_i_gi = list(
      analyte = "antigen-presenting cells (APC) in gastrointestinal tract extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    apc_v_lnode = list(
      analyte = "antigen-presenting cells (APC) in lymph nodes vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    apc_i_lnode = list(
      analyte = "antigen-presenting cells (APC) in lymph nodes extravascular space",
      units = "cells/cm^3",
      specimen = "lymph",
      verified = TRUE
    ),
    te1_v_blood = list(
      analyte = "free circulating tumor-specific effector CD8+ T cells (TE1) in blood circulation",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    te1_v_bone = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in bone marrow vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    te1_i_bone = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in bone marrow extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    te1_v_heart = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in heart vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    te1_i_heart = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in heart extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    te1_v_kidney = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in kidney vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    te1_i_kidney = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in kidney extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    te1_v_liver = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in liver vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    te1_i_liver = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in liver extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    te1_v_lung = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in lung vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    te1_i_lung = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in lung extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    te1_v_muscle = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in muscle vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    te1_i_muscle = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in muscle extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    te1_v_skin = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in skin vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    te1_i_skin = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in skin extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    te1_v_spleen = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in spleen vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    te1_i_spleen = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in spleen extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    te1_v_gi = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in gastrointestinal tract vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    te1_i_gi = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in gastrointestinal tract extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    te1_v_lnode = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in lymph nodes vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    te1_i_lnode = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in lymph nodes extravascular space",
      units = "cells/cm^3",
      specimen = "lymph",
      verified = TRUE
    ),
    tn_i_lnode = list(
      analyte = "naive CD8+ T cells (TN) in lymph node extravascular space",
      units = "cells/cm^3",
      specimen = "lymph",
      verified = TRUE
    ),
    m1_v_blood = list(
      analyte = "free circulating M1 macrophages in blood circulation",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m1_v_bone = list(
      analyte = "M1 macrophages in bone marrow vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m1_i_bone = list(
      analyte = "M1 macrophages in bone marrow extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m1_v_heart = list(
      analyte = "M1 macrophages in heart vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m1_i_heart = list(
      analyte = "M1 macrophages in heart extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m1_v_kidney = list(
      analyte = "M1 macrophages in kidney vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m1_i_kidney = list(
      analyte = "M1 macrophages in kidney extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m1_v_liver = list(
      analyte = "M1 macrophages in liver vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m1_i_liver = list(
      analyte = "M1 macrophages in liver extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m1_v_lung = list(
      analyte = "M1 macrophages in lung vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m1_i_lung = list(
      analyte = "M1 macrophages in lung extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m1_v_muscle = list(
      analyte = "M1 macrophages in muscle vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m1_i_muscle = list(
      analyte = "M1 macrophages in muscle extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m1_v_skin = list(
      analyte = "M1 macrophages in skin vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m1_i_skin = list(
      analyte = "M1 macrophages in skin extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m1_v_spleen = list(
      analyte = "M1 macrophages in spleen vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m1_i_spleen = list(
      analyte = "M1 macrophages in spleen extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m1_v_gi = list(
      analyte = "M1 macrophages in gastrointestinal tract vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m1_i_gi = list(
      analyte = "M1 macrophages in gastrointestinal tract extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m1_v_lnode = list(
      analyte = "M1 macrophages in lymph nodes vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m1_i_lnode = list(
      analyte = "M1 macrophages in lymph nodes extravascular space",
      units = "cells/cm^3",
      specimen = "lymph",
      verified = TRUE
    ),
    m2_v_blood = list(
      analyte = "free circulating M2 macrophages in blood circulation",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m2_v_bone = list(
      analyte = "M2 macrophages in bone marrow vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m2_i_bone = list(
      analyte = "M2 macrophages in bone marrow extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m2_v_heart = list(
      analyte = "M2 macrophages in heart vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m2_i_heart = list(
      analyte = "M2 macrophages in heart extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m2_v_kidney = list(
      analyte = "M2 macrophages in kidney vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m2_i_kidney = list(
      analyte = "M2 macrophages in kidney extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m2_v_liver = list(
      analyte = "M2 macrophages in liver vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m2_i_liver = list(
      analyte = "M2 macrophages in liver extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m2_v_lung = list(
      analyte = "M2 macrophages in lung vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m2_i_lung = list(
      analyte = "M2 macrophages in lung extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m2_v_muscle = list(
      analyte = "M2 macrophages in muscle vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m2_i_muscle = list(
      analyte = "M2 macrophages in muscle extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m2_v_skin = list(
      analyte = "M2 macrophages in skin vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m2_i_skin = list(
      analyte = "M2 macrophages in skin extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m2_v_spleen = list(
      analyte = "M2 macrophages in spleen vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m2_i_spleen = list(
      analyte = "M2 macrophages in spleen extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m2_v_gi = list(
      analyte = "M2 macrophages in gastrointestinal tract vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m2_i_gi = list(
      analyte = "M2 macrophages in gastrointestinal tract extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    m2_v_lnode = list(
      analyte = "M2 macrophages in lymph nodes vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    m2_i_lnode = list(
      analyte = "M2 macrophages in lymph nodes extravascular space",
      units = "cells/cm^3",
      specimen = "lymph",
      verified = TRUE
    ),
    treg_v_blood = list(
      analyte = "free circulating regulatory T cells (Treg) in blood circulation",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    treg_v_bone = list(
      analyte = "regulatory T cells (Treg) in bone marrow vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    treg_i_bone = list(
      analyte = "regulatory T cells (Treg) in bone marrow extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    treg_v_heart = list(
      analyte = "regulatory T cells (Treg) in heart vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    treg_i_heart = list(
      analyte = "regulatory T cells (Treg) in heart extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    treg_v_kidney = list(
      analyte = "regulatory T cells (Treg) in kidney vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    treg_i_kidney = list(
      analyte = "regulatory T cells (Treg) in kidney extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    treg_v_liver = list(
      analyte = "regulatory T cells (Treg) in liver vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    treg_i_liver = list(
      analyte = "regulatory T cells (Treg) in liver extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    treg_v_lung = list(
      analyte = "regulatory T cells (Treg) in lung vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    treg_i_lung = list(
      analyte = "regulatory T cells (Treg) in lung extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    treg_v_muscle = list(
      analyte = "regulatory T cells (Treg) in muscle vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    treg_i_muscle = list(
      analyte = "regulatory T cells (Treg) in muscle extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    treg_v_skin = list(
      analyte = "regulatory T cells (Treg) in skin vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    treg_i_skin = list(
      analyte = "regulatory T cells (Treg) in skin extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    treg_v_spleen = list(
      analyte = "regulatory T cells (Treg) in spleen vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    treg_i_spleen = list(
      analyte = "regulatory T cells (Treg) in spleen extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    treg_v_gi = list(
      analyte = "regulatory T cells (Treg) in gastrointestinal tract vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    treg_i_gi = list(
      analyte = "regulatory T cells (Treg) in gastrointestinal tract extravascular space",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    treg_v_lnode = list(
      analyte = "regulatory T cells (Treg) in lymph nodes vascular space",
      units = "cells/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    treg_i_lnode = list(
      analyte = "regulatory T cells (Treg) in lymph nodes extravascular space",
      units = "cells/cm^3",
      specimen = "lymph",
      verified = TRUE
    ),
    m_i_tumor1 = list(
      analyte = "viable tumor cells (Tv) in tumor 1 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    m_i_tumor_dead1 = list(
      analyte = "dead tumor cells (Td) in tumor 1 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    m_dc_v_tumor1 = list(
      analyte = "dendritic cells (DC) in tumor 1 vascular space",
      units = "cells",
      specimen = "whole blood",
      verified = TRUE
    ),
    m_dc_i_tumor1 = list(
      analyte = "dendritic cells (DC) in tumor 1 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    m_apc_v_tumor1 = list(
      analyte = "antigen-presenting cells (APC) in tumor 1 vascular space",
      units = "cells",
      specimen = "whole blood",
      verified = TRUE
    ),
    m_apc_i_tumor1 = list(
      analyte = "antigen-presenting cells (APC) in tumor 1 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    m_te1_v_tumor1 = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in tumor 1 vascular space",
      units = "cells",
      specimen = "whole blood",
      verified = TRUE
    ),
    m_te1_i_tumor1 = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in tumor 1 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    m_m1_v_tumor1 = list(
      analyte = "M1 macrophages in tumor 1 vascular space",
      units = "cells",
      specimen = "whole blood",
      verified = TRUE
    ),
    m_m1_i_tumor1 = list(
      analyte = "M1 macrophages in tumor 1 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    m_m2_v_tumor1 = list(
      analyte = "M2 macrophages in tumor 1 vascular space",
      units = "cells",
      specimen = "whole blood",
      verified = TRUE
    ),
    m_m2_i_tumor1 = list(
      analyte = "M2 macrophages in tumor 1 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    m_treg_v_tumor1 = list(
      analyte = "regulatory T cells (Treg) in tumor 1 vascular space",
      units = "cells",
      specimen = "whole blood",
      verified = TRUE
    ),
    m_treg_i_tumor1 = list(
      analyte = "regulatory T cells (Treg) in tumor 1 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    m_i_tumor2 = list(
      analyte = "viable tumor cells (Tv) in tumor 2 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    m_i_tumor_dead2 = list(
      analyte = "dead tumor cells (Td) in tumor 2 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    m_dc_v_tumor2 = list(
      analyte = "dendritic cells (DC) in tumor 2 vascular space",
      units = "cells",
      specimen = "whole blood",
      verified = TRUE
    ),
    m_dc_i_tumor2 = list(
      analyte = "dendritic cells (DC) in tumor 2 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    m_apc_v_tumor2 = list(
      analyte = "antigen-presenting cells (APC) in tumor 2 vascular space",
      units = "cells",
      specimen = "whole blood",
      verified = TRUE
    ),
    m_apc_i_tumor2 = list(
      analyte = "antigen-presenting cells (APC) in tumor 2 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    m_te1_v_tumor2 = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in tumor 2 vascular space",
      units = "cells",
      specimen = "whole blood",
      verified = TRUE
    ),
    m_te1_i_tumor2 = list(
      analyte = "tumor-specific effector CD8+ T cells (TE1) in tumor 2 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    m_m1_v_tumor2 = list(
      analyte = "M1 macrophages in tumor 2 vascular space",
      units = "cells",
      specimen = "whole blood",
      verified = TRUE
    ),
    m_m1_i_tumor2 = list(
      analyte = "M1 macrophages in tumor 2 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    m_m2_v_tumor2 = list(
      analyte = "M2 macrophages in tumor 2 vascular space",
      units = "cells",
      specimen = "whole blood",
      verified = TRUE
    ),
    m_m2_i_tumor2 = list(
      analyte = "M2 macrophages in tumor 2 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    m_treg_v_tumor2 = list(
      analyte = "regulatory T cells (Treg) in tumor 2 vascular space",
      units = "cells",
      specimen = "whole blood",
      verified = TRUE
    ),
    m_treg_i_tumor2 = list(
      analyte = "regulatory T cells (Treg) in tumor 2 extravascular space",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    v_i_tumor1 = list(
      analyte = "tumor 1 extravascular (interstitial) volume",
      units = "cm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    v_i_tumor2 = list(
      analyte = "tumor 2 extravascular (interstitial) volume",
      units = "cm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  paper_specific_compartments <- names(compartmentData)
  paper_specific_parameters <- c(
    "bc_v_max_blood",
    "bmc_i_max_bone",
    "c_tumor0",
    "c_tumor_max",
    "dc_i_bone0",
    "dc_i_lnode0",
    "dc_i_spleen0",
    "dc_v_max_blood",
    "f_recirc_apc_lnode",
    "f_recirc_te1_lnode",
    "f_recirc_phagocyte_tumor",
    "dose_radio",
    "dose_radio_im",
    "dt_radio",
    "im_i_max_other",
    "j_dc_tumor",
    "j_m1_tumor",
    "j_m2_tumor",
    "j_organ",
    "j_te1_tumor",
    "j_treg_tumor",
    "k_sup_m2_apc",
    "k_sup_m2_te1",
    "k_sup_treg_apc",
    "k_sup_treg_te1",
    "l_tumor_ref",
    "la_c_dc",
    "la_c_dead_dc",
    "la_c_dead_m1",
    "la_c_m1",
    "lc_i_max_lnode",
    "lclear_tumor_dead",
    "lk_prol_tn",
    "lk_rc1_ctrl",
    "lk_rc1_rt",
    "lk_tn_ctrl",
    "lk_tn_rt",
    "llg_tumor",
    "m1_i_bone0",
    "m1_i_spleen0",
    "m1_v_max_blood",
    "m2_i_bone0",
    "m2_i_spleen0",
    "m2_v_max_blood",
    "rt_ln_on",
    "rt_tumor_on",
    "t_radio_on",
    "tn0_i_lnode",
    "treg_i_bone0",
    "treg_i_spleen0",
    "treg_v_max_blood",
    "f_maturation_apc_dc",
    "f_maturation_apc_m1",
    "x_m1_to_m2",
    "splenocyte_i_max_spleen"
  )

  population <- list(
    species = "mouse (B16F10GP bilateral subcutaneous melanoma)",
    n_subjects = 24L,
    n_studies = 1L,
    disease_state = "bilateral subcutaneous flank B16F10GP melanoma tumors (T1 local, T2 distant)",
    dose_range = "Control (0 Gy); T1-RT (10 Gy to T1 on day 10); T1-RT + LN-RT (10 Gy to T1 on day 10 plus 3 Gy to tumor-draining lymph nodes on days 10, 13, and 16)",
    notes = "Calibrated against individual mouse tumor growth curves (n = 8 per group across 3 treatment arms; Buchwald et al., ref 35 in Hadjigeorgiou 2026) via 50-replicate bootstrap genetic algorithm optimization. Deterministic PBPK-QSP model; no IIV or residual error."
  )

  ini({
    # =========================================================================
    # 1. Calibrated tumor, immune-interaction, and radiosensitivity parameters
    #    (Supplementary Table 2: 'Value with peak probability' from 50
    #    bootstrap genetic-algorithm refits; optimized in natural-log space).
    # =========================================================================
    llg_tumor <- log(0.432)
    label("Intrinsic tumor growth rate constant (1/day)")  # Supp Table 2: lg_tumor = 0.432 [1/d]

    lv_tumor0 <- log(38.6)
    label("Initial total tumor volume (mm^3)")  # Supp Table 2: V_itumor0 = 38.6 [mm^3] (total V_tumor0 in Abscopal_model.m)

    lclear_tumor_dead <- log(6.77e-9)
    label("Clearance rate constant of dead tumor cell debris (1/day)")  # Supp Table 2: Clear_cdead = 6.77e-9 [d^-1]

    la_c_dc <- log(661)
    label("Phagocytic rate constant of viable tumor cells by DCs and APCs (cm^3/day)")  # Supp Table 2: A_cDC = 661 [cm^3/d]

    la_c_m1 <- log(351)
    label("Phagocytic rate constant of viable tumor cells by M1 macrophages (cm^3/day)")  # Supp Table 2: A_cM1 = 351 [cm^3/d]

    la_c_dead_dc <- log(18.3)
    label("Phagocytic rate constant of dead tumor cells by DCs and APCs (cm^3/day)")  # Supp Table 2: A_cdeadDC = 18.3 [cm^3/d]

    la_c_dead_m1 <- log(99100)
    label("Phagocytic rate constant of dead tumor cells by M1 macrophages (cm^3/day)")  # Supp Table 2: A_cdeadM1 = 99100 [cm^3/d]

    lk_prol_tn <- log(84.8)
    label("Proliferation rate constant of naive CD8+ T cells in lymph nodes (1/day)")  # Supp Table 2: k_prolTN = 84.8 [d^-1]

    lradiosensitivity_linear_cancer <- log(4.28)
    label("Cancer-cell linear-quadratic radiosensitivity first-order parameter alpha (1/Gy)")  # Supp Table 2: a_c = 4.28 [Gy^-1]

    lradiosensitivity_quadratic_cancer <- log(0.17)
    label("Cancer-cell linear-quadratic radiosensitivity second-order parameter beta (1/Gy^2)")  # Supp Table 2: b_c = 0.17 [Gy^-2]

    lradiosensitivity_linear_immune <- log(3.23)
    label("Lymph-node immune-cell linear-quadratic radiosensitivity first-order parameter (1/Gy)")  # Supp Table 2: a_IM = 3.23 [Gy^-1]

    lradiosensitivity_quadratic_immune <- log(39.7)
    label("Lymph-node immune-cell linear-quadratic radiosensitivity second-order parameter (1/Gy^2)")  # Supp Table 2: b_IM bimodal peak at 39.7 and 48.3 [Gy^-2]; both yield S_f_Im < 1e-159 (1 - S_f_Im == 1.0 in IEEE 754 double)

    lk_tn_ctrl <- log(3.33e-5)
    label("Activation rate constant of naive CD8+ T cells in Control arm (cm^3/day)")  # Supp Table 2: k_TN = 3.33e-5 [cm^3/d] for control

    lk_tn_rt <- log(1.68e-4)
    label("Activation rate constant of naive CD8+ T cells in RT arms (cm^3/day)")  # Supp Table 2: k_TN = 1.68e-4 [cm^3/d] for RT

    lk_rc1_ctrl <- log(0.209)
    label("Cytolytic rate constant of effector CD8+ T cells in Control arm (cm^3/day)")  # Supp Table 2: k_rc1 = 0.209 [cm^3/d] for control

    lk_rc1_rt <- log(0.446)
    label("Cytolytic rate constant of effector CD8+ T cells in RT arms (cm^3/day)")  # Supp Table 2: k_rc1 = 0.446 [cm^3/d] for RT

    # =========================================================================
    # 2. Radiotherapy scenario switches and protocol parameters
    #    (Figure 2A, Supplementary Table 3, and Zenodo Abscopal_model.pdf).
    #    Defaults correspond to untreated Control; set rt_tumor_on = 1 for
    #    T1-RT and rt_tumor_on = 1, rt_ln_on = 1 for T1-RT + LN-RT.
    # =========================================================================
    rt_tumor_on <- fixed(0)
    label("Local tumor T1 radiotherapy switch: 0 = Control, 1 = T1-RT (unitless)")  # Abscopal_model.pdf rect1 amplitude; Supp Section 3.1

    rt_ln_on <- fixed(0)
    label("Tumor-draining lymph node radiotherapy switch: 0 = off, 1 = LN-RT (unitless)")  # Abscopal_model.pdf rect2 amplitude; Supp Section 3.1

    dose_radio <- fixed(10)
    label("Local tumor T1 single-fraction radiotherapy dose (Gy)")  # Figure 2A & Abscopal_model.pdf: dose_radio = 10 [Gy] on day 10

    dose_radio_im <- fixed(3)
    label("Lymph node per-fraction radiotherapy dose (Gy)")  # Figure 2A & Abscopal_model.pdf: dose_radio_Im = 3 [Gy] on days 10, 13, 16

    t_radio_on <- fixed(10)
    label("Start time of first radiotherapy fraction (day)")  # Figure 2A & Abscopal_model.pdf: t_radio_on = 10 [d]

    dt_radio <- fixed(5 / 1440)
    label("Active duration of each radiotherapy pulse, 5 min converted to days (day)")  # Supp Table 3: Delta_tau = 5 [min] = 5/1440 [day]

    # =========================================================================
    # 3. Physiological blood flows (Supplementary Table 3 & Abscopal_model.pdf;
    #    converted from cm^3/min to cm^3/day via * 1440).
    # =========================================================================
    q_bone <- fixed(0.17 * 1440)
    label("Bone blood flow rate (cm^3/day)")  # Supp Table 3: Q_bone = 0.17 [cm^3/min]

    q_heart <- fixed(0.28 * 1440)
    label("Heart blood flow rate (cm^3/day)")  # Supp Table 3: Q_heart = 0.28 [cm^3/min]

    q_kidney <- fixed(0.80 * 1440)
    label("Kidney blood flow rate (cm^3/day)")  # Supp Table 3: Q_kidney = 0.80 [cm^3/min]

    q_liver <- fixed(1.10 * 1440)
    label("Liver hepatic-arterial blood flow rate (cm^3/day)")  # Supp Table 3: Q_liver = 1.10 [cm^3/min]

    q_muscle <- fixed(0.80 * 1440)
    label("Muscle blood flow rate (cm^3/day)")  # Supp Table 3: Q_muscle = 0.80 [cm^3/min]

    q_skin <- fixed(1.21 * 1440)
    label("Skin blood flow rate (cm^3/day)")  # Supp Table 3: Q_skin = 1.21 [cm^3/min]

    q_spleen <- fixed(0.05 * 1440)
    label("Spleen blood flow rate (cm^3/day)")  # Supp Table 3: Q_spleen = 0.05 [cm^3/min]

    q_gut <- fixed(0.90 * 1440)
    label("Gastrointestinal tract blood flow rate (cm^3/day)")  # Supp Table 3: Q_gi = 0.90 [cm^3/min]

    q_lnode <- fixed(0.05 * 1440)
    label("Lymph node blood flow rate (cm^3/day)")  # Supp Table 3: Q_lnode = 0.05 [cm^3/min]

    q_tumor_ref <- fixed(0.1 * 1440)
    label("Reference initial tumor blood flow rate (cm^3/day)")  # Abscopal_model.pdf: Q_tumor = 0.1 [cm^3/min]

    # =========================================================================
    # 4. Physiological lymph flows (Supplementary Table 3 & Abscopal_model.pdf;
    #    converted from cm^3/min to cm^3/day via * 1440).
    # =========================================================================
    q_lymph_bone <- fixed(6e-5 * 1440)
    label("Bone lymph flow rate (cm^3/day)")  # Supp Table 3: L_bone = 6e-5 [cm^3/min]

    q_lymph_heart <- fixed(1e-5 * 1440)
    label("Heart lymph flow rate (cm^3/day)")  # Supp Table 3: L_heart = 1e-5 [cm^3/min]

    q_lymph_kidney <- fixed(1.7e-4 * 1440)
    label("Kidney lymph flow rate (cm^3/day)")  # Supp Table 3: L_kidney = 1.7e-4 [cm^3/min]

    q_lymph_liver <- fixed(2e-4 * 1440)
    label("Liver lymph flow rate (cm^3/day)")  # Supp Table 3: L_liver = 2e-4 [cm^3/min]

    q_lymph_lung <- fixed(1e-4 * 1440)
    label("Lung lymph flow rate (cm^3/day)")  # Supp Table 3: L_lung = 1e-4 [cm^3/min]

    q_lymph_muscle <- fixed(6e-4 * 1440)
    label("Muscle lymph flow rate (cm^3/day)")  # Supp Table 3: L_muscle = 6e-4 [cm^3/min]

    q_lymph_skin <- fixed(1e-5 * 1440)
    label("Skin lymph flow rate (cm^3/day)")  # Supp Table 3: L_skin = 1e-5 [cm^3/min]

    q_lymph_spleen <- fixed(2e-6 * 1440)
    label("Spleen lymph flow rate (cm^3/day)")  # Supp Table 3: L_spleen = 2e-6 [cm^3/min]

    q_lymph_gut <- fixed(7e-4 * 1440)
    label("Gastrointestinal tract lymph flow rate (cm^3/day)")  # Supp Table 3: L_gi = 7e-4 [cm^3/min]

    q_lymph_lymph_node <- fixed(1.8e-3 * 1440)
    label("Lymph node lymph flow rate (cm^3/day)")  # Supp Table 3: L_lnode = 1.8e-3 [cm^3/min]

    l_tumor_ref <- fixed(7e-5 * 1440)
    label("Reference initial tumor lymph flow rate (cm^3/day)")  # Abscopal_model.pdf: L_tumor = 7e-5 [cm^3/min]

    # =========================================================================
    # 5. Vascular and interstitial organ volumes (Supplementary Table 3 &
    #    Abscopal_model.pdf, in cm^3).
    # =========================================================================
    v_blood_vascular <- fixed(0.774)
    label("Blood circulation vascular volume (cm^3)")  # Supp Table 3: V_vblood = 0.774 [cm^3]

    v_bone_vascular <- fixed(0.080)
    label("Bone vascular volume (cm^3)")  # Supp Table 3: V_vbone = 0.080 [cm^3]

    v_heart_vascular <- fixed(0.007)
    label("Heart vascular volume (cm^3)")  # Supp Table 3: V_vheart = 0.007 [cm^3]

    v_kidney_vascular <- fixed(0.030)
    label("Kidney vascular volume (cm^3)")  # Supp Table 3: V_vkidney = 0.030 [cm^3]

    v_liver_vascular <- fixed(0.095)
    label("Liver vascular volume (cm^3)")  # Supp Table 3: V_vliver = 0.095 [cm^3]

    v_lung_vascular <- fixed(0.019)
    label("Lung vascular volume (cm^3)")  # Supp Table 3: V_vlung = 0.019 [cm^3]

    v_muscle_vascular <- fixed(0.150)
    label("Muscle vascular volume (cm^3)")  # Supp Table 3: V_vmuscle = 0.150 [cm^3]

    v_skin_vascular <- fixed(0.200)
    label("Skin vascular volume (cm^3)")  # Supp Table 3: V_vskin = 0.200 [cm^3]

    v_spleen_vascular <- fixed(0.010)
    label("Spleen vascular volume (cm^3)")  # Supp Table 3: V_vspleen = 0.010 [cm^3]

    v_gut_vascular <- fixed(0.100)
    label("Gastrointestinal tract vascular volume (cm^3)")  # Supp Table 3: V_vgi = 0.100 [cm^3]

    v_lnode_vascular <- fixed(0.010)
    label("Lymph node vascular volume (cm^3)")  # Supp Table 3: V_vlnode = 0.010 [cm^3]

    v_v_tumor0_ref <- fixed(0.033)
    label("Reference tumor vascular volume defining vascular volume fraction (cm^3)")  # Abscopal_model.pdf: V_v_tumor0_ref = 0.033 [cm^3]

    v_bone_interstitial <- fixed(0.280)
    label("Bone interstitial volume (cm^3)")  # Supp Table 3: V_ibone = 0.280 [cm^3]

    v_heart_interstitial <- fixed(0.019)
    label("Heart interstitial volume (cm^3)")  # Supp Table 3: V_iheart = 0.019 [cm^3]

    v_kidney_interstitial <- fixed(0.101)
    label("Kidney interstitial volume (cm^3)")  # Supp Table 3: V_ikidney = 0.101 [cm^3]

    v_liver_interstitial <- fixed(0.190)
    label("Liver interstitial volume (cm^3)")  # Supp Table 3: V_iliver = 0.190 [cm^3]

    v_lung_interstitial <- fixed(0.057)
    label("Lung interstitial volume (cm^3)")  # Supp Table 3: V_ilung = 0.057 [cm^3]

    v_muscle_interstitial <- fixed(1.032)
    label("Muscle interstitial volume (cm^3)")  # Supp Table 3: V_imuscle = 1.032 [cm^3]

    v_skin_interstitial <- fixed(0.999)
    label("Skin interstitial volume (cm^3)")  # Supp Table 3: V_iskin = 0.999 [cm^3]

    v_spleen_interstitial <- fixed(0.020)
    label("Spleen interstitial volume (cm^3)")  # Supp Table 3: V_ispleen = 0.020 [cm^3]

    v_gut_interstitial <- fixed(0.600)
    label("Gastrointestinal tract interstitial volume (cm^3)")  # Supp Table 3: V_igi = 0.600 [cm^3]

    v_lnode_interstitial <- fixed(0.020)
    label("Lymph node interstitial volume (cm^3)")  # Supp Table 3: V_ilnode = 0.020 [cm^3]

    v_i_tumor0_ref <- fixed(0.258)
    label("Reference tumor interstitial volume defining interstitial volume fraction (cm^3)")  # Abscopal_model.pdf: V_i_tumor0_ref = 0.258 [cm^3]

    # =========================================================================
    # 6. Immune-cell trafficking, recirculation, proliferation, and interaction
    #    constants (Supplementary Table 3 & Abscopal_model.pdf).
    # =========================================================================
    j_organ <- fixed(2.9e-3 * 1440)
    label("Standard immune-cell transmigration rate constant in liver, lung, spleen, and APC lnode/tumor (1/day)")  # Supp Table 3: 2.9e-3 [1/min] * 1440

    j_other <- fixed(0)
    label("Transmigration rate constant in non-extravasating organs (1/day)")  # Abscopal_model.pdf: J = 0 for bone, heart, kidney, muscle, skin, gi, and non-APC lnode

    j_dc_tumor <- fixed(1.6617e-5)
    label("Dendritic cell transmigration rate constant into tumor (1/day)")  # Supp Table 3: J_DCtumor = 1.6617e-5 [1/d]

    j_m1_tumor <- fixed(1.01)
    label("M1 macrophage transmigration rate constant into tumor (1/day)")  # Supp Table 3: J_M1tumor = 1.01 [1/d]

    j_m2_tumor <- fixed(1.0578e-6)
    label("M2 macrophage transmigration rate constant into tumor (1/day)")  # Supp Table 3: J_M2tumor = 1.0578e-6 [1/d]

    j_treg_tumor <- fixed(6024.8322)
    label("Treg transmigration rate constant into tumor (1/day)")  # Supp Table 3: J_Tregtumor = 6024.8322 [1/d]

    j_te1_tumor <- fixed(14.671)
    label("Effector CD8+ T cell transmigration rate constant into tumor (1/day)")  # Supp Table 3: J_TE1tumor = 14.671 [1/d]

    f_recirc_apc_lnode <- fixed(1.8e-8)
    label("Recirculation fraction of APCs from lymph nodes to blood (fraction)")  # Supp Table 3: delta_APClnode = 1.8e-8

    f_recirc_te1_lnode <- fixed(0.00119)
    label("Recirculation fraction of effector CD8+ T cells from lymph nodes to blood (fraction)")  # Supp Table 3: delta_TE1lnode = 0.00119

    f_recirc_phagocyte_tumor <- fixed(0.1)
    label("Recirculation fraction of APC, DC, M1, and M2 from tumor to lymph nodes (fraction)")  # Supp Table 3: delta_*tumor = 0.1 for APC, DC, M1, M2

    f_maturation_apc_dc <- fixed(0.75)
    label("Fraction of phagocytosing DCs maturing into APCs (fraction)")  # Supp Table 3: x_DC = 0.75

    f_maturation_apc_m1 <- fixed(0.75)
    label("Fraction of phagocytosing M1 macrophages maturing into APCs (fraction)")  # Supp Table 3: x_M1 = 0.75

    kgrow_dc_bone <- fixed(6.2)
    label("Dendritic cell proliferation rate constant in bone marrow (1/day)")  # Supp Table 3: phi_DCbone = 6.2 [1/d]

    kgrow_m1_bone <- fixed(6.2)
    label("M1 macrophage proliferation rate constant in bone marrow (1/day)")  # Supp Table 3: phi_M1bone = 6.2 [1/d]

    kgrow_m2_bone <- fixed(0.86)
    label("M2 macrophage proliferation rate constant in bone marrow (1/day)")  # Supp Table 3: phi_M2bone = 0.86 [1/d]

    kgrow_treg_thymos <- fixed(1.736e-2)
    label("Treg thymic proliferation coefficient in lung vasculature (cm^3/day)")  # Supp Table 3 & Abscopal_model.pdf: phi_Treg_thymos = 1.736e-2 [cm^3/d]

    x_m1_to_m2 <- fixed(7.51e-6)
    label("Tumor-induced M1-to-M2 macrophage polarization rate constant (cm^3/day)")  # Supp Table 3: x_M1toM2 = 7.51e-6 [cm^3/d]

    k_sup_m2_te1 <- fixed(3.78)
    label("Suppression rate constant of effector CD8+ T cells by M2 macrophages (cm^3/day)")  # Supp Table 3: k_supM2TE1 = 3.78 [cm^3/d]

    k_sup_treg_te1 <- fixed(4.35e-8)
    label("Suppression rate constant of effector CD8+ T cells by Tregs (cm^3/day)")  # Supp Table 3: k_supTregTE1 = 4.35e-8 [cm^3/d]

    k_sup_m2_apc <- fixed(2.65)
    label("Suppression rate constant of APCs by M2 macrophages (cm^3/day)")  # Supp Table 3: k_supM2APC = 2.65 [cm^3/d]

    k_sup_treg_apc <- fixed(1.86)
    label("Suppression rate constant of APCs by Tregs (cm^3/day)")  # Supp Table 3: k_supTregAPC = 1.86 [cm^3/d]

    # =========================================================================
    # 7. Carrying capacities and baseline cell densities (Abscopal_model.pdf).
    # =========================================================================
    c_tumor0 <- fixed(1e9)
    label("Initial viable tumor cell density (1/cm^3)")  # Abscopal_model.pdf: C_tumor0 = 1e9 [1/cm^3]

    c_tumor_max <- fixed(2e9)
    label("Maximum total cell density in tumor extravascular space (1/cm^3)")  # Abscopal_model.pdf: C_tumor_max = 2e9 [1/cm^3]

    tn0_i_lnode <- fixed(1.47e9)
    label("Baseline naive CD8+ T cell density in lymph nodes (1/cm^3)")  # Abscopal_model.pdf: TN0_i_lnode = 1.47e9 [1/cm^3]

    bc_v_max_blood <- fixed(6e3)
    label("Maximum total immune cell density in lung vasculature (1/cm^3)")  # Abscopal_model.pdf: BC_v_max_blood = 6e3 [1/cm^3]

    splenocyte_i_max_spleen <- fixed(65e7)
    label("Maximum immune cell density in spleen interstitial space (1/cm^3)")  # Abscopal_model.pdf: SC_i_max_spleen = 65e7 [1/cm^3]

    bmc_i_max_bone <- fixed(89.1e6)
    label("Maximum immune cell density in bone marrow interstitial space (1/cm^3)")  # Abscopal_model.pdf: BMC_i_max_bone = 89.1e6 [1/cm^3]

    lc_i_max_lnode <- fixed(5e9)
    label("Maximum immune cell density in lymph node interstitial space (1/cm^3)")  # Abscopal_model.pdf: LC_i_max_bone = 5e9 [1/cm^3]

    im_i_max_other <- fixed(1e6)
    label("Maximum immune cell density in non-lymphoid organ interstitial spaces (1/cm^3)")  # Abscopal_model.pdf: Im_i_max_other = 1e6 [1/cm^3]

    dc_v_max_blood <- fixed(16.5)
    label("Baseline and maximum circulating DC density in blood (1/cm^3)")  # Abscopal_model.pdf: DC_v_max_blood = 0.0165e3 [1/cm^3]

    m1_v_max_blood <- fixed(88.8)
    label("Baseline and maximum circulating M1 macrophage density in blood (1/cm^3)")  # Abscopal_model.pdf: M1_v_max_blood = 0.0888e3 [1/cm^3]

    m2_v_max_blood <- fixed(44.7)
    label("Baseline and maximum circulating M2 macrophage density in blood (1/cm^3)")  # Abscopal_model.pdf: M2_v_max_blood = 0.0447e3 [1/cm^3]

    treg_v_max_blood <- fixed(45.0)
    label("Baseline and maximum circulating Treg density in blood (1/cm^3)")  # Abscopal_model.pdf: Treg_v_max_blood = 0.045e3 [1/cm^3]

    dc_i_bone0 <- fixed(4.45e6)
    label("Initial DC density in bone marrow interstitial space (1/cm^3)")  # Abscopal_model.pdf ge1 initialValueU: 4.45e6 [1/cm^3]

    dc_i_spleen0 <- fixed(1.95e7)
    label("Initial DC density in spleen interstitial space (1/cm^3)")  # Abscopal_model.pdf ge1 initialValueU: 1.95e7 [1/cm^3]

    dc_i_lnode0 <- fixed(37.5e6)
    label("Initial DC density in lymph node interstitial space (1/cm^3)")  # Abscopal_model.pdf ge1 initialValueU: 37.5e6 [1/cm^3]

    m1_i_bone0 <- fixed(3.86e6)
    label("Initial M1 macrophage density in bone marrow interstitial space (1/cm^3)")  # Abscopal_model.pdf ge1 initialValueU: 3.86e6 [1/cm^3]

    m1_i_spleen0 <- fixed(1.09e7)
    label("Initial M1 macrophage density in spleen interstitial space (1/cm^3)")  # Abscopal_model.pdf ge1 initialValueU: 1.09e7 [1/cm^3]

    m2_i_bone0 <- fixed(1.93e6)
    label("Initial M2 macrophage density in bone marrow interstitial space (1/cm^3)")  # Abscopal_model.pdf ge1 initialValueU: 1.93e6 [1/cm^3]

    m2_i_spleen0 <- fixed(5.4e6)
    label("Initial M2 macrophage density in spleen interstitial space (1/cm^3)")  # Abscopal_model.pdf ge1 initialValueU: 5.4e6 [1/cm^3]

    treg_i_bone0 <- fixed(3.3e5)
    label("Initial Treg density in bone marrow interstitial space (1/cm^3)")  # Abscopal_model.pdf ge1 initialValueU: 3.3e5 [1/cm^3]

    treg_i_spleen0 <- fixed(1.63e7)
    label("Initial Treg density in spleen interstitial space (1/cm^3)")  # Abscopal_model.pdf ge1 initialValueU: 1.63e7 [1/cm^3]
  })

  model({
    # =========================================================================
    # 1. Back-transformed calibrated parameters and RT treatment switching
    # =========================================================================
    lg_tumor <- exp(llg_tumor)
    v_tumor0_cm3 <- exp(lv_tumor0) * 1e-3
    clear_tumor_dead <- exp(lclear_tumor_dead)
    a_c_dc <- exp(la_c_dc)
    a_c_m1 <- exp(la_c_m1)
    a_c_dead_dc <- exp(la_c_dead_dc)
    a_c_dead_m1 <- exp(la_c_dead_m1)
    k_prol_tn <- exp(lk_prol_tn)
    radiosensitivity_linear_cancer <- exp(lradiosensitivity_linear_cancer)
    radiosensitivity_quadratic_cancer <- exp(lradiosensitivity_quadratic_cancer)
    radiosensitivity_linear_immune <- exp(lradiosensitivity_linear_immune)
    radiosensitivity_quadratic_immune <- exp(lradiosensitivity_quadratic_immune)

    # RT enhances naive T-cell activation (k_TN) and effector cytolysis (k_rc1)
    # in both T1-RT and T1-RT + LN-RT arms relative to Control (Supp Table 2).
    k_tn <- ifelse(rt_tumor_on > 0, exp(lk_tn_rt), exp(lk_tn_ctrl))
    k_rc1 <- ifelse(rt_tumor_on > 0, exp(lk_rc1_rt), exp(lk_rc1_ctrl))

    # =========================================================================
    # 2. Derived physiological constants and linear-quadratic RT kill rates
    # =========================================================================
    q_liver_in <- q_liver + q_gut - q_lymph_gut + q_spleen - q_lymph_spleen

    vtumor2v_tumor <- v_v_tumor0_ref / (v_i_tumor0_ref + v_v_tumor0_ref)
    vtumor2i_tumor <- 1 - vtumor2v_tumor
    v_v_tumor0 <- v_tumor0_cm3 * vtumor2v_tumor
    v_i_tumor0 <- v_tumor0_cm3 * vtumor2i_tumor
    q_tumor_v <- q_tumor_ref / v_v_tumor0
    l_tumor_i <- l_tumor_ref / v_i_tumor0

    # Linear-quadratic radiotherapy kill rate constants (Supp Eq 6 & Table 1)
    s_f_c <- exp(-radiosensitivity_linear_cancer * dose_radio - radiosensitivity_quadratic_cancer * dose_radio^2)
    k_radio <- (1 - s_f_c) / dt_radio
    s_f_im <- exp(-radiosensitivity_linear_immune * dose_radio_im - radiosensitivity_quadratic_immune * dose_radio_im^2)
    k_radio_im <- (1 - s_f_im) / dt_radio

    # Smooth C2 rectangular pulses matching COMSOL Rectangle rect1 (day 10)
    # and rect2 (days 10, 13, 16) with smooth width dt_radio/10 (half-width
    # hw_r = dt_radio/20). Integral of each pulse equals dt_radio exactly.
    hw_r <- dt_radio / 20
    r_lo <- t_radio_on + hw_r
    r_hi <- t_radio_on + dt_radio + hw_r

    ua0 <- max(-1, min(1, (t - r_lo) / hw_r))
    ub0 <- max(-1, min(1, (t - r_hi) / hw_r))
    rp0 <- (0.5 + 0.9375 * ua0 - 0.625 * ua0^3 + 0.1875 * ua0^5) -
      (0.5 + 0.9375 * ub0 - 0.625 * ub0^3 + 0.1875 * ub0^5)

    ua1 <- max(-1, min(1, ((t - 3) - r_lo) / hw_r))
    ub1 <- max(-1, min(1, ((t - 3) - r_hi) / hw_r))
    rp1 <- (0.5 + 0.9375 * ua1 - 0.625 * ua1^3 + 0.1875 * ua1^5) -
      (0.5 + 0.9375 * ub1 - 0.625 * ub1^3 + 0.1875 * ub1^5)

    ua2 <- max(-1, min(1, ((t - 6) - r_lo) / hw_r))
    ub2 <- max(-1, min(1, ((t - 6) - r_hi) / hw_r))
    rp2 <- (0.5 + 0.9375 * ua2 - 0.625 * ua2^3 + 0.1875 * ua2^5) -
      (0.5 + 0.9375 * ub2 - 0.625 * ub2^3 + 0.1875 * ub2^5)

    rect1_val <- rt_tumor_on * rp0
    rect2_sum <- rt_ln_on * (rp0 + rp1 + rp2)

    # =========================================================================
    # 3. Initial conditions (Abscopal_model.pdf ge1/ge2/ge3 initialValueU)
    # =========================================================================
    dc_v_blood(0) <- dc_v_max_blood
    dc_v_bone(0) <- dc_v_max_blood
    dc_i_bone(0) <- dc_i_bone0
    dc_v_heart(0) <- dc_v_max_blood
    dc_v_kidney(0) <- dc_v_max_blood
    dc_v_liver(0) <- dc_v_max_blood
    dc_v_lung(0) <- dc_v_max_blood
    dc_v_muscle(0) <- dc_v_max_blood
    dc_v_skin(0) <- dc_v_max_blood
    dc_v_spleen(0) <- dc_v_max_blood
    dc_i_spleen(0) <- dc_i_spleen0
    dc_v_gi(0) <- dc_v_max_blood
    dc_v_lnode(0) <- dc_v_max_blood
    dc_i_lnode(0) <- dc_i_lnode0

    tn_i_lnode(0) <- tn0_i_lnode

    m1_v_blood(0) <- m1_v_max_blood
    m1_v_bone(0) <- m1_v_max_blood
    m1_i_bone(0) <- m1_i_bone0
    m1_v_heart(0) <- m1_v_max_blood
    m1_v_kidney(0) <- m1_v_max_blood
    m1_v_liver(0) <- m1_v_max_blood
    m1_v_lung(0) <- m1_v_max_blood
    m1_v_muscle(0) <- m1_v_max_blood
    m1_v_skin(0) <- m1_v_max_blood
    m1_v_spleen(0) <- m1_v_max_blood
    m1_i_spleen(0) <- m1_i_spleen0
    m1_v_gi(0) <- m1_v_max_blood
    m1_v_lnode(0) <- m1_v_max_blood

    m2_v_blood(0) <- m2_v_max_blood
    m2_v_bone(0) <- m2_v_max_blood
    m2_i_bone(0) <- m2_i_bone0
    m2_v_heart(0) <- m2_v_max_blood
    m2_v_kidney(0) <- m2_v_max_blood
    m2_v_liver(0) <- m2_v_max_blood
    m2_v_lung(0) <- m2_v_max_blood
    m2_v_muscle(0) <- m2_v_max_blood
    m2_v_skin(0) <- m2_v_max_blood
    m2_v_spleen(0) <- m2_v_max_blood
    m2_i_spleen(0) <- m2_i_spleen0
    m2_v_gi(0) <- m2_v_max_blood
    m2_v_lnode(0) <- m2_v_max_blood

    treg_v_blood(0) <- treg_v_max_blood
    treg_v_bone(0) <- treg_v_max_blood
    treg_i_bone(0) <- treg_i_bone0
    treg_v_heart(0) <- treg_v_max_blood
    treg_v_kidney(0) <- treg_v_max_blood
    treg_v_liver(0) <- treg_v_max_blood
    treg_v_lung(0) <- treg_v_max_blood
    treg_v_muscle(0) <- treg_v_max_blood
    treg_v_skin(0) <- treg_v_max_blood
    treg_v_spleen(0) <- treg_v_max_blood
    treg_i_spleen(0) <- treg_i_spleen0
    treg_v_gi(0) <- treg_v_max_blood
    treg_v_lnode(0) <- treg_v_max_blood

    m_i_tumor1(0) <- c_tumor0 * v_i_tumor0
    m_i_tumor2(0) <- c_tumor0 * v_i_tumor0
    v_i_tumor1(0) <- v_i_tumor0
    v_i_tumor2(0) <- v_i_tumor0

    # =========================================================================
    # 4. Tumor vascular volumes, volume-dependent blood/lymph flows (COMSOL
    #    Step functions Q_func / L_func), and cell densities (var1)
    # =========================================================================
    v_v_tumor1 <- v_i_tumor1 / vtumor2i_tumor * vtumor2v_tumor
    v_v_tumor2 <- v_i_tumor2 / vtumor2i_tumor * vtumor2v_tumor

    u_q1 <- max(-1, min(1, (v_v_tumor1 - (v_v_tumor0 + 0.5 / 8 * vtumor2v_tumor)) / (0.5 / 8 * vtumor2v_tumor)))
    s_q1 <- 0.5 + 0.9375 * u_q1 - 0.625 * u_q1^3 + 0.1875 * u_q1^5
    q_tumor1 <- q_tumor_v * v_v_tumor0 + (q_tumor_v * 0.5 * vtumor2v_tumor - q_tumor_v * v_v_tumor0) * s_q1

    u_l1 <- max(-1, min(1, (v_i_tumor1 - (v_i_tumor0 + 0.5 / 8 * vtumor2i_tumor)) / (0.5 / 8 * vtumor2i_tumor)))
    s_l1 <- 0.5 + 0.9375 * u_l1 - 0.625 * u_l1^3 + 0.1875 * u_l1^5
    l_tumor1 <- l_tumor_i * v_i_tumor0 + (l_tumor_i * 0.5 * vtumor2i_tumor - l_tumor_i * v_i_tumor0) * s_l1

    u_q2 <- max(-1, min(1, (v_v_tumor2 - (v_v_tumor0 + 0.5 / 8 * vtumor2v_tumor)) / (0.5 / 8 * vtumor2v_tumor)))
    s_q2 <- 0.5 + 0.9375 * u_q2 - 0.625 * u_q2^3 + 0.1875 * u_q2^5
    q_tumor2 <- q_tumor_v * v_v_tumor0 + (q_tumor_v * 0.5 * vtumor2v_tumor - q_tumor_v * v_v_tumor0) * s_q2

    u_l2 <- max(-1, min(1, (v_i_tumor2 - (v_i_tumor0 + 0.5 / 8 * vtumor2i_tumor)) / (0.5 / 8 * vtumor2i_tumor)))
    s_l2 <- 0.5 + 0.9375 * u_l2 - 0.625 * u_l2^3 + 0.1875 * u_l2^5
    l_tumor2 <- l_tumor_i * v_i_tumor0 + (l_tumor_i * 0.5 * vtumor2i_tumor - l_tumor_i * v_i_tumor0) * s_l2

    l_lnode_out <- q_lymph_lung + q_lymph_liver + q_lymph_gut + q_lymph_spleen + q_lymph_heart + q_lymph_kidney +
      l_tumor1 + l_tumor2 + q_lymph_skin + q_lymph_muscle + q_lymph_bone + q_lymph_lymph_node
    q_lung <- q_liver_in - q_lymph_liver + q_kidney - q_lymph_kidney +
      q_tumor1 - l_tumor1 + q_tumor2 - l_tumor2 +
      q_skin - q_lymph_skin + q_muscle - q_lymph_muscle +
      q_bone - q_lymph_bone + q_heart - q_lymph_heart + q_lnode - q_lymph_lymph_node + l_lnode_out
    q_blood_out <- q_liver + q_gut + q_spleen + q_kidney +
      q_tumor1 + q_tumor2 + q_skin + q_muscle + q_bone + q_heart + q_lnode

    # Tumor cell densities (cells/cm^3)
    c_i_tumor1 <- m_i_tumor1 / v_i_tumor1
    c_i_tumor_dead1 <- m_i_tumor_dead1 / v_i_tumor1
    dc_v_tumor1 <- m_dc_v_tumor1 / v_v_tumor1
    dc_i_tumor1 <- m_dc_i_tumor1 / v_i_tumor1
    apc_v_tumor1 <- m_apc_v_tumor1 / v_v_tumor1
    apc_i_tumor1 <- m_apc_i_tumor1 / v_i_tumor1
    te1_v_tumor1 <- m_te1_v_tumor1 / v_v_tumor1
    te1_i_tumor1 <- m_te1_i_tumor1 / v_i_tumor1
    m1_v_tumor1 <- m_m1_v_tumor1 / v_v_tumor1
    m1_i_tumor1 <- m_m1_i_tumor1 / v_i_tumor1
    m2_v_tumor1 <- m_m2_v_tumor1 / v_v_tumor1
    m2_i_tumor1 <- m_m2_i_tumor1 / v_i_tumor1
    treg_v_tumor1 <- m_treg_v_tumor1 / v_v_tumor1
    treg_i_tumor1 <- m_treg_i_tumor1 / v_i_tumor1
    cell_i_tumor1 <- dc_i_tumor1 + apc_i_tumor1 + te1_i_tumor1 + m1_i_tumor1 +
      m2_i_tumor1 + treg_i_tumor1 + c_i_tumor1 + c_i_tumor_dead1

    c_i_tumor2 <- m_i_tumor2 / v_i_tumor2
    c_i_tumor_dead2 <- m_i_tumor_dead2 / v_i_tumor2
    dc_v_tumor2 <- m_dc_v_tumor2 / v_v_tumor2
    dc_i_tumor2 <- m_dc_i_tumor2 / v_i_tumor2
    apc_v_tumor2 <- m_apc_v_tumor2 / v_v_tumor2
    apc_i_tumor2 <- m_apc_i_tumor2 / v_i_tumor2
    te1_v_tumor2 <- m_te1_v_tumor2 / v_v_tumor2
    te1_i_tumor2 <- m_te1_i_tumor2 / v_i_tumor2
    m1_v_tumor2 <- m_m1_v_tumor2 / v_v_tumor2
    m1_i_tumor2 <- m_m1_i_tumor2 / v_i_tumor2
    m2_v_tumor2 <- m_m2_v_tumor2 / v_v_tumor2
    m2_i_tumor2 <- m_m2_i_tumor2 / v_i_tumor2
    treg_v_tumor2 <- m_treg_v_tumor2 / v_v_tumor2
    treg_i_tumor2 <- m_treg_i_tumor2 / v_i_tumor2
    cell_i_tumor2 <- dc_i_tumor2 + apc_i_tumor2 + te1_i_tumor2 + m1_i_tumor2 +
      m2_i_tumor2 + treg_i_tumor2 + c_i_tumor2 + c_i_tumor_dead2

    # Total immune cell densities per organ sub-compartment
    im_i_bone <- dc_i_bone + apc_i_bone + te1_i_bone + m1_i_bone + m2_i_bone + treg_i_bone
    im_i_heart <- dc_i_heart + apc_i_heart + te1_i_heart + m1_i_heart + m2_i_heart + treg_i_heart
    im_i_kidney <- dc_i_kidney + apc_i_kidney + te1_i_kidney + m1_i_kidney + m2_i_kidney + treg_i_kidney
    im_i_liver <- dc_i_liver + apc_i_liver + te1_i_liver + m1_i_liver + m2_i_liver + treg_i_liver
    im_v_lung <- dc_v_lung + apc_v_lung + te1_v_lung + m1_v_lung + m2_v_lung + treg_v_lung
    im_i_lung <- dc_i_lung + apc_i_lung + te1_i_lung + m1_i_lung + m2_i_lung + treg_i_lung
    im_i_muscle <- dc_i_muscle + apc_i_muscle + te1_i_muscle + m1_i_muscle + m2_i_muscle + treg_i_muscle
    im_i_skin <- dc_i_skin + apc_i_skin + te1_i_skin + m1_i_skin + m2_i_skin + treg_i_skin
    im_i_spleen <- dc_i_spleen + apc_i_spleen + te1_i_spleen + m1_i_spleen + m2_i_spleen + treg_i_spleen
    im_i_gi <- dc_i_gi + apc_i_gi + te1_i_gi + m1_i_gi + m2_i_gi + treg_i_gi
    im_i_lnode <- dc_i_lnode + apc_i_lnode + te1_i_lnode + m1_i_lnode + m2_i_lnode + treg_i_lnode + tn_i_lnode

    # C1-smooth positive part 0.5 * (x + sqrt(x^2 + eps_sat)) with eps_sat = 1e-12
    # agrees with max(0, x) to 5e-7 while keeping the Jacobian continuous across
    # the lung-blood and organ saturation caps for stiff CVODE integration.
    eps_sat <- 1e-12
    x_sat_bone <- 1 - im_i_bone / bmc_i_max_bone
    sat_bone <- 0.5 * (x_sat_bone + sqrt(x_sat_bone^2 + eps_sat))
    x_sat_heart <- 1 - im_i_heart / im_i_max_other
    sat_heart <- 0.5 * (x_sat_heart + sqrt(x_sat_heart^2 + eps_sat))
    x_sat_kidney <- 1 - im_i_kidney / im_i_max_other
    sat_kidney <- 0.5 * (x_sat_kidney + sqrt(x_sat_kidney^2 + eps_sat))
    x_sat_liver <- 1 - im_i_liver / im_i_max_other
    sat_liver <- 0.5 * (x_sat_liver + sqrt(x_sat_liver^2 + eps_sat))
    x_sat_lung <- 1 - im_i_lung / im_i_max_other
    sat_lung <- 0.5 * (x_sat_lung + sqrt(x_sat_lung^2 + eps_sat))
    x_sat_muscle <- 1 - im_i_muscle / im_i_max_other
    sat_muscle <- 0.5 * (x_sat_muscle + sqrt(x_sat_muscle^2 + eps_sat))
    x_sat_skin <- 1 - im_i_skin / im_i_max_other
    sat_skin <- 0.5 * (x_sat_skin + sqrt(x_sat_skin^2 + eps_sat))
    x_sat_spleen <- 1 - im_i_spleen / splenocyte_i_max_spleen
    sat_spleen <- 0.5 * (x_sat_spleen + sqrt(x_sat_spleen^2 + eps_sat))
    x_sat_gi <- 1 - im_i_gi / im_i_max_other
    sat_gi <- 0.5 * (x_sat_gi + sqrt(x_sat_gi^2 + eps_sat))
    x_sat_lnode <- 1 - im_i_lnode / lc_i_max_lnode
    sat_lnode <- 0.5 * (x_sat_lnode + sqrt(x_sat_lnode^2 + eps_sat))

    x_sat_v_dc <- 1 - dc_v_lung / dc_v_max_blood
    sat_v_dc <- 0.5 * (x_sat_v_dc + sqrt(x_sat_v_dc^2 + eps_sat))
    x_sat_v_m1 <- 1 - m1_v_lung / m1_v_max_blood
    sat_v_m1 <- 0.5 * (x_sat_v_m1 + sqrt(x_sat_v_m1^2 + eps_sat))
    x_sat_v_m2 <- 1 - m2_v_lung / m2_v_max_blood
    sat_v_m2 <- 0.5 * (x_sat_v_m2 + sqrt(x_sat_v_m2^2 + eps_sat))
    x_sat_v_treg <- 1 - treg_v_lung / treg_v_max_blood
    sat_v_treg <- 0.5 * (x_sat_v_treg + sqrt(x_sat_v_treg^2 + eps_sat))
    x_sat_v_im <- 1 - im_v_lung / bc_v_max_blood
    sat_v_im <- 0.5 * (x_sat_v_im + sqrt(x_sat_v_im^2 + eps_sat))

    x_sat_t1 <- 1 - cell_i_tumor1 / c_tumor_max
    sat_t1 <- 0.5 * (x_sat_t1 + sqrt(x_sat_t1^2 + eps_sat))
    x_sat_t2 <- 1 - cell_i_tumor2 / c_tumor_max
    sat_t2 <- 0.5 * (x_sat_t2 + sqrt(x_sat_t2^2 + eps_sat))
    x_sat_tn <- 1 - (te1_i_lnode + tn_i_lnode) / tn0_i_lnode
    sat_tn <- 0.5 * (x_sat_tn + sqrt(x_sat_tn^2 + eps_sat))

    # =========================================================================
    # 5. Dendritic cells (DC) whole-body PBPK (Supplementary Equations 1-4 & Table 1)
    # =========================================================================
    d/dt(dc_v_blood) <- ((q_lung - q_lymph_lung) * dc_v_lung - q_blood_out * dc_v_blood) / v_blood_vascular
    d/dt(dc_v_bone) <- (q_bone * dc_v_blood - (q_bone - q_lymph_bone) * dc_v_bone - j_other * sat_bone * dc_v_bone * v_bone_vascular) / v_bone_vascular
    d/dt(dc_i_bone) <- (j_other * sat_bone * dc_v_bone * v_bone_vascular - q_lymph_bone * sat_lnode * 1 * dc_i_bone + kgrow_dc_bone * dc_i_bone * sat_bone * v_bone_interstitial) / v_bone_interstitial
    d/dt(dc_v_heart) <- (q_heart * dc_v_blood - (q_heart - q_lymph_heart) * dc_v_heart - j_other * sat_heart * dc_v_heart * v_heart_vascular) / v_heart_vascular
    d/dt(dc_i_heart) <- (j_other * sat_heart * dc_v_heart * v_heart_vascular) / v_heart_interstitial
    d/dt(dc_v_kidney) <- (q_kidney * dc_v_blood - (q_kidney - q_lymph_kidney) * dc_v_kidney - j_other * sat_kidney * dc_v_kidney * v_kidney_vascular) / v_kidney_vascular
    d/dt(dc_i_kidney) <- (j_other * sat_kidney * dc_v_kidney * v_kidney_vascular) / v_kidney_interstitial
    d/dt(dc_v_muscle) <- (q_muscle * dc_v_blood - (q_muscle - q_lymph_muscle) * dc_v_muscle - j_other * sat_muscle * dc_v_muscle * v_muscle_vascular) / v_muscle_vascular
    d/dt(dc_i_muscle) <- (j_other * sat_muscle * dc_v_muscle * v_muscle_vascular) / v_muscle_interstitial
    d/dt(dc_v_skin) <- (q_skin * dc_v_blood - (q_skin - q_lymph_skin) * dc_v_skin - j_other * sat_skin * dc_v_skin * v_skin_vascular) / v_skin_vascular
    d/dt(dc_i_skin) <- (j_other * sat_skin * dc_v_skin * v_skin_vascular) / v_skin_interstitial
    d/dt(dc_v_gi) <- (q_gut * dc_v_blood - (q_gut - q_lymph_gut) * dc_v_gi - j_other * sat_gi * dc_v_gi * v_gut_vascular) / v_gut_vascular
    d/dt(dc_i_gi) <- (j_other * sat_gi * dc_v_gi * v_gut_vascular) / v_gut_interstitial
    d/dt(dc_v_liver) <- ((q_gut - q_lymph_gut) * dc_v_gi + (q_spleen - q_lymph_spleen) * dc_v_spleen + q_liver * dc_v_blood - (q_liver_in - q_lymph_liver) * dc_v_liver - j_organ * sat_liver * dc_v_liver * v_liver_vascular) / v_liver_vascular
    d/dt(dc_i_liver) <- (j_organ * sat_liver * dc_v_liver * v_liver_vascular - q_lymph_liver * sat_lnode * dc_i_liver) / v_liver_interstitial
    d/dt(dc_v_lung) <- ((q_liver_in - q_lymph_liver) * dc_v_liver + (q_kidney - q_lymph_kidney) * dc_v_kidney + (q_tumor1 - l_tumor1) * dc_v_tumor1 + (q_tumor2 - l_tumor2) * dc_v_tumor2 + (q_skin - q_lymph_skin) * dc_v_skin + (q_muscle - q_lymph_muscle) * dc_v_muscle + (q_bone - q_lymph_bone) * dc_v_bone + (q_heart - q_lymph_heart) * dc_v_heart + (q_lnode - q_lymph_lymph_node) * dc_v_lnode + l_lnode_out * sat_v_dc * 1 * dc_i_lnode - (q_lung - q_lymph_lung) * dc_v_lung - j_organ * sat_lung * dc_v_lung * v_lung_vascular) / v_lung_vascular
    d/dt(dc_i_lung) <- (j_organ * sat_lung * dc_v_lung * v_lung_vascular - q_lymph_lung * sat_lnode * dc_i_lung) / v_lung_interstitial
    d/dt(dc_v_spleen) <- (q_spleen * dc_v_blood - (q_spleen - q_lymph_spleen) * dc_v_spleen + j_organ * sat_spleen * dc_v_spleen * v_spleen_vascular) / v_spleen_vascular  # Abscopal_model.pdf carries +J_DC_spleen here; see vignette Errata
    d/dt(dc_i_spleen) <- (j_organ * sat_spleen * dc_v_spleen * v_spleen_vascular - q_lymph_spleen * sat_lnode * dc_i_spleen) / v_spleen_interstitial
    d/dt(dc_v_lnode) <- (q_lnode * dc_v_blood - (q_lnode - q_lymph_lymph_node) * dc_v_lnode - j_other * sat_lnode * dc_v_lnode * v_lnode_vascular) / v_lnode_vascular
    d/dt(dc_i_lnode) <- (j_other * sat_lnode * dc_v_lnode * v_lnode_vascular + q_lymph_lung * sat_lnode * dc_i_lung + q_lymph_liver * sat_lnode * dc_i_liver + q_lymph_spleen * sat_lnode * dc_i_spleen + l_tumor1 * sat_lnode * f_recirc_phagocyte_tumor * dc_i_tumor1 + l_tumor2 * sat_lnode * f_recirc_phagocyte_tumor * dc_i_tumor2 + q_lymph_bone * sat_lnode * dc_i_bone - l_lnode_out * sat_v_dc * 1 * dc_i_lnode) / v_lnode_interstitial

    # =========================================================================
    # 6. Antigen-presenting cells (APC) whole-body PBPK (Supplementary Equations 1-4 & Table 1)
    # =========================================================================
    d/dt(apc_v_blood) <- ((q_lung - q_lymph_lung) * apc_v_lung - q_blood_out * apc_v_blood) / v_blood_vascular
    d/dt(apc_v_bone) <- (q_bone * apc_v_blood - (q_bone - q_lymph_bone) * apc_v_bone - (k_sup_m2_apc * m2_v_bone + k_sup_treg_apc * treg_v_bone) * apc_v_bone * v_bone_vascular - j_other * sat_bone * apc_v_bone * v_bone_vascular) / v_bone_vascular
    d/dt(apc_i_bone) <- (j_other * sat_bone * apc_v_bone * v_bone_vascular - (k_sup_m2_apc * m2_i_bone + k_sup_treg_apc * treg_i_bone) * apc_i_bone * v_bone_interstitial) / v_bone_interstitial
    d/dt(apc_v_heart) <- (q_heart * apc_v_blood - (q_heart - q_lymph_heart) * apc_v_heart - (k_sup_m2_apc * m2_v_heart + k_sup_treg_apc * treg_v_heart) * apc_v_heart * v_heart_vascular - j_other * sat_heart * apc_v_heart * v_heart_vascular) / v_heart_vascular
    d/dt(apc_i_heart) <- (j_other * sat_heart * apc_v_heart * v_heart_vascular - (k_sup_m2_apc * m2_i_heart + k_sup_treg_apc * treg_i_heart) * apc_i_heart * v_heart_interstitial) / v_heart_interstitial
    d/dt(apc_v_kidney) <- (q_kidney * apc_v_blood - (q_kidney - q_lymph_kidney) * apc_v_kidney - (k_sup_m2_apc * m2_v_kidney + k_sup_treg_apc * treg_v_kidney) * apc_v_kidney * v_kidney_vascular - j_other * sat_kidney * apc_v_kidney * v_kidney_vascular) / v_kidney_vascular
    d/dt(apc_i_kidney) <- (j_other * sat_kidney * apc_v_kidney * v_kidney_vascular - (k_sup_m2_apc * m2_i_kidney + k_sup_treg_apc * treg_i_kidney) * apc_i_kidney * v_kidney_interstitial) / v_kidney_interstitial
    d/dt(apc_v_muscle) <- (q_muscle * apc_v_blood - (q_muscle - q_lymph_muscle) * apc_v_muscle - (k_sup_m2_apc * m2_v_muscle + k_sup_treg_apc * treg_v_muscle) * apc_v_muscle * v_muscle_vascular - j_other * sat_muscle * apc_v_muscle * v_muscle_vascular) / v_muscle_vascular
    d/dt(apc_i_muscle) <- (j_other * sat_muscle * apc_v_muscle * v_muscle_vascular - (k_sup_m2_apc * m2_i_muscle + k_sup_treg_apc * treg_i_muscle) * apc_i_muscle * v_muscle_interstitial) / v_muscle_interstitial
    d/dt(apc_v_skin) <- (q_skin * apc_v_blood - (q_skin - q_lymph_skin) * apc_v_skin - (k_sup_m2_apc * m2_v_skin + k_sup_treg_apc * treg_v_skin) * apc_v_skin * v_skin_vascular - j_other * sat_skin * apc_v_skin * v_skin_vascular) / v_skin_vascular
    d/dt(apc_i_skin) <- (j_other * sat_skin * apc_v_skin * v_skin_vascular - (k_sup_m2_apc * m2_i_skin + k_sup_treg_apc * treg_i_skin) * apc_i_skin * v_skin_interstitial) / v_skin_interstitial
    d/dt(apc_v_gi) <- (q_gut * apc_v_blood - (q_gut - q_lymph_gut) * apc_v_gi - (k_sup_m2_apc * m2_v_gi + k_sup_treg_apc * treg_v_gi) * apc_v_gi * v_gut_vascular - j_other * sat_gi * apc_v_gi * v_gut_vascular) / v_gut_vascular
    d/dt(apc_i_gi) <- (j_other * sat_gi * apc_v_gi * v_gut_vascular - (k_sup_m2_apc * m2_i_gi + k_sup_treg_apc * treg_i_gi) * apc_i_gi * v_gut_interstitial) / v_gut_interstitial
    d/dt(apc_v_liver) <- ((q_gut - q_lymph_gut) * apc_v_gi + (q_spleen - q_lymph_spleen) * apc_v_spleen + q_liver * apc_v_blood - (q_liver_in - q_lymph_liver) * apc_v_liver - (k_sup_m2_apc * m2_v_liver + k_sup_treg_apc * treg_v_liver) * apc_v_liver * v_liver_vascular - j_organ * sat_liver * apc_v_liver * v_liver_vascular) / v_liver_vascular
    d/dt(apc_i_liver) <- (j_organ * sat_liver * apc_v_liver * v_liver_vascular - q_lymph_liver * sat_lnode * apc_i_liver - (k_sup_m2_apc * m2_i_liver + k_sup_treg_apc * treg_i_liver) * apc_i_liver * v_liver_interstitial) / v_liver_interstitial
    d/dt(apc_v_lung) <- ((q_liver_in - q_lymph_liver) * apc_v_liver + (q_kidney - q_lymph_kidney) * apc_v_kidney + (q_tumor1 - l_tumor1) * apc_v_tumor1 + (q_tumor2 - l_tumor2) * apc_v_tumor2 + (q_skin - q_lymph_skin) * apc_v_skin + (q_muscle - q_lymph_muscle) * apc_v_muscle + (q_bone - q_lymph_bone) * apc_v_bone + (q_heart - q_lymph_heart) * apc_v_heart + (q_lnode - q_lymph_lymph_node) * apc_v_lnode + l_lnode_out * sat_v_im * f_recirc_apc_lnode * apc_i_lnode - (q_lung - q_lymph_lung) * apc_v_lung - (k_sup_m2_apc * m2_v_lung + k_sup_treg_apc * treg_v_lung) * apc_v_lung * v_lung_vascular - j_organ * sat_lung * apc_v_lung * v_lung_vascular) / v_lung_vascular
    d/dt(apc_i_lung) <- (j_organ * sat_lung * apc_v_lung * v_lung_vascular - q_lymph_lung * sat_lnode * apc_i_lung - (k_sup_m2_apc * m2_i_lung + k_sup_treg_apc * treg_i_lung) * apc_i_lung * v_lung_interstitial) / v_lung_interstitial
    d/dt(apc_v_spleen) <- (q_spleen * apc_v_blood - (q_spleen - q_lymph_spleen) * apc_v_spleen - (k_sup_m2_apc * m2_v_spleen + k_sup_treg_apc * treg_v_spleen) * apc_v_spleen * v_spleen_vascular - j_organ * sat_spleen * apc_v_spleen * v_spleen_vascular) / v_spleen_vascular
    d/dt(apc_i_spleen) <- (j_organ * sat_spleen * apc_v_spleen * v_spleen_vascular - q_lymph_spleen * sat_lnode * apc_i_spleen - (k_sup_m2_apc * m2_i_spleen + k_sup_treg_apc * treg_i_spleen) * apc_i_spleen * v_spleen_interstitial) / v_spleen_interstitial
    d/dt(apc_v_lnode) <- (q_lnode * apc_v_blood - (q_lnode - q_lymph_lymph_node) * apc_v_lnode - (k_sup_m2_apc * m2_v_lnode + k_sup_treg_apc * treg_v_lnode) * apc_v_lnode * v_lnode_vascular - j_organ * sat_lnode * apc_v_lnode * v_lnode_vascular) / v_lnode_vascular
    d/dt(apc_i_lnode) <- (j_organ * sat_lnode * apc_v_lnode * v_lnode_vascular + q_lymph_lung * sat_lnode * apc_i_lung + q_lymph_liver * sat_lnode * apc_i_liver + q_lymph_spleen * sat_lnode * apc_i_spleen + l_tumor1 * sat_lnode * f_recirc_phagocyte_tumor * apc_i_tumor1 + l_tumor2 * sat_lnode * f_recirc_phagocyte_tumor * apc_i_tumor2 - l_lnode_out * sat_v_im * f_recirc_apc_lnode * apc_i_lnode - k_radio_im * apc_i_lnode * rect2_sum * v_lnode_interstitial) / v_lnode_interstitial

    # =========================================================================
    # 7. Effector CD8+ T cells (TE1) whole-body PBPK (Supplementary Equations 1-4 & Table 1)
    # =========================================================================
    d/dt(te1_v_blood) <- ((q_lung - q_lymph_lung) * te1_v_lung - q_blood_out * te1_v_blood) / v_blood_vascular
    d/dt(te1_v_bone) <- (q_bone * te1_v_blood - (q_bone - q_lymph_bone) * te1_v_bone - (k_sup_m2_te1 * m2_v_bone + k_sup_treg_te1 * treg_v_bone) * te1_v_bone * v_bone_vascular - j_other * sat_bone * te1_v_bone * v_bone_vascular) / v_bone_vascular
    d/dt(te1_i_bone) <- (j_other * sat_bone * te1_v_bone * v_bone_vascular - (k_sup_m2_te1 * m2_i_bone + k_sup_treg_te1 * treg_i_bone) * te1_i_bone * v_bone_interstitial) / v_bone_interstitial
    d/dt(te1_v_heart) <- (q_heart * te1_v_blood - (q_heart - q_lymph_heart) * te1_v_heart - (k_sup_m2_te1 * m2_v_heart + k_sup_treg_te1 * treg_v_heart) * te1_v_heart * v_heart_vascular - j_other * sat_heart * te1_v_heart * v_heart_vascular) / v_heart_vascular
    d/dt(te1_i_heart) <- (j_other * sat_heart * te1_v_heart * v_heart_vascular - (k_sup_m2_te1 * m2_i_heart + k_sup_treg_te1 * treg_i_heart) * te1_i_heart * v_heart_interstitial) / v_heart_interstitial
    d/dt(te1_v_kidney) <- (q_kidney * te1_v_blood - (q_kidney - q_lymph_kidney) * te1_v_kidney - (k_sup_m2_te1 * m2_v_kidney + k_sup_treg_te1 * treg_v_kidney) * te1_v_kidney * v_kidney_vascular - j_other * sat_kidney * te1_v_kidney * v_kidney_vascular) / v_kidney_vascular
    d/dt(te1_i_kidney) <- (j_other * sat_kidney * te1_v_kidney * v_kidney_vascular - (k_sup_m2_te1 * m2_i_kidney + k_sup_treg_te1 * treg_i_kidney) * te1_i_kidney * v_kidney_interstitial) / v_kidney_interstitial
    d/dt(te1_v_muscle) <- (q_muscle * te1_v_blood - (q_muscle - q_lymph_muscle) * te1_v_muscle - (k_sup_m2_te1 * m2_v_muscle + k_sup_treg_te1 * treg_v_muscle) * te1_v_muscle * v_muscle_vascular - j_other * sat_muscle * te1_v_muscle * v_muscle_vascular) / v_muscle_vascular
    d/dt(te1_i_muscle) <- (j_other * sat_muscle * te1_v_muscle * v_muscle_vascular - (k_sup_m2_te1 * m2_i_muscle + k_sup_treg_te1 * treg_i_muscle) * te1_i_muscle * v_muscle_interstitial) / v_muscle_interstitial
    d/dt(te1_v_skin) <- (q_skin * te1_v_blood - (q_skin - q_lymph_skin) * te1_v_skin - (k_sup_m2_te1 * m2_v_skin + k_sup_treg_te1 * treg_v_skin) * te1_v_skin * v_skin_vascular - j_other * sat_skin * te1_v_skin * v_skin_vascular) / v_skin_vascular
    d/dt(te1_i_skin) <- (j_other * sat_skin * te1_v_skin * v_skin_vascular - (k_sup_m2_te1 * m2_i_skin + k_sup_treg_te1 * treg_i_skin) * te1_i_skin * v_skin_interstitial) / v_skin_interstitial
    d/dt(te1_v_gi) <- (q_gut * te1_v_blood - (q_gut - q_lymph_gut) * te1_v_gi - (k_sup_m2_te1 * m2_v_gi + k_sup_treg_te1 * treg_v_gi) * te1_v_gi * v_gut_vascular - j_other * sat_gi * te1_v_gi * v_gut_vascular) / v_gut_vascular
    d/dt(te1_i_gi) <- (j_other * sat_gi * te1_v_gi * v_gut_vascular - (k_sup_m2_te1 * m2_i_gi + k_sup_treg_te1 * treg_i_gi) * te1_i_gi * v_gut_interstitial) / v_gut_interstitial
    d/dt(te1_v_liver) <- ((q_gut - q_lymph_gut) * te1_v_gi + (q_spleen - q_lymph_spleen) * te1_v_spleen + q_liver * te1_v_blood - (q_liver_in - q_lymph_liver) * te1_v_liver - (k_sup_m2_te1 * m2_v_liver + k_sup_treg_te1 * treg_v_liver) * te1_v_liver * v_liver_vascular - j_organ * sat_liver * te1_v_liver * v_liver_vascular) / v_liver_vascular
    d/dt(te1_i_liver) <- (j_organ * sat_liver * te1_v_liver * v_liver_vascular - q_lymph_liver * sat_lnode * te1_i_liver - (k_sup_m2_te1 * m2_i_liver + k_sup_treg_te1 * treg_i_liver) * te1_i_liver * v_liver_interstitial) / v_liver_interstitial
    d/dt(te1_v_lung) <- ((q_liver_in - q_lymph_liver) * te1_v_liver + (q_kidney - q_lymph_kidney) * te1_v_kidney + (q_tumor1 - l_tumor1) * te1_v_tumor1 + (q_tumor2 - l_tumor2) * te1_v_tumor2 + (q_skin - q_lymph_skin) * te1_v_skin + (q_muscle - q_lymph_muscle) * te1_v_muscle + (q_bone - q_lymph_bone) * te1_v_bone + (q_heart - q_lymph_heart) * te1_v_heart + (q_lnode - q_lymph_lymph_node) * te1_v_lnode + l_lnode_out * sat_v_im * f_recirc_te1_lnode * te1_i_lnode - (q_lung - q_lymph_lung) * te1_v_lung - (k_sup_m2_te1 * m2_v_lung + k_sup_treg_te1 * treg_v_lung) * te1_v_lung * v_lung_vascular - j_organ * sat_lung * te1_v_lung * v_lung_vascular) / v_lung_vascular
    d/dt(te1_i_lung) <- (j_organ * sat_lung * te1_v_lung * v_lung_vascular - q_lymph_lung * sat_lnode * te1_i_lung - (k_sup_m2_te1 * m2_i_lung + k_sup_treg_te1 * treg_i_lung) * te1_i_lung * v_lung_interstitial) / v_lung_interstitial
    d/dt(te1_v_spleen) <- (q_spleen * te1_v_blood - (q_spleen - q_lymph_spleen) * te1_v_spleen - (k_sup_m2_te1 * m2_v_spleen + k_sup_treg_te1 * treg_v_spleen) * te1_v_spleen * v_spleen_vascular - j_organ * sat_spleen * te1_v_spleen * v_spleen_vascular) / v_spleen_vascular
    d/dt(te1_i_spleen) <- (j_organ * sat_spleen * te1_v_spleen * v_spleen_vascular - q_lymph_spleen * sat_lnode * te1_i_spleen - (k_sup_m2_te1 * m2_i_spleen + k_sup_treg_te1 * treg_i_spleen) * te1_i_spleen * v_spleen_interstitial) / v_spleen_interstitial
    d/dt(te1_v_lnode) <- (q_lnode * te1_v_blood - (q_lnode - q_lymph_lymph_node) * te1_v_lnode - (k_sup_m2_te1 * m2_v_lnode + k_sup_treg_te1 * treg_v_lnode) * te1_v_lnode * v_lnode_vascular - j_other * sat_lnode * te1_v_lnode * v_lnode_vascular) / v_lnode_vascular
    d/dt(te1_i_lnode) <- (j_other * sat_lnode * te1_v_lnode * v_lnode_vascular + q_lymph_lung * sat_lnode * te1_i_lung + q_lymph_liver * sat_lnode * te1_i_liver + q_lymph_spleen * sat_lnode * te1_i_spleen - l_lnode_out * sat_v_im * f_recirc_te1_lnode * te1_i_lnode + k_tn * tn_i_lnode * apc_i_lnode * v_lnode_interstitial - k_radio_im * te1_i_lnode * rect2_sum * v_lnode_interstitial) / v_lnode_interstitial

    # =========================================================================
    # 8. Naive CD8+ T cells (TN) in lymph nodes (Supplementary Equation 5)
    # =========================================================================
    d/dt(tn_i_lnode) <- k_prol_tn * tn_i_lnode * sat_tn -
      k_tn * tn_i_lnode * apc_i_lnode - k_radio_im * tn_i_lnode * rect2_sum

    # =========================================================================
    # 9. M1 macrophages whole-body PBPK (Supplementary Equations 1-4 & Table 1)
    # =========================================================================
    d/dt(m1_v_blood) <- ((q_lung - q_lymph_lung) * m1_v_lung - q_blood_out * m1_v_blood) / v_blood_vascular
    d/dt(m1_v_bone) <- (q_bone * m1_v_blood - (q_bone - q_lymph_bone) * m1_v_bone - j_other * sat_bone * m1_v_bone * v_bone_vascular) / v_bone_vascular
    d/dt(m1_i_bone) <- (j_other * sat_bone * m1_v_bone * v_bone_vascular - q_lymph_bone * sat_lnode * 1 * m1_i_bone + kgrow_m1_bone * m1_i_bone * sat_bone * v_bone_interstitial) / v_bone_interstitial
    d/dt(m1_v_heart) <- (q_heart * m1_v_blood - (q_heart - q_lymph_heart) * m1_v_heart - j_other * sat_heart * m1_v_heart * v_heart_vascular) / v_heart_vascular
    d/dt(m1_i_heart) <- (j_other * sat_heart * m1_v_heart * v_heart_vascular) / v_heart_interstitial
    d/dt(m1_v_kidney) <- (q_kidney * m1_v_blood - (q_kidney - q_lymph_kidney) * m1_v_kidney - j_other * sat_kidney * m1_v_kidney * v_kidney_vascular) / v_kidney_vascular
    d/dt(m1_i_kidney) <- (j_other * sat_kidney * m1_v_kidney * v_kidney_vascular) / v_kidney_interstitial
    d/dt(m1_v_muscle) <- (q_muscle * m1_v_blood - (q_muscle - q_lymph_muscle) * m1_v_muscle - j_other * sat_muscle * m1_v_muscle * v_muscle_vascular) / v_muscle_vascular
    d/dt(m1_i_muscle) <- (j_other * sat_muscle * m1_v_muscle * v_muscle_vascular) / v_muscle_interstitial
    d/dt(m1_v_skin) <- (q_skin * m1_v_blood - (q_skin - q_lymph_skin) * m1_v_skin - j_other * sat_skin * m1_v_skin * v_skin_vascular) / v_skin_vascular
    d/dt(m1_i_skin) <- (j_other * sat_skin * m1_v_skin * v_skin_vascular) / v_skin_interstitial
    d/dt(m1_v_gi) <- (q_gut * m1_v_blood - (q_gut - q_lymph_gut) * m1_v_gi - j_other * sat_gi * m1_v_gi * v_gut_vascular) / v_gut_vascular
    d/dt(m1_i_gi) <- (j_other * sat_gi * m1_v_gi * v_gut_vascular) / v_gut_interstitial
    d/dt(m1_v_liver) <- ((q_gut - q_lymph_gut) * m1_v_gi + (q_spleen - q_lymph_spleen) * m1_v_spleen + q_liver * m1_v_blood - (q_liver_in - q_lymph_liver) * m1_v_liver - j_organ * sat_liver * m1_v_liver * v_liver_vascular) / v_liver_vascular
    d/dt(m1_i_liver) <- (j_organ * sat_liver * m1_v_liver * v_liver_vascular - q_lymph_liver * sat_lnode * m1_i_liver) / v_liver_interstitial
    d/dt(m1_v_lung) <- ((q_liver_in - q_lymph_liver) * m1_v_liver + (q_kidney - q_lymph_kidney) * m1_v_kidney + (q_tumor1 - l_tumor1) * m1_v_tumor1 + (q_tumor2 - l_tumor2) * m1_v_tumor2 + (q_skin - q_lymph_skin) * m1_v_skin + (q_muscle - q_lymph_muscle) * m1_v_muscle + (q_bone - q_lymph_bone) * m1_v_bone + (q_heart - q_lymph_heart) * m1_v_heart + (q_lnode - q_lymph_lymph_node) * m1_v_lnode + l_lnode_out * sat_v_m1 * 1 * m1_i_lnode - (q_lung - q_lymph_lung) * m1_v_lung - j_organ * sat_lung * m1_v_lung * v_lung_vascular) / v_lung_vascular
    d/dt(m1_i_lung) <- (j_organ * sat_lung * m1_v_lung * v_lung_vascular - q_lymph_lung * sat_lnode * m1_i_lung) / v_lung_interstitial
    d/dt(m1_v_spleen) <- (q_spleen * m1_v_blood - (q_spleen - q_lymph_spleen) * m1_v_spleen - j_organ * sat_spleen * m1_v_spleen * v_spleen_vascular) / v_spleen_vascular
    d/dt(m1_i_spleen) <- (j_organ * sat_spleen * m1_v_spleen * v_spleen_vascular - q_lymph_spleen * sat_lnode * m1_i_spleen) / v_spleen_interstitial
    d/dt(m1_v_lnode) <- (q_lnode * m1_v_blood - (q_lnode - q_lymph_lymph_node) * m1_v_lnode - j_other * sat_lnode * m1_v_lnode * v_lnode_vascular) / v_lnode_vascular
    d/dt(m1_i_lnode) <- (j_other * sat_lnode * m1_v_lnode * v_lnode_vascular + q_lymph_lung * sat_lnode * m1_i_lung + q_lymph_liver * sat_lnode * m1_i_liver + q_lymph_spleen * sat_lnode * m1_i_spleen + l_tumor1 * sat_lnode * f_recirc_phagocyte_tumor * m1_i_tumor1 + l_tumor2 * sat_lnode * f_recirc_phagocyte_tumor * m1_i_tumor2 + q_lymph_bone * sat_lnode * m1_i_bone - l_lnode_out * sat_v_m1 * 1 * m1_i_lnode) / v_lnode_interstitial

    # =========================================================================
    # 10. M2 macrophages whole-body PBPK (Supplementary Equations 1-4 & Table 1)
    # =========================================================================
    d/dt(m2_v_blood) <- ((q_lung - q_lymph_lung) * m2_v_lung - q_blood_out * m2_v_blood) / v_blood_vascular
    d/dt(m2_v_bone) <- (q_bone * m2_v_blood - (q_bone - q_lymph_bone) * m2_v_bone - j_other * sat_bone * m2_v_bone * v_bone_vascular) / v_bone_vascular
    d/dt(m2_i_bone) <- (j_other * sat_bone * m2_v_bone * v_bone_vascular - q_lymph_bone * sat_lnode * 1 * m2_i_bone + kgrow_m2_bone * m2_i_bone * sat_bone * v_bone_interstitial) / v_bone_interstitial
    d/dt(m2_v_heart) <- (q_heart * m2_v_blood - (q_heart - q_lymph_heart) * m2_v_heart - j_other * sat_heart * m2_v_heart * v_heart_vascular) / v_heart_vascular
    d/dt(m2_i_heart) <- (j_other * sat_heart * m2_v_heart * v_heart_vascular) / v_heart_interstitial
    d/dt(m2_v_kidney) <- (q_kidney * m2_v_blood - (q_kidney - q_lymph_kidney) * m2_v_kidney - j_other * sat_kidney * m2_v_kidney * v_kidney_vascular) / v_kidney_vascular
    d/dt(m2_i_kidney) <- (j_other * sat_kidney * m2_v_kidney * v_kidney_vascular) / v_kidney_interstitial
    d/dt(m2_v_muscle) <- (q_muscle * m2_v_blood - (q_muscle - q_lymph_muscle) * m2_v_muscle - j_other * sat_muscle * m2_v_muscle * v_muscle_vascular) / v_muscle_vascular
    d/dt(m2_i_muscle) <- (j_other * sat_muscle * m2_v_muscle * v_muscle_vascular) / v_muscle_interstitial
    d/dt(m2_v_skin) <- (q_skin * m2_v_blood - (q_skin - q_lymph_skin) * m2_v_skin - j_other * sat_skin * m2_v_skin * v_skin_vascular) / v_skin_vascular
    d/dt(m2_i_skin) <- (j_other * sat_skin * m2_v_skin * v_skin_vascular) / v_skin_interstitial
    d/dt(m2_v_gi) <- (q_gut * m2_v_blood - (q_gut - q_lymph_gut) * m2_v_gi - j_other * sat_gi * m2_v_gi * v_gut_vascular) / v_gut_vascular
    d/dt(m2_i_gi) <- (j_other * sat_gi * m2_v_gi * v_gut_vascular) / v_gut_interstitial
    d/dt(m2_v_liver) <- ((q_gut - q_lymph_gut) * m2_v_gi + (q_spleen - q_lymph_spleen) * m2_v_spleen + q_liver * m2_v_blood - (q_liver_in - q_lymph_liver) * m2_v_liver - j_organ * sat_liver * m2_v_liver * v_liver_vascular) / v_liver_vascular
    d/dt(m2_i_liver) <- (j_organ * sat_liver * m2_v_liver * v_liver_vascular - q_lymph_liver * sat_lnode * m2_i_liver) / v_liver_interstitial
    d/dt(m2_v_lung) <- ((q_liver_in - q_lymph_liver) * m2_v_liver + (q_kidney - q_lymph_kidney) * m2_v_kidney + (q_tumor1 - l_tumor1) * m2_v_tumor1 + (q_tumor2 - l_tumor2) * m2_v_tumor2 + (q_skin - q_lymph_skin) * m2_v_skin + (q_muscle - q_lymph_muscle) * m2_v_muscle + (q_bone - q_lymph_bone) * m2_v_bone + (q_heart - q_lymph_heart) * m2_v_heart + (q_lnode - q_lymph_lymph_node) * m2_v_lnode + l_lnode_out * sat_v_m2 * 1 * m2_i_lnode - (q_lung - q_lymph_lung) * m2_v_lung - j_organ * sat_lung * m2_v_lung * v_lung_vascular) / v_lung_vascular
    d/dt(m2_i_lung) <- (j_organ * sat_lung * m2_v_lung * v_lung_vascular - q_lymph_lung * sat_lnode * m2_i_lung) / v_lung_interstitial
    d/dt(m2_v_spleen) <- (q_spleen * m2_v_blood - (q_spleen - q_lymph_spleen) * m2_v_spleen - j_organ * sat_spleen * m2_v_spleen * v_spleen_vascular) / v_spleen_vascular
    d/dt(m2_i_spleen) <- (j_organ * sat_spleen * m2_v_spleen * v_spleen_vascular - q_lymph_spleen * sat_lnode * m2_i_spleen) / v_spleen_interstitial
    d/dt(m2_v_lnode) <- (q_lnode * m2_v_blood - (q_lnode - q_lymph_lymph_node) * m2_v_lnode - j_other * sat_lnode * m2_v_lnode * v_lnode_vascular) / v_lnode_vascular
    d/dt(m2_i_lnode) <- (j_other * sat_lnode * m2_v_lnode * v_lnode_vascular + q_lymph_lung * sat_lnode * m2_i_lung + q_lymph_liver * sat_lnode * m2_i_liver + q_lymph_spleen * sat_lnode * m2_i_spleen + l_tumor1 * sat_lnode * f_recirc_phagocyte_tumor * m2_i_tumor1 + l_tumor2 * sat_lnode * f_recirc_phagocyte_tumor * m2_i_tumor2 + q_lymph_bone * sat_lnode * m2_i_bone - l_lnode_out * sat_v_m2 * 1 * m2_i_lnode) / v_lnode_interstitial

    # =========================================================================
    # 11. Regulatory T cells (Treg) whole-body PBPK (Supplementary Equations 1-4 & Table 1)
    # =========================================================================
    d/dt(treg_v_blood) <- ((q_lung - q_lymph_lung) * treg_v_lung - q_blood_out * treg_v_blood) / v_blood_vascular
    d/dt(treg_v_bone) <- (q_bone * treg_v_blood - (q_bone - q_lymph_bone) * treg_v_bone - j_other * sat_bone * treg_v_bone * v_bone_vascular) / v_bone_vascular
    d/dt(treg_i_bone) <- (j_other * sat_bone * treg_v_bone * v_bone_vascular - q_lymph_bone * sat_lnode * 1 * treg_i_bone) / v_bone_interstitial
    d/dt(treg_v_heart) <- (q_heart * treg_v_blood - (q_heart - q_lymph_heart) * treg_v_heart - j_other * sat_heart * treg_v_heart * v_heart_vascular) / v_heart_vascular
    d/dt(treg_i_heart) <- (j_other * sat_heart * treg_v_heart * v_heart_vascular) / v_heart_interstitial
    d/dt(treg_v_kidney) <- (q_kidney * treg_v_blood - (q_kidney - q_lymph_kidney) * treg_v_kidney - j_other * sat_kidney * treg_v_kidney * v_kidney_vascular) / v_kidney_vascular
    d/dt(treg_i_kidney) <- (j_other * sat_kidney * treg_v_kidney * v_kidney_vascular) / v_kidney_interstitial
    d/dt(treg_v_muscle) <- (q_muscle * treg_v_blood - (q_muscle - q_lymph_muscle) * treg_v_muscle - j_other * sat_muscle * treg_v_muscle * v_muscle_vascular) / v_muscle_vascular
    d/dt(treg_i_muscle) <- (j_other * sat_muscle * treg_v_muscle * v_muscle_vascular) / v_muscle_interstitial
    d/dt(treg_v_skin) <- (q_skin * treg_v_blood - (q_skin - q_lymph_skin) * treg_v_skin - j_other * sat_skin * treg_v_skin * v_skin_vascular) / v_skin_vascular
    d/dt(treg_i_skin) <- (j_other * sat_skin * treg_v_skin * v_skin_vascular) / v_skin_interstitial
    d/dt(treg_v_gi) <- (q_gut * treg_v_blood - (q_gut - q_lymph_gut) * treg_v_gi - j_other * sat_gi * treg_v_gi * v_gut_vascular) / v_gut_vascular
    d/dt(treg_i_gi) <- (j_other * sat_gi * treg_v_gi * v_gut_vascular) / v_gut_interstitial
    d/dt(treg_v_liver) <- ((q_gut - q_lymph_gut) * treg_v_gi + (q_spleen - q_lymph_spleen) * treg_v_spleen + q_liver * treg_v_blood - (q_liver_in - q_lymph_liver) * treg_v_liver - j_organ * sat_liver * treg_v_liver * v_liver_vascular) / v_liver_vascular
    d/dt(treg_i_liver) <- (j_organ * sat_liver * treg_v_liver * v_liver_vascular - q_lymph_liver * sat_lnode * treg_i_liver) / v_liver_interstitial
    d/dt(treg_v_lung) <- ((q_liver_in - q_lymph_liver) * treg_v_liver + (q_kidney - q_lymph_kidney) * treg_v_kidney + (q_tumor1 - l_tumor1) * treg_v_tumor1 + (q_tumor2 - l_tumor2) * treg_v_tumor2 + (q_skin - q_lymph_skin) * treg_v_skin + (q_muscle - q_lymph_muscle) * treg_v_muscle + (q_bone - q_lymph_bone) * treg_v_bone + (q_heart - q_lymph_heart) * treg_v_heart + (q_lnode - q_lymph_lymph_node) * treg_v_lnode + l_lnode_out * sat_v_treg * 1 * treg_i_lnode - (q_lung - q_lymph_lung) * treg_v_lung + kgrow_treg_thymos * treg_v_lung * sat_v_im - j_organ * sat_lung * treg_v_lung * v_lung_vascular) / v_lung_vascular
    d/dt(treg_i_lung) <- (j_organ * sat_lung * treg_v_lung * v_lung_vascular - q_lymph_lung * sat_lnode * treg_i_lung) / v_lung_interstitial
    d/dt(treg_v_spleen) <- (q_spleen * treg_v_blood - (q_spleen - q_lymph_spleen) * treg_v_spleen - j_organ * sat_spleen * treg_v_spleen * v_spleen_vascular) / v_spleen_vascular
    d/dt(treg_i_spleen) <- (j_organ * sat_spleen * treg_v_spleen * v_spleen_vascular - q_lymph_spleen * sat_lnode * treg_i_spleen) / v_spleen_interstitial
    d/dt(treg_v_lnode) <- (q_lnode * treg_v_blood - (q_lnode - q_lymph_lymph_node) * treg_v_lnode - j_other * sat_lnode * treg_v_lnode * v_lnode_vascular) / v_lnode_vascular
    d/dt(treg_i_lnode) <- (j_other * sat_lnode * treg_v_lnode * v_lnode_vascular + q_lymph_lung * sat_lnode * treg_i_lung + q_lymph_liver * sat_lnode * treg_i_liver + q_lymph_spleen * sat_lnode * treg_i_spleen + q_lymph_bone * sat_lnode * treg_i_bone - l_lnode_out * sat_v_treg * 1 * treg_i_lnode) / v_lnode_interstitial

    # =========================================================================
    # 12. Tumor 1 (local, irradiated) cell populations and volume (Supplementary Equations 6-8)
    # =========================================================================
    d_m_i_tumor1 <- (lg_tumor * c_i_tumor1 * sat_t1 - a_c_dc * c_i_tumor1 * (dc_i_tumor1 + apc_i_tumor1) - a_c_m1 * c_i_tumor1 * m1_i_tumor1 - c_i_tumor1 * (k_rc1 * te1_i_tumor1 + k_radio * rect1_val)) * v_i_tumor1
    d/dt(m_i_tumor1) <- d_m_i_tumor1
    d_m_i_tumor_dead1 <- (-a_c_dead_dc * c_i_tumor_dead1 * (dc_i_tumor1 + apc_i_tumor1) - a_c_dead_m1 * c_i_tumor_dead1 * m1_i_tumor1 - clear_tumor_dead * c_i_tumor_dead1 + c_i_tumor1 * (k_rc1 * te1_i_tumor1 + k_radio * rect1_val)) * v_i_tumor1
    d/dt(m_i_tumor_dead1) <- d_m_i_tumor_dead1
    d/dt(m_dc_v_tumor1) <- q_tumor1 * dc_v_blood - (q_tumor1 - l_tumor1) * dc_v_tumor1 - j_dc_tumor * sat_t1 * dc_v_tumor1 * v_v_tumor1
    d_m_dc_i_tumor1 <- j_dc_tumor * sat_t1 * dc_v_tumor1 * v_v_tumor1 - l_tumor1 * sat_lnode * f_recirc_phagocyte_tumor * dc_i_tumor1 - f_maturation_apc_dc * (a_c_dc * c_i_tumor1 + a_c_dead_dc * c_i_tumor_dead1) * dc_i_tumor1 * v_i_tumor1
    d/dt(m_dc_i_tumor1) <- d_m_dc_i_tumor1
    d/dt(m_apc_v_tumor1) <- q_tumor1 * apc_v_blood - (q_tumor1 - l_tumor1) * apc_v_tumor1 - (k_sup_m2_apc * m2_v_tumor1 + k_sup_treg_apc * treg_v_tumor1) * apc_v_tumor1 * v_v_tumor1 - j_organ * sat_t1 * apc_v_tumor1 * v_v_tumor1
    d_m_apc_i_tumor1 <- j_organ * sat_t1 * apc_v_tumor1 * v_v_tumor1 - l_tumor1 * sat_lnode * f_recirc_phagocyte_tumor * apc_i_tumor1 + f_maturation_apc_dc * (a_c_dc * c_i_tumor1 + a_c_dead_dc * c_i_tumor_dead1) * dc_i_tumor1 * v_i_tumor1 + f_maturation_apc_m1 * (a_c_m1 * c_i_tumor1 + a_c_dead_m1 * c_i_tumor_dead1) * m1_i_tumor1 * v_i_tumor1 - (k_sup_m2_apc * m2_i_tumor1 + k_sup_treg_apc * treg_i_tumor1) * apc_i_tumor1 * v_i_tumor1
    d/dt(m_apc_i_tumor1) <- d_m_apc_i_tumor1
    d/dt(m_te1_v_tumor1) <- q_tumor1 * te1_v_blood - (q_tumor1 - l_tumor1) * te1_v_tumor1 - (k_sup_m2_te1 * m2_v_tumor1 + k_sup_treg_te1 * treg_v_tumor1) * te1_v_tumor1 * v_v_tumor1 - j_te1_tumor * sat_t1 * te1_v_tumor1 * v_v_tumor1
    d_m_te1_i_tumor1 <- j_te1_tumor * sat_t1 * te1_v_tumor1 * v_v_tumor1 - (k_sup_m2_te1 * m2_i_tumor1 + k_sup_treg_te1 * treg_i_tumor1) * te1_i_tumor1 * v_i_tumor1
    d/dt(m_te1_i_tumor1) <- d_m_te1_i_tumor1
    d/dt(m_m1_v_tumor1) <- q_tumor1 * m1_v_blood - (q_tumor1 - l_tumor1) * m1_v_tumor1 - j_m1_tumor * sat_t1 * m1_v_tumor1 * v_v_tumor1
    d_m_m1_i_tumor1 <- j_m1_tumor * sat_t1 * m1_v_tumor1 * v_v_tumor1 - l_tumor1 * sat_lnode * f_recirc_phagocyte_tumor * m1_i_tumor1 - f_maturation_apc_m1 * (a_c_m1 * c_i_tumor1 + a_c_dead_m1 * c_i_tumor_dead1) * m1_i_tumor1 * v_i_tumor1 - x_m1_to_m2 * c_i_tumor1 * m1_i_tumor1 * v_i_tumor1
    d/dt(m_m1_i_tumor1) <- d_m_m1_i_tumor1
    d/dt(m_m2_v_tumor1) <- q_tumor1 * m2_v_blood - (q_tumor1 - l_tumor1) * m2_v_tumor1 - j_m2_tumor * sat_t1 * m2_v_tumor1 * v_v_tumor1
    d_m_m2_i_tumor1 <- j_m2_tumor * sat_t1 * m2_v_tumor1 * v_v_tumor1 - l_tumor1 * sat_lnode * f_recirc_phagocyte_tumor * m2_i_tumor1 + x_m1_to_m2 * c_i_tumor1 * m1_i_tumor1 * v_i_tumor1
    d/dt(m_m2_i_tumor1) <- d_m_m2_i_tumor1
    d/dt(m_treg_v_tumor1) <- q_tumor1 * treg_v_blood - (q_tumor1 - l_tumor1) * treg_v_tumor1 - j_treg_tumor * sat_t1 * treg_v_tumor1 * v_v_tumor1
    d_m_treg_i_tumor1 <- j_treg_tumor * sat_t1 * treg_v_tumor1 * v_v_tumor1
    d/dt(m_treg_i_tumor1) <- d_m_treg_i_tumor1
    d/dt(v_i_tumor1) <- (d_m_i_tumor1 + d_m_i_tumor_dead1 + d_m_dc_i_tumor1 + d_m_apc_i_tumor1 + d_m_te1_i_tumor1 + d_m_m1_i_tumor1 + d_m_m2_i_tumor1 + d_m_treg_i_tumor1) / cell_i_tumor1

    # =========================================================================
    # 13. Tumor 2 (distant, non-irradiated) cell populations and volume (Supplementary Equations 6-8)
    # =========================================================================
    d_m_i_tumor2 <- (lg_tumor * c_i_tumor2 * sat_t2 - a_c_dc * c_i_tumor2 * (dc_i_tumor2 + apc_i_tumor2) - a_c_m1 * c_i_tumor2 * m1_i_tumor2 - c_i_tumor2 * (k_rc1 * te1_i_tumor2)) * v_i_tumor2
    d/dt(m_i_tumor2) <- d_m_i_tumor2
    d_m_i_tumor_dead2 <- (-a_c_dead_dc * c_i_tumor_dead2 * (dc_i_tumor2 + apc_i_tumor2) - a_c_dead_m1 * c_i_tumor_dead2 * m1_i_tumor2 - clear_tumor_dead * c_i_tumor_dead2 + c_i_tumor2 * (k_rc1 * te1_i_tumor2)) * v_i_tumor2
    d/dt(m_i_tumor_dead2) <- d_m_i_tumor_dead2
    d/dt(m_dc_v_tumor2) <- q_tumor2 * dc_v_blood - (q_tumor2 - l_tumor2) * dc_v_tumor2 - j_dc_tumor * sat_t2 * dc_v_tumor2 * v_v_tumor2
    d_m_dc_i_tumor2 <- j_dc_tumor * sat_t2 * dc_v_tumor2 * v_v_tumor2 - l_tumor2 * sat_lnode * f_recirc_phagocyte_tumor * dc_i_tumor2 - f_maturation_apc_dc * (a_c_dc * c_i_tumor2 + a_c_dead_dc * c_i_tumor_dead2) * dc_i_tumor2 * v_i_tumor2
    d/dt(m_dc_i_tumor2) <- d_m_dc_i_tumor2
    d/dt(m_apc_v_tumor2) <- q_tumor2 * apc_v_blood - (q_tumor2 - l_tumor2) * apc_v_tumor2 - (k_sup_m2_apc * m2_v_tumor2 + k_sup_treg_apc * treg_v_tumor2) * apc_v_tumor2 * v_v_tumor2 - j_organ * sat_t2 * apc_v_tumor2 * v_v_tumor2
    d_m_apc_i_tumor2 <- j_organ * sat_t2 * apc_v_tumor2 * v_v_tumor2 - l_tumor2 * sat_lnode * f_recirc_phagocyte_tumor * apc_i_tumor2 + f_maturation_apc_dc * (a_c_dc * c_i_tumor2 + a_c_dead_dc * c_i_tumor_dead2) * dc_i_tumor2 * v_i_tumor2 + f_maturation_apc_m1 * (a_c_m1 * c_i_tumor2 + a_c_dead_m1 * c_i_tumor_dead2) * m1_i_tumor2 * v_i_tumor2 - (k_sup_m2_apc * m2_i_tumor2 + k_sup_treg_apc * treg_i_tumor2) * apc_i_tumor2 * v_i_tumor2
    d/dt(m_apc_i_tumor2) <- d_m_apc_i_tumor2
    d/dt(m_te1_v_tumor2) <- q_tumor2 * te1_v_blood - (q_tumor2 - l_tumor2) * te1_v_tumor2 - (k_sup_m2_te1 * m2_v_tumor2 + k_sup_treg_te1 * treg_v_tumor2) * te1_v_tumor2 * v_v_tumor2 - j_te1_tumor * sat_t2 * te1_v_tumor2 * v_v_tumor2
    d_m_te1_i_tumor2 <- j_te1_tumor * sat_t2 * te1_v_tumor2 * v_v_tumor2 - (k_sup_m2_te1 * m2_i_tumor2 + k_sup_treg_te1 * treg_i_tumor2) * te1_i_tumor2 * v_i_tumor2
    d/dt(m_te1_i_tumor2) <- d_m_te1_i_tumor2
    d/dt(m_m1_v_tumor2) <- q_tumor2 * m1_v_blood - (q_tumor2 - l_tumor2) * m1_v_tumor2 - j_m1_tumor * sat_t2 * m1_v_tumor2 * v_v_tumor2
    d_m_m1_i_tumor2 <- j_m1_tumor * sat_t2 * m1_v_tumor2 * v_v_tumor2 - l_tumor2 * sat_lnode * f_recirc_phagocyte_tumor * m1_i_tumor2 - f_maturation_apc_m1 * (a_c_m1 * c_i_tumor2 + a_c_dead_m1 * c_i_tumor_dead2) * m1_i_tumor2 * v_i_tumor2 - x_m1_to_m2 * c_i_tumor2 * m1_i_tumor2 * v_i_tumor2
    d/dt(m_m1_i_tumor2) <- d_m_m1_i_tumor2
    d/dt(m_m2_v_tumor2) <- q_tumor2 * m2_v_blood - (q_tumor2 - l_tumor2) * m2_v_tumor2 - j_m2_tumor * sat_t2 * m2_v_tumor2 * v_v_tumor2
    d_m_m2_i_tumor2 <- j_m2_tumor * sat_t2 * m2_v_tumor2 * v_v_tumor2 - l_tumor2 * sat_lnode * f_recirc_phagocyte_tumor * m2_i_tumor2 + x_m1_to_m2 * c_i_tumor2 * m1_i_tumor2 * v_i_tumor2
    d/dt(m_m2_i_tumor2) <- d_m_m2_i_tumor2
    d/dt(m_treg_v_tumor2) <- q_tumor2 * treg_v_blood - (q_tumor2 - l_tumor2) * treg_v_tumor2 - j_treg_tumor * sat_t2 * treg_v_tumor2 * v_v_tumor2
    d_m_treg_i_tumor2 <- j_treg_tumor * sat_t2 * treg_v_tumor2 * v_v_tumor2
    d/dt(m_treg_i_tumor2) <- d_m_treg_i_tumor2
    d/dt(v_i_tumor2) <- (d_m_i_tumor2 + d_m_i_tumor_dead2 + d_m_dc_i_tumor2 + d_m_apc_i_tumor2 + d_m_te1_i_tumor2 + d_m_m1_i_tumor2 + d_m_m2_i_tumor2 + d_m_treg_i_tumor2) / cell_i_tumor2

    # =========================================================================
    # 14. Derived observables (total tumor volumes in cm^3 and mm^3)
    # =========================================================================
    v_tumor1 <- v_i_tumor1 + v_v_tumor1
    v_tumor2 <- v_i_tumor2 + v_v_tumor2
    v_tumor1_mm3 <- v_tumor1 * 1000
    v_tumor2_mm3 <- v_tumor2 * 1000

    # No IIV and no residual-error model: Hadjigeorgiou 2026 calibrated a
    # deterministic PBPK-QSP ODE system by 50-replicate bootstrap genetic
    # algorithm minimization of SSE against bilateral B16F10GP mouse tumor
    # volume curves.
  })
}
