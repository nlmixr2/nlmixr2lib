Chen_2021_neutrophil_qsp <- function() {
  description <- paste(
    "QSP. Whole-body circulatory neutrophil quantitative systems pharmacology",
    "model (Chen 2021) linking bone marrow granulopoiesis (progenitor cell",
    "cycle G1/S/G2M, metamyelocytes, band cells, and segmented neutrophils),",
    "organ-specific neutrophil trafficking (transendothelial migration,",
    "elimination, and lymphatic recycling across lung, liver, spleen, bone",
    "marrow, other tissues, lymph node, and venous/arterial blood pools with",
    "intravascular margination), endogenous G-CSF rapid-binding target-mediated",
    "disposition and regulation, exogenous filgrastim and pegfilgrastim PK/PD,",
    "and paclitaxel plus carboplatin PK and progenitor cell-cycle apoptosis PD.",
    "Forty-two ODEs and 82 parameters (21 estimated in two naive-pooled-data",
    "steps from 111In-labeled neutrophil tracer kinetics and healthy-volunteer",
    "pegfilgrastim/filgrastim PK/PD; 61 fixed from physiology and prior",
    "granulopoiesis/BMT studies), with 56 fixed log-normal IIV variances",
    "reproducing published virtual-population basal homeostasis and clinical",
    "paclitaxel-carboplatin neutropenia prediction intervals. Endogenous states",
    "are initialized analytically at exact steady state at t = 0 for every",
    "parameter draw. Residual-error magnitudes are not tabulated in the source",
    "and are omitted.",
    sep = " "
  )
  reference <- paste(
    "Chen W, Boras B, Sung T, Hu W, Spilker ME, D'Argenio DZ (2021).",
    "A whole-body circulatory neutrophil model with application to predicting",
    "clinical neutropenia from in vitro studies.",
    "CPT Pharmacometrics Syst Pharmacol 10(7):671-683.",
    "doi:10.1002/psp4.12620. PMID: 33793091. PMCID: PMC8302245.",
    "Model equations from Equations 1-3 and Supplementary Information S1;",
    "parameter estimates and fixed physiological/drug values from Tables 1-2,",
    "Supplementary Table S3-1, and Supplementary Data S1 (ADAPT 5 Fortran code).",
    sep = " "
  )
  vignette <- "Chen_2021_neutrophil_qsp"

  paper_specific_compartments <- c(
    "bm_g1",
    "bm_s",
    "bm_g2m",
    "bm_m1",
    "bm_m2",
    "bm_m3",
    "bm_b1",
    "bm_b2",
    "bm_b3",
    "bm_band_v",
    "bm_s1",
    "bm_s2",
    "bm_s3",
    "bm_seg_v",
    "bm_seg_is",
    "blood_seg_vein",
    "blood_marg_vein",
    "blood_band_vein",
    "blood_seg_artery",
    "blood_marg_artery",
    "lung_v",
    "lung_is",
    "liver_v",
    "liver_is",
    "spleen_v",
    "spleen_is",
    "other_v",
    "other_is",
    "lymph_node",
    "depot_fil",
    "c_gcsf_total",
    "depot_peg",
    "tran1_peg",
    "tran2_peg",
    "tran3_peg",
    "c_peg_total",
    "ptx_central",
    "ptx_periph1",
    "ptx_periph2",
    "cpt_central",
    "cpt_periph1",
    "cpt_dna_damage"
  )

  dosing <- c(
    "depot_fil",
    "c_gcsf_total",
    "depot_peg",
    "ptx_central",
    "cpt_central"
  )

  paper_specific_parameters <- c(
    "ll_lung",
    "ll_liver",
    "ll_spleen",
    "ll_other",
    "lk_bm_g2m_bm_g1",
    "lk_bm_g1_bm_m1",
    "lk_band_seg",
    "lk_marg_seg",
    "lk_extravasation",
    "r_sm_ms",
    "lf_tissue",
    "lden_gcsf",
    "lf_fil",
    "lf_peg",
    "lq1_ptx",
    "lv1_ptx",
    "lv2_ptx",
    "lv3_ptx",
    "lk_ptx",
    "lv1_cpt",
    "lv2_cpt",
    "lk_cpt",
    "lk_cptd",
    "lk_bm_g1_bm_s",
    "lk_bm_s_bm_g2m"
  )

  units <- list(
    time = "h",
    dosing = "ug (filgrastim), ug/kg (pegfilgrastim), mg (paclitaxel and carboplatin)",
    concentration = "10^9 cells/L (ANC), ng/mL (G-CSF and pegfilgrastim), nM (paclitaxel), uM (carboplatin)"
  )

  covariateData <- list()

  compartmentData <- list(
    bm_g1 = list(analyte = "G1-phase progenitor cells", units = "cells/L", specimen = "tissue", verified = TRUE),
    bm_s = list(analyte = "S-phase progenitor cells", units = "cells/L", specimen = "tissue", verified = TRUE),
    bm_g2m = list(analyte = "G2/M-phase progenitor cells", units = "cells/L", specimen = "tissue", verified = TRUE),
    bm_m1 = list(analyte = "early metamyelocytes", units = "cells/L", specimen = "tissue", verified = TRUE),
    bm_m2 = list(analyte = "mid metamyelocytes", units = "cells/L", specimen = "tissue", verified = TRUE),
    bm_m3 = list(analyte = "late metamyelocytes", units = "cells/L", specimen = "tissue", verified = TRUE),
    bm_b1 = list(analyte = "early bone marrow band cells", units = "cells/L", specimen = "tissue", verified = TRUE),
    bm_b2 = list(analyte = "mid bone marrow band cells", units = "cells/L", specimen = "tissue", verified = TRUE),
    bm_b3 = list(analyte = "late bone marrow band cells", units = "cells/L", specimen = "tissue", verified = TRUE),
    bm_band_v = list(
      analyte = "bone marrow vascular band cells",
      units = "cells/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    bm_s1 = list(
      analyte = "early bone marrow segmented neutrophils",
      units = "cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    bm_s2 = list(
      analyte = "mid bone marrow segmented neutrophils",
      units = "cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    bm_s3 = list(
      analyte = "late bone marrow segmented neutrophils",
      units = "cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    bm_seg_v = list(
      analyte = "bone marrow vascular segmented neutrophils",
      units = "cells/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    bm_seg_is = list(
      analyte = "bone marrow interstitial segmented neutrophils",
      units = "cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    blood_seg_vein = list(
      analyte = "venous circulating segmented neutrophils",
      units = "cells/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    blood_marg_vein = list(
      analyte = "venous marginated neutrophils",
      units = "cells/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    blood_band_vein = list(
      analyte = "venous circulating band cells",
      units = "cells/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    blood_seg_artery = list(
      analyte = "arterial circulating segmented neutrophils",
      units = "cells/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    blood_marg_artery = list(
      analyte = "arterial marginated neutrophils",
      units = "cells/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    lung_v = list(analyte = "lung vascular neutrophils", units = "cells/L", specimen = "whole blood", verified = TRUE),
    lung_is = list(analyte = "lung interstitial neutrophils", units = "cells/L", specimen = "tissue", verified = TRUE),
    liver_v = list(
      analyte = "liver vascular neutrophils",
      units = "cells/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    liver_is = list(
      analyte = "liver interstitial neutrophils",
      units = "cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_v = list(
      analyte = "spleen vascular neutrophils",
      units = "cells/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    spleen_is = list(
      analyte = "spleen interstitial neutrophils",
      units = "cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    other_v = list(
      analyte = "other-organs vascular neutrophils",
      units = "cells/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    other_is = list(
      analyte = "other-organs interstitial neutrophils",
      units = "cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    lymph_node = list(analyte = "lymph node neutrophils", units = "cells/L", specimen = "lymph", verified = TRUE),
    depot_fil = list(analyte = "filgrastim", units = "ug", specimen = "administration site", verified = TRUE),
    c_gcsf_total = list(analyte = "total G-CSF and filgrastim", units = "ng/mL", specimen = "plasma", verified = TRUE),
    depot_peg = list(analyte = "pegfilgrastim", units = "ug/kg", specimen = "administration site", verified = TRUE),
    tran1_peg = list(analyte = "pegfilgrastim", units = "ug/kg", specimen = "administration site", verified = TRUE),
    tran2_peg = list(analyte = "pegfilgrastim", units = "ug/kg", specimen = "administration site", verified = TRUE),
    tran3_peg = list(analyte = "pegfilgrastim", units = "ug/kg", specimen = "administration site", verified = TRUE),
    c_peg_total = list(analyte = "total pegfilgrastim", units = "ng/mL", specimen = "plasma", verified = TRUE),
    ptx_central = list(analyte = "paclitaxel", units = "mg", specimen = "plasma", verified = TRUE),
    ptx_periph1 = list(analyte = "paclitaxel", units = "mg", specimen = "tissue", verified = TRUE),
    ptx_periph2 = list(analyte = "paclitaxel", units = "mg", specimen = "tissue", verified = TRUE),
    cpt_central = list(analyte = "carboplatin", units = "mg", specimen = "plasma", verified = TRUE),
    cpt_periph1 = list(analyte = "carboplatin", units = "mg", specimen = "tissue", verified = TRUE),
    cpt_dna_damage = list(
      analyte = "carboplatin platinum-DNA adduct damage signal",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 102L,
    n_studies = 6L,
    disease_state = paste(
      "Healthy adult volunteers (3 radiolabeled-neutrophil tracer studies,",
      "32 subjects in pegfilgrastim PK/PD study, 24 subjects in filgrastim",
      "PK/PD study) and 46 adult patients with advanced solid malignancies",
      "(Phase I paclitaxel plus carboplatin evaluation cohort).",
      sep = " "
    ),
    dose_range = paste(
      "Pegfilgrastim 30, 60, 100, and 300 ug/kg single SC dose; filgrastim",
      "5 ug/kg IV infusion and 1 ug/kg SC injection; paclitaxel 150-200 mg/m2",
      "3 h IV infusion on day 0 plus carboplatin 30 min IV infusion targeting",
      "AUC 6 mg*min/mL; in vitro BMT assay paclitaxel 0.0762-500 nM and",
      "carboplatin 0.00762-50 uM for 5 days.",
      sep = " "
    ),
    notes = paste(
      "Pooled multi-source QSP development and evaluation (Methods, Study data",
      "and Supplementary Table S4). n_subjects = 32 (pegfilgrastim, ref 11) +",
      "24 (filgrastim, ref 12) + 46 (paclitaxel/carboplatin trial, ref 14) =",
      "102, excluding the digitized mean curves from three normal-human",
      "111In-labeled neutrophil tracer studies (refs 8-10, sample sizes not",
      "tabulated in Chen 2021). Individual-level demographics (age, weight,",
      "sex, race) are not tabulated in Chen 2021; physiological organ volumes",
      "and flows correspond to a reference adult human (refs 18-19).",
      sep = " "
    )
  )

  ini({
    # =========================================================================
    # Time unit is HOURS (h). Table S3-1 parameters reported per day (/d, L/d,
    # d, 1/nM/d, 1/uM/d) are converted inline (/ 24 or * 24) so the stored
    # value matches the model time unit and the label unit.
    #
    # Estimated vs fixed:
    # - 8 organ clearances in Table 1: estimated (Step 1, tracer kinetics)
    # - 13 G-CSF / granulopoiesis / PK parameters in Table 2: estimated (Step 2)
    #   (Emax_GCSF^PC0 is the secondary parameter 2 * Emax_GCSF^PC-M in model())
    # - All remaining 61 physiological, bone marrow, G-CSF, filgrastim,
    #   pegfilgrastim, paclitaxel, and carboplatin parameters and all 56 IIV
    #   variances in Table S3-1 / DataS1.for PRIOR: wrapped in fixed().
    # =========================================================================

    # --- 1. Organ plasma flows (L/h) -- Table S3-1 (fixed, ref 18) -----------
    lq_lung   <- fixed(log(180))   ; label("Lung plasma flow rate (L/h)")          # Table S3-1 Qlung = 180 L/h
    lq_liver  <- fixed(log(11.6))  ; label("Liver plasma flow rate (L/h)")         # Table S3-1 Qliver = 11.6 L/h
    lq_spleen <- fixed(log(8.28))  ; label("Spleen plasma flow rate (L/h)")        # Table S3-1 Qspleen = 8.28 L/h
    lq_bone_marrow     <- fixed(log(8.28))  ; label("Bone marrow plasma flow rate (L/h)")   # Table S3-1 Qbm = 8.28 L/h
    lq_other  <- fixed(log(151.8)) ; label("Other organs plasma flow rate (L/h)")  # Table S3-1 Qother = 151.8 L/h

    # --- 2. Organ and blood volumes (L) -- Table S3-1 (fixed, ref 18) --------
    lv_vein      <- fixed(log(2.33))   ; label("Venous blood volume (L)")                      # Table S3-1 Vvein = 2.33 L
    lv_artery    <- fixed(log(1.16))   ; label("Arterial blood volume (L)")                    # Table S3-1 Vartery = 1.16 L
    lv_lung_v    <- fixed(log(0.1))    ; label("Lung vascular space volume (L)")               # Table S3-1 Vlungv = 0.1 L
    lv_lung_is   <- fixed(log(0.3))    ; label("Lung interstitial space volume (L)")           # Table S3-1 Vlungis = 0.3 L
    lv_liver_v   <- fixed(log(0.181))  ; label("Liver vascular space volume (L)")              # Table S3-1 Vliverv = 0.181 L
    lv_liver_is  <- fixed(log(0.362))  ; label("Liver interstitial space volume (L)")          # Table S3-1 Vliveris = 0.362 L
    lv_spleen_v  <- fixed(log(0.017))  ; label("Spleen vascular space volume (L)")             # Table S3-1 Vspleenv = 0.017 L
    lv_spleen_is <- fixed(log(0.0347)) ; label("Spleen interstitial space volume (L)")         # Table S3-1 Vspleenis = 0.0347 L
    lv_bone_marrow_v      <- fixed(log(0.15))   ; label("Bone marrow vascular space volume (L)")        # Table S3-1 Vbmv = 0.15 L
    lv_bone_marrow_is     <- fixed(log(0.279))  ; label("Bone marrow interstitial space volume (L)")    # Table S3-1 Vbmis = 0.279 L
    lv_bone_marrow_cell   <- fixed(log(1.05))   ; label("Bone marrow cellular space volume (L)")        # Table S3-1 Vbmcell = 1.05 L
    lv_other_v   <- fixed(log(1.25))   ; label("Other organs vascular space volume (L)")       # Table S3-1 Votherv = 1.25 L
    lv_other_is  <- fixed(log(7.39))   ; label("Other organs interstitial space volume (L)")   # Table S3-1 Votheris = 7.39 L
    lv_lymph     <- fixed(log(0.175))  ; label("Lymph node volume (L)")                        # Table S3-1 Vlymph = 0.175 L

    # --- 3. Lymphatic flows (L/h) -- Table S3-1 (fixed, 0.2% of plasma flow) -
    ll_lung   <- fixed(log(0.36))  ; label("Lung lymphatic flow rate (L/h)")         # Table S3-1 Llung = 0.36 L/h
    ll_liver  <- fixed(log(0.024)) ; label("Liver lymphatic flow rate (L/h)")        # Table S3-1 Lliver = 0.024 L/h
    ll_spleen <- fixed(log(0.017)) ; label("Spleen lymphatic flow rate (L/h)")       # Table S3-1 Lspleen = 0.017 L/h
    lq_lymph_bone_marrow     <- fixed(log(0.017)) ; label("Bone marrow lymphatic flow rate (L/h)")  # Table S3-1 Lbm = 0.017 L/h
    ll_other  <- fixed(log(0.304)) ; label("Other organs lymphatic flow rate (L/h)") # Table S3-1 Lother = 0.304 L/h

    # --- 4. Organ neutrophil clearances (L/h) -- Table 1 (estimated) ---------
    lcl_lung_tm   <- log(2.63)   ; label("Lung transendothelial migration clearance (L/h)")          # Table 1 CLlungtm = 2.63 (RSE 10%)
    lcl_liver_tm  <- log(1.15)   ; label("Liver transendothelial migration clearance (L/h)")         # Table 1 CLlivertm = 1.15 (RSE 11%)
    lcl_spleen_tm <- log(3.59)   ; label("Spleen transendothelial migration clearance (L/h)")        # Table 1 CLspleentm = 3.59 (RSE 11%)
    lcl_bone_marrow_tm     <- log(0.753)  ; label("Bone marrow transendothelial migration clearance (L/h)")   # Table 1 CLbmtm = 0.753 (RSE 7.3%)
    cl_other_tm   <- fixed(0)    ; label("Other organs transendothelial migration clearance (L/h)")  # Table S3-1 CLothertm = 0; dropped in Results
    lcl_lung_el   <- log(0.36)   ; label("Lung neutrophil elimination clearance (L/h)")              # Table 1 CLlungel = 0.36 (RSE 28%)
    lcl_liver_el  <- log(0.195)  ; label("Liver neutrophil elimination clearance (L/h)")             # Table 1 CLliverel = 0.195 (RSE 6.6%)
    lcl_spleen_el <- log(0.0169) ; label("Spleen neutrophil elimination clearance (L/h)")            # Table 1 CLspleenel = 0.0169 (RSE 15%)
    lcl_bone_marrow_el     <- log(0.0672) ; label("Bone marrow neutrophil elimination clearance (L/h)")       # Table 1 CLbmel = 0.0672 (RSE 11%)

    # --- 5. Bone marrow cell-cycle & maturation -- Table S3-1 & Table 2 ------
    lk_bm_g1_bm_s    <- fixed(log(0.840))  ; label("Progenitor transition rate constant from G1 to S (1/h)")            # Table S3-1 k1 = 0.840 /h (ref 7)
    lk_bm_s_bm_g2m    <- fixed(log(0.333))  ; label("Progenitor transition rate constant from S to G2/M (1/h)")          # Table S3-1 k2 = 0.333 /h (ref 7)
    lk_bm_g2m_bm_g1    <- fixed(log(0.708))  ; label("Progenitor transition rate constant from G2/M to G1 (1/h)")         # Table S3-1 k3 = 0.708 /h (ref 7)
    lk_bm_g1_bm_m1    <- fixed(log(0.0629)) ; label("Progenitor differentiation rate constant to metamyelocytes (1/h)")  # Table S3-1 k4 = 0.0629 /h (ref 7)
    lmtt_meta <- fixed(log(40.0))   ; label("Mean maturation time of metamyelocytes (h)")                        # Table S3-1 taumeta = 40.0 h (ref 7)
    lmtt_band <- fixed(log(66.0))   ; label("Mean maturation time of band cells (h)")                            # Table S3-1 tauband = 66.0 h (ref 7)
    lmtt_seg  <- fixed(log(95.0))   ; label("Mean maturation time of segmented neutrophils (h)")                 # Table S3-1 tauseg = 95.0 h (ref 7)
    lkdeath_ineffective_granulopoiesis     <- log(0.103)         ; label("Ineffective granulopoiesis loss rate constant (1/h)")               # Table 2 kig = 0.103 /h (RSE 6.5%)
    lkprod_progenitor      <- fixed(log(0.73e10)); label("Basal progenitor cell production rate (cells/L/h)")                 # Table S3-1 PC0 = 0.73e10 cells/L/h (ref 7)

    # --- 6. Blood margination & circulation -- Table S3-1 & Table 2 ----------
    lk_band_seg     <- log(0.0653)       ; label("Blood band cell maturation rate constant to segmented neutrophil (1/h)") # Table 2 kBS = 0.0653 /h (RSE 4.2%)
    lk_marg_seg     <- fixed(log(5.14))  ; label("Demargination rate constant from Mb to Sb (1/h)")                        # Table S3-1 kMS = 5.14 /h (ref 7)
    lk_extravasation     <- fixed(log(0.185)) ; label("Extravasation rate constant of circulating blood neutrophils (1/h)")     # Table S3-1 kME = 0.185 /h (ref 7)
    r_sm_ms   <- fixed(1.13)       ; label("Margination-to-demargination rate ratio kSM/kMS (unitless)")             # DataS1.for line 297 Ksm = 1.13*Kms (gives 5.808 /h vs Table S3-1 5.81 /h)
    lf_tissue <- log(0.226)        ; label("Fraction of extravasating blood neutrophils circulating to tissues (fraction)") # Table 2 ftissue = 0.226 (RSE 14%)

    # --- 7. G-CSF regulation PD -- Table 2 & Table S3-1 ----------------------
    lec50_gcsf_pc   <- log(4.10)        ; label("G-CSF EC50 for progenitor cell stimulation (ng/mL)")                       # Table 2 EC50GCSFPC = 4.10 ng/mL (RSE 13%)
    lemax_gcsf_pcm  <- log(1.17)        ; label("Relative max G-CSF stimulation of differentiation to metamyelocytes (unitless)") # Table 2 EmaxGCSFPC-M = 1.17 (RSE 8.0%); EmaxGCSFPC0 = 2*EmaxGCSFPC-M in model()
    limax_gcsf_bm   <- log(0.494)       ; label("Max G-CSF inhibition of bone marrow mean maturation times (fraction)")     # Table 2 ImaxGCSFBM = 0.494 (RSE 6.5%)
    lec50_gcsf_bm   <- log(2.87)        ; label("G-CSF EC50 for bone marrow maturation and mobilization (ng/mL)")           # Table 2 EC50GCSFBM = 2.87 ng/mL (RSE 5.2%)
    lemax_gcsf_band <- log(0.00421)     ; label("Max G-CSF mobilization rate constant of marrow band cells (1/h)")          # Table 2 EmaxGCSFband = 0.00421 /h (RSE 2.5%)
    lemax_gcsf_seg  <- log(0.0343)      ; label("Max G-CSF mobilization rate constant of marrow segmented neutrophils (1/h)") # Table 2 EmaxGCSFseg = 0.0343 /h (RSE 2.9%)
    lec50_gcsf_marg <- fixed(log(0.664)); label("G-CSF EC50 for blood neutrophil margination (ng/mL)")                      # Table S3-1 EC50GCSFmarg = 0.664 ng/mL (ref 7)
    lemax_gcsf_marg <- fixed(log(0.598)); label("Relative max G-CSF stimulation of blood neutrophil margination (unitless)")# Table S3-1 EmaxGCSFmarg = 0.598 (ref 7)

    # --- 8. G-CSF, filgrastim, and pegfilgrastim PK -- Table 2 & Table S3-1 --
    lkd_gcsf   <- fixed(log(4.50))       ; label("G-CSF receptor dissociation constant (ng/mL)")                   # Table S3-1 kD = 4.50 ng/mL (ref 7)
    lc0_gcsf   <- fixed(log(0.03))       ; label("Basal endogenous free G-CSF concentration (ng/mL)")              # Table S3-1 C_GCSF^0 = 0.03 ng/mL (ref 7)
    lden_gcsf  <- fixed(log(0.108))      ; label("G-CSF receptor density per neutrophil (fg/cell)")                # Table S3-1 Den = 0.108 fg/cell (ref 7)
    lkel_gcsf  <- log(0.374)             ; label("Endogenous G-CSF and filgrastim linear elimination rate constant (1/h)") # Table 2 kelGCSF = 0.374 /h (RSE 2.0%)
    lkint_gcsf <- log(0.0807)            ; label("G-CSF and filgrastim receptor internalization rate constant (1/h)")       # Table 2 kintGCSF = 0.0807 /h (RSE 27%)
    lkel_peg   <- log(0.02533)           ; label("Pegfilgrastim linear elimination rate constant (1/h)")           # Table 2 kelPEG = 0.02533 /h (RSE 4.0%)
    lkint_peg  <- log(1.55)              ; label("Pegfilgrastim receptor internalization rate constant (1/h)")     # Table 2 kintPEG = 1.55 /h (RSE 1.3%)
    lv_fil     <- fixed(log(1.33))       ; label("Filgrastim volume of distribution (L)")                          # Table S3-1 VFil = 1.33 L (ref 7)
    lka_fil    <- fixed(log(15.9 / 24))  ; label("Filgrastim SC absorption rate constant (1/h)")                   # Table S3-1 kaFil = 15.9 /d = 0.6625 /h (ref 7)
    lf_fil     <- fixed(log(0.245))      ; label("Filgrastim SC bioavailability (fraction)")                       # Table S3-1 fFil = 0.245 (ref 7)
    lka_peg    <- fixed(log(0.547 / 24)) ; label("Pegfilgrastim SC absorption rate constant (1/h)")                # Table S3-1 ka_peg = 0.547 /d = 0.02279 /h (ref 7)
    ltlag_peg  <- fixed(log(0.00928 * 24)); label("Pegfilgrastim SC transit absorption delay time (h)")            # Table S3-1 tlag = 0.00928 d = 0.2227 h (ref 7)
    lv_peg     <- fixed(log(72.4))       ; label("Pegfilgrastim volume of distribution (mL/kg)")                   # Table S3-1 VPEG = 72.4 mL/kg (ref 7)
    lf_peg     <- fixed(log(1.0))        ; label("Pegfilgrastim SC bioavailability at 30 ug/kg reference (fraction)") # Table S3-1 fPEG = 1, 0.943, 1.01, 0.798 for 30, 60, 100, 300 ug/kg

    # --- 9. Paclitaxel and carboplatin PK/PD -- Table S3-1 (fixed, refs 7,13)-
    lcl_ptx    <- fixed(log(10296 / 24)) ; label("Paclitaxel unbound central clearance (L/h)")                       # Table S3-1 CL^PTX = 10296 L/d = 429 L/h
    lq1_ptx    <- fixed(log(3216 / 24))  ; label("Paclitaxel intercompartmental clearance to peripheral 1 (L/h)")    # Table S3-1 Q1^PTX = 3216 L/d = 134 L/h
    lq2_ptx    <- fixed(log(5112 / 24))  ; label("Paclitaxel intercompartmental clearance to peripheral 2 (L/h)")    # Table S3-1 Q2^PTX = 5112 L/d = 213 L/h
    lv1_ptx    <- fixed(log(229))        ; label("Paclitaxel unbound central distribution volume (L)")               # Table S3-1 V1^PTX = 229 L (unit typo '1/d' in table)
    lv2_ptx    <- fixed(log(856))        ; label("Paclitaxel first peripheral distribution volume (L)")              # Table S3-1 V2^PTX = 856 L (unit typo '1/d' in table)
    lv3_ptx    <- fixed(log(303))        ; label("Paclitaxel second peripheral distribution volume (L)")             # Table S3-1 V3^PTX = 303 L (unit typo '1/d' in table)
    lk_ptx     <- fixed(log(82.0 / 24))  ; label("Paclitaxel G2/M progenitor apoptosis potency (1/nM/h)")            # Table S3-1 kPTX = 82.0 /nM/d = 3.4167 /nM/h
    lcl_cpt    <- fixed(log(160 / 24))   ; label("Carboplatin central clearance (L/h)")                              # Table S3-1 CL^CPT = 160 L/d = 6.667 L/h
    lq_cpt     <- fixed(log(83.8 / 24))  ; label("Carboplatin intercompartmental clearance (L/h)")                   # Table S3-1 Q^CPT = 83.8 L/d = 3.492 L/h
    lv1_cpt    <- fixed(log(13.7))       ; label("Carboplatin central distribution volume (L)")                      # Table S3-1 V1^CPT = 13.7 L (unit typo '1/d' in table)
    lv2_cpt    <- fixed(log(6.1))        ; label("Carboplatin peripheral distribution volume (L)")                   # Table S3-1 V2^CPT = 6.1 L (unit typo '1/d' in table)
    lk_cpt     <- fixed(log(1.2 / 24))   ; label("Carboplatin progenitor apoptosis potency (1/uM/h)")                # Table S3-1 kCPT = 1.2 /uM/d = 0.05 /uM/h
    lk_cptd    <- fixed(log(0.12 / 24))  ; label("Carboplatin platinum-DNA adduct formation rate constant (1/h)")    # Table S3-1 kCPTd = 0.12 /d = 0.005 /h

    # --- 10. Inter-individual variability -- Table S3-1 & DataS1.for PRIOR ---
    # Fixed log-normal variances omega^2 = log(CV^2 + 1) used for virtual-
    # population Monte Carlo simulations (Figures 3 and 4).
    etalq_lung        ~ fixed(log(0.20^2 + 1))    # Table S3-1 Qlung CV = 20%
    etalq_liver       ~ fixed(log(0.20^2 + 1))    # Table S3-1 Qliver CV = 20%
    etalq_spleen      ~ fixed(log(0.20^2 + 1))    # Table S3-1 Qspleen CV = 20%
    etalq_bone_marrow          ~ fixed(log(0.19^2 + 1))    # Table S3-1 Qbm CV = 19%
    etalq_other       ~ fixed(log(0.26^2 + 1))    # Table S3-1 Qother CV = 26%
    etalv_vein        ~ fixed(log(0.12^2 + 1))    # Table S3-1 Vvein CV = 12%
    etalv_artery      ~ fixed(log(0.12^2 + 1))    # Table S3-1 Vartery CV = 12%
    etalv_lung_v      ~ fixed(log(0.14^2 + 1))    # Table S3-1 Vlungv CV = 14%
    etalv_lung_is     ~ fixed(log(0.14^2 + 1))    # Table S3-1 Vlungis CV = 14%
    etalv_liver_v     ~ fixed(log(0.20^2 + 1))    # Table S3-1 Vliverv CV = 20%
    etalv_liver_is    ~ fixed(log(0.20^2 + 1))    # Table S3-1 Vliveris CV = 20%
    etalv_spleen_v    ~ fixed(log(0.20^2 + 1))    # Table S3-1 Vspleenv CV = 20%
    etalv_spleen_is   ~ fixed(log(0.20^2 + 1))    # Table S3-1 Vspleenis CV = 20%
    etalv_bone_marrow_v        ~ fixed(log(0.19^2 + 1))    # Table S3-1 Vbmv CV = 19%
    etalv_bone_marrow_is       ~ fixed(log(0.19^2 + 1))    # Table S3-1 Vbmis CV = 19%
    etalv_bone_marrow_cell     ~ fixed(log(0.19^2 + 1))    # Table S3-1 Vbmcell CV = 19%
    etalv_other_v     ~ fixed(log(0.26^2 + 1))    # Table S3-1 Votherv CV = 26%
    etalv_other_is    ~ fixed(log(0.26^2 + 1))    # Table S3-1 Votheris CV = 26%
    etall_lung        ~ fixed(log(0.20^2 + 1))    # Table S3-1 Llung CV = 20%
    etall_liver       ~ fixed(log(0.20^2 + 1))    # Table S3-1 Lliver CV = 20%
    etall_spleen      ~ fixed(log(0.20^2 + 1))    # Table S3-1 Lspleen CV = 20%
    etalq_lymph_bone_marrow          ~ fixed(log(0.19^2 + 1))    # Table S3-1 Lbm CV = 19%
    etall_other       ~ fixed(log(0.26^2 + 1))    # Table S3-1 Lother CV = 26%
    etalk_bm_g1_bm_s         ~ fixed(log(0.10^2 + 1))    # Table S3-1 k1 CV = 10%
    etalk_bm_s_bm_g2m         ~ fixed(log(0.10^2 + 1))    # Table S3-1 k2 CV = 10%
    etalk_bm_g2m_bm_g1         ~ fixed(log(0.10^2 + 1))    # Table S3-1 k3 CV = 10%
    etalk_bm_g1_bm_m1         ~ fixed(log(0.45^2 + 1))    # Table S3-1 k4 CV = 45%
    etalmtt_meta      ~ fixed(log(0.59^2 + 1))    # Table S3-1 taumeta CV = 59%
    etalmtt_band      ~ fixed(log(0.58^2 + 1))    # Table S3-1 tauband CV = 58%
    etalmtt_seg       ~ fixed(log(0.59^2 + 1))    # Table S3-1 tauseg CV = 59%
    etalkdeath_ineffective_granulopoiesis          ~ fixed(log(0.04^2 + 1))    # Table S3-1 kig CV = 4.0%
    etalkprod_progenitor           ~ fixed(log(0.48^2 + 1))    # Table S3-1 PC0 CV = 48%
    etalk_band_seg          ~ fixed(log(0.58^2 + 1))    # Table S3-1 kBS CV = 58%
    etalk_marg_seg          ~ fixed(log(0.52^2 + 1))    # Table S3-1 kMS CV = 52%
    etalk_extravasation          ~ fixed(log(0.15^2 + 1))    # Table S3-1 kME CV = 15%
    etalf_tissue      ~ fixed(log(0.15^2 + 1))    # Table S3-1 ftissue CV = 15%
    etalec50_gcsf_pc  ~ fixed(log(1.07^2 + 1))    # Table S3-1 EC50GCSFPC CV = 107%
    etalemax_gcsf_pcm ~ fixed(log(0.11^2 + 1))    # Table S3-1 EmaxGCSFPC-M CV = 11%
    etalimax_gcsf_bm  ~ fixed(log(0.16^2 + 1))    # Table S3-1 ImaxGCSFBM CV = 16%
    etalec50_gcsf_bm  ~ fixed(log(1.07^2 + 1))    # Table S3-1 EC50GCSFBM CV = 107%
    etalemax_gcsf_band ~ fixed(log(0.18^2 + 1))   # Table S3-1 EmaxGCSFband CV = 18%
    etalemax_gcsf_seg ~ fixed(log(0.20^2 + 1))    # Table S3-1 EmaxGCSFseg CV = 20%
    etalec50_gcsf_marg ~ fixed(log(1.07^2 + 1))   # Table S3-1 EC50GCSFmarg CV = 107%
    etalemax_gcsf_marg ~ fixed(log(0.0082^2 + 1)) # Table S3-1 EmaxGCSFmarg CV = 0.82%
    etalkd_gcsf       ~ fixed(log(0.26^2 + 1))    # Table S3-1 kD CV = 26%
    etalc0_gcsf       ~ fixed(log(0.67^2 + 1))    # Table S3-1 C_GCSF^0 CV = 67%
    etalden_gcsf      ~ fixed(log(0.25^2 + 1))    # Table S3-1 Den CV = 25%
    etalkel_gcsf      ~ fixed(log(0.47^2 + 1))    # Table S3-1 kelGCSF CV = 47%
    etalkint_gcsf     ~ fixed(log(1.06^2 + 1))    # Table S3-1 kintGCSF CV = 106%
    etalcl_ptx        ~ fixed(log(0.25^2 + 1))    # Table S3-1 CL^PTX CV = 25%
    etalv1_ptx        ~ fixed(log(0.46^2 + 1))    # Table S3-1 V1^PTX CV = 46%
    etalv2_ptx        ~ fixed(log(0.40^2 + 1))    # Table S3-1 V2^PTX CV = 40%
    etalcl_cpt        ~ fixed(log(0.37^2 + 1))    # Table S3-1 CL^CPT CV = 37%
    etalq_cpt         ~ fixed(log(0.02^2 + 1))    # Table S3-1 Q^CPT CV = 2.0%
    etalv1_cpt        ~ fixed(log(0.44^2 + 1))    # Table S3-1 V1^CPT CV = 44%
    etalv2_cpt        ~ fixed(log(0.76^2 + 1))    # Table S3-1 V2^CPT CV = 76%
  })

  model({
    # =========================================================================
    # 1. Individual parameters (back-transformed from log scale)
    # =========================================================================
    q_lung   <- exp(lq_lung + etalq_lung)
    q_liver  <- exp(lq_liver + etalq_liver)
    q_spleen <- exp(lq_spleen + etalq_spleen)
    q_bm     <- exp(lq_bone_marrow + etalq_bone_marrow)
    q_other  <- exp(lq_other + etalq_other)

    v_vein      <- exp(lv_vein + etalv_vein)
    v_artery    <- exp(lv_artery + etalv_artery)
    v_lung_v    <- exp(lv_lung_v + etalv_lung_v)
    v_lung_is   <- exp(lv_lung_is + etalv_lung_is)
    v_liver_v   <- exp(lv_liver_v + etalv_liver_v)
    v_liver_is  <- exp(lv_liver_is + etalv_liver_is)
    v_spleen_v  <- exp(lv_spleen_v + etalv_spleen_v)
    v_spleen_is <- exp(lv_spleen_is + etalv_spleen_is)
    v_bm_v      <- exp(lv_bone_marrow_v + etalv_bone_marrow_v)
    v_bm_is     <- exp(lv_bone_marrow_is + etalv_bone_marrow_is)
    v_bm_cell   <- exp(lv_bone_marrow_cell + etalv_bone_marrow_cell)
    v_other_v   <- exp(lv_other_v + etalv_other_v)
    v_other_is  <- exp(lv_other_is + etalv_other_is)
    v_lymph     <- exp(lv_lymph)

    l_lung   <- exp(ll_lung + etall_lung)
    l_liver  <- exp(ll_liver + etall_liver)
    l_spleen <- exp(ll_spleen + etall_spleen)
    q_lymph_bone_marrow     <- exp(lq_lymph_bone_marrow + etalq_lymph_bone_marrow)
    l_other  <- exp(ll_other + etall_other)
    l_lymph  <- l_lung + l_liver + l_spleen + q_lymph_bone_marrow + l_other

    cl_lung_tm   <- exp(lcl_lung_tm)
    cl_liver_tm  <- exp(lcl_liver_tm)
    cl_spleen_tm <- exp(lcl_spleen_tm)
    cl_bm_tm     <- exp(lcl_bone_marrow_tm)
    cl_lung_el   <- exp(lcl_lung_el)
    cl_liver_el  <- exp(lcl_liver_el)
    cl_spleen_el <- exp(lcl_spleen_el)
    cl_bm_el     <- exp(lcl_bone_marrow_el)

    k_bm_g1_bm_s    <- exp(lk_bm_g1_bm_s + etalk_bm_g1_bm_s)
    k_bm_s_bm_g2m    <- exp(lk_bm_s_bm_g2m + etalk_bm_s_bm_g2m)
    k_bm_g2m_bm_g1    <- exp(lk_bm_g2m_bm_g1 + etalk_bm_g2m_bm_g1)
    k_bm_g1_bm_m1    <- exp(lk_bm_g1_bm_m1 + etalk_bm_g1_bm_m1)
    mtt_meta <- exp(lmtt_meta + etalmtt_meta)
    mtt_band <- exp(lmtt_band + etalmtt_band)
    mtt_seg  <- exp(lmtt_seg + etalmtt_seg)
    kdeath_ineffective_granulopoiesis     <- exp(lkdeath_ineffective_granulopoiesis + etalkdeath_ineffective_granulopoiesis)
    kprod_progenitor      <- exp(lkprod_progenitor + etalkprod_progenitor)

    k_band_seg     <- exp(lk_band_seg + etalk_band_seg)
    k_marg_seg     <- exp(lk_marg_seg + etalk_marg_seg)
    k_extravasation     <- exp(lk_extravasation + etalk_extravasation)
    k_sm     <- r_sm_ms * k_marg_seg
    f_tissue <- exp(lf_tissue + etalf_tissue)

    ec50_gcsf_pc   <- exp(lec50_gcsf_pc + etalec50_gcsf_pc)
    emax_gcsf_pcm  <- exp(lemax_gcsf_pcm + etalemax_gcsf_pcm)
    emax_gcsf_pc0  <- 2 * emax_gcsf_pcm
    # Clamp Imax < 1 to guard rare extreme upper-tail log-normal draws (>4.4 SD)
    imax_gcsf_bm   <- min(exp(limax_gcsf_bm + etalimax_gcsf_bm), 0.999)
    ec50_gcsf_bm   <- exp(lec50_gcsf_bm + etalec50_gcsf_bm)
    emax_gcsf_band <- exp(lemax_gcsf_band + etalemax_gcsf_band)
    emax_gcsf_seg  <- exp(lemax_gcsf_seg + etalemax_gcsf_seg)
    ec50_gcsf_marg <- exp(lec50_gcsf_marg + etalec50_gcsf_marg)
    emax_gcsf_marg <- exp(lemax_gcsf_marg + etalemax_gcsf_marg)

    kd_gcsf   <- exp(lkd_gcsf + etalkd_gcsf)
    c0_gcsf   <- exp(lc0_gcsf + etalc0_gcsf)
    den_gcsf  <- exp(lden_gcsf + etalden_gcsf)
    kel_gcsf  <- exp(lkel_gcsf + etalkel_gcsf)
    kint_gcsf <- exp(lkint_gcsf + etalkint_gcsf)
    kel_peg   <- exp(lkel_peg)
    kint_peg  <- exp(lkint_peg)
    v_fil     <- exp(lv_fil)
    ka_fil    <- exp(lka_fil)
    f_fil     <- exp(lf_fil)
    ka_peg    <- exp(lka_peg)
    tlag_peg  <- exp(ltlag_peg)
    v_peg     <- exp(lv_peg)
    f_peg     <- exp(lf_peg)

    cl_ptx <- exp(lcl_ptx + etalcl_ptx)
    q1_ptx <- exp(lq1_ptx)
    q2_ptx <- exp(lq2_ptx)
    v1_ptx <- exp(lv1_ptx + etalv1_ptx)
    v2_ptx <- exp(lv2_ptx + etalv2_ptx)
    v3_ptx <- exp(lv3_ptx)
    k_ptx  <- exp(lk_ptx)

    cl_cpt <- exp(lcl_cpt + etalcl_cpt)
    q_cpt  <- exp(lq_cpt + etalq_cpt)
    v1_cpt <- exp(lv1_cpt + etalv1_cpt)
    v2_cpt <- exp(lv2_cpt + etalv2_cpt)
    k_cpt  <- exp(lk_cpt)
    k_cptd <- exp(lk_cptd)

    # =========================================================================
    # 2. Exact analytical basal steady state (C_GCSF = c0_gcsf, no drug)
    #    Eliminates the 1000 h pre-dose burn-in used in ADAPT 5 (DataS1.for)
    #    and guarantees exact steady state for every individual parameter draw.
    # =========================================================================
    vn_0     <- 1 + emax_gcsf_marg * c0_gcsf / (ec50_gcsf_marg + c0_gcsf)
    fs1_0    <- 1 + emax_gcsf_pcm * c0_gcsf / (ec50_gcsf_pc + c0_gcsf)
    fs2_0    <- 1 + emax_gcsf_pc0 * c0_gcsf / (ec50_gcsf_pc + c0_gcsf)
    mat_f_0  <- 1 - imax_gcsf_bm * c0_gcsf / (ec50_gcsf_bm + c0_gcsf)
    mob_b_0  <- emax_gcsf_band * c0_gcsf / (ec50_gcsf_bm + c0_gcsf)
    mob_s_0  <- emax_gcsf_seg * c0_gcsf / (ec50_gcsf_bm + c0_gcsf)

    bm_g1_0  <- (kprod_progenitor * fs2_0) / (k_bm_g1_bm_m1 * fs1_0)
    bm_s_0   <- (k_bm_g1_bm_s / k_bm_s_bm_g2m) * bm_g1_0
    bm_g2m_0 <- (k_bm_g1_bm_s / k_bm_g2m_bm_g1) * bm_g1_0

    km_0     <- 3 / (mtt_meta * mat_f_0)
    bm_m1_0  <- (kprod_progenitor * fs2_0) / km_0
    bm_m2_0  <- bm_m1_0
    bm_m3_0  <- bm_m1_0

    kb_0       <- 3 / (mtt_band * mat_f_0)
    bm_b1_0    <- (km_0 * bm_m3_0) / (kb_0 + mob_b_0)
    bm_b2_0    <- (kb_0 * bm_b1_0) / (kb_0 + mob_b_0)
    bm_b3_0    <- (kb_0 * bm_b2_0) / (kb_0 + mob_b_0)
    bm_band_v_0       <- (mob_b_0 * (bm_b1_0 + bm_b2_0 + bm_b3_0) * v_bm_cell) / (q_bm - q_lymph_bone_marrow)
    blood_band_vein_0 <- ((q_bm - q_lymph_bone_marrow) * bm_band_v_0) / (v_vein * k_band_seg)

    ks_0     <- 3 / (mtt_seg * mat_f_0)
    bm_s1_0  <- (kb_0 * bm_b3_0) / (ks_0 + mob_s_0)
    bm_s2_0  <- (ks_0 * bm_s1_0) / (ks_0 + mob_s_0)
    bm_s3_0  <- (ks_0 * bm_s2_0) / (3 / mtt_seg + mob_s_0 + kdeath_ineffective_granulopoiesis)

    j_bm_seg_0 <- (3 / mtt_seg * bm_s3_0 + mob_s_0 * (bm_s1_0 + bm_s2_0 + bm_s3_0)) * v_bm_cell
    j_band_0   <- k_band_seg * blood_band_vein_0 * v_vein

    alpha_lung_v    <- (f_tissue * k_extravasation * v_vein) / (q_lung - l_lung + cl_lung_tm)
    alpha_lung_is   <- (cl_lung_tm / (l_lung + cl_lung_el)) * alpha_lung_v
    q_sys           <- q_liver + q_spleen + q_bm + q_other
    alpha_art       <- ((q_lung - l_lung) / q_sys) * alpha_lung_v
    alpha_spleen_v  <- (q_spleen / (q_spleen - l_spleen + cl_spleen_tm)) * alpha_art
    alpha_spleen_is <- (cl_spleen_tm / (l_spleen + cl_spleen_el)) * alpha_spleen_v
    alpha_liver_v   <- (q_liver * alpha_art + (q_spleen - l_spleen) * alpha_spleen_v) /
      (q_liver - l_liver + q_spleen - l_spleen + cl_liver_tm)
    alpha_liver_is  <- (cl_liver_tm / (l_liver + cl_liver_el)) * alpha_liver_v
    alpha_other_v   <- (q_other / (q_other - l_other + cl_other_tm)) * alpha_art
    alpha_other_is  <- (cl_other_tm / l_other) * alpha_other_v

    denom_bm_v <- q_bm - q_lymph_bone_marrow + cl_bm_tm
    a_bm_v     <- (q_bm / denom_bm_v) * alpha_art
    b_bm_v     <- j_bm_seg_0 / denom_bm_v
    frac_bm_is <- cl_bm_tm / (q_lymph_bone_marrow + cl_bm_el)
    a_bm_is    <- frac_bm_is * a_bm_v
    b_bm_is    <- frac_bm_is * b_bm_v

    a_ret <- l_lung * alpha_lung_is + l_liver * alpha_liver_is +
      l_spleen * alpha_spleen_is + q_lymph_bone_marrow * a_bm_is + l_other * alpha_other_is +
      (q_liver - l_liver + q_spleen - l_spleen) * alpha_liver_v +
      (q_bm - q_lymph_bone_marrow) * a_bm_v + (q_other - l_other) * alpha_other_v
    b_ret <- j_band_0 + (q_bm - q_lymph_bone_marrow + q_lymph_bone_marrow * frac_bm_is) * b_bm_v

    blood_seg_vein_0    <- b_ret / (k_extravasation * v_vein - a_ret)
    blood_marg_vein_0   <- (k_sm * vn_0 / k_marg_seg) * blood_seg_vein_0
    blood_seg_artery_0  <- alpha_art * blood_seg_vein_0
    blood_marg_artery_0 <- (k_sm * vn_0 / k_marg_seg) * blood_seg_artery_0
    lung_v_0     <- alpha_lung_v * blood_seg_vein_0
    lung_is_0    <- alpha_lung_is * blood_seg_vein_0
    liver_v_0    <- alpha_liver_v * blood_seg_vein_0
    liver_is_0   <- alpha_liver_is * blood_seg_vein_0
    spleen_v_0   <- alpha_spleen_v * blood_seg_vein_0
    spleen_is_0  <- alpha_spleen_is * blood_seg_vein_0
    other_v_0    <- alpha_other_v * blood_seg_vein_0
    other_is_0   <- alpha_other_is * blood_seg_vein_0
    bm_seg_v_0   <- a_bm_v * blood_seg_vein_0 + b_bm_v
    bm_seg_is_0  <- a_bm_is * blood_seg_vein_0 + b_bm_is
    lymph_node_0 <- (l_lung * lung_is_0 + l_liver * liver_is_0 +
      l_spleen * spleen_is_0 + q_lymph_bone_marrow * bm_seg_is_0 + l_other * other_is_0) / l_lymph

    n_blood_0 <- (blood_seg_vein_0 * v_vein + blood_seg_artery_0 * v_artery +
      blood_band_vein_0 * v_vein + blood_marg_vein_0 * v_vein +
      blood_marg_artery_0 * v_artery) / (v_vein + v_artery)
    receptor_0_total      <- 1e-9 * den_gcsf * n_blood_0
    c_gcsf_0_total <- c0_gcsf + receptor_0_total * c0_gcsf / (kd_gcsf + c0_gcsf)
    k_gcsf_prod  <- kel_gcsf * c0_gcsf + kint_gcsf * receptor_0_total * c0_gcsf / (kd_gcsf + c0_gcsf)

    # =========================================================================
    # 3. Dynamic G-CSF / pegfilgrastim competitive rapid binding and PD
    #    Supplementary Information S1 (G-CSF Subsystem)
    # =========================================================================
    n_blood <- (blood_seg_vein * v_vein + blood_seg_artery * v_artery +
      blood_band_vein * v_vein + blood_marg_vein * v_vein +
      blood_marg_artery * v_artery) / (v_vein + v_artery)
    target_total <- 1e-9 * den_gcsf * n_blood

    c_gcsf_pos_total <- max(c_gcsf_total, 0)
    c_peg_pos_total  <- max(c_peg_total, 0)
    c_lig_total      <- c_peg_pos_total + c_gcsf_pos_total
    denom_rb <- (target_total - c_lig_total + kd_gcsf) +
      sqrt((target_total + c_lig_total + kd_gcsf)^2 - 4 * c_lig_total * target_total)
    c_gcsf_unbound <- (2 * c_gcsf_pos_total * kd_gcsf) / denom_rb
    c_peg_unbound  <- (2 * c_peg_pos_total * kd_gcsf) / denom_rb
    c_gcsf_act  <- c_gcsf_unbound + c_peg_unbound

    vn       <- 1 + emax_gcsf_marg * c_gcsf_act / (ec50_gcsf_marg + c_gcsf_act)
    fs1      <- 1 + emax_gcsf_pcm * c_gcsf_act / (ec50_gcsf_pc + c_gcsf_act)
    fs2      <- 1 + emax_gcsf_pc0 * c_gcsf_act / (ec50_gcsf_pc + c_gcsf_act)
    mat_f    <- 1 - imax_gcsf_bm * c_gcsf_act / (ec50_gcsf_bm + c_gcsf_act)
    mob_band <- emax_gcsf_band * c_gcsf_act / (ec50_gcsf_bm + c_gcsf_act)
    mob_seg  <- emax_gcsf_seg * c_gcsf_act / (ec50_gcsf_bm + c_gcsf_act)

    # =========================================================================
    # 4. Paclitaxel (nM) and carboplatin (uM) concentrations and killing
    #    MW(paclitaxel) = 853.91 g/mol: (mg/L) * (1e6 / 853.91) = nmol/L = nM
    #    MW(carboplatin) = 371.25 g/mol: (mg/L) * (1000 / 371.25) = umol/L = uM
    # =========================================================================
    c_ptx_nM  <- max(ptx_central / v1_ptx, 0) * (1e6 / 853.91)
    c_cpt_uM  <- max(cpt_central / v1_cpt, 0) * (1000 / 371.25)
    edrug_ptx <- k_ptx * c_ptx_nM
    edrug_cpt <- k_cpt * max(cpt_dna_damage, 0)

    # =========================================================================
    # 5. ODE system -- Main Paper Eqs 1-3 & Supplementary Information S1
    # =========================================================================
    # Bone marrow proliferating progenitor cell cycle (G1, S, G2/M)
    d/dt(bm_g1)  <- kprod_progenitor * fs2 + k_bm_g2m_bm_g1 * bm_g2m - k_bm_g1_bm_s * bm_g1 - k_bm_g1_bm_m1 * bm_g1 * fs1 - edrug_cpt * bm_g1
    d/dt(bm_s)   <- k_bm_g1_bm_s * bm_g1 - k_bm_s_bm_g2m * bm_s - edrug_cpt * bm_s
    d/dt(bm_g2m) <- k_bm_s_bm_g2m * bm_s - k_bm_g2m_bm_g1 * bm_g2m - edrug_cpt * bm_g2m - edrug_ptx * bm_g2m

    # Bone marrow metamyelocytes (M1, M2, M3)
    d/dt(bm_m1) <- k_bm_g1_bm_m1 * bm_g1 * fs1 - (3 / (mtt_meta * mat_f)) * bm_m1
    d/dt(bm_m2) <- (3 / (mtt_meta * mat_f)) * bm_m1 - (3 / (mtt_meta * mat_f)) * bm_m2
    d/dt(bm_m3) <- (3 / (mtt_meta * mat_f)) * bm_m2 - (3 / (mtt_meta * mat_f)) * bm_m3

    # Bone marrow band cells (B1, B2, B3, vascular B_bm^v)
    d/dt(bm_b1) <- (3 / (mtt_meta * mat_f)) * bm_m3 - (3 / (mtt_band * mat_f) + mob_band) * bm_b1
    d/dt(bm_b2) <- (3 / (mtt_band * mat_f)) * bm_b1 - (3 / (mtt_band * mat_f) + mob_band) * bm_b2
    d/dt(bm_b3) <- (3 / (mtt_band * mat_f)) * bm_b2 - (3 / (mtt_band * mat_f) + mob_band) * bm_b3
    d/dt(bm_band_v) <- mob_band * (bm_b1 + bm_b2 + bm_b3) * v_bm_cell / v_bm_v -
      (q_bm - q_lymph_bone_marrow) * bm_band_v / v_bm_v

    # Bone marrow segmented neutrophils (S1, S2, S3, vascular S_bm^v, interstitial S_bm^is)
    d/dt(bm_s1) <- (3 / (mtt_band * mat_f)) * bm_b3 - (3 / (mtt_seg * mat_f) + mob_seg) * bm_s1
    d/dt(bm_s2) <- (3 / (mtt_seg * mat_f)) * bm_s1 - (3 / (mtt_seg * mat_f) + mob_seg) * bm_s2
    d/dt(bm_s3) <- (3 / (mtt_seg * mat_f)) * bm_s2 - (3 / mtt_seg + mob_seg + kdeath_ineffective_granulopoiesis) * bm_s3
    d/dt(bm_seg_v) <- (3 / mtt_seg * bm_s3 + mob_seg * (bm_s1 + bm_s2 + bm_s3)) * v_bm_cell / v_bm_v +
      (q_bm * blood_seg_artery - (q_bm - q_lymph_bone_marrow) * bm_seg_v - cl_bm_tm * bm_seg_v) / v_bm_v
    d/dt(bm_seg_is) <- (cl_bm_tm * bm_seg_v - q_lymph_bone_marrow * bm_seg_is - cl_bm_el * bm_seg_is) / v_bm_is

    # Venous and arterial blood neutrophil pools
    d/dt(blood_seg_vein) <- (l_lymph * lymph_node +
      (q_liver - l_liver) * liver_v +
      (q_spleen - l_spleen) * liver_v +
      (q_bm - q_lymph_bone_marrow) * bm_seg_v +
      (q_other - l_other) * other_v) / v_vein +
      k_band_seg * blood_band_vein - k_extravasation * blood_seg_vein -
      k_sm * vn * blood_seg_vein + k_marg_seg * blood_marg_vein
    d/dt(blood_marg_vein) <- k_sm * vn * blood_seg_vein - k_marg_seg * blood_marg_vein
    d/dt(blood_band_vein) <- (q_bm - q_lymph_bone_marrow) * bm_band_v / v_vein - k_band_seg * blood_band_vein

    d/dt(blood_seg_artery) <- ((q_lung - l_lung) * lung_v -
      (q_liver + q_spleen + q_bm + q_other) * blood_seg_artery) / v_artery -
      k_sm * vn * blood_seg_artery + k_marg_seg * blood_marg_artery
    d/dt(blood_marg_artery) <- k_sm * vn * blood_seg_artery - k_marg_seg * blood_marg_artery

    # Peripheral organs and lymph node trafficking
    d/dt(lung_v) <- (f_tissue * k_extravasation * blood_seg_vein * v_vein -
      (q_lung - l_lung) * lung_v - cl_lung_tm * lung_v) / v_lung_v
    d/dt(lung_is) <- (cl_lung_tm * lung_v - l_lung * lung_is - cl_lung_el * lung_is) / v_lung_is

    d/dt(liver_v) <- (q_liver * blood_seg_artery +
      (q_spleen - l_spleen) * spleen_v -
      (q_liver - l_liver) * liver_v -
      (q_spleen - l_spleen) * liver_v -
      cl_liver_tm * liver_v) / v_liver_v
    d/dt(liver_is) <- (cl_liver_tm * liver_v - l_liver * liver_is - cl_liver_el * liver_is) / v_liver_is

    d/dt(spleen_v) <- (q_spleen * blood_seg_artery -
      (q_spleen - l_spleen) * spleen_v - cl_spleen_tm * spleen_v) / v_spleen_v
    d/dt(spleen_is) <- (cl_spleen_tm * spleen_v - l_spleen * spleen_is - cl_spleen_el * spleen_is) / v_spleen_is

    d/dt(other_v) <- (q_other * blood_seg_artery -
      (q_other - l_other) * other_v - cl_other_tm * other_v) / v_other_v
    d/dt(other_is) <- (cl_other_tm * other_v - l_other * other_is) / v_other_is

    d/dt(lymph_node) <- (l_lung * lung_is + l_liver * liver_is +
      l_spleen * spleen_is + q_lymph_bone_marrow * bm_seg_is + l_other * other_is -
      l_lymph * lymph_node) / v_lymph

    # Endogenous G-CSF and exogenous filgrastim PK
    # SC filgrastim dose in ug into depot_fil (ug/h / L = ng/mL/h)
    # IV filgrastim dose in ug into c_gcsf_tot with f(c_gcsf_tot) = 1 / v_fil
    d/dt(depot_fil) <- -ka_fil * depot_fil
    d/dt(c_gcsf_total) <- f_fil * ka_fil * depot_fil / v_fil +
      k_gcsf_prod - kel_gcsf * c_gcsf_unbound - kint_gcsf * (c_gcsf_pos_total - c_gcsf_unbound)
    f(c_gcsf_total) <- 1 / v_fil

    # Exogenous pegfilgrastim SC PK (dose in ug/kg into depot_peg; 1000*(ug/kg)/(mL/kg) = ng/mL)
    d/dt(depot_peg) <- -ka_peg * depot_peg
    d/dt(tran1_peg) <- ka_peg * depot_peg - (3 / tlag_peg) * tran1_peg
    d/dt(tran2_peg) <- (3 / tlag_peg) * tran1_peg - (3 / tlag_peg) * tran2_peg
    d/dt(tran3_peg) <- (3 / tlag_peg) * tran2_peg - (3 / tlag_peg) * tran3_peg
    d/dt(c_peg_total) <- 1000 * f_peg * (3 / tlag_peg) * tran3_peg / v_peg -
      kel_peg * c_peg_unbound - kint_peg * (c_peg_pos_total - c_peg_unbound)

    # Paclitaxel 3-compartment PK (dose in mg into ptx_central)
    d/dt(ptx_central) <- -(cl_ptx + q1_ptx + q2_ptx) / v1_ptx * ptx_central +
      (q1_ptx / v2_ptx) * ptx_periph1 + (q2_ptx / v3_ptx) * ptx_periph2
    d/dt(ptx_periph1) <- (q1_ptx / v1_ptx) * ptx_central - (q1_ptx / v2_ptx) * ptx_periph1
    d/dt(ptx_periph2) <- (q2_ptx / v1_ptx) * ptx_central - (q2_ptx / v3_ptx) * ptx_periph2

    # Carboplatin 2-compartment PK (dose in mg into cpt_central) + DNA damage
    d/dt(cpt_central) <- -(cl_cpt + q_cpt) / v1_cpt * cpt_central + (q_cpt / v2_cpt) * cpt_periph1
    d/dt(cpt_periph1) <- (q_cpt / v1_cpt) * cpt_central - (q_cpt / v2_cpt) * cpt_periph1
    d/dt(cpt_dna_damage) <- k_cptd * c_cpt_uM - k_cptd * cpt_dna_damage

    # =========================================================================
    # 6. Initial conditions (exact basal steady state)
    # =========================================================================
    bm_g1(0)             <- bm_g1_0
    bm_s(0)              <- bm_s_0
    bm_g2m(0)            <- bm_g2m_0
    bm_m1(0)             <- bm_m1_0
    bm_m2(0)             <- bm_m2_0
    bm_m3(0)             <- bm_m3_0
    bm_b1(0)             <- bm_b1_0
    bm_b2(0)             <- bm_b2_0
    bm_b3(0)             <- bm_b3_0
    bm_band_v(0)         <- bm_band_v_0
    bm_s1(0)             <- bm_s1_0
    bm_s2(0)             <- bm_s2_0
    bm_s3(0)             <- bm_s3_0
    bm_seg_v(0)          <- bm_seg_v_0
    bm_seg_is(0)         <- bm_seg_is_0
    blood_seg_vein(0)    <- blood_seg_vein_0
    blood_marg_vein(0)   <- blood_marg_vein_0
    blood_band_vein(0)   <- blood_band_vein_0
    blood_seg_artery(0)  <- blood_seg_artery_0
    blood_marg_artery(0) <- blood_marg_artery_0
    lung_v(0)            <- lung_v_0
    lung_is(0)           <- lung_is_0
    liver_v(0)           <- liver_v_0
    liver_is(0)          <- liver_is_0
    spleen_v(0)          <- spleen_v_0
    spleen_is(0)         <- spleen_is_0
    other_v(0)           <- other_v_0
    other_is(0)          <- other_is_0
    lymph_node(0)        <- lymph_node_0
    c_gcsf_total(0)        <- c_gcsf_0_total

    # =========================================================================
    # 7. Observations (DataS1.for OUTPUT; residual error magnitudes not
    #    tabulated in Chen 2021)
    # =========================================================================
    ANC        <- (blood_seg_vein * v_vein + blood_seg_artery * v_artery + blood_band_vein * v_vein) /
      (1e9 * (v_vein + v_artery))
    bloodSeg   <- (blood_seg_vein * v_vein + blood_seg_artery * v_artery) / (1e9 * (v_vein + v_artery))
    bloodBand  <- (blood_band_vein * v_vein) / (1e9 * (v_vein + v_artery))
    bloodMarg  <- (blood_marg_vein * v_vein + blood_marg_artery * v_artery) / (1e9 * (v_vein + v_artery))
    Cc_gcsf    <- c_gcsf_unbound
    Cc_peg     <- c_peg_unbound
    Cc_ptx     <- c_ptx_nM
    Cc_cpt     <- c_cpt_uM
    lungNeut   <- (lung_v * v_lung_v + lung_is * v_lung_is) / (v_lung_v + v_lung_is)
    liverNeut  <- (liver_v * v_liver_v + liver_is * v_liver_is) / (v_liver_v + v_liver_is)
    spleenNeut <- (spleen_v * v_spleen_v + spleen_is * v_spleen_is) / (v_spleen_v + v_spleen_is)
    bmNeut     <- (bm_seg_v * v_bm_v + bm_seg_is * v_bm_is) / (v_bm_v + v_bm_is)
  })
}
