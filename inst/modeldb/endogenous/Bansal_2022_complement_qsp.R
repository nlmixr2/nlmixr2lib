Bansal_2022_complement_qsp <- function() {
  description <- paste(
    "QSP. Human alternative and terminal complement pathway quantitative",
    "systems pharmacology model in plasma (fluid) and on erythrocyte",
    "surfaces (surface), translated directly from the published SimBiology",
    "model (Complement_model_Jan22.mat, Supplement 3) and Supplement 1.",
    "Tracks 286 dynamic complement species and 562 reactions covering",
    "alternative pathway tickover, C3b/FB two-state proconvertase",
    "conformation (closed/open), FD cleavage, surface amplification,",
    "Properdin oligomer (FPn, 3 binding sites) positive regulation,",
    "negative regulation by FH, FI, CR1, DAF (CD55), sialic acid (SA),",
    "CD59, clusterin (Cn) and vitronectin (Vn), terminal pathway C5b-9_1..16",
    "MAC assembly, and erythrocyte hemolysis (Lysis). Default parameters",
    "represent human healthy baseline; PNH (CD59 deficiency), aHUS (FH",
    "deficiency), SLE (CR1 deficiency), and target-inhibition interventions",
    "are reproduced by overriding surface regulator density or synthesis /",
    "degradation rates as in Complement_Treatments.m. Deterministic model",
    "with no dosing, no between-subject variability, and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Bansal L, Nichols EM, Howsmon DP, Neisen J, Bessant CM, Cunningham F,",
    "Petit-Frere S, Ludbrook S, Damian V. Mathematical Modeling of",
    "Complement Pathway Dynamics for Target Validation and Selection of",
    "Drug Modalities for Complement Therapies. Front Pharmacol.",
    "2022;13:855743. doi:10.3389/fphar.2022.855743. PMID: 35517827.",
    "PMCID: PMC9061988.",
    sep = " "
  )
  vignette <- "Bansal_2022_complement_qsp"
  paper_specific_parameters <- c(
    "V_fluid",
    "V_surface",
    "fluid_C3_0",
    "fluid_FB_0",
    "fluid_FD_0",
    "fluid_FH_0",
    "fluid_FI_0",
    "fluid_C5_0",
    "fluid_C6_0",
    "fluid_C7_0",
    "fluid_C8_0",
    "fluid_Cn_0",
    "fluid_Vn_0",
    "fluid_C9_0",
    "fluid_FPn_0",
    "surface_Cells",
    "fluid_DAF",
    "k_cat_C3_H2O",
    "k_C3H2OB_off",
    "k_cat_C3H2OB_D",
    "K_m_C3H2OB_D",
    "k_C3H2OBb_off",
    "k_cat_C3_C3H2OBb",
    "K_m_C3_C3H2OBb",
    "k_C3bH_on",
    "k_C3bH_off",
    "k_cat_C3bH_I",
    "K_m_C3bH_I",
    "k_C3b_on_fluid",
    "C34b_star_per_cell",
    "DAF_per_cell",
    "CD59_per_cell",
    "CR1_per_cell",
    "SA_per_cell",
    "k_C3b_on_surface",
    "k_C3bB_on",
    "k_C3bB_off",
    "k_cat_C3bB_D",
    "K_m_C3bB_D",
    "k_Bb_C3bBb_dissoc",
    "k_cat_C3_C3bBb",
    "K_m_C3_C3bBb",
    "k_C5b_7_meta_on",
    "k_C5b_7_meta_off",
    "k_C5b_7_on_surface",
    "k_C5b_7_on_fluid",
    "k_C5b_8_on",
    "k_C5b_7_Cn_on",
    "k_C5b_7_Cn_off",
    "k_C5b_7_Vn_on",
    "k_C5b_7_Vn_off",
    "k_C5b_8_Cn_on",
    "k_C5b_8_Cn_off",
    "k_C5b_8_Vn_on",
    "k_C5b_8_Vn_off",
    "k_C5b_9_on",
    "k_C5b_8_9_CD59_on",
    "k_C5b_8_9_CD59_off",
    "K_m_lysis",
    "k_C3b_C3b_on",
    "k_C3b_off_surface",
    "k_C3b_C3b_off",
    "k_C5b6_on",
    "k_cat_C5_C3bBbC3b",
    "K_m_C5_C3bBbC3b",
    "K_m_C3bBb_H_SA",
    "k_C3bP_on",
    "k_C3bP_off",
    "k_deg_C3bBb_H_factor",
    "Kf_ocs",
    "Kr_ocs",
    "Kf_ocf",
    "Kr_ocf",
    "k_Bb_C3bBb_dissoc_fp",
    "k_deg_C3bBbP_H_factor",
    "k_deg_C3bBb_DAF",
    "k_deg_C3bBb_CR1",
    "k_C3b_CR1_on",
    "k_C3b_CR1_off",
    "k_C5b_9_Cn_on",
    "k_C5b_9_Cn_off",
    "k_C5b_9_Vn_on",
    "k_C5b_9_Vn_off"
  )

  units <- list(
    time = "min",
    dosing = "none (endogenous complement pathway QSP model)",
    concentration = "umol/L (all plasma fluid and erythrocyte surface states; Lysis in %)"
  )

  # 286 biochemical complement states prefixed by SimBiology compartment
  # (fluid_ or surface_). One unused dead state from the MAT export
  # (fluid.iC3biC3bP, zero input and zero initial concentration, only a
  # decay term) is omitted with zero effect on any state or output.
  paper_specific_compartment_pattern <- "^(fluid|surface)_[A-Za-z0-9_]+$"

  covariateData <- list()

  # One entry per ODE state (286 states: 185 fluid plasma, 101 erythrocyte surface).
  compartmentData <- list(
    surface_CD59 = list(
      analyte = "CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_CR1 = list(
      analyte = "CR1 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C34b_star = list(
      analyte = "C34b* (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3b = list(
      analyte = "C3b (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bBclose = list(
      analyte = "C3bBclose (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bBb = list(
      analyte = "C3bBb (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3b_meta = list(
      analyte = "C3b(meta) (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bC3b = list(
      analyte = "C3bC3b (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bBC3b = list(
      analyte = "C3bBC3b (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bBbC3b = list(
      analyte = "C3bBbC3b (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bH = list(
      analyte = "C3bH (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_iC3b = list(
      analyte = "iC3b (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bC3bH = list(
      analyte = "C3bC3bH (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_iC3biC3b = list(
      analyte = "iC3biC3b (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_7 = list(
      analyte = "C5b-7 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_8 = list(
      analyte = "C5b-8 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_1 = list(
      analyte = "C5b-9_1 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_2 = list(
      analyte = "C5b-9_2 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_3 = list(
      analyte = "C5b-9_3 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_4 = list(
      analyte = "C5b-9_4 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_5 = list(
      analyte = "C5b-9_5 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_6 = list(
      analyte = "C5b-9_6 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_7 = list(
      analyte = "C5b-9_7 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_8 = list(
      analyte = "C5b-9_8 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_9 = list(
      analyte = "C5b-9_9 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_10 = list(
      analyte = "C5b-9_10 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_11 = list(
      analyte = "C5b-9_11 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_12 = list(
      analyte = "C5b-9_12 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_13 = list(
      analyte = "C5b-9_13 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_14 = list(
      analyte = "C5b-9_14 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_15 = list(
      analyte = "C5b-9_15 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_16 = list(
      analyte = "C5b-9_16 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_1_CD59_bound = list(
      analyte = "C5b-9_1:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_2_CD59_bound = list(
      analyte = "C5b-9_2:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_3_CD59_bound = list(
      analyte = "C5b-9_3:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_4_CD59_bound = list(
      analyte = "C5b-9_4:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_5_CD59_bound = list(
      analyte = "C5b-9_5:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_6_CD59_bound = list(
      analyte = "C5b-9_6:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_7_CD59_bound = list(
      analyte = "C5b-9_7:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_8_CD59_bound = list(
      analyte = "C5b-9_8:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_9_CD59_bound = list(
      analyte = "C5b-9_9:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_10_CD59_bound = list(
      analyte = "C5b-9_10:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_11_CD59_bound = list(
      analyte = "C5b-9_11:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_12_CD59_bound = list(
      analyte = "C5b-9_12:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_13_CD59_bound = list(
      analyte = "C5b-9_13:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_14_CD59_bound = list(
      analyte = "C5b-9_14:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_15_CD59_bound = list(
      analyte = "C5b-9_15:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_16_CD59_bound = list(
      analyte = "C5b-9_16:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_8_CD59_bound = list(
      analyte = "C5b-8:CD59 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bP = list(
      analyte = "C3bP (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bBPclose = list(
      analyte = "C3bBPclose (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bBbP = list(
      analyte = "C3bBbP (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bC3bP = list(
      analyte = "C3bC3bP (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bBC3bP = list(
      analyte = "C3bBC3bP (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bBbC3bP = list(
      analyte = "C3bBbC3bP (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bBopen = list(
      analyte = "C3bBopen (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bBPopen = list(
      analyte = "C3bBPopen (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_iC3bP = list(
      analyte = "iC3bP (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_P_star = list(
      analyte = "P* (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bC3bPH = list(
      analyte = "C3bC3bPH (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_iC3biC3bP = list(
      analyte = "iC3biC3bP (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bPH = list(
      analyte = "C3bPH (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3b_CR1 = list(
      analyte = "C3b_CR1 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3bP_CR1 = list(
      analyte = "C3bP_CR1 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_iC3b_CR1 = list(
      analyte = "iC3b_CR1 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_iC3bP_CR1 = list(
      analyte = "iC3bP_CR1 (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3dg = list(
      analyte = "C3dg (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C3dg_P = list(
      analyte = "C3dg_P (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_8_Cn = list(
      analyte = "C5b-8_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_8_Vn = list(
      analyte = "C5b-8_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_1_Cn = list(
      analyte = "C5b-9_1_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_1_Vn = list(
      analyte = "C5b-9_1_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_2_Cn = list(
      analyte = "C5b-9_2_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_2_Vn = list(
      analyte = "C5b-9_2_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_3_Cn = list(
      analyte = "C5b-9_3_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_3_Vn = list(
      analyte = "C5b-9_3_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_4_Cn = list(
      analyte = "C5b-9_4_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_4_Vn = list(
      analyte = "C5b-9_4_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_5_Cn = list(
      analyte = "C5b-9_5_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_5_Vn = list(
      analyte = "C5b-9_5_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_6_Cn = list(
      analyte = "C5b-9_6_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_6_Vn = list(
      analyte = "C5b-9_6_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_7_Cn = list(
      analyte = "C5b-9_7_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_7_Vn = list(
      analyte = "C5b-9_7_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_8_Cn = list(
      analyte = "C5b-9_8_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_8_Vn = list(
      analyte = "C5b-9_8_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_9_Cn = list(
      analyte = "C5b-9_9_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_9_Vn = list(
      analyte = "C5b-9_9_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_10_Cn = list(
      analyte = "C5b-9_10_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_10_Vn = list(
      analyte = "C5b-9_10_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_11_Cn = list(
      analyte = "C5b-9_11_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_11_Vn = list(
      analyte = "C5b-9_11_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_12_Cn = list(
      analyte = "C5b-9_12_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_12_Vn = list(
      analyte = "C5b-9_12_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_13_Cn = list(
      analyte = "C5b-9_13_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_13_Vn = list(
      analyte = "C5b-9_13_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_14_Cn = list(
      analyte = "C5b-9_14_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_14_Vn = list(
      analyte = "C5b-9_14_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_15_Cn = list(
      analyte = "C5b-9_15_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_15_Vn = list(
      analyte = "C5b-9_15_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_16_Cn = list(
      analyte = "C5b-9_16_Cn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    surface_C5b_9_16_Vn = list(
      analyte = "C5b-9_16_Vn (erythrocyte surface-bound)",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    fluid_C3 = list(analyte = "C3 (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C3H2O = list(
      analyte = "C3(H2O) (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_FB = list(analyte = "FB (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C3H2OB = list(
      analyte = "C3(H2O)B (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_FD = list(analyte = "FD (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C3H2OBb = list(
      analyte = "C3(H2O)Bb (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_Ba = list(analyte = "Ba (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_Bb = list(analyte = "Bb (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C3b_meta = list(
      analyte = "C3b(meta) (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3a = list(analyte = "C3a (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C3b = list(analyte = "C3b (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C3bBclose = list(
      analyte = "C3bBclose (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3bBb = list(analyte = "C3bBb (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_FH = list(analyte = "FH (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C3H2OH = list(
      analyte = "C3(H2O)H (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3bH = list(analyte = "C3bH (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_FI = list(analyte = "FI (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_iC3H2O = list(
      analyte = "iC3(H2O) (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_iC3b = list(analyte = "iC3b (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C5 = list(analyte = "C5 (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C5b = list(analyte = "C5b (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C5a = list(analyte = "C5a (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C6 = list(analyte = "C6 (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C5b6 = list(analyte = "C5b6 (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C7 = list(analyte = "C7 (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C5b_7_meta = list(
      analyte = "C5b-7(meta) (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_7 = list(analyte = "C5b-7 (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C8 = list(analyte = "C8 (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C5b_8 = list(analyte = "C5b-8 (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_Cn = list(analyte = "Cn (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_Vn = list(analyte = "Vn (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C9 = list(analyte = "C9 (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C5b_9_1 = list(
      analyte = "C5b-9_1 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_2 = list(
      analyte = "C5b-9_2 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_3 = list(
      analyte = "C5b-9_3 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_4 = list(
      analyte = "C5b-9_4 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_5 = list(
      analyte = "C5b-9_5 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_6 = list(
      analyte = "C5b-9_6 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_7 = list(
      analyte = "C5b-9_7 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_8 = list(
      analyte = "C5b-9_8 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_9 = list(
      analyte = "C5b-9_9 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_10 = list(
      analyte = "C5b-9_10 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_11 = list(
      analyte = "C5b-9_11 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_12 = list(
      analyte = "C5b-9_12 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3bC3b = list(
      analyte = "C3bC3b (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3bBC3b = list(
      analyte = "C3bBC3b (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3bBbC3b = list(
      analyte = "C3bBbC3b (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_FPn = list(analyte = "FPn (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_iC3biC3b = list(
      analyte = "iC3biC3b (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3bBopen = list(
      analyte = "C3bBopen (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3bP = list(analyte = "C3bP (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C3bBPclose = list(
      analyte = "C3bBPclose (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3bBPopen = list(
      analyte = "C3bBPopen (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3bBbP = list(
      analyte = "C3bBbP (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3bC3bP = list(
      analyte = "C3bC3bP (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3bBC3bP = list(
      analyte = "C3bBC3bP (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3bBbC3bP = list(
      analyte = "C3bBbC3bP (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3bPH = list(analyte = "C3bPH (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_iC3bP = list(analyte = "iC3bP (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_CR1 = list(analyte = "CR1 (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C3b_CR1 = list(
      analyte = "C3b_CR1 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3H2O_CR1 = list(
      analyte = "C3(H2O)_CR1 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3bP_CR1 = list(
      analyte = "C3bP_CR1 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C3c = list(analyte = "C3c (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C3dg = list(analyte = "C3dg (plasma fluid-phase)", units = "umol/L", specimen = "plasma", verified = TRUE),
    fluid_C3dg_P = list(
      analyte = "C3dg_P (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_7_Cn_bound = list(
      analyte = "C5b-7:Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_7_Vn_bound = list(
      analyte = "C5b-7:Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_8_Cn_bound = list(
      analyte = "C5b-8:Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_8_Vn_bound = list(
      analyte = "C5b-8:Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_1_Cn_bound = list(
      analyte = "C5b-9_1:Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_1_Vn_bound = list(
      analyte = "C5b-9_1:Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_2_Cn_bound = list(
      analyte = "C5b-9_2:Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_2_Vn_bound = list(
      analyte = "C5b-9_2:Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_3_Cn_bound = list(
      analyte = "C5b-9_3:Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_3_Vn_bound = list(
      analyte = "C5b-9_3:Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_4_Cn_bound = list(
      analyte = "C5b-9_4:Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_4_Vn_bound = list(
      analyte = "C5b-9_4:Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_5_Cn_bound = list(
      analyte = "C5b-9_5:Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_5_Vn_bound = list(
      analyte = "C5b-9_5:Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_6_Cn_bound = list(
      analyte = "C5b-9_6:Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_6_Vn_bound = list(
      analyte = "C5b-9_6:Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_7_Cn_bound = list(
      analyte = "C5b-9_7:Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_7_Vn_bound = list(
      analyte = "C5b-9_7:Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_8_Cn_bound = list(
      analyte = "C5b-9_8:Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_8_Vn_bound = list(
      analyte = "C5b-9_8:Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_9_Cn_bound = list(
      analyte = "C5b-9_9:Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_9_Vn_bound = list(
      analyte = "C5b-9_9:Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_10_Cn_bound = list(
      analyte = "C5b-9_10:Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_10_Vn_bound = list(
      analyte = "C5b-9_10:Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_11_Cn_bound = list(
      analyte = "C5b-9_11:Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_11_Vn_bound = list(
      analyte = "C5b-9_11:Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_12_Cn_bound = list(
      analyte = "C5b-9_12:Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_12_Vn_bound = list(
      analyte = "C5b-9_12:Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_8_Cn_Cn_bound = list(
      analyte = "C5b-8:Cn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_8_Cn_Vn_bound = list(
      analyte = "C5b-8:Cn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_8_Vn_Cn_bound = list(
      analyte = "C5b-8:Vn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_8_Vn_Vn_bound = list(
      analyte = "C5b-8:Vn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_8_Cn = list(
      analyte = "C5b-8_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_8_Vn = list(
      analyte = "C5b-8_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_1_Cn = list(
      analyte = "C5b-9_1_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_1_Vn = list(
      analyte = "C5b-9_1_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_2_Cn = list(
      analyte = "C5b-9_2_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_2_Vn = list(
      analyte = "C5b-9_2_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_3_Cn = list(
      analyte = "C5b-9_3_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_3_Vn = list(
      analyte = "C5b-9_3_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_4_Cn = list(
      analyte = "C5b-9_4_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_4_Vn = list(
      analyte = "C5b-9_4_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_5_Cn = list(
      analyte = "C5b-9_5_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_5_Vn = list(
      analyte = "C5b-9_5_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_6_Cn = list(
      analyte = "C5b-9_6_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_6_Vn = list(
      analyte = "C5b-9_6_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_7_Cn = list(
      analyte = "C5b-9_7_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_7_Vn = list(
      analyte = "C5b-9_7_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_8_Cn = list(
      analyte = "C5b-9_8_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_8_Vn = list(
      analyte = "C5b-9_8_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_9_Cn = list(
      analyte = "C5b-9_9_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_9_Vn = list(
      analyte = "C5b-9_9_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_10_Cn = list(
      analyte = "C5b-9_10_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_10_Vn = list(
      analyte = "C5b-9_10_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_11_Cn = list(
      analyte = "C5b-9_11_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_11_Vn = list(
      analyte = "C5b-9_11_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_12_Cn = list(
      analyte = "C5b-9_12_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_12_Vn = list(
      analyte = "C5b-9_12_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_1_Cn_Cn_bound = list(
      analyte = "C5b-9_1:Cn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_1_Cn_Vn_bound = list(
      analyte = "C5b-9_1:Cn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_1_Vn_Cn_bound = list(
      analyte = "C5b-9_1:Vn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_1_Vn_Vn_bound = list(
      analyte = "C5b-9_1:Vn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_2_Cn_Cn_bound = list(
      analyte = "C5b-9_2:Cn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_2_Cn_Vn_bound = list(
      analyte = "C5b-9_2:Cn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_2_Vn_Cn_bound = list(
      analyte = "C5b-9_2:Vn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_2_Vn_Vn_bound = list(
      analyte = "C5b-9_2:Vn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_3_Cn_Cn_bound = list(
      analyte = "C5b-9_3:Cn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_3_Cn_Vn_bound = list(
      analyte = "C5b-9_3:Cn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_3_Vn_Cn_bound = list(
      analyte = "C5b-9_3:Vn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_3_Vn_Vn_bound = list(
      analyte = "C5b-9_3:Vn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_4_Cn_Cn_bound = list(
      analyte = "C5b-9_4:Cn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_4_Cn_Vn_bound = list(
      analyte = "C5b-9_4:Cn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_4_Vn_Cn_bound = list(
      analyte = "C5b-9_4:Vn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_4_Vn_Vn_bound = list(
      analyte = "C5b-9_4:Vn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_5_Cn_Cn_bound = list(
      analyte = "C5b-9_5:Cn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_5_Cn_Vn_bound = list(
      analyte = "C5b-9_5:Cn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_5_Vn_Cn_bound = list(
      analyte = "C5b-9_5:Vn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_5_Vn_Vn_bound = list(
      analyte = "C5b-9_5:Vn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_6_Cn_Cn_bound = list(
      analyte = "C5b-9_6:Cn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_6_Cn_Vn_bound = list(
      analyte = "C5b-9_6:Cn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_6_Vn_Cn_bound = list(
      analyte = "C5b-9_6:Vn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_6_Vn_Vn_bound = list(
      analyte = "C5b-9_6:Vn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_7_Cn_Cn_bound = list(
      analyte = "C5b-9_7:Cn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_7_Cn_Vn_bound = list(
      analyte = "C5b-9_7:Cn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_7_Vn_Cn_bound = list(
      analyte = "C5b-9_7:Vn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_7_Vn_Vn_bound = list(
      analyte = "C5b-9_7:Vn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_8_Cn_Cn_bound = list(
      analyte = "C5b-9_8:Cn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_8_Cn_Vn_bound = list(
      analyte = "C5b-9_8:Cn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_8_Vn_Cn_bound = list(
      analyte = "C5b-9_8:Vn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_8_Vn_Vn_bound = list(
      analyte = "C5b-9_8:Vn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_9_Cn_Cn_bound = list(
      analyte = "C5b-9_9:Cn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_9_Cn_Vn_bound = list(
      analyte = "C5b-9_9:Cn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_9_Vn_Cn_bound = list(
      analyte = "C5b-9_9:Vn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_9_Vn_Vn_bound = list(
      analyte = "C5b-9_9:Vn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_10_Cn_Cn_bound = list(
      analyte = "C5b-9_10:Cn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_10_Cn_Vn_bound = list(
      analyte = "C5b-9_10:Cn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_10_Vn_Cn_bound = list(
      analyte = "C5b-9_10:Vn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_10_Vn_Vn_bound = list(
      analyte = "C5b-9_10:Vn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_11_Cn_Cn_bound = list(
      analyte = "C5b-9_11:Cn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_11_Cn_Vn_bound = list(
      analyte = "C5b-9_11:Cn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_11_Vn_Cn_bound = list(
      analyte = "C5b-9_11:Vn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_11_Vn_Vn_bound = list(
      analyte = "C5b-9_11:Vn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_12_Cn_Cn_bound = list(
      analyte = "C5b-9_12:Cn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_12_Cn_Vn_bound = list(
      analyte = "C5b-9_12:Cn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_12_Vn_Cn_bound = list(
      analyte = "C5b-9_12:Vn_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_12_Vn_Vn_bound = list(
      analyte = "C5b-9_12:Vn_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_16 = list(
      analyte = "C5b-9_16 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_15 = list(
      analyte = "C5b-9_15 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_14 = list(
      analyte = "C5b-9_14 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_13 = list(
      analyte = "C5b-9_13 (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_16_Vn = list(
      analyte = "C5b-9_16_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_16_Cn = list(
      analyte = "C5b-9_16_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_15_Vn = list(
      analyte = "C5b-9_15_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_15_Cn = list(
      analyte = "C5b-9_15_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_14_Vn = list(
      analyte = "C5b-9_14_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_14_Cn = list(
      analyte = "C5b-9_14_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_13_Vn = list(
      analyte = "C5b-9_13_Vn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    fluid_C5b_9_13_Cn = list(
      analyte = "C5b-9_13_Cn (plasma fluid-phase)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    disease_state = "healthy baseline (modifiable to PNH via CD59_per_cell, aHUS via ksyn_FH_fluid, SLE via CR1_per_cell)",
    notes = paste(
      "Deterministic in vivo human complement QSP model calibrated to",
      "healthy serum complement levels and half-lives (Table 1) and",
      "validated against in vitro AP/TP assays (Figures 4-6) and",
      "regulator-deficiency disease states (Figures 7-10). Erythrocyte",
      "concentration is 8.6502e-6 umol/L (5.21e12 cells/L). No IIV.",
      sep = " "
    )
  )

  ini({
    # Compartment volumes (Supplement 1, Compartments sheet; MAT P0(137..138))
    V_fluid <- fixed(1); label("Plasma fluid compartment volume (L)")  # Supplement 1 Compartments; MAT P0(138)
    V_surface <- fixed(1); label("Erythrocyte surface compartment reference volume (L)")  # Supplement 1 Compartments; MAT P0(137)

    # Baseline initial concentrations and constant species (Table 1; MAT Y0)
    fluid_C3_0 <- fixed(6.48648648649); label("Initial plasma C3 concentration (umol/L)")  # Table 1; MAT Y0(103) fluid.C3
    fluid_FB_0 <- fixed(2.15053763441); label("Initial plasma FB concentration (umol/L)")  # Table 1; MAT Y0(105) fluid.FB
    fluid_FD_0 <- fixed(0.0583333333333); label("Initial plasma FD concentration (umol/L)")  # Table 1; MAT Y0(107) fluid.FD
    fluid_FH_0 <- fixed(3.22580645161); label("Initial plasma FH concentration (umol/L)")  # Table 1; MAT Y0(116) fluid.FH
    fluid_FI_0 <- fixed(0.386363636364); label("Initial plasma FI concentration (umol/L)")  # Table 1; MAT Y0(119) fluid.FI
    fluid_C5_0 <- fixed(0.394736842105); label("Initial plasma C5 concentration (umol/L)")  # Table 1; MAT Y0(122) fluid.C5
    fluid_C6_0 <- fixed(0.609523809524); label("Initial plasma C6 concentration (umol/L)")  # Table 1; MAT Y0(125) fluid.C6
    fluid_C7_0 <- fixed(0.606060606061); label("Initial plasma C7 concentration (umol/L)")  # Table 1; MAT Y0(127) fluid.C7
    fluid_C8_0 <- fixed(0.364238410596); label("Initial plasma C8 concentration (umol/L)")  # Table 1; MAT Y0(130) fluid.C8
    fluid_Cn_0 <- fixed(3.75); label("Initial plasma Cn concentration (umol/L)")  # Table 1; MAT Y0(132) fluid.Cn
    fluid_Vn_0 <- fixed(6.78571428571); label("Initial plasma Vn concentration (umol/L)")  # Table 1; MAT Y0(133) fluid.Vn
    fluid_C9_0 <- fixed(0.845070422535); label("Initial plasma C9 concentration (umol/L)")  # Table 1; MAT Y0(134) fluid.C9
    fluid_FPn_0 <- fixed(0.0314465408805); label("Initial plasma FPn concentration (umol/L)")  # Table 1; MAT Y0(150) fluid.FPn
    surface_Cells <- fixed(8.6502e-06); label("Erythrocyte cell concentration in blood (umol/L)")  # Supplement 1 Species; MAT Y0(288) surface.Cells
    fluid_DAF <- fixed(0); label("Soluble fluid-phase DAF concentration (umol/L)")  # Supplement 1 Species; MAT Y0(291) fluid.DAF

    # Kinetic, regulatory, degradation, and synthesis parameters (Supplement 1 Parameters; MAT P0)
    k_cat_C3_H2O <- fixed(9e-05); label("k_cat_C3_[H2O] [Alternative pathway; Tickover] (1/min)")  # Supplement 1 Parameters; MAT P0(1) k_cat_C3_(H2O); ref [1]*
    k_C3H2OB_off <- fixed(6.8); label("k_C3[H2O]B_off [Alternative pathway; Tickover] (1/min)")  # Supplement 1 Parameters; MAT P0(3) k_C3(H2O)B_off; ref [2]*
    k_cat_C3H2OB_D <- fixed(130); label("k_cat_C3[H2O]B_D [Alternative pathway; Tickover] (1/min)")  # Supplement 1 Parameters; MAT P0(4) k_cat_C3(H2O)B_D
    K_m_C3H2OB_D <- fixed(0.72); label("K_m_C3[H2O]B_D [Alternative pathway; Tickover] (umol/L)")  # Supplement 1 Parameters; MAT P0(5) K_m_C3(H2O)B_D
    k_C3H2OBb_off <- fixed(0.54); label("k_C3[H2O]Bb_off [Alternative pathway; Tickover] (1/min)")  # Supplement 1 Parameters; MAT P0(6) k_C3(H2O)Bb_off; ref [3]
    k_cat_C3_C3H2OBb <- fixed(107); label("k_cat_C3_C3[H2O]Bb [Alternative pathway; Tickover] (1/min)")  # Supplement 1 Parameters; MAT P0(7) k_cat_C3_C3(H2O)Bb; ref [3], [4]*, [17]
    K_m_C3_C3H2OBb <- fixed(10.9); label("K_m_C3_C3[H2O]Bb [Alternative pathway; Tickover] (umol/L)")  # Supplement 1 Parameters; MAT P0(8) K_m_C3_C3(H2O)Bb; ref [3], [4]*, [17]
    k_C3bH_on <- fixed(66); label("k_C3bH_on [Alternative pathway; Tickover] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(9) k_C3bH_on; ref [15]
    k_C3bH_off <- fixed(3.59); label("k_C3bH_off [Alternative pathway; Tickover] (1/min)")  # Supplement 1 Parameters; MAT P0(10) k_C3bH_off; ref [15]
    k_cat_C3bH_I <- fixed(79.2); label("k_cat_C3bH_I [Alternative pathway; Tickover] (1/min)")  # Supplement 1 Parameters; MAT P0(11) k_cat_C3bH_I; ref [14]
    K_m_C3bH_I <- fixed(0.252); label("K_m_C3bH_I [Alternative pathway; Tickover] (umol/L)")  # Supplement 1 Parameters; MAT P0(12) K_m_C3bH_I; ref [14]
    k_C3b_on_fluid <- fixed(690000); label("k_C3b_on_fluid [Alternative pathway; Tickover] (1/min)")  # Supplement 1 Parameters; MAT P0(13) k_C3b_on_fluid; ref [5]
    C34b_star_per_cell <- fixed(4000000); label("C34b*/cell [Alternative pathway] (unitless)")  # Supplement 1 Parameters; MAT P0(14) C34b*/cell
    DAF_per_cell <- fixed(3300); label("DAF/cell [Alternative pathway; Surface regulators] (unitless)")  # Supplement 1 Parameters; MAT P0(15) DAF/cell; ref [26]
    CD59_per_cell <- fixed(25000); label("CD59/cell [Terminal pathway; Regulators] (unitless)")  # Supplement 1 Parameters; MAT P0(16) CD59/cell; ref [25]
    CR1_per_cell <- fixed(1000); label("CR1/cell [Alternative pathway; Surface regulators] (unitless)")  # Supplement 1 Parameters; MAT P0(17) CR1/cell; ref [27],[41]
    SA_per_cell <- fixed(700000000); label("SA/cell [Alternative pathway; Surface regulators] (unitless)")  # Supplement 1 Parameters; MAT P0(18) SA/cell
    k_C3b_on_surface <- fixed(6000000); label("k_C3b_on_surface [Alternative pathway; Surface amplification] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(19) k_C3b_on_surface
    k_C3bB_on <- fixed(4.74); label("k_C3bB_on [Alternative pathway; Tickover] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(20) k_C3bB_on; ref [6]* (Table 1)
    k_C3bB_off <- fixed(6.8); label("k_C3bB_off [Alternative pathway; Tickover] (1/min)")  # Supplement 1 Parameters; MAT P0(21) k_C3bB_off; ref [6]* (Table 1)
    k_cat_C3bB_D <- fixed(130); label("k_cat_C3bB_D [Alternative pathway; Tickover] (1/min)")  # Supplement 1 Parameters; MAT P0(22) k_cat_C3bB_D; ref [10]
    K_m_C3bB_D <- fixed(0.72); label("K_m_C3bB_D [Alternative pathway; Tickover] (umol/L)")  # Supplement 1 Parameters; MAT P0(23) K_m_C3bB_D; ref [11]-[13]
    k_Bb_C3bBb_dissoc <- fixed(0.462098120373); label("k_Bb_C3bBb_dissoc [Alternative pathway; Tickover] (1/min)")  # Supplement 1 Parameters; MAT P0(24) k_Bb_C3bBb_dissoc; ref [3]
    k_cat_C3_C3bBb <- fixed(107); label("k_cat_C3_C3bBb [Alternative pathway; Tickover] (1/min)")  # Supplement 1 Parameters; MAT P0(25) k_cat_C3_C3bBb; ref [3]
    K_m_C3_C3bBb <- fixed(5.9); label("K_m_C3_C3bBb [Alternative pathway; Tickover] (umol/L)")  # Supplement 1 Parameters; MAT P0(26) K_m_C3_C3bBb; ref [3]
    k_C5b_7_meta_on <- fixed(44); label("k_C5b-7[meta]_on [Terminal pathway] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(27) k_C5b-7(meta)_on; ref [23],[24]
    k_C5b_7_meta_off <- fixed(0); label("k_C5b-7[meta]_off [Terminal pathway] (1/min)")  # Supplement 1 Parameters; MAT P0(28) k_C5b-7(meta)_off; ref [23],[24]
    k_C5b_7_on_surface <- fixed(760000); label("k_C5b-7_on_surface [Terminal pathway] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(29) k_C5b-7_on_surface
    k_C5b_7_on_fluid <- fixed(420); label("k_C5b-7_on_fluid [Terminal pathway] (1/min)")  # Supplement 1 Parameters; MAT P0(30) k_C5b-7_on_fluid
    k_C5b_8_on <- fixed(66); label("k_C5b-8_on [Terminal pathway] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(31) k_C5b-8_on; ref [23],[24]
    k_C5b_7_Cn_on <- fixed(25); label("k_C5b-7:Cn_on [Terminal pathway; Regulators] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(32) k_C5b-7:Cn_on; ref [10]
    k_C5b_7_Cn_off <- fixed(0.24); label("k_C5b-7:Cn_off [Terminal pathway; Regulators] (1/min)")  # Supplement 1 Parameters; MAT P0(33) k_C5b-7:Cn_off; ref [10]
    k_C5b_7_Vn_on <- fixed(25); label("k_C5b-7:Vn_on [Terminal pathway; Regulators] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(34) k_C5b-7:Vn_on; ref [10]
    k_C5b_7_Vn_off <- fixed(0.24); label("k_C5b-7:Vn_off [Terminal pathway; Regulators] (1/min)")  # Supplement 1 Parameters; MAT P0(35) k_C5b-7:Vn_off; ref [10]
    k_C5b_8_Cn_on <- fixed(25); label("k_C5b-8:Cn_on [Terminal pathway; Regulators] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(36) k_C5b-8:Cn_on; ref [10]
    k_C5b_8_Cn_off <- fixed(0.24); label("k_C5b-8:Cn_off [Terminal pathway; Regulators] (1/min)")  # Supplement 1 Parameters; MAT P0(37) k_C5b-8:Cn_off; ref [10]
    k_C5b_8_Vn_on <- fixed(25); label("k_C5b-8:Vn_on [Terminal pathway; Regulators] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(38) k_C5b-8:Vn_on; ref [10]
    k_C5b_8_Vn_off <- fixed(0.24); label("k_C5b-8:Vn_off [Terminal pathway; Regulators] (1/min)")  # Supplement 1 Parameters; MAT P0(39) k_C5b-8:Vn_off; ref [10]
    k_C5b_9_on <- fixed(170); label("k_C5b-9_on [Terminal pathway] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(40) k_C5b-9_on; ref [23],[24]
    k_C5b_8_9_CD59_on <- fixed(226.67); label("k_C5b-8/9:CD59_on [Terminal pathway] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(41) k_C5b-8/9:CD59_on; ref [25]*
    k_C5b_8_9_CD59_off <- fixed(0); label("k_C5b-8/9:CD59_off [Terminal pathway] (1/min)")  # Supplement 1 Parameters; MAT P0(42) k_C5b-8/9:CD59_off
    K_m_lysis <- fixed(50); label("K_m_lysis [Terminal pathway] (unitless)")  # Supplement 1 Parameters; MAT P0(43) K_m_lysis
    k_C3b_C3b_on <- fixed(6000000000); label("k_C3b:C3b_on [Alternative pathway; Surface amplification] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(44) k_C3b:C3b_on
    k_C3b_off_surface <- fixed(0.0001); label("k_C3b_off_surface [Dissociation from cell surface] (1/min)")  # Supplement 1 Parameters; MAT P0(45) k_C3b_off_surface
    k_C3b_C3b_off <- fixed(0.0015); label("k_C3b:C3b_off [Alternative pathway; Surface amplification] (1/min)")  # Supplement 1 Parameters; MAT P0(46) k_C3b:C3b_off
    k_C5b6_on <- fixed(3.6); label("k_C5b6_on [Terminal pathway] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(47) k_C5b6_on; ref [24]
    k_cat_C5_C3bBbC3b <- fixed(0.18); label("k_cat_C5_C3bBbC3b [Terminal pathway] (1/min)")  # Supplement 1 Parameters; MAT P0(48) k_cat_C5_C3bBbC3b; ref [22]
    K_m_C5_C3bBbC3b <- fixed(0.162); label("K_m_C5_C3bBbC3b [Terminal pathway] (umol/L)")  # Supplement 1 Parameters; MAT P0(49) K_m_C5_C3bBbC3b; ref [22]
    K_m_C3bBb_H_SA <- fixed(16089.112494); label("K_m_C3bBb_H_SA [Alternative pathway; FH; SA] (umol/L)")  # Supplement 1 Parameters; MAT P0(50) K_m_C3bBb_H_SA; ref [8]*
    k_C3bP_on <- fixed(0.87); label("k_C3bP_on [Alternative pathway; Properdin] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(51) k_C3bP_on; ref [9]*
    k_C3bP_off <- fixed(0.03); label("k_C3bP_off [Alternative pathway; Properdin] (1/min)")  # Supplement 1 Parameters; MAT P0(52) k_C3bP_off; ref [18]
    k_deg_C3bBb_H_factor <- fixed(0.5); label("k_deg_C3bBb_H_factor [Alternative pathway; FH] (L/umol)")  # Supplement 1 Parameters; MAT P0(53) k_deg_C3bBb_H_factor; ref [19]*
    kd_C3_fluid <- fixed(0.000235714285714); label("kd_C3_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(54) kd_C3_fluid; ref [28]
    kd_C3H2O_fluid <- fixed(0.000240625); label("kd_C3[H2O]_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(55) kd_C3(H2O)_fluid
    kd_FB_fluid <- fixed(0.000333333333333); label("kd_FB_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(56) kd_FB_fluid; ref [30]
    kd_C3H2OB_fluid <- fixed(0.000240625); label("kd_C3[H2O]B_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(57) kd_C3(H2O)B_fluid
    kd_FD_fluid <- fixed(0.0133333333333); label("kd_FD_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(58) kd_FD_fluid; ref [32]
    kd_C3H2OBb_fluid <- fixed(0.000240625); label("kd_C3[H2O]Bb_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(59) kd_C3(H2O)Bb_fluid
    kd_Ba_fluid <- fixed(0.00462); label("kd_Ba_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(60) kd_Ba_fluid; ref [39]
    kd_Bb_fluid <- fixed(0.00462); label("kd_Bb_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(61) kd_Bb_fluid
    kd_C3b_meta_fluid <- fixed(0.000240625); label("kd_C3b[meta]_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(62) kd_C3b(meta)_fluid
    kd_C3a_fluid <- fixed(0.693); label("kd_C3a_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(63) kd_C3a_fluid
    kd_C3b_fluid <- fixed(0.000240625); label("kd_C3b_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(64) kd_C3b_fluid
    kd_C3bB_fluid <- fixed(0.000240625); label("kd_C3bB_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(65) kd_C3bB_fluid
    kd_C3bBb_fluid <- fixed(0.000240625); label("kd_C3bBb_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(66) kd_C3bBb_fluid
    kd_FH_fluid <- fixed(8.02083333333e-05); label("kd_FH_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(67) kd_FH_fluid; ref [33]
    kd_C3H2OH_fluid <- fixed(0.000240625); label("kd_C3[H2O]H_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(68) kd_C3(H2O)H_fluid
    kd_C3bH_fluid <- fixed(0.000240625); label("kd_C3bH_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(69) kd_C3bH_fluid
    kd_FI_fluid <- fixed(0.000256666666667); label("kd_FI_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(70) kd_FI_fluid; ref [34]
    kd_iC3H2O_fluid <- fixed(0.00770163533955); label("kd_iC3[H2O]_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(71) kd_iC3(H2O)_fluid
    kd_iC3b_fluid <- fixed(0.00770163533955); label("kd_iC3b_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(72) kd_iC3b_fluid; ref [40]
    kd_C5_fluid <- fixed(0.000333333333333); label("kd_C5_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(73) kd_C5_fluid; ref [30]
    kd_C5b_fluid <- fixed(0.301368339374); label("kd_C5b_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(74) kd_C5b_fluid; ref [35]
    kd_C5a_fluid <- fixed(0.693); label("kd_C5a_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(75) kd_C5a_fluid; ref [38]
    kd_C6_fluid <- fixed(0.017325); label("kd_C6_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(76) kd_C6_fluid; ref [31]
    kd_C5b6_fluid <- fixed(0.01155); label("kd_C5b6_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(77) kd_C5b6_fluid; ref [35], [37]
    kd_C7_fluid <- fixed(0.000189344262295); label("kd_C7_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(78) kd_C7_fluid; ref [31]
    kd_C5b_7_meta_fluid <- fixed(0.01155); label("kd_C5b-7[meta]_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(79) kd_C5b-7(meta)_fluid; ref [35], [37]
    kd_C5b_7_fluid <- fixed(0.01155); label("kd_C5b-7_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(80) kd_C5b-7_fluid; ref [35], [37]
    kd_C8_fluid <- fixed(0.000240625); label("kd_C8_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(81) kd_C8_fluid
    kd_C5b_8_fluid <- fixed(0.01155); label("kd_C5b-8_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(82) kd_C5b-8_fluid; ref [35], [37]
    kd_Cn_fluid <- fixed(0.000240625); label("kd_Cn_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(83) kd_Cn_fluid
    kd_Vn_fluid <- fixed(0.000240625); label("kd_Vn_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(84) kd_Vn_fluid
    kd_C9_fluid <- fixed(0.000240625); label("kd_C9_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(85) kd_C9_fluid
    kd_C5b_9_1_fluid <- fixed(0.01155); label("kd_C5b-9_1_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(86) kd_C5b-9_1_fluid; ref [35], [37]
    kd_C5b_9_2_fluid <- fixed(0.01155); label("kd_C5b-9_2_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(87) kd_C5b-9_2_fluid; ref [35], [37]
    kd_C5b_9_3_fluid <- fixed(0.01155); label("kd_C5b-9_3_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(88) kd_C5b-9_3_fluid; ref [35], [37]
    kd_C5b_9_4_fluid <- fixed(0.01155); label("kd_C5b-9_4_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(89) kd_C5b-9_4_fluid; ref [35], [37]
    kd_C5b_9_5_fluid <- fixed(0.01155); label("kd_C5b-9_5_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(90) kd_C5b-9_5_fluid; ref [35], [37]
    kd_C5b_9_6_fluid <- fixed(0.01155); label("kd_C5b-9_6_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(91) kd_C5b-9_6_fluid; ref [35], [37]
    kd_C5b_9_7_fluid <- fixed(0.01155); label("kd_C5b-9_7_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(92) kd_C5b-9_7_fluid; ref [35], [37]
    kd_C5b_9_8_fluid <- fixed(0.01155); label("kd_C5b-9_8_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(93) kd_C5b-9_8_fluid; ref [35], [37]
    kd_C5b_9_9_fluid <- fixed(0.01155); label("kd_C5b-9_9_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(94) kd_C5b-9_9_fluid; ref [35], [37]
    kd_C5b_9_10_fluid <- fixed(0.01155); label("kd_C5b-9_10_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(95) kd_C5b-9_10_fluid; ref [35], [37]
    kd_C5b_9_11_fluid <- fixed(0.01155); label("kd_C5b-9_11_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(96) kd_C5b-9_11_fluid; ref [35], [37]
    kd_C5b_9_12_fluid <- fixed(0.01155); label("kd_C5b-9_12_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(97) kd_C5b-9_12_fluid; ref [35], [37]
    kd_C3bC3b_fluid <- fixed(0.000240625); label("kd_C3bC3b_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(98) kd_C3bC3b_fluid
    kd_C3bBC3b_fluid <- fixed(0.000240625); label("kd_C3bBC3b_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(99) kd_C3bBC3b_fluid
    kd_C3bBbC3b_fluid <- fixed(0.000240625); label("kd_C3bBbC3b_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(100) kd_C3bBbC3b_fluid
    kd_FP_fluid <- fixed(0.000156666666667); label("kd_FP_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(101) kd_FP_fluid; ref [30]
    kd_iC3biC3b_fluid <- fixed(0.00770163533955); label("kd_iC3biC3b_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(102) kd_iC3biC3b_fluid; ref [40]
    ksyn_C3_fluid <- fixed(0.00251307692308); label("ks_C3_fluid [Synthesis rate] (umol/(L*min))")  # Supplement 1 Parameters; MAT P0(103) ks_C3_fluid
    ksyn_C5_fluid <- fixed(0.00013158); label("ks_C5_fluid [Synthesis rate] (umol/(L*min))")  # Supplement 1 Parameters; MAT P0(104) ks_C5_fluid
    ksyn_C6_fluid <- fixed(0.01056); label("ks_C6_fluid [Synthesis rate] (umol/(L*min))")  # Supplement 1 Parameters; MAT P0(105) ks_C6_fluid
    ksyn_C7_fluid <- fixed(0.00011590154); label("ks_C7_fluid [Synthesis rate] (umol/(L*min))")  # Supplement 1 Parameters; MAT P0(106) ks_C7_fluid
    ksyn_C8_fluid <- fixed(8.3262655e-05); label("ks_C8_fluid [Synthesis rate] (umol/(L*min))")  # Supplement 1 Parameters; MAT P0(107) ks_C8_fluid
    ksyn_C9_fluid <- fixed(0.000203345070423); label("ks_C9_fluid [Synthesis rate] (umol/(L*min))")  # Supplement 1 Parameters; MAT P0(108) ks_C9_fluid
    ksyn_FB_fluid <- fixed(0.000756); label("ks_FB_fluid [Synthesis rate] (umol/(L*min))")  # Supplement 1 Parameters; MAT P0(109) ks_FB_fluid
    ksyn_FD_fluid <- fixed(0.000777777777778); label("ks_FD_fluid [Synthesis rate] (umol/(L*min))")  # Supplement 1 Parameters; MAT P0(110) ks_FD_fluid
    ksyn_FH_fluid <- fixed(0.000258737); label("ks_FH_fluid [Synthesis rate] (umol/(L*min))")  # Supplement 1 Parameters; MAT P0(111) ks_FH_fluid
    ksyn_FI_fluid <- fixed(9.91666666667e-05); label("ks_FI_fluid [Synthesis rate] (umol/(L*min))")  # Supplement 1 Parameters; MAT P0(112) ks_FI_fluid
    ksyn_FP_fluid <- fixed(8.62166666667e-05); label("ks_FP_fluid [Synthesis rate] (umol/(L*min))")  # Supplement 1 Parameters; MAT P0(113) ks_FP_fluid
    ksyn_Vn_fluid <- fixed(0.0016328125); label("ks_Vn_fluid [Synthesis rate] (umol/(L*min))")  # Supplement 1 Parameters; MAT P0(114) ks_Vn_fluid
    ksyn_Cn_fluid <- fixed(0.00090234375); label("ks_Cn_fluid [Synthesis rate] (umol/(L*min))")  # Supplement 1 Parameters; MAT P0(115) ks_Cn_fluid
    Kf_ocs <- fixed(0.424); label("Kf_ocs [Alternative pathway] (1/min)")  # Supplement 1 Parameters; MAT P0(116) Kf_ocs; ref [6]* (Table 1)
    Kr_ocs <- fixed(0.212); label("Kr_ocs [Alternative pathway] (1/min)")  # Supplement 1 Parameters; MAT P0(117) Kr_ocs; ref [6]* (Table 1)
    Kf_ocf <- fixed(0.424); label("Kf_ocf [Alternative pathway] (1/min)")  # Supplement 1 Parameters; MAT P0(118) Kf_ocf; ref [6]* (Table 1)
    Kr_ocf <- fixed(0.212); label("Kr_ocf [Alternative pathway] (1/min)")  # Supplement 1 Parameters; MAT P0(119) Kr_ocf; ref [6]* (Table 1)
    k_Bb_C3bBb_dissoc_fp <- fixed(0.0277258872224); label("k_Bb_C3bBb_dissoc_fp [Alternative pathway; Properdin] (1/min)")  # Supplement 1 Parameters; MAT P0(122) k_Bb_C3bBb_dissoc_fp; ref [18]
    k_deg_C3bBbP_H_factor <- fixed(4); label("k_deg_C3bBbP_H_factor [Alternative pathway; FH; Properdin] (L/umol)")  # Supplement 1 Parameters; MAT P0(126) k_deg_C3bBbP_H_factor; ref [19]*
    k_deg_C3bBb_DAF <- fixed(0.924196); label("k_deg_C3bBb_DAF [Alternative pathway; Surface regulators] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(128) k_deg_C3bBb_DAF; ref [21]*
    k_deg_C3bBb_CR1 <- fixed(0.231049); label("k_deg_C3bBb_CR1 [Alternative pathway; Surface regulators] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(129) k_deg_C3bBb_CR1; ref [21]*
    k_C3b_CR1_on <- fixed(264); label("k_C3b_CR1_on [Alternative pathway; Surface regulators] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(130) k_C3b_CR1_on; ref [15]
    k_C3b_CR1_off <- fixed(3.44); label("k_C3b_CR1_off [Alternative pathway; Surface regulators] (1/min)")  # Supplement 1 Parameters; MAT P0(131) k_C3b_CR1_off; ref [15]
    k_C5b_9_Cn_on <- fixed(25); label("k_C5b-9:Cn_on [Terminal pathway; Regulators] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(132) k_C5b-9:Cn_on; ref [10]
    k_C5b_9_Cn_off <- fixed(0.24); label("k_C5b-9:Cn_off [Terminal pathway; Regulators] (1/min)")  # Supplement 1 Parameters; MAT P0(133) k_C5b-9:Cn_off; ref [10]
    k_C5b_9_Vn_on <- fixed(25); label("k_C5b-9:Vn_on [Terminal pathway; Regulators] (L/(umol*min))")  # Supplement 1 Parameters; MAT P0(134) k_C5b-9:Vn_on; ref [10]
    k_C5b_9_Vn_off <- fixed(0.24); label("k_C5b-9:Vn_off [Terminal pathway; Regulators] (1/min)")  # Supplement 1 Parameters; MAT P0(135) k_C5b-9:Vn_off; ref [10]
    kd_C3c_fluid <- fixed(0.000481352208722); label("kd_C3c_fluid [Degradation rate] (1/min)")  # Supplement 1 Parameters; MAT P0(136) kd_C3c_fluid; ref [40]
  })

  model({
    # 1. Derived kinetic parameters (Supplement 1 Rules; MAT sbioinitial)
    k_C3H2OB_on <- k_C3bB_on / 5
    k_C3bBPclose_on <- k_C3bP_on * 2.5
    k_C3convP_on <- k_C3bP_on * 15
    k_C3bB_on_fp <- k_C3bB_on * 5
    k_C3bH_on_hydr <- k_C3bH_on / 2
    k_C3bH_on_fp <- k_C3bH_on / 2
    k_deg_C3bBb_H_hydr <- k_deg_C3bBb_H_factor / 2

    # 2. Constant erythrocyte surface regulator concentrations (Supplement 1 Rules 3, 5; MAT sbioinitial)
    surface_DAF <- surface_Cells * DAF_per_cell
    surface_SA <- surface_Cells * SA_per_cell

    # 3. Nonzero initial conditions (Table 1; Supplement 1 Rules 1, 2, 4; MAT sbioinitial)
    surface_CD59(0) <- surface_Cells * CD59_per_cell
    surface_CR1(0) <- surface_Cells * CR1_per_cell
    surface_C34b_star(0) <- surface_Cells * C34b_star_per_cell
    fluid_C3(0) <- fluid_C3_0
    fluid_FB(0) <- fluid_FB_0
    fluid_FD(0) <- fluid_FD_0
    fluid_FH(0) <- fluid_FH_0
    fluid_FI(0) <- fluid_FI_0
    fluid_C5(0) <- fluid_C5_0
    fluid_C6(0) <- fluid_C6_0
    fluid_C7(0) <- fluid_C7_0
    fluid_C8(0) <- fluid_C8_0
    fluid_Cn(0) <- fluid_Cn_0
    fluid_Vn(0) <- fluid_Vn_0
    fluid_C9(0) <- fluid_C9_0
    fluid_FPn(0) <- fluid_FPn_0

    # 4. Reaction fluxes (562 active reactions; MAT sbioodeflux / Supplement 1 Reactions)
    Flux_1 <- (k_cat_C3_H2O*fluid_C3)*V_fluid
    Flux_2 <- (k_C3H2OB_on*fluid_C3H2O*fluid_FB-k_C3H2OB_off*fluid_C3H2OB)*V_fluid
    Flux_3 <- (k_cat_C3H2OB_D*fluid_C3H2OB*fluid_FD/(K_m_C3H2OB_D+fluid_C3H2OB))*V_fluid
    Flux_4 <- (k_C3H2OBb_off*fluid_C3H2OBb)*V_fluid
    Flux_5 <- (k_cat_C3_C3H2OBb*fluid_C3*fluid_C3H2OBb/(K_m_C3_C3H2OBb+fluid_C3))*V_fluid
    Flux_6 <- (k_C3b_on_fluid*fluid_C3b_meta)*V_fluid
    Flux_7 <- k_C3b_on_surface*fluid_C3b_meta*surface_C34b_star*V_fluid
    Flux_8 <- (k_C3bB_on*fluid_C3b*fluid_FB-k_C3bB_off*fluid_C3bBclose)*V_fluid
    Flux_9 <- (k_C3bB_on*surface_C3b*fluid_FB-k_C3bB_off*surface_C3bBclose)*V_fluid
    Flux_10 <- (k_cat_C3bB_D*(fluid_C3bBopen)*fluid_FD/(K_m_C3bB_D+(fluid_C3bBopen)))*V_fluid
    Flux_11 <- (k_cat_C3bB_D*(surface_C3bBopen)*fluid_FD/(K_m_C3bB_D+(surface_C3bBopen)))*V_fluid
    Flux_12 <- (k_Bb_C3bBb_dissoc*fluid_C3bBb)*V_fluid
    Flux_13 <- (k_Bb_C3bBb_dissoc*surface_C3bBb)*V_surface
    Flux_14 <- (k_Bb_C3bBb_dissoc*k_deg_C3bBb_H_factor*surface_C3bBb*fluid_FH*surface_SA/K_m_C3bBb_H_SA)*V_fluid
    Flux_15 <- (k_C3bH_on_hydr*fluid_C3H2O*fluid_FH-k_C3bH_off*fluid_C3H2OH)*V_fluid
    Flux_16 <- (k_C3bH_on*fluid_C3b*fluid_FH-k_C3bH_off*fluid_C3bH)*V_fluid
    Flux_17 <- (k_cat_C3bH_I*fluid_C3H2OH*fluid_FI/(K_m_C3bH_I+fluid_C3H2OH))*V_fluid
    Flux_18 <- (k_cat_C3bH_I*fluid_C3bH*fluid_FI/(K_m_C3bH_I+fluid_C3bH))*V_fluid
    Flux_19 <- (k_C5b_7_meta_on*fluid_C5b6*fluid_C7-k_C5b_7_meta_off*fluid_C5b_7_meta)*V_fluid
    Flux_20 <- k_C5b_7_on_surface*fluid_C5b_7_meta*surface_Cells*V_fluid
    Flux_21 <- (k_C5b_7_on_fluid*fluid_C5b_7_meta)*V_fluid
    Flux_22 <- k_C5b_8_on*surface_C5b_7*fluid_C8*V_fluid
    Flux_23 <- k_C5b_8_on*fluid_C5b_7_meta*fluid_C8*V_fluid
    Flux_24 <- k_C5b_8_on*fluid_C5b_7*fluid_C8*V_fluid
    Flux_25 <- k_C5b_9_on*fluid_C5b_8*fluid_C9*V_fluid
    Flux_26 <- k_C5b_9_on*fluid_C5b_9_1*fluid_C9*V_fluid
    Flux_27 <- k_C5b_9_on*fluid_C5b_9_2*fluid_C9*V_fluid
    Flux_28 <- k_C5b_9_on*fluid_C5b_9_3*fluid_C9*V_fluid
    Flux_29 <- k_C5b_9_on*fluid_C5b_9_4*fluid_C9*V_fluid
    Flux_30 <- k_C5b_9_on*fluid_C5b_9_5*fluid_C9*V_fluid
    Flux_31 <- k_C5b_9_on*fluid_C5b_9_6*fluid_C9*V_fluid
    Flux_32 <- k_C5b_9_on*fluid_C5b_9_7*fluid_C9*V_fluid
    Flux_33 <- k_C5b_9_on*fluid_C5b_9_8*fluid_C9*V_fluid
    Flux_34 <- k_C5b_9_on*fluid_C5b_9_9*fluid_C9*V_fluid
    Flux_35 <- k_C5b_9_on*fluid_C5b_9_10*fluid_C9*V_fluid
    Flux_36 <- k_C5b_9_on*fluid_C5b_9_11*fluid_C9*V_fluid
    Flux_37 <- k_C5b_9_on*surface_C5b_8*fluid_C9*V_fluid
    Flux_38 <- k_C5b_9_on*surface_C5b_9_1*fluid_C9*V_fluid
    Flux_39 <- k_C5b_9_on*surface_C5b_9_2*fluid_C9*V_fluid
    Flux_40 <- k_C5b_9_on*surface_C5b_9_3*fluid_C9*V_fluid
    Flux_41 <- k_C5b_9_on*surface_C5b_9_4*fluid_C9*V_fluid
    Flux_42 <- k_C5b_9_on*surface_C5b_9_5*fluid_C9*V_fluid
    Flux_43 <- k_C5b_9_on*surface_C5b_9_6*fluid_C9*V_fluid
    Flux_44 <- k_C5b_9_on*surface_C5b_9_7*fluid_C9*V_fluid
    Flux_45 <- k_C5b_9_on*surface_C5b_9_8*fluid_C9*V_fluid
    Flux_46 <- k_C5b_9_on*surface_C5b_9_9*fluid_C9*V_fluid
    Flux_47 <- k_C5b_9_on*surface_C5b_9_10*fluid_C9*V_fluid
    Flux_48 <- k_C5b_9_on*surface_C5b_9_11*fluid_C9*V_fluid
    Flux_49 <- k_C5b_9_on*surface_C5b_9_12*fluid_C9*V_fluid
    Flux_50 <- k_C5b_9_on*surface_C5b_9_13*fluid_C9*V_fluid
    Flux_51 <- k_C5b_9_on*surface_C5b_9_14*fluid_C9*V_fluid
    Flux_52 <- k_C5b_9_on*surface_C5b_9_15*fluid_C9*V_fluid
    Flux_53 <- (k_C5b_8_9_CD59_on*surface_C5b_8*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_8_CD59_bound)*V_fluid
    Flux_54 <- (k_C5b_8_9_CD59_on*surface_C5b_9_1*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_1_CD59_bound)*V_fluid
    Flux_55 <- (k_C5b_8_9_CD59_on*surface_C5b_9_2*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_2_CD59_bound)*V_fluid
    Flux_56 <- (k_C5b_8_9_CD59_on*surface_C5b_9_3*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_3_CD59_bound)*V_fluid
    Flux_57 <- (k_C5b_8_9_CD59_on*surface_C5b_9_4*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_4_CD59_bound)*V_fluid
    Flux_58 <- (k_C5b_8_9_CD59_on*surface_C5b_9_5*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_5_CD59_bound)*V_fluid
    Flux_59 <- (k_C5b_8_9_CD59_on*surface_C5b_9_6*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_6_CD59_bound)*V_fluid
    Flux_60 <- (k_C5b_8_9_CD59_on*surface_C5b_9_7*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_7_CD59_bound)*V_fluid
    Flux_61 <- (k_C5b_8_9_CD59_on*surface_C5b_9_8*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_8_CD59_bound)*V_fluid
    Flux_62 <- (k_C5b_8_9_CD59_on*surface_C5b_9_9*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_9_CD59_bound)*V_fluid
    Flux_63 <- (k_C5b_8_9_CD59_on*surface_C5b_9_10*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_10_CD59_bound)*V_fluid
    Flux_64 <- (k_C5b_8_9_CD59_on*surface_C5b_9_11*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_11_CD59_bound)*V_fluid
    Flux_65 <- (k_C5b_8_9_CD59_on*surface_C5b_9_12*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_12_CD59_bound)*V_fluid
    Flux_66 <- (k_C5b_8_9_CD59_on*surface_C5b_9_13*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_13_CD59_bound)*V_fluid
    Flux_67 <- (k_C5b_8_9_CD59_on*surface_C5b_9_14*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_14_CD59_bound)*V_fluid
    Flux_68 <- (k_C5b_8_9_CD59_on*surface_C5b_9_15*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_15_CD59_bound)*V_fluid
    Flux_69 <- (k_C5b_8_9_CD59_on*surface_C5b_9_16*surface_CD59-k_C5b_8_9_CD59_off*surface_C5b_9_16_CD59_bound)*V_fluid
    Flux_70 <- (k_cat_C3_C3bBb*fluid_C3*fluid_C3bBb/(K_m_C3_C3bBb+fluid_C3))*V_fluid
    Flux_71 <- (k_cat_C3_C3bBb*fluid_C3*surface_C3bBb/(K_m_C3_C3bBb+fluid_C3))*V_fluid
    Flux_72 <- (k_C3b_C3b_on*surface_C3b*surface_C3b_meta)*V_surface
    Flux_73 <- (k_C3b_C3b_on*surface_C3bBb*surface_C3b_meta)*V_surface
    Flux_74 <- (k_C3bB_on*surface_C3bC3b*fluid_FB-k_C3bB_off*surface_C3bBC3b)*V_fluid
    Flux_75 <- (k_cat_C3bB_D*surface_C3bBC3b*fluid_FD/(K_m_C3bB_D+surface_C3bBC3b))*V_fluid
    Flux_76 <- (k_Bb_C3bBb_dissoc*surface_C3bBbC3b)*V_fluid
    Flux_77 <- (k_C3b_off_surface*surface_C3b)*V_fluid
    Flux_78 <- (k_C3b_off_surface*surface_C3bBclose)*V_fluid
    Flux_79 <- (k_C3b_off_surface*surface_C3bBb)*V_fluid
    Flux_80 <- (k_C3b_off_surface*surface_C3bC3b)*V_fluid
    Flux_81 <- (k_C3b_off_surface*surface_C3bBC3b)*V_fluid
    Flux_82 <- (k_C3b_off_surface*surface_C3bBbC3b)*V_fluid
    Flux_83 <- (k_cat_C3bH_I*surface_C3bC3bH*fluid_FI/(K_m_C3bH_I+surface_C3bC3bH))*V_fluid
    Flux_84 <- (k_cat_C3bH_I*surface_C3bH*fluid_FI/(K_m_C3bH_I+surface_C3bH))*V_fluid
    Flux_85 <- k_C3b_C3b_off*surface_C3bC3b*V_fluid
    Flux_86 <- (k_cat_C5_C3bBbC3b*fluid_C5*(surface_C3bBbC3b+surface_C3bBbC3bP)/(K_m_C5_C3bBbC3b+fluid_C5))*V_fluid
    Flux_87 <- (k_C5b6_on*fluid_C5b*fluid_C6)*V_fluid
    Flux_88 <- (k_C3bH_on*surface_C3b*fluid_FH*surface_SA/K_m_C3bBb_H_SA-k_C3bH_off*surface_C3bH)*V_fluid
    Flux_89 <- (k_C3bH_on*surface_C3bC3b*fluid_FH*surface_SA/K_m_C3bBb_H_SA-k_C3bH_off*surface_C3bC3bH)*V_fluid
    Flux_90 <- (k_C3b_C3b_on*surface_C3b_meta*surface_C34b_star)*V_surface
    Flux_91 <- k_C3b_on_fluid*surface_C3b_meta*V_fluid
    Flux_92 <- (k_C3bP_on*fluid_FPn*surface_C3b-k_C3bP_off*surface_C3bP)*V_fluid
    Flux_93 <- (k_C3convP_on*fluid_FPn*surface_C3bBb-k_C3bP_off*surface_C3bBbP)*V_fluid
    Flux_94 <- (k_C3bBPclose_on*fluid_FPn*surface_C3bBclose-k_C3bP_off*surface_C3bBPclose)*V_fluid
    Flux_95 <- (k_C3bP_on*fluid_FPn*surface_C3bC3b-k_C3bP_off*surface_C3bC3bP)*V_fluid
    Flux_96 <- (k_C3bBPclose_on*fluid_FPn*surface_C3bBC3b-k_C3bP_off*surface_C3bBC3bP)*V_fluid
    Flux_97 <- (k_C3convP_on*fluid_FPn*surface_C3bBbC3b-k_C3bP_off*surface_C3bBbC3bP)*V_fluid
    Flux_98 <- k_C3b_C3b_off*fluid_C3bC3b*V_fluid
    Flux_99 <- (kd_C3_fluid*fluid_C3)*V_fluid
    Flux_100 <- (kd_C3H2O_fluid*fluid_C3H2O)*V_fluid
    Flux_101 <- (kd_FB_fluid*fluid_FB)*V_fluid
    Flux_102 <- (kd_C3H2OB_fluid*fluid_C3H2OB)*V_fluid
    Flux_103 <- (kd_FD_fluid*fluid_FD)*V_fluid
    Flux_104 <- (kd_C3H2OBb_fluid*fluid_C3H2OBb)*V_fluid
    Flux_105 <- (kd_Ba_fluid*fluid_Ba)*V_fluid
    Flux_106 <- (kd_Bb_fluid*fluid_Bb)*V_fluid
    Flux_107 <- (kd_C3b_meta_fluid*fluid_C3b_meta)*V_fluid
    Flux_108 <- (kd_C3a_fluid*fluid_C3a)*V_fluid
    Flux_109 <- (kd_C3b_fluid*fluid_C3b)*V_fluid
    Flux_110 <- (kd_C3bB_fluid*fluid_C3bBclose)*V_fluid
    Flux_111 <- (kd_C3bBb_fluid*fluid_C3bBb)*V_fluid
    Flux_112 <- (kd_FH_fluid*fluid_FH)*V_fluid
    Flux_113 <- (kd_C3H2OH_fluid*fluid_C3H2OH)*V_fluid
    Flux_114 <- (kd_C3bH_fluid*fluid_C3bH)*V_fluid
    Flux_115 <- (kd_FI_fluid*fluid_FI)*V_fluid
    Flux_116 <- (kd_iC3H2O_fluid*fluid_iC3H2O)*V_fluid
    Flux_117 <- (kd_iC3b_fluid*fluid_iC3b)*V_fluid
    Flux_118 <- (kd_C5_fluid*fluid_C5)*V_fluid
    Flux_119 <- (kd_C5b_fluid*fluid_C5b)*V_fluid
    Flux_120 <- (kd_C5a_fluid*fluid_C5a)*V_fluid
    Flux_121 <- (kd_C6_fluid*fluid_C6)*V_fluid
    Flux_122 <- (kd_C5b6_fluid*fluid_C5b6)*V_fluid
    Flux_123 <- (kd_C7_fluid*fluid_C7)*V_fluid
    Flux_124 <- (kd_C5b_7_meta_fluid*fluid_C5b_7_meta)*V_fluid
    Flux_125 <- (kd_C5b_7_fluid*fluid_C5b_7)*V_fluid
    Flux_126 <- (kd_C8_fluid*fluid_C8)*V_fluid
    Flux_127 <- (kd_C5b_8_fluid*fluid_C5b_8)*V_fluid
    Flux_128 <- (kd_Cn_fluid*fluid_Cn)*V_fluid
    Flux_129 <- (kd_Vn_fluid*fluid_Vn)*V_fluid
    Flux_130 <- (kd_C9_fluid*fluid_C9)*V_fluid
    Flux_131 <- (kd_C5b_9_1_fluid*fluid_C5b_9_1)*V_fluid
    Flux_132 <- (kd_C5b_9_2_fluid*fluid_C5b_9_2)*V_fluid
    Flux_133 <- (kd_C5b_9_3_fluid*fluid_C5b_9_3)*V_fluid
    Flux_134 <- (kd_C5b_9_4_fluid*fluid_C5b_9_4)*V_fluid
    Flux_135 <- (kd_C5b_9_5_fluid*fluid_C5b_9_5)*V_fluid
    Flux_136 <- (kd_C5b_9_6_fluid*fluid_C5b_9_6)*V_fluid
    Flux_137 <- (kd_C5b_9_7_fluid*fluid_C5b_9_7)*V_fluid
    Flux_138 <- (kd_C5b_9_8_fluid*fluid_C5b_9_8)*V_fluid
    Flux_139 <- (kd_C5b_9_9_fluid*fluid_C5b_9_9)*V_fluid
    Flux_140 <- (kd_C5b_9_10_fluid*fluid_C5b_9_10)*V_fluid
    Flux_141 <- (kd_C5b_9_11_fluid*fluid_C5b_9_11)*V_fluid
    Flux_142 <- (kd_C5b_9_12_fluid*fluid_C5b_9_12)*V_fluid
    Flux_143 <- (kd_C3bC3b_fluid*fluid_C3bC3b)*V_fluid
    Flux_144 <- (kd_C3bBC3b_fluid*fluid_C3bBC3b)*V_fluid
    Flux_145 <- (kd_C3bBbC3b_fluid*fluid_C3bBbC3b)*V_fluid
    Flux_146 <- (kd_FP_fluid*fluid_FPn)*V_fluid
    Flux_147 <- (kd_iC3biC3b_fluid*fluid_iC3biC3b)*V_fluid
    Flux_148 <- ksyn_C3_fluid*V_fluid
    Flux_149 <- ksyn_C5_fluid*V_fluid
    Flux_150 <- ksyn_C6_fluid*V_fluid
    Flux_151 <- ksyn_C7_fluid*V_fluid
    Flux_152 <- ksyn_C8_fluid*V_fluid
    Flux_153 <- ksyn_C9_fluid*V_fluid
    Flux_154 <- ksyn_FB_fluid*V_fluid
    Flux_155 <- ksyn_FD_fluid*V_fluid
    Flux_156 <- ksyn_FH_fluid*V_fluid
    Flux_157 <- ksyn_FI_fluid*V_fluid
    Flux_158 <- ksyn_FP_fluid*V_fluid
    Flux_159 <- ksyn_Vn_fluid*V_fluid
    Flux_160 <- ksyn_Cn_fluid*V_fluid
    Flux_161 <- k_C3b_off_surface*surface_iC3b*V_fluid
    Flux_162 <- k_C3b_off_surface*surface_iC3biC3b*V_fluid
    Flux_163 <- k_C3b_off_surface*surface_C3bH*V_fluid
    Flux_164 <- (Kf_ocs*surface_C3bBclose-Kr_ocs*surface_C3bBopen)*V_surface
    Flux_165 <- (Kf_ocf*fluid_C3bBclose-Kr_ocf*fluid_C3bBopen)*V_fluid
    Flux_166 <- (kd_C3bB_fluid*fluid_C3bBopen)*V_fluid
    Flux_167 <- (k_C3bP_on*fluid_FPn*surface_iC3b-k_C3bP_off*surface_iC3bP)*V_fluid
    Flux_168 <- (k_C3bP_on*(3*fluid_FPn)*fluid_C3b-k_C3bP_off*fluid_C3bP)*V_fluid
    Flux_169 <- (k_C3convP_on*(3*fluid_FPn)*fluid_C3bBb-k_C3bP_off*fluid_C3bBbP)*V_fluid
    Flux_170 <- (k_C3bBPclose_on*(3*fluid_FPn)*fluid_C3bBclose-k_C3bP_off*fluid_C3bBPclose)*V_fluid
    Flux_171 <- (k_C3bP_on*(3*fluid_FPn)*fluid_C3bC3b-k_C3bP_off*fluid_C3bC3bP)*V_fluid
    Flux_172 <- (k_C3bBPclose_on*(3*fluid_FPn)*fluid_C3bBC3b-k_C3bP_off*fluid_C3bBC3bP)*V_fluid
    Flux_173 <- (k_C3convP_on*(3*fluid_FPn)*fluid_C3bBbC3b-k_C3bP_off*fluid_C3bBbC3bP)*V_fluid
    Flux_174 <- (k_C3bP_on*(3*fluid_FPn)*fluid_iC3b-k_C3bP_off*fluid_iC3bP)*V_fluid
    Flux_175 <- (k_C3bP_on*surface_P_star*surface_C3b-k_C3bP_off*surface_C3bP)*V_surface
    Flux_176 <- (k_C3convP_on*surface_P_star*surface_C3bBb-k_C3bP_off*surface_C3bBbP)*V_surface
    Flux_177 <- (k_C3bBPclose_on*surface_P_star*surface_C3bBclose-k_C3bP_off*surface_C3bBPclose)*V_surface
    Flux_178 <- (k_C3bP_on*surface_P_star*surface_C3bC3b-k_C3bP_off*surface_C3bC3bP)*V_surface
    Flux_179 <- (k_C3bBPclose_on*surface_P_star*surface_C3bBC3b-k_C3bP_off*surface_C3bBC3bP)*V_surface
    Flux_180 <- (k_C3convP_on*surface_P_star*surface_C3bBbC3b-k_C3bP_off*surface_C3bBbC3bP)*V_surface
    Flux_181 <- (k_C3bP_on*surface_P_star*surface_iC3b-k_C3bP_off*surface_iC3bP)*V_surface
    Flux_182 <- (k_C3bP_on*surface_P_star*fluid_C3b-k_C3bP_off*surface_C3bP)*V_surface
    Flux_183 <- (k_C3convP_on*surface_P_star*fluid_C3bBb-k_C3bP_off*surface_C3bBbP)*V_surface
    Flux_184 <- (k_C3bBPclose_on*surface_P_star*fluid_C3bBclose-k_C3bP_off*surface_C3bBPclose)*V_surface
    Flux_185 <- (k_C3bP_on*surface_P_star*fluid_C3bC3b-k_C3bP_off*surface_C3bC3bP)*V_surface
    Flux_186 <- (k_C3bBPclose_on*surface_P_star*fluid_C3bBC3b-k_C3bP_off*surface_C3bBC3bP)*V_surface
    Flux_187 <- (k_C3convP_on*surface_P_star*fluid_C3bBbC3b-k_C3bP_off*surface_C3bBbC3bP)*V_surface
    Flux_188 <- (k_C3bP_on*surface_P_star*fluid_iC3b-k_C3bP_off*surface_iC3bP)*V_surface
    Flux_189 <- (Kf_ocs*surface_C3bBPclose-Kr_ocs*surface_C3bBPopen)*V_surface
    Flux_190 <- (k_C3b_C3b_on*surface_C3bP*surface_C3b_meta)*V_surface
    Flux_191 <- (k_cat_C3_C3bBb*fluid_C3*surface_C3bBbP/(K_m_C3_C3bBb+fluid_C3))*V_fluid
    Flux_192 <- (k_C3bH_on_fp*surface_C3bC3bP*fluid_FH*surface_SA/K_m_C3bBb_H_SA-k_C3bH_off*surface_C3bC3bPH)*V_fluid
    Flux_193 <- (k_C3bH_on_fp*surface_C3bP*fluid_FH*surface_SA/K_m_C3bBb_H_SA-k_C3bH_off*surface_C3bPH)*V_fluid
    Flux_194 <- (k_cat_C3bH_I*surface_C3bPH*fluid_FI/(K_m_C3bH_I+surface_C3bPH))*V_fluid
    Flux_195 <- (k_cat_C3bH_I*surface_C3bC3bPH*fluid_FI/(K_m_C3bH_I+surface_C3bC3bPH))*V_fluid
    Flux_196 <- (k_Bb_C3bBb_dissoc_fp*surface_C3bBbC3bP)*V_fluid
    Flux_197 <- (k_cat_C3bB_D*surface_C3bBC3bP*fluid_FD/(K_m_C3bB_D+surface_C3bBC3bP))*V_fluid
    Flux_198 <- (k_C3bB_on_fp*surface_C3bC3bP*fluid_FB-k_C3bB_off*surface_C3bBC3bP)*V_fluid
    Flux_199 <- (k_C3b_C3b_on*surface_C3bBbP*surface_C3b_meta)*V_surface
    Flux_200 <- (k_Bb_C3bBb_dissoc_fp*k_deg_C3bBbP_H_factor*surface_C3bBbP*fluid_FH*surface_SA/K_m_C3bBb_H_SA)*V_fluid
    Flux_201 <- (k_Bb_C3bBb_dissoc_fp*surface_C3bBbP)*V_surface
    Flux_202 <- (k_cat_C3bB_D*(surface_C3bBPopen)*fluid_FD/(K_m_C3bB_D+(surface_C3bBPopen)))*V_fluid
    Flux_203 <- (k_C3bB_on_fp*surface_C3bP*fluid_FB-k_C3bB_off*surface_C3bBPclose)*V_fluid
    Flux_204 <- k_C3b_C3b_off*surface_C3bC3bP*V_fluid
    Flux_205 <- (kd_C3bB_fluid*fluid_C3bBPopen)*V_fluid
    Flux_206 <- (Kf_ocf*fluid_C3bBPclose-Kr_ocf*fluid_C3bBPopen)*V_fluid
    Flux_208 <- (kd_C3bBbC3b_fluid*fluid_C3bBbC3bP)*V_fluid
    Flux_209 <- (kd_C3bBC3b_fluid*fluid_C3bBC3bP)*V_fluid
    Flux_210 <- (kd_C3bC3b_fluid*fluid_C3bC3bP)*V_fluid
    Flux_211 <- (k_cat_C3_C3bBb*fluid_C3*fluid_C3bBbP/(K_m_C3_C3bBb+fluid_C3))*V_fluid
    Flux_212 <- (kd_iC3b_fluid*fluid_iC3bP)*V_fluid
    Flux_213 <- (kd_C3bH_fluid*fluid_C3bPH)*V_fluid
    Flux_214 <- (kd_C3bBb_fluid*fluid_C3bBbP)*V_fluid
    Flux_215 <- (kd_C3bB_fluid*fluid_C3bBPclose)*V_fluid
    Flux_216 <- (kd_C3b_fluid*fluid_C3bP)*V_fluid
    Flux_217 <- (k_cat_C3bH_I*fluid_C3bPH*fluid_FI/(K_m_C3bH_I+fluid_C3bPH))*V_fluid
    Flux_218 <- (k_C3bH_on_fp*fluid_C3bP*fluid_FH-k_C3bH_off*fluid_C3bPH)*V_fluid
    Flux_219 <- (k_Bb_C3bBb_dissoc_fp*fluid_C3bBbP)*V_fluid
    Flux_220 <- (k_cat_C3bB_D*(fluid_C3bBPopen)*fluid_FD/(K_m_C3bB_D+(fluid_C3bBPopen)))*V_fluid
    Flux_221 <- (k_C3bB_on_fp*fluid_C3bP*fluid_FB-k_C3bB_off*fluid_C3bBPclose)*V_fluid
    Flux_222 <- k_C3b_C3b_off*fluid_C3bC3bP*V_fluid
    Flux_223 <- k_C3bP_off*surface_C3bPH*V_surface
    Flux_224 <- k_C3bP_off*surface_iC3biC3bP*V_surface
    Flux_225 <- (k_Bb_C3bBb_dissoc*fluid_C3bBb*k_deg_C3bBb_H_factor*fluid_FH)*V_fluid
    Flux_226 <- (k_Bb_C3bBb_dissoc_fp*fluid_C3bBbP*k_deg_C3bBbP_H_factor*fluid_FH)*V_fluid
    Flux_227 <- (k_C3H2OBb_off*fluid_C3H2OBb*k_deg_C3bBb_H_hydr*fluid_FH)*V_fluid
    Flux_228 <- (k_C3b_off_surface*surface_C3bBbP)*V_fluid
    Flux_229 <- (k_C3b_off_surface*surface_C3bBbC3bP)*V_fluid
    Flux_230 <- (k_deg_C3bBb_DAF*surface_C3bBb*surface_DAF)*V_fluid
    Flux_231 <- (k_deg_C3bBb_DAF*surface_C3bBbP*surface_DAF)*V_fluid
    Flux_232 <- (k_deg_C3bBb_DAF*surface_C3bBbC3b*surface_DAF)*V_fluid
    Flux_233 <- (k_deg_C3bBb_DAF*surface_C3bBbC3bP*surface_DAF)*V_fluid
    Flux_234 <- (k_deg_C3bBb_DAF*fluid_C3bBb*fluid_DAF)*V_fluid
    Flux_235 <- (k_deg_C3bBb_DAF*fluid_C3bBbP*fluid_DAF)*V_fluid
    Flux_236 <- (k_deg_C3bBb_DAF*fluid_C3bBbC3b*fluid_DAF)*V_fluid
    Flux_237 <- (k_deg_C3bBb_DAF*fluid_C3bBbC3bP*fluid_DAF)*V_fluid
    Flux_238 <- (k_deg_C3bBb_CR1*surface_C3bBb*surface_CR1)*V_fluid
    Flux_239 <- (k_deg_C3bBb_CR1*surface_C3bBbP*surface_CR1)*V_fluid
    Flux_240 <- (k_deg_C3bBb_CR1*surface_C3bBbC3b*surface_CR1)*V_fluid
    Flux_241 <- (k_deg_C3bBb_CR1*surface_C3bBbC3bP*surface_CR1)*V_fluid
    Flux_242 <- (k_deg_C3bBb_CR1*fluid_C3bBb*fluid_CR1)*V_fluid
    Flux_243 <- (k_deg_C3bBb_CR1*fluid_C3bBbP*fluid_CR1)*V_fluid
    Flux_244 <- (k_deg_C3bBb_CR1*fluid_C3bBbC3b*fluid_CR1)*V_fluid
    Flux_245 <- (k_deg_C3bBb_CR1*fluid_C3bBbC3bP*fluid_CR1)*V_fluid
    Flux_246 <- (k_cat_C3bH_I*surface_C3b_CR1*fluid_FI/(K_m_C3bH_I+surface_C3b_CR1))*V_fluid
    Flux_247 <- (k_C3b_CR1_on*surface_C3b*surface_CR1-k_C3b_CR1_off*surface_C3b_CR1)*V_fluid
    Flux_248 <- (k_C3b_CR1_on*surface_C3bP*surface_CR1-k_C3b_CR1_off*surface_C3bP_CR1)*V_fluid
    Flux_249 <- (k_cat_C3bH_I*surface_C3bP_CR1*fluid_FI/(K_m_C3bH_I+surface_C3bP_CR1))*V_fluid
    Flux_250 <- (k_C3b_CR1_on*fluid_C3H2O*fluid_CR1-k_C3b_CR1_off*fluid_C3H2O_CR1)*V_fluid
    Flux_251 <- (k_C3b_CR1_on*fluid_C3b*fluid_CR1-k_C3b_CR1_off*fluid_C3b_CR1)*V_fluid
    Flux_252 <- (k_cat_C3bH_I*fluid_C3H2O_CR1*fluid_FI/(K_m_C3bH_I+fluid_C3H2O_CR1))*V_fluid
    Flux_253 <- (k_cat_C3bH_I*fluid_C3b_CR1*fluid_FI/(K_m_C3bH_I+fluid_C3b_CR1))*V_fluid
    Flux_254 <- (k_cat_C3bH_I*fluid_C3bP_CR1*fluid_FI/(K_m_C3bH_I+fluid_C3bP_CR1))*V_fluid
    Flux_255 <- (k_C3b_CR1_on*fluid_C3bP*fluid_CR1-k_C3b_CR1_off*fluid_C3bP_CR1)*V_fluid
    Flux_256 <- (k_Bb_C3bBb_dissoc*fluid_C3bBbC3b)*V_fluid
    Flux_257 <- (k_Bb_C3bBb_dissoc_fp*fluid_C3bBbC3bP)*V_fluid
    Flux_258 <- (k_C3b_off_surface*surface_C3bBC3bP)*V_fluid
    Flux_259 <- ((k_C3b_CR1_on/10)*surface_iC3b*surface_CR1-k_C3b_CR1_off*surface_iC3b_CR1)*V_fluid
    Flux_260 <- ((k_C3b_CR1_on/10)*surface_iC3bP*surface_CR1-k_C3b_CR1_off*surface_iC3bP_CR1)*V_fluid
    Flux_261 <- (k_cat_C3bH_I*surface_iC3b_CR1*fluid_FI/(K_m_C3bH_I+surface_iC3b_CR1))*V_fluid
    Flux_262 <- (k_cat_C3bH_I*surface_iC3bP_CR1*fluid_FI/(K_m_C3bH_I+surface_iC3bP_CR1))*V_fluid
    Flux_263 <- k_C3b_off_surface*surface_C3dg*V_fluid
    Flux_264 <- kd_C3c_fluid*fluid_C3dg*V_fluid
    Flux_265 <- (k_C3bP_off*surface_C3dg_P)*V_surface
    Flux_266 <- kd_C3c_fluid*fluid_C3dg_P*V_fluid
    Flux_267 <- kd_C3c_fluid*fluid_C3c*V_fluid
    Flux_268 <- (k_C5b_7_Cn_on*fluid_C5b_7_meta*fluid_Cn-k_C5b_7_Cn_off*fluid_C5b_7_Cn_bound)*V_fluid
    Flux_269 <- (k_C5b_7_Vn_on*fluid_C5b_7_meta*fluid_Vn-k_C5b_7_Vn_off*fluid_C5b_7_Vn_bound)*V_fluid
    Flux_270 <- (k_C5b_8_on*fluid_C5b_7_Cn_bound*fluid_C8)*V_fluid
    Flux_271 <- (k_C5b_8_on*fluid_C5b_7_Vn_bound*fluid_C8)*V_fluid
    Flux_272 <- k_C5b_9_on*fluid_C5b_8_Cn_bound*fluid_C9*V_fluid
    Flux_273 <- k_C5b_9_on*fluid_C5b_8_Vn_bound*fluid_C9*V_fluid
    Flux_274 <- k_C5b_9_on*fluid_C5b_9_1_Cn_bound*fluid_C9*V_fluid
    Flux_275 <- k_C5b_9_on*fluid_C5b_9_1_Vn_bound*fluid_C9*V_fluid
    Flux_276 <- k_C5b_9_on*fluid_C5b_9_2_Cn_bound*fluid_C9*V_fluid
    Flux_277 <- k_C5b_9_on*fluid_C5b_9_2_Vn_bound*fluid_C9*V_fluid
    Flux_278 <- k_C5b_9_on*fluid_C5b_9_3_Cn_bound*fluid_C9*V_fluid
    Flux_279 <- k_C5b_9_on*fluid_C5b_9_3_Vn_bound*fluid_C9*V_fluid
    Flux_280 <- k_C5b_9_on*fluid_C5b_9_4_Cn_bound*fluid_C9*V_fluid
    Flux_281 <- k_C5b_9_on*fluid_C5b_9_4_Vn_bound*fluid_C9*V_fluid
    Flux_282 <- k_C5b_9_on*fluid_C5b_9_5_Cn_bound*fluid_C9*V_fluid
    Flux_283 <- k_C5b_9_on*fluid_C5b_9_5_Vn_bound*fluid_C9*V_fluid
    Flux_284 <- k_C5b_9_on*fluid_C5b_9_6_Cn_bound*fluid_C9*V_fluid
    Flux_285 <- k_C5b_9_on*fluid_C5b_9_6_Vn_bound*fluid_C9*V_fluid
    Flux_286 <- k_C5b_9_on*fluid_C5b_9_7_Cn_bound*fluid_C9*V_fluid
    Flux_287 <- k_C5b_9_on*fluid_C5b_9_7_Vn_bound*fluid_C9*V_fluid
    Flux_288 <- k_C5b_9_on*fluid_C5b_9_8_Cn_bound*fluid_C9*V_fluid
    Flux_289 <- k_C5b_9_on*fluid_C5b_9_8_Vn_bound*fluid_C9*V_fluid
    Flux_290 <- k_C5b_9_on*fluid_C5b_9_9_Cn_bound*fluid_C9*V_fluid
    Flux_291 <- k_C5b_9_on*fluid_C5b_9_9_Vn_bound*fluid_C9*V_fluid
    Flux_292 <- k_C5b_9_on*fluid_C5b_9_10_Cn_bound*fluid_C9*V_fluid
    Flux_293 <- k_C5b_9_on*fluid_C5b_9_10_Vn_bound*fluid_C9*V_fluid
    Flux_294 <- k_C5b_9_on*fluid_C5b_9_11_Cn_bound*fluid_C9*V_fluid
    Flux_295 <- k_C5b_9_on*fluid_C5b_9_11_Vn_bound*fluid_C9*V_fluid
    Flux_296 <- (k_C5b_8_Cn_on*fluid_C5b_8_Cn_bound*fluid_Cn-k_C5b_8_Cn_off*fluid_C5b_8_Cn_Cn_bound)*V_fluid
    Flux_297 <- (k_C5b_8_Vn_on*fluid_C5b_8_Cn_bound*fluid_Vn-k_C5b_8_Vn_off*fluid_C5b_8_Cn_Vn_bound)*V_fluid
    Flux_298 <- (k_C5b_8_Cn_on*fluid_C5b_8_Vn_bound*fluid_Cn-k_C5b_8_Cn_off*fluid_C5b_8_Vn_Cn_bound)*V_fluid
    Flux_299 <- (k_C5b_8_Vn_on*fluid_C5b_8_Vn_bound*fluid_Vn-k_C5b_8_Vn_off*fluid_C5b_8_Vn_Vn_bound)*V_fluid
    Flux_300 <- (k_C5b_8_Cn_on*fluid_C5b_8*fluid_Cn-k_C5b_8_Cn_off*fluid_C5b_8_Cn)*V_fluid
    Flux_301 <- (k_C5b_8_Vn_on*fluid_C5b_8*fluid_Vn-k_C5b_8_Vn_off*fluid_C5b_8_Vn)*V_fluid
    Flux_302 <- (k_C5b_8_Cn_on*surface_C5b_8*fluid_Cn-k_C5b_8_Cn_off*surface_C5b_8_Cn)*V_fluid
    Flux_303 <- (k_C5b_8_Vn_on*surface_C5b_8*fluid_Vn-k_C5b_8_Vn_off*surface_C5b_8_Vn)*V_fluid
    Flux_304 <- (k_C5b_9_Cn_on*fluid_C5b_9_1*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_1_Cn)*V_fluid
    Flux_305 <- (k_C5b_9_Vn_on*fluid_C5b_9_1*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_1_Vn)*V_fluid
    Flux_306 <- (k_C5b_9_Cn_on*fluid_C5b_9_2*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_2_Cn)*V_fluid
    Flux_307 <- (k_C5b_9_Vn_on*fluid_C5b_9_2*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_2_Vn)*V_fluid
    Flux_308 <- (k_C5b_9_Cn_on*fluid_C5b_9_3*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_3_Cn)*V_fluid
    Flux_309 <- (k_C5b_9_Vn_on*fluid_C5b_9_3*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_3_Vn)*V_fluid
    Flux_310 <- (k_C5b_9_Cn_on*fluid_C5b_9_4*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_4_Cn)*V_fluid
    Flux_311 <- (k_C5b_9_Vn_on*fluid_C5b_9_4*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_4_Vn)*V_fluid
    Flux_312 <- (k_C5b_9_Cn_on*fluid_C5b_9_5*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_5_Cn)*V_fluid
    Flux_313 <- (k_C5b_9_Vn_on*fluid_C5b_9_5*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_5_Vn)*V_fluid
    Flux_314 <- (k_C5b_9_Cn_on*fluid_C5b_9_6*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_6_Cn)*V_fluid
    Flux_315 <- (k_C5b_9_Vn_on*fluid_C5b_9_6*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_6_Vn)*V_fluid
    Flux_316 <- (k_C5b_9_Cn_on*fluid_C5b_9_7*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_7_Cn)*V_fluid
    Flux_317 <- (k_C5b_9_Vn_on*fluid_C5b_9_7*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_7_Vn)*V_fluid
    Flux_318 <- (k_C5b_9_Cn_on*fluid_C5b_9_8*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_8_Cn)*V_fluid
    Flux_319 <- (k_C5b_9_Vn_on*fluid_C5b_9_8*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_8_Vn)*V_fluid
    Flux_320 <- (k_C5b_9_Cn_on*fluid_C5b_9_9*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_9_Cn)*V_fluid
    Flux_321 <- (k_C5b_9_Vn_on*fluid_C5b_9_9*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_9_Vn)*V_fluid
    Flux_322 <- (k_C5b_9_Cn_on*fluid_C5b_9_10*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_10_Cn)*V_fluid
    Flux_323 <- (k_C5b_9_Vn_on*fluid_C5b_9_10*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_10_Vn)*V_fluid
    Flux_324 <- (k_C5b_9_Cn_on*fluid_C5b_9_11*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_11_Cn)*V_fluid
    Flux_325 <- (k_C5b_9_Vn_on*fluid_C5b_9_11*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_11_Vn)*V_fluid
    Flux_326 <- (k_C5b_9_Cn_on*fluid_C5b_9_12*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_12_Cn)*V_fluid
    Flux_327 <- (k_C5b_9_Vn_on*fluid_C5b_9_12*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_12_Vn)*V_fluid
    Flux_328 <- (k_C5b_9_Cn_on*fluid_C5b_9_1_Cn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_1_Cn_Cn_bound)*V_fluid
    Flux_329 <- (k_C5b_9_Vn_on*fluid_C5b_9_1_Cn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_1_Cn_Vn_bound)*V_fluid
    Flux_330 <- (k_C5b_9_Cn_on*fluid_C5b_9_1_Vn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_1_Vn_Cn_bound)*V_fluid
    Flux_331 <- (k_C5b_9_Vn_on*fluid_C5b_9_1_Vn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_1_Vn_Vn_bound)*V_fluid
    Flux_332 <- (k_C5b_9_Cn_on*fluid_C5b_9_2_Cn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_2_Cn_Cn_bound)*V_fluid
    Flux_333 <- (k_C5b_9_Vn_on*fluid_C5b_9_2_Cn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_2_Cn_Vn_bound)*V_fluid
    Flux_334 <- (k_C5b_9_Cn_on*fluid_C5b_9_2_Vn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_2_Vn_Cn_bound)*V_fluid
    Flux_335 <- (k_C5b_9_Vn_on*fluid_C5b_9_2_Vn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_2_Vn_Vn_bound)*V_fluid
    Flux_336 <- (k_C5b_9_Cn_on*fluid_C5b_9_3_Cn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_3_Cn_Cn_bound)*V_fluid
    Flux_337 <- (k_C5b_9_Vn_on*fluid_C5b_9_3_Cn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_3_Cn_Vn_bound)*V_fluid
    Flux_338 <- (k_C5b_9_Cn_on*fluid_C5b_9_3_Vn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_3_Vn_Cn_bound)*V_fluid
    Flux_339 <- (k_C5b_9_Vn_on*fluid_C5b_9_3_Vn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_3_Vn_Vn_bound)*V_fluid
    Flux_340 <- (k_C5b_9_Cn_on*fluid_C5b_9_4_Cn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_4_Cn_Cn_bound)*V_fluid
    Flux_341 <- (k_C5b_9_Vn_on*fluid_C5b_9_4_Cn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_4_Cn_Vn_bound)*V_fluid
    Flux_342 <- (k_C5b_9_Cn_on*fluid_C5b_9_4_Vn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_4_Vn_Cn_bound)*V_fluid
    Flux_343 <- (k_C5b_9_Vn_on*fluid_C5b_9_4_Vn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_4_Vn_Vn_bound)*V_fluid
    Flux_344 <- (k_C5b_9_Cn_on*fluid_C5b_9_5_Cn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_5_Cn_Cn_bound)*V_fluid
    Flux_345 <- (k_C5b_9_Vn_on*fluid_C5b_9_5_Cn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_5_Cn_Vn_bound)*V_fluid
    Flux_346 <- (k_C5b_9_Cn_on*fluid_C5b_9_5_Vn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_5_Vn_Cn_bound)*V_fluid
    Flux_347 <- (k_C5b_9_Vn_on*fluid_C5b_9_5_Vn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_5_Vn_Vn_bound)*V_fluid
    Flux_348 <- (k_C5b_9_Cn_on*fluid_C5b_9_6_Cn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_6_Cn_Cn_bound)*V_fluid
    Flux_349 <- (k_C5b_9_Vn_on*fluid_C5b_9_6_Cn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_6_Cn_Vn_bound)*V_fluid
    Flux_350 <- (k_C5b_9_Cn_on*fluid_C5b_9_6_Vn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_6_Vn_Cn_bound)*V_fluid
    Flux_351 <- (k_C5b_9_Vn_on*fluid_C5b_9_6_Vn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_6_Vn_Vn_bound)*V_fluid
    Flux_352 <- (k_C5b_9_Cn_on*fluid_C5b_9_7_Cn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_7_Cn_Cn_bound)*V_fluid
    Flux_353 <- (k_C5b_9_Vn_on*fluid_C5b_9_7_Cn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_7_Cn_Vn_bound)*V_fluid
    Flux_354 <- (k_C5b_9_Cn_on*fluid_C5b_9_7_Vn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_7_Vn_Cn_bound)*V_fluid
    Flux_355 <- (k_C5b_9_Vn_on*fluid_C5b_9_7_Vn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_7_Vn_Vn_bound)*V_fluid
    Flux_356 <- (k_C5b_9_Cn_on*fluid_C5b_9_8_Cn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_8_Cn_Cn_bound)*V_fluid
    Flux_357 <- (k_C5b_9_Vn_on*fluid_C5b_9_8_Cn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_8_Cn_Vn_bound)*V_fluid
    Flux_358 <- (k_C5b_9_Cn_on*fluid_C5b_9_8_Vn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_8_Vn_Cn_bound)*V_fluid
    Flux_359 <- (k_C5b_9_Vn_on*fluid_C5b_9_8_Vn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_8_Vn_Vn_bound)*V_fluid
    Flux_360 <- (k_C5b_9_Cn_on*fluid_C5b_9_9_Cn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_9_Cn_Cn_bound)*V_fluid
    Flux_361 <- (k_C5b_9_Vn_on*fluid_C5b_9_9_Cn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_9_Cn_Vn_bound)*V_fluid
    Flux_362 <- (k_C5b_9_Cn_on*fluid_C5b_9_9_Vn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_9_Vn_Cn_bound)*V_fluid
    Flux_363 <- (k_C5b_9_Vn_on*fluid_C5b_9_9_Vn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_9_Vn_Vn_bound)*V_fluid
    Flux_364 <- (k_C5b_9_Cn_on*fluid_C5b_9_10_Cn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_10_Cn_Cn_bound)*V_fluid
    Flux_365 <- (k_C5b_9_Vn_on*fluid_C5b_9_10_Cn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_10_Cn_Vn_bound)*V_fluid
    Flux_366 <- (k_C5b_9_Cn_on*fluid_C5b_9_10_Vn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_10_Vn_Cn_bound)*V_fluid
    Flux_367 <- (k_C5b_9_Vn_on*fluid_C5b_9_10_Vn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_10_Vn_Vn_bound)*V_fluid
    Flux_368 <- (k_C5b_9_Cn_on*fluid_C5b_9_11_Cn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_11_Cn_Cn_bound)*V_fluid
    Flux_369 <- (k_C5b_9_Vn_on*fluid_C5b_9_11_Cn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_11_Cn_Vn_bound)*V_fluid
    Flux_370 <- (k_C5b_9_Cn_on*fluid_C5b_9_11_Vn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_11_Vn_Cn_bound)*V_fluid
    Flux_371 <- (k_C5b_9_Vn_on*fluid_C5b_9_11_Vn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_11_Vn_Vn_bound)*V_fluid
    Flux_372 <- (k_C5b_9_Cn_on*fluid_C5b_9_12_Cn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_12_Cn_Cn_bound)*V_fluid
    Flux_373 <- (k_C5b_9_Vn_on*fluid_C5b_9_12_Cn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_12_Cn_Vn_bound)*V_fluid
    Flux_374 <- (k_C5b_9_Cn_on*fluid_C5b_9_12_Vn_bound*fluid_Cn-k_C5b_9_Cn_off*fluid_C5b_9_12_Vn_Cn_bound)*V_fluid
    Flux_375 <- (k_C5b_9_Vn_on*fluid_C5b_9_12_Vn_bound*fluid_Vn-k_C5b_9_Vn_off*fluid_C5b_9_12_Vn_Vn_bound)*V_fluid
    Flux_376 <- (k_C5b_9_Cn_on*surface_C5b_9_1*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_1_Cn)*V_fluid
    Flux_377 <- (k_C5b_9_Vn_on*surface_C5b_9_1*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_1_Vn)*V_fluid
    Flux_378 <- (k_C5b_9_Cn_on*surface_C5b_9_2*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_2_Cn)*V_fluid
    Flux_379 <- (k_C5b_9_Vn_on*surface_C5b_9_2*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_2_Vn)*V_fluid
    Flux_380 <- (k_C5b_9_Cn_on*surface_C5b_9_3*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_3_Cn)*V_fluid
    Flux_381 <- (k_C5b_9_Vn_on*surface_C5b_9_3*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_3_Vn)*V_fluid
    Flux_382 <- (k_C5b_9_Cn_on*surface_C5b_9_4*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_4_Cn)*V_fluid
    Flux_383 <- (k_C5b_9_Vn_on*surface_C5b_9_4*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_4_Vn)*V_fluid
    Flux_384 <- (k_C5b_9_Cn_on*surface_C5b_9_5*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_5_Cn)*V_fluid
    Flux_385 <- (k_C5b_9_Vn_on*surface_C5b_9_5*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_5_Vn)*V_fluid
    Flux_386 <- (k_C5b_9_Cn_on*surface_C5b_9_6*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_6_Cn)*V_fluid
    Flux_387 <- (k_C5b_9_Vn_on*surface_C5b_9_6*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_6_Vn)*V_fluid
    Flux_388 <- (k_C5b_9_Cn_on*surface_C5b_9_7*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_7_Cn)*V_fluid
    Flux_389 <- (k_C5b_9_Vn_on*surface_C5b_9_7*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_7_Vn)*V_fluid
    Flux_390 <- (k_C5b_9_Cn_on*surface_C5b_9_8*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_8_Cn)*V_fluid
    Flux_391 <- (k_C5b_9_Vn_on*surface_C5b_9_8*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_8_Vn)*V_fluid
    Flux_392 <- (k_C5b_9_Cn_on*surface_C5b_9_9*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_9_Cn)*V_fluid
    Flux_393 <- (k_C5b_9_Vn_on*surface_C5b_9_9*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_9_Vn)*V_fluid
    Flux_394 <- (k_C5b_9_Cn_on*surface_C5b_9_10*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_10_Cn)*V_fluid
    Flux_395 <- (k_C5b_9_Vn_on*surface_C5b_9_10*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_10_Vn)*V_fluid
    Flux_396 <- (k_C5b_9_Cn_on*surface_C5b_9_11*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_11_Cn)*V_fluid
    Flux_397 <- (k_C5b_9_Vn_on*surface_C5b_9_11*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_11_Vn)*V_fluid
    Flux_398 <- (k_C5b_9_Cn_on*surface_C5b_9_12*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_12_Cn)*V_fluid
    Flux_399 <- (k_C5b_9_Vn_on*surface_C5b_9_12*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_12_Vn)*V_fluid
    Flux_400 <- (k_C5b_9_Cn_on*surface_C5b_9_13*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_13_Cn)*V_fluid
    Flux_401 <- (k_C5b_9_Vn_on*surface_C5b_9_13*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_13_Vn)*V_fluid
    Flux_402 <- (k_C5b_9_Cn_on*surface_C5b_9_14*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_14_Cn)*V_fluid
    Flux_403 <- (k_C5b_9_Vn_on*surface_C5b_9_14*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_14_Vn)*V_fluid
    Flux_404 <- (k_C5b_9_Cn_on*surface_C5b_9_15*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_15_Cn)*V_fluid
    Flux_405 <- (k_C5b_9_Vn_on*surface_C5b_9_15*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_15_Vn)*V_fluid
    Flux_406 <- (k_C5b_9_Cn_on*surface_C5b_9_16*fluid_Cn-k_C5b_9_Cn_off*surface_C5b_9_16_Cn)*V_fluid
    Flux_407 <- (k_C5b_9_Vn_on*surface_C5b_9_16*fluid_Vn-k_C5b_9_Vn_off*surface_C5b_9_16_Vn)*V_fluid
    Flux_408 <- kd_C5b_9_1_fluid*fluid_C5b_7_Cn_bound*V_fluid
    Flux_409 <- kd_C5b_9_1_fluid*fluid_C5b_7_Vn_bound*V_fluid
    Flux_410 <- kd_C5b_9_1_fluid*fluid_C5b_8_Cn_bound*V_fluid
    Flux_411 <- kd_C5b_9_1_fluid*fluid_C5b_8_Vn_bound*V_fluid
    Flux_412 <- kd_C5b_9_1_fluid*fluid_C5b_9_1_Cn_bound*V_fluid
    Flux_413 <- kd_C5b_9_1_fluid*fluid_C5b_9_1_Vn_bound*V_fluid
    Flux_414 <- kd_C5b_9_1_fluid*fluid_C5b_9_2_Cn_bound*V_fluid
    Flux_415 <- kd_C5b_9_1_fluid*fluid_C5b_9_2_Vn_bound*V_fluid
    Flux_416 <- kd_C5b_9_1_fluid*fluid_C5b_9_3_Cn_bound*V_fluid
    Flux_417 <- kd_C5b_9_1_fluid*fluid_C5b_9_3_Vn_bound*V_fluid
    Flux_418 <- kd_C5b_9_1_fluid*fluid_C5b_9_4_Cn_bound*V_fluid
    Flux_419 <- kd_C5b_9_1_fluid*fluid_C5b_9_4_Vn_bound*V_fluid
    Flux_420 <- kd_C5b_9_1_fluid*fluid_C5b_9_5_Cn_bound*V_fluid
    Flux_421 <- kd_C5b_9_1_fluid*fluid_C5b_9_5_Vn_bound*V_fluid
    Flux_422 <- kd_C5b_9_1_fluid*fluid_C5b_9_6_Cn_bound*V_fluid
    Flux_423 <- kd_C5b_9_1_fluid*fluid_C5b_9_6_Vn_bound*V_fluid
    Flux_424 <- kd_C5b_9_1_fluid*fluid_C5b_9_7_Cn_bound*V_fluid
    Flux_425 <- kd_C5b_9_1_fluid*fluid_C5b_9_7_Vn_bound*V_fluid
    Flux_426 <- kd_C5b_9_1_fluid*fluid_C5b_9_8_Cn_bound*V_fluid
    Flux_427 <- kd_C5b_9_1_fluid*fluid_C5b_9_8_Vn_bound*V_fluid
    Flux_428 <- kd_C5b_9_1_fluid*fluid_C5b_9_9_Cn_bound*V_fluid
    Flux_429 <- kd_C5b_9_1_fluid*fluid_C5b_9_9_Vn_bound*V_fluid
    Flux_430 <- kd_C5b_9_1_fluid*fluid_C5b_9_10_Cn_bound*V_fluid
    Flux_431 <- kd_C5b_9_1_fluid*fluid_C5b_9_10_Vn_bound*V_fluid
    Flux_432 <- kd_C5b_9_1_fluid*fluid_C5b_9_11_Cn_bound*V_fluid
    Flux_433 <- kd_C5b_9_1_fluid*fluid_C5b_9_11_Vn_bound*V_fluid
    Flux_434 <- kd_C5b_9_1_fluid*fluid_C5b_9_12_Cn_bound*V_fluid
    Flux_435 <- kd_C5b_9_1_fluid*fluid_C5b_9_12_Vn_bound*V_fluid
    Flux_436 <- kd_C5b_9_1_fluid*fluid_C5b_8_Cn_Cn_bound*V_fluid
    Flux_437 <- kd_C5b_9_1_fluid*fluid_C5b_8_Cn_Vn_bound*V_fluid
    Flux_438 <- kd_C5b_9_1_fluid*fluid_C5b_8_Vn_Cn_bound*V_fluid
    Flux_439 <- kd_C5b_9_1_fluid*fluid_C5b_8_Vn_Vn_bound*V_fluid
    Flux_440 <- kd_C5b_9_1_fluid*fluid_C5b_8_Cn*V_fluid
    Flux_441 <- kd_C5b_9_1_fluid*fluid_C5b_8_Vn*V_fluid
    Flux_442 <- kd_C5b_9_1_fluid*fluid_C5b_9_1_Cn*V_fluid
    Flux_443 <- kd_C5b_9_1_fluid*fluid_C5b_9_1_Vn*V_fluid
    Flux_444 <- kd_C5b_9_1_fluid*fluid_C5b_9_2_Cn*V_fluid
    Flux_445 <- kd_C5b_9_1_fluid*fluid_C5b_9_2_Vn*V_fluid
    Flux_446 <- kd_C5b_9_1_fluid*fluid_C5b_9_3_Cn*V_fluid
    Flux_447 <- kd_C5b_9_1_fluid*fluid_C5b_9_3_Vn*V_fluid
    Flux_448 <- kd_C5b_9_1_fluid*fluid_C5b_9_4_Cn*V_fluid
    Flux_449 <- kd_C5b_9_1_fluid*fluid_C5b_9_4_Vn*V_fluid
    Flux_450 <- kd_C5b_9_1_fluid*fluid_C5b_9_5_Cn*V_fluid
    Flux_451 <- kd_C5b_9_1_fluid*fluid_C5b_9_5_Vn*V_fluid
    Flux_452 <- kd_C5b_9_1_fluid*fluid_C5b_9_6_Cn*V_fluid
    Flux_453 <- kd_C5b_9_1_fluid*fluid_C5b_9_6_Vn*V_fluid
    Flux_454 <- kd_C5b_9_1_fluid*fluid_C5b_9_7_Cn*V_fluid
    Flux_455 <- kd_C5b_9_1_fluid*fluid_C5b_9_7_Vn*V_fluid
    Flux_456 <- kd_C5b_9_1_fluid*fluid_C5b_9_8_Cn*V_fluid
    Flux_457 <- kd_C5b_9_1_fluid*fluid_C5b_9_8_Vn*V_fluid
    Flux_458 <- kd_C5b_9_1_fluid*fluid_C5b_9_9_Cn*V_fluid
    Flux_459 <- kd_C5b_9_1_fluid*fluid_C5b_9_9_Vn*V_fluid
    Flux_460 <- kd_C5b_9_1_fluid*fluid_C5b_9_10_Cn*V_fluid
    Flux_461 <- kd_C5b_9_1_fluid*fluid_C5b_9_10_Vn*V_fluid
    Flux_462 <- kd_C5b_9_1_fluid*fluid_C5b_9_11_Cn*V_fluid
    Flux_463 <- kd_C5b_9_1_fluid*fluid_C5b_9_11_Vn*V_fluid
    Flux_464 <- kd_C5b_9_1_fluid*fluid_C5b_9_12_Cn*V_fluid
    Flux_465 <- kd_C5b_9_1_fluid*fluid_C5b_9_12_Vn*V_fluid
    Flux_466 <- kd_C5b_9_1_fluid*fluid_C5b_9_1_Cn_Cn_bound*V_fluid
    Flux_467 <- kd_C5b_9_1_fluid*fluid_C5b_9_1_Cn_Vn_bound*V_fluid
    Flux_468 <- kd_C5b_9_1_fluid*fluid_C5b_9_1_Vn_Cn_bound*V_fluid
    Flux_469 <- kd_C5b_9_1_fluid*fluid_C5b_9_1_Vn_Vn_bound*V_fluid
    Flux_470 <- kd_C5b_9_1_fluid*fluid_C5b_9_2_Cn_Cn_bound*V_fluid
    Flux_471 <- kd_C5b_9_1_fluid*fluid_C5b_9_2_Cn_Vn_bound*V_fluid
    Flux_472 <- kd_C5b_9_1_fluid*fluid_C5b_9_2_Vn_Cn_bound*V_fluid
    Flux_473 <- kd_C5b_9_1_fluid*fluid_C5b_9_2_Vn_Vn_bound*V_fluid
    Flux_474 <- kd_C5b_9_1_fluid*fluid_C5b_9_3_Cn_Cn_bound*V_fluid
    Flux_475 <- kd_C5b_9_1_fluid*fluid_C5b_9_3_Cn_Vn_bound*V_fluid
    Flux_476 <- kd_C5b_9_1_fluid*fluid_C5b_9_3_Vn_Cn_bound*V_fluid
    Flux_477 <- kd_C5b_9_1_fluid*fluid_C5b_9_3_Vn_Vn_bound*V_fluid
    Flux_478 <- kd_C5b_9_1_fluid*fluid_C5b_9_4_Cn_Cn_bound*V_fluid
    Flux_479 <- kd_C5b_9_1_fluid*fluid_C5b_9_4_Cn_Vn_bound*V_fluid
    Flux_480 <- kd_C5b_9_1_fluid*fluid_C5b_9_4_Vn_Cn_bound*V_fluid
    Flux_481 <- kd_C5b_9_1_fluid*fluid_C5b_9_4_Vn_Vn_bound*V_fluid
    Flux_482 <- kd_C5b_9_1_fluid*fluid_C5b_9_5_Cn_Cn_bound*V_fluid
    Flux_483 <- kd_C5b_9_1_fluid*fluid_C5b_9_5_Cn_Vn_bound*V_fluid
    Flux_484 <- kd_C5b_9_1_fluid*fluid_C5b_9_5_Vn_Cn_bound*V_fluid
    Flux_485 <- kd_C5b_9_1_fluid*fluid_C5b_9_5_Vn_Vn_bound*V_fluid
    Flux_486 <- kd_C5b_9_1_fluid*fluid_C5b_9_6_Cn_Cn_bound*V_fluid
    Flux_487 <- kd_C5b_9_1_fluid*fluid_C5b_9_6_Cn_Vn_bound*V_fluid
    Flux_488 <- kd_C5b_9_1_fluid*fluid_C5b_9_6_Vn_Cn_bound*V_fluid
    Flux_489 <- kd_C5b_9_1_fluid*fluid_C5b_9_6_Vn_Vn_bound*V_fluid
    Flux_490 <- kd_C5b_9_1_fluid*fluid_C5b_9_7_Cn_Cn_bound*V_fluid
    Flux_491 <- kd_C5b_9_1_fluid*fluid_C5b_9_7_Cn_Vn_bound*V_fluid
    Flux_492 <- kd_C5b_9_1_fluid*fluid_C5b_9_7_Vn_Cn_bound*V_fluid
    Flux_493 <- kd_C5b_9_1_fluid*fluid_C5b_9_7_Vn_Vn_bound*V_fluid
    Flux_494 <- kd_C5b_9_1_fluid*fluid_C5b_9_8_Cn_Cn_bound*V_fluid
    Flux_495 <- kd_C5b_9_1_fluid*fluid_C5b_9_8_Cn_Vn_bound*V_fluid
    Flux_496 <- kd_C5b_9_1_fluid*fluid_C5b_9_8_Vn_Cn_bound*V_fluid
    Flux_497 <- kd_C5b_9_1_fluid*fluid_C5b_9_8_Vn_Vn_bound*V_fluid
    Flux_498 <- kd_C5b_9_1_fluid*fluid_C5b_9_9_Cn_Cn_bound*V_fluid
    Flux_499 <- kd_C5b_9_1_fluid*fluid_C5b_9_9_Cn_Vn_bound*V_fluid
    Flux_500 <- kd_C5b_9_1_fluid*fluid_C5b_9_9_Vn_Cn_bound*V_fluid
    Flux_501 <- kd_C5b_9_1_fluid*fluid_C5b_9_9_Vn_Vn_bound*V_fluid
    Flux_502 <- kd_C5b_9_1_fluid*fluid_C5b_9_10_Cn_Cn_bound*V_fluid
    Flux_503 <- kd_C5b_9_1_fluid*fluid_C5b_9_10_Cn_Vn_bound*V_fluid
    Flux_504 <- kd_C5b_9_1_fluid*fluid_C5b_9_10_Vn_Cn_bound*V_fluid
    Flux_505 <- kd_C5b_9_1_fluid*fluid_C5b_9_10_Vn_Vn_bound*V_fluid
    Flux_506 <- kd_C5b_9_1_fluid*fluid_C5b_9_11_Cn_Cn_bound*V_fluid
    Flux_507 <- kd_C5b_9_1_fluid*fluid_C5b_9_11_Cn_Vn_bound*V_fluid
    Flux_508 <- kd_C5b_9_1_fluid*fluid_C5b_9_11_Vn_Cn_bound*V_fluid
    Flux_509 <- kd_C5b_9_1_fluid*fluid_C5b_9_11_Vn_Vn_bound*V_fluid
    Flux_510 <- kd_C5b_9_1_fluid*fluid_C5b_9_12_Cn_Cn_bound*V_fluid
    Flux_511 <- kd_C5b_9_1_fluid*fluid_C5b_9_12_Cn_Vn_bound*V_fluid
    Flux_512 <- kd_C5b_9_1_fluid*fluid_C5b_9_12_Vn_Cn_bound*V_fluid
    Flux_513 <- kd_C5b_9_1_fluid*fluid_C5b_9_12_Vn_Vn_bound*V_fluid
    Flux_514 <- k_C3b_off_surface*surface_C5b_8_Cn*V_surface
    Flux_515 <- k_C3b_off_surface*surface_C5b_9_16*V_surface
    Flux_516 <- k_C3b_off_surface*surface_C5b_8_Vn*V_surface
    Flux_517 <- k_C3b_off_surface*surface_C5b_9_15*V_surface
    Flux_518 <- k_C3b_off_surface*surface_C5b_9_14*V_surface
    Flux_519 <- k_C3b_off_surface*surface_C5b_9_13*V_surface
    Flux_520 <- k_C3b_off_surface*surface_C5b_9_12*V_surface
    Flux_521 <- k_C3b_off_surface*surface_C5b_9_11*V_surface
    Flux_522 <- k_C3b_off_surface*surface_C5b_9_10*V_surface
    Flux_523 <- k_C3b_off_surface*surface_C5b_9_9*V_surface
    Flux_524 <- k_C3b_off_surface*surface_C5b_9_8*V_surface
    Flux_525 <- k_C3b_off_surface*surface_C5b_9_7*V_surface
    Flux_526 <- k_C3b_off_surface*surface_C5b_9_6*V_surface
    Flux_527 <- k_C3b_off_surface*surface_C5b_9_5*V_surface
    Flux_528 <- k_C3b_off_surface*surface_C5b_9_4*V_surface
    Flux_529 <- k_C3b_off_surface*surface_C5b_9_3*V_surface
    Flux_530 <- k_C3b_off_surface*surface_C5b_9_2*V_surface
    Flux_531 <- k_C3b_off_surface*surface_C5b_9_1*V_surface
    Flux_532 <- k_C3b_off_surface*surface_C5b_9_16_Vn*V_surface
    Flux_533 <- k_C3b_off_surface*surface_C5b_9_16_Cn*V_surface
    Flux_534 <- k_C3b_off_surface*surface_C5b_9_15_Vn*V_surface
    Flux_535 <- k_C3b_off_surface*surface_C5b_9_15_Cn*V_surface
    Flux_536 <- k_C3b_off_surface*surface_C5b_9_14_Vn*V_surface
    Flux_537 <- k_C3b_off_surface*surface_C5b_9_14_Cn*V_surface
    Flux_538 <- k_C3b_off_surface*surface_C5b_9_13_Vn*V_surface
    Flux_539 <- k_C3b_off_surface*surface_C5b_9_13_Cn*V_surface
    Flux_540 <- k_C3b_off_surface*surface_C5b_9_12_Vn*V_surface
    Flux_541 <- k_C3b_off_surface*surface_C5b_9_12_Cn*V_surface
    Flux_542 <- k_C3b_off_surface*surface_C5b_9_11_Vn*V_surface
    Flux_543 <- k_C3b_off_surface*surface_C5b_9_11_Cn*V_surface
    Flux_544 <- k_C3b_off_surface*surface_C5b_9_10_Vn*V_surface
    Flux_545 <- k_C3b_off_surface*surface_C5b_9_10_Cn*V_surface
    Flux_546 <- k_C3b_off_surface*surface_C5b_9_9_Vn*V_surface
    Flux_547 <- k_C3b_off_surface*surface_C5b_9_9_Cn*V_surface
    Flux_548 <- k_C3b_off_surface*surface_C5b_9_8_Vn*V_surface
    Flux_549 <- k_C3b_off_surface*surface_C5b_9_8_Cn*V_surface
    Flux_550 <- k_C3b_off_surface*surface_C5b_9_7_Vn*V_surface
    Flux_551 <- k_C3b_off_surface*surface_C5b_9_7_Cn*V_surface
    Flux_552 <- k_C3b_off_surface*surface_C5b_9_6_Vn*V_surface
    Flux_553 <- k_C3b_off_surface*surface_C5b_9_6_Cn*V_surface
    Flux_554 <- k_C3b_off_surface*surface_C5b_9_5_Vn*V_surface
    Flux_555 <- k_C3b_off_surface*surface_C5b_9_5_Cn*V_surface
    Flux_556 <- k_C3b_off_surface*surface_C5b_9_4_Vn*V_surface
    Flux_557 <- k_C3b_off_surface*surface_C5b_9_4_Cn*V_surface
    Flux_558 <- k_C3b_off_surface*surface_C5b_9_3_Vn*V_surface
    Flux_559 <- k_C3b_off_surface*surface_C5b_9_3_Cn*V_surface
    Flux_560 <- k_C3b_off_surface*surface_C5b_9_1_Vn*V_surface
    Flux_561 <- k_C3b_off_surface*surface_C5b_9_2_Vn*V_surface
    Flux_562 <- k_C3b_off_surface*surface_C5b_9_2_Cn*V_surface
    Flux_563 <- k_C3b_off_surface*surface_C5b_9_1_Cn*V_surface

    # 5. Ordinary differential equations (286 states; MAT stoichiometry / Supplement 1 ODEs)
    d/dt(surface_CD59) <- (-Flux_53 - Flux_54 - Flux_55 - Flux_56 - Flux_57 - Flux_58 - Flux_59 -
      Flux_60 - Flux_61 - Flux_62 - Flux_63 - Flux_64 - Flux_65 - Flux_66 - Flux_67 - Flux_68 -
      Flux_69) / V_surface
    d/dt(surface_CR1) <- (Flux_246 - Flux_247 - Flux_248 + Flux_249 - Flux_259 - Flux_260 +
      Flux_261 + Flux_262) / V_surface
    d/dt(surface_C34b_star) <- (-Flux_7 + Flux_77 + Flux_78 + Flux_79 + Flux_80 + Flux_81 +
      Flux_82 - Flux_90 + Flux_161 + Flux_162 + Flux_163 + Flux_228 + Flux_229 + Flux_258 +
      Flux_263) / V_surface
    d/dt(surface_C3b) <- (Flux_7 - Flux_9 + Flux_13 - Flux_72 - Flux_77 + Flux_85 - Flux_88 +
      Flux_90 - Flux_92 - Flux_175 + Flux_230 + Flux_238 - Flux_247) / V_surface
    d/dt(surface_C3bBclose) <- (Flux_9 - Flux_78 - Flux_94 - Flux_164 - Flux_177) / V_surface
    d/dt(surface_C3bBb) <- (Flux_11 - Flux_13 - Flux_14 - Flux_73 - Flux_79 - Flux_93 - Flux_176 -
      Flux_230 - Flux_238) / V_surface
    d/dt(surface_C3b_meta) <- (Flux_71 - Flux_72 - Flux_73 - Flux_90 - Flux_91 - Flux_190 +
      Flux_191 - Flux_199) / V_surface
    d/dt(surface_C3bC3b) <- (Flux_72 - Flux_74 + Flux_76 - Flux_80 - Flux_85 - Flux_89 - Flux_95 -
      Flux_178 + Flux_232 + Flux_240) / V_surface
    d/dt(surface_C3bBC3b) <- (Flux_74 - Flux_75 - Flux_81 - Flux_96 - Flux_179) / V_surface
    d/dt(surface_C3bBbC3b) <- (Flux_73 + Flux_75 - Flux_76 - Flux_82 - Flux_97 - Flux_180 -
      Flux_232 - Flux_240) / V_surface
    d/dt(surface_C3bH) <- (Flux_14 - Flux_84 + Flux_88 - Flux_163) / V_surface
    d/dt(surface_iC3b) <- (Flux_84 - Flux_161 - Flux_167 - Flux_181 + Flux_246 -
      Flux_259) / V_surface
    d/dt(surface_C3bC3bH) <- (-Flux_83 + Flux_89) / V_surface
    d/dt(surface_iC3biC3b) <- (Flux_83 - Flux_162) / V_surface
    d/dt(surface_C5b_7) <- (Flux_20 - Flux_22) / V_surface
    d/dt(surface_C5b_8) <- (Flux_22 - Flux_37 - Flux_53 - Flux_302 - Flux_303) / V_surface
    d/dt(surface_C5b_9_1) <- (Flux_37 - Flux_38 - Flux_54 - Flux_376 - Flux_377 -
      Flux_531) / V_surface
    d/dt(surface_C5b_9_2) <- (Flux_38 - Flux_39 - Flux_55 - Flux_378 - Flux_379 -
      Flux_530) / V_surface
    d/dt(surface_C5b_9_3) <- (Flux_39 - Flux_40 - Flux_56 - Flux_380 - Flux_381 -
      Flux_529) / V_surface
    d/dt(surface_C5b_9_4) <- (Flux_40 - Flux_41 - Flux_57 - Flux_382 - Flux_383 -
      Flux_528) / V_surface
    d/dt(surface_C5b_9_5) <- (Flux_41 - Flux_42 - Flux_58 - Flux_384 - Flux_385 -
      Flux_527) / V_surface
    d/dt(surface_C5b_9_6) <- (Flux_42 - Flux_43 - Flux_59 - Flux_386 - Flux_387 -
      Flux_526) / V_surface
    d/dt(surface_C5b_9_7) <- (Flux_43 - Flux_44 - Flux_60 - Flux_388 - Flux_389 -
      Flux_525) / V_surface
    d/dt(surface_C5b_9_8) <- (Flux_44 - Flux_45 - Flux_61 - Flux_390 - Flux_391 -
      Flux_524) / V_surface
    d/dt(surface_C5b_9_9) <- (Flux_45 - Flux_46 - Flux_62 - Flux_392 - Flux_393 -
      Flux_523) / V_surface
    d/dt(surface_C5b_9_10) <- (Flux_46 - Flux_47 - Flux_63 - Flux_394 - Flux_395 -
      Flux_522) / V_surface
    d/dt(surface_C5b_9_11) <- (Flux_47 - Flux_48 - Flux_64 - Flux_396 - Flux_397 -
      Flux_521) / V_surface
    d/dt(surface_C5b_9_12) <- (Flux_48 - Flux_49 - Flux_65 - Flux_398 - Flux_399 -
      Flux_520) / V_surface
    d/dt(surface_C5b_9_13) <- (Flux_49 - Flux_50 - Flux_66 - Flux_400 - Flux_401 -
      Flux_519) / V_surface
    d/dt(surface_C5b_9_14) <- (Flux_50 - Flux_51 - Flux_67 - Flux_402 - Flux_403 -
      Flux_518) / V_surface
    d/dt(surface_C5b_9_15) <- (Flux_51 - Flux_52 - Flux_68 - Flux_404 - Flux_405 -
      Flux_517) / V_surface
    d/dt(surface_C5b_9_16) <- (Flux_52 - Flux_69 - Flux_406 - Flux_407 - Flux_515) / V_surface
    d/dt(surface_C5b_9_1_CD59_bound) <- (Flux_54) / V_surface
    d/dt(surface_C5b_9_2_CD59_bound) <- (Flux_55) / V_surface
    d/dt(surface_C5b_9_3_CD59_bound) <- (Flux_56) / V_surface
    d/dt(surface_C5b_9_4_CD59_bound) <- (Flux_57) / V_surface
    d/dt(surface_C5b_9_5_CD59_bound) <- (Flux_58) / V_surface
    d/dt(surface_C5b_9_6_CD59_bound) <- (Flux_59) / V_surface
    d/dt(surface_C5b_9_7_CD59_bound) <- (Flux_60) / V_surface
    d/dt(surface_C5b_9_8_CD59_bound) <- (Flux_61) / V_surface
    d/dt(surface_C5b_9_9_CD59_bound) <- (Flux_62) / V_surface
    d/dt(surface_C5b_9_10_CD59_bound) <- (Flux_63) / V_surface
    d/dt(surface_C5b_9_11_CD59_bound) <- (Flux_64) / V_surface
    d/dt(surface_C5b_9_12_CD59_bound) <- (Flux_65) / V_surface
    d/dt(surface_C5b_9_13_CD59_bound) <- (Flux_66) / V_surface
    d/dt(surface_C5b_9_14_CD59_bound) <- (Flux_67) / V_surface
    d/dt(surface_C5b_9_15_CD59_bound) <- (Flux_68) / V_surface
    d/dt(surface_C5b_9_16_CD59_bound) <- (Flux_69) / V_surface
    d/dt(surface_C5b_8_CD59_bound) <- (Flux_53) / V_surface
    d/dt(surface_C3bP) <- (Flux_92 + Flux_175 + Flux_182 - Flux_190 - Flux_193 + Flux_201 -
      Flux_203 + Flux_204 + Flux_231 + Flux_239 - Flux_248) / V_surface
    d/dt(surface_C3bBPclose) <- (Flux_94 + Flux_177 + Flux_184 - Flux_189 + Flux_203) / V_surface
    d/dt(surface_C3bBbP) <- (Flux_93 + Flux_176 + Flux_183 - Flux_199 - Flux_200 - Flux_201 +
      Flux_202 - Flux_228 - Flux_231 - Flux_239) / V_surface
    d/dt(surface_C3bC3bP) <- (Flux_95 + Flux_178 + Flux_185 + Flux_190 - Flux_192 + Flux_196 -
      Flux_198 - Flux_204 + Flux_233 + Flux_241) / V_surface
    d/dt(surface_C3bBC3bP) <- (Flux_96 + Flux_179 + Flux_186 - Flux_197 + Flux_198 -
      Flux_258) / V_surface
    d/dt(surface_C3bBbC3bP) <- (Flux_97 + Flux_180 + Flux_187 - Flux_196 + Flux_197 + Flux_199 -
      Flux_229 - Flux_233 - Flux_241) / V_surface
    d/dt(surface_C3bBopen) <- (-Flux_11 + Flux_164) / V_surface
    d/dt(surface_C3bBPopen) <- (Flux_189 - Flux_202) / V_surface
    d/dt(surface_iC3bP) <- (Flux_167 + Flux_181 + Flux_188 + Flux_194 + Flux_249 -
      Flux_260) / V_surface
    d/dt(surface_P_star) <- (2 * Flux_92 + 2 * Flux_93 + 2 * Flux_94 + 2 * Flux_95 + 2 * Flux_96 +
      2 * Flux_97 + 2 * Flux_167 - Flux_175 - Flux_176 - Flux_177 - Flux_178 - Flux_179 - Flux_180 -
      Flux_181 - Flux_182 - Flux_183 - Flux_184 - Flux_185 - Flux_186 - Flux_187 - Flux_188 +
      Flux_223 + Flux_224 + Flux_265) / V_surface
    d/dt(surface_C3bC3bPH) <- (Flux_192 - Flux_195) / V_surface
    d/dt(surface_iC3biC3bP) <- (Flux_195 - Flux_224) / V_surface
    d/dt(surface_C3bPH) <- (Flux_193 - Flux_194 + Flux_200 - Flux_223) / V_surface
    d/dt(surface_C3b_CR1) <- (-Flux_246 + Flux_247) / V_surface
    d/dt(surface_C3bP_CR1) <- (Flux_248 - Flux_249) / V_surface
    d/dt(surface_iC3b_CR1) <- (Flux_259 - Flux_261) / V_surface
    d/dt(surface_iC3bP_CR1) <- (Flux_260 - Flux_262) / V_surface
    d/dt(surface_C3dg) <- (Flux_261 - Flux_263) / V_surface
    d/dt(surface_C3dg_P) <- (Flux_262 - Flux_265) / V_surface
    d/dt(surface_C5b_8_Cn) <- (Flux_302 - Flux_514) / V_surface
    d/dt(surface_C5b_8_Vn) <- (Flux_303 - Flux_516) / V_surface
    d/dt(surface_C5b_9_1_Cn) <- (Flux_376 - Flux_563) / V_surface
    d/dt(surface_C5b_9_1_Vn) <- (Flux_377 - Flux_560) / V_surface
    d/dt(surface_C5b_9_2_Cn) <- (Flux_378 - Flux_562) / V_surface
    d/dt(surface_C5b_9_2_Vn) <- (Flux_379 - Flux_561) / V_surface
    d/dt(surface_C5b_9_3_Cn) <- (Flux_380 - Flux_559) / V_surface
    d/dt(surface_C5b_9_3_Vn) <- (Flux_381 - Flux_558) / V_surface
    d/dt(surface_C5b_9_4_Cn) <- (Flux_382 - Flux_557) / V_surface
    d/dt(surface_C5b_9_4_Vn) <- (Flux_383 - Flux_556) / V_surface
    d/dt(surface_C5b_9_5_Cn) <- (Flux_384 - Flux_555) / V_surface
    d/dt(surface_C5b_9_5_Vn) <- (Flux_385 - Flux_554) / V_surface
    d/dt(surface_C5b_9_6_Cn) <- (Flux_386 - Flux_553) / V_surface
    d/dt(surface_C5b_9_6_Vn) <- (Flux_387 - Flux_552) / V_surface
    d/dt(surface_C5b_9_7_Cn) <- (Flux_388 - Flux_551) / V_surface
    d/dt(surface_C5b_9_7_Vn) <- (Flux_389 - Flux_550) / V_surface
    d/dt(surface_C5b_9_8_Cn) <- (Flux_390 - Flux_549) / V_surface
    d/dt(surface_C5b_9_8_Vn) <- (Flux_391 - Flux_548) / V_surface
    d/dt(surface_C5b_9_9_Cn) <- (Flux_392 - Flux_547) / V_surface
    d/dt(surface_C5b_9_9_Vn) <- (Flux_393 - Flux_546) / V_surface
    d/dt(surface_C5b_9_10_Cn) <- (Flux_394 - Flux_545) / V_surface
    d/dt(surface_C5b_9_10_Vn) <- (Flux_395 - Flux_544) / V_surface
    d/dt(surface_C5b_9_11_Cn) <- (Flux_396 - Flux_543) / V_surface
    d/dt(surface_C5b_9_11_Vn) <- (Flux_397 - Flux_542) / V_surface
    d/dt(surface_C5b_9_12_Cn) <- (Flux_398 - Flux_541) / V_surface
    d/dt(surface_C5b_9_12_Vn) <- (Flux_399 - Flux_540) / V_surface
    d/dt(surface_C5b_9_13_Cn) <- (Flux_400 - Flux_539) / V_surface
    d/dt(surface_C5b_9_13_Vn) <- (Flux_401 - Flux_538) / V_surface
    d/dt(surface_C5b_9_14_Cn) <- (Flux_402 - Flux_537) / V_surface
    d/dt(surface_C5b_9_14_Vn) <- (Flux_403 - Flux_536) / V_surface
    d/dt(surface_C5b_9_15_Cn) <- (Flux_404 - Flux_535) / V_surface
    d/dt(surface_C5b_9_15_Vn) <- (Flux_405 - Flux_534) / V_surface
    d/dt(surface_C5b_9_16_Cn) <- (Flux_406 - Flux_533) / V_surface
    d/dt(surface_C5b_9_16_Vn) <- (Flux_407 - Flux_532) / V_surface
    d/dt(fluid_C3) <- (-Flux_1 - Flux_5 - Flux_70 - Flux_71 - Flux_99 + Flux_148 - Flux_191 -
      Flux_211) / V_fluid
    d/dt(fluid_C3H2O) <- (Flux_1 - Flux_2 + Flux_4 - Flux_15 - Flux_100 - Flux_250) / V_fluid
    d/dt(fluid_FB) <- (-Flux_2 - Flux_8 - Flux_9 - Flux_74 - Flux_101 + Flux_154 - Flux_198 -
      Flux_203 - Flux_221) / V_fluid
    d/dt(fluid_C3H2OB) <- (Flux_2 - Flux_3 - Flux_102) / V_fluid
    d/dt(fluid_FD) <- (-Flux_103 + Flux_155) / V_fluid
    d/dt(fluid_C3H2OBb) <- (Flux_3 - Flux_4 - Flux_104 - Flux_227) / V_fluid
    d/dt(fluid_Ba) <- (Flux_3 + Flux_10 + Flux_11 + Flux_75 - Flux_105 + Flux_197 + Flux_202 +
      Flux_220) / V_fluid
    d/dt(fluid_Bb) <- (Flux_4 + Flux_12 + Flux_13 + Flux_14 + Flux_76 - Flux_106 + Flux_196 +
      Flux_200 + Flux_201 + Flux_219 + Flux_225 + Flux_226 + Flux_227 + Flux_230 + Flux_231 +
      Flux_232 + Flux_233 + Flux_234 + Flux_235 + Flux_236 + Flux_237 + Flux_238 + Flux_239 +
      Flux_240 + Flux_241 + Flux_242 + Flux_243 + Flux_244 + Flux_245 + Flux_256 +
      Flux_257) / V_fluid
    d/dt(fluid_C3b_meta) <- (Flux_5 - Flux_6 - Flux_7 + Flux_70 - Flux_107 + Flux_211) / V_fluid
    d/dt(fluid_C3a) <- (Flux_5 + Flux_70 + Flux_71 - Flux_108 + Flux_191 + Flux_211) / V_fluid
    d/dt(fluid_C3b) <- (Flux_6 - Flux_8 + Flux_12 - Flux_16 + Flux_77 + Flux_85 + Flux_91 +
      2 * Flux_98 - Flux_109 - Flux_168 - Flux_182 + Flux_204 + Flux_222 + Flux_234 + Flux_242 -
      Flux_251) / V_fluid
    d/dt(fluid_C3bBclose) <- (Flux_8 + Flux_78 - Flux_110 - Flux_165 - Flux_170 -
      Flux_184) / V_fluid
    d/dt(fluid_C3bBb) <- (Flux_10 - Flux_12 + Flux_79 - Flux_111 - Flux_169 - Flux_183 - Flux_225 -
      Flux_234 - Flux_242) / V_fluid
    d/dt(fluid_FH) <- (-Flux_14 - Flux_15 - Flux_16 + Flux_17 + Flux_18 + Flux_83 + Flux_84 -
      Flux_88 - Flux_89 - Flux_112 + Flux_156 - Flux_192 - Flux_193 + Flux_194 + Flux_195 -
      Flux_200 + Flux_217 - Flux_218 - Flux_225 - Flux_226 - Flux_227) / V_fluid
    d/dt(fluid_C3H2OH) <- (Flux_15 - Flux_17 - Flux_113 + Flux_227) / V_fluid
    d/dt(fluid_C3bH) <- (Flux_16 - Flux_18 - Flux_114 + Flux_163 + Flux_223 + Flux_225) / V_fluid
    d/dt(fluid_FI) <- (-Flux_115 + Flux_157) / V_fluid
    d/dt(fluid_iC3H2O) <- (Flux_17 - Flux_116 + Flux_252) / V_fluid
    d/dt(fluid_iC3b) <- (Flux_18 - Flux_117 + Flux_161 - Flux_174 - Flux_188 + Flux_253) / V_fluid
    d/dt(fluid_C5) <- (-Flux_86 - Flux_118 + Flux_149) / V_fluid
    d/dt(fluid_C5b) <- (Flux_86 - Flux_87 - Flux_119) / V_fluid
    d/dt(fluid_C5a) <- (Flux_86 - Flux_120) / V_fluid
    d/dt(fluid_C6) <- (-Flux_87 - Flux_121 + Flux_150) / V_fluid
    d/dt(fluid_C5b6) <- (-Flux_19 + Flux_87 - Flux_122) / V_fluid
    d/dt(fluid_C7) <- (-Flux_19 - Flux_123 + Flux_151) / V_fluid
    d/dt(fluid_C5b_7_meta) <- (Flux_19 - Flux_20 - Flux_21 - Flux_23 - Flux_124 - Flux_268 -
      Flux_269) / V_fluid
    d/dt(fluid_C5b_7) <- (Flux_21 - Flux_24 - Flux_125) / V_fluid
    d/dt(fluid_C8) <- (-Flux_22 - Flux_23 - Flux_24 - Flux_126 + Flux_152 - Flux_270 -
      Flux_271) / V_fluid
    d/dt(fluid_C5b_8) <- (Flux_23 + Flux_24 - Flux_25 - Flux_127 - Flux_300 - Flux_301) / V_fluid
    d/dt(fluid_Cn) <- (-Flux_128 + Flux_160 - Flux_268 - Flux_296 - Flux_298 - Flux_300 - Flux_302 -
      Flux_304 - Flux_306 - Flux_308 - Flux_310 - Flux_312 - Flux_314 - Flux_316 - Flux_318 -
      Flux_320 - Flux_322 - Flux_324 - Flux_326 - Flux_328 - Flux_330 - Flux_332 - Flux_334 -
      Flux_336 - Flux_338 - Flux_340 - Flux_342 - Flux_344 - Flux_346 - Flux_348 - Flux_350 -
      Flux_352 - Flux_354 - Flux_356 - Flux_358 - Flux_360 - Flux_362 - Flux_364 - Flux_366 -
      Flux_368 - Flux_370 - Flux_372 - Flux_374 - Flux_376 - Flux_378 - Flux_380 - Flux_382 -
      Flux_384 - Flux_386 - Flux_388 - Flux_390 - Flux_392 - Flux_394 - Flux_396 - Flux_398 -
      Flux_400 - Flux_402 - Flux_404 - Flux_406) / V_fluid
    d/dt(fluid_Vn) <- (-Flux_129 + Flux_159 - Flux_269 - Flux_297 - Flux_299 - Flux_301 - Flux_303 -
      Flux_305 - Flux_307 - Flux_309 - Flux_311 - Flux_313 - Flux_315 - Flux_317 - Flux_319 -
      Flux_321 - Flux_323 - Flux_325 - Flux_327 - Flux_329 - Flux_331 - Flux_333 - Flux_335 -
      Flux_337 - Flux_339 - Flux_341 - Flux_343 - Flux_345 - Flux_347 - Flux_349 - Flux_351 -
      Flux_353 - Flux_355 - Flux_357 - Flux_359 - Flux_361 - Flux_363 - Flux_365 - Flux_367 -
      Flux_369 - Flux_371 - Flux_373 - Flux_375 - Flux_377 - Flux_379 - Flux_381 - Flux_383 -
      Flux_385 - Flux_387 - Flux_389 - Flux_391 - Flux_393 - Flux_395 - Flux_397 - Flux_399 -
      Flux_401 - Flux_403 - Flux_405 - Flux_407) / V_fluid
    d/dt(fluid_C9) <- (-Flux_25 - Flux_26 - Flux_27 - Flux_28 - Flux_29 - Flux_30 - Flux_31 -
      Flux_32 - Flux_33 - Flux_34 - Flux_35 - Flux_36 - Flux_37 - Flux_38 - Flux_39 - Flux_40 -
      Flux_41 - Flux_42 - Flux_43 - Flux_44 - Flux_45 - Flux_46 - Flux_47 - Flux_48 - Flux_49 -
      Flux_50 - Flux_51 - Flux_52 - Flux_130 + Flux_153 - Flux_272 - Flux_273 - Flux_274 -
      Flux_275 - Flux_276 - Flux_277 - Flux_278 - Flux_279 - Flux_280 - Flux_281 - Flux_282 -
      Flux_283 - Flux_284 - Flux_285 - Flux_286 - Flux_287 - Flux_288 - Flux_289 - Flux_290 -
      Flux_291 - Flux_292 - Flux_293 - Flux_294 - Flux_295) / V_fluid
    d/dt(fluid_C5b_9_1) <- (Flux_25 - Flux_26 - Flux_131 - Flux_304 - Flux_305 + Flux_531) / V_fluid
    d/dt(fluid_C5b_9_2) <- (Flux_26 - Flux_27 - Flux_132 - Flux_306 - Flux_307 + Flux_530) / V_fluid
    d/dt(fluid_C5b_9_3) <- (Flux_27 - Flux_28 - Flux_133 - Flux_308 - Flux_309 + Flux_529) / V_fluid
    d/dt(fluid_C5b_9_4) <- (Flux_28 - Flux_29 - Flux_134 - Flux_310 - Flux_311 + Flux_528) / V_fluid
    d/dt(fluid_C5b_9_5) <- (Flux_29 - Flux_30 - Flux_135 - Flux_312 - Flux_313 + Flux_527) / V_fluid
    d/dt(fluid_C5b_9_6) <- (Flux_30 - Flux_31 - Flux_136 - Flux_314 - Flux_315 + Flux_526) / V_fluid
    d/dt(fluid_C5b_9_7) <- (Flux_31 - Flux_32 - Flux_137 - Flux_316 - Flux_317 + Flux_525) / V_fluid
    d/dt(fluid_C5b_9_8) <- (Flux_32 - Flux_33 - Flux_138 - Flux_318 - Flux_319 + Flux_524) / V_fluid
    d/dt(fluid_C5b_9_9) <- (Flux_33 - Flux_34 - Flux_139 - Flux_320 - Flux_321 + Flux_523) / V_fluid
    d/dt(fluid_C5b_9_10) <- (Flux_34 - Flux_35 - Flux_140 - Flux_322 - Flux_323 +
      Flux_522) / V_fluid
    d/dt(fluid_C5b_9_11) <- (Flux_35 - Flux_36 - Flux_141 - Flux_324 - Flux_325 +
      Flux_521) / V_fluid
    d/dt(fluid_C5b_9_12) <- (Flux_36 - Flux_142 - Flux_326 - Flux_327 + Flux_520) / V_fluid
    d/dt(fluid_C3bC3b) <- (Flux_80 - Flux_98 - Flux_143 - Flux_171 - Flux_185 + Flux_236 +
      Flux_244 + Flux_256) / V_fluid
    d/dt(fluid_C3bBC3b) <- (Flux_81 - Flux_144 - Flux_172 - Flux_186) / V_fluid
    d/dt(fluid_C3bBbC3b) <- (Flux_82 - Flux_145 - Flux_173 - Flux_187 - Flux_236 - Flux_244 -
      Flux_256) / V_fluid
    d/dt(fluid_FPn) <- (-Flux_92 - Flux_93 - Flux_94 - Flux_95 - Flux_96 - Flux_97 - Flux_146 +
      Flux_158 - Flux_167 - (1/3) * Flux_168 - (1/3) * Flux_169 - (1/3) * Flux_170 -
      (1/3) * Flux_171 - (1/3) * Flux_172 - (1/3) * Flux_173 - (1/3) * Flux_174) / V_fluid
    d/dt(fluid_iC3biC3b) <- (-Flux_147 + Flux_162 + Flux_224) / V_fluid
    d/dt(fluid_C3bBopen) <- (-Flux_10 + Flux_165 - Flux_166) / V_fluid
    d/dt(fluid_C3bP) <- (Flux_168 - Flux_216 - Flux_218 + Flux_219 - Flux_221 + Flux_222 +
      Flux_235 + Flux_243 - Flux_255) / V_fluid
    d/dt(fluid_C3bBPclose) <- (Flux_170 - Flux_206 - Flux_215 + Flux_221) / V_fluid
    d/dt(fluid_C3bBPopen) <- (-Flux_205 + Flux_206 - Flux_220) / V_fluid
    d/dt(fluid_C3bBbP) <- (Flux_169 - Flux_214 - Flux_219 + Flux_220 - Flux_226 + Flux_228 -
      Flux_235 - Flux_243) / V_fluid
    d/dt(fluid_C3bC3bP) <- (Flux_171 - Flux_210 - Flux_222 + Flux_237 + Flux_245 +
      Flux_257) / V_fluid
    d/dt(fluid_C3bBC3bP) <- (Flux_172 - Flux_209 + Flux_258) / V_fluid
    d/dt(fluid_C3bBbC3bP) <- (Flux_173 - Flux_208 + Flux_229 - Flux_237 - Flux_245 -
      Flux_257) / V_fluid
    d/dt(fluid_C3bPH) <- (-Flux_213 - Flux_217 + Flux_218 + Flux_226) / V_fluid
    d/dt(fluid_iC3bP) <- (Flux_174 - Flux_212 + Flux_217 + Flux_254) / V_fluid
    d/dt(fluid_CR1) <- (-Flux_250 - Flux_251 + Flux_252 + Flux_253 + Flux_254 - Flux_255) / V_fluid
    d/dt(fluid_C3b_CR1) <- (Flux_251 - Flux_253) / V_fluid
    d/dt(fluid_C3H2O_CR1) <- (Flux_250 - Flux_252) / V_fluid
    d/dt(fluid_C3bP_CR1) <- (-Flux_254 + Flux_255) / V_fluid
    d/dt(fluid_C3c) <- (Flux_261 + Flux_262 - Flux_267) / V_fluid
    d/dt(fluid_C3dg) <- (Flux_263 - Flux_264) / V_fluid
    d/dt(fluid_C3dg_P) <- (Flux_265 - Flux_266) / V_fluid
    d/dt(fluid_C5b_7_Cn_bound) <- (Flux_268 - Flux_270 - Flux_408) / V_fluid
    d/dt(fluid_C5b_7_Vn_bound) <- (Flux_269 - Flux_271 - Flux_409) / V_fluid
    d/dt(fluid_C5b_8_Cn_bound) <- (Flux_270 - Flux_272 - Flux_296 - Flux_297 - Flux_410) / V_fluid
    d/dt(fluid_C5b_8_Vn_bound) <- (Flux_271 - Flux_273 - Flux_298 - Flux_299 - Flux_411) / V_fluid
    d/dt(fluid_C5b_9_1_Cn_bound) <- (Flux_272 - Flux_274 - Flux_328 - Flux_329 - Flux_412) / V_fluid
    d/dt(fluid_C5b_9_1_Vn_bound) <- (Flux_273 - Flux_275 - Flux_330 - Flux_331 - Flux_413) / V_fluid
    d/dt(fluid_C5b_9_2_Cn_bound) <- (Flux_274 - Flux_276 - Flux_332 - Flux_333 - Flux_414) / V_fluid
    d/dt(fluid_C5b_9_2_Vn_bound) <- (Flux_275 - Flux_277 - Flux_334 - Flux_335 - Flux_415) / V_fluid
    d/dt(fluid_C5b_9_3_Cn_bound) <- (Flux_276 - Flux_278 - Flux_336 - Flux_337 - Flux_416) / V_fluid
    d/dt(fluid_C5b_9_3_Vn_bound) <- (Flux_277 - Flux_279 - Flux_338 - Flux_339 - Flux_417) / V_fluid
    d/dt(fluid_C5b_9_4_Cn_bound) <- (Flux_278 - Flux_280 - Flux_340 - Flux_341 - Flux_418) / V_fluid
    d/dt(fluid_C5b_9_4_Vn_bound) <- (Flux_279 - Flux_281 - Flux_342 - Flux_343 - Flux_419) / V_fluid
    d/dt(fluid_C5b_9_5_Cn_bound) <- (Flux_280 - Flux_282 - Flux_344 - Flux_345 - Flux_420) / V_fluid
    d/dt(fluid_C5b_9_5_Vn_bound) <- (Flux_281 - Flux_283 - Flux_346 - Flux_347 - Flux_421) / V_fluid
    d/dt(fluid_C5b_9_6_Cn_bound) <- (Flux_282 - Flux_284 - Flux_348 - Flux_349 - Flux_422) / V_fluid
    d/dt(fluid_C5b_9_6_Vn_bound) <- (Flux_283 - Flux_285 - Flux_350 - Flux_351 - Flux_423) / V_fluid
    d/dt(fluid_C5b_9_7_Cn_bound) <- (Flux_284 - Flux_286 - Flux_352 - Flux_353 - Flux_424) / V_fluid
    d/dt(fluid_C5b_9_7_Vn_bound) <- (Flux_285 - Flux_287 - Flux_354 - Flux_355 - Flux_425) / V_fluid
    d/dt(fluid_C5b_9_8_Cn_bound) <- (Flux_286 - Flux_288 - Flux_356 - Flux_357 - Flux_426) / V_fluid
    d/dt(fluid_C5b_9_8_Vn_bound) <- (Flux_287 - Flux_289 - Flux_358 - Flux_359 - Flux_427) / V_fluid
    d/dt(fluid_C5b_9_9_Cn_bound) <- (Flux_288 - Flux_290 - Flux_360 - Flux_361 - Flux_428) / V_fluid
    d/dt(fluid_C5b_9_9_Vn_bound) <- (Flux_289 - Flux_291 - Flux_362 - Flux_363 - Flux_429) / V_fluid
    d/dt(fluid_C5b_9_10_Cn_bound) <- (Flux_290 - Flux_292 - Flux_364 - Flux_365 - Flux_430) / V_fluid
    d/dt(fluid_C5b_9_10_Vn_bound) <- (Flux_291 - Flux_293 - Flux_366 - Flux_367 - Flux_431) / V_fluid
    d/dt(fluid_C5b_9_11_Cn_bound) <- (Flux_292 - Flux_294 - Flux_368 - Flux_369 - Flux_432) / V_fluid
    d/dt(fluid_C5b_9_11_Vn_bound) <- (Flux_293 - Flux_295 - Flux_370 - Flux_371 - Flux_433) / V_fluid
    d/dt(fluid_C5b_9_12_Cn_bound) <- (Flux_294 - Flux_372 - Flux_373 - Flux_434) / V_fluid
    d/dt(fluid_C5b_9_12_Vn_bound) <- (Flux_295 - Flux_374 - Flux_375 - Flux_435) / V_fluid
    d/dt(fluid_C5b_8_Cn_Cn_bound) <- (Flux_296 - Flux_436) / V_fluid
    d/dt(fluid_C5b_8_Cn_Vn_bound) <- (Flux_297 - Flux_437) / V_fluid
    d/dt(fluid_C5b_8_Vn_Cn_bound) <- (Flux_298 - Flux_438) / V_fluid
    d/dt(fluid_C5b_8_Vn_Vn_bound) <- (Flux_299 - Flux_439) / V_fluid
    d/dt(fluid_C5b_8_Cn) <- (Flux_300 - Flux_440 + Flux_514) / V_fluid
    d/dt(fluid_C5b_8_Vn) <- (Flux_301 - Flux_441 + Flux_516) / V_fluid
    d/dt(fluid_C5b_9_1_Cn) <- (Flux_304 - Flux_442 + Flux_563) / V_fluid
    d/dt(fluid_C5b_9_1_Vn) <- (Flux_305 - Flux_443 + Flux_560) / V_fluid
    d/dt(fluid_C5b_9_2_Cn) <- (Flux_306 - Flux_444 + Flux_562) / V_fluid
    d/dt(fluid_C5b_9_2_Vn) <- (Flux_307 - Flux_445 + Flux_561) / V_fluid
    d/dt(fluid_C5b_9_3_Cn) <- (Flux_308 - Flux_446 + Flux_559) / V_fluid
    d/dt(fluid_C5b_9_3_Vn) <- (Flux_309 - Flux_447 + Flux_558) / V_fluid
    d/dt(fluid_C5b_9_4_Cn) <- (Flux_310 - Flux_448 + Flux_557) / V_fluid
    d/dt(fluid_C5b_9_4_Vn) <- (Flux_311 - Flux_449 + Flux_556) / V_fluid
    d/dt(fluid_C5b_9_5_Cn) <- (Flux_312 - Flux_450 + Flux_555) / V_fluid
    d/dt(fluid_C5b_9_5_Vn) <- (Flux_313 - Flux_451 + Flux_554) / V_fluid
    d/dt(fluid_C5b_9_6_Cn) <- (Flux_314 - Flux_452 + Flux_553) / V_fluid
    d/dt(fluid_C5b_9_6_Vn) <- (Flux_315 - Flux_453 + Flux_552) / V_fluid
    d/dt(fluid_C5b_9_7_Cn) <- (Flux_316 - Flux_454 + Flux_551) / V_fluid
    d/dt(fluid_C5b_9_7_Vn) <- (Flux_317 - Flux_455 + Flux_550) / V_fluid
    d/dt(fluid_C5b_9_8_Cn) <- (Flux_318 - Flux_456 + Flux_549) / V_fluid
    d/dt(fluid_C5b_9_8_Vn) <- (Flux_319 - Flux_457 + Flux_548) / V_fluid
    d/dt(fluid_C5b_9_9_Cn) <- (Flux_320 - Flux_458 + Flux_547) / V_fluid
    d/dt(fluid_C5b_9_9_Vn) <- (Flux_321 - Flux_459 + Flux_546) / V_fluid
    d/dt(fluid_C5b_9_10_Cn) <- (Flux_322 - Flux_460 + Flux_545) / V_fluid
    d/dt(fluid_C5b_9_10_Vn) <- (Flux_323 - Flux_461 + Flux_544) / V_fluid
    d/dt(fluid_C5b_9_11_Cn) <- (Flux_324 - Flux_462 + Flux_543) / V_fluid
    d/dt(fluid_C5b_9_11_Vn) <- (Flux_325 - Flux_463 + Flux_542) / V_fluid
    d/dt(fluid_C5b_9_12_Cn) <- (Flux_326 - Flux_464 + Flux_541) / V_fluid
    d/dt(fluid_C5b_9_12_Vn) <- (Flux_327 - Flux_465 + Flux_540) / V_fluid
    d/dt(fluid_C5b_9_1_Cn_Cn_bound) <- (Flux_328 - Flux_466) / V_fluid
    d/dt(fluid_C5b_9_1_Cn_Vn_bound) <- (Flux_329 - Flux_467) / V_fluid
    d/dt(fluid_C5b_9_1_Vn_Cn_bound) <- (Flux_330 - Flux_468) / V_fluid
    d/dt(fluid_C5b_9_1_Vn_Vn_bound) <- (Flux_331 - Flux_469) / V_fluid
    d/dt(fluid_C5b_9_2_Cn_Cn_bound) <- (Flux_332 - Flux_470) / V_fluid
    d/dt(fluid_C5b_9_2_Cn_Vn_bound) <- (Flux_333 - Flux_471) / V_fluid
    d/dt(fluid_C5b_9_2_Vn_Cn_bound) <- (Flux_334 - Flux_472) / V_fluid
    d/dt(fluid_C5b_9_2_Vn_Vn_bound) <- (Flux_335 - Flux_473) / V_fluid
    d/dt(fluid_C5b_9_3_Cn_Cn_bound) <- (Flux_336 - Flux_474) / V_fluid
    d/dt(fluid_C5b_9_3_Cn_Vn_bound) <- (Flux_337 - Flux_475) / V_fluid
    d/dt(fluid_C5b_9_3_Vn_Cn_bound) <- (Flux_338 - Flux_476) / V_fluid
    d/dt(fluid_C5b_9_3_Vn_Vn_bound) <- (Flux_339 - Flux_477) / V_fluid
    d/dt(fluid_C5b_9_4_Cn_Cn_bound) <- (Flux_340 - Flux_478) / V_fluid
    d/dt(fluid_C5b_9_4_Cn_Vn_bound) <- (Flux_341 - Flux_479) / V_fluid
    d/dt(fluid_C5b_9_4_Vn_Cn_bound) <- (Flux_342 - Flux_480) / V_fluid
    d/dt(fluid_C5b_9_4_Vn_Vn_bound) <- (Flux_343 - Flux_481) / V_fluid
    d/dt(fluid_C5b_9_5_Cn_Cn_bound) <- (Flux_344 - Flux_482) / V_fluid
    d/dt(fluid_C5b_9_5_Cn_Vn_bound) <- (Flux_345 - Flux_483) / V_fluid
    d/dt(fluid_C5b_9_5_Vn_Cn_bound) <- (Flux_346 - Flux_484) / V_fluid
    d/dt(fluid_C5b_9_5_Vn_Vn_bound) <- (Flux_347 - Flux_485) / V_fluid
    d/dt(fluid_C5b_9_6_Cn_Cn_bound) <- (Flux_348 - Flux_486) / V_fluid
    d/dt(fluid_C5b_9_6_Cn_Vn_bound) <- (Flux_349 - Flux_487) / V_fluid
    d/dt(fluid_C5b_9_6_Vn_Cn_bound) <- (Flux_350 - Flux_488) / V_fluid
    d/dt(fluid_C5b_9_6_Vn_Vn_bound) <- (Flux_351 - Flux_489) / V_fluid
    d/dt(fluid_C5b_9_7_Cn_Cn_bound) <- (Flux_352 - Flux_490) / V_fluid
    d/dt(fluid_C5b_9_7_Cn_Vn_bound) <- (Flux_353 - Flux_491) / V_fluid
    d/dt(fluid_C5b_9_7_Vn_Cn_bound) <- (Flux_354 - Flux_492) / V_fluid
    d/dt(fluid_C5b_9_7_Vn_Vn_bound) <- (Flux_355 - Flux_493) / V_fluid
    d/dt(fluid_C5b_9_8_Cn_Cn_bound) <- (Flux_356 - Flux_494) / V_fluid
    d/dt(fluid_C5b_9_8_Cn_Vn_bound) <- (Flux_357 - Flux_495) / V_fluid
    d/dt(fluid_C5b_9_8_Vn_Cn_bound) <- (Flux_358 - Flux_496) / V_fluid
    d/dt(fluid_C5b_9_8_Vn_Vn_bound) <- (Flux_359 - Flux_497) / V_fluid
    d/dt(fluid_C5b_9_9_Cn_Cn_bound) <- (Flux_360 - Flux_498) / V_fluid
    d/dt(fluid_C5b_9_9_Cn_Vn_bound) <- (Flux_361 - Flux_499) / V_fluid
    d/dt(fluid_C5b_9_9_Vn_Cn_bound) <- (Flux_362 - Flux_500) / V_fluid
    d/dt(fluid_C5b_9_9_Vn_Vn_bound) <- (Flux_363 - Flux_501) / V_fluid
    d/dt(fluid_C5b_9_10_Cn_Cn_bound) <- (Flux_364 - Flux_502) / V_fluid
    d/dt(fluid_C5b_9_10_Cn_Vn_bound) <- (Flux_365 - Flux_503) / V_fluid
    d/dt(fluid_C5b_9_10_Vn_Cn_bound) <- (Flux_366 - Flux_504) / V_fluid
    d/dt(fluid_C5b_9_10_Vn_Vn_bound) <- (Flux_367 - Flux_505) / V_fluid
    d/dt(fluid_C5b_9_11_Cn_Cn_bound) <- (Flux_368 - Flux_506) / V_fluid
    d/dt(fluid_C5b_9_11_Cn_Vn_bound) <- (Flux_369 - Flux_507) / V_fluid
    d/dt(fluid_C5b_9_11_Vn_Cn_bound) <- (Flux_370 - Flux_508) / V_fluid
    d/dt(fluid_C5b_9_11_Vn_Vn_bound) <- (Flux_371 - Flux_509) / V_fluid
    d/dt(fluid_C5b_9_12_Cn_Cn_bound) <- (Flux_372 - Flux_510) / V_fluid
    d/dt(fluid_C5b_9_12_Cn_Vn_bound) <- (Flux_373 - Flux_511) / V_fluid
    d/dt(fluid_C5b_9_12_Vn_Cn_bound) <- (Flux_374 - Flux_512) / V_fluid
    d/dt(fluid_C5b_9_12_Vn_Vn_bound) <- (Flux_375 - Flux_513) / V_fluid
    d/dt(fluid_C5b_9_16) <- (Flux_515) / V_fluid
    d/dt(fluid_C5b_9_15) <- (Flux_517) / V_fluid
    d/dt(fluid_C5b_9_14) <- (Flux_518) / V_fluid
    d/dt(fluid_C5b_9_13) <- (Flux_519) / V_fluid
    d/dt(fluid_C5b_9_16_Vn) <- (Flux_532) / V_fluid
    d/dt(fluid_C5b_9_16_Cn) <- (Flux_533) / V_fluid
    d/dt(fluid_C5b_9_15_Vn) <- (Flux_534) / V_fluid
    d/dt(fluid_C5b_9_15_Cn) <- (Flux_535) / V_fluid
    d/dt(fluid_C5b_9_14_Vn) <- (Flux_536) / V_fluid
    d/dt(fluid_C5b_9_14_Cn) <- (Flux_537) / V_fluid
    d/dt(fluid_C5b_9_13_Vn) <- (Flux_538) / V_fluid
    d/dt(fluid_C5b_9_13_Cn) <- (Flux_539) / V_fluid

    # 6. Derived outputs and repeated assignments (Supplement 1 Rules; MAT sbiorepeated)
    surface_MAC <- surface_C5b_9_1 + surface_C5b_9_2 + surface_C5b_9_3 + surface_C5b_9_4 +
      surface_C5b_9_5 + surface_C5b_9_6 + surface_C5b_9_7 + surface_C5b_9_8 + surface_C5b_9_9 +
      surface_C5b_9_10 + surface_C5b_9_11 + surface_C5b_9_12 + surface_C5b_9_13 + surface_C5b_9_14 +
      surface_C5b_9_15 + surface_C5b_9_16 + surface_C5b_9_1_Cn + surface_C5b_9_1_Vn +
      surface_C5b_9_2_Cn + surface_C5b_9_2_Vn + surface_C5b_9_3_Cn + surface_C5b_9_3_Vn +
      surface_C5b_9_4_Cn + surface_C5b_9_4_Vn + surface_C5b_9_5_Cn + surface_C5b_9_5_Vn +
      surface_C5b_9_6_Cn + surface_C5b_9_6_Vn + surface_C5b_9_7_Cn + surface_C5b_9_7_Vn +
      surface_C5b_9_8_Cn + surface_C5b_9_8_Vn + surface_C5b_9_9_Cn + surface_C5b_9_9_Vn +
      surface_C5b_9_10_Cn + surface_C5b_9_10_Vn + surface_C5b_9_11_Cn + surface_C5b_9_11_Vn +
      surface_C5b_9_12_Cn + surface_C5b_9_12_Vn + surface_C5b_9_13_Cn + surface_C5b_9_13_Vn +
      surface_C5b_9_14_Cn + surface_C5b_9_14_Vn + surface_C5b_9_15_Cn + surface_C5b_9_15_Vn +
      surface_C5b_9_16_Cn + surface_C5b_9_16_Vn
    Lysis <- 100*(surface_MAC / surface_Cells) / (K_m_lysis + surface_MAC / surface_Cells)
    surface_C3bB_total <- surface_C3bBopen + surface_C3bBclose
    fluid_C3bB_total <- fluid_C3bBopen + fluid_C3bBclose
    surface_C3bBP_total <- surface_C3bBPopen + surface_C3bBPclose
    fluid_MAC <- fluid_C5b_9_1 + fluid_C5b_9_2 + fluid_C5b_9_3 + fluid_C5b_9_4 + fluid_C5b_9_5 +
      fluid_C5b_9_6 + fluid_C5b_9_7 + fluid_C5b_9_8 + fluid_C5b_9_9 + fluid_C5b_9_10 +
      fluid_C5b_9_11 + fluid_C5b_9_12 + fluid_C5b_9_1_Cn_bound + fluid_C5b_9_1_Vn_bound +
      fluid_C5b_9_2_Cn_bound + fluid_C5b_9_2_Vn_bound + fluid_C5b_9_3_Cn_bound + fluid_C5b_9_3_Vn_bound +
      fluid_C5b_9_4_Cn_bound + fluid_C5b_9_4_Vn_bound + fluid_C5b_9_5_Cn_bound + fluid_C5b_9_5_Vn_bound +
      fluid_C5b_9_6_Cn_bound + fluid_C5b_9_6_Vn_bound + fluid_C5b_9_7_Cn_bound + fluid_C5b_9_7_Vn_bound +
      fluid_C5b_9_8_Cn_bound + fluid_C5b_9_8_Vn_bound + fluid_C5b_9_9_Cn_bound + fluid_C5b_9_9_Vn_bound +
      fluid_C5b_9_10_Cn_bound + fluid_C5b_9_10_Vn_bound + fluid_C5b_9_11_Cn_bound +
      fluid_C5b_9_11_Vn_bound + fluid_C5b_9_12_Cn_bound + fluid_C5b_9_12_Vn_bound + fluid_C5b_9_1_Cn +
      fluid_C5b_9_1_Vn + fluid_C5b_9_2_Cn + fluid_C5b_9_2_Vn + fluid_C5b_9_3_Cn + fluid_C5b_9_3_Vn +
      fluid_C5b_9_4_Cn + fluid_C5b_9_4_Vn + fluid_C5b_9_5_Cn + fluid_C5b_9_5_Vn + fluid_C5b_9_6_Cn +
      fluid_C5b_9_6_Vn + fluid_C5b_9_7_Cn + fluid_C5b_9_7_Vn + fluid_C5b_9_8_Cn + fluid_C5b_9_8_Vn +
      fluid_C5b_9_9_Cn + fluid_C5b_9_9_Vn + fluid_C5b_9_10_Cn + fluid_C5b_9_10_Vn +
      fluid_C5b_9_11_Cn + fluid_C5b_9_11_Vn + fluid_C5b_9_12_Cn + fluid_C5b_9_12_Vn +
      fluid_C5b_9_1_Cn_Cn_bound + fluid_C5b_9_1_Cn_Vn_bound + fluid_C5b_9_1_Vn_Cn_bound +
      fluid_C5b_9_1_Vn_Vn_bound + fluid_C5b_9_2_Cn_Cn_bound + fluid_C5b_9_2_Cn_Vn_bound +
      fluid_C5b_9_2_Vn_Cn_bound + fluid_C5b_9_2_Vn_Vn_bound + fluid_C5b_9_3_Cn_Cn_bound +
      fluid_C5b_9_3_Cn_Vn_bound + fluid_C5b_9_3_Vn_Cn_bound + fluid_C5b_9_3_Vn_Vn_bound +
      fluid_C5b_9_4_Cn_Cn_bound + fluid_C5b_9_4_Cn_Vn_bound + fluid_C5b_9_4_Vn_Cn_bound +
      fluid_C5b_9_4_Vn_Vn_bound + fluid_C5b_9_5_Cn_Cn_bound + fluid_C5b_9_5_Cn_Vn_bound +
      fluid_C5b_9_5_Vn_Cn_bound + fluid_C5b_9_5_Vn_Vn_bound + fluid_C5b_9_6_Cn_Cn_bound +
      fluid_C5b_9_6_Cn_Vn_bound + fluid_C5b_9_6_Vn_Cn_bound + fluid_C5b_9_6_Vn_Vn_bound +
      fluid_C5b_9_7_Cn_Cn_bound + fluid_C5b_9_7_Cn_Vn_bound + fluid_C5b_9_7_Vn_Cn_bound +
      fluid_C5b_9_7_Vn_Vn_bound + fluid_C5b_9_8_Cn_Cn_bound + fluid_C5b_9_8_Cn_Vn_bound +
      fluid_C5b_9_8_Vn_Cn_bound + fluid_C5b_9_8_Vn_Vn_bound + fluid_C5b_9_9_Cn_Cn_bound +
      fluid_C5b_9_9_Cn_Vn_bound + fluid_C5b_9_9_Vn_Cn_bound + fluid_C5b_9_9_Vn_Vn_bound +
      fluid_C5b_9_10_Cn_Cn_bound + fluid_C5b_9_10_Cn_Vn_bound + fluid_C5b_9_10_Vn_Cn_bound +
      fluid_C5b_9_10_Vn_Vn_bound + fluid_C5b_9_11_Cn_Cn_bound + fluid_C5b_9_11_Cn_Vn_bound +
      fluid_C5b_9_11_Vn_Cn_bound + fluid_C5b_9_11_Vn_Vn_bound + fluid_C5b_9_12_Cn_Cn_bound +
      fluid_C5b_9_12_Cn_Vn_bound + fluid_C5b_9_12_Vn_Cn_bound + fluid_C5b_9_12_Vn_Vn_bound +
      fluid_C5b_9_16 + fluid_C5b_9_15 + fluid_C5b_9_14 + fluid_C5b_9_13 + fluid_C5b_9_16_Vn +
      fluid_C5b_9_16_Cn + fluid_C5b_9_15_Vn + fluid_C5b_9_15_Cn + fluid_C5b_9_14_Vn +
      fluid_C5b_9_14_Cn + fluid_C5b_9_13_Vn + fluid_C5b_9_13_Cn
    C3bBb_total <- fluid_C3bBb + surface_C3bBb
    C3bBbP_total <- fluid_C3bBbP + surface_C3bBbP
    C3bBb_C3bBbP_total <- C3bBbP_total + C3bBb_total
    C3bBopen_total <- fluid_C3bBopen + surface_C3bBopen
    C3bBPopen_total <- fluid_C3bBPopen + surface_C3bBPopen
    C3bBopen_C3bBPopen_total <- C3bBopen_total + C3bBPopen_total
    C3bBclose_total <- fluid_C3bBclose + surface_C3bBclose
    C3bBPclose_total <- fluid_C3bBPclose + surface_C3bBPclose
    C3bBclose_C3bBPclose_total <- C3bBclose_total + C3bBPclose_total
    C3bB_total <- C3bBclose_C3bBPclose_total + C3bBopen_C3bBPopen_total
    C3b_total <- fluid_C3b + surface_C3b + fluid_C3bP + surface_C3bP
    C3bmeta_total <- fluid_C3b_meta + surface_C3b_meta
    C3bBbC3b_total <- fluid_C3bBbC3b + fluid_C3bBbC3bP + surface_C3bBbC3b + surface_C3bBbC3bP
    Surf_C3bBb_total <- surface_C3bBb + surface_C3bBbP
    Fluid_C3bBb_total <- fluid_C3bBb + fluid_C3bBbP
    Surf_iC3b_perRBC_total <- (surface_iC3b + surface_iC3bP) / surface_Cells
    fluid_MAC_Cn <- fluid_C5b_9_1_Cn_bound + fluid_C5b_9_2_Cn_bound + fluid_C5b_9_3_Cn_bound +
      fluid_C5b_9_4_Cn_bound + fluid_C5b_9_5_Cn_bound + fluid_C5b_9_6_Cn_bound + fluid_C5b_9_7_Cn_bound +
      fluid_C5b_9_8_Cn_bound + fluid_C5b_9_9_Cn_bound + fluid_C5b_9_10_Cn_bound + fluid_C5b_9_11_Cn_bound +
      fluid_C5b_9_12_Cn_bound + fluid_C5b_9_1_Cn + fluid_C5b_9_2_Cn + fluid_C5b_9_3_Cn +
      fluid_C5b_9_4_Cn + fluid_C5b_9_5_Cn + fluid_C5b_9_6_Cn + fluid_C5b_9_7_Cn + fluid_C5b_9_8_Cn +
      fluid_C5b_9_9_Cn + fluid_C5b_9_10_Cn + fluid_C5b_9_11_Cn + fluid_C5b_9_12_Cn +
      2*fluid_C5b_9_1_Cn_Cn_bound + fluid_C5b_9_1_Cn_Vn_bound + fluid_C5b_9_1_Vn_Cn_bound +
      2*fluid_C5b_9_2_Cn_Cn_bound + fluid_C5b_9_2_Cn_Vn_bound + fluid_C5b_9_2_Vn_Cn_bound +
      2*fluid_C5b_9_3_Cn_Cn_bound + fluid_C5b_9_3_Cn_Vn_bound + fluid_C5b_9_3_Vn_Cn_bound +
      2*fluid_C5b_9_4_Cn_Cn_bound + fluid_C5b_9_4_Cn_Vn_bound + fluid_C5b_9_4_Vn_Cn_bound +
      2*fluid_C5b_9_5_Cn_Cn_bound + fluid_C5b_9_5_Cn_Vn_bound + fluid_C5b_9_5_Vn_Cn_bound +
      2*fluid_C5b_9_6_Cn_Cn_bound + fluid_C5b_9_6_Cn_Vn_bound + fluid_C5b_9_6_Vn_Cn_bound +
      2*fluid_C5b_9_7_Cn_Cn_bound + fluid_C5b_9_7_Cn_Vn_bound + fluid_C5b_9_7_Vn_Cn_bound +
      2*fluid_C5b_9_8_Cn_Cn_bound + fluid_C5b_9_8_Cn_Vn_bound + fluid_C5b_9_8_Vn_Cn_bound +
      2*fluid_C5b_9_9_Cn_Cn_bound + fluid_C5b_9_9_Cn_Vn_bound + fluid_C5b_9_9_Vn_Cn_bound +
      2*fluid_C5b_9_10_Cn_Cn_bound + fluid_C5b_9_10_Cn_Vn_bound + fluid_C5b_9_10_Vn_Cn_bound +
      2*fluid_C5b_9_11_Cn_Cn_bound + fluid_C5b_9_11_Cn_Vn_bound + fluid_C5b_9_11_Vn_Cn_bound +
      2*fluid_C5b_9_12_Cn_Cn_bound + fluid_C5b_9_12_Cn_Vn_bound + fluid_C5b_9_12_Vn_Cn_bound +
      fluid_C5b_9_16_Cn + fluid_C5b_9_15_Cn + fluid_C5b_9_14_Cn + fluid_C5b_9_13_Cn
    fluid_MAC_Vn <- fluid_C5b_9_1_Vn_bound + fluid_C5b_9_2_Vn_bound + fluid_C5b_9_3_Vn_bound +
      fluid_C5b_9_4_Vn_bound + fluid_C5b_9_5_Vn_bound + fluid_C5b_9_6_Vn_bound + fluid_C5b_9_7_Vn_bound +
      fluid_C5b_9_8_Vn_bound + fluid_C5b_9_9_Vn_bound + fluid_C5b_9_10_Vn_bound + fluid_C5b_9_11_Vn_bound +
      fluid_C5b_9_12_Vn_bound + fluid_C5b_9_1_Vn + fluid_C5b_9_2_Vn + fluid_C5b_9_3_Vn +
      fluid_C5b_9_4_Vn + fluid_C5b_9_5_Vn + fluid_C5b_9_6_Vn + fluid_C5b_9_7_Vn + fluid_C5b_9_8_Vn +
      fluid_C5b_9_9_Vn + fluid_C5b_9_10_Vn + fluid_C5b_9_11_Vn + fluid_C5b_9_12_Vn +
      fluid_C5b_9_1_Cn_Vn_bound + fluid_C5b_9_1_Vn_Cn_bound + 2*fluid_C5b_9_1_Vn_Vn_bound +
      fluid_C5b_9_2_Cn_Vn_bound + fluid_C5b_9_2_Vn_Cn_bound + 2*fluid_C5b_9_2_Vn_Vn_bound +
      fluid_C5b_9_3_Cn_Vn_bound + fluid_C5b_9_3_Vn_Cn_bound + 2*fluid_C5b_9_3_Vn_Vn_bound +
      fluid_C5b_9_4_Cn_Vn_bound + fluid_C5b_9_4_Vn_Cn_bound + 2*fluid_C5b_9_4_Vn_Vn_bound +
      fluid_C5b_9_5_Cn_Vn_bound + fluid_C5b_9_5_Vn_Cn_bound + 2*fluid_C5b_9_5_Vn_Vn_bound +
      fluid_C5b_9_6_Cn_Vn_bound + fluid_C5b_9_6_Vn_Cn_bound + 2*fluid_C5b_9_6_Vn_Vn_bound +
      fluid_C5b_9_7_Cn_Vn_bound + fluid_C5b_9_7_Vn_Cn_bound + 2*fluid_C5b_9_7_Vn_Vn_bound +
      fluid_C5b_9_8_Cn_Vn_bound + fluid_C5b_9_8_Vn_Cn_bound + 2*fluid_C5b_9_8_Vn_Vn_bound +
      fluid_C5b_9_9_Cn_Vn_bound + fluid_C5b_9_9_Vn_Cn_bound + 2*fluid_C5b_9_9_Vn_Vn_bound +
      fluid_C5b_9_10_Cn_Vn_bound + fluid_C5b_9_10_Vn_Cn_bound + 2*fluid_C5b_9_10_Vn_Vn_bound +
      fluid_C5b_9_11_Cn_Vn_bound + fluid_C5b_9_11_Vn_Cn_bound + 2*fluid_C5b_9_11_Vn_Vn_bound +
      fluid_C5b_9_12_Cn_Vn_bound + fluid_C5b_9_12_Vn_Cn_bound + 2*fluid_C5b_9_12_Vn_Vn_bound +
      fluid_C5b_9_16_Vn + fluid_C5b_9_15_Vn + fluid_C5b_9_14_Vn + fluid_C5b_9_13_Vn
    surface_MAC_Cn <- surface_C5b_9_1_Cn + surface_C5b_9_2_Cn + surface_C5b_9_3_Cn +
      surface_C5b_9_4_Cn + surface_C5b_9_5_Cn + surface_C5b_9_6_Cn + surface_C5b_9_7_Cn +
      surface_C5b_9_8_Cn + surface_C5b_9_9_Cn + surface_C5b_9_10_Cn + surface_C5b_9_11_Cn +
      surface_C5b_9_12_Cn + surface_C5b_9_13_Cn + surface_C5b_9_14_Cn + surface_C5b_9_15_Cn +
      surface_C5b_9_16_Cn
    surface_MAC_Vn <- surface_C5b_9_1_Vn + surface_C5b_9_2_Vn + surface_C5b_9_3_Vn +
      surface_C5b_9_4_Vn + surface_C5b_9_5_Vn + surface_C5b_9_6_Vn + surface_C5b_9_7_Vn +
      surface_C5b_9_8_Vn + surface_C5b_9_9_Vn + surface_C5b_9_10_Vn + surface_C5b_9_11_Vn +
      surface_C5b_9_12_Vn + surface_C5b_9_13_Vn + surface_C5b_9_14_Vn + surface_C5b_9_15_Vn +
      surface_C5b_9_16_Vn
    fluid_MAC_Cn_ratio <- ifelse(fluid_MAC > 0, fluid_MAC_Cn / fluid_MAC, 0)
    fluid_MAC_Vn_ratio <- ifelse(fluid_MAC > 0, fluid_MAC_Vn / fluid_MAC, 0)
    surface_MAC_Cn_ratio <- ifelse(surface_MAC > 0, surface_MAC_Cn / surface_MAC, 0)
    surface_MAC_Vn_ratio <- ifelse(surface_MAC > 0, surface_MAC_Vn / surface_MAC, 0)
    MAC_Cn_ratio_total <- ifelse((surface_MAC + fluid_MAC) > 0, (surface_MAC_Cn + fluid_MAC_Cn) / (surface_MAC + fluid_MAC), 0)
    MAC_Vn_ratio_total <- ifelse((surface_MAC + fluid_MAC) > 0, (surface_MAC_Vn + fluid_MAC_Vn) / (surface_MAC + fluid_MAC), 0)
  })
}
