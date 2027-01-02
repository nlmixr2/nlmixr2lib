Schirm_2014_erythropoiesis_granulopoiesis_qsp <- function() {
  description <- paste(
    "QSP. Combined mechanistic ordinary differential equation model of human",
    "erythropoiesis and granulopoiesis under exogenous growth factor (EPO",
    "derivatives, Filgrastim, Pegfilgrastim) and cytotoxic chemotherapy",
    "treatment (87 ODE states). Couples a shared pluripotent stem cell pool (S)",
    "with bone-marrow and peripheral erythropoiesis (BE, CE, PEB, 15-stage MEB,",
    "RET, 10-stage age-structured plus random-loss ERY, kidney O2-driven",
    "endogenous EPO production, dual-route SC EPO absorption, and receptor-",
    "mediated EPO PK/TMDD) and granulopoiesis (CG, PGB, 3 x 5-stage maturing",
    "MGB [G4, G5, G6 with postmitotic apoptosis in G6], GRA, prednisone",
    "prolongation of GRA transit, endogenous/Filgrastim and Pegfilgrastim",
    "2-compartment nonlinear PK with 4-stage action delays and competitive",
    "weighting omega_P, plus G-CSF inhibition of CE transit time). Chemotherapy",
    "acts via 4-stage delayed first-order depletion of bone-marrow stages and",
    "an exponential lymphocyte toxicity term for total WBC. Default ini()",
    "parameterization ships EPO Alfa (abdomen/upper arm SC) + Filgrastim +",
    "Pegfilgrastim + CHOP (age >= 60 years); alternate EPO derivatives/sites",
    "(including Darbepoetin Alfa) and 21 chemotherapy regimen rows from",
    "Supplement Tables A.6-A.9 are documented in the validation vignette.",
    "Deterministic median-prediction QSP model with no IIV or residual error.",
    sep = " "
  )
  reference <- paste(
    "Schirm S, Engel C, Loeffler M, Scholz M. A combined model of human",
    "erythropoiesis and granulopoiesis under growth factor and chemotherapy",
    "treatment. Theor Biol Med Model. 2014;11:24.",
    "doi:10.1186/1742-4682-11-24. PMID: 24886056. PMCID: PMC4046020.",
    "Full equations (A.1-A.52) and parameter tables (Tables A.1-A.9) are in",
    "Additional file 1 (ERYGRAsupp.pdf); G-CSF CE-delay parameters are in",
    "main paper Table 1. Three inherited granulopoiesis constants",
    "(C_GCSF_cent_ref = 0.02 ug/L, D_GCSF_F = 1.08 1/h, D_GCSF_P = 0.984 1/h)",
    "and the 4-stage G-CSF action-delay equations (Eqs. 10-12) are taken from",
    "the cited upstream granulopoiesis paper: Scholz M, Schirm S, Wetzler M,",
    "Engel C, Loeffler M. Pharmacokinetic and -dynamic modelling of G-CSF",
    "derivatives in humans. Theor Biol Med Model. 2012;9:32.",
    "doi:10.1186/1742-4682-9-32. PMCID: PMC3507764.",
    sep = " "
  )
  vignette <- "Schirm_2014_erythropoiesis_granulopoiesis_qsp"

  # Mechanistic cell-lineage, cytokine-PK, and chemotherapy-delay states of
  # Schirm 2014 (Additional file 1 Sections A.4-A.7).
  paper_specific_compartments <- c(
    "S",
    "BE",
    "CE",
    "PEB",
    paste0("MEB_", 1:15),
    "RET",
    paste0("ERY_age_", 1:10),
    "ERY_rnd",
    "EPO_sc",
    paste0("EPO_F", 1:4),
    paste0("EPO_L", 1:4),
    "EPO_lymph",
    "EPO_cent",
    "EPO_peri",
    "EPO_rb",
    "EPO_R",
    "CG",
    "PGB",
    paste0("G4_", 1:5),
    paste0("G5_", 1:5),
    paste0("G6_", 1:5),
    "GRA",
    "GCSF_fil_sc1",
    "GCSF_fil_sc2",
    "GCSF_fil_cent",
    "GCSF_fil_peri",
    paste0("GCSF_fil_del", 1:4),
    "GCSF_peg_sc1",
    "GCSF_peg_sc2",
    "GCSF_peg_cent",
    "GCSF_peg_peri",
    paste0("GCSF_peg_del", 1:4),
    paste0("CX_bm_", 1:4),
    paste0("CX_ly_", 1:4)
  )

  # Exogenous dosing targets: SC/IV EPO (IU/kg), SC/IV Filgrastim (ug),
  # SC/IV Pegfilgrastim (ug), and 24-h unitless chemotherapy infusions into
  # CX_bm_1 and CX_ly_1 (amt = 24 * ffc for cycle 1, amt = 24 for later cycles,
  # dur = 24 h).
  dosing <- c(
    "EPO_sc",
    "EPO_cent",
    "GCSF_fil_sc1",
    "GCSF_fil_cent",
    "GCSF_peg_sc1",
    "GCSF_peg_cent",
    "CX_bm_1",
    "CX_ly_1"
  )

  paper_specific_parameters <- c(
    "A_BE_b",
    "A_BE_max",
    "A_BE_min",
    "A_BE_nor",
    "A_CE_b",
    "A_CE_max",
    "A_CE_min",
    "A_CE_nor",
    "A_CG_F_b",
    "A_CG_F_max",
    "A_CG_F_min",
    "A_CG_F_nor",
    "A_CG_P_b",
    "A_CG_P_max",
    "A_CG_P_min",
    "A_CG_P_nor",
    "A_G6_F_b",
    "A_G6_F_max",
    "A_G6_F_min",
    "A_G6_F_nor",
    "A_G6_P_b",
    "A_G6_P_max",
    "A_G6_P_min",
    "A_G6_P_nor",
    "A_PEB_b",
    "A_PEB_max",
    "A_PEB_min",
    "A_PEB_nor",
    "A_PGB_F_b",
    "A_PGB_F_max",
    "A_PGB_F_min",
    "A_PGB_F_nor",
    "A_PGB_P_b",
    "A_PGB_P_max",
    "A_PGB_P_min",
    "A_PGB_P_nor",
    "C_GCSF_cent_ref",
    "D_GCSF_F",
    "D_GCSF_P",
    "diff_so2_arteriovenous",
    "EPO_Vc",
    "EPO_serum_0",
    "HB_nor",
    "P50_O2",
    "P_A_O2_nor",
    "P_endo_b_GCSF",
    "P_endo_max_EPO",
    "P_endo_max_GCSF",
    "P_endo_min_GCSF",
    "P_endo_nor_GCSF",
    "R_0_EPO",
    "T_BE_b",
    "T_BE_max",
    "T_BE_min",
    "T_BE_nor",
    "T_CEF_b",
    "T_CEF_max",
    "T_CEF_min",
    "T_CEF_nor",
    "T_CEP_b",
    "T_CEP_max",
    "T_CEP_min",
    "T_CEP_nor",
    "T_CE_b",
    "T_CE_max",
    "T_CE_min",
    "T_CE_nor",
    "T_CG_F_b",
    "T_CG_F_max",
    "T_CG_F_min",
    "T_CG_F_nor",
    "T_CG_P_b",
    "T_CG_P_max",
    "T_CG_P_min",
    "T_CG_P_nor",
    "T_ERY_age",
    "T_ERY_rnd",
    "T_G4_F_b",
    "T_G4_F_max",
    "T_G4_F_min",
    "T_G4_F_nor",
    "T_G4_P_b",
    "T_G4_P_max",
    "T_G4_P_min",
    "T_G4_P_nor",
    "T_G5_F_b",
    "T_G5_F_max",
    "T_G5_F_min",
    "T_G5_F_nor",
    "T_G5_P_b",
    "T_G5_P_max",
    "T_G5_P_min",
    "T_G5_P_nor",
    "T_G6_F_b",
    "T_G6_F_max",
    "T_G6_F_min",
    "T_G6_F_nor",
    "T_G6_P_b",
    "T_G6_P_max",
    "T_G6_P_min",
    "T_G6_P_nor",
    "T_GRA_nor",
    "T_GRA_pred",
    "T_MEB_b",
    "T_MEB_max",
    "T_MEB_min",
    "T_MEB_nor",
    "T_PEB_b",
    "T_PEB_max",
    "T_PEB_min",
    "T_PEB_nor",
    "T_PGB_F_b",
    "T_PGB_F_max",
    "T_PGB_F_min",
    "T_PGB_F_nor",
    "T_PGB_P_b",
    "T_PGB_P_max",
    "T_PGB_P_min",
    "T_PGB_P_nor",
    "a_BE_int",
    "a_BE_max",
    "a_BE_min",
    "a_BE_nor",
    "a_CG_int",
    "a_CG_max",
    "a_CG_min",
    "a_CG_nor",
    "a_S_int",
    "a_S_max",
    "a_S_min",
    "a_S_nor",
    "b_EPO",
    "k_12_EPO",
    "k_12_F",
    "k_12_P",
    "k_21_EPO",
    "k_21_F",
    "k_21_P",
    "k_Delay_F",
    "k_Delay_L",
    "k_Delay_bm",
    "k_Delay_ly",
    "k_sc_lymph_EPO",
    "coef_toxicity_lymphocyte",
    "k_MEB",
    "k_MGB",
    "k_PEB",
    "k_PGB",
    "k_RET",
    "k_a_F",
    "k_a_L",
    "k_deg_EPO",
    "k_e_F",
    "k_el_EPO",
    "k_int_EPO",
    "k_m_F",
    "k_m_GRA_F",
    "k_m_GRA_P",
    "k_m_P",
    "k_off_EPO",
    "k_on_EPO",
    "k_sc_F",
    "k_sc_P",
    "k_unspecific_F",
    "pow_peg_fil_ratio",
    "f_weight_pegfilgrastim_ref",
    "s_ERY_nor",
    "sf_epor_density_bfu_e",
    "sf_epor_density_cfu_e",
    "sf_proliferation_feedback_erythroid",
    "sf_proliferation_feedback_granulopoietic",
    "sf_gcsf_production_g6",
    "w_GRA",
    "w_MEB",
    "w_PEB",
    "w_RET",
    "sf_proliferation_feedback_stem_cell",
    "f_commit_myeloid",
    "f_commit_erythroid",
    "cycle_duration_stem_cell",
    "prob_self_renewal_half_range"
  )
  units <- list(
    time = "h",
    dosing = "IU/kg (EPO) or ug (Filgrastim/Pegfilgrastim) or h (chemotherapy 24-h pulse)",
    concentration = "IU/L (EPO) or ug/L (G-CSF) or cells/uL (ANC/WBC) or g/dL (HB)"
  )

  compartmentData <- c(
    list(
      S = list(analyte = "hematopoietic stem cells", units = "unitless", specimen = "blood cell", verified = TRUE),
      BE = list(
        analyte = "burst-forming units-erythroid (BFU-E)",
        units = "unitless",
        specimen = "blood cell",
        verified = TRUE
      ),
      CE = list(
        analyte = "colony-forming units-erythroid (CFU-E)",
        units = "unitless",
        specimen = "blood cell",
        verified = TRUE
      ),
      PEB = list(
        analyte = "proliferating erythrocytic blasts",
        units = "unitless",
        specimen = "blood cell",
        verified = TRUE
      )
    ),
    setNames(
      lapply(1:15, function(i) {
        list(
          analyte = paste0("maturing erythrocytic blasts subcompartment ", i),
          units = "unitless",
          specimen = "blood cell",
          verified = TRUE
        )
      }),
      paste0("MEB_", 1:15)
    ),
    list(
      RET = list(analyte = "reticulocytes", units = "unitless", specimen = "blood cell", verified = TRUE)
    ),
    setNames(
      lapply(1:10, function(i) {
        list(
          analyte = paste0("age-structured mature erythrocytes subcompartment ", i),
          units = "unitless",
          specimen = "blood cell",
          verified = TRUE
        )
      }),
      paste0("ERY_age_", 1:10)
    ),
    list(
      ERY_rnd = list(
        analyte = "random-loss mature erythrocytes",
        units = "unitless",
        specimen = "blood cell",
        verified = TRUE
      ),
      EPO_sc = list(analyte = "erythropoietin", units = "IU/kg", specimen = "administration site", verified = TRUE),
      EPO_F1 = list(
        analyte = "erythropoietin direct SC absorption delay 1",
        units = "IU/kg",
        specimen = "administration site",
        verified = TRUE
      ),
      EPO_F2 = list(
        analyte = "erythropoietin direct SC absorption delay 2",
        units = "IU/kg",
        specimen = "administration site",
        verified = TRUE
      ),
      EPO_F3 = list(
        analyte = "erythropoietin direct SC absorption delay 3",
        units = "IU/kg",
        specimen = "administration site",
        verified = TRUE
      ),
      EPO_F4 = list(
        analyte = "erythropoietin direct SC absorption delay 4",
        units = "IU/kg",
        specimen = "administration site",
        verified = TRUE
      ),
      EPO_L1 = list(
        analyte = "erythropoietin lymphatic SC delay 1",
        units = "IU/kg",
        specimen = "administration site",
        verified = TRUE
      ),
      EPO_L2 = list(
        analyte = "erythropoietin lymphatic SC delay 2",
        units = "IU/kg",
        specimen = "administration site",
        verified = TRUE
      ),
      EPO_L3 = list(
        analyte = "erythropoietin lymphatic SC delay 3",
        units = "IU/kg",
        specimen = "administration site",
        verified = TRUE
      ),
      EPO_L4 = list(
        analyte = "erythropoietin lymphatic SC delay 4",
        units = "IU/kg",
        specimen = "administration site",
        verified = TRUE
      ),
      EPO_lymph = list(analyte = "erythropoietin", units = "IU/kg", specimen = "lymph", verified = TRUE),
      EPO_cent = list(analyte = "erythropoietin", units = "IU/kg", specimen = "serum", verified = TRUE),
      EPO_peri = list(analyte = "erythropoietin", units = "IU/kg", specimen = "tissue", verified = TRUE),
      EPO_rb = list(
        analyte = "receptor-bound erythropoietin",
        units = "IU/kg",
        specimen = "blood cell",
        verified = TRUE
      ),
      EPO_R = list(analyte = "free erythropoietin receptor", units = "IU/kg", specimen = "blood cell", verified = TRUE),
      CG = list(
        analyte = "granulopoietic progenitor cells (CFU-GM)",
        units = "unitless",
        specimen = "blood cell",
        verified = TRUE
      ),
      PGB = list(
        analyte = "proliferating granulopoietic precursor cells",
        units = "unitless",
        specimen = "blood cell",
        verified = TRUE
      )
    ),
    setNames(
      lapply(1:5, function(i) {
        list(
          analyte = paste0("metamyelocytes (G4) subcompartment ", i),
          units = "unitless",
          specimen = "blood cell",
          verified = TRUE
        )
      }),
      paste0("G4_", 1:5)
    ),
    setNames(
      lapply(1:5, function(i) {
        list(
          analyte = paste0("banded granulocytes (G5) subcompartment ", i),
          units = "unitless",
          specimen = "blood cell",
          verified = TRUE
        )
      }),
      paste0("G5_", 1:5)
    ),
    setNames(
      lapply(1:5, function(i) {
        list(
          analyte = paste0("segmented bone-marrow granulocytes (G6) subcompartment ", i),
          units = "unitless",
          specimen = "blood cell",
          verified = TRUE
        )
      }),
      paste0("G6_", 1:5)
    ),
    list(
      GRA = list(
        analyte = "circulating mature granulocytes",
        units = "unitless",
        specimen = "blood cell",
        verified = TRUE
      ),
      GCSF_fil_sc1 = list(analyte = "filgrastim", units = "ug", specimen = "administration site", verified = TRUE),
      GCSF_fil_sc2 = list(analyte = "filgrastim", units = "ug", specimen = "administration site", verified = TRUE),
      GCSF_fil_cent = list(
        analyte = "endogenous G-CSF and filgrastim",
        units = "ug",
        specimen = "serum",
        verified = TRUE
      ),
      GCSF_fil_peri = list(
        analyte = "endogenous G-CSF and filgrastim",
        units = "ug",
        specimen = "tissue",
        verified = TRUE
      ),
      GCSF_fil_del1 = list(
        analyte = "filgrastim signal delay 1",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      ),
      GCSF_fil_del2 = list(
        analyte = "filgrastim signal delay 2",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      ),
      GCSF_fil_del3 = list(
        analyte = "filgrastim signal delay 3",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      ),
      GCSF_fil_del4 = list(
        analyte = "filgrastim signal delay 4",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      ),
      GCSF_peg_sc1 = list(analyte = "pegfilgrastim", units = "ug", specimen = "administration site", verified = TRUE),
      GCSF_peg_sc2 = list(analyte = "pegfilgrastim", units = "ug", specimen = "administration site", verified = TRUE),
      GCSF_peg_cent = list(analyte = "pegfilgrastim", units = "ug", specimen = "serum", verified = TRUE),
      GCSF_peg_peri = list(analyte = "pegfilgrastim", units = "ug", specimen = "tissue", verified = TRUE),
      GCSF_peg_del1 = list(
        analyte = "pegfilgrastim signal delay 1",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      ),
      GCSF_peg_del2 = list(
        analyte = "pegfilgrastim signal delay 2",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      ),
      GCSF_peg_del3 = list(
        analyte = "pegfilgrastim signal delay 3",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      ),
      GCSF_peg_del4 = list(
        analyte = "pegfilgrastim signal delay 4",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      ),
      CX_bm_1 = list(
        analyte = "chemotherapy bone-marrow toxicity delay 1",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      ),
      CX_bm_2 = list(
        analyte = "chemotherapy bone-marrow toxicity delay 2",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      ),
      CX_bm_3 = list(
        analyte = "chemotherapy bone-marrow toxicity delay 3",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      ),
      CX_bm_4 = list(
        analyte = "chemotherapy bone-marrow toxicity delay 4",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      ),
      CX_ly_1 = list(
        analyte = "chemotherapy lymphocyte toxicity delay 1",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      ),
      CX_ly_2 = list(
        analyte = "chemotherapy lymphocyte toxicity delay 2",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      ),
      CX_ly_3 = list(
        analyte = "chemotherapy lymphocyte toxicity delay 3",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      ),
      CX_ly_4 = list(
        analyte = "chemotherapy lymphocyte toxicity delay 4",
        units = "h",
        specimen = "not applicable",
        verified = TRUE
      )
    )
  )

  covariateData <- list(
    CONMED_STEROID = list(
      description = "Systemic prednisone administration indicator (1 during each 1-day post-prednisone window, 0 otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no prednisone active)",
      notes = paste(
        "Time-varying step function equal to 1 for the duration of 1 day (24 h)",
        "after each prednisone administration (e.g., days 0-5 of CHOP cycles)",
        "and 0 otherwise (Supplement Eq. A.43). Prolongs mature granulocyte",
        "circulating transit time via T_GRA = T_GRA_nor * (1 + T_GRA_pred * CONMED_STEROID)."
      ),
      source_name = "Psi_Pred"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 104L,
    age_range = "Adult healthy volunteers and cancer patients stratified into <60 years and >=60 years risk groups for CHOP/CHOEP chemotherapy toxicity",
    disease_state = paste(
      "Healthy volunteers (EPO and G-CSF PK/PD trials) and oncology patients",
      "with high-grade non-Hodgkin lymphoma (NHL/DLBCL), Hodgkin lymphoma,",
      "breast cancer, or non-small-cell lung cancer (NSCLC) receiving",
      "cytotoxic chemotherapy with or without EPO/G-CSF support"
    ),
    dose_range = paste(
      "EPO Alfa/Beta/Delta/Darbepoetin IV/SC (single and multiple doses,",
      "e.g. 150-875 IU/kg or 5000-40000 IU); Filgrastim IV/SC (2.5-10 ug/kg",
      "or 300-480 ug); Pegfilgrastim SC (10-300 ug/kg or 6000 ug); 15",
      "chemotherapeutic drugs/combinations across 33 therapy schedules"
    ),
    regions = "Germany (DSHNHL, GHSG, GBG clinical trials) and international literature cohorts",
    notes = paste(
      "Parameters calibrated and validated against 104 clinical and literature",
      "scenarios (Additional file 1 Table A.10), combining median blood count",
      "(ANC, WBC, HB, HCT, RBC, RET, RET%) and cytokine (EPO, G-CSF) time",
      "series using a (1+3) evolutionary strategy minimizing L1 log-curve area",
      "(Eq. 17). No individual-level sample size total is reported across all",
      "104 aggregated datasets; model produces deterministic median predictions."
    )
  )

  ini({
    # =========================================================================
    # Stem cell & general granulopoiesis parameters (Supplement Table A.3)
    # =========================================================================
    f_commit_myeloid <- fixed(0.8)   ; label("Fraction of stem cells committing to myeloid lineage (fraction)")         # Supp Table A.3, p. 18 (set; [1])
    f_commit_erythroid <- fixed(0.15)  ; label("Fraction of stem cells committing to erythroid lineage (fraction)")       # Supp Table A.3, p. 18 (set; [1])
    cycle_duration_stem_cell   <- fixed(8)     ; label("Stem cell cycle duration; from Wichmann and Loeffler 1985 (h)")           # Supp Table A.3, p. 18 ([1], p. 70)
    prob_self_renewal_half_range <- fixed(0.1)   ; label("Stem cell self-renewal half-range; from Wichmann and Loeffler 1985 (fraction)") # Supp Table A.3, p. 18 ([1], p. 70)

    a_S_min <- fixed(0.01)  ; label("Stem cell proliferative fraction under minimal stimulation (fraction)")   # Supp Table A.3, p. 18 ([1], p. 70)
    a_S_nor <- fixed(0.15)  ; label("Stem cell proliferative fraction under normal stimulation (fraction)")    # Supp Table A.3, p. 18 ([1], p. 70)
    a_S_int <- fixed(0.45)  ; label("Stem cell proliferative fraction under intensified stimulation (fraction)") # Supp Table A.3, p. 18 ([1], p. 70)
    a_S_max <- fixed(1)     ; label("Stem cell proliferative fraction under maximal stimulation (fraction)")   # Supp Table A.3, p. 18 ([1], p. 70)

    sf_proliferation_feedback_erythroid     <- fixed(0.3)   ; label("Erythroid weight for proliferative fraction regulation (unitless)")       # Supp Table A.3, p. 18 ([1], p. 70)
    sf_proliferation_feedback_granulopoietic     <- fixed(0.1)   ; label("Granulopoietic weight for proliferative fraction regulation (unitless)")  # Supp Table A.3, p. 18 ([1], p. 70)
    sf_proliferation_feedback_stem_cell     <- fixed(1)     ; label("Stem cell weight for proliferative fraction regulation (unitless)")       # Supp Table A.3, p. 18 ([1], p. 70)
    gain_feedback_self_renewal_erythroid <- fixed(-2)    ; label("Erythroid weight for stem cell self-renewal regulation (unitless)")       # Supp Table A.3, p. 18 ([1], p. 70)
    gain_feedback_self_renewal_granuloid <- fixed(-8)    ; label("Granulopoietic weight for stem cell self-renewal regulation (unitless)")  # Supp Table A.3, p. 18 ([1], p. 70)

    a_CG_min <- 0.1205      ; label("CG proliferative fraction under minimal stimulation (fraction)")          # Supp Table A.3, p. 18 (fitted)
    a_CG_nor <- 0.1252      ; label("CG proliferative fraction under normal stimulation (fraction)")           # Supp Table A.3, p. 18 (fitted)
    a_CG_int <- 0.8340      ; label("CG proliferative fraction under intensified stimulation (fraction)")      # Supp Table A.3, p. 18 (fitted; label clarified vs Scholz 2012 p. 5)
    a_CG_max <- fixed(1)    ; label("CG proliferative fraction under maximal stimulation (fraction)")          # Supp Table A.3, p. 18 ([1], p. 71)

    w_GRA <- fixed(1)       ; label("Influence weight of GRA on endogenous G-CSF production (unitless)")       # Supp Table A.3, p. 18 (set [12])
    sf_gcsf_production_g6  <- fixed(0.2)     ; label("Influence weight of G6 on endogenous G-CSF production (unitless)")        # Supp Table A.3, p. 18 (set [12])

    P_endo_max_GCSF <- 257.5       ; label("Maximal relative endogenous G-CSF production (unitless)")          # Supp Table A.3, p. 18 (fitted)
    P_endo_nor_GCSF <- fixed(1)    ; label("Normal relative endogenous G-CSF production (unitless)")           # Supp Table A.3, p. 18 (set)
    P_endo_min_GCSF <- 0.3179      ; label("Minimal relative endogenous G-CSF production (unitless)")          # Supp Table A.3, p. 18 (fitted)
    P_endo_b_GCSF   <- 0.0220      ; label("Sensitivity parameter of endogenous G-CSF production (unitless)")  # Supp Table A.3, p. 18 (fitted)

    T_GRA_nor  <- 5.576     ; label("Normal circulating granulocyte transit time (h)")                         # Supp Table A.3, p. 18 (fitted [13])
    T_GRA_pred <- 0.4659    ; label("Fractional prolongation of GRA transit time under prednisone (unitless)") # Supp Table A.3, p. 18 (fitted)

    # =========================================================================
    # G-CSF inherited upstream constants (Scholz 2012, cited as [3], on disk)
    # =========================================================================
    C_GCSF_cent_ref <- fixed(0.02) ; label("Reference baseline G-CSF serum concentration; from Scholz 2012 (ug/L)") # inherited from Scholz 2012 Table 3
    D_GCSF_F        <- 1.08        ; label("Filgrastim 4-stage action delay rate constant; from Scholz 2012 (1/h)") # inherited from Scholz 2012 Supp p. 7 (fitted)
    D_GCSF_P        <- 0.984       ; label("Pegfilgrastim 4-stage action delay rate constant; from Scholz 2012 (1/h)") # inherited from Scholz 2012 Supp p. 9 (fitted)

    # =========================================================================
    # Filgrastim / endogenous G-CSF PK & PD parameters (Supplement Table A.4)
    # =========================================================================
    k_sc_F      <- 0.1613        ; label("Filgrastim subcutaneous absorption rate constant (1/h)")             # Supp Table A.4, p. 18 (fitted)
    k_m_F       <- 34.68         ; label("Filgrastim Michaelis-Menten constant of SC elimination (ug)")        # Supp Table A.4, p. 18 (fitted)
    v_max_F     <- 67.27         ; label("Filgrastim maximum rate of SC elimination (ug/h)")                   # Supp Table A.4, p. 18 (fitted)
    k_unspecific_F       <- 0.4408        ; label("Filgrastim unspecific elimination rate constant (1/h)")              # Supp Table A.4, p. 18 (fitted)
    k_12_F      <- 0.0001        ; label("Filgrastim central-to-peripheral rate constant (1/h)")               # Supp Table A.4, p. 18 (fitted)
    k_21_F      <- fixed(0.3564) ; label("Filgrastim peripheral-to-central rate constant; indeterminable (1/h)") # Supp Table A.4, p. 18 (indeterminable)
    v_central_filgrastim        <- 1.156         ; label("Filgrastim central volume of distribution (L)")                      # Supp Table A.4, p. 18 (fitted)
    v_max_GRA_F <- 4.769         ; label("Filgrastim maximum rate of GRA-mediated elimination (ug/h)")         # Supp Table A.4, p. 18 (fitted)
    k_m_GRA_F   <- 22.38         ; label("Filgrastim Michaelis-Menten constant of GRA elimination (ug)")       # Supp Table A.4, p. 19 (fitted)

    T_CG_F_min  <- 47.26   ; label("CG transition time under minimal Filgrastim stimulation (h)")              # Supp Table A.4, p. 19 (fitted)
    T_CG_F_nor  <- 78.19   ; label("CG transition time under normal Filgrastim stimulation (h)")               # Supp Table A.4, p. 19 (fitted)
    T_CG_F_max  <- 286.3   ; label("CG transition time under maximal Filgrastim stimulation (h)")              # Supp Table A.4, p. 19 (fitted)
    T_CG_F_b    <- 0.5901  ; label("Sensitivity of CG transition time to Filgrastim (unitless)")               # Supp Table A.4, p. 19 (fitted)
    A_CG_F_min  <- 0.9101  ; label("CG amplification under minimal Filgrastim stimulation (unitless)")         # Supp Table A.4, p. 19 (fitted)
    A_CG_F_nor  <- 104.6   ; label("CG amplification under normal Filgrastim stimulation (unitless)")          # Supp Table A.4, p. 19 (fitted)
    A_CG_F_max  <- 206.2   ; label("CG amplification under maximal Filgrastim stimulation (unitless)")         # Supp Table A.4, p. 19 (fitted)
    A_CG_F_b    <- 0.0241  ; label("Sensitivity of CG amplification to Filgrastim (unitless)")                 # Supp Table A.4, p. 19 (fitted)

    A_PGB_F_min <- 1.307   ; label("PGB amplification under minimal Filgrastim stimulation (unitless)")        # Supp Table A.4, p. 19 (fitted)
    A_PGB_F_nor <- 61.20   ; label("PGB amplification under normal Filgrastim stimulation (unitless)")         # Supp Table A.4, p. 19 (fitted)
    A_PGB_F_max <- 814.7   ; label("PGB amplification under maximal Filgrastim stimulation (unitless)")        # Supp Table A.4, p. 19 (fitted)
    A_PGB_F_b   <- 0.7212  ; label("Sensitivity of PGB amplification to Filgrastim (unitless)")                # Supp Table A.4, p. 19 (fitted)
    T_PGB_F_min <- 4.640   ; label("PGB transition time under minimal Filgrastim stimulation (h)")             # Supp Table A.4, p. 19 (fitted)
    T_PGB_F_nor <- 40.89   ; label("PGB transition time under normal Filgrastim stimulation (h)")              # Supp Table A.4, p. 19 (fitted)
    T_PGB_F_max <- 217.1   ; label("PGB transition time under maximal Filgrastim stimulation (h)")             # Supp Table A.4, p. 19 (fitted)
    T_PGB_F_b   <- 0.1041  ; label("Sensitivity of PGB transition time to Filgrastim (unitless)")              # Supp Table A.4, p. 19 (fitted)

    T_G4_F_min  <- 119.2   ; label("G4 transition time under minimal Filgrastim stimulation (h)")              # Supp Table A.4, p. 19 (fitted)
    T_G4_F_nor  <- 11.37   ; label("G4 transition time under normal Filgrastim stimulation (h)")               # Supp Table A.4, p. 19 (fitted)
    T_G4_F_max  <- 3.93    ; label("G4 transition time under maximal Filgrastim stimulation (h)")              # Supp Table A.4, p. 19 (fitted)
    T_G4_F_b    <- 0.3661  ; label("Sensitivity of G4 transition time to Filgrastim (unitless)")               # Supp Table A.4, p. 19 (fitted)

    T_G5_F_min  <- 48.3    ; label("G5 transition time under minimal Filgrastim stimulation (h)")              # Supp Table A.4, p. 19 (fitted)
    T_G5_F_nor  <- 37.00   ; label("G5 transition time under normal Filgrastim stimulation (h)")               # Supp Table A.4, p. 19 (fitted)
    T_G5_F_max  <- 4.64    ; label("G5 transition time under maximal Filgrastim stimulation (h)")              # Supp Table A.4, p. 19 (fitted)
    T_G5_F_b    <- 0.4588  ; label("Sensitivity of G5 transition time to Filgrastim (unitless)")               # Supp Table A.4, p. 19 (fitted)

    A_G6_F_min  <- 0.2005  ; label("G6 postmitotic amplification under minimal Filgrastim (fraction)")         # Supp Table A.4, p. 19 (fitted)
    A_G6_F_nor  <- 0.2488  ; label("G6 postmitotic amplification under normal Filgrastim (fraction)")          # Supp Table A.4, p. 19 (fitted)
    A_G6_F_max  <- 0.8495  ; label("G6 postmitotic amplification under maximal Filgrastim (fraction)")         # Supp Table A.4, p. 19 (fitted)
    A_G6_F_b    <- 0.5034  ; label("Sensitivity of G6 postmitotic amplification to Filgrastim (unitless)")     # Supp Table A.4, p. 19 (fitted)
    T_G6_F_min  <- 140.9   ; label("G6 transition time under minimal Filgrastim stimulation (h)")              # Supp Table A.4, p. 19 (fitted)
    T_G6_F_nor  <- 82.02   ; label("G6 transition time under normal Filgrastim stimulation (h)")               # Supp Table A.4, p. 19 (fitted)
    T_G6_F_max  <- 41.38   ; label("G6 transition time under maximal Filgrastim stimulation (h)")              # Supp Table A.4, p. 19 (fitted)
    T_G6_F_b    <- 0.5260  ; label("Sensitivity of G6 transition time to Filgrastim (unitless)")               # Supp Table A.4, p. 19 (fitted)

    # =========================================================================
    # Pegfilgrastim PK & PD parameters (Supplement Table A.4, pp. 19-20)
    # =========================================================================
    k_sc_P      <- 0.1071  ; label("Pegfilgrastim subcutaneous absorption rate constant (1/h)")                # Supp Table A.4, p. 19 (fitted)
    k_m_P       <- 5.456   ; label("Pegfilgrastim Michaelis-Menten constant of SC elimination (ug)")           # Supp Table A.4, p. 19 (fitted)
    v_max_P     <- 16.50   ; label("Pegfilgrastim maximum rate of SC elimination (ug/h)")                      # Supp Table A.4, p. 19 (fitted)
    kel_pegfilgrastim       <- 0.0874  ; label("Pegfilgrastim unspecific elimination rate constant (1/h)")                 # Supp Table A.4, p. 19 (fitted)
    v_max_GRA_P <- 5.159   ; label("Pegfilgrastim maximum rate of GRA-mediated elimination (ug/h)")            # Supp Table A.4, p. 19 (fitted)
    k_m_GRA_P   <- 30.82   ; label("Pegfilgrastim Michaelis-Menten constant of GRA elimination (ug)")          # Supp Table A.4, p. 19 (fitted)
    v_central_pegfilgrastim        <- 4.091   ; label("Pegfilgrastim central volume of distribution (L)")                         # Supp Table A.4, p. 19 (fitted)
    k_12_P      <- 0.0746  ; label("Pegfilgrastim central-to-peripheral rate constant (1/h)")                  # Supp Table A.4, p. 19 (fitted)
    k_21_P      <- 0.5475  ; label("Pegfilgrastim peripheral-to-central rate constant (1/h)")                  # Supp Table A.4, p. 19 (fitted)

    f_weight_pegfilgrastim_ref <- 0.4994  ; label("Pegfilgrastim weighting factor at 1 ug reference (fraction)")              # Supp Table A.4, p. 19 (fitted)
    pow_peg_fil_ratio   <- 0.0680  ; label("Sensitivity parameter of Pegfilgrastim weighting factor (unitless)")       # Supp Table A.4, p. 19 (fitted)

    A_CG_P_min  <- 4.210   ; label("CG amplification under minimal Pegfilgrastim stimulation (unitless)")      # Supp Table A.4, p. 19 (fitted; prose swapped in Table A.4, confirmed in Scholz 2012 p. 8)
    A_CG_P_nor  <- 356.7   ; label("CG amplification under normal Pegfilgrastim stimulation (unitless)")       # Supp Table A.4, p. 20 (fitted)
    A_CG_P_max  <- 668.7   ; label("CG amplification under maximal Pegfilgrastim stimulation (unitless)")      # Supp Table A.4, p. 20 (fitted)
    A_CG_P_b    <- 0.1026  ; label("Sensitivity of CG amplification to Pegfilgrastim (unitless)")              # Supp Table A.4, p. 20 (fitted)
    T_CG_P_min  <- 0.8480  ; label("CG transition time under minimal Pegfilgrastim stimulation (h)")           # Supp Table A.4, p. 20 (fitted)
    T_CG_P_nor  <- 1.687   ; label("CG transition time under normal Pegfilgrastim stimulation (h)")            # Supp Table A.4, p. 20 (fitted)
    T_CG_P_max  <- 57.60   ; label("CG transition time under maximal Pegfilgrastim stimulation (h)")           # Supp Table A.4, p. 20 (fitted)
    T_CG_P_b    <- 0.0396  ; label("Sensitivity of CG transition time to Pegfilgrastim (unitless)")            # Supp Table A.4, p. 20 (fitted)

    A_PGB_P_min <- 0.0669  ; label("PGB amplification under minimal Pegfilgrastim stimulation (unitless)")     # Supp Table A.4, p. 20 (fitted)
    A_PGB_P_nor <- 24.54   ; label("PGB amplification under normal Pegfilgrastim stimulation (unitless)")      # Supp Table A.4, p. 20 (fitted)
    A_PGB_P_max <- 47.00   ; label("PGB amplification under maximal Pegfilgrastim stimulation (unitless)")     # Supp Table A.4, p. 20 (fitted)
    A_PGB_P_b   <- 0.3266  ; label("Sensitivity of PGB amplification to Pegfilgrastim (unitless)")             # Supp Table A.4, p. 20 (fitted)
    T_PGB_P_min <- 0.7558  ; label("PGB transition time under minimal Pegfilgrastim stimulation (h)")          # Supp Table A.4, p. 20 (fitted)
    T_PGB_P_nor <- 24.66   ; label("PGB transition time under normal Pegfilgrastim stimulation (h)")           # Supp Table A.4, p. 20 (fitted)
    T_PGB_P_max <- 24.69   ; label("PGB transition time under maximal Pegfilgrastim stimulation (h)")          # Supp Table A.4, p. 20 (fitted)
    T_PGB_P_b   <- 0.1180  ; label("Sensitivity of PGB transition time to Pegfilgrastim (unitless)")           # Supp Table A.4, p. 20 (fitted)

    T_G4_P_min  <- 152.8   ; label("G4 transition time under minimal Pegfilgrastim stimulation (h)")           # Supp Table A.4, p. 20 (fitted)
    T_G4_P_nor  <- 14.19   ; label("G4 transition time under normal Pegfilgrastim stimulation (h)")            # Supp Table A.4, p. 20 (fitted)
    T_G4_P_max  <- 4.168   ; label("G4 transition time under maximal Pegfilgrastim stimulation (h)")           # Supp Table A.4, p. 20 (fitted)
    T_G4_P_b    <- 0.2246  ; label("Sensitivity of G4 transition time to Pegfilgrastim (unitless)")            # Supp Table A.4, p. 20 (fitted)

    T_G5_P_min  <- 152.8   ; label("G5 transition time under minimal Pegfilgrastim stimulation (h)")           # Supp Table A.4, p. 20 (fitted)
    T_G5_P_nor  <- 14.19   ; label("G5 transition time under normal Pegfilgrastim stimulation (h)")            # Supp Table A.4, p. 20 (fitted)
    T_G5_P_max  <- 4.168   ; label("G5 transition time under maximal Pegfilgrastim stimulation (h)")           # Supp Table A.4, p. 20 (fitted)
    T_G5_P_b    <- 0.2246  ; label("Sensitivity of G5 transition time to Pegfilgrastim (unitless)")            # Supp Table A.4, p. 20 (fitted)

    A_G6_P_min  <- 0.1387   ; label("G6 postmitotic amplification under minimal Pegfilgrastim (fraction)")     # Supp Table A.4, p. 20 (fitted)
    A_G6_P_nor  <- 0.3677   ; label("G6 postmitotic amplification under normal Pegfilgrastim (fraction)")      # Supp Table A.4, p. 20 (fitted)
    A_G6_P_max  <- fixed(1) ; label("G6 postmitotic amplification under maximal Pegfilgrastim (fraction)")     # Supp Table A.4, p. 20 (set)
    A_G6_P_b    <- 0.3213   ; label("Sensitivity of G6 postmitotic amplification to Pegfilgrastim (unitless)") # Supp Table A.4, p. 20 (fitted)
    T_G6_P_min  <- 152.8    ; label("G6 transition time under minimal Pegfilgrastim stimulation (h)")          # Supp Table A.4, p. 20 (fitted)
    T_G6_P_nor  <- 14.19    ; label("G6 transition time under normal Pegfilgrastim stimulation (h)")           # Supp Table A.4, p. 20 (fitted)
    T_G6_P_max  <- 4.168    ; label("G6 transition time under maximal Pegfilgrastim stimulation (h)")          # Supp Table A.4, p. 20 (fitted)
    T_G6_P_b    <- 0.2246   ; label("Sensitivity of G6 transition time to Pegfilgrastim (unitless)")           # Supp Table A.4, p. 20 (fitted)

    # =========================================================================
    # G-CSF effect on erythroid compartment CE (Main paper Table 1)
    # =========================================================================
    T_CEF_min <- 0.9995   ; label("CE transit-time factor under minimal Filgrastim stimulation (unitless)")    # Main paper Table 1 (fitted)
    T_CEF_nor <- fixed(1) ; label("CE transit-time factor under normal Filgrastim stimulation (unitless)")     # Main paper Table 1 (set)
    T_CEF_max <- 98.37    ; label("CE transit-time factor under maximal Filgrastim stimulation (unitless)")    # Main paper Table 1 (fitted)
    T_CEF_b   <- 0.930    ; label("Sensitivity of CE transit-time factor to Filgrastim (unitless)")            # Main paper Table 1 (fitted)

    T_CEP_min <- fixed(1) ; label("CE transit-time factor under minimal Pegfilgrastim stimulation (unitless)") # Main paper Table 1 (set)
    T_CEP_nor <- 1.037    ; label("CE transit-time factor under normal Pegfilgrastim stimulation (unitless)")  # Main paper Table 1 (fitted)
    T_CEP_max <- 2.787    ; label("CE transit-time factor under maximal Pegfilgrastim stimulation (unitless)") # Main paper Table 1 (fitted)
    T_CEP_b   <- 0.5660   ; label("Sensitivity of CE transit-time factor to Pegfilgrastim (unitless)")         # Main paper Table 1 (fitted)

    # =========================================================================
    # Erythropoiesis cell kinetics & endogenous EPO (Tables A.2, A.5)
    # =========================================================================
    q_RET          <- fixed(0.016)    ; label("Steady-state proportion of reticulocytes in total RBC (fraction)") # Supp Table A.5, p. 21 (set)
    T_ERY_rnd      <- fixed(1020.4)   ; label("Random-loss erythrocyte compartment transition time (h)")       # Supp Table A.5, p. 21 (set [14])
    T_ERY_age      <- fixed(3061.2)   ; label("Age-structured erythrocyte compartment transition time (h)")    # Supp Table A.5, p. 21 (set [14])
    s_ERY_nor      <- fixed(0.9)      ; label("Normal fraction of reticulocytes entering age-structured ERY (fraction)") # Supp Table A.5, p. 21 (set [6], p. 40)
    HB_nor         <- fixed(13.5)     ; label("Normal baseline hemoglobin concentration (g/dL)")               # Supp Table A.5, p. 21 (set)
    P_endo_max_EPO <- fixed(200)      ; label("Maximal relative endogenous EPO production (unitless)")         # Supp Table A.2 p. 11 & Table A.5 p. 21 (set [6])
    b_EPO          <- fixed(log(200)) ; label("Sensitivity of endogenous EPO production to kidney pO2 (unitless)") # Supp Table A.2, p. 11 (set [6,7])
    P50_O2         <- fixed(26.5)     ; label("Oxygen tension at 50% hemoglobin saturation (mmHg)")            # Supp Table A.2, p. 11 ([6,7])
    P_A_O2_nor     <- fixed(97)       ; label("Normal arterial oxygen tension (mmHg)")                         # Supp Table A.2, p. 11 ([6,7])
    diff_so2_arteriovenous      <- fixed(20)       ; label("Normal arteriovenous hemoglobin oxygen desaturation (%)")       # Supp Table A.2, p. 11 ([6,7])
    hill_O2       <- fixed(2.65)     ; label("Hill coefficient of hemoglobin oxygen dissociation curve (unitless)") # Supp Table A.2, p. 11 ([6,7])
    EPO_Vc         <- fixed(0.032)    ; label("EPO central distribution volume per body weight (L/kg)")        # Supp Table A.5, p. 21 (set [9])
    EPO_serum_0    <- fixed(15)       ; label("Baseline endogenous serum EPO concentration (IU/L)")            # Supp Table A.5, p. 21 (set [9])

    a_BE_min <- fixed(0.3)  ; label("BE proliferative fraction under minimal stimulation (fraction)")          # Supp Table A.5, p. 21 (set [1], p. 71)
    a_BE_nor <- fixed(0.33) ; label("BE proliferative fraction under normal stimulation (fraction)")           # Supp Table A.5, p. 21 (set [1], p. 71)
    a_BE_int <- fixed(0.66) ; label("BE proliferative fraction under intensified stimulation (fraction)")      # Supp Table A.5, p. 21 (set [1], p. 71)
    a_BE_max <- fixed(1)    ; label("BE proliferative fraction under maximal stimulation (fraction)")          # Supp Table A.5, p. 21 (set [1], p. 71)

    # =========================================================================
    # EPO PK/TMDD & PD parameters -- EPO Alfa/Beta/Delta/endogenous (Table A.6)
    # =========================================================================
    k_el_EPO  <- 0.102         ; label("EPO unspecific central elimination rate constant (1/h)")               # Supp Table A.6, p. 22 (fitted)
    k_12_EPO  <- 0.079         ; label("EPO central-to-peripheral distribution rate constant (1/h)")           # Supp Table A.6, p. 22 (fitted)
    k_21_EPO  <- 0.084         ; label("EPO peripheral-to-central distribution rate constant (1/h)")           # Supp Table A.6, p. 22 (fitted)
    k_on_EPO  <- 0.070         ; label("EPO receptor association rate constant (kg/(IU*h))")                   # Supp Table A.6, p. 22 (fitted)
    k_off_EPO <- 14.27         ; label("EPO receptor dissociation rate constant (1/h)")                        # Supp Table A.6, p. 22 (fitted)
    R_0_EPO   <- fixed(64.31)  ; label("Normal baseline free EPO receptor pool (IU/kg)")                       # Supp Table A.6, p. 22 (set [9])
    k_int_EPO <- fixed(2)      ; label("EPO-receptor complex internalization rate constant (1/h)")             # Supp Table A.6, p. 22 (set [9])
    k_deg_EPO <- 0.101         ; label("Free EPO receptor degradation rate constant (1/h)")                    # Supp Table A.6, p. 22 (fitted)

    w_RET <- fixed(0.05) ; label("EPO receptor density weighting factor for RET (unitless)")                   # Supp Table A.6, p. 22 (set)
    w_MEB <- 0.087       ; label("EPO receptor density weighting factor for MEB (unitless)")                   # Supp Table A.6, p. 22 (fitted)
    w_PEB <- 0.293       ; label("EPO receptor density weighting factor for PEB (unitless)")                   # Supp Table A.6, p. 22 (fitted)
    sf_epor_density_cfu_e  <- 3.84        ; label("EPO receptor density weighting factor for CE (unitless)")                    # Supp Table A.6, p. 22 (fitted)
    sf_epor_density_bfu_e  <- 0.0881      ; label("EPO receptor density weighting factor for BE (unitless)")                    # Supp Table A.6, p. 22 (fitted)

    T_BE_min  <- 155.7     ; label("BE transition time under minimal EPO stimulation (h)")                     # Supp Table A.6, p. 22 (fitted)
    T_BE_nor  <- fixed(40) ; label("BE transition time under normal EPO stimulation (h)")                      # Supp Table A.6, p. 22 (set [14])
    T_BE_max  <- 28.60     ; label("BE transition time under maximal EPO stimulation (h)")                     # Supp Table A.6, p. 22 (fitted)
    T_BE_b    <- 1.134     ; label("Sensitivity of BE transition time to EPO (unitless)")                      # Supp Table A.6, p. 22 (fitted)
    A_BE_min  <- 25.04     ; label("BE amplification under minimal EPO stimulation (unitless)")                # Supp Table A.6, p. 22 (fitted)
    A_BE_nor  <- fixed(64) ; label("BE amplification under normal EPO stimulation (unitless)")                 # Supp Table A.6, p. 22 (set [14])
    A_BE_max  <- 194.7     ; label("BE amplification under maximal EPO stimulation (unitless)")                # Supp Table A.6, p. 22 (fitted)
    A_BE_b    <- 2.321     ; label("Sensitivity of BE amplification to EPO (unitless)")                        # Supp Table A.6, p. 22 (fitted)

    A_CE_min  <- 0.9645    ; label("CE amplification under minimal EPO stimulation (unitless)")                # Supp Table A.6, p. 22 (fitted)
    A_CE_nor  <- fixed(32) ; label("CE amplification under normal EPO stimulation (unitless)")                 # Supp Table A.6, p. 22 (set [14])
    A_CE_max  <- 104.7     ; label("CE amplification under maximal EPO stimulation (unitless)")                # Supp Table A.6, p. 22 (fitted)
    A_CE_b    <- 0.0438    ; label("Sensitivity of CE amplification to EPO (unitless)")                        # Supp Table A.6, p. 22 (fitted)
    T_CE_min  <- 186.7     ; label("CE transition time under minimal EPO stimulation (h)")                     # Supp Table A.6, p. 22 (fitted)
    T_CE_nor  <- fixed(40) ; label("CE transition time under normal EPO stimulation (h)")                      # Supp Table A.6, p. 22 (set [14])
    T_CE_max  <- 15.25     ; label("CE transition time under maximal EPO stimulation (h)")                     # Supp Table A.6, p. 22 (fitted)
    T_CE_b    <- 0.3920    ; label("Sensitivity of CE transition time to EPO (unitless)")                      # Supp Table A.6, p. 22 (fitted)

    T_PEB_min <- 99.25     ; label("PEB transition time under minimal EPO stimulation (h)")                    # Supp Table A.6, p. 22 (fitted)
    T_PEB_nor <- fixed(48) ; label("PEB transition time under normal EPO stimulation (h)")                     # Supp Table A.6, p. 22 (set)
    T_PEB_max <- 8.809     ; label("PEB transition time under maximal EPO stimulation (h)")                    # Supp Table A.6, p. 22 (fitted)
    T_PEB_b   <- 1.301     ; label("Sensitivity of PEB transition time to EPO (unitless)")                     # Supp Table A.6, p. 22 (fitted)
    A_PEB_min <- 0.6862    ; label("PEB amplification under minimal EPO stimulation (unitless)")               # Supp Table A.6, p. 22 (fitted)
    A_PEB_nor <- fixed(64) ; label("PEB amplification under normal EPO stimulation (unitless)")                # Supp Table A.6, p. 22 (set [14])
    A_PEB_max <- 75.38     ; label("PEB amplification under maximal EPO stimulation (unitless)")               # Supp Table A.6, p. 22 (fitted)
    A_PEB_b   <- 0.4135    ; label("Sensitivity of PEB amplification to EPO (unitless)")                       # Supp Table A.6, p. 22 (fitted)

    T_MEB_min <- 144.8     ; label("MEB transition time under minimal EPO stimulation (h)")                    # Supp Table A.6, p. 22 (fitted)
    T_MEB_nor <- 100.2     ; label("MEB transition time under normal EPO stimulation (h)")                     # Supp Table A.6, p. 22 (fitted)
    T_MEB_max <- 90.17     ; label("MEB transition time under maximal EPO stimulation (h)")                    # Supp Table A.6, p. 22 (fitted)
    T_MEB_b   <- 0.5395    ; label("Sensitivity of MEB transition time to EPO (unitless)")                     # Supp Table A.6, p. 22 (fitted)

    # =========================================================================
    # EPO SC absorption kinetics -- default: EPO Alfa, abdomen/upper arm (Table A.7)
    # =========================================================================
    k_a_F     <- 0.5320    ; label("EPO direct SC-to-central absorption rate constant; Alfa abdomen/upper arm (1/h)") # Supp Table A.7, p. 24 (fitted)
    k_e_F     <- 0.2713    ; label("EPO SC injection-site elimination rate constant; Alfa abdomen/upper arm (1/h)")   # Supp Table A.7, p. 24 (fitted)
    k_Delay_L <- 0.0390    ; label("EPO lymphatic delay rate constant; Alfa abdomen/upper arm (1/h)")                 # Supp Table A.7, p. 24 (fitted)
    k_a_L     <- 0.1172    ; label("EPO lymphatic-to-central absorption rate constant; Alfa abdomen/upper arm (1/h)") # Supp Table A.7, p. 24 (fitted)
    kel_lymph     <- 0.4334    ; label("EPO lymphatic elimination rate constant; Alfa abdomen/upper arm (1/h)")           # Supp Table A.7, p. 24 (fitted)
    k_Delay_F <- 0.3275    ; label("EPO direct SC delay rate constant; Alfa abdomen/upper arm (1/h)")                 # Supp Table A.7, p. 24 (fitted)
    k_sc_lymph_EPO      <- 1.0074    ; label("EPO SC-to-lymphatic transfer rate constant; Alfa abdomen/upper arm (1/h)")        # Supp Table A.7, p. 24 (fitted)

    # =========================================================================
    # Chemotherapy toxicity parameters -- default: CHOP age >= 60 (Tables A.8, A.9)
    # (Cyclophosphamide 750 mg/m^2 + Doxorubicin 50 mg/m^2; first-cycle factor
    # ffc = 1.038 is applied via Cycle 1 infusion amt = 24 * 1.038, dur = 24 h)
    # =========================================================================
    k_Delay_bm <- 0.061 ; label("Chemotherapy bone-marrow toxicity delay rate constant; CHOP age >= 60 (1/h)") # Supp Table A.8, p. 25 (fitted)
    kkill_stem_cell        <- 0.023 ; label("Chemotherapy toxicity parameter for stem cells S; CHOP age >= 60 (1/h)")      # Supp Table A.8, p. 25 (fitted)
    kkill_cfu_gm       <- 0.915 ; label("Chemotherapy toxicity parameter for CG; CHOP age >= 60 (1/h)")                # Supp Table A.8, p. 25 (fitted)
    k_PGB      <- 0.334 ; label("Chemotherapy toxicity parameter for PGB; CHOP age >= 60 (1/h)")               # Supp Table A.8, p. 25 (fitted)
    k_MGB      <- 0.040 ; label("Chemotherapy toxicity parameter for MGB; CHOP age >= 60 (1/h)")               # Supp Table A.8, p. 25 (fitted)
    k_Delay_ly <- 0.008 ; label("Chemotherapy lymphocyte toxicity delay rate constant; CHOP age >= 60 (1/h)")  # Supp Table A.9, p. 26 (fitted)
    coef_toxicity_lymphocyte       <- 14.49 ; label("Chemotherapy toxicity scaling parameter for lymphocytes; CHOP age >= 60 (unitless)") # Supp Table A.9, p. 26 (fitted)
    kkill_bfu_e       <- 0.001 ; label("Chemotherapy toxicity parameter for BE; CHOP age >= 60 (1/h)")                # Supp Table A.9, p. 26 (fitted)
    kkill_cfu_e       <- 0.011 ; label("Chemotherapy toxicity parameter for CE; CHOP age >= 60 (1/h)")                # Supp Table A.9, p. 26 (fitted)
    k_PEB      <- 0.019 ; label("Chemotherapy toxicity parameter for PEB; CHOP age >= 60 (1/h)")               # Supp Table A.9, p. 26 (fitted)
    k_MEB      <- 0.319 ; label("Chemotherapy toxicity parameter for MEB; CHOP age >= 60 (1/h)")               # Supp Table A.9, p. 26 (fitted)
    k_RET      <- 0.000 ; label("Chemotherapy toxicity parameter for RET; CHOP age >= 60 (1/h)")               # Supp Table A.9, p. 26 (fitted)
  })

  model({
    # =========================================================================
    # 1. Steady-state reference compartment contents (Supplement A.5-A.7)
    # =========================================================================
    S_nor     <- 1
    p_nor     <- 0.5
    S_out_nor <- 2 * (1 - p_nor) * S_nor * a_S_nor / cycle_duration_stem_cell

    # Steady-state influx amplification splitting (Eq. A.1)
    A_BE_in_nor  <- (A_BE_nor - 1) / (log(A_BE_nor) / log(2))
    A_CE_in_nor  <- (A_CE_nor - 1) / (log(A_CE_nor) / log(2))
    A_PEB_in_nor <- (A_PEB_nor - 1) / (log(A_PEB_nor) / log(2))
    A_CG_in_nor  <- (A_CG_F_nor - 1) / (log(A_CG_F_nor) / log(2))
    A_PGB_in_nor <- (A_PGB_F_nor - 1) / (log(A_PGB_F_nor) / log(2))

    # Erythropoiesis steady state (Supplement A.6)
    BE_nor        <- f_commit_erythroid * S_out_nor * A_BE_in_nor * T_BE_nor / a_BE_nor
    BE_out_nor    <- f_commit_erythroid * S_out_nor * A_BE_nor
    CE_nor        <- BE_out_nor * A_CE_in_nor * T_CE_nor
    CE_out_nor    <- BE_out_nor * A_CE_nor
    PEB_nor       <- CE_out_nor * A_PEB_in_nor * T_PEB_nor
    PEB_out_nor   <- CE_out_nor * A_PEB_nor
    MEB_nor       <- PEB_out_nor * T_MEB_nor
    MEB_i_nor     <- MEB_nor / 15
    RET_out_nor   <- PEB_out_nor
    T_RET_nor     <- (q_RET / (1 - q_RET)) * ((1 - s_ERY_nor) * T_ERY_rnd + s_ERY_nor * T_ERY_age)
    RET_nor       <- RET_out_nor * T_RET_nor
    ERY_age_i_nor <- s_ERY_nor * RET_out_nor * T_ERY_age / 10
    ERY_rnd_nor   <- (1 - s_ERY_nor) * RET_out_nor * T_ERY_rnd
    ERY_nor       <- 10 * ERY_age_i_nor + ERY_rnd_nor

    # Granulopoiesis steady state (Supplement A.7)
    CG_nor        <- f_commit_myeloid * S_out_nor * A_CG_in_nor * T_CG_F_nor / a_CG_nor
    CG_out_nor    <- f_commit_myeloid * S_out_nor * A_CG_F_nor
    PGB_nor       <- CG_out_nor * A_PGB_in_nor * T_PGB_F_nor
    PGB_out_nor   <- CG_out_nor * A_PGB_F_nor
    G4_i_nor      <- PGB_out_nor * T_G4_F_nor / 5
    G4_nor        <- 5 * G4_i_nor
    G5_i_nor      <- PGB_out_nor * T_G5_F_nor / 5
    G5_nor        <- 5 * G5_i_nor
    A_G6_step_nor <- A_G6_F_nor^(1 / 5)
    G6_1_nor      <- PGB_out_nor * T_G6_F_nor / 5
    G6_2_nor      <- G6_1_nor * A_G6_step_nor
    G6_3_nor      <- G6_2_nor * A_G6_step_nor
    G6_4_nor      <- G6_3_nor * A_G6_step_nor
    G6_5_nor      <- G6_4_nor * A_G6_step_nor
    G6_nor        <- G6_1_nor + G6_2_nor + G6_3_nor + G6_4_nor + G6_5_nor
    MGB_nor       <- G4_nor + G5_nor + G6_nor
    GRA_nor       <- A_G6_F_nor * PGB_out_nor * T_GRA_nor

    # EPO PK/TMDD steady state (Supplement p. 14)
    EPO_cent_0   <- EPO_serum_0 * EPO_Vc
    EPO_rb_0     <- (k_on_EPO / (k_off_EPO + k_int_EPO)) * R_0_EPO * EPO_cent_0
    EPO_peri_0   <- (k_12_EPO / k_21_EPO) * EPO_cent_0
    P_EPO_endo_0 <- EPO_cent_0 * k_el_EPO - EPO_rb_0 * k_off_EPO + k_on_EPO * R_0_EPO * EPO_cent_0
    k_syn_EPO    <- k_deg_EPO * R_0_EPO + k_int_EPO * EPO_rb_0

    # Endogenous G-CSF steady state (Supplement Eq. A.50, A.52)
    GCSF_fil_cent_0 <- v_central_filgrastim * C_GCSF_cent_ref
    GCSF_fil_peri_0 <- v_central_filgrastim * (k_12_F / k_21_F) * C_GCSF_cent_ref
    P_GCSF_ref      <- GCSF_fil_cent_0 * (k_unspecific_F + v_max_GRA_F / (k_m_GRA_F + GCSF_fil_cent_0))

    # =========================================================================
    # 2. Initial conditions (all non-zero steady-state pools)
    # =========================================================================
    S(0)   <- S_nor
    BE(0)  <- BE_nor
    CE(0)  <- CE_nor
    PEB(0) <- PEB_nor
    MEB_1(0)  <- MEB_i_nor
    MEB_2(0)  <- MEB_i_nor
    MEB_3(0)  <- MEB_i_nor
    MEB_4(0)  <- MEB_i_nor
    MEB_5(0)  <- MEB_i_nor
    MEB_6(0)  <- MEB_i_nor
    MEB_7(0)  <- MEB_i_nor
    MEB_8(0)  <- MEB_i_nor
    MEB_9(0)  <- MEB_i_nor
    MEB_10(0) <- MEB_i_nor
    MEB_11(0) <- MEB_i_nor
    MEB_12(0) <- MEB_i_nor
    MEB_13(0) <- MEB_i_nor
    MEB_14(0) <- MEB_i_nor
    MEB_15(0) <- MEB_i_nor
    RET(0) <- RET_nor
    ERY_age_1(0)  <- ERY_age_i_nor
    ERY_age_2(0)  <- ERY_age_i_nor
    ERY_age_3(0)  <- ERY_age_i_nor
    ERY_age_4(0)  <- ERY_age_i_nor
    ERY_age_5(0)  <- ERY_age_i_nor
    ERY_age_6(0)  <- ERY_age_i_nor
    ERY_age_7(0)  <- ERY_age_i_nor
    ERY_age_8(0)  <- ERY_age_i_nor
    ERY_age_9(0)  <- ERY_age_i_nor
    ERY_age_10(0) <- ERY_age_i_nor
    ERY_rnd(0)    <- ERY_rnd_nor

    EPO_cent(0) <- EPO_cent_0
    EPO_peri(0) <- EPO_peri_0
    EPO_rb(0)   <- EPO_rb_0
    EPO_R(0)    <- R_0_EPO

    CG(0)  <- CG_nor
    PGB(0) <- PGB_nor
    G4_1(0) <- G4_i_nor
    G4_2(0) <- G4_i_nor
    G4_3(0) <- G4_i_nor
    G4_4(0) <- G4_i_nor
    G4_5(0) <- G4_i_nor
    G5_1(0) <- G5_i_nor
    G5_2(0) <- G5_i_nor
    G5_3(0) <- G5_i_nor
    G5_4(0) <- G5_i_nor
    G5_5(0) <- G5_i_nor
    G6_1(0) <- G6_1_nor
    G6_2(0) <- G6_2_nor
    G6_3(0) <- G6_3_nor
    G6_4(0) <- G6_4_nor
    G6_5(0) <- G6_5_nor
    GRA(0) <- GRA_nor

    GCSF_fil_cent(0) <- GCSF_fil_cent_0
    GCSF_fil_peri(0) <- GCSF_fil_peri_0
    GCSF_fil_del1(0) <- 1 / D_GCSF_F
    GCSF_fil_del2(0) <- 1 / D_GCSF_F
    GCSF_fil_del3(0) <- 1 / D_GCSF_F
    GCSF_fil_del4(0) <- 1 / D_GCSF_F

    # =========================================================================
    # 3. Aggregate lineage pools & relative bone-marrow contents
    # =========================================================================
    MEB_total <- MEB_1 + MEB_2 + MEB_3 + MEB_4 + MEB_5 + MEB_6 + MEB_7 + MEB_8 +
               MEB_9 + MEB_10 + MEB_11 + MEB_12 + MEB_13 + MEB_14 + MEB_15
    ERY_age_total <- ERY_age_1 + ERY_age_2 + ERY_age_3 + ERY_age_4 + ERY_age_5 +
                   ERY_age_6 + ERY_age_7 + ERY_age_8 + ERY_age_9 + ERY_age_10
    ERY_total <- ERY_age_total + ERY_rnd
    G4_total  <- G4_1 + G4_2 + G4_3 + G4_4 + G4_5
    G5_total  <- G5_1 + G5_2 + G5_3 + G5_4 + G5_5
    G6_total  <- G6_1 + G6_2 + G6_3 + G6_4 + G6_5
    MGB_total <- G4_total + G5_total + G6_total

    CS_rel <- max(S / S_nor, 1e-12)
    CE_rel <- max((BE + CE + PEB + MEB_total) / (BE_nor + CE_nor + PEB_nor + MEB_nor), 1e-12)
    CG_rel <- max((CG + PGB + MGB_total) / (CG_nor + PGB_nor + MGB_nor), 1e-12)

    # =========================================================================
    # 4. Chemotherapy 4-stage delay cascades (Supplement Eq. A.5-A.6)
    # =========================================================================
    d/dt(CX_bm_1) <- -k_Delay_bm * CX_bm_1
    d/dt(CX_bm_2) <-  k_Delay_bm * (CX_bm_1 - CX_bm_2)
    d/dt(CX_bm_3) <-  k_Delay_bm * (CX_bm_2 - CX_bm_3)
    d/dt(CX_bm_4) <-  k_Delay_bm * (CX_bm_3 - CX_bm_4)
    Psi_bm <- max(k_Delay_bm * CX_bm_4, 0)

    d/dt(CX_ly_1) <- -k_Delay_ly * CX_ly_1
    d/dt(CX_ly_2) <-  k_Delay_ly * (CX_ly_1 - CX_ly_2)
    d/dt(CX_ly_3) <-  k_Delay_ly * (CX_ly_2 - CX_ly_3)
    d/dt(CX_ly_4) <-  k_Delay_ly * (CX_ly_3 - CX_ly_4)
    Psi_ly <- max(k_Delay_ly * CX_ly_4, 0)

    # =========================================================================
    # 5. Common stem cell compartment S (Supplement Eq. A.8-A.12)
    # =========================================================================
    theta_S <- ifelse(CS_rel <= 1, 2 / (CS_rel^0.6), 2)
    p_self  <- prob_self_renewal_half_range * tanh(
      -theta_S * (CS_rel - 1) - gain_feedback_self_renewal_erythroid * (CE_rel - 1) - gain_feedback_self_renewal_granuloid * (CG_rel - 1)
    ) + 0.5

    x_bm <- sf_proliferation_feedback_erythroid * log(CE_rel) + sf_proliferation_feedback_granulopoietic * log(CG_rel) +
            sf_proliferation_feedback_stem_cell * ifelse(CS_rel <= 1, log(CS_rel), CS_rel - 1)

    y_S <- -(1 / (2 * log(2))) * (
      log((a_S_int - a_S_max) / (a_S_min - a_S_int)) -
      log((a_S_nor - a_S_max) / (a_S_min - a_S_nor))
    ) * x_bm + 0.5 * log((a_S_nor - a_S_max) / (a_S_min - a_S_nor))
    a_S <- a_S_min + (a_S_max - a_S_min) / (1 + exp(min(max(2 * y_S, -50), 50)))

    y_BE <- -(1 / (2 * log(2))) * (
      log((a_BE_int - a_BE_max) / (a_BE_min - a_BE_int)) -
      log((a_BE_nor - a_BE_max) / (a_BE_min - a_BE_nor))
    ) * x_bm + 0.5 * log((a_BE_nor - a_BE_max) / (a_BE_min - a_BE_nor))
    a_BE <- a_BE_min + (a_BE_max - a_BE_min) / (1 + exp(min(max(2 * y_BE, -50), 50)))

    y_CG <- -(1 / (2 * log(2))) * (
      log((a_CG_int - a_CG_max) / (a_CG_min - a_CG_int)) -
      log((a_CG_nor - a_CG_max) / (a_CG_min - a_CG_nor))
    ) * x_bm + 0.5 * log((a_CG_nor - a_CG_max) / (a_CG_min - a_CG_nor))
    a_CG <- a_CG_min + (a_CG_max - a_CG_min) / (1 + exp(min(max(2 * y_CG, -50), 50)))

    d/dt(S) <- (2 * p_self - 1) * S * a_S / cycle_duration_stem_cell - kkill_stem_cell * Psi_bm * S
    S_out   <- 2 * (1 - p_self) * S * a_S / cycle_duration_stem_cell

    # =========================================================================
    # 6. Active cytokine signals & Pegfilgrastim/Filgrastim competition
    # =========================================================================
    C_EPO_int_rel      <- max(EPO_rb / EPO_rb_0, 0)
    C_GCSF_fil_rel     <- max(GCSF_fil_cent / GCSF_fil_cent_0, 0)
    C_GCSF_fil_rel_del <- max(D_GCSF_F * GCSF_fil_del4, 0)
    C_GCSF_peg_rel     <- max(GCSF_peg_cent, 0)
    C_GCSF_peg_rel_del <- max(D_GCSF_P * GCSF_peg_del4, 0)

    # Zero-derivative solver guard when Pegfilgrastim is absent: x^b with
    # b = 0.0396-0.1026 has an infinite derivative at x = 0 that stalls LSODA.
    peg_on        <- ifelse(C_GCSF_peg_rel_del > 1e-12, 1, 0)
    c_peg_safe    <- ifelse(C_GCSF_peg_rel_del > 1e-12, C_GCSF_peg_rel_del, 1)
    peg_fil_ratio <- ifelse(
      C_GCSF_peg_rel_del > 1e-12,
      C_GCSF_peg_rel_del / max(C_GCSF_fil_rel_del, 1e-12),
      1
    )
    omega_P <- ifelse(
      peg_on > 0.5,
      1 - exp(-log(1 / (1 - f_weight_pegfilgrastim_ref)) * (peg_fil_ratio^pow_peg_fil_ratio)),
      0
    )

    # G-CSF delay factor on erythroid CE transit time (Eqs. 14-16 / A.14-A.15)
    Z_T_CE_Fil <- T_CEF_max - (T_CEF_max - T_CEF_min) * exp(
      -log((T_CEF_max - T_CEF_min) / (T_CEF_max - T_CEF_nor)) * (C_GCSF_fil_rel_del^T_CEF_b)
    )
    Z_T_CE_Peg <- ifelse(
      peg_on > 0.5,
      T_CEP_max - (T_CEP_max - T_CEP_min) * exp(
        -log((T_CEP_max - T_CEP_min) / (T_CEP_max - T_CEP_nor)) * (c_peg_safe^T_CEP_b)
      ),
      T_CEP_min
    )
    F_T_GCSF <- omega_P * Z_T_CE_Peg + (1 - omega_P) * Z_T_CE_Fil

    # =========================================================================
    # 7. Erythropoiesis lineage (Supplement A.6)
    # =========================================================================
    A_BE <- A_BE_max - (A_BE_max - A_BE_min) * exp(
      -log((A_BE_max - A_BE_min) / (A_BE_max - A_BE_nor)) * (C_EPO_int_rel^A_BE_b)
    )
    T_BE <- T_BE_max - (T_BE_max - T_BE_min) * exp(
      -log((T_BE_max - T_BE_min) / (T_BE_max - T_BE_nor)) * (C_EPO_int_rel^T_BE_b)
    )
    A_BE_in  <- ifelse(abs(A_BE - 1) < 1e-6, log(2) * (1 + 0.5 * (A_BE - 1)), (A_BE - 1) / (log(max(A_BE, 1e-12)) / log(2)))
    A_BE_out <- A_BE / A_BE_in
    d/dt(BE) <- f_commit_erythroid * S_out * A_BE_in - BE * a_BE / T_BE - kkill_bfu_e * Psi_bm * BE
    BE_out   <- BE * A_BE_out * a_BE / T_BE

    A_CE <- A_CE_max - (A_CE_max - A_CE_min) * exp(
      -log((A_CE_max - A_CE_min) / (A_CE_max - A_CE_nor)) * (C_EPO_int_rel^A_CE_b)
    )
    T_CE <- (T_CE_max - (T_CE_max - T_CE_min) * exp(
      -log((T_CE_max - T_CE_min) / (T_CE_max - T_CE_nor)) * (C_EPO_int_rel^T_CE_b)
    )) * F_T_GCSF
    A_CE_in  <- ifelse(abs(A_CE - 1) < 1e-6, log(2) * (1 + 0.5 * (A_CE - 1)), (A_CE - 1) / (log(max(A_CE, 1e-12)) / log(2)))
    A_CE_out <- A_CE / A_CE_in
    d/dt(CE) <- BE_out * A_CE_in - CE / T_CE - kkill_cfu_e * Psi_bm * CE
    CE_out   <- CE * A_CE_out / T_CE

    A_PEB <- A_PEB_max - (A_PEB_max - A_PEB_min) * exp(
      -log((A_PEB_max - A_PEB_min) / (A_PEB_max - A_PEB_nor)) * (C_EPO_int_rel^A_PEB_b)
    )
    T_PEB <- T_PEB_max - (T_PEB_max - T_PEB_min) * exp(
      -log((T_PEB_max - T_PEB_min) / (T_PEB_max - T_PEB_nor)) * (C_EPO_int_rel^T_PEB_b)
    )
    A_PEB_in  <- ifelse(abs(A_PEB - 1) < 1e-6, log(2) * (1 + 0.5 * (A_PEB - 1)), (A_PEB - 1) / (log(max(A_PEB, 1e-12)) / log(2)))
    A_PEB_out <- A_PEB / A_PEB_in
    d/dt(PEB) <- CE_out * A_PEB_in - PEB / T_PEB - k_PEB * Psi_bm * PEB
    PEB_out   <- PEB * A_PEB_out / T_PEB

    T_MEB <- T_MEB_max - (T_MEB_max - T_MEB_min) * exp(
      -log((T_MEB_max - T_MEB_min) / (T_MEB_max - T_MEB_nor)) * (C_EPO_int_rel^T_MEB_b)
    )
    k_MEB_tr <- 15 / T_MEB
    d/dt(MEB_1)  <- PEB_out           - k_MEB_tr * MEB_1  - k_MEB * Psi_bm * MEB_1
    d/dt(MEB_2)  <- k_MEB_tr * MEB_1  - k_MEB_tr * MEB_2  - k_MEB * Psi_bm * MEB_2
    d/dt(MEB_3)  <- k_MEB_tr * MEB_2  - k_MEB_tr * MEB_3  - k_MEB * Psi_bm * MEB_3
    d/dt(MEB_4)  <- k_MEB_tr * MEB_3  - k_MEB_tr * MEB_4  - k_MEB * Psi_bm * MEB_4
    d/dt(MEB_5)  <- k_MEB_tr * MEB_4  - k_MEB_tr * MEB_5  - k_MEB * Psi_bm * MEB_5
    d/dt(MEB_6)  <- k_MEB_tr * MEB_5  - k_MEB_tr * MEB_6  - k_MEB * Psi_bm * MEB_6
    d/dt(MEB_7)  <- k_MEB_tr * MEB_6  - k_MEB_tr * MEB_7  - k_MEB * Psi_bm * MEB_7
    d/dt(MEB_8)  <- k_MEB_tr * MEB_7  - k_MEB_tr * MEB_8  - k_MEB * Psi_bm * MEB_8
    d/dt(MEB_9)  <- k_MEB_tr * MEB_8  - k_MEB_tr * MEB_9  - k_MEB * Psi_bm * MEB_9
    d/dt(MEB_10) <- k_MEB_tr * MEB_9  - k_MEB_tr * MEB_10 - k_MEB * Psi_bm * MEB_10
    d/dt(MEB_11) <- k_MEB_tr * MEB_10 - k_MEB_tr * MEB_11 - k_MEB * Psi_bm * MEB_11
    d/dt(MEB_12) <- k_MEB_tr * MEB_11 - k_MEB_tr * MEB_12 - k_MEB * Psi_bm * MEB_12
    d/dt(MEB_13) <- k_MEB_tr * MEB_12 - k_MEB_tr * MEB_13 - k_MEB * Psi_bm * MEB_13
    d/dt(MEB_14) <- k_MEB_tr * MEB_13 - k_MEB_tr * MEB_14 - k_MEB * Psi_bm * MEB_14
    d/dt(MEB_15) <- k_MEB_tr * MEB_14 - k_MEB_tr * MEB_15 - k_MEB * Psi_bm * MEB_15
    MEB_out <- k_MEB_tr * MEB_15

    T_RET     <- T_MEB_nor + T_RET_nor - T_MEB
    d/dt(RET) <- MEB_out - RET / T_RET - k_RET * Psi_bm * RET
    RET_out   <- RET / T_RET

    s_ERY     <- exp((RET_out / RET_out_nor)^2 * log(s_ERY_nor))
    k_ERY_age <- 10 / T_ERY_age
    d/dt(ERY_age_1)  <- s_ERY * RET_out       - k_ERY_age * ERY_age_1
    d/dt(ERY_age_2)  <- k_ERY_age * ERY_age_1 - k_ERY_age * ERY_age_2
    d/dt(ERY_age_3)  <- k_ERY_age * ERY_age_2 - k_ERY_age * ERY_age_3
    d/dt(ERY_age_4)  <- k_ERY_age * ERY_age_3 - k_ERY_age * ERY_age_4
    d/dt(ERY_age_5)  <- k_ERY_age * ERY_age_4 - k_ERY_age * ERY_age_5
    d/dt(ERY_age_6)  <- k_ERY_age * ERY_age_5 - k_ERY_age * ERY_age_6
    d/dt(ERY_age_7)  <- k_ERY_age * ERY_age_6 - k_ERY_age * ERY_age_7
    d/dt(ERY_age_8)  <- k_ERY_age * ERY_age_7 - k_ERY_age * ERY_age_8
    d/dt(ERY_age_9)  <- k_ERY_age * ERY_age_8 - k_ERY_age * ERY_age_9
    d/dt(ERY_age_10) <- k_ERY_age * ERY_age_9 - k_ERY_age * ERY_age_10
    d/dt(ERY_rnd)    <- (1 - s_ERY) * RET_out - ERY_rnd / T_ERY_rnd

    # =========================================================================
    # 8. Endogenous EPO production & EPO PK/TMDD (Supplement pp. 11-14)
    # =========================================================================
    S_O2_art   <- 100 / ((P50_O2 / P_A_O2_nor)^hill_O2 + 1)
    S_O2_nor   <- S_O2_art - diff_so2_arteriovenous
    P_t_O2_nor <- P50_O2 * (S_O2_nor / (100 - S_O2_nor))^(1 / hill_O2)
    S_O2       <- min(max(S_O2_art - diff_so2_arteriovenous * (RET_nor + ERY_nor) / max(RET + ERY_total, 1e-12), 0.001), 99.999)
    P_t_O2     <- P50_O2 * (S_O2 / (100 - S_O2))^(1 / hill_O2)
    EPO_prod   <- P_endo_max_EPO * exp(-b_EPO * P_t_O2 / P_t_O2_nor)

    d/dt(EPO_sc)    <- -(k_a_F + k_sc_lymph_EPO + k_e_F) * EPO_sc
    d/dt(EPO_F1)    <- k_a_F * EPO_sc - k_Delay_F * EPO_F1
    d/dt(EPO_F2)    <- k_Delay_F * (EPO_F1 - EPO_F2)
    d/dt(EPO_F3)    <- k_Delay_F * (EPO_F2 - EPO_F3)
    d/dt(EPO_F4)    <- k_Delay_F * (EPO_F3 - EPO_F4)
    d/dt(EPO_L1)    <- k_sc_lymph_EPO * EPO_sc - k_Delay_L * EPO_L1
    d/dt(EPO_L2)    <- k_Delay_L * (EPO_L1 - EPO_L2)
    d/dt(EPO_L3)    <- k_Delay_L * (EPO_L2 - EPO_L3)
    d/dt(EPO_L4)    <- k_Delay_L * (EPO_L3 - EPO_L4)
    d/dt(EPO_lymph) <- k_Delay_L * EPO_L4 - (k_a_L + kel_lymph) * EPO_lymph

    EPO_exogen_sc <- k_a_L * EPO_lymph + k_Delay_F * EPO_F4
    R_rel <- (w_RET * RET + w_MEB * MEB_total + w_PEB * PEB + sf_epor_density_cfu_e * CE + sf_epor_density_bfu_e * BE) /
             (w_RET * RET_nor + w_MEB * MEB_nor + w_PEB * PEB_nor + sf_epor_density_cfu_e * CE_nor + sf_epor_density_bfu_e * BE_nor)

    d/dt(EPO_cent) <- P_EPO_endo_0 * EPO_prod - k_on_EPO * EPO_R * EPO_cent + k_off_EPO * EPO_rb -
                      k_el_EPO * EPO_cent - k_12_EPO * EPO_cent + k_21_EPO * EPO_peri + EPO_exogen_sc
    d/dt(EPO_peri) <- k_12_EPO * EPO_cent - k_21_EPO * EPO_peri
    d/dt(EPO_rb)   <- k_on_EPO * EPO_R * EPO_cent - (k_off_EPO + k_int_EPO) * EPO_rb
    d/dt(EPO_R)    <- k_off_EPO * EPO_rb - k_on_EPO * EPO_R * EPO_cent - k_deg_EPO * EPO_R + k_syn_EPO * R_rel

    # =========================================================================
    # 9. Granulopoiesis lineage (Supplement A.7, Eqs. A.28-A.44)
    # =========================================================================
    A_CG_F <- A_CG_F_max - (A_CG_F_max - A_CG_F_min) * exp(
      -log((A_CG_F_max - A_CG_F_min) / (A_CG_F_max - A_CG_F_nor)) * (C_GCSF_fil_rel_del^A_CG_F_b)
    )
    A_CG_P <- ifelse(
      peg_on > 0.5,
      A_CG_P_max - (A_CG_P_max - A_CG_P_min) * exp(
        -log((A_CG_P_max - A_CG_P_min) / (A_CG_P_max - A_CG_P_nor)) * (c_peg_safe^A_CG_P_b)
      ),
      A_CG_P_min
    )
    A_CG <- omega_P * A_CG_P + (1 - omega_P) * A_CG_F

    T_CG_F <- T_CG_F_max - (T_CG_F_max - T_CG_F_min) * exp(
      -log((T_CG_F_max - T_CG_F_min) / (T_CG_F_max - T_CG_F_nor)) * (C_GCSF_fil_rel_del^T_CG_F_b)
    )
    T_CG_P <- ifelse(
      peg_on > 0.5,
      T_CG_P_max - (T_CG_P_max - T_CG_P_min) * exp(
        -log((T_CG_P_max - T_CG_P_min) / (T_CG_P_max - T_CG_P_nor)) * (c_peg_safe^T_CG_P_b)
      ),
      T_CG_P_min
    )
    T_CG <- omega_P * T_CG_P + (1 - omega_P) * T_CG_F

    A_CG_in  <- ifelse(abs(A_CG - 1) < 1e-6, log(2) * (1 + 0.5 * (A_CG - 1)), (A_CG - 1) / (log(max(A_CG, 1e-12)) / log(2)))
    A_CG_out <- A_CG / A_CG_in
    d/dt(CG) <- f_commit_myeloid * S_out * A_CG_in - CG * a_CG / T_CG - kkill_cfu_gm * Psi_bm * CG
    CG_out   <- CG * A_CG_out * a_CG / T_CG

    A_PGB_F <- A_PGB_F_max - (A_PGB_F_max - A_PGB_F_min) * exp(
      -log((A_PGB_F_max - A_PGB_F_min) / (A_PGB_F_max - A_PGB_F_nor)) * (C_GCSF_fil_rel_del^A_PGB_F_b)
    )
    A_PGB_P <- ifelse(
      peg_on > 0.5,
      A_PGB_P_max - (A_PGB_P_max - A_PGB_P_min) * exp(
        -log((A_PGB_P_max - A_PGB_P_min) / (A_PGB_P_max - A_PGB_P_nor)) * (c_peg_safe^A_PGB_P_b)
      ),
      A_PGB_P_min
    )
    A_PGB <- omega_P * A_PGB_P + (1 - omega_P) * A_PGB_F

    T_PGB_F <- T_PGB_F_max - (T_PGB_F_max - T_PGB_F_min) * exp(
      -log((T_PGB_F_max - T_PGB_F_min) / (T_PGB_F_max - T_PGB_F_nor)) * (C_GCSF_fil_rel_del^T_PGB_F_b)
    )
    T_PGB_P <- ifelse(
      peg_on > 0.5,
      T_PGB_P_max - (T_PGB_P_max - T_PGB_P_min) * exp(
        -log((T_PGB_P_max - T_PGB_P_min) / (T_PGB_P_max - T_PGB_P_nor)) * (c_peg_safe^T_PGB_P_b)
      ),
      T_PGB_P_min
    )
    T_PGB <- omega_P * T_PGB_P + (1 - omega_P) * T_PGB_F

    A_PGB_in  <- ifelse(abs(A_PGB - 1) < 1e-6, log(2) * (1 + 0.5 * (A_PGB - 1)), (A_PGB - 1) / (log(max(A_PGB, 1e-12)) / log(2)))
    A_PGB_out <- A_PGB / A_PGB_in
    d/dt(PGB) <- CG_out * A_PGB_in - PGB / T_PGB - k_PGB * Psi_bm * PGB
    PGB_out   <- PGB * A_PGB_out / T_PGB

    T_G4_F <- T_G4_F_max - (T_G4_F_max - T_G4_F_min) * exp(
      -log((T_G4_F_max - T_G4_F_min) / (T_G4_F_max - T_G4_F_nor)) * (C_GCSF_fil_rel_del^T_G4_F_b)
    )
    T_G4_P <- ifelse(
      peg_on > 0.5,
      T_G4_P_max - (T_G4_P_max - T_G4_P_min) * exp(
        -log((T_G4_P_max - T_G4_P_min) / (T_G4_P_max - T_G4_P_nor)) * (c_peg_safe^T_G4_P_b)
      ),
      T_G4_P_min
    )
    T_G4    <- omega_P * T_G4_P + (1 - omega_P) * T_G4_F
    k_G4_tr <- 5 / T_G4
    d/dt(G4_1) <- PGB_out        - k_G4_tr * G4_1 - k_MGB * Psi_bm * G4_1
    d/dt(G4_2) <- k_G4_tr * G4_1 - k_G4_tr * G4_2 - k_MGB * Psi_bm * G4_2
    d/dt(G4_3) <- k_G4_tr * G4_2 - k_G4_tr * G4_3 - k_MGB * Psi_bm * G4_3
    d/dt(G4_4) <- k_G4_tr * G4_3 - k_G4_tr * G4_4 - k_MGB * Psi_bm * G4_4
    d/dt(G4_5) <- k_G4_tr * G4_4 - k_G4_tr * G4_5 - k_MGB * Psi_bm * G4_5
    G4_out <- k_G4_tr * G4_5

    T_G5_F <- T_G5_F_max - (T_G5_F_max - T_G5_F_min) * exp(
      -log((T_G5_F_max - T_G5_F_min) / (T_G5_F_max - T_G5_F_nor)) * (C_GCSF_fil_rel_del^T_G5_F_b)
    )
    T_G5_P <- ifelse(
      peg_on > 0.5,
      T_G5_P_max - (T_G5_P_max - T_G5_P_min) * exp(
        -log((T_G5_P_max - T_G5_P_min) / (T_G5_P_max - T_G5_P_nor)) * (c_peg_safe^T_G5_P_b)
      ),
      T_G5_P_min
    )
    T_G5    <- omega_P * T_G5_P + (1 - omega_P) * T_G5_F
    k_G5_tr <- 5 / T_G5
    d/dt(G5_1) <- G4_out         - k_G5_tr * G5_1 - k_MGB * Psi_bm * G5_1
    d/dt(G5_2) <- k_G5_tr * G5_1 - k_G5_tr * G5_2 - k_MGB * Psi_bm * G5_2
    d/dt(G5_3) <- k_G5_tr * G5_2 - k_G5_tr * G5_3 - k_MGB * Psi_bm * G5_3
    d/dt(G5_4) <- k_G5_tr * G5_3 - k_G5_tr * G5_4 - k_MGB * Psi_bm * G5_4
    d/dt(G5_5) <- k_G5_tr * G5_4 - k_G5_tr * G5_5 - k_MGB * Psi_bm * G5_5
    G5_out <- k_G5_tr * G5_5

    A_G6_F <- A_G6_F_max - (A_G6_F_max - A_G6_F_min) * exp(
      -log((A_G6_F_max - A_G6_F_min) / (A_G6_F_max - A_G6_F_nor)) * (C_GCSF_fil_rel_del^A_G6_F_b)
    )
    A_G6_P <- ifelse(
      peg_on > 0.5,
      A_G6_P_max - (A_G6_P_max - A_G6_P_min) * exp(
        -log((A_G6_P_max - A_G6_P_min) / (A_G6_P_max - A_G6_P_nor)) * (c_peg_safe^A_G6_P_b)
      ),
      A_G6_P_min
    )
    A_G6      <- omega_P * A_G6_P + (1 - omega_P) * A_G6_F
    A_G6_step <- max(A_G6, 1e-12)^(1 / 5)

    T_G6_F <- T_G6_F_max - (T_G6_F_max - T_G6_F_min) * exp(
      -log((T_G6_F_max - T_G6_F_min) / (T_G6_F_max - T_G6_F_nor)) * (C_GCSF_fil_rel_del^T_G6_F_b)
    )
    T_G6_P <- ifelse(
      peg_on > 0.5,
      T_G6_P_max - (T_G6_P_max - T_G6_P_min) * exp(
        -log((T_G6_P_max - T_G6_P_min) / (T_G6_P_max - T_G6_P_nor)) * (c_peg_safe^T_G6_P_b)
      ),
      T_G6_P_min
    )
    T_G6    <- omega_P * T_G6_P + (1 - omega_P) * T_G6_F
    k_G6_tr <- 5 / T_G6
    d/dt(G6_1) <- G5_out                     - k_G6_tr * G6_1 - k_MGB * Psi_bm * G6_1
    d/dt(G6_2) <- A_G6_step * k_G6_tr * G6_1 - k_G6_tr * G6_2 - k_MGB * Psi_bm * G6_2
    d/dt(G6_3) <- A_G6_step * k_G6_tr * G6_2 - k_G6_tr * G6_3 - k_MGB * Psi_bm * G6_3
    d/dt(G6_4) <- A_G6_step * k_G6_tr * G6_3 - k_G6_tr * G6_4 - k_MGB * Psi_bm * G6_4
    d/dt(G6_5) <- A_G6_step * k_G6_tr * G6_4 - k_G6_tr * G6_5 - k_MGB * Psi_bm * G6_5
    MGB_out <- A_G6_step * k_G6_tr * G6_5

    T_GRA     <- T_GRA_nor * (1 + T_GRA_pred * CONMED_STEROID)
    d/dt(GRA) <- MGB_out - GRA / T_GRA

    # =========================================================================
    # 10. G-CSF PK & 4-stage action delays (Supplement Eqs. A.45-A.52)
    # =========================================================================
    G_prod_arg  <- max((sf_gcsf_production_g6 * G6_total + w_GRA * GRA) / (sf_gcsf_production_g6 * G6_nor + w_GRA * GRA_nor), 0)
    P_GCSF_endo <- P_endo_min_GCSF - (P_endo_min_GCSF - P_endo_max_GCSF) * exp(
      -log((P_endo_min_GCSF - P_endo_max_GCSF) / (P_endo_min_GCSF - P_endo_nor_GCSF)) * (G_prod_arg^P_endo_b_GCSF)
    )

    d/dt(GCSF_fil_sc1)  <- -k_sc_F * GCSF_fil_sc1 - v_max_F * GCSF_fil_sc1 / (k_m_F + GCSF_fil_sc1)
    d/dt(GCSF_fil_sc2)  <-  k_sc_F * (GCSF_fil_sc1 - GCSF_fil_sc2)
    d/dt(GCSF_fil_cent) <-  P_GCSF_ref * P_GCSF_endo + k_sc_F * GCSF_fil_sc2 -
                            k_unspecific_F * GCSF_fil_cent - k_12_F * GCSF_fil_cent + k_21_F * GCSF_fil_peri -
                            (v_max_GRA_F * GCSF_fil_cent / (k_m_GRA_F + GCSF_fil_cent)) * (GRA / GRA_nor)
    d/dt(GCSF_fil_peri) <-  k_12_F * GCSF_fil_cent - k_21_F * GCSF_fil_peri
    d/dt(GCSF_fil_del1) <-  C_GCSF_fil_rel - D_GCSF_F * GCSF_fil_del1
    d/dt(GCSF_fil_del2) <-  D_GCSF_F * (GCSF_fil_del1 - GCSF_fil_del2)
    d/dt(GCSF_fil_del3) <-  D_GCSF_F * (GCSF_fil_del2 - GCSF_fil_del3)
    d/dt(GCSF_fil_del4) <-  D_GCSF_F * (GCSF_fil_del3 - GCSF_fil_del4)

    d/dt(GCSF_peg_sc1)  <- -k_sc_P * GCSF_peg_sc1 - v_max_P * GCSF_peg_sc1 / (k_m_P + GCSF_peg_sc1)
    d/dt(GCSF_peg_sc2)  <-  k_sc_P * (GCSF_peg_sc1 - GCSF_peg_sc2)
    d/dt(GCSF_peg_cent) <-  k_sc_P * GCSF_peg_sc2 -
                            kel_pegfilgrastim * GCSF_peg_cent - k_12_P * GCSF_peg_cent + k_21_P * GCSF_peg_peri -
                            (v_max_GRA_P * GCSF_peg_cent / (k_m_GRA_P + GCSF_peg_cent)) * (GRA / GRA_nor)
    d/dt(GCSF_peg_peri) <-  k_12_P * GCSF_peg_cent - k_21_P * GCSF_peg_peri
    d/dt(GCSF_peg_del1) <-  C_GCSF_peg_rel - D_GCSF_P * GCSF_peg_del1
    d/dt(GCSF_peg_del2) <-  D_GCSF_P * (GCSF_peg_del1 - GCSF_peg_del2)
    d/dt(GCSF_peg_del3) <-  D_GCSF_P * (GCSF_peg_del2 - GCSF_peg_del3)
    d/dt(GCSF_peg_del4) <-  D_GCSF_P * (GCSF_peg_del3 - GCSF_peg_del4)

    # =========================================================================
    # 11. Derived observables (relative lineage counts, ANC, WBC, HB, cytokines)
    # =========================================================================
    S_rel          <- S / S_nor
    BE_rel         <- BE / BE_nor
    CE_rel         <- CE / CE_nor
    PEB_rel        <- PEB / PEB_nor
    MEB_rel        <- MEB_total / MEB_nor
    RET_rel        <- RET / RET_nor
    ERY_rel        <- ERY_total / ERY_nor
    CG_rel         <- CG / CG_nor
    PGB_rel        <- PGB / PGB_nor
    MGB_rel        <- MGB_total / MGB_nor
    ANC_rel        <- GRA / GRA_nor
    ANC            <- 4000 * GRA / GRA_nor                                      # cells/uL (Supp Eq. A.7, c_GRA = 4000)
    WBC            <- 3000 * exp(-coef_toxicity_lymphocyte * Psi_ly) + 4000 * GRA / GRA_nor         # cells/uL (Supp Eq. A.7, c_LY = 3000)
    HB             <- HB_nor * (RET + ERY_total) / (RET_nor + ERY_nor)            # g/dL (Table A.5, HB_nor = 13.5)
    EPO_serum      <- EPO_cent / EPO_Vc                                         # IU/L
    GCSF_fil_serum <- GCSF_fil_cent / v_central_filgrastim                                      # ug/L
    GCSF_peg_serum <- GCSF_peg_cent / v_central_pegfilgrastim                                      # ug/L
  })
}
