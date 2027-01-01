Nakada_2026_rituximab_qsp <- function() {
  description <- paste(
    "QSP. B cell differentiation (BCD) and rituximab minimal-PBPK /",
    "glucocorticoid PK/PD model in adult patients with rheumatoid arthritis",
    "(Nakada & Mager 2026). 45 ODE states spanning (1) linear minimal-PBPK",
    "of rituximab (RTX) across serum, tight tissue, leaky tissue, lymph, and",
    "bone marrow, (2) linear/saturable PK of concomitant glucocorticoids",
    "(intravenous methylprednisolone sodium succinate prodrug/MP, intravenous",
    "free prednisolone fPNL, and oral prednisone PNS), (3) B cell",
    "differentiation from bone marrow pro-B cells through pre-B, immature,",
    "transitional, naive, memory, plasmablast, and plasma cell subsets across",
    "bone marrow, systemic peripheral blood, and secondary lymphoid organs",
    "(SLOs) with homeostatic autofeedback and baseline IL-6/IL-6R modulation,",
    "and (4) CD20-RTX binding and FcgammaR-mediated degradation/internalization",
    "driving CD20+ B cell depletion alongside glucocorticoid-mediated CD19+",
    "cytotoxicity and bone-marrow differentiation rebound. Doses for all four",
    "drugs are entered in nmol (RTX -> plasma, MP prodrug -> mp_pro,",
    "fPNL -> fpnl_pl, PNS -> pns_abs). Deterministic QSP model: no IIV or",
    "residual-error block is encoded; parameter variability for virtual",
    "population simulations is applied over the published Table S4 system",
    "parameter ranges.",
    sep = " "
  )

  reference <- paste(
    "Nakada T, Mager DE. B Cell Differentiation Model for Identifying",
    "Predictors of Responses to Rituximab-Mediated B Cell Depletion in",
    "Rheumatic Diseases. CPT Pharmacometrics Syst Pharmacol.",
    "2026;15(1):e70151. doi:10.1002/psp4.70151. PMID 41288276,",
    "PMCID PMC12823323. Equations and parameters verified against",
    "Supporting Information Data S1 (Supplemental Methods S1-S2, Tables S1-S4)",
    "and the authors' deposited MATLAB SimBiology project",
    "DataS1_simbiologyR2024b.sbproj (Supporting Information Data S2,",
    "model Bcell_RA_2025Oct).",
    sep = " "
  )

  vignette <- "Nakada_2026_rituximab_qsp"

  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "ug/mL"
  )

  dosing <- c("plasma", "mp_pro", "fpnl_pl", "pns_abs")

  # Canonical mPBPK states (plasma, tight, leaky, lymph) hold RTX amounts;
  # the remaining 41 mechanistic states (RTX bone marrow, glucocorticoid PK,
  # B cell subsets, CD20-RTX complexes, and transduction signals) are
  # paper-specific QSP states.
  paper_specific_compartments <- c(
    "rtx_bm",
    "mp_pro",
    "mp_pl",
    "mp_bm",
    "mp_pe",
    "fpnl_pl",
    "fpnl_bm",
    "fpnl_pe",
    "pns_abs",
    "pns_tr",
    "pns_pl",
    "pns_bm",
    "pns_pe",
    "b_prob_bm",
    "b_preb_bm",
    "b_ib_bm",
    "b_tb1_bm",
    "b_tb2_bm",
    "b_nb_bm",
    "b_mb_bm",
    "b_pb_bm",
    "b_pc_bm",
    "b_tb_s",
    "b_nb_s",
    "b_mb_s",
    "b_pb_s",
    "b_pc_s",
    "b_mb_slo",
    "b_pb_slo",
    "b_pc_slo",
    "rc_preb_bm",
    "rc_ib_bm",
    "rc_tb1_bm",
    "rc_nb_bm",
    "rc_mb_bm",
    "rc_tb_s",
    "rc_nb_s",
    "rc_mb_s",
    "af_gcb1",
    "af_gcb2",
    "af_nb"
  )
  paper_specific_parameters <- c(
    "bs_il6_s",
    "bs_il6r_s",
    "bs_mb_s",
    "bs_nb_s",
    "bs_pb_s",
    "bs_pc_s",
    "bs_tb_s",
    "bs_tczss_s",
    "c50_il6_app",
    "c50_il6_df",
    "lc50_afnb",
    "lkap_b",
    "lkap_bm",
    "lkap_slo",
    "lkbcv_mp",
    "lkbcv_pns",
    "lk_differentiation_b_cell",
    "lkelm_cd20_rtx",
    "lk_migration_b_cell",
    "rb_it",
    "rb_nt",
    "rb_pi",
    "rb_pp",
    "cd20_per_cell",
    "sf_cd20_preb"
  )

  compartmentData <- list(
    plasma = list(analyte = "rituximab", units = "nmol", specimen = "serum", verified = TRUE),
    tight = list(analyte = "rituximab", units = "nmol", specimen = "tissue", verified = TRUE),
    leaky = list(analyte = "rituximab", units = "nmol", specimen = "tissue", verified = TRUE),
    lymph = list(analyte = "rituximab", units = "nmol", specimen = "lymph", verified = TRUE),
    rtx_bm = list(analyte = "rituximab", units = "nmol", specimen = "tissue", verified = TRUE),
    mp_pro = list(
      analyte = "methylprednisolone sodium succinate",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    mp_pl = list(analyte = "methylprednisolone", units = "nmol", specimen = "plasma", verified = TRUE),
    mp_bm = list(analyte = "methylprednisolone", units = "nmol", specimen = "tissue", verified = TRUE),
    mp_pe = list(analyte = "methylprednisolone", units = "nmol", specimen = "tissue", verified = TRUE),
    fpnl_pl = list(analyte = "free prednisolone", units = "nmol", specimen = "plasma", verified = TRUE),
    fpnl_bm = list(analyte = "free prednisolone", units = "nmol", specimen = "tissue", verified = TRUE),
    fpnl_pe = list(analyte = "free prednisolone", units = "nmol", specimen = "tissue", verified = TRUE),
    pns_abs = list(analyte = "prednisone", units = "nmol", specimen = "administration site", verified = TRUE),
    pns_tr = list(analyte = "prednisone", units = "nmol", specimen = "administration site", verified = TRUE),
    pns_pl = list(analyte = "prednisone", units = "nmol", specimen = "plasma", verified = TRUE),
    pns_bm = list(analyte = "prednisone", units = "nmol", specimen = "tissue", verified = TRUE),
    pns_pe = list(analyte = "prednisone", units = "nmol", specimen = "tissue", verified = TRUE),
    b_prob_bm = list(analyte = "pro-B cells", units = "10^6 cells/L", specimen = "tissue", verified = TRUE),
    b_preb_bm = list(analyte = "pre-B cells", units = "10^6 cells/L", specimen = "tissue", verified = TRUE),
    b_ib_bm = list(analyte = "immature B cells", units = "10^6 cells/L", specimen = "tissue", verified = TRUE),
    b_tb1_bm = list(
      analyte = "transitional B cells (stage 1)",
      units = "10^6 cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    b_tb2_bm = list(
      analyte = "transitional B cells (stage 2)",
      units = "10^6 cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    b_nb_bm = list(analyte = "naive B cells", units = "10^6 cells/L", specimen = "tissue", verified = TRUE),
    b_mb_bm = list(analyte = "memory B cells", units = "10^6 cells/L", specimen = "tissue", verified = TRUE),
    b_pb_bm = list(analyte = "plasmablasts", units = "10^6 cells/L", specimen = "tissue", verified = TRUE),
    b_pc_bm = list(analyte = "plasma cells", units = "10^6 cells/L", specimen = "tissue", verified = TRUE),
    b_tb_s = list(analyte = "transitional B cells", units = "10^6 cells/L", specimen = "whole blood", verified = TRUE),
    b_nb_s = list(analyte = "naive B cells", units = "10^6 cells/L", specimen = "whole blood", verified = TRUE),
    b_mb_s = list(analyte = "memory B cells", units = "10^6 cells/L", specimen = "whole blood", verified = TRUE),
    b_pb_s = list(analyte = "plasmablasts", units = "10^6 cells/L", specimen = "whole blood", verified = TRUE),
    b_pc_s = list(analyte = "plasma cells", units = "10^6 cells/L", specimen = "whole blood", verified = TRUE),
    b_mb_slo = list(analyte = "memory B cells", units = "10^6 cells/L", specimen = "lymph", verified = TRUE),
    b_pb_slo = list(analyte = "plasmablasts", units = "10^6 cells/L", specimen = "lymph", verified = TRUE),
    b_pc_slo = list(analyte = "plasma cells", units = "10^6 cells/L", specimen = "lymph", verified = TRUE),
    rc_preb_bm = list(
      analyte = "CD20-rituximab complex on pre-B cells",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    rc_ib_bm = list(
      analyte = "CD20-rituximab complex on immature B cells",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    rc_tb1_bm = list(
      analyte = "CD20-rituximab complex on transitional B cells",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    rc_nb_bm = list(
      analyte = "CD20-rituximab complex on naive B cells",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    rc_mb_bm = list(
      analyte = "CD20-rituximab complex on memory B cells",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    rc_tb_s = list(
      analyte = "CD20-rituximab complex on transitional B cells",
      units = "nmol/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    rc_nb_s = list(
      analyte = "CD20-rituximab complex on naive B cells",
      units = "nmol/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    rc_mb_s = list(
      analyte = "CD20-rituximab complex on memory B cells",
      units = "nmol/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    af_gcb1 = list(
      analyte = "germinal center B cell transduction signal 1",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    af_gcb2 = list(
      analyte = "germinal center B cell transduction signal 2",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    af_nb = list(
      analyte = "naive B cell transduction signal",
      units = "unitless",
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
        "Scales all physiological compartment volumes, lymph/blood flows, and",
        "drug clearances linearly relative to the 70 kg reference body weight",
        "(WT / 70), matching Rules 312-331 of DataS1_simbiologyR2024b.sbproj."
      ),
      source_name = "BW"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 7L,
    disease_state = "rheumatoid arthritis (RA)",
    dose_range = paste(
      "RTX 500-1000 mg IV (Day 1, 15); MP 100 mg IV (Day 1, 15);",
      "fPNL 12.5-49.2 mg/day IV; PNS 20-60 mg/day PO"
    ),
    notes = paste(
      "Calibrated and validated against aggregate mean/median PK and B cell",
      "subset time-courses extracted from seven published clinical RA studies",
      "(Nakada 2026 Table 1: refs 3, 19-25). The CD20-RTX binding and",
      "internalization sub-model (Step 3) was additionally calibrated to in",
      "vivo surface CD20 data from human CD20 transgenic x FcgammaR-/- mice",
      "(Beers 2010, ref 27). All physiological volumes and flows are anchored",
      "to a 70 kg reference adult human."
    )
  )

  ini({
    # ---------------------------------------------------------------------
    # 1. Rituximab mPBPK parameters (Table S1, Table S3 Step 2, Data S2)
    # ---------------------------------------------------------------------
    lcl <- log(0.0096373)
    label("Rituximab systemic clearance at 70 kg (L/h)") # Table S3 Step 2 (0.00964, CV 21.1%); Data S2 CL_RTX = 0.0096373
    reflection_vascular_tight <- 0.73936
    label("Rituximab vascular reflection coefficient for tight tissue (unitless)") # Table S3 Step 2 (0.739, CV 2.3%); Data S2 sigma1_RTX = 0.73936
    reflection_vascular_leaky <- 1.0
    label("Rituximab vascular reflection coefficient for leaky tissue (unitless)") # Table S3 Step 2 (1.00, CV <0.1%); Data S2 sigma2_RTX = 1.0
    reflection_lymph <- fixed(0.2)
    label("Lymphatic capillary reflection coefficient (unitless)") # Table S1 (0.200, Cao & Jusko 2014); Data S2 sigmaL = 0.2
    v_serum <- fixed(3.0)
    label("Serum and plasma volume at 70 kg (L)") # Table S1 (3.00, Davies & Morris 1993); Data S2 V_serum = 3.0
    v_lymph <- fixed(5.2)
    label("Total lymph volume at 70 kg (L)") # Table S1 (5.20, Cao & Jusko 2014); Data S2 V_lymph = 5.2
    v_tight <- fixed(8.112)
    label("Tight tissue interstitial volume at 70 kg (L)") # Table S1 (8.11, Cao & Jusko 2014); Data S2 V_ti = 8.112
    v_leaky <- fixed(4.368)
    label("Leaky tissue interstitial volume at 70 kg (L)") # Table S1 (4.37, Cao & Jusko 2014); Data S2 V_le = 4.368
    v_bone_marrow <- fixed(1.12192)
    label("Bone marrow volume at 70 kg (L)") # Table S1/S2 (1.12, Sender 2023); Data S2 V_bm = 1.12192
    v_sys <- fixed(5.274)
    label("Systemic peripheral blood volume for B cell pools at 70 kg (L)") # Data S2 V_sys = 5.274 (Sender 2023)
    v_slo <- fixed(0.38164)
    label("Secondary lymphoid organs volume at 70 kg (L)") # Table S2 (0.382, Sender 2023); Data S2 V_slo = 0.38164
    q_lymph_tight <- fixed(0.04028)
    label("Lymph flow rate through tight tissue at 70 kg (L/h)") # Table S1 (0.0403, Cao & Jusko 2014); Data S2 L1 = 0.04028
    q_lymph_leaky <- fixed(0.08056)
    label("Lymph flow rate through leaky tissue at 70 kg (L/h)") # Table S1 (0.0806, Cao & Jusko 2014); Data S2 L2 = 0.08056
    q_lymph_total <- fixed(0.1208)
    label("Total lymph flow rate at 70 kg (L/h)") # Table S1 (0.121, Cao & Jusko 2014); Data S2 Ltot = 0.1208
    q_bone_marrow <- fixed(2.554)
    label("Bone marrow blood flow rate at 70 kg (L/h)") # Table S1 (2.55, Shah & Betts 2012); Data S2 Qbm = 2.554
    kp_bone_marrow_rtx <- fixed(0.17)
    label("Rituximab bone marrow-to-serum partition coefficient (unitless)") # Table S1 (0.170, Boucek & Turner 2014); Data S2 Kp_bm = 0.17

    # ---------------------------------------------------------------------
    # 2. Glucocorticoid PK parameters (Table S1, Table S3 Step 1, Data S2)
    # ---------------------------------------------------------------------
    lcl_fpnl <- log(28.1651)
    label("Free prednisolone systemic clearance at 70 kg (L/h)") # Table S3 Step 1a (28.2, CV 5.6%); Data S2 CL_PNL = 28.1651
    lq_glucocorticoid <- log(28.2583)
    label("Glucocorticoid intercompartmental flow rate at 70 kg (L/h)") # Table S3 Step 1a (28.3, CV 19.8%); Data S2 Qperi = 28.2583
    lvp_gc <- log(41.4985)
    label("Glucocorticoid peripheral compartment volume at 70 kg (L)") # Table S3 Step 1a (41.5, CV 11.7%); Data S2 V_periST = 41.4985
    lcl_mp <- log(21.859)
    label("Methylprednisolone systemic clearance at 70 kg (L/h)") # Table S3 Step 1b (21.9, CV 10.7%); Data S2 CL_MP = 21.859
    lkbcv_mp <- log(0.42672)
    label("Methylprednisolone prodrug bioconversion rate constant (1/h)") # Table S3 Step 1b (0.427, CV 9.9%); Data S2 kbcv_MP = 0.42672
    lcl_pns <- log(106.52)
    label("Prednisone systemic clearance at 70 kg (L/h)") # Table S3 Step 1c (107, CV 7.8%); Data S2 CL_PNS = 106.52
    lka_pns <- log(0.206616)
    label("Prednisone oral absorption rate constant (1/h)") # Table S3 Step 1c (0.207, CV 27.6%); Data S2 ka_PNS = 0.206616
    lkbcv_pns <- log(2.2928)
    label("Prednisone transit bioconversion rate constant (1/h)") # Table S3 Step 1c (2.29, CV 38.7%); Data S2 kbcv_PNS = 2.2928
    lkm_pns <- log(119217.0)
    label("Prednisone half-saturating oral absorption amount (nmol)") # Table S3 Step 1c (119 umol, CV 62.5%); Data S2 Kd_PNS = 119217.0
    fu_mp <- fixed(0.768)
    label("Plasma unbound fraction of methylprednisolone (fraction)") # Table S1 (0.768, Szefler 1986); Data S2 fu_MP = 0.768
    fu_pns <- fixed(0.5)
    label("Plasma unbound fraction of prednisone (fraction)") # Table S1 (0.500, Frey & Frey 1990); Data S2 fu_PNS = 0.5
    kp_bone_marrow_mp <- fixed(0.86064)
    label("Methylprednisolone bone marrow partition coefficient (unitless)") # Table S1 (0.861, Simcyp V20); Data S2 Kpbm_MP = 0.86064
    kp_bone_marrow_fpnl <- fixed(0.39681)
    label("Free prednisolone bone marrow partition coefficient (unitless)") # Table S1 (0.397, Simcyp V20); Data S2 Kpbm_PNL = 0.39681
    kp_bone_marrow_pns <- fixed(1.0268)
    label("Prednisone bone marrow partition coefficient (unitless)") # Table S1 (1.03, Simcyp V20); Data S2 Kpbm_PNS = 1.0268

    # ---------------------------------------------------------------------
    # 3. CD20-RTX binding, elimination, and cytotoxicity (Table S2, S3 Steps 3 & 5a)
    # ---------------------------------------------------------------------
    imax_cd20_rtx <- 0.95255
    label("Maximum inhibitory effect of rituximab on surface CD20 (fraction)") # Table S3 Step 3 (0.953, CV 2.2%); Data S2 ImaxRC_RTX = 0.95255
    lkss_cd20_rtx <- log(24.0)
    label("Steady-state dissociation constant of CD20-rituximab complex (nmol/L)") # Table S3 Step 3 (24.0, CV 18.7%); Data S2 Kss_RTX = 24.0
    lkelm_cd20_rtx <- log(5.5618)
    label("CD20-rituximab internalization and FcgammaR degradation rate constant (1/h)") # Table S3 Step 5a (5.56, CV <0.1%); Data S2 kelm_RTX = 5.5618
    kkill_rtx <- fixed(1.0)
    label("Maximum cytotoxic effect of rituximab on CD20+ B cells (unitless)") # Table S3 Step 5a (1.00 FIX); Data S2 kkill_RTX = 1.0
    lkc50_rtx <- fixed(log(0.07319))
    label("Rituximab concentration producing 50% maximal cytotoxicity (nmol/L)") # Table S3 Step 5a (0.0732 FIX, Herbst 2010); Data S2 KC50_RTX = 0.07319
    sf_cd20_preb <- fixed(0.5)
    label("Relative CD20 expression scaling factor on pre-B cells (fraction)") # Table S2 (0.5, Perez-Andres 2010); Data S2 SF_CD20preB = 0.5
    cd20_per_cell <- fixed(56334.0)
    label("Surface CD20 receptor density per B cell (molecules/cell)") # Table S2 (56334, D'Arena 2000); Data S2 RD20 = 56334

    # ---------------------------------------------------------------------
    # 4. Glucocorticoid PD parameters (Table S3 Step 4, Data S2)
    # ---------------------------------------------------------------------
    lsmax_pn <- log(0.6137)
    label("Stimulatory slope of prednisolone/prednisone on BM B cell differentiation (L/nmol)") # Table S3 Step 4 (0.614, CV 4.0%); Data S2 Smax_PN = 0.6137
    smax_mp <- fixed(0.01783)
    label("Stimulatory slope of methylprednisolone on BM B cell differentiation (L/nmol)") # Data S2 Smax_MP = 0.01783
    lkkill_mp <- log(20.497)
    label("Maximum cytotoxic effect of methylprednisolone on CD19+ B cells (unitless)") # Table S3 Step 4 (20.5, CV 8.1%); Data S2 kkill_MP = 20.497
    lkkill_pn <- log(87.329)
    label("Maximum cytotoxic effect of prednisolone/prednisone on CD19+ B cells (unitless)") # Table S3 Step 4 (87.3, CV 16.8%); Data S2 kkill_PNL = 87.329
    kc50_pn <- fixed(51.4)
    label("Half-maximal potency concentration of prednisolone/prednisone (nmol/L)") # Data S2 KC50_PN = 51.4 (Mager 2003)
    kc50_mp <- fixed(26.9)
    label("Half-maximal potency concentration of methylprednisolone (nmol/L)") # Data S2 KC50_MP = 26.9 (Mager 2003)
    smax_gcb <- fixed(38008.0)
    label("Maximum stimulatory effect of glucocorticoids on GCB transduction (unitless)") # Data S2 Smax_GCB = 38008.0

    # ---------------------------------------------------------------------
    # 5. B cell differentiation (BCD) system parameters (Table S2, S3 Step 5b, Data S2)
    # ---------------------------------------------------------------------
    lk_differentiation_b_cell <- fixed(log(0.038462))
    label("B cell differentiation rate constant in bone marrow (1/h)") # Table S2 (0.0385, Rubinow & Lebowitz 1976 / Engel 2011); Data S2 kdf = 0.038462
    lkap_b <- fixed(log(0.00825))
    label("B cell apoptotic rate constant (1/h)") # Table S2 (0.00825, Slifka 1998 / Perez-Andres 2010); Data S2 kap_B = 0.00825
    lk_migration_b_cell <- fixed(log(6.6667))
    label("B cell migration rate constant between blood, BM, and SLOs (1/h)") # Table S2 (6.67, Park 2012); Data S2 kls = kbs = km_NB = 6.6667
    lkap_slo <- fixed(log(0.00081338))
    label("Memory B cell apoptotic rate constant in SLO survival niche (1/h)") # Table S2 (0.000813, Koike 2023); Data S2 kap_SLO = 0.00081338
    lkap_bm <- fixed(log(0.00016876))
    label("Plasma cell apoptotic rate constant in BM survival niche (1/h)") # Table S2 (0.000169, Koike 2023); Data S2 kap_BM = 0.00016876
    kp_bone_marrow_b_cell <- fixed(50.183)
    label("Bone marrow partition coefficient for CD20+ B cells (unitless)") # Table S2 (50.2, Sender 2023); Data S2 K_bm_B = 50.183
    kp_secondary_lymphoid_organ_b_cell <- fixed(2387.7)
    label("SLO partition coefficient for CD20+ B cells (unitless)") # Table S2 (2388, Sender 2023); Data S2 K_slo_B = 2387.7
    kp_bone_marrow_plasma_cell <- fixed(564.69)
    label("Bone marrow partition coefficient for plasma cells (unitless)") # Table S2 (565, Sender 2023); Data S2 K_bm_PC = 564.69
    kp_secondary_lymphoid_organ_plasma_cell <- fixed(909.19)
    label("SLO partition coefficient for plasma cells (unitless)") # Table S2 (909, Sender 2023); Data S2 K_slo_PC = 909.19
    bs_tb_s <- fixed(21.6847)
    label("Baseline peripheral blood transitional B cell count in RA (10^6 cells/L)") # Table S2 (21.7, Mei 2010 / Vital 2011 / Liu 2019); Data S2 BS_TB_s = 21.6847
    bs_nb_s <- fixed(125.643)
    label("Baseline peripheral blood naive B cell count in RA (10^6 cells/L)") # Table S2 (125.6, Mei 2010 / Vital 2011 / Liu 2019); Data S2 BS_NB_s = 125.643
    bs_mb_s <- fixed(36.3801)
    label("Baseline peripheral blood memory B cell count in RA (10^6 cells/L)") # Table S2 (36.4, Mei 2010 / Vital 2011 / Liu 2019); Data S2 BS_MB_s = 36.3801
    bs_pb_s <- fixed(3.46051)
    label("Baseline peripheral blood plasmablast count in RA (10^6 cells/L)") # Table S2 (3.46, Mei 2010 / Vital 2011 / Liu 2019); Data S2 BS_PB_s = 3.46051
    bs_pc_s <- fixed(2.11563)
    label("Baseline peripheral blood plasma cell count in RA (10^6 cells/L)") # Table S2 (2.12, Mei 2010 / Vital 2011 / Liu 2019); Data S2 BS_PC_s = 2.11563
    rb_pp <- fixed(1.44928)
    label("Baseline bone marrow pre-B to pro-B cell ratio (unitless)") # Supp S2.1 (1.45, Carrion 2019); Data S2 Rb_PP = 1.44928
    rb_pi <- fixed(3.24)
    label("Baseline bone marrow immature-B to pre-B cell ratio (unitless)") # Supp S2.1 (3.24, Carrion 2019); Data S2 Rb_PI = 3.24
    rb_it <- fixed(0.194444)
    label("Baseline bone marrow transitional-B1 to immature-B cell ratio (unitless)") # Supp S2.1 (0.194, Carrion 2019); Data S2 Rb_IT = 0.194444
    rb_nt <- fixed(4.25397)
    label("Baseline bone marrow naive-B to transitional-B cell ratio (unitless)") # Data S2 Rb_NT = 4.25397 (Carrion 2019)
    ktr_afnb <- fixed(0.027778)
    label("Transduction rate constant from naive B cells to plasmablasts (1/h)") # Table S2 (0.0278, Cyster & Allen 2019); Data S2 ktrans_AFNB = 0.027778
    ktr_gcb <- fixed(0.002)
    label("Transduction rate constant from naive B cells to germinal center B cells (1/h)") # Table S2 (0.00200, Lee 2022); Data S2 ktrans_GCB = 0.002
    pow_feedback_b_cell <- fixed(0.2)
    label("Feedback exponent for CD20+ B cell homeostasis (unitless)") # Table S2 (0.2, manually calibrated); Data S2 gam_B = gam_MB = 0.2
    pow_feedback_plasma_cell <- fixed(1.0)
    label("Feedback exponent for plasma cell homeostasis (unitless)") # Table S2 (1, assumed); Data S2 gam_PC = 1.0
    lc50_afnb <- log(1.5314)
    label("Half-maximal log-fold change in naive B cell feedback on plasmablasts (unitless)") # Table S3 Step 5b (1.53, CV 1.0%); Data S2 C50_AFNB = 1.5314
    lemax_gcb <- log(0.6931)
    label("Slope of germinal center B cell feedback on plasmablast differentiation (unitless)") # Table S3 Step 5b (0.693, CV 0.5%); Data S2 Emax_GCB = 0.6931

    # ---------------------------------------------------------------------
    # 6. Baseline IL-6 / IL-6R signaling parameters (Table S2, Supp S2.6-S2.7, Data S2)
    # ---------------------------------------------------------------------
    bs_il6_s <- fixed(1.9198)
    label("Baseline serum IL-6 concentration in RA (pmol/L)") # Table S2 (45.5 pg/mL, MW 23700 g/mol, Nakada & Mager 2022); Data S2 BS_IL6_s = 1.9198
    bs_il6r_s <- fixed(968.93)
    label("Baseline serum IL-6R concentration in RA (pmol/L)") # Table S2 (49.9 ng/mL, MW 51500 g/mol, Nakada & Mager 2022); Data S2 BS_IL6R_s = 968.93
    bs_tczss_s <- fixed(1086770.0)
    label("Reference steady-state serum tocilizumab concentration (pmol/L)") # Data S2 BS_TCZss_s = 1086770.0 (Nakada & Mager 2022)
    kd_il6 <- fixed(3070.2)
    label("Equilibrium dissociation constant of IL-6 for IL-6R (pmol/L)") # Table S2 (3.07 nmol/L, Nakada & Mager 2022); Data S2 Kd_IL6 = 3070.2
    kd_tcz <- fixed(4938.1)
    label("Equilibrium dissociation constant of tocilizumab for IL-6R (pmol/L)") # Table S2 (4.94 nmol/L, Nakada & Mager 2022); Data S2 Kd_TCZ = 4938.1
    smax_il6_df <- fixed(1.0)
    label("Maximum stimulatory effect of IL-6 on B cell differentiation (unitless)") # Table S2 Eq. 70 (1); Data S2 Smax_IL6_df = 1.0
    imax_il6_app <- fixed(1.0)
    label("Maximum inhibitory effect of IL-6 on ASC apoptosis (fraction)") # Table S2 Eq. 81 (1); Data S2 Imax_IL6_app = 1.0
    c50_il6_df <- fixed(1.6512)
    label("Half-maximal IL-6/IL-6R complex concentration for B cell differentiation (pmol/L)") # Table S2 Eq. 72 (1.65); Data S2 C50_IL6_df = 1.6512
    c50_il6_app <- fixed(0.28204)
    label("Half-maximal IL-6/IL-6R complex concentration for ASC survival (pmol/L)") # Table S2 Eq. 82 (0.282); Data S2 C50_IL6_app = 0.28204
  })

  model({
    # ---------------------------------------------------------------------
    # 1. Body-weight scaling and physical constants (Data S2 Rules 312-331)
    # ---------------------------------------------------------------------
    wt_scale <- WT / 70.0
    mw_rtx <- 144510.0  # g/mol (ng/nmol)
    mw_mp <- 374.5      # g/mol (ng/nmol)
    mw_pnl <- 360.4     # g/mol (ng/nmol)
    mw_pns <- 358.4     # g/mol (ng/nmol)
    na_const <- 6.022e8 # 10^6 molecules/nmol (Avogadro's constant)

    vs <- v_serum * wt_scale
    vly <- v_lymph * wt_scale
    vti <- v_tight * wt_scale
    vle <- v_leaky * wt_scale
    vbm <- v_bone_marrow * wt_scale
    vsys <- v_sys * wt_scale
    vslo <- v_slo * wt_scale
    vpe <- exp(lvp_gc) * wt_scale

    l1 <- q_lymph_tight * wt_scale
    l2 <- q_lymph_leaky * wt_scale
    l_total <- q_lymph_total * wt_scale
    qbm <- q_bone_marrow * wt_scale
    qpe <- exp(lq_glucocorticoid) * wt_scale

    cl_rtx <- exp(lcl) * wt_scale
    cl_fpnl <- exp(lcl_fpnl) * wt_scale
    cl_mp <- exp(lcl_mp) * wt_scale
    cl_pns <- exp(lcl_pns) * wt_scale

    kbcv_mp <- exp(lkbcv_mp)
    ka_pns <- exp(lka_pns)
    kbcv_pns <- exp(lkbcv_pns)
    km_pns <- exp(lkm_pns)

    # ---------------------------------------------------------------------
    # 2. CD20-RTX binding and PD parameters (Main text Eqs. 11-12; Data S2)
    # ---------------------------------------------------------------------
    kss_rtx <- exp(lkss_cd20_rtx)
    kelm_rtx <- exp(lkelm_cd20_rtx)
    koff_rtx <- (1.0 - imax_cd20_rtx) / imax_cd20_rtx * kelm_rtx
    kon_rtx <- (koff_rtx + kelm_rtx) / kss_rtx
    kc50_rtx <- exp(lkc50_rtx)

    smax_pn <- exp(lsmax_pn)
    kkill_mp <- exp(lkkill_mp)
    kkill_pn <- exp(lkkill_pn)

    # ---------------------------------------------------------------------
    # 3. Baseline IL-6/IL-6R modulation (Supp S2.6-S2.7 Eqs. 70-71, 81)
    # ---------------------------------------------------------------------
    bs_rlil6_s <- bs_il6r_s * bs_il6_s / (kd_il6 + bs_il6_s)
    rlil6_tczss <- bs_il6r_s * bs_il6_s / kd_il6 / (1.0 + bs_tczss_s / kd_tcz + bs_il6_s / kd_il6)
    delta_rlil6 <- abs(bs_rlil6_s - rlil6_tczss)
    eff_il6_df <- 1.0 + smax_il6_df * delta_rlil6 / (c50_il6_df + delta_rlil6)
    eff_il6_app <- 1.0 - imax_il6_app * delta_rlil6 / (c50_il6_app + delta_rlil6)

    # ---------------------------------------------------------------------
    # 4. BCD rate constants and steady-state initializations (Data S2 Rules 267-384)
    # ---------------------------------------------------------------------
    k_differentiation_b_cell <- exp(lk_differentiation_b_cell)
    kap_b <- exp(lkap_b)
    k_migration_b_cell <- exp(lk_migration_b_cell)
    kap_slo <- exp(lkap_slo)
    kap_bm <- exp(lkap_bm)
    c50_afnb <- exp(lc50_afnb)
    emax_gcb <- exp(lemax_gcb)

    ckdf <- k_differentiation_b_cell * eff_il6_df
    ckap_p <- kap_b * eff_il6_app

    rs_nt <- bs_nb_s / bs_tb_s
    km_tb <- k_migration_b_cell * rb_nt / rs_nt
    alpha_b <- sqrt(rb_nt * (k_migration_b_cell + kap_b) / ckdf)
    beta1 <- rb_pp * (1.0 + kap_b / ckdf)
    beta2 <- rb_pi * (1.0 + kap_b / ckdf)
    beta3 <- rb_it / ckdf * (ckdf + km_tb + kap_b)

    kin_b <- (1.0 + kap_b / ckdf)^3 * (km_tb + ckdf + kap_b) / (beta1 * beta2 * beta3) *
      (kap_b / km_tb) * (vsys / vbm) * bs_tb_s
    kin_mb <- ((k_migration_b_cell + kap_slo) * (1.0 + kap_b / k_migration_b_cell + kap_b / (k_migration_b_cell + kap_b)) - k_migration_b_cell) *
      (vsys / vslo) * bs_mb_s / eff_il6_df
    kin_pb <- (ckap_p + 2.0 * k_migration_b_cell * ckap_p / (k_migration_b_cell + ckap_p)) * bs_pb_s
    kin_pc <- ((k_migration_b_cell + ckap_p) * (1.0 + ckap_p / k_migration_b_cell + kap_bm / k_migration_b_cell * k_migration_b_cell / (k_migration_b_cell + kap_bm)) - k_migration_b_cell) *
      (vsys / vslo) * bs_pc_s / eff_il6_df

    bs_prob_bm <- kin_b / (ckdf + kap_b) * kp_bone_marrow_b_cell
    bs_preb_bm <- beta1 * ckdf / (ckdf + kap_b) * bs_prob_bm
    bs_ib_bm <- beta2 * ckdf / (ckdf + kap_b) * bs_preb_bm
    bs_tb1_bm <- bs_tb_s * (vsys / vbm) * kp_bone_marrow_b_cell * (kap_b / km_tb)
    bs_tb2_bm <- alpha_b * bs_tb1_bm
    bs_nb_bm <- alpha_b * bs_tb2_bm * ckdf / (k_migration_b_cell + kap_b)
    bs_mb_bm <- k_migration_b_cell / (kap_b + k_migration_b_cell) * (vsys / vbm) * kp_bone_marrow_b_cell * bs_mb_s
    bs_mb_slo <- (1.0 + kap_b / k_migration_b_cell + k_migration_b_cell / k_migration_b_cell * (1.0 - k_migration_b_cell / (k_migration_b_cell + kap_b))) *
      (vsys / vslo) * kp_secondary_lymphoid_organ_b_cell * bs_mb_s
    bs_pb_bm <- k_migration_b_cell / (k_migration_b_cell + ckap_p) * (vsys / vbm) * bs_pb_s
    bs_pb_slo <- k_migration_b_cell / (k_migration_b_cell + ckap_p) * (vsys / vslo) * bs_pb_s
    bs_pc_bm <- k_migration_b_cell / (kap_bm + k_migration_b_cell) * (vsys / vbm) * kp_bone_marrow_plasma_cell * bs_pc_s
    bs_pc_slo <- (1.0 + ckap_p / k_migration_b_cell + k_migration_b_cell / k_migration_b_cell * (1.0 - k_migration_b_cell / (k_migration_b_cell + kap_bm))) *
      (vsys / vslo) * kp_secondary_lymphoid_organ_plasma_cell * bs_pc_s

    # Initial conditions at steady state (t = 0)
    b_prob_bm(0) <- bs_prob_bm
    b_preb_bm(0) <- bs_preb_bm
    b_ib_bm(0) <- bs_ib_bm
    b_tb1_bm(0) <- bs_tb1_bm
    b_tb2_bm(0) <- bs_tb2_bm
    b_nb_bm(0) <- bs_nb_bm
    b_mb_bm(0) <- bs_mb_bm
    b_pb_bm(0) <- bs_pb_bm
    b_pc_bm(0) <- bs_pc_bm
    b_tb_s(0) <- bs_tb_s
    b_nb_s(0) <- bs_nb_s
    b_mb_s(0) <- bs_mb_s
    b_pb_s(0) <- bs_pb_s
    b_pc_s(0) <- bs_pc_s
    b_mb_slo(0) <- bs_mb_slo
    b_pb_slo(0) <- bs_pb_slo
    b_pc_slo(0) <- bs_pc_slo
    af_gcb1(0) <- 1.0
    af_gcb2(0) <- 1.0
    af_nb(0) <- 1.0

    # ---------------------------------------------------------------------
    # 5. Drug concentrations (nmol/L) from amount states (nmol)
    # ---------------------------------------------------------------------
    c_rtx_s <- plasma / vs
    c_rtx_ti <- tight / vti
    c_rtx_le <- leaky / vle
    c_rtx_ly <- lymph / vly
    c_rtx_bm <- rtx_bm / vbm

    c_mp_pl <- mp_pl / vs
    c_mp_bm <- mp_bm / vbm
    c_mp_pe <- mp_pe / vpe

    c_fpnl_pl <- fpnl_pl / vs
    c_fpnl_bm <- fpnl_bm / vbm
    c_fpnl_pe <- fpnl_pe / vpe

    c_pns_pl <- pns_pl / vs
    c_pns_bm <- pns_bm / vbm
    c_pns_pe <- pns_pe / vpe

    # ---------------------------------------------------------------------
    # 6. Drug PK ODEs (Main text Eqs. 1-5; Supp S1 Eqs. 1-17; Data S2)
    # ---------------------------------------------------------------------
    # Rituximab minimal-PBPK + bone marrow
    d/dt(plasma) <- l_total * c_rtx_ly -
      (1.0 - reflection_vascular_tight) * l1 * c_rtx_s -
      (1.0 - reflection_vascular_leaky) * l2 * c_rtx_s -
      qbm * (c_rtx_s - c_rtx_bm / kp_bone_marrow_rtx) -
      cl_rtx * c_rtx_s
    d/dt(tight) <- (1.0 - reflection_vascular_tight) * l1 * c_rtx_s - (1.0 - reflection_lymph) * l1 * c_rtx_ti
    d/dt(leaky) <- (1.0 - reflection_vascular_leaky) * l2 * c_rtx_s - (1.0 - reflection_lymph) * l2 * c_rtx_le
    d/dt(lymph) <- (1.0 - reflection_lymph) * (l1 * c_rtx_ti + l2 * c_rtx_le) - l_total * c_rtx_ly
    d/dt(rtx_bm) <- qbm * (c_rtx_s - c_rtx_bm / kp_bone_marrow_rtx)

    # Methylprednisolone (MP) IV prodrug PK (Supp S1.1 Eqs. 1-4)
    d/dt(mp_pro) <- -kbcv_mp * mp_pro
    d/dt(mp_pl) <- kbcv_mp * mp_pro -
      qbm * (c_mp_pl - c_mp_bm / kp_bone_marrow_mp) -
      qpe * (c_mp_pl - c_mp_pe) -
      cl_mp * c_mp_pl
    d/dt(mp_bm) <- qbm * (c_mp_pl - c_mp_bm / kp_bone_marrow_mp)
    d/dt(mp_pe) <- qpe * (c_mp_pl - c_mp_pe)

    # Free prednisolone (fPNL) IV PK (Supp S1.2 Eqs. 5-7)
    d/dt(fpnl_pl) <- -qbm * (c_fpnl_pl - c_fpnl_bm / kp_bone_marrow_fpnl) -
      qpe * (c_fpnl_pl - c_fpnl_pe) -
      cl_fpnl * c_fpnl_pl
    d/dt(fpnl_bm) <- qbm * (c_fpnl_pl - c_fpnl_bm / kp_bone_marrow_fpnl)
    d/dt(fpnl_pe) <- qpe * (c_fpnl_pl - c_fpnl_pe)

    # Prednisone (PNS) PO PK with saturable absorption (Supp S1.3 Eqs. 8-12;
    # Data S2 Reaction 487 includes fu_mp factor on cl_pns, verified vs Fig. S3C)
    pns_abs_rate <- ka_pns * (1.0 - pns_abs / (km_pns + pns_abs)) * pns_abs
    d/dt(pns_abs) <- -pns_abs_rate
    d/dt(pns_tr) <- pns_abs_rate - kbcv_pns * pns_tr
    d/dt(pns_pl) <- kbcv_pns * pns_tr -
      qbm * (c_pns_pl - c_pns_bm / kp_bone_marrow_pns) -
      qpe * (c_pns_pl - c_pns_pe) -
      fu_mp * cl_pns * c_pns_pl
    d/dt(pns_bm) <- qbm * (c_pns_pl - c_pns_bm / kp_bone_marrow_pns)
    d/dt(pns_pe) <- qpe * (c_pns_pl - c_pns_pe)

    # ---------------------------------------------------------------------
    # 7. Pharmacodynamic effect functions (Supp S2 Eqs. 30-33, 39-40, 50-52; Data S2)
    # ---------------------------------------------------------------------
    eff_gc_bm_df <- smax_mp * fu_mp * c_mp_bm + smax_pn * fu_pns * c_pns_bm + smax_pn * c_fpnl_bm
    eff_gc_pe_gcb <- (smax_gcb / kc50_pn * c_fpnl_pe +
      smax_gcb / kc50_pn * fu_pns * c_pns_pe +
      smax_gcb / kc50_mp * fu_mp * c_mp_pe) /
      (c_fpnl_pe / kc50_pn + fu_pns * c_pns_pe / kc50_pn + fu_mp * c_mp_pe / kc50_mp + 1.0)

    e_gc_bm <- 1.0 + (kkill_pn / kc50_pn * c_fpnl_bm +
      kkill_pn / kc50_pn * fu_pns * c_pns_bm +
      kkill_mp / kc50_mp * fu_mp * c_mp_bm) /
      (c_fpnl_bm / kc50_pn + fu_pns * c_pns_bm / kc50_pn + fu_mp * c_mp_bm / kc50_mp + 1.0)
    e_gc_s <- 1.0 + (kkill_pn / kc50_pn * c_fpnl_pl +
      kkill_pn / kc50_pn * fu_pns * c_pns_pl +
      kkill_mp / kc50_mp * fu_mp * c_mp_pl) /
      (c_fpnl_pl / kc50_pn + fu_pns * c_pns_pl / kc50_pn + fu_mp * c_mp_pl / kc50_mp + 1.0)
    e_gc_slo <- 1.0 + (kkill_pn / kc50_pn * c_fpnl_pe +
      kkill_pn / kc50_pn * fu_pns * c_pns_pe +
      kkill_mp / kc50_mp * fu_mp * c_mp_pe) /
      (c_fpnl_pe / kc50_pn + fu_pns * c_pns_pe / kc50_pn + fu_mp * c_mp_pe / kc50_mp + 1.0)

    e_rtx_bm <- 1.0 + kkill_rtx * c_rtx_bm / (kc50_rtx + c_rtx_bm)
    e_rtx_preb_bm <- 1.0 + sf_cd20_preb * kkill_rtx * c_rtx_bm / (kc50_rtx + c_rtx_bm)
    e_rtx_s <- 1.0 + kkill_rtx * c_rtx_s / (kc50_rtx + c_rtx_s)
    e_rtx_slo <- 1.0 + kkill_rtx * c_rtx_ly / (kc50_rtx + c_rtx_ly)

    af_b <- (b_tb_s + b_nb_s) / (bs_tb_s + bs_nb_s)
    af_mb <- b_mb_s / bs_mb_s
    af_pc <- b_pc_s / bs_pc_s

    # ---------------------------------------------------------------------
    # 8. B cell differentiation & CD20-RTX complex ODEs (Supp S2 Eqs. 18-65; Data S2)
    # ---------------------------------------------------------------------
    # Bone marrow early B cell lineage (ProB -> PreB -> IB -> TB1 -> TB2 -> NB)
    d/dt(b_prob_bm) <- kin_b * (1.0 / af_b)^pow_feedback_b_cell -
      (ckdf * (1.0 + eff_gc_bm_df) + kap_b * e_gc_bm) * b_prob_bm / kp_bone_marrow_b_cell

    d/dt(b_preb_bm) <- beta1 * ckdf * (1.0 + eff_gc_bm_df) * b_prob_bm / kp_bone_marrow_b_cell -
      (ckdf * (1.0 + eff_gc_bm_df) + kap_b * e_rtx_preb_bm * e_gc_bm) * b_preb_bm / kp_bone_marrow_b_cell -
      kon_rtx * c_rtx_bm * b_preb_bm / kp_bone_marrow_b_cell +
      koff_rtx * rc_preb_bm / kp_bone_marrow_b_cell * na_const / cd20_per_cell
    d/dt(rc_preb_bm) <- kon_rtx * c_rtx_bm * b_preb_bm / kp_bone_marrow_b_cell * cd20_per_cell / na_const -
      (koff_rtx + kelm_rtx) * rc_preb_bm / kp_bone_marrow_b_cell

    d/dt(b_ib_bm) <- beta2 * ckdf * (1.0 + eff_gc_bm_df) * b_preb_bm / kp_bone_marrow_b_cell -
      (ckdf * (1.0 + eff_gc_bm_df) + kap_b * e_rtx_bm * e_gc_bm) * b_ib_bm / kp_bone_marrow_b_cell -
      kon_rtx * c_rtx_bm * b_ib_bm / kp_bone_marrow_b_cell +
      koff_rtx * rc_ib_bm / kp_bone_marrow_b_cell * na_const / cd20_per_cell
    d/dt(rc_ib_bm) <- kon_rtx * c_rtx_bm * b_ib_bm / kp_bone_marrow_b_cell * cd20_per_cell / na_const -
      (koff_rtx + kelm_rtx) * rc_ib_bm / kp_bone_marrow_b_cell

    d/dt(b_tb1_bm) <- beta3 * ckdf * (1.0 + eff_gc_bm_df) * b_ib_bm / kp_bone_marrow_b_cell -
      (ckdf * (1.0 + eff_gc_bm_df) + km_tb + kap_b * e_rtx_bm * e_gc_bm) * b_tb1_bm / kp_bone_marrow_b_cell -
      kon_rtx * c_rtx_bm * b_tb1_bm / kp_bone_marrow_b_cell +
      koff_rtx * rc_tb1_bm / kp_bone_marrow_b_cell * na_const / cd20_per_cell
    d/dt(rc_tb1_bm) <- kon_rtx * c_rtx_bm * b_tb1_bm / kp_bone_marrow_b_cell * cd20_per_cell / na_const -
      (koff_rtx + kelm_rtx) * rc_tb1_bm / kp_bone_marrow_b_cell

    d/dt(b_tb2_bm) <- ckdf * (1.0 + eff_gc_bm_df) *
      (alpha_b * b_tb1_bm / kp_bone_marrow_b_cell - b_tb2_bm / kp_bone_marrow_b_cell)

    d/dt(b_nb_bm) <- alpha_b * ckdf * (1.0 + eff_gc_bm_df) * b_tb2_bm / kp_bone_marrow_b_cell -
      (k_migration_b_cell + kap_b * e_rtx_bm * e_gc_bm) * b_nb_bm / kp_bone_marrow_b_cell -
      kon_rtx * c_rtx_bm * b_nb_bm / kp_bone_marrow_b_cell +
      koff_rtx * rc_nb_bm / kp_bone_marrow_b_cell * na_const / cd20_per_cell
    d/dt(rc_nb_bm) <- kon_rtx * c_rtx_bm * b_nb_bm / kp_bone_marrow_b_cell * cd20_per_cell / na_const -
      (koff_rtx + kelm_rtx) * rc_nb_bm / kp_bone_marrow_b_cell

    # Systemic peripheral blood TB and NB cells
    d/dt(b_tb_s) <- km_tb * b_tb1_bm / kp_bone_marrow_b_cell * vbm / vsys -
      kap_b * e_rtx_s * e_gc_s * b_tb_s -
      kon_rtx * c_rtx_s * b_tb_s +
      koff_rtx * rc_tb_s * na_const / cd20_per_cell
    d/dt(rc_tb_s) <- kon_rtx * c_rtx_s * b_tb_s * cd20_per_cell / na_const -
      (koff_rtx + kelm_rtx) * rc_tb_s

    d/dt(b_nb_s) <- k_migration_b_cell * b_nb_bm / kp_bone_marrow_b_cell * vbm / vsys -
      kap_b * e_rtx_s * e_gc_s * b_nb_s -
      kon_rtx * c_rtx_s * b_nb_s +
      koff_rtx * rc_nb_s * na_const / cd20_per_cell
    d/dt(rc_nb_s) <- kon_rtx * c_rtx_s * b_nb_s * cd20_per_cell / na_const -
      (koff_rtx + kelm_rtx) * rc_nb_s

    # Germinal center (GCB) and naive B cell transduction compartments
    d/dt(af_gcb1) <- ktr_gcb * ((b_nb_s / bs_nb_s) * (1.0 + eff_gc_pe_gcb) * (1.0 / af_pc)^pow_feedback_plasma_cell - af_gcb1)
    d/dt(af_gcb2) <- ktr_gcb * (af_gcb1 - af_gcb2)
    d/dt(af_nb) <- ktr_afnb * (b_nb_s / bs_nb_s - af_nb)

    # Memory B cells (SLOs, systemic peripheral blood, bone marrow)
    # Note: Data S2 Reactions 547 & 557 reference MB-Complex_slo (initialized to 0)
    # instead of MB_slo in the kon binding term, so SLO MB complex formation is
    # identically zero in the authors' fitted SimBiology model (reproducing Fig. 3D);
    # the dead rc_mb_slo state is therefore omitted here (see vignette Errata).
    d/dt(b_mb_slo) <- kin_mb * af_gcb2^pow_feedback_b_cell * eff_il6_df * (1.0 / af_mb)^pow_feedback_b_cell +
      k_migration_b_cell * (b_mb_s * vsys / vslo - b_mb_slo / kp_secondary_lymphoid_organ_b_cell) -
      kap_slo * e_rtx_slo * e_gc_slo * b_mb_slo / kp_secondary_lymphoid_organ_b_cell

    d/dt(b_mb_s) <- k_migration_b_cell * (b_mb_slo / kp_secondary_lymphoid_organ_b_cell * vslo / vsys - b_mb_s) +
      k_migration_b_cell * (b_mb_bm / kp_bone_marrow_b_cell * vbm / vsys - b_mb_s) -
      kap_b * e_rtx_s * e_gc_s * b_mb_s -
      kon_rtx * c_rtx_s * b_mb_s +
      koff_rtx * rc_mb_s * na_const / cd20_per_cell
    d/dt(rc_mb_s) <- kon_rtx * c_rtx_s * b_mb_s * cd20_per_cell / na_const -
      (koff_rtx + kelm_rtx) * rc_mb_s

    d/dt(b_mb_bm) <- k_migration_b_cell * (b_mb_s * vsys / vbm - b_mb_bm / kp_bone_marrow_b_cell) -
      kap_b * e_rtx_bm * e_gc_bm * b_mb_bm / kp_bone_marrow_b_cell -
      kon_rtx * c_rtx_bm * b_mb_bm / kp_bone_marrow_b_cell +
      koff_rtx * rc_mb_bm / kp_bone_marrow_b_cell * na_const / cd20_per_cell
    d/dt(rc_mb_bm) <- kon_rtx * c_rtx_bm * b_mb_bm / kp_bone_marrow_b_cell * cd20_per_cell / na_const -
      (koff_rtx + kelm_rtx) * rc_mb_bm / kp_bone_marrow_b_cell

    # Plasmablasts (systemic peripheral blood, SLOs, bone marrow; natural log per Data S2 Reaction 525)
    e_afnb <- 1.0 - (-log(af_nb)) / (c50_afnb + abs(-log(af_nb)))
    e_gcb_pb <- max(0.0, 1.0 + emax_gcb * log(1.0 / af_gcb1))
    d/dt(b_pb_s) <- kin_pb * e_afnb * e_gcb_pb -
      ckap_p * e_gc_s * b_pb_s -
      k_migration_b_cell * (b_pb_s - b_pb_slo * vslo / vsys) -
      k_migration_b_cell * (b_pb_s - b_pb_bm * vbm / vsys)
    d/dt(b_pb_slo) <- k_migration_b_cell * (b_pb_s * vsys / vslo - b_pb_slo) -
      ckap_p * e_gc_slo * b_pb_slo
    d/dt(b_pb_bm) <- k_migration_b_cell * (b_pb_s * vsys / vbm - b_pb_bm) -
      ckap_p * e_gc_bm * b_pb_bm

    # Plasma cells (SLOs, systemic peripheral blood, bone marrow; Data S2 Reaction 447 omits e_gc_bm on b_pc_bm)
    d/dt(b_pc_slo) <- kin_pc * af_gcb2 * eff_il6_df +
      k_migration_b_cell * (b_pc_s * vsys / vslo - b_pc_slo / kp_secondary_lymphoid_organ_plasma_cell) -
      ckap_p * e_gc_slo * b_pc_slo / kp_secondary_lymphoid_organ_plasma_cell
    d/dt(b_pc_s) <- k_migration_b_cell * (b_pc_slo / kp_secondary_lymphoid_organ_plasma_cell * vslo / vsys - b_pc_s) +
      k_migration_b_cell * (b_pc_bm / kp_bone_marrow_plasma_cell * vbm / vsys - b_pc_s) -
      ckap_p * e_gc_s * b_pc_s
    d/dt(b_pc_bm) <- k_migration_b_cell * (b_pc_s * vsys / vbm - b_pc_bm / kp_bone_marrow_plasma_cell) -
      kap_bm * b_pc_bm / kp_bone_marrow_plasma_cell

    # ---------------------------------------------------------------------
    # 9. Observation outputs (Supp S2.8 Eqs. 83-85; Data S2 Rules 259-266, 340-342)
    # ---------------------------------------------------------------------
    Cc <- c_rtx_s * mw_rtx * 1e-6       # Rituximab serum concentration (ug/mL)
    C_mp <- c_mp_pl * mw_mp * 1e-3      # Methylprednisolone plasma concentration (ng/mL)
    C_fpnl <- c_fpnl_pl * mw_pnl * 1e-3 # Free prednisolone plasma concentration (ng/mL)
    C_pns <- c_pns_pl * mw_pns * 1e-3   # Prednisone plasma concentration (ng/mL)

    cd19_s_pct <- 100.0 * (b_tb_s + rc_tb_s + b_nb_s + rc_nb_s + b_mb_s + rc_mb_s + b_pb_s + b_pc_s) /
      (bs_tb_s + bs_nb_s + bs_mb_s + bs_pb_s + bs_pc_s)
    cd20_s_pct <- 100.0 * (b_tb_s + rc_tb_s + b_nb_s + rc_nb_s + b_mb_s + rc_mb_s) /
      (bs_tb_s + bs_nb_s + bs_mb_s)
    pb_s_pct <- 100.0 * b_pb_s / bs_pb_s
    pc_s_pct <- 100.0 * b_pc_s / bs_pc_s
    asc_s_pct <- 100.0 * (b_pb_s + b_pc_s) / (bs_pb_s + bs_pc_s)
  })
}
