Nakada_2026_bcell_sclerosis_qsp <- function() {
  description <- paste(
    "QSP. Nakada 2026 B-cell differentiation (BCD) systems model of",
    "antibody-secreting cell (ASC) depletion in systemic sclerosis, driven by",
    "CD19 depletion with inebilizumab (INEB) and CD20 depletion with",
    "rituximab (RTX), with co-administered intravenous methylprednisolone",
    "(MP). Forty-three ODEs port the deposited MATLAB SimBiology model",
    "(Data S1) end to end: minimal-PBPK serum/tight/leaky/lymph/bone-marrow",
    "disposition for INEB (Michaelis-Menten CD19-mediated elimination) and",
    "RTX (linear clearance plus a surface-CD20 binding/internalization",
    "sub-model), an intravenous methylprednisolone sub-model, and a B-cell",
    "differentiation tree (progenitor -> pre-B -> immature -> transitional ->",
    "naive B cells in bone marrow; transitional and naive B cells, memory B",
    "cells, plasmablasts and plasma cells distributed across bone marrow,",
    "peripheral blood and secondary lymphoid organs) with drug cytotoxic",
    "effects, glucocorticoid effects and homeostatic feedback. Deterministic:",
    "the source reports relative standard errors but no IIV and no",
    "residual-error model. Human systemic sclerosis.",
    sep = " "
  )
  reference <- paste(
    "Nakada T, Saito R, Ishigaki S, Takei H, Yoshimoto K, Akiyama M, Takeuchi",
    "T, Kaneko Y, Miyoshi F. Integrating B Cell Differentiation Model With",
    "Real-World Data Informs Determinants for Antibody-Secreting Cell",
    "Depletions in Systemic Sclerosis. CPT Pharmacometrics Syst Pharmacol.",
    "2026. doi:10.1002/psp4.70221. PMID:41731244. PMCID:PMC12962402.",
    "Model equations from the Supporting Information (Supplementary Methods",
    "S1-S3, Eqs 1-70) and parameter values from Tables S1, S3 and S4; the",
    "full ODE system, initial conditions and dosing were ported from the",
    "deposited SimBiology model (Data S3, QSP-RWD_SSc_DataS1).",
    sep = " "
  )
  vignette <- "Nakada_2026_bcell_sclerosis_qsp"
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "nmol/L"
  )
  dosing <- c("A_INEB_s", "A_RTX_s")
  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Scales serum/tissue/lymph/bone-marrow volumes, lymph and bone-marrow flows, and drug clearances by WT/SBW (reference SBW = 70 kg), matching the deposited model.",
      source_name = "BW"
    )
  )

  # Issue #482: what each ODE state holds. States are AMOUNTS (drugs in nmol;
  # cell/ASC states in 10^6 cells = baseline concentration x compartment
  # volume); the model() block derives each concentration as amount/volume.
  # Transduction signals (vGCB1, vGCB2, AF_NB) are dimensionless.
  compartmentData <- list(
    A_RTX_s = list(analyte = "rituximab", units = "nmol", specimen = "serum", verified = TRUE),
    A_RTX_ly = list(analyte = "rituximab", units = "nmol", specimen = "lymph", verified = TRUE),
    A_RTX_ti = list(analyte = "rituximab", units = "nmol", specimen = "tissue", verified = TRUE),
    A_RTX_le = list(analyte = "rituximab", units = "nmol", specimen = "tissue", verified = TRUE),
    A_NB_s = list(analyte = "naive B cells", units = "10^6 cells", specimen = "whole blood", verified = TRUE),
    A_TB_s = list(analyte = "transitional B cells", units = "10^6 cells", specimen = "whole blood", verified = TRUE),
    A_MB_s = list(analyte = "memory B cells", units = "10^6 cells", specimen = "whole blood", verified = TRUE),
    A_PC_s = list(analyte = "plasma cells", units = "10^6 cells", specimen = "whole blood", verified = TRUE),
    A_RTB_s = list(analyte = "CD20-rituximab complex", units = "nmol", specimen = "whole blood", verified = TRUE),
    A_RNB_s = list(analyte = "CD20-rituximab complex", units = "nmol", specimen = "whole blood", verified = TRUE),
    A_RMB_s = list(analyte = "CD20-rituximab complex", units = "nmol", specimen = "whole blood", verified = TRUE),
    A_PB_s = list(analyte = "plasmablasts", units = "10^6 cells", specimen = "whole blood", verified = TRUE),
    A_MB_slo = list(analyte = "memory B cells", units = "10^6 cells", specimen = "tissue", verified = TRUE),
    A_PC_slo = list(analyte = "plasma cells", units = "10^6 cells", specimen = "tissue", verified = TRUE),
    A_PB_slo = list(analyte = "plasmablasts", units = "10^6 cells", specimen = "tissue", verified = TRUE),
    A_RMB_slo = list(analyte = "CD20-rituximab complex", units = "nmol", specimen = "tissue", verified = TRUE),
    A_TB_bm1 = list(analyte = "transitional B cells", units = "10^6 cells", specimen = "tissue", verified = TRUE),
    A_NB_bm = list(analyte = "naive B cells", units = "10^6 cells", specimen = "tissue", verified = TRUE),
    A_TB_bm2 = list(analyte = "transitional B cells", units = "10^6 cells", specimen = "tissue", verified = TRUE),
    A_MB_bm = list(analyte = "memory B cells", units = "10^6 cells", specimen = "tissue", verified = TRUE),
    A_PC_bm = list(analyte = "plasma cells", units = "10^6 cells", specimen = "tissue", verified = TRUE),
    A_ProB_bm = list(analyte = "progenitor B cells", units = "10^6 cells", specimen = "tissue", verified = TRUE),
    A_PreB_bm = list(analyte = "pre-B cells", units = "10^6 cells", specimen = "tissue", verified = TRUE),
    A_IB_bm = list(analyte = "immature B cells", units = "10^6 cells", specimen = "tissue", verified = TRUE),
    A_RPreB_bm = list(analyte = "CD20-rituximab complex", units = "nmol", specimen = "tissue", verified = TRUE),
    A_RIB_bm = list(analyte = "CD20-rituximab complex", units = "nmol", specimen = "tissue", verified = TRUE),
    A_RTB_bm1 = list(analyte = "CD20-rituximab complex", units = "nmol", specimen = "tissue", verified = TRUE),
    A_RNB_bm = list(analyte = "CD20-rituximab complex", units = "nmol", specimen = "tissue", verified = TRUE),
    A_PB_bm = list(analyte = "plasmablasts", units = "10^6 cells", specimen = "tissue", verified = TRUE),
    A_RMB_bm = list(analyte = "CD20-rituximab complex", units = "nmol", specimen = "tissue", verified = TRUE),
    A_MP_pl = list(analyte = "methylprednisolone", units = "nmol", specimen = "plasma", verified = TRUE),
    A_MP_prodrug = list(analyte = "methylprednisolone", units = "nmol", specimen = "plasma", verified = TRUE),
    A_MP_bm = list(analyte = "methylprednisolone", units = "nmol", specimen = "tissue", verified = TRUE),
    A_MP_pe = list(analyte = "methylprednisolone", units = "nmol", specimen = "tissue", verified = TRUE),
    A_RTX_bm = list(analyte = "rituximab", units = "nmol", specimen = "tissue", verified = TRUE),
    A_INEB_s = list(analyte = "inebilizumab", units = "nmol", specimen = "serum", verified = TRUE),
    A_INEB_ly = list(analyte = "inebilizumab", units = "nmol", specimen = "lymph", verified = TRUE),
    A_INEB_ti = list(analyte = "inebilizumab", units = "nmol", specimen = "tissue", verified = TRUE),
    A_INEB_le = list(analyte = "inebilizumab", units = "nmol", specimen = "tissue", verified = TRUE),
    A_INEB_bm = list(analyte = "inebilizumab", units = "nmol", specimen = "tissue", verified = TRUE),
    vGCB1 = list(
      analyte = "germinal-center-B transduction signal",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    vGCB2 = list(
      analyte = "germinal-center-B transduction signal",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    AF_NB = list(
      analyte = "naive-B-to-plasmablast feedback signal",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  paper_specific_compartments <- c(
    "A_RTX_s",
    "A_RTX_ly",
    "A_RTX_ti",
    "A_RTX_le",
    "A_NB_s",
    "A_TB_s",
    "A_MB_s",
    "A_PC_s",
    "A_RTB_s",
    "A_RNB_s",
    "A_RMB_s",
    "A_PB_s",
    "A_MB_slo",
    "A_PC_slo",
    "A_PB_slo",
    "A_RMB_slo",
    "A_TB_bm1",
    "A_NB_bm",
    "A_TB_bm2",
    "A_MB_bm",
    "A_PC_bm",
    "A_ProB_bm",
    "A_PreB_bm",
    "A_IB_bm",
    "A_RPreB_bm",
    "A_RIB_bm",
    "A_RTB_bm1",
    "A_RNB_bm",
    "A_PB_bm",
    "A_RMB_bm",
    "A_MP_pl",
    "A_MP_prodrug",
    "A_MP_bm",
    "A_MP_pe",
    "A_RTX_bm",
    "A_INEB_s",
    "A_INEB_ly",
    "A_INEB_ti",
    "A_INEB_le",
    "A_INEB_bm",
    "vGCB1",
    "vGCB2",
    "AF_NB"
  )
  paper_specific_parameters <- c(
    "bsref_cd19",
    "c50_afnb",
    "pow_gcb_transduction",
    "kap_b",
    "kap_bm",
    "kap_slo",
    "kbcv_mp",
    "kc50pc_ineb",
    "kelm_rtx",
    "kkillpc_ineb",
    "k_migration_b_cell",
    "ktrans_afnb",
    "ktrans_gcb",
    "qperi",
    "cd20_per_cell",
    "sf_cd20preb"
  )

  population <- list(
    species = "human",
    n_subjects = 61L,
    n_studies = 1L,
    disease_state = "Systemic sclerosis (2013 ACR/EULAR criteria); untreated, steroid-naive at first visit; real-world cohort, Keio University 2015-2023.",
    sex_female_pct = 92.7,
    age_range = "mean 62.2 (SD 12.0) years",
    notes = paste(
      "Real-world data from 61 patients with systemic sclerosis (16.4% diffuse",
      "cutaneous) provided baseline peripheral-blood B-cell subset counts",
      "(transitional, naive, memory B cells, plasmablasts, plasma cells) that",
      "anchor the model baselines; 51 healthy controls for comparison. PK and",
      "drug-effect parameters were calibrated against external inebilizumab,",
      "rituximab and methylprednisolone datasets (Table 1). The packaged",
      "baselines are the cohort means (Table S1).",
      sep = " "
    )
  )

  ini({
    bsref_cd19 <- fixed(172.3) ; label("Reference CD19+ level for INEB TMDD scaling (10^6 cells/L)")   # Table S1/S3 (physiological/systems parameter)
    c50_afnb <- fixed(6.0406) ; label("Half-effect of NB-to-PB feedback (unitless)")   # S4 Step-3 C50,AFNB=6.04 (CV 0.2%)
    cl_ineb <- fixed(0.010878) ; label("Linear clearance of INEB (L/h)")   # S4 Step-1a CLINEB=1.09e-2 L/h/70kg (CV 7.4%)
    cl_mp <- fixed(21.859) ; label("Methylprednisolone clearance (L/h)")   # Table S1/S3; [Nakada T & Mager DE, RA-BCD model]
    cl_rtx <- fixed(0.0077724) ; label("Linear clearance of RTX (L/h)")   # S4 Step-1b CLRTX=7.77e-3 L/h/70kg (CV 40.3%)
    emax_gcb <- fixed(0.059216) ; label("Maximum GCB stimulatory effect on PB (unitless)")   # S4 Step-3 Emax,GCB=0.0592 (CV 0.4%)
    fu_MP <- fixed(0.768) ; label("Plasma unbound fraction of methylprednisolone (unitless)")   # Table S1/S3 (physiological/systems parameter)
    fu_PNS <- fixed(0.5) ; label("Plasma unbound fraction of prednisone (unitless)")   # Table S1/S3 (physiological/systems parameter)
    hill_afnb <- fixed(11.877) ; label("Hill coefficient of NB-to-PB feedback (unitless)")   # S4 Step-3 gamAFNB=11.9 (CV 0.2%)
    pow_feedback_plasma_cell <- fixed(1.9165) ; label("Hill coefficient of PC auto-feedback (unitless)")   # S4 Step-2c gamAFPC=1.92 (CV 5.8%)
    pow_feedback_b_cell <- fixed(0.2) ; label("Hill coefficient of CD20+ B-cell feedback (unitless)")   # Table S1/S3; Manually calibrated value.
    pow_gcb_transduction <- fixed(1) ; label("Hill coefficient of GCB transduction (unitless)")   # Table S1/S3 (physiological/systems parameter)
    pow_feedback_memory_b_cell <- fixed(0.2) ; label("Hill coefficient of MB feedback (unitless)")   # Table S1/S3 (physiological/systems parameter)
    kp_bone_marrow_b_cell <- fixed(50.183) ; label("Partition coefficient to BM for CD20+ B cells (unitless)")   # Table S1/S3; Calculated based on B cells density and tissue volume in the human body [Sender
    kp_bone_marrow_plasma_cell <- fixed(564.69) ; label("Partition coefficient to BM for ASCs (unitless)")   # Table S1/S3; Calculated based on plasma cells density and tissue volume in the human body [Se
    kp_secondary_lymphoid_organ_b_cell <- fixed(2387.7) ; label("Partition coefficient to SLOs for CD20+ B cells (unitless)")   # Table S1/S3; Calculated based on B cells density and tissue volume in the human body [Sender
    kp_secondary_lymphoid_organ_plasma_cell <- fixed(909.19) ; label("Partition coefficient to SLOs for ASCs (unitless)")   # Table S1/S3; Calculated based on plasma cells density and tissue volume in the human body [Se
    kap_b <- fixed(0.00825) ; label("B-cell apoptotic rate constant (1/h)")   # Table S1/S3; Short lived plasma cell t1/2 (3-4 days) [Slifka MK, 1998] and life-cycle of Naiv
    kap_bm <- fixed(0.00016876) ; label("ASC apoptotic rate constant in BM survival niche (1/h)")   # Table S1/S3; [Koike T et al, 2023 (JEM)].
    kap_slo <- fixed(0.00081338) ; label("ASC apoptotic rate constant in SLO survival niche (1/h)")   # Table S1/S3; [Koike T et al, 2023 (JEM)].
    kbcv_mp <- fixed(0.42672) ; label("Methylprednisolone prodrug bioconversion rate (1/h)")   # Table S1/S3; [Nakada T & Mager DE, RA-BCD model]
    kc50_ineb <- fixed(0.038888) ; label("INEB half-maximal apoptosis concentration, CD20+ cells (nmol/L)")   # S4 Step-2b KC50,INEB=0.0389 nmol/L (CV 49.7%)
    kc50_mp <- fixed(218.84) ; label("Methylprednisolone half-effect concentration (nmol/L)")   # Table S1/S3 (physiological/systems parameter)
    kc50_pn <- fixed(506.62) ; label("Prednisolone/prednisone half-effect concentration (nmol/L)")   # Table S1/S3 (physiological/systems parameter)
    kc50pc_ineb <- fixed(1.2398) ; label("INEB half-maximal apoptosis concentration, ASCs (nmol/L)")   # S4 Step-2c KC50,ASC,INEB=1.24 nmol/L (CV 35.0%)
    kd_ineb <- fixed(3.5554) ; label("INEB-CD19 equilibrium dissociation constant (nmol/L)")   # S4 Step-1a KD,INEB=3.56 nmol/L (CV 66.2%)
    kelm_rtx <- fixed(0.39447) ; label("CD20-RTX complex internalization/degradation rate (1/h)")   # S4 Step-3 kelm,CD20-RTX=0.394 1/h (CV 0.1%)
    kkill_INEB <- fixed(105.81) ; label("Maximum INEB apoptotic induction on CD20+ cells (unitless)")   # S4 Step-2b kkill,INEB=1.06e2 (CV 17.1%)
    kkill_MP <- fixed(20.1173) ; label("Maximum methylprednisolone apoptotic induction (unitless)")   # Table S1/S3 (physiological/systems parameter)
    kkill_PNL <- fixed(19.502) ; label("Maximum prednisolone apoptotic induction (unitless)")   # Table S1/S3 (physiological/systems parameter)
    kkill_RTX <- fixed(1) ; label("Maximum RTX apoptotic induction on CD20+ cells (unitless)")   # S4 Step-3 kkill,RTX=1 FIX
    kkillpc_ineb <- fixed(2147.5) ; label("Maximum INEB apoptotic induction on ASCs (unitless)")   # S4 Step-2c kkill,ASC,INEB=2.15e3 (CV 13.3%)
    k_migration_b_cell <- fixed(6.6667) ; label("B-cell/ASC migration rate constant between compartments (1/h)")   # Table S1/S3; B cells migrated irrespective of the direction of blood flow usually
    kp_bone_marrow <- fixed(0.17) ; label("mAb partition coefficient to bone marrow (unitless)")   # Table S1/S3; [131]I-Rituximab for NHL patients. Red marrow-to-plasma activity concentration r
    kp_bone_marrow_mp <- fixed(0.86064) ; label("Methylprednisolone partition coefficient to BM (unitless)")   # Table S1/S3; In silico calculation [Nakada T & Mager DE, RA-BCD model].
    ktrans_afnb <- fixed(0.027778) ; label("NB-to-PB transduction transit rate constant (1/h)")   # Table S1/S3; NB-to-PB transit, median time ~1.5 days (Cyster & Allen 2019)
    ktrans_gcb <- fixed(0.002) ; label("GCB transduction transit rate constant (1/h)")   # Table S1/S3; Ag-specific GCB cells have been widely observed for 14-28 days (median, 21 days)
    q_lymph_tight <- fixed(0.04028) ; label("One-third of total lymph flow (L/h)")   # Table S1/S3 (physiological/systems parameter)
    q_lymph_leaky <- fixed(0.08056) ; label("Two-thirds of total lymph flow (L/h)")   # Table S1/S3 (physiological/systems parameter)
    q_lymph_total <- fixed(0.1208) ; label("Total lymph flow (L/h)")   # Table S1/S3 (physiological/systems parameter)
    mw_ineb <- fixed(149000) ; label("Molecular weight of INEB (g/mol)")   # Table S1/S3 (physiological/systems parameter)
    mw_rtx <- fixed(144510) ; label("Molecular weight of RTX (ng/nmol)")   # Table S1/S3 (physiological/systems parameter)
    q_bone_marrow <- fixed(2.554) ; label("Bone-marrow blood flow (L/h)")   # Table S1/S3 (physiological/systems parameter)
    qperi <- fixed(28.2583) ; label("Peripheral steroid distribution flow (L/h)")   # Table S1/S3; [Nakada T & Mager DE, RA-BCD model]
    cd20_per_cell <- fixed(56334) ; label("Surface CD20 receptor density (molecules/cell)")   # Table S1/S3; Surface CD20 density per cell [D'Arena G, 2000]
    wt_ref <- fixed(70) ; label("Reference body weight (kg)")   # Table S1/S3; Standard BW per person.
    sf_cd20preb <- fixed(0.5) ; label("Fractional CD20 expression on pre-B cells (unitless)")   # Table S1/S3; Manually set value. CD20 Expression of PreB-I cells is not as much as plasmablas
    reflection_vascular_leaky_ineb <- fixed(0.84084) ; label("Vascular reflection coefficient, leaky tissues, INEB (unitless)")   # S4 Step-1a sigma1,INEB=0.841 (CV 5.7%)
    reflection_vascular_leaky_rtx <- fixed(0.81723) ; label("Vascular reflection coefficient, leaky tissues, RTX (unitless)")   # S4 Step-1b sigma1,RTX=0.817 (CV 30.1%)
    reflection_vascular_tight_ineb <- fixed(0.91712) ; label("Vascular reflection coefficient, tight tissues, INEB (unitless)")   # S4 Step-1a sigma2,INEB=0.917 (CV 8.3%)
    reflection_vascular_tight_rtx <- fixed(1) ; label("Vascular reflection coefficient, tight tissues, RTX (unitless)")   # S4 Step-1b sigma2,RTX=1.00 (CV <0.1%)
    reflection_lymph <- fixed(0.2) ; label("Lymphatic capillary reflection coefficient (unitless)")   # Table S1/S3 (physiological/systems parameter)
    smax_gcb_st <- fixed(38008) ; label("Maximum glucocorticoid stimulation of GCB transduction (unitless)")   # S4 Step-2c Smax,GCB,ST=3.80e4 (CV 27.4%)
    smax_mp <- fixed(0.01783) ; label("Maximum glucocorticoid stimulation of B-cell differentiation (unitless)")   # S4 Step-2a Smax,BM,ST=0.0178 (CV 5.0%)
    v_bone_marrow <- fixed(1.12192) ; label("Bone-marrow volume (L)")   # Table S1/S3; [Sender R et al, 2023]
    v_tissue_leaky <- fixed(4.368) ; label("Leaky (fenestrated-endothelium) tissue volume (L)")   # Table S1/S3 (physiological/systems parameter)
    v_lymph <- fixed(5.2) ; label("Total lymph volume (L)")   # Table S1/S3 (physiological/systems parameter)
    v_peri_st <- fixed(41.4985) ; label("Peripheral steroid distribution volume (L)")   # Table S1/S3 (physiological/systems parameter)
    v_serum <- fixed(3) ; label("Serum volume (L)")   # Table S1/S3 (physiological/systems parameter)
    v_slo <- fixed(0.38164) ; label("Secondary lymphoid organ volume (L)")   # Table S1/S3; [Sender R et al, 2023]
    v_sys <- fixed(5.274) ; label("Systemic circulation (peripheral blood) volume (L)")   # Table S1/S3; [Sender R et al, 2023]
    v_tissue_tight <- fixed(8.112) ; label("Tight (continuous-endothelium) tissue volume (L)")   # Table S1/S3 (physiological/systems parameter)
    vmax_ineb <- fixed(0.092389) ; label("Maximum CD19-mediated elimination rate of INEB (nmol/h)")   # S4 Step-1a Vmax,INEB=9.24e-2 nmol/h/70kg (CV 44.4%)
  })

  model({

    # --- Fixed physical constant ---
    AVO <- 602200000   # Avogadro constant, megamolecule/nanomole (sheet param named NA)

    # --- Body-weight scaling of volumes, flows and clearances (WT covariate; reference SBW) ---
    Vserum <- v_serum*WT/wt_ref
    Vlymph <- v_lymph*WT/wt_ref
    Vti <- v_tissue_tight*WT/wt_ref
    Vle <- v_tissue_leaky*WT/wt_ref
    Vsys <- v_sys*WT/wt_ref
    Vslo <- v_slo*WT/wt_ref
    Vbm <- v_bone_marrow*WT/wt_ref
    Vperi <- v_peri_st*WT/wt_ref
    L1_BW <- q_lymph_tight*WT/wt_ref
    L2_BW <- q_lymph_leaky*WT/wt_ref
    Ltot_BW <- q_lymph_total*WT/wt_ref
    Qbm_BW <- q_bone_marrow*WT/wt_ref
    Qperi_BW <- qperi*WT/wt_ref
    CL_INEB_BW <- cl_ineb*WT/wt_ref
    CL_RTX_BW <- cl_rtx*WT/wt_ref
    CL_MP_BW <- cl_mp*WT/wt_ref

    # --- Derived constants (closed-form steady-state and binding relations from the deposited model's initial/repeated-assignment rules; BW-independent, so inlined at their verified values) ---
    ckdf <- 0.04020866693
    ckap_P <- 0.006452789014
    kin_B <- 0.01111027757
    km_TB <- 2.286876937
    alpha <- 26.5742724
    beta1 <- 1.746642756
    beta2 <- 3.904782049
    beta3 <- 11.293386
    kin_MB <- 7.121442954
    kin_PC <- 0.08503975656
    kin_PB <- 0.02410304141
    kon_RTX <- 0.01725499974
    koff_RTX <- 0.0196499937
    KC50_RTX <- 0.634015694
    Rs_NT <- 12.40116656
    km_NB <- 6.6667
    ksb_PC <- 6.6667
    ksl_PC <- 6.6667
    kbs <- 6.6667
    kin_GCB <- 0.002
    kin_transAFNB <- 0.027778
    Eff_IL6_df <- 1.045412795
    Eff_IL6_app <- 0.7821562441
    kkill_PNS <- 19.502
    kap_P <- 0.00825
    BS_CD19 <- 172.3
    BS_IB_bm <- 54.02656749
    BS_IL6_s <- 0.402532
    BS_IL6R_s <- 601.942
    BS_MB_bm <- 7334.843007
    BS_MB_s <- 31.131
    BS_MB_slo <- 1029750.359
    BS_NB_bm <- 44.68855844
    BS_NB_s <- 153.08
    BS_PB_bm <- 5.851150447
    BS_PB_s <- 1.2459
    BS_PB_slo <- 17.20082462
    BS_PC_bm <- 1305.474859
    BS_PC_s <- 0.491803
    BS_PC_slo <- 6185.334643
    BS_PreB_bm <- 16.67486651
    BS_ProB_bm <- 11.50562107
    BS_RLIL6_s <- 0.07890989297
    BS_TB_bm1 <- 10.50514189
    BS_TB_bm2 <- 279.1665022
    BS_TB_s <- 12.344
    BS_TCZss_s <- 1086770

    # --- Concentrations from compartment amounts ---
    RTX_s <- A_RTX_s/Vserum
    RTX_ly <- A_RTX_ly/Vlymph
    RTX_ti <- A_RTX_ti/Vti
    RTX_le <- A_RTX_le/Vle
    NB_s <- A_NB_s/Vsys
    TB_s <- A_TB_s/Vsys
    MB_s <- A_MB_s/Vsys
    PC_s <- A_PC_s/Vsys
    RTB_s <- A_RTB_s/Vsys
    RNB_s <- A_RNB_s/Vsys
    RMB_s <- A_RMB_s/Vsys
    PB_s <- A_PB_s/Vsys
    MB_slo <- A_MB_slo/Vslo
    PC_slo <- A_PC_slo/Vslo
    PB_slo <- A_PB_slo/Vslo
    RMB_slo <- A_RMB_slo/Vslo
    TB_bm1 <- A_TB_bm1/Vbm
    NB_bm <- A_NB_bm/Vbm
    TB_bm2 <- A_TB_bm2/Vbm
    MB_bm <- A_MB_bm/Vbm
    PC_bm <- A_PC_bm/Vbm
    ProB_bm <- A_ProB_bm/Vbm
    PreB_bm <- A_PreB_bm/Vbm
    IB_bm <- A_IB_bm/Vbm
    RPreB_bm <- A_RPreB_bm/Vbm
    RIB_bm <- A_RIB_bm/Vbm
    RTB_bm1 <- A_RTB_bm1/Vbm
    RNB_bm <- A_RNB_bm/Vbm
    PB_bm <- A_PB_bm/Vbm
    RMB_bm <- A_RMB_bm/Vbm
    MP_pl <- A_MP_pl/Vserum
    MP_prodrug <- A_MP_prodrug/Vserum
    MP_bm <- A_MP_bm/Vbm
    MP_pe <- A_MP_pe/Vperi
    RTX_bm <- A_RTX_bm/Vbm
    INEB_s <- A_INEB_s/Vserum
    INEB_ly <- A_INEB_ly/Vlymph
    INEB_ti <- A_INEB_ti/Vti
    INEB_le <- A_INEB_le/Vle
    INEB_bm <- A_INEB_bm/Vbm

    # --- Homeostatic feedback signals (repeated assignments) ---
    AF_B <- (TB_s+NB_s) / (BS_TB_s+BS_NB_s)
    AF_MB <- (MB_s)/(BS_MB_s)
    AF_PC <- (PC_s) / (BS_PC_s)
    Eff_MPbm <- fu_MP*MP_bm

    # --- Reaction rates (verbatim from the deposited SimBiology model; concentration/time in each reaction's own compartment) ---
    r_RTX_CL <- CL_RTX_BW*RTX_s
    r_Dist_s_to_ti_RTX <- (1-reflection_vascular_leaky_rtx)*L1_BW*RTX_s
    r_Dist_s_to_le_RTX <- (1-reflection_vascular_tight_rtx)*L2_BW*RTX_s
    r_Dist_ti_to_ly_RTX <- (1-reflection_lymph)*L1_BW*RTX_ti
    r_Dist_le_to_ly_RTX <- (1-reflection_lymph)*L2_BW*RTX_le
    r_Dist_ly_to_s_RTX <- Ltot_BW*RTX_ly
    r_Synthesis_ProB <- kin_B*(1/AF_B)^(pow_feedback_b_cell)
    r_Migration_Systemic_BM_PC <- ksb_PC*PC_s-kbs*PC_bm/kp_bone_marrow_plasma_cell*Vbm/Vsys
    r_Migration_Systemic_BM_MB <- kbs*MB_s-kbs*MB_bm/kp_bone_marrow_b_cell*Vbm/Vsys
    r_Apop_TB_s <- kap_b*TB_s * (1+kkill_INEB*INEB_s/(kc50_ineb+INEB_s)) * (1+kkill_RTX*RTX_s/(KC50_RTX+RTX_s)) * (1+(kkill_PNL/kc50_pn*0+kkill_PNS/kc50_pn*fu_PNS*0+kkill_MP/kc50_mp*fu_MP*MP_pl)/((0/kc50_pn+fu_PNS*0/kc50_pn+fu_MP*MP_pl/kc50_mp)+1))
    r_Apop_NB_s <- kap_b*NB_s *  (1+kkill_INEB*INEB_s/(kc50_ineb+INEB_s)) * (1+kkill_RTX*RTX_s/(KC50_RTX+RTX_s)) * (1+(kkill_PNL/kc50_pn*0+kkill_PNS/kc50_pn*fu_PNS*0+kkill_MP/kc50_mp*fu_MP*MP_pl)/((0/kc50_pn+fu_PNS*0/kc50_pn+fu_MP*MP_pl/kc50_mp)+1))
    r_Apop_PC_s <- ckap_P*PC_s*(1+kkillpc_ineb*INEB_s/(kc50pc_ineb+INEB_s))*(1+(kkill_PNL/kc50_pn*0+kkill_PNS/kc50_pn*fu_PNS*0+kkill_MP/kc50_mp*fu_MP*MP_pl)/((0/kc50_pn+fu_PNS*0/kc50_pn+fu_MP*MP_pl/kc50_mp)+1))
    r_Apop_MB_s <- kap_b*MB_s*(1+kkill_INEB*INEB_s/(kc50_ineb+INEB_s))*(1+kkill_RTX*RTX_s/(KC50_RTX+RTX_s)) * (1+(kkill_PNL/kc50_pn*0+kkill_PNS/kc50_pn*fu_PNS*0+kkill_MP/kc50_mp*fu_MP*MP_pl)/((0/kc50_pn+fu_PNS*0/kc50_pn+fu_MP*MP_pl/kc50_mp)+1))
    r_Differentiation_TB_1a <- ckdf*TB_bm1/kp_bone_marrow_b_cell*(1+smax_mp*Eff_MPbm)
    r_Differentiation_TB_2a <- ckdf*TB_bm2/kp_bone_marrow_b_cell*(1+smax_mp*Eff_MPbm)
    r_Migration_TB <- km_TB*TB_bm1/kp_bone_marrow_b_cell
    r_Migration_NB <- km_NB*NB_bm/kp_bone_marrow_b_cell
    r_Migration_SLO_Systemic_MB <- k_migration_b_cell*MB_s-k_migration_b_cell*MB_slo/kp_secondary_lymphoid_organ_b_cell*Vslo/Vsys
    r_Migration_SLO_Systemic_PC <- ksl_PC*PC_s-k_migration_b_cell*PC_slo/kp_secondary_lymphoid_organ_plasma_cell*Vslo/Vsys
    r_Differentiation_to_MB_in_GCB <- kin_MB * vGCB2^pow_feedback_memory_b_cell * Eff_IL6_df * (1/AF_MB)^pow_feedback_memory_b_cell
    r_Differentiation_TB_1b <- alpha*ckdf*TB_bm1/kp_bone_marrow_b_cell*(1+smax_mp*Eff_MPbm)
    r_Differentiation_TB_2b <- alpha*ckdf*TB_bm2/kp_bone_marrow_b_cell*(1+smax_mp*Eff_MPbm)
    r_Apop_PC_slo <- ckap_P*PC_slo/kp_secondary_lymphoid_organ_plasma_cell *(1+kkillpc_ineb*INEB_ly/(kc50pc_ineb+INEB_ly)) * (1+(kkill_PNL/kc50_pn*0+kkill_PNS/kc50_pn*fu_PNS*0+kkill_MP/kc50_mp*fu_MP*MP_pe)/((0/kc50_pn+fu_PNS*0/kc50_pn+fu_MP*MP_pe/kc50_mp)+1))
    r_Apop_MB_slo <- kap_slo*MB_slo/kp_secondary_lymphoid_organ_b_cell*(1+kkill_INEB*INEB_ly/(kc50_ineb+INEB_ly))*(1+kkill_RTX*RTX_ly/(KC50_RTX+RTX_ly)) * (1+(kkill_PNL/kc50_pn*0+kkill_PNS/kc50_pn*fu_PNS*0+kkill_MP/kc50_mp*fu_MP*MP_pe)/((0/kc50_pn+fu_PNS*0/kc50_pn+fu_MP*MP_pe/kc50_mp)+1))
    r_Apop_MB_b <- kap_b*MB_bm/kp_bone_marrow_b_cell*(1+kkill_INEB*INEB_bm/(kc50_ineb+INEB_bm))*(1+kkill_RTX*RTX_bm/(KC50_RTX+RTX_bm)) * (1+(kkill_PNL/kc50_pn*0+kkill_PNS/kc50_pn*fu_PNS*0+kkill_MP/kc50_mp*fu_MP*MP_bm)/((0/kc50_pn+fu_PNS*0/kc50_pn+fu_MP*MP_bm/kc50_mp)+1))
    r_Apop_TB_b1 <- kap_b*TB_bm1/kp_bone_marrow_b_cell*(1+kkill_INEB*INEB_bm/(kc50_ineb+INEB_bm))*(1+kkill_RTX*RTX_bm/(KC50_RTX+RTX_bm))*(1+(kkill_PNL/kc50_pn*0+kkill_PNS/kc50_pn*fu_PNS*0+kkill_MP/kc50_mp*fu_MP*MP_bm)/((0/kc50_pn+fu_PNS*0/kc50_pn+fu_MP*MP_bm/kc50_mp)+1))
    r_Apop_NB_b <- kap_b*NB_bm/kp_bone_marrow_b_cell*(1+kkill_INEB*INEB_bm/(kc50_ineb+INEB_bm))*(1+kkill_RTX*RTX_bm/(KC50_RTX+RTX_bm)) * (1+(kkill_PNL/kc50_pn*0+kkill_PNS/kc50_pn*fu_PNS*0+kkill_MP/kc50_mp*fu_MP*MP_bm)/((0/kc50_pn+fu_PNS*0/kc50_pn+fu_MP*MP_bm/kc50_mp)+1))
    r_Apop_PC_b <- kap_bm*PC_bm/kp_bone_marrow_plasma_cell
    r_Dist_bm_to_s_RTX <- Qbm_BW*(RTX_s-RTX_bm/kp_bone_marrow)
    r_Differentiation_to_PC_in_GCB <- kin_PC * vGCB2 * Eff_IL6_df
    r_Dist_bm_to_pl_MP <- Qbm_BW*(MP_pl-MP_bm/kp_bone_marrow_mp)
    r_Dist_pe_to_pl_MP <- Qperi_BW*(MP_pl-MP_pe)
    r_MP_CL <- CL_MP_BW*MP_pl
    r_Differentiation_ProB_1a <- ckdf*ProB_bm/kp_bone_marrow_b_cell*(1+smax_mp*Eff_MPbm)
    r_Differentiation_ProB_1b <- beta1*ckdf*ProB_bm/kp_bone_marrow_b_cell*(1+smax_mp*Eff_MPbm)
    r_Differentiation_PreB_1a <- ckdf*PreB_bm/kp_bone_marrow_b_cell*(1+smax_mp*Eff_MPbm)
    r_Differentiation_PreB_1b <- beta2*ckdf*PreB_bm/kp_bone_marrow_b_cell*(1+smax_mp*Eff_MPbm)
    r_Differentiation_IB_1a <- ckdf*IB_bm/kp_bone_marrow_b_cell*(1+smax_mp*Eff_MPbm)
    r_Differentiation_IB_1b <- beta3*ckdf*IB_bm/kp_bone_marrow_b_cell*(1+smax_mp*Eff_MPbm)
    r_Apop_IB_b <- kap_b*IB_bm/kp_bone_marrow_b_cell*(1+kkill_INEB*INEB_bm/(kc50_ineb+INEB_bm))*(1+kkill_RTX*RTX_bm/(KC50_RTX+RTX_bm))*(1+(kkill_PNL/kc50_pn*0+kkill_PNS/kc50_pn*fu_PNS*0+kkill_MP/kc50_mp*fu_MP*MP_bm)/((0/kc50_pn+fu_PNS*0/kc50_pn+fu_MP*MP_bm/kc50_mp)+1))
    r_Apop_PreB_b <- kap_b*PreB_bm/kp_bone_marrow_b_cell*(1+kkill_INEB*INEB_bm/(kc50_ineb+INEB_bm))*(1+sf_cd20preb*kkill_RTX*RTX_bm/(KC50_RTX+RTX_bm))*(1+(kkill_PNL/kc50_pn*0+kkill_PNS/kc50_pn*fu_PNS*0+kkill_MP/kc50_mp*fu_MP*MP_bm)/((0/kc50_pn+fu_PNS*0/kc50_pn+fu_MP*MP_bm/kc50_mp)+1))
    r_Apop_ProB_b <- kap_b*ProB_bm/kp_bone_marrow_b_cell *(1+kkill_INEB*INEB_bm/(kc50_ineb+INEB_bm))*(1+(kkill_PNL/kc50_pn*0+kkill_PNS/kc50_pn*fu_PNS*0+kkill_MP/kc50_mp*fu_MP*MP_bm)/((0/kc50_pn+fu_PNS*0/kc50_pn+fu_MP*MP_bm/kc50_mp)+1))
    r_Bioconversion_Prodrug_to_MP <- kbcv_mp*MP_prodrug
    r_Drug_Mediated_Int_PreBbm <- kon_RTX*(RTX_bm)*(PreB_bm)/kp_bone_marrow_b_cell-koff_RTX*RPreB_bm/kp_bone_marrow_b_cell*AVO/cd20_per_cell
    r_Drug_Mediated_Int_IBbm <- kon_RTX*(RTX_bm)*(IB_bm)/kp_bone_marrow_b_cell-koff_RTX*RIB_bm/kp_bone_marrow_b_cell*AVO/cd20_per_cell
    r_Drug_Mediated_Int_NBbm <- kon_RTX*(RTX_bm)*(NB_bm)/kp_bone_marrow_b_cell-koff_RTX*RNB_bm/kp_bone_marrow_b_cell*AVO/cd20_per_cell
    r_Drug_Mediated_Int_TBbm <- kon_RTX*(RTX_bm)*(TB_bm1)/kp_bone_marrow_b_cell-koff_RTX*RTB_bm1/kp_bone_marrow_b_cell*AVO/cd20_per_cell
    r_Apop_trPreB_b <- kelm_rtx*RPreB_bm/kp_bone_marrow_b_cell
    r_Apop_trTB_b1 <- kelm_rtx*RTB_bm1/kp_bone_marrow_b_cell
    r_Apop_trIB_b <- kelm_rtx*RIB_bm/kp_bone_marrow_b_cell
    r_Apop_trNB_b <- kelm_rtx*RNB_bm/kp_bone_marrow_b_cell
    r_Drug_Mediated_Int_TBs <- kon_RTX*(RTX_s)*(TB_s)-koff_RTX*RTB_s*AVO/cd20_per_cell
    r_Apop_iTB <- kelm_rtx*RTB_s
    r_Apop_iNB <- kelm_rtx*RNB_s
    r_Drug_Mediated_Int_NBs <- kon_RTX*(RTX_s)*(NB_s)-koff_RTX*RNB_s*AVO/cd20_per_cell
    r_Drug_Mediated_Int_MBs <- kon_RTX*(RTX_s)*(MB_s)-koff_RTX*RMB_s*AVO/cd20_per_cell
    r_Apop_trMBs <- kelm_rtx*RMB_s
    r_INEB_CL <- CL_INEB_BW*INEB_s
    r_Dist_bm_to_s_INEB <- Qbm_BW*(INEB_s-INEB_bm/kp_bone_marrow)
    r_Dist_ly_to_s_INEB <- Ltot_BW*INEB_ly
    r_Dist_ti_to_ly_INEB <- (1-reflection_lymph)*L1_BW*INEB_ti
    r_Dist_s_to_ti_INEB <- (1-reflection_vascular_leaky_ineb)*L1_BW*INEB_s
    r_Dist_le_to_ly_INEB <- (1-reflection_lymph)*L2_BW*INEB_le
    r_Dist_s_to_le_INEB <- (1-reflection_vascular_tight_ineb)*L2_BW*INEB_s
    r_INEB_CL_TMDD <- vmax_ineb*INEB_s/(kd_ineb+INEB_s) * BS_CD19/bsref_cd19
    r_Apop_PB_s <- ckap_P*PB_s*(1+kkillpc_ineb*INEB_s/(kc50pc_ineb+INEB_s))*(1+(kkill_PNL/kc50_pn*0+kkill_PNS/kc50_pn*fu_PNS*0+kkill_MP/kc50_mp*fu_MP*MP_pl)/((0/kc50_pn+fu_PNS*0/kc50_pn+fu_MP*MP_pl/kc50_mp)+1))
    r_Differentiation_to_PB_via_NB_s <- kin_PB*Vsys*(1-(abs(log(1)-log(AF_NB)))^hill_afnb/(c50_afnb^hill_afnb+abs(log(1)-log(AF_NB))^hill_afnb))*max(0,(1+emax_gcb*(log(1/vGCB1)-log(1))))
    r_Apop_PB_b <- ckap_P*PB_bm/1*(1+kkillpc_ineb*INEB_bm/(kc50pc_ineb+INEB_bm))*(1+(kkill_PNL/kc50_pn*0+kkill_PNS/kc50_pn*fu_PNS*0+kkill_MP/kc50_mp*fu_MP*MP_bm)/((0/kc50_pn+fu_PNS*0/kc50_pn+fu_MP*MP_bm/kc50_mp)+1))
    r_Apop_PB_slo <- ckap_P*PB_slo/1*(1+kkillpc_ineb*INEB_ly/(kc50pc_ineb+INEB_ly))*(1+(kkill_PNL/kc50_pn*0+kkill_PNS/kc50_pn*fu_PNS*0+kkill_MP/kc50_mp*fu_MP*MP_pe)/((0/kc50_pn+fu_PNS*0/kc50_pn+fu_MP*MP_pe/kc50_mp)+1))
    r_Migration_SLO_Systemic_PB <- ksl_PC*PB_s-k_migration_b_cell*PB_slo/1*Vslo/Vsys
    r_Migration_Systemic_BM_PB <- ksb_PC*PB_s-kbs*PB_bm/1*Vbm/Vsys
    r_Drug_Mediated_Int_MBbm <- kon_RTX*(RTX_bm)*(MB_bm)/kp_bone_marrow_b_cell-koff_RTX*RMB_bm/kp_bone_marrow_b_cell*AVO/cd20_per_cell
    r_Apop_trNB_b_1 <- kelm_rtx*RMB_bm/kp_bone_marrow_b_cell
    r_Drug_Mediated_Int_MBslo <- kon_RTX*(RTX_ly)*(RMB_slo)/kp_secondary_lymphoid_organ_b_cell-koff_RTX*RMB_slo/kp_secondary_lymphoid_organ_b_cell*AVO/cd20_per_cell
    r_Apop_trNB_b_2 <- kelm_rtx*RMB_slo/kp_secondary_lymphoid_organ_b_cell
    r_Drug_Mediated_Int_MBslo_1 <- kon_RTX*(RTX_ly)*(RMB_slo*cd20_per_cell/AVO)/kp_secondary_lymphoid_organ_b_cell-koff_RTX*RMB_slo/kp_secondary_lymphoid_organ_b_cell
    r_Drug_Mediated_Int_MBs_1 <- kon_RTX*(RTX_s)*(MB_s*cd20_per_cell/AVO)-koff_RTX*RMB_s
    r_Drug_Mediated_Int_MBbm_1 <- kon_RTX*(RTX_bm)*(MB_bm*cd20_per_cell/AVO)/kp_bone_marrow_b_cell-koff_RTX*RMB_bm/kp_bone_marrow_b_cell
    r_Drug_Mediated_Int_NBs_1 <- kon_RTX*(RTX_s)*(NB_s*cd20_per_cell/AVO)-koff_RTX*RNB_s
    r_Drug_Mediated_Int_TBs_1 <- kon_RTX*(RTX_s)*(TB_s*cd20_per_cell/AVO)-koff_RTX*RTB_s
    r_Drug_Mediated_Int_TBbm_1 <- kon_RTX*(RTX_bm)*(TB_bm1*cd20_per_cell/AVO)/kp_bone_marrow_b_cell-koff_RTX*RTB_bm1/kp_bone_marrow_b_cell
    r_Drug_Mediated_Int_IBbm_1 <- kon_RTX*(RTX_bm)*(IB_bm*cd20_per_cell/AVO)/kp_bone_marrow_b_cell-koff_RTX*RIB_bm/kp_bone_marrow_b_cell
    r_Drug_Mediated_Int_PreBbm_1 <- kon_RTX*(RTX_bm)*(PreB_bm*cd20_per_cell/AVO)/kp_bone_marrow_b_cell-koff_RTX*RPreB_bm/kp_bone_marrow_b_cell
    r_Drug_Mediated_Int_NBbm_1 <- kon_RTX*(RTX_bm)*(NB_bm*cd20_per_cell/AVO)/kp_bone_marrow_b_cell-koff_RTX*RNB_bm/kp_bone_marrow_b_cell

    # --- ODEs (amount space): d/dt(amount) = sum of stoichiometry * rate * reaction-compartment volume ---
    d/dt(A_RTX_s) <- -1*r_RTX_CL*Vserum -1*r_Dist_s_to_ti_RTX*Vserum -1*r_Dist_s_to_le_RTX*Vserum +1*r_Dist_ly_to_s_RTX*Vlymph -1*r_Dist_bm_to_s_RTX*Vserum
    d/dt(A_RTX_ly) <- +1*r_Dist_ti_to_ly_RTX*Vti +1*r_Dist_le_to_ly_RTX*Vle -1*r_Dist_ly_to_s_RTX*Vlymph
    d/dt(A_RTX_ti) <- +1*r_Dist_s_to_ti_RTX*Vserum -1*r_Dist_ti_to_ly_RTX*Vti
    d/dt(A_RTX_le) <- +1*r_Dist_s_to_le_RTX*Vserum -1*r_Dist_le_to_ly_RTX*Vle
    d/dt(A_NB_s) <- -1*r_Apop_NB_s*Vsys +1*r_Migration_NB*Vbm -1*r_Drug_Mediated_Int_NBs*Vsys
    d/dt(A_TB_s) <- -1*r_Apop_TB_s*Vsys +1*r_Migration_TB*Vbm -1*r_Drug_Mediated_Int_TBs*Vsys
    d/dt(A_MB_s) <- -1*r_Migration_Systemic_BM_MB*Vsys -1*r_Apop_MB_s*Vsys -1*r_Migration_SLO_Systemic_MB*Vsys -1*r_Drug_Mediated_Int_MBs*Vsys
    d/dt(A_PC_s) <- -1*r_Migration_Systemic_BM_PC*Vsys -1*r_Apop_PC_s*Vsys -1*r_Migration_SLO_Systemic_PC*Vsys
    d/dt(A_RTB_s) <- -1*r_Apop_iTB*Vsys +1*r_Drug_Mediated_Int_TBs_1*Vsys
    d/dt(A_RNB_s) <- -1*r_Apop_iNB*Vsys +1*r_Drug_Mediated_Int_NBs_1*Vsys
    d/dt(A_RMB_s) <- -1*r_Apop_trMBs*Vsys +1*r_Drug_Mediated_Int_MBs_1*Vsys
    d/dt(A_PB_s) <- -1*r_Apop_PB_s*Vsys +1*r_Differentiation_to_PB_via_NB_s -1*r_Migration_SLO_Systemic_PB*Vsys -1*r_Migration_Systemic_BM_PB*Vsys
    d/dt(A_MB_slo) <- +1*r_Migration_SLO_Systemic_MB*Vsys +1*r_Differentiation_to_MB_in_GCB*Vslo -1*r_Apop_MB_slo*Vslo -1*r_Drug_Mediated_Int_MBslo*Vslo
    d/dt(A_PC_slo) <- +1*r_Migration_SLO_Systemic_PC*Vsys -1*r_Apop_PC_slo*Vslo +1*r_Differentiation_to_PC_in_GCB*Vslo
    d/dt(A_PB_slo) <- -1*r_Apop_PB_slo*Vslo +1*r_Migration_SLO_Systemic_PB*Vsys
    d/dt(A_RMB_slo) <- -1*r_Apop_trNB_b_2*Vslo +1*r_Drug_Mediated_Int_MBslo_1*Vslo
    d/dt(A_TB_bm1) <- -1*r_Differentiation_TB_1a*Vbm -1*r_Migration_TB*Vbm -1*r_Apop_TB_b1*Vbm +1*r_Differentiation_IB_1b*Vbm -1*r_Drug_Mediated_Int_TBbm*Vbm
    d/dt(A_NB_bm) <- -1*r_Migration_NB*Vbm +1*r_Differentiation_TB_2b*Vbm -1*r_Apop_NB_b*Vbm -1*r_Drug_Mediated_Int_NBbm*Vbm
    d/dt(A_TB_bm2) <- -1*r_Differentiation_TB_2a*Vbm +1*r_Differentiation_TB_1b*Vbm
    d/dt(A_MB_bm) <- +1*r_Migration_Systemic_BM_MB*Vsys -1*r_Apop_MB_b*Vbm -1*r_Drug_Mediated_Int_MBbm*Vbm
    d/dt(A_PC_bm) <- +1*r_Migration_Systemic_BM_PC*Vsys -1*r_Apop_PC_b*Vbm
    d/dt(A_ProB_bm) <- +1*r_Synthesis_ProB*Vbm -1*r_Differentiation_ProB_1a*Vbm -1*r_Apop_ProB_b*Vbm
    d/dt(A_PreB_bm) <- +1*r_Differentiation_ProB_1b*Vbm -1*r_Differentiation_PreB_1a*Vbm -1*r_Apop_PreB_b*Vbm -1*r_Drug_Mediated_Int_PreBbm*Vbm
    d/dt(A_IB_bm) <- +1*r_Differentiation_PreB_1b*Vbm -1*r_Differentiation_IB_1a*Vbm -1*r_Apop_IB_b*Vbm -1*r_Drug_Mediated_Int_IBbm*Vbm
    d/dt(A_RPreB_bm) <- -1*r_Apop_trPreB_b*Vbm +1*r_Drug_Mediated_Int_PreBbm_1*Vbm
    d/dt(A_RIB_bm) <- -1*r_Apop_trIB_b*Vbm +1*r_Drug_Mediated_Int_IBbm_1*Vbm
    d/dt(A_RTB_bm1) <- -1*r_Apop_trTB_b1*Vbm +1*r_Drug_Mediated_Int_TBbm_1*Vbm
    d/dt(A_RNB_bm) <- -1*r_Apop_trNB_b*Vbm +1*r_Drug_Mediated_Int_NBbm_1*Vbm
    d/dt(A_PB_bm) <- -1*r_Apop_PB_b*Vbm +1*r_Migration_Systemic_BM_PB*Vsys
    d/dt(A_RMB_bm) <- -1*r_Apop_trNB_b_1*Vbm +1*r_Drug_Mediated_Int_MBbm_1*Vbm
    d/dt(A_MP_pl) <- -1*r_Dist_bm_to_pl_MP*Vserum -1*r_Dist_pe_to_pl_MP*Vserum -1*r_MP_CL*Vserum +1*r_Bioconversion_Prodrug_to_MP*Vserum
    d/dt(A_MP_prodrug) <- -1*r_Bioconversion_Prodrug_to_MP*Vserum
    d/dt(A_MP_bm) <- +1*r_Dist_bm_to_pl_MP*Vserum
    d/dt(A_MP_pe) <- +1*r_Dist_pe_to_pl_MP*Vserum
    d/dt(A_RTX_bm) <- +1*r_Dist_bm_to_s_RTX*Vserum
    d/dt(A_INEB_s) <- -1*r_INEB_CL*Vserum -1*r_Dist_bm_to_s_INEB*Vserum +1*r_Dist_ly_to_s_INEB*Vlymph -1*r_Dist_s_to_ti_INEB*Vserum -1*r_Dist_s_to_le_INEB*Vserum -1*r_INEB_CL_TMDD*Vserum
    d/dt(A_INEB_ly) <- -1*r_Dist_ly_to_s_INEB*Vlymph +1*r_Dist_ti_to_ly_INEB*Vti +1*r_Dist_le_to_ly_INEB*Vle
    d/dt(A_INEB_ti) <- -1*r_Dist_ti_to_ly_INEB*Vti +1*r_Dist_s_to_ti_INEB*Vserum
    d/dt(A_INEB_le) <- -1*r_Dist_le_to_ly_INEB*Vle +1*r_Dist_s_to_le_INEB*Vserum
    d/dt(A_INEB_bm) <- +1*r_Dist_bm_to_s_INEB*Vserum

    # --- Transduction-compartment rate rules ---
    d/dt(vGCB1) <- kin_GCB*(NB_s/BS_NB_s)*(1+1*(smax_gcb_st/kc50_mp*fu_MP*MP_pe)/((fu_MP*MP_pe/kc50_mp)+1))*(1/AF_PC)^pow_feedback_plasma_cell-ktrans_gcb*vGCB1
    d/dt(vGCB2) <- ktrans_gcb*(vGCB1^pow_gcb_transduction-vGCB2)
    d/dt(AF_NB) <- kin_transAFNB*(NB_s/BS_NB_s) - ktrans_afnb*AF_NB

    # --- Observables: percentage of baseline in peripheral blood, and serum drug concentrations ---
    CD19_s_percent <- 100*(TB_s+RTB_s+NB_s+RNB_s+MB_s+RMB_s+PB_s+PC_s)/(BS_TB_s+BS_NB_s+BS_MB_s+BS_PB_s+BS_PC_s)
    CD20_s_percent <- 100*(TB_s+RTB_s+NB_s+RNB_s+MB_s+RMB_s)/(BS_TB_s+BS_NB_s+BS_MB_s)
    CD20neg_s_percent <- 100*(PB_s+PC_s)/(BS_PB_s+BS_PC_s)
    TB_s_percent <- (TB_s+RTB_s)/(BS_TB_s)*100
    NB_s_percent <- (NB_s+RNB_s)/(BS_NB_s)*100
    MB_s_percent <- (MB_s+RMB_s)/(BS_MB_s)*100
    PB_s_percent <- (PB_s)/(BS_PB_s)*100
    PC_s_percent <- (PC_s)/(BS_PC_s)*100
    CD27_s_percent <- 100*(MB_s+RMB_s+PB_s+PC_s)/(BS_MB_s+BS_PB_s+BS_PC_s)
    INEB_s_ugmL <- INEB_s*mw_ineb*(10^-6)
    RTX_s_ugmL <- RTX_s*mw_rtx*(10^-6)

    # --- Initial conditions: author-derived steady-state baselines (amount = baseline concentration * compartment volume) ---
    A_NB_s(0) <- 153.08*Vsys
    A_TB_s(0) <- 12.344*Vsys
    A_MB_s(0) <- 31.131*Vsys
    A_PC_s(0) <- 0.491803*Vsys
    A_PB_s(0) <- 1.2459*Vsys
    A_MB_slo(0) <- 1029750.359*Vslo
    A_PC_slo(0) <- 6185.334643*Vslo
    A_PB_slo(0) <- 17.20082462*Vslo
    A_TB_bm1(0) <- 10.50514189*Vbm
    A_NB_bm(0) <- 44.68855844*Vbm
    A_TB_bm2(0) <- 279.1665022*Vbm
    A_MB_bm(0) <- 7334.843007*Vbm
    A_PC_bm(0) <- 1305.474859*Vbm
    A_ProB_bm(0) <- 11.50562107*Vbm
    A_PreB_bm(0) <- 16.67486651*Vbm
    A_IB_bm(0) <- 54.02656749*Vbm
    A_PB_bm(0) <- 5.851150447*Vbm
    vGCB1(0) <- 1
    vGCB2(0) <- 1
    AF_NB(0) <- 1

    # No residual-error model and no IIV: Nakada 2026 is a deterministic
    # systems model. It reports relative standard errors of the fitted
    # parameters (Table S4) but tabulates no residual-error magnitude and no
    # between-subject variance; inter-patient variability in the paper enters
    # through the real-world baseline B-cell subset counts, not through etas.
  })
}
