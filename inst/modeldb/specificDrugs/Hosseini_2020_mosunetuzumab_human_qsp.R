Hosseini_2020_mosunetuzumab_human_qsp <- function() {
  description <- paste(
    "QSP. Human DLBCL / NHL translation of the mechanistic systems",
    "pharmacology model of B- and CD8+ T-lymphocyte dynamics, cytokine",
    "(IL-6) release and antitumor response under the CD20/CD3 bispecific",
    "antibody mosunetuzumab and the CD19/CD3 BiTE blinatumomab. Extends the",
    "cynomolgus monkey calibration across five physiological compartments:",
    "peripheral blood (PB), spleen, lymph nodes (LN), bone marrow (BM) and",
    "an NHL lymph-node tumor (enabled by default via tumor_on = 1; set",
    "tumor_on = 0 with ALL baseline cell densities to reproduce the human",
    "ALL blinatumomab validation). Tracks resting, activated (CD69+) and",
    "post-activated CD8+ T cells, CD19+CD20+ normal and tumor B cells,",
    "CD19+CD20- BM pro-B cells, local and systemic IL-6 kinetics, and",
    "transient injection- and drug-induced T-cell margination. Drug PK uses",
    "an allometrically scaled linear two-compartment model for mosunetuzumab",
    "(ug/kg; 70 kg reference weight) and a linear one-compartment model for",
    "blinatumomab (ug/m^2). Used to evaluate Cycle 1 step-fractionated",
    "mosunetuzumab dosing schedules for CRS mitigation in Phase I NHL.",
    "Deterministic typical-value QSP simulator: variability in the paper was",
    "represented by a 4500-patient virtual population rather than IIV or",
    "residual-error estimates, so no etas or error model are encoded (31 ODE",
    "states).",
    sep = " "
  )
  reference <- paste(
    "Hosseini I, Gadkar K, Stefanich E, Li CC, Sun LL, Chu YW, Ramanujan S.",
    "Mitigating the risk of cytokine release syndrome in a Phase I trial of",
    "CD20/CD3 bispecific antibody mosunetuzumab in NHL: impact of",
    "translational system modeling. npj Syst Biol Appl. 2020;6:28.",
    "doi:10.1038/s41540-020-00145-7. PMCID: PMC7455723.",
    "Equations from Supplementary Method 1 (MOESM1_ESM.pdf) and the authors'",
    "SimBiology project TDBr26_6_paper.sbproj (MOESM3_ESM.zip); parameter",
    "values from Supplementary Table 2 (MOESM2_ESM.xlsx, DLBCL column) and",
    "active SimBiology variants V5, V9, V11, V13, V14, V20, V22, V24, V27,",
    "V28, V34.",
    sep = " "
  )
  vignette <- "Hosseini_2020_mosunetuzumab_qsp"

  # Four dosed compartments: mosunetuzumab IV into `central` (ug/kg),
  # blinatumomab IV infusion into `central_blin` (ug/m^2), plus unit boluses
  # (amt = 1) into `injection_effect` and `drug_effect` to trigger transient
  # T-cell margination at each administration.
  dosing <- c("central", "central_blin", "injection_effect", "drug_effect")

  # Paper-mechanistic QSP states for secondary drug (blinatumomab), transient
  # margination signals, T-cell subsets, B-cell subsets and IL-6 across PB,
  # spleen, lymph nodes, bone marrow and NHL tumor.
  paper_specific_compartments <- c(
    "central_blin",
    "injection_effect",
    "drug_effect",
    "rest_t_pb",
    "act_t_pb",
    "postact_t_pb",
    "b_pb",
    "il6_pb",
    "rest_t_spleen",
    "act_t_spleen",
    "postact_t_spleen",
    "b_spleen",
    "il6_spleen",
    "rest_t_ln",
    "act_t_ln",
    "postact_t_ln",
    "b_ln",
    "il6_ln",
    "rest_t_bm",
    "act_t_bm",
    "postact_t_bm",
    "b1920_bm",
    "b19no20_bm",
    "il6_bm",
    "rest_t_tumor",
    "act_t_tumor",
    "postact_t_tumor",
    "b_tumor",
    "il6_tumor"
  )
  paper_specific_parameters <- c(
    "b19no20_ratio",
    "b_pb_ref",
    "ratio_margination_sensitivity_activated_resting",
    "f_aicd",
    "f_b_exit",
    "f_b_kill",
    "f_drug",
    "f_il6_tiss",
    "f_inj",
    "f_km_tb_kill",
    "f_ta0_apop",
    "f_ta0_deact",
    "f_ta_deact",
    "f_ta_prolif",
    "f_tact",
    "f_tap",
    "f_tr_apop",
    "k_b_apop",
    "k_b_bm_exit",
    "k_b_cell_tumor_proliferation",
    "k_b_kill",
    "k_b_prolif",
    "k_bmat_ratio",
    "k_drug_act_t",
    "k_drug_act_t_blin",
    "k_drug_b",
    "k_drug_b_blin",
    "k_il6_prod",
    "k_t_act",
    "k_t_prolif",
    "k_ta_apop",
    "k_ta_exit",
    "k_tgen",
    "k_tr_exit",
    "kbp_bm",
    "kbp_ln",
    "kbp_spl",
    "kbp_tumor",
    "ktrp_bm",
    "ktrp_ln",
    "ktrp_spl",
    "ktrp_tumor",
    "n_drug_act_t",
    "n_drug_act_t_blin",
    "n_kill",
    "n_kill_blin",
    "s_bt_act",
    "t_half_il6",
    "t_inj_half",
    "tr_pb_ref",
    "tumor_on",
    "vz_blin"
  )

  units <- list(time = "day", dosing = "ug/kg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "mosunetuzumab (TDBc_ugperkg)", units = "ug/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "mosunetuzumab (TDBp_ugperkg)", units = "ug/kg", specimen = "tissue", verified = TRUE),
    central_blin = list(analyte = "blinatumomab (Blinc_ug)", units = "ug/m^2", specimen = "plasma", verified = TRUE),
    injection_effect = list(
      analyte = "injection-stress margination signal",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    drug_effect = list(
      analyte = "drug-induced margination signal",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rest_t_pb = list(
      analyte = "resting CD8+ T cells in peripheral blood",
      units = "cell",
      specimen = "whole blood",
      verified = TRUE
    ),
    act_t_pb = list(
      analyte = "activated CD69+CD8+ T cells in peripheral blood",
      units = "cell",
      specimen = "whole blood",
      verified = TRUE
    ),
    postact_t_pb = list(
      analyte = "post-activated CD8+ T cells in peripheral blood",
      units = "cell",
      specimen = "whole blood",
      verified = TRUE
    ),
    b_pb = list(
      analyte = "CD19+CD20+ B cells in peripheral blood",
      units = "cell",
      specimen = "whole blood",
      verified = TRUE
    ),
    il6_pb = list(analyte = "interleukin-6 in peripheral blood", units = "pg/mL", specimen = "serum", verified = TRUE),
    rest_t_spleen = list(
      analyte = "resting CD8+ T cells in spleen",
      units = "cell",
      specimen = "tissue",
      verified = TRUE
    ),
    act_t_spleen = list(
      analyte = "activated CD69+CD8+ T cells in spleen",
      units = "cell",
      specimen = "tissue",
      verified = TRUE
    ),
    postact_t_spleen = list(
      analyte = "post-activated CD8+ T cells in spleen",
      units = "cell",
      specimen = "tissue",
      verified = TRUE
    ),
    b_spleen = list(analyte = "CD19+CD20+ B cells in spleen", units = "cell", specimen = "tissue", verified = TRUE),
    il6_spleen = list(analyte = "interleukin-6 in spleen", units = "pg/mL", specimen = "tissue", verified = TRUE),
    rest_t_ln = list(
      analyte = "resting CD8+ T cells in lymph nodes",
      units = "cell",
      specimen = "lymph",
      verified = TRUE
    ),
    act_t_ln = list(
      analyte = "activated CD69+CD8+ T cells in lymph nodes",
      units = "cell",
      specimen = "lymph",
      verified = TRUE
    ),
    postact_t_ln = list(
      analyte = "post-activated CD8+ T cells in lymph nodes",
      units = "cell",
      specimen = "lymph",
      verified = TRUE
    ),
    b_ln = list(analyte = "CD19+CD20+ B cells in lymph nodes", units = "cell", specimen = "lymph", verified = TRUE),
    il6_ln = list(analyte = "interleukin-6 in lymph nodes", units = "pg/mL", specimen = "lymph", verified = TRUE),
    rest_t_bm = list(
      analyte = "resting CD8+ T cells in bone marrow",
      units = "cell",
      specimen = "tissue",
      verified = TRUE
    ),
    act_t_bm = list(
      analyte = "activated CD69+CD8+ T cells in bone marrow",
      units = "cell",
      specimen = "tissue",
      verified = TRUE
    ),
    postact_t_bm = list(
      analyte = "post-activated CD8+ T cells in bone marrow",
      units = "cell",
      specimen = "tissue",
      verified = TRUE
    ),
    b1920_bm = list(
      analyte = "CD19+CD20+ B cells in bone marrow",
      units = "cell",
      specimen = "tissue",
      verified = TRUE
    ),
    b19no20_bm = list(
      analyte = "CD19+CD20- pro-B cells in bone marrow",
      units = "cell",
      specimen = "tissue",
      verified = TRUE
    ),
    il6_bm = list(analyte = "interleukin-6 in bone marrow", units = "pg/mL", specimen = "tissue", verified = TRUE),
    rest_t_tumor = list(
      analyte = "resting CD8+ T cells in NHL tumor",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    ),
    act_t_tumor = list(
      analyte = "activated CD69+CD8+ T cells in NHL tumor",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    ),
    postact_t_tumor = list(
      analyte = "post-activated CD8+ T cells in NHL tumor",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    ),
    b_tumor = list(
      analyte = "CD19+CD20+ malignant B cells in NHL tumor",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    ),
    il6_tumor = list(analyte = "interleukin-6 in NHL tumor", units = "pg/mL", specimen = "tumor", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 97L,
    n_studies = 4L,
    weight_median = "70 kg nominal reference body weight used to convert flat mg doses to ug/kg in TDBr26_6_paper.sbproj",
    disease_state = "Relapsed/refractory non-Hodgkin lymphoma / diffuse large B-cell lymphoma (DLBCL); also validated on MRD+ ALL (n = 20) under blinatumomab",
    dose_range = paste(
      "Mosunetuzumab Phase I (NCT02500407, n = 97 first-dose IL-6 patients):",
      "0.05-2.8 mg C1D1 IV, projected to 20 mg q3w non-fractionated,",
      "6.7/6.7/6.7 mg flat-fractionated, 1.6/10/10 mg double-step and",
      "1.6/20 mg single-step fractionated Cycle 1 regimens (4-h IV infusion,",
      "4 cycles q3w). Blinatumomab clinical validation: 15 ug/m^2/day x 4w",
      "in ALL (n = 20), 5/15/60 ug/m^2/day step-up (n = 21) and 60 ug/m^2/day",
      "constant (n = 9) in NHL, and 9/28/112 ug/day x 8w in r/r DLBCL (n = 18).",
      sep = " "
    ),
    notes = paste(
      "Human DLBCL parameterization (Table S2, DLBCL column). In the paper,",
      "inter-patient variability was captured by a 4500-patient NHL virtual",
      "population calibrated to blinatumomab efficacy and IL-6 profiles rather",
      "than population random effects. To reproduce the human ALL validation",
      "(Table S2 ALL column), override tumor_on = 0, tr_pb_ref = 2e5,",
      "b_pb_ref = 7e4.",
      sep = " "
    )
  )

  ini({
    # ---- Mosunetuzumab (TDB) linear two-compartment PK (Table S2, DLBCL) ----
    lcl <- fixed(log(5.4));    label("Mosunetuzumab human elimination clearance Cl_tdb (mL/kg/day)") # Table S2 Cl_tdb = 5.4 mL/kg/day (allometrically scaled from cyno)
    lq  <- fixed(log(24.17));  label("Mosunetuzumab distribution clearance Cld_tdb (mL/kg/day)")     # Table S2 Cld_tdb = 24.17 mL/kg/day
    lvc <- fixed(log(36.78));  label("Mosunetuzumab central volume Vc_tdb (mL/kg)")                  # Table S2 Vc_tdb = 36.78 mL/kg
    lvp <- fixed(log(173.47)); label("Mosunetuzumab peripheral volume Vp_tdb (mL/kg)")               # Table S2 Vp_tdb = 173.47 mL/kg

    # ---- Blinatumomab linear one-compartment PK (Table S2, DLBCL) ----
    cl_blin <- fixed(22300);   label("Blinatumomab systemic clearance Cl_blin (mL/m^2/day)")         # Table S2 Cl_blin = 22300 mL/m2/day (Lit. ref 5)
    vz_blin <- fixed(1610);    label("Blinatumomab distribution volume Vz_blin (mL/m^2)")            # Table S2 Vz_blin = 1610 mL/m2 (Lit. ref 5)

    # ---- Mosunetuzumab T-cell activation (Table S2, DLBCL) ----
    emax_tcell_activation         <- fixed(0.9);    label("Maximal T-cell activation signal VmT (unitless)")                                 # Table S2 VmT = 0.9 (in vitro data)
    f_tact       <- 0.25;          label("Tissue attenuation factor on VmT for T-cell activation fTact (unitless)")         # Table S2 fTact = 0.25 (Estimated)
    km_bt_act    <- 0.716;         label("B:T ratio for half-maximal mosunetuzumab T-cell activation KmBT_act (unitless)")  # Table S2 KmBT_act = 0.716 (Estimated)
    n_drug_act_t <- 0.8;           label("Hill exponent on mosunetuzumab concentration for T-cell activation ndrugactT (unitless)") # Table S2 ndrugactT = 0.8 (Estimated)
    s_bt_act     <- 1.4;           label("Hill exponent on B:T ratio for T-cell activation S (unitless)")                   # Table S2 S = 1.4 (Estimated)
    k_drug_act_t <- 130.083;       label("Mosunetuzumab EC50 for T-cell activation KdrugactT (ng/mL)")                      # Table S2 KdrugactT = 130.083 ng/mL (Estimated)

    # ---- Mosunetuzumab B-cell killing (Table S2, DLBCL) ----
    emax_bcell_killing         <- fixed(0.95);   label("Maximal B-cell killing signal VmB (unitless)")                                    # Table S2 VmB = 0.95 (in vitro data)
    km_tb_kill   <- 0.75;          label("Activated T:B ratio for half-maximal B-cell killing KmTB_kill (unitless)")        # Table S2 KmTB_kill = 0.75 (Estimated)
    f_km_tb_kill <- 10;            label("Tissue multiplier on KmTB_kill for reduced tissue killing fKmTB_kill (unitless)") # Table S2 fKmTB_kill = 10 (Estimated)
    n_kill       <- 1.027;         label("Hill exponent on T:B ratio for mosunetuzumab B-cell killing nkill (unitless)")    # Table S2 nkill = 1.027 (Estimated)
    k_drug_b     <- 1.302;         label("Mosunetuzumab EC50 for B-cell killing KdrugB (ng/mL)")                            # Table S2 KdrugB = 1.302 ng/mL (Estimated)

    # ---- Blinatumomab T-cell activation & B-cell killing (Table S2, DLBCL) ----
    km_bt_act_blin    <- fixed(0.716); label("B:T ratio for half-maximal blinatumomab T-cell activation KmBT_act_blin (unitless)") # Table S2 KmBT_act_blin = 0.716
    n_drug_act_t_blin <- fixed(1);     label("Hill exponent on blinatumomab concentration for T-cell activation ndrugactT_blin (unitless)") # Table S2 ndrugactT_blin = 1
    k_drug_act_t_blin <- fixed(0.1);   label("Blinatumomab EC50 for T-cell activation KdrugactT_blin (ng/mL)")             # Table S2 KdrugactT_blin = 0.1 ng/mL (Lit. refs 1-4)
    km_tb_kill_blin   <- fixed(0.75);  label("Activated T:B ratio for half-maximal blinatumomab B-cell killing KmTB_kill_blin (unitless)") # Table S2 KmTB_kill_blin = 0.75
    n_kill_blin       <- fixed(1.027); label("Hill exponent on T:B ratio for blinatumomab B-cell killing nkill_blin (unitless)") # Table S2 nkill_blin = 1.027
    k_drug_b_blin     <- fixed(0.15);  label("Blinatumomab EC50 for B-cell killing KdrugB_blin (ng/mL)")                   # Table S2 KdrugB_blin = 0.15 ng/mL (Lit. refs 1-4)

    # ---- B-cell dynamics (Table S2 + SimBiology TDBr26_6_paper.sbproj) ----
    k_b_apop    <- 0.02;           label("B-cell apoptosis rate constant kBapop (1/day)")                                  # Table S2 kBapop = 0.02 1/day (Estimated)
    k_b_kill    <- 275.189;        label("B-cell cytolytic killing rate constant kBkill (1/day)")                          # Table S2 kBkill = 275.189 1/day (Estimated)
    f_b_kill    <- 0.1;            label("Tissue attenuation factor on B-cell killing rate fBkill (unitless)")             # Table S2 fBkill = 0.1 (Estimated)
    k_b_prolif  <- 0.05;           label("Homeostatic B-cell proliferation rate constant kBprolif (1/day)")                # Table S2 kBprolif = 0.05 1/day (Estimated)
    f_b_exit    <- fixed(0.333);   label("Ratio of PB-to-tissue B-cell exit rate to kTaexit fBexit (unitless)")            # SimBiology TDBr26_6_paper.sbproj V24 fBexit = 0.333
    k_b_bm_exit <- fixed(0.041);   label("Bone marrow to PB B-cell exit rate constant kBtiss3exit (1/day)")                # SimBiology TDBr26_6_paper.sbproj V14 kBtiss3exit = 0.041 1/day

    # ---- T-cell dynamics (Table S2 + SimBiology TDBr26_6_paper.sbproj) ----
    k_t_prolif  <- fixed(0.7);     label("Fraction of activated T cells undergoing proliferation kTprolif (unitless)")     # Table S2 kTprolif = 0.7
    k_ta_exit   <- 0.123;          label("Activated CD8+ T-cell trafficking rate constant kTaexit (1/day)")                # Table S2 kTaexit = 0.123 1/day (Estimated)
    k_t_act     <- 9.828;          label("CD8+ T-cell activation rate constant kTact (1/day)")                             # Table S2 kTact = 9.828 1/day (Estimated)
    f_ta_deact  <- 0.005;          label("Activated T-cell deactivation factor fTadeact (unitless)")                       # Table S2 fTadeact = 0.005 (Estimated)
    f_tap       <- 3.773;          label("Activated-to-resting T-cell tissue partition ratio fTap (unitless)")             # Table S2 fTap = 3.773 (Estimated)
    k_ta_apop   <- 0.061;          label("Activated CD8+ T-cell apoptosis rate constant kTaapop (1/day)")                  # Table S2 kTaapop = 0.061 1/day (Estimated)
    f_ta_prolif <- 2.106;          label("Activated CD8+ T-cell proliferation rate constant fTaprolif (1/day)")            # Table S2 fTaprolif = 2.106 1/day (Estimated)
    f_tr_apop   <- 0.2;            label("Resting-to-activated T-cell apoptosis rate ratio fTrapop (unitless)")            # Table S2 fTrapop = 0.2 (Estimated)
    k_tr_exit   <- 0.045;          label("Resting and post-activated T-cell trafficking rate constant kTrexit (1/day)")    # Table S2 kTrexit = 0.045 1/day (Estimated)
    f_drug      <- 6.3839;         label("Drug-induced T-cell margination factor fdrug (unitless)")                        # Table S2 fdrug = 6.3839 (Estimated)
    ratio_margination_sensitivity_activated_resting        <- 0.002;          label("Activated-to-resting T-cell margination sensitivity ratio fa0 (unitless)")       # Table S2 fa0 = 0.002 (Estimated)
    f_aicd      <- 1.497;          label("Activation-induced cell death second-order factor fAICD (unitless)")             # Table S2 fAICD = 1.497 (Estimated)
    f_ta0_deact <- 0.001;          label("Post-activated to resting T-cell conversion rate constant fTa0deact (1/day)")    # Table S2 fTa0deact = 0.001 1/day (Estimated)
    f_ta0_apop  <- 2.019;          label("Post-activated to activated T-cell apoptosis ratio fTa0apop (unitless)")         # Table S2 fTa0apop = 2.019 (Estimated)
    f_inj       <- 1;              label("Vehicle/placebo injection T-cell margination factor finj (unitless)")            # Table S2 finj = 1 (Estimated)
    k_tgen      <- fixed(1);       label("Thymic resting T-cell generation rate constant kTgen (1/day)")                   # SimBiology TDBr26_6_paper.sbproj V9 kTgen = 1 1/day
    t_inj_half  <- fixed(1);       label("Half-life of transient injection and drug margination signals tinjhalf (day)")   # SimBiology TDBr26_6_paper.sbproj base tinjhalf = 1 day

    # ---- Human physiology: PB, spleen, LN, BM (Table S2, DLBCL) ----
    tr_pb_ref   <- fixed(500000);  label("Baseline PB resting CD8+ T-cell concentration Trpbref_perml (cells/mL)")         # Table S2 Trpbref_perml = 5e5 cells/mL (Human / DLBCL)
    b_pb_ref    <- fixed(500000);  label("Baseline PB CD19+CD20+ B-cell concentration Bpbref_perml (cells/mL)")            # Table S2 Bpbref_perml = 5e5 cells/mL (Human / DLBCL)
    v_peripheral_blood        <- fixed(5000);    label("Peripheral blood volume Vpb (mL)")                                               # Table S2 Vpb = 5000 mL (Human)
    v_spleen    <- fixed(210);     label("Spleen volume Vtissue (mL)")                                                     # Table S2 Vtissue = 210 mL (Human)
    ktrp_spl    <- fixed(200);     label("Spleen-to-PB baseline resting T-cell partition ratio KTrp (unitless)")           # Table S2 KTrp = 200 (Human; 1e8 / 5e5)
    kbp_spl     <- fixed(333);     label("Spleen-to-PB baseline B-cell partition ratio KBp (unitless)")                    # Table S2 KBp = 333 (Human; 1.665e8 / 5e5)
    pc_drug_spleen <- fixed(0.14);    label("Spleen-to-PB drug concentration partition coefficient Kp (unitless)")            # Table S2 Kp = 0.14 (Shah & Betts 2013)
    v_lymph_node        <- fixed(400);     label("Total lymph node volume Vtissue2 (mL)")                                          # Table S2 Vtissue2 = 400 mL (Human)
    ktrp_ln     <- fixed(190);     label("LN-to-PB baseline resting T-cell partition ratio KTrp2 (unitless)")              # Table S2 KTrp2 = 190 (Human; 9.5e7 / 5e5)
    kbp_ln      <- fixed(190);     label("LN-to-PB baseline B-cell partition ratio KBp2 (unitless)")                       # Table S2 KBp2 = 190 (Human; 9.5e7 / 5e5)
    pc_drug_lymph_node  <- fixed(0.07);    label("LN-to-PB drug concentration partition coefficient Kp2 (unitless)")               # Table S2 Kp2 = 0.07 (Shah & Betts 2013)
    v_bone_marrow        <- fixed(500);     label("Bone marrow volume Vtissue3 (mL)")                                               # Table S2 Vtissue3 = 500 mL (Human)
    ktrp_bm     <- fixed(60);      label("BM-to-PB baseline resting T-cell partition ratio KTrp3 (unitless)")              # Table S2 KTrp3 = 60 (Human; 3e7 / 5e5)
    kbp_bm      <- fixed(80);      label("BM-to-PB baseline CD19+CD20+ B-cell partition ratio KBp3 (unitless)")            # Table S2 KBp3 = 80 (Human; 4e7 / 5e5)
    pc_drug_bone_marrow  <- fixed(0.07);    label("BM-to-PB drug concentration partition coefficient Kp3 (unitless)")               # Table S2 Kp3 = 0.07 (Shah & Betts 2013)
    k_bmat_ratio  <- fixed(0.25);  label("Ratio of B-cell apoptosis rate to pro-B maturation rate kBmat_kBapop_ratio (unitless)") # Table S2 kBmat_kBapop_ratio = 0.25
    b19no20_ratio <- fixed(0.25);  label("BM CD19+CD20- pro-B to CD19+CD20+ B-cell baseline ratio B19no20_B1920_ratio (unitless)") # Table S2 B19no20_B1920_ratio = 0.25

    # ---- DLBCL tumor physiology (Table S2, DLBCL) ----
    tumor_on       <- fixed(1);      label("Switch enabling the NHL tumor compartment tumor_on (unitless)")                # Table S2 tumor_on = 1 (DLBCL)
    v_tumor        <- 49.6;          label("Initial NHL tumor physiological volume Vtumor (mL)")                           # Table S2 Vtumor = 49.6 mL (Estimated, DLBCL)
    ktrp_tumor     <- fixed(125);    label("Tumor-to-PB baseline resting T-cell partition ratio KTrptumor (unitless)")     # Table S2 KTrptumor = 125 (DLBCL; 6.25e7 / 5e5)
    kbp_tumor      <- fixed(6500);   label("Tumor-to-PB baseline B-cell partition ratio KBptumor (unitless)")              # Table S2 KBptumor = 6500 (DLBCL; 3.25e9 / 5e5)
    pc_drug_tumor  <- fixed(0.05);   label("Tumor-to-PB drug concentration partition coefficient Kptumor (unitless)")      # Table S2 Kptumor = 0.05 (Shah & Betts 2013)
    k_b_cell_tumor_proliferation <- fixed(0.025);  label("Constitutive tumor B-cell proliferation rate constant kBtumorprolif (1/day)")  # Table S2 kBtumorprolif = 0.025 1/day (DLBCL; doubling time ~28 days)

    # ---- Cytokine (IL-6) dynamics (Table S2, DLBCL) ----
    k_il6_prod <- 14;                label("IL-6 production rate scaling constant kIL6prod (pg/day)")                      # Table S2 kIL6prod = 14 pg/day (Estimated, DLBCL)
    f_il6_tiss <- 0.0004;            label("Fractional contribution of tissue IL-6 to serum IL-6 IL6_tiss_contribution (unitless)") # Table S2 IL6_tiss_contribution = 4e-4 (Estimated, DLBCL)
    t_half_il6 <- fixed(20);         label("IL-6 elimination half-life thalfIL6 (min)")                                    # Table S2 thalfIL6 = 20 min
  })

  model({
    # 1. PK parameters (mosunetuzumab linear 2-compartment)
    cl <- exp(lcl)
    q  <- exp(lq)
    vc <- exp(lvc)
    vp <- exp(lvp)

    # Local copies of parameters used in additive pairs to avoid rxode2 mu-ref parsing
    kb_apop_loc <- k_b_apop
    kb_mat      <- kb_apop_loc / k_bmat_ratio
    k_il6_deg   <- log(2) / (t_half_il6 / 60 / 24)
    k_inj_deg   <- log(2) / t_inj_half

    # 2. Drug concentrations
    # Mosunetuzumab: amounts in ug/kg, volumes in mL/kg -> ug/mL (*1000 -> ng/mL)
    Cc            <- central / vc
    c_tdb_pb      <- max(Cc, 0) * 1000
    c_tdb_spl     <- pc_drug_spleen * c_tdb_pb
    c_tdb_ln      <- pc_drug_lymph_node * c_tdb_pb
    c_tdb_bm      <- pc_drug_bone_marrow * c_tdb_pb
    c_tdb_tumor   <- tumor_on * pc_drug_tumor * c_tdb_pb

    # Blinatumomab: amount in ug/m^2, volume in mL/m^2 -> *1000 gives ng/mL
    Cc_blin       <- central_blin / vz_blin * 1000
    c_blin_pb     <- max(Cc_blin, 0)
    c_blin_spl    <- pc_drug_spleen * c_blin_pb
    c_blin_ln     <- pc_drug_lymph_node * c_blin_pb
    c_blin_bm     <- pc_drug_bone_marrow * c_blin_pb
    c_blin_tumor  <- tumor_on * pc_drug_tumor * c_blin_pb

    # 3. Cell densities (cells/mL) and ratios
    b_pb_perml      <- b_pb / v_peripheral_blood
    b_spl_perml     <- b_spleen / v_spleen
    b_ln_perml      <- b_ln / v_lymph_node
    b19_bm          <- b19no20_bm + b1920_bm
    b1920_bm_perml  <- b1920_bm / v_bone_marrow
    b19_bm_perml    <- b19_bm / v_bone_marrow
    b_tum_perml     <- b_tumor / v_tumor

    t_pb_total        <- rest_t_pb + act_t_pb + postact_t_pb
    t_pb_perml_total  <- t_pb_total / v_peripheral_blood
    t_spl_total       <- rest_t_spleen + act_t_spleen + postact_t_spleen
    t_ln_total        <- rest_t_ln + act_t_ln + postact_t_ln
    t_bm_total        <- rest_t_bm + act_t_bm + postact_t_bm
    t_tumor_total     <- rest_t_tumor + act_t_tumor + postact_t_tumor

    bt_pb    <- max(b_pb, 0) / max(rest_t_pb + postact_t_pb, 1)
    bt_spl   <- max(b_spleen, 0) / max(rest_t_spleen + postact_t_spleen, 1)
    bt_ln    <- max(b_ln, 0) / max(rest_t_ln + postact_t_ln, 1)
    bt20_bm  <- max(b1920_bm, 0) / max(rest_t_bm + postact_t_bm, 1)
    bt19_bm  <- max(b19_bm, 0) / max(rest_t_bm + postact_t_bm, 1)
    bt_tum   <- max(b_tumor, 0) / max(rest_t_tumor + postact_t_tumor, 1)

    tab_pb   <- max(act_t_pb, 0) / max(b_pb, 1)
    tab_spl  <- max(act_t_spleen, 0) / max(b_spleen, 1)
    tab_ln   <- max(act_t_ln, 0) / max(b_ln, 1)
    tab20_bm <- max(act_t_bm, 0) / max(b1920_bm, 1)
    tab19_bm <- max(act_t_bm, 0) / max(b19_bm, 1)
    tab_tum  <- max(act_t_tumor, 0) / max(b_tumor, 1)

    # 4. Drug- and cell-ratio-dependent activation and killing signals
    tdb_h_pb   <- c_tdb_pb^n_drug_act_t / (k_drug_act_t^n_drug_act_t + c_tdb_pb^n_drug_act_t)
    tdb_h_spl  <- c_tdb_spl^n_drug_act_t / (k_drug_act_t^n_drug_act_t + c_tdb_spl^n_drug_act_t)
    tdb_h_ln   <- c_tdb_ln^n_drug_act_t / (k_drug_act_t^n_drug_act_t + c_tdb_ln^n_drug_act_t)
    tdb_h_bm   <- c_tdb_bm^n_drug_act_t / (k_drug_act_t^n_drug_act_t + c_tdb_bm^n_drug_act_t)
    tdb_h_tum  <- c_tdb_tumor^n_drug_act_t / (k_drug_act_t^n_drug_act_t + c_tdb_tumor^n_drug_act_t)

    blin_h_pb  <- c_blin_pb^n_drug_act_t_blin / (k_drug_act_t_blin^n_drug_act_t_blin + c_blin_pb^n_drug_act_t_blin)
    blin_h_spl <- c_blin_spl^n_drug_act_t_blin / (k_drug_act_t_blin^n_drug_act_t_blin + c_blin_spl^n_drug_act_t_blin)
    blin_h_ln  <- c_blin_ln^n_drug_act_t_blin / (k_drug_act_t_blin^n_drug_act_t_blin + c_blin_ln^n_drug_act_t_blin)
    blin_h_bm  <- c_blin_bm^n_drug_act_t_blin / (k_drug_act_t_blin^n_drug_act_t_blin + c_blin_bm^n_drug_act_t_blin)
    blin_h_tum <- c_blin_tumor^n_drug_act_t_blin / (k_drug_act_t_blin^n_drug_act_t_blin + c_blin_tumor^n_drug_act_t_blin)

    tdb_act_pb   <- emax_tcell_activation * (bt_pb^s_bt_act / (km_bt_act^s_bt_act + bt_pb^s_bt_act)) * tdb_h_pb
    tdb_act_spl  <- f_tact * emax_tcell_activation * (bt_spl^s_bt_act / (km_bt_act^s_bt_act + bt_spl^s_bt_act)) * tdb_h_spl
    tdb_act_ln   <- f_tact * emax_tcell_activation * (bt_ln^s_bt_act / (km_bt_act^s_bt_act + bt_ln^s_bt_act)) * tdb_h_ln
    tdb_act_bm   <- f_tact * emax_tcell_activation * (bt20_bm^s_bt_act / (km_bt_act^s_bt_act + bt20_bm^s_bt_act)) * tdb_h_bm
    tdb_act_tum  <- f_tact * emax_tcell_activation * (bt_tum^s_bt_act / (km_bt_act^s_bt_act + bt_tum^s_bt_act)) * tdb_h_tum

    blin_act_pb  <- emax_tcell_activation * (bt_pb^s_bt_act / (km_bt_act_blin^s_bt_act + bt_pb^s_bt_act)) * blin_h_pb
    blin_act_spl <- f_tact * emax_tcell_activation * (bt_spl^s_bt_act / (km_bt_act_blin^s_bt_act + bt_spl^s_bt_act)) * blin_h_spl
    blin_act_ln  <- f_tact * emax_tcell_activation * (bt_ln^s_bt_act / (km_bt_act_blin^s_bt_act + bt_ln^s_bt_act)) * blin_h_ln
    blin_act_bm  <- f_tact * emax_tcell_activation * (bt19_bm^s_bt_act / (km_bt_act_blin^s_bt_act + bt19_bm^s_bt_act)) * blin_h_bm
    blin_act_tum <- f_tact * emax_tcell_activation * (bt_tum^s_bt_act / (km_bt_act_blin^s_bt_act + bt_tum^s_bt_act)) * blin_h_tum

    km_tb_tiss      <- km_tb_kill * f_km_tb_kill
    km_tb_tiss_blin <- km_tb_kill_blin * f_km_tb_kill

    tdb_kill_pb   <- emax_bcell_killing * (tab_pb^n_kill / (km_tb_kill^n_kill + tab_pb^n_kill)) * (c_tdb_pb / (k_drug_b + c_tdb_pb))
    tdb_kill_spl  <- emax_bcell_killing * (tab_spl^n_kill / (km_tb_tiss^n_kill + tab_spl^n_kill)) * (c_tdb_spl / (k_drug_b + c_tdb_spl))
    tdb_kill_ln   <- emax_bcell_killing * (tab_ln^n_kill / (km_tb_tiss^n_kill + tab_ln^n_kill)) * (c_tdb_ln / (k_drug_b + c_tdb_ln))
    tdb_kill_bm   <- emax_bcell_killing * (tab20_bm^n_kill / (km_tb_tiss^n_kill + tab20_bm^n_kill)) * (c_tdb_bm / (k_drug_b + c_tdb_bm))
    tdb_kill_tum  <- emax_bcell_killing * (tab_tum^n_kill / (km_tb_tiss^n_kill + tab_tum^n_kill)) * (c_tdb_tumor / (k_drug_b + c_tdb_tumor))

    blin_kill_pb  <- emax_bcell_killing * (tab_pb^n_kill_blin / (km_tb_kill_blin^n_kill_blin + tab_pb^n_kill_blin)) * (c_blin_pb / (k_drug_b_blin + c_blin_pb))
    blin_kill_spl <- emax_bcell_killing * (tab_spl^n_kill_blin / (km_tb_tiss_blin^n_kill_blin + tab_spl^n_kill_blin)) * (c_blin_spl / (k_drug_b_blin + c_blin_spl))
    blin_kill_ln  <- emax_bcell_killing * (tab_ln^n_kill_blin / (km_tb_tiss_blin^n_kill_blin + tab_ln^n_kill_blin)) * (c_blin_ln / (k_drug_b_blin + c_blin_ln))
    blin_kill_bm  <- emax_bcell_killing * (tab19_bm^n_kill_blin / (km_tb_tiss_blin^n_kill_blin + tab19_bm^n_kill_blin)) * (c_blin_bm / (k_drug_b_blin + c_blin_bm))
    blin_kill_tum <- emax_bcell_killing * (tab_tum^n_kill_blin / (km_tb_tiss_blin^n_kill_blin + tab_tum^n_kill_blin)) * (c_blin_tumor / (k_drug_b_blin + c_blin_tumor))

    # 5. Intercompartmental trafficking fluxes (no B-cell trafficking into tumor; V34)
    marg_r <- 1 + f_inj * injection_effect + f_drug * drug_effect
    marg_a <- 1 + ratio_margination_sensitivity_activated_resting * (f_inj * injection_effect + f_drug * drug_effect)

    tr_tr_spl  <- k_tr_exit * v_peripheral_blood * (marg_r * (rest_t_pb / v_peripheral_blood) * ktrp_spl - rest_t_spleen / v_spleen)
    tr_tr_ln   <- k_tr_exit * v_peripheral_blood * (marg_r * (rest_t_pb / v_peripheral_blood) * ktrp_ln  - rest_t_ln / v_lymph_node)
    tr_tr_bm   <- k_tr_exit * v_peripheral_blood * (marg_r * (rest_t_pb / v_peripheral_blood) * ktrp_bm  - rest_t_bm / v_bone_marrow)
    tr_tr_tum  <- tumor_on * k_tr_exit * v_peripheral_blood * (marg_r * (rest_t_pb / v_peripheral_blood) * ktrp_tumor - rest_t_tumor / v_tumor)

    ta_tr_spl  <- k_ta_exit * v_peripheral_blood * (marg_a * (act_t_pb / v_peripheral_blood) * ktrp_spl * f_tap - act_t_spleen / v_spleen)
    ta_tr_ln   <- k_ta_exit * v_peripheral_blood * (marg_a * (act_t_pb / v_peripheral_blood) * ktrp_ln  * f_tap - act_t_ln / v_lymph_node)
    ta_tr_bm   <- k_ta_exit * v_peripheral_blood * (marg_a * (act_t_pb / v_peripheral_blood) * ktrp_bm  * f_tap - act_t_bm / v_bone_marrow)
    ta_tr_tum  <- tumor_on * k_ta_exit * v_peripheral_blood * (marg_a * (act_t_pb / v_peripheral_blood) * ktrp_tumor * f_tap - act_t_tumor / v_tumor)

    ta0_tr_spl <- k_tr_exit * v_peripheral_blood * (marg_r * (postact_t_pb / v_peripheral_blood) * ktrp_spl - postact_t_spleen / v_spleen)
    ta0_tr_ln  <- k_tr_exit * v_peripheral_blood * (marg_r * (postact_t_pb / v_peripheral_blood) * ktrp_ln  - postact_t_ln / v_lymph_node)
    ta0_tr_bm  <- k_tr_exit * v_peripheral_blood * (marg_r * (postact_t_pb / v_peripheral_blood) * ktrp_bm  - postact_t_bm / v_bone_marrow)
    ta0_tr_tum <- tumor_on * k_tr_exit * v_peripheral_blood * (marg_r * (postact_t_pb / v_peripheral_blood) * ktrp_tumor - postact_t_tumor / v_tumor)

    b_tr_bm_pb <- k_b_bm_exit * v_peripheral_blood * max(0, b1920_bm / v_bone_marrow - (b_pb / v_peripheral_blood) * kbp_bm)
    b_tr_spl   <- f_b_exit * k_ta_exit * v_peripheral_blood * max(0, (b_pb / v_peripheral_blood) * kbp_spl - b_spleen / v_spleen)
    b_tr_ln    <- f_b_exit * k_ta_exit * v_peripheral_blood * max(0, (b_pb / v_peripheral_blood) * kbp_ln  - b_ln / v_lymph_node)

    # 6. T-cell activation / deactivation fluxes per compartment
    act_r_pb   <- k_t_act * ((tdb_act_pb + blin_act_pb) * rest_t_pb - f_ta_deact * act_t_pb)
    act_a0_pb  <- k_t_act * ((tdb_act_pb + blin_act_pb) * postact_t_pb - f_ta_deact * act_t_pb)
    act_r_spl  <- k_t_act * ((tdb_act_spl + blin_act_spl) * rest_t_spleen - f_ta_deact * act_t_spleen)
    act_a0_spl <- k_t_act * ((tdb_act_spl + blin_act_spl) * postact_t_spleen - f_ta_deact * act_t_spleen)
    act_r_ln   <- k_t_act * ((tdb_act_ln + blin_act_ln) * rest_t_ln - f_ta_deact * act_t_ln)
    act_a0_ln  <- k_t_act * ((tdb_act_ln + blin_act_ln) * postact_t_ln - f_ta_deact * act_t_ln)
    act_r_bm   <- k_t_act * ((tdb_act_bm + blin_act_bm) * rest_t_bm - f_ta_deact * act_t_bm)
    act_a0_bm  <- k_t_act * ((tdb_act_bm + blin_act_bm) * postact_t_bm - f_ta_deact * act_t_bm)
    act_r_tum  <- k_t_act * ((tdb_act_tum + blin_act_tum) * rest_t_tumor - f_ta_deact * act_t_tumor)
    act_a0_tum <- k_t_act * ((tdb_act_tum + blin_act_tum) * postact_t_tumor - f_ta_deact * act_t_tumor)

    # 7. ODEs -- Drug PK and margination signals
    d/dt(central)          <- -(cl / vc) * central - q * (central / vc - peripheral1 / vp)
    d/dt(peripheral1)      <-  q * (central / vc - peripheral1 / vp)
    d/dt(central_blin)     <- -(cl_blin / vz_blin) * central_blin
    d/dt(injection_effect) <- -k_inj_deg * injection_effect
    d/dt(drug_effect)      <- -k_inj_deg * drug_effect

    # 8. ODEs -- CD8+ T cells in PB, spleen, LN, BM, tumor
    t_gen_pb <- k_tgen * v_peripheral_blood * tr_pb_ref * max(0, 1 - t_pb_perml_total / tr_pb_ref)^2
    d/dt(rest_t_pb) <- t_gen_pb -
      f_tr_apop * k_ta_apop * max(0, rest_t_pb - tr_pb_ref * v_peripheral_blood) -
      act_r_pb + f_ta0_deact * postact_t_pb -
      tr_tr_spl - tr_tr_ln - tr_tr_bm - tr_tr_tum
    d/dt(act_t_pb) <- act_r_pb + act_a0_pb -
      k_ta_apop * (act_t_pb + f_aicd * act_t_pb^2 / (v_peripheral_blood * tr_pb_ref)) -
      ta_tr_spl - ta_tr_ln - ta_tr_bm - ta_tr_tum
    d/dt(postact_t_pb) <- -f_ta0_deact * postact_t_pb - act_a0_pb -
      f_ta0_apop * k_ta_apop * postact_t_pb +
      f_ta_prolif * k_t_prolif * act_t_pb -
      ta0_tr_spl - ta0_tr_ln - ta0_tr_bm - ta0_tr_tum

    d/dt(rest_t_spleen) <- tr_tr_spl - act_r_spl + f_ta0_deact * postact_t_spleen -
      f_tr_apop * k_ta_apop * (tr_pb_ref * v_spleen * ktrp_spl) *
        max(0, rest_t_spleen / (tr_pb_ref * v_spleen * ktrp_spl) - 1)
    d/dt(act_t_spleen) <- ta_tr_spl + act_r_spl + act_a0_spl -
      k_ta_apop * (act_t_spleen + f_aicd * act_t_spleen^2 / (ktrp_spl * v_spleen * tr_pb_ref))
    d/dt(postact_t_spleen) <- ta0_tr_spl - f_ta0_deact * postact_t_spleen - act_a0_spl -
      f_ta0_apop * k_ta_apop * postact_t_spleen +
      f_ta_prolif * k_t_prolif * act_t_spleen

    d/dt(rest_t_ln) <- tr_tr_ln - act_r_ln + f_ta0_deact * postact_t_ln -
      f_tr_apop * k_ta_apop * (tr_pb_ref * v_lymph_node * ktrp_ln) *
        max(0, rest_t_ln / (tr_pb_ref * v_lymph_node * ktrp_ln) - 1)
    d/dt(act_t_ln) <- ta_tr_ln + act_r_ln + act_a0_ln -
      k_ta_apop * (act_t_ln + f_aicd * act_t_ln^2 / (v_lymph_node * ktrp_ln * tr_pb_ref))
    d/dt(postact_t_ln) <- ta0_tr_ln - f_ta0_deact * postact_t_ln - act_a0_ln -
      f_ta0_apop * k_ta_apop * postact_t_ln +
      f_ta_prolif * k_t_prolif * act_t_ln

    d/dt(rest_t_bm) <- tr_tr_bm - act_r_bm + f_ta0_deact * postact_t_bm -
      f_tr_apop * k_ta_apop * (tr_pb_ref * v_bone_marrow * ktrp_bm) *
        max(0, rest_t_bm / (tr_pb_ref * v_bone_marrow * ktrp_bm) - 1)
    d/dt(act_t_bm) <- ta_tr_bm + act_r_bm + act_a0_bm -
      k_ta_apop * (act_t_bm + f_aicd * act_t_bm^2 / (v_bone_marrow * ktrp_bm * tr_pb_ref))
    d/dt(postact_t_bm) <- ta0_tr_bm - f_ta0_deact * postact_t_bm - act_a0_bm -
      f_ta0_apop * k_ta_apop * postact_t_bm +
      f_ta_prolif * k_t_prolif * act_t_bm

    d/dt(rest_t_tumor) <- tr_tr_tum - act_r_tum + f_ta0_deact * postact_t_tumor -
      f_tr_apop * k_ta_apop * (tr_pb_ref * v_tumor * ktrp_tumor) *
        max(0, rest_t_tumor / (tr_pb_ref * v_tumor * ktrp_tumor) - 1)
    d/dt(act_t_tumor) <- ta_tr_tum + act_r_tum + act_a0_tum -
      k_ta_apop * (act_t_tumor + f_aicd * act_t_tumor^2 / (v_tumor * ktrp_tumor * tr_pb_ref))
    d/dt(postact_t_tumor) <- ta0_tr_tum - f_ta0_deact * postact_t_tumor - act_a0_tum -
      f_ta0_apop * k_ta_apop * postact_t_tumor +
      f_ta_prolif * k_t_prolif * act_t_tumor

    # 9. ODEs -- B cells in PB, spleen, LN, BM and NHL tumor
    b_pb_ref_total  <- b_pb_ref * v_peripheral_blood
    b_spl_ref_total <- kbp_spl * b_pb_ref * v_spleen
    b_ln_ref_total  <- kbp_ln * b_pb_ref * v_lymph_node
    b20_bm_ref    <- kbp_bm * b_pb_ref * v_bone_marrow
    b19_bm_ref    <- b20_bm_ref * b19no20_ratio
    b_tum_init    <- kbp_tumor * b_pb_ref * v_tumor

    d/dt(b_pb) <- b_tr_bm_pb - b_tr_spl - b_tr_ln +
      k_b_prolif * b_pb_ref_total * max(0, 1 - b_pb / b_pb_ref_total) -
      k_b_kill * (tdb_kill_pb + blin_kill_pb) * b_pb

    d/dt(b_spleen) <- b_tr_spl +
      k_b_prolif * b_spl_ref_total * max(0, 1 - b_spleen / b_spl_ref_total) -
      f_b_kill * k_b_kill * (tdb_kill_spl + blin_kill_spl) * b_spleen

    d/dt(b_ln) <- b_tr_ln +
      k_b_prolif * b_ln_ref_total * max(0, 1 - b_ln / b_ln_ref_total) -
      f_b_kill * k_b_kill * (tdb_kill_ln + blin_kill_ln) * b_ln

    b_gen_bm <- b19_bm_ref * (kb_apop_loc + kb_mat) *
      (1 + 5 * max(0, 1 - (b_pb + b_spleen + b_ln) / (b_pb_ref_total + b_spl_ref_total + b_ln_ref_total)))
    d/dt(b19no20_bm) <- b_gen_bm - kb_mat * b19no20_bm - kb_apop_loc * b19no20_bm +
      k_b_prolif * b19_bm_ref * max(0, 1 - b19no20_bm / b19_bm_ref) -
      f_b_kill * k_b_kill * blin_kill_bm * b19no20_bm

    d/dt(b1920_bm) <- kb_mat * b19no20_bm - kb_apop_loc * b1920_bm - b_tr_bm_pb +
      k_b_prolif * b20_bm_ref * max(0, 1 - b1920_bm / b20_bm_ref) -
      f_b_kill * k_b_kill * (tdb_kill_bm + blin_kill_bm) * b1920_bm

    d/dt(b_tumor) <- tumor_on * (k_b_cell_tumor_proliferation * b_tumor -
      f_b_kill * k_b_kill * (tdb_kill_tum + blin_kill_tum) * b_tumor)

    # 10. ODEs -- Cytokine (IL-6) in PB, spleen, LN, BM and tumor
    d/dt(il6_pb) <- k_il6_prod * (act_t_pb / v_peripheral_blood) * (b_pb_perml / b_pb_ref) *
      (tdb_h_pb + blin_h_pb) - k_il6_deg * il6_pb
    d/dt(il6_spleen) <- k_il6_prod * (act_t_spleen / v_spleen) * (b_spl_perml / (b_pb_ref * kbp_spl)) *
      (tdb_h_spl + blin_h_spl) - k_il6_deg * il6_spleen
    d/dt(il6_ln) <- k_il6_prod * (act_t_ln / v_lymph_node) * (b_ln_perml / (b_pb_ref * kbp_ln)) *
      (tdb_h_ln + blin_h_ln) - k_il6_deg * il6_ln
    d/dt(il6_bm) <- k_il6_prod * (act_t_bm / v_bone_marrow) *
      ((b1920_bm_perml / (b_pb_ref * kbp_bm)) * tdb_h_bm +
       (b19_bm_perml / (b_pb_ref * kbp_bm * (1 + b19no20_ratio))) * blin_h_bm) -
      k_il6_deg * il6_bm
    d/dt(il6_tumor) <- tumor_on * (k_il6_prod * (act_t_tumor / v_tumor) *
      (b_tum_perml / (b_pb_ref * kbp_tumor)) * (tdb_h_tum + blin_h_tum)) -
      k_il6_deg * il6_tumor

    # 11. Initial conditions (homeostatic baseline equilibrium)
    rest_t_pb(0)     <- tr_pb_ref * v_peripheral_blood
    rest_t_spleen(0) <- ktrp_spl * tr_pb_ref * v_spleen
    rest_t_ln(0)     <- ktrp_ln * tr_pb_ref * v_lymph_node
    rest_t_bm(0)     <- ktrp_bm * tr_pb_ref * v_bone_marrow
    rest_t_tumor(0)  <- ktrp_tumor * tr_pb_ref * v_tumor
    b_pb(0)          <- b_pb_ref * v_peripheral_blood
    b_spleen(0)      <- kbp_spl * b_pb_ref * v_spleen
    b_ln(0)          <- kbp_ln * b_pb_ref * v_lymph_node
    b1920_bm(0)      <- kbp_bm * b_pb_ref * v_bone_marrow
    b19no20_bm(0)    <- kbp_bm * b19no20_ratio * b_pb_ref * v_bone_marrow
    b_tumor(0)       <- b_tum_init

    # 12. Derived clinical PD and efficacy observables
    Bpb_per_uL      <- b_pb_perml / 1000
    Tpb_per_uL      <- t_pb_perml_total / 1000
    Ta_pct_pb       <- (act_t_pb / v_peripheral_blood) / max(t_pb_perml_total, 1) * 100
    BT_ratio_spl    <- b_spleen / max(t_spl_total, 1)
    BT_ratio_ln     <- b_ln / max(t_ln_total, 1)
    tumor_change_pct <- (b_tumor / b_tum_init - 1) * 100
    IL6_serum       <- il6_pb + f_il6_tiss * (il6_spleen * v_spleen + il6_ln * v_lymph_node +
      il6_bm * v_bone_marrow + tumor_on * il6_tumor * v_tumor) / v_peripheral_blood
  })
}
