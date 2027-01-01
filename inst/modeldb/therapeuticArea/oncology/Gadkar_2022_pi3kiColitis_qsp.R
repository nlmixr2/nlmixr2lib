Gadkar_2022_pi3kiColitis_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic model of colonic mucosal inflammation and epithelial",
    "barrier damage under prolonged PI3K-inhibitor treatment, used to",
    "predict the onset of diarrhea and colitis. A two-compartment oral",
    "(or IV bolus) PK model drives unbound mucosal and blood",
    "concentrations; the drug inhibits each PI3K isoform (alpha, beta,",
    "gamma, delta) through its own IC50, and the isoform activities",
    "modulate epithelial-cell formation and apoptosis, APC, effector-T-cell,",
    "Treg and neutrophil recruitment, activation, differentiation and",
    "proliferation, and IL-10 / IL-12 production. 21 ODE states: 3 PK",
    "states, 14 mucosal cell and cytokine states, an acute-injury",
    "stimulus (Activating_Event), a cumulative risk state (RISK), a",
    "tissue-exposure AUC and circulating natural Tregs. Outputs",
    "are the epithelial quality, the GI risk score (diarrhea onset when it",
    "exceeds 0.6) and RISK (colitis onset when it exceeds 200). Default",
    "parameters are the authors' baseline virtual patient (SimBiology",
    "variant 'VP0 (baseline VP)') with taselisib PK and potency; the six",
    "other inhibitors (idelalisib, duvelisib, umbralisib, alpelisib,",
    "pictilisib, copanlisib) differ only in the PK, protein-binding and",
    "IC50 parameters listed in population$notes. The published incidences",
    "come from a prevalence-weighted virtual population of 704 parameter",
    "sets, which is not carried here; the model is deterministic.",
    sep = " "
  )
  reference <- paste(
    "Gadkar K, Friedrich C, Hurez V, Ruiz M-L, Dickmann L, Jolly MK,",
    "Schutt L, Jin J, Ware JA, Ramanujan S. Quantitative systems",
    "pharmacology model-based investigation of adverse gastrointestinal",
    "events associated with prolonged treatment with PI3-kinase",
    "inhibitors. CPT Pharmacometrics Syst Pharmacol. 2022;11(5):616-627.",
    "doi:10.1002/psp4.12749.",
    "Equations: Supplement S10 (PSP4-11-616-s002.docx). Parameter values,",
    "dosing and per-drug variants: the authors' deposited SimBiology",
    "project GI_risk_model.sbproj and Parameters.xlsx (PSP4-11-616-s001.zip).",
    sep = " "
  )
  vignette <- "Gadkar_2022_pi3kiColitis_qsp"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "central", "Activating_Event")

  # Mucosal states keep the names of the deposited SimBiology species
  # (Supplement S10 'ODEs'); the drug states use the canonical PK names.
  paper_specific_compartments <- c(
    "T_Eff_act",
    "APC_act",
    "Treg_act",
    "APC_inact",
    "IL_12",
    "IL_10",
    "T_Eff_inact",
    "Treg_inact",
    "T_Eff_CKs",
    "T_quies",
    "Inf_CKs",
    "Activating_Event",
    "Neutrophils",
    "PI3K_Inh_Tissue_AUC",
    "EChealthy",
    "ECact",
    "RISK",
    "nTreg_circ"
  )

  compartmentData <- list(
    depot = list(analyte = "PI3K inhibitor", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "PI3K inhibitor", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "PI3K inhibitor", units = "mg", specimen = "tissue", verified = TRUE),
    T_Eff_act = list(
      analyte = "activated effector CD4 T cells",
      units = "cells/mm2",
      specimen = "tissue",
      verified = TRUE
    ),
    APC_act = list(
      analyte = "activated antigen-presenting cells",
      units = "cells/mm2",
      specimen = "tissue",
      verified = TRUE
    ),
    Treg_act = list(
      analyte = "activated regulatory T cells",
      units = "cells/mm2",
      specimen = "tissue",
      verified = TRUE
    ),
    APC_inact = list(
      analyte = "inactive antigen-presenting cells",
      units = "cells/mm2",
      specimen = "tissue",
      verified = TRUE
    ),
    IL_12 = list(analyte = "IL-12 (normalized to its EC50)", units = "AU", specimen = "tissue", verified = TRUE),
    IL_10 = list(analyte = "IL-10 (normalized to its EC50)", units = "AU", specimen = "tissue", verified = TRUE),
    T_Eff_inact = list(
      analyte = "inactive effector CD4 T cells",
      units = "cells/mm2",
      specimen = "tissue",
      verified = TRUE
    ),
    Treg_inact = list(
      analyte = "inactive regulatory T cells",
      units = "cells/mm2",
      specimen = "tissue",
      verified = TRUE
    ),
    T_Eff_CKs = list(
      analyte = "effector T-cell cytokines (normalized to their EC50)",
      units = "AU",
      specimen = "tissue",
      verified = TRUE
    ),
    T_quies = list(analyte = "quiescent CD4 T cells", units = "cells/mm2", specimen = "tissue", verified = TRUE),
    Inf_CKs = list(
      analyte = "inflammatory cytokines (normalized to their EC50)",
      units = "AU",
      specimen = "tissue",
      verified = TRUE
    ),
    Activating_Event = list(
      analyte = "acute epithelial injury stimulus",
      units = "AU",
      specimen = "not applicable",
      verified = TRUE
    ),
    Neutrophils = list(analyte = "neutrophils", units = "cells/mm2", specimen = "tissue", verified = TRUE),
    PI3K_Inh_Tissue_AUC = list(
      analyte = "cumulative unbound mucosal PI3K-inhibitor exposure",
      units = "ng*h/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    EChealthy = list(
      analyte = "healthy intestinal epithelial cells",
      units = "AU",
      specimen = "tissue",
      verified = TRUE
    ),
    ECact = list(analyte = "activated intestinal epithelial cells", units = "AU", specimen = "tissue", verified = TRUE),
    RISK = list(
      analyte = "cumulative GI risk (colitis driver)",
      units = "AU",
      specimen = "not applicable",
      verified = TRUE
    ),
    nTreg_circ = list(
      analyte = "circulating natural regulatory T cells",
      units = "AU",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human (virtual population)",
    n_subjects = 704L,
    n_studies = NA_integer_,
    disease_state = paste(
      "Patients with cancer (solid tumours or B-cell malignancies)",
      "receiving PI3K inhibitors. Calibrated to the published diarrhea",
      "and colitis incidences of six inhibitors and to individual onset",
      "times for taselisib (proprietary trial data: about 50% diarrhea,",
      "8-10% colitis, onset 3-200 and 80-200 days); copanlisib was held",
      "out for validation."
    ),
    dose_range = paste(
      "Deposited regimens: taselisib 4 mg QD, idelalisib 150 mg BID,",
      "duvelisib 25 mg BID, umbralisib 800 mg QD, alpelisib 300 mg QD,",
      "pictilisib 340 mg QD (all oral), copanlisib 60 mg IV on days 1, 8",
      "and 15 of a 28-day cycle."
    ),
    regions = NA_character_,
    notes = paste(
      "The 704 virtual patients are prevalence-weighted parameter sets",
      "varying 88 mechanistic parameters (authors' VPOP.mat); this file",
      "carries only the baseline virtual patient 'VP0 (baseline VP)'.",
      "Per-drug parameter sets from the deposited SimBiology variants",
      "(CL L/h, Vc L, Q L/h, Vp L, ka 1/h, lag h, bound fraction, and",
      "unbound IC50 alpha / beta / delta / gamma in ng/mL):",
      "taselisib 5, 200, 10, 50, 0.7, 0.2, 0.76, 0.13 / 4 / 0.055 / 0.45;",
      "idelalisib 14.88, 22.65, 11.82, 72.97, 0.482, 0.247, 0.84,",
      "340.64 / 234.71 / 1.04 / 36.97;",
      "duvelisib 5, 200, 10, 50, 0.7, 0.2, 0.7625,",
      "667.81 / 35.43 / 1.04 / 11.26;",
      "umbralisib (TGR-1202) 8.7, 550, 10, 160, 0.8, 0.2, 0.7625,",
      "101200 / 506 / 10.12 / 485;",
      "alpelisib 11.5, 118, 0 (one-compartment), 1, 0.784, 0.489, 0.9,",
      "2.21 / 510 / 110 / 128;",
      "pictilisib 34.12, 441.4, 8.145, 228.1, 2.065, 0.2, 0.95,",
      "1.38 / 37.17 / 0.83 / 22.02;",
      "copanlisib (IV bolus into central) 38.4, 317, 113, 815, -, -, 0.84,",
      "0.276 / 2.05 / 0.387 / 3.54.",
      "The deposit also carries a GDC-0077 (inavolisib) variant that the",
      "paper does not use: CL 5, Vc 200, Q 10, Vp 50, ka 0.7, lag 0.2,",
      "bound fraction 0.37, IC50 0.0184 / 53.36 / 6.3 / 10.3 ng/mL."
    )
  )

  paper_specific_parameters <- c(
    "epi_act_event_lag",
    "epi_act_event_dur",
    "tquies_per_apc_diff",
    "teff_per_apc_activation",
    "treg_per_apc_activation",
    "teff_per_apc_prolif",
    "treg_per_apc_prolif",
    "epi_qual_colitis_w",
    "apc_recruitment_rate_k",
    "infck_apc_recruit_ec50",
    "infck_apc_recruit_emax",
    "pi3kg_apc_recruit_ec50",
    "pi3kg_apc_recruit_emax",
    "teffck_apc_recruit_ec50",
    "teffck_apc_recruit_emax",
    "infck_tquies_recruit_ec50",
    "infck_tquies_recruit_emax",
    "pi3kg_tquies_recruit_ec50",
    "pi3kg_tquies_recruit_emax",
    "teffck_tquies_recruit_ec50",
    "teffck_tquies_recruit_emax",
    "tquies_recruitment_rate_k",
    "apc_activation_rate_k",
    "treg_apc_act_imax",
    "treg_apc_act_ic50",
    "apcact_il10_prod_rate_k",
    "pi3kd_apcil10_prod_rate_ec50",
    "pi3kd_apcil10_prod_rate_emax",
    "treg_il10_prod_rate_k",
    "apcact_il12_prod_rate_k",
    "pi3kd_apcil12_prod_rate_imax",
    "pi3kd_apcil12_prod_rate_ic50",
    "pi3kg_teff_activation_ec50",
    "pi3kg_teff_activation_emax",
    "teffck_teff_activation_ec50",
    "teffck_teff_activation_emax",
    "t_eff_act_rate_k",
    "il10_treg_activation_ec50",
    "il10_treg_activation_emax",
    "pi3kd_treg_activation_ec50",
    "pi3kd_treg_activation_emax",
    "treg_act_rate_k",
    "pi3kd_teff_prolif_ec50",
    "pi3kd_teff_prolif_emax",
    "pi3kg_teff_prolif_ec50",
    "pi3kg_teff_prolif_emax",
    "teffck_teff_prolif_ec50",
    "teffck_teff_prolif_emax",
    "t_eff_prolif_rate_k",
    "il_10_clearance_rate_k",
    "il_12_clearance_rate_k",
    "teff_act_clearance_rate_k",
    "teffck_prod_rate_k",
    "t_eff_ck_clear_rate_k",
    "il10_teff_diff_ic50",
    "il10_teff_diff_imax",
    "il12_teff_diff_ec50",
    "il12_teff_diff_emax",
    "pi3kd_teff_diff_ec50",
    "pi3kd_teff_diff_emax",
    "pi3kg_teff_diff_ec50",
    "pi3kg_teff_diff_emax",
    "t_eff_diff_rate_k",
    "treg_diff_rate_k",
    "il10_treg_diff_ec50",
    "il10_treg_diff_emax",
    "il12_treg_diff_ic50",
    "il12_treg_diff_imax",
    "pi3kd_treg_diff_ec50",
    "pi3kd_treg_diff_emax",
    "pi3kg_treg_diff_ec50",
    "pi3kg_treg_diff_emax",
    "pi3kb_ec_prolif_ec50",
    "pi3kb_ec_prolif_emax",
    "pi3ka_ecquies_apop_imax",
    "pi3ka_ecquies_apop_ic50",
    "epi_quies_apoptosis_rate_k",
    "apcact_clearance_rate_k",
    "apcinact_clearance_rate_k",
    "tquies_clearance_rate_k",
    "teff_inact_clearance_rate_k",
    "treg_inact_clearance_rate_k",
    "treg_act_clearance_rate_k",
    "il10_treg_prolif_ec50",
    "il10_treg_prolif_emax",
    "treg_prolif_rate_k",
    "infck_ntreg_recruit_ec50",
    "infck_ntreg_recruit_emax",
    "teffck_ntreg_recruit_ec50",
    "teffck_ntreg_recruit_emax",
    "ntreg_recruitment_rate_k",
    "ntreg_production_rate_k",
    "teffck_ec_act_emax",
    "infck_ec_act_emax",
    "infck_ec_act_ec50",
    "teffck_ec_act_diff_ec50",
    "apc_inf_ck_prod_rate_k",
    "inf_ck_clearance_rate_k",
    "epi_act_apoptosis_rate_k",
    "pi3ka_ecact_apop_imax",
    "pi3ka_ecact_apop_ic50",
    "ntreg_circ_clearance_rate_k",
    "pi3kd_ntreg_prod_ec50",
    "pi3kd_ntreg_prod_emax",
    "ecact_ecprolif_emax",
    "neutro_clearance_rate_k",
    "infck_neutro_recruit_ec50",
    "infck_neutro_recruit_emax",
    "neutro_recruitment_rate_k",
    "teffck_neutro_recruit_ec50",
    "teffck_neutro_recruit_emax",
    "neutro_ec_act_ec50",
    "neutro_ec_act_emax",
    "pi3kg_neutro_recruit_ec50",
    "pi3kg_neutro_recruit_emax",
    "pi3kg_ntreg_recruit_ec50",
    "pi3kg_ntreg_recruit_emax",
    "eq_apc_act_ic50",
    "eq_apc_act_imax",
    "eq_apc_act_nh",
    "infck_apc_act_ec50",
    "infck_apc_act_emax",
    "ecact_ecprolif_ec50",
    "apc_teff_diff_emax",
    "apc_treg_diff_emax",
    "apc_teff_prolif_emax",
    "apc_teff_act_emax",
    "apc_treg_prolif_emax",
    "apc_treg_act_emax",
    "neutro_inf_ck_prod_rate_k",
    "infck_teff_prolif_ec50",
    "infck_teff_prolif_emax",
    "infck_teff_activation_ec50",
    "infck_teff_activation_emax",
    "treg_teff_prolif_ic50",
    "treg_teff_prolif_imax",
    "pi3kg_treg_prolif_ec50",
    "pi3kg_treg_prolif_emax",
    "pi3kg_treg_activation_ec50",
    "pi3kg_treg_activation_emax",
    "treg_teff_act_ic50",
    "treg_teff_act_imax",
    "infck_neutro_recruit_nh",
    "act_event_clear_rate_k",
    "pi3kd_teff_activation_ec50",
    "pi3kd_teff_activation_emax",
    "pi3kd_treg_prolif_ec50",
    "pi3kd_treg_prolif_emax",
    "pi3ka_ec_prolif_ec50",
    "pi3ka_ec_prolif_emax",
    "kec_activation",
    "kec_formation",
    "tact_gi",
    "apcact_gi",
    "neutro_gi",
    "threshold",
    "k_healing"
  )

  ini({
    # -----------------------------------------------------------------
    # PI3K-inhibitor PK, binding and isoform potency. Defaults are the
    # taselisib values, which equal the 'VP0 (baseline VP)' variant of
    # the deposited SimBiology project (also Parameters.xlsx tab 'All
    # parameters'). Other drugs: population$notes and Table S5.
    # Deposited IC50s are unbound concentrations in ng/mL (Table S3 nM
    # times molecular weight / 1000; taselisib alpha 0.29 nM -> 0.13 ng/mL).
    # -----------------------------------------------------------------
    lka <- fixed(log(0.7)); label("Absorption rate constant (1/h)")  # Table S5 taselisib ka 0.70 1/hr; PI3Kinh_Ka
    lcl <- fixed(log(5)); label("Clearance (L/h)")  # Table S5 taselisib CL 5.0 L/hr; PI3Kinh_CL
    lvc <- fixed(log(200)); label("Central volume of distribution (L)")  # Table S5 taselisib Vc 200.0 L; PI3Kinh_Vc
    lq <- fixed(log(10)); label("Intercompartmental clearance (L/h)")  # Table S5 taselisib Q 10.0 L/hr; PI3Kinh_Q
    lvp <- fixed(log(50)); label("Peripheral volume of distribution (L)")  # Table S5 taselisib Vp 50.0 L; PI3Kinh_Vp
    lfdepot <- fixed(log(1)); label("Fraction of the depot absorbed (unitless)")  # deposit PI3Kinh_F = 1 for every drug
    ltlag <- fixed(log(0.2)); label("Oral absorption lag time (h)")  # deposit PI3Kinh_lag (dose LagParameterName)
    ld1 <- fixed(log(0.1)); label("Duration of the zero-order input into the depot (h)")  # deposit PI3Kinh_duration (dose DurationParameterName)
    fu <- fixed(1 - 0.76); label("Unbound fraction in plasma (unitless)")  # 1 - PI3Kinh_bound_fraction; Table S5 taselisib f 0.76
    lkp_gut <- fixed(log(0.5)); label("Mucosa to unbound-plasma concentration ratio (unitless)")  # deposit PI3Kinh_partition (Mucosa.PI3K_Inhibitor rule)
    lic50_pi3ka <- fixed(log(0.13)); label("Unbound IC50 for PI3K-alpha (ng/mL)")  # deposit PI3Kinh_PI3Ka_IC50; Table S3 0.29 nM
    lic50_pi3kb <- fixed(log(4)); label("Unbound IC50 for PI3K-beta (ng/mL)")  # deposit PI3Kinh_PI3Kb_IC50; 30x alpha (Table S3 footnote)
    lic50_pi3kg <- fixed(log(0.45)); label("Unbound IC50 for PI3K-gamma (ng/mL)")  # deposit PI3Kinh_PI3Kg_IC50; Table S3 0.97 nM
    lic50_pi3kd <- fixed(log(0.055)); label("Unbound IC50 for PI3K-delta (ng/mL)")  # deposit PI3Kinh_PI3Kd_IC50; Table S3 0.12 nM
    imax_pi3ka <- fixed(1); label("Maximal inhibition of PI3K-alpha (fraction)")  # deposit PI3Kinh_PI3Ka_Imax
    imax_pi3kb <- fixed(1); label("Maximal inhibition of PI3K-beta (fraction)")  # deposit PI3Kinh_PI3Kb_Imax
    imax_pi3kg <- fixed(1); label("Maximal inhibition of PI3K-gamma (fraction)")  # deposit PI3Kinh_PI3Kg_Imax
    imax_pi3kd <- fixed(1); label("Maximal inhibition of PI3K-delta (fraction)")  # deposit PI3Kinh_PI3Kd_Imax
    epi_act_event_lag <- fixed(0.2); label("Lag time of an acute-injury dose into Activating_Event (h)")  # deposit dose Epi_activation_single
    epi_act_event_dur <- fixed(0.1); label("Duration of an acute-injury dose into Activating_Event (h)")  # deposit dose Epi_activation_single

    # -----------------------------------------------------------------
    # Mucosal immunology and epithelium. Every value below is the
    # deposited baseline virtual patient (SimBiology variant 'VP0
    # (baseline VP)' = Parameters.xlsx tab 'All parameters', in that
    # tab's row order); rate constants are per hour. Rounded values of
    # the cell half-lives, cytokine clearances (2.77 /h = 15-min
    # half-life) and baseline densities appear in Table S1.
    # -----------------------------------------------------------------
    tquies_per_apc_diff          <- fixed(1); label("Quiescent T cells served per activated APC for differentiation (cells/cell)")
    teff_per_apc_activation      <- fixed(10); label("Effector T cells served per activated APC for activation (cells/cell)")
    treg_per_apc_activation      <- fixed(10); label("Tregs served per activated APC for activation (cells/cell)")
    teff_per_apc_prolif          <- fixed(5); label("Effector T cells served per activated APC for proliferation (cells/cell)")
    treg_per_apc_prolif          <- fixed(5); label("Tregs served per activated APC for proliferation (cells/cell)")
    epi_qual_colitis_w           <- fixed(0.2); label("Weight of epithelial damage (1 - EQ) in the GI risk score (unitless)")
    apc_recruitment_rate_k       <- fixed(0.192068635784105); label("APC recruitment rate constant from blood; cells/mm2/hr per unit source (cells/mm^2/h)")
    infck_apc_recruit_ec50       <- fixed(1); label("Inflammatory cytokines for half-maximal stimulation of APC recruitment (unitless)")
    infck_apc_recruit_emax       <- fixed(20); label("Maximal stimulation of APC recruitment by inflammatory cytokines (unitless)")
    pi3kg_apc_recruit_ec50       <- fixed(1); label("PI3K-gamma activity for half-maximal stimulation of APC recruitment (unitless)")
    pi3kg_apc_recruit_emax       <- fixed(2); label("Maximal stimulation of APC recruitment by PI3K-gamma activity (unitless)")
    teffck_apc_recruit_ec50      <- fixed(1); label("Effector T-cell cytokines for half-maximal stimulation of APC recruitment (unitless)")
    teffck_apc_recruit_emax      <- fixed(20); label("Maximal stimulation of APC recruitment by effector T-cell cytokines (unitless)")
    infck_tquies_recruit_ec50    <- fixed(1); label("Inflammatory cytokines for half-maximal stimulation of quiescent T-cell recruitment (unitless)")
    infck_tquies_recruit_emax    <- fixed(3); label("Maximal stimulation of quiescent T-cell recruitment by inflammatory cytokines (unitless)")
    pi3kg_tquies_recruit_ec50    <- fixed(1); label("PI3K-gamma activity for half-maximal stimulation of quiescent T-cell recruitment (unitless)")
    pi3kg_tquies_recruit_emax    <- fixed(2); label("Maximal stimulation of quiescent T-cell recruitment by PI3K-gamma activity (unitless)")
    teffck_tquies_recruit_ec50   <- fixed(1); label("Effector T-cell cytokines for half-maximal stimulation of quiescent T-cell recruitment (unitless)")
    teffck_tquies_recruit_emax   <- fixed(3); label("Maximal stimulation of quiescent T-cell recruitment by effector T-cell cytokines (unitless)")
    tquies_recruitment_rate_k    <- fixed(0.461535337124289); label("Quiescent CD4 T-cell recruitment rate constant from blood; cells/mm2/hr per unit source (cells/mm^2/h)")
    apc_activation_rate_k        <- fixed(0.0113778992440558); label("APC activation rate constant (1/h)")
    treg_apc_act_imax            <- fixed(0.9); label("Maximal inhibition of APC activation by activated Tregs (fraction)")
    treg_apc_act_ic50            <- fixed(20); label("Activated Treg density for half-maximal inhibition of APC activation (cells/mm^2)")
    apcact_il10_prod_rate_k      <- fixed(0.01136); label("IL-10 production rate constant per activated APC; AU/cell/hr (1/(cell*h))")
    pi3kd_apcil10_prod_rate_ec50 <- fixed(1); label("PI3K-delta activity for half-maximal stimulation of IL-10 production by activated APCs (unitless)")
    pi3kd_apcil10_prod_rate_emax <- fixed(3); label("Maximal stimulation of IL-10 production by activated APCs by PI3K-delta activity (unitless)")
    treg_il10_prod_rate_k        <- fixed(0.0172); label("IL-10 production rate constant per activated Treg; AU/cell/hr (1/(cell*h))")
    apcact_il12_prod_rate_k      <- fixed(0.024); label("IL-12 production rate constant per activated APC; AU/cell/hr (1/(cell*h))")
    pi3kd_apcil12_prod_rate_imax <- fixed(0.75); label("Maximal inhibition of IL-12 production by activated APCs by PI3K-delta activity (fraction)")
    pi3kd_apcil12_prod_rate_ic50 <- fixed(1); label("PI3K-delta activity for half-maximal inhibition of IL-12 production by activated APCs (unitless)")
    pi3kg_teff_activation_ec50   <- fixed(1); label("PI3K-gamma activity for half-maximal stimulation of effector T-cell activation (unitless)")
    pi3kg_teff_activation_emax   <- fixed(1); label("Maximal stimulation of effector T-cell activation by PI3K-gamma activity (unitless)")
    teffck_teff_activation_ec50  <- fixed(0.5); label("Effector T-cell cytokines for half-maximal stimulation of effector T-cell activation (unitless)")
    teffck_teff_activation_emax  <- fixed(20); label("Maximal stimulation of effector T-cell activation by effector T-cell cytokines (unitless)")
    t_eff_act_rate_k             <- fixed(0.000119342254855249); label("Effector T-cell activation rate constant (1/h)")
    il10_treg_activation_ec50    <- fixed(0.5); label("IL-10 for half-maximal stimulation of Treg activation (unitless)")
    il10_treg_activation_emax    <- fixed(20); label("Maximal stimulation of Treg activation by IL-10 (unitless)")
    pi3kd_treg_activation_ec50   <- fixed(1); label("PI3K-delta activity for half-maximal stimulation of Treg activation (unitless)")
    pi3kd_treg_activation_emax   <- fixed(1); label("Maximal stimulation of Treg activation by PI3K-delta activity (unitless)")
    treg_act_rate_k              <- fixed(6.41512998007073e-05); label("Treg activation rate constant (1/h)")
    pi3kd_teff_prolif_ec50       <- fixed(1); label("PI3K-delta activity for half-maximal stimulation of effector T-cell proliferation (unitless)")
    pi3kd_teff_prolif_emax       <- fixed(0.5); label("Maximal stimulation of effector T-cell proliferation by PI3K-delta activity (unitless)")
    pi3kg_teff_prolif_ec50       <- fixed(1); label("PI3K-gamma activity for half-maximal stimulation of effector T-cell proliferation (unitless)")
    pi3kg_teff_prolif_emax       <- fixed(1); label("Maximal stimulation of effector T-cell proliferation by PI3K-gamma activity (unitless)")
    teffck_teff_prolif_ec50      <- fixed(1); label("Effector T-cell cytokines for half-maximal stimulation of effector T-cell proliferation (unitless)")
    teffck_teff_prolif_emax      <- fixed(20); label("Maximal stimulation of effector T-cell proliferation by effector T-cell cytokines (unitless)")
    t_eff_prolif_rate_k          <- fixed(3.68663234689859e-05); label("Effector T-cell proliferation rate constant (1/h)")
    il_10_clearance_rate_k       <- fixed(2.77258872223978); label("IL-10 clearance rate constant; 15-min half-life (1/h)")
    il_12_clearance_rate_k       <- fixed(2.77258872223978); label("IL-12 clearance rate constant; 15-min half-life (1/h)")
    teff_act_clearance_rate_k     <- fixed(0.008); label("Activated effector T-cell clearance rate constant (1/h)")
    teffck_prod_rate_k           <- fixed(0.0338); label("Effector T-cell cytokine production rate constant per activated effector T cell; AU/cell/hr (1/(cell*h))")
    t_eff_ck_clear_rate_k        <- fixed(2.77258872223978); label("Effector T-cell cytokine clearance rate constant; 15-min half-life (1/h)")
    il10_teff_diff_ic50          <- fixed(1); label("IL-10 for half-maximal inhibition of effector T-cell differentiation (unitless)")
    il10_teff_diff_imax          <- fixed(0.5); label("Maximal inhibition of effector T-cell differentiation by IL-10 (fraction)")
    il12_teff_diff_ec50          <- fixed(1); label("IL-12 for half-maximal stimulation of effector T-cell differentiation (unitless)")
    il12_teff_diff_emax          <- fixed(20); label("Maximal stimulation of effector T-cell differentiation by IL-12 (unitless)")
    pi3kd_teff_diff_ec50         <- fixed(1); label("PI3K-delta activity for half-maximal stimulation of effector T-cell differentiation (unitless)")
    pi3kd_teff_diff_emax         <- fixed(0.5); label("Maximal stimulation of effector T-cell differentiation by PI3K-delta activity (unitless)")
    pi3kg_teff_diff_ec50         <- fixed(1); label("PI3K-gamma activity for half-maximal stimulation of effector T-cell differentiation (unitless)")
    pi3kg_teff_diff_emax         <- fixed(1); label("Maximal stimulation of effector T-cell differentiation by PI3K-gamma activity (unitless)")
    t_eff_diff_rate_k            <- fixed(0.000108189414026834); label("Quiescent-to-effector T-cell differentiation rate constant (1/h)")
    treg_diff_rate_k             <- fixed(6.32621016963091e-05); label("Quiescent-to-Treg differentiation rate constant (1/h)")
    il10_treg_diff_ec50          <- fixed(1); label("IL-10 for half-maximal stimulation of Treg differentiation (unitless)")
    il10_treg_diff_emax          <- fixed(20); label("Maximal stimulation of Treg differentiation by IL-10 (unitless)")
    il12_treg_diff_ic50          <- fixed(1); label("IL-12 for half-maximal inhibition of Treg differentiation (unitless)")
    il12_treg_diff_imax          <- fixed(0.5); label("Maximal inhibition of Treg differentiation by IL-12 (fraction)")
    pi3kd_treg_diff_ec50         <- fixed(1); label("PI3K-delta activity for half-maximal stimulation of Treg differentiation (unitless)")
    pi3kd_treg_diff_emax         <- fixed(1); label("Maximal stimulation of Treg differentiation by PI3K-delta activity (unitless)")
    pi3kg_treg_diff_ec50         <- fixed(1); label("PI3K-gamma activity for half-maximal stimulation of Treg differentiation (unitless)")
    pi3kg_treg_diff_emax         <- fixed(1); label("Maximal stimulation of Treg differentiation by PI3K-gamma activity (unitless)")
    pi3kb_ec_prolif_ec50         <- fixed(1); label("PI3K-beta inhibition (1 - activity) for half-maximal reduction of epithelial-cell formation (unitless)")
    pi3kb_ec_prolif_emax         <- fixed(2); label("Maximal reduction of epithelial-cell formation by PI3K-beta inhibition (fraction)")
    pi3ka_ecquies_apop_imax      <- fixed(0.5); label("Maximal inhibition of healthy epithelial-cell apoptosis by PI3K-alpha activity (fraction)")
    pi3ka_ecquies_apop_ic50      <- fixed(1); label("PI3K-alpha activity for half-maximal inhibition of healthy epithelial-cell apoptosis (unitless)")
    epi_quies_apoptosis_rate_k   <- fixed(0.0101337307099407); label("Healthy epithelial-cell apoptosis rate constant (1/h)")
    apcact_clearance_rate_k      <- fixed(0.0289); label("Activated APC clearance rate constant (1/h)")
    apcinact_clearance_rate_k    <- fixed(0.002); label("Inactive APC clearance rate constant (1/h)")
    tquies_clearance_rate_k      <- fixed(0.002); label("Quiescent T-cell clearance rate constant (1/h)")
    teff_inact_clearance_rate_k   <- fixed(0.002); label("Inactive effector T-cell clearance rate constant (1/h)")
    treg_inact_clearance_rate_k   <- fixed(0.002); label("Inactive Treg clearance rate constant (1/h)")
    treg_act_clearance_rate_k     <- fixed(0.008); label("Activated Treg clearance rate constant (1/h)")
    il10_treg_prolif_ec50        <- fixed(1); label("IL-10 for half-maximal stimulation of Treg proliferation (unitless)")
    il10_treg_prolif_emax        <- fixed(20); label("Maximal stimulation of Treg proliferation by IL-10 (unitless)")
    treg_prolif_rate_k           <- fixed(1.77972984907436e-05); label("Treg proliferation rate constant (1/h)")
    infck_ntreg_recruit_ec50     <- fixed(1); label("Inflammatory cytokines for half-maximal stimulation of natural Treg recruitment (unitless)")
    infck_ntreg_recruit_emax     <- fixed(20); label("Maximal stimulation of natural Treg recruitment by inflammatory cytokines (unitless)")
    teffck_ntreg_recruit_ec50    <- fixed(1); label("Effector T-cell cytokines for half-maximal stimulation of natural Treg recruitment (unitless)")
    teffck_ntreg_recruit_emax    <- fixed(20); label("Maximal stimulation of natural Treg recruitment by effector T-cell cytokines (unitless)")
    ntreg_recruitment_rate_k     <- fixed(0.000811374504936677); label("Natural Treg recruitment rate constant from blood; cells/mm2/hr per unit source (cells/mm^2/h)")
    ntreg_production_rate_k      <- fixed(0.006); label("Circulating natural Treg production rate; AU/hr (1/h)")
    teffck_ec_act_emax           <- fixed(10); label("Maximal stimulation of epithelial-cell activation by effector T-cell cytokines (unitless)")
    infck_ec_act_emax            <- fixed(10); label("Maximal stimulation of epithelial-cell activation by inflammatory cytokines (unitless)")
    infck_ec_act_ec50            <- fixed(1); label("Inflammatory cytokines for half-maximal stimulation of epithelial-cell activation (unitless)")
    teffck_ec_act_diff_ec50      <- fixed(1); label("Effector T-cell cytokines for half-maximal stimulation of epithelial-cell activation (unitless)")
    apc_inf_ck_prod_rate_k         <- fixed(0.01); label("Inflammatory cytokine production rate constant per activated APC; AU/cell/hr (1/(cell*h))")
    inf_ck_clearance_rate_k      <- fixed(2.77258872223978); label("Inflammatory cytokine clearance rate constant; 15-min half-life (1/h)")
    epi_act_apoptosis_rate_k     <- fixed(0.0506686535497036); label("Activated epithelial-cell apoptosis rate constant (1/h)")
    pi3ka_ecact_apop_imax        <- fixed(0.5); label("Maximal inhibition of activated epithelial-cell apoptosis by PI3K-alpha activity (fraction)")
    pi3ka_ecact_apop_ic50        <- fixed(1); label("PI3K-alpha activity for half-maximal inhibition of activated epithelial-cell apoptosis (unitless)")
    ntreg_circ_clearance_rate_k  <- fixed(0.002); label("Circulating natural Treg clearance rate constant (1/h)")
    pi3kd_ntreg_prod_ec50        <- fixed(1); label("PI3K-delta activity for half-maximal stimulation of natural Treg production (blood) (unitless)")
    pi3kd_ntreg_prod_emax        <- fixed(2); label("Maximal stimulation of natural Treg production (blood) by PI3K-delta activity (unitless)")
    ecact_ecprolif_emax          <- fixed(1); label("Maximal stimulation of epithelial-cell formation by activated epithelial cells (unitless)")
    neutro_clearance_rate_k      <- fixed(0.03); label("Mucosal neutrophil clearance rate constant (1/h)")
    infck_neutro_recruit_ec50    <- fixed(0.5); label("Inflammatory cytokines for half-maximal stimulation of neutrophil recruitment (unitless)")
    infck_neutro_recruit_emax    <- fixed(80); label("Maximal stimulation of neutrophil recruitment by inflammatory cytokines (unitless)")
    neutro_recruitment_rate_k    <- fixed(0.0720103769372933); label("Neutrophil recruitment rate constant from blood; cells/mm2/hr per unit source (cells/mm^2/h)")
    teffck_neutro_recruit_ec50   <- fixed(1); label("Effector T-cell cytokines for half-maximal stimulation of neutrophil recruitment (unitless)")
    teffck_neutro_recruit_emax   <- fixed(10); label("Maximal stimulation of neutrophil recruitment by effector T-cell cytokines (unitless)")
    neutro_ec_act_ec50           <- fixed(50); label("Neutrophil density for half-maximal stimulation of epithelial-cell activation (cells/mm^2)")
    neutro_ec_act_emax           <- fixed(1); label("Maximal stimulation of epithelial-cell activation by neutrophils (unitless)")
    pi3kg_neutro_recruit_ec50    <- fixed(1); label("PI3K-gamma activity for half-maximal stimulation of neutrophil recruitment (unitless)")
    pi3kg_neutro_recruit_emax    <- fixed(1); label("Maximal stimulation of neutrophil recruitment by PI3K-gamma activity (unitless)")
    pi3kg_ntreg_recruit_ec50     <- fixed(1); label("PI3K-gamma activity for half-maximal stimulation of natural Treg recruitment (unitless)")
    pi3kg_ntreg_recruit_emax     <- fixed(2); label("Maximal stimulation of natural Treg recruitment by PI3K-gamma activity (unitless)")
    eq_apc_act_ic50              <- fixed(0.5); label("Epithelial quality for half-maximal inhibition of APC activation (unitless)")
    eq_apc_act_imax              <- fixed(1); label("Maximal inhibition of APC activation by epithelial quality (fraction)")
    eq_apc_act_nh                <- fixed(5); label("Hill coefficient of epithelial-quality inhibition of APC activation (unitless)")
    infck_apc_act_ec50           <- fixed(1); label("Inflammatory cytokines for half-maximal stimulation of APC activation (unitless)")
    infck_apc_act_emax           <- fixed(20); label("Maximal stimulation of APC activation by inflammatory cytokines (unitless)")
    ecact_ecprolif_ec50          <- fixed(0.1); label("Activated epithelial-cell level for half-maximal stimulation of epithelial-cell formation (unitless)")
    apc_teff_diff_emax           <- fixed(1); label("Maximal stimulation of effector T-cell differentiation by activated APCs (unitless)")
    apc_treg_diff_emax           <- fixed(1); label("Maximal stimulation of Treg differentiation by activated APCs (unitless)")
    apc_teff_prolif_emax         <- fixed(1); label("Maximal stimulation of effector T-cell proliferation by activated APCs (unitless)")
    apc_teff_act_emax            <- fixed(1); label("Maximal stimulation of effector T-cell activation by activated APCs (unitless)")
    apc_treg_prolif_emax         <- fixed(1); label("Maximal stimulation of Treg proliferation by activated APCs (unitless)")
    apc_treg_act_emax            <- fixed(1); label("Maximal stimulation of Treg activation by activated APCs (unitless)")
    neutro_inf_ck_prod_rate_k      <- fixed(0.005); label("Inflammatory cytokine production rate constant per neutrophil; AU/cell/hr (1/(cell*h))")
    infck_teff_prolif_ec50       <- fixed(1); label("Inflammatory cytokines for half-maximal stimulation of effector T-cell proliferation (unitless)")
    infck_teff_prolif_emax       <- fixed(20); label("Maximal stimulation of effector T-cell proliferation by inflammatory cytokines (unitless)")
    infck_teff_activation_ec50   <- fixed(0.5); label("Inflammatory cytokines for half-maximal stimulation of effector T-cell activation (unitless)")
    infck_teff_activation_emax   <- fixed(20); label("Maximal stimulation of effector T-cell activation by inflammatory cytokines (unitless)")
    treg_teff_prolif_ic50        <- fixed(0.1); label("Activated-Treg to inactive-effector ratio for half-maximal inhibition of effector T-cell proliferation (unitless)")
    treg_teff_prolif_imax        <- fixed(0.7); label("Maximal inhibition of effector T-cell proliferation by Tregs (fraction)")
    pi3kg_treg_prolif_ec50       <- fixed(1); label("PI3K-gamma activity for half-maximal stimulation of Treg proliferation (unitless)")
    pi3kg_treg_prolif_emax       <- fixed(1); label("Maximal stimulation of Treg proliferation by PI3K-gamma activity (unitless)")
    pi3kg_treg_activation_ec50   <- fixed(1); label("PI3K-gamma activity for half-maximal stimulation of Treg activation (unitless)")
    pi3kg_treg_activation_emax   <- fixed(1); label("Maximal stimulation of Treg activation by PI3K-gamma activity (unitless)")
    treg_teff_act_ic50           <- fixed(0.1); label("Activated-Treg to inactive-effector ratio for half-maximal inhibition of effector T-cell activation (unitless)")
    treg_teff_act_imax           <- fixed(0.7); label("Maximal inhibition of effector T-cell activation by Tregs (fraction)")
    infck_neutro_recruit_nh      <- fixed(2); label("Hill coefficient of inflammatory-cytokine stimulation of neutrophil recruitment (unitless)")
    act_event_clear_rate_k       <- fixed(0.1); label("Clearance rate constant of the acute-injury activating event (1/h)")
    pi3kd_teff_activation_ec50   <- fixed(1); label("PI3K-delta activity for half-maximal stimulation of effector T-cell activation (unitless)")
    pi3kd_teff_activation_emax   <- fixed(0.5); label("Maximal stimulation of effector T-cell activation by PI3K-delta activity (unitless)")
    pi3kd_treg_prolif_ec50       <- fixed(1); label("PI3K-delta activity for half-maximal stimulation of Treg proliferation (unitless)")
    pi3kd_treg_prolif_emax       <- fixed(1); label("Maximal stimulation of Treg proliferation by PI3K-delta activity (unitless)")
    pi3ka_ec_prolif_ec50         <- fixed(1); label("PI3K-alpha inhibition (1 - activity) for half-maximal reduction of epithelial-cell formation (unitless)")
    pi3ka_ec_prolif_emax         <- fixed(0); label("Maximal reduction of epithelial-cell formation by PI3K-alpha inhibition (fraction)")
    kec_activation               <- fixed(5e-04); label("Healthy-to-activated epithelial-cell transition rate constant (1/h)")
    kec_formation                <- fixed(0.007); label("Zero-order healthy epithelial-cell formation rate; AU/hr (1/h)")
    tact_gi                      <- fixed(150); label("Activated effector T-cell reference density in the GI risk score (cells/mm^2)")
    apcact_gi                    <- fixed(250); label("Activated APC reference density in the GI risk score (cells/mm^2)")
    neutro_gi                     <- fixed(250); label("Neutrophil reference density in the GI risk score (cells/mm^2)")
    threshold                    <- fixed(0.25); label("GI risk score below which the cumulative risk state heals (unitless)")
    k_healing                    <- fixed(0.05); label("Accumulation and healing rate constant of the cumulative risk state RISK (1/h)")
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    fdepot <- exp(lfdepot)
    tlag <- exp(ltlag)
    d1 <- exp(ld1)
    kp_gut <- exp(lkp_gut)
    ic50_pi3ka <- exp(lic50_pi3ka)
    ic50_pi3kb <- exp(lic50_pi3kb)
    ic50_pi3kg <- exp(lic50_pi3kg)
    ic50_pi3kd <- exp(lic50_pi3kd)

    Cc <- 1000 * central / vc
    Cc_unbound <- fu * Cc
    Cmucosa <- kp_gut * Cc_unbound

    PI3Ka_act <- 1 - imax_pi3ka * Cmucosa / (ic50_pi3ka + Cmucosa)
    PI3Kb_act <- 1 - imax_pi3kb * Cmucosa / (ic50_pi3kb + Cmucosa)
    PI3Kg_act <- 1 - imax_pi3kg * Cmucosa / (ic50_pi3kg + Cmucosa)
    PI3Kd_act <- 1 - imax_pi3kd * Cmucosa / (ic50_pi3kd + Cmucosa)
    PI3Kg_act_circ <- 1 - imax_pi3kg * Cc_unbound / (ic50_pi3kg + Cc_unbound)
    PI3Kd_act_circ <- 1 - imax_pi3kd * Cc_unbound / (ic50_pi3kd + Cc_unbound)

    APC_circ <- 1
    T_quies_circ <- 1
    Neutro_circ <- 1

    Epithelial_Quality <- min(1, EChealthy + 0.2 * ECact)
    GI_Risk_Score <- epi_qual_colitis_w * (1 - Epithelial_Quality) +
      (1 - epi_qual_colitis_w) * (T_Eff_act / tact_gi + APC_act / apcact_gi + Neutrophils / neutro_gi) / 3
    APC_Demand <- T_quies / tquies_per_apc_diff + T_Eff_inact / teff_per_apc_activation +
      Treg_inact / treg_per_apc_activation + T_Eff_inact / teff_per_apc_prolif +
      Treg_inact / treg_per_apc_prolif
    apc_ratio <- APC_act / APC_Demand

    APC_recruitment <- apc_recruitment_rate_k * APC_circ *
      (1 + teffck_apc_recruit_emax * T_Eff_CKs / (teffck_apc_recruit_ec50 + T_Eff_CKs) +
        infck_apc_recruit_emax * Inf_CKs / (infck_apc_recruit_ec50 + Inf_CKs)) *
      (1 + pi3kg_apc_recruit_emax * PI3Kg_act_circ / (pi3kg_apc_recruit_ec50 + PI3Kg_act_circ))
    T_cell_recruitment <- tquies_recruitment_rate_k * T_quies_circ *
      (1 + teffck_tquies_recruit_emax * T_Eff_CKs / (teffck_tquies_recruit_ec50 + T_Eff_CKs) +
        infck_tquies_recruit_emax * Inf_CKs / (infck_tquies_recruit_ec50 + Inf_CKs)) *
      (1 + pi3kg_tquies_recruit_emax * PI3Kg_act_circ / (pi3kg_tquies_recruit_ec50 + PI3Kg_act_circ))
    APC_activation_rate <- apc_activation_rate_k * APC_inact *
      (1 + infck_apc_act_emax * Inf_CKs / (infck_apc_act_ec50 + Inf_CKs)) *
      (1 - treg_apc_act_imax * Treg_act / (treg_apc_act_ic50 + Treg_act)) *
      (1 - eq_apc_act_imax * Epithelial_Quality^eq_apc_act_nh /
        (eq_apc_act_ic50^eq_apc_act_nh + Epithelial_Quality^eq_apc_act_nh))
    IL10_production_rate <- treg_il10_prod_rate_k * Treg_act + apcact_il10_prod_rate_k * APC_act *
      (1 + pi3kd_apcil10_prod_rate_emax * PI3Kd_act / (pi3kd_apcil10_prod_rate_ec50 + PI3Kd_act))
    IL12_production_rate <- apcact_il12_prod_rate_k * APC_act *
      (1 - pi3kd_apcil12_prod_rate_imax * PI3Kd_act / (pi3kd_apcil12_prod_rate_ic50 + PI3Kd_act))
    T_Eff_activation_rate <- t_eff_act_rate_k * T_Eff_inact *
      (1 + apc_teff_act_emax * apc_ratio / (1 / teff_per_apc_activation + apc_ratio)) *
      (1 + teffck_teff_activation_emax * T_Eff_CKs / (teffck_teff_activation_ec50 + T_Eff_CKs) +
        infck_teff_activation_emax * Inf_CKs / (infck_teff_activation_ec50 + Inf_CKs)) *
      (1 + pi3kg_teff_activation_emax * PI3Kg_act / (pi3kg_teff_activation_ec50 + PI3Kg_act)) *
      (1 + pi3kd_teff_activation_emax * PI3Kd_act / (pi3kd_teff_activation_ec50 + PI3Kd_act)) *
      (1 - treg_teff_act_imax * (Treg_act / T_Eff_inact) / (treg_teff_act_ic50 + Treg_act / T_Eff_inact))
    Treg_activation_rate <- treg_act_rate_k * Treg_inact *
      (1 + apc_treg_act_emax * apc_ratio / (1 / treg_per_apc_activation + apc_ratio)) *
      (1 + il10_treg_activation_emax * IL_10 / (il10_treg_activation_ec50 + IL_10)) *
      (1 + pi3kd_treg_activation_emax * PI3Kd_act / (pi3kd_treg_activation_ec50 + PI3Kd_act)) *
      (1 + pi3kg_treg_activation_emax * PI3Kg_act / (pi3kg_treg_activation_ec50 + PI3Kg_act))
    T_Eff_proliferation_rate <- t_eff_prolif_rate_k * T_Eff_inact *
      (1 + apc_teff_prolif_emax * apc_ratio / (1 / teff_per_apc_prolif + apc_ratio)) *
      (1 + teffck_teff_prolif_emax * T_Eff_CKs / (teffck_teff_prolif_ec50 + T_Eff_CKs) +
        infck_teff_prolif_emax * Inf_CKs / (infck_teff_prolif_ec50 + Inf_CKs)) *
      (1 + pi3kg_teff_prolif_emax * PI3Kg_act / (pi3kg_teff_prolif_ec50 + PI3Kg_act)) *
      (1 + pi3kd_teff_prolif_emax * PI3Kd_act / (pi3kd_teff_prolif_ec50 + PI3Kd_act)) *
      (1 - treg_teff_prolif_imax * (Treg_act / T_Eff_inact) / (treg_teff_prolif_ic50 + Treg_act / T_Eff_inact))
    T_Eff_differentiation_rate <- t_eff_diff_rate_k * T_quies *
      (1 + apc_teff_diff_emax * apc_ratio / (1 / tquies_per_apc_diff + apc_ratio)) *
      (1 + pi3kg_teff_diff_emax * PI3Kg_act / (pi3kg_teff_diff_ec50 + PI3Kg_act) +
        pi3kd_teff_diff_emax * PI3Kd_act / (pi3kd_teff_diff_ec50 + PI3Kd_act) +
        il12_teff_diff_emax * IL_12 / (il12_teff_diff_ec50 + IL_12)) *
      (1 - il10_teff_diff_imax * IL_10 / (il10_teff_diff_ic50 + IL_10))
    Treg_differentiation_rate <- treg_diff_rate_k * T_quies *
      (1 + apc_treg_diff_emax * apc_ratio / (1 / tquies_per_apc_diff + apc_ratio)) *
      (1 + il10_treg_diff_emax * IL_10 / (il10_treg_diff_ec50 + IL_10)) *
      (1 + pi3kg_treg_diff_emax * PI3Kg_act / (pi3kg_treg_diff_ec50 + PI3Kg_act)) *
      (1 + pi3kd_treg_diff_emax * PI3Kd_act / (pi3kd_treg_diff_ec50 + PI3Kd_act)) *
      (1 - il12_treg_diff_imax * IL_12 / (il12_treg_diff_ic50 + IL_12))
    Treg_proliferation_rate <- treg_prolif_rate_k * Treg_inact *
      (1 + apc_treg_prolif_emax * apc_ratio / (1 / treg_per_apc_prolif + apc_ratio)) *
      (1 + il10_treg_prolif_emax * IL_10 / (il10_treg_prolif_ec50 + IL_10)) *
      (1 + pi3kg_treg_prolif_emax * PI3Kg_act / (pi3kg_treg_prolif_ec50 + PI3Kg_act)) *
      (1 + pi3kd_treg_prolif_emax * PI3Kd_act / (pi3kd_treg_prolif_ec50 + PI3Kd_act))
    nTreg_recruitment_rate <- ntreg_recruitment_rate_k * nTreg_circ *
      (1 + teffck_ntreg_recruit_emax * T_Eff_CKs / (teffck_ntreg_recruit_ec50 + T_Eff_CKs) +
        infck_ntreg_recruit_emax * Inf_CKs / (infck_ntreg_recruit_ec50 + Inf_CKs)) *
      (1 + pi3kg_ntreg_recruit_emax * PI3Kg_act_circ / (pi3kg_ntreg_recruit_ec50 + PI3Kg_act_circ))
    nTreg_production_rate <- ntreg_production_rate_k *
      (1 + pi3kd_ntreg_prod_emax * PI3Kd_act_circ / (pi3kd_ntreg_prod_ec50 + PI3Kd_act_circ))
    Neutro_recruitment_rate <- neutro_recruitment_rate_k * Neutro_circ *
      (1 + teffck_neutro_recruit_emax * T_Eff_CKs / (teffck_neutro_recruit_ec50 + T_Eff_CKs) +
        infck_neutro_recruit_emax * Inf_CKs^infck_neutro_recruit_nh /
          (infck_neutro_recruit_ec50^infck_neutro_recruit_nh + Inf_CKs^infck_neutro_recruit_nh)) *
      (1 + pi3kg_neutro_recruit_emax * PI3Kg_act_circ / (pi3kg_neutro_recruit_ec50 + PI3Kg_act_circ))
    Inf_CK_production_rate <- apc_inf_ck_prod_rate_k * APC_act + neutro_inf_ck_prod_rate_k * Neutrophils
    ECactivation <- kec_activation * EChealthy *
      (1 + teffck_ec_act_emax * T_Eff_CKs / (teffck_ec_act_diff_ec50 + T_Eff_CKs) +
        infck_ec_act_emax * Inf_CKs / (infck_ec_act_ec50 + Inf_CKs) +
        neutro_ec_act_emax * Neutrophils / (neutro_ec_act_ec50 + Neutrophils) + Activating_Event)
    ECformation <- kec_formation * (1 + ecact_ecprolif_emax * ECact / (ecact_ecprolif_ec50 + ECact) *
      (1 - pi3ka_ec_prolif_emax * (1 - PI3Ka_act) / (pi3ka_ec_prolif_ec50 + (1 - PI3Ka_act)) -
        pi3kb_ec_prolif_emax * (1 - PI3Kb_act) / (pi3kb_ec_prolif_ec50 + (1 - PI3Kb_act))))
    EChealthy_apoptosis <- epi_quies_apoptosis_rate_k * EChealthy *
      (1 - pi3ka_ecquies_apop_imax * PI3Ka_act / (pi3ka_ecquies_apop_ic50 + PI3Ka_act))
    ECact_apoptosis <- epi_act_apoptosis_rate_k * ECact *
      (1 - pi3ka_ecact_apop_imax * PI3Ka_act / (pi3ka_ecact_apop_ic50 + PI3Ka_act))

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * fdepot * depot - cl / vc * central - (q / vc * central - q / vp * peripheral1)
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(T_Eff_act) <- T_Eff_activation_rate - teff_act_clearance_rate_k * T_Eff_act
    d/dt(APC_act) <- APC_activation_rate - apcact_clearance_rate_k * APC_act
    d/dt(Treg_act) <- Treg_activation_rate - treg_act_clearance_rate_k * Treg_act
    d/dt(APC_inact) <- APC_recruitment - APC_activation_rate - apcinact_clearance_rate_k * APC_inact
    d/dt(IL_12) <- IL12_production_rate - il_12_clearance_rate_k * IL_12
    d/dt(IL_10) <- IL10_production_rate - il_10_clearance_rate_k * IL_10
    d/dt(T_Eff_inact) <- -T_Eff_activation_rate + T_Eff_proliferation_rate + T_Eff_differentiation_rate -
      teff_inact_clearance_rate_k * T_Eff_inact
    d/dt(Treg_inact) <- -Treg_activation_rate + Treg_differentiation_rate - treg_inact_clearance_rate_k * Treg_inact +
      Treg_proliferation_rate + nTreg_recruitment_rate
    d/dt(T_Eff_CKs) <- teffck_prod_rate_k * T_Eff_act - t_eff_ck_clear_rate_k * T_Eff_CKs
    d/dt(T_quies) <- T_cell_recruitment - T_Eff_differentiation_rate - Treg_differentiation_rate -
      tquies_clearance_rate_k * T_quies
    d/dt(Inf_CKs) <- Inf_CK_production_rate - inf_ck_clearance_rate_k * Inf_CKs
    d/dt(Activating_Event) <- -act_event_clear_rate_k * Activating_Event
    d/dt(Neutrophils) <- Neutro_recruitment_rate - neutro_clearance_rate_k * Neutrophils
    d/dt(PI3K_Inh_Tissue_AUC) <- Cmucosa
    d/dt(EChealthy) <- -ECactivation + ECformation - EChealthy_apoptosis
    d/dt(ECact) <- ECactivation - ECact_apoptosis
    d/dt(RISK) <- GI_Risk_Score * k_healing - k_healing * RISK * (GI_Risk_Score < threshold)
    d/dt(nTreg_circ) <- -nTreg_recruitment_rate + nTreg_production_rate - ntreg_circ_clearance_rate_k * nTreg_circ

    alag(depot) <- tlag
    dur(depot) <- d1
    alag(Activating_Event) <- epi_act_event_lag
    dur(Activating_Event) <- epi_act_event_dur

    # Drug-free steady state of the baseline virtual patient. The deposit
    # starts from Table S1 densities with no epithelium (EChealthy =
    # ECact = 0) and runs two 240-day drug-free run-ins before dosing
    # (simulate_Vpop.m); these are the converged values of that run-in
    # (relative change < 1e-14 between 1e5 and 2e5 h). Activating_Event,
    # PI3K_Inh_Tissue_AUC and the PK states start at 0.
    T_Eff_act(0) <- 2.8148915
    APC_act(0) <- 5.9915551
    Treg_act(0) <- 5.7220501
    APC_inact(0) <- 353.61305
    IL_12(0) <- 0.032414951
    IL_10(0) <- 0.096869552
    T_Eff_inact(0) <- 42.864047
    Treg_inact(0) <- 66.839997
    T_Eff_CKs(0) <- 0.034315704
    T_quies(0) <- 417.11661
    Inf_CKs(0) <- 0.032433815
    Neutrophils(0) <- 6.0020155
    EChealthy(0) <- 0.97774269
    ECact(0) <- 0.022552759
    RISK(0) <- 0.021346745
    nTreg_circ(0) <- 2.0982378
  })
}
