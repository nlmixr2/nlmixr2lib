Dogra_2024_antimir155_mouse_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Dogra 2024 multiscale mechanistic model of",
    "non-small-cell lung",
    "cancer (NSCLC) treated with nanoparticle (NP)-delivered anti-miR-155",
    "alone or combined with cisplatin, atezolizumab (anti-PD-L1) and",
    "pembrolizumab (anti-PD-1): mouse calibration parameter set, fitted to",
    "tumor growth in NSCLC xenograft studies. A plasma compartment feeds a tumor",
    "compartment holding cancer cells, tumor-associated macrophages (TAMs)",
    "and CD8+ T cells. miR-155 in cancer cells and TAMs (with exosomal",
    "TAM-to-cancer transfer) stimulates proliferation, raises the cisplatin",
    "EC50 and suppresses PD-L1; PD-L1/PD-1 complexes on cancer cells and TAMs",
    "suppress CD8+ T cell killing. NPs extravasate by permeation, diffuse to",
    "cells in proportion to their volume fraction and release anti-miR-155,",
    "which accelerates miR-155 degradation. Antibodies and cisplatin follow",
    "permeation / diffusion transport into the tumor interstitium and cells.",
    "30 ODE states (Supplementary Equations S1-S29; the release kernel of",
    "Eqs. S15-S16 is carried as its own state). Time in",
    "weeks; deterministic (the source reports no IIV or residual error).",
    "NPs are injected intravenously; antibodies and cisplatin are injected",
    "intraperitoneally and absorbed first-order (the in vivo scenario). The",
    "growth rate and TAM recruitment rate differ between the three",
    "calibration studies (STUDY_CHEN2021, STUDY_WANG2018 indicators).",
    sep = " "
  )
  reference <- paste(
    "Dogra P, Shinglot V, Ruiz-Ramirez J, Cave J, Butner JD, Schiavone C,",
    "Duda DG, Kaseb AO, Chung C, Koay EJ, Cristini V, Ozpolat B, Calin GA,",
    "Wang Z (2024). Translational modeling-based evidence for enhanced",
    "efficacy of standard-of-care drugs in combination with anti-microRNA-155",
    "in non-small-cell lung cancer. Mol Cancer 23:156.",
    "doi:10.1186/s12943-024-02060-5. PMCID: PMC11295620.",
    "Equations from Supplementary Methods S1 (Equations S1-S29); parameter",
    "values from Supplementary Tables S1-S2 (mouse 'M' column and the",
    "per-study values); initial conditions from Supplementary Table S3.",
    sep = " "
  )
  vignette <- "Dogra_2024_antimir155_qsp"

  units <- list(
    time = "week",
    dosing = paste(
      "anti-miR-155: mg of NP-loaded anti-miR-155 into np_plasma, PLUS a",
      "unit (amt = 1) dose into relkern at the same time for every NP",
      "injection (see the relkern comment in model()); atezolizumab and",
      "pembrolizumab: nmol into atezo_plasma / pembro_plasma; cisplatin: nmol",
      "into the intraperitoneal depots atezo_ip / pembro_ip / cis_ip.",
      "NPs are an intravenous bolus; the other agents are intraperitoneal."
    ),
    concentration = paste(
      "miR-155, PD-L1, PD-1, their complexes and the cell-surface ICI states",
      "in pM; anti-miR-155 in cells in mg/mL; cisplatin in nmol/mL;",
      "cell populations in cm^3; tumor_diam in cm."
    )
  )

  dosing <- c("np_plasma", "relkern", "atezo_ip", "pembro_ip", "cis_ip")

  covariateData <- list(
    STUDY_CHEN2021 = list(
      description = paste(
        "1 = atezolizumab calibration dataset (Chen 2021, Theranostics",
        "11:3392; 'study 2' of Supplementary Table S1); 0 = otherwise."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (anti-miR-155 / cisplatin dataset of Van Roosbroeck 2017, 'study 1')",
      notes = "Selects the study-2 tumor growth rate (0.21/week) and TAM recruitment rate (0.086 cm^3/week).",
      source_name = "study 2"
    ),
    STUDY_WANG2018 = list(
      description = paste(
        "1 = pembrolizumab calibration dataset (Wang 2018, FASEB J 32:1537;",
        "'study 3' of Supplementary Table S1); 0 = otherwise."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (anti-miR-155 / cisplatin dataset of Van Roosbroeck 2017, 'study 1')",
      notes = "Selects the study-3 tumor growth rate (0.1/week) and TAM recruitment rate (0.062 cm^3/week).",
      source_name = "study 3"
    )
  )

  # None of the states maps onto a canonical PK compartment role: the model
  # is a tumor-microenvironment QSP whose states are molecular species,
  # cell populations and the per-agent transport chain of Supplementary
  # Equations S1-S29. Names are snake_case forms of the paper's symbols.
  paper_specific_compartments <- c(
    "mir_tumor",
    "pdl1_tumor",
    "pdl1pd1_tumor",
    "mir_tam",
    "pdl1_tam",
    "pdl1pd1_tam",
    "pd1_tcell",
    "tam",
    "cd8",
    "tumor",
    "atezo_ip",
    "pembro_ip",
    "cis_ip",
    "np_plasma",
    "np_int",
    "np_tumor",
    "np_tam",
    "relkern",
    "am_tumor",
    "am_tam",
    "atezo_plasma",
    "atezo_int",
    "atezo_tumor",
    "atezopdl1_tumor",
    "atezo_tam",
    "atezopdl1_tam",
    "pembro_plasma",
    "pembro_int",
    "pembro_tcell",
    "pembropd1_tcell",
    "cis_plasma",
    "cis_int",
    "cis_tumor"
  )
  paper_specific_parameters <- c(
    "a_mir",
    "clatezo",
    "clchemo",
    "clpembro",
    "diffusivity_antibody",
    "d_chemo",
    "diffusivity_np",
    "dx_cap",
    "g0_mir",
    "g0_pd1",
    "g0_pdl1",
    "gtran_mir",
    "kcl_np",
    "len_ic",
    "sa_tumor",
    "vatezo",
    "vchemo",
    "vpembro",
    "permeability_vascular_np",
    "permeability_vascular_antibody"
  )

  compartmentData <- list(
    mir_tumor = list(analyte = "miR-155 in cancer cells", units = "pM", specimen = "tumor", verified = TRUE),
    pdl1_tumor = list(analyte = "free PD-L1 on cancer cells", units = "pM", specimen = "tumor", verified = TRUE),
    pdl1pd1_tumor = list(
      analyte = "PD-L1/PD-1 complex on cancer cells",
      units = "pM",
      specimen = "tumor",
      verified = TRUE
    ),
    mir_tam = list(analyte = "miR-155 in TAMs", units = "pM", specimen = "tumor", verified = TRUE),
    pdl1_tam = list(analyte = "free PD-L1 on TAMs", units = "pM", specimen = "tumor", verified = TRUE),
    pdl1pd1_tam = list(analyte = "PD-L1/PD-1 complex on TAMs", units = "pM", specimen = "tumor", verified = TRUE),
    pd1_tcell = list(analyte = "free PD-1 on CD8+ T cells", units = "pM", specimen = "tumor", verified = TRUE),
    tam = list(analyte = "tumor-associated macrophage volume", units = "cm^3", specimen = "tumor", verified = TRUE),
    cd8 = list(analyte = "CD8+ T cell volume", units = "cm^3", specimen = "tumor", verified = TRUE),
    tumor = list(analyte = "cancer cell volume", units = "cm^3", specimen = "tumor", verified = TRUE),
    atezo_ip = list(analyte = "atezolizumab", units = "nmol", specimen = "administration site", verified = TRUE),
    pembro_ip = list(analyte = "pembrolizumab", units = "nmol", specimen = "administration site", verified = TRUE),
    cis_ip = list(analyte = "cisplatin", units = "nmol", specimen = "administration site", verified = TRUE),
    np_plasma = list(
      analyte = "nanoparticle-loaded anti-miR-155",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    np_int = list(
      analyte = "nanoparticle-loaded anti-miR-155 in tumor interstitium",
      units = "mg",
      specimen = "tumor",
      verified = TRUE
    ),
    np_tumor = list(
      analyte = "nanoparticle-loaded anti-miR-155 in cancer cells",
      units = "mg",
      specimen = "tumor",
      verified = TRUE
    ),
    np_tam = list(
      analyte = "nanoparticle-loaded anti-miR-155 in TAMs",
      units = "mg",
      specimen = "tumor",
      verified = TRUE
    ),
    relkern = list(
      analyte = "anti-miR-155 release kernel (sum over injections of exp(-krel*(t - ti)))",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    am_tumor = list(
      analyte = "released anti-miR-155 in cancer cells",
      units = "mg/mL",
      specimen = "tumor",
      verified = TRUE
    ),
    am_tam = list(analyte = "released anti-miR-155 in TAMs", units = "mg/mL", specimen = "tumor", verified = TRUE),
    atezo_plasma = list(analyte = "atezolizumab", units = "nmol", specimen = "plasma", verified = TRUE),
    atezo_int = list(analyte = "atezolizumab in tumor interstitium", units = "pM", specimen = "tumor", verified = TRUE),
    atezo_tumor = list(
      analyte = "free atezolizumab near cancer-cell membranes",
      units = "pM",
      specimen = "tumor",
      verified = TRUE
    ),
    atezopdl1_tumor = list(
      analyte = "atezolizumab/PD-L1 complex on cancer cells",
      units = "pM",
      specimen = "tumor",
      verified = TRUE
    ),
    atezo_tam = list(
      analyte = "free atezolizumab near TAM membranes",
      units = "pM",
      specimen = "tumor",
      verified = TRUE
    ),
    atezopdl1_tam = list(
      analyte = "atezolizumab/PD-L1 complex on TAMs",
      units = "pM",
      specimen = "tumor",
      verified = TRUE
    ),
    pembro_plasma = list(analyte = "pembrolizumab", units = "nmol", specimen = "plasma", verified = TRUE),
    pembro_int = list(
      analyte = "pembrolizumab in tumor interstitium",
      units = "pM",
      specimen = "tumor",
      verified = TRUE
    ),
    pembro_tcell = list(
      analyte = "free pembrolizumab near CD8+ T-cell membranes",
      units = "pM",
      specimen = "tumor",
      verified = TRUE
    ),
    pembropd1_tcell = list(
      analyte = "pembrolizumab/PD-1 complex on CD8+ T cells",
      units = "pM",
      specimen = "tumor",
      verified = TRUE
    ),
    cis_plasma = list(analyte = "cisplatin", units = "nmol", specimen = "plasma", verified = TRUE),
    cis_int = list(analyte = "cisplatin in tumor interstitium", units = "nmol/mL", specimen = "tumor", verified = TRUE),
    cis_tumor = list(analyte = "cisplatin in cancer cells", units = "nmol/mL", specimen = "tumor", verified = TRUE)
  )

  population <- list(
    species = "mouse (NSCLC xenograft: patient-derived or cell-line)",
    n_subjects = NA_integer_,
    n_studies = 3L,
    disease_state = paste(
      "Mice engrafted with patient-derived or cell-line xenografts of",
      "non-small-cell lung cancer. Aggregate (mean) tumor-volume growth curves",
      "were digitized from three published studies and fitted by nonlinear",
      "least squares: anti-miR-155-loaded liposomes, cisplatin and their",
      "combination (Van Roosbroeck 2017, 'study 1'), atezolizumab (Chen 2021,",
      "'study 2') and pembrolizumab (Wang 2018, 'study 3')."
    ),
    dose_range = paste(
      "anti-miR-155 4,000 ng (0.2 mg/kg) in NPs IV twice weekly; cisplatin",
      "8 mg/kg IP weekly; atezolizumab 10 mg/kg IP every 4 days;",
      "pembrolizumab 5 mg/kg IP every 5 days. Mouse body weight 0.02 kg."
    ),
    notes = paste(
      "No individual-animal data; n_subjects is not reported. The initial",
      "cancer-cell, TAM and CD8+ T-cell volumes used for each calibration",
      "experiment are not reported (Supplementary Table S3 gives only the",
      "1e-9 cm^3 single-cell start used for the human simulations), so",
      "bl_tumor, bl_tam and bl_cd8 must be set for each simulated experiment.",
      "The human projection of this model is Dogra_2024_antimir155_human_qsp."
    )
  )

  ini({
    # Time unit is WEEK throughout (Supplementary Tables S1-S2 units 'wk^-1').
    # Values are the mouse ('M') column; where a parameter has a single value
    # it is shared by mouse and human. Parameters the paper marks 'Fit' were
    # estimated in the mouse calibration and are left unfixed; literature
    # ('Ref'), calculated ('Calc.') and interspecies-scaled ('IS') values are
    # fixed().

    # --- miR-155 (Table S1, 'miR-155 related parameters')
    g0_mir <- 15.4 ; label("miR-155 production rate (pM/week)") # Table S1 g0^M = 15.4 pM/wk (Fit)
    gtran_mir <- 0.045 ; label("miR-155 exosomal transfer rate constant from TAMs to cancer cells (1/week)") # Table S1 g_tran = 0.045 (Fit)
    kdeg_mir <- fixed(11) ; label("miR-155 degradation rate constant (1/week)") # Table S1 delta_M = 11 wk^-1 (ref 10)
    slope_inhibition_mir <- 9.17 ; label("Efficiency of miR-155 at suppressing PD-L1 production (1/pM)") # Table S1 eps_M = 9.17 pM^-1 (Fit)
    km_mir <- 0.26 ; label("Michaelis constant for miR-155 effects on tumor growth and chemoresistance (pM)") # Table S1 k_M = 0.26 pM (Fit)
    a_mir <- 9.89 ; label("Stimulation factor for miR-155 effects on tumor growth and chemoresistance (unitless)") # Table S1 A_M,L = 9.89 (Fit)

    # --- PD-L1 (Table S1, 'PD-L1 related parameters', H values)
    g0_pdl1 <- 99.49 ; label("PD-L1 production rate (pM/week)") # Table S1 g0^PDL1 = 99.49 (M; Fit)
    kdeg_pdl1 <- fixed(49.99) ; label("PD-L1 degradation rate constant (1/week)") # Table S1 delta_PDL1 = 49.99 (M; IS, ref 11)
    kon_pd1 <- fixed(2.17728e-2) ; label("PD-L1/PD-1 binding rate constant (1/pM/week)") # Table S1 k_on,P = 2.17728e-2 (M; ref 12)
    kon_atezo <- fixed(4.1588) ; label("PD-L1/atezolizumab binding rate constant (1/pM/week)") # Table S1 k_on,Ab1 = 4.1588 (M; IS, ref 13)
    koff_pd1 <- fixed(9.072e4) ; label("PD-L1/PD-1 unbinding rate constant (1/week)") # Table S1 k_off,P = 9.072e4 (M; ref 12)
    koff_atezo <- fixed(839.23) ; label("PD-L1/atezolizumab unbinding rate constant (1/week)") # Table S1 k_off,Ab1 = 8.3923e2 (M; IS, ref 13)

    # --- PD-1 (Table S1, 'PD-1 related parameters', H values)
    g0_pd1 <- 98.2 ; label("PD-1 production rate (pM/week)") # Table S1 g0^PD1 = 98.2 (M; Fit)
    kdeg_pd1 <- fixed(97) ; label("PD-1 degradation rate constant (1/week)") # Table S1 delta_PD1 = 97 (M; ref 14)
    kon_pembro <- fixed(2.8191) ; label("PD-1/pembrolizumab binding rate constant (1/pM/week)") # Table S1 k_on,Ab2 = 2.8191 (M; IS, ref 13)
    koff_pembro <- fixed(1187.3) ; label("PD-1/pembrolizumab unbinding rate constant (1/week)") # Table S1 k_off,Ab2 = 1.1873e3 (M; IS, ref 13)

    # --- TAMs and CD8+ T cells (Table S1, H values)
    vmax_recruitment_tam <- 0.089 ; label("Maximum TAM recruitment rate (cm^3/week)") # Table S1 gamma0^Mphi = 0.089 (study 1, anti-miR-155 / cisplatin; Fit)
    vmax_recruitment_tam_chen2021 <- 0.086 ; label("Maximum TAM recruitment rate, atezolizumab dataset (cm^3/week)") # Table S1 gamma0^Mphi = 0.086 (study 2; Fit)
    vmax_recruitment_tam_wang2018 <- 0.062 ; label("Maximum TAM recruitment rate, pembrolizumab dataset (cm^3/week)") # Table S1 gamma0^Mphi = 0.062 (study 3; Fit)
    kdeath_tam <- fixed(0.16) ; label("TAM death rate constant (1/week)") # Table S1 delta_Mphi = 0.16 (M; ref 15)
    vmax_infiltration_cd8 <- 0.104 ; label("Maximum CD8+ T cell infiltration rate (cm^3/week)") # Table S1 gamma0^CD8 = 0.104 (M; Fit)
    kdeath_cd8 <- fixed(1.6152) ; label("CD8+ T cell death rate constant (1/week)") # Table S1 delta_CD8 = 1.6152 (M; IS, ref 16)
    kkill_cd8 <- 23.1 ; label("Maximal CD8+ T cell-induced tumor death rate constant (1/(cm^3*week))") # Table S1 delta_immun = 23.1 cm^-3 wk^-1 (M; Fit)
    slope_inhibition_pdl1pd1 <- 9.8e6 ; label("Efficiency of the PD-L1/PD-1 complex in suppressing CD8+ T cell killing (1/pM)") # Table S1 eps = 9.8e6 pM^-1 (M; Fit)

    # --- Tumor (Table S1, 'Tumor related parameters')
    kgrow_chen2021 <- 0.21 ; label("Intrinsic tumor growth rate constant, atezolizumab dataset (1/week)") # Table S1 gamma = 0.21 (study 2; Fit)
    kgrow_wang2018 <- 0.1 ; label("Intrinsic tumor growth rate constant, pembrolizumab dataset (1/week)") # Table S1 gamma = 0.1 (study 3; Fit)
    km_tam <- 0.27 ; label("Michaelis constant for tumor effects on TAM recruitment (cm^3)") # Table S1 k_L,Mphi = 0.27 cm^3 (Fit)
    km_cd8 <- 0.077 ; label("Michaelis constant for tumor effects on CD8+ T cell infiltration (cm^3)") # Table S1 k_L,CD8 = 0.077 cm^3 (Fit)
    kgrow <- 0.087 ; label("Intrinsic tumor growth rate constant (1/week)") # Table S1 gamma = 0.087 (study 1, anti-miR-155 / cisplatin; Fit)
    sa_tumor <- fixed(566.6) ; label("Tumor microvascular surface area per unit tumor volume (cm^2/cm^3)") # Table S1 S = 566.6 cm2/cm3 (ref 17)
    len_ic <- fixed(0.01) ; label("Characteristic intercapillary distance in tumor interstitium (cm)") # Table S1 Len = 0.01 cm (ref 18)
    dx_cap <- fixed(0.0005) ; label("Capillary wall thickness (cm)") # Table S1 Delta x = 0.0005 cm (ref 19)
    fvol_tumor_interstitial <- fixed(0.275) ; label("Tumor interstitial volume fraction (fraction)") # Table S1 f_I = 27.5% (ref 1)
    fvasc_tumor <- fixed(0.17) ; label("Tumor vascular volume fraction (fraction)") # Table S1 f_V = 17% (ref 2)

    # --- anti-miR-155 (Table S2, 'Anti-mir-155 related parameters')
    ec50_am <- 0.19 ; label("anti-miR-155 EC50 for enhancing miR-155 degradation (mg/mL)") # Table S2 EC50,AM = 0.19 mg/cm3 (Fit)
    emax_antimir_mir_degradation <- 127.8 ; label("Stimulation factor for anti-miR-155 effect on miR-155 degradation (unitless)") # Table S2 A_AM,M = 127.8 (Fit)
    kdeg_am <- fixed(11) ; label("anti-miR-155 degradation rate constant (1/week)") # Table S2 delta_AM = 11 wk^-1 (ref 10)

    # --- Nanoparticles (Table S2, 'Nanoparticle related parameters')
    permeability_vascular_np <- fixed(0.0093) ; label("Tumor microvascular permeability of NPs (cm/week)") # Table S2 P_NP = 0.0093 cm/wk (Calc.)
    kdeg_np <- 0.46 ; label("NP degradation rate constant (1/week)") # Table S2 delta_NP = 0.46 wk^-1 (Fit)
    kcl_np <- fixed(6.12) ; label("NP clearance rate constant from plasma (1/week)") # Table S2 k_Cl = 6.12 wk^-1 (Calc.)
    diffusivity_np <- fixed(0.0112) ; label("NP diffusivity in tumor interstitium (cm^2/week)") # Table S2 D_NP = 0.0112 cm2/wk (Stokes-Einstein)
    krel <- 1 ; label("anti-miR-155 release rate constant from NPs (1/week)") # Table S2 k_rel = 1 wk^-1 (Fit)

    # --- Antibodies (Table S2, 'Immunotherapy related parameters', H values)
    permeability_vascular_antibody <- fixed(0.0727) ; label("Tumor microvascular permeability of antibodies (cm/week)") # Table S2 P_Ab = 0.0727 cm/wk (Calc.)
    diffusivity_antibody <- fixed(0.0784) ; label("Antibody diffusivity in tumor interstitium (cm^2/week)") # Table S2 D_Ab = 0.0784 cm2/wk (Calc.)
    clatezo <- fixed(3.07) ; label("Atezolizumab clearance (mL/week)") # Table S2 Cl_Ab1 = 3.07 mL/wk (M; ref 24)
    vatezo <- fixed(1.97) ; label("Atezolizumab volume of distribution (mL)") # Table S2 V_Ab1 = 1.97 mL (M; ref 24)
    clpembro <- fixed(3.38) ; label("Pembrolizumab clearance (mL/week)") # Table S2 Cl_Ab2 = 3.38 mL/wk (M; ref 25)
    vpembro <- fixed(2.2) ; label("Pembrolizumab volume of distribution (mL)") # Table S2 V_Ab2 = 2.2 mL (M; ref 25)
    kdeg_ab <- 2.4298 ; label("Antibody degradation rate constant, atezolizumab and pembrolizumab (1/week)") # Table S2 delta_Ab = 2.4298 (M; Fit)
    ka_ab <- 16.6 ; label("Systemic absorption rate constant of antibodies from the peritoneal cavity (1/week)") # Table S2 k_abs = 16.6 (M; Fit)

    # --- Cisplatin (Table S2, 'Chemotherapy related parameters', H values)
    kkill_chemo <- 2.34 ; label("Maximal cisplatin-induced tumor death rate constant (1/week)") # Table S2 delta_chemo = 2.34 (M; Fit)
    ec50_chemo <- fixed(70) ; label("Cisplatin EC50 for tumor killing (nmol/mL)") # Table S2 EC50,chemo = 70 nmol/mL (ref 26)
    d_chemo <- fixed(0.4933) ; label("Cisplatin diffusivity in tumor interstitium (cm^2/week)") # Table S2 D_chemo = 0.4933 cm2/wk (Calc.)
    clchemo <- fixed(10014.5) ; label("Cisplatin clearance (mL/week)") # Table S2 Cl_chemo = 10014.5 mL/wk (M; ref 27)
    vchemo <- fixed(5.75) ; label("Cisplatin volume of distribution (mL)") # Table S2 V_chemo = 5.75 mL (M; ref 27)
    ka_chemo <- 14.2 ; label("Systemic absorption rate constant of cisplatin from the peritoneal cavity (1/week)") # Table S2 k_abs,chemo = 14.2 (M; Fit)
    kdeg_chemo <- 0.59 ; label("Cisplatin degradation rate constant (1/week)") # Table S2 beta_chemo = 0.59 wk^-1 (Fit)

    # --- Initial conditions (Table S3)
    bl_mir <- fixed(1) ; label("Initial miR-155 concentration in cancer cells and TAMs (pM)") # Table S3 M0 = 1 pM
    bl_pdl1 <- fixed(0.1) ; label("Initial free PD-L1 concentration on cancer cells and TAMs (pM)") # Table S3 C0^PDL1 = 0.1 pM
    bl_pd1 <- fixed(0.05) ; label("Initial free PD-1 concentration on CD8+ T cells (pM)") # Table S3 C0^PD1 = 0.05 pM
    bl_tumor <- fixed(1e-9) ; label("Initial cancer cell volume (cm^3)") # Table S3 L0 = 1e-9 mL (ref 9)
    bl_tam <- fixed(1e-9) ; label("Initial TAM volume (cm^3)") # Table S3 Mphi0 = 1e-9 mL (ref 9)
    bl_cd8 <- fixed(1e-9) ; label("Initial CD8+ T cell volume (cm^3)") # Table S3 CD8_0 = 1e-9 mL (ref 9)
  })

  model({
    # Cell volumes (cm^3). vtumor is the whole tumor including interstitial
    # and vascular space (Supplementary text after Eq. S27); the interstitial
    # volume is f_int * vtumor (text after Eq. S18).
    # Study-specific growth and TAM recruitment (Table S1 study 1/2/3 values).
    kgrow_i <- kgrow * (1 - STUDY_CHEN2021 - STUDY_WANG2018) +
      kgrow_chen2021 * STUDY_CHEN2021 + kgrow_wang2018 * STUDY_WANG2018
    gamma0_tam_i <- vmax_recruitment_tam * (1 - STUDY_CHEN2021 - STUDY_WANG2018) +
      vmax_recruitment_tam_chen2021 * STUDY_CHEN2021 + vmax_recruitment_tam_wang2018 * STUDY_WANG2018

    vcell <- tumor + tam + cd8
    vtumor <- vcell / (1 - fvol_tumor_interstitial - fvasc_tumor)
    vint <- fvol_tumor_interstitial * vtumor

    # miR-155 regulating function H(t) of Eq. S10: multiplies proliferation
    # and the cisplatin EC50.
    hmir <- 1 + a_mir * mir_tumor / (km_mir + mir_tumor)

    # Diffusion rate constants D / Len^2 (1/wk) of Eqs. S12, S18 and S28.
    kdiff_np <- diffusivity_np / len_ic^2
    kdiff_ab <- diffusivity_antibody / len_ic^2
    kdiff_chemo <- d_chemo / len_ic^2

    # Plasma concentrations. Antibody plasma states are amounts in nmol, so
    # amount / volume (nmol/mL) times 1e6 gives pM, the unit the binding
    # constants of Table S1 use. Cisplatin stays in nmol/mL, the unit of
    # EC50,chemo in Table S2.
    c_atezo <- atezo_plasma / vatezo * 1e6
    c_pembro <- pembro_plasma / vpembro * 1e6
    c_cis <- cis_plasma / vchemo

    # --- Molecular species (Eqs. S1-S7) ---
    d/dt(mir_tumor) <- g0_mir + gtran_mir * mir_tam * tam / tumor -
      kdeg_mir * (1 + emax_antimir_mir_degradation * am_tumor / (ec50_am + am_tumor)) * mir_tumor
    d/dt(pdl1_tumor) <- g0_pdl1 / (1 + slope_inhibition_mir * mir_tumor) - kdeg_pdl1 * pdl1_tumor -
      kon_pd1 * pdl1_tumor * pd1_tcell - kon_atezo * pdl1_tumor * atezo_tumor +
      koff_pd1 * pdl1pd1_tumor + koff_atezo * atezopdl1_tumor
    d/dt(pdl1pd1_tumor) <- kon_pd1 * pdl1_tumor * pd1_tcell - koff_pd1 * pdl1pd1_tumor
    d/dt(mir_tam) <- g0_mir - gtran_mir * mir_tam -
      kdeg_mir * (1 + emax_antimir_mir_degradation * am_tam / (ec50_am + am_tam)) * mir_tam
    d/dt(pdl1_tam) <- g0_pdl1 / (1 + slope_inhibition_mir * mir_tam) - kdeg_pdl1 * pdl1_tam -
      kon_pd1 * pdl1_tam * pd1_tcell - kon_atezo * pdl1_tam * atezo_tam +
      koff_pd1 * pdl1pd1_tam + koff_atezo * atezopdl1_tam
    d/dt(pdl1pd1_tam) <- kon_pd1 * pdl1_tam * pd1_tcell - koff_pd1 * pdl1pd1_tam
    d/dt(pd1_tcell) <- g0_pd1 - kdeg_pd1 * pd1_tcell -
      kon_pd1 * (pdl1_tumor + pdl1_tam) * pd1_tcell - kon_pembro * pd1_tcell * pembro_tcell +
      koff_pd1 * (pdl1pd1_tumor + pdl1pd1_tam) + koff_pembro * pembropd1_tcell

    # --- Cell populations (Eqs. S8-S10) ---
    d/dt(tam) <- gamma0_tam_i * tumor / (km_tam + tumor) - kdeath_tam * tam
    d/dt(cd8) <- vmax_infiltration_cd8 * tumor / (km_cd8 + tumor) - kdeath_cd8 * cd8
    d/dt(tumor) <- kgrow_i * tumor * hmir -
      kkill_cd8 / (1 + slope_inhibition_pdl1pd1 * (pdl1pd1_tumor + pdl1pd1_tam)) * tumor * cd8 -
      kkill_chemo * cis_tumor / (ec50_chemo * hmir + cis_tumor) * tumor

    # --- Nanoparticles and anti-miR-155 (Eqs. S11-S16) ---
    # NP states carry the anti-miR-155 cargo in mg. The paper tracks NP mass
    # in %ID and multiplies by AM0, the cargo per NP; N(%ID) * AM0 equals
    # the cargo mass, so a dose in mg of anti-miR-155 is the same model.
    d/dt(np_plasma) <- -(permeability_vascular_np * sa_tumor + kcl_np + kdeg_np) * np_plasma
    d/dt(np_int) <- permeability_vascular_np * sa_tumor * np_plasma - kdiff_np * np_int - kdeg_np * np_int
    d/dt(np_tumor) <- tumor / vcell * kdiff_np * np_int - kdeg_np * np_tumor
    d/dt(np_tam) <- tam / vcell * kdiff_np * np_int - kdeg_np * np_tam
    # Eqs. S15-S16 release anti-miR-155 at krel * N(t) / V * sum_i exp(-krel *
    # (t - t_i)) over past injection times t_i. relkern holds that sum: it
    # decays at krel and must receive amt = 1 at every NP injection time.
    d/dt(relkern) <- -krel * relkern
    d/dt(am_tumor) <- krel * np_tumor / tumor * relkern - kdeg_am * am_tumor
    d/dt(am_tam) <- krel * np_tam / tam * relkern - kdeg_am * am_tam

    # --- Atezolizumab, anti-PD-L1 (Eqs. S17-S22), intraperitoneal. The
    # absorption sum of Eq. S17, k_abs * sum_i Dose / V * exp(-k_abs * (t -
    # t_i)), is first-order absorption from the depot atezo_ip. ---
    d/dt(atezo_ip) <- -ka_ab * atezo_ip
    d/dt(atezo_plasma) <- ka_ab * atezo_ip - (permeability_vascular_antibody * sa_tumor + clatezo / vatezo + kdeg_ab) * atezo_plasma
    d/dt(atezo_int) <- permeability_vascular_antibody * sa_tumor * c_atezo * vatezo / vint - kdiff_ab * atezo_int -
      kdeg_ab * atezo_int
    d/dt(atezo_tumor) <- vint / vcell * kdiff_ab * atezo_int - kdeg_ab * atezo_tumor -
      kon_atezo * pdl1_tumor * atezo_tumor + koff_atezo * atezopdl1_tumor
    d/dt(atezopdl1_tumor) <- kon_atezo * pdl1_tumor * atezo_tumor - koff_atezo * atezopdl1_tumor
    d/dt(atezo_tam) <- vint / vcell * kdiff_ab * atezo_int - kdeg_ab * atezo_tam -
      kon_atezo * pdl1_tam * atezo_tam + koff_atezo * atezopdl1_tam
    d/dt(atezopdl1_tam) <- kon_atezo * pdl1_tam * atezo_tam - koff_atezo * atezopdl1_tam

    # --- Pembrolizumab, anti-PD-1 (Eqs. S23-S26), intraperitoneal ---
    d/dt(pembro_ip) <- -ka_ab * pembro_ip
    d/dt(pembro_plasma) <- ka_ab * pembro_ip - (permeability_vascular_antibody * sa_tumor + clpembro / vpembro + kdeg_ab) * pembro_plasma
    d/dt(pembro_int) <- permeability_vascular_antibody * sa_tumor * c_pembro * vpembro / vint - kdiff_ab * pembro_int -
      kdeg_ab * pembro_int
    d/dt(pembro_tcell) <- vint / vcell * kdiff_ab * pembro_int - kdeg_ab * pembro_tcell -
      kon_pembro * pd1_tcell * pembro_tcell + koff_pembro * pembropd1_tcell
    d/dt(pembropd1_tcell) <- kon_pembro * pd1_tcell * pembro_tcell - koff_pembro * pembropd1_tcell

    # --- Cisplatin (Eqs. S27-S29), intraperitoneal; amount state, i.e. the
    # vchemo-scaled form of Eq. S27 ---
    d/dt(cis_ip) <- -ka_chemo * cis_ip
    d/dt(cis_plasma) <- ka_chemo * cis_ip - d_chemo * (c_cis - cis_int) / dx_cap * sa_tumor * vtumor -
      clchemo * c_cis - kdeg_chemo * cis_plasma
    d/dt(cis_int) <- d_chemo * (c_cis - cis_int) / dx_cap * sa_tumor * vtumor / vint -
      kdiff_chemo * cis_int - kdeg_chemo * cis_int
    d/dt(cis_tumor) <- kdiff_chemo * cis_int * vint / vcell - kdeg_chemo * cis_tumor

    mir_tumor(0) <- bl_mir
    mir_tam(0) <- bl_mir
    pdl1_tumor(0) <- bl_pdl1
    pdl1_tam(0) <- bl_pdl1
    pd1_tcell(0) <- bl_pd1
    tumor(0) <- bl_tumor
    tam(0) <- bl_tam
    cd8(0) <- bl_cd8

    # Outputs: tumor volume and the spherical-equivalent diameter used for
    # RECIST 1.1 and tumor growth inhibition (Supplementary Methods S2).
    tumor_vol <- vtumor
    tumor_diam <- (6 * vtumor / pi)^(1 / 3)
  })
}
