Dogra_2024_antimir155_human_qsp <- function() {
  description <- paste(
    "QSP. Dogra 2024 multiscale mechanistic model of non-small-cell lung",
    "cancer (NSCLC) treated with nanoparticle (NP)-delivered anti-miR-155",
    "alone or combined with cisplatin, atezolizumab (anti-PD-L1) and",
    "pembrolizumab (anti-PD-1): human (allometrically scaled) parameter set",
    "for an average adult patient. A plasma compartment feeds a tumor",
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
    "Intravenous dosing of every agent, as in the clinical scenario.",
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
    "values from Supplementary Tables S1-S2 (human 'H' column); initial",
    "conditions from Supplementary Table S3; drug-specific clinical",
    "adjustments from Supplementary Results S1.",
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
      "into cis_plasma. All intravenous bolus."
    ),
    concentration = paste(
      "miR-155, PD-L1, PD-1, their complexes and the cell-surface ICI states",
      "in pM; anti-miR-155 in cells in mg/mL; cisplatin in nmol/mL;",
      "cell populations in cm^3; tumor_diam in cm."
    )
  )

  dosing <- c("np_plasma", "relkern", "atezo_plasma", "pembro_plasma", "cis_plasma")

  covariateData <- list()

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
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "Non-small-cell lung cancer, localized (stage IA) primary tumor. The",
      "parameter set describes an average adult patient; it was not fitted to",
      "clinical data. It was obtained by substituting human population",
      "averages for mouse values where available and otherwise allometrically",
      "scaling the mouse calibration (body weight 70 kg vs 0.02 kg; exponent",
      "-0.25 for rate constants, 0.75 for clearances, 1 for volumes, -0.33",
      "for doses)."
    ),
    dose_range = paste(
      "anti-miR-155 0.001-10 mg/kg IV every 1, 2 or 3 weeks (allometric human",
      "equivalent dose 0.026 mg/kg); cisplatin 75 mg/m^2 (142.5 mg), atezolizumab",
      "1200 mg and pembrolizumab 200 mg IV every 3 weeks."
    ),
    notes = paste(
      "The paper's simulated tumors start from a single cancer cell (1e-9 cm^3",
      "of each cell type) at week 0 and treatment starts at week 124, when the",
      "tumor is about 1.5 cm in diameter. Its virtual cohort (1,000 patients,",
      "23 parameters sampled within +/-25% of the values below and tuned by",
      "simulated annealing to a 1-2.68 cm tumor at week 136) is not encoded",
      "here; this file carries the average-patient values. Drug-specific",
      "clinical adjustments to kdeg_atezo, kdeg_pembro and kkill_chemo match",
      "median PFS in KEYNOTE-024, IMpower110 and CATAPULT I (Supplementary",
      "Results S1)."
    )
  )

  ini({
    # Time unit is WEEK throughout (Supplementary Tables S1-S2 units 'wk^-1').
    # Values are the human ('H') column; where a parameter has a single value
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
    g0_pdl1 <- fixed(12.9) ; label("PD-L1 production rate (pM/week)") # Table S1 g0^PDL1 = 12.9 (H; Fit, IS)
    kdeg_pdl1 <- fixed(6.5) ; label("PD-L1 degradation rate constant (1/week)") # Table S1 delta_PDL1 = 6.5 (H; IS, ref 11)
    kon_pd1 <- fixed(2.8e-3) ; label("PD-L1/PD-1 binding rate constant (1/pM/week)") # Table S1 k_on,P = 2.8e-3 (H; ref 12, IS)
    kon_atezo <- fixed(0.54) ; label("PD-L1/atezolizumab binding rate constant (1/pM/week)") # Table S1 k_on,Ab1 = 0.54 (H; IS, ref 13)
    koff_pd1 <- fixed(1.1795e4) ; label("PD-L1/PD-1 unbinding rate constant (1/week)") # Table S1 k_off,P = 1.1795e4 (H; ref 12, IS)
    koff_atezo <- fixed(109.1) ; label("PD-L1/atezolizumab unbinding rate constant (1/week)") # Table S1 k_off,Ab1 = 109.1 (H; IS, ref 13)

    # --- PD-1 (Table S1, 'PD-1 related parameters', H values)
    g0_pd1 <- fixed(12.77) ; label("PD-1 production rate (pM/week)") # Table S1 g0^PD1 = 12.77 (H; Fit, IS)
    kdeg_pd1 <- fixed(12.6111) ; label("PD-1 degradation rate constant (1/week)") # Table S1 delta_PD1 = 12.6111 (H; ref 14, IS)
    kon_pembro <- fixed(0.3665) ; label("PD-1/pembrolizumab binding rate constant (1/pM/week)") # Table S1 k_on,Ab2 = 0.3665 (H; IS, ref 13)
    koff_pembro <- fixed(154.36) ; label("PD-1/pembrolizumab unbinding rate constant (1/week)") # Table S1 k_off,Ab2 = 1.5436e2 (H; IS, ref 13)

    # --- TAMs and CD8+ T cells (Table S1, H values)
    vmax_recruitment_tam <- fixed(0.0103) ; label("Maximum TAM recruitment rate (cm^3/week)") # Table S1 gamma0^Mphi = 0.0103 (H; Fit, IS)
    kdeath_tam <- fixed(0.0208) ; label("TAM death rate constant (1/week)") # Table S1 delta_Mphi = 0.0208 (H; ref 15, IS)
    vmax_infiltration_cd8 <- fixed(0.0135) ; label("Maximum CD8+ T cell infiltration rate (cm^3/week)") # Table S1 gamma0^CD8 = 0.0135 (H; Fit, IS)
    kdeath_cd8 <- fixed(0.21) ; label("CD8+ T cell death rate constant (1/week)") # Table S1 delta_CD8 = 0.21 (H; IS, ref 16)
    kkill_cd8 <- fixed(3) ; label("Maximal CD8+ T cell-induced tumor death rate constant (1/(cm^3*week))") # Table S1 delta_immun = 3 cm^-3 wk^-1 (H; Fit, IS)
    slope_inhibition_pdl1pd1 <- fixed(4.49e9) ; label("Efficiency of the PD-L1/PD-1 complex in suppressing CD8+ T cell killing (1/pM)") # Table S1 eps = 4.49e9 pM^-1 (H; Fit, IS)

    # --- Tumor (Table S1, 'Tumor related parameters')
    km_tam <- 0.27 ; label("Michaelis constant for tumor effects on TAM recruitment (cm^3)") # Table S1 k_L,Mphi = 0.27 cm^3 (Fit)
    km_cd8 <- 0.077 ; label("Michaelis constant for tumor effects on CD8+ T cell infiltration (cm^3)") # Table S1 k_L,CD8 = 0.077 cm^3 (Fit)
    kgrow <- fixed(0.0176) ; label("Intrinsic tumor growth rate constant (1/week)") # Table S1 gamma = 0.0176 (H; Fit, IS)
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
    clatezo <- fixed(1397) ; label("Atezolizumab clearance (mL/week)") # Table S2 Cl_Ab1 = 1397 mL/wk (H; ref 24, IS)
    vatezo <- fixed(6895) ; label("Atezolizumab volume of distribution (mL)") # Table S2 V_Ab1 = 6895 mL (H; ref 24, IS)
    clpembro <- fixed(1538) ; label("Pembrolizumab clearance (mL/week)") # Table S2 Cl_Ab2 = 1538 mL/wk (H; ref 25, IS)
    vpembro <- fixed(7700) ; label("Pembrolizumab volume of distribution (mL)") # Table S2 V_Ab2 = 7700 mL (H; ref 25, IS)
    kdeg_atezo <- fixed(2.9157) ; label("Atezolizumab degradation rate constant (1/week)") # Table S2 delta_Ab = 2.9157 (H; after scaling for atezolizumab = 2.4298 x 1.2, Suppl. Results S1)
    kdeg_pembro <- fixed(1.142) ; label("Pembrolizumab degradation rate constant (1/week)") # Table S2 delta_Ab = 1.142 (H; after scaling for pembrolizumab = 2.4298 x 0.47, Suppl. Results S1)

    # --- Cisplatin (Table S2, 'Chemotherapy related parameters', H values)
    kkill_chemo <- fixed(0.4335) ; label("Maximal cisplatin-induced tumor death rate constant (1/week)") # Table S2 delta_chemo = 0.4335 (H; after scaling = 0.3053 x 1.42, Suppl. Results S1)
    ec50_chemo <- fixed(70) ; label("Cisplatin EC50 for tumor killing (nmol/mL)") # Table S2 EC50,chemo = 70 nmol/mL (ref 26)
    d_chemo <- fixed(0.4933) ; label("Cisplatin diffusivity in tumor interstitium (cm^2/week)") # Table S2 D_chemo = 0.4933 cm2/wk (Calc.)
    clchemo <- fixed(4557000) ; label("Cisplatin clearance (mL/week)") # Table S2 Cl_chemo = 4557000 mL/wk (H; ref 27, IS)
    vchemo <- fixed(20125) ; label("Cisplatin volume of distribution (mL)") # Table S2 V_chemo = 20125 mL (H; ref 27, IS)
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
    d/dt(tam) <- vmax_recruitment_tam * tumor / (km_tam + tumor) - kdeath_tam * tam
    d/dt(cd8) <- vmax_infiltration_cd8 * tumor / (km_cd8 + tumor) - kdeath_cd8 * cd8
    d/dt(tumor) <- kgrow * tumor * hmir -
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

    # --- Atezolizumab, anti-PD-L1 (Eqs. S17-S22), intravenous ---
    d/dt(atezo_plasma) <- -(permeability_vascular_antibody * sa_tumor + clatezo / vatezo + kdeg_atezo) * atezo_plasma
    d/dt(atezo_int) <- permeability_vascular_antibody * sa_tumor * c_atezo * vatezo / vint - kdiff_ab * atezo_int -
      kdeg_atezo * atezo_int
    d/dt(atezo_tumor) <- vint / vcell * kdiff_ab * atezo_int - kdeg_atezo * atezo_tumor -
      kon_atezo * pdl1_tumor * atezo_tumor + koff_atezo * atezopdl1_tumor
    d/dt(atezopdl1_tumor) <- kon_atezo * pdl1_tumor * atezo_tumor - koff_atezo * atezopdl1_tumor
    d/dt(atezo_tam) <- vint / vcell * kdiff_ab * atezo_int - kdeg_atezo * atezo_tam -
      kon_atezo * pdl1_tam * atezo_tam + koff_atezo * atezopdl1_tam
    d/dt(atezopdl1_tam) <- kon_atezo * pdl1_tam * atezo_tam - koff_atezo * atezopdl1_tam

    # --- Pembrolizumab, anti-PD-1 (Eqs. S23-S26), intravenous ---
    d/dt(pembro_plasma) <- -(permeability_vascular_antibody * sa_tumor + clpembro / vpembro + kdeg_pembro) * pembro_plasma
    d/dt(pembro_int) <- permeability_vascular_antibody * sa_tumor * c_pembro * vpembro / vint - kdiff_ab * pembro_int -
      kdeg_pembro * pembro_int
    d/dt(pembro_tcell) <- vint / vcell * kdiff_ab * pembro_int - kdeg_pembro * pembro_tcell -
      kon_pembro * pd1_tcell * pembro_tcell + koff_pembro * pembropd1_tcell
    d/dt(pembropd1_tcell) <- kon_pembro * pd1_tcell * pembro_tcell - koff_pembro * pembropd1_tcell

    # --- Cisplatin (Eqs. S27-S29), intravenous; amount state x vchemo-scaled
    # form of Eq. S27 ---
    d/dt(cis_plasma) <- -d_chemo * (c_cis - cis_int) / dx_cap * sa_tumor * vtumor -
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
