Sottile_2026_adalimumab_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic quantitative systems pharmacology model (23 ODEs) of",
    "adalimumab immunogenicity in axial spondyloarthritis and the effect of",
    "methotrexate (MTX) co-medication, calibrated to the CoMARIS trial. Two",
    "two-compartment (depot-central) drug PK layers for adalimumab (40 mg SC",
    "q2w) and MTX (10 mg SC weekly, starting 2 weeks before adalimumab) drive a",
    "coupled immune cascade: antigen-presenting cells (resting, antigen-loaded,",
    "mature), naive/activated/memory/effector CD4+ T cells, naive/activated/",
    "memory B cells, short- and long-lived plasma cells, immature and mature NK",
    "cells, B regulatory (B10) cells, TNF-alpha, and the anti-drug antibody",
    "(ADA) titre. TNF-alpha modulates APC maturation/survival and T-cell",
    "activation/survival; the B10/IL-10 proxy suppresses APC and T-cell",
    "activation. Five MTX modes of action (apoptosis of activated T cells,",
    "apoptosis of activated B cells, suppression of APCs, suppression of NK",
    "cells, stimulation of B10 cells) are each gated by an on/off switch; the",
    "default switch set is the paper's selected mechanism (scenario 28: MTX",
    "apoptosis of activated CD4+ T cells only). Defaults reproduce the ADA-high,",
    "MTX+ virtual patient. Deterministic model: the authors generated virtual",
    "cohorts by Latin hypercube sampling rather than by fitting IIV or residual",
    "error, so no etas and no error model are encoded.",
    sep = " "
  )
  reference <- paste(
    "Sottile S, Paul C, Audo R, Rispens T, Mulleman D, Rashkov P.",
    "Methotrexate's effect on cells and adalimumab immunogenicity in axial",
    "spondyloarthritis: A mathematical study. PLoS Comput Biol.",
    "2026;22(X):e1014740. doi:10.1371/journal.pcbi.1014740.",
    "Structural ODEs, initial conditions, MTX mode-of-action terms and",
    "virtual-patient parameter values taken from the authors' deposited model",
    "code (MATLAB/R) at https://github.com/prashkov-lab/ENOTTA_STSM, which",
    "outranks the printed equations where they differ.",
    sep = " "
  )
  vignette <- "Sottile_2026_adalimumab_qsp"

  units <- list(
    time = "day",
    dosing = "mg/mL",
    concentration = "ug/mL"
  )
  # Adalimumab is dosed into the depot state depotAda (impulse amplitude
  # DU = 50 mg/mL q2w); MTX into depotMtx (DX = 10 mg/mL weekly, first dose at
  # day -14). The whole model is written in concentration space (the paper's
  # two-compartment PK carries a dimensionless dilution coefficient VU rather
  # than a volume), so dose impulses are concentration amplitudes, not masses.
  dosing <- c("depotAda", "depotMtx")

  covariateData <- list()

  # QSP state names follow the paper's and the deposited code's notation
  # (Table 1 variable symbols) so the source trace is exact; declare them so
  # the convention checker treats them as documented per-paper states.
  paper_specific_compartments <- c(
    "depotAda",
    "central",
    "depotMtx",
    "mtx",
    "TNFa",
    "ADA",
    "D0",
    "Dstar",
    "D1",
    "H0",
    "Ha",
    "Hm",
    "Hma",
    "He",
    "B0",
    "Ba",
    "Bm",
    "Bma",
    "NK0",
    "NK1",
    "Ps",
    "P",
    "B10"
  )
  paper_specific_parameters <- c(
    "a10",
    "aapc_adalimumab",
    "ab_t",
    "abm_t",
    "k_maturation_nk",
    "at_apc",
    "atm_apc",
    "ka_adalimumab",
    "ax",
    "b_m",
    "b_n",
    "ec50_apoptosis_tcell_methotrexate",
    "kkill_ba_methotrexate",
    "kkill_bma_methotrexate",
    "capacity_apc",
    "capacity_memory_b_cell",
    "convx",
    "d_ada",
    "d_tnfa",
    "kel_adalimumab",
    "dx",
    "kkill_nk1_methotrexate",
    "emax_apoptosis_tcell_methotrexate",
    "k100",
    "k101",
    "k_b0",
    "k_h0",
    "k_nk",
    "kappa0",
    "kappa1",
    "kappa3",
    "kappa5",
    "khm",
    "mba",
    "md",
    "md1",
    "mha",
    "mhe",
    "mnk",
    "mps",
    "mtx_on_act_b",
    "mtx_on_act_t",
    "mtx_on_apc",
    "mtx_on_breg",
    "mtx_on_nk",
    "mu10",
    "nk1_0",
    "pa",
    "pprob",
    "rba",
    "rbm",
    "rha",
    "rhm",
    "rprob",
    "rps",
    "sprob",
    "v_adalimumab",
    "k_maturation_apc",
    "scale_supply_breg"
  )

  compartmentData <- list(
    depotAda = list(analyte = "adalimumab", units = "ug/mL", specimen = "administration site", verified = TRUE),
    central = list(analyte = "adalimumab", units = "ug/mL", specimen = "plasma", verified = TRUE),
    depotMtx = list(analyte = "methotrexate", units = "ug/mL", specimen = "administration site", verified = TRUE),
    mtx = list(analyte = "methotrexate", units = "ug/mL", specimen = "plasma", verified = TRUE),
    TNFa = list(analyte = "tumour necrosis factor alpha", units = "ug/mL", specimen = "plasma", verified = TRUE),
    ADA = list(analyte = "anti-adalimumab antibody", units = "ug/mL", specimen = "plasma", verified = TRUE),
    D0 = list(analyte = "resting antigen-presenting cell", units = "cells/mL", specimen = "tissue", verified = TRUE),
    Dstar = list(
      analyte = "antigen-loaded antigen-presenting cell",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    D1 = list(analyte = "mature antigen-presenting cell", units = "cells/mL", specimen = "tissue", verified = TRUE),
    H0 = list(analyte = "naive CD4+ T lymphocyte", units = "cells/mL", specimen = "blood cell", verified = TRUE),
    Ha = list(
      analyte = "activated naive CD4+ T lymphocyte",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    Hm = list(analyte = "memory CD4+ T lymphocyte", units = "cells/mL", specimen = "blood cell", verified = TRUE),
    Hma = list(
      analyte = "activated memory CD4+ T lymphocyte",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    He = list(analyte = "effector CD4+ T lymphocyte", units = "cells/mL", specimen = "blood cell", verified = TRUE),
    B0 = list(analyte = "naive B lymphocyte", units = "cells/mL", specimen = "blood cell", verified = TRUE),
    Ba = list(analyte = "activated B lymphocyte", units = "cells/mL", specimen = "blood cell", verified = TRUE),
    Bm = list(analyte = "memory B lymphocyte", units = "cells/mL", specimen = "blood cell", verified = TRUE),
    Bma = list(analyte = "activated memory B lymphocyte", units = "cells/mL", specimen = "blood cell", verified = TRUE),
    NK0 = list(analyte = "NK cell (CD3-CD56+)", units = "cells/mL", specimen = "blood cell", verified = TRUE),
    NK1 = list(
      analyte = "mature cytotoxic NK cell (CD3-CD56+CD16+)",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    Ps = list(analyte = "short-lived plasma cell", units = "cells/mL", specimen = "tissue", verified = TRUE),
    P = list(analyte = "long-lived plasma cell", units = "cells/mL", specimen = "tissue", verified = TRUE),
    B10 = list(analyte = "B regulatory (B10) cell", units = "cells/mL", specimen = "blood cell", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 110L,
    n_studies = 1L,
    disease_state = "axial spondyloarthritis",
    dose_range = paste(
      "Adalimumab 40 mg subcutaneously every other week; methotrexate 10 mg",
      "subcutaneously weekly starting 2 weeks before adalimumab (MTX+ arm).",
      sep = " "
    ),
    regions = "France (HUGO network)",
    notes = paste(
      "CoMARIS: 26-week prospective, randomised, open-label, multicentre study",
      "(NCT01895764); 110 enrolled, 91 with complete data (49 adalimumab alone,",
      "42 adalimumab + MTX). Defaults encode the ADA-high, MTX+ virtual patient",
      "under scenario 28. Cohort-varying parameters default to the mean of the",
      "deposited ADA-high Latin hypercube sample (ADAhighVP.xlsx); see the",
      "validation vignette for the ADA-low, ADA-transient and MTX- alternatives.",
      sep = " "
    )
  )

  ini({
    # ---- adalimumab pharmacokinetics (Table H; code MTX_results_analysis.m) ----
    ka_adalimumab <- fixed(0.28); label("Adalimumab subcutaneous absorption rate (1/day)")  # Table H (aU = 0.28 (day)^-1)
    kel_adalimumab <- fixed(0.03); label("Adalimumab removal rate from blood (1/day)")  # Table H (delta_U = 0.03 (day)^-1); Table B fit 0.0319-0.0394
    v_adalimumab <- fixed(10); label("Adalimumab depot-to-central dilution coefficient (unitless)")  # Table B (VU = 10.0 x 10^3 for both ADA-negative cohorts); varied +/-15% in the Latin hypercube

    # ---- methotrexate pharmacokinetics (Table H; Section C.3) ----
    ax <- fixed(8.64); label("Methotrexate subcutaneous absorption rate (1/day)")  # Table H (aX = 8.64 (day)^-1)
    dx <- fixed(2.705); label("Methotrexate removal rate from blood (1/day)")  # code d_X=(2.08+3.33)/2; Table H range (2.08, 3.33)
    convx <- fixed(0.8); label("MTX dilution coefficient as a fraction of VU (VX = VU*convX) (unitless)")  # Section C.3 (VX = 0.8 VU for DX = 10 mg/mL)

    # ---- TNF-alpha, binding and ADA (Table H; Table A) ----
    km_tnf <- fixed(9.7e-6); label("TNF-alpha Michaelis-Menten constant kappa_TNF (ug/mL)")  # Table H (kappa_TNF = 9.7e-6 ug/mL)
    d_tnfa <- fixed(161); label("TNF-alpha clearance rate delta_alpha (1/day)")  # code d_a=161; Table H (161.5, range 124-199)
    k100 <- fixed(1010); label("Binding rate of adalimumab to TNF-alpha (mL/(ug*day))")  # Table H (k100 = 1.01e3 (ug/mL day)^-1)
    k101 <- fixed(0.166); label("Binding rate of ADA to adalimumab (mL/(ug*day))")  # Table A (k101 = 0.166 (ug/mL day)^-1)
    d_ada <- fixed(2.07); label("Anti-drug antibody clearance rate (1/day)")  # Table H (delta_A = 2.07 (day)^-1)
    pa <- fixed(0.00269); label("ADA production rate per plasma cell (ug/(cell*day))")  # Table H / code p_A=2.69e-3 ug/(cell day)
    kappa0 <- fixed(1e-6); label("Background TNF-alpha production rate (ug/mL/day)")  # Table H (kappa_0 = 1e-6 (ug/mL)/day)
    kappa1 <- fixed(1e-9); label("TNF-alpha production rate by APCs (ug/(cell*day))")  # Table H (kappa_1 = 1e-9 (ug/cell)/day)
    kappa3 <- fixed(1e-9); label("TNF-alpha production rate by activated CD4+ T cells (ug/(cell*day))")  # Table H (kappa_3 = 1e-9 (ug/cell)/day)
    kappa5 <- fixed(2.5e-8); label("TNF-alpha production rate by mature NK cells (ug/(cell*day))")  # Table H (kappa_5 = 2.5e-8 (ug/cell)/day)

    # ---- antigen-presenting cells (Table G) ----
    md <- fixed(0.2); label("Resting APC death rate mu_D (1/day)")  # Table G (mu_D = 0.2 (day)^-1)
    md1 <- fixed(0.75); label("Mature APC death rate mu_D1 (1/day)")  # Table G (mu_D1 = 0.75 (day)^-1)
    k_maturation_apc <- fixed(0.5); label("APC maturation rate alpha_1 (1/day)")  # Table G (alpha_1 = 0.5 (day)^-1)
    capacity_apc <- fixed(50000); label("APC carrying capacity KD (cells/mL)")  # Table G (KD = 50000 cells/mL)
    aapc_adalimumab <- fixed(0.025); label("Rate of APC loading with antigen (adalimumab) (mL/(ug*day))")  # Table G (alpha_APC|U = 0.025 for ADA-pos; 0.01 for transient)

    # ---- CD4+ T lymphocytes (Table I; ADA-high defaults) ----
    k_h0 <- fixed(24000); label("Initial naive CD4+ T cell supply H0bar (cells/mL)")  # Table I (Hbar_0(0) range 10000-24000); code K_H=24000 for ADA-high
    mha <- fixed(0.05); label("Activated CD4+ T cell death rate mu_Ha (1/day)")  # Table I (mu_Ha = 0.05 (day)^-1)
    mhe <- fixed(0.113); label("Effector T cell death rate mu_He (1/day)")  # Table I (mu_He = 0.113 (day)^-1)
    khm <- fixed(100); label("Memory CD4+ T cell carrying capacity KHm (cells/mL)")  # Table I (KHm = 100 for ADA-high)
    rha <- fixed(0.05); label("Maximum proliferation rate of activated T cells rho_Ha (1/day)")  # Table I (rho_Ha = 0.05 (day)^-1)
    rhm <- fixed(0.047); label("Maximum proliferation rate of activated memory T cells rho_Hm (1/day)")  # Table I (rho_Hm = 0.047 for ADA-pos)
    at_apc <- fixed(0.0044); label("Maximum activation rate of T cells by APC alpha_T|APC (1/day)")  # ADAhighVP.xlsx mean; Table I ADA-high 0.004
    atm_apc <- fixed(0.0039); label("Maximum activation rate of memory T cells by APC alpha_Tm|APC (1/day)")  # ADAhighVP.xlsx mean; Table I ADA-high 0.004
    h_n <- fixed(0.0063); label("Activation threshold weight for naive T cells h_n (unitless)")  # ADAhighVP.xlsx mean; Table I ADA-high 0.01
    h_m <- fixed(0.0062); label("Activation threshold weight for memory T cells h_m (unitless)")  # ADAhighVP.xlsx mean; Table I ADA-high 0.0093
    pprob <- fixed(0.5); label("Probability of T-cell differentiation to memory p (unitless)")  # Table I (p = 0.5 for ADA-pos; 0 for transient)
    q_prob <- fixed(0.5); label("Probability of activated T-cell proliferation q (unitless)")  # Table I (q = 0.5 for ADA-pos; 0.9 for transient)

    # ---- NK cells (Table F/I; MTX+ defaults) ----
    mnk <- fixed(0.05); label("NK cell death rate mu_NK (1/day)")  # Table I (mu_NK = 0.05 (day)^-1); code mNK=0.05 in production run
    k_nk <- fixed(120000); label("NK cell carrying capacity/supply KNK (cells/mL)")  # Table I (KNK = 1.2e5 for MTX+ group)
    nk1_0 <- fixed(84000); label("Initial mature NK cell count K1(0) (cells/mL)")  # code 0.7*K_NK = 84000 for MTX+
    k_maturation_nk <- fixed(0.1167); label("Maximum maturation rate of NK cells alpha_2 (1/day)")  # Table F (alpha_2 = 0.1167 for MTX+); code mNK*0.7/0.3

    # ---- B lymphocytes (Table J; ADA-high defaults) ----
    k_b0 <- fixed(5000); label("Initial naive B cell supply B0bar (cells/mL)")  # Table J (Bbar_0(0) range 2000-5000); code K_B=5000 for ADA-high
    ab_t <- fixed(0.9717); label("Maximum activation rate of B cells by effector T cells alpha_B|T (1/day)")  # ADAhighVP.xlsx mean; Table J ADA-pos point 0.1
    abm_t <- fixed(0.5724); label("Maximum activation rate of memory B cells by effector T cells alpha_Bm|T (1/day)")  # ADAhighVP.xlsx mean; Table J ADA-high point 1.25
    b_n <- fixed(0.5763); label("Activation threshold weight for naive B cells b_n (unitless)")  # ADAhighVP.xlsx mean; Table J ADA-high 0.54
    b_m <- fixed(0.3635); label("Activation threshold weight for memory B cells b_m (unitless)")  # ADAhighVP.xlsx mean; Table J ADA-high 0.36
    mba <- fixed(0.032); label("Activated B cell death rate mu_Ba (1/day)")  # Table J (mu_Ba = 0.032 (day)^-1)
    capacity_memory_b_cell <- fixed(100); label("Memory B cell carrying capacity KBm (cells/mL)")  # Table J (KBm = 100 for ADA-high)
    rba <- fixed(0.35); label("Maximum proliferation rate of activated B cells rho_Ba (1/day)")  # Table J (rho_Ba = 0.35 for ADA-pos)
    rbm <- fixed(0.5); label("Maximum proliferation rate of memory B cells rho_Bm (1/day)")  # Table J (rho_Bm = 0.5 for ADA-pos)
    rprob <- fixed(0.5); label("Probability of activated B-cell differentiation to memory r (unitless)")  # Table J (r = 0.5 for ADA-pos; 0 for transient)
    sprob <- fixed(0.5); label("Probability of activated B-cell proliferation s (unitless)")  # Table J (s = 0.5 for ADA-pos; 0.9 for transient)
    rps <- fixed(0.25); label("Rate of differentiation to short-lived plasma cells rho_Ps (1/day)")  # Table J (rho_Ps = 0.25 for ADA-high)

    # ---- plasma cells and B10 (Table J) ----
    mps <- fixed(0.13); label("Short-lived plasma cell death rate mu_Ps (1/day)")  # Table J (mu_Ps = 0.13 (day)^-1)
    kdeath_plasma_cell <- fixed(0.01); label("Long-lived plasma cell death rate mu_P (1/day)")  # Table J (mu_P = 0.01 (day)^-1)
    scale_supply_breg <- fixed(1); label("B10 (Breg) cell supply/scaling K10 (cells/mL)")  # Table J (K10 = 1, scaled)
    mu10 <- fixed(0.032); label("B10 cell turnover rate mu_10 (1/day)")  # Table J (mu_10 = mu_Ba = 0.032)

    # ---- methotrexate modes of action (Tables C-F, Section C.5) ----
    kkill_d0_methotrexate <- fixed(209.4); label("MTX suppression rate on resting APCs gamma_1 (mL/(ug*day))")  # Table D (gamma_1 = 209.4 (ug/mL day)^-1)
    kkill_nk0_methotrexate <- fixed(0.323); label("MTX suppression rate on NK cells gamma_2 (mL/(ug*day))")  # Table F (gamma_2 = 0.323)
    kkill_nk1_methotrexate <- fixed(0.423); label("MTX suppression rate on mature NK cells gamma_3 (mL/(ug*day))")  # Table F (gamma_3 = 0.423)
    emax_apoptosis_tcell_methotrexate <- fixed(0.704); label("MTX apoptosis maximum rate on activated T cells gamma_4 (1/day)")  # Table C (gamma_4 = 0.704 (day)^-1)
    ec50_apoptosis_tcell_methotrexate <- fixed(0.015); label("MTX apoptosis Hill constant on activated T cells c4 (ug/mL)")  # Table C (c4 = 0.015)
    a10 <- fixed(9.393); label("MTX stimulation coefficient on B10 cells alpha_10 (mL/ug)")  # Table E (alpha_10 = 9.393 (mg/mL)^-1 group average)
    kkill_ba_methotrexate <- fixed(0.133); label("MTX apoptosis rate on activated naive B cells c40 (mL/(ug*day))")  # Section C.5 (c40 = 0.133 (ug/mL day)^-1)
    kkill_bma_methotrexate <- fixed(0.893); label("MTX apoptosis rate on activated memory B cells c41 (mL/(ug*day))")  # Section C.5 (c41 = 0.893 (ug/mL day)^-1)

    # ---- MTX scenario switches (Table 2; default scenario 28) ----
    # Each 0/1 flag includes (1) or excludes (0) the MTX mode of action in the
    # respective equation. Default = scenario 28 = MTX apoptosis of activated
    # CD4+ T cells only (the paper's selected best-fit mechanism). Override to
    # reproduce any of the 31 scenarios in Table 2.
    mtx_on_apc <- fixed(0); label("Switch: MTX suppression of APCs (0/1) (unitless)")  # Table 2 scenario 28 column 1 = 0
    mtx_on_act_t <- fixed(1); label("Switch: MTX apoptosis of activated T cells (0/1) (unitless)")  # Table 2 scenario 28 column 2 = 1
    mtx_on_nk <- fixed(0); label("Switch: MTX suppression of NK cells (0/1) (unitless)")  # Table 2 scenario 28 column 3 = 0
    mtx_on_breg <- fixed(0); label("Switch: MTX stimulation of B10/Breg cells (0/1) (unitless)")  # Table 2 scenario 28 column 4 = 0
    mtx_on_act_b <- fixed(0); label("Switch: MTX apoptosis of activated B cells (0/1) (unitless)")  # Table 2 scenario 28 column 5 = 0
  })

  model({
    # --- derived terms ---
    tnfFactor <- TNFa / (TNFa + km_tnf)  # TNF-alpha dose-dependent factor (0..1)
    c10 <- B10 / scale_supply_breg  # relative B10/IL-10 abundance; proxy for IL-10 suppression (1 at baseline)

    # MTX mode-of-action responses (each gated by its switch in the ODEs below)
    phiApc <- kkill_d0_methotrexate * mtx * D0
    phiActT_Ha <- emax_apoptosis_tcell_methotrexate * mtx^2 / (ec50_apoptosis_tcell_methotrexate^2 + mtx^2) * Ha
    phiActT_Hma <- emax_apoptosis_tcell_methotrexate * mtx^2 / (ec50_apoptosis_tcell_methotrexate^2 + mtx^2) * Hma
    phiNK0 <- kkill_nk0_methotrexate * mtx * NK0
    phiNK1 <- kkill_nk1_methotrexate * mtx * NK1
    phiBreg <- a10 * mtx * scale_supply_breg
    phiActB_Ba <- kkill_ba_methotrexate * mtx * Ba
    phiActB_Bma <- kkill_bma_methotrexate * mtx * Bma

    # cell-population totals (saturation denominators)
    Hsum <- H0 + Ha + Hm + Hma + He
    Bsum <- B0 + Ba + Bm + Bma

    # --- adalimumab PK (depot + central), impulse DU dosed into depotAda q2w ---
    d/dt(depotAda) <- -ka_adalimumab * depotAda
    d/dt(central) <- ka_adalimumab * depotAda / v_adalimumab - k101 * ADA * central - kel_adalimumab * central

    # --- methotrexate PK (depot + central), impulse DX dosed into depotMtx weekly ---
    d/dt(depotMtx) <- -ax * depotMtx
    d/dt(mtx) <- ax * depotMtx / (v_adalimumab * convx) - dx * mtx

    # --- TNF-alpha ---
    d/dt(TNFa) <- kappa0 + kappa1 * (D0 + D1) + kappa3 * (Ha + Hma) +
      kappa5 * NK1 - d_tnfa * TNFa - k100 * TNFa * central

    # --- anti-drug antibody ---
    d/dt(ADA) <- pa * Ps + pa * P - d_ada * ADA

    # --- antigen-presenting cells ---
    d/dt(D0) <- md * capacity_apc * (1 - D0 / capacity_apc) - aapc_adalimumab * D0 * central -
      mtx_on_apc * phiApc
    d/dt(Dstar) <- aapc_adalimumab * D0 * central -
      k_maturation_apc / c10 * (1 + tnfFactor) * Dstar
    d/dt(D1) <- k_maturation_apc / c10 * (1 + tnfFactor) * Dstar -
      md1 * D1 / (1 + tnfFactor)

    # --- CD4+ T lymphocytes ---
    d/dt(H0) <- -at_apc / c10 * D1 / (D1 + h_n * Hsum) * (tnfFactor + 1) * H0
    d/dt(Ha) <- at_apc / c10 * D1 / (D1 + h_n * Hsum) * (tnfFactor + 1) * H0 +
      q_prob * rha / c10 * (D1 / (D1 + h_n * Hsum)) * Ha -
      mha * Ha / (1 + tnfFactor) - mtx_on_act_t * phiActT_Ha
    d/dt(Hm) <- (1 - q_prob) * pprob / c10 *
      ((D1 / (D1 + h_n * Hsum)) * rha * Ha +
        (D1 / (D1 + h_m * Hsum)) * rhm * Hma) -
      atm_apc / c10 * D1 / (D1 + h_m * Hsum) * (tnfFactor + 1) * Hm +
      atm_apc / c10 * (tnfFactor + 1) * Hm * (1 - Hm / khm)
    d/dt(Hma) <- at_apc / c10 * D1 / (D1 + h_m * Hsum) * (tnfFactor + 1) * Hm +
      q_prob * rhm / c10 * (D1 / (D1 + h_m * Hsum)) * Hma -
      mha * Hma / (1 + tnfFactor) - mtx_on_act_t * phiActT_Hma
    d/dt(He) <- (1 - pprob) * (1 - q_prob) / c10 *
      ((D1 / (D1 + h_n * Hsum)) * rha * Ha +
        (D1 / (D1 + h_m * Hsum)) * rhm * Hma) -
      mhe * He / (1 + tnfFactor)

    # --- B lymphocytes ---
    d/dt(B0) <- -ab_t * He / (He + b_n * Bsum) * B0
    d/dt(Ba) <- ab_t * He / (He + b_n * Bsum) * B0 +
      sprob * rba * (He / (He + b_n * Bsum)) * Ba -
      mba * Ba - rps * Ba - mtx_on_act_b * phiActB_Ba
    d/dt(Bm) <- rprob * (1 - sprob) *
      (rba * (He / (He + b_n * Bsum)) * Ba +
        rbm * (He / (He + b_m * Bsum)) * Bma) -
      abm_t * He / (He + b_m * Bsum) * Bm +
      abm_t * Bm * (1 - Bm / capacity_memory_b_cell)
    d/dt(Bma) <- abm_t * He / (He + b_m * Bsum) * Bm +
      sprob * rbm * (He / (He + b_m * Bsum)) * Bma -
      mba * Bma - mtx_on_act_b * phiActB_Bma

    # --- short- and long-lived plasma cells ---
    d/dt(Ps) <- rps * Ba - mps * Ps
    d/dt(P) <- (1 - rprob) * (1 - sprob) *
      (rba * (He / (He + b_n * Bsum)) * Ba +
        rbm * (He / (He + b_m * Bsum)) * Bma) - kdeath_plasma_cell * P

    # --- NK cells ---
    d/dt(NK0) <- mnk * (k_nk - NK0) - mtx_on_nk * phiNK0
    d/dt(NK1) <- k_maturation_nk * (1 + tnfFactor) * (NK0 - NK1) - mnk * NK1 -
      mtx_on_nk * phiNK1

    # --- B regulatory (B10) cells ---
    d/dt(B10) <- mu10 * (scale_supply_breg + mtx_on_breg * phiBreg - B10)

    # --- initial conditions (biological baseline before treatment) ---
    depotAda(0) <- 0
    central(0) <- 0
    depotMtx(0) <- 0
    mtx(0) <- 0
    TNFa(0) <- km_tnf
    ADA(0) <- 0
    D0(0) <- capacity_apc
    Dstar(0) <- 0
    D1(0) <- 0
    H0(0) <- k_h0
    Ha(0) <- 0
    Hm(0) <- 0
    Hma(0) <- 0
    He(0) <- 0
    B0(0) <- k_b0
    Ba(0) <- 0
    Bm(0) <- 0
    Bma(0) <- 0
    NK0(0) <- k_nk
    NK1(0) <- nk1_0
    Ps(0) <- 0
    P(0) <- 0
    B10(0) <- scale_supply_breg

    # --- observables ---
    Cc <- central  # adalimumab blood concentration (ug/mL)
    ADAtitre <- ADA / 0.012  # anti-drug antibody titre (AU/mL); 1 AU ~ 12 ng = 0.012 ug
  })
}
