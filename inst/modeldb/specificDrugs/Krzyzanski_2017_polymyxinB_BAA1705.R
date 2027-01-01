Krzyzanski_2017_polymyxinB_BAA1705 <- function() {
  description <- paste(
    "In vitro (Klebsiella pneumoniae BAA1705, KPC-producing clinical isolate;",
    "polymyxin B MIC 0.5 mg/L). QSP / multi-scale physiologically structured",
    "population (PSP) pharmacodynamic model of polymyxin B-induced adaptive",
    "resistance in static time-kill assays (Krzyzanski and Rao 2017, Eq 24,",
    "Table 1, and supplementary MATLAB/Monolix code resis_13.m /",
    "res_15.mlxtran.txt). Bacterial cells share a constant receptor density",
    "r_tot0 and differ continuously in their equilibrium dissociation constant",
    "K_D for polymyxin B binding to outer-membrane LPS, initially distributed",
    "according to a Weibull density with scale alpha = 380 nM (fixed) and",
    "estimated shape beta = 0.211. Under unrestricted exponential growth",
    "(first-order rate lambda0) and static polymyxin B concentration C",
    "(d/dt(cpmb) = 0, converted to nM via 768.3 nM/(mg/L) per resis_13.m),",
    "polymyxin B stimulates the first-order death hazard mu0 * S(b) as a power",
    "function of bound receptors, S(b) = 1 + emax * (C / (K_D + C))^gam_occ.",
    "Total viable count N(t) is the integral of n(K_D, t) over K_D > 0 (Eq 24),",
    "evaluated after the exact substitution s = (K_D / alpha)^beta by a",
    "40-node Gauss-Legendre rational-mapped quadrature (nodes s < 200 of the",
    "48-point rule on u = s / (s + 16), reproducing the exact integral to",
    "< 2e-8 log10 CFU/mL over 0-24 h and < 6e-5 log10 CFU/mL over 0-48 h).",
    "Rate constants lambda0 and mu0 are in 1/h matching the raw data",
    "(PB_data_2.txt), resis_13.m, and Figures 2 and 5 (Table 1 misprints the",
    "unit as day-1). Monolix was fit with no IIV (iiv=no) and Table 1 does not",
    "report the final residual SD, so addSd is held at 0. Companion model for",
    "the resistant isolate: Krzyzanski_2017_polymyxinB_KP619."
  )
  reference <- paste(
    "Krzyzanski W, Rao GG. (2017). Multi-scale model of drug induced adaptive",
    "resistance of Gram-negative bacteria to polymyxin B. PLoS ONE",
    "12(3):e0171834. doi:10.1371/journal.pone.0171834. PMID: 28334005.",
    "PMCID: PMC5363806. Structural model: Materials and methods, Eqs 7-24 and",
    "34, and S1 File (resis_13.m, res_15.mlxtran.txt). Parameter estimates:",
    "Table 1 (BAA1705 columns). Time-kill data: S1 File (PB_data_2.txt) and",
    "Figure 2 (upper panel)."
  )
  vignette <- "Krzyzanski_2017_polymyxinB"
  paper_specific_parameters <- c("lpow_occupancy", "lwshape_kd")
  units <- list(
    time = "h",
    dosing = "mg/L",
    concentration = "log10 CFU/mL"
  )

  # Static time-kill bath concentration (mg/L) placed directly into `cpmb` at
  # time 0 (matching PB_data_2.txt AMT column and resis_13.m C = 768.3 * D).
  dosing <- c("cpmb")

  # `cpmb` follows the static polymyxin B bath-state naming of
  # Olsson_2024_polymyxinB_minocycline_ARU613 and
  # Mahadevan_2026_polymyxinB_meropenem_fosfomycin_BRKP67.
  paper_specific_compartments <- c("cpmb")

  compartmentData <- list(
    cpmb = list(
      analyte = "polymyxin B",
      units = "mg/L",
      specimen = "administration site",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (Klebsiella pneumoniae BAA1705, KPC-producing clinical isolate)",
    n_subjects = 6L,
    n_studies = 1L,
    organism = "Klebsiella pneumoniae carbapenemase (KPC)-producing clinical strain ATCC BAA1705; polymyxin B MIC = 0.5 mg/L by CLSI broth microdilution in triplicate",
    system = "In vitro static time-kill assay over 48 h at 37 C in cation-adjusted Mueller-Hinton broth (CAMHB; 25.0 mg/L Ca2+, 12.5 mg/L Mg2+); exponential-phase starting inoculum ~10^6 CFU/mL; counts above 10^8 CFU/mL censored to stay within exponential growth; LLOQ = 1 CFU/mL (0 log10 CFU/mL)",
    dose_range = "Static polymyxin B concentrations: 0 (growth control, coded 1e-8 mg/L in PB_data_2.txt), 0.5, 1, 2, 4, and 8 mg/L (6 concentration arms; 36 total observations in PB_data_2.txt including 3 BLQ)",
    sampling = "0, 1, 2, 4, 6, 8, 16, and 24 h retained below the 10^8 CFU/mL exponential-growth threshold (full protocol sampled 0, 1, 2, 4, 6, 8, 24, 28, 32, and 48 h)",
    disease_state = "not applicable (in vitro)",
    regions = "United States (University at Buffalo, Buffalo, NY)",
    notes = paste(
      "Estimated in Monolix 4.3.3 (SAEM) calling MATLAB R2013a integral() via",
      "resis_13.m and res_15.mlxtran.txt (S1 File). All parameters were fit with",
      "log-normal population distribution and no IIV (iiv=no) and constant",
      "(additive) residual error on log10 CFU/mL. Table 1 prints day-1 for",
      "lambda0 and mu0, but PB_data_2.txt, resis_13.m, Figure 2, and Figure 5",
      "use hours (1/h). Companion model for the resistant strain:",
      "Krzyzanski_2017_polymyxinB_KP619."
    )
  )

  ini({
    # =========================================================================
    # Bacterial growth and natural death (Table 1, BAA1705; resis_13.m)
    # =========================================================================
    # Table 1 prints units as day-1, but PB_data_2.txt TIME is in hours and
    # resis_13.m multiplies dt (h) directly by lam0 and mu0 (see vignette Errata).
    # res_15.mlxtran.txt specifies distribution=logNormal, iiv=no for all parameters.
    lkgrow <- log(3.27)
    label("First-order bacterial growth rate constant, lambda0 (1/h)") # Table 1 BAA1705: lambda0 = 3.27 (RSE 22%, 95% CI [1.80, 4.74]); unit 1/h per PB_data_2.txt & resis_13.m
    lkdeath <- fixed(log(0.3))
    label("Natural first-order bacterial death rate constant, mu0; from Meagher 2004 (1/h)") # Table 1: mu0 = 0.3* (fixed); res_15.mlxtran.txt: pop_mu0 = 0.3 [method=FIXED]; ref 17 (Meagher 2004, 1/h)

    # =========================================================================
    # Polymyxin B receptor-occupancy cytotoxicity (Table 1, BAA1705; Eq 34)
    # =========================================================================
    lemax <- log(61.2)
    label("Maximal fractional stimulation of death hazard at 100% receptor occupancy, kappa*rtot0^gamma (unitless)") # Table 1 BAA1705: kappa*rtot0^gamma = 61.2 (RSE 35%, 95% CI [18.4, 104.0])
    lpow_occupancy <- log(0.186)
    label("Power exponent on receptor occupancy in the death-hazard stimulation function, gamma (unitless)") # Table 1 BAA1705: gamma = 0.186 (RSE 32%, 95% CI [0.0657, 0.306])

    # =========================================================================
    # Initial inoculum and Weibull K_D distribution (Table 1, BAA1705; Eq 20)
    # =========================================================================
    log10_cfu0 <- 5.92
    label("Initial bacterial density, log10(N0) (log10 CFU/mL)") # Table 1 BAA1705: log10N0 = 5.92 (RSE 5%, 95% CI [5.35, 6.49])
    lkd <- fixed(log(380))
    label("Weibull scale parameter of the initial K_D distribution, alpha; LPS binding K_D from Moore 1986 (nM)") # Table 1: alpha = 380* nM (fixed); res_15.mlxtran.txt: pop_ak = 380 [method=FIXED]; ref 18 (Moore 1986)
    lwshape_kd <- log(0.211)
    label("Weibull shape parameter of the initial K_D distribution, beta (unitless)") # Table 1 BAA1705: beta = 0.211 (RSE 13%, 95% CI [0.154, 0.268])

    # =========================================================================
    # Residual error (additive on log10 CFU/mL per res_15.mlxtran.txt)
    # =========================================================================
    # Table 1 does not report the final residual SD (res_15.mlxtran.txt lists
    # initial value a_Response = 0.790782 only), so addSd is held at 0 for
    # deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on log10 bacterial count; not reported in Table 1 (log10 CFU/mL)") # Table 1 omits residual SD; res_15.mlxtran.txt specifies error=constant
  })

  model({
    # 1. Back-transform parameters
    kgrow     <- exp(lkgrow)
    kdeath    <- exp(lkdeath)
    emax      <- exp(lemax)
    pow_occupancy   <- exp(lpow_occupancy)
    kd_scale  <- exp(lkd)
    wshape_kd <- exp(lwshape_kd)

    # 2. Static polymyxin B bath concentration (Eq 7: dC/dt = 0)
    # Dosing amt in mg/L into `cpmb`; resis_13.m converts mg/L to nM via 768.3
    # (polymyxin B molecular weight ~ 1301.6 g/mol).
    d/dt(cpmb) <- 0
    c_nM <- 768.3 * max(cpmb, 0)

    # 3. Physiologically structured population integral (Eq 24 / resis_13.m)
    # Exact change of variables s = (K_D / kd_scale)^wshape_kd in (0, Inf)
    # removes the integrable Weibull singularity at K_D = 0 (wshape_kd < 1):
    #   N(t) / N0 = exp((kgrow - kdeath) * t) *
    #               integral_0^Inf exp(-s - kdeath * t * emax * y(s)^gam_occ) ds
    # where K_D(s) = kd_scale * s^(1 / wshape_kd) and y(s) = c_nM / (K_D(s) + c_nM).
    # Evaluated by 48-point Gauss-Legendre quadrature on u = s / (s + 16) in
    # (0, 1), keeping all 40 nodes with s < 200 (sum of weights = 1 to 2e-14;
    # max error vs adaptive quadrature < 2e-8 log10 CFU/mL over 0-24 h).
    inv_wshape <- 1 / wshape_kd
    kill_fac   <- kdeath * t * emax

    qsum <- 0
    qsum <- qsum + exp(-3.6884582263 - kill_fac * (c_nM / (kd_scale * (0.009837987388^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-2.8821182726 - kill_fac * (c_nM / (kd_scale * (0.05192659995^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-2.5000290186 - kill_fac * (c_nM / (kd_scale * (0.1280195117^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-2.2915211583 - kill_fac * (c_nM / (kd_scale * (0.2387783045^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-2.1895381579 - kill_fac * (c_nM / (kd_scale * (0.3851518103^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-2.1668954582 - kill_fac * (c_nM / (kd_scale * (0.5684066034^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-2.2105478960 - kill_fac * (c_nM / (kd_scale * (0.7901517906^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-2.3139154368 - kill_fac * (c_nM / (kd_scale * (1.052369775^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-2.4739392001 - kill_fac * (c_nM / (kd_scale * (1.357454843^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-2.6897722625 - kill_fac * (c_nM / (kd_scale * (1.708261008^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-2.9621474293 - kill_fac * (c_nM / (kd_scale * (2.108160845^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-3.2930665388 - kill_fac * (c_nM / (kd_scale * (2.561117455^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-3.6856621243 - kill_fac * (c_nM / (kd_scale * (3.071772316^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-4.1441636928 - kill_fac * (c_nM / (kd_scale * (3.645552525^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-4.6739369964 - kill_fac * (c_nM / (kd_scale * (4.288801888^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-5.2815825649 - kill_fac * (c_nM / (kd_scale * (5.008941623^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-5.9750898494 - kill_fac * (c_nM / (kd_scale * (5.814668099^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-6.7640500412 - kill_fac * (c_nM / (kd_scale * (6.716197258^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-7.6599361255 - kill_fac * (c_nM / (kd_scale * (7.725568374^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-8.6764642294 - kill_fac * (c_nM / (kd_scale * (8.85702381^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-9.8300567075 - kill_fac * (c_nM / (kd_scale * (10.12748699^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-11.1404355634 - kill_fac * (c_nM / (kd_scale * (11.55716839^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-12.6313857499 - kill_fac * (c_nM / (kd_scale * (13.17033995^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-14.3317430926 - kill_fac * (c_nM / (kd_scale * (14.99633342^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-16.2766831242 - kill_fac * (c_nM / (kd_scale * (17.07083943^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-18.5094182168 - kill_fac * (c_nM / (kd_scale * (19.4376152^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-21.0834560320 - kill_fac * (c_nM / (kd_scale * (22.15075453^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-24.0656403742 - kill_fac * (c_nM / (kd_scale * (25.27774168^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-27.5402988604 - kill_fac * (c_nM / (kd_scale * (28.9036143^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-31.6149816106 - kill_fac * (c_nM / (kd_scale * (33.13672051^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-36.4285273526 - kill_fac * (c_nM / (kd_scale * (38.11680779^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-42.1626002833 - kill_fac * (c_nM / (kd_scale * (44.02658856^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-49.0585140110 - kill_fac * (c_nM / (kd_scale * (51.10860123^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-57.4423024950 - kill_fac * (c_nM / (kd_scale * (59.69033^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-67.7630011140 - kill_fac * (c_nM / (kd_scale * (70.22255151^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-80.6527318664 - kill_fac * (c_nM / (kd_scale * (83.33951011^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-97.0240274485 - kill_fac * (c_nM / (kd_scale * (99.95636847^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-118.2333006281 - kill_fac * (c_nM / (kd_scale * (121.4328596^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-146.3672887190 - kill_fac * (c_nM / (kd_scale * (149.8600031^inv_wshape) + c_nM))^pow_occupancy)
    qsum <- qsum + exp(-184.7707554170 - kill_fac * (c_nM / (kd_scale * (188.5882255^inv_wshape) + c_nM))^pow_occupancy)

    # 4. Observation: log10 viable bacterial count (CFU/mL)
    log_cfu <- log10_cfu0 + (kgrow - kdeath) * t / log(10) + log10(max(qsum, 1e-300))
    log_cfu ~ add(addSd)
  })
}
