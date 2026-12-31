RodriguezGonzalez_2020_ciprofloxacin_phage_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Rodriguez-Gonzalez 2020 heterogeneous mixing (HM)",
    "phage-antibiotic combination therapy model against Pseudomonas aeruginosa",
    "in a murine pneumonia context (primary model of the paper, Eqs. 1-5).",
    "Five ODEs track phage-sensitive / ciprofloxacin-resistant bacteria (bact_p),",
    "ciprofloxacin-sensitive / phage-resistant bacteria (bact_a), bacteriophage",
    "(phage), host innate immune response (immune), and serum ciprofloxacin",
    "concentration (central). Phage infection follows the spatially heterogeneous",
    "mixing power law F(P) = phi * P^gamma (gamma = 0.6). Bacterial strains",
    "undergo logistic growth with reversible mutation, saturable innate immune",
    "killing, strain-specific phage lysis (bact_p), and Hill-function",
    "ciprofloxacin killing (bact_a). Immunodeficient (neutropenic) hosts are",
    "simulated by setting i0 = 0; ciprofloxacin constant-concentration regimes",
    "are simulated via bolus plus zero-order infusion rate = A_star * kel into",
    "central, and phage is dosed into phage. Deterministic mechanism model with",
    "no IIV and no residual error. Sibling models:",
    "RodriguezGonzalez_2020_ciprofloxacin_phage_ps_qsp (phage saturation),",
    "RodriguezGonzalez_2020_ciprofloxacin_phage_li_qsp (linear infection), and",
    "RodriguezGonzalez_2020_ciprofloxacin_phage_partial_qsp (partial resistance).",
    sep = " "
  )
  reference <- paste(
    "Rodriguez-Gonzalez RA, Leung CY, Chan BK, Turner PE, Weitz JS (2020).",
    "Quantitative Models of Phage-Antibiotic Combination Therapy.",
    "mSystems 5(1):e00756-19. doi:10.1128/mSystems.00756-19.",
    "PMID: 32019835. PMCID: PMC7002117.",
    "Equations 1-5 and Tables 2-3; verified against the authors' deposited",
    "MATLAB code (https://github.com/WeitzGroup/phage_antibiotic,",
    "code_comb_therapy/immunocompetent/HM-R_model/Phage_antibio_immune/rhmODE.m",
    "and simRHM_WT.m).",
    sep = " "
  )
  vignette <- "RodriguezGonzalez_2020_ciprofloxacin_phage_qsp"
  paper_specific_parameters <- c("immune0", "k_adsorption_phage", "pow_phage_infection")

  units <- list(time = "h", dosing = "PFU/g or ug/mL", concentration = "ug/mL")
  dosing <- c("phage", "central")

  # Four host-pathogen QSP states are paper-specific (bact_p, bact_a, phage,
  # immune); ciprofloxacin serum concentration uses canonical `central`.
  paper_specific_compartments <- c(
    "bact_p",
    "bact_a",
    "phage",
    "immune"
  )

  compartmentData <- list(
    bact_p = list(
      analyte = "Pseudomonas aeruginosa, phage-sensitive (ciprofloxacin-resistant) subpopulation (BP)",
      units = "CFU/g",
      specimen = "tissue",
      verified = TRUE
    ),
    bact_a = list(
      analyte = "Pseudomonas aeruginosa, ciprofloxacin-sensitive (phage-resistant) subpopulation (BA)",
      units = "CFU/g",
      specimen = "tissue",
      verified = TRUE
    ),
    phage = list(
      analyte = "bacteriophage targeting P. aeruginosa antibiotic efflux pump (P)",
      units = "PFU/g",
      specimen = "tissue",
      verified = TRUE
    ),
    immune = list(
      analyte = "host innate immune response (neutrophils / granulocytes, I)",
      units = "cell/g",
      specimen = "tissue",
      verified = TRUE
    ),
    central = list(
      analyte = "ciprofloxacin (A)",
      units = "ug/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "Acute Pseudomonas aeruginosa murine pneumonia (immunocompetent and immunodeficient/neutropenic mice; in silico QSP model)",
    dose_range = paste(
      "Phage bolus 7.4e8 PFU/g (1e8 PFU total dose) and constant ciprofloxacin",
      "concentration 0.0014-0.14 ug/mL (0.1x to 10x MIC of BA strain,",
      "MIC = 0.014 ug/mL; standard time-series concentration 0.0350 ug/mL =",
      "2.5x MIC), administered 2 h post-infection (Figs. 2-5).",
      sep = " "
    ),
    notes = paste(
      "In silico murine pneumonia QSP model. Microbiology, phage, and innate",
      "immune parameters were adapted from previous murine P. aeruginosa",
      "pneumonia and neutrophil-recruitment studies (Table 2; Roach et al. 2017,",
      "Leung & Weitz 2017, Drusano et al. 2011, Guo et al. 2011). Ciprofloxacin",
      "Emax PD parameters were fitted to in vitro P. aeruginosa kill curves and",
      "adjusted to the PAPS strain MICs (0.014 ug/mL for phage-resistant BA;",
      "0.172 ug/mL for phage-sensitive BP; Chan et al. 2016); ciprofloxacin serum",
      "elimination rate was estimated from P. aeruginosa-infected mice (Table 3).",
      sep = " "
    )
  )

  ini({
    # --- Bacterial growth, carrying capacity, and reversible mutation (Tables 2-3) ---
    kgrow_phage_sensitive <- fixed(0.75)
    label("Maximum growth rate of phage-sensitive bacteria rP (1/h)") # Table 2 'rP' = 0.75 h^-1; simRHM_WT.m p.r = 0.75
    kgrow_antibiotic_sensitive <- fixed(0.675)
    label("Maximum growth rate of antibiotic-sensitive bacteria rA (1/h)") # Table 3 'rA' = 0.675 h^-1 (10% fitness cost); simRHM_WT.m p.rp = 0.675
    tsmax_bacteria <- fixed(1e10)
    label("Bacterial carrying capacity KC (CFU/g)") # Table 2 'KC' = 1e10 CFU/g; simRHM_WT.m p.Kc = 1e10
    f_mutation_bp_ba <- fixed(2.85e-8)
    label("Mutation probability from BP to BA per cell division mu1 (fraction)") # Table 3 'mu1' = 2.85e-8; simRHM_WT.m p.m = 2.85e-8
    f_mutation_ba_bp <- fixed(2.85e-8)
    label("Mutation probability from BA to BP per cell division mu2 (fraction)") # Table 3 'mu2' = 2.85e-8; simRHM_WT.m p.m2 = 2.85e-8

    # --- Phage infection (HM model), burst size, and decay (Table 2) ---
    k_adsorption_phage <- fixed(5.4e-8)
    label("Nonlinear phage adsorption rate in HM model phi_tilde ((g/PFU)^0.6/h)") # Table 2 HM model 'phi_tilde' = 5.4e-8 (g/PFU)^gamma h^-1; simRHM_WT.m p.phi = 5.4e-8
    pow_phage_infection <- fixed(0.6)
    label("Power-law exponent in HM phage infection rate gamma (unitless)") # Table 2 HM model 'gamma' = 0.6; simRHM_WT.m p.g = 0.6
    n_burst <- fixed(100)
    label("Phage burst size beta (unitless)") # Table 2 'beta' = 100; rhmODE.m uses p.beta = 100 directly in dP/dt (see vignette Errata vs Eq. 3 beta_tilde = beta - 1)
    kdecay_phage <- fixed(0.07)
    label("Phage decay rate omega (1/h)") # Table 2 'omega' = 0.07 h^-1; simRHM_WT.m p.w = 0.07

    # --- Host innate immune response (Table 2) ---
    kkill_immune <- fixed(8.2e-8)
    label("Immune killing rate parameter epsilon (g/(h*cell))") # Table 2 'epsilon' = 8.2e-8 g/(h*cell); simRHM_WT.m p.ep = 8.2e-8
    kd_imm <- fixed(4.1e7)
    label("Bacterial density at half-maximal immune killing efficiency KD (CFU/g)") # Table 2 'KD' = 4.1e7 CFU/g; simRHM_WT.m p.Kd = 4.1e7
    kgrow_immune <- fixed(0.97)
    label("Maximum growth rate of innate immune response alpha (1/h)") # Table 2 'alpha' = 0.97 h^-1; simRHM_WT.m p.a = 0.97
    tsmax_immune <- fixed(2.4e7)
    label("Maximum capacity of innate immune response KI (cell/g)") # Table 2 'KI' = 2.4e7 cell/g; RHM_WT.m Ki = 2.4e7
    ec50_activation_immune <- fixed(1e7)
    label("Bacterial density at half-maximal immune growth rate KN (CFU/g)") # Table 2 'KN' = 1e7 CFU/g; simRHM_WT.m p.Kn = 1e7

    # --- Ciprofloxacin PD and PK elimination (Table 3) ---
    kkill <- fixed(18.5)
    label("Maximum ciprofloxacin bacterial killing rate kappa_kill (1/h)") # Table 3 'kappa_kill' = 18.5 h^-1; simRHM_WT.m p.kkill = 18.5
    ec50 <- fixed(0.3697)
    label("Ciprofloxacin concentration for half-maximal killing of BA EC50 (ug/mL)") # Table 3 'EC50' = 0.3697 ug/mL; simRHM_WT.m p.ec = 0.3697
    hill <- fixed(1)
    label("Hill coefficient of ciprofloxacin killing H (unitless)") # Table 3 'H' = 1; simRHM_WT.m p.H = 1
    lkel <- fixed(log(0.53))
    label("Ciprofloxacin serum elimination rate constant theta (1/h)") # Table 3 'theta' = 0.53 h^-1; simRHM_WT.m p.theta = 0.53

    # --- Default initial conditions (Table 2; Fig. 3a immunocompetent BP inoculum) ---
    rbase_bact_p <- fixed(7.4e7)
    label("Initial phage-sensitive bacterial density BP0 (CFU/g)") # Table 2 'B0' = 7.4e7 CFU/g; RHM_WT.m B = 7.4e7
    rbase_bact_a <- fixed(0)
    label("Initial antibiotic-sensitive bacterial density BA0 (CFU/g)") # RHM_WT.m Ba = 0 for BP inoculum (set ba0 = 7.4e7, bp0 = 0 for BA inoculum)
    immune0 <- fixed(2.7e6)
    label("Initial innate immune response density I0 (cell/g)") # Table 2 'I0' = 2.7e6 cell/g (set i0 = 0 for immunodeficient/neutropenic host)
  })

  model({
    kel <- exp(lkel)

    # Initial conditions
    bact_p(0) <- rbase_bact_p
    bact_a(0) <- rbase_bact_a
    phage(0) <- 0
    immune(0) <- immune0
    central(0) <- 0

    # Non-negativity guards prevent numerical solver undershoot from producing
    # NaN in the fractional power phage^gamma (gamma = 0.6).
    bp <- max(bact_p, 0)
    ba <- max(bact_a, 0)
    ph <- max(phage, 0)
    im <- max(immune, 0)
    ab <- max(central, 0)
    bact_total <- bp + ba

    # Phage infection rate (heterogeneous mixing model)
    fp <- k_adsorption_phage * ph^pow_phage_infection

    # Saturable innate immune killing rate (1/h)
    imm_kill <- kkill_immune * im / (1 + bact_total / kd_imm)

    # Ciprofloxacin Emax killing rate on BA (1/h)
    ab_kill <- kkill * ab^hill / (ec50^hill + ab^hill)

    # Logistic bacterial growth rates (CFU/(g*h))
    growth_p <- kgrow_phage_sensitive * bp * (1 - bact_total / tsmax_bacteria)
    growth_a <- kgrow_antibiotic_sensitive * ba * (1 - bact_total / tsmax_bacteria)

    # Eqs. 1-5 (rhmODE.m)
    d/dt(bact_p) <- growth_p * (1 - f_mutation_bp_ba) + f_mutation_ba_bp * growth_a - imm_kill * bp - bp * fp
    d/dt(bact_a) <- growth_a * (1 - f_mutation_ba_bp) + f_mutation_bp_ba * growth_p - imm_kill * ba - ab_kill * ba
    d/dt(phage) <- n_burst * bp * fp - kdecay_phage * ph
    d/dt(immune) <- kgrow_immune * im * (1 - im / tsmax_immune) * (bact_total / (bact_total + ec50_activation_immune))
    d/dt(central) <- -kel * ab

    # Observable ciprofloxacin serum concentration (ug/mL)
    Cc <- ab
  })
}
