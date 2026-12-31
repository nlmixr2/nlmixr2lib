RodriguezGonzalez_2020_ciprofloxacin_phage_partial_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Rodriguez-Gonzalez 2020 extended partial-resistance",
    "phage-antibiotic combination therapy model against Pseudomonas aeruginosa",
    "in a murine pneumonia context (Text S2 Eqs. S21-S25, Figs. S7-S8). Extends",
    "the primary heterogeneous mixing (HM) model so that both bacterial strains",
    "retain quantitative partial susceptibility to both antimicrobials: the",
    "phage-sensitive strain (bact_p) is killed by ciprofloxacin with higher",
    "EC50 (ec50_bp = 4.0707 ug/mL, corresponding to MIC = 0.172 ug/mL), and the",
    "antibiotic-sensitive strain (bact_a) is infected and lysed by phage at a",
    "reduced relative adsorption factor delta_p = 0.1 (with corresponding viral",
    "release into phage). Deterministic mechanism model with no IIV and no",
    "residual error. Sibling models:",
    "RodriguezGonzalez_2020_ciprofloxacin_phage_qsp (primary HM model),",
    "RodriguezGonzalez_2020_ciprofloxacin_phage_ps_qsp (phage saturation), and",
    "RodriguezGonzalez_2020_ciprofloxacin_phage_li_qsp (linear infection).",
    sep = " "
  )
  reference <- paste(
    "Rodriguez-Gonzalez RA, Leung CY, Chan BK, Turner PE, Weitz JS (2020).",
    "Quantitative Models of Phage-Antibiotic Combination Therapy.",
    "mSystems 5(1):e00756-19. doi:10.1128/mSystems.00756-19.",
    "PMID: 32019835. PMCID: PMC7002117.",
    "Tables 2-3, Fig. S7 caption, and Text S2; verified against the authors'",
    "deposited MATLAB code (https://github.com/WeitzGroup/phage_antibiotic,",
    "code_comb_therapy/extended_model/immunocompetent/rhmODE.m, simRHM_WT.m,",
    "and RHM_WT.m).",
    sep = " "
  )
  vignette <- "RodriguezGonzalez_2020_ciprofloxacin_phage_qsp"
  paper_specific_parameters <- c(
    "f_adsorption_bact_a",
    "bp0",
    "ba0",
    "immune0",
    "k_adsorption_phage",
    "pow_phage_infection"
  )

  units <- list(time = "h", dosing = "PFU/g or ug/mL", concentration = "ug/mL")
  dosing <- c("phage", "central")

  paper_specific_compartments <- c(
    "bact_p",
    "bact_a",
    "phage",
    "immune"
  )

  compartmentData <- list(
    bact_p = list(
      analyte = "Pseudomonas aeruginosa, phage-sensitive (partially ciprofloxacin-resistant) subpopulation (BP)",
      units = "CFU/g",
      specimen = "tissue",
      verified = TRUE
    ),
    bact_a = list(
      analyte = "Pseudomonas aeruginosa, ciprofloxacin-sensitive (partially phage-resistant) subpopulation (BA)",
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
    disease_state = "Acute Pseudomonas aeruginosa murine pneumonia (immunocompetent and immunodeficient/neutropenic mice; partial cross-resistance QSP extension)",
    dose_range = paste(
      "Phage bolus 7.4e8 PFU/g (1e8 PFU total dose) and constant ciprofloxacin",
      "concentration 0.0014-0.14 ug/mL (0.1x to 10x MIC of BA strain,",
      "MIC = 0.014 ug/mL; BP MIC = 0.172 ug/mL; time-series concentration",
      "0.0350 ug/mL = 2.5x BA MIC), administered 2 h post-infection (Figs. S7-S8).",
      sep = " "
    ),
    notes = paste(
      "In silico murine pneumonia QSP extension adding partial cross-susceptibility",
      "(ec50_bp and delta_p) on top of the primary HM model",
      "(RodriguezGonzalez_2020_ciprofloxacin_phage_qsp).",
      sep = " "
    )
  )

  ini({
    # --- Bacterial growth, carrying capacity, and reversible mutation (Tables 2-3) ---
    kgrow_phage_sensitive <- fixed(0.75)
    label("Maximum growth rate of phage-sensitive bacteria rP (1/h)") # Table 2 'rP' = 0.75 h^-1; extended_model/immunocompetent/simRHM_WT.m p.r = 0.75
    kgrow_antibiotic_sensitive <- fixed(0.675)
    label("Maximum growth rate of antibiotic-sensitive bacteria rA (1/h)") # Table 3 'rA' = 0.675 h^-1; extended_model/immunocompetent/simRHM_WT.m p.rp = 0.675
    tsmax_bacteria <- fixed(1e10)
    label("Bacterial carrying capacity KC (CFU/g)") # Table 2 'KC' = 1e10 CFU/g; extended_model/immunocompetent/simRHM_WT.m p.Kc = 1e10
    f_mutation_bp_ba <- fixed(2.85e-8)
    label("Mutation probability from BP to BA per cell division mu1 (fraction)") # Table 3 'mu1' = 2.85e-8; extended_model/immunocompetent/simRHM_WT.m p.m = 2.85e-8
    f_mutation_ba_bp <- fixed(2.85e-8)
    label("Mutation probability from BA to BP per cell division mu2 (fraction)") # Table 3 'mu2' = 2.85e-8; extended_model/immunocompetent/simRHM_WT.m p.m2 = 2.85e-8

    # --- Phage infection (HM model), partial resistance factor, burst size, and decay ---
    k_adsorption_phage <- fixed(5.4e-8)
    label("Nonlinear phage adsorption rate in HM model phi_tilde ((g/PFU)^0.6/h)") # Table 2 HM model 'phi_tilde' = 5.4e-8 (g/PFU)^gamma h^-1; extended_model/immunocompetent/simRHM_WT.m p.phi = 5.4e-8
    pow_phage_infection <- fixed(0.6)
    label("Power-law exponent in HM phage infection rate gamma (unitless)") # Table 2 HM model 'gamma' = 0.6; extended_model/immunocompetent/simRHM_WT.m p.g = 0.6
    f_adsorption_bact_a <- fixed(0.1)
    label("Relative phage infection factor for partially resistant BA deltaP (fraction)") # Fig. S7 caption 'deltaP = 0.1'; extended_model/immunocompetent/RHM_WT.m delta_P = 1/10
    n_burst <- fixed(100)
    label("Phage burst size beta (unitless)") # Table 2 'beta' = 100; extended_model/immunocompetent/rhmODE.m uses p.beta = 100 directly in dP/dt
    kdecay_phage <- fixed(0.07)
    label("Phage decay rate omega (1/h)") # Table 2 'omega' = 0.07 h^-1; extended_model/immunocompetent/simRHM_WT.m p.w = 0.07

    # --- Host innate immune response (Table 2) ---
    kkill_immune <- fixed(8.2e-8)
    label("Immune killing rate parameter epsilon (g/(h*cell))") # Table 2 'epsilon' = 8.2e-8 g/(h*cell); extended_model/immunocompetent/simRHM_WT.m p.ep = 8.2e-8
    kd_imm <- fixed(4.1e7)
    label("Bacterial density at half-maximal immune killing efficiency KD (CFU/g)") # Table 2 'KD' = 4.1e7 CFU/g; extended_model/immunocompetent/simRHM_WT.m p.Kd = 4.1e7
    kgrow_immune <- fixed(0.97)
    label("Maximum growth rate of innate immune response alpha (1/h)") # Table 2 'alpha' = 0.97 h^-1; extended_model/immunocompetent/simRHM_WT.m p.a = 0.97
    tsmax_immune <- fixed(2.4e7)
    label("Maximum capacity of innate immune response KI (cell/g)") # Table 2 'KI' = 2.4e7 cell/g; extended_model/immunocompetent/RHM_WT.m Ki = 2.4e7
    ec50_activation_immune <- fixed(1e7)
    label("Bacterial density at half-maximal immune growth rate KN (CFU/g)") # Table 2 'KN' = 1e7 CFU/g; extended_model/immunocompetent/simRHM_WT.m p.Kn = 1e7

    # --- Ciprofloxacin PD (both strains) and PK elimination (Table 3) ---
    kkill <- fixed(18.5)
    label("Maximum ciprofloxacin bacterial killing rate kappa_kill (1/h)") # Table 3 'kappa_kill' = 18.5 h^-1; extended_model/immunocompetent/simRHM_WT.m p.kkill = 18.5
    ec50 <- fixed(0.3697)
    label("Ciprofloxacin concentration for half-maximal killing of BA EC50 (ug/mL)") # Table 3 'EC50' = 0.3697 ug/mL; extended_model/immunocompetent/simRHM_WT.m p.ec = 0.3697
    ec50_bp <- fixed(4.0707)
    label("Ciprofloxacin concentration for half-maximal killing of BP ECBP (ug/mL)") # extended_model/immunocompetent/simRHM_WT.m p.ec_bp = 4.0707 (Table 3 prints rounded 4.070 ug/mL)
    hill <- fixed(1)
    label("Hill coefficient of ciprofloxacin killing H (unitless)") # Table 3 'H' = 1; extended_model/immunocompetent/simRHM_WT.m p.H = 1
    lkel <- fixed(log(0.53))
    label("Ciprofloxacin serum elimination rate constant theta (1/h)") # Table 3 'theta' = 0.53 h^-1; extended_model/immunocompetent/simRHM_WT.m p.theta = 0.53

    # --- Default initial conditions (Table 2; immunocompetent BP inoculum) ---
    bp0 <- fixed(7.4e7)
    label("Initial phage-sensitive bacterial density BP0 (CFU/g)") # Table 2 'B0' = 7.4e7 CFU/g; extended_model/immunocompetent/RHM_WT.m B = 7.4e7
    ba0 <- fixed(0)
    label("Initial antibiotic-sensitive bacterial density BA0 (CFU/g)") # extended_model/immunocompetent/RHM_WT.m Ba = 0 for BP inoculum
    immune0 <- fixed(2.7e6)
    label("Initial innate immune response density I0 (cell/g)") # Table 2 'I0' = 2.7e6 cell/g (set i0 = 0 for immunodeficient/neutropenic host)
  })

  model({
    kel <- exp(lkel)

    bact_p(0) <- bp0
    bact_a(0) <- ba0
    phage(0) <- 0
    immune(0) <- immune0
    central(0) <- 0

    bp <- max(bact_p, 0)
    ba <- max(bact_a, 0)
    ph <- max(phage, 0)
    im <- max(immune, 0)
    ab <- max(central, 0)
    bact_total <- bp + ba

    # Phage infection rate (heterogeneous mixing model)
    fp <- k_adsorption_phage * ph^pow_phage_infection

    imm_kill <- kkill_immune * im / (1 + bact_total / kd_imm)
    ab_kill_a <- kkill * ab^hill / (ec50^hill + ab^hill)
    ab_kill_p <- kkill * ab^hill / (ec50_bp^hill + ab^hill)
    growth_p <- kgrow_phage_sensitive * bp * (1 - bact_total / tsmax_bacteria)
    growth_a <- kgrow_antibiotic_sensitive * ba * (1 - bact_total / tsmax_bacteria)

    # Partial resistance ODEs (Text S2 Eqs. S21-S25; extended_model/immunocompetent/rhmODE.m)
    d/dt(bact_p) <- growth_p * (1 - f_mutation_bp_ba) + f_mutation_ba_bp * growth_a - imm_kill * bp - bp * fp - ab_kill_p * bp
    d/dt(bact_a) <- growth_a * (1 - f_mutation_ba_bp) + f_mutation_bp_ba * growth_p - imm_kill * ba - ab_kill_a * ba - f_adsorption_bact_a * ba * fp
    d/dt(phage) <- n_burst * bp * fp + f_adsorption_bact_a * n_burst * ba * fp - kdecay_phage * ph
    d/dt(immune) <- kgrow_immune * im * (1 - im / tsmax_immune) * (bact_total / (bact_total + ec50_activation_immune))
    d/dt(central) <- -kel * ab

    Cc <- ab
  })
}
