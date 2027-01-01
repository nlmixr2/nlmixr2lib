Rees_2019_tobramycin_ciprofloxacin_CW19 <- function() {
  description <- paste(
    "In vitro (Pseudomonas aeruginosa CW19 hypermutable mucoid clinical cystic fibrosis isolate).",
    "Mechanism-based pharmacodynamic (life-cycle growth) model of bacterial killing and resistance",
    "for tobramycin plus ciprofloxacin in 48-h static-concentration time-kill studies,",
    "with three pre-existing bacterial subpopulations (TOB-susceptible/CIP-susceptible,",
    "TOB-resistant/CIP-intermediate, TOB-intermediate/CIP-resistant),",
    "Emax killing by tobramycin and ciprofloxacin, subpopulation synergy,",
    "and mechanistic synergy via tobramycin-mediated reduction of KC50,CIP on the TOB-intermediate/CIP-resistant subpopulation"
  )
  reference <- paste(
    "Rees VE, Bulitta JB, Oliver A, Nation RL, Landersdorfer CB. (2019).",
    "Evaluation of Tobramycin and Ciprofloxacin as a Synergistic Combination Against",
    "Hypermutable Pseudomonas Aeruginosa Strains via Mechanism-Based Modelling.",
    "Pharmaceutics 11(9):470.",
    "doi:10.3390/pharmaceutics11090470.",
    "Model differential equations are Eqs 1-4 (Section 2.4); CW19 population mean estimates are in Table 2.",
    sep = " "
  )
  vignette <- "Rees_2019_tobramycin_ciprofloxacin"
  paper_specific_parameters <- c(
    "kc50_cip",
    "kc50_tob",
    "kmax_cip_ir",
    "kmax_cip_ri",
    "kmax_cip_ss",
    "kmax_tob_ir",
    "kmax_tob_ri",
    "kmax_tob_ss",
    "log10mf_tob"
  )
  units <- list(time = "h", dosing = "mg/L", concentration = "log10 CFU/mL")
  dosing <- c("ctob", "ccip")

  # No patient covariates: this is an in-vitro static-concentration time-kill
  # mechanism-based model. Tobramycin and ciprofloxacin broth concentrations
  # are constant ODE states (ctob, ccip; d/dt = 0) dosed by the user at t = 0.
  covariateData <- list()

  compartmentData <- list(
    bact_susceptible_susceptible1 = list(
      analyte = "Pseudomonas aeruginosa CW19 (TOB-susceptible / CIP-susceptible, state 1)",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    bact_susceptible_susceptible2 = list(
      analyte = "Pseudomonas aeruginosa CW19 (TOB-susceptible / CIP-susceptible, state 2)",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    bact_resistant_intermediate1 = list(
      analyte = "Pseudomonas aeruginosa CW19 (TOB-resistant / CIP-intermediate, state 1)",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    bact_resistant_intermediate2 = list(
      analyte = "Pseudomonas aeruginosa CW19 (TOB-resistant / CIP-intermediate, state 2)",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    bact_intermediate_resistant1 = list(
      analyte = "Pseudomonas aeruginosa CW19 (TOB-intermediate / CIP-resistant, state 1)",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    bact_intermediate_resistant2 = list(
      analyte = "Pseudomonas aeruginosa CW19 (TOB-intermediate / CIP-resistant, state 2)",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    ctob = list(
      analyte = "tobramycin",
      units = "mg/L",
      specimen = "culture medium",
      verified = TRUE
    ),
    ccip = list(
      analyte = "ciprofloxacin",
      units = "mg/L",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Pseudomonas aeruginosa CW19, hypermutable mucoid clinical cystic fibrosis isolate)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Pseudomonas aeruginosa CW19 (clinical hypermutable mucoid CF respiratory isolate; Etest MIC tobramycin 1 mg/L, ciprofloxacin 0.5 mg/L; Table 1)",
    system = "48-h static-concentration time-kill (SCTK) assay in 15 mL cation-adjusted Mueller-Hinton broth (CAMHB; 25 mg/L Ca2+, 12.5 mg/L Mg2+); viable counts at 0, 1.5, 3, 6, 24, 29, and 48 h on drug-free CAMHA (limit of counting 1.0 log10 CFU/mL) and at 24 and 48 h on antibiotic-containing CAMHA (5 mg/L tobramycin or 2.5 mg/L ciprofloxacin; limit of counting 0.7 log10 CFU/mL)",
    initial_inoculum = "~10^7.5 CFU/mL targeted; 10^7.87 CFU/mL estimated (Table 2)",
    dose_range = "Tobramycin 1, 4, and 8 mg/L and ciprofloxacin 0.125, 1, and 4 mg/L alone and in all nine combinations, plus antibiotic-free growth control",
    notes = paste(
      "Mechanism-based model fit in S-ADAPT (v1.57, SADAPT-TRAN, pmethod = 4) to total and resistant viable counts (Section 2.4, Table 2).",
      "Between-curve variability was set to 15% CV at the end of estimation as an S-ADAPT regularisation aid and is not packaged as random effects; the packaged model gives typical-value predictions plus additive log10 residual error (SD_CFU = 0.296).",
      "Table 2 also reports residual SDs for selective agar plates (SD_CFU,TOB = 0.883, SD_CFU,CIP = 0.586), but the estimated plating-efficiency fractions are not tabulated in the paper; only the total viable count observation log_cfu is packaged.",
      "Sibling strain models from the same paper: Rees_2019_tobramycin_ciprofloxacin_PAO1, Rees_2019_tobramycin_ciprofloxacin_PAOmutS, Rees_2019_tobramycin_ciprofloxacin_CW44."
    )
  )

  ini({
    # --- Bacterial growth and subpopulations (Table 2, CW19 column; Section 2.4.1) ---
    log10_cfu0   <- 7.87; label("Initial inoculum (log10 CFU/mL)")                                # Table 2 CW19: Log10 CFU0 = 7.87 (SE 2.75%)
    log10_cfumax <- 9.00; label("Maximum population size (log10 CFU/mL)")                         # Table 2 CW19: Log10 CFUmax = 9.00 (SE 1.31%)
    lk21        <- fixed(log(50)); label("Log replication rate constant k21 (1/h)")              # Section 2.4.1: k21 set to 50 h-1 (rapid replication)

    # Mean generation time (min); growth rate k12 = 60/MGT (1/h).
    # Table 2 footnote 1: same mean estimate used for TOB-S/CIP-S and TOB-I/CIP-R.
    mgt_ss <- 115; label("Mean generation time, TOB-S/CIP-S and TOB-I/CIP-R subpopulations (min)") # Table 2 CW19: 1/k12,SS = 1/k12,IR = 115 min (SE 6.26%, fn 1)
    mgt_ri <- 327; label("Mean generation time, TOB-R/CIP-I subpopulation (min)")                  # Table 2 CW19: 1/k12,RI = 327 min (SE 4.96%)

    # Log10 pre-existing mutation frequencies seeding RI and IR at t = 0 (Table 2)
    log10mf_tob <- -3.3;  label("Log10 tobramycin mutation frequency seeding TOB-R/CIP-I (unitless)")    # Table 2 CW19: Log10 MFTOB = -3.3 (SE 16.6%)
    log10_mut_ciprofloxacin <- -5.79; label("Log10 ciprofloxacin mutation frequency seeding TOB-I/CIP-R (unitless)") # Table 2 CW19: Log10 MFCIP = -5.79 (SE 12.7%)

    # --- Killing by tobramycin (Table 2, CW19 column; Emax function) ---
    kmax_tob_ss <- 5.18;  label("Maximum tobramycin killing rate constant, TOB-S/CIP-S (1/h)")   # Table 2 CW19: Kmax,SS,TOB = 5.18 h-1 (SE 36.1%)
    kmax_tob_ri <- 0.354; label("Maximum tobramycin killing rate constant, TOB-R/CIP-I (1/h)")   # Table 2 CW19: Kmax,RI,TOB = 0.354 h-1 (SE 15.1%)
    kmax_tob_ir <- 0.690; label("Maximum tobramycin killing rate constant, TOB-I/CIP-R (1/h)")   # Table 2 CW19: Kmax,IR,TOB = 0.690 h-1 (SE 62.5%)
    kc50_tob    <- 53.4;  label("Tobramycin concentration causing 50% of Kmax,TOB (mg/L)")       # Table 2 CW19: KC50,TOB = 53.4 mg/L (SE 10.1%, shared across subpopulations)

    # --- Killing by ciprofloxacin (Table 2, CW19 column; Emax function) ---
    kmax_cip_ss <- 2.43;  label("Maximum ciprofloxacin killing rate constant, TOB-S/CIP-S (1/h)") # Table 2 CW19: Kmax,SS,CIP = 2.43 h-1 (SE 11.7%)
    kmax_cip_ri <- 0.730; label("Maximum ciprofloxacin killing rate constant, TOB-R/CIP-I (1/h)") # Table 2 CW19: Kmax,RI,CIP = 0.730 h-1 (SE 17.5%)
    kmax_cip_ir <- 0.562; label("Maximum ciprofloxacin killing rate constant, TOB-I/CIP-R (1/h)") # Table 2 CW19: Kmax,IR,CIP = 0.562 h-1 (SE 13.4%)
    kc50_cip    <- 7.07;  label("Ciprofloxacin concentration causing 50% of Kmax,CIP (mg/L)")     # Table 2 CW19: KC50,CIP = 7.07 mg/L (SE 41.3%, shared across subpopulations)

    # --- Mechanistic synergy on TOB-I/CIP-R (Eq 4, Fig 1, Table 2 fn 6) ---
    imax_syn <- fixed(1); label("Maximum fractional decrease of KC50,CIP via mechanistic synergy (unitless)") # Table 2 CW19: Imax,SYN = 1 (fixed, fn 6)
    ic50_syn <- 2.01;     label("Tobramycin concentration causing 50% of Imax,SYN (mg/L)")                    # Table 2 CW19: IC50,SYN = 2.01 mg/L (SE 10.9%)

    # --- Residual variability (Table 2, CW19 column; additive on log10 scale) ---
    addSd <- 0.296; label("Additive residual SD on log10 total viable count (log10 CFU/mL)")     # Table 2 CW19: SDCFU = 0.296 (SE 16.5%)
  })

  model({
    # 0. Back-transform fixed log replication rate constant
    k21 <- exp(lk21)

    # 1. Carrying capacity and total inoculum (log10 -> linear, CFU/mL)
    cfumax <- 10^log10_cfumax
    cfu0   <- 10^log10_cfu0

    # 2. First-order growth rate constants (1/h) from mean generation time (min): k12 = 60/MGT
    #    TOB-I/CIP-R shares mgt_ss with TOB-S/CIP-S per Table 2 footnote 1.
    k12ss <- 60 / mgt_ss
    k12ri <- 60 / mgt_ri
    k12ir <- 60 / mgt_ss

    # 3. Non-negative concentration guards
    ctob_pos <- max(ctob, 0)
    ccip_pos <- max(ccip, 0)

    # 4. Mechanistic synergy factor (Eq 4): tobramycin reduces effective KC50,CIP
    #    on the TOB-I/CIP-R subpopulation (Eqs 2-3, Fig 1, Table 2 fn 6).
    syn     <- 1 - imax_syn * ctob_pos / (ctob_pos + ic50_syn)
    syn_pos <- max(syn, 0)

    # 5. Per-subpopulation killing rates (1/h; Eqs 2-3 with Hill_TOB = 1)
    tob_term <- ctob_pos / (ctob_pos + kc50_tob)
    kill_ss  <- kmax_tob_ss * tob_term + kmax_cip_ss * ccip_pos / (ccip_pos + kc50_cip)
    kill_ri  <- kmax_tob_ri * tob_term + kmax_cip_ri * ccip_pos / (ccip_pos + kc50_cip)
    kill_ir  <- kmax_tob_ir * tob_term + kmax_cip_ir * ccip_pos / (ccip_pos + syn_pos * kc50_cip)

    # 6. Total bacterial population (Eq 1) and plateau factor (Section 2.4.1)
    CFUall <- bact_susceptible_susceptible1 + bact_susceptible_susceptible2 +
      bact_resistant_intermediate1 + bact_resistant_intermediate2 +
      bact_intermediate_resistant1 + bact_intermediate_resistant2
    plat <- 1 - CFUall / (CFUall + cfumax)

    # 7. Two-state life-cycle growth ODEs per subpopulation (Eqs 2-3)
    d/dt(bact_susceptible_susceptible1) <- 2 * plat * k21 * bact_susceptible_susceptible2 - k12ss * bact_susceptible_susceptible1 - kill_ss * bact_susceptible_susceptible1
    d/dt(bact_susceptible_susceptible2) <- -k21 * bact_susceptible_susceptible2 + k12ss * bact_susceptible_susceptible1 - kill_ss * bact_susceptible_susceptible2
    d/dt(bact_resistant_intermediate1)  <- 2 * plat * k21 * bact_resistant_intermediate2 - k12ri * bact_resistant_intermediate1 - kill_ri * bact_resistant_intermediate1
    d/dt(bact_resistant_intermediate2)  <- -k21 * bact_resistant_intermediate2 + k12ri * bact_resistant_intermediate1 - kill_ri * bact_resistant_intermediate2
    d/dt(bact_intermediate_resistant1)  <- 2 * plat * k21 * bact_intermediate_resistant2 - k12ir * bact_intermediate_resistant1 - kill_ir * bact_intermediate_resistant1
    d/dt(bact_intermediate_resistant2)  <- -k21 * bact_intermediate_resistant2 + k12ir * bact_intermediate_resistant1 - kill_ir * bact_intermediate_resistant2

    # 8. Static antibiotic broth concentrations (mg/L); dosed at t = 0 by user
    d/dt(ctob) <- 0
    d/dt(ccip) <- 0

    # 9. Initial conditions (Section 2.4.4): resistant subpopulations seeded by
    #    mutation frequencies; susceptible subpopulation takes the remainder;
    #    all bacteria initialized in state 1 (state 2 = 0).
    cfu_ri0 <- cfu0 * 10^log10mf_tob
    cfu_ir0 <- cfu0 * 10^log10_mut_ciprofloxacin
    cfu_ss0 <- cfu0 - cfu_ri0 - cfu_ir0

    bact_susceptible_susceptible1(0) <- cfu_ss0
    bact_susceptible_susceptible2(0) <- 0
    bact_resistant_intermediate1(0)  <- cfu_ri0
    bact_resistant_intermediate2(0)  <- 0
    bact_intermediate_resistant1(0)  <- cfu_ir0
    bact_intermediate_resistant2(0)  <- 0

    # 10. Derived subpopulation totals and log10 total viable count observation
    CFUri   <- bact_resistant_intermediate1 + bact_resistant_intermediate2
    CFUir   <- bact_intermediate_resistant1 + bact_intermediate_resistant2
    log_cfu <- log10(max(CFUall, 1))
    log_cfu ~ add(addSd)
  })
}
