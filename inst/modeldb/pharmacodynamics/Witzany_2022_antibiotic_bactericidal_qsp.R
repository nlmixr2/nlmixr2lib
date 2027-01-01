Witzany_2022_antibiotic_bactericidal_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic pharmacokinetic-pharmacodynamic model of bacterial",
    "resistance, persistence, and hyper-mutation under bactericidal",
    "antibiotic treatment (Witzany 2022). Twelve bacterial state equations",
    "represent eight genotypes: wildtype (N, NR), high-persister (P, PR),",
    "hyper-mutator (M, MR), and combined mutator-persister (U, UR), where",
    "the four antibiotic-susceptible genotypes (N, P, M, U) reversibly",
    "switch between growing and antibiotic-refractory persister states",
    "(Np, Pp, Mp, Up). Resistant mutants (MICR = 10 x MIC) incur a",
    "fractional growth-rate cost (c_res = 0.1), hyper-mutators incur a",
    "growth cost (c_mut = 0.02869152) with 230-fold elevated mutation",
    "rates, and high-persisters have 833.3333-fold higher forward switching",
    "and 1000-fold lower back-switching. Antibiotic concentration in",
    "central decays first-order at kel = 0.1 1/h (in xMIC units) and",
    "drives bactericidal killing through the Regoes 2004 Hill",
    "pharmacodynamic function (psi_min = -5 1/h, hill = 1.5; override to",
    "psi_min = -50 1/h and hill = 5 for antimicrobial peptides). Growth",
    "is limited by carrying capacity bmax = 10^12 CFU with natural death",
    "rate kdeath = 0.01 1/h. Encodes the deterministic ODE system",
    "(Supplementary Text S3, Eqs. S1-S12) corresponding to the authors'",
    "stochastic Gillespie simulations; no clinical data were fitted and",
    "there is no inter-individual variability or residual error.",
    sep = " "
  )
  reference <- paste(
    "Witzany C, Regoes RR, Igler C. Assessing the relative importance of",
    "bacterial resistance, persistence and hyper-mutation for antibiotic",
    "treatment failure. Proc R Soc B. 2022;289(1986):20221300.",
    "doi:10.1098/rspb.2022.1300. PMID: 36350213.",
    "Electronic supplementary material (Text S1-S9, Eqs. S1-S12,",
    "Tables S1-S2): doi:10.6084/m9.figshare.21398034.v1.",
    "Authors' R implementation:",
    "https://github.com/ChrisWitzany/mutator-persister-evolution",
    "(mutator_persister_evolution_main.R, mutator_persister_evolution_relapse.R).",
    sep = " "
  )
  vignette <- "Witzany_2022_antibiotic_resistance_persistence_qsp"

  dosing <- "central"

  units <- list(
    time = "h",
    dosing = "xMIC (relative antibiotic peak concentration Amax)",
    concentration = "xMIC (antibiotic); CFU (bacterial subpopulations)"
  )

  covariateData <- list()

  # Paper-mechanistic bacterial genotype and persister-state compartments
  # corresponding to N, Np, NR, P, Pp, PR, M, Mp, MR, U, Up, UR in
  # Supplementary Table S1 and Text S3 Eqs. S1-S12.
  paper_specific_compartments <- c(
    "bact_wt",
    "bact_wt_persister",
    "bact_wt_res",
    "bact_hp",
    "bact_hp_persister",
    "bact_hp_res",
    "bact_hm",
    "bact_hm_persister",
    "bact_hm_res",
    "bact_mp",
    "bact_mp_persister",
    "bact_mp_res"
  )
  paper_specific_parameters <- c(
    "c_mut",
    "c_res",
    "k_growing_persister",
    "k_persister_growing",
    "sf_k_growing_persister_high_persister",
    "sf_k_persister_growing_high_persister"
  )

  compartmentData <- list(
    central = list(
      analyte = "generic bactericidal antibiotic (A)",
      units = "xMIC",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_wt = list(
      analyte = "wildtype antibiotic-susceptible growing bacteria (N)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_wt_persister = list(
      analyte = "wildtype antibiotic-susceptible non-growing persister bacteria (Np)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_wt_res = list(
      analyte = "resistant wildtype growing bacteria (NR)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_hp = list(
      analyte = "high-persister antibiotic-susceptible growing bacteria (P)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_hp_persister = list(
      analyte = "high-persister antibiotic-susceptible non-growing persister bacteria (Pp)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_hp_res = list(
      analyte = "resistant high-persister growing bacteria (PR)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_hm = list(
      analyte = "hyper-mutator antibiotic-susceptible growing bacteria (M)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_hm_persister = list(
      analyte = "hyper-mutator antibiotic-susceptible non-growing persister bacteria (Mp)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_hm_res = list(
      analyte = "resistant hyper-mutator growing bacteria (MR)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_mp = list(
      analyte = "mutator-persister antibiotic-susceptible growing bacteria (U)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_mp_persister = list(
      analyte = "mutator-persister antibiotic-susceptible non-growing persister bacteria (Up)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_mp_res = list(
      analyte = "resistant mutator-persister growing bacteria (UR)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "bacteria (in silico; parameterized from Pseudomonas aeruginosa and Escherichia coli literature)",
    n_subjects = NA_integer_,
    disease_state = paste(
      "Simulated acute bacterial infection (8-day daily antibiotic treatment)",
      "and post-treatment chronic relapse (up to 10 years), motivated by",
      "Pseudomonas aeruginosa and Escherichia coli infections.",
      sep = " "
    ),
    dose_range = paste(
      "Generic bactericidal antibiotic dosed every 24 h for 8 days",
      "(tmax = 192 h) across peak concentrations Amax = 0 to 50 x MIC;",
      "starting inoculum B0 = 10^9 CFU (wildtype N + Np in switching equilibrium).",
      sep = " "
    ),
    notes = paste(
      "Theoretical simulation model; no patient or experimental time-kill",
      "data were fitted. Parameter values were assembled from published",
      "literature (Supplementary Table S2 and Text S2): switching rates",
      "from Balaban et al. 2004 (E. coli), hyper-mutator growth cost from",
      "Montanari et al. 2007 (P. aeruginosa), hyper-mutator fold rate from",
      "Lee et al. 2012, carrying capacity from Stressmann et al. 2011,",
      "and PK/PD constants from Yu et al. 2018 and Igler et al. 2021.",
      sep = " "
    )
  )

  ini({
    # ---- Pharmacokinetic parameter (Table S2; mutator_persister_evolution_main.R) ----
    lkel <- fixed(log(0.1)); label("Antibiotic elimination rate constant, k (1/h)") # Table S2: k = 0.1 h^-1; main.R: k = 0.1

    # ---- Pharmacodynamic & growth parameters (Table S2; main.R) ----
    mic_s <- fixed(1); label("Relative MIC of antibiotic-susceptible genotypes, MIC (unitless)") # Table S2: MIC = 1 (unit '-'); main.R: MIC = 1
    mic_r <- fixed(10); label("Relative MIC of antibiotic-resistant genotypes, MICR (unitless)") # Table S2: MICR = 10 (unit '-'); main.R: MIC * 10
    lbmax <- fixed(log(1e12)); label("Bacterial carrying capacity, K (CFU)") # Table S2: K = 10^12 CFU; main.R: K = 10^12
    rbase_bacteria_wildtype <- fixed(1e9); label("Initial total wildtype bacterial population, B0 (CFU)") # Main text p. 3: 1 x 10^9 CFU; main.R: B0 = 10^9
    kgrow_net_max <- fixed(1); label("Maximal net bacterial growth rate without antibiotic, psi_max (1/h)") # Table S2: psi_max = 1 h^-1; main.R: kgrow_net_max = 1
    kgrow_net_min <- fixed(-5); label("Minimal net bacterial growth rate at saturating bactericidal antibiotic, psi_min (1/h)") # Table S2: psi_min = -5 h^-1 (bactericidal AB; -50 for AMP); main.R: kgrow_net_min = -5
    hill <- fixed(1.5); label("Hill steepness parameter of antibiotic dose-response curve, kappa (unitless)") # Table S2: kappa = 1.5 (AB; 5 for AMP); main.R: kappa = 1.5
    c_res <- fixed(0.1); label("Fractional growth-rate cost of antibiotic resistance, cR (fraction)") # Table S2: cR = 0.1; main.R: c_R = 0.1
    c_mut <- fixed(0.02869152); label("Fractional growth-rate cost of hyper-mutation, cM (fraction)") # main.R: c_M = 0.02869152 (Table S2 rounded to 0.029; Text S2)
    kdeath <- fixed(0.01); label("Natural background death rate of growing bacterial cells, d (1/h)") # Table S2: d = 0.01 h^-1; main.R: d = 0.01

    # ---- Mutation parameters (Table S2; main.R) ----
    f_mutation_res <- fixed(1e-6); label("Mutation rate from susceptible to resistant per division, muR (unitless)") # Table S2: muR = 10^-6; main.R: p_R = 1e-6
    f_mutation_hp <- fixed(1e-5); label("Mutation rate to high-persistence per division, muP (unitless)") # Table S2: muP = 10 * muR = 10^-5; main.R: p_P = 1e-5
    f_mutation_hm <- fixed(1e-5); label("Mutation rate to hyper-mutation per division, muM (unitless)") # Table S2: muM = 10 * muR = 10^-5; main.R: p_M = 1e-5
    h_mut <- fixed(230); label("Fold mutation-rate increase for hyper-mutators, h_mu (unitless)") # Table S2: h_mu = 230; main.R: h_p = 230

    # ---- Persistence switching parameters (Table S2; main.R) ----
    k_growing_persister <- fixed(1.2e-6); label("Forward switching rate into persister state for N and M, sF (1/h)") # Table S2: sF = 1.2 x 10^-6 h^-1; main.R: s_F = 1.2e-6
    k_persister_growing <- fixed(0.1); label("Back-switching rate from persister to growing state for N and M, sB (1/h)") # Table S2: sB = 0.1 h^-1; main.R: s_B = 0.1
    sf_k_growing_persister_high_persister <- fixed(833.3333); label("Fold increase in forward switching rate for high-persisters, hF (unitless)") # main.R: h_F = 833.3333 (Table S2 rounded to 833.3)
    sf_k_persister_growing_high_persister <- fixed(1e-3); label("Fold decrease in back-switching rate for high-persisters, hB (unitless)") # Table S2: hB = 10^-3; main.R: h_B = 1e-3
  })

  model({
    kel <- exp(lkel)
    bmax <- exp(lbmax)

    # Derived maximal growth rates with multiplicative mutational costs (Main text p. 3; Text S3)
    psi_max_r <- kgrow_net_max * (1 - c_res)
    psi_max_m <- kgrow_net_max * (1 - c_mut)
    psi_max_mr <- kgrow_net_max * (1 - c_res) * (1 - c_mut)

    # Derived hyper-mutator mutation rates and high-persister switching rates
    mu_hm_res <- h_mut * f_mutation_res
    mu_hm_hp <- h_mut * f_mutation_hp
    s_f_hp <- sf_k_growing_persister_high_persister * k_growing_persister
    s_b_hp <- sf_k_persister_growing_high_persister * k_persister_growing

    # Equilibrium initial wildtype growing (N) and persister (Np) subpopulations
    # per calculate_y() in mutator_persister_evolution_main.R (yields Np(0) ~= 571 CFU
    # for B0 = 10^9 CFU, matching Main text p. 5 '~5 x 10^2 CFU'; see vignette notes).
    lambda_init <- kgrow_net_max - k_growing_persister - k_persister_growing + sqrt((-kgrow_net_max + k_growing_persister + k_persister_growing)^2 + 4 * kgrow_net_max * k_persister_growing)
    v_ratio <- (lambda_init + k_persister_growing) / k_growing_persister
    np0 <- rbase_bacteria_wildtype / (1 + v_ratio)
    n0 <- rbase_bacteria_wildtype - np0

    bact_wt(0) <- n0
    bact_wt_persister(0) <- np0

    # Antibiotic pharmacokinetics (Eq. 2.1; first-order decay from periodic bolus dosing)
    d/dt(central) <- -kel * central
    Cc <- central

    # Non-negative concentration guard for non-integer Hill exponent during washout/relapse
    cc_pos <- max(Cc, 0)
    a_s_pow <- (cc_pos / mic_s)^hill
    a_r_pow <- (cc_pos / mic_r)^hill

    # Regoes 2004 bactericidal pharmacodynamic kill rates (Eq. 2.3; Text S3 & S6)
    e_n <- (kgrow_net_max - kgrow_net_min) * a_s_pow / (a_s_pow - kgrow_net_min / kgrow_net_max)
    e_r <- (psi_max_r - kgrow_net_min) * a_r_pow / (a_r_pow - kgrow_net_min / psi_max_r)
    e_m <- (psi_max_m - kgrow_net_min) * a_s_pow / (a_s_pow - kgrow_net_min / psi_max_m)
    e_mr <- (psi_max_mr - kgrow_net_min) * a_r_pow / (a_r_pow - kgrow_net_min / psi_max_mr)

    # Total bacterial population and carrying-capacity fraction (Text S3; main.R total = sum(y[1:12]))
    cfu_total <- bact_wt + bact_wt_persister + bact_wt_res +
      bact_hp + bact_hp_persister + bact_hp_res +
      bact_hm + bact_hm_persister + bact_hm_res +
      bact_mp + bact_mp_persister + bact_mp_res
    cap_frac <- cfu_total / bmax

    # Wildtype susceptible growing (N, Eq. S1) and persister (Np, Eq. S2)
    d/dt(bact_wt) <- (kgrow_net_max * (1 - f_mutation_res - f_mutation_hm - f_mutation_hp) - kdeath - e_n -
      (1 - f_mutation_res - f_mutation_hm - f_mutation_hp) * kgrow_net_max * cap_frac) * bact_wt -
      k_growing_persister * bact_wt + k_persister_growing * bact_wt_persister
    d/dt(bact_wt_persister) <- k_growing_persister * bact_wt - k_persister_growing * bact_wt_persister

    # Resistant wildtype (NR, Eq. S3)
    d/dt(bact_wt_res) <- f_mutation_res * kgrow_net_max * bact_wt +
      (psi_max_r - kdeath - e_r - psi_max_r * cap_frac) * bact_wt_res

    # High-persister susceptible growing (P, Eq. S4) and persister (Pp, Eq. S5)
    d/dt(bact_hp) <- f_mutation_hp * kgrow_net_max * bact_wt +
      (kgrow_net_max * (1 - f_mutation_res - f_mutation_hm) - kdeath - e_n -
      (1 - f_mutation_res - f_mutation_hm) * kgrow_net_max * cap_frac) * bact_hp -
      s_f_hp * bact_hp + s_b_hp * bact_hp_persister
    d/dt(bact_hp_persister) <- s_f_hp * bact_hp - s_b_hp * bact_hp_persister

    # Resistant high-persister (PR, Eq. S6)
    d/dt(bact_hp_res) <- f_mutation_res * kgrow_net_max * bact_hp +
      (psi_max_r - kdeath - e_r - psi_max_r * cap_frac) * bact_hp_res

    # Hyper-mutator susceptible growing (M, Eq. S7) and persister (Mp, Eq. S8)
    d/dt(bact_hm) <- f_mutation_hm * kgrow_net_max * bact_wt +
      (psi_max_m * (1 - mu_hm_res - mu_hm_hp) - kdeath - e_m -
      (1 - mu_hm_res - mu_hm_hp) * psi_max_m * cap_frac) * bact_hm -
      k_growing_persister * bact_hm + k_persister_growing * bact_hm_persister
    d/dt(bact_hm_persister) <- k_growing_persister * bact_hm - k_persister_growing * bact_hm_persister

    # Resistant hyper-mutator (MR, Eq. S9)
    d/dt(bact_hm_res) <- mu_hm_res * psi_max_m * bact_hm +
      (psi_max_mr - kdeath - e_mr - psi_max_mr * cap_frac) * bact_hm_res

    # Mutator-persister susceptible growing (U, Eq. S10) and persister (Up, Eq. S11)
    d/dt(bact_mp) <- mu_hm_hp * psi_max_m * bact_hm + f_mutation_hm * kgrow_net_max * bact_hp +
      (psi_max_m * (1 - mu_hm_res) - kdeath - e_m -
      (1 - mu_hm_res) * psi_max_m * cap_frac) * bact_mp -
      s_f_hp * bact_mp + s_b_hp * bact_mp_persister
    d/dt(bact_mp_persister) <- s_f_hp * bact_mp - s_b_hp * bact_mp_persister

    # Resistant mutator-persister (UR, Eq. S12)
    d/dt(bact_mp_res) <- mu_hm_res * psi_max_m * bact_mp +
      (psi_max_mr - kdeath - e_mr - psi_max_mr * cap_frac) * bact_mp_res

    # Summary observables by genotype and phenotype (CFU)
    cfu_wt <- bact_wt + bact_wt_persister
    cfu_hp <- bact_hp + bact_hp_persister
    cfu_hm <- bact_hm + bact_hm_persister
    cfu_mp <- bact_mp + bact_mp_persister
    cfu_res_total <- bact_wt_res + bact_hp_res + bact_hm_res + bact_mp_res
    cfu_persister_total <- bact_wt_persister + bact_hp_persister + bact_hm_persister + bact_mp_persister
  })
}
