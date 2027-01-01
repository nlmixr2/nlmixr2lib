Witzany_2022_antibiotic_bacteriostatic_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic pharmacokinetic-pharmacodynamic model of bacterial",
    "resistance, persistence, and hyper-mutation under bacteriostatic",
    "antibiotic treatment with host immune clearance (Witzany 2022). Shares",
    "the 12-state, 8-genotype bacterial network of the bactericidal model",
    "(Witzany_2022_antibiotic_bactericidal_qsp), but the antibiotic reduces",
    "the replication rate (and therefore growth-coupled mutation rates)",
    "rather than adding a direct kill term (psi_min = -0.01 1/h, hill = 1.5),",
    "and growing subpopulations experience first-order immune clearance at",
    "rate k_immune = 0.1 1/h while non-growing persister states remain",
    "refractory to both antibiotic and immune clearance (Supplementary",
    "Text S4, Table S2, Figure S6, and rate_function_bacteriostatic in",
    "mutator_persister_evolution_main.R). Theoretical deterministic ODE",
    "formulation; no clinical data were fitted and there is no",
    "inter-individual variability or residual error.",
    sep = " "
  )
  reference <- paste(
    "Witzany C, Regoes RR, Igler C. Assessing the relative importance of",
    "bacterial resistance, persistence and hyper-mutation for antibiotic",
    "treatment failure. Proc R Soc B. 2022;289(1986):20221300.",
    "doi:10.1098/rspb.2022.1300. PMID: 36350213.",
    "Electronic supplementary material (Text S4, Tables S1-S2, Figure S6):",
    "doi:10.6084/m9.figshare.21398034.v1.",
    "Authors' R implementation:",
    "https://github.com/ChrisWitzany/mutator-persister-evolution",
    "(mutator_persister_evolution_main.R, rate_function_bacteriostatic).",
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
  # Supplementary Table S1 and Text S4.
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
    "k_immune",
    "k_persister_growing",
    "sf_k_growing_persister_high_persister",
    "sf_k_persister_growing_high_persister"
  )

  compartmentData <- list(
    central = list(
      analyte = "generic bacteriostatic antibiotic (A)",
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
      "Simulated acute bacterial infection under bacteriostatic antibiotic",
      "treatment (12 days, tmax = 288 h) with host immune clearance of",
      "non-persister cells (Supplementary Text S4, Figure S6).",
      sep = " "
    ),
    dose_range = paste(
      "Generic bacteriostatic antibiotic dosed every 24 h for 12 days",
      "(tmax = 288 h) across peak concentrations Amax = 0 to 50 x MIC;",
      "starting inoculum B0 = 10^9 CFU (wildtype N + Np in switching equilibrium).",
      sep = " "
    ),
    notes = paste(
      "Theoretical simulation model; no patient or experimental time-kill",
      "data were fitted. Parameter values come from Supplementary Table S2,",
      "Text S2, Text S4, and mutator_persister_evolution_main.R, with",
      "immune clearance beta = 0.1 1/h from Roach et al. 2017.",
      sep = " "
    )
  )

  ini({
    # ---- Pharmacokinetic parameter (Table S2; mutator_persister_evolution_main.R) ----
    lkel <- fixed(log(0.1)); label("Antibiotic elimination rate constant, k (1/h)") # Table S2: k = 0.1 h^-1; main.R: k = 0.1

    # ---- Pharmacodynamic, growth, and immune-clearance parameters (Table S2; Text S4; main.R) ----
    mic_s <- fixed(1); label("Relative MIC of antibiotic-susceptible genotypes, MIC (unitless)") # Table S2: MIC = 1 (unit '-'); main.R: MIC = 1
    mic_r <- fixed(10); label("Relative MIC of antibiotic-resistant genotypes, MICR (unitless)") # Table S2: MICR = 10 (unit '-'); main.R: MIC * 10
    lbmax <- fixed(log(1e12)); label("Bacterial carrying capacity, K (CFU)") # Table S2: K = 10^12 CFU; main.R: K = 10^12
    rbase_bacteria_wildtype <- fixed(1e9); label("Initial total wildtype bacterial population, B0 (CFU)") # Main text p. 3: 1 x 10^9 CFU; main.R: B0 = 10^9
    kgrow_net_max <- fixed(1); label("Maximal bacterial replication rate without antibiotic, psi_max (1/h)") # Table S2: psi_max = 1 h^-1; main.R: kgrow_net_max = 1
    kgrow_net_min <- fixed(-0.01); label("Minimal net bacterial growth rate at saturating bacteriostatic antibiotic, psi_min (1/h)") # Table S2: psi_min = -0.01 h^-1 (bacteriostatic AB); main.R: kgrow_net_min = -0.01
    hill <- fixed(1.5); label("Hill steepness parameter of antibiotic dose-response curve, kappa (unitless)") # Table S2: kappa = 1.5; main.R: kappa = 1.5
    c_res <- fixed(0.1); label("Fractional growth-rate cost of antibiotic resistance, cR (fraction)") # Table S2: cR = 0.1; main.R: c_R = 0.1
    c_mut <- fixed(0.02869152); label("Fractional growth-rate cost of hyper-mutation, cM (fraction)") # main.R: c_M = 0.02869152 (Table S2 rounded to 0.029; Text S2)
    kdeath <- fixed(0.01); label("Natural background death rate of growing bacterial cells, d (1/h)") # Table S2: d = 0.01 h^-1; main.R: d = 0.01
    k_immune <- fixed(0.1); label("Immune-system clearance rate of growing bacterial cells, beta (1/h)") # Table S2: beta = 0.1 h^-1 (Roach et al. 2017); main.R: beta = 0.1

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

    # Derived maximal growth rates with multiplicative mutational costs (Main text p. 3; Text S4)
    psi_max_r <- kgrow_net_max * (1 - c_res)
    psi_max_m <- kgrow_net_max * (1 - c_mut)
    psi_max_mr <- kgrow_net_max * (1 - c_res) * (1 - c_mut)

    # Derived hyper-mutator mutation rates and high-persister switching rates
    mu_hm_res <- h_mut * f_mutation_res
    mu_hm_hp <- h_mut * f_mutation_hp
    s_f_hp <- sf_k_growing_persister_high_persister * k_growing_persister
    s_b_hp <- sf_k_persister_growing_high_persister * k_persister_growing

    # Equilibrium initial wildtype growing (N) and persister (Np) subpopulations
    # per calculate_y() in mutator_persister_evolution_main.R
    lambda_init <- kgrow_net_max - k_growing_persister - k_persister_growing + sqrt((-kgrow_net_max + k_growing_persister + k_persister_growing)^2 + 4 * kgrow_net_max * k_persister_growing)
    v_ratio <- (lambda_init + k_persister_growing) / k_growing_persister
    np0 <- rbase_bacteria_wildtype / (1 + v_ratio)
    n0 <- rbase_bacteria_wildtype - np0

    bact_wt(0) <- n0
    bact_wt_persister(0) <- np0

    # Antibiotic pharmacokinetics (Eq. 2.1; first-order decay from periodic bolus dosing)
    d/dt(central) <- -kel * central
    Cc <- central

    # Non-negative concentration guard for non-integer Hill exponent during washout
    cc_pos <- max(Cc, 0)
    a_s_pow <- (cc_pos / mic_s)^hill
    a_r_pow <- (cc_pos / mic_r)^hill

    # Bacteriostatic pharmacodynamic growth-inhibition terms (Text S4; rate_function_bacteriostatic)
    # Net drug-free growth rate (psi_max_x - kdeath) ensures growth arrests at 0 as A -> Inf when psi_min = -kdeath.
    g_n_net <- kgrow_net_max - kdeath
    g_r_net <- psi_max_r - kdeath
    g_m_net <- psi_max_m - kdeath
    g_mr_net <- psi_max_mr - kdeath

    e_n <- (g_n_net - kgrow_net_min) * a_s_pow / (a_s_pow - kgrow_net_min / g_n_net)
    e_r <- (g_r_net - kgrow_net_min) * a_r_pow / (a_r_pow - kgrow_net_min / g_r_net)
    e_m <- (g_m_net - kgrow_net_min) * a_s_pow / (a_s_pow - kgrow_net_min / g_m_net)
    e_mr <- (g_mr_net - kgrow_net_min) * a_r_pow / (a_r_pow - kgrow_net_min / g_mr_net)

    # Effective replication rates under bacteriostatic inhibition (clamped >= 0)
    grow_n <- max(kgrow_net_max - e_n, 0)
    grow_r <- max(psi_max_r - e_r, 0)
    grow_m <- max(psi_max_m - e_m, 0)
    grow_mr <- max(psi_max_mr - e_mr, 0)

    # Total bacterial population and carrying-capacity fraction
    cfu_total <- bact_wt + bact_wt_persister + bact_wt_res +
      bact_hp + bact_hp_persister + bact_hp_res +
      bact_hm + bact_hm_persister + bact_hm_res +
      bact_mp + bact_mp_persister + bact_mp_res
    cap_frac <- cfu_total / bmax

    # Wildtype susceptible growing (N) and persister (Np)
    d/dt(bact_wt) <- (grow_n * (1 - f_mutation_res - f_mutation_hm - f_mutation_hp) - kdeath - k_immune -
      (1 - f_mutation_res - f_mutation_hm - f_mutation_hp) * grow_n * cap_frac) * bact_wt -
      k_growing_persister * bact_wt + k_persister_growing * bact_wt_persister
    d/dt(bact_wt_persister) <- k_growing_persister * bact_wt - k_persister_growing * bact_wt_persister

    # Resistant wildtype (NR)
    d/dt(bact_wt_res) <- f_mutation_res * grow_n * bact_wt +
      (grow_r - kdeath - k_immune - grow_r * cap_frac) * bact_wt_res

    # High-persister susceptible growing (P) and persister (Pp)
    d/dt(bact_hp) <- f_mutation_hp * grow_n * bact_wt +
      (grow_n * (1 - f_mutation_res - f_mutation_hm) - kdeath - k_immune -
      (1 - f_mutation_res - f_mutation_hm) * grow_n * cap_frac) * bact_hp -
      s_f_hp * bact_hp + s_b_hp * bact_hp_persister
    d/dt(bact_hp_persister) <- s_f_hp * bact_hp - s_b_hp * bact_hp_persister

    # Resistant high-persister (PR)
    d/dt(bact_hp_res) <- f_mutation_res * grow_n * bact_hp +
      (grow_r - kdeath - k_immune - grow_r * cap_frac) * bact_hp_res

    # Hyper-mutator susceptible growing (M) and persister (Mp)
    d/dt(bact_hm) <- f_mutation_hm * grow_n * bact_wt +
      (grow_m * (1 - mu_hm_res - mu_hm_hp) - kdeath - k_immune -
      (1 - mu_hm_res - mu_hm_hp) * grow_m * cap_frac) * bact_hm -
      k_growing_persister * bact_hm + k_persister_growing * bact_hm_persister
    d/dt(bact_hm_persister) <- k_growing_persister * bact_hm - k_persister_growing * bact_hm_persister

    # Resistant hyper-mutator (MR)
    d/dt(bact_hm_res) <- mu_hm_res * grow_m * bact_hm +
      (grow_mr - kdeath - k_immune - grow_mr * cap_frac) * bact_hm_res

    # Mutator-persister susceptible growing (U) and persister (Up)
    d/dt(bact_mp) <- mu_hm_hp * grow_m * bact_hm + f_mutation_hm * grow_n * bact_hp +
      (grow_m * (1 - mu_hm_res) - kdeath - k_immune -
      (1 - mu_hm_res) * grow_m * cap_frac) * bact_mp -
      s_f_hp * bact_mp + s_b_hp * bact_mp_persister
    d/dt(bact_mp_persister) <- s_f_hp * bact_mp - s_b_hp * bact_mp_persister

    # Resistant mutator-persister (UR)
    d/dt(bact_mp_res) <- mu_hm_res * grow_m * bact_mp +
      (grow_mr - kdeath - k_immune - grow_mr * cap_frac) * bact_mp_res

    # Summary observables by genotype and phenotype (CFU)
    cfu_wt <- bact_wt + bact_wt_persister
    cfu_hp <- bact_hp + bact_hp_persister
    cfu_hm <- bact_hm + bact_hm_persister
    cfu_mp <- bact_mp + bact_mp_persister
    cfu_res_total <- bact_wt_res + bact_hp_res + bact_hm_res + bact_mp_res
    cfu_persister_total <- bact_wt_persister + bact_hp_persister + bact_hm_persister + bact_mp_persister
  })
}
