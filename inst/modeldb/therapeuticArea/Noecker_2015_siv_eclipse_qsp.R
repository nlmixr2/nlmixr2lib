Noecker_2015_siv_eclipse_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (rhesus macaque, Macaca mulatta; also applicable to",
    "early human HIV-1). Extended standard within-host viral-dynamics ODE",
    "model of early SIV/HIV infection with an explicit cellular eclipse phase",
    "(Noecker 2015, Equations 1-3, Figure 1, Table 1). Three linear ODE",
    "states during the early exponential-growth phase (uninfected target",
    "CD4 T cells T held constant): eclipse-phase infected cells 'eclipse'",
    "(I_E, cells) that do not yet produce virus and die at rate delta_IE or",
    "transition to productive infection at rate m; virus-producing cells",
    "'infected' (I, cells) that die at rate delta_I and release infectious",
    "virions at rate N * delta_I; and cell-free infectious virions 'virus'",
    "(V, virions) removed by intrinsic clearance c or target-cell infection",
    "beta*T. Default parameter values are Table 1's central Intermediate",
    "virus-production mode (m = 1.5 /day, delta_I = 1.313 /day, relative",
    "eclipse duration T_m = 0.40, observed growth rate r_o = 1.445 /day,",
    "R0 = 6.50); overriding lktr_eclipse and ldelta reproduces Table 1's",
    "Continuous/budding (m = 5.0 /day, delta_I = 0.583 /day, T_m = 0.10) and",
    "Burst (m = 0.7 /day, delta_I = 5.06 /day, T_m = 0.81) modes. Also",
    "computes exact analytical T_m (Eq. 4), basic reproductive number R0",
    "(Eq. 5), single-virion stochastic extinction probability q (Eq. 12 /",
    "Eq. S13), and single-hit infection establishment probability",
    "pinf_singlehit = 1 - q^V0 (Eq. 13). Deterministic forward-simulation",
    "model (all parameters literature-constrained; no IIV and no residual",
    "error). Companion fitted SIV dose-infection-probability models:",
    "Noecker_2015_siv_infection_powerlaw,",
    "Noecker_2015_siv_infection_competition, and",
    "Noecker_2015_siv_infection_gamma.",
    sep = " "
  )
  reference <- paste(
    "Noecker C, Schaefer K, Zaccheo K, Yang Y, Day J, Ganusov VV (2015).",
    "Simple Mathematical Models Do Not Accurately Predict Early SIV Dynamics.",
    "Viruses 7(3):1189-1217. doi:10.3390/v7031189. PMID: 25781919.",
    "PMCID: PMC4379566.",
    "ODEs from Section 2.1.1 Equations (1)-(3) and Figure 1; analytical",
    "expressions from Sections 2.1.2-2.1.4 Equations (4), (5), (12), (13)",
    "and Supplement Equations (S13)-(S14); simulation parameters from Table 1.",
    sep = " "
  )
  vignette <- "Noecker_2015_siv_early_dynamics"

  # Eclipse-phase infected cells ('eclipse') follow the paper-specific
  # compartment convention used by Agyeman_2022_covid19_tcle_gastine,
  # Deng_2025_mpxv_ir_macaque_qsp, and Dodds_2021_covid19_viralkinetic.
  # 'infected' and 'virus' are canonical registered compartments.
  paper_specific_compartments <- c("eclipse")

  # Paper-mechanistic parameters specific to this linear early-infection
  # eclipse-phase formulation: composite first-order infection rate beta*T
  # (1/day; distinct from second-order beta_t), infectious virion burst size
  # N, eclipse-phase cell death rate delta_IE, and initial cell counts IE(0)
  # and I(0).
  paper_specific_parameters <- c("eclipse0", "infected0", "lburst_size", "lk_virus_eclipse")

  units <- list(
    time = "day",
    dosing = "no dosing (simulation-only early viral-dynamics QSP model; inoculum enters via initial condition virus0, eclipse0, or infected0)",
    concentration = "virions (total infectious cell-free virus V) and cells (eclipse-phase cells I_E and virus-producing cells I); also log10_viral_load in log10(virions)"
  )

  covariateData <- list()

  compartmentData <- list(
    eclipse = list(
      analyte = "SIV/HIV-infected cells in the non-productive cellular eclipse phase (I_E)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively SIV/HIV-infected, virus-producing cells (I)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "cell-free infectious SIV/HIV virions (V)",
      units = "virions",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "rhesus macaque (Macaca mulatta)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "5-7 kg (approximate rhesus macaque body weight cited in Section 3 Discussion for extracellular fluid volume estimate)",
    disease_state = "Early acute intrarectal SIVmac251 infection (pre-detection mucosal replication and exponential growth phase; also applicable to early HIV-1 infection)",
    dose_range = "Initial infectious inoculum V0 = 1 virion (default, corresponding to lowest 10^6 viral-particle challenge dose with a single transmitted/founder virus in Liu et al. 2010); explored across 1 to 1000 infectious virions",
    notes = paste(
      "Forward-simulation QSP model; parameters in Table 1 are constrained",
      "from literature ranges rather than directly fitted to individual",
      "longitudinal trajectories (virion clearance c >= 20 /day; asymptotic",
      "HAART viral decay min(m + delta_IE, delta_I) in 0.5-1.5 /day; net",
      "exponential viral expansion rate r = 1.5 /day from Liu et al. 2010",
      "and Ribeiro et al. 2010). Model predictions are evaluated against the",
      "intrarectal SIVmac251 challenge experiments in rhesus macaques of",
      "Liu et al. (2010) (4 challenge doses from 10^6 to 10^9 viral",
      "particles; average detection time 8.5 days at 10^6 and ~6 days at",
      "10^7-10^9 viral particles).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Noecker 2015 Table 1: Intermediate virus-production mode (central
    # parameter set used across Figures 2, 3, 4, 6, S2, S3, S4, and S12).
    # All values are held constant (literature-constrained for r = 1.5 /day).
    # To reproduce the other Table 1 modes, override lktr_eclipse and ldelta:
    #   Continuous (budding): lktr_eclipse = log(5.0), ldelta = log(0.583)
    #   Burst:                lktr_eclipse = log(0.7), ldelta = log(5.06)
    # =====================================================================
    lkdeath_eclipse <- fixed(log(0.5))
    label("Death rate of cells in the eclipse phase delta_IE (1/day)") # Table 1, row 'delta_IE, day^-1' = 0.5 (all 3 modes)
    lktr_eclipse <- fixed(log(1.5))
    label("Eclipse phase transition rate m, intermediate mode (1/day)") # Table 1, row 'm, day^-1', col 'Intermediate' = 1.5 (Continuous = 5.0, Burst = 0.7)
    lkdeath_infected <- fixed(log(1.313))
    label("Death rate of virus-producing cells delta_I, intermediate mode (1/day)") # Table 1, row 'delta_I, day^-1', col 'Intermediate' = 1.313 (Continuous = 0.583, Burst = 5.06)
    lkel_virus <- fixed(log(20))
    label("Cell-free infectious virion clearance rate c (1/day)") # Table 1, row 'c, day^-1' = 20 (all 3 modes)
    lburst_size <- fixed(log(10))
    label("Average infectious virion burst size per infected cell lifetime N (virions/cell)") # Table 1, row 'N' = 10 (all 3 modes)
    lk_virus_eclipse <- fixed(log(20))
    label("Composite first-order rate of target-cell infection beta*T (1/day)") # Table 1, row 'beta*T, day^-1' = 20 (all 3 modes)

    # Initial conditions (Section 2.2.1 and Figure 2: infection initiated
    # with V0 = 1 infectious virion and zero infected cells).
    virus0 <- fixed(1)
    label("Initial number of cell-free infectious virions V0 (virions)") # Section 2.2.1 and Figure 2 caption: V0 = 1
    eclipse0 <- fixed(0)
    label("Initial number of infected cells in the eclipse phase IE(0) (cells)") # Section 2.2.1 and Figure 2: IE(0) = 0
    infected0 <- fixed(0)
    label("Initial number of virus-producing cells I(0) (cells)") # Section 2.2.1 and Figure 2: I(0) = 0
  })

  model({
    # 1. Back-transform rate constants and burst size
    kdeath_eclipse <- exp(lkdeath_eclipse)
    ktr_eclipse <- exp(lktr_eclipse)
    kdeath_infected <- exp(lkdeath_infected)
    kel_virus <- exp(lkel_virus)
    burst_size <- exp(lburst_size)
    k_virus_eclipse <- exp(lk_virus_eclipse)

    # 2. ODE system -- Equations (1)-(3) of Noecker 2015 Section 2.1.1
    #    dI_E/dt = beta*T*V - (m + delta_IE)*I_E
    #    dI/dt   = m*I_E - delta_I*I
    #    dV/dt   = delta_I*N*I - (beta*T + c)*V
    d/dt(eclipse) <- k_virus_eclipse * virus - (ktr_eclipse + kdeath_eclipse) * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - kdeath_infected * infected
    d/dt(virus) <- kdeath_infected * burst_size * infected - (k_virus_eclipse + kel_virus) * virus

    # 3. Initial conditions
    eclipse(0) <- eclipse0
    infected(0) <- infected0
    virus(0) <- virus0

    # 4. Analytical derived quantities and observables
    # Relative duration of the cellular eclipse phase T_m (Equation 4)
    tm_eclipse <- kdeath_infected / (ktr_eclipse + kdeath_infected + kdeath_eclipse)

    # Basic reproductive number R0 (Equation 5 / Supplement Equation S14)
    r0 <- (k_virus_eclipse / kel_virus) *
      (ktr_eclipse * burst_size / (ktr_eclipse + kdeath_eclipse) - 1)

    # Probability of extinction q starting from 1 infectious virion
    # (Equation 12 / Supplement Equation S13; equals 1 when R0 <= 1)
    q_raw <- kel_virus / (kel_virus + k_virus_eclipse) +
      1 / burst_size +
      (k_virus_eclipse / (kel_virus + k_virus_eclipse)) *
      (kdeath_eclipse / (ktr_eclipse + kdeath_eclipse))
    q_extinct <- min(1, q_raw)

    # Single-hit probability of established infection given V0 virions (Eq. 13)
    pinf_singlehit <- 1 - q_extinct^virus0

    # Log10 infectious virion count (1e-30 floor guards against non-positive undershoot)
    log10_viral_load <- log10(max(virus, 1e-30))
  })
}
