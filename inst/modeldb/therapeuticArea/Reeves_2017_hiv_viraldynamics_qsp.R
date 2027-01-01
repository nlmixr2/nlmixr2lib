Reeves_2017_hiv_viraldynamics_qsp <- function() {
  description <- paste(
    "QSP (within-host HIV-1 viral dynamics on antiretroviral therapy).",
    "Complete four-state Reeves 2017 model (Eq. 1): susceptible CD4+ T cells",
    "'target' (S), latently infected cells 'latent' (L), actively/productively",
    "infected cells 'infected' (A) and free virus 'virus' (V). Susceptible",
    "cells are produced at constant rate alpha_s, die at rate delta_s and are",
    "infected by free virus with ART-reduced infectivity beta_eps = beta_inf *",
    "(1 - eps_art); a fraction frac_latency of newly infected cells enters the latent",
    "pool and the remainder become actively infected. Latent cells proliferate",
    "(alpha_l), die (delta_l) and activate to the infected pool (xi); actively",
    "infected cells die quickly (delta_a) and produce virus (pi_prod); virus is",
    "cleared at gamma_clear. ART enters through eps_art (efficacy in [0,1]);",
    "above the critical efficacy eps_c ~ 0.85 the viral set point loses",
    "stability and the reservoir decays slowly at the net latent clearance",
    "rate. Anti-proliferative therapy (eps_ap, fold decrease in latent",
    "proliferation) and latency-reversal therapy (eps_lra, fold increase in",
    "activation) enter the latent equation as in the Fig. 1 schematic and",
    "default to 1 (no therapy). Literature-parameterised simulation model:",
    "no IIV, no residual error.",
    sep = " "
  )
  reference <- paste(
    "Reeves DB, Duke ER, Hughes SM, Prlic M, Hladik F, Schiffer JT.",
    "Anti-proliferative therapy for HIV cure: a compound interest approach.",
    "Sci Rep. 2017;7(1):4011. doi:10.1038/s41598-017-04160-3.",
    "PMCID PMC5479830. Structural model Eq. (1) (Methods 'Latent reservoir",
    "dynamic model'); parameter values from Table 1 and Supplementary",
    "Table S5; critical efficacy eps_c and set-point stability from",
    "Supplementary section 1.2.",
    sep = " "
  )
  vignette <- "Reeves_2017_hiv_cure"

  # Cell concentrations are cells/uL and virus is copies/uL (Methods: "we
  # follow the concentrations [cells/uL] ... and plasma viral load V
  # [copies/uL]"). Time is days. No drug PK is modelled; therapy enters as
  # dimensionless efficacy/potency factors.
  units <- list(
    time = "day",
    dosing = "no dosing (within-host viral-dynamics model; therapy enters as efficacy factors, no drug PK)",
    concentration = "cells/uL (target, latent, infected); virus in copies/uL"
  )

  # target / infected / virus are canonical within-host viral-dynamics
  # compartments (also used by Mainou_2026_shiv_rebound_qsp and
  # Dodds_2021_covid19_viralkinetic). The latent reservoir has no canonical
  # entry for this role.
  paper_specific_compartments <- c("latent")

  paper_specific_parameters <- c("k_latent_infected", "prod_virus", "fold_antiproliferative", "fold_latency_reversal")

  covariateData <- list()

  compartmentData <- list(
    target = list(
      analyte = "susceptible (uninfected) CD4+ T cells",
      units = "cells/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    latent = list(
      analyte = "latently HIV-1 infected CD4+ T cells",
      units = "cells/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "actively (productively) HIV-1 infected CD4+ T cells",
      units = "cells/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "free HIV-1 virions (plasma viral load)",
      units = "copies/uL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 0,
    n_studies = 0,
    disease_state = paste(
      "Simulated chronic HIV-1 infection on suppressive antiretroviral",
      "therapy; the complete model also describes untreated set-point",
      "dynamics (eps_art = 0)"
    ),
    notes = paste(
      "Not fitted to patient data. Viral-dynamics parameters are literature",
      "values assembled by the authors (Table 1 and Supplementary Table S5):",
      "susceptible-cell turnover from Luo/Perelson/Huang; latent-cell",
      "proliferation from Macallan deuterated-glucose turnover; activation",
      "rate from Hill/Luo; net latent clearance (44-month half-life) from",
      "Siliciano quantitative viral outgrowth. ART efficacy eps_art and the",
      "anti-proliferative / latency-reversal potencies are the user-set",
      "intervention levers; defaults give untreated infection with no therapy."
    )
  )

  ini({
    # ---- Susceptible CD4+ T cells (Table 1; Supplementary 2.2) --------------
    kprod_target <- fixed(300); label("Susceptible CD4+ T-cell production rate alpha_S (cells/uL/day)") # Table 1, alpha_S = 300
    kdeath_target <- fixed(0.2); label("Susceptible CD4+ T-cell death rate delta_S (1/day)") # Table 1, delta_S = 0.2

    # ---- Latent cells (Table 1; Supplementary 2.1) -------------------------
    kgrow_latent <- fixed(0.015); label("Latent cell proliferation rate alpha_L (1/day)") # Table 1, alpha_L = 0.015 (central memory)
    kdeath_infected_latent <- fixed(0.0155); label("Latent cell death rate delta_L (1/day)") # Table 1, delta_L = 0.0155 (= alpha_L - xi - theta_L)
    k_latent_infected <- fixed(5.7e-5); label("Latent-to-active activation rate xi (1/day)") # Table 1, xi = 5.7e-5

    # ---- Actively infected cells (Table 1; Supplementary 2.2) --------------
    kgrow_infected <- fixed(0); label("Active cell proliferation rate alpha_A (1/day)") # Table 1, alpha_A = 0
    kdeath_infected <- fixed(1.0); label("Active cell death rate delta_A (1/day)") # Table 1, delta_A = 1.0

    # ---- Infection / virus (Table 1; Supplementary 2.3-2.5) ----------------
    frac_latency <- fixed(1e-4); label("Probability of latency given infection, paper symbol tau (unitless)") # Table 1, tau = 1e-4
    kinfect <- fixed(1e-4); label("HIV infectivity off ART beta_inf (uL/virion/day)") # Table 1, beta = 1e-4
    prod_virus <- fixed(1e3); label("Viral production rate pi (virions/cell/day)") # Table 1, pi = 10^3
    kel_virus <- fixed(23); label("Viral clearance rate gamma (1/day)") # Table 1, gamma = 23

    # ---- Intervention levers (defaults = no therapy) -----------------------
    efficacy_art <- fixed(0); label("ART efficacy eps; 0 = untreated, 1 = perfect (critical value ~0.85) (fraction)") # Methods; eps in [0,1]
    fold_antiproliferative <- fixed(1); label("Anti-proliferative potency; fold decrease in latent proliferation, 1 = no therapy (unitless)") # Fig. 1 / Fig. 2 legend, eps_AP
    fold_latency_reversal <- fixed(1); label("Latency-reversal potency; fold increase in activation, 1 = no therapy (unitless)") # Fig. 1 / Fig. 2 legend, eps_LRA

    # ---- Initial viral inoculum --------------------------------------------
    # The viral-free equilibrium is target(0) = alpha_S/delta_S, latent(0) =
    # infected(0) = 0; a small virus seed starts the infection. The paper does
    # not state an inoculum for the complete model; 1e-3 copies/uL is a
    # modelling convention whose only effect is to shift the absolute onset
    # time of set-point establishment.
    v_init <- fixed(1e-3); label("Initial free-virus inoculum virus(0) (copies/uL)") # modelling convention (see Errata); not from the paper
  })

  model({
    # ART reduces infectivity (Methods: beta_eps = (1 - eps) * beta_inf)
    kinfect_art <- kinfect * (1 - efficacy_art)
    # Therapy mechanisms (Fig. 1 caption): anti-proliferative decreases latent
    # proliferation (alpha_L -> alpha_L / eps_ap); latency reversal increases
    # activation (xi -> xi * eps_lra).
    kgrow_latent_eff <- kgrow_latent / fold_antiproliferative
    k_latent_infected_eff <- k_latent_infected * fold_latency_reversal

    # Viral-free equilibrium as the initial state, seeded with virus
    target(0) <- kprod_target / kdeath_target
    virus(0) <- v_init

    # Equation (1)
    d/dt(target) <- kprod_target - kdeath_target * target - kinfect_art * target * virus
    d/dt(latent) <- kgrow_latent_eff * latent + frac_latency * kinfect_art * target * virus -
      kdeath_infected_latent * latent - k_latent_infected_eff * latent
    d/dt(infected) <- (1 - frac_latency) * kinfect_art * target * virus - kdeath_infected * infected +
      k_latent_infected_eff * latent + kgrow_infected * infected
    d/dt(virus) <- prod_virus * infected - kel_virus * virus

    # Observations
    cd4_total <- target + latent + infected
    latent_pool <- latent
    viral_load <- virus
    log10_viral_load <- log10(virus)
  })
}
