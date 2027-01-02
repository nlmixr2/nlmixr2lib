Reeves_2020_vrc01_qsp <- function() {
  description <- paste(
    "QSP (within-host HIV-1 primary-infection viral dynamics with VRC01",
    "broadly-neutralizing-antibody PK/PD), from the AMP-trial modeling",
    "framework. Deterministic seven-state model (Eq. 5): susceptible CD4+ T",
    "cells 'susceptible' (S) are produced at rate kprod_target and die at",
    "kdeath_target. Free virus infects them with rate kinfect; each new",
    "infection is partitioned by the productive probability frac_productive",
    "and the latency probability frac_latency into four infected pools -",
    "'active_prod' (producing virus), 'active_unprod', 'latent_prod' and",
    "'latent_unprod'. Active cells die at kdeath_infected and are killed by an",
    "adaptive-immune effector pool 'immune' (E) at kkill_infected; latent cells",
    "clear slowly at kdeath_latent. Effectors are produced at kprod_immune,",
    "recruited by infected cells with rate krecruit_immune and saturation",
    "e50_immune, and lost at kdeath_immune. 'active_prod' produces 'virus' at",
    "prod_virus; virus is cleared at kel_virus. VRC01 serum concentration Cc",
    "follows a bi-exponential (Eq. 6, amplitudes y1_vrc01 + y2_vrc01, rates",
    "kdist_vrc01 and kel_vrc01) and neutralizes a fraction neut_frac (Hill",
    "form, ic50 and hill; Eq. 11) of virus, so only the unneutralized fraction",
    "infects cells. Defaults give a 10 mg/kg VRC01 infusion at t = 0; set",
    "y1_vrc01 = y2_vrc01 = 0 for natural (placebo) infection. Also exposes the",
    "analytical time-varying reproductive number r0_t (Eq. 17-18).",
    "Literature-parameterised simulation model: no IIV, no residual error.",
    sep = " "
  )
  reference <- paste(
    "Reeves DB, Huang Y, Duke ER, Mayer BT, Cardozo-Ojeda EF, Boshier FAT,",
    "Roychoudhury P, Mullins JI, Hladik F, Schiffer JT.",
    "Mathematical modeling to reveal breakthrough mechanisms in the HIV",
    "Antibody Mediated Prevention (AMP) trials.",
    "PLoS Comput Biol. 2020;16(2):e1007626.",
    "doi:10.1371/journal.pcbi.1007626. PMCID PMC7055956.",
    "Structural model Eq. 5 (Methods); neutralization Eq. 11; VRC01 PK Eq. 6;",
    "analytical reproductive number Eq. 17-18. Fixed constants from Table 2;",
    "the six estimated viral-dynamics medians are the n = 30 RV217 fit in the",
    "authors' code deposit (https://github.com/dbrvs/AMP-mechanisms,",
    "code/fittingODE.ipynb cell 9); VRC01 PK and PD medians from",
    "code/data/PK10.csv, PK30.csv and PDall.csv. See the vignette Errata.",
    sep = " "
  )
  vignette <- "Reeves_2020_vrc01_amp"

  # Cell concentrations are cells/uL, virus is copies/uL (viral load in
  # copies/mL is 1000 * virus; Methods fitting code VL = log10(V * 1e3)).
  # VRC01 serum concentration Cc is ug/mL. Time is days. VRC01 PK is an
  # algebraic bi-exponential in time, not a dosed compartment.
  units <- list(
    time = "day",
    dosing = paste(
      "no event-table dosing; VRC01 enters as a bi-exponential serum",
      "concentration in time (y1_vrc01/y2_vrc01 set the infused level), and",
      "infection is seeded from the v_init virus inoculum"
    ),
    concentration = "cells/uL (cell states); virus in copies/uL; VRC01 Cc in ug/mL"
  )

  # susceptible / virus are canonical within-host viral-dynamics compartments.
  # The four infected pools (active/latent x productive/unproductive) and the
  # adaptive-immune effector pool have no canonical entry for these roles.
  paper_specific_compartments <- c(
    "active_prod",
    "active_unprod",
    "latent_prod",
    "latent_unprod",
    "immune"
  )

  # VRC01 PK bi-exponential amplitudes/rates, the immune recruitment/saturation
  # terms and the virus-per-cell production rate are this paper's own mechanism.
  paper_specific_parameters <- c(
    "y1_vrc01",
    "y2_vrc01",
    "kdist_vrc01",
    "krecruit_immune",
    "e50_immune",
    "prod_virus"
  )

  covariateData <- list()

  compartmentData <- list(
    susceptible = list(
      analyte = "susceptible (uninfected) CD4+ T cells (CCR5+)",
      units = "cells/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    active_prod = list(
      analyte = "actively, productively HIV-1 infected CD4+ T cells (produce virus)",
      units = "cells/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    active_unprod = list(
      analyte = "actively, unproductively HIV-1 infected CD4+ T cells",
      units = "cells/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    latent_prod = list(
      analyte = "latently, productively (replication-competent) HIV-1 infected CD4+ T cells",
      units = "cells/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    latent_unprod = list(
      analyte = "latently, unproductively HIV-1 infected CD4+ T cells (total HIV DNA)",
      units = "cells/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    immune = list(
      analyte = "adaptive-immune effector cells (CD8+ T cells and others)",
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
    n_subjects = 30,
    n_studies = 3,
    disease_state = paste(
      "Simulated HIV-1 primary infection under passive VRC01 immunization",
      "(the AMP trials HVTN 703/HPTN 081 and HVTN 704/HPTN 085); natural",
      "infection is recovered with y1_vrc01 = y2_vrc01 = 0"
    ),
    notes = paste(
      "Viral-dynamics structure fit to RV217 human primary-infection viral",
      "loads (30 individuals, Thailand and Uganda); VRC01 serum PK from",
      "HVTN 104 (n = 12, 10 and 30 mg/kg IV) and in vitro PD from the LANL",
      "CATNAP database (782 VRC01 neutralization isolates). Eight of the 14",
      "viral-dynamics parameters were held fixed from prior studies (Table 2);",
      "the other six are the cohort-median estimates. Representative (median)",
      "parameter set - no IIV and no residual error; the published trial",
      "simulations used a discrete stochastic branching-process version of the",
      "same equations (see the vignette Errata)."
    )
  )

  ini({
    # ---- Susceptible CD4+ T cells (Table 2) --------------------------------
    kprod_target <- fixed(70); label("Susceptible cell production rate alpha_S (cells/uL/day)") # Table 2, alpha_S = 70 (fixed)
    kdeath_target <- fixed(0.34916); label("Susceptible cell removal rate delta_S (1/day)") # fittingODE.ipynb cell 9 n=30 median delta_S = 0.34916 (estimated)

    # ---- Infection and partitioning (Table 2) ------------------------------
    # beta is reported by the paper only as an initial guess (1e-4). The
    # published revised fit holds tau = 0.05 and estimates beta; that final
    # beta is not printed. It is reconstructed from the authors' n=30 fit,
    # which instead fixed beta = 1e-4 and estimated tau (median 0.067732), by
    # preserving the identifiable productive-infection flux beta*tau:
    # beta = 1e-4 * 0.067732 / 0.05 = 1.3546e-4. See the vignette Errata.
    kinfect <- fixed(1.3546e-4); label("Viral infectivity beta (uL/virion/day)") # reconstructed; see comment and Errata
    frac_productive <- fixed(0.05); label("Productively infectious probability tau (unitless)") # Table 2, tau = 0.05 (fixed)
    frac_latency <- fixed(1e-4); label("Latently infected probability lambda (unitless)") # Table 2, lambda = 1e-4 (fixed)

    # ---- Infected-cell loss (Table 2) --------------------------------------
    kdeath_infected <- fixed(0.8); label("Active infected-cell death rate delta_I (1/day)") # Table 2, delta_I = 0.8 (fixed)
    kdeath_latent <- fixed(5.2e-4); label("Latent infected-cell clearance rate theta_L (1/day)") # Table 2, theta_L = 5.2e-4 (fixed)

    # ---- Adaptive immunity (Table 2 + n=30 medians) ------------------------
    kprod_immune <- fixed(1e-5); label("Adaptive-immunity production rate alpha_E (cells/uL/day)") # Table 2, alpha_E = 1e-5 (fixed)
    kdeath_immune <- fixed(0.0031781); label("Adaptive-immunity removal rate delta_E (1/day)") # fittingODE.ipynb cell 9 n=30 median delta_E = 0.0031781 (estimated)
    kkill_infected <- fixed(0.71743); label("Adaptive-immunity killing rate kappa (uL/cell/day)") # fittingODE.ipynb cell 9 n=30 median kappa = 0.71743 (estimated)
    krecruit_immune <- fixed(2.77225); label("Adaptive-immunity recruitment rate omega (1/day)") # fittingODE.ipynb cell 9 n=30 median omega = 2.77225 (estimated)
    e50_immune <- fixed(242.947); label("Adaptive-immunity recruitment saturation E50 (cells/uL)") # fittingODE.ipynb cell 9 n=30 median E50 = 242.947 (estimated)

    # ---- Virus (Table 2) ---------------------------------------------------
    prod_virus <- fixed(5e4); label("Viral production rate pi (virions/cell/day)") # Table 2, pi = 5e4 (fixed)
    kel_virus <- fixed(23); label("Viral clearance rate gamma (1/day)") # Table 2, gamma = 23 (fixed)

    # ---- VRC01 serum PK, bi-exponential (Eq. 6; PK10.csv median, 10 mg/kg) --
    # Defaults are the 10 mg/kg arm; use PK30.csv medians (y1 = 1881.2,
    # y2 = 154.52, kdist = 1.2457, kel_vrc01 = 0.035335) for 30 mg/kg, or set
    # both amplitudes to 0 for natural (placebo) infection.
    y1_vrc01 <- fixed(568.58); label("VRC01 PK distribution-phase amplitude Y1 (ug/mL)") # PK10.csv median Y1 = 568.58 (10 mg/kg)
    y2_vrc01 <- fixed(51.661); label("VRC01 PK elimination-phase amplitude Y2 (ug/mL)") # PK10.csv median Y2 = 51.661 (10 mg/kg)
    kdist_vrc01 <- fixed(1.1922); label("VRC01 PK distribution rate k1 (1/day)") # PK10.csv median k1 = 1.1922 (10 mg/kg)
    kel_vrc01 <- fixed(0.045068); label("VRC01 PK terminal elimination rate k2 (1/day)") # PK10.csv median k2 = 0.045068 (10 mg/kg)

    # ---- VRC01 in vitro PD, Hill neutralization (Eq. 11; PDall.csv median) --
    ic50 <- fixed(0.389); label("VRC01 neutralization IC50 (ug/mL)") # PDall.csv median IC50 = 0.389
    hill <- fixed(1.1121); label("VRC01 neutralization Hill coefficient h (unitless)") # PDall.csv median h = 1.1121

    # ---- Initial virus inoculum --------------------------------------------
    # Methods: the deterministic fit starts at the 30 copies/mL detection
    # limit, i.e. virus(0) = 30/1000 = 0.03 copies/uL. The remaining states are
    # initialized to the quasi-static equilibria below.
    v_init <- fixed(0.03); label("Initial free-virus inoculum virus(0) (copies/uL)") # Methods, V(0) = 30 copies/mL detection limit
  })

  model({
    # ---- VRC01 PK/PD (algebraic, time since the t = 0 infusion) -------------
    # Bi-exponential serum concentration (Eq. 6); absolute time t is time since
    # the infusion. The authors' ab_sim() resets t each 8-week dosing interval
    # with no accumulation, so a single interval is t in [0, 56] days.
    Cc <- y1_vrc01 * exp(-kdist_vrc01 * t) + y2_vrc01 * exp(-kel_vrc01 * t)
    # Neutralized (bound) fraction, Eq. 11 written as Y^h / (IC50^h + Y^h) so
    # that Cc = 0 (placebo) gives neut_frac = 0 with no division by zero.
    neut_frac <- Cc^hill / (ic50^hill + Cc^hill)

    # ---- Quasi-static initial conditions (Methods) -------------------------
    i0 <- kel_virus / prod_virus * v_init # total infected cells I(0) = gamma/pi * V(0)
    susceptible(0) <- kprod_target / kdeath_target - i0
    active_prod(0) <- i0 * frac_productive * (1 - frac_latency)
    active_unprod(0) <- i0 * (1 - frac_productive) * (1 - frac_latency)
    latent_prod(0) <- i0 * frac_productive * frac_latency
    latent_unprod(0) <- i0 * (1 - frac_productive) * frac_latency
    immune(0) <- kprod_immune / kdeath_immune
    virus(0) <- v_init

    # ---- Free virus available to infect, reduced by VRC01 (Eq. 12) ---------
    free_virus <- virus * (1 - neut_frac)
    infection <- kinfect * susceptible * free_virus

    # ---- Viral dynamics, Eq. 5 ---------------------------------------------
    d/dt(susceptible) <- kprod_target - kdeath_target * susceptible - infection
    d/dt(active_prod) <- frac_productive * (1 - frac_latency) * infection -
      kdeath_infected * active_prod - kkill_infected * immune * active_prod
    d/dt(active_unprod) <- (1 - frac_productive) * (1 - frac_latency) * infection -
      kdeath_infected * active_unprod - kkill_infected * immune * active_unprod
    d/dt(latent_prod) <- frac_productive * frac_latency * infection - kdeath_latent * latent_prod
    d/dt(latent_unprod) <- (1 - frac_productive) * frac_latency * infection - kdeath_latent * latent_unprod
    d/dt(immune) <- kprod_immune +
      krecruit_immune * immune * (active_prod + active_unprod) / (immune + e50_immune) -
      kdeath_immune * immune
    d/dt(virus) <- prod_virus * active_prod - kel_virus * virus - infection

    # ---- Derived observables -----------------------------------------------
    # Analytical basic reproductive number, Eq. 17, and its VRC01-modulated
    # value, Eq. 18.
    r0 <- (1 - frac_latency) * frac_productive * kinfect *
      (kprod_target / kdeath_target) * (prod_virus / kel_virus) /
      (kdeath_infected + kkill_infected * kprod_immune / kdeath_immune)
    r0_t <- r0 * (1 - neut_frac)
    viral_load <- virus * 1000 # copies/mL
    log10_viral_load <- log10(virus * 1000)
    latent_total <- latent_prod + latent_unprod
  })
}
