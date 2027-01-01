McCormack_2023_mosnodenvir_denv2_16681 <- function() {
  description <- paste(
    "In vitro (Vero cells). QSP (within-host viral dynamics). Mechanistic",
    "model of DENV-2/16681 (lab-adapted strain) infection kinetics in Vero",
    "cells and the inhibitory effect of mosnodenvir (JNJ-1802, a first-in-class",
    "dengue NS3-NS4B interaction inhibitor), after McCormack 2023 (DIC-",
    "selected model: latent period present, drug acts on the transition of",
    "infected to infectious cells). Five ODE states: uninfected target cells",
    "'target' (grow at sN, density-dependent death toward carrying capacity",
    "Kw, infected at beta*V per virion), latent infected (eclipse) cells",
    "'eclipse', infectious virion-producing cells 'infected', intracellular",
    "viral RNA 'intracellular' (produced at omega per infectious cell,",
    "secreted at epsilon) and extracellular viral RNA 'virus' (a proportion",
    "p of secreted RNA, cleared at kV). Mosnodenvir inhibits the eclipse->",
    "infected transition tau by the Hill factor f(C) = Imax*C^h/(IC50^h +",
    "C^h) of the static well concentration CONC_MOSNODENVIR_NM (nM),",
    "constant over the experiment. Intracellular and extracellular RNA are",
    "observed on the log10 scale with additive residual error. Typical-value",
    "model (posterior medians); no between-well random effects. The sibling",
    "strain is McCormack_2023_mosnodenvir_denv2_rl.",
    "Derived output: basic reproduction number R0."
  )
  reference <- paste(
    "McCormack ME, Kadelka S, Clapham HE, Ackaert O, Vercauteren J,",
    "Van Loock M, Guedj J, Perelson AS. Modelling the impact of JNJ-1802, a",
    "first-in-class dengue inhibitor blocking the NS3-NS4B interaction, on",
    "in-vitro DENV-2 dynamics. PLoS Comput Biol. 2023;19(12):e1011662.",
    "doi:10.1371/journal.pcbi.1011662. Structural model Eqs (1)-(2), fixed",
    "parameters and priors Table 3, posterior medians (DENV-2/16681, no",
    "medium refresh) Table 1."
  )
  vignette <- "McCormack_2023_mosnodenvir_dengue_viral_kinetics"

  # `target`, `infected` and `virus` are canonical viral-dynamics states.
  # `eclipse` (latent infected, not yet virion-producing) and `intracellular`
  # (intracellular viral RNA) are this paper's own states, precedented in
  # other viral-dynamics extractions.
  paper_specific_compartments <- c("eclipse", "intracellular")

  # Mechanistic viral-kinetics constants specific to this in-vitro model;
  # `ic50` and `hill` are registered so they are not listed here.
  paper_specific_parameters <- c("lgrowthN", "lkvirus", "lnstar", "lpropExtra", "lsecrete", "ltransition")

  units <- list(
    time = "day",
    dosing = "no dosing (mosnodenvir enters as the CONC_MOSNODENVIR_NM covariate)",
    concentration = paste(
      "cells per well for target, eclipse and infected; copies/mL for",
      "intracellular and extracellular (virus) RNA; CONC_MOSNODENVIR_NM in nM"
    )
  )

  covariateData <- list(
    CONC_MOSNODENVIR_NM = list(
      description = "Static (time-invariant) mosnodenvir (JNJ-1802) concentration applied to the in-vitro well",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Constant over the course of each experiment (Methods, Mathematical",
        "model); 0 for the drug-free control wells, which makes f(C) = 0 so",
        "the drug drops out. Concentrations tested: 0, 0.00256, 0.0128,",
        "0.064, 0.32, 1.6 and 8 nM (Table 2). Member of the CONC_<analyte>",
        "in-vitro applied-concentration family."
      ),
      source_name = "C"
    )
  )

  compartmentData <- list(
    target = list(
      analyte = "uninfected target Vero cells",
      units = "cells per well",
      specimen = "not applicable",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "latent (eclipse) DENV-2-infected Vero cells, not yet virion-producing",
      units = "cells per well",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "infectious (virion-producing) DENV-2-infected Vero cells",
      units = "cells per well",
      specimen = "not applicable",
      verified = TRUE
    ),
    intracellular = list(
      analyte = "intracellular DENV-2 viral RNA",
      units = "copies/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "extracellular (free) DENV-2 viral RNA",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Vero cell line, African green monkey kidney)",
    n_subjects = "Not applicable; typical-value fit to pooled in-vitro well measurements",
    disease_state = "DENV-2/16681 (lab-adapted strain, GenBank NC_001474) infection of Vero cells at MOI 0.01",
    dose_range = "Mosnodenvir 0, 0.00256, 0.0128, 0.064, 0.32, 1.6 and 8 nM",
    notes = paste(
      "16 plates seeded with Vero cells at 5,000 cells/well (96-well plates);",
      "6 wells per plate for 0 nM and 4 wells per plate for each non-zero",
      "concentration; infected 24 h after seeding (MOI 0.01). Intracellular",
      "and extracellular viral RNA measured daily for 10 days by RT-qPCR.",
      "Values are posterior medians from the no-medium-refresh experiment",
      "fitted by Metropolis-Hastings MCMC on the log10 scale (Table 1)."
    )
  )

  ini({
    # ================================================================
    # Estimated structural parameters -- DENV-2/16681, no medium refresh,
    # posterior medians (Table 1). Estimated on the log10 scale with
    # uniform priors (Table 3).
    # ================================================================
    lkinfect <- log(1.32e-08)
    label("Target cell infection rate beta per virion (1/day)") # Table 1 (DENV-2/16681): beta = 1.32e-08 (9.05e-09, 1.88e-08) per virion per day
    lkprod_vrna <- log(1.36e07)
    label("Intracellular viral RNA production rate omega per infectious cell (copies/mL/cell/day)") # Table 1 (DENV-2/16681): omega = 1.36e07 (9.43e06, 1.89e07) per infectious cell per day
    lpropExtra <- logit(0.228)
    label("Proportion p of intracellular RNA secreted as extracellular RNA (unitless)") # Table 1 (DENV-2/16681): p = 0.228 (0.155, 0.355)
    lic50 <- log(0.0128)
    label("Concentration giving 50% of maximum inhibition IC50 (nM)") # Table 1 (DENV-2/16681): IC50 = 1.28e-02 (9.00e-03, 1.79e-02) nM
    lhill <- log(1.17)
    label("Hill coefficient h (unitless)") # Table 1 (DENV-2/16681): h = 1.17 (1.07, 1.31)

    # ================================================================
    # Fixed parameters -- Table 3. Governing cell and viral kinetics,
    # fixed to literature-derived values (black parameters in Fig 5).
    # ================================================================
    lgrowthN <- fixed(log(1.7))
    label("Target cell growth rate sN (1/day)") # Table 3: sN = 1.7 1/day (doubling ~1 day; ref [64])
    lkdeath_target <- fixed(log(0.1))
    label("Target cell mortality rate kT (1/day)") # Table 3: kT = 0.1 1/day (ref [64])
    lkdeath_infected <- fixed(log(0.04))
    label("Additional cell mortality rate due to infection kI (1/day)") # Table 3: kI = 0.04 1/day (infected-cell lifespan ~7 days; ref [52])
    ltransition <- fixed(log(2))
    label("Transition rate of eclipse to infectious cells tau (1/day)") # Table 3: 1/tau = 0.5 day -> tau = 2 1/day (latent period; ref [65])
    lsecrete <- fixed(log(2))
    label("Intracellular to extracellular RNA secretion rate epsilon (1/day)") # Table 3: epsilon = 2 1/day (ref [65])
    lkvirus <- fixed(log(1))
    label("Extracellular viral RNA decay rate kV (1/day)") # Table 3: kV = 1 1/day
    lnstar <- fixed(log(14000))
    label("Disease-free equilibrium cell population N* used to derive the well carrying capacity (cells)") # Table 3 / Methods: equilibrium population ~14,000 cells (100% confluency)
    limax <- fixed(log(1))
    label("Maximum inhibitory effect Imax (fraction)") # Table 3: Imax (Emax) = 1

    # ----- Initial conditions (Table 3 / Methods) -----
    ltarget0 <- fixed(log(10000))
    label("Initial target cell population T0 (cells)") # Methods: ~70% confluency at infection -> ~10,000 cells
    lvirus0 <- fixed(log(200))
    label("Initial extracellular RNA inoculum V0 (copies/mL)") # Table 3: V0 = 200 copies/mL

    # ----- Residual error (global, log10 scale; Table 1) -----
    addSd_log10_intra <- 0.91
    label("Additive residual error SD on log10 intracellular RNA; log10 copies/mL (unitless)") # Table 1: sigma_X = 0.91 (0.86, 0.97), intracellular measurements
    addSd_log10_extra <- 0.83
    label("Additive residual error SD on log10 extracellular RNA; log10 copies/mL (unitless)") # Table 1: sigma_V = 0.83 (0.78, 0.88), extracellular measurements
  })

  model({
    kinfect <- exp(lkinfect)
    kprod_vrna <- exp(lkprod_vrna)
    propExtra <- expit(lpropExtra)
    ic50 <- exp(lic50)
    hill <- exp(lhill)
    growthN <- exp(lgrowthN)
    kdeath_target <- exp(lkdeath_target)
    kdeath_infected <- exp(lkdeath_infected)
    transition <- exp(ltransition)
    secrete <- exp(lsecrete)
    kvirus <- exp(lkvirus)
    nstar <- exp(lnstar)
    imax <- exp(limax)
    target0 <- exp(ltarget0)
    virus0 <- exp(lvirus0)

    # Carrying capacity of the well from the disease-free equilibrium
    # population N* (Eq. 3): Kw = kT*N*/(sN - kT).
    kwell <- kdeath_target * nstar / (growthN - kdeath_target)

    # Total live cell population regulating density-dependent death.
    cellN <- target + eclipse + infected

    # Eq. 1: Hill inhibition of the eclipse->infectious transition by the
    # static well concentration of mosnodenvir. C = 0 gives f(C) = 0.
    fC <- imax * CONC_MOSNODENVIR_NM^hill /
      (ic50^hill + CONC_MOSNODENVIR_NM^hill)

    # Eq. 2: cell and viral RNA dynamics.
    d/dt(target) <- growthN * target -
      kdeath_target * (1 + cellN / kwell) * target - kinfect * virus * target
    d/dt(eclipse) <- kinfect * virus * target -
      kdeath_target * (1 + cellN / kwell) * eclipse - kdeath_infected * eclipse -
      transition * (1 - fC) * eclipse
    d/dt(infected) <- transition * (1 - fC) * eclipse -
      kdeath_target * (1 + cellN / kwell) * infected - kdeath_infected * infected
    d/dt(intracellular) <- kprod_vrna * infected - secrete * intracellular
    d/dt(virus) <- propExtra * secrete * intracellular - kvirus * virus

    target(0) <- target0
    eclipse(0) <- 0
    infected(0) <- 0
    intracellular(0) <- 0
    virus(0) <- virus0

    # Basic reproduction number at the start of infection (Eq. 4), with
    # kI* = kI + kT*(1 + T0/Kw) evaluated at the initial target population.
    kIstar <- kdeath_infected + kdeath_target * (1 + target0 / kwell)
    R0 <- (kprod_vrna * propExtra * kinfect * target0 / (kIstar * kvirus)) *
      (transition / (kIstar + transition))

    # Intracellular and extracellular viral RNA are observed on the log10
    # scale with additive residual error (Methods, Parameter estimation).
    log10_intra <- log10(intracellular)
    log10_extra <- log10(virus)
    log10_intra ~ add(addSd_log10_intra)
    log10_extra ~ add(addSd_log10_extra)
  })
}
