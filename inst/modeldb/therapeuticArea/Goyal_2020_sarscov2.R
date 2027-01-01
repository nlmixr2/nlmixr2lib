Goyal_2020_sarscov2 <- function() {
  description <- paste(
    "QSP. Within-host SARS-CoV-2 viral dynamics model with a two-stage",
    "immune response (Goyal, Cardozo-Ojeda & Schiffer 2020), fit by",
    "nonlinear mixed effects (Monolix SAEM) to nasopharyngeal / sputum",
    "viral load from 25 untreated COVID-19 patients (Singapore, Germany,",
    "South Korea, France). Six ODE states: susceptible target cells",
    "'target' (S), infected cells 'infected' (I), free virus 'virus' (V,",
    "copies/swab), and an effector-cell cascade of two precursor stages",
    "'precursor1'/'precursor2' (M1, M2) feeding effector cells 'effector'",
    "(E). Virus infects target cells at rate beta; infected cells produce",
    "virus at rate prodv and die by two mechanisms: an early",
    "density-dependent (innate) response delta*I^k and a late saturable",
    "(acquired cytolytic) response mkill*E^r/(E^r+phi^r). Effector",
    "precursors proliferate in the presence of infection at rate omega and",
    "differentiate at rate q; effectors die at rate deltaE. This is the",
    "cytolytic-T-cell instance of the model (the authors' preferred",
    "instance); an equivalent neutralizing-antibody instance (fig. S1)",
    "acts on infectivity instead and is noted in the vignette. Structural",
    "typical values are transcribed from supplement Table S2 (individual",
    "estimates, nearly homogeneous across subjects); gamma, deltaE, phi, the",
    "Hill coefficient r and the precursor-stage count n=2 are fixed as",
    "reported in Materials and Methods. Deterministic typical-value",
    "simulation model: the SAEM random-effect SDs and the additive residual",
    "error on log V were estimated but not tabulated in the paper, so no IIV",
    "or residual error is encoded (see vignette Errata).",
    sep = " "
  )

  reference <- paste(
    "Goyal A, Cardozo-Ojeda EF, Schiffer JT. (2020).",
    "Potency and timing of antiviral therapy as determinants of duration",
    "of SARS-CoV-2 shedding and intensity of inflammatory response.",
    "Sci Adv 6(47):eabc7112. doi:10.1126/sciadv.abc7112.",
    sep = " "
  )
  vignette <- "Goyal_2020_sarscov2_antiviral_therapy"

  # 'effector' is a paper-specific immune compartment (SARS-CoV-2-specific
  # cytolytic effector cells). 'precursor1'/'precursor2' are blessed chain
  # prefixes; 'target'/'infected'/'virus' are canonical viral-dynamics states.
  paper_specific_compartments <- c("effector")

  paper_specific_parameters <- c("lpow_infected", "lprodv", "lmkill", "lrcoef", "lcells_susceptible0")

  units <- list(
    time = "day",
    dosing = "no dosing (natural-history simulation; no drug compartment)",
    concentration = paste(
      "virus in copies per swab; target/infected cells as cell counts;",
      "precursor and effector compartments as abstract cell-count signals"
    )
  )

  compartmentData <- list(
    target = list(
      analyte = "susceptible (uninfected) target cells S",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "SARS-CoV-2-infected cells I",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "free SARS-CoV-2 virions V",
      units = "copies per swab",
      specimen = "not applicable",
      verified = TRUE
    ),
    precursor1 = list(
      analyte = "effector-cell precursor stage 1 (M1)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    precursor2 = list(
      analyte = "effector-cell precursor stage 2 (M2)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    effector = list(
      analyte = "SARS-CoV-2-specific cytolytic effector cells E",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 4L,
    age_range = "Adults with COVID-19 (specific ages not tabulated).",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Untreated / supportive-care COVID-19. Viral load from",
      "nasopharyngeal swabs (Singapore n=11, South Korea n=1, France n=4)",
      "and sputum (Germany n=9). Subjects with < 4 data points or",
      "oscillatory dynamics were excluded."
    ),
    dose_range = "No dosing (natural-history model).",
    regions = "Singapore, Germany, South Korea, France.",
    notes = paste(
      "The best-supported model (lowest AIC, Table S1) uses n = 2 precursor",
      "stages and Hill coefficient r = 10. Effector-cell (acquired-response)",
      "parameters were estimated only for the subjects who cleared infection",
      "within the observation window; non-clearers were fixed at mkill = 0.",
      "The typical mkill here is the median of the clearing subjects."
    )
  )

  ini({
    # =======================================================================
    # Structural typical values. Rates reported on a log10 scale in Table S2
    # (beta, prodv, omega) are stored here on the natural log scale via
    # fixed(log(10^x)); all parameters are FIXED (deterministic typical-value
    # model). Source: Goyal 2020 supplement Table S2 (individual estimates,
    # homogeneous across subjects) unless marked as a Materials and Methods
    # fixed constant.
    # =======================================================================
    lkinfect <- fixed(log(10^(-7.23)))
    label("Infection (infectivity) rate beta (1/virion/day)") # Table S2: log10 beta = -7.23
    lkdeath_infected <- fixed(log(3.13))
    label("Innate density-dependent infected-cell death coefficient delta (1/day)") # Table S2: delta = 3.13
    lpow_infected <- fixed(log(0.08))
    label("Density-dependence exponent k (unitless)") # Table S2: k = 0.08
    lprodv <- fixed(log(10^(2.59)))
    label("Viral production rate prodv (virions/cell/day)") # Table S2: log10 pi = 2.59
    lkel_virus <- fixed(log(15))
    label("Viral clearance rate gamma (1/day)") # Methods: gamma = 15 1/day (fixed)
    lmkill <- fixed(log(3.39))
    label("Maximum acquired (effector) per-cell killing rate mkill (1/day)") # Table S2: m, median of clearers = 3.39
    lkgrow_precursor <- fixed(log(10^(-4.55)))
    label("Precursor proliferation rate omega (1/day/cell)") # Table S2: log10 omega = -4.55
    lq <- fixed(log(2.4e-5))
    label("Precursor-to-effector differentiation rate q (1/day)") # Table S2: q = 2.4e-5
    lec50_kill_effector <- fixed(log(100))
    label("Effector level for half-maximal killing phi (cells)") # Methods: phi = 100 cells (fixed)
    lkdeath_effector <- fixed(log(1))
    label("Effector-cell death rate deltaE (1/day)") # Methods: deltaE = 1 1/day (fixed)
    lrcoef <- fixed(log(10))
    label("Hill coefficient r of the acquired killing term (unitless)") # Table S1/Methods: r = 10 (best model)

    # Initial conditions (Materials and Methods: 'Fitting viral load data').
    lcells_susceptible0 <- fixed(log(1e7))
    label("Initial susceptible target cells S(tinit) (cells)") # Methods: S(tinit) = 1e7 cells
    lrbase_infected <- fixed(log(1))
    label("Initial infected cells I(tinit) (cells)") # Methods: I(tinit) = 1 cell (time of infection)
    lrbase_precursor1 <- fixed(log(1))
    label("Initial precursor-1 cells M1(tinit) (cells)") # Methods: M1(tinit) = 1 cell
  })

  model({
    # =======================================================================
    # Back-transform fixed typical values (no etas: deterministic model).
    # =======================================================================
    kinfect <- exp(lkinfect)
    kdeath_infected <- exp(lkdeath_infected)
    pow_infected <- exp(lpow_infected)
    prodv <- exp(lprodv)
    kel_virus <- exp(lkel_virus)
    mkill <- exp(lmkill)
    kgrow_precursor <- exp(lkgrow_precursor)
    q <- exp(lq)
    ec50_kill_effector <- exp(lec50_kill_effector)
    kdeath_effector <- exp(lkdeath_effector)
    rcoef <- exp(lrcoef)
    S0 <- exp(lcells_susceptible0)
    rbase_infected <- exp(lrbase_infected)
    rbase_precursor1 <- exp(lrbase_precursor1)

    # =======================================================================
    # Killing rates (Goyal 2020 Eq. 1 and Fig. 1A).
    #   innate (density-dependent): per-cell rate = delta * I^k
    #   acquired (saturable in E) : per-cell rate = mkill*E^r/(E^r + phi^r)
    # The acquired term saturates at mkill as E exceeds phi (near step-like for
    # r = 10). Written in the paper's E^r/(E^r+phi^r) form; with the typical
    # values E stays well within double-precision range.
    # =======================================================================
    innate_percell <- kdeath_infected * infected^pow_infected
    acquired_percell <- mkill * effector^rcoef / (effector^rcoef + ec50_kill_effector^rcoef)

    # =======================================================================
    # Cytolytic-immunity viral dynamics (Goyal 2020 Eq. 1).
    # =======================================================================
    d/dt(target) <- -kinfect * virus * target
    d/dt(infected) <- kinfect * virus * target - innate_percell * infected -
      acquired_percell * infected
    d/dt(virus) <- prodv * infected - kel_virus * virus
    d/dt(precursor1) <- kgrow_precursor * infected * precursor1 - q * precursor1
    d/dt(precursor2) <- q * (precursor1 - precursor2)
    d/dt(effector) <- q * precursor2 - kdeath_effector * effector

    # Initial conditions: t = 0 is the time of infection (tinit in the paper).
    # V(tinit) = prodv * I(tinit) / gamma; M2(tinit) = E(tinit) = 0.
    target(0) <- S0
    infected(0) <- rbase_infected
    virus(0) <- prodv * rbase_infected / kel_virus
    precursor1(0) <- rbase_precursor1
    precursor2(0) <- 0
    effector(0) <- 0

    # =======================================================================
    # Outputs. log10 viral load is the quantity fit in Fig. 1B (LOD = 100
    # copies/swab). The per-cell and total killing rates reproduce Fig. 2.
    # =======================================================================
    log10_viral_load <- log10(virus + 1e-12)
    innate_killrate_percell <- innate_percell
    acquired_killrate_percell <- acquired_percell
    innate_killrate_total <- innate_percell * infected
    acquired_killrate_total <- acquired_percell * infected
  })
}
