Boianelli_2016_oseltamivir_coinfection_qsp <- function() {
  description <- paste(
    "QSP. Human oseltamivir PK/PD coupled to a (murine-parameterised)",
    "influenza A virus (IAV) - Streptococcus pneumoniae (Sp) coinfection",
    "model, including an emerging oseltamivir-resistant IAV strain (H275Y).",
    "Oral oseltamivir phosphate (OP) is dosed into a gut depot (G), absorbed",
    "first-order (ka) into a systemic OP pool, converted first-order (kf) to",
    "the active metabolite oseltamivir carboxylate (OC) and eliminated (ke).",
    "OC inhibits viral release with a time-varying efficacy",
    "epsilon_S = OC/(EC50S + OC); the resistant strain uses",
    "epsilon_R = OC/(EC50R + OC) with EC50R a multiple (default 400x) of",
    "EC50S. The coinfection module (Smith et al. 2013, extended here with the",
    "resistant strain) carries uninfected target epithelial cells (U), the",
    "sensitive strain's non-productively and productively infected cells",
    "(I1, I2), the resistant strain's (J1, J2), free sensitive and resistant",
    "virus (V, VR) and free bacteria (B). Bacteria grow logistically with a",
    "virus-raised carrying capacity, are phagocytosed by alveolar macrophages",
    "at quasi-steady state (MA*), with phagocytosis reduced by virus, and",
    "increase the viral replication rate via a (1 + a*B^z) feedback term;",
    "bacteria also add a toxicity loss (eta*B) to all infected-cell states.",
    "Time is in days; the printed PK rate constants (1/h) are carried in 1/day",
    "(x24). Deterministic typical-value model: the published parameters are",
    "fixed literature medians (no between-subject variability, no residual",
    "error); Boianelli 2016 explored heterogeneity by sampling each parameter",
    "uniformly within +/-30% of its median (reproduced in the vignette).",
    "The quasi-steady-state alveolar-macrophage number MA* is not tabulated by",
    "Boianelli 2016 and is taken from the upstream Smith et al. 2013 Table 1",
    "(1e6 cells). EC50S is set per simulation (Boianelli used 0.5, 10 and",
    "35 uM); the file defaults to 10. V and B are introduced as dose events",
    "into the 'virus' and 'bacteria' states at the (scenario-specific)",
    "infection and coinfection times."
  )
  reference <- paste(
    "Boianelli A, Sharma-Chawla N, Bruder D, Hernandez-Vargas EA. (2016).",
    "Oseltamivir PK/PD Modeling and Simulation to Evaluate Treatment",
    "Strategies against Influenza-Pneumococcus Coinfection.",
    "Front Cell Infect Microbiol. 6:60. doi:10.3389/fcimb.2016.00060.",
    "Equations 1-14 and Tables 1-2 of the Materials and methods. The alveolar",
    "macrophage steady-state count MA* is from the upstream coinfection model:",
    "Smith AM, Adler FR, Ribeiro RM, et al. (2013) Kinetics of coinfection",
    "with influenza A virus and Streptococcus pneumoniae. PLoS Pathog.",
    "9(3):e1003238. doi:10.1371/journal.ppat.1003238 (Table 1, MA = 1e6 cells)."
  )
  vignette <- "Boianelli_2016_oseltamivir_coinfection"

  # Oral oseltamivir phosphate is dosed into `depot` (G). The influenza
  # inoculum is introduced as a dose into `virus` (V) at the infection time and
  # the pneumococcal inoculum as a dose into `bacteria` (B) at the coinfection
  # time; Boianelli 2016 sets both times per simulation (Table 2).
  dosing <- c("depot", "virus", "bacteria")

  # Coinfection states with no canonical analogue in
  # data-raw/registers/compartments/. `depot`, `central`,
  # `central_oselcarb`, `target`, `infected`, `virus` and `bacteria` are
  # canonical; the sensitive-strain eclipse (non-productively infected) pool
  # and all three resistant-strain states are paper-specific.
  paper_specific_compartments <- c(
    "eclipse",
    "eclipse_resistant",
    "infected_resistant",
    "virus_resistant"
  )

  paper_specific_parameters <- c(
    "ec50r_ratio",
    "lec50s",
    "ma_star",
    "n_phago",
    "z_feedback",
    "lk_eclipse_infected",
    "lf_virus_resistant",
    "lfeedback_bacteria_virus"
  )
  units <- list(
    time = "day",
    dosing = paste(
      "oseltamivir phosphate dose in mg into `depot`; influenza inoculum in",
      "TCID50/mL into `virus`; pneumococcal inoculum in CFU/mL into `bacteria`"
    ),
    concentration = paste(
      "OC pool (central_oselcarb, same arbitrary dose units as the mg dose,",
      "the model carries no OP/OC volume) drives EC50S in matching units;",
      "virus in TCID50/mL, bacteria in CFU/mL, cell states as cell counts"
    )
  )

  # verified = TRUE -- each state checked against Boianelli 2016 Equations
  # 1-12, Table 1 and Figure 1, and (MA*) Smith 2013 Table 1.
  compartmentData <- list(
    depot = list(
      analyte = "oseltamivir phosphate (gut depot, G)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "oseltamivir phosphate (systemic, OP)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    central_oselcarb = list(
      analyte = "oseltamivir carboxylate (active metabolite, OC)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    target = list(
      analyte = "uninfected susceptible lung epithelial cells (U)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "non-productively (eclipse-phase) infected cells, sensitive strain (I1)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected cells, sensitive strain (I2)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    eclipse_resistant = list(
      analyte = "non-productively (eclipse-phase) infected cells, resistant strain (J1)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected_resistant = list(
      analyte = "productively infected cells, resistant strain (J2)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "free oseltamivir-sensitive influenza A virus (V)",
      units = "TCID50/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_resistant = list(
      analyte = "free oseltamivir-resistant influenza A virus, H275Y (VR)",
      units = "TCID50/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    bacteria = list(
      analyte = "free Streptococcus pneumoniae (D39 strain) (B)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  # A deterministic typical-value model; no subject-level covariates.
  covariateData <- list()

  population <- list(
    species = "human (oseltamivir PK/PD and resistance rate) + mouse (IAV-Sp coinfection dynamics)",
    n_subjects = "Theoretical in-silico model; no individual data fitted. Population heterogeneity simulated by sampling each parameter uniformly within +/-30% of its median (10,000 draws per scenario in the paper).",
    disease_state = "Influenza A virus infection with secondary Streptococcus pneumoniae coinfection; emerging oseltamivir-resistant IAV strain (H275Y)",
    dose_range = "Oral oseltamivir 75 mg (curative), 150 mg (pandemic), 300 and 450 mg; twice or once daily; 5 or 10 day duration (Table 2 and Section 2.2.2)",
    notes = paste(
      "IAV-Sp coinfection parameters were estimated from adult mice by",
      "Smith et al. 2013; the oseltamivir PK/PD parameters are human adult",
      "values from Wattanagoon et al. 2009 and Canini et al. 2014; the",
      "resistant-strain appearance probability mu is from human data",
      "(Hayden 2001). Table 1 gives each parameter as a median with a range",
      "equal to +/-30% of the median. EC50S was taken from the cell-culture",
      "assay range [0.0008-35] uM (Tamiflu package insert); simulations used",
      "0.5, 10 and 35. EC50R is 400x (or 200x) EC50S (Gubareva et al. 2001).",
      "Initial uninfected target cells U(0) = 1e7; the influenza and",
      "pneumococcal inocula (Table 2: V in [2,100] TCID50/mL, B in [20,600]",
      "CFU/mL) are introduced at the infection and coinfection times."
    )
  )

  ini({
    # ==================================================================
    # Oseltamivir PK (Equations 1-3). Printed rate constants are in 1/h
    # (Table 1, OSELTAMIVIR PK/PD PARAMETERS); carried here in 1/day (x24)
    # so the whole coupled system runs on the viral model's day timescale.
    # Fixed literature medians (Wattanagoon et al. 2009).
    # ==================================================================
    lka <- fixed(log(1.01 * 24))
    label("OP absorption rate constant ka (1/day)") # Table 1: ka = 1.01 /h
    lkmet_oselcarb <- fixed(log(0.684 * 24))
    label("OP->OC conversion rate constant kf (1/day)") # Table 1: kf = 0.684 /h
    lkel_oselcarb <- fixed(log(0.136 * 24))
    label("OC elimination rate constant ke (1/day)") # Table 1: ke = 0.136 /h

    # ==================================================================
    # Drug effect (Equation 4). EC50S is varied per scenario (0.5, 10, 35);
    # default 10. EC50R = ec50r_ratio * EC50S (Gubareva et al. 2001: 400x;
    # the paper also explores 200x). Same arbitrary units as the OC pool.
    # ==================================================================
    lec50s <- fixed(log(10))
    label("OC concentration giving 50% antiviral efficacy against the sensitive strain, EC50S (uM)") # Section 2.1: EC50S in {0.5, 10, 35} uM
    ec50r_ratio <- fixed(400)
    label("EC50R / EC50S ratio for the resistant strain (unitless)") # Section 2.2: EC50R = 400 x EC50S (200x also explored)

    # ==================================================================
    # IAV-Sp model parameters (Equations 5-12). Table 1 median values,
    # estimated from adult mice by Smith et al. 2013 (mu from Hayden 2001).
    # ==================================================================
    lkinfect <- fixed(log(2.8e-6))
    label("Virus infectivity beta ((TCID50/mL)^-1*day^-1)") # Table 1: beta = 2.8e-6
    lk_eclipse_infected <- fixed(log(4.0))
    label("Eclipse-phase transition rate k (1/day)") # Table 1: k = 4.0
    lkdeath_infected <- fixed(log(0.89))
    label("Productively-infected cell clearance rate delta (1/day)") # Table 1: delta = 0.89
    lprod_virus <- fixed(log(25.1))
    label("Viral replication rate p ((TCID50/mL)*day^-1)") # Table 1: p = 25.1
    lkel_virus <- fixed(log(28.4))
    label("Viral clearance rate c (1/day)") # Table 1: c = 28.4
    lkkill_infected_bacteria <- fixed(log(5.2e-10))
    label("Bacterial toxicity rate on infected cells eta ((CFU/mL)^-1*day^-1)") # Table 1: eta = 5.2e-10
    lf_virus_resistant <- fixed(log(2e-6))
    label("Resistant-virus appearance probability mu (unitless)") # Table 1: mu = 2e-6 (Hayden 2001)
    lslope_virus_popmax <- fixed(log(1.2e-8))
    label("Virus-driven increase in bacterial carrying capacity phi ((TCID50/mL)^-1)") # Table 1: phi = 1.2e-8
    limax_virus_phagocytosis <- fixed(log(0.87))
    label("Maximal virus-driven decrease in phagocytosis rate psi (unitless)") # Table 1: psi = 0.87
    lfeedback_bacteria_virus <- fixed(log(1.2e-3))
    label("Positive bacterial feedback on viral replication a ((CFU/mL)^-0.5)") # Table 1: a = 1.2e-3 (unit CFU mL^-z, z = 0.5)
    lkgrow_bacteria <- fixed(log(27))
    label("Bacterial logistic growth rate m (1/day)") # Table 1: m = 27
    lpopmax <- fixed(log(2.3e8))
    label("Pneumococcus carrying capacity KB (CFU/mL)") # Table 1: KB = 2.3e8
    lic50_virus_phagocytosis <- fixed(log(1.8e3))
    label("Half-saturation constant for virus-driven phagocytosis decrease KPV (TCID50/mL)") # Table 1: KPV = 1.8e3
    lkphag_macrophage <- fixed(log(1.35e-4))
    label("Maximum macrophage phagocytosis rate gammaM (cell^-1*day^-1)") # Table 1: gammaM = 1.35e-4
    n_phago <- fixed(5.0)
    label("Maximum bacteria phagocytosed per macrophage n (CFU/mL/cell)") # Table 1: n = 5.0
    z_feedback <- fixed(0.5)
    label("Non-linearity order of the bacterial feedback z (unitless)") # Table 1: z = 0.5

    # ==================================================================
    # Assumed constant not tabulated by Boianelli 2016: alveolar-macrophage
    # quasi-steady-state count MA*, from the upstream Smith et al. 2013
    # Table 1 (MA = 1e6 cells). Required by the phagocytosis term of
    # Equation 12 (it cannot be absorbed into gammaM because B^2 appears
    # alone in the denominator).
    # ==================================================================
    ma_star <- fixed(1e6)
    label("Alveolar-macrophage quasi-steady-state count MA* (cells)") # Smith 2013 Table 1: MA = 1e6

    # Initial uninfected target epithelial cells (Section 2.2).
    target0 <- fixed(1e7)
    label("Initial uninfected target lung epithelial cells U(0) (cells)") # Section 2.2: U(0) = 1e7
  })

  model({
    ka <- exp(lka)
    kmet_oselcarb <- exp(lkmet_oselcarb)
    kel_oselcarb <- exp(lkel_oselcarb)
    ec50s <- exp(lec50s)
    ec50r <- ec50r_ratio * ec50s
    kinfect <- exp(lkinfect)
    k_eclipse_infected <- exp(lk_eclipse_infected)
    kdeath_infected <- exp(lkdeath_infected)
    prod_virus <- exp(lprod_virus)
    c_vir <- exp(lkel_virus)
    kkill_infected_bacteria <- exp(lkkill_infected_bacteria)
    f_virus_resistant <- exp(lf_virus_resistant)
    slope_virus_popmax <- exp(lslope_virus_popmax)
    imax_virus_phagocytosis <- exp(limax_virus_phagocytosis)
    feedback_bacteria_virus <- exp(lfeedback_bacteria_virus)
    kgrow_bacteria <- exp(lkgrow_bacteria)
    popmax <- exp(lpopmax)
    ic50_virus_phagocytosis <- exp(lic50_virus_phagocytosis)
    kphag_macrophage <- exp(lkphag_macrophage)
    n <- n_phago
    z <- z_feedback

    # ------------------------------------------------------------------
    # Oseltamivir PK (Equations 1-3): depot G -> systemic OP -> OC.
    # The model carries no OP/OC volume, so the OC state is used directly
    # as the effect-site concentration driving the saturating efficacy.
    # ------------------------------------------------------------------
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kmet_oselcarb * central
    d/dt(central_oselcarb) <- kmet_oselcarb * central - kel_oselcarb * central_oselcarb
    oc <- central_oselcarb

    # Time-varying antiviral efficacies (Equation 4).
    eps_s <- oc / (ec50s + oc)
    eps_r <- oc / (ec50r + oc)

    # Total free virus; bacterial feedback on viral replication (1 + a*B^z).
    v_total <- virus + virus_resistant
    repl_feedback <- 1 + feedback_bacteria_virus * bacteria^z

    # ------------------------------------------------------------------
    # IAV-Sp coinfection dynamics (Equations 5-12). U = target,
    # I1 = eclipse, I2 = infected, J1 = eclipse_resistant,
    # J2 = infected_resistant, V = virus, VR = virus_resistant, B = bacteria.
    # ------------------------------------------------------------------
    d/dt(target) <- -kinfect * target * v_total
    d/dt(eclipse) <- kinfect * target * virus - k_eclipse_infected * eclipse - kkill_infected_bacteria * bacteria * eclipse
    d/dt(infected) <- k_eclipse_infected * eclipse - kdeath_infected * infected - kkill_infected_bacteria * bacteria * infected
    d/dt(eclipse_resistant) <- kinfect * target * virus_resistant - k_eclipse_infected * eclipse_resistant - kkill_infected_bacteria * bacteria * eclipse_resistant
    d/dt(infected_resistant) <- k_eclipse_infected * eclipse_resistant - kdeath_infected * infected_resistant - kkill_infected_bacteria * bacteria * infected_resistant
    d/dt(virus) <- (1 - f_virus_resistant) * prod_virus * repl_feedback * (1 - eps_s) * infected - c_vir * virus
    d/dt(virus_resistant) <- f_virus_resistant * prod_virus * repl_feedback * ((1 - eps_s) * infected + (1 - eps_r) * infected_resistant) - c_vir * virus_resistant

    # Phagocytosis (Equation 12): saturating in B, reduced by virus. The
    # n^2*MA* term appears in both numerator and denominator.
    phago <- kphag_macrophage * (n^2 * ma_star) / (n^2 * ma_star + bacteria^2) * bacteria *
      (1 - imax_virus_phagocytosis * v_total / (v_total + ic50_virus_phagocytosis))
    d/dt(bacteria) <- kgrow_bacteria * bacteria * (1 - bacteria / (popmax * (1 + slope_virus_popmax * v_total))) - phago

    target(0) <- target0

    # Outputs for the validation vignette (no residual error is reported).
    log10_virus <- log10(v_total + 1)
    log10_bacteria <- log10(bacteria + 1)
  })
}
