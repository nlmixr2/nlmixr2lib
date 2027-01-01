Tarek_2020_hydroxychloroquine_qsp <- function() {
  description <- paste(
    "QSP (within-host viral dynamics). Target-cell-limited model with an",
    "eclipse phase for early-stage SARS-CoV-2 nasopharyngeal infection",
    "under hydroxychloroquine treatment (Tarek and Savarino 2020). Adapted",
    "from the Best et al. (2017) and Goncalves et al. (2020) four-state ODE",
    "system with two hydroxychloroquine-specific extensions: (1) a dual",
    "antiviral mechanism in which constant drug efficacy eps blocks both",
    "viral entry via (1 - eps)*beta*V*T (Equations 1a-1b) and post-entry",
    "viral production via (1 - eps/2)*p*I2 (Equation 3), and (2) an",
    "immunomodulatory multiplier fold_delta on the productively infected",
    "cell death rate delta (default fold_delta = 1 gives delta = 0.55 /day",
    "as in Figure 1; fold_delta = 3 gives delta = 1.65 /day to represent",
    "enhanced CD8+ T-cell killing as in Figure 2). Four ODE states:",
    "uninfected target cells 'target' (T), latently infected eclipse-phase",
    "cells 'eclipse' (I1), productively infected cells 'infected' (I2), and",
    "free virions 'virus' (V). Deterministic simulation model with no PK",
    "compartment, no IIV, and no residual error: constant efficacy scenarios",
    "(eps = 0 untreated; 0.33 and 0.70 for 400 mg/day plasma and whole",
    "blood; 0.623 and 0.78 for 600 mg/day plasma and whole blood), immune",
    "enhancement (fold_delta = 1 or 3), initial inoculum (V0 = 1, 1e3, or",
    "1e6), and sensitivity values (p = 2000; beta = 0.55) are supplied by",
    "overriding parameters at simulation time. The eclipse-phase state is",
    "declared paper-specific via paper_specific_compartments, matching",
    "Dodds_2021_covid19_viralkinetic and Agyeman_2022_covid19_tcle_gastine.",
    sep = " "
  )
  reference <- paste(
    "Tarek M, Savarino A. Pharmacokinetic Basis of the Hydroxychloroquine",
    "Response in COVID-19: Implications for Therapy and Prevention.",
    "Eur J Drug Metab Pharmacokinet. 2020;45(6):715-723.",
    "doi:10.1007/s13318-020-00640-6",
    sep = " "
  )
  vignette <- "Tarek_2020_hydroxychloroquine_qsp"

  paper_specific_compartments <- c("eclipse")

  paper_specific_parameters <- c("fold_delta", "lk_eclipse_infected")
  units <- list(
    time = "day",
    dosing = "no dosing (simulation-only viral dynamics model; constant antiviral efficacy eps and infected-cell death multiplier fold_delta supplied as parameter overrides)",
    concentration = "dimensionless viral load population scale (initial inoculum V0 reported in copies/mL); cells for target, eclipse and infected compartments"
  )

  covariateData <- list()

  compartmentData <- list(
    target = list(
      analyte = "uninfected nasopharyngeal target cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "latently (eclipse-phase) infected nasopharyngeal cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected nasopharyngeal cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "SARS-CoV-2 viral population (free virions)",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "Not reported (deterministic in silico simulation model).",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Early-stage COVID-19 (SARS-CoV-2 infection confined to the",
      "nasopharyngeal cavity, assumed volume 30 mL containing 4e8 target",
      "cells, i.e., 1.33e7 cells/mL)."
    ),
    dose_range = paste(
      "No explicit PK dosing; constant antiviral efficacy eps represents",
      "hydroxychloroquine 400 mg/day (200 mg BID: eps = 0.33 plasma, 0.70",
      "whole blood) and 600 mg/day (200 mg TID: eps = 0.623 plasma, 0.78",
      "whole blood), compared with untreated baseline (eps = 0)."
    ),
    regions = "Not applicable (in silico simulation study).",
    notes = paste(
      "Tarek and Savarino (2020) did not fit individual patient data; all",
      "parameters are deterministic simulation inputs compiled from prior",
      "viral-kinetics and clinical-pharmacology publications (Best 2017,",
      "Goncalves 2020, Baccam 2006, Li 2020, Kim 2020, Chang 2020, Yen 2006,",
      "Accapezzato 2005, Morita 2016, Carlsson 2020, Gautret 2020, and",
      "Savarino 2006)."
    )
  )

  ini({
    # Initial conditions. T(0) and V(0) are stated in Methods; I1(0) = 0.5 and
    # I2(0) = 2 are printed in every subplot parameter header of Figures 1, 2
    # and S1-S4.
    ltarget0 <- fixed(log(4e8))
    label("Initial uninfected nasopharyngeal target cells T(0) (cells)")  # Methods 'A Mathematical Model for Viral Dynamics': T = 4e8; Figs 1-2 headers: T=400000000.0
    lrbase_eclipse <- fixed(log(0.5))
    label("Initial eclipse-phase infected cells I1(0) (cells)")  # Figs 1, 2, S1-S4 subplot headers: I1=0.5 (not stated in prose)
    lrbase_infected <- fixed(log(2))
    label("Initial productively infected cells I2(0) (cells)")  # Figs 1, 2, S1-S4 subplot headers: I2=2 (not stated in prose)
    lvirus0 <- fixed(log(1))
    label("Initial viral inoculum V(0); paper also simulates 1e3 and 1e6 (copies/mL)")  # Methods: V0 at {1^1, 10^3, 10^6} copies/mL; Figs 1-2 headers: V=1, 1000, 1000000

    # Structural viral-dynamics rate constants (Methods + Figs 1-2 headers).
    lkinfect <- fixed(log(0.00824))
    label("Virus-target-cell encounter infection rate constant beta; paper also simulates 0.55 ((copies/mL)^-1*day^-1)")  # Figs 1-2 headers: b=0.00824 (caption prints 8.24 x 10e-3); Figs S3-S4: b=0.55
    lk_eclipse_infected <- fixed(log(1))
    label("Eclipse-to-productive transition rate constant k (1/day)")  # Methods: k = 1/day; Figs 1-2 headers: k=1
    lkdeath_infected <- fixed(log(0.55))
    label("Baseline death rate constant of productively infected cells delta (1/day)")  # Methods: delta = 0.55/day (Goncalves 2020); Fig 1 headers: d=0.55 (Fig 1 caption misprints 1.65/day)
    lprod_virus <- fixed(log(20000))
    label("Baseline viral production rate constant p per productively infected cell; paper also simulates 2000 (1/day)")  # Methods: p = 20,000/day; Figs 1-2 headers: p=20000; Figs S1-S2: p=2000
    lkel_virus <- fixed(log(12))
    label("Free-virion clearance rate constant c (1/day)")  # Methods: c = 12/day (Chang 2020); Figs 1-2 headers: c=12

    # Hydroxychloroquine intervention parameters. Defaults reproduce the
    # untreated baseline (Fig 1, row 1). Override eps in {0.33, 0.623, 0.70,
    # 0.78} and fold_delta = 3 (delta = 1.65 /day) to reproduce Figs 1 and 2.
    efficacy <- fixed(0)
    label("Constant antiviral efficacy of hydroxychloroquine; paper simulates 0, 0.33, 0.623, 0.70, 0.78 (fraction)")  # Methods 'Calculation of Antiviral Efficacy' and Figs 1-2 headers: eps=0.0, 0.33, 0.623, 0.7, 0.78
    fold_delta <- fixed(1)
    label("Immunomodulatory multiplier on infected-cell death rate delta; 1 baseline, 3 CD8+ T-cell enhancement (unitless)")  # Methods 'Modeling the Death Rate of Infected Cells': delta increased threefold (0.55 -> 1.65 /day in Fig 2)
  })

  model({
    # Back-transform structural parameters
    target0 <- exp(ltarget0)
    rbase_eclipse <- exp(lrbase_eclipse)
    rbase_infected <- exp(lrbase_infected)
    virus0 <- exp(lvirus0)
    kinfect <- exp(lkinfect)
    k_eclipse_infected <- exp(lk_eclipse_infected)
    kdeath_infected <- exp(lkdeath_infected) * fold_delta
    prod_virus <- exp(lprod_virus)
    kel_virus <- exp(lkel_virus)

    # Equations 1a-1c and Equation 3 (Methods): target-cell-limited viral
    # dynamics with eclipse phase and dual antiviral mechanism of action
    # (entry inhibition 1 - eps and post-entry production inhibition 1 - eps/2).
    d/dt(target) <- -(1 - efficacy) * kinfect * virus * target
    d/dt(eclipse) <- (1 - efficacy) * kinfect * virus * target - k_eclipse_infected * eclipse
    d/dt(infected) <- k_eclipse_infected * eclipse - kdeath_infected * infected
    d/dt(virus) <- (1 - efficacy / 2) * prod_virus * infected - kel_virus * virus

    # Initial conditions (Methods and Figs 1, 2, S1-S4 panel headers)
    target(0) <- target0
    eclipse(0) <- rbase_eclipse
    infected(0) <- rbase_infected
    virus(0) <- virus0

    # Derived observables: log10 viral load (with 1e-12 floor) and fraction of
    # target cells remaining uninfected.
    log10_viral_load <- log10(virus + 1e-12)
    frac_target <- target / target0
  })
}
