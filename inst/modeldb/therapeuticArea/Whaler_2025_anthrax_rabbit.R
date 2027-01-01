Whaler_2025_anthrax_rabbit <- function() {
  description <- paste(
    "QSP. Preclinical (New Zealand white rabbit). Mean-field ODE form of the",
    "Whaler 2025 mechanistic within-host model of inhalational anthrax, calibrated",
    "to rabbit data (Whaler 2025 Fig 1, Table 2 rabbit column, and the mean-field",
    "system printed in Methods 'Mathematical model'). Inhaled Bacillus anthracis",
    "spores deposit in the lung airways with probability phi_deposit; deposited",
    "spores leave the airways at rate k_spore_removal and a fraction phi_rupture of",
    "them infect a phagocyte that migrates to the draining lymph nodes and ruptures.",
    "The migration-and-rupture delay is Erlang(3, k_rupture), encoded as the",
    "phagocyte1-phagocyte3 chain, and each rupture releases rupture_size CFU on",
    "average. Extracellular bacteria grow logistically in the lymph nodes, are killed",
    "at rate kdeath_lnode, and once the lymph-node load passes threshold_migration",
    "they migrate into the circulation, where they again grow logistically and are",
    "removed into organs. The same parameters give the paper's mechanistic",
    "exponential dose-response model (Eqs 5-6) as the prob_infection_established",
    "output, driven by the inhaled dose carried in the DOSE covariate. The published",
    "model is a hybrid continuous-time Markov chain / ODE model simulated with the",
    "Gillespie algorithm; what is packaged here is its mean-field ODE limit, which",
    "the authors themselves use once bacteria reach the circulation, so it describes",
    "the expected time course and not the stochastic spread between individuals.",
    "The protective-antigen sub-model of Fig 1 is not included here because its two",
    "parameters were not estimated for rabbits; it is packaged in",
    "Whaler_2025_anthrax_guineapig. No between-subject variability and no residual",
    "error: the model was calibrated by Approximate Bayesian Computation",
    "Sequential Monte Carlo and the values below are marginal posterior medians."
  )
  reference <- paste(
    "Whaler B, Lythe G, Gillard JJ, Laws TR, Lopez-Garcia M. (2025).",
    "Mechanistic within-host mathematical model of inhalational anthrax.",
    "PLoS Comput Biol 21(9):e1013439. doi:10.1371/journal.pcbi.1013439.",
    "PMCID: PMC12459799.",
    "Mean-field ODE system and dose-response Eqs (5)-(6) cross-checked against the",
    "authors' deposited Python code (github.com/Bevelynn/within-host-anthrax-model,",
    "animal_model.py and animal_calibration_visualiser.py)."
  )
  vignette <- "Whaler_2025_anthrax"

  # Spores, infected phagocytes and the two bacterial pools are the paper's own
  # mechanistic states; none has a canonical analogue.
  paper_specific_compartments <- c(
    "spore_airway",
    "phagocyte1",
    "phagocyte2",
    "phagocyte3",
    "bacteria_lnode",
    "bacteria_central"
  )
  paper_specific_parameters <- c(
    "capacity_central",
    "capacity_lnode",
    "k_migration_central",
    "k_migration_lnode",
    "k_rupture",
    "k_spore_removal",
    "prob_deposition_lung",
    "prob_rupture_lnode",
    "rupture_size",
    "threshold_migration"
  )

  # The inhaled dose enters as an initial condition, not as a dose record: the
  # paper samples the deposited spore count as Binomial(DOSE, phi_deposit) and
  # the mean-field system starts from its mean.
  dosing <- character(0)

  units <- list(
    time = "h",
    dosing = "spores (inhaled dose of Bacillus anthracis spores, supplied as the DOSE covariate)",
    concentration = "CFU for the bacterial states; counts for the spore and phagocyte states; probability in 0 to 1 for prob_infection_established"
  )

  covariateData <- list(
    DOSE = list(
      description = "Inhaled dose of Bacillus anthracis spores the animal was exposed to",
      units = "spores",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Use case (b) of the DOSE register entry: the dose enters the model",
        "directly, both as the initial airway spore burden (phi_deposit * DOSE,",
        "the mean of the Binomial(DOSE, phi_deposit) deposition in Methods",
        "'Mathematical model') and inside the exponential dose-response",
        "expression of Eqs (5)-(6). Time-fixed per animal. The calibration data",
        "set used a mean inhaled dose of 4.428e7 spores (Gutting 2012), and the",
        "dose-response data set spanned 98 to 8.276e6 spores."
      ),
      source_name = "D (Methods, Eq (6))"
    )
  )

  compartmentData <- list(
    spore_airway = list(
      analyte = "Bacillus anthracis spores deposited in the lung airways",
      units = "spores",
      specimen = "tissue",
      verified = TRUE
    ),
    phagocyte1 = list(
      analyte = "Spore-infected phagocytes, stage 1 of the Erlang(3) migration-and-rupture delay",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    phagocyte2 = list(
      analyte = "Spore-infected phagocytes, stage 2 of the Erlang(3) migration-and-rupture delay",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    phagocyte3 = list(
      analyte = "Spore-infected phagocytes, stage 3 of the Erlang(3) migration-and-rupture delay",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    bacteria_lnode = list(
      analyte = "Extracellular vegetative Bacillus anthracis in the tracheo-bronchial lymph nodes",
      units = "CFU",
      specimen = "lymph",
      verified = TRUE
    ),
    bacteria_central = list(
      analyte = "Extracellular vegetative Bacillus anthracis in the circulation",
      units = "CFU",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "rabbit (New Zealand white)",
    n_subjects = 117L,
    n_studies = 2L,
    disease_state = "Inhalational anthrax after nose-only or whole-body aerosol exposure to Bacillus anthracis Ames spores",
    dose_range = "Mean inhaled dose 4.428e7 spores in the bacterial-time-course study; 98 to 8.276e6 spores across the twelve dose-response groups",
    sampling = "Bacterial CFU in the pooled tracheo-bronchial lymph nodes and in blood at 1, 6, 12, 24 and 36 h after exposure (4 to 10 animals sacrificed per time point); mortality as the dose-response endpoint",
    regions = "United States",
    notes = paste(
      "Two data sets were fitted simultaneously. Time course: 34 rabbits from",
      "Gutting 2012 (Whaler 2025 Table 4); blood CFU were converted from CFU/mL to",
      "whole-circulation totals with 56 mL blood per kg body weight. Dose-response:",
      "83 rabbits in twelve exposure groups from Gutting 2015 (Whaler 2025 Fig 3).",
      "The dose-response endpoint was death, which the paper treats as equivalent to",
      "established infection in the absence of treatment."
    )
  )

  ini({
    # ---- Lung airways ----
    prob_deposition_lung <- fixed(0.092)
    label("Probability that an inhaled spore is deposited in the lungs (unitless)") # Table 2, rabbit column, bold (fixed); Methods 'Rabbit model calibration', from Gutting 2014 deposition estimate
    k_spore_removal <- fixed(0.0735)
    label("Rate of removal of deposited spores from the lung airways (1/h)") # Table 2, rabbit column, bold (fixed); Methods 'Rabbit model calibration': rho = kc + kp = 0.0628 + 0.0107
    prob_rupture_lnode <- 7.4e-5
    label("Probability that a deposited spore infects a phagocyte that ruptures in the lymph nodes (unitless)") # Table 2, rabbit column: q = 7.4e-5 (5.4e-5, 1.0e-4)
    k_rupture <- 2.0e-2
    label("Rate parameter of the Erlang(3) time from phagocytosis to rupture in the lymph nodes (1/h)") # Table 2, rabbit column: delta = 2.0e-2 (1.6e-2, 2.4e-2)

    # ---- Lymph nodes ----
    rupture_size <- fixed(1.6)
    label("Mean of the geometric rupture-size distribution (CFU)") # Table 2, rabbit column, bold (fixed); Methods 'Rabbit model calibration', from the intracellular model of Williams 2021
    kgrow_lnode <- 1.49
    label("Logistic growth rate of extracellular bacteria in the lymph nodes (1/h)") # Table 2, rabbit column: lambda_LN = 1.49 (1.04, 2.53)
    kdeath_lnode <- 7.3e-3
    label("Killing rate of extracellular bacteria in the lymph nodes (1/h)") # Table 2, rabbit column: mu_LN = 7.3e-3 (1.7e-4, 2.7e-1)
    capacity_lnode <- fixed(1e9)
    label("Carrying capacity for logistic growth in the lymph nodes (CFU)") # Table 2, rabbit column, bold (fixed): K_LN = 1e9
    threshold_migration <- 467
    label("Lymph-node bacterial load above which migration into the circulation starts (CFU)") # Table 2, rabbit column: M = 467 (21, 1.3e4)
    k_migration_lnode <- 2.4e-1
    label("Migration rate of bacteria from the lymph nodes into the circulation (1/h)") # Table 2, rabbit column: m_LN = 2.4e-1 (9.5e-3, 1.1)

    # ---- Circulation ----
    kgrow_central <- fixed(0.17)
    label("Logistic growth rate of extracellular bacteria in the circulation (1/h)") # Table 2, rabbit column, bold (fixed); Methods 'Rabbit model calibration': estimated from B. anthracis growth in rabbit sera
    capacity_central <- fixed(1e11)
    label("Carrying capacity for logistic growth in the circulation (CFU)") # Table 2, rabbit column, bold (fixed): K_C = 1e11
    k_migration_central <- 1.4
    label("Removal rate of bacteria from the circulation into organs (1/h)") # Table 2, rabbit column: m_C = 1.4 (1.9e-1, 7.1)
  })

  model({
    # ---- Mechanistic dose-response, Methods 'Dose-response relationship' ----
    # Probability that a newly released bacterium is killed before it replicates
    # (Eq (5) preamble); r is the probability that one inhaled spore establishes
    # an infection and I(D) = 1 - exp(-r * D) is Eq (6).
    frac_death_lnode <- kdeath_lnode / (kdeath_lnode + kgrow_lnode)
    r_spore <-
      prob_deposition_lung * prob_rupture_lnode * rupture_size * (1 - 2 * frac_death_lnode) /
        (rupture_size * (1 - 2 * frac_death_lnode) + frac_death_lnode)
    prob_infection_established <- 1 - exp(-r_spore * DOSE)

    # ---- Migration switch, the indicator 1_{B_LN > M} of Table 3 ----
    if (bacteria_lnode > threshold_migration) {
      migration_on <- 1
    } else {
      migration_on <- 0
    }

    # ---- Mean-field ODE system, Methods 'Mathematical model' ----
    d/dt(spore_airway) <- -k_spore_removal * spore_airway
    d/dt(phagocyte1) <- prob_rupture_lnode * k_spore_removal * spore_airway - k_rupture * phagocyte1
    d/dt(phagocyte2) <- k_rupture * (phagocyte1 - phagocyte2)
    d/dt(phagocyte3) <- k_rupture * (phagocyte2 - phagocyte3)
    d/dt(bacteria_lnode) <-
      k_rupture * rupture_size * phagocyte3 +
      kgrow_lnode * bacteria_lnode * (1 - bacteria_lnode / capacity_lnode) -
      (kdeath_lnode + migration_on * k_migration_lnode) * bacteria_lnode
    d/dt(bacteria_central) <-
      migration_on * k_migration_lnode * bacteria_lnode +
      kgrow_central * bacteria_central * (1 - bacteria_central / capacity_central) -
      k_migration_central * bacteria_central

    # Mean of the Binomial(DOSE, phi_deposit) number of spores deposited in the
    # airways at t = 0 (Methods 'Mathematical model').
    spore_airway(0) <- prob_deposition_lung * DOSE
  })
}
