Whaler_2025_anthrax_guineapig <- function() {
  description <- paste(
    "QSP. Preclinical (guinea pig, Hartley). Mean-field ODE form of the Whaler 2025",
    "mechanistic within-host model of inhalational anthrax, calibrated to guinea-pig",
    "data (Whaler 2025 Fig 1, Table 2 guinea-pig column, and the mean-field system",
    "printed in Methods 'Mathematical model'). Inhaled Bacillus anthracis spores",
    "deposit in the lung airways with probability phi_deposit; deposited spores leave",
    "the airways at rate k_spore_removal and a fraction phi_rupture of them infect a",
    "phagocyte that migrates to the draining lymph nodes and ruptures. The",
    "migration-and-rupture delay is Erlang(3, k_rupture), encoded as the",
    "phagocyte1-phagocyte3 chain, and each rupture releases rupture_size CFU on",
    "average. Extracellular bacteria grow logistically in the lymph nodes, are killed",
    "at rate kdeath_lnode, and once the lymph-node load passes threshold_migration",
    "they migrate into the circulation, where they again grow logistically and are",
    "removed into organs. This is the species for which the protective-antigen (PA)",
    "sub-model of Eq (4) was calibrated: bacteria in both compartments produce free",
    "PA at rate k_production_protective_antigen, PA is lost by degradation and host",
    "cell binding at rate kdeg_protective_antigen, and it moves between compartments",
    "at the same rates as the bacteria. Four parameters that the lymph-node data",
    "could not identify were held at the rabbit posterior medians of",
    "Whaler_2025_anthrax_rabbit. The same parameters give the paper's mechanistic",
    "exponential dose-response model (Eqs 5-6) as the prob_infection_established",
    "output, driven by the inhaled dose carried in the DOSE covariate. The published",
    "model is a hybrid continuous-time Markov chain / ODE model simulated with the",
    "Gillespie algorithm; what is packaged here is its mean-field ODE limit, which",
    "the authors themselves use once bacteria reach the circulation, so it describes",
    "the expected time course and not the stochastic spread between individuals.",
    "No between-subject variability and no residual error: the model was calibrated",
    "by Approximate Bayesian Computation Sequential Monte Carlo and the values below",
    "are marginal posterior medians."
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

  # Spores, infected phagocytes, the two bacterial pools and the two
  # protective-antigen pools are the paper's own mechanistic states.
  paper_specific_compartments <- c(
    "spore_airway",
    "phagocyte1",
    "phagocyte2",
    "phagocyte3",
    "bacteria_lnode",
    "bacteria_central",
    "protective_antigen_lnode",
    "protective_antigen_central"
  )
  paper_specific_parameters <- c(
    "capacity_central",
    "capacity_lnode",
    "k_migration_central",
    "k_migration_lnode",
    "k_production_protective_antigen",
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
    concentration = "CFU for the bacterial states; ng for the protective-antigen states; counts for the spore and phagocyte states; probability in 0 to 1 for prob_infection_established"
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
        "set used a dose of 2e7 spores (Savransky 2013), and the dose-response",
        "data set spanned 6.4e3 to 7.7e5 spores."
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
      analyte = "Extracellular vegetative Bacillus anthracis in the draining lymph nodes",
      units = "CFU",
      specimen = "lymph",
      verified = TRUE
    ),
    bacteria_central = list(
      analyte = "Extracellular vegetative Bacillus anthracis in the circulation",
      units = "CFU",
      specimen = "whole blood",
      verified = TRUE
    ),
    protective_antigen_lnode = list(
      analyte = "Free Bacillus anthracis protective antigen in the draining lymph nodes",
      units = "ng",
      specimen = "lymph",
      verified = TRUE
    ),
    protective_antigen_central = list(
      analyte = "Free Bacillus anthracis protective antigen in the circulation",
      units = "ng",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "guinea pig (Hartley)",
    n_subjects = 667L,
    n_studies = 2L,
    weight_range = "635 to 874 g in the bacterial-time-course study",
    disease_state = "Inhalational anthrax after nose-only aerosol exposure to Bacillus anthracis spores (Ames strain in the time-course study; Ames and M36 strains in the dose-response data)",
    dose_range = "2e7 spores in the bacterial-time-course study; 6.4e3 to 7.7e5 spores across the dose-response groups",
    sampling = "Bacterial CFU and protective antigen in blood at 24, 30, 36, 48 and 72 h after exposure (4 animals scheduled per time point); mortality as the dose-response endpoint",
    regions = "United States",
    notes = paste(
      "Two data sets were fitted simultaneously. Time course: 20 guinea pigs from",
      "Savransky 2013 (Whaler 2025 Table 5); CFU/mL and PA ng/mL were converted to",
      "whole-circulation totals with a blood volume of 57 mL (75 mL/kg x 0.7545 kg).",
      "The lower limits of detection were 100 CFU/mL and 1.3 ng/mL, that is 5.7e3 CFU",
      "and 74.1 ng in the whole circulation. Dose-response: 647 guinea pigs in 33",
      "exposure groups from Gutting 2015 (Whaler 2025 Fig 6). The dose-response",
      "endpoint was death, which the paper treats as equivalent to established",
      "infection in the absence of treatment."
    )
  )

  ini({
    # ---- Lung airways ----
    prob_deposition_lung <- fixed(0.3)
    label("Probability that an inhaled spore is deposited in the lungs (unitless)") # Table 2, guinea-pig column, bold (fixed); Results 'Guinea-pig model calibration', from the Gutting 2015 deposition estimate
    k_spore_removal <- fixed(0.0735)
    label("Rate of removal of deposited spores from the lung airways (1/h)") # Table 2, guinea-pig column, bold (fixed); Results 'Guinea-pig model calibration', carried over from the rabbit model
    prob_rupture_lnode <- 3.8e-5
    label("Probability that a deposited spore infects a phagocyte that ruptures in the lymph nodes (unitless)") # Table 2, guinea-pig column: q = 3.8e-5 (2.8e-5, 5.2e-5)
    k_rupture <- fixed(0.02)
    label("Rate parameter of the Erlang(3) time from phagocytosis to rupture in the lymph nodes (1/h)") # Table 2, guinea-pig column, bold (fixed); Results 'Guinea-pig model calibration': delta fixed at the rabbit posterior median of 0.02

    # ---- Lymph nodes ----
    rupture_size <- fixed(1.6)
    label("Mean of the geometric rupture-size distribution (CFU)") # Table 2, guinea-pig column, bold (fixed); Results 'Guinea-pig model calibration', from the intracellular model of Williams 2021
    kgrow_lnode <- fixed(1.49)
    label("Logistic growth rate of extracellular bacteria in the lymph nodes (1/h)") # Table 2, guinea-pig column, bold (fixed); Results 'Guinea-pig model calibration': lambda_LN fixed at the rabbit posterior median of 1.49
    kdeath_lnode <- 4.1e-1
    label("Killing rate of extracellular bacteria in the lymph nodes (1/h)") # Table 2, guinea-pig column: mu_LN = 4.1e-1 (3.4e-4, 7.3e-1)
    capacity_lnode <- fixed(1e9)
    label("Carrying capacity for logistic growth in the lymph nodes (CFU)") # Table 2, guinea-pig column, bold (fixed): K_LN = 1e9
    threshold_migration <- 182
    label("Lymph-node bacterial load above which migration into the circulation starts (CFU)") # Table 2, guinea-pig column: M = 182 (16, 6.7e3)
    k_migration_lnode <- fixed(0.24)
    label("Migration rate of bacteria and protective antigen from the lymph nodes into the circulation (1/h)") # Table 2, guinea-pig column, bold (fixed); Results 'Guinea-pig model calibration': m_LN fixed at the rabbit posterior median of 0.24

    # ---- Circulation ----
    kgrow_central <- 4.2e-1
    label("Logistic growth rate of extracellular bacteria in the circulation (1/h)") # Table 2, guinea-pig column: lambda_C = 4.2e-1 (1.2e-1, 1.9)
    capacity_central <- fixed(1e11)
    label("Carrying capacity for logistic growth in the circulation (CFU)") # Table 2, guinea-pig column, bold (fixed): K_C = 1e11
    k_migration_central <- 4.0e-1
    label("Removal rate of bacteria and protective antigen from the circulation into organs (1/h)") # Table 2, guinea-pig column: m_C = 4.0e-1 (1.2e-1, 2.7)

    # ---- Protective antigen ----
    k_production_protective_antigen <- 3.1e-4
    label("Production rate of free protective antigen per bacterial CFU (ng/(CFU*h))") # Table 2, guinea-pig column: beta = 3.1e-4 (7.7e-6, 2.3e-2)
    kdeg_protective_antigen <- 6.1e-2
    label("Removal rate of free protective antigen by degradation and host cell binding (1/h)") # Table 2, guinea-pig column: mu_T = 6.1e-2 (1.7e-3, 3.4)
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

    # Protective antigen, Eq (4). The migration terms carry no threshold
    # indicator, exactly as printed.
    d/dt(protective_antigen_lnode) <-
      k_production_protective_antigen * bacteria_lnode -
      (kdeg_protective_antigen + k_migration_lnode) * protective_antigen_lnode
    d/dt(protective_antigen_central) <-
      k_migration_lnode * protective_antigen_lnode +
      k_production_protective_antigen * bacteria_central -
      (kdeg_protective_antigen + k_migration_central) * protective_antigen_central

    # Mean of the Binomial(DOSE, phi_deposit) number of spores deposited in the
    # airways at t = 0 (Methods 'Mathematical model').
    spore_airway(0) <- prob_deposition_lung * DOSE
  })
}
