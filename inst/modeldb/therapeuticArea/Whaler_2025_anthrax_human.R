Whaler_2025_anthrax_human <- function() {
  description <- paste(
    "QSP. Simplified human within-host model of inhalational anthrax (Whaler 2025",
    "Fig 7 and Eq (7)), fitted to the incubation periods of 30 autopsy-confirmed",
    "victims of the 1979 Sverdlovsk outbreak. The lymph-node and circulation",
    "compartments of the animal model are merged into one whole-body bacterial pool,",
    "because the human data cannot identify inter-organ dynamics. Inhaled Bacillus",
    "anthracis spores that will eventually be phagocytosed and cause a rupture event",
    "are a fraction phi_rupture of the inhaled dose; they leave the airways at rate",
    "k_spore_removal, the migration-and-rupture delay is Erlang(3, k_rupture) encoded",
    "as the phagocyte1-phagocyte3 chain, and each rupture releases rupture_size CFU",
    "on average. Extracellular bacteria then grow with net rate kgrow_net, written",
    "by the paper as the birth rate kgrow and death rate kdeath recovered from",
    "kgrow_net and frac_death_bacteria through Eq (1). Symptom onset is taken to",
    "occur when the bacterial load reaches threshold_symptom. Alongside the ODEs the",
    "model carries the paper's two closed-form results: the exponential dose-response",
    "probability of Eq (6) as prob_infection_established, and the analytic",
    "approximation of Eq (3) to the cumulative distribution of the incubation period",
    "as prob_symptom_onset, both driven by the inhaled dose in the DOSE covariate.",
    "The published model is a hybrid continuous-time Markov chain / ODE model",
    "simulated with the Gillespie algorithm; what is packaged here is its mean-field",
    "ODE limit, which the authors themselves use once the infection is established,",
    "so the ODE states describe the expected time course and not the stochastic",
    "spread between individuals. No between-subject variability and no residual",
    "error: the model was calibrated by Approximate Bayesian Computation Sequential",
    "Monte Carlo and the values below are marginal posterior medians. The animal",
    "calibrations of the same model family are Whaler_2025_anthrax_rabbit and",
    "Whaler_2025_anthrax_guineapig."
  )
  reference <- paste(
    "Whaler B, Lythe G, Gillard JJ, Laws TR, Lopez-Garcia M. (2025).",
    "Mechanistic within-host mathematical model of inhalational anthrax.",
    "PLoS Comput Biol 21(9):e1013439. doi:10.1371/journal.pcbi.1013439.",
    "PMCID: PMC12459799.",
    "Mean-field ODE system of Eq (7) and the incubation-period approximation of",
    "Eq (3) cross-checked against the authors' deposited Python code",
    "(github.com/Bevelynn/within-host-anthrax-model, human_model.py and",
    "incubation_period_dist_approximation.py)."
  )
  vignette <- "Whaler_2025_anthrax"

  # The airway spore pool and the Erlang rupture-delay chain are the paper's own
  # mechanistic states; the whole-body pool uses the canonical `bacteria`.
  paper_specific_compartments <- c(
    "spore_airway",
    "phagocyte1",
    "phagocyte2",
    "phagocyte3"
  )
  paper_specific_parameters <- c(
    "k_rupture",
    "k_spore_removal",
    "r_spore",
    "rupture_size",
    "threshold_symptom"
  )

  # The inhaled dose enters as an initial condition, not as a dose record: the
  # paper samples the number of rupture-destined spores as
  # Binomial(DOSE, phi_rupture) and the mean-field system starts from its mean.
  dosing <- character(0)

  units <- list(
    time = "h",
    dosing = "spores (inhaled dose of Bacillus anthracis spores, supplied as the DOSE covariate)",
    concentration = "CFU for the bacterial state; counts for the spore and phagocyte states; probability in 0 to 1 for prob_infection_established and prob_symptom_onset"
  )

  covariateData <- list(
    DOSE = list(
      description = "Inhaled dose of Bacillus anthracis spores the individual was exposed to",
      units = "spores",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Use case (b) of the DOSE register entry: the dose enters the model",
        "directly, both as the initial airway burden of rupture-destined spores",
        "(phi_rupture * DOSE, the mean of the Binomial(DOSE, phi_rupture) draw in",
        "Methods 'Simulating human infection from exposure to symptom onset') and",
        "inside the closed-form expressions of Eqs (3) and (6). Time-fixed per",
        "individual. prob_symptom_onset is conditioned on infection becoming",
        "established, so it is undefined at DOSE = 0 and should be read only for",
        "doses large enough that prob_infection_established is clearly non-zero.",
        "Fig 13 of the source uses 1, 10, 100, 1e3, 1e4 and 1e5 inhaled spores;",
        "the Sverdlovsk exposure distribution assumed in the calibration spans",
        "about 1 to 3e4 spores."
      ),
      source_name = "D (Methods, Eqs (3) and (6))"
    )
  )

  compartmentData <- list(
    spore_airway = list(
      analyte = "Bacillus anthracis spores in the lung airways that will eventually be phagocytosed and cause a rupture event",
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
    bacteria = list(
      analyte = "Extracellular vegetative Bacillus anthracis in the whole body",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    disease_state = "Inhalational anthrax after accidental airborne release of Bacillus anthracis spores, Sverdlovsk (now Yekaterinburg), Russia, 2 April 1979; all 30 cases autopsy-confirmed and fatal",
    dose_range = "Not observed; exposures were assumed to follow the atmospheric-dispersion distribution estimated by Wilkening 2006 for their 'Model D', spanning about 1 to 3e4 inhaled spores",
    sampling = "Date of first prodromal symptom (fever, dyspnea, cough, headache, vomiting, chills, weakness, abdominal or chest pain), giving incubation periods of 5 to 40 days with all exposures assumed to have occurred on 2 April",
    regions = "Sverdlovsk, Russia",
    notes = paste(
      "Incubation periods reported by Abramova 1993 for autopsy-confirmed victims.",
      "Some patients may have taken tetracycline as post-exposure prophylaxis with",
      "unknown start date and duration, which the paper flags as a limitation. No",
      "bacterial or toxin measurements exist for this cohort, so the parameters were",
      "identified from the incubation-period distribution alone, under the further",
      "constraint that the model reproduce an ID50 of 8,600 inhaled spores."
    )
  )

  ini({
    # ---- Lung airways and rupture delay ----
    k_spore_removal <- 0.004
    label("Rate of removal of spores from the lung airways (1/h)") # Results 'Towards modelling human incubation periods': posterior median rho = 0.004; Fig 13 caption
    k_rupture <- 0.107
    label("Rate parameter of the Erlang(3) time from phagocytosis to rupture (1/h)") # Fig 13 caption: posterior median delta = 0.107 from Fig 10
    rupture_size <- fixed(1.6)
    label("Mean of the geometric rupture-size distribution (CFU)") # Results 'Towards modelling human incubation periods': 'the mean rupture size was set to R = 1.6 CFU'

    # ---- Extracellular bacterial dynamics ----
    kgrow_net <- 0.217
    label("Net growth rate of extracellular bacteria, sigma = lambda - mu (1/h)") # Methods and Fig 13 caption: posterior median sigma = 0.217 from Fig 10
    frac_death_bacteria <- 0.01
    label("Probability that an extracellular bacterium is killed before replicating, p = mu / (mu + lambda) (unitless)") # Fig 13 caption: p = 0.01, the posterior median from Fig 10

    # ---- Dose-response and symptom-onset assumptions ----
    r_spore <- fixed(8.06e-5)
    label("Probability that one inhaled spore produces a response (unitless)") # Results 'Towards modelling human incubation periods': 'we set the probability that a single spore will produce a response to r = 8.06e-5 (equivalent to ID50 = 8,600)'
    threshold_symptom <- fixed(1e10)
    label("Bacterial load at which symptom onset is assumed to occur (CFU)") # Methods 'Simulating human infection from exposure to symptom onset': 'we assume that symptom onset occurs when the bacterial load is 1e10 CFU', the threshold of Wilkening 2008
  })

  model({
    # ---- Eq (1): recover the birth and death rates from sigma and p ----
    kgrow <- kgrow_net * (1 - frac_death_bacteria) / (1 - 2 * frac_death_bacteria)
    kdeath <- kgrow_net * frac_death_bacteria / (1 - 2 * frac_death_bacteria)

    # ---- Eq (2): the per-inhaled-spore probability of a rupture event, set so
    # that the model reproduces the assumed ID50 of 8,600 spores ----
    phi_rupture <-
      r_spore * (1 + frac_death_bacteria / (rupture_size * (1 - 2 * frac_death_bacteria)))

    # ---- Eq (6): exponential dose-response ----
    prob_infection_established <- 1 - exp(-r_spore * DOSE)

    # ---- Eq (3): analytic approximation to the incubation-period distribution,
    # conditioned on infection becoming established. T is the time for the mean
    # bacterial population to grow from one CFU to threshold_symptom, and
    # frac_rupture is F_R, the convolution of the exponential phagocytosis time
    # with the Erlang(3) rupture time written out for n = 3. ----
    time_symptom_delay <- log(threshold_symptom) / kgrow_net
    ratio_rupture <- k_rupture / (k_rupture - k_spore_removal)
    time_since_delay <- (t > time_symptom_delay) * (t - time_symptom_delay)
    frac_rupture <-
      1 - exp(-k_spore_removal * time_since_delay) * ratio_rupture^3 -
      exp(-k_rupture * time_since_delay) *
        ((1 - ratio_rupture^3) +
          (k_rupture * time_since_delay) * (1 - ratio_rupture^2) +
          (k_rupture * time_since_delay)^2 / 2 * (1 - ratio_rupture))
    prob_symptom_onset <-
      (1 - exp(-r_spore * DOSE * frac_rupture)) / prob_infection_established

    # ---- Eq (7): mean-field ODE system ----
    d/dt(spore_airway) <- -k_spore_removal * spore_airway
    d/dt(phagocyte1) <- k_spore_removal * spore_airway - k_rupture * phagocyte1
    d/dt(phagocyte2) <- k_rupture * (phagocyte1 - phagocyte2)
    d/dt(phagocyte3) <- k_rupture * (phagocyte2 - phagocyte3)
    d/dt(bacteria) <- k_rupture * rupture_size * phagocyte3 + (kgrow - kdeath) * bacteria

    # Mean of the Binomial(DOSE, phi_rupture) number of rupture-destined spores
    # deposited in the airways at t = 0 (Methods 'Simulating human infection
    # from exposure to symptom onset').
    spore_airway(0) <- phi_rupture * DOSE
  })
}
