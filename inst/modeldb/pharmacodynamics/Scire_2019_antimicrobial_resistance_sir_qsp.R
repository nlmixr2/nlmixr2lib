Scire_2019_antimicrobial_resistance_sir_qsp <- function() {
  description <- paste(
    "QSP. Theoretical between-host (epidemic) SIR model of a drug-sensitive and a",
    "drug-resistant pathogen strain under treatment with a generic antimicrobial",
    "at a dimensionless dose level c (Scire 2019, main-text Eq. 3). Hosts are",
    "susceptible, infectious with the sensitive or the resistant strain, or",
    "recovered with life-long immunity; both strains share the transmission",
    "coefficient ktransmit. The dose enters only through three functions of c that",
    "the authors fitted to stochastic simulations of their within-host model",
    "(S1 Text section S3.1): the recovery rates gamma_S(c) and gamma_R(c),",
    "sigmoid Emax curves, and the within-host probability of resistance",
    "emergence p_e(c), a sum of two Gaussians plus a floor. A sensitive infection",
    "ends at rate gamma_S(c) and becomes resistant with probability p_e(c). The",
    "S1 Text extensions are carried with defaults that reduce to Eq. 3:",
    "treatment coverage frac_treated (S4, default 1; untreated hosts use c = 0),",
    "births kbirth_host and per-capita deaths kdeath_host (S5.1, default 0) and",
    "waning immunity kwane_immunity (S5.2, default 0). Cumulative states give the",
    "disease burden (patient-days infectious, Eq. 5) and the number of",
    "resistant-strain transmissions. Dose c into central at time 0.",
    "Deterministic; no between-subject variability or residual error. The",
    "within-host model of the same paper is",
    "Scire_2019_antimicrobial_resistance_withinhost_qsp."
  )
  reference <- paste(
    "Scire J, Hoze N, Uecker H. Aggressive or moderate drug therapy for",
    "infectious diseases? Trade-offs between different treatment goals at the",
    "individual and population levels. PLoS Comput Biol. 2019;15(8):e1007223.",
    "doi:10.1371/journal.pcbi.1007223. Fitted functions and extensions in",
    "S1 Text sections S3.1, S4 and S5."
  )
  vignette <- "Scire_2019_antimicrobial_resistance_qsp"

  units <- list(
    time = "day",
    dosing = "dimensionless dose level c given to treated hosts (0 to 1)",
    concentration = "dimensionless dose level c",
    population = "count (number of hosts)",
    burden = "patient-days"
  )
  dosing <- "central"

  paper_specific_compartments <- c(
    "infectious_treated",
    "infectious_untreated",
    "infectious_resistant_treated",
    "infectious_resistant_untreated",
    "recovered",
    "burden_sensitive",
    "burden_resistant",
    "cum_transmission_resistant"
  )

  paper_specific_parameters <- c(
    "ktransmit",
    "popsize",
    "krecov0_sensitive",
    "krecov_max_sensitive",
    "krecov0_resistant",
    "krecov_max_resistant",
    "emerge_amp1",
    "emerge_mode1",
    "emerge_width1",
    "emerge_amp2",
    "emerge_mode2",
    "emerge_width2",
    "emerge_base",
    "kbirth_host",
    "kdeath_host",
    "kwane_immunity"
  )

  compartmentData <- list(
    central = list(
      analyte = "antimicrobial drug (generic; no real drug)",
      units = "dimensionless dose level",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Dose level c given to every treated host for the whole epidemic: d/dt(central) = 0, set by a bolus of amount c at time 0. Untreated hosts (frac_treated < 1) use the rates at c = 0."
    ),
    susceptible = list(
      analyte = "susceptible hosts, S",
      units = "count",
      specimen = "not applicable",
      verified = TRUE
    ),
    infectious_treated = list(
      analyte = "treated hosts infectious with the sensitive strain, I_S (I_S^T in S4)",
      units = "count",
      specimen = "not applicable",
      verified = TRUE
    ),
    infectious_untreated = list(
      analyte = "untreated hosts infectious with the sensitive strain, I_S^U (S4)",
      units = "count",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Stays empty with the default frac_treated = 1 (main-text Eq. 3)."
    ),
    infectious_resistant_treated = list(
      analyte = "treated hosts infectious with the resistant strain, I_R (I_R^T in S4)",
      units = "count",
      specimen = "not applicable",
      verified = TRUE
    ),
    infectious_resistant_untreated = list(
      analyte = "untreated hosts infectious with the resistant strain, I_R^U (S4)",
      units = "count",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Stays empty with the default frac_treated = 1 (main-text Eq. 3)."
    ),
    recovered = list(
      analyte = "recovered (immune) hosts, R",
      units = "count",
      specimen = "not applicable",
      verified = TRUE
    ),
    burden_sensitive = list(
      analyte = "cumulative patient-days infectious with the sensitive strain, integral of I_S",
      units = "patient-days",
      specimen = "not applicable",
      verified = TRUE
    ),
    burden_resistant = list(
      analyte = "cumulative patient-days infectious with the resistant strain, integral of I_R",
      units = "patient-days",
      specimen = "not applicable",
      verified = TRUE
    ),
    cum_transmission_resistant = list(
      analyte = "cumulative resistant-strain transmissions, integral of beta I_R S",
      units = "count",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in silico (closed host population of 10,000)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "Theoretical epidemic of an acute self-limiting infection with life-long immunity after recovery; one sensitively infected host in an otherwise susceptible population of 10,000 at time 0",
    dose_range = "constant dimensionless dose level c from 0 to 1 for all treated hosts; transmission coefficient 1.5e-5 to 4.5e-5 per day (R0 = 1.1 to 5)",
    notes = paste(
      "Theoretical model; no data were fitted to patients. The recovery-rate",
      "and emergence functions were fitted by the authors to stochastic",
      "simulations of their within-host model (S1 Text S3.1; 1e5 runs for the",
      "recovery rates, 1e7 for p_e). Population size and transmission",
      "coefficients are the authors' choices. The basic reproductive number of",
      "the sensitive strain without treatment is R0 = ktransmit * popsize /",
      "gamma_S(0)."
    )
  )

  ini({
    # Scire 2019 Fig 5 caption and Between-host dynamics: beta = 2.5e-5 per day
    # gives R0 = 2.3, the main-text reference value; the paper also uses
    # 1.5e-5 (R0 = 1.4) and 4.5e-5 (R0 = 4.2).
    ktransmit <- fixed(2.5e-5)
    label("Transmission coefficient shared by both strains, beta (1/day)") # Fig 4 and Fig 5 captions: beta = 2.5 x 10-5 days-1 (R0 = 2.3)
    popsize <- fixed(10000)
    label("Total host population size, S0 (count)") # Between-host dynamics: 'The total population size is set to S0 = 10,000'
    # Recovery rate gamma(c) = a (c/c0)^b / (1 + (c/c0)^b) + v, S1 Text Eq. S3.3
    krecov0_sensitive <- fixed(0.11)
    label("Recovery rate of sensitive infections without drug, v for gamma_S (1/day)") # S1 Text S3.1: gamma_S v = 0.11
    krecov_max_sensitive <- fixed(0.076)
    label("Maximal drug-induced increase in the sensitive recovery rate, a for gamma_S (1/day)") # S1 Text S3.1: gamma_S a = 0.076
    ec50_recov_sensitive <- fixed(0.30)
    label("Dose at half-maximal increase of gamma_S, c0 (unitless)") # S1 Text S3.1: gamma_S c0 = 0.30
    hill_recov_sensitive <- fixed(10.4)
    label("Hill coefficient of gamma_S, b (unitless)") # S1 Text S3.1: gamma_S b = 10.4
    krecov0_resistant <- fixed(0.11)
    label("Recovery rate of resistant infections without drug, v for gamma_R (1/day)") # S1 Text S3.1: gamma_R v = 0.11
    krecov_max_resistant <- fixed(0.072)
    label("Maximal drug-induced increase in the resistant recovery rate, a for gamma_R (1/day)") # S1 Text S3.1: gamma_R a = 0.072
    ec50_recov_resistant <- fixed(0.60)
    label("Dose at half-maximal increase of gamma_R, c0 (unitless)") # S1 Text S3.1: gamma_R c0 = 0.60
    hill_recov_resistant <- fixed(20.3)
    label("Hill coefficient of gamma_R, b (unitless)") # S1 Text S3.1: gamma_R b = 20.3
    # Emergence probability p(c) = a1 exp(-((c-b1)/c1)^2) + a2 exp(-((c-b2)/c2)^2) + d,
    # S1 Text Eq. S3.4
    emerge_amp1 <- fixed(0.0079)
    label("Amplitude of the main Gaussian of p_e, a1 (fraction)") # S1 Text S3.1: a1 = 0.0079
    emerge_mode1 <- fixed(0.42)
    label("Dose at the peak of the main Gaussian of p_e, b1 (unitless)") # S1 Text S3.1: b1 = 0.42
    emerge_width1 <- fixed(0.10)
    label("Width of the main Gaussian of p_e, c1 (unitless)") # S1 Text S3.1: c1 = 0.10
    emerge_amp2 <- fixed(0.0015)
    label("Amplitude of the low-dose Gaussian of p_e, a2 (fraction)") # S1 Text S3.1: a2 = 0.0015
    emerge_mode2 <- fixed(0.10)
    label("Dose at the peak of the low-dose Gaussian of p_e, b2 (unitless)") # S1 Text S3.1: b2 = 0.10
    emerge_width2 <- fixed(0.25)
    label("Width of the low-dose Gaussian of p_e, c2 (unitless)") # S1 Text S3.1: c2 = 0.25
    emerge_base <- fixed(0.00083)
    label("High-dose floor of p_e, d (fraction)") # S1 Text S3.1: d = 0.00083
    # S1 Text extensions; the defaults reproduce main-text Eq. 3
    frac_treated <- fixed(1)
    label("Fraction of newly infected hosts who are treated, f (fraction)") # S1 Text S4 Eq. S4.8: f; main text Eq. 3 is f = 1 (Fig 7 varies f from 0 to 1)
    kbirth_host <- fixed(0)
    label("Birth or immigration of susceptible hosts, Lambda (count/day)") # S1 Text S5.1 Eq. S5.10: Lambda; 0 in main text (Fig VII uses Lambda = 10)
    kdeath_host <- fixed(0)
    label("Per-capita host death or emigration rate, delta (1/day)") # S1 Text S5.1 Eq. S5.10: delta; 0 in main text (Fig VII uses delta = 10/S0 = 0.001)
    kwane_immunity <- fixed(0)
    label("Rate of loss of immunity, q (1/day)") # S1 Text S5.2 Eq. S5.17: q; 0 = life-long immunity as in main text (Fig VIII uses 0.001, 0.002)
  })

  model({
    # Dose level of treated hosts, constant for the whole epidemic
    d/dt(central) <- 0
    Cc <- central
    dose_pos <- max(central, 0)

    # Recovery rates, S1 Text Eq. S3.3, at the treated dose and at c = 0
    # (untreated hosts, S1 Text S4: gamma_S(0), gamma_R(0)); at c = 0 the
    # sigmoid term vanishes
    ratio_sensitive <- (dose_pos / ec50_recov_sensitive)^hill_recov_sensitive
    ratio_resistant <- (dose_pos / ec50_recov_resistant)^hill_recov_resistant
    krecov_sensitive <- krecov_max_sensitive * ratio_sensitive / (1 + ratio_sensitive) +
      krecov0_sensitive
    krecov_resistant <- krecov_max_resistant * ratio_resistant / (1 + ratio_resistant) +
      krecov0_resistant
    krecov_sensitive_untreated <- krecov0_sensitive
    krecov_resistant_untreated <- krecov0_resistant

    # Within-host emergence probability, S1 Text Eq. S3.4, at c and at c = 0
    pe_treated <- emerge_amp1 * exp(-((dose_pos - emerge_mode1) / emerge_width1)^2) +
      emerge_amp2 * exp(-((dose_pos - emerge_mode2) / emerge_width2)^2) + emerge_base
    pe_untreated <- emerge_amp1 * exp(-(emerge_mode1 / emerge_width1)^2) +
      emerge_amp2 * exp(-(emerge_mode2 / emerge_width2)^2) + emerge_base

    # Forces of infection (mass action, shared beta)
    inf_sensitive <- infectious_treated + infectious_untreated
    inf_resistant <- infectious_resistant_treated + infectious_resistant_untreated
    new_sensitive <- ktransmit * susceptible * inf_sensitive
    new_resistant <- ktransmit * susceptible * inf_resistant

    # Main-text Eq. 3a-3d, with coverage (S4.8a-f), births and deaths
    # (S5.10) and waning immunity (S5.17)
    d/dt(susceptible) <- kbirth_host - new_sensitive - new_resistant -
      kdeath_host * susceptible + kwane_immunity * recovered
    d/dt(infectious_treated) <- frac_treated * new_sensitive -
      krecov_sensitive * infectious_treated - kdeath_host * infectious_treated
    d/dt(infectious_untreated) <- (1 - frac_treated) * new_sensitive -
      krecov_sensitive_untreated * infectious_untreated - kdeath_host * infectious_untreated
    d/dt(infectious_resistant_treated) <- frac_treated * new_resistant -
      krecov_resistant * infectious_resistant_treated +
      pe_treated * krecov_sensitive * infectious_treated -
      kdeath_host * infectious_resistant_treated
    d/dt(infectious_resistant_untreated) <- (1 - frac_treated) * new_resistant -
      krecov_resistant_untreated * infectious_resistant_untreated +
      pe_untreated * krecov_sensitive_untreated * infectious_untreated -
      kdeath_host * infectious_resistant_untreated
    d/dt(recovered) <- (1 - pe_treated) * krecov_sensitive * infectious_treated +
      (1 - pe_untreated) * krecov_sensitive_untreated * infectious_untreated +
      krecov_resistant * infectious_resistant_treated +
      krecov_resistant_untreated * infectious_resistant_untreated -
      kdeath_host * recovered - kwane_immunity * recovered

    # Disease burden (Eq. 5, S4.9) and resistant-strain transmissions
    # (Results: integral of beta I_R S)
    d/dt(burden_sensitive) <- inf_sensitive
    d/dt(burden_resistant) <- inf_resistant
    d/dt(cum_transmission_resistant) <- new_resistant

    # One sensitively infected host in a population of popsize (Between-host
    # dynamics: 'Initially, a single individual is infected with the
    # sensitive strain'), split between treated and untreated by coverage
    susceptible(0) <- popsize - 1
    infectious_treated(0) <- frac_treated
    infectious_untreated(0) <- 1 - frac_treated

    infectious_total <- inf_sensitive + inf_resistant
    burden <- burden_sensitive + burden_resistant
    r0_untreated <- ktransmit * popsize / krecov0_sensitive
  })
}
