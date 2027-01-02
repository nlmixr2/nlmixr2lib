Scire_2019_antimicrobial_resistance_withinhost_qsp <- function() {
  description <- paste(
    "QSP. Theoretical within-host model of an acute self-limiting infection",
    "treated with a generic antimicrobial drug (Scire 2019), adapted from Day and",
    "Read (2016). A drug-sensitive (wild-type) and a drug-resistant (mutant)",
    "pathogen strain replicate at dose-dependent rates r_w(c) and r_m(c)",
    "(tanh dose-response, half-maximal at ec50_sensitive and ec50_resistant, with",
    "a fitness cost of resistance), mutate into each other with probability u_mut",
    "per replication, die at rate kdeath and are killed by an immune response by",
    "mass action. The immune response is stimulated in proportion to the total",
    "pathogen load and decays first-order. The drug concentration is constant",
    "during treatment (no pharmacokinetics; dose the dimensionless dose level c",
    "into central when treatment starts, which in the paper is one day after the",
    "pathogen load first reaches the symptom threshold). Pathogen loads are",
    "counts; a host is infectious above 50 and symptomatic above 100 pathogens.",
    "The default initial state is the paper's inoculum of 7 sensitive",
    "pathogens; to start a host with another inoculum (for example 7 resistant",
    "pathogens, the infection behind the recovery rate gamma_R) set pathogen0 = 0",
    "and dose the inoculum into pathogen_sensitive or pathogen_resistant.",
    "This is the deterministic skeleton (paper Eq. 1) of the stochastic",
    "within-host layer the paper simulates with tau-leaping; no real drug,",
    "no data were fitted, no between-subject variability or residual error.",
    "The between-host reduced SIR model of the same paper is",
    "Scire_2019_antimicrobial_resistance_sir_qsp."
  )
  reference <- paste(
    "Scire J, Hoze N, Uecker H. Aggressive or moderate drug therapy for",
    "infectious diseases? Trade-offs between different treatment goals at the",
    "individual and population levels. PLoS Comput Biol. 2019;15(8):e1007223.",
    "doi:10.1371/journal.pcbi.1007223."
  )
  vignette <- "Scire_2019_antimicrobial_resistance_qsp"

  units <- list(
    time = "day",
    dosing = "dimensionless dose level c into central (the paper's 'dose' axis, 0 to 1); pathogen count for an inoculum into a pathogen state",
    concentration = "dimensionless dose level c",
    pathogen = "count (number of pathogens in the host)",
    immune = "arbitrary units of immune response (paper states none)"
  )
  dosing <- c("central", "pathogen_sensitive", "pathogen_resistant")

  paper_specific_compartments <- c(
    "pathogen_sensitive",
    "pathogen_resistant",
    "immune_response"
  )

  paper_specific_parameters <- c(
    "cost_resistance",
    "steep_tanh",
    "u_mut",
    "kimmune",
    "kstim_immune",
    "pathogen0",
    "immune0",
    "thresh_infectious",
    "thresh_symptoms"
  )

  compartmentData <- list(
    central = list(
      analyte = "antimicrobial drug (generic; no real drug)",
      units = "dimensionless dose level",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Constant concentration c during treatment: d/dt(central) = 0. A bolus of amount c at the start of treatment sets it; the paper continues treatment until the pathogen is extinct."
    ),
    pathogen_sensitive = list(
      analyte = "drug-sensitive (wild-type) pathogen load, P_w",
      units = "count",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Starts at pathogen0 (7). An inoculum may also be dosed here (amount in pathogens) with pathogen0 = 0."
    ),
    pathogen_resistant = list(
      analyte = "drug-resistant (mutant) pathogen load, P_m",
      units = "count",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Starts at 0. A resistant-strain infection is started by dosing the inoculum (amount in pathogens) here with pathogen0 = 0."
    ),
    immune_response = list(
      analyte = "immune response, I",
      units = "arbitrary units",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in silico (generic acute self-limiting infection, e.g. acute otitis media or strep throat)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "Theoretical acute self-limiting infection in an immunocompetent host, cleared by the immune system even without treatment; drug treatment shortens the infectious period",
    dose_range = "constant dimensionless dose level c from 0 to 1, started one day after symptom onset and continued until the pathogen is extinct",
    notes = paste(
      "Theoretical model; no data were fitted. Every parameter is a value",
      "chosen by the authors (Methods, 'Within-host dynamics'), so that in a",
      "typical untreated infection the host becomes infectious about 5.5 days",
      "after infection and symptomatic 2.5 days later (Fig 1A). The inoculum",
      "is 7 sensitive pathogens and the initial immune level is 7. The paper",
      "simulates this layer stochastically (tau-leaping Gillespie, step",
      "5e-3 days); the packaged model is its deterministic ODE form (Eq. 1)."
    )
  )

  ini({
    # Scire 2019 Methods, 'Within-host dynamics', paragraph after Eq. 2: 'For all
    # figures in the main text, we set ...'. All values are chosen by the
    # authors (theoretical model, nothing estimated).
    kgrow <- fixed(0.6)
    label("Replication rate of the sensitive strain without drug, epsilon (1/day)") # Methods: epsilon = 0.6 day-1
    cost_resistance <- fixed(0.017)
    label("Fitness cost of resistance, alpha (fraction)") # Methods: alpha = 0.017
    ec50_sensitive <- fixed(0.3)
    label("Dose halving the sensitive-strain replication rate, theta_w (unitless)") # Methods: theta_w = 0.3
    ec50_resistant <- fixed(0.6)
    label("Dose halving the resistant-strain replication rate, theta_m (unitless)") # Methods: theta_m = 0.6
    steep_tanh <- fixed(15)
    label("Steepness of the tanh dose-response curve, omega (unitless)") # Methods: omega = 15
    u_mut <- fixed(0.002)
    label("Mutation probability per replication, both directions, mu (fraction)") # Methods: mu = 0.002
    kdeath <- fixed(0.02)
    label("Intrinsic pathogen death rate, eta (1/day)") # Methods: eta = 0.02 day-1
    kimmune <- fixed(0.0225)
    label("Mass-action killing rate of pathogens by the immune response, kappa (1/day)") # Methods: kappa = 0.0225 day-1
    kstim_immune <- fixed(0.035)
    label("Immune stimulation per pathogen, lambda (1/day)") # Methods: lambda = 0.035 day-1
    kdeath_immune <- fixed(0.01)
    label("Decay rate of the immune response, delta (1/day)") # Methods: delta = 0.01 day-1
    pathogen0 <- fixed(7)
    label("Inoculum, sensitive pathogens at infection (count)") # Methods: 'it is set to 7 pathogens'; Between-host: 'inoculum size at infection is fixed to 7 pathogens'
    immune0 <- fixed(7)
    label("Initial immune level, I(t=0) (not stated)") # Methods: 'The initial level of the immune system is set to I(t=0) = 7'
    thresh_infectious <- fixed(50)
    label("Pathogen load above which the host is infectious (count)") # Methods: 'threshold of 50 pathogens, the infected individual turns infectious'
    thresh_symptoms <- fixed(100)
    label("Pathogen load above which symptoms set in (count)") # Methods: 'threshold of 100 pathogens, symptoms set in'
  })

  model({
    # Constant drug concentration during treatment (Methods: 'The drug
    # concentration is assumed to be constant during the entire course of
    # treatment').
    d/dt(central) <- 0
    Cc <- central

    # Dose-dependent replication rates, Eq. 2a-2b
    rep_sensitive <- kgrow / 2 * (1 - tanh(steep_tanh * (central - ec50_sensitive)))
    rep_resistant <- kgrow * (1 - cost_resistance) / 2 *
      (1 - tanh(steep_tanh * (central - ec50_resistant)))

    # Within-host dynamics, Eq. 1a-1c
    d/dt(pathogen_sensitive) <- (rep_sensitive * (1 - u_mut) - kdeath) * pathogen_sensitive -
      kimmune * pathogen_sensitive * immune_response +
      rep_resistant * u_mut * pathogen_resistant
    d/dt(pathogen_resistant) <- (rep_resistant * (1 - u_mut) - kdeath) * pathogen_resistant -
      kimmune * pathogen_resistant * immune_response +
      rep_sensitive * u_mut * pathogen_sensitive
    d/dt(immune_response) <- kstim_immune * (pathogen_sensitive + pathogen_resistant) -
      kdeath_immune * immune_response

    # Initial state: infection by 7 sensitive pathogens, immune level 7
    pathogen_sensitive(0) <- pathogen0
    immune_response(0) <- immune0

    # Total load and the infectious / symptomatic status (Fig 1A)
    pathogen_total <- pathogen_sensitive + pathogen_resistant
    is_infectious <- 0
    if (pathogen_total >= thresh_infectious) is_infectious <- 1
    is_symptomatic <- 0
    if (pathogen_total >= thresh_symptoms) is_symptomatic <- 1
  })
}
