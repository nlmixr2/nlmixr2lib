Lee_2023_streptomycin <- function() {
  description <- paste(
    "In vitro (Escherichia coli O157:H7 ATCC 43888). Pharmacodynamic",
    "time-kill model of the aminoglycoside streptomycin against E. coli,",
    "using the Regoes multiparameter pharmacodynamic function (Lee 2023",
    "equation 3; Regoes 2004). The net bacterial growth rate psi (hourly",
    "change in log10 CFU/mL) is a function of the static drug concentration a:",
    "psi(a) = kgrow_net_max - (kgrow_net_max - kgrow_net_min) * (a/zMIC)^hill /",
    "((a/zMIC)^hill - kgrow_net_min/kgrow_net_max), where kgrow_net_max is the maximal net growth",
    "rate with no drug, kgrow_net_min the minimal net growth rate at high drug, and",
    "zMIC the pharmacodynamic MIC at which the net growth rate is zero. The",
    "bacterial density bact (CFU/mL) is integrated as",
    "d/dt(bact) = ln(10) * psi * bact, so log10(bact) changes at exactly psi",
    "log10 units per hour and the fitted psi(a) relationship (Figures 3 and 6)",
    "is reproduced at any constant concentration. The drug is held in a static",
    "bath state (streptomycin, ug/mL) dosed at time 0 with no elimination, as",
    "in the in-vitro experiment. Parameters are the Monte Carlo estimates of",
    "Table 3 (zMIC = 1.22 ug/mL). The printed Hill coefficient is negative",
    "(a GraphPad decreasing-log-dose-slope convention); its magnitude is used",
    "because the Regoes function requires hill > 0 for psi to fall from kgrow_net_max",
    "at zero drug to kgrow_net_min at high drug, which reproduces the observed killing",
    "at 4x MIC (see the vignette Errata). No between-experiment variability or",
    "residual error was reported, so there are no etas and the residual SD is",
    "fixed at zero. Sibling models: Lee_2023_kanamycin, Lee_2023_gentamicin,",
    "Lee_2023_tobramycin and Lee_2023_amikacin (the same structure fitted to",
    "the other four aminoglycosides)."
  )
  reference <- paste(
    "Lee EB, Lee K. A Pharmacodynamic Study of Aminoglycosides against",
    "Pathogenic Escherichia coli through Monte Carlo Simulation.",
    "Pharmaceuticals (Basel). 2023;17(1):27. doi:10.3390/ph17010027.",
    "PMID: 38256861. PMCID: PMC10819079. PD function (equation 3) and",
    "parameter estimates: Materials and Methods 4.5 and Table 3; MIC:",
    "Table 1; initial inoculum: Results 2.2. The pharmacodynamic function",
    "is that of Regoes RR, Wiuff C, Zappala RM, Garner KN, Baquero F,",
    "Levin BR. Pharmacodynamic functions: a multiparameter approach to",
    "the design of antibiotic treatment regimens. Antimicrob Agents",
    "Chemother. 2004;48(10):3670-3676. doi:10.1128/AAC.48.10.3670-3676.2004",
    "(reference 18 of the source)."
  )
  vignette <- "Lee_2023_aminoglycosides"
  units <- list(
    time = "h",
    dosing = "ug/mL (static bath concentration of streptomycin)",
    concentration = "log10 CFU/mL (log_cfu); ug/mL (streptomycin)"
  )

  # The dosing target is the static bath concentration, not depot/central:
  # the "dose" is the fixed in-vitro streptomycin concentration placed into
  # the `streptomycin` state at time 0, following the in-vitro convention of
  # Nielsen_2007_semimechanistic_antibiotic_pd.R and
  # HernandezLozano_2025_apramycin_invitro.R.
  dosing <- c("streptomycin")

  paper_specific_compartments <- c("streptomycin", "bact")

  compartmentData <- list(
    streptomycin = list(
      analyte = "streptomycin",
      units = "ug/mL",
      specimen = "administration site",
      verified = TRUE
    ),
    bact = list(
      analyte = "Escherichia coli O157:H7 ATCC 43888",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (Escherichia coli O157:H7 ATCC 43888)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Escherichia coli O157:H7 strain ATCC 43888 (non-toxigenic)",
    system = paste(
      "Static time-kill curves in Mueller-Hinton broth at 37 C; viable",
      "counts on LB agar at 0, 1, 2, 4, 8, 12 and 24 h, with a replicate",
      "count of n = 3 per condition"
    ),
    medium = "Mueller-Hinton broth",
    temperature = "37 C",
    duration = "24 h",
    starting_inoculum = "1.5e6 CFU/mL adjusted; model baseline 6.21 log10 CFU/mL at 0 h",
    mic = "streptomycin MIC = 2 ug/mL; MBC = 4 ug/mL (Table 1)",
    concentration_range = "1x, 2x and 4x MIC (plus a drug-free growth control)",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "MIC and MBC were measured by two-fold broth microdilution (CLSI).",
      "Net bacterial growth rates derived from the time-kill curves were fit",
      "to the Regoes pharmacodynamic function; Monte Carlo simulation (a",
      "fixed Gaussian scatter with SD 0.1 added to the log-transformed",
      "rates) produced the Table 3 estimates and their standard deviations.",
      "The reported Table 3 SDs are parameter-estimate uncertainties, not",
      "between-subject variability, so they are not encoded as etas."
    )
  )

  ini({
    kgrow_net_max <- 0.46
    label("Maximal net bacterial growth rate with no drug (log10 CFU/mL/h)") # Table 3 (SMN): kgrow_net_max = 0.46 +/- 0.05
    kgrow_net_min <- -0.92
    label("Minimal net bacterial growth rate at saturating drug (log10 CFU/mL/h)") # Table 3 (SMN): kgrow_net_min = -0.92 +/- 0.13
    lmic_pharmacodynamic <- log(1.22)
    label("Log pharmacodynamic MIC (zMIC): concentration giving zero net growth (ug/mL)") # Table 3 (SMN): zMIC = 1.22 +/- 0.19; microdilution MIC = 2 (Table 1)
    hill <- 0.65
    label("Hill coefficient: steepness of the net-growth-rate curve (unitless)") # Table 3 (SMN): Hill = -0.65 +/- 0.12; magnitude used (printed sign is a GraphPad decreasing-slope convention; Regoes eq 3 needs hill > 0). See vignette Errata
    linoculum <- fixed(log(10^6.21))
    label("Log initial bacterial density (CFU/mL)") # Results 2.2: 6.21 log10 CFU/mL at 0 h, all arms
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; no fittable residual reported (log10 CFU/mL)") # Methods 4.6: only a fixed Gaussian scatter (SD 0.1) on generated data; no estimated residual error
  })

  model({
    mic_pharmacodynamic <- exp(lmic_pharmacodynamic)
    inoculum <- exp(linoculum)

    # Static bath concentration (ug/mL): the state holds the concentration
    # directly, so no volume term is needed.
    a <- streptomycin
    frac <- (a / mic_pharmacodynamic)^hill

    # Regoes multiparameter pharmacodynamic function (Lee 2023 eq 3): net
    # growth rate in log10 CFU/mL per h. At a = 0, frac = 0 and psi = kgrow_net_max;
    # at a = zMIC, frac = 1 and psi = 0; as a grows, psi -> kgrow_net_min. The
    # denominator frac - kgrow_net_min/kgrow_net_max is always positive because kgrow_net_min < 0
    # and kgrow_net_max > 0.
    psi <- kgrow_net_max - (kgrow_net_max - kgrow_net_min) * frac / (frac - kgrow_net_min / kgrow_net_max)

    # Static exposure: no degradation reported over the 24 h experiment.
    d/dt(streptomycin) <- 0

    # d(log10 bact)/dt = psi, so d(bact)/dt = ln(10) * psi * bact.
    d/dt(bact) <- log(10) * psi * bact
    bact(0) <- inoculum

    # Observation: log10 CFU/mL. The 1e-6 floor guards log10 against solver
    # undershoot deep in the kill phase.
    log_cfu <- log10(bact + 1e-6)
    log_cfu ~ add(addSd)
  })
}
