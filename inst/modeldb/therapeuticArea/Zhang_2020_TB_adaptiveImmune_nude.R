Zhang_2020_TB_adaptiveImmune_nude <- function() {
  description <- paste(
    "QSP. Preclinical (mouse, athymic nude). Mechanism-based model of",
    "Mycobacterium tuberculosis H37Rv lung infection in immunodeficient",
    "athymic nude mice (Zhang 2020). Same structure as the immunocompetent",
    "BALB/c companion (Zhang_2020_TB_adaptiveImmune_balbc): a single bacterial",
    "compartment (bact, lung CFU) grows first-order at rate Kg and dies",
    "first-order at a literature-fixed rate Kd (0.41 1/day), with the adaptive",
    "immune response inhibiting bacterial growth through the product of a",
    "CFU-dependent and a time-dependent sigmoid (equation 3). Athymic nude mice",
    "retain only a modest extra-thymic adaptive response, so both the",
    "CFU-dependent (KB 9.01%) and time-dependent (KT 46.2%) immune maxima are",
    "far smaller than in BALB/c mice and the burden keeps climbing through the",
    "incubation period. The CFU observation is log10 of the lung bacterial",
    "burden."
  )
  reference <- paste(
    "Zhang N, Strydom N, Tyagi S, Soni H, Tasneen R, Nuermberger EL,",
    "Savic RM. (2020). Mechanistic modeling of Mycobacterium tuberculosis",
    "infection in murine models for drug and vaccine efficacy studies.",
    "Antimicrob Agents Chemother 64(3):e01727-19.",
    "doi:10.1128/AAC.01727-19."
  )
  vignette <- "Zhang_2020_TB_adaptiveImmune"
  paper_specific_parameters <- c("log10_cfu50_immune", "binoc", "t50")
  units <- list(
    time = "day",
    dosing = "n/a (the aerosol inoculum is set as the bact initial condition, not a dose)",
    concentration = "CFU per lung (bact); log10 CFU per lung for the log_cfu observation"
  )

  covariateData <- list()

  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "M. tuberculosis H37Rv",
      units = "CFU/lung",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (athymic nude)",
    n_studies = 12L,
    disease_state = paste(
      "Aerosol M. tuberculosis H37Rv lung infection in immunodeficient athymic",
      "nude mice (modest extra-thymic adaptive immunity); untreated control",
      "arms pooled for the natural-growth model."
    ),
    dose_range = "Aerosol infectious dose 0.5 to 4.8 log10 CFU",
    notes = paste(
      "Pooled untreated control arms of 12 athymic nude mouse efficacy studies",
      "plus the dedicated infectious-dose experiment. Parameters are the final",
      "FOCEI estimates of Table 1 (athymic nude column). As for the BALB/c",
      "model, only fixed-effect estimates are tabulated, so this file carries",
      "the typical trajectory only with no eta or residual-error parameters.",
      "Table 1 does not report gammaB for the nude strain; it is set to the",
      "Hill initial value of 1, which reproduces the gentler nude CFU-dependent",
      "immune curve of Fig 5 (top left, red) -- see the validation vignette",
      "Assumptions and deviations."
    )
  )

  ini({
    # --- Bacterial replication and death (Table 1, athymic nude; equation 1) ---
    kgrow_bacteria <- 1.14
    label("Bacterial replication rate constant Kg (1/day)") # Table 1 (nude): Kg = 1.14 (RSE 5%)
    kdeath_bacteria <- fixed(0.41)
    label("Bacterial natural death rate constant Kd (1/day)") # Table 1: Kd fixed to literature 0.41 1/day (ref 29)

    # --- CFU-dependent adaptive immune effect (sigmoid of bacterial load) ---
    imax_b <- 0.0901
    label("Maximal CFU-dependent adaptive immune inhibition KB (fraction)") # Table 1 (nude): KB = 9.01% (RSE 15%)
    log10_cfu50_immune <- 4.65
    label("Bacterial load at half-maximal CFU-dependent immune effect B50 (log10 CFU)") # Table 1 (nude): B50 = 4.65 log10 CFU (RSE 13%)
    hill_b <- 1
    label("Steepness of the CFU-dependent immune sigmoid gammaB (unitless)") # Not in Table 1 for nude; set to Hill initial value 1 (reproduces Fig 5 red curve)

    # --- Time-dependent adaptive immune effect (sigmoid of incubation time) ---
    imax_t <- 0.462
    label("Maximal time-dependent adaptive immune inhibition KT (fraction)") # Table 1 (nude): KT = 46.2% (RSE 11%)
    kgrow_t50 <- 19.2
    label("Time to half-maximal time-dependent immune effect T50 (day)") # Table 1 (nude): T50 = 19.2 days (RSE 15%)
    hill_t <- 4.78
    label("Steepness of the time-dependent immune sigmoid gammaT (unitless)") # Table 1 (nude): gammaT = 4.78 (RSE 28%)

    # --- Aerosol inoculum (initial bacterial burden) ---
    binoc <- 2
    label("Initial aerosol inoculum (log10 CFU)") # Methods: infectious dose 0.5-4.8 log10 CFU; default low-dose
  })

  model({
    # Equation 3 (Zhang 2020); see the BALB/c companion for the derivation of
    # the Hill-of-linear-count form of the CFU-dependent immune sigmoid.
    cfu50 <- 10^log10_cfu50_immune
    bpos <- max(bact, 1e-6)
    imm_cfu <- imax_b * bpos^hill_b / (cfu50^hill_b + bpos^hill_b)
    imm_time <- imax_t * t^hill_t / (kgrow_t50^hill_t + t^hill_t)

    bact(0) <- 10^binoc
    d/dt(bact) <- kgrow_bacteria * bact * (1 - imm_cfu) * (1 - imm_time) - kdeath_bacteria * bact

    log_cfu <- log10(bact)
  })
}
