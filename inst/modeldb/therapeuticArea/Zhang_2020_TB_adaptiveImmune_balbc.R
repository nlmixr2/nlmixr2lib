Zhang_2020_TB_adaptiveImmune_balbc <- function() {
  description <- paste(
    "QSP. Preclinical (mouse, BALB/c). Mechanism-based model of",
    "Mycobacterium tuberculosis H37Rv lung infection in immunocompetent",
    "BALB/c mice (Zhang 2020). A single bacterial compartment (bact, lung CFU)",
    "grows first-order at rate Kg and dies first-order at a literature-fixed",
    "rate Kd (0.41 1/day), with the adaptive immune response inhibiting",
    "bacterial growth through the product of two sigmoidal (Hill) factors: a",
    "CFU-dependent factor of the bacterial load and a time-dependent factor of",
    "the incubation time since inoculation (equation 3). The time-dependent",
    "component dominates (KT 70.2% vs KB 20.3%), so the untreated burden climbs",
    "from the aerosol inoculum and plateaus near 6-7 log10 CFU around four weeks",
    "as the immune effect matures. The CFU observation is log10 of the lung",
    "bacterial burden. A drug effect or a faster recall immune response are",
    "layered on this baseline in the paper by, respectively, multiplying the",
    "growth term by (1 - EFF) and shortening T50 (see the validation vignette).",
    "The immunodeficient athymic nude strain is the companion model",
    "Zhang_2020_TB_adaptiveImmune_nude."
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

  # `bact` is the single lung bacterial burden; it is not one of the MTP
  # subpopulation states (fbugs / sbugs / nbugs), so declare it explicitly.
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
    species = "mouse (BALB/c)",
    n_studies = 74L,
    disease_state = paste(
      "Aerosol M. tuberculosis H37Rv lung infection in immunocompetent",
      "BALB/c mice; untreated control arms pooled for the natural-growth model."
    ),
    dose_range = "Aerosol infectious dose 0.5 to 4.8 log10 CFU",
    notes = paste(
      "Pooled untreated control arms of 74 published and unpublished BALB/c",
      "mouse efficacy studies plus one dedicated infectious-dose experiment",
      "with intensive CFU sampling (days 1 to 50 postinfection). Lung CFU is",
      "the endpoint. Parameters are the final FOCEI estimates of Table 1",
      "(BALB/c column). The paper reports only fixed-effect estimates with",
      "their relative standard errors; the inter- and intra-individual",
      "variability used in the visual predictive check is not tabulated, so",
      "this file carries the typical (population) trajectory only and has no",
      "eta or residual-error parameters."
    )
  )

  ini({
    # --- Bacterial replication and death (Table 1, BALB/c; equation 1) ---
    # Net growth (Kg - Kd) is what the early log-linear phase identifies; Kd is
    # fixed to a literature value and Kg estimated.
    kgrow_bacteria <- 1.22
    label("Bacterial replication rate constant Kg (1/day)") # Table 1 (BALB/c): Kg = 1.22 (RSE 3%)
    kdeath_bacteria <- fixed(0.41)
    label("Bacterial natural death rate constant Kd (1/day)") # Table 1: Kd fixed to literature 0.41 1/day (ref 29)

    # --- CFU-dependent adaptive immune effect (sigmoid of bacterial load) ---
    imax_b <- 0.203
    label("Maximal CFU-dependent adaptive immune inhibition KB (fraction)") # Table 1 (BALB/c): KB = 20.3% (RSE 19%)
    log10_cfu50_immune <- 7.86
    label("Bacterial load at half-maximal CFU-dependent immune effect B50 (log10 CFU)") # Table 1 (BALB/c): B50 = 7.86 log10 CFU (RSE 3%)
    hill_b <- 3.11
    label("Steepness of the CFU-dependent immune sigmoid gammaB (unitless)") # Table 1 (BALB/c): gammaB = 3.11 (RSE 10%)

    # --- Time-dependent adaptive immune effect (sigmoid of incubation time) ---
    imax_t <- 0.702
    label("Maximal time-dependent adaptive immune inhibition KT (fraction)") # Table 1 (BALB/c): KT = 70.2% (RSE 1%)
    kgrow_t50 <- 17.4
    label("Time to half-maximal time-dependent immune effect T50 (day)") # Table 1 (BALB/c): T50 = 17.4 days (RSE 4%)
    hill_t <- 5
    label("Steepness of the time-dependent immune sigmoid gammaT (unitless)") # Table 1 (BALB/c): gammaT = 5 (RSE 5%)

    # --- Aerosol inoculum (initial bacterial burden) ---
    # Experiment-specific input (reported infectious dose 0.5 to 4.8 log10 CFU);
    # defaulted to a representative low aerosol dose. Override per experiment.
    binoc <- 2
    label("Initial aerosol inoculum (log10 CFU)") # Methods: infectious dose 0.5-4.8 log10 CFU; default low-dose
  })

  model({
    # Equation 3 (Zhang 2020): first-order growth and death with the adaptive
    # immune effect inhibiting growth through the product of a CFU-dependent
    # and a time-dependent sigmoid. The sigmoids act on the actual bacterial
    # count: Fig 5 (top left) plots the CFU-dependent effect against log10 CFU
    # with a half-maximum at B50 = 7.86 log10 CFU and a ~0.6-log10 10-90% rise,
    # i.e. a Hill function of the linear count whose half-max is 10^b50 CFU.
    cfu50 <- 10^log10_cfu50_immune
    # Floor the base of the non-integer Hill power against transient solver
    # undershoot (bact stays positive in these dynamics, so this only guards
    # round-off).
    bpos <- max(bact, 1e-6)
    imm_cfu <- imax_b * bpos^hill_b / (cfu50^hill_b + bpos^hill_b)
    imm_time <- imax_t * t^hill_t / (kgrow_t50^hill_t + t^hill_t)

    bact(0) <- 10^binoc
    d/dt(bact) <- kgrow_bacteria * bact * (1 - imm_cfu) * (1 - imm_time) - kdeath_bacteria * bact

    # Lung bacterial burden on the log10 scale, as reported and plotted.
    log_cfu <- log10(bact)
  })
}
