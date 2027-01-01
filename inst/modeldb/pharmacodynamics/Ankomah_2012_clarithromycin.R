Ankomah_2012_clarithromycin <- function() {
  description <- "In vitro (Mycobacterium marinum ATCC BAA-535/M). Pharmacodynamic net-growth Hill model (Regoes 2004) for the single antimycobacterial drug clarithromycin against M. marinum in Ankomah 2012's in-vitro time-kill assay. The net bacterial growth rate psi(a) = psimax - H(a) with H(a) = (psimax - psimin) * (a/zmic)^hill / ((a/zmic)^hill - psimin/psimax) (Ankomah 2012 equations 1-2) drives the bacterial density as d/dt(bacteria) = psi * bacteria (equation 4, psi a natural per-capita net rate), so log10(bacteria) changes at psi/ln(10) per hour. a is the clarithromycin concentration in mg/L, zmic the pharmacodynamic MIC (mg/L) at which net growth is zero, hill (kappa) the Hill steepness, psimax the drug-free net growth rate and psimin the saturating net kill rate (signed negative). Parameters are the nls() least-squares estimates from Ankomah 2012 Table 1, row Clarithromycin. Single in-vitro organism: Ankomah 2012 reports parameter standard errors but no between-replicate variability or residual-error magnitude, so there are no eta terms and addSd is held at zero for typical-value simulation."
  reference <- paste(
    "Ankomah P, Levin BR. (2012).",
    "Two-drug antimicrobial chemotherapy: a mathematical model and",
    "experiments with Mycobacterium marinum.",
    "PLoS Pathogens 8(1):e1002487.",
    "doi:10.1371/journal.ppat.1002487. PMCID: PMC3257304.",
    "Parameters from Table 1; model equations 1-2 and 4.",
    sep = " "
  )
  vignette <- "Ankomah_2012_antimycobacterials"
  units <- list(
    time = "h",
    dosing = "mg/L (clarithromycin concentration, dosed into the static central compartment)",
    concentration = "log10 CFU/mL (observation)"
  )

  compartmentData <- list(
    central = list(
      analyte = "clarithromycin",
      units = "mg/L",
      specimen = "culture medium",
      verified = TRUE
    ),
    bacteria = list(
      analyte = "Mycobacterium marinum ATCC BAA-535/M",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Mycobacterium marinum ATCC BAA-535/M culture)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Mycobacterium marinum strain ATCC BAA-535/M grown in Middlebrook 7H9 broth (0.2% glycerol, 10% albumin-dextrose complex) at 32 C; broth-microdilution MIC for clarithromycin (Ankomah 2012 Table 1): 1 mg/L",
    disease_state = "Not applicable (in-vitro culture)",
    dose_range = "Single-drug time-kill: clarithromycin at a range of concentrations, growth/death rates estimated over 72 h",
    regions = "USA (Emory University, Atlanta)",
    sampling = "Viable CFU plated at 12-h intervals over 72 h; analyses restricted to the exponential-growth/kill window",
    notes = "zmic and the concentration axis are in mg/L, not multiples of MIC (Ankomah 2012 Table 1). Clarithromycin is the most slowly killed of the five drugs (psimin only -0.0434 h-1). The time-kill experiment was repeated four times with good replication; Ankomah 2012 reports parameter standard errors (Table 1) but no between-replicate variability or residual-error magnitude. Starting density was approximately 5e6 CFU/mL in the diluted culture; the per-well density after the 200 uL-into-1.8 mL dilution is about 10-fold lower, which sets only the absolute CFU level and not the fitted rates."
  )

  ini({
    mic_pharmacodynamic <- 1.58
    label("Pharmacodynamic MIC zMIC, net growth zero (mg/L)") # Ankomah 2012 Table 1, row 'Clarithromycin', zMIC = 1.58 +/- 0.14 mg/L
    hill <- 0.783
    label("Hill steepness coefficient kappa of the net-growth curve (unitless)") # Ankomah 2012 Table 1, row 'Clarithromycin', kappa = 0.783 +/- 0.077
    kgrow_net_max <- 0.0483
    label("Drug-free net bacterial growth rate psimax = psi(0) (1/h)") # Ankomah 2012 Table 1, row 'Clarithromycin', psi_max = 0.0483 +/- 0.00068 h-1
    kgrow_net_min <- -0.0434
    label("Saturating net kill rate psimin = psi(Inf); negative (1/h)") # Ankomah 2012 Table 1, row 'Clarithromycin', psi_min = -0.0434 +/- 0.0013 h-1

    log10_cfu0 <- fixed(6.7)
    label("log10 starting M. marinum density (log10 CFU/mL)") # Ankomah 2012 Methods: cultures diluted to approximately 5e6 CFU/mL, log10 = 6.7

    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported by Ankomah 2012 (log10 CFU/mL)") # Ankomah 2012 Table 1 reports standard errors only, no residual SD
  })

  model({
    # Clarithromycin concentration a, held static in the central compartment
    # (no PK); expressed in mg/L.
    conc <- central
    ratio <- (conc / mic_pharmacodynamic)^hill

    # Regoes (2004) net-growth Hill function (Ankomah 2012 equations 1-2).
    mu <- (kgrow_net_max - kgrow_net_min) * ratio / (ratio - kgrow_net_min / kgrow_net_max)
    psi <- kgrow_net_max - mu

    d/dt(central) <- 0
    # Ankomah 2012 equation 4: dD/dt = psi * D (psi a natural per-capita rate),
    # so d(log10 bacteria)/dt = psi / ln(10).
    d/dt(bacteria) <- psi * bacteria
    bacteria(0) <- 10^log10_cfu0

    log_cfu <- log10(bacteria)
    log_cfu ~ add(addSd)
  })
}
