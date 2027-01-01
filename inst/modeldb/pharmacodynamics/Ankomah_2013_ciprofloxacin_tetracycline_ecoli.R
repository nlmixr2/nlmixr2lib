Ankomah_2013_ciprofloxacin_tetracycline_ecoli <- function() {
  description <- "In vitro (Escherichia coli CAB1 (O18:K1:H7)). Pharmacodynamic net-growth Hill model (Regoes 2004) for the two-drug combination Ciprofloxacin + Tetracycline against Escherichia coli CAB1 (O18:K1:H7) in Ankomah 2013's in-vitro time-kill assay. The net bacterial growth rate psi(a) = psimax - (psimax - psimin) * (a/zmic)^hill / ((a/zmic)^hill - psimin/psimax) (equation 1, following Regoes 2004), where a is the combined antibiotic concentration in Cidal Units (xCU; the sum of equal multiples of each drug's CLSI MIC), drives bacterial density as d/dt(bacteria) = psi * bacteria with psi on the natural-log scale (per hour; dN/dt = psi * N, so d(ln N)/dt = psi). zmic is the realized combined MIC (rMIC) at which net growth is zero, hill (kappa) the steepness, psimax the drug-free net growth rate and psimin the saturating net kill rate (signed negative). Parameters are the fitted estimates from Ankomah 2013 Table S1, row 'Ciprofloxacin + Tetracycline'; the Hill function was fit to the exponential kill phase (0 to 1 h). Single in-vitro organism: Ankomah 2013 reports estimates with standard errors but no between-replicate variability or residual-error magnitude for the Hill fit, so there are no eta terms and addSd is held at zero for typical-value simulation."
  reference <- paste(
    "Ankomah P, Levin BR. (2013).",
    "The pharmaco-, population and evolutionary dynamics of multi-drug therapy:",
    "experiments with S. aureus and E. coli and computer simulations.",
    "PLoS Pathogens 9(4):e1003300.",
    "doi:10.1371/journal.ppat.1003300. PMID: 23593006. PMCID: PMC3617031.",
    "Pharmacodynamic Hill function: equation 1 (Materials and Methods), following",
    "Regoes RR et al., Antimicrob Agents Chemother 2004;48:3670-3676.",
    "Parameter estimates (psimax, psimin, kappa, rMIC) and standard errors from",
    "Table S1 of the supplement (row 'Ciprofloxacin + Tetracycline').",
    sep = " "
  )
  vignette <- "Ankomah_2013_antibiotic_timekill"
  units <- list(
    time = "h",
    dosing = "multiples of the CLSI MIC (antibiotic concentration in Cidal Units, dosed into the static central compartment)",
    concentration = "log10 CFU/mL (observation)"
  )

  compartmentData <- list(
    central = list(
      analyte = "Ciprofloxacin + Tetracycline",
      units = "multiples of MIC (xCU)",
      specimen = "culture medium",
      verified = TRUE
    ),
    bacteria = list(
      analyte = "Escherichia coli CAB1 (O18:K1:H7)",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Escherichia coli CAB1, O18:K1:H7)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Escherichia coli CAB1 (O18:K1:H7) in lysogeny broth (LB) at 37 C with shaking (200 rpm); starting density approximately 1e7 CFU/mL",
    disease_state = "Not applicable (in-vitro culture)",
    dose_range = "antibiotic concentration gradient 0, 0.1-0.2x, 0.5x, 1x, 2.5x, 5x and 10x MIC; this fit is the two-drug combination Ciprofloxacin + Tetracycline",
    sampling = "viable CFU plated over the exponential kill phase (0 to 1 h)",
    notes = "Concentrations are expressed in Cidal Units (xCU): for a single drug 1 xCU = 1x its CLSI broth-microdilution MIC, and for a pair 1 xCU is the sum of equal fractions of each drug's CLSI MIC (Loewe additivity). zmic (the realized MIC) is in the same xCU units (Ankomah 2013 Materials and Methods, 'Pharmacodynamic functions'). The absolute CLSI MIC values in ug/mL are not tabulated in the paper."
  )

  ini({
    mic_pharmacodynamic <- 2.22
    label("Realized MIC (rMIC) where net growth is zero, in multiples of MIC/xCU (unitless)") # Table S1, row 'Ciprofloxacin + Tetracycline', MIC or rMIC = 2.22 +/- 0.13; multiples of the CLSI MIC
    hill <- 2.56
    label("Hill steepness coefficient kappa of the net-growth curve (unitless)") # Table S1, row 'Ciprofloxacin + Tetracycline', kappa = 2.56 +/- 0.29
    kgrow_net_max <- 1.91
    label("Drug-free net bacterial growth rate psimax = psi(0), natural-log-scale net rate (1/h)") # Table S1, row 'Ciprofloxacin + Tetracycline', psimax = 1.91 +/- 0.15 per h; dN/dt = psi * N on the natural-log scale
    kgrow_net_min <- -5.69
    label("Saturating net kill rate psimin = psi(Inf), negative, natural-log-scale net rate (1/h)") # Table S1, row 'Ciprofloxacin + Tetracycline', psimin = -5.69 +/- 0.22 per h

    log10_cfu0 <- fixed(7)
    label("log10 starting bacterial density (log10 CFU/mL)") # Methods: cultures grown to approximately 1e7 cells/mL before antibiotic addition

    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported for the Hill fit (log10 CFU/mL)") # Table S1 reports estimates +/- SE only, no residual SD
  })

  model({
    # Antibiotic concentration a, held static in the central compartment (no PK);
    # expressed in Cidal Units (multiples of the CLSI MIC).
    conc <- central
    ratio <- (conc / mic_pharmacodynamic)^hill

    # Regoes (2004) four-parameter net-growth Hill function (equation 1). psi is
    # the net per-capita growth rate on the natural-log scale (per hour).
    mu <- (kgrow_net_max - kgrow_net_min) * ratio / (ratio - kgrow_net_min / kgrow_net_max)
    kgrow_net <- kgrow_net_max - mu

    d/dt(central) <- 0
    # Net growth / kill: dN/dt = psi * N (Regoes natural-log-scale rate).
    d/dt(bacteria) <- kgrow_net * bacteria
    bacteria(0) <- 10^log10_cfu0

    log_cfu <- log10(bacteria)
    log_cfu ~ add(addSd)
  })
}
