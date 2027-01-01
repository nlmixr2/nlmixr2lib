Yu_2016_cecropinA_LL1729_melittin <- function() {
  description <- "In vitro (Escherichia coli MG1655). Pharmacodynamic net-growth Hill model (Regoes 2004) for the three-AMP combination Cecropin A + LL 17-29 + Melittin against E. coli MG1655 in Yu 2016's in-vitro time-kill assay. The net bacterial growth rate psi(a) = kgrow_net_max - (kgrow_net_max - kgrow_net_min) * (a/zmic)^hill / ((a/zmic)^hill - kgrow_net_min/kgrow_net_max) (Yu 2016 equation 4), where a is the AMP(s) concentration in multiples of the broth-microdilution MIC, drives log10 CFU/mL as d/dt(bacteria) = log(10) * psi * bacteria. zmic is the pharmacodynamic MIC at which net growth is zero, hill (kappa) the steepness, kgrow_net_max the drug-free net growth rate and kgrow_net_min the saturating net kill rate (signed negative). Parameters are the MCMC posterior medians from Yu 2016 Table S2, row CecLLMel. Single in-vitro organism: Yu 2016 reports only 95% credible intervals, with no between-replicate variability or residual-error magnitude, so there are no eta terms and addSd is held at zero for typical-value simulation. The printed psi_max for this fit is 0.00 (95% CI 0.00-0.10), which rounds a small positive growth rate to zero and makes equation 4 ill-defined (division by psi_max); it is set here to 0.0025 log10 CFU/mL/h, the midpoint of the [0.000, 0.005) interval that rounds to 0.00 at two decimals, so psi(a) is well-defined. This affects only the near-zero-concentration plateau and is immaterial to the kill curve; see the vignette Assumptions and deviations."
  reference <- paste(
    "Yu G, Baeder DY, Regoes RR, Rolff J. (2016).",
    "Combination effects of antimicrobial peptides.",
    "Antimicrobial Agents and Chemotherapy 60(3):1717-1724.",
    "doi:10.1128/AAC.02434-15. PMCID: PMC4775937.",
    "Parameters from Table S2 of the supplement",
    "(AAC.02434-15_zac003164937so1.pdf).",
    sep = " "
  )
  vignette <- "Yu_2016_antimicrobial_peptides"
  units <- list(
    time = "h",
    dosing = "multiples of the broth-microdilution MIC (AMP(s) concentration, dosed into the static central compartment)",
    concentration = "log10 CFU/mL (observation)"
  )

  compartmentData <- list(
    central = list(
      analyte = "Cecropin A + LL 17-29 + Melittin (1:1:1 by volume of each 100x MIC stock)",
      units = "multiples of MIC",
      specimen = "culture medium",
      verified = TRUE
    ),
    bacteria = list(
      analyte = "Escherichia coli MG1655",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Escherichia coli MG1655 culture)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Escherichia coli MG1655 in Mueller-Hinton broth at 37 C; broth-microdilution MICs for this treatment (Yu 2016 Table S1): Cecropin A 1 ug/mL, LL 17-29 16 ug/mL, Melittin 4 ug/mL",
    disease_state = "Not applicable (in-vitro culture)",
    dose_range = "AMP(s) 2-fold concentration gradient starting at 100x MIC; this fit is the three-AMP combination Cecropin A + LL 17-29 + Melittin",
    regions = "Germany / Switzerland (Freie Universitat Berlin; ETH Zurich)",
    sampling = "Viable CFU plated every 20 min within the first hour of exposure; limit of detection 100 CFU",
    notes = "zmic is reported in multiples of the broth-microdilution MIC, not in ug/mL (Yu 2016 Table S2 footnote a). Biological replicates per treatment are shown as separate traces in supplement Figure S1; Yu 2016 reports no replicate count or residual-error magnitude, only 95% credible intervals from the rjags MCMC fit."
  )

  ini({
    mic_pharmacodynamic <- 0.14
    label("Pharmacodynamic MIC zMIC, net growth zero, in multiples of MIC (unitless)") # Yu 2016 Table S2, row 'CecLLMel', zMIC = 0.14 (95% CI 0.07,0.30); multiples of the measured MIC
    hill <- 7.05
    label("Hill steepness coefficient kappa of the net-growth curve (unitless)") # Yu 2016 Table S2, row 'CecLLMel', kappa = 7.05 (95% CI 6.44,7.71)
    kgrow_net_max <- 0.0025
    label("Drug-free net bacterial growth rate kgrow_net_max = psi(0) (log10 CFU/mL/h)") # Yu 2016 Table S2, row 'CecLLMel', psi_max = 0.00 (95% CI 0.00,0.10); set to 0.0025 to avoid the division-by-zero in equation 4 (see description)
    kgrow_net_min <- -5.83
    label("Saturating net kill rate kgrow_net_min = psi(Inf); negative (log10 CFU/mL/h)") # Yu 2016 Table S2, row 'CecLLMel', psi_min = -5.83 (95% CI -5.87,-5.78)

    log10_cfu0 <- fixed(7.3)
    label("log10 starting E. coli density (log10 CFU/mL)") # Yu 2016 Methods: 2x10^6 bacteria in 100 uL = 2x10^7 CFU/mL, log10 = 7.3

    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported by Yu 2016 (log10 CFU/mL)") # Yu 2016 Table S2 reports 95% CIs only, no residual SD
  })

  model({
    # AMP(s) concentration a, held static in the central compartment (no PK);
    # expressed in multiples of the broth-microdilution MIC.
    amp <- central
    ratio <- (amp / mic_pharmacodynamic)^hill

    # Regoes (2004) net-growth Hill function (Yu 2016 equations 3-4).
    mu <- (kgrow_net_max - kgrow_net_min) * ratio / (ratio - kgrow_net_min / kgrow_net_max)
    psi <- kgrow_net_max - mu

    d/dt(central) <- 0
    # Net growth / kill of log10(bacteria): d(log10 N)/dt = psi.
    d/dt(bacteria) <- log(10) * psi * bacteria
    bacteria(0) <- 10^log10_cfu0

    log_cfu <- log10(bacteria)
    log_cfu ~ add(addSd)
  })
}
