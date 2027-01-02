Foerster_2016_benzylpenicillin <- function() {
  description <- "In vitro (Neisseria gonorrhoeae DG666). Pharmacodynamic net-growth Hill model (Regoes 2004) for benzylpenicillin against the N. gonorrhoeae strain DG666 in Foerster 2016's in-vitro time-kill assay. The net bacterial growth rate psi(a) = kgrow_net_max - (kgrow_net_max - kgrow_net_min) * (a/zmic)^hill / ((a/zmic)^hill - kgrow_net_min/kgrow_net_max) drives bacterial density as d/dt(bacteria) = psi * bacteria, reproducing the paper's N(t) = N0 * exp(psi*t). psi is a natural-log net growth rate (1/h); zmic is the pharmacodynamic MIC (ug/mL) at which net growth is zero, hill (kappa) the Hill steepness, kgrow_net_max the drug-free net growth rate and kgrow_net_min the saturating net kill rate (signed negative). Etest broth MIC of benzylpenicillin for DG666 was 0.032 ug/mL; growth rates at very high concentrations deviated from the sigmoidal model and were excluded before fitting (Foerster 2016 Table 1 and Results). A single in-vitro strain with no reported between-replicate variability or residual-error magnitude, so there are no eta terms and addSd is held at zero for typical-value simulation."
  reference <- paste(
    "Foerster S, Unemo M, Hathaway LJ, Low N, Althaus CL. (2016).",
    "Time-kill curve analysis and pharmacodynamic modelling for in vitro",
    "evaluation of antimicrobials against Neisseria gonorrhoeae.",
    "BMC Microbiology 16:216. doi:10.1186/s12866-016-0838-9.",
    "PMCID: PMC5027106. Parameters from Table 1 (strain DG666).",
    sep = " "
  )
  vignette <- "Foerster_2016_gonorrhoeae_timekill"
  units <- list(
    time = "h",
    dosing = "ug/mL (antimicrobial concentration, dosed into the static central compartment)",
    concentration = "log10 CFU/mL (observation)"
  )

  compartmentData <- list(
    central = list(
      analyte = "benzylpenicillin",
      units = "ug/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    bacteria = list(
      analyte = "Neisseria gonorrhoeae DG666",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Neisseria gonorrhoeae DG666 culture)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Neisseria gonorrhoeae DG666, a wild-type clinical isolate (1964) susceptible to all nine antimicrobials tested; grown in GW medium at 35 C in a humid 5% CO2 atmosphere. Etest broth MIC of benzylpenicillin for DG666: 0.032 ug/mL (Foerster 2016 Table 1).",
    disease_state = "Not applicable (in-vitro time-kill assay)",
    dose_range = "11 doubling dilutions from 0.016x to 16x MIC plus an untreated control; drug added at t = 0 and viable CFU followed over 6 h",
    regions = "Switzerland / Sweden / UK (University of Bern; WHO Collaborating Centre Orebro; University of Bristol)",
    sampling = "Viable CFU/mL by a modified Miles and Misra method; growth rate estimated by linear regression of log colony counts over the first 6 h; limit of detection 100 CFU/mL",
    notes = "zmic is the fitted pharmacodynamic MIC in ug/mL (Foerster 2016 Table 1), distinct from the measured Etest MIC. Parameters are arithmetic means of two independent experiments (Foerster 2016 Table 1; the two single-experiment fits are in supplement Table S1). Only between-experiment standard deviations are reported, with no within-experiment residual-error magnitude, so there are no eta terms. Time-dependent killing: the net growth rate dropped again at very high concentrations, which did not follow the sigmoidal model; those high-concentration points were removed by the authors before fitting, so the parameters are valid only within the studied concentration range."
  )

  ini({
    mic_pharmacodynamic <- 0.004
    label("Pharmacodynamic MIC zMIC, net growth zero (ug/mL)") # Foerster 2016 Table 1, benzylpenicillin, zMIC = 0.004 +/- 0.002 ug/mL
    hill <- 1.1
    label("Hill steepness coefficient kappa of the net-growth curve (unitless)") # Foerster 2016 Table 1, benzylpenicillin, k = 1.1 +/- 0.1
    kgrow_net_max <- 0.9
    label("Drug-free net bacterial growth rate kgrow_net_max = psi(0) (1/h)") # Foerster 2016 Table 1, benzylpenicillin, psi_max = 0.9 +/- 0.2 /h
    kgrow_net_min <- -1.6
    label("Saturating net kill rate kgrow_net_min = psi(Inf); negative (1/h)") # Foerster 2016 Table 1, benzylpenicillin, psi_min = -1.6 +/- 0.6 /h

    log10_cfu0 <- fixed(5.4)
    label("log10 starting N. gonorrhoeae density (log10 CFU/mL)") # Foerster 2016 Methods: 0.5 McFarland (1.5e8 CFU/mL) diluted 30 uL in 15 mL then 90:100 with drug ~= 2.7e5 CFU/mL; vertical anchor only, confirmed against Fig 2/3 t=0 (~1e5 CFU/mL)

    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported by Foerster 2016 (log10 CFU/mL)") # Foerster 2016 reports only between-experiment SDs, no within-experiment residual SD
  })

  model({
    # Antimicrobial concentration a (ug/mL), held static in the central
    # compartment (no PK in an in-vitro time-kill assay).
    amp <- central
    ratio <- (amp / mic_pharmacodynamic)^hill

    # Regoes (2004) net-growth Hill function (Foerster 2016 Pharmacodynamic model
    # equation): psi(a) = kgrow_net_max - mu(a).
    mu <- (kgrow_net_max - kgrow_net_min) * ratio / (ratio - kgrow_net_min / kgrow_net_max)
    psi <- kgrow_net_max - mu

    d/dt(central) <- 0
    # Net natural-log growth / kill of the bacterial count, reproducing the
    # paper's N(t) = N0 * exp(psi*t): d(ln N)/dt = psi.
    d/dt(bacteria) <- psi * bacteria
    bacteria(0) <- 10^log10_cfu0

    log_cfu <- log10(bacteria)
    log_cfu ~ add(addSd)
  })
}
