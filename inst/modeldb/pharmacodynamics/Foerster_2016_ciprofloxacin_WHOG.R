Foerster_2016_ciprofloxacin_WHOG <- function() {
  description <- "In vitro (Neisseria gonorrhoeae WHO G). Pharmacodynamic net-growth Hill model (Regoes 2004) for ciprofloxacin against the N. gonorrhoeae strain WHO G in Foerster 2016's in-vitro time-kill assay. The net bacterial growth rate psi(a) = kgrow_net_max - (kgrow_net_max - kgrow_net_min) * (a/zmic)^hill / ((a/zmic)^hill - kgrow_net_min/kgrow_net_max) drives bacterial density as d/dt(bacteria) = psi * bacteria, reproducing the paper's N(t) = N0 * exp(psi*t). psi is a natural-log net growth rate (1/h); zmic is the pharmacodynamic MIC (ug/mL) at which net growth is zero, hill (kappa) the Hill steepness, kgrow_net_max the drug-free net growth rate and kgrow_net_min the saturating net kill rate (signed negative). WHO G low-level-resistance strain, ciprofloxacin MIC 0.125 ug/mL (Foerster 2016). A single in-vitro strain with no reported between-replicate variability or residual-error magnitude, so there are no eta terms and addSd is held at zero for typical-value simulation."
  reference <- paste(
    "Foerster S, Unemo M, Hathaway LJ, Low N, Althaus CL. (2016).",
    "Time-kill curve analysis and pharmacodynamic modelling for in vitro",
    "evaluation of antimicrobials against Neisseria gonorrhoeae.",
    "BMC Microbiology 16:216. doi:10.1186/s12866-016-0838-9.",
    "PMCID: PMC5027106. Parameters from supplement Table S2 (ciprofloxacin, WHO reference strains).",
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
      analyte = "ciprofloxacin",
      units = "ug/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    bacteria = list(
      analyte = "Neisseria gonorrhoeae WHO G",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Neisseria gonorrhoeae WHO G culture)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Neisseria gonorrhoeae WHO G reference strain (low-level ciprofloxacin resistance; gyrA/parC/parE determinants); grown in GW medium at 35 C in a humid 5% CO2 atmosphere. Previously published ciprofloxacin MIC for WHO G: 0.125 ug/mL (Foerster 2016 Time-kill curves).",
    disease_state = "Not applicable (in-vitro time-kill assay)",
    dose_range = "11 doubling dilutions from 0.016x to 16x MIC plus an untreated control; drug added at t = 0 and viable CFU followed over 6 h",
    regions = "Switzerland / Sweden / UK (University of Bern; WHO Collaborating Centre Orebro; University of Bristol)",
    sampling = "Viable CFU/mL by a modified Miles and Misra method; growth rate estimated by linear regression of log colony counts over the first 6 h; limit of detection 100 CFU/mL",
    notes = "zmic is the fitted pharmacodynamic MIC in ug/mL (Foerster 2016 supplement Table S2, single experiment). The five WHO reference strains carry ciprofloxacin resistance determinants in gyrA, parC and parE, which shift the pharmacodynamic MIC (zMIC) upward and attenuate the bactericidal effect (higher kgrow_net_min) relative to the susceptible DG666 strain. Model-based standard errors are the single-fit SEs from Table S2; no residual-error magnitude is reported, so there are no eta terms. WHO G is the low-level-resistance (LLR) strain in Foerster 2016 Fig 4c."
  )

  ini({
    mic_pharmacodynamic <- 0.0327
    label("Pharmacodynamic MIC zMIC, net growth zero (ug/mL)") # Foerster 2016 Table S2, WHO G, zMIC = 0.0327 +/- 0.0094 ug/mL
    hill <- 0.69
    label("Hill steepness coefficient kappa of the net-growth curve (unitless)") # Foerster 2016 Table S2, WHO G, k = 0.69 +/- 0.14
    kgrow_net_max <- 0.86
    label("Drug-free net bacterial growth rate kgrow_net_max = psi(0) (1/h)") # Foerster 2016 Table S2, WHO G, psi_max = 0.86 +/- 0.12 /h
    kgrow_net_min <- -2.22
    label("Saturating net kill rate kgrow_net_min = psi(Inf); negative (1/h)") # Foerster 2016 Table S2, WHO G, psi_min = -2.22 +/- 0.35 /h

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
