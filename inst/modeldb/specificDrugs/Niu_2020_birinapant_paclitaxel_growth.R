Niu_2020_birinapant_paclitaxel_growth <- function() {
  description <- paste(
    "In vitro (PANC-1 human pancreatic adenocarcinoma cell line).",
    "Pharmacodynamic cell growth kinetic model of synergistic birinapant (BRP) and",
    "paclitaxel (PTX) cytotoxicity over 120 h in 96-well plates (SRB assay; Niu 2020",
    "Fig. 1a, Supplementary Tables S1 and S4). Untreated PANC-1 cells proliferate",
    "exponentially with first-order net growth rate constant kG = 0.0225 1/h",
    "(doubling time 30.8 h). Static medium concentrations of birinapant and",
    "paclitaxel drive concentration-dependent killing through nonlinear Hill",
    "functions passed through three-compartment signal-transduction delay chains",
    "(mean transit times 11.0 h for birinapant and 4.62 h for paclitaxel) whose",
    "terminal signals sum to remove proliferating cells. A dimensionless",
    "drug-interaction multiplier psi = 0.690 scales both KC50 values when both",
    "drugs are present simultaneously (synergy, psi < 1; fixed to 1 for single-drug",
    "and vehicle-control exposures). Combined additive and proportional residual",
    "error (ADAPT5 variance model Var = (delta + sigma * N)^2). Companion",
    "multi-scale proteomics-based cell cycle and apoptosis QSP model:",
    "modellib('Niu_2020_birinapant_paclitaxel_qsp').",
    sep = " "
  )
  reference <- paste(
    "Niu J, Wang X, Qu J, Mager DE, Straubinger RM. (2020).",
    "Pharmacodynamic modeling of synergistic birinapant/paclitaxel interactions in",
    "pancreatic cancer cells. BMC Cancer 20:1024.",
    "doi:10.1186/s12885-020-07398-9. PMID: 33097020. PMCID: PMC7583190.",
    "Model structure: Methods ('Cell growth kinetic model'), Fig. 1a, and",
    "Supplementary Table S1 (Eqs 1-3). Parameter estimates: Results ('Effects of",
    "paclitaxel and birinapant on PANC-1 cell proliferation') and Supplementary",
    "Table S4.",
    sep = " "
  )
  vignette <- "Niu_2020_birinapant_paclitaxel"
  paper_specific_parameters <- c("lkmax_brp", "lkmax_ptx", "lsf_kc50_combination")
  units <- list(
    time = "h",
    dosing = "nmol/L",
    concentration = "nmol/L"
  )

  # Static in vitro bath exposures: the 'dose' at time 0 is the medium
  # concentration (nmol/L) placed directly into `birinapant` and/or `paclitaxel`.
  dosing <- c("birinapant", "paclitaxel")

  # Paper-mechanistic states for the static drug baths and the two
  # 3-compartment drug-effect signal transduction chains (S1B..S3B and
  # S1P..S3P in Supplementary Table S1). `viability` is canonical.
  paper_specific_compartments <- c(
    "birinapant",
    "paclitaxel",
    "sig_brp1",
    "sig_brp2",
    "sig_brp3",
    "sig_ptx1",
    "sig_ptx2",
    "sig_ptx3"
  )

  compartmentData <- list(
    birinapant = list(
      analyte = "birinapant",
      units = "nmol/L",
      specimen = "administration site",
      verified = TRUE
    ),
    paclitaxel = list(
      analyte = "paclitaxel",
      units = "nmol/L",
      specimen = "administration site",
      verified = TRUE
    ),
    viability = list(
      analyte = "PANC-1 cell proliferation (SRB viability ratio) normalized to T0 (N)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    sig_brp1 = list(
      analyte = "birinapant cytotoxic signal transduction compartment 1 (S1B)",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    sig_brp2 = list(
      analyte = "birinapant cytotoxic signal transduction compartment 2 (S2B)",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    sig_brp3 = list(
      analyte = "birinapant cytotoxic signal transduction compartment 3 (S3B)",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    sig_ptx1 = list(
      analyte = "paclitaxel cytotoxic signal transduction compartment 1 (S1P)",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    sig_ptx2 = list(
      analyte = "paclitaxel cytotoxic signal transduction compartment 2 (S2P)",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    sig_ptx3 = list(
      analyte = "paclitaxel cytotoxic signal transduction compartment 3 (S3P)",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (PANC-1 human pancreatic adenocarcinoma cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    cell_line = "PANC-1 human pancreatic adenocarcinoma (ATCC; KRAS G12D, TP53 R273H, homozygous CDKN2A deletion)",
    system = "96-well plates (surface area 0.32 cm^2/well), seeded at 3.0e3 cells/well, adhered overnight (~18 h), then exposed to drug(s) or 0.1% (v/v) DMSO vehicle for up to 120 h; proliferation quantified in triplicate at 24, 48, 72, 96, and 120 h by sulforhodamine B (SRB) assay normalized to mean density at T0",
    medium = "DMEM with 10% (v/v) FBS, 5% CO2 at 37 C",
    disease_state = "Pancreatic adenocarcinoma (in vitro cell line)",
    dose_range = "Paclitaxel 2.5-60 nmol/L (6 concentrations), birinapant 15-1000 nmol/L (4 concentrations), and 24 paired BRP/PTX combinations",
    notes = paste(
      "Fit in ADAPT5 by maximum likelihood estimation with variance model",
      "Var = (delta + sigma * N)^2 (Methods, 'Cell growth kinetic model';",
      "Supplementary Tables S1 and S4). No inter-replicate random effects (IIV)",
      "were estimated. Both drugs are assumed stable in culture medium across",
      "the 120 h assay."
    )
  )

  ini({
    # Proliferation rate (Supplementary Table S4)
    lkgrow <- log(2.25e-2)
    label("First-order net cell proliferation rate constant, kG (1/h)") # Supplementary Table S4: kG = 2.25e-2 h-1 (CV 1.08%)

    # Birinapant cytotoxic signal parameters (Supplementary Table S4)
    lkmax_brp <- log(1.53e-2)
    label("Maximum cell killing rate constant for birinapant, KmaxB (1/h)") # Supplementary Table S4: Kmax Birinapant = 1.53e-2 h-1 (CV 18.1%)
    lkc50_brp <- log(277)
    label("Birinapant concentration inducing 50% of maximum cell killing, KC50B (nmol/L)") # Supplementary Table S4: KC50 Birinapant = 277 nM (CV 40.6%)
    hill_brp <- 0.823
    label("Hill coefficient for birinapant cell killing, gammaB (unitless)") # Supplementary Table S4: gamma Birinapant = 0.823 (CV 13.9%); natural scale per Hill convention
    lmtt_brp <- log(11.0)
    label("Mean transit time per signal compartment for birinapant, tauB (h)") # Supplementary Table S4: tau Birinapant = 11.0 h (CV 16.4%)

    # Paclitaxel cytotoxic signal parameters (Supplementary Table S4)
    lkmax_ptx <- log(2.33e-2)
    label("Maximum cell killing rate constant for paclitaxel, KmaxP (1/h)") # Supplementary Table S4: Kmax Paclitaxel = 2.33e-2 h-1 (CV 3.30%)
    lkc50_ptx <- log(18.3)
    label("Paclitaxel concentration inducing 50% of maximum cell killing, KC50P (nmol/L)") # Supplementary Table S4: KC50 Paclitaxel = 18.3 nM (CV 3.52%)
    hill_ptx <- 2.73
    label("Hill coefficient for paclitaxel cell killing, gammaP (unitless)") # Supplementary Table S4: gamma Paclitaxel = 2.73 (CV 5.48%); natural scale per Hill convention
    lmtt_ptx <- log(4.62)
    label("Mean transit time per signal compartment for paclitaxel, tauP (h)") # Supplementary Table S4: tau Paclitaxel = 4.62 h (CV 9.72%)

    # Drug-drug interaction parameter (Supplementary Table S4)
    lsf_kc50_combination <- log(0.690)
    label("Synergy interaction factor multiplying KC50 under combined exposure, psi (unitless)") # Supplementary Table S4: Psi = 0.690 (CV 3.71%; 95% CI 0.64-0.74 in Results)

    # Residual error model: ADAPT5 Var = (delta + sigma * N)^2 (Supplementary Tables S1 & S4)
    addSd <- 0.0788
    label("Additive residual SD intercept on normalized cell viability, delta (unitless)") # Supplementary Table S4: delta = 0.0788 (CV 16.2%)
    propSd <- 0.106
    label("Proportional residual SD slope on normalized cell viability, sigma (fraction)") # Supplementary Table S4: sigma = 0.106 (CV 6.46%)
  })

  model({
    # 1. Back-transformed structural parameters
    kgrow <- exp(lkgrow)
    kmax_brp <- exp(lkmax_brp)
    kc50_brp <- exp(lkc50_brp)
    mtt_brp <- exp(lmtt_brp)
    kmax_ptx <- exp(lkmax_ptx)
    kc50_ptx <- exp(lkc50_ptx)
    mtt_ptx <- exp(lmtt_ptx)
    sf_kc50_combination <- exp(lsf_kc50_combination)

    # 2. Interaction term (Fig. 1a caption: fixed to 1 for single-drug
    # treatment, fitted psi for drug combinations)
    psi_eff <- 1
    if (birinapant > 0 && paclitaxel > 0) {
      psi_eff <- sf_kc50_combination
    }

    # 3. Concentration-dependent killing inputs (Supplementary Table S1, Eq 2)
    k_brp <- 0
    if (birinapant > 0) {
      k_brp <- kmax_brp * birinapant^hill_brp /
        (birinapant^hill_brp + (psi_eff * kc50_brp)^hill_brp)
    }
    k_ptx <- 0
    if (paclitaxel > 0) {
      k_ptx <- kmax_ptx * paclitaxel^hill_ptx /
        (paclitaxel^hill_ptx + (psi_eff * kc50_ptx)^hill_ptx)
    }

    # 4. ODE system (Supplementary Table S1, Eqs 1-3)
    # Static medium drug concentrations (Methods, 'Major assumptions in the models')
    d/dt(birinapant) <- 0
    d/dt(paclitaxel) <- 0

    # Normalized cell number / viability ratio N(t)
    d/dt(viability) <- kgrow * viability - (sig_brp3 + sig_ptx3) * viability
    viability(0) <- 1

    # Birinapant 3-compartment signal transduction chain
    d/dt(sig_brp1) <- (k_brp - sig_brp1) / mtt_brp
    d/dt(sig_brp2) <- (sig_brp1 - sig_brp2) / mtt_brp
    d/dt(sig_brp3) <- (sig_brp2 - sig_brp3) / mtt_brp

    # Paclitaxel 3-compartment signal transduction chain
    d/dt(sig_ptx1) <- (k_ptx - sig_ptx1) / mtt_ptx
    d/dt(sig_ptx2) <- (sig_ptx1 - sig_ptx2) / mtt_ptx
    d/dt(sig_ptx3) <- (sig_ptx2 - sig_ptx3) / mtt_ptx

    # 5. Observation and ADAPT5 combined1 residual error: Var = (addSd + propSd * viability)^2
    viability ~ add(addSd) + prop(propSd) + combined1()
  })
}
