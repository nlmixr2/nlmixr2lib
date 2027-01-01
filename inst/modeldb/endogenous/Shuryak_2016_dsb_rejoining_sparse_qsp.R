Shuryak_2016_dsb_rejoining_sparse_qsp <- function() {
  description <- paste(
    "QSP (radiobiology). Yeast (Saccharomyces cerevisiae). Shuryak 2016",
    "radiation-dependent (RD) model of DNA double strand break (DSB)",
    "rejoining kinetics for SPARSELY-ionizing radiation (30 MeV electrons and",
    "Co-60 gamma-rays, LET ~0.2 keV/um). Radiation delivered at dose rate",
    "rad_dose_rate (Gy/h) produces three DSB classes per unit dose: quickly-",
    "rejoinable (dsb_quick, yield_quick), slowly-rejoinable (dsb_slow,",
    "yield_slow) and unrejoinable (dsb_unrej, yield_unrej). dsb_quick rejoins",
    "at krej_quick and dsb_slow at krej_slow; dsb_unrej never rejoins.",
    "Radiation converts dsb_quick to dsb_slow and dsb_slow to dsb_unrej at",
    "rates proportional to the dose rate (kconv_quick*R and kconv_slow*R),",
    "which reproduces the observed increase in the slowly-rejoinable /",
    "unrejoinable fraction with increasing dose and dose rate (Eq 1). Total",
    "DSB per cell (dsb_total) is the observed output. Time in hours, dose in",
    "Gy. Deterministic (maximum-likelihood fit with constant-variance",
    "Gaussian error): no IIV and no residual-error parameter. Fit jointly to",
    "the high- and low-dose-rate single- and split-dose sparsely-ionizing",
    "data (Table 1, sparsely-ionizing RD column). The densely-ionizing",
    "(alpha-particle) fit is the sibling model",
    "Shuryak_2016_dsb_rejoining_dense_qsp.",
    sep = " "
  )
  reference <- paste(
    "Shuryak I, Brenner DJ (2016). Mechanistic Modeling of Dose and Dose Rate",
    "Dependences of Radiation-Induced DNA Double Strand Break Rejoining",
    "Kinetics in Saccharomyces cerevisiae. PLoS One 11(1):e0146407.",
    "doi:10.1371/journal.pone.0146407. PMID: 26741137. PMCID: PMC4711806.",
    "ODE system Eq 1; best-fit parameters Table 1 (sparsely-ionizing, RD).",
    "Analytic solution in S2 Appendix; digitized data in S1 Appendix.",
    sep = " "
  )
  vignette <- "Shuryak_2016_dsb_rejoining"
  units <- list(
    time = "h",
    dosing = paste(
      "none (radiation is not a dosing event: the total dose rad_dose (Gy) is",
      "delivered at constant dose rate rad_dose_rate (Gy/h) over the interval",
      "0 to rad_dose/rad_dose_rate hours, after which only rejoining occurs;",
      "no drug)",
      sep = " "
    ),
    concentration = "DSB per cell (number of DNA double strand breaks per yeast cell)"
  )

  # No drug and no measured covariates: radiation dose and dose rate are
  # scenario inputs carried as parameters (rad_dose, rad_dose_rate), following
  # the QSP scenario-input pattern of Yang_2007_arachidonicAcid_qsp.
  covariateData <- list()

  # Three latent DSB-count states of the RD mechanism (Fig 1A); none maps onto
  # a canonical PK compartment role, so they are declared paper-specific.
  paper_specific_compartments <- c("dsb_quick", "dsb_slow", "dsb_unrej")
  paper_specific_parameters <- c(
    "yield_quick",
    "yield_slow",
    "yield_unrej",
    "krej_quick",
    "krej_slow",
    "kconv_quick",
    "kconv_slow",
    "rad_dose_rate"
  )

  compartmentData <- list(
    dsb_quick = list(
      analyte = "quickly-rejoinable DNA double strand breaks (DSB1)",
      units = "DSB per cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    dsb_slow = list(
      analyte = "slowly-rejoinable DNA double strand breaks (DSB2)",
      units = "DSB per cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    dsb_unrej = list(
      analyte = "unrejoinable DNA double strand breaks (DSB3)",
      units = "DSB per cell",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "yeast (Saccharomyces cerevisiae, petite mutant diploid strain 211*B)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "Not applicable: irradiated yeast cells held under non-growth",
      "conditions so that DSB rejoining proceeds without cell proliferation.",
      sep = " "
    ),
    dose_range = paste(
      "Sparsely-ionizing radiation. 30 MeV electrons at a high dose rate",
      "(7800 Gy/h): single doses 300-2400 Gy or split doses 900-2400 Gy per",
      "fraction separated by 16-48 h; rejoining time 0-72 h (reference 38).",
      "Co-60 gamma-rays at a low dose rate (~33 Gy/h): single doses",
      "1250-2400 Gy; rejoining time 0-36 h (reference 39).",
      sep = " "
    ),
    notes = paste(
      "278 digitized data points total (186 sparsely-ionizing, 92 densely-",
      "ionizing); the sparsely-ionizing data (157 high-dose-rate and 29 low-",
      "dose-rate points) were fitted jointly to one RD parameter set. Data",
      "digitized by the original authors from Frankenberg-Schwager et al.",
      "(references 38-41) with GetData Graph Digitizer; point values in the",
      "S1 Appendix. Parameters estimated by maximum likelihood (Maple 17,",
      "constant-variance Gaussian error) with all parameters restricted to",
      ">= 0; 95% CIs by profile likelihood.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # RD model best-fit parameters, Table 1 (sparsely-ionizing, RD column).
    # 95% profile-likelihood CIs in the trailing comments. All values are
    # fixed point estimates of a deterministic maximum-likelihood fit (no
    # reported estimation of between-cell variability), so each is wrapped in
    # fixed(). Yields per unit dose are in 1/Gy; rejoining rates in 1/h;
    # conversion coefficients in 1/Gy (the conversion RATE is the coefficient
    # times the dose rate R).
    # =====================================================================
    yield_quick <- fixed(0.0608)
    label("Yield of quickly-rejoinable DSBs per unit dose, k1 (1/Gy)") # Table 1: k1 = 6.08 (5.83, 6.23) x 10^-2 Gy-1
    yield_slow <- fixed(0.00783)
    label("Yield of slowly-rejoinable DSBs per unit dose, k2 (1/Gy)") # Table 1: k2 = 7.83 (3.52, 10.5) x 10^-3 Gy-1
    yield_unrej <- fixed(0)
    label("Yield of directly-unrejoinable DSBs per unit dose, k3 (1/Gy)") # Table 1: k3 = 0 Gy-1 (best fit at the >=0 boundary)
    krej_quick <- fixed(1.07)
    label("Rejoining rate of quickly-rejoinable DSBs, v1 (1/h)") # Table 1: v1 = 1.07 (0.73, 2.12) h-1
    krej_slow <- fixed(0.0444)
    label("Rejoining rate of slowly-rejoinable DSBs, v2 (1/h)") # Table 1: v2 = 4.44 (3.65, 5.28) x 10^-2 h-1
    kconv_quick <- fixed(0.00122)
    label("Dose-rate conversion coefficient quick->slow, q1 (1/Gy)") # Table 1: q1 = 1.22 (1.03, 1.41) x 10^-3 Gy-1
    kconv_slow <- fixed(0.000267)
    label("Dose-rate conversion coefficient slow->unrejoinable, q2 (1/Gy)") # Table 1: q2 = 2.67 (2.02, 3.01) x 10^-4 Gy-1

    # ---------------------------------------------------------------------
    # Scenario inputs (overridden per simulated exposure). Defaults reproduce
    # the 2400 Gy high-dose-rate single-electron exposure whose 72 h RD
    # prediction (28.4 DSB/cell) is quoted in Results.
    # ---------------------------------------------------------------------
    rad_dose <- fixed(2400)
    label("Total radiation dose delivered, D (Gy)") # Results: 2400 Gy HDR electron exposure
    rad_dose_rate <- fixed(7800)
    label("Radiation dose rate during exposure, R (Gy/h)") # Methods: 30 MeV electrons at 7800 Gy/h (HDR)
  })

  model({
    # Irradiation duration (h); radiation is on during 0 <= t < texp and the
    # instantaneous dose rate rr equals rad_dose_rate during that window and 0
    # afterwards. This reproduces a single continuous exposure of total dose
    # rad_dose; see the vignette for the split-dose extension.
    texp <- rad_dose / rad_dose_rate
    rr <- rad_dose_rate * (t < texp)

    # RD system, Eq 1. Radiation produces each class at yield_i * R, converts
    # quick->slow and slow->unrejoinable at (kconv_i * R), and the two
    # rejoinable classes decay at krej_i.
    d/dt(dsb_quick) <- yield_quick * rr - (krej_quick + kconv_quick * rr) * dsb_quick
    d/dt(dsb_slow) <- yield_slow * rr - (krej_slow + kconv_slow * rr) * dsb_slow +
      kconv_quick * rr * dsb_quick
    d/dt(dsb_unrej) <- yield_unrej * rr + kconv_slow * rr * dsb_slow

    # No DSBs are present before irradiation.
    dsb_quick(0) <- 0
    dsb_slow(0) <- 0
    dsb_unrej(0) <- 0

    # Observed output: total DSBs per cell summed over the three classes.
    dsb_total <- dsb_quick + dsb_slow + dsb_unrej
  })
}
