Shuryak_2016_dsb_rejoining_dense_qsp <- function() {
  description <- paste(
    "QSP (radiobiology). Yeast (Saccharomyces cerevisiae). Shuryak 2016",
    "radiation-dependent (RD) model of DNA double strand break (DSB)",
    "rejoining kinetics for DENSELY-ionizing radiation (3.5 MeV",
    "alpha-particles, LET ~113 keV/um). Radiation delivered at dose rate",
    "rad_dose_rate (Gy/h) produces three DSB classes per unit dose: quickly-",
    "rejoinable (dsb_quick, yield_quick), slowly-rejoinable (dsb_slow,",
    "yield_slow) and unrejoinable (dsb_unrej, yield_unrej). dsb_quick rejoins",
    "at krej_quick and dsb_slow at krej_slow; dsb_unrej never rejoins.",
    "Radiation converts dsb_quick to dsb_slow and dsb_slow to dsb_unrej at",
    "rates proportional to the dose rate (kconv_quick*R and kconv_slow*R)",
    "(Eq 1). For alpha-particles the best fit has only slowly-rejoinable DSBs",
    "produced directly (yield_quick = yield_unrej = 0, krej_quick = 0,",
    "kconv_quick = 0); the slowly-rejoinable rejoining rate matches the",
    "sparsely-ionizing value while the slow->unrejoinable conversion is about",
    "twofold higher. Total DSB per cell (dsb_total) is the observed output.",
    "Time in hours, dose in Gy. Deterministic (maximum-likelihood fit with",
    "constant-variance Gaussian error): no IIV and no residual-error",
    "parameter. Fit to the high-dose-rate single-dose alpha-particle data",
    "(Table 1, densely-ionizing RD column). The sparsely-ionizing (electron /",
    "gamma-ray) fit is the sibling model Shuryak_2016_dsb_rejoining_sparse_qsp.",
    sep = " "
  )
  reference <- paste(
    "Shuryak I, Brenner DJ (2016). Mechanistic Modeling of Dose and Dose Rate",
    "Dependences of Radiation-Induced DNA Double Strand Break Rejoining",
    "Kinetics in Saccharomyces cerevisiae. PLoS One 11(1):e0146407.",
    "doi:10.1371/journal.pone.0146407. PMID: 26741137. PMCID: PMC4711806.",
    "ODE system Eq 1; best-fit parameters Table 1 (densely-ionizing, RD).",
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

  covariateData <- list()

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
      "Densely-ionizing radiation. 3.5 MeV alpha-particles at a high dose",
      "rate (1400 Gy/h): single doses 100-600 Gy; rejoining time 0-72 h",
      "(references 40-41).",
      sep = " "
    ),
    notes = paste(
      "92 digitized densely-ionizing data points (all high dose rate), fitted",
      "separately from the sparsely-ionizing data. Data digitized by the",
      "original authors from Frankenberg-Schwager et al. (references 40-41)",
      "with GetData Graph Digitizer; point values in the S1 Appendix.",
      "Parameters estimated by maximum likelihood (Maple 17, constant-variance",
      "Gaussian error) with all parameters restricted to >= 0; 95% CIs by",
      "profile likelihood.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # RD model best-fit parameters, Table 1 (densely-ionizing, RD column).
    # 95% profile-likelihood CIs in the trailing comments. Deterministic
    # maximum-likelihood point estimates, each wrapped in fixed(). Yields per
    # unit dose in 1/Gy; rejoining rates in 1/h; conversion coefficients in
    # 1/Gy (conversion RATE = coefficient times dose rate R). For alpha-
    # particles only the slowly-rejoinable class is produced directly, so
    # yield_quick, yield_unrej, krej_quick and kconv_quick are 0 at the best
    # fit (>= 0 boundary).
    # =====================================================================
    yield_quick <- fixed(0)
    label("Yield of quickly-rejoinable DSBs per unit dose, k1 (1/Gy)") # Table 1: k1 = 0 Gy-1 (best fit at the >=0 boundary)
    yield_slow <- fixed(0.145)
    label("Yield of slowly-rejoinable DSBs per unit dose, k2 (1/Gy)") # Table 1: k2 = 145 (143, 147) x 10^-3 Gy-1
    yield_unrej <- fixed(0)
    label("Yield of directly-unrejoinable DSBs per unit dose, k3 (1/Gy)") # Table 1: k3 = 0 Gy-1 (best fit at the >=0 boundary)
    krej_quick <- fixed(0)
    label("Rejoining rate of quickly-rejoinable DSBs, v1 (1/h)") # Table 1: v1 = 0 h-1 (best fit at the >=0 boundary)
    krej_slow <- fixed(0.0461)
    label("Rejoining rate of slowly-rejoinable DSBs, v2 (1/h)") # Table 1: v2 = 4.61 (3.97, 5.22) x 10^-2 h-1
    kconv_quick <- fixed(0)
    label("Dose-rate conversion coefficient quick->slow, q1 (1/Gy)") # Table 1: q1 = 0 Gy-1 (best fit at the >=0 boundary)
    kconv_slow <- fixed(0.000629)
    label("Dose-rate conversion coefficient slow->unrejoinable, q2 (1/Gy)") # Table 1: q2 = 6.29 (5.04, 8.11) x 10^-4 Gy-1

    # ---------------------------------------------------------------------
    # Scenario inputs (overridden per simulated exposure). Defaults reproduce
    # the 600 Gy high-dose-rate single alpha-particle exposure whose 72 h RD
    # prediction (17.0 DSB/cell) is quoted in Results.
    # ---------------------------------------------------------------------
    rad_dose <- fixed(600)
    label("Total radiation dose delivered, D (Gy)") # Results: 600 Gy HDR alpha-particle exposure
    rad_dose_rate <- fixed(1400)
    label("Radiation dose rate during exposure, R (Gy/h)") # Methods: 3.5 MeV alpha-particles at 1400 Gy/h (HDR)
  })

  model({
    # Irradiation duration (h); radiation is on during 0 <= t < texp and the
    # instantaneous dose rate rr equals rad_dose_rate during that window and 0
    # afterwards (single continuous exposure of total dose rad_dose).
    texp <- rad_dose / rad_dose_rate
    rr <- rad_dose_rate * (t < texp)

    # RD system, Eq 1.
    d/dt(dsb_quick) <- yield_quick * rr - (krej_quick + kconv_quick * rr) * dsb_quick
    d/dt(dsb_slow) <- yield_slow * rr - (krej_slow + kconv_slow * rr) * dsb_slow +
      kconv_quick * rr * dsb_quick
    d/dt(dsb_unrej) <- yield_unrej * rr + kconv_slow * rr * dsb_slow

    dsb_quick(0) <- 0
    dsb_slow(0) <- 0
    dsb_unrej(0) <- 0

    dsb_total <- dsb_quick + dsb_slow + dsb_unrej
  })
}
