Chiu_2022_pfhxs <- function() {
  description <- paste(
    "Population toxicokinetics (human). One-compartment Bayesian population",
    "toxicokinetic model of perfluorohexane sulfonate (PFHxS) in adults",
    "exposed through contaminated drinking water (Chiu 2022). The state is the",
    "serum concentration C (ug/L): dC/dt = DWIBW * DWC / Vd + k * (Cbgd - C)",
    "(Eq. 1), a time-varying drinking-water input (drinking-water intake DWIBW",
    "times drinking-water concentration DWC) plus a background term that holds",
    "C at the background serum concentration Cbgd in the absence of",
    "contamination. Fit by hierarchical Bayesian MCMC (MCSim) to pooled",
    "individual- and summary-level serum data from community sites with",
    "PFAS-contaminated drinking water. Interindividual variability is estimated",
    "on the elimination rate k (through the half-life) and on the volume of",
    "distribution Vd; the two are independent (uncorrelated) random effects.",
    "The drinking-water intake, drinking-water concentration, and the",
    "background and initial serum concentrations are fixed exposure-scenario",
    "inputs to override. Posterior population geometric means (Table 3):",
    "half-life 8.30 y, Vd 0.29 L/kg, clearance k * Vd = 0.025 L/kg per year."
  )
  reference <- paste(
    "Chiu WA, Lynch MT, Lay CR, Antezana A, Malek P, Sokolinski S, Rogers RD.",
    "Bayesian Estimation of Human Population Toxicokinetics of PFOA, PFOS,",
    "PFHxS, and PFNA from Studies of Contaminated Drinking Water. Environ",
    "Health Perspect. 2022;130(12):127001. doi:10.1289/EHP10103. Model code:",
    "https://github.com/wachiuphd/2022-Bayes-PFAS-PK"
  )
  vignette <- "Chiu_2022_pfas_toxicokinetics"
  units <- list(
    time = "year",
    dosing = "none (exposure enters through the drinking-water concentration input)",
    concentration = "ug/L"
  )

  paper_specific_parameters <- c("dwibw", "conc_drinking_water", "conc_background_serum")

  dosing <- character(0)

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "PFHxS (perfluorohexane sulfonate)",
      units = "ug/L (serum concentration)",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_studies = 5,
    age_range = "adults (>18 y); children excluded",
    disease_state = "none (environmental PFAS exposure through contaminated drinking water)",
    dose_range = paste(
      "Drinking-water PFHxS was at or below reporting limits at the included",
      "sites; serum PFHxS was in the low ug/L range (Table 1, Table S2)."
    ),
    regions = "United States (AL, NJ, PA)",
    notes = paste(
      "Individual-level PFHxS data came from a single site (Decatur, AL,",
      "time-course), where drinking-water PFHxS was below the minimum reporting",
      "level; the remaining sites (Horsham, Paulsboro, Warminster, Warrington)",
      "contributed summary data. Population variability was largely informed by",
      "the PFOA-derived prior (Discussion), so the PFHxS results carry greater",
      "uncertainty than PFOA/PFOS; PFHxS showed the largest prior-to-posterior",
      "shift in the half-life (5.29 to 8.30 y). Background serum concentrations",
      "were based on year-specific NHANES levels (Table S3), scaled to a 20%",
      "relative source contribution from drinking water."
    )
  )

  ini({
    lkel <- log(log(2) / 8.30)
    label("Elimination rate constant (1/year)") # Table 3, PFHxS half-life population GM = 8.30 y
    lvc <- log(0.29)
    label("Volume of distribution Vd (L/kg)") # Table 3, PFHxS Vd population GM = 0.29 L/kg

    dwibw <- fixed(12.33)
    label("Drinking-water intake per body weight (mL/kg/day)") # Table 2, fixed 12.33 mL/kg per day (ages 16-81 y, consumers only)
    conc_drinking_water <- fixed(0.05)
    label("Drinking-water PFHxS concentration, DWC; illustrative scenario input (ug/L)") # scenario input; representative low finished-water level (Table 1 / Table S2)
    conc_background_serum <- fixed(1.5)
    label("Background serum PFHxS concentration, Cbgd; illustrative scenario input (ug/L)") # scenario input; NHANES-based background (Table S3)
    lc0 <- fixed(log(1.5))
    label("Initial serum PFHxS concentration C0 at t = 0; illustrative scenario input (ug/L)") # scenario input; defaulted to the background serum concentration

    etalkel ~ 0.203470
    # population GSD of T1/2 (= GSD of k) = 1.57 (Table 3 PFHxS); log(1.57)^2
    etalvc ~ 0.010891
    # population GSD of Vd = 1.11 (Table 3 PFHxS); log(1.11)^2

    expSd <- log(1.1)
    label("Log-scale residual SD; GSDerr = exp(expSd) (fraction)") # Results: GSDerr for individual time-course data ~1.1 for all four PFAS
  })
  model({
    kel <- exp(lkel + etalkel)
    vc <- exp(lvc + etalvc)
    c0 <- exp(lc0)
    cl <- kel * vc

    dwibw_ly <- dwibw / 1000 * 365.25

    central(0) <- c0
    d/dt(central) <- dwibw_ly * conc_drinking_water / vc + kel * (conc_background_serum - central)

    Cc <- central
    Cc ~ lnorm(expSd)
  })
}
