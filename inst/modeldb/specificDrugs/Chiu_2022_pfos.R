Chiu_2022_pfos <- function() {
  description <- paste(
    "Population toxicokinetics (human). One-compartment Bayesian population",
    "toxicokinetic model of perfluorooctane sulfonic acid (PFOS) in adults",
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
    "half-life 3.36 y, Vd 0.32 L/kg, clearance k * Vd = 0.066 L/kg per year."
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
      analyte = "PFOS (perfluorooctane sulfonic acid)",
      units = "ug/L (serum concentration)",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_studies = 6,
    age_range = "adults (>18 y); children excluded",
    disease_state = "none (environmental PFAS exposure through contaminated drinking water)",
    dose_range = paste(
      "Finished drinking-water PFOS concentrations across the sites ranged from",
      "below reporting limits to a few hundred ng/L; serum PFOS spanned roughly",
      "4-450 ug/L across communities (Table 1, Table S2)."
    ),
    regions = "United States (AL, MN, NJ, PA)",
    notes = paste(
      "Individual-level PFOS data came from two sites (Decatur, AL, time-course;",
      "Lake Elmo/Cottage Grove, MN, single time point); the remaining sites",
      "(Horsham, Paulsboro, Warminster, Warrington) contributed summary data.",
      "Population variability in T1/2 was largely informed by the PFOA-derived",
      "prior because PFOS had fewer individuals (Discussion). Background serum",
      "concentrations were based on year-specific NHANES levels (Table S3),",
      "scaled to a 20% relative source contribution from drinking water."
    )
  )

  ini({
    lkel <- log(log(2) / 3.36)
    label("Elimination rate constant (1/year)") # Table 3, PFOS half-life population GM = 3.36 y
    lvc <- log(0.32)
    label("Volume of distribution Vd (L/kg)") # Table 3, PFOS Vd population GM = 0.32 L/kg

    dwibw <- fixed(12.33)
    label("Drinking-water intake per body weight (mL/kg/day)") # Table 2, fixed 12.33 mL/kg per day (ages 16-81 y, consumers only)
    conc_drinking_water <- fixed(0.1)
    label("Drinking-water PFOS concentration, DWC; illustrative scenario input (ug/L)") # scenario input; representative contaminated finished-water level (Table 1 / Table S2)
    conc_background_serum <- fixed(10)
    label("Background serum PFOS concentration, Cbgd; illustrative scenario input (ug/L)") # scenario input; NHANES-based background (Table S3)
    lc0 <- fixed(log(10))
    label("Initial serum PFOS concentration C0 at t = 0; illustrative scenario input (ug/L)") # scenario input; defaulted to the background serum concentration

    etalkel ~ 0.203470
    # population GSD of T1/2 (= GSD of k) = 1.57 (Table 3 PFOS); log(1.57)^2
    etalvc ~ 0.009084
    # population GSD of Vd = 1.10 (Table 3 PFOS); log(1.10)^2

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
