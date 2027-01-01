Chiu_2022_pfoa <- function() {
  description <- paste(
    "Population toxicokinetics (human). One-compartment Bayesian population",
    "toxicokinetic model of perfluorooctanoic acid (PFOA) in adults exposed",
    "through contaminated drinking water (Chiu 2022). The state is the serum",
    "concentration C (ug/L): dC/dt = DWIBW * DWC / Vd + k * (Cbgd - C)",
    "(Eq. 1), a time-varying drinking-water input (drinking-water intake DWIBW",
    "times drinking-water concentration DWC) plus a background term that holds",
    "C at the background serum concentration Cbgd in the absence of",
    "contamination. Fit by hierarchical Bayesian MCMC (MCSim) to pooled",
    "individual- and summary-level serum data from nine U.S. and German",
    "communities with PFAS-contaminated drinking water. Interindividual",
    "variability is estimated on the elimination rate k (through the half-life)",
    "and on the volume of distribution Vd; the two are independent",
    "(uncorrelated) random effects. The drinking-water intake, drinking-water",
    "concentration, and the background and initial serum concentrations are",
    "fixed exposure-scenario inputs to override. Posterior population",
    "geometric means (Table 3): half-life 3.14 y, Vd 0.43 L/kg, clearance",
    "k * Vd = 0.095 L/kg per year."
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

  # The drinking-water intake per body weight (DWIBW), the drinking-water
  # concentration (DWC), and the background serum concentration (Cbgd) are
  # this model's own exposure quantities; they are not canonical PK parameters.
  paper_specific_parameters <- c("dwibw", "conc_drinking_water", "conc_background_serum")

  # There is no dose. PFAS enters through the drinking-water term and the
  # background term; central(0) is the initial serum concentration C0.
  dosing <- character(0)

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "PFOA (perfluorooctanoic acid)",
      units = "ug/L (serum concentration)",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 352,
    n_studies = 9,
    age_range = "adults (>18 y); children excluded",
    disease_state = "none (environmental PFAS exposure through contaminated drinking water)",
    dose_range = paste(
      "Finished drinking-water PFOA concentrations across the nine community",
      "sites ranged from below reporting limits (tens of ng/L) to a few ug/L",
      "(e.g. ~3.55 ug/L at Little Hocking, OH); serum PFOA spanned roughly",
      "2-600 ug/L across communities (Table 1, Table S2)."
    ),
    regions = "United States (AL, MN, OH, NJ, PA) and Germany (Arnsberg)",
    notes = paste(
      "Nine community sites used for parameter estimation (Table 1): Arnsberg",
      "(Germany), Decatur (AL), Horsham/Warminster/Warrington (PA), Lake Elmo/",
      "Cottage Grove (MN), Little Hocking and Lubeck (OH/WV), and Paulsboro",
      "(NJ). PFOA had the most individual-level data (Arnsberg, Decatur,",
      "Minnesota), which is why its population variability is the best",
      "estimated of the four PFAS. Background serum concentrations were based",
      "on year-specific NHANES levels (Table S3), scaled to a 20% relative",
      "source contribution from drinking water."
    )
  )

  ini({
    # Structural toxicokinetic parameters (posterior population geometric
    # means, Table 3). k and Vd carry independent (uncorrelated) random
    # effects (text: posterior R^2 between T1/2 and Vd < 0.05).
    lkel <- log(log(2) / 3.14)
    label("Elimination rate constant (1/year)") # Table 3, PFOA half-life population GM = 3.14 y
    lvc <- log(0.43)
    label("Volume of distribution Vd (L/kg)") # Table 3, PFOA Vd population GM = 0.43 L/kg

    # Exposure-scenario inputs. Fixed here to an illustrative contaminated-
    # community scenario; override to simulate another exposure. The paper
    # assigned each a fixed population distribution (see Assumptions in the
    # vignette): DWIBW GSD 2.43, Cbgd GSD 1.2, C0 GSD 1.2.
    dwibw <- fixed(12.33)
    label("Drinking-water intake per body weight (mL/kg/day)") # Table 2, fixed 12.33 mL/kg per day (ages 16-81 y, consumers only)
    conc_drinking_water <- fixed(0.1)
    label("Drinking-water PFOA concentration, DWC; illustrative scenario input (ug/L)") # scenario input; representative contaminated finished-water level (Table 1 / Table S2)
    conc_background_serum <- fixed(2.7)
    label("Background serum PFOA concentration, Cbgd; illustrative scenario input (ug/L)") # scenario input; NHANES-based background (Table S3; MCSim example 2.7 ug/L)
    lc0 <- fixed(log(2.7))
    label("Initial serum PFOA concentration C0 at t = 0; illustrative scenario input (ug/L)") # scenario input; defaulted to the background serum concentration

    etalkel ~ 0.203470
    # population GSD of T1/2 (= GSD of k) = 1.57 (Table 3 PFOA); log(1.57)^2
    etalvc ~ 0.012844
    # population GSD of Vd = 1.12 (Table 3 PFOA); log(1.12)^2

    expSd <- log(1.1)
    label("Log-scale residual SD; GSDerr = exp(expSd) (fraction)") # Results: GSDerr for individual time-course data ~1.1 for all four PFAS
  })
  model({
    kel <- exp(lkel + etalkel)
    vc <- exp(lvc + etalvc)
    c0 <- exp(lc0)
    # Clearance CL = k * Vd (L/kg per year), the paper's derived parameter.
    cl <- kel * vc

    # Drinking-water intake DWIBW is tabulated in mL/kg per day; convert to
    # L/kg per year for the yr time unit (MCSim code: DWI_BW_d * 365.25).
    dwibw_ly <- dwibw / 1000 * 365.25

    # Eq. 1: serum concentration C (ug/L), starting at the initial serum
    # concentration C0. The first term is the drinking-water input and the
    # second drives C toward the background serum concentration Cbgd.
    central(0) <- c0
    d/dt(central) <- dwibw_ly * conc_drinking_water / vc + kel * (conc_background_serum - central)

    Cc <- central
    Cc ~ lnorm(expSd)
  })
}
