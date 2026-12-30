Deshpande_2024_ceftriaxone_hfs_pk <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of intracellular Mycobacterium avium",
    "complex, HFS-MAC). One-compartment model of the ceftriaxone",
    "concentration-time profile in the central compartment of the hollow fiber",
    "system, fitted in ADAPT 5 to the measured concentrations of the",
    "exposure-effect study (Deshpande 2024 Results: clearance 0.03 L/h, volume",
    "0.293 L; one-compartment selected over two by AIC). The system was",
    "programmed to an 8 h half-life to mimic human lung profiles. Ceftriaxone is",
    "infused once daily into the central compartment; the dose amounts of the",
    "seven regimens are not printed. Between-unit variability is the printed SD",
    "of the unit-level estimates, encoded as log-normal. No residual error was",
    "reported, so propSd is fixed at 0. The paper's second hollow fiber",
    "experiment (five clinical strains) gave clearance 0.014 L/h and volume",
    "0.178 L; that set is listed in comments and in the vignette."
  )
  reference <- paste(
    "Deshpande D, Magombedze G, Boorgula GD, Chapagain M, Srivastava S, Gumbo T.",
    "Ceftriaxone efficacy for Mycobacterium avium complex lung disease in the",
    "hollow fiber and translation to sustained sputum culture conversion in",
    "patients. J Infect Dis. 2024;230(2):e230-e240. doi:10.1093/infdis/jiad545.",
    "PMID 38036299. PMCID PMC11326821.",
    "Estimates from the Results, 'Ceftriaxone Exposure-Effect HFS-MAC Study With",
    "and Without Avibactam'."
  )
  vignette <- "Deshpande_2024_ceftriaxone"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "ceftriaxone",
      units = "mg",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (hollow fiber system model of intracellular Mycobacterium avium complex, HFS-MAC)",
    n_subjects = 13L,
    n_studies = 1L,
    system = paste(
      "Cellulosic hollow fiber cartridges (FiberCell). Ceftriaxone was infused",
      "once daily for 28 days into the central compartment of seven units",
      "without avibactam (R1-R7) and six units with avibactam 15 mg/L; the",
      "central compartment was sampled 0, 1, 4, 6, 7, 13, 21 and 23.5 h after",
      "the last dose and assayed by LC-MS/MS (lower limit of quantitation",
      "0.2 mg/L)."
    ),
    disease_state = "in vitro model of intracellular Mycobacterium avium complex lung disease",
    dose_range = "Seven once-daily exposures spanning %T>MIC 0-100% against an MIC of 4 mg/L (dose amounts not printed)",
    regions = "USA",
    notes = paste(
      "The paper reports a half-life of 7.66 (SD 1.55) h; the half-life implied",
      "by the typical clearance and volume is 0.693 x 0.293 / 0.03 = 6.8 h,",
      "because the reported half-life is the mean of the unit-level values.",
      "Observed against predicted concentrations: slope 1.02 (95% CI",
      "0.99-1.05), r^2 = 0.98. Second experiment (five clinical strains,",
      "duplicate units): clearance 0.014 +/- 0.0 L/h, volume 0.178 +/- 0.09 L,",
      "half-life 8.73 +/- 0.68 h, r^2 = 0.99."
    )
  )

  ini({
    # Exposure-effect study (Results). Second experiment, for rxSolve(params = ):
    # lcl = log(0.014), lvc = log(0.178) ('a clearance of 0.014 +/- 0.0 L/hour,
    # a volume of 0.178 +/- 0.09 L').
    lcl <- log(0.03); label("Clearance from the hollow fiber central compartment (L/h)") # Results: 'a ceftriaxone clearance of 0.03 (SD, 0.005) L/hour'
    lvc <- log(0.293); label("Volume of the hollow fiber central compartment (L)") # Results: 'volume of 0.293 (SD, 0.026) L'

    # Between-unit variability from the printed SDs, as log-normal:
    # omega^2 = log(1 + (SD / mean)^2).
    etalcl ~ 0.0273990 # Results: CL SD 0.005 on 0.03 L/h; log(1 + (0.005/0.03)^2)
    etalvc ~ 0.0078436 # Results: V SD 0.026 on 0.293 L; log(1 + (0.026/0.293)^2)

    # Residual error: not reported.
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # not reported in the source
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
