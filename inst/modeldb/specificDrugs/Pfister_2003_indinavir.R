Pfister_2003_indinavir <- function() {
  description <- paste(
    "One-compartment population PK model of oral indinavir with first-order",
    "absorption after a lag time and exclusive hepatic elimination by the",
    "well-stirred liver model (hepatic plasma flow fixed at 50 L/h, gut",
    "bioavailability fixed at 1) in 11 protease-inhibitor-experienced adults",
    "with HIV-1 infection taking indinavir 1200 mg twice daily with",
    "efavirenz, amprenavir, abacavir and adefovir dipivoxil in AACTG study",
    "398 (Pfister 2003). No covariates. Companion files: Pfister_2003_efavirenz,",
    "Pfister_2003_nelfinavir, Pfister_2003_efavirenz_virological_failure."
  )
  reference <- paste(
    "Pfister M, Labbe L, Hammer SM, Mellors J, Bennett KK, Rosenkranz S,",
    "Sheiner LB; AIDS Clinical Trial Group Protocol 398 Investigators.",
    "Population pharmacokinetics and pharmacodynamics of efavirenz,",
    "nelfinavir, and indinavir: Adult AIDS Clinical Trial Group Study 398.",
    "Antimicrob Agents Chemother. 2003;47(1):130-137.",
    "doi:10.1128/aac.47.1.130-137.2003"
  )
  vignette <- "Pfister_2003_efavirenz_nelfinavir_indinavir"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "indinavir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "indinavir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 11L,
    n_studies = 1L,
    n_observations = 66L,
    disease_state = "HIV-1 infection with virological failure on prior protease-inhibitor therapy (AACTG study 398, indinavir arm)",
    dose_range = "Indinavir 1200 mg orally twice daily at steady state, with efavirenz 600 mg q.d., amprenavir 1200 mg b.i.d., abacavir 300 mg b.i.d. and adefovir dipivoxil 60 mg q.d.",
    regions = "United States (AACTG study 398)",
    notes = "Pfister 2003 Methods. Demographics of the indinavir subset are not reported (Table 1 describes the 139 efavirenz patients). Too few samples to study covariates. Fitted with NONMEM FO."
  )

  paper_specific_parameters <- c("fq")

  ini({
    lka <- log(1.5); label("Absorption rate constant Ka (1/h)") # Table 2, IDV 'Ka (h-1)' 1.5 (8.5% SE)
    lclint <- log(123); label("Intrinsic hepatic clearance CLint, equal to CL/F (L/h)") # Table 2, IDV 'CL/F (liters/h)' 123 (17% SE); CL/F = CLint when Fgut = 1 (Methods p. 132)
    lvc <- log(101); label("Volume of distribution V (L)") # Table 2, IDV 'V/F (liters)' 101 (24% SE), read as the estimated V of the well-stirred model (see vignette Errata)
    ltlag <- log(0.54); label("Absorption lag time (h)") # Table 2, IDV 'tlag (h)' 0.54 (no SE printed)
    fq <- fixed(50); label("Hepatic plasma flow Q (L/h)") # Methods p. 132: 'Q was equal to 50 liters/h'
    egut <- fixed(0); label("Gut-wall extraction ratio, 1 - Fgut (fraction)") # Methods p. 132: 'Fgut was arbitrarily fixed to unity'

    etalka ~ 1.123 # Table 2, IDV 'CVKa (%)' 144: log(1 + 1.44^2)
    etalclint ~ 0.1484 # Table 2, IDV 'CVCL/F (%)' 40: log(1 + 0.40^2)
    etalvc ~ 0.5735 # Table 2, IDV second 'CVCL/F (%)' column (the V/F CV) 88: log(1 + 0.88^2)

    addSd <- fixed(0); label("Additive residual error, not reported in source (ng/mL)") # Methods p. 132: y = f + f*eps1 + eps2; Sigma not reported
    propSd <- fixed(0); label("Proportional residual error, not reported in source (fraction)") # Methods p. 132: y = f + f*eps1 + eps2; Sigma not reported
  })

  model({
    ka <- exp(lka + etalka)
    clint <- exp(lclint + etalclint)
    vc <- exp(lvc + etalvc)
    tlag <- exp(ltlag)

    # Well-stirred liver (Methods p. 132)
    cl <- fq * clint / (fq + clint)
    fhep <- fq / (fq + clint)
    fgut <- 1 - egut
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- fgut * fhep
    alag(depot) <- tlag

    # mg / L -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
