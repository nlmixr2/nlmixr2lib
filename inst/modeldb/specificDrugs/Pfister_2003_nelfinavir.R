Pfister_2003_nelfinavir <- function() {
  description <- paste(
    "One-compartment population PK model of oral nelfinavir with first-order",
    "absorption and exclusive hepatic elimination by the well-stirred liver",
    "model (hepatic plasma flow fixed at 50 L/h, gut bioavailability fixed at",
    "1) in 75 protease-inhibitor-experienced adults with HIV-1 infection",
    "taking nelfinavir 1250 mg twice daily with efavirenz, amprenavir,",
    "abacavir and adefovir dipivoxil in AACTG study 398 (Pfister 2003). No",
    "covariates. Companion files: Pfister_2003_efavirenz, Pfister_2003_indinavir,",
    "Pfister_2003_efavirenz_virological_failure."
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
    depot = list(analyte = "nelfinavir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "nelfinavir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 75L,
    n_studies = 1L,
    n_observations = 219L,
    disease_state = "HIV-1 infection with virological failure on prior protease-inhibitor therapy (AACTG study 398, nelfinavir arm)",
    dose_range = "Nelfinavir 1250 mg orally twice daily at steady state, with efavirenz 600 mg q.d., amprenavir 1200 mg b.i.d., abacavir 300 mg b.i.d. and adefovir dipivoxil 60 mg q.d.",
    regions = "United States (AACTG study 398)",
    notes = "Pfister 2003 Methods. Demographics of the nelfinavir subset are not reported (Table 1 describes the 139 efavirenz patients). 25 implausible nelfinavir concentrations removed before fitting; too few samples to study covariates. Fitted with NONMEM FO."
  )

  paper_specific_parameters <- c("fq")

  ini({
    lka <- log(0.4); label("Absorption rate constant Ka (1/h)") # Table 2, NFV 'Ka (h-1)' 0.4 (310% SE)
    lclint <- log(41); label("Intrinsic hepatic clearance CLint, equal to CL/F (L/h)") # Table 2, NFV 'CL/F (liters/h)' 41 (29% SE); CL/F = CLint when Fgut = 1 (Methods p. 132)
    lvc <- log(120); label("Volume of distribution V (L)") # Table 2, NFV 'V/F (liters)' 120 (2.8% SE), read as the estimated V of the well-stirred model (see vignette Errata)
    fq <- fixed(50); label("Hepatic plasma flow Q (L/h)") # Methods p. 132: 'Q was equal to 50 liters/h'
    egut <- fixed(0); label("Gut-wall extraction ratio, 1 - Fgut (fraction)") # Methods p. 132: 'Fgut was arbitrarily fixed to unity'

    etalka ~ 0.2231 # Table 2, NFV 'CVKa (%)' 50: log(1 + 0.50^2)
    etalclint ~ 0.008067 # Table 2, NFV 'CVCL/F (%)' 9: log(1 + 0.09^2)
    etalvc ~ 0.0003999 # Table 2, NFV second 'CVCL/F (%)' column (the V/F CV) 2: log(1 + 0.02^2)

    addSd <- fixed(0); label("Additive residual error, not reported in source (ng/mL)") # Methods p. 132: y = f + f*eps1 + eps2; Sigma not reported
    propSd <- fixed(0); label("Proportional residual error, not reported in source (fraction)") # Methods p. 132: y = f + f*eps1 + eps2; Sigma not reported
  })

  model({
    ka <- exp(lka + etalka)
    clint <- exp(lclint + etalclint)
    vc <- exp(lvc + etalvc)

    # Well-stirred liver (Methods p. 132)
    cl <- fq * clint / (fq + clint)
    fhep <- fq / (fq + clint)
    fgut <- 1 - egut
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- fgut * fhep

    # mg / L -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
