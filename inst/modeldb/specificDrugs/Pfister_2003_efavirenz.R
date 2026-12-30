Pfister_2003_efavirenz <- function() {
  description <- paste(
    "One-compartment population PK model of oral efavirenz with first-order",
    "absorption and exclusive hepatic elimination by the well-stirred liver",
    "model (hepatic plasma flow fixed at 50 L/h, gut bioavailability fixed at",
    "1) in 139 protease-inhibitor-experienced adults with HIV-1 infection",
    "from AACTG study 398 (Pfister 2003). Intrinsic clearance is 28% higher",
    "in White non-Hispanic than in African American and Hispanic patients;",
    "the 7-day MEMS adherence fraction shifts gut bioavailability of the dose",
    "before an unobserved (population-PK) sample. Companion files:",
    "Pfister_2003_indinavir, Pfister_2003_nelfinavir and the virological-failure",
    "Cox model Pfister_2003_efavirenz_virological_failure."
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
    depot = list(analyte = "efavirenz", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "efavirenz", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    RACE_WHITE = list(
      description = "White non-Hispanic race indicator (1 = White non-Hispanic, 0 = African American or Hispanic)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (African American and Hispanic patients, pooled; Pfister 2003 Results p. 132)",
      notes = "The race effect was estimated on the 133 patients who were White non-Hispanic (95), Black non-Hispanic (22) or Hispanic (16); the 6 Asian/Pacific Islander, American Indian/Alaska Native and other/unknown patients were not used to estimate it (Results p. 132, Table 1). The model is defined only for those three groups.",
      source_name = "Race"
    ),
    SELFADMIN = list(
      description = "Dose before the sample was self-administered (1, population-PK study sample) or supervised (0, 12-h or 6-h PK study)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (supervised dose of the 12-h / 6-h PK study)",
      notes = "Pfister 2003 Results p. 132: the MEMS effect on Fgut was significant only for 'those concentrations determined after an immediately preceding dose that was not observed', i.e. the population-PK study samples. Set SELFADMIN = 1 on the unobserved dose to switch the adherence effect on.",
      source_name = "population PK study vs 12-h/6-h PK study"
    ),
    ADHERENCE_MEMS = list(
      description = "Time-specific MEMS adherence fraction: average daily MEMS-cap adherence indicator over the 7 days before the PK sample",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Pfister 2003 Methods (ii) and Appendix (i). Centred on the population average 0.86 (Results p. 132). Enters only through SELFADMIN; with SELFADMIN = 0 the value is irrelevant.",
      source_name = "time-specific MEMS"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 139L,
    n_studies = 1L,
    n_observations = 531L,
    age_range = "mean 40.2 years (SD 7.4)",
    weight_range = "mean 77.5 kg (SD 21.9)",
    sex_female_pct = 9,
    race_ethnicity = c(
      `White non-Hispanic` = 68,
      `Black non-Hispanic` = 16,
      Hispanic = 11,
      `Asian/Pacific Islander` = 3,
      `American Indian/Alaska Native` = 1,
      `Other/unknown` = 1
    ),
    disease_state = "HIV-1 infection with virological failure on prior protease-inhibitor therapy (two consecutive HIV RNA >= 1000 copies/mL after >= 16 weeks of PI treatment); 61 of 139 NNRTI-experienced",
    dose_range = "Efavirenz 600 mg orally once daily at steady state, with amprenavir 1200 mg b.i.d., abacavir 300 mg b.i.d., adefovir dipivoxil 60 mg q.d. and either nelfinavir, indinavir, saquinavir or placebo",
    regions = "United States (AACTG study 398)",
    notes = "Pfister 2003 Table 1 and Methods. Samples from a 12-h PK study (46 subjects, week 2; 0-12 h after a supervised dose), a 6-h PK study (10 subjects, week 24) and a sparse population-PK study (weeks 16, 24, 48; one sample per visit after an unobserved dose); 19 implausible concentrations removed before fitting. Fitted with NONMEM FO."
  )

  paper_specific_parameters <- c("fq")

  ini({
    lka <- log(1.39); label("Absorption rate constant Ka (1/h)") # Table 2, EFV 'Ka (h-1)' 1.39 (10% SE)
    lclint <- log(9.0); label("Intrinsic hepatic clearance CLint, African American / Hispanic reference (L/h)") # Table 2, EFV 'CLint (liters/h)' 9.0 (5.9% SE); reference group per Results p. 132 (9.0 * (38/133 + 1.28 * 95/133) = 10.8 = Table 2 CL/F)
    lvc <- log(282); label("Volume of distribution V (L)") # Table 2, EFV 'V/F (liters)' 282 (7.2% SE), read as the estimated V of the well-stirred model (see vignette Errata)
    fq <- fixed(50); label("Hepatic plasma flow Q (L/h)") # Methods p. 132: 'Q was equal to 50 liters/h' (fixed for identifiability)
    egut <- fixed(0); label("Gut-wall extraction ratio, 1 - Fgut (fraction)") # Methods p. 132: 'Fgut was arbitrarily fixed to unity'

    cov_race_white_clint <- 0.28; label("Fractional increase in CLint for White non-Hispanic patients (fraction)") # Results p. 132 and Abstract: CLint '28% higher for white non-Hispanics than African Americans and Hispanics'; linear covariate model (Methods p. 132)
    cov_adherence_mems_fdepot <- 0.043 / 0.14; label("Fractional change in Fgut per unit MEMS adherence fraction, unobserved doses only (1/fraction)") # Results p. 132: 'a 16% increment in the time-specific MEMS value from the population average value of 0.86 to 1.0 ... associated with ... a 4.3% increase in the apparent Fgut'

    etalka ~ 0.6232 # Table 2, EFV 'CVKa (%)' 93: log(1 + 0.93^2)
    etalclint ~ 0.1625 # Table 2, EFV 'CVCL/F (%)' 42: log(1 + 0.42^2); CL/F = CLint when Fgut = 1
    etalvc ~ 0.006222 # Table 2, EFV second 'CVCL/F (%)' column (the V/F CV) 7.9: log(1 + 0.079^2)

    addSd <- fixed(0); label("Additive residual error, not reported in source (ng/mL)") # Methods p. 132: y = f + f*eps1 + eps2; Sigma not reported
    propSd <- fixed(0); label("Proportional residual error, not reported in source (fraction)") # Methods p. 132: y = f + f*eps1 + eps2; Sigma not reported
  })

  model({
    ka <- exp(lka + etalka)
    # Linear covariate model on the typical value, exponential IIV (Methods p. 132)
    clint <- exp(lclint + etalclint) * (1 + cov_race_white_clint * RACE_WHITE)
    vc <- exp(lvc + etalvc)

    # Well-stirred liver (Methods p. 132): CL = Q*CLint/(Q + CLint),
    # Fhep = Q/(Q + CLint); with Fgut = 1, CL/F = CLint.
    cl <- fq * clint / (fq + clint)
    fhep <- fq / (fq + clint)
    fgut <- (1 - egut) *
      (1 + cov_adherence_mems_fdepot * (ADHERENCE_MEMS - 0.86) * SELFADMIN)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- fgut * fhep

    # mg / L -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
