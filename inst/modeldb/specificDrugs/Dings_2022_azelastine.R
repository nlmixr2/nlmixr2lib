Dings_2022_azelastine <- function() {
  description <- paste(
    "One-compartment azelastine plasma PK with parallel intranasal",
    "absorption (Dings et al. 2022, PK model A), fit by nonlinear mixed",
    "effects (NONMEM) to 8 mean plasma concentration-time profiles after",
    "intranasal and 2 after oral administration, digitised from five",
    "published studies (130 observations, 10 dosing events). Azelastine",
    "absorbs after oral dosing through a first-order route (ka) and after",
    "intranasal dosing through two parallel first-order arms, a fast arm",
    "(ka_nasal_fast, fixed to 100 1/h) and a slow arm (ka_nasal_slow); the",
    "intranasal relative bioavailability (fdepot = 0.368 of the oral route)",
    "applies to both arms. The fraction of the intranasal dose taken up by",
    "the fast arm was 100% for one puff per nostril and 49.2% for two puffs",
    "(a larger swallowed fraction); because that fraction is a property of",
    "the administration, the model places it in the event table (the fast",
    "and slow doses) rather than in a covariate. No interindividual",
    "variability was estimated (mean profiles). This plasma model is the",
    "companion of the local-amount PK model B used in the coupled",
    "virus-kinetic model Dings_2022_azelastine_covid.",
    sep = " "
  )

  reference <- paste(
    "Dings C, Meiser P, Holzer F, Flegel M, Selzer D, Nordmann E,",
    "Mahfoud F, Lehr T. (2022). Pharmacometric Modeling of the Impact of",
    "Azelastine Nasal Spray on SARS-CoV-2 Viral Load and Related Symptoms",
    "in COVID-19 Patients. Pharmaceutics 14(10):2059.",
    "doi:10.3390/pharmaceutics14102059.",
    sep = " "
  )
  vignette <- "Dings_2022_azelastine_covid"

  units <- list(
    time = "h",
    dosing = paste(
      "azelastine amount in mg: into 'depot' for oral doses, and split by",
      "the fast-arm fraction into 'depot2' (fast) and 'depot3' (slow) for",
      "intranasal doses"
    ),
    concentration = "pg/mL (central amount in mg divided by vc in L, times 1e6)"
  )

  # 'depot2' / 'depot3' are the parallel intranasal fast / slow absorption
  # arms, following the parallel-absorption depot convention (depot, depot2,
  # ...). ka_nasal_fast / ka_nasal_slow are their paper-specific absorption
  # rate constants (the oral arm uses the canonical ka).
  paper_specific_parameters <- c(
    "lka_nasal_fast",
    "ka_nasal_fast",
    "lka_nasal_slow",
    "ka_nasal_slow"
  )

  dosing <- c("depot", "depot2", "depot3")

  compartmentData <- list(
    depot = list(
      analyte = "azelastine (oral absorption depot)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot2 = list(
      analyte = "azelastine (intranasal fast-absorption depot)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot3 = list(
      analyte = "azelastine (intranasal slow-absorption depot)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "azelastine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 99L,
    n_studies = 5L,
    age_range = "18-55 years (study medians 23-37)",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Healthy adults. The PK dataset is digitised mean plasma",
      "concentration-time profiles after intranasal azelastine (0.28,",
      "0.548, 0.55 and 0.822 mg) and oral azelastine (2 mg) from five",
      "published studies (Du 2014, Berger 2009, Bernstein 2007, a clinical",
      "pharmacology review, and Park 2010)."
    ),
    dose_range = "Intranasal 0.28-0.822 mg; oral 2 mg.",
    regions = "Pooled literature (healthy-volunteer studies).",
    notes = paste(
      "Parameters are mean-curve fits (Appendix A Table A2); no IIV was",
      "estimated. Parallel intranasal absorption was supported only for two",
      "puffs per nostril; for one puff the fast-arm fraction is 100%. The",
      "companion local-amount model used to drive the viral-kinetic effect",
      "is Dings_2022_azelastine_covid (the paper's PK model B)."
    )
  )

  ini({
    lka <- log(0.55)
    label("Oral first-order absorption rate constant ka (1/h)") # Table A2: Kapo = 0.55 1/h (RSE 8.7%)
    lka_nasal_fast <- fixed(log(100))
    label("Intranasal fast-arm absorption rate constant (1/h)") # Table A2: Kain1 = 100 1/h (FIX)
    lka_nasal_slow <- log(1.75)
    label("Intranasal slow-arm absorption rate constant (1/h)") # Table A2: Kain2 = 1.75 1/h (RSE 20.9%)
    lcl <- log(72.9)
    label("Apparent clearance CL/F (L/h)") # Table A2: CL/F = 72.9 L/h (RSE 3.3%)
    lvc <- log(1960)
    label("Apparent central volume of distribution V1/F (L)") # Table A2: V1/F = 1960 L (RSE 3.6%)
    lfdepot <- log(0.368)
    label("Intranasal relative bioavailability, fraction of oral (fraction)") # Table A2: Fintranasal = 0.368 (RSE 4.3%)

    propSd <- 0.15
    label("Proportional residual error (fraction)") # Table A2: proportional error 15.0 %CV (RSE 16.6)
    addSd <- 11
    label("Additive residual error (pg/mL)") # Table A2: additive error 11.0 pg/mL SD (RSE 59.8)
  })

  model({
    ka <- exp(lka)
    ka_nasal_fast <- exp(lka_nasal_fast)
    ka_nasal_slow <- exp(lka_nasal_slow)
    cl <- exp(lcl)
    vc <- exp(lvc)
    fdepot <- exp(lfdepot)

    # Oral arm has the reference bioavailability (1); both intranasal arms
    # share the relative bioavailability fdepot. The split of the intranasal
    # dose between the fast and slow arm is set per administration in the
    # event table (fast-arm fraction 1 for one puff per nostril, 0.492 for
    # two puffs; Appendix A Table A2).
    f(depot2) <- fdepot
    f(depot3) <- fdepot

    d/dt(depot) <- -ka * depot
    d/dt(depot2) <- -ka_nasal_fast * depot2
    d/dt(depot3) <- -ka_nasal_slow * depot3
    d/dt(central) <- ka * depot + ka_nasal_fast * depot2 +
      ka_nasal_slow * depot3 - (cl / vc) * central

    # Plasma concentration in pg/mL: central amount (mg) / vc (L) gives mg/L,
    # and 1 mg/L = 1e6 pg/mL.
    Cc <- central / vc * 1e6
    Cc ~ prop(propSd) + add(addSd)
  })
}
