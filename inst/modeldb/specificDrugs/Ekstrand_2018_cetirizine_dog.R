Ekstrand_2018_cetirizine_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). One-compartment oral pharmacokinetic model with",
    "first-order absorption, absorption lag time, and first-order elimination",
    "for racemic cetirizine in healthy female Beagle dogs dosed 2-4 mg/kg once",
    "daily for 3 days (Ekstrand 2018). Structural parameters are the published",
    "medians of individual dog fits (V/F = 0.8 L/kg, ka = 1.0 1/h, k = 0.07 1/h,",
    "tlag = 1.8 h; terminal half-life 10 h). Doses are weight-normalised in",
    "mg/kg and V/F is in L/kg, giving plasma concentrations in mg/L (= ug/mL).",
    "Because the authors fitted each dog separately without mixed-effects",
    "variability reporting, between-subject etas are omitted and proportional",
    "residual error is encoded as fixed(0). The paper's indirect-response PD",
    "turnover model for histamine-induced wheal formation is excluded because",
    "kin, kout, and baseline R0 were not published (see vignette Assumptions",
    "and deviations).",
    sep = " "
  )
  reference <- paste(
    "Ekstrand C, Ingvast-Larsson C, Bondesson U, Hedeland M, Olsen L.",
    "Cetirizine per os: exposure and antihistamine effect in the dog.",
    "Acta Vet Scand. 2018;60:77. doi:10.1186/s13028-018-0431-3.",
    "PMID: 30477556; PMCID: PMC6258303.",
    sep = " "
  )
  vignette <- "Ekstrand_2018_cetirizine_dog"

  # Doses are administered per kg body weight (2 or 4 mg/kg) and apparent volume
  # V/F is reported in L/kg (inferred uniquely from mg/kg dosing and ug/mL =
  # mg/L plasma concentrations). Compartment amounts are therefore carried in
  # mg/kg so central / vc is in mg/L, numerically identical to ug/mL.
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "cetirizine",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "cetirizine",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "4-7 years",
    weight_range = "10.0-13.5 kg",
    sex_female_pct = 100,
    disease_state = "Healthy (experimental intradermal histamine-induced wheal cross-over study)",
    dose_range = paste(
      "Oral racemic cetirizine dihydrochloride 10 mg tablets (Cetirizin Sandoz)",
      "in meatballs once daily at 0, 24, and 48 h: 4 mg/kg on Day 1 followed by",
      "2 mg/kg on Days 2-3 (n = 4) or 4 mg/kg on Days 2-3 (n = 4).",
      sep = " "
    ),
    regions = "Sweden (Swedish University of Agricultural Sciences, Uppsala)",
    notes = paste(
      "Two-treatment cross-over design (cetirizine vs. meatball control) in 8",
      "female Beagle dogs (Methods, paragraph 2). Blood was collected in",
      "heparinized tubes at 0, 24, 48, 50, 51, 52, 55, 57, 59, 72, 76, 81, and",
      "96 h (13 samples per dog). Plasma cetirizine was quantified by",
      "UHPLC-MS/MS (calibration range 0.3-10,000 ng/mL, precision 0.6-7.3% RSD,",
      "accuracy 98-114%). One-compartment oral models were fitted separately to",
      "each dog; only medians and ranges across the 8 dogs are reported, with no",
      "IIV or residual error estimates.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters -- Results ('Cetirizine concentration-time course
    # analyses'): medians (ranges) across individual fits of n = 8 Beagle dogs.
    # V/F is printed without an explicit unit suffix ('0.8 (0.6-0.9)'); L/kg is
    # uniquely implied by mg/kg dosing and ug/mL (= mg/L) concentrations and is
    # confirmed by reproducing Figure 2 and all published PK medians.
    lvc <- log(0.8)
    label("Apparent central volume of distribution V/F (L/kg)") # Results ('Cetirizine concentration-time course analyses'): V/F median 0.8 (range 0.6-0.9) L/kg

    lka <- log(1.0)
    label("First-order oral absorption rate constant ka (1/h)") # Results ('Cetirizine concentration-time course analyses'): ka median 1.0 (range 0.4-4.0) 1/h

    lkel <- log(0.07)
    label("First-order elimination rate constant k (1/h)") # Results ('Cetirizine concentration-time course analyses'): k median 0.07 (range 0.04-0.09) 1/h; t1/2z = ln(2)/k = 9.9 h (reported median 10 h, range 7.9-16.5 h)

    ltlag <- log(1.8)
    label("Oral absorption lag time tlag (h)") # Results ('Cetirizine concentration-time course analyses'): tlag median 1.8 (range 0.7-2.8) h

    # Between-subject variability (IIV) was not estimated (individual fits per
    # dog; only medians and ranges reported). Etas are omitted rather than
    # written as '~ fixed(0)' because a zero-variance diagonal makes OMEGA
    # singular and breaks rxode2 Cholesky decomposition at simulation time.

    # Residual error was not reported in the source; encoded as fixed(0).
    propSd <- fixed(0)
    label("Proportional residual error; ZERO - not reported in source (fraction)") # Methods ('Data analyses'): individual dog fits, no residual error model reported
  })

  model({
    # 1. Structural PK parameters (no covariates or IIV in the published model)
    vc <- exp(lvc)
    ka <- exp(lka)
    kel <- exp(lkel)
    tlag <- exp(ltlag)

    # 2. One-compartment oral disposition with absorption lag time
    #    (Equation 1, Figure 1a)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 3. Absorption lag time on the oral depot
    alag(depot) <- tlag

    # 4. Observation and residual error
    #    central is in mg/kg and vc is in L/kg, so central / vc is in
    #    mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
