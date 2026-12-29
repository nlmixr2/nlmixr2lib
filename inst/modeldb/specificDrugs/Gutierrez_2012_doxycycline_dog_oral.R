Gutierrez_2012_doxycycline_dog_oral <- function() {
  description <- paste(
    "Preclinical (dog). One-compartment oral pharmacokinetic model with",
    "first-order absorption and elimination for doxycycline hyclate in",
    "healthy mongrel dogs given a single 10 mg/kg dose as a 250 mg tablet",
    "scraped to the dose and hidden in a pork sausage (Gutierrez 2012, oral",
    "arm of a three-route crossover). The authors fitted each dog separately",
    "by curve stripping in PKAnalyst (Model 11, Equation 1) and published",
    "only the means of the individual estimates (Table 1). The packaged model",
    "takes ka and kel from the Table 1 mean absorption and elimination",
    "half-lives and CL/F from the dose over the mean AUC0-inf; V/F = CL/F /",
    "kel. Parameters are apparent (divided by the 74.88% oral",
    "bioavailability) and per kg body weight. No between-animal variability",
    "or residual error was estimated by the two-stage analysis, so none is",
    "carried.",
    sep = " "
  )
  reference <- paste(
    "Gutierrez L, Velasco ZH, Vazquez C, Vargas D, Sumano H.",
    "Pharmacokinetics of an injectable long-acting formulation of",
    "doxycycline hyclate in dogs.",
    "Acta Vet Scand. 2012;54(1):35.",
    "doi:10.1186/1751-0147-54-35.",
    sep = " "
  )
  vignette <- "Gutierrez_2012_doxycycline_dog"

  # Volumes are L/kg and the dose mg/kg, so central/vc is mg/L = ug/mL.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "doxycycline",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "doxycycline",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "dog (mongrel)",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "2-9 years",
    weight_range = "10-23 kg (mean +/- SD 18 +/- 4.2 kg)",
    sex_female_pct = 100 * 5 / 12,
    disease_state = "Clinically healthy",
    dose_range = paste(
      "Doxycycline hyclate 10 mg/kg single oral dose: a 250 mg tablet",
      "scraped to the individual dose and concealed in a 200 g pork sausage",
      sep = " "
    ),
    regions = "Mexico (Universidad Nacional Autonoma de Mexico, Mexico City)",
    notes = paste(
      "Twelve dogs (7 males, 5 bitches) each received the IV solution, the",
      "oral tablet and the subcutaneous long-acting preparation in a",
      "crossover with 21-day washouts. Dogs were fed ad libitum. Blood was",
      "sampled through a radial catheter at 0, 0.5, 1, 2, 3, 4, 6, 8, 10, 12",
      "and 24 h after the oral dose (Figure 1). Serum doxycycline was",
      "measured by microbiological agar diffusion with Bacillus cereus",
      "(linear 0.05-10 ug/mL, LOQ 0.01 ug/mL).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Table 1, column 'Doxycycline PO'. Each value is the mean of twelve
    # individual PKAnalyst fits of Equation 1,
    #   C(t) = Dose * KAB / (V * (KAB - Kel)) * (exp(-Kel t) - exp(-KAB t)),
    # a one-compartment model with first-order input and output (the Methods
    # call it 'two compartment', but Equation 1 has a single disposition
    # exponential). The rows 'K1/2ab' and 'K1/2el' are half-lives in hours
    # (Results text: '5.59 +/- 0.03 h for the DOX-h-PO'), so
    #   ka  = ln(2) / 1.49 h
    #   kel = ln(2) / 5.59 h
    # V/F is not printed. CL/F is the dose over the mean AUC0-inf and
    # V/F = CL/F / kel. These three values reproduce the Table 1 mean Tmax
    # (3.88 h) and Cmax (5.58 ug/mL) to within 0.2%.
    # ------------------------------------------------------------------------
    lka <- fixed(log(0.465201))
    label("Absorption rate constant ka (1/h)")
    # Derived: Table 1, row 'K1/2ab (h)' = 1.49 +/- 0.07 h; ln(2) / 1.49 = 0.465201 1/h

    lcl <- fixed(log(0.137193))
    label("Apparent clearance CL/F per kg body weight (L/h/kg)")
    # Derived: Methods dose 10 mg/kg over Table 1, row 'AUC0-inf' = 72.89 ug*h/mL; 10 / 72.89 = 0.137193 L/h/kg

    lvc <- fixed(log(1.106418))
    label("Apparent volume of distribution V/F per kg body weight (L/kg)")
    # Derived: CL/F 0.137193 L/h/kg over kel = ln(2) / 5.59 h (Table 1, row 'K1/2el' = 5.59 +/- 0.03 h) = 1.106418 L/kg

    # ------------------------------------------------------------------------
    # Residual error. No residual-error model or magnitude is reported for
    # the individual curve-stripping fits, so the proportional SD is fixed
    # at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    # Oral dose into depot; first-order absorption (Methods, Equation 1)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg/kg over L/kg gives mg/L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
