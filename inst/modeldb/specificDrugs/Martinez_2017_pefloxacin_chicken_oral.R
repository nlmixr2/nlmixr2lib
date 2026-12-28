Martinez_2017_pefloxacin_chicken_oral <- function() {
  description <- paste(
    "Preclinical (chicken, Ross broiler).",
    "Two-compartment pharmacokinetic model with first-order absorption for",
    "pefloxacin in healthy male Ross broiler chickens given a single",
    "10 mg/kg oral dose by gavage into the crop (Martinez 2017). The authors",
    "fitted each of the eight birds separately in Phoenix 7.0 (triexponential",
    "C = A1*exp(-alpha*t) + A2*exp(-beta*t) - A3*exp(-Ka*t)) and published",
    "only the mean and SD of the individual estimates (Table 1, Oral column).",
    "The packaged typical values are derived from the Table 1 mean",
    "macro-constants A1, A2, alpha, beta and Ka, which reproduce the Table 1",
    "mean microconstants K10, K12 and K21 to their printed precision. The",
    "disposition parameters are apparent (V/F, CL/F): the oral fit has no",
    "bioavailability term, so the full dose enters the depot. Absolute oral",
    "bioavailability was computed separately from the AUC ratio against the",
    "mean intravenous AUC as F = 70%. The oral fit has a slower terminal",
    "phase than the intravenous fit (half-life 13.2 vs 8.4 h), which the",
    "authors attribute to continued absorption, possibly enterohepatic",
    "recycling, so its disposition parameters differ from those of",
    "Martinez_2017_pefloxacin_chicken_iv. Volumes and clearances are per kg",
    "body weight, so the dose is given in mg/kg and central/vc is mg/L",
    "(ug/mL). No between-animal variability or residual-error magnitude was",
    "estimated by the two-stage analysis, so none is carried and the",
    "proportional residual SD is fixed at zero.",
    sep = " "
  )
  reference <- paste(
    "Martinez MA, Ares I, Rodriguez JL, Martinez M, Martinez-Larranaga MR,",
    "Isea G, Anadon A.",
    "Oral Bioavailability and Plasma Disposition of Pefloxacin in Healthy",
    "Broiler Chickens.",
    "Front Vet Sci. 2017;4:77.",
    "doi:10.3389/fvets.2017.00077.",
    sep = " "
  )
  vignette <- "Martinez_2017_pefloxacin_chicken"

  # Table 1 reports volumes in L/kg and clearance in L/h/kg, so the dose is
  # carried per kg in mg/kg. central/vc is then mg/L = ug/mL, the unit of the
  # HPLC-fluorescence assay and of Figure 2.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "pefloxacin",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "pefloxacin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "pefloxacin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "chicken (Ross broiler)",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "40 days",
    weight_range = "2.5 kg (each bird)",
    sex_female_pct = 0,
    disease_state = "Healthy",
    dose_range = paste(
      "Pefloxacin (as mesylate dihydrate) 10 mg/kg single oral dose given",
      "directly into the crop through a thin plastic tube (2.5 mL of a",
      "10 mg/mL saline solution per 2.5 kg bird); feed, but not water, was",
      "withheld for 12 h before dosing",
      sep = " "
    ),
    regions = "Spain (Universidad Complutense de Madrid)",
    notes = paste(
      "Eighteen male Ross broilers were allotted to an intravenous group",
      "(n = 8), an oral group (n = 8) and an untreated group (n = 2) used",
      "only to validate the assay; the IV and oral groups were different",
      "birds. Plasma was sampled through a cannula in the left brachial",
      "vein at 0.16, 0.33, 0.5, 1, 2, 4, 6, 8, 12 and 24 h. Pefloxacin and",
      "N-demethyl pefloxacin (norfloxacin) were assayed by HPLC with",
      "fluorescence detection (LOQ 0.02 and 0.03 ug/mL). See Martinez 2017",
      "Methods 'Animals' and 'Experimental Design'.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Absorption and disposition. Table 1, Oral column: arithmetic means of
    # eight individual Phoenix fits of the Methods oral equation
    #   C = A1*exp(-alpha*t) + A2*exp(-beta*t) - A3*exp(-Ka*t),
    # not population estimates. With alpha = 0.43, beta = 0.054 and
    # Ka = 0.80 1/h, the ratio A1/A2 = 16.33/1.27 fixes K21 through
    #   A1/A2 = (alpha - K21)(Ka - beta) / ((K21 - beta)(Ka - alpha))
    # giving K21 = 0.10496 1/h; then
    #   K10 = alpha*beta / K21                    = 0.22122 1/h
    #   K12 = alpha + beta - K21 - K10            = 0.15782 1/h
    #   Vc/F = Ka*Dose*(K21 - alpha) / (A1*(Ka - alpha)*(beta - alpha))
    #        = 1.14458 L/kg
    # Table 1 prints K21 = 0.10, K10 = 0.21 and K12 = 0.16. The derived set
    # reproduces A1, A2, alpha, beta and Ka exactly; it implies
    # A3 = A1 + A2 = 17.60 ug/mL against the printed mean 18.40 (a mean of
    # individual fits need not satisfy the identity) and AUC = 39.5 mg*h/L
    # against the printed 37.71 (+5%).
    #   CL/F = K10 x Vc/F = 0.25320 L/h/kg
    #   Q/F  = K12 x Vc/F = 0.18064 L/h/kg
    #   Vp/F = (Q/F)/K21  = 1.72091 L/kg
    # ------------------------------------------------------------------------
    lka <- fixed(log(0.80))
    label("First-order absorption rate constant Ka (1/h)")
    # Table 1, Oral 'Ka' = 0.80 1/h (SD 0.07)

    lvc <- fixed(log(1.14458))
    label("Apparent central volume of distribution Vc/F (L/kg)")
    # Derived from Table 1 Oral 'A1' 16.33, 'A2' 1.27, 'alpha' 0.43, 'beta' 0.054, 'Ka' 0.80

    lcl <- fixed(log(0.25320))
    label("Apparent total plasma clearance CL/F (L/h/kg)")
    # Derived: K10 x Vc/F from Table 1 Oral macro-constants; Table 1 'K10' = 0.21

    lvp <- fixed(log(1.72091))
    label("Apparent peripheral volume of distribution Vp/F (L/kg)")
    # Derived: (Q/F) / K21 from Table 1 Oral macro-constants; Table 1 'K21' = 0.10

    lq <- fixed(log(0.18064))
    label("Apparent intercompartmental clearance Q/F (L/h/kg)")
    # Derived: K12 x Vc/F from Table 1 Oral macro-constants; Table 1 'K12' = 0.16

    # ------------------------------------------------------------------------
    # Residual error. The weighting of the individual Phoenix fits is not
    # stated and no residual variance was reported, so the proportional SD
    # is fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    cl <- exp(lcl)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment open model with first-order absorption from the crop
    # and no lag time (Methods 'Data Analysis', oral equation).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/kg over L/kg gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
