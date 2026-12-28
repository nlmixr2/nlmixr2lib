Chapuis_2021_doxycycline_donkey <- function() {
  description <- paste(
    "Preclinical (donkey). One-compartment population PK model with first-order",
    "absorption and linear first-order elimination for doxycycline hyclate given",
    "by nasogastric tube at 10 mg/kg every 12 h for five doses to healthy adult",
    "jennies, fitted to total serum doxycycline (competitive ELISA) by SAEM in",
    "Monolix 2019R2. Parameterised per kg body weight as Ka, the apparent",
    "terminal volume Vz/F and the elimination rate constant Kel (CL/F = Kel *",
    "Vz/F = 2.73 L/kg/h); bioavailability was not determined. The published",
    "model carries inter-individual variability on Vz/F, inter-occasion",
    "variability on Ka and Vz/F and a combined additive + proportional residual",
    "error, but only their relative standard errors were printed, so this file",
    "packages the typical-value structural model with no etas and both",
    "residual SDs fixed at 0 (Chapuis 2021)",
    sep = " "
  )
  reference <- paste(
    "Chapuis RJJ, Smith JS, French HM, Toka FN, Peterson EW, Little EL, Giorgi M.",
    "Nonlinear mixed-effect pharmacokinetic modeling and distribution of",
    "doxycycline in healthy female donkeys after multiple intragastric",
    "dosing-preliminary investigation. Animals (Basel). 2021;11(7):2047.",
    "doi:10.3390/ani11072047. PMCID: PMC8300337.",
    sep = " "
  )
  vignette <- "Chapuis_2021_doxycycline_donkey"

  # Doses are given in mg/kg and Vz/F is in L/kg, so central/vc is mg/L, which
  # is numerically the ug/mL of the serum assay.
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

  population <- list(
    species = "donkey (Caribbean crossbred jennies)",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "4-12 years",
    weight_range = "120-180 kg (rounded to the nearest 10 kg)",
    sex_female_pct = 100,
    disease_state = "Healthy adult jennies (normal physical examination and complete blood count)",
    dose_range = paste(
      "Doxycycline hyclate 10 mg/kg (100 mg tablets dissolved in 20 mL tap",
      "water) by nasogastric tube at 0, 12, 24, 36 and 48 h (five doses)",
      sep = " "
    ),
    regions = "Saint Kitts and Nevis (Ross University School of Veterinary Medicine teaching herd)",
    feeding = "Non-fasted; guinea grass and water ad libitum",
    notes = paste(
      "Serum sampled pre-dose and at 0.25, 0.5, 1, 2, 6, 12, 18, 24, 24.5, 28, 30,",
      "36, 36.5, 42, 48, 48.5, 54, 60 and 72 h after the first dose; 11 of 160",
      "serum samples were excluded for sampling errors. Total (bound + unbound)",
      "doxycycline measured by competitive ELISA (MaxSignal kit); no value was",
      "below the limit of quantification. Urine, synovial fluid and endometrium",
      "concentrations were reported descriptively and are not modelled.",
      "Xylazine sedation (0.7 mg/kg IV) was given as needed for sampling.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Structural parameters: Table 1 (population point estimates, RSE in
    # brackets). Supplemental Table S1 repeats the same RSEs.
    # ------------------------------------------------------------------------
    lka <- log(10.3)
    label("First-order absorption rate constant Ka (1/h)")
    # Table 1, row 'Ka pop.' = 10.3 1/h (RSE 45.3%)

    lvc <- log(108)
    label("Apparent terminal volume of distribution Vz/F (L/kg)")
    # Table 1, row 'Vz/F pop.' = 108 L/kg (RSE 24.4%)

    lkel <- log(0.0253)
    label("First-order elimination rate constant Kel (1/h)")
    # Table 1, row 'Kel pop.' = 0.0253 1/h (RSE 9.82%); Section 3.1.2 derives
    # CL/F = Kel * Vz/F = 2.73 L/kg/h. Table 2 prints 0.0253 at every quantile
    # of the individual estimates, so Kel carried no random effect.

    # ------------------------------------------------------------------------
    # Residual error. Supplemental Table S1 lists Monolix error parameters 'a'
    # (additive, RSE 31.7%) and 'b' (proportional, RSE 16%), i.e. a combined
    # error model, but neither point estimate is printed anywhere in the paper
    # or supplement, and the combined1 / combined2 form is not stated. Both SDs
    # are therefore fixed at 0.
    #
    # The random effects 'Omega_Vz/F' (IIV, RSE 27.6%), 'Gamma_Ka' and
    # 'Gamma_Vz/F' (IOV, RSE 13.3% and 13.7%) in Table S1 are likewise printed
    # without point estimates and are not carried.
    # ------------------------------------------------------------------------
    addSd <- fixed(0)
    label("Additive residual SD; Monolix 'a', not reported (ug/mL)")
    propSd <- fixed(0)
    label("Proportional residual SD; Monolix 'b', not reported (fraction)")
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    kel <- exp(lkel)
    cl <- kel * vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg/kg over L/kg gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
