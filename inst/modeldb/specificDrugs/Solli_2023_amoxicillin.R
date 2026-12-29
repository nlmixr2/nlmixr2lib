Solli_2023_amoxicillin <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "first-order elimination for oral amoxicillin (single 500/125 mg",
    "amoxicillin/clavulanic acid tablet) in adults with end-stage kidney",
    "disease on chronic haemodialysis (Solli 2023, PANTHEM pilot). Apparent",
    "clearance CL/F and volume V/F with correlated log-normal",
    "inter-individual variability, absorption rate ka without IIV, no",
    "covariates (body weight and haemodialysis blood flow tested and not",
    "retained) and additive residual error. Haemodialysis is not modelled",
    "as a separate clearance: CL/F is the apparent clearance over the",
    "observed peri-dialytic window."
  )
  reference <- paste(
    "Solli CN, Bock M, Kaur KP, Kristensen JH, Greibe E, Hansen HP, Boesby",
    "L, Borg R, Chaudry M, Moser C, Falkentoft AC, Fosbol E, Ostergaard L,",
    "Torp-Pedersen C, Bundgaard H, Iversen K, Bruun NE. Plasma",
    "concentration of orally administered amoxicillin and clindamycin in",
    "patients receiving haemodialysis. J Antimicrob Chemother.",
    "2023;78(3):724-731. doi:10.1093/jac/dkad002."
  )
  vignette <- "Solli_2023_amoxicillin_clindamycin_haemodialysis"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Tested as a power covariate (WT/70)^theta on each PK parameter",
        "(Appendix S1); 'Inclusion of body weight or hemodialysis blood flow",
        "as covariates for the pharmacokinetic parameters did not improve",
        "the models.' Not retained."
      )
    ),
    RRT_HEMODIAL_BLOOD_FLOW = list(
      description = "Haemodialysis blood flow",
      units = "mL/min",
      type = "continuous",
      notes = paste(
        "Tested as a power covariate (BF/300)^theta on CL (Appendix S1);",
        "not retained. Cohort range 219-395 mL/min (Results)."
      )
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "amoxicillin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "amoxicillin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 41L,
    n_studies = 1L,
    n_observations = 119L,
    age_median = "63.5 years (IQR 58-76; whole 42-patient cohort)",
    sex_female_pct = 38,
    disease_state = paste(
      "End-stage kidney disease on chronic haemodialysis (CVC 71%, AV",
      "fistula 29%); ESKD causes vascular/hypertensive 33%,",
      "glomerulonephritis 19%, polycystic kidney disease 14%, diabetes 12%."
    ),
    dose_range = paste(
      "Single oral tablet amoxicillin/clavulanic acid 500/125 mg taken 30,",
      "60 or 120 min before the start of a 3-5 h haemodialysis session."
    ),
    regions = "Denmark (two dialysis centres, Eastern Denmark)",
    renal_function = "Chronic haemodialysis; HD blood flow 219-395 mL/min",
    notes = paste(
      "Population PK used all available amoxicillin concentrations: 119",
      "samples from 41 patients (Results). Demographics in Table 1 are for",
      "the 42 randomised patients (62% male); body weight is not tabulated.",
      "Samples were drawn at the start, midpoint and end of haemodialysis."
    )
  )

  ini({
    lka <- log(0.97)
    label("Absorption rate constant ka (1/h)") # Table 2, AMX 'Ka (h-1)' = 0.97 (95% CI 0.55-1.73)
    lcl <- log(10.3)
    label("Apparent clearance CL/F (L/h)") # Table 2, AMX 'CL/F (L/h)' = 10.3 (95% CI 8.6-12.5)
    lvc <- log(20.6)
    label("Apparent volume of distribution V/F (L)") # Table 2, AMX 'V/F (L)' = 20.6 (95% CI 12.6-33.6)

    # Table 2 IIV as %CV with %CV = sqrt(exp(omega^2) - 1) * 100 (Appendix S1):
    # CL/F 55.1% -> omega^2 = log(1 + 0.551^2) = 0.2651;
    # V/F 90.1% -> omega^2 = log(1 + 0.901^2) = 0.5943;
    # correlation 0.67 -> cov = 0.67 * sqrt(0.2651 * 0.5943) = 0.2660.
    # ka IIV not estimated (Table 2 'NE').
    etalcl + etalvc ~ c(0.2651, 0.2660, 0.5943)

    addSd <- 1.91
    label("Additive residual error (mg/L)") # Table 2, AMX 'SD' of the additive residual error = 1.91 mg/L
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
