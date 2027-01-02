Solli_2023_clindamycin <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "first-order elimination for oral clindamycin (single 600 mg dose) in",
    "adults with end-stage kidney disease on chronic haemodialysis (Solli",
    "2023, PANTHEM pilot). Apparent clearance CL/F and volume V/F with",
    "correlated log-normal inter-individual variability, absorption rate ka",
    "without IIV, no covariates (body weight and haemodialysis blood flow",
    "tested and not retained) and additive residual error. Haemodialysis is",
    "not modelled as a separate clearance: CL/F is the apparent clearance",
    "over the observed peri-dialytic window."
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
        "not retained. Cohort range 250-348 mL/min (Results)."
      )
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "clindamycin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "clindamycin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 38L,
    n_studies = 1L,
    n_observations = 108L,
    age_median = "63.5 years (IQR 58-76; whole 42-patient cohort)",
    sex_female_pct = 38,
    disease_state = paste(
      "End-stage kidney disease on chronic haemodialysis (CVC 71%, AV",
      "fistula 29%); ESKD causes vascular/hypertensive 33%,",
      "glomerulonephritis 19%, polycystic kidney disease 14%, diabetes 12%."
    ),
    dose_range = paste(
      "Single oral clindamycin 600 mg taken 30, 60 or 120 min before the",
      "start of a 3-5 h haemodialysis session."
    ),
    regions = "Denmark (two dialysis centres, Eastern Denmark)",
    renal_function = "Chronic haemodialysis; HD blood flow 250-348 mL/min",
    notes = paste(
      "Population PK used all available clindamycin concentrations: 108",
      "samples from 38 patients (Results). Demographics in Table 1 are for",
      "the 42 randomised patients (62% male); body weight is not tabulated.",
      "Samples were drawn at the start, midpoint and end of haemodialysis."
    )
  )

  ini({
    lka <- log(1.92)
    label("Absorption rate constant ka (1/h)") # Table 2, CLI 'Ka (h-1)' = 1.92 (95% CI 1.27-2.92)
    lcl <- log(14.2)
    label("Apparent clearance CL/F (L/h)") # Table 2, CLI 'CL/F (L/h)' = 14.2 (95% CI 11.1-18.2)
    lvc <- log(57.7)
    label("Apparent volume of distribution V/F (L)") # Table 2, CLI 'V/F (L)' = 57.7 (95% CI 45.3-73.4)

    # Table 2 IIV as %CV with %CV = sqrt(exp(omega^2) - 1) * 100 (Appendix S1):
    # CL/F 64.8% -> omega^2 = log(1 + 0.648^2) = 0.3506;
    # V/F 61.4% -> omega^2 = log(1 + 0.614^2) = 0.3199;
    # correlation 0.60 -> cov = 0.60 * sqrt(0.3506 * 0.3199) = 0.2009.
    # ka IIV not estimated (Table 2 'NE').
    etalcl + etalvc ~ c(0.3506, 0.2009, 0.3199)

    addSd <- 1.50
    label("Additive residual error (mg/L)") # Table 2, CLI 'SD' of the additive residual error = 1.50 mg/L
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
