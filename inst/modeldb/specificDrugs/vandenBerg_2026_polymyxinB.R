vandenBerg_2026_polymyxinB <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female CD-1). One-compartment",
    "population PK model with first-order absorption for subcutaneous",
    "polymyxin B in neutropenic mice (van den Berg 2026), developed in the",
    "Acinetobacter baumannii thigh infection model. Concentrations are the",
    "sum of the B1 and B2 components. Parameters are for a virtual 1 kg",
    "mouse, so doses are in mg/kg and CL/F and Vc/F are per kg. Unlike the",
    "same group's earlier mouse polymyxin B model (van der Meijden 2023),",
    "the final model here is linear: no dose dependence of clearance or",
    "absorption was retained. Between-subject variability on CL/F and Vc/F;",
    "log-additive residual error (bioavailability was not estimable, so",
    "CL/F and Vc/F are apparent). Infection site (thigh vs lung) had no",
    "effect on PK, so only thigh-infected mice were sampled."
  )
  reference <- paste(
    "van den Berg S, Pieren M, Sassen SDT, de Jong WAM, Boonman CSC, Dale",
    "GE, Muller AE. The pharmacodynamics of polymyxin B in Acinetobacter",
    "baumannii in murine thigh and lung infection models. J Antimicrob",
    "Chemother. 2026;81(4):dkag097. doi:10.1093/jac/dkag097"
  )
  vignette <- "vandenBerg_2026_polymyxinB"
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "polymyxin B (B1 + B2)", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "polymyxin B (B1 + B2)", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "mouse (CD-1, outbred, female; neutropenic)",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "7-8 weeks",
    weight_range = "24.8 +/- 1.7 g",
    sex_female_pct = 100,
    disease_state = paste(
      "Neutropenic (cyclophosphamide 150 and 100 mg/kg intraperitoneally 4",
      "and 1 days before infection) mice infected 2 h before dosing in the",
      "thigh with Acinetobacter baumannii BV378 (about 4 x 10^6 cfu/mL",
      "inoculum)"
    ),
    dose_range = "Single subcutaneous dose of 2, 4, 8, 16, 32 or 64 mg/kg",
    regions = "The Netherlands (Erasmus MC, Rotterdam)",
    notes = paste(
      "Plasma sampled at 12 time points by orbital sinus bleeding followed",
      "by cervical dislocation, two mice per dose group, each mouse",
      "contributing one sample. A total of 136 summed B1 + B2",
      "concentrations were available (17 and 3 below LOQ for B1 and B2",
      "respectively, excluded). LOQ 0.0746 mg/L (B1) and 0.0463 mg/L (B2)",
      "in plasma. Polymyxin B measured by HPLC-MS/MS. Fitted in NONMEM",
      "7.4.4 with FOCE-I on log-transformed summed concentrations.",
      "Bioavailability was not estimable. The 64 mg/kg dose was not",
      "tolerated (mice terminated by 2.25 h) and only early concentrations",
      "were available at that level. Plasma unbound fraction 20% used for",
      "fAUC."
    )
  )

  ini({
    # Structural parameters for a virtual 1 kg mouse (Table 1). F was not
    # estimable, so clearance and volume are apparent (CL/F, Vc/F).
    lka <- log(7.57)
    label("Absorption rate constant ka (1/h)") # Table 1 'ka (h-1)' = 7.57
    lvc <- log(1.64)
    label("Apparent central volume of distribution Vc/F (L/kg)") # Table 1 'Vc (L/kg/F)' = 1.64
    lcl <- log(0.27)
    label("Apparent clearance CL/F (L/h/kg)") # Table 1 'CL (L/kg/h/F)' = 0.27

    # Between-subject variability, exponential model. Table 1 reports IIV as
    # percent CV; converted with omega^2 = log(CV^2 + 1), the same group's
    # convention in van der Meijden 2023.
    etalcl ~ 0.10100 # Table 1 'IIV CL' = 32.6%; log(0.326^2 + 1)
    etalvc ~ 0.35059 # Table 1 'IIV V' = 64.8%; log(0.648^2 + 1)

    # Residual error: additive on log-transformed concentrations. Table 1
    # reports the additive error as a variance (same convention as van der
    # Meijden 2023 by this group, and the NONMEM SIGMA for an additive
    # error on a log-transformed observation is a variance); sqrt of it.
    expSd <- 0.51962 # Table 1 'Additive error' variance = 0.27; sqrt(0.27)
    label("Log-additive residual SD; log mg/L (unitless)")
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
