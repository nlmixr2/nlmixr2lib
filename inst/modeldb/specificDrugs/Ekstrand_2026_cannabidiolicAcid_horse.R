Ekstrand_2026_cannabidiolicAcid_horse <- function() {
  description <- paste(
    "Veterinary (horse). Two-compartment population PK model for cannabidiolic",
    "acid (CBDA) after a single intragastric dose of a CBDA oil (3 mg/kg) to fed",
    "horses, fitted in Monolix 2024R1 with first-order absorption after a lag time",
    "and first-order elimination from the central compartment. All disposition",
    "parameters are apparent (relative to the unknown oral bioavailability F) and",
    "published per kg body weight, so doses are given in mg/kg. Log-normal",
    "between-subject variability on every parameter, a proportional residual",
    "error, and no covariate (age, body weight and sex were tested and rejected).",
    "The sibling cannabidiol model from the same crossover study is",
    "Ekstrand_2026_cannabidiol_horse (Ekstrand 2026)."
  )
  reference <- paste(
    "Ekstrand C, Michanek P, Hernlund E, Gehring R, Spjut K, Salomonsson M.",
    "Differences in Plasma Exposure of Cannabidiol and Cannabidiolic Acid",
    "Following Oral Administration to Horses.",
    "J Vet Pharmacol Ther. 2026;49(1):22-32. doi:10.1111/jvp.70027.",
    sep = " "
  )
  vignette <- "Ekstrand_2026_cannabinoids_horse"
  # Table 2 publishes CL/F and Q in L/h/kg and V1/F, V2/F in L/kg, i.e. the
  # model was fitted to weight-normalised doses. Doses are therefore given in
  # mg/kg and the compartment amounts are mg/kg; central/vc is mg/L and the
  # x1000 in Cc reports ng/mL, the units of the assay and of Table 1.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "cannabidiolic acid", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cannabidiolic acid", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cannabidiolic acid", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  # Section 2.6: 'Age, bodyweight, and sex were evaluated as covariates.'
  # Results 3.1: 'None of the covariates -- age, bodyweight, or sex --
  # significantly improved the model fit for either CBD or CBDA and were
  # therefore not included in the final models.'
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened (section 2.6) but not retained; no effect size reported. Horses were 2-22 years old."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened (section 2.6) on top of the per-kg parameterisation but not retained; no effect size reported. Horses weighed 450-585 kg."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened (section 2.6) but not retained; no effect size reported. Five mares and three geldings."
    )
  )

  population <- list(
    species = "horse",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "2-22 years",
    weight_range = "450-585 kg",
    sex_female_pct = 62.5,
    disease_state = "chronically lame (history and repeated objective motion analysis) but otherwise clinically healthy",
    dose_range = paste(
      "Main experiment (horses 2-8): single 3 mg/kg CBDA (8.37 umol/kg) as a",
      "100 mg/mL compounded CBDA preparation in almond oil given intragastrically",
      "via a gastric tube to fed horses, flushed with 60 mL rapeseed oil and",
      "120 mL water. Pilot horse 1: 1 mg/kg followed by 2 mg/kg at 12 h.",
      "Three-way randomised blinded crossover (CBD, CBDA, placebo) with >= 1 week",
      "washout.",
      sep = " "
    ),
    regions = "Sweden (Uppsala)",
    notes = paste(
      "Plasma CBDA by UHPLC-MS/MS, LOQ 1.0 ng/mL; samples below the LOQ (27,",
      "17.5%) were censored with the M4 method. Sampling 0-168 h (main",
      "experiment: 0, 0.33, 0.67, 1, 1.5, 2, 3, 4, 6, 8, 12, 16, 20, 24, 30, 39,",
      "48, 72, 120 and 168 h). Eta shrinkage below 10% for all parameters.",
      sep = " "
    )
  )

  ini({
    # Table 2 'Model parameters CBDA' (typical value, RSE %, IIV %). All
    # structural parameters are apparent (relative to oral F).
    lka <- log(3.51); label("First-order absorption rate constant ka (1/h)") # Table 2 CBDA: ka = 3.51 1/h (RSE 15.4%)
    ltlag <- log(0.28); label("Absorption lag time tlag (h)") # Table 2 CBDA: tlag = 0.28 h (RSE 7.67%)
    lcl <- log(1.92); label("Apparent clearance CL/F per kg body weight (L/h/kg)") # Table 2 CBDA: Cl/F = 1.92 L/h/kg (RSE 15.6%)
    lvc <- log(3.19); label("Apparent central volume V1/F per kg body weight (L/kg)") # Table 2 CBDA: V1/F = 3.19 L/kg (RSE 35.0%)
    lvp <- log(13.53); label("Apparent peripheral volume V2/F per kg body weight (L/kg)") # Table 2 CBDA: V2/F = 13.53 L/kg (RSE 21.1%)
    lq <- log(11.67); label("Apparent intercompartmental clearance Q/F per kg body weight (L/h/kg)") # Table 2 CBDA: Q = 11.67 L/h/kg (RSE 42.2%)

    # IIV: section 2.6 Equation 1 theta_i = theta_tv * exp(eta_i); Equation 2
    # CV% = sqrt(exp(omega^2) - 1) * 100, so omega^2 = log(1 + (CV/100)^2).
    etalka ~ 0.006839 # Table 2 CBDA: IIV 8.284% on ka -> log(1 + 0.08284^2)
    etaltlag ~ 0.016861 # Table 2 CBDA: IIV 13.04% on tlag -> log(1 + 0.1304^2)
    etalcl ~ 0.181864 # Table 2 CBDA: IIV 44.66% on Cl/F -> log(1 + 0.4466^2)
    etalvc ~ 0.004126 # Table 2 CBDA: IIV 6.43% on V1/F -> log(1 + 0.0643^2)
    etalvp ~ 0.291108 # Table 2 CBDA: IIV 58.13% on V2/F -> log(1 + 0.5813^2)
    etalq ~ 0.849376 # Table 2 CBDA: IIV 115.68% on Q -> log(1 + 1.1568^2)

    # Section 2.6: 'A multiplicative (proportional) residual error model was
    # applied.' Monolix proportional error y = f + b*f*e, so b is propSd.
    propSd <- 0.22; label("Proportional residual error (fraction)") # Table 2 CBDA: residual error parameter = 0.22 (RSE 7.54%)
  })

  model({
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(depot) <- tlag

    # Amounts in mg/kg over V1/F in L/kg give mg/L; x1000 reports ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
