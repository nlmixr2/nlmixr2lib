Notario_2024_trimethoprim <- function() {
  description <- paste(
    "One-compartment population PK model for oral trimethoprim fitted to",
    "cumulative urinary excretion of unchanged drug in healthy adult",
    "Indonesian men after a single oral co-trimoxazole tablet (80 mg",
    "trimethoprim + 400 mg sulfamethoxazole), with and without a",
    "lactoferrin-containing supplement (Notario 2024). First-order",
    "absorption from the gut, first-order total elimination from the central",
    "compartment, and a split of that elimination into a renal arm (into a",
    "cumulative urine compartment) and a non-renal arm: kel_renal = kel -",
    "kel_nonren. No plasma concentrations were measured, so no volume is",
    "estimated and the model works entirely in amounts; the observation is",
    "the cumulative amount of unchanged trimethoprim excreted in urine. The",
    "lactoferrin supplement was screened as a covariate and not retained.",
    "The sulfamethoxazole model of the same paper is a separate file; see",
    "modellib('Notario_2024_sulfamethoxazole').",
    sep = " "
  )
  reference <- paste(
    "Notario D, Munzir AM, Novella Y, Hananta L. Impact of lactoferrin",
    "supplementation on cotrimoxazole pharmacokinetics: A preliminary",
    "clinical investigation. ADMET DMPK. 2024;12(3):543-551.",
    "doi:10.5599/admet.2358.",
    "Structure from Figure 1; final estimates (model T0) from Table 3.",
    sep = " "
  )
  vignette <- "Notario_2024_cotrimoxazole"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "(not applicable: no concentration is modelled; the observation is the cumulative amount excreted unchanged in urine, in mg)"
  )
  dosing <- "depot"

  covariateData <- list()

  covariatesDataExcluded <- list(
    CONMED_LACTOFERRIN = list(
      description = "Co-administration of a lactoferrin-containing supplement with the co-trimoxazole dose",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Screened as a categorical covariate on ka (model T1), on total",
        "kel (T2) and on the non-renal rate constant (T3); none improved",
        "BIC over the base model T0 (Table 2: dBIC +4.3, +1358, +4.6), so",
        "the final trimethoprim model has no covariates."
      ),
      source_name = "supplementation (presence / absence)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "trimethoprim", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "trimethoprim", units = "mg", specimen = "plasma", verified = TRUE),
    urine = list(analyte = "trimethoprim", units = "mg", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "mean 21.33 (SD 1.10) years",
    weight_range = "mean 85.67 (SD 17.16) kg",
    height = "mean 171.33 (SD 3.96) cm",
    sex_female_pct = 0,
    race_ethnicity = "Indonesian",
    disease_state = "healthy volunteers",
    dose_range = paste(
      "single oral co-trimoxazole dose (80 mg trimethoprim + 400 mg",
      "sulfamethoxazole) after a 10-hour fast, given alone and with a",
      "lactoferrin-containing supplement in a two-period crossover separated",
      "by 7 days"
    ),
    regions = "Indonesia (Atma Jaya Catholic University of Indonesia, Jakarta)",
    renal_function = "eGFR mean 120.56 (SD 14.74) mL/min/1.73 m^2",
    notes = paste(
      "Demographics and laboratory values from Table 1 (five young male",
      "volunteers). Urine collected over 0-0.5, 0.5-1, 1-1.5, 1.5-2, 2-4,",
      "4-6, 6-8, 8-12 and 12-24 h; the dependent variable was the cumulative",
      "amount excreted, placed at the midpoint of each collection interval.",
      "Trimethoprim assayed by HPLC-PDA. Fitted in nlmixr2 with FOCEi."
    )
  )

  ini({
    lka <- log(17.1); label("Absorption rate constant (1/h)") # Table 3, trimethoprim 'ka / h-1' = 17.1 (1.83-161)
    lkel <- log(0.113); label("Total first-order elimination rate constant (1/h)") # Table 3, trimethoprim 'ke / h-1' = 0.113 (0.077-0.167)
    lkel_nonrenal <- log(3.13e-4); label("Non-renal elimination rate constant (1/h)") # Table 3, trimethoprim 'knr / 10-4 h-1' = 3.13 (1.28-7.65), i.e. 3.13e-4 1/h
    lfdepot <- fixed(log(1)); label("Oral bioavailability, not estimated (fraction)") # Figure 1 carries F; Table 3 reports no F, so it is held at 1

    etalka ~ 1.4104 # Table 3, trimethoprim ka BSV 176%; omega^2 = log(1 + 1.76^2)
    etalkel ~ 0.66115 # Table 3, trimethoprim ke BSV 96.8%; omega^2 = log(1 + 0.968^2)
    etalkel_nonrenal ~ 0.55267 # Table 3, trimethoprim knr BSV 85.9%; omega^2 = log(1 + 0.859^2)

    propSd <- 0.294; label("Proportional residual SD, cumulative urinary amount (fraction)") # Table 3, trimethoprim 'Residual error' = 0.294; proportional per Abstract and Results
  })

  model({
    ka <- exp(lka + etalka)
    kel <- exp(lkel + etalkel)
    kel_nonrenal <- exp(lkel_nonrenal + etalkel_nonrenal)
    # Figure 1: kr = kel - knr
    kel_renal <- kel - kel_nonrenal

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    d/dt(urine) <- kel_renal * central

    f(depot) <- exp(lfdepot)

    urine ~ prop(propSd)
  })
}
