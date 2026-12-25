Notario_2024_sulfamethoxazole <- function() {
  description <- paste(
    "One-compartment population PK model for oral sulfamethoxazole fitted to",
    "cumulative urinary excretion of unchanged drug in healthy adult",
    "Indonesian men after a single oral co-trimoxazole tablet (80 mg",
    "trimethoprim + 400 mg sulfamethoxazole), with and without a",
    "lactoferrin-containing supplement (Notario 2024). First-order",
    "absorption from the gut, first-order total elimination from the central",
    "compartment, and a split of that elimination into a renal arm (into a",
    "cumulative urine compartment) and a non-renal arm: kel_renal = kel -",
    "kel_nonren. No plasma concentrations were measured, so no volume is",
    "estimated and the model works entirely in amounts; the observation is",
    "the cumulative amount of unchanged sulfamethoxazole excreted in urine.",
    "Most of the elimination is non-renal (kel_nonren 0.252 of kel 0.298 1/h),",
    "so about 15% of the dose is recovered unchanged in urine. The",
    "lactoferrin supplement was screened as a covariate and not retained.",
    "The trimethoprim model of the same paper is a separate file; see",
    "modellib('Notario_2024_trimethoprim').",
    sep = " "
  )
  reference <- paste(
    "Notario D, Munzir AM, Novella Y, Hananta L. Impact of lactoferrin",
    "supplementation on cotrimoxazole pharmacokinetics: A preliminary",
    "clinical investigation. ADMET DMPK. 2024;12(3):543-551.",
    "doi:10.5599/admet.2358.",
    "Structure from Figure 1; final estimates (model S0) from Table 3.",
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
        "Screened as a categorical covariate on ka (model S1), on total",
        "kel (S2) and on the non-renal rate constant (S3). These lowered BIC",
        "(Table 2: dBIC -18.3, -8.4, -14.2) but inflated the shrinkage of the",
        "kel random effect to 80-90%, and the authors chose the base model",
        "S0 without covariates (Table 2 footnote)."
      ),
      source_name = "supplementation (presence / absence)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "sulfamethoxazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sulfamethoxazole", units = "mg", specimen = "plasma", verified = TRUE),
    urine = list(analyte = "sulfamethoxazole", units = "mg", specimen = "urine", verified = TRUE)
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
      "Sulfamethoxazole assayed by HPLC-PDA. Fitted in nlmixr2 with SAEM."
    )
  )

  ini({
    lka <- log(4.95); label("Absorption rate constant (1/h)") # Table 3, sulfamethoxazole 'ka / h-1' = 4.95 (1.58-15.5)
    lkel <- log(0.298); label("Total first-order elimination rate constant (1/h)") # Table 3, sulfamethoxazole 'ke / h-1' = 0.298 (0.257-0.345)
    lkel_nonrenal <- log(0.252); label("Non-renal elimination rate constant (1/h)") # Table 3, sulfamethoxazole 'knr / h-1' = 0.252 (0.211-0.303)
    lfdepot <- fixed(log(1)); label("Oral bioavailability, not estimated (fraction)") # Figure 1 carries F; Table 3 reports no F, so it is held at 1

    etalka ~ 0.80294 # Table 3, sulfamethoxazole ka BSV 111.0%; omega^2 = log(1 + 1.11^2)
    etalkel ~ 0.0029118 # Table 3, sulfamethoxazole ke BSV 5.40%; omega^2 = log(1 + 0.054^2)
    etalkel_nonrenal ~ 0.0015276 # Table 3, sulfamethoxazole knr BSV 3.91%; omega^2 = log(1 + 0.0391^2)

    propSd <- 0.417; label("Proportional residual SD, cumulative urinary amount (fraction)") # Table 3, sulfamethoxazole 'Residual error' = 0.417; proportional per Abstract and Results
  })

  model({
    ka <- exp(lka + etalka)
    kel <- exp(lkel + etalkel)
    kel_nonrenal <- exp(lkel_nonrenal + etalkel_nonrenal)
    # Figure 1: kr = kel - knr. The two arms carry independent random
    # effects, so a subject drawn with kel_nonren > kel gets a negative
    # renal rate; the published model has no constraint against it.
    kel_renal <- kel - kel_nonrenal

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    d/dt(urine) <- kel_renal * central

    f(depot) <- exp(lfdepot)

    urine ~ prop(propSd)
  })
}
