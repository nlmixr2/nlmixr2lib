Ekstrand_2026_sulfadiazine_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Two-compartment population PK model for",
    "intravenous and oral sulfadiazine (co-administered with trimethoprim",
    "in a 1:5 trimethoprim:sulfadiazine ratio) in healthy Beagle dogs",
    "(Ekstrand 2026). First-order absorption with logit-normal oral",
    "bioavailability, linear disposition, and proportional residual error.",
    "Doses are entered per kilogram of body weight (mg/kg), clearances are",
    "in L/h/kg, volumes are in L/kg, and plasma concentrations are output in",
    "ng/mL (total Cc and unbound Cu via the paper's linear mixed-effects",
    "free fraction fu = 0.50). The companion sulfamethoxazole and",
    "trimethoprim models from the same study are separate files; see",
    "modellib('Ekstrand_2026_sulfamethoxazole_dog') and",
    "modellib('Ekstrand_2026_trimethoprim_dog').",
    sep = " "
  )
  reference <- paste(
    "Ekstrand C, Lowgren M, Erkas M, Devreese M, De Baere S, Vo-Thanh J,",
    "Ferran AA. Comparative pharmacokinetics of trimethoprim-sulfadiazine",
    "and trimethoprim-sulfamethoxazole in dogs.",
    "BMC Vet Res. 2026;22:336. doi:10.1186/s12917-026-05604-7.",
    "PMID: 42243796. PMCID: PMC13248313.",
    sep = " "
  )
  vignette <- "Ekstrand_2026_trimethoprim_sulfonamides_dog"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "sulfadiazine",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "sulfadiazine",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "sulfadiazine",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Evaluated as a candidate covariate in Monolix (Methods,",
        "'Pharmacokinetic analyses') on top of weight-normalised dosing",
        "(mg/kg; clearances in L/h/kg, volumes in L/kg) and not retained in",
        "the final model (Results: 'No covariates were included in the final",
        "model'). SDZ cohort range 10.0-19.0 kg, median 13.8 kg (Table 1).",
        sep = " "
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Evaluated as a candidate covariate (Methods, 'Pharmacokinetic",
        "analyses') and not retained in the final model. SDZ cohort range",
        "3-11 years, median 5 years (Table 1).",
        sep = " "
      )
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Evaluated as a candidate covariate (Methods, 'Pharmacokinetic",
        "analyses') and not retained in the final model. 5 of 8 dogs (62.5%)",
        "in the TMP/SDZ cohort were female (Table 1).",
        sep = " "
      )
    )
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "3-11 years",
    age_median = "5 years",
    weight_range = "10.0-19.0 kg",
    weight_median = "13.8 kg",
    sex_female_pct = 62.5,
    disease_state = "healthy teaching and research Beagle dogs",
    dose_range = paste(
      "Randomized IV/PO crossover of Diatrim (40 mg/mL TMP + 200 mg/mL SDZ)",
      "with >= 3-week washout: nominal 15 mg/kg SDZ (+ 3 mg/kg TMP) IV",
      "(actual 12.6-18.8 mg/kg, 140-260 mg) and 20 mg/kg SDZ (+ 4 mg/kg",
      "TMP) PO (actual 18.1-24.0 mg/kg, 240-340 mg; Table 1).",
      sep = " "
    ),
    regions = "Sweden (Swedish University of Agricultural Sciences, Uppsala)",
    notes = paste(
      "Demographics from Ekstrand 2026 Table 1 (dogs ID 9-16: 5 female,",
      "3 male). Plasma samples collected at 0, 5, 15, 30 min and 1, 2, 4,",
      "6, 8, 12, 24, 48, 72 h after IV and at 0, 15, 30, 45 min and 1, 2,",
      "4, 6, 8, 24, 48, 72 h after PO administration; quantified by",
      "UPLC-MS/MS (calibration 20-100,000 ng/mL, LLOQ 20 ng/mL; Tables",
      "S1-S2). Fit in Monolix 2024R1 by SAEM with interval-censored BLQ",
      "and 500-replicate bootstrap. Unbound fraction fu determined by",
      "ultrafiltration in 4 dogs (12 IV samples/dog) and fit by linear",
      "mixed-effects regression in R lme4 (Table 3).",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters -- Ekstrand 2026 Table 2 (Sulfadiazine block).
    # Doses are per kg body weight (mg/kg), so CL and Q are in L/h/kg and
    # Vc and Vp are in L/kg.
    lcl <- log(0.05)
    label("Clearance per kg body weight (L/h/kg)") # Table 2, Sulfadiazine Cl = 0.05 L/h/kg (RSE 11.1%)
    lvc <- log(0.27)
    label("Central volume of distribution per kg body weight (L/kg)") # Table 2, Sulfadiazine Vc = 0.27 L/kg (RSE 28.7%)
    lvp <- log(0.27)
    label("Peripheral volume of distribution per kg body weight (L/kg)") # Table 2, Sulfadiazine Vp = 0.27 L/kg (RSE 18.4%)
    lq <- log(0.91)
    label("Intercompartmental clearance per kg body weight (L/h/kg)") # Table 2, Sulfadiazine Q = 0.91 L/h/kg (RSE 30.3%)
    lka <- log(0.65)
    label("First-order oral absorption rate constant (1/h)") # Table 2, Sulfadiazine ka = 0.65 1/h (RSE 30.6%)
    logitfdepot <- log(0.97 / (1 - 0.97))
    label("Logit oral bioavailability (fraction)") # Table 2, Sulfadiazine F = 0.97 (RSE 29.8%); logit-normal per Methods

    # Plasma protein binding -- Ekstrand 2026 Table 3 & Methods Eq. 1-2
    # (linear mixed-effects model constrained through the origin, R lme4).
    fu <- 0.50
    label("Population mean unbound fraction in plasma (fraction)") # Table 3, SDZ fu = 0.50 (95% CI 0.45-0.56)

    # Inter-individual variability -- Ekstrand 2026 Table 2.
    # Log-normal parameters: omega^2 = log((IIV%/100)^2 + 1) per Methods Eq. 4.
    # No IIV estimated on Q (shrinkage > 51% or poor precision; Results).
    etalcl ~ 0.077937 # Table 2, Sulfadiazine Cl IIV = 28.47% -> log(0.2847^2 + 1)
    etalvc ~ 0.105041 # Table 2, Sulfadiazine Vc IIV = 33.28% -> log(0.3328^2 + 1)
    etalvp ~ 0.089172 # Table 2, Sulfadiazine Vp IIV = 30.54% -> log(0.3054^2 + 1)
    etalka ~ 0.438332 # Table 2, Sulfadiazine ka IIV = 74.17% -> log(0.7417^2 + 1)

    # Logit-normal bioavailability IIV -- Methods Eq. 5 defines CV% = sd(x)/mean(x)*100
    # for x = expit(logit(0.97) + eta). Inverting Eq. 5 numerically for CV% = 36.10%
    # gives omega = 3.538135 -> omega^2 = 12.51840.
    etalogitfdepot ~ 12.51840 # Table 2, Sulfadiazine F IIV = 36.10% (logit-normal, Eq. 5 inversion)

    # Unbound-fraction random-slope variance -- Methods Eq. 2 & Table 3:
    # CV% = 100 * sqrt(omega^2) / fu -> omega^2 = (0.50 * 0.088)^2 = 0.001936.
    etafu ~ 0.001936 # Table 3, SDZ fu IIV = 8.8% -> (0.50 * 0.088)^2

    # Residual error -- Ekstrand 2026 Table 2 (multiplicative/proportional).
    propSd <- 0.2
    label("Proportional residual error SD on total plasma concentration (fraction)") # Table 2, Sulfadiazine b = 0.2 (RSE 6.62%)
  })

  model({
    # 1. Individual parameters (Methods Eq. 3; logit-normal F; random-slope fu)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq)
    ka <- exp(lka + etalka)
    fdepot <- expit(logitfdepot + etalogitfdepot)
    fu_i <- min(max(fu + etafu, 0), 1)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment ODE system with first-order oral absorption
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Oral bioavailability (IV doses go directly into central)
    f(depot) <- fdepot

    # 5. Observations: central (mg/kg) / vc (L/kg) = mg/L = ug/mL; * 1000 -> ng/mL
    Cc <- central / vc * 1000
    Cc_unbound <- fu_i * Cc
    Cc ~ prop(propSd)
  })
}
