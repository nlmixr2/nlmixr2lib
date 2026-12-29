Ekstrand_2026_sulfamethoxazole_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Two-compartment population PK model for",
    "intravenous and oral sulfamethoxazole (co-administered with",
    "trimethoprim in a 1:5 trimethoprim:sulfamethoxazole ratio) in healthy",
    "Beagle dogs (Ekstrand 2026). First-order absorption with logit-scale",
    "oral bioavailability, linear disposition (with intercompartmental",
    "clearance Q held constant at 0.14 L/h/kg), and proportional residual",
    "error. Doses are entered per kilogram of body weight (mg/kg),",
    "clearances are in L/h/kg, volumes are in L/kg, and plasma",
    "concentrations are output in ng/mL (total Cc and unbound Cu via the",
    "paper's linear mixed-effects free fraction fu = 0.33). The companion",
    "sulfadiazine and trimethoprim models from the same study are separate",
    "files; see modellib('Ekstrand_2026_sulfadiazine_dog') and",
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
      analyte = "sulfamethoxazole",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "sulfamethoxazole",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "sulfamethoxazole",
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
        "model'). SMX cohort range 11.4-15.0 kg, median 13.65 kg (Table 1).",
        sep = " "
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Evaluated as a candidate covariate (Methods, 'Pharmacokinetic",
        "analyses') and not retained in the final model. SMX cohort range",
        "3-6 years, median 6 years (Table 1).",
        sep = " "
      )
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Evaluated as a candidate covariate (Methods, 'Pharmacokinetic",
        "analyses') and not retained in the final model. All 8 dogs (100%)",
        "in the TMP/SMX cohort were female (Table 1).",
        sep = " "
      )
    )
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "3-6 years",
    age_median = "6 years",
    weight_range = "11.4-15.0 kg",
    weight_median = "13.65 kg",
    sex_female_pct = 100,
    disease_state = "healthy teaching and research Beagle dogs",
    dose_range = paste(
      "Randomized IV/PO crossover with >= 3-week washout: Eusaprim",
      "(16 mg/mL TMP + 80 mg/mL SMX) IV at nominal 10 mg/kg SMX (+ 2 mg/kg",
      "TMP; actual 8.8-10.0 mg/kg, 112-152 mg) and Bactrim (80 mg TMP +",
      "400 mg SMX tablets) PO at nominal 50 mg/kg SMX (+ 10 mg/kg TMP;",
      "actual 43.8-55.9 mg/kg, 600-800 mg; Table 1).",
      sep = " "
    ),
    regions = "Sweden (Swedish University of Agricultural Sciences, Uppsala)",
    notes = paste(
      "Demographics from Ekstrand 2026 Table 1 (dogs ID 1-8: 8 female,",
      "0 male). Plasma samples collected at 0, 5, 15, 30 min and 1, 2, 4,",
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
    # Structural PK parameters -- Ekstrand 2026 Table 2 (sulfamethoxazole block).
    # Doses are per kg body weight (mg/kg), so CL and Q are in L/h/kg and
    # Vc and Vp are in L/kg.
    lcl <- log(0.026)
    label("Clearance per kg body weight (L/h/kg)") # Table 2, sulfamethoxazole Cl = 0.026 L/h/kg (RSE 4.58%)
    lvc <- log(0.37)
    label("Central volume of distribution per kg body weight (L/kg)") # Table 2, sulfamethoxazole Vc = 0.37 L/kg (RSE 6.02%)
    lvp <- log(0.09)
    label("Peripheral volume of distribution per kg body weight (L/kg)") # Table 2, sulfamethoxazole Vp = 0.09 L/kg (RSE 30.0%)
    lq <- fixed(log(0.14))
    label("Intercompartmental clearance per kg body weight, from preliminary IV/PO analysis (L/h/kg)") # Table 2 & Results: SMX Q held at 0.14 L/h/kg to improve model stability (no RSE/bootstrap)
    lka <- log(1.2)
    label("First-order oral absorption rate constant (1/h)") # Table 2, sulfamethoxazole ka = 1.2 1/h (RSE 28.2%; Results prose prints 1.13 1/h)
    logitfdepot <- log(0.91 / (1 - 0.91))
    label("Logit oral bioavailability (fraction)") # Table 2, sulfamethoxazole F = 0.91 (RSE 3.73%); logit-scale per Methods

    # Plasma protein binding -- Ekstrand 2026 Table 3 & Methods Eq. 1-2
    # (linear mixed-effects model constrained through the origin, R lme4).
    fu <- 0.33
    label("Population mean unbound fraction in plasma (fraction)") # Table 3, SMX fu = 0.33 (95% CI 0.30-0.37)

    # Inter-individual variability -- Ekstrand 2026 Table 2.
    # Log-normal parameters: omega^2 = log((IIV%/100)^2 + 1) per Methods Eq. 4.
    # No IIV estimated on Vc, Vp, Q, or F (shrinkage > 51% or poor precision; Results).
    etalcl ~ 0.011511 # Table 2, sulfamethoxazole Cl IIV = 10.76% -> log(0.1076^2 + 1)
    etalka ~ 0.435080 # Table 2, sulfamethoxazole ka IIV = 73.83% -> log(0.7383^2 + 1)

    # Unbound-fraction random-slope variance -- Methods Eq. 2 & Table 3:
    # CV% = 100 * sqrt(omega^2) / fu -> omega^2 = (0.33 * 0.071)^2 = 0.00054896.
    etafu ~ 0.00054896 # Table 3, SMX fu IIV = 7.1% -> (0.33 * 0.071)^2

    # Residual error -- Ekstrand 2026 Table 2 (multiplicative/proportional).
    propSd <- 0.24
    label("Proportional residual error SD on total plasma concentration (fraction)") # Table 2, sulfamethoxazole b = 0.24 (RSE 5.50%)
  })

  model({
    # 1. Individual parameters (Methods Eq. 3; logit-scale F; random-slope fu)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    ka <- exp(lka + etalka)
    fdepot <- expit(logitfdepot)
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
