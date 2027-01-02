Ekstrand_2026_trimethoprim_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). One-compartment population PK model for",
    "intravenous and oral trimethoprim (administered alone orally or",
    "co-administered with sulfadiazine or sulfamethoxazole in a 1:5 ratio)",
    "in healthy Beagle dogs (Ekstrand 2026). First-order absorption with",
    "a single common ka across formulations, logit-normal oral",
    "bioavailability, linear elimination, and proportional residual error.",
    "Doses are entered per kilogram of body weight (mg/kg), clearance is in",
    "L/h/kg, volume is in L/kg, and plasma concentrations are output in",
    "ng/mL (total Cc and unbound Cu via the paper's linear mixed-effects",
    "free fraction fu = 0.43). The companion sulfadiazine and",
    "sulfamethoxazole models from the same study are separate files; see",
    "modellib('Ekstrand_2026_sulfadiazine_dog') and",
    "modellib('Ekstrand_2026_sulfamethoxazole_dog').",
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
      analyte = "trimethoprim",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "trimethoprim",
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
        "(mg/kg; clearance in L/h/kg, volume in L/kg) and not retained in",
        "the final model (Results: 'No covariates were included in the final",
        "model'). Full TMP cohort range 10.0-19.0 kg, median 13.65 kg",
        "(Table 1).",
        sep = " "
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Evaluated as a candidate covariate (Methods, 'Pharmacokinetic",
        "analyses') and not retained in the final model. Full TMP cohort",
        "range 3-11 years, median 6 years (Table 1).",
        sep = " "
      )
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Evaluated as a candidate covariate (Methods, 'Pharmacokinetic",
        "analyses') and not retained in the final model. 15 of 18 dogs",
        "(83.3%) across the TMP arms were female (Table 1).",
        sep = " "
      )
    )
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 18L,
    n_studies = 1L,
    age_range = "3-11 years",
    age_median = "6 years",
    weight_range = "10.0-19.0 kg",
    weight_median = "13.65 kg",
    sex_female_pct = 83.3,
    disease_state = "healthy teaching and research Beagle dogs",
    dose_range = paste(
      "Three treatment groups across 18 dogs (>= 3-week washout): TMP/SMX",
      "IV 2 mg/kg (actual 1.8-2.0 mg/kg, 22-30 mg) and PO 10 mg/kg (actual",
      "8.8-11.2 mg/kg, 120-160 mg; n = 8); TMP/SDZ IV 3 mg/kg (actual",
      "2.5-3.2 mg/kg, 28-52 mg) and PO 4 mg/kg (actual 3.6-4.8 mg/kg,",
      "48-68 mg; n = 8); and TMP alone (Idotrim 160 mg tablets) PO 3 mg/kg",
      "(actual 2.8-3.6 mg/kg, 32-40 mg; n = 8, including 6 dogs from the",
      "TMP/SDZ group and 2 additional dogs; Table 1).",
      sep = " "
    ),
    regions = "Sweden (Swedish University of Agricultural Sciences, Uppsala)",
    notes = paste(
      "Demographics from Ekstrand 2026 Table 1 (18 unique dogs ID 1-18:",
      "15 female, 3 male). Plasma samples collected at 0, 5, 15, 30 min",
      "and 1, 2, 4, 6, 8, 12, 24, 48, 72 h after IV and at 0, 15, 30, 45",
      "min and 1, 2, 4, 6, 8, 24, 48, 72 h after PO administration;",
      "quantified by UPLC-MS/MS (calibration 4-4,000 ng/mL, LLOQ 4 ng/mL;",
      "Tables S1-S2). Fit in Monolix 2024R1 by SAEM with interval-censored",
      "BLQ and 500-replicate bootstrap. Unbound fraction fu determined by",
      "ultrafiltration in 8 dogs (4 per TMPS combination, 12 IV",
      "samples/dog) and fit by linear mixed-effects regression in R lme4",
      "(Table 3).",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters -- Ekstrand 2026 Table 2 (Trimethoprim block).
    # Doses are per kg body weight (mg/kg), so CL is in L/h/kg and Vc is in L/kg.
    lcl <- log(0.43)
    label("Clearance per kg body weight (L/h/kg)") # Table 2 & Results, Trimethoprim Cl = 0.43 L/h/kg (RSE 9.78%; Abstract prints 0.44, matching bootstrap median)
    lvc <- log(2.62)
    label("Central volume of distribution per kg body weight (L/kg)") # Table 2 & Results, Trimethoprim V = 2.62 L/kg (RSE 6.38%; Abstract prints 2.67)
    lka <- log(3.69)
    label("First-order oral absorption rate constant, common across formulations (1/h)") # Table 2 & Results, Trimethoprim ka = 3.69 1/h (RSE 25.9%)
    logitfdepot <- log(0.94 / (1 - 0.94))
    label("Logit oral bioavailability (fraction)") # Table 2, Trimethoprim F = 0.94 (RSE 8.20%; Results prose prints 97%); logit-normal per Methods

    # Plasma protein binding -- Ekstrand 2026 Table 3 & Methods Eq. 1-2
    # (linear mixed-effects model constrained through the origin, R lme4).
    fu <- 0.43
    label("Population mean unbound fraction in plasma (fraction)") # Table 3, TMP fu = 0.43 (95% CI 0.40-0.46)

    # Inter-individual variability -- Ekstrand 2026 Table 2.
    # Log-normal parameters: omega^2 = log((IIV%/100)^2 + 1) per Methods Eq. 4.
    etalcl ~ 0.149940 # Table 2, Trimethoprim Cl IIV = 40.22% -> log(0.4022^2 + 1)
    etalvc ~ 0.050202 # Table 2, Trimethoprim V IIV = 22.69% -> log(0.2269^2 + 1)
    etalka ~ 0.877819 # Table 2, Trimethoprim ka IIV = 118.56% -> log(1.1856^2 + 1)

    # Logit-normal bioavailability IIV -- Methods Eq. 5 defines CV% = sd(x)/mean(x)*100
    # for x = expit(logit(0.94) + eta). Inverting Eq. 5 numerically for CV% = 24.32%
    # gives omega = 2.032534 -> omega^2 = 4.131196.
    etalogitfdepot ~ 4.131196 # Table 2, Trimethoprim F IIV = 24.32% (logit-normal, Eq. 5 inversion)

    # Unbound-fraction random-slope variance -- Methods Eq. 2 & Table 3:
    # CV% = 100 * sqrt(omega^2) / fu -> omega^2 = (0.43 * 0.073)^2 = 0.00098533.
    etafu ~ 0.00098533 # Table 3, TMP fu IIV = 7.3% -> (0.43 * 0.073)^2

    # Residual error -- Ekstrand 2026 Table 2 (multiplicative/proportional).
    propSd <- 0.41
    label("Proportional residual error SD on total plasma concentration (fraction)") # Table 2, Trimethoprim b = 0.41 (RSE 4.15%)
  })

  model({
    # 1. Individual parameters (Methods Eq. 3; logit-normal F; random-slope fu)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka)
    fdepot <- expit(logitfdepot + etalogitfdepot)
    fu_i <- min(max(fu + etafu, 0), 1)

    # 2. Elimination rate constant
    kel <- cl / vc

    # 3. One-compartment ODE system with first-order oral absorption
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 4. Oral bioavailability (IV doses go directly into central)
    f(depot) <- fdepot

    # 5. Observations: central (mg/kg) / vc (L/kg) = mg/L = ug/mL; * 1000 -> ng/mL
    Cc <- central / vc * 1000
    Cc_unbound <- fu_i * Cc
    Cc ~ prop(propSd)
  })
}
