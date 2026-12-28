Petkova_2021_acetylcysteine_chicken_pooled <- function() {
  description <- "Preclinical (chicken). One-compartment population PK model with first-order absorption and first-order elimination, parameterised in rate constants, for N-acetylcysteine given via feed (received 41-47.5 mg/kg per 12 h) to healthy and Mycoplasma gallisepticum-infected Ross broiler chickens with or without doxycycline in drinking water (all four groups pooled, n = 32); no covariates retained (Petkova 2021, 'All four groups' fit). V is apparent (V/F) per kg body weight. The printed eta-ka variance (0.593) and its printed BSV (60.66 %CV) disagree; the variance is used"
  reference <- "Petkova T, Milanova A. Absorption of N-acetylcysteine in Healthy and Mycoplasma gallisepticum-Infected Chickens. Vet Sci. 2021;8(11):244. doi:10.3390/vetsci8110244"
  vignette <- "Petkova_2021_acetylcysteine_chicken"
  # The dose is in mg/kg, the compartment amounts are mg/kg and V/F is L/kg,
  # so central / vc is mg/L = ug/mL with no unit conversion.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(analyte = "N-acetylcysteine", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "N-acetylcysteine", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    DIS_INFECT_ACTIVE = list(
      description = "Experimental Mycoplasma gallisepticum infection (1 = infected, 0 = healthy)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Health status (healthy vs M. gallisepticum R low-challenged at 1 day of age) was tested as a covariate and not retained: 'the co-variables had no effect on the improvement of the model when data from all four groups were modeled' (Petkova 2021 Section 2.4).",
      source_name = "health status"
    ),
    CONMED_DOXYCYCLINE = list(
      description = "Doxycycline hyclate co-administration via drinking water at 20 mg/kg/24 h (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Drug administration (NAC alone or in combination with doxycycline) was tested as a covariate and not retained (Petkova 2021 Section 2.4 and Discussion).",
      source_name = "administration of drugs"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a covariate and not retained (Petkova 2021 Section 2.4). The dose is in mg/kg and V/F is in L/kg, so whole-bird V/F is proportional to body weight.",
      source_name = "body weight"
    )
  )

  population <- list(
    species = "chicken (Ross broiler)",
    n_subjects = 32L,
    n_studies = 1L,
    age_range = "40 days at the start of treatment",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    disease_state = "12 healthy and 20 Mycoplasma gallisepticum R low-infected (air-sac challenge at 1 day of age) broilers",
    dose_range = "N-acetylcysteine via feed at a targeted 100 mg/kg/24 h for 5 days; received mean doses 41, 47.5, 43.29 and 43.30 mg/kg/12 h in groups 1-4. Groups 2 and 4 also received doxycycline hyclate 20 mg/kg/24 h via drinking water.",
    regions = "Bulgaria (Trakia University, Stara Zagora)",
    sampling = "Plasma NAC by LC-MS/MS (LOQ 0.30 ug/mL); individual concentrations in Supplementary Tables S2-S5. Every healthy bird sampled at every time; 6 of 10 infected birds per time point. The population fit used the first dosing interval (0.5-9 h; Figures 3 and 4).",
    notes = "Four groups: healthy NAC (n = 6), healthy NAC + doxycycline (n = 6), infected NAC (n = 10), infected NAC + doxycycline (n = 10). The same birds were used for the companion doxycycline analysis (Petkova 2022). Fit in Phoenix NLME 8.3 with FOCE-ELS; values below the LOQ were not used. Shrinkage 0.25-0.36 (Table 3)."
  )

  ini({
    # Petkova 2021 Table 2 ('All four groups') typical values and Table 3
    # omega variances, all as printed.
    lka <- log(0.142); label("Absorption rate constant ka (1/h)") # Table 2, tvka = 0.142 1/h
    lvc <- log(1.75); label("Apparent volume of distribution V/F per kg body weight (L/kg)") # Table 2, tvV = 1.75 L/kg
    lkel <- log(1.219); label("Elimination rate constant k (1/h)") # Table 2, tvk = 1.219 1/h

    # Table 3 eta ka variance 0.593 (SE 0.177); the printed BSV 60.66 %CV does
    # not follow from it by Eq. 2 (0.593 gives 90.0 %CV; 60.66 %CV implies
    # 0.314), while the other five rows of Table 3 round-trip. The estimated
    # variance is used.
    etalka ~ 0.593 # Table 3, eta ka variance 0.593 (printed BSV 60.66 %CV)
    etalkel ~ 0.576 # Table 3, eta k variance 0.576 (printed BSV 88.21 %CV)
    etalvc ~ 1.14 # Table 3, eta V variance 1.14 (printed BSV 145.78 %CV)

    propSd <- 0.349; label("Proportional residual error (fraction)") # Table 2, stdev0 = 0.349 (multiplicative error, Eq. 4)
  })
  model({
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    kel <- exp(lkel + etalkel)

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    # Phoenix multiplicative error, Eq. 4: C = f * (1 + eps), eps ~ N(0, stdev0^2)
    Cc ~ prop(propSd)
  })
}
