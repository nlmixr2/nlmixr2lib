Petkova_2021_acetylcysteine_chicken_monotherapy <- function() {
  description <- "Preclinical (chicken). One-compartment population PK model with first-order absorption and first-order elimination, parameterised in rate constants, for N-acetylcysteine given via feed (received 41-43.3 mg/kg per 12 h) to healthy and Mycoplasma gallisepticum-infected Ross broiler chickens treated with N-acetylcysteine alone (groups 1 and 3, n = 16); no covariates retained (Petkova 2021, 'Groups treated solely with NAC' fit). V is apparent (V/F) per kg body weight"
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
      notes = "Health status (healthy vs M. gallisepticum R low-challenged at 1 day of age) was tested as a covariate on this dataset and not retained: 'The LRT test did not show a significant improvement of the model when health status was added as a co-variable' (Petkova 2021 Section 2.4).",
      source_name = "health status"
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
    n_subjects = 16L,
    n_studies = 1L,
    age_range = "40 days at the start of treatment",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    disease_state = "6 healthy and 10 Mycoplasma gallisepticum R low-infected (air-sac challenge at 1 day of age) broilers",
    dose_range = "N-acetylcysteine via feed at a targeted 100 mg/kg/24 h for 5 days; feed intake recorded every 12 h and recalculated to received mean doses of 41 mg/kg/12 h (healthy) and 43.29 mg/kg/12 h (infected).",
    regions = "Bulgaria (Trakia University, Stara Zagora)",
    sampling = "Plasma NAC by LC-MS/MS (LOQ 0.30 ug/mL); individual concentrations in Supplementary Tables S2 and S4. Every healthy bird sampled at every time; 6 of 10 infected birds per time point. The population fit used the first dosing interval (0.5-9 h; Figures 2 and 4).",
    notes = "Groups 1 (healthy, NAC alone) and 3 (infected, NAC alone) of a four-group study; the same birds were used for the companion doxycycline analysis (Petkova 2022). Fit in Phoenix NLME 8.3 with FOCE-ELS; values below the LOQ were not used."
  )

  ini({
    # Petkova 2021 Table 2 ('Groups treated solely with NAC') typical values
    # and Table 3 omega variances, all as printed.
    lka <- log(0.26); label("Absorption rate constant ka (1/h)") # Table 2, tvka = 0.26 1/h
    lvc <- log(6.65); label("Apparent volume of distribution V/F per kg body weight (L/kg)") # Table 2, tvV = 6.65 L/kg
    lkel <- log(0.51); label("Elimination rate constant k (1/h)") # Table 2, tvk = 0.51 1/h

    etalka ~ 0.023 # Table 3, eta ka variance 0.023 (printed BSV 15.09 %CV)
    etalkel ~ 0.057 # Table 3, eta k variance 0.057 (printed BSV 24.15 %CV)
    etalvc ~ 0.371 # Table 3, eta V variance 0.371 (printed BSV 67.05 %CV)

    propSd <- 0.47; label("Proportional residual error (fraction)") # Table 2, stdev0 = 0.47 (multiplicative error, Eq. 4)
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
