Xu_2024_pyrazinamide <- function() {
  description <- paste(
    "One-compartment population PK model with first-order elimination and",
    "transit-compartment absorption (dose into a depot, one transit",
    "compartment, ka = ktr = 2/MTT) for oral pyrazinamide given once daily",
    "within four-drug regimens to adolescents and adults with drug-susceptible",
    "pulmonary tuberculosis (Xu 2024; TBTC Study 31 / ACTG A5349, n = 2255).",
    "Relative bioavailability falls with the weight-banded dose level (1500 mg",
    "and 2000 mg relative to 1000 mg) and is higher in women; absorption mean",
    "transit time is shorter in Asian participants and when the regimen is",
    "taken fasting (6-month control) than with food (4-month",
    "rifapentine-containing regimens). Body weight was not retained on CL/F.",
    sep = " "
  )
  reference <- paste(
    "Xu AY, Velasquez GE, Zhang N, Chang VK, Phillips PPJ, Nahid P, Dorman SE,",
    "Kurbatova EV, Whitworth WC, Sizemore E, Bryant K, Carr W, Brown NE,",
    "Engle ML, Nhung NV, Nsubuga P, Diacon A, Dooley KE, Chaisson RE,",
    "Swindells S, Savic RM.",
    "Pyrazinamide Safety, Efficacy, and Dosing for Treating Drug-Susceptible",
    "Pulmonary Tuberculosis: A Phase 3, Randomized Controlled Clinical Trial.",
    "Am J Respir Crit Care Med. 2024;210(11):1358-1369.",
    "doi:10.1164/rccm.202401-0165OC.",
    "Final full-cohort estimates from Table 2; structure from data supplement",
    "Figure E1.",
    sep = " "
  )
  vignette <- "Xu_2024_pyrazinamide"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  paper_specific_parameters <- c(
    "f_dose1500",
    "f_dose2000"
  )

  compartmentData <- list(
    depot = list(analyte = "pyrazinamide", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "pyrazinamide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pyrazinamide", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Xu 2024 Table 2 footnote: 'FEMALE = 0 or 1 for male or female'. Women have 16.3% higher relative bioavailability, F = (1 + 0.163 * SEXF) * DOSEF.",
      source_name = "FEMALE"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator, 1 = self-reported Asian, 0 = Black or mixed/multiracial.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Xu 2024 Table 2 footnote: 'RACE = 0 or 1 for Black/mixed race or",
        "Asian race'. The paper does not say how the 31 White participants",
        "(1%, Table 1) were coded; RACE_ASIAN = 0 is the natural reading for",
        "them. Asian participants have a 41.8% shorter absorption mean transit",
        "time."
      ),
      source_name = "RACE"
    ),
    FED = list(
      description = "Prandial state of the regimen, 1 = taken with food (the two 4-month rifapentine-containing regimens), 0 = taken fasting (the 6-month control regimen).",
      units = "(binary)",
      type = "binary",
      reference_category = 1,
      notes = paste(
        "The paper's covariate is the regimen-level food condition, FOOD.",
        "Rifapentine regimens were given within 1 hour after food and the",
        "control regimen without food (Methods, Study Design). The paper's",
        "parameter FOODMTT is defined as the 'mean transit time at fasting",
        "state' and reported as a 51.9% DECREASE; the Results state that",
        "'Receipt of the treatment regimen while fasting decreased pyrazinamide",
        "absorption mean transit time by 51.9%'. The fed regimens are",
        "therefore the reference (MTT = 1.31 h) and the effect is applied when",
        "FED = 0. The Table 2 footnote's coding 'FOOD = 0 or 1 for 6-month",
        "control or two 4-month regimens' would put the shorter MTT on the fed",
        "regimens, contradicting the Results text, Figure E1, the delayed Tmax",
        "of the 4-month regimens in Figure 1 and the higher fasting Cmax in",
        "Figure 3; see the vignette's Assumptions and deviations."
      ),
      source_name = "FOOD"
    ),
    DOSE = list(
      description = "Assigned once-daily pyrazinamide dose of the subject (mg).",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Use case (a) of the DOSE canonical: the per-subject assigned",
        "weight-band dose. Study 31 / A5349 gave 1000 mg (40 to < 55 kg),",
        "1500 mg (55-75 kg) or 2000 mg (> 75 kg). Relative bioavailability",
        "DOSEF was estimated for each dose level separately, 1 (1000 mg,",
        "reference), 0.80 (1500 mg) and 0.70 (2000 mg); it is not a continuous",
        "function of dose. The model selects the level by the nearest studied",
        "dose (DOSE < 1250 mg -> 1000 mg level; 1250-1749 mg -> 1500 mg level;",
        ">= 1750 mg -> 2000 mg level). Doses outside 1000-2000 mg are an",
        "extrapolation."
      ),
      source_name = "DOSE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2255L,
    n_studies = 1L,
    n_observations = 6978L,
    age_range = "13-81 years",
    age_median = "31 years",
    weight_range = "40-122 kg",
    weight_median = "53 kg",
    height_median = "167 cm",
    bmi_median = "19.0 kg/m^2",
    sex_female_pct = 29,
    race_ethnicity = c(Black = 71, Asian = 12, `Mixed/multiracial` = 16, White = 1),
    disease_state = "Drug-susceptible pulmonary tuberculosis; 8% living with HIV, 3% with a history of diabetes.",
    dose_range = paste(
      "Pyrazinamide once daily, 7 days per week for the first 8 weeks, by",
      "weight band: 1000 mg (40 to < 55 kg; 59% of participants), 1500 mg",
      "(55-75 kg; 38%) or 2000 mg (> 75 kg; 3%). Given with isoniazid,",
      "rifampicin and ethambutol fasting (6-month control) or with isoniazid,",
      "rifapentine and ethambutol or moxifloxacin after food (4-month regimens)."
    ),
    regions = "International multicentre trial; 75% of participants at sub-Saharan African sites.",
    notes = paste(
      "TBTC Study 31 / ACTG A5349 (NCT02410772), participants aged 12 years",
      "and older. Steady-state plasma samples from weeks 2-8: intensive",
      "sampling (0.5, 3, 5, 9, 12, 24 h) in a subset on 4-month regimens and",
      "sparse sampling otherwise. Demographics from Xu 2024 Table 1 (full",
      "cohort). Nine samples (0.1%) below the 0.5 mg/L LLOQ were imputed as",
      "0.25 mg/L. The model was developed on a random two-thirds analysis",
      "cohort and re-estimated on the full cohort; the full-cohort estimates",
      "(Table 2) are encoded here."
    )
  )

  ini({
    # Structural parameters -- Xu 2024 Table 2 ('Final Full Model'), the
    # full-cohort (n = 2255) re-estimation; NONMEM 7.5 FOCEI.
    lcl <- log(3.53); label("Apparent clearance CL/F (L/h)") # Table 2: CL/F = 3.53 L/h (95% CI 3.47-3.58)
    lvc <- log(33.4); label("Apparent central volume of distribution Vc/F (L)") # Table 2: Vc/F = 33.4 L (95% CI 32.9-33.9)
    lmtt <- log(1.31); label("Absorption mean transit time MTT, fed, non-Asian (h)") # Table 2: MTT = 1.31 h (95% CI 1.24-1.36)

    # Relative bioavailability of the higher weight-band doses (1000 mg = 1
    # by construction, Table 2 footnote).
    f_dose1500 <- 0.80; label("Relative bioavailability of the 1500 mg dose vs 1000 mg (fraction)") # Table 2: DOSEF (1,500 mg) = 0.80 (95% CI 0.78-0.81)
    f_dose2000 <- 0.70; label("Relative bioavailability of the 2000 mg dose vs 1000 mg (fraction)") # Table 2: DOSEF (2,000 mg) = 0.70 (95% CI 0.66-0.73)

    # Covariate effects (fractional changes, Table 2 footnote equations).
    cov_sexf_fdepot <- 0.163; label("Fractional increase in relative bioavailability in women (unitless)") # Table 2: '% Increase in FEMALEF' = 16.3 (95% CI 13.8-18.7)
    cov_race_asian_mtt <- -0.418; label("Fractional change in MTT in Asian vs Black/mixed-race participants (unitless)") # Table 2: '% Decrease in RACEMTT' = 41.8 (95% CI 28.9-49.2)
    cov_fasted_mtt <- -0.519; label("Fractional change in MTT when the regimen is taken fasting vs with food (unitless)") # Table 2: '% Decrease in FOODMTT' = 51.9 (95% CI 47.0-55.9); FOODMTT = 'mean transit time at fasting state'

    # IIV, log-normal; Table 2 reports %CV = 100 * sqrt(exp(omega^2) - 1),
    # so omega^2 = log(1 + CV^2).
    etalcl ~ 0.061096 # Table 2: IIV CL/F = 25.1 %CV; omega^2 = log(1 + 0.251^2)
    etalmtt ~ 0.651160 # Table 2: IIV MTT = 95.8 %CV; omega^2 = log(1 + 0.958^2)

    # Residual error: combined additive + proportional (supplement, Population
    # Pharmacokinetic Modeling: 'residual unexplained variability using
    # additive and proportional errors').
    addSd <- 0.47; label("Additive residual error SD (mg/L)") # Table 2: SD of additive residual error = 0.47 (95% CI 0.38-0.56)
    propSd <- 0.175; label("Proportional residual error SD (fraction)") # Table 2: '% Increase in residual error' = 17.5 (95% CI 16.3-18.6)
  })

  model({
    # Individual PK parameters. Body weight was tested and not retained on
    # CL/F (Results; data supplement Figure E3).
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)

    # Absorption: MTT = TVMTT * (1 + FOODMTT * fasting) * (1 + RACEMTT * RACE)
    # (Table 2 footnote), with the fed regimens as the reference.
    mtt <- exp(lmtt + etalmtt) * (1 + cov_fasted_mtt * (1 - FED)) * (1 + cov_race_asian_mtt * RACE_ASIAN)
    # One transit compartment between the dosing depot and central; the
    # transit and absorption rate constants are equal, ktr = ka = 2 / MTT
    # (data supplement Figure E1).
    ktr <- 2 / mtt
    kel <- cl / vc

    # Relative bioavailability, F = (1 + FEMALEF * FEMALE) * DOSEF; DOSEF is a
    # per-level estimate with the 1000 mg dose as reference.
    dosef <- 1
    if (DOSE >= 1250) {
      dosef <- f_dose1500
    }
    if (DOSE >= 1750) {
      dosef <- f_dose2000
    }
    fdepot <- (1 + cov_sexf_fdepot * SEXF) * dosef

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(central) <- ktr * transit1 - kel * central
    f(depot) <- fdepot

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
