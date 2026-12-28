Brooks_2024_linezolid <- function() {
  description <- paste(
    "One-compartment oral population PK model for linezolid in children and",
    "adolescents with rifampicin-resistant or multidrug-resistant tuberculosis",
    "(RR/MDR-TB), validating and refining the Garcia-Prats 2019 pediatric model",
    "with allometric weight scaling on CL/F and V/F, elimination-anchored",
    "first-order absorption (ka = (kel + ka_excess) * exp(etalka)), correlated",
    "IIV on CL/F and V/F, IIV on Ka, and combined proportional-plus-additive",
    "residual error. Companion ordinal anemia model:",
    "modellib('Brooks_2024_linezolid_anemia').",
    sep = " "
  )

  reference <- paste(
    "Brooks JT, Solans BP, Beranger A, Schaaf HS, van der Laan L, Sharma S,",
    "Furin J, Draper HR, Hesseling AC, Garcia-Prats AJ, Savic RM.",
    "Linezolid Pharmacokinetic-Anemia Modeling in Children With",
    "Rifampicin-Resistant Tuberculosis.",
    "Clin Infect Dis. 2024;79(6):1495-1502.",
    "doi:10.1093/cid/ciae497. PMID:39422476. PMCID:PMC11650862.",
    sep = " "
  )

  vignette <- "Brooks_2024_linezolid_anemia"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling to a 70 kg reference individual: (WT/70)^0.75 on CL/F and (WT/70)^1 on V/F.",
      source_name = "WT"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "linezolid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "linezolid",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 72L,
    n_studies = 2L,
    n_observations = 329L,
    age_range = "0.3-16.3 years (MDRPK1/MDRPK2 cohort, n = 84; new PK subset n = 24: 0.6-12.1 years)",
    age_median = "4.3 years (MDRPK1/MDRPK2 cohort; new PK subset 4.5 years)",
    weight_range = "6.3-57.6 kg (MDRPK1/MDRPK2 cohort; new PK subset 6.3-52.5 kg)",
    weight_median = "13.0 kg (MDRPK1/MDRPK2 cohort and new PK subset)",
    sex_female_pct = 52.4,
    disease_state = "Rifampicin-resistant or multidrug-resistant tuberculosis (RR/MDR-TB) in children and adolescents",
    dose_range = "3.4-33.3 mg/kg (median 13.3 mg/kg; single dose or once-daily oral whole/crushed tablet, capsule, or suspension; new PK subset 50-600 mg, median 300 mg)",
    regions = "South Africa (Cape Town)",
    notes = "Demographics from Brooks 2024 Table 1 (MDRPK1 and MDRPK2 column, n = 84 total, n = 72 with PK samples: 48 original + 24 new; 329 total samples, 46 [14%] BLQ < 0.100 ug/mL excluded; 2 [2.4%] HIV-positive) and Supplemental Table 1 (new PK subset n = 24, 63 samples, 3 BLQ and 1 outlier excluded). Companion ordinal anemia model (n = 112): modellib('Brooks_2024_linezolid_anemia')."
  )

  ini({
    # Structural PK parameters (70 kg reference individual)
    lcl <- log(4.78)
    label("Apparent oral clearance for a 70 kg reference individual (L/h)") # Brooks 2024 Table 2 Expanded PK Data 'CL/F' = 4.78 (RSE 9.6%); unit 'L/h/kg' in Table 2 is a slip corrected to L/h per Supplement NONMEM code
    lvc <- log(58.1)
    label("Apparent central volume of distribution for a 70 kg reference individual (L)") # Brooks 2024 Table 2 Expanded PK Data 'V/F' = 58.1 (RSE 5.2%)
    lka_excess <- log(0.982)
    label("Excess first-order absorption rate constant above kel (1/h)") # Brooks 2024 Table 2 Expanded PK Data 'Ka' = 0.982 (RSE 9.7%); Supplement NONMEM 'TVKA = K20 + THETA(3)'
    lfdepot <- fixed(log(1))
    label("Oral bioavailability structural anchor (fraction)") # Brooks 2024 Supplement NONMEM 'TVF1 = 1; F1 = TVF1'

    # Allometric weight scaling exponents
    cov_wt_cl <- fixed(0.75)
    label("Allometric weight exponent on apparent clearance (unitless)") # Brooks 2024 Supplement NONMEM 'ALLOCL = (WT/70)**0.75'
    cov_wt_vc <- fixed(1)
    label("Allometric weight exponent on apparent central volume (unitless)") # Brooks 2024 Supplement NONMEM 'ALLOWT = (WT/70)' (applied as ALLOV on V)

    # Between-subject variability on CV^2 scale matching Supplement $OMEGA (0.794^2 = 0.630436)
    etalcl + etalvc ~ c(0.552^2, 0.10 * 0.552 * 0.189, 0.189^2) # Brooks 2024 Table 2 Expanded PK Data 'BSVCL/F' = 55.2% (RSE 32.1%, shrinkage 14.5%), 'Correlation CL-V' = 10%, 'BSVV/F' = 18.9% (RSE 38.1%, shrinkage 20.2%)
    etalka ~ 0.794^2 # Brooks 2024 Table 2 Expanded PK Data 'BSVKa' = 79.4% (RSE 23.3%, shrinkage 34.6%), matching Supplement '$OMEGA 0.630436'

    # Combined proportional and additive residual error
    propSd <- 0.207
    label("Proportional residual error (fraction)") # Brooks 2024 Table 2 Expanded PK Data 'Proportional error' = 20.7% (RSE 31.4%)
    addSd <- 1.83
    label("Additive residual error (mg/L)") # Brooks 2024 Table 2 Expanded PK Data 'Additive error' = 1.83 mg/L (RSE 14.8%)
  })

  model({
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    kel <- cl / vc
    ka_excess <- exp(lka_excess)
    ka <- (kel + ka_excess) * exp(etalka)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- exp(lfdepot)

    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
