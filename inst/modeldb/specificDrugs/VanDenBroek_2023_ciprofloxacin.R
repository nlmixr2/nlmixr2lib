VanDenBroek_2023_ciprofloxacin <- function() {
  description <- paste(
    "One-compartment population PK model for oral ciprofloxacin in",
    "hospitalized, non-critically ill febrile adults on general wards",
    "(Van Den Broek 2023, EXPO-AB study), with absorption lag time,",
    "first-order absorption and elimination, a power effect of CKD-EPI eGFR",
    "on apparent clearance, and a power effect of body temperature on apparent",
    "volume of distribution. Includes interindividual variability on CL and V",
    "and proportional residual error on untransformed total plasma",
    "concentrations.",
    sep = " "
  )
  reference <- paste(
    "Van Den Broek AK, Visser CE, Veenstra J, Van Den Berg BTJ, Prins JM,",
    "Van Hest RM. The effect of the acute phase of infection on absorption of",
    "and exposure to orally administered antibiotics in non-critically ill,",
    "hospitalized patients. J Antimicrob Chemother. 2023;78(2):389-396.",
    "doi:10.1093/jac/dkac401. PMID: 36433818. PMCID: PMC9890209.",
    "Model structure and final estimates: Supplementary Methods, Supplementary",
    "Results, and Supplementary Table 3.",
    sep = " "
  )
  vignette <- "VanDenBroek_2023_amoxicillin_ciprofloxacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  dosing <- c("depot")

  compartmentData <- list(
    depot = list(
      analyte = "ciprofloxacin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ciprofloxacin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    CRCL = list(
      description = paste(
        "Estimated glomerular filtration rate calculated with the creatinine-based",
        "CKD-EPI equation, BSA-normalized to mL/min/1.73 m^2."
      ),
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying across study visits (measured at baseline/SV1 and SV2;",
        "Supplementary Table 1). Enters apparent clearance as the power term",
        "(CRCL / 70)^0.93 (Supplementary Table 3 footnote equation). Cohort",
        "medians across all 33 included patients: baseline 63 (range 36-129),",
        "SV1 65 (31-129), SV2 74 (40-154) mL/min/1.73 m^2. Patients with",
        "eGFR < 30 mL/min were excluded."
      ),
      source_name = "eGFR (CKD-EPI)"
    ),
    BODYTEMP = list(
      description = "Subject body temperature at the study visit",
      units = "degC",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying across study visits (Supplementary Table 1). Enters",
        "apparent volume of distribution as the power term",
        "(BODYTEMP / 37)^(-6.41) (Supplementary Table 3 footnote equation).",
        "Higher body temperature is associated with lower apparent V. Cohort",
        "medians: baseline 39.0 degC (38.3-40.0), SV1 37.2 degC (35.6-40.5),",
        "SV2 36.7 degC (completers range 35.9-37.6; Table 1 and Supplementary",
        "Table 1)."
      ),
      source_name = "Temp"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened in univariate analysis (significant on CL, Vd, and Tlag,",
        "p < 0.05) but not retained in multivariate backward elimination",
        "(p < 0.01; Supplementary Results). Cohort median 67 years (range 18-88,",
        "n = 33; Supplementary Table 1)."
      )
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Screened in univariate analysis (significant on Vd and Tlag, p < 0.05)",
        "but not retained in multivariate analysis (p < 0.01; Supplementary",
        "Results). Cohort median 79.9 kg (range 45-130, n = 33; Supplementary",
        "Table 1)."
      )
    ),
    CREAT = list(
      description = "Plasma creatinine",
      units = "umol/L",
      type = "continuous",
      notes = paste(
        "Screened in univariate analysis (significant on CL, p < 0.05) but not",
        "retained independently of CKD-EPI eGFR (Supplementary Results).",
        "Cohort medians: baseline 90 (42-166), SV1 86 (42-191), SV2 75",
        "(41-143) umol/L (Supplementary Table 1)."
      )
    ),
    BODYTEMP_FEBRILE = list(
      description = "Presence of fever within 24 h of the study visit (temperature >= 38.3 degC)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in univariate analysis (significant on CL and Vd, p < 0.05)",
        "but not retained in multivariate analysis once continuous body",
        "temperature and eGFR were included (Supplementary Results)."
      )
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in univariate analysis (significant on Tlag, p < 0.05) but",
        "not retained in multivariate analysis (Supplementary Results). 17 of",
        "33 included patients (51.5%) were female (Supplementary Table 1)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 33L,
    n_studies = 1L,
    age_range = "18-88 years",
    age_median = "67 years",
    weight_range = "45-130 kg",
    weight_median = "79.9 kg",
    sex_female_pct = 51.5,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Hospitalized, non-critically ill febrile adults on general wards",
      "receiving IV antibiotics (other than ciprofloxacin) for presumed",
      "urinary tract (n = 19), intra-abdominal (n = 10), bone/joint (n = 3),",
      "or respiratory tract (n = 1) infections at admission (Supplementary",
      "Table 1). Excluded eGFR < 30 mL/min, liver cirrhosis/failure,",
      "neutropenia (<1000/uL), pregnancy, and GI absorption pathology."
    ),
    dose_range = paste(
      "Single oral dose of 500 mg ciprofloxacin at SV1 (febrile phase, <24 h",
      "of IV therapy) and SV2 (afebrile phase, afebrile >= 24 h); median",
      "67.1 h (range 33.8-427.4 h) between visits among the 29 completers."
    ),
    regions = "The Netherlands (three acute-care hospitals in Amsterdam: OLVG West, Amsterdam UMC VUmc, Amsterdam UMC AMC).",
    notes = paste(
      "EXPO-AB prospective multicentre intervention study (NTR NL7782, Aug",
      "2019 to Dec 2021). 33 patients contributed 219 total plasma",
      "ciprofloxacin samples (115 at SV1, 104 at SV2; 29 completed both",
      "visits; up to 4 samples per visit: 3 within 0-4 h and 1 around 8 h).",
      "LC-MS/MS assay (<2% BLQ imputed as LLOQ/2). Total and unbound",
      "concentrations correlated linearly (r = 0.99). Fitted to untransformed",
      "total concentrations in NONMEM 7.3 (Table 1, Supplementary Tables 1",
      "and 3)."
    )
  )

  ini({
    # Structural parameters (Supplementary Table 3, final model).
    # Oral dosing; V and CL are apparent (V/F, CL/F). Note that Supplementary
    # Table 3 prints 'Ka (mg/h)' as a typographical error for the first-order
    # absorption rate constant (1/h).
    lka <- log(2.89)
    label("First-order oral absorption rate constant, Ka (1/h)") # Supp Table 3, row 'Ka (mg/h)' final = 2.89 (RSE 23.2%; unit typo in source table for 1/h)
    ltlag <- log(0.39)
    label("Oral absorption lag time, Tlag (h)") # Supp Table 3, row 'Tlag (h)' final = 0.39 (RSE 1.6%)
    lvc <- log(245)
    label("Apparent central volume of distribution at body temperature 37 degC, V/F (L)") # Supp Table 3, row 'V (L)' final = 245 (RSE 7.4%)
    lcl <- log(36.0)
    label("Apparent clearance at CKD-EPI eGFR 70 mL/min/1.73 m^2, CL/F (L/h)") # Supp Table 3, row 'CL (L/h)' final = 36.0 (RSE 7.8%)

    # Covariate effects (Supplementary Table 3 & footnote equations).
    cov_crcl_cl <- 0.93
    label("Power exponent of CKD-EPI eGFR (normalized to 70 mL/min/1.73 m^2) on CL (unitless)") # Supp Table 3, row 'eGFR (CKD-EPI) (ml/min/1.73m2) on CL' final = 0.93 (RSE 24.1%)
    cov_bodytemp_vc <- -6.41
    label("Power exponent of body temperature (normalized to 37 degC) on V (unitless)") # Supp Table 3, row 'Temp on V' final = -6.41 (RSE 40.9%)

    # Interindividual variability (Supplementary Table 3 footnote & table).
    # Footnote prints variances 0.15 for CL (table CV 39.6%, log(0.396^2+1)=0.1457)
    # and 0.076 for V (table CV 28.1%, log(0.281^2+1)=0.0760).
    etalcl ~ 0.15 # Supp Table 3 footnote 'variance 0.15'; table row 'CL' final = 39.6% CV (RSE 14.2%)
    etalvc ~ 0.076 # Supp Table 3 footnote 'variance 0.076'; table row 'V' final = 28.1% CV (RSE 19%)

    # Residual variability (Supplementary Table 3).
    propSd <- 0.37
    label("Proportional residual error SD (fraction)") # Supp Table 3, row 'Proportional error (%)' final = 37% (RSE 9.7%)
  })

  model({
    # 1. Individual PK parameters (Supplementary Table 3 footnote equations)
    ka <- exp(lka)
    tlag <- exp(ltlag)
    vc <- exp(lvc + etalvc) * (BODYTEMP / 37)^cov_bodytemp_vc
    cl <- exp(lcl + etalcl) * (CRCL / 70)^cov_crcl_cl

    # 2. Micro-constants
    kel <- cl / vc

    # 3. ODE system (1-compartment with first-order oral absorption)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 4. Absorption lag time
    alag(depot) <- tlag

    # 5. Observation and proportional residual error (mg / L = mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
