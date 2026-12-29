VanDenBroek_2023_amoxicillin <- function() {
  description <- paste(
    "One-compartment population PK model for oral amoxicillin in hospitalized,",
    "non-critically ill febrile adults on general wards (Van Den Broek 2023,",
    "EXPO-AB study), with absorption lag time, saturable Michaelis-Menten",
    "absorption (Km fixed from de Velde et al.), first-order elimination, and a",
    "power effect of CKD-EPI eGFR on apparent clearance. Includes",
    "interindividual variability on CL, interoccasion variability across the",
    "febrile (SV1) and afebrile (SV2) study visits on Vmax, and log-normal",
    "residual error (additive on natural-log-transformed total plasma",
    "concentrations).",
    sep = " "
  )
  reference <- paste(
    "Van Den Broek AK, Visser CE, Veenstra J, Van Den Berg BTJ, Prins JM,",
    "Van Hest RM. The effect of the acute phase of infection on absorption of",
    "and exposure to orally administered antibiotics in non-critically ill,",
    "hospitalized patients. J Antimicrob Chemother. 2023;78(2):389-396.",
    "doi:10.1093/jac/dkac401. PMID: 36433818. PMCID: PMC9890209.",
    "Model structure and final estimates: Supplementary Methods, Supplementary",
    "Results, and Supplementary Table 2.",
    sep = " "
  )
  vignette <- "VanDenBroek_2023_amoxicillin_ciprofloxacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  dosing <- c("depot")

  compartmentData <- list(
    depot = list(
      analyte = "amoxicillin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "amoxicillin",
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
        "(CRCL / 72)^1.28 (Supplementary Table 2 footnote equation; 72",
        "mL/min/1.73 m^2 is the baseline cohort median across all 19 included",
        "patients, range 31-131 at baseline/SV1 and 32-139 at SV2). Patients",
        "with eGFR < 30 mL/min were excluded."
      ),
      source_name = "eGFR (CKD-EPI)"
    ),
    OCC = list(
      description = paste(
        "Integer-valued occasion indicator identifying the study visit",
        "(1 = SV1 febrile phase, 2 = SV2 afebrile phase) for interoccasion",
        "variability on Vmax."
      ),
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Supplementary Methods: 'Occasion in this respect was defined as a",
        "study visit.' Supplementary Table 2 footnote reports two occasions",
        "(shrinkage 0.1% for occasion 1 and 29% for occasion 2) sharing one",
        "IOV variance (1.11, 143% CV). Occasion 2 variance is fixed equal to",
        "occasion 1 (NONMEM $OMEGA BLOCK(1) SAME). Records with OCC outside",
        "1..2 carry no IOV."
      ),
      source_name = "occasion (study visit)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened in univariate analysis (statistically significant on CL,",
        "p < 0.05) but not retained in multivariate backward elimination",
        "(p < 0.01; Supplementary Results). Cohort median 68 years (range 21-88,",
        "n = 19; Supplementary Table 1)."
      )
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Screened in covariate analysis (Supplementary Methods) but not",
        "retained in the final model. Cohort median 77.9 kg (range 51.5-121,",
        "n = 19; Supplementary Table 1)."
      )
    ),
    BODYTEMP = list(
      description = "Body temperature",
      units = "degC",
      type = "continuous",
      notes = paste(
        "Screened in univariate analysis (statistically significant on Vmax,",
        "p < 0.05) but not retained in multivariate analysis (p < 0.01;",
        "Supplementary Results). Cohort medians: baseline 38.9 degC (38.3-40.5),",
        "SV1 37.2 degC (36.1-38.6), SV2 36.7 degC (36-37.8) (Supplementary Table 1)."
      )
    ),
    BODYTEMP_FEBRILE = list(
      description = "Presence of fever within 24 h of the study visit (temperature >= 38.3 degC)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened as a binary covariate (fever within 24 h of study visit;",
        "study visit phase was also tested as a categorical covariate) and not",
        "retained in the final model (Supplementary Methods; Main Discussion)."
      )
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in covariate analysis (Supplementary Methods) but not",
        "retained. 4 of 19 included patients (21.1%) were female (Supplementary",
        "Table 1)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 19L,
    n_studies = 1L,
    age_range = "21-88 years",
    age_median = "68 years",
    weight_range = "51.5-121 kg",
    weight_median = "77.9 kg",
    sex_female_pct = 21.1,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Hospitalized, non-critically ill febrile adults on general wards",
      "receiving IV antibiotics (other than amoxicillin) for presumed",
      "respiratory tract (n = 15) or urinary tract (n = 4) infections at",
      "admission (Supplementary Table 1). Excluded eGFR < 30 mL/min, liver",
      "cirrhosis/failure, neutropenia (<1000/uL), pregnancy, and GI absorption",
      "pathology."
    ),
    dose_range = paste(
      "Single oral dose of 750 mg amoxicillin at SV1 (febrile phase, <24 h of",
      "IV therapy) and SV2 (afebrile phase, afebrile >= 24 h); median 47.3 h",
      "(range 43.7-185.7 h) between visits among the 15 completers."
    ),
    regions = "The Netherlands (three acute-care hospitals in Amsterdam: OLVG West, Amsterdam UMC VUmc, Amsterdam UMC AMC).",
    notes = paste(
      "EXPO-AB prospective multicentre intervention study (NTR NL7782, Aug",
      "2019 to Dec 2021). 19 patients contributed 121 total plasma amoxicillin",
      "samples (67 at SV1, 54 at SV2; 15 completed both visits; up to 4",
      "samples per visit: 3 within 0-4 h and 1 around 6 h). LC-MS/MS assay,",
      "LLOQ 0.5 mg/L, ULOQ 40 mg/L (<2% BLQ imputed as LLOQ/2). Total and",
      "unbound concentrations correlated linearly (r = 0.99). Fitted to",
      "natural-log-transformed total concentrations in NONMEM 7.3 (Table 1,",
      "Supplementary Tables 1-2)."
    )
  )

  ini({
    # Structural parameters (Supplementary Table 2, final model).
    # Oral dosing; V and CL are apparent (V/F, CL/F), and Vmax / Km are in
    # depot-amount units (mg/h and mg).
    lvmax <- log(963)
    label("Maximum saturable oral absorption rate, Vmax (mg/h)") # Supp Table 2, row 'Vmax (mg/h)' final = 963 (RSE 13.2%)
    lkm <- fixed(log(286))
    label("Depot amount at half-maximal absorption rate, Km, from de Velde et al. (mg)") # Supp Table 2, row 'Km (mg)' = 286 fixed (Supp Results, ref 1)
    ltlag <- log(0.92)
    label("Oral absorption lag time, Tlag (h)") # Supp Table 2, row 'Tlag (h)' final = 0.92 (RSE 5.5%)
    lvc <- log(53.8)
    label("Apparent central volume of distribution, V/F (L)") # Supp Table 2, row 'V (L)' final = 53.8 (RSE 11.2%)
    lcl <- log(15.0)
    label("Apparent clearance at CKD-EPI eGFR 72 mL/min/1.73 m^2, CL/F (L/h)") # Supp Table 2, row 'CL (L/h)' final = 15.0 (RSE 11.7%)

    # Covariate effect (Supplementary Table 2 & footnote equation).
    cov_crcl_cl <- 1.28
    label("Power exponent of CKD-EPI eGFR (normalized to 72 mL/min/1.73 m^2) on CL (unitless)") # Supp Table 2, row 'eGFR (CKD-EPI) (ml/min/1.73m2) on CL' final = 1.28 (RSE 33.9%)

    # Interindividual variability (Supplementary Table 2 footnote & table).
    # Footnote prints variance 0.071; sqrt(exp(0.071) - 1) = 27.1% CV (Table S2).
    etalcl ~ 0.071 # Supp Table 2 footnote 'variance 0.071'; table row 'CL' final = 27.1% CV (RSE 36.8%)

    # Interoccasion variability on Vmax across study visits 1 and 2
    # (Supplementary Table 2 footnote & table).
    # Footnote prints variance 1.11; sqrt(exp(1.11) - 1) = 143% CV (Table S2).
    etaiov_vmax_1 ~ 1.11 # Supp Table 2 footnote 'variance 1.11'; table row 'Vmax' final = 143% CV (RSE 20.4%)
    etaiov_vmax_2 ~ fixed(1.11) # Supp Table 2, shared IOV variance for occasion 2 (SV2)

    # Residual variability (Supplementary Results & Supplementary Table 2).
    # Fitted to natural-log-transformed total concentrations with additive
    # error SD = 0.38 (printed with '(mg/L)' in Table S2; dimensionless on the
    # ln-concentration scale, equivalent to log-normal residual error).
    expSd <- 0.38
    label("Log-normal residual error SD, additive on natural-log concentration scale (unitless)") # Supp Table 2, row 'Additive error (mg/L)' final = 0.38 (RSE 13.2%)
  })

  model({
    # 1. Occasion indicators for IOV on Vmax (SV1 = 1, SV2 = 2)
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_vmax <- oc1 * etaiov_vmax_1 + oc2 * etaiov_vmax_2

    # 2. Individual PK parameters (Supplementary Table 2 footnote equations)
    vmax <- exp(lvmax + iov_vmax)
    km <- exp(lkm)
    tlag <- exp(ltlag)
    vc <- exp(lvc)
    cl <- exp(lcl + etalcl) * (CRCL / 72)^cov_crcl_cl

    # 3. Micro-constants and saturable absorption rate
    kel <- cl / vc
    abs_rate <- vmax * depot / (km + depot)

    # 4. ODE system (1-compartment with Michaelis-Menten oral absorption)
    d/dt(depot) <- -abs_rate
    d/dt(central) <- abs_rate - kel * central

    # 5. Absorption lag time
    alag(depot) <- tlag

    # 6. Observation and log-normal residual error (mg / L = mg/L)
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
