Guidi_2026_isavuconazole <- function() {
  description <- paste(
    "One-compartment population PK model for isavuconazole with first-order",
    "absorption and linear elimination in a real-life cohort of 41 adult",
    "patients treated for invasive fungal infections across two Swiss",
    "university hospitals (Geneva and Lausanne), externally validated in",
    "45 additional patients from Zurich (Guidi 2026). Oral and intravenous",
    "routes share 100% bioavailability; ka is fixed at 2.5 1/h; central",
    "volume scales linearly with BMI referenced to 25 kg/m^2."
  )
  reference <- paste(
    "Guidi M, Couchepin J, Reinhold I, Kronig I, Neofytos D, Schreiber PW,",
    "Andre P, Buclin T, Lamoth F; Fungal Infection Network of Switzerland",
    "(FUNGINOS). Characterization of isavuconazole pharmacokinetics and",
    "pharmacodynamics in a real-life cohort. JAC Antimicrob Resist.",
    "2026;8(3):dlag071. doi:10.1093/jacamr/dlag071.",
    "Correction (author affiliation only): JAC Antimicrob Resist.",
    "2026;8(5):dlag214. doi:10.1093/jacamr/dlag214."
  )
  vignette <- "Guidi_2026_isavuconazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  # The paper refers to routine TDM 'isavuconazole concentrations' without
  # naming plasma vs serum explicitly; specimen = 'plasma' follows standard
  # Swiss TDM practice and isavuconazole popPK conventions, with
  # verified = FALSE on central per issue #482.
  compartmentData <- list(
    depot = list(analyte = "isavuconazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "isavuconazole", units = "mg", specimen = "plasma", verified = FALSE)
  )

  covariateData <- list(
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centered and normalized to 25 kg/m^2 with power exponent fixed at 1:",
        "V_i = TVV * (BMI_i / 25) * exp(eta_V,i) (Table 2 equation and",
        "Supplement). Including BMI on V reduced IIV variance on V by 61%",
        "relative to the base model (56% CV -> 34% CV). Cohort median BMI",
        "was 24 kg/m^2 (range 12-40 kg/m^2, Table 1)."
      ),
      source_name = "BMI"
    )
  )

  # Screened in the covariate analysis (Methods, Table 1, Supplement) but not
  # retained in the final model.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Cohort median 70 kg (range 32-137 kg, Table 1). Associated with V",
        "under fixed-power-1 allometric scaling in forward inclusion",
        "(Delta AIC = -7.0 vs -6.9 for BMI); BMI was retained over BW in the",
        "final model (Supplement)."
      )
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      notes = "Cohort median 171 cm (range 150-188 cm, Table 1); screened and not retained."
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      notes = "Cohort median 61 years (range 20-83 years, Table 1); screened and not retained."
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Cohort 56% male (23/41, Table 1); screened and not retained."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Cohort median 86 umol/L (range 16-398 umol/L, Table 1); used for CKD-EPI eGFR/CLcr."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (CKD-EPI)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = paste(
        "Calculated via the CKD-EPI formula (Methods). Showed a linear effect",
        "on CL in forward inclusion (Delta OFV = -5.6, p < 0.05) but was",
        "discarded during backward deletion (Supplement)."
      )
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Cohort median 6 umol/L (range 2-98 umol/L, Table 1); screened as continuous and >2x ULN and not retained."
    ),
    DBIL = list(
      description = "Direct bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Cohort median 3 umol/L (range 2-86 umol/L, Table 1); screened and not retained."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Cohort median 33 g/L (range 14-46 g/L, Table 1); screened and not retained."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Collected among liver function tests (Methods); screened and not retained."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Collected among liver function tests (Methods); screened and not retained."
    ),
    ALP = list(
      description = "Alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      notes = "Collected among liver function tests (Methods); screened and not retained."
    ),
    GGT = list(
      description = "Gamma-glutamyltransferase",
      units = "U/L",
      type = "continuous",
      notes = "Collected among liver function tests (Methods); screened and not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 41L,
    n_subjects_external_validation = 45L,
    n_studies = 1L,
    n_observations = list(model_building = 196L, external_validation = 83L),
    age_range = "20-83 years",
    age_median = "61 years",
    weight_range = "32-137 kg",
    weight_median = "70 kg",
    height_range = "150-188 cm",
    height_median = "171 cm",
    bmi_range = "12-40 kg/m^2",
    bmi_median = "24 kg/m^2",
    sex_female_pct = 44,
    disease_state = "Invasive fungal infections (invasive aspergillosis, invasive mucormycosis, and other proven, probable, or possible IFIs)",
    dose_range = "100-400 mg daily (standard maintenance 200 mg once daily; 80% of popPK samples during oral dosing, 20% intravenous)",
    renal_function = "Serum creatinine median 86 (range 16-398) umol/L (Table 1)",
    hepatic_function = "Total bilirubin median 6 (2-98) umol/L; direct bilirubin median 3 (2-86) umol/L; albumin median 33 (14-46) g/L (Table 1)",
    regions = "Switzerland (University Hospitals of Geneva, Lausanne, and Zurich; FUNGINOS network)",
    notes = paste(
      "Baseline demographics from Table 1 (n = 41 popPK model-building",
      "patients from Geneva and Lausanne contributing 196 concentrations,",
      "median 4 [range 1-11] per patient; 3 of 44 screened patients were",
      "excluded for unavailable/inconsistent dosing histories). Previous IFI",
      "therapy included voriconazole (n = 10, 24%) and posaconazole",
      "(n = 3, 7%). External validation used 45 patients from Zurich",
      "(83 Cmin samples, median 1 [range 1-6] per patient) taking 200 mg",
      "once daily (MPE -3% [95% CI -10% to 5%], RMSE 43% after excluding",
      "3 |CWRES| > 3 points and one 0.1 mg/L outlier). Exploratory PK-PD",
      "logistic regressions (n = 21 efficacy, n = 76 hepatotoxicity;",
      "Table S1) found no statistically significant associations and",
      "reported no regression coefficients, so only the popPK model is",
      "encoded here."
    )
  )

  ini({
    # Structural PK parameters -- Guidi 2026 Table 2 ('Final popPK model
    # parameter estimations along with their bootstrap evaluations').
    lcl <- log(2.3)
    label("Typical clearance (L/h)") # Guidi 2026 Table 2: TVCL = 2.3 L/h (RSE 8%, bootstrap 2.3 [95% CI 1.9-2.6])

    lvc <- log(523)
    label("Typical central volume of distribution at BMI 25 kg/m^2 (L)") # Guidi 2026 Table 2: TVV = 523 L (RSE 12%, bootstrap 525 [95% CI 406-665])

    lka <- fixed(log(2.5))
    label("First-order oral absorption rate constant (1/h)") # Guidi 2026 Table 2: ka = 2.5 FIX h^-1 (gives Tmax = 2.6 h per Results)

    lfdepot <- fixed(log(1))
    label("Oral bioavailability relative to intravenous administration (fraction)") # Guidi 2026 Results: 100% oral bioavailability vs IV (Delta OFV = 0.0)

    # Covariate effect: linear BMI scaling on central volume, reference 25 kg/m^2.
    cov_bmi_vc <- fixed(1)
    label("Allometric power exponent of BMI on central volume of distribution (unitless)") # Guidi 2026 Table 2 equation V_i = TVV * (BMI_i / 25) * exp(eta_V,i) and Supplement ('power fixed at 1')

    # Inter-individual variability -- Guidi 2026 Table 2 reports omega as CV%
    # for log-normal parameters; converted to variance via omega^2 = log(1 + CV^2).
    #   CL: 37% CV -> log(1 + 0.37^2) = 0.1283053
    #   V:  34% CV -> log(1 + 0.34^2) = 0.1093924
    etalcl ~ log(1 + 0.37^2) # Guidi 2026 Table 2: omega_CL = 37% CV (RSE 15%, eta-shrinkage 20%, bootstrap 37% [95% CI 24-48%])
    etalvc ~ log(1 + 0.34^2) # Guidi 2026 Table 2: omega_V = 34% CV (RSE 25%, eta-shrinkage 49%, bootstrap 34% [95% CI 11-57%])

    # Combined proportional + additive residual unexplained variability (Table 2).
    propSd <- 0.19
    label("Proportional residual unexplained variability (fraction)") # Guidi 2026 Table 2: Proportional error component model = 19% (RSE 31%, bootstrap 19% [95% CI 7-29%])

    addSd <- 0.73
    label("Additive residual unexplained variability (mg/L)") # Guidi 2026 Table 2: Additive error component model = 0.73 mg/L (RSE 22%, bootstrap 0.70 [95% CI 0.29-0.94])
  })

  model({
    # 1. Individual PK parameters (Table 2 equations)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc) * (BMI / 25)^cov_bmi_vc

    # 2. Micro-constant
    kel <- cl / vc

    # 3. One-compartment linear ODE system
    #    Oral doses enter depot; IV doses enter central directly.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 4. Bioavailability (100% oral relative to IV)
    f(depot) <- exp(lfdepot)

    # 5. Observation (mg/L) and combined residual error
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
