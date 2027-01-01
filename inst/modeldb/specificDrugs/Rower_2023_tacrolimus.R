Rower_2023_tacrolimus <- function() {
  description <- paste0(
    "One-compartment population pharmacokinetic model for oral / enteral ",
    "tacrolimus in pediatric heart transplant recipients (Rower 2023): ",
    "external refinement of Rower 2017 parameterized on elimination rate ",
    "constant (ke) and apparent volume of distribution (Vd) with first-order ",
    "absorption (Ka = 3.43 1/h), power effects of creatinine clearance and ",
    "body weight plus concomitant fluconazole on ke, and power age and ",
    "linear body weight effects on Vd."
  )
  reference <- paste0(
    "Rower JE, McKnite A, Hong B, Daly KP, Hope KD, Cabrera AG, Molina KM. ",
    "External Assessment and Refinement of a Population Pharmacokinetic Model ",
    "to Guide Tacrolimus Dosing in Pediatric Heart Transplant. ",
    "Pharmacotherapy. 2023;43(7):650-658. doi:10.1002/phar.2836. ",
    "Refines Rower et al. (2017) BMJ Paediatrics Open 1(1):e000147 ",
    "(doi:10.1136/bmjpo-2017-000147); see modellib('Rower_2017_tacrolimus')."
  )
  vignette <- "Rower_2023_tacrolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance, BSA-normalized (Bedside Schwartz equation)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Time-varying covariate updated at each observed tacrolimus ",
        "concentration (Methods, Pharmacokinetic Modeling). Power effect on ",
        "ke with exponent 0.232 and SCM-determined median reference ",
        "115.6 mL/min/1.73 m^2 (Equation 1, Results, Table 2; Table 1 reports ",
        "rounded participant median 116 mL/min/1.73 m^2, IQR 82.1-125)."
      ),
      source_name = "CRCL"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Time-varying covariate updated at each observed tacrolimus ",
        "concentration (Methods, Pharmacokinetic Modeling). Normalized to ",
        "the SCM-determined median reference 32.3 kg (Equations 1 and 2; ",
        "Table 1 reports participant baseline median 30.9 kg, IQR 14.3-52.8). ",
        "Enters ke as a power function (WT/32.3)^(-0.471) and Vd as a ",
        "centered linear factor 1 + 0.025*(WT - 32.3) (strictly positive for ",
        "all WT >= 0 kg)."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Power effect on apparent central volume Vd with exponent 0.353 and ",
        "reference age 5.7 years retained from the prior Rower 2017 model ",
        "(Equation 2, Results, Table 2; external cohort median age in ",
        "Table 1 is 10.7 years, IQR 3.7-15.3; eligibility 6 months to 18 years)."
      ),
      source_name = "AGE"
    ),
    CONMED_FLUCONAZOLE = list(
      description = "Concomitant fluconazole coadministration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant fluconazole)",
      notes = paste0(
        "1 = concomitant fluconazole (FLUC = yes), 0 = no concomitant ",
        "fluconazole. Multiplies ke by 0.657 (34.3% reduction), fixed to the ",
        "prior Rower 2017 estimate due to limited fluconazole exposure in ",
        "the external multicenter dataset (Equation 1, Results, Table 2). ",
        "Time-varying within subject."
      ),
      source_name = "FLUC"
    )
  )

  covariatesDataExcluded <- list(
    RACE_WHITE = list(
      description = "White race indicator (screened as White vs. non-White; not retained)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (White; paper coded White = 0, non-White = 1)",
      notes = paste0(
        "Screened in SCM (initially 3-level White/Black/Other-Unknown, then ",
        "collapsed to White vs. non-White, delta OFV = 0.684). Non-white race ",
        "decreased ke by 33% (p = 0.0013) and increased Vd by 93% (p < 0.0001), ",
        "but caused covariance-matrix minimization instability, was potentially ",
        "confounded with renal function (p = 0.03), changed other parameters by ",
        "<5%, and did not improve MPE/MAPE, so was excluded for parsimony ",
        "(Results, Model Refinement Using External Data; Discussion)."
      ),
      source_name = "race"
    ),
    HCT = list(
      description = "Hematocrit (screened in SCM; not retained)",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Cohort median 35.7% (IQR 34.5-36.7%, Table 1). Significant on Vd ",
        "during forward inclusion (p < 0.05) but removed during backward ",
        "elimination (p < 0.01) (Discussion paragraph 3)."
      ),
      source_name = "hematocrit"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 228L,
    n_studies = 3L,
    age_range = "0.5-18 years (inclusion criteria: 6 months to 18 years)",
    age_median = "10.7 years (IQR 3.7-15.3)",
    weight_median = "30.9 kg (IQR 14.3-52.8)",
    sex_female_pct = 41.2,
    race_ethnicity = c(White = 69.7, Black = 12.3, Unknown_Other = 18.0),
    ethnicity = c(Non_Hispanic = 70.6, Hispanic = 28.5, Unknown_Other = 0.9),
    disease_state = paste0(
      "Pediatric heart transplant recipients during inpatient stay within the ",
      "first 6 weeks post-transplant (2007-2018); all received concomitant ",
      "mycophenolate immunosuppression."
    ),
    dose_range = paste0(
      "Oral or enteral (nasogastric/nasojejunal) tacrolimus; median daily dose ",
      "2.8 mg/day (IQR 1.2-5.0 mg/day), typically divided twice daily (some ",
      "younger children dosed three times daily); 46% capsule, 54% suspension."
    ),
    regions = paste0(
      "Multicenter USA: Seattle Children's Hospital (n = 54, 24%), ",
      "Texas Children's Hospital (n = 105, 46%), ",
      "Boston Children's Hospital (n = 69, 30%)."
    ),
    n_concentrations = 1840L,
    trough_concentration_median = "9.00 ng/mL (IQR 6.60-11.5; range 1.1-30.6 ng/mL; target 10-12 ng/mL)",
    creatinine_clearance_baseline = "116 mL/min/1.73 m^2 (IQR 82.1-125; Bedside Schwartz)",
    hematocrit_baseline = "35.7% (IQR 34.5-36.7%)",
    hemoglobin_baseline = "11.8 g/dL (IQR 11.0-12.7 g/dL)",
    alt_baseline = "32.0 IU/L (IQR 24-46 IU/L)",
    ast_baseline = "37.0 IU/L (IQR 29-74 IU/L)",
    notes = paste0(
      "Retrospective multicenter inpatient TDM dataset (Table 1; 285 collected, ",
      "57 excluded, 228 analyzed; average 8 samples/subject, max 36). ",
      "Assay: LC-MS/MS at SCH and BCH; immunoassay at TCH. ",
      "CYP3A5 genotype not available."
    )
  )

  ini({
    # Structural PK parameters (Table 2, Final Model column; NONMEM ke, Vd form)
    lkel <- log(0.0255)                                                      ; label("Apparent elimination rate constant at reference covariates (1/h)")  # Table 2, Final Model: Ke (theta1) = 0.0255 1/hr (RSE 11%; bootstrap 0.0256, 95% CI 0.0198-0.0312)
    lvc  <- log(314)                                                         ; label("Apparent central volume of distribution at reference covariates (L)")  # Table 2, Final Model: Vd (theta2) = 314 L (RSE 16%; bootstrap 325, 95% CI 216-412)
    lka  <- fixed(log(3.43))                                                 ; label("First-order absorption rate constant, from Rower 2017 (1/h)")  # Table 2, Final Model: Ka (theta3) = 3.43 1/hr (fixed)

    # Covariate effects on ke (Equation 1, Table 2, Final Model column)
    cov_crcl_kel               <- 0.232                                        ; label("Power exponent of creatinine clearance on elimination rate constant (unitless)")  # Table 2, Final Model: Ke:CRCL (theta4) = 0.232 (RSE 43%; bootstrap 0.241, 95% CI 0.031-0.434)
    cov_wt_kel                 <- -0.471                                       ; label("Power exponent of body weight on elimination rate constant (unitless)")  # Table 2, Final Model: Ke:WEIGHT (theta5) = -0.471 (RSE 21%; bootstrap -0.470, 95% CI -0.653 to -0.289)
    cov_conmed_fluconazole_kel <- fixed(0.657)                                 ; label("Multiplicative factor of concomitant fluconazole on elimination rate constant, from Rower 2017 (unitless)")  # Table 2, Final Model: Ke:FLUCONAZOLE (theta6) = 0.657 (fixed); retained from Rower 2017 due to limited fluconazole use

    # Covariate effects on Vd (Equation 2, Table 2, Final Model column)
    cov_age_vc <- 0.353                                                        ; label("Power exponent of age on apparent central volume (unitless)")  # Table 2, Final Model: Vd:AGE (theta7) = 0.353 (RSE 63%; bootstrap 0.330, 95% CI -0.003 to 0.708)
    cov_wt_vc  <- 0.025                                                        ; label("Linear slope of body weight on apparent central volume (1/kg)")  # Table 2, Final Model: Vd:WEIGHT (theta8) = 0.025 (RSE 33%; bootstrap 0.025, 95% CI 0.013-0.037)

    # Between-subject variability (Table 2, Final Model column; independent diagonal omegas)
    etalkel ~ 0.118                                                          # Table 2, Final Model: 'omega_Ke^2' = 0.118 (RSE 25%, shrinkage 43%; bootstrap 0.114, 95% CI 0.055-0.181)
    etalvc  ~ 0.303                                                          # Table 2, Final Model: 'omega_Vd^2' = 0.303 (RSE 13%, shrinkage 13%; bootstrap 0.297, 95% CI 0.227-0.380)

    # Residual error (Table 2, Final Model column; 1 ug/L = 1 ng/mL)
    addSd <- 3.13                                                            ; label("Additive residual error SD (ng/mL)")  # Table 2, Final Model: 'Additive (ug/L)' = 3.13 (RSE 7%, shrinkage 7%; bootstrap 3.13, 95% CI 2.91-3.35); 1 ug/L = 1 ng/mL
  })

  model({
    # 1. Derived covariate terms (Equations 1 and 2, Results)
    crcl_kel <- (CRCL / 115.6)^cov_crcl_kel
    wt_kel   <- (WT / 32.3)^cov_wt_kel
    fluc_kel <- cov_conmed_fluconazole_kel^CONMED_FLUCONAZOLE
    age_vc   <- (AGE / 5.7)^cov_age_vc
    wt_vc    <- 1 + cov_wt_vc * (WT - 32.3)

    # 2. Individual PK parameters (author's ke, Vd parameterization)
    ka  <- exp(lka)
    kel <- exp(lkel + etalkel) * crcl_kel * wt_kel * fluc_kel
    vc  <- exp(lvc + etalvc) * age_vc * wt_vc

    # 3. ODE system (one-compartment oral/enteral with first-order absorption)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 4. Bioavailability: F not estimated; defaults to 1 (apparent Vd/F).

    # 5. Observation and error (mg / L * 1000 = ug/L = ng/mL)
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
