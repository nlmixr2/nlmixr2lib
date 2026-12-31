Pai_2023_tobramycin <- function() {
  description <- "One-compartment population PK model for intravenous tobramycin in 2368 hospitalised adults from routine therapeutic drug monitoring at a single US academic centre (Pai 2023). Volume of distribution scales as a power of total body weight (reference 80 kg) and clearance as a power of the race-free 2021 CKD-EPI creatinine eGFR de-indexed from body surface area to absolute mL/min (reference 90 mL/min), the covariate model the authors present as final. Log-normal between-subject variability on V and CL and a combined additive plus proportional residual error."
  reference <- "Pai MP, Sitaruno S, Abdelnabi M. Removing race and body surface area indexation for estimated kidney function based drug dosing: Aminoglycosides as justification of these principles. Pharmacotherapy. 2023;43(1):35-42. doi:10.1002/phar.2746"
  vignette <- "Pai_2023_aminoglycosides"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "tobramycin",
      units = "mg",
      specimen = "serum",
      verified = TRUE,
      notes = "Intravenous tobramycin is given into the single central compartment (Methods 'Pharmacokinetic and statistical analyses': one-compartment model with linear clearance)."
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power function on V centred at 80 kg (Table 4 footnote: V = V_pop x (Weight/80)^Theta1). Tobramycin cohort median 79.1 kg, 5th-95th percentile 49.0-136 kg (Table 1).",
      source_name = "Weight"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate by the 2021 race-free creatinine CKD-EPI equation, de-indexed from body surface area to absolute mL/min (NOT normalised to 1.73 m^2)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source name '2021 CKD-EPI eGFRcr (ml/min)'. Methods 'Alternate body",
        "size and kidney function estimates': the CKD-EPI values were also",
        "'transformed and tested as BSA-deindexed values', BSA by Mosteller, so",
        "the column is eGFR (mL/min/1.73 m^2) x BSA_Mosteller / 1.73. Power",
        "function on CL centred at 90 mL/min (Table 4 footnote). Tobramycin",
        "cohort median 107 mL/min, 5th-95th percentile 30.1-170 (Table 1).",
        "Supplying the BSA-indexed value (Table 1 median 97.7 mL/min/1.73 m^2)",
        "under-predicts clearance in a typical patient, whose BSA (median",
        "1.94 m^2) exceeds 1.73 m^2."
      ),
      source_name = "2021 CKD-EPI eGFRcr (ml/min)"
    )
  )

  # Screened against the random effects of V and CL (Supplementary Tables S1
  # and S2) or tested as alternative covariates, but not part of the final
  # covariate model; no coefficient was published.
  covariatesDataExcluded <- list(
    RACE_BLACK = list(
      description = "Self-identified African American race (1 = African American, 0 = other)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all other self-identified races)",
      notes = "Results 'Pharmacokinetic analyses': 'Race was not a significant categorical covariate of either pharmacokinetic (PK) parameter for gentamicin or tobramycin' (ANOVA on eta_V p = 0.6 and on eta_CL p = 0.6, Supplementary Tables S3-S4). 9.80% of the tobramycin cohort (Table 1)."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened against eta_V and eta_CL (Supplementary Tables S3-S4); not retained. 42.7% female (Table 1)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against eta_V and eta_CL (Supplementary Tables S3-S4); not retained. Median 54 years, 5th-95th 19-79 (Table 1)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against eta_V and eta_CL (Supplementary Tables S3-S4); not retained. Median 170 cm, 5th-95th 152-186 (Table 1)."
    ),
    BSA = list(
      description = "Body surface area (Mosteller)",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as an alternative body-size scalar on V (Methods); total body weight retained. Median 1.94 m^2, 5th-95th 1.48-2.56 (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2368L,
    n_studies = 1L,
    age_range = "5th-95th percentile 19-79 years (all > 18 years)",
    age_median = "54 years",
    weight_range = "5th-95th percentile 49.0-136 kg",
    weight_median = "79.1 kg",
    sex_female_pct = 42.7,
    race_ethnicity = c(
      Caucasian = 82.0,
      `African American` = 9.80,
      Asian = 1.56,
      `American Indian or Alaska Native` = 0.42,
      `Native Hawaiian and Other Pacific Islander` = 0.08,
      Other = 1.69,
      Unknown = 4.48
    ),
    disease_state = "Hospitalised adults treated with intravenous tobramycin with measured tobramycin concentrations; patients on any renal replacement therapy were excluded.",
    dose_range = "Clinical intravenous tobramycin dosing as recorded in the medical record; regimens not tabulated.",
    regions = "United States (University of Michigan, Michigan Medicine)",
    renal_function = "2021 CKD-EPI eGFR median 107 mL/min (5th-95th 30.1-170), 97.7 mL/min/1.73 m^2 BSA-indexed; Cockcroft-Gault eCLcr median 95.4 mL/min; serum creatinine median 0.80 mg/dL (Table 1).",
    notes = paste(
      "Retrospective electronic-health-record cohort, January 2009 to January",
      "2022, typically two concentrations per course; first course of therapy.",
      "Tobramycin was fitted separately from the gentamicin cohort",
      "(Pai_2023_gentamicin). Estimation by SAEM in Monolix 2021R1.",
      "Demographics: Table 1."
    )
  )

  ini({
    # Final covariate model: Table 4, column '2021 CKD-EPI eGFRcr (ml/min)'
    # (no race factor, no BSA indexation). Figure 1 labels this column the
    # final model.
    lvc <- log(33.95); label("Volume of distribution at 80 kg (L)") # Table 4, 2021 CKD-EPI (ml/min): V_pop = 33.95 L (RSE 1.03%)
    cov_wt_vc <- 0.63; label("Power exponent of total body weight (reference 80 kg) on V (unitless)") # Table 4, 2021 CKD-EPI (ml/min): Theta1 - V = 0.63 (RSE 5.27%)
    lcl <- log(4.07); label("Clearance at eGFR 90 mL/min (L/h)") # Table 4, 2021 CKD-EPI (ml/min): CL_pop = 4.07 L/h (RSE 1.05%)
    cov_crcl_cl <- 0.70; label("Power exponent of absolute 2021 CKD-EPI eGFR (reference 90 mL/min) on CL (unitless)") # Table 4, 2021 CKD-EPI (ml/min): Theta2 - CL = 0.70 (RSE 2.69%)

    # Table 4 reports the 'Standard deviation of the random effects' (Monolix
    # omega on the log scale); squared here to the variance nlmixr2 uses.
    etalvc ~ 0.0841 # Table 4, 2021 CKD-EPI (ml/min): Omega - V = 0.29 (RSE 3.84%) -> 0.29^2
    etalcl ~ 0.1849 # Table 4, 2021 CKD-EPI (ml/min): Omega - CL = 0.43 (RSE 1.88%) -> 0.43^2

    # Combined additive (mg/L) + proportional residual error; Monolix
    # 'combined1' form, standard deviation a + b*f.
    addSd <- 0.055; label("Additive residual error (mg/L)") # Table 4, 2021 CKD-EPI (ml/min): Additive = 0.055 (RSE 7.66%)
    propSd <- 0.31; label("Proportional residual error (fraction)") # Table 4, 2021 CKD-EPI (ml/min): Proportional = 0.31 (RSE 1.59%)
  })

  model({
    # Table 4 footnote covariate equations
    vc <- exp(lvc + etalvc) * (WT / 80)^cov_wt_vc
    cl <- exp(lcl + etalcl) * (CRCL / 90)^cov_crcl_cl

    kel <- cl / vc
    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
