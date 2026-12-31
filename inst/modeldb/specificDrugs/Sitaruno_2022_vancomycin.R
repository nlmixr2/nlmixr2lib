Sitaruno_2022_vancomycin <- function() {
  description <- "One-compartment population PK model for intravenous vancomycin (zero-order infusion, linear elimination) in 208 critically ill Thai adults (Sitaruno 2022). Clearance (1.22 L/h at an eGFR of 40 mL/min) scales with the Thai-equation eGFR de-indexed from body surface area (absolute mL/min) by a power exponent of 1.01; volume of distribution is 67.5 L with no covariate. Log-normal IIV on CL and V and a proportional residual error."
  reference <- "Sitaruno S, Santimaleeworagun W, Pattharachayakul S, DeBacker KC, Vattanavanit V, Binyala W, Pai MP. Comparison of Race-Based and Non-Race-Based Equations for Kidney Function Estimation in Critically Ill Thai Patients for Vancomycin Dosing. J Clin Pharmacol. 2022;62(10):1215-1226. doi:10.1002/jcph.2070"
  vignette <- "Sitaruno_2022_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = paste(
        "Estimated glomerular filtration rate by the Thai eGFR equation,",
        "de-indexed from body surface area to ABSOLUTE mL/min (NOT indexed",
        "to 1.73 m^2)."
      ),
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source name 'Thai GFR, mL/min'. Table S1: Thai eGFR (mL/min/1.73",
        "m^2) = 375.5 x SCr^-0.848 x age^-0.364 x (0.712 if female), SCr in",
        "mg/dL; Methods 'Kidney Function Estimates': each equation was",
        "transformed into mL/min with the patient's BSA (BSA formula not",
        "stated), so supply eGFR_Thai x BSA / 1.73. Computed from a single SCr",
        "on the first day of vancomycin measurement (time-fixed). Table 3",
        "footnote: CL = 1.22 x (eGFR/40)^1.01 x exp(eta). Table S2: median",
        "48.7 mL/min (IQR 26.6-73.8); the 40 mL/min reference is the value the",
        "paper states, not the cohort median. Supplying the BSA-indexed value",
        "(Table S2 median 52.0 mL/min/1.73 m^2) in this column over-predicts",
        "clearance in this cohort, whose median BSA is 1.6 m^2."
      ),
      source_name = "Thai GFR"
    )
  )

  # Covariates screened one at a time (Methods 'Pharmacokinetic and
  # Statistical Analyses'; Table 2) but not retained in the final model. Only
  # AIC values were published for these, no effect estimates.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age. Screened on CL and Vd; not retained.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1: median 69 years (IQR 54-78); abstract: range 18-97."
    ),
    SEXF = list(
      description = "Female sex indicator. Screened on CL and Vd; not retained.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Table 1: 121 of 208 male (58.2%), so 41.8% female."
    ),
    WT = list(
      description = "Total body weight. Screened on CL and Vd; not retained.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1: median 60.0 kg (IQR 50.0-67.6); abstract: range 27-120."
    ),
    BSA = list(
      description = "Body surface area. Screened on CL and Vd; not retained.",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1: median 1.6 m^2 (IQR 1.5-1.8); formula not stated."
    ),
    BMI = list(
      description = "Body mass index. Screened on CL and Vd; not retained.",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1: median 22.5 kg/m^2 (IQR 19.6-24.4)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 208L,
    n_studies = 1L,
    n_observations = 398L,
    age_range = "18-97 years",
    age_median = "69 years",
    weight_range = "27-120 kg",
    weight_median = "60.0 kg",
    sex_female_pct = 41.8,
    race_ethnicity = "Thai (100%)",
    disease_state = "Critically ill adults (ICU or critically-ill criteria) receiving intravenous vancomycin; 75 of 208 (36.0%) in septic shock; 79.3% mechanically ventilated. Patients on ECMO or renal replacement therapy during vancomycin measurement were excluded.",
    dose_range = "Initial dose median 1000 mg (IQR 1000-1500), about 20 mg/kg; loading doses infused at 1000 mg/h and maintenance doses at 500 mg/h; dosing intervals 6-96 h.",
    regions = "Thailand (single centre: Songklanagarind Hospital, Songkhla)",
    renal_function = "Thai eGFR median 48.7 mL/min (IQR 26.6-73.8) de-indexed, 52.0 mL/min/1.73 m^2 (IQR 30.0-80.5) indexed; Cockcroft-Gault CrCL median 33.6 mL/min (IQR 15.1-56.8); SCr median 1.53 mg/dL (range 0.18-7.15).",
    notes = paste(
      "Retrospective study of routine therapeutic drug monitoring, August 2011",
      "to July 2021: 398 concentrations (1-7 per patient; 74 peak, 111",
      "midpoint, 193 trough), 3 below the limit of quantification imputed as",
      "LLOQ/2. Four immunoassays over the study period. Estimation by SAEM in",
      "Monolix 2020R1; 1000-replicate bootstrap (Table 3). Baseline",
      "demographics: Table 1 and Table S2.",
      collapse = " "
    )
  )

  ini({
    # Structural parameters -- Sitaruno 2022 Table 3 'Final Model'.
    lcl <- log(1.22); label("Clearance at a Thai eGFR of 40 mL/min (L/h)") # Table 3: CL = 1.22 L/h (%RSE 4.46)
    lvc <- log(67.46); label("Volume of distribution (L)") # Table 3: Vd = 67.46 L (%RSE 4.63)
    cov_crcl_cl <- 1.01; label("Power exponent of absolute Thai eGFR (mL/min, reference 40) on CL (unitless)") # Table 3: theta1 = 1.01 (%RSE 5.61)

    # IIV. Monolix reports the standard deviation omega of each log-normal
    # random effect; Table 3 'Interindividual variability' values are omega
    # and are squared here to the variances nlmixr2 expects.
    etalcl ~ 0.1681 # Table 3: IIV on CL = 0.41 -> 0.41^2 (%RSE 6.97)
    etalvc ~ 0.1444 # Table 3: IIV on Vd = 0.38 -> 0.38^2 (%RSE 11.1)

    # Residual error: proportional (Results 'Pharmacokinetic Analysis').
    propSd <- 0.21; label("Proportional residual error (fraction)") # Table 3: Proportional = 0.21 (%RSE 5.32)
  })

  model({
    # Table 3 footnote: CL = 1.22 x (eGFR/40)^1.01 x exp(eta)
    cl <- exp(lcl + etalcl) * (CRCL / 40)^cov_crcl_cl
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    # One compartment with zero-order (infusion) input and linear elimination
    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
