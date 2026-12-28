Chuphan_2022_vancomycin <- function() {
  description <- "One-compartment IV population PK model for vancomycin in Thai children aged 1 month to 18 years with a wide range of renal function (Chuphan 2022). Clearance scales allometrically with body weight (fixed exponent 0.75, reference 14 kg) and in direct proportion to bedside-Schwartz estimated GFR (reference 108.9 mL/min/1.73 m^2); volume of distribution scales linearly with body weight (reference 14 kg). Exponential IIV on CL and Vd; combined additive and proportional residual error."
  reference <- "Chuphan C, Sukarnjanaset W, Puthanakit T, Wattanavijitkul T. Population Pharmacokinetics and Pharmacodynamics of Vancomycin in Pediatric Patients With Various Degrees of Renal Function. J Pediatr Pharmacol Ther. 2022;27(5):419-427. doi:10.5863/1551-6776-27.5.419"
  vignette <- "Chuphan_2022_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  # Vancomycin was given as an intermittent IV infusion (1-3 h), so the dose
  # enters `central` directly. Chuphan 2022 Methods ('Analytical Assay')
  # measured vancomycin SERUM concentrations by chemiluminescent microparticle
  # immunoassay (Abbott ARCHITECT i2000SR).
  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight (actual)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of CL (exponent 0.75) and Vd (exponent 1) with reference weight 14 kg, the cohort median (Chuphan 2022 Table 1: median 14.0 kg, IQR 7.2-30.4). Actual body weight outperformed ideal body weight, fat-free mass and lean body mass as the size descriptor (Results, 'Population PK Modeling').",
      source_name = "weight"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate from the bedside Schwartz equation, BSA-normalized: eGFR (mL/min/1.73 m^2) = 0.413 * height (cm) / serum creatinine (mg/dL)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Chuphan 2022 Methods Equation (1) gives the bedside Schwartz formula. Enters CL as the through-origin ratio (eGFR/108.9) with no exponent (Table 2), so CL is directly proportional to eGFR. Reference 108.9 mL/min/1.73 m^2 is the cohort median (Table 1: median 108.9, IQR 70.9-151.3; range 15.5-359.3 per the Abstract). Serum creatinine was taken at, or nearest to, the time of each vancomycin sample, so eGFR is time-varying in the source data. Stored under canonical CRCL, as for the same estimating equation in Jung_2024_vancomycin.R and Downes_2023_vancomycin_schwartz.R. The full-age-spectrum eGFR (Equation 2) was also screened and performed worse.",
      source_name = "eGFR"
    )
  )

  # Screened in the Chuphan 2022 stepwise covariate search (Methods; Results;
  # Supplemental Table S3, not on disk) but NOT retained in the final model.
  # Documentation only; not referenced in model().
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Significant on CL in forward addition but removed in backward elimination (p < 0.001 retention criterion). Linear (dOFV +4.179) and log-transformed (dOFV +5.405) age effects on top of the final model were not significant; a sigmoidal maturation function of postnatal age in weeks reduced the OFV by 8.313 but its 95% CI included zero (Discussion).",
      source_name = "age"
    ),
    CONMED_INOTROPE = list(
      description = "Concomitant vasopressor (epinephrine, norepinephrine, dopamine or dobutamine), regardless of co-administration duration",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no vasopressor)",
      notes = "Significant on CL in forward addition but removed in backward elimination (Results, 'Population PK Modeling').",
      source_name = "vasopressors"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a continuous covariate (Methods); bedside-Schwartz eGFR, which uses serum creatinine as an input, was the best predictor of CL. Table 1 median 0.38 mg/dL (IQR 0.25-0.59).",
      source_name = "SCr"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a continuous covariate (Methods); not retained. Table 1 median 0.62 m^2 (IQR 0.35-1.08).",
      source_name = "body surface area"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 212L,
    n_studies = 1L,
    n_concentrations = 348L,
    age_range = "1 month to 18 years (eligibility); Table 1 median 3.5 years (IQR 0.9-10.9)",
    age_median = "3.5 years",
    weight_range = "IQR 7.2-30.4 kg (full range not reported)",
    weight_median = "14.0 kg",
    race_ethnicity = "Thai (single Bangkok centre; not tabulated)",
    disease_state = "Hospitalized children receiving IV vancomycin for suspected or proven Gram-positive infection (60% empirical). Chronic illness: cancer 38.7%, gastrointestinal disorders 15.6%, congenital/chronic heart disease 10.8%, congenital/chronic pulmonary disease 5.2%, epilepsy 4.2%, other 12.7%, none 12.7% (Table 1). Excluded: renal replacement therapy, CKD stage 5, eGFR < 15 mL/min/1.73 m^2.",
    dose_range = "Intermittent IV infusion over 1-3 h (median 1 h) every 6, 8, 12, 18 or 24 h; median initial daily dose 54.2 mg/kg/day (range 9.7-131.1)",
    regions = "Thailand (King Chulalongkorn Memorial Hospital, Bangkok)",
    renal_function = "Bedside-Schwartz eGFR median 108.9 mL/min/1.73 m^2 (IQR 70.9-151.3; range 15.5-359.3). eGFR >= 130 in 38.7%, 90-129 in 25.9%, 60-89 in 16.5%, 30-59 in 14.6%, 15-29 in 4.2% (Table 1).",
    notes = "Retrospective single-centre analysis of routine therapeutic-drug-monitoring data, January 2012 to December 2017 (Chuphan 2022 Methods; Table 1). 348 serum concentrations, 96.3% troughs and 3.7% peaks; 4 samples below the 3.0 mg/L LLOQ were treated as missing. Table 1 prints 'Male, n (%) 119 (43.7)', which is internally inconsistent (119/212 = 56.1%), so the sex split is not recorded here. 23 of the 212 children were overweight and 16 obese (Results). NONMEM 7.4.3 with FOCE-I; covariates by stepwise forward addition (p < 0.05) and backward elimination (p < 0.001)."
  )

  ini({
    # Structural parameters (Chuphan 2022 Table 2, Final Model column). The
    # reference subject weighs 14 kg and has a bedside-Schwartz eGFR of
    # 108.9 mL/min/1.73 m^2.
    lcl <- log(1.66); label("Clearance at WT=14 kg and CRCL=108.9 mL/min/1.73 m^2 (L/h)") # Table 2 theta1 = 1.66 (RSE 4.0%)
    lvc <- log(12.7); label("Volume of distribution at WT=14 kg (L)") # Table 2 theta2 = 12.7 (RSE 11.1%)

    # Allometric exponents. Results: 'Allometric weight scaling with a fixed
    # exponent of 0.75 for CL and 1 for volume of distribution (Vd) was used';
    # Table 2 prints (weight/14)^0.75 on CL and (weight/14) on Vd.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on (WT/14) for CL (unitless)") # Table 2 CL equation; Results fixed 0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent on (WT/14) for Vd (unitless)") # Table 2 Vd equation; Results fixed 1

    # Renal function on CL. Table 2 prints CL = theta1 * (weight/14)^0.75 *
    # (eGFR/108.9) with no exponent and no further theta, so the eGFR ratio
    # enters with a fixed power of 1.
    cov_crcl_cl <- fixed(1); label("Power exponent on (CRCL/108.9) for CL (unitless)") # Table 2 CL equation: (eGFR/108.9), no exponent

    # Between-subject variability. Methods: 'Interindividual variability was
    # described by exponential model'; Table 2 reports %CV with no stated
    # conversion, so omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.348^2) # Table 2 'IIV of CL (%CV)' 34.8 (RSE 14.5%)
    etalvc ~ log(1 + 0.396^2) # Table 2 'IIV of Vd (%CV)' 39.6 (RSE 33.1%)

    # Residual variability: combined additive and proportional (Results).
    addSd <- 1.4; label("Additive residual error (ug/mL)") # Table 2 'RV: Additive (SD)' 1.4 mg/L (RSE 29.1%)
    propSd <- 0.178; label("Proportional residual error (fraction)") # Table 2 'RV: Proportional (%CV)' 17.8 (RSE 18.8%)
  })
  model({
    # Individual PK parameters (Chuphan 2022 Table 2):
    #   CL (L/h) = 1.66 * (WT/14)^0.75 * (eGFR/108.9)
    #   Vd (L)   = 12.7 * (WT/14)
    cl <- exp(lcl + etalcl) * (WT / 14)^cov_wt_cl * (CRCL / 108.9)^cov_crcl_cl
    vc <- exp(lvc + etalvc) * (WT / 14)^cov_wt_vc

    kel <- cl / vc

    d/dt(central) <- -kel * central

    # Dose in mg, volume in L, so central/vc is mg/L == ug/mL.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
