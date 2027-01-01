Bhongsatiern_2015_vancomycin <- function() {
  description <- paste(
    "One-compartment IV infusion population PK model for vancomycin in preterm and term neonates",
    "with late-onset staphylococcal sepsis (Bhongsatiern 2015). Clearance scales with current body",
    "weight as (WT/1.5)^0.585, modified Schwartz creatinine clearance as (CRCL/36)^0.720, and",
    "postmenstrual age linearly as (PAGE/33); central volume scales linearly with weight as",
    "(WT/1.5). Exponential IIV with a full 2x2 CL-V covariance block and additive residual error.",
    sep = " "
  )
  reference <- paste(
    "Bhongsatiern J, Stockmann C, Roberts JK, Yu T, Korgenski KE, Spigarelli MG, Desai PB,",
    "Sherwin CMT. Evaluation of Vancomycin Use in Late-Onset Neonatal Sepsis Using the Area Under",
    "the Concentration-Time Curve to the Minimum Inhibitory Concentration >=400 Target.",
    "Ther Drug Monit. 2015;37(6):756-765. doi:10.1097/FTD.0000000000000216",
    "(PMID 26562817; author manuscript PMC5641451).",
    sep = " "
  )
  vignette <- "Bhongsatiern_2015_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Current body weight during vancomycin therapy",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying. Normalized to the cohort median of 1.5 kg (Table 1: median 1.5 kg,",
        "IQR 0.88-2.7, range 0.45-4.3). Enters CL as a power function (WT / 1.5)^0.585 and V",
        "linearly as (WT / 1.5) (Results and Table 3 footnote).",
        sep = " "
      ),
      source_name = "CWT"
    ),
    CRCL = list(
      description = paste(
        "Estimated creatinine clearance calculated by the modified bedside Schwartz formula",
        "(0.413 * HT_cm / SCr_mg_dL), BSA-normalized",
        sep = " "
      ),
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; computed from length (cm) and enzymatic serum creatinine (Abbott Architect,",
        "mg/dL) extracted within 24 h of vancomycin concentration measurement. Enters CL as",
        "(CRCL / 36)^0.720 (Results and Table 3 footnote). The 36 mL/min/1.73 m^2 normalizing",
        "constant printed in the equation is the rounded cohort median (Table 1 reports median",
        "36.4, IQR 24.1-54.3, range 3.6-202.4 mL/min/1.73 m^2).",
        sep = " "
      ),
      source_name = "CrCL"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age plus postnatal age)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "WEEKS, not the register-default months. Time-varying. Enters CL linearly as (PAGE / 33)",
        "(Results and Table 3 footnote; Table 1 median 33.0 weeks, IQR 28.5-39.4, range",
        "21.9-44.0). A power form (PMA/33)^theta5 and a sigmoidal Hill maturation function (FPMA)",
        "were also evaluated (Table 2 Models 13.1 and 13.2) but produced condition numbers of",
        "40-100 and >=1000, respectively; fixing the ratio to linear (PMA/33) achieved a condition",
        "number <=20.",
        sep = " "
      ),
      source_name = "PMA"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "male",
      notes = "Evaluated during stepwise covariate modeling (Table 1: 57.9% male / 42.1% female); did not improve model fit and was not retained.",
      source_name = "sex"
    ),
    WT_BIRTH = list(
      description = "Birth weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 median 0.9 kg (IQR 0.66-1.8, range 0.38-4.3; 72.4% VLBW <1.5 kg). Significant in univariate analysis on CL, but collinear with CWT (r = 0.95) and excluded from multivariate modeling.",
      source_name = "BWT"
    ),
    HT = list(
      description = "Body length during NICU stay",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 median 39 cm (IQR 33-45, range 26-57). Significant in univariate analysis on CL (Table 2 Model 2, dOFV -89.7), but collinear with CWT (r = 0.93) and represented indirectly via modified Schwartz CrCL.",
      source_name = "HT"
    ),
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 median 27 weeks (IQR 24-33, range 21-40; 84.2% preterm GA <37 weeks). Significant in univariate analysis on CL (Table 2 Model 5, dOFV -24.5), but collinear with CWT (r = 0.89) and PMA (r = 0.91).",
      source_name = "GA"
    ),
    PNA = list(
      description = "Postnatal age",
      units = "days",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 median 23 days (IQR 15-41, range 4-139). Significant in univariate analysis on CL (Table 2 Model 4, dOFV -79.2), but inferior to PMA in multivariate modeling (Table 2 Model 12 vs Model 13.3).",
      source_name = "PNA"
    ),
    CREAT = list(
      description = "Serum creatinine (enzymatic assay, Abbott Architect)",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Results text median 0.44 mg/dL (IQR 0.33-0.66; Table 1 prints range 0.1-3.0 with a unit typo 'mg/L' and IQR '0.33-0.6'). Significant on CL (Table 2 Models 6.1 and 9), but modified Schwartz CrCL produced a larger OFV reduction and was retained instead.",
      source_name = "SCr"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 152L,
    n_studies = 1L,
    n_concentrations = 528L,
    age_range = "21.9-44.0 weeks PMA (PNA 4-139 days; GA 21-40 weeks)",
    age_median = "33.0 weeks PMA (IQR 28.5-39.4); PNA 23 days (IQR 15-41); GA 27 weeks (IQR 24-33)",
    weight_range = "0.45-4.3 kg (current weight); birth weight 0.38-4.3 kg",
    weight_median = "1.5 kg (IQR 0.88-2.7); birth weight 0.9 kg (IQR 0.66-1.8)",
    sex_female_pct = 42.1,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Preterm (84.2%, GA <37 weeks; 72.4% very low birth weight <1.5 kg) and term (15.8%)",
      "neonates with late-onset staphylococcal sepsis (PNA >72 h and >=1 positive culture;",
      "85.5% coagulase-negative staphylococci, 14.5% S. aureus including 4 MRSA). Neonates on",
      "ECMO or extracorporeal circulation for open heart surgery were excluded.",
      sep = " "
    ),
    dose_range = paste(
      "IV vancomycin infused over 60 min; mean 33.2 +/- 17.6 mg/kg/day, median 30 mg/kg/day",
      "(IQR 21-42; most common range 15-44 mg/kg/day).",
      sep = " "
    ),
    regions = "United States (Intermountain Healthcare, Utah and Idaho)",
    renal_function = paste(
      "Modified Schwartz CrCL median 36.4 mL/min/1.73 m^2 (IQR 24.1-54.3, range 3.6-202.4);",
      "enzymatic SCr median 0.44 mg/dL (IQR 0.33-0.66, range 0.1-3.0).",
      sep = " "
    ),
    notes = paste(
      "Retrospective observational TDM study (January 2006 to September 2011; Table 1). Routine",
      "serum vancomycin concentrations (528 samples, fluorescence polarization immunoassay,",
      "Abbott AxSYM, LLOQ 2.0 mg/L, ULOQ 100.0 mg/L) were generally collected within 0.5 h",
      "before the next dose and 2 h after the end of a 60-min infusion at steady state.",
      "Pathogenic organisms and vancomycin MIC breakpoints were also screened as covariates and",
      "did not improve model fit.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters for a typical neonate (WT = 1.5 kg, CRCL = 36 mL/min/1.73 m^2, PAGE = 33 weeks)
    lcl <- log(0.095); label("Typical clearance at WT=1.5 kg, CRCL=36 mL/min/1.73 m^2, PAGE=33 weeks (L/h)")  # Table 3: theta1 - CL = 0.095 L/h (RSE 2.02%, 95% CI 0.091-0.099)
    lvc <- log(0.905); label("Typical central volume of distribution at WT=1.5 kg (L)")                         # Table 3: theta2 - V = 0.905 L (RSE 3.16%, 95% CI 0.85-0.96)

    # Estimated covariate power exponents on clearance
    cov_wt_cl   <- 0.585; label("Power exponent on (WT/1.5) for CL (unitless)")    # Table 3: theta3 = 0.585 (RSE 10.9%, 95% CI 0.46-0.71)
    cov_crcl_cl <- 0.720; label("Power exponent on (CRCL/36) for CL (unitless)")   # Table 3: theta4 = 0.720 (RSE 9.32%, 95% CI 0.59-0.85)

    # Inter-individual variability (exponential error model with CL-V covariance block)
    # Table 3: BSV (omega11) - CL = 0.037 (RSE 28.5%, 19.2% CV), BSV (omega21) - CL ~ V = 0.029 (RSE 34.2%), BSV (omega22) - V = 0.055 (RSE 35.1%, 23.5% CV)
    etalcl + etalvc ~ c(0.037, 0.029, 0.055)

    # Residual unexplained variability (additive error model)
    # Table 3 reports NONMEM SIGMA variance = 17.5 (RSE 13.1%, 95% CI 13.0-22.0) and SD = +/-4.2 mg/L (Table 2: RUV_sigma_add = 4.2); sqrt(17.5) = 4.1833 mg/L
    addSd <- sqrt(17.5); label("Additive residual error (mg/L)")  # Table 3: RUV (sigma) = 17.5 (variance); SD = sqrt(17.5) = 4.18 mg/L (printed as +/-4.2)
  })

  model({
    # 1. Individual PK parameters (Results & Table 3 footnote):
    #    TVCL = theta1 * (CWT/1.5)^theta3 * (CrCL/36)^theta4 * (PMA/33)
    #    TVV  = theta2 * (CWT/1.5)
    #    (PMA/33) on CL and (CWT/1.5) on V carry no exponent in the final equations.
    cl <- exp(lcl + etalcl) * (WT / 1.5)^cov_wt_cl * (CRCL / 36)^cov_crcl_cl * (PAGE / 33)
    vc <- exp(lvc + etalvc) * (WT / 1.5)

    # 2. Micro-constants
    kel <- cl / vc

    # 3. ODE system (1-compartment IV infusion; 60-min infusion is supplied in the event table)
    d/dt(central) <- -kel * central

    # 4. Observation and residual error (dose in mg / volume in L = mg/L)
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
