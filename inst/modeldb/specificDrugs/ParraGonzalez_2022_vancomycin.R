ParraGonzalez_2022_vancomycin <- function() {
  description <- "Two-compartment IV population PK model for vancomycin in adults with chemotherapy-associated febrile neutropenia and haematologic malignancy (Parra Gonzalez 2022). Clearance is a power function of CKD-EPI eGFR centred at 144 mL/min/1.73 m^2. Exponential IIV on CL, V1 (correlated) and Q; Monolix proportional residual error on the log-concentration scale, ln(y) = ln(f) * (1 + b * eps)."
  reference <- "Parra Gonzalez DM, Rodriguez Lopez JL, Rodriguez Rodriguez EE, Castro Montoya LF, Ruiz Ospina CA, Garzon Herazo JR, Ruiz-Reyes AF, Parra-Guillen ZP, Lopez Velandia DP. Pharmacokinetics of Vancomycin among Patients with Chemotherapy-Associated Febrile Neutropenia: Which Would Be the Best Dosing to Obtain Appropriate Exposure? Antibiotics (Basel). 2022;11(11):1523. doi:10.3390/antibiotics11111523"
  vignette <- "ParraGonzalez_2022_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Vancomycin was given as a 2-4 h IV infusion into central (Methods 2.2);
  # concentrations were measured in serum by chemiluminescence immunoassay
  # (Abbott Architect i1000SR, iVancomycin kit).
  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Estimated glomerular filtration rate by the creatinine-based CKD-EPI equation, BSA-normalized (mL/min/1.73 m^2)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Parra Gonzalez 2022 Methods 2.1 (eGFR by CKD-EPI) and Results Equation (2): CL = theta0 * (eGFR/144)^theta1. The text states theta0 is CL at eGFR = 144 mL/min/1.73 m^2 and that eGFR was centred on the sample median; Table 1 reports eGFR mean 120.3 (95% CI 109.9-130.7), so 144 is not obviously the cohort median, but the printed equation and text agree and 144 is used. The Figure 4 PTA threshold at eGFR = 122.4 back-solves to the same reference (see vignette).",
      source_name = "eGFR"
    )
  )

  # Screened by GAM and the COSSAC algorithm but not retained (Methods 2.3).
  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened (Methods 2.3); not retained. Table 1: 8 male / 6 female.",
      source_name = "sex"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods 2.3); not retained. Table 1 median 60.0 kg (IQR 55.0-67.0).",
      source_name = "total body weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods 2.3); not retained. Table 1 mean 44 years (95% CI 33.6-54.4).",
      source_name = "age"
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods 2.3); not retained. Table 1 mean 163.9 cm (95% CI 159.3-168.4).",
      source_name = "height"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods 2.3); not retained (eGFR, which uses serum creatinine, was). Table 1 mean 0.582 (95% CI 0.501-0.663); the units column of Table 1 is misprinted as m2.",
      source_name = "SCR"
    ),
    TPRO = list(
      description = "Serum total protein",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods 2.3); not retained. Table 1 mean 5.59 g/dL = 55.9 g/L (95% CI 5.07-6.12 g/dL).",
      source_name = "serum protein concentration"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 14L,
    n_studies = 1L,
    n_concentrations = 96L,
    age_range = "Adults over 18 years; Table 1 mean 44 years (95% CI 33.6-54.4)",
    weight_median = "60.0 kg (IQR 55.0-67.0)",
    sex_female_pct = 42.9,
    race_ethnicity = "Colombian (single centre; not tabulated)",
    disease_state = "Post-chemotherapy febrile neutropenia (ANC < 1000/uL with fever) in haematologic malignancy: myeloid leukaemia (n = 6), lymphoid leukaemia (n = 5), non-Hodgkin lymphoma (n = 3). Excluded: acute kidney failure, eGFR < 60 mL/min/1.73 m^2, Child-Pugh B/C hepatic failure, diabetes, heart failure, hypothyroidism, pregnancy.",
    dose_range = "1 g IV every 12 h as a 2-4 h infusion; rich sampling (1, 2, 4, 6, 8, 10 h after the start of the infusion and 30 min before the next dose) 48 h after therapy start",
    regions = "Colombia (Instituto Nacional de Cancerologia, Bogota)",
    renal_function = "CKD-EPI eGFR mean 120.3 mL/min/1.73 m^2 (95% CI 109.9-130.7); serum creatinine mean 0.582 mg/dL (Table 1)",
    co_medication = "Cefepime, meropenem or piperacillin/tazobactam",
    notes = "Prospective observational study; Monolix 2019R2 SAEM. Albumin mean 3.12 g/dL; body surface area median 1.64 m^2 (Table 1)."
  )

  ini({
    # Structural parameters: Table 2, 'Final Model (RSE%)' column.
    lcl <- log(5.2); label("Clearance at CRCL = 144 mL/min/1.73 m^2 (L/h)") # Table 2 'CL: theta0 (L/h)' = 5.2 (RSE 5.94%)
    lvc <- log(21.22); label("Central volume of distribution V1 (L)") # Table 2 'V1 (L)' = 21.22 (RSE 7.28%)
    lq <- log(4.99); label("Intercompartmental clearance (L/h)") # Table 2 'Q (L/h)' = 4.99 (RSE 21.6%)
    lvp <- log(28.28); label("Peripheral volume of distribution V2 (L)") # Table 2 'V2 (L)' = 28.28 (RSE 13.5%)

    # Equation (2): CL = theta0 * (eGFR/144)^theta1
    cov_crcl_cl <- 0.62; label("Power exponent on (CRCL/144) for CL (unitless)") # Table 2 'Cl: theta1' = 0.62 (RSE 35.3%)

    # Between-subject variability. Table 2 heads the rows omega^2 (%), but
    # Monolix reports omega as the SD of the log-normal eta and the
    # Discussion compares 22.3% with CV% values of other models; read as
    # omega SD = 0.223 etc. Covariance CL-V1 = 0.62 * 0.223 * 0.223.
    etalcl + etalvc ~ c(0.049729, 0.030834, 0.049729) # Table 2 'omegaCL' 22.3, 'omegaV1' 22.3, 'rho V1-Cl' 0.62
    etalq ~ 0.588289 # Table 2 'omegaQ' 76.7 -> 0.767^2

    # Residual error, Equation (1): ln(y) = ln(f) * (1 + b * eps), i.e. a
    # proportional error on the natural-log concentration.
    propSd <- 0.025; label("Proportional residual SD on the ln(concentration) scale, multiplying ln(f) (fraction)") # Table 2 'b' = 0.025 (RSE 9.5%)
  })
  model({
    cl <- exp(lcl + etalcl) * (CRCL / 144)^cov_crcl_cl
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L: central/vc is mg/L.
    Cc <- central / vc
    # Monolix lognormal observation with a 'proportional' error model applies
    # g = b * ln(f) on the log scale (Equation 1): lnorm(NA) + propT() is
    # ln(y) = ln(f) + propSd * ln(f) * eps.
    Cc ~ lnorm(NA) + propT(propSd)
  })
}
