Chykharivska_2025_levetiracetam <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption, no lag time,",
    "linear elimination, and proportional residual error for levetiracetam (LEV) in",
    "hospitalized adult seizure patients (Chykharivska 2025). Apparent volume of",
    "distribution (V/F) scales as a power function of body surface area (BSA,",
    "reference 1.8 m^2), apparent plasma clearance (CL/F) scales as a power function",
    "of Cockcroft-Gault creatinine clearance (CRCL, reference 95.5 mL/min), and",
    "extravascular bioavailability (F) is held at 1 (estimated at 0.94 prior to",
    "fixing). Fit in Monolix Suite 2020R1 to 162 serum concentrations from 143",
    "adults receiving intravascular or extravascular levetiracetam."
  )
  reference <- paste(
    "Chykharivska A, Kagan L, Wagner M, Brunetti L.",
    "Real-world interpatient variability in the pharmacokinetics of levetiracetam.",
    "Fundam Clin Pharmacol. 2025;39(2):e13059.",
    "doi:10.1111/fcp.13059"
  )
  vignette <- "Chykharivska_2025_levetiracetam"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "levetiracetam",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "levetiracetam",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline value; enters V/F as (BSA / 1.8)^cov_bsa_vc per the final-model",
        "equation in Section 3.2 (Table 1 cohort median is 1.81 m^2, range",
        "1.31-2.51 m^2; the printed equation divisor 1.8 m^2 is used verbatim).",
        "The specific BSA equation (e.g., DuBois or Mosteller) is not stated in",
        "the paper."
      ),
      source_name = "BSA"
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Calculated using the Cockcroft-Gault equation with actual serum",
        "creatinine and actual body weight (Methods Section 2.3; Table 1",
        "footnote c). Raw mL/min, not normalized to 1.73 m^2. Enters CL/F as",
        "(CRCL / 95.5)^cov_crcl_cl per the final-model equation in Section 3.2",
        "(Table 1 cohort median is 96 mL/min, range 18-377 mL/min; the printed",
        "equation divisor 95.5 mL/min is used verbatim)."
      ),
      source_name = "CrCL"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 143L,
    n_observations = 162L,
    n_studies = 1L,
    age_range = "19-95 years",
    age_median = "63 years",
    weight_range = "34.4-151.3 kg",
    weight_median = "73 kg",
    bsa_range = "1.31-2.51 m^2",
    bsa_median = "1.81 m^2",
    bmi_range = "12.6-52.2 kg/m^2",
    bmi_median = "26 kg/m^2",
    sex_female_pct = 46.2,
    renal_function = paste(
      "Cockcroft-Gault CrCL median 96 mL/min (range 18-377 mL/min); serum",
      "creatinine median 0.71 mg/dL (range 0.18-2.22 mg/dL); patients with",
      "serum creatinine > 2.5 mg/dL excluded"
    ),
    hepatic_function = paste(
      "ALT median 18 U/L (6-133), AST median 21 U/L (7-97), albumin median",
      "3.8 g/dL (0.69-4.2), total bilirubin median 0.42 mg/dL (0.16-3.8);",
      "patients with ALT > 120 U/L and AST > 168 U/L excluded"
    ),
    disease_state = "Hospitalized adult patients with seizures receiving levetiracetam",
    dose_range = paste(
      "250-2000 mg twice daily administered intravascularly (n = 64) or",
      "extravascularly via oral, gastric, or nasogastric tube (n = 79 in",
      "Table 1; n = 78 in Results Section 3.1 text)"
    ),
    regions = "USA (New Jersey; Robert Wood Johnson University Hospital Somerset, Jan 2017 - Mar 2021)",
    notes = paste(
      "Baseline demographics from Chykharivska 2025 Table 1 and Section 3.1",
      "(143 patients: 77 male, 66 female; 162 serum samples, mean 1.1 samples",
      "per patient, range 1-5; 36 obese patients with BMI >= 30 kg/m^2).",
      "Screened covariates not retained in the final model: age, sex, obesity,",
      "total body weight, height, BMI, adjusted body weight, ideal body weight,",
      "lean body weight (Boer equation), extra fat mass, serum creatinine,",
      "concomitant enzyme-inducing AEDs (phenytoin, carbamazepine,",
      "oxcarbazepine, phenobarbital), concomitant valproic acid, serum albumin,",
      "AST, ALT, and total bilirubin."
    )
  )

  ini({
    # Structural PK parameters (Chykharivska 2025 Table 2 and Section 3.2 equations)
    lka     <- log(2.31);     label("First-order absorption rate constant (1/h)")                 # Table 2 & Section 3.2 Eq 1: Ka = 2.31 h^-1 (RSE 51.2%)
    lvc     <- log(29.4);     label("Apparent volume of distribution at BSA 1.8 m^2 (L)")         # Table 2 & Section 3.2 Eq 2: V/F = 29.4 L (RSE 8.67%)
    lcl     <- log(2.04);     label("Apparent plasma clearance at CrCL 95.5 mL/min (L/h)")        # Section 3.2 Eq 3 & Discussion: CL/F = 2.04 L/h (RSE 31.6%; Table 2 prints 'mL/min' typo)
    lfdepot <- fixed(log(1)); label("Extravascular bioavailability (fraction)")                   # Section 3.2 text: F estimated at 0.94, set to 1 given proximity

    # Covariate effects (Table 2 and Section 3.2 equations)
    cov_bsa_vc  <- 0.46;        label("Power exponent of BSA on apparent volume (unitless)")        # Table 2 & Section 3.2 Eq 2: beta_V_BSA = 0.46 (RSE 65.3%)
    cov_crcl_cl <- 0.42;        label("Power exponent of CrCL on apparent clearance (unitless)")    # Table 2 & Section 3.2 Eq 3: beta_CL_CRCL = 0.42 (RSE 21.4%)

    # Inter-individual variability (Table 2; Monolix log-scale SD omega squared to variance)
    etalka ~ 4.4521                                                                               # Table 2: omega_Ka = 2.11 (RSE 27.1%), var = 2.11^2 = 4.4521
    etalvc ~ 0.2209                                                                               # Table 2: omega_V = 0.47 (RSE 26.9%), var = 0.47^2 = 0.2209
    etalcl ~ 0.1444                                                                               # Table 2: omega_CL = 0.38 (RSE 12.7%), var = 0.38^2 = 0.1444

    # Residual unexplained variability (Table 2 and Section 3.2: proportional error model)
    propSd <- 0.34;           label("Proportional residual error (fraction)")                     # Table 2: Residual error 'Cc' = 0.34 (RSE 10.4%)
  })

  model({
    # Individual PK parameters
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc) * (BSA / 1.8)^cov_bsa_vc
    cl <- exp(lcl + etalcl) * (CRCL / 95.5)^cov_crcl_cl

    # Micro-constant
    kel <- cl / vc

    # One-compartment ODEs (supports extravascular dosing to depot and IV dosing to central)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # Bioavailability
    f(depot) <- exp(lfdepot)

    # Observation and residual error (mg / L = ug / mL)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
