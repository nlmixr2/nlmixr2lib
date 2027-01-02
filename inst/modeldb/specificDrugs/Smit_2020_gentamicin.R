Smit_2020_gentamicin <- function() {
  description <- paste(
    "Two-compartment IV population PK model for gentamicin in real-world",
    "overweight and obese hospitalized adults (ward and ICU) with varying",
    "body weight and renal function, pooled with morbidly obese and non-obese",
    "adults with normal renal function (Smit 2020). Clearance scales linearly",
    "with BSA-de-indexed CKD-EPI eGFR (reference 74 mL/min) and is reduced by",
    "24.9% during ICU admission; central volume scales linearly with total",
    "body weight (reference 70 kg). Correlated log-normal IIV on clearance",
    "and central volume; combined additive and proportional residual error."
  )
  reference <- paste(
    "Smit C, van Schip AM, van Dongen EPA, Bruggemann RJM, Becker ML,",
    "Knibbe CAJ. Dose recommendations for gentamicin in the real-world",
    "obese population with varying body weight and renal (dys)function.",
    "J Antimicrob Chemother. 2020;75(11):3286-3292.",
    "doi:10.1093/jac/dkaa312"
  )
  vignette <- "Smit_2020_gentamicin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Gentamicin is administered intravenously (30-min IV infusion in the
  # prospective AMIGO cohort and dose simulations) directly into `central`.
  # Concentrations were measured in serum (clinical TDM cohorts; Abstract and
  # Methods).
  compartmentData <- list(
    central = list(analyte = "gentamicin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "gentamicin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "BSA-de-indexed CKD-EPI estimated glomerular filtration rate",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "RAW, NOT BSA-normalized (mL/min, not mL/min/1.73 m^2). Computed as",
        "indexed 2009 creatinine CKD-EPI eGFR (mL/min/1.73 m^2) * BSA / 1.73",
        "using Mosteller BSA = sqrt(TBW * HT / 3600) (Methods; Tables S1 and",
        "S2). Time-varying with backward interpolation in the clinical dataset.",
        "Training dataset median 77.3 mL/min (range 6.0-215.6; Table 1).",
        "Enters CL linearly with reference 74 mL/min: TVCL * (CRCL / 74)",
        "(Table 2)."
      ),
      source_name = "CKD-EPI_di"
    ),
    DIS_CRITILL = list(
      description = "ICU admission status",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not admitted to ICU)",
      notes = paste(
        "1 = admitted to the intensive care unit, 0 = not admitted to ICU",
        "(ward patient or AMIGO prospective volunteer). Time-varying with",
        "forward interpolation in the clinical dataset (Methods). 70 of 542",
        "(13%) training-dataset individuals were admitted to ICU during",
        "gentamicin treatment (Table 1). Enters CL multiplicatively as",
        "0.751^DIS_CRITILL (24.9% CL reduction during ICU admission; Table 2)."
      ),
      source_name = "ICU"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Training dataset median 90.0 kg (range 53.3-220.5 kg; Table 1).",
        "Enters central volume V1 linearly with reference 70 kg:",
        "TVV1 * (WT / 70), exponent fixed to 1 after an estimated power",
        "exponent of 0.91 gave an equivalent fit (OFV +0.45, P > 0.05;",
        "Results and Table 2)."
      ),
      source_name = "TBW"
    )
  )

  # Screened in the Smit 2020 covariate analysis (Methods and Results; Tables
  # S1 and S2) but not retained in the final model; documentation only.
  covariatesDataExcluded <- list(
    LBM = list(
      description = "Lean body weight (Janmahasatian formula)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis (Table 1 median 62.1 kg, range 36.7-98.5; Table S1); not retained in final model.",
      source_name = "LBW"
    ),
    ABW = list(
      description = "Adjusted body weight, IBW + 0.4 * (TBW - IBW) with Devine IBW",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis (Table 1 median 78.1 kg, range 50.4-135.4; Table S1); not retained in final model.",
      source_name = "ABW"
    ),
    BSA = list(
      description = "Body surface area (Mosteller formula)",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Used to de-index CKD-EPI eGFR as CKD-EPI * BSA / 1.73 (Table 1 median 2.1 m^2, range 1.6-3.1; Table S1); not retained as an independent covariate.",
      source_name = "BSA"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying covariate screened in covariate analysis (Table 1 median 96 umol/L, range 24-763); de-indexed CKD-EPI retained instead.",
      source_name = "Serum creatinine"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis (Table 1 median 69.5 years, range 19.0-94.0); not retained as an independent covariate beyond CKD-EPI.",
      source_name = "Age"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened in covariate analysis (Table 1: 347 male / 195 female, 36.0% female); not retained as an independent covariate beyond CKD-EPI.",
      source_name = "Gender"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 542L,
    n_studies = 2L,
    n_concentrations = 1187L,
    age_range = "19.0-94.0 years",
    age_median = "69.5 years",
    weight_range = "53.3-220.5 kg",
    weight_median = "90.0 kg",
    bmi_range = "18.2-65.1 kg/m^2",
    bmi_median = "29.3 kg/m^2",
    sex_female_pct = 36.0,
    disease_state = paste(
      "Real-world hospitalized overweight and obese adults (BMI >= 25 kg/m^2;",
      "70/542 [13%] admitted to ICU; renal replacement therapy excluded) from",
      "St. Antonius Hospital TDM EHR data (n = 514), pooled with prospective",
      "non-obese (n = 8) and morbidly obese (n = 20) adults with normal renal",
      "function from the AMIGO trial (Smit 2019)."
    ),
    dose_range = paste(
      "Training dataset median 360 mg (IQR 280-440 mg), 4.3 mg/kg",
      "(IQR 3.1-5.1 mg/kg); IV infusion (30 min in AMIGO and dose simulations)."
    ),
    regions = paste(
      "The Netherlands (training: St. Antonius Hospital, Nieuwegein/Utrecht;",
      "external validation: Spaarne Gasthuis, Haarlem)"
    ),
    renal_function = paste(
      "Indexed CKD-EPI median 63.1 (range 5.1-141.7) mL/min/1.73 m^2;",
      "de-indexed CKD-EPI median 77.3 (range 6.0-215.6) mL/min;",
      "serum creatinine median 96 (range 24-763) umol/L (Table 1)."
    ),
    notes = paste(
      "Demographics from Smit 2020 Table 1 (training dataset: 347 male / 195",
      "female, 64% male; 1187 serum samples, median 1 [IQR 1-2] per individual;",
      "194 [16%] < LLOQ of 0.4 mg/L handled with M3 method; NONMEM v7.4.3",
      "Laplacian ADVAN3). Externally validated on 208 patients (321 samples,",
      "61 [19%] < LLOQ of 0.5 mg/L; weight 68.6-180.4 kg, indexed CKD-EPI",
      "5.3-130.0 mL/min/1.73 m^2; MPE -0.39 mg/L, rRMSE 76.6%)."
    )
  )

  ini({
    # Structural PK parameters (Smit 2020 Table 2, final model)
    lcl <- log(3.53); label("Clearance at de-indexed CKD-EPI = 74 mL/min, non-ICU (L/h)") # Table 2: TVCL = 3.53 L/h (RSE 2.7%)
    lvc <- log(16.6); label("Central volume of distribution at WT = 70 kg (L)") # Table 2: TVV1 = 16.6 L (RSE 5.2%)
    lq <- log(1.48); label("Intercompartmental clearance (L/h)") # Table 2: Q = 1.48 L/h (RSE 14.3%)
    lvp <- log(13.4); label("Peripheral volume of distribution (L)") # Table 2: V2 = 13.4 L (RSE 7.6%)

    # Covariate effects (Smit 2020 Table 2, Methods, and Results)
    cov_crcl_cl <- fixed(1); label("Power exponent of (CRCL/74) on CL (unitless)") # Table 2 & Methods: linear relationship of CL with de-indexed CKD-EPI (exponent 1)
    cov_dis_critill_cl <- 0.751; label("Multiplicative factor on CL for ICU admission (unitless)") # Table 2: F_IC = 0.751 (RSE 5.7%)
    cov_wt_vc <- fixed(1); label("Power exponent of (WT/70) on Vc (unitless)") # Table 2 & Results: exponent on TBW/70 set to 1 (estimated 0.91, OFV +0.45)

    # Inter-individual variability (Table 2 footnotes b and c:
    # CV% = sqrt(exp(omega^2) - 1), so omega^2 = log(1 + CV^2);
    # covariance IIV CL-V1 = 0.074 on the omega scale, correlation r = 0.666).
    etalcl + etalvc ~ c(
      log(1 + 0.363^2),
      0.074, log(1 + 0.324^2)
    ) # Table 2: IIV CL 36.3% (RSE 6.2%); covariance IIV CL-V1 0.074; IIV V1 32.4% (RSE 14.4%)

    # Residual error (Table 2 footnotes d and e: proportional error shown as sigma)
    propSd <- 0.306; label("Proportional residual error (fraction)") # Table 2: proportional error = 0.306 (RSE 4.0%)
    addSd <- 0.253; label("Additive residual error (mg/L)") # Table 2: additive error = 0.253 mg/L (RSE 7.4%)
  })

  model({
    # Individual PK parameters (Smit 2020 Table 2)
    cl <- exp(lcl + etalcl) * (CRCL / 74)^cov_crcl_cl * cov_dis_critill_cl^DIS_CRITILL
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L -> serum concentration in mg/L
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
