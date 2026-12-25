Busker_2022_temozolomide <- function() {
  description <- "Two-compartment (plasma + CSF) population PK model for oral metronomic temozolomide in children with malignant CNS tumors (Busker 2022). First-order absorption into the central (plasma) compartment, first-order elimination; drug enters the CSF compartment (volume fixed to 90 mL) by an inter-compartmental clearance Q and returns to plasma through one transit compartment with rate constant KTR on both legs. Clearance scales linearly with body surface area (BSA/0.98 m^2). IIV on CL only; combined proportional + additive residual error, separately for plasma and CSF."
  reference <- paste(
    "Busker S, Jaeger W, Poschner S, Mayr L, Al Jalali V, Gojo J,",
    "Azizi AA, Ullah S, Bilal M, El Tabei L, Fuhr U, Peyrl A. (2022).",
    "Pharmacokinetics of metronomic temozolomide in cerebrospinal fluid of",
    "children with malignant central nervous system tumors.",
    "Cancer Chemother Pharmacol 89(5):617-627.",
    "doi:10.1007/s00280-022-04424-4.",
    sep = " "
  )
  vignette <- "Busker_2022_temozolomide"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L (ug/mL)")

  covariateData <- list(
    BSA = list(
      description = "Body surface area (Mosteller)",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "BSA = sqrt(height (cm) * weight (kg) / 3600) (Table 1 footnote a; Methods cite Mosteller). Enters CL linearly: TVCL = theta1 * (BSA / 0.98), 0.98 m^2 being the cohort median (Results 'Population pharmacokinetic analysis'; Table 1).",
      source_name = "BSA"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Significant on CL in univariate screening (dOFV -15.8) but not retained: highly correlated with BSA (r 0.83-0.99), which was kept (Results).",
      source_name = "weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Significant on CL in univariate screening (dOFV -21.7) but not retained in favour of the correlated BSA (Results).",
      source_name = "age"
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Significant on CL in univariate screening (dOFV -27.2) but not retained in favour of the correlated BSA (Results).",
      source_name = "height"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "temozolomide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "temozolomide", units = "mg", specimen = "plasma", verified = TRUE),
    csf = list(analyte = "temozolomide", units = "mg", specimen = "CSF", verified = TRUE),
    transit1 = list(
      analyte = "temozolomide",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 11L,
    n_studies = 1L,
    age_range = "4-14 years",
    age_median = "9.5 years (Table 1; the text says 9 years)",
    weight_range = "19.4-58 kg",
    weight_median = "26.65 kg",
    height_range = "101.3-163 cm",
    bsa_range = "0.77-1.62 m^2",
    bsa_median = "0.98 m^2",
    sex_female_pct = 27.3,
    race_ethnicity = "Not reported (single centre, Medical University of Vienna, Austria)",
    disease_state = "Recurrent medulloblastoma (n = 6) or recurrent ependymoma (n = 5) with leptomeningeal dissemination or its risk; all had an Ommaya reservoir, prior cranial radiotherapy, and concomitant intraventricular chemotherapy.",
    dose_range = "Oral temozolomide 24-77 mg/m^2/day, continuous metronomic schedule, until progression.",
    regions = "Austria",
    notes = "Demographics from Busker 2022 Table 1. 28 plasma and 64 CSF temozolomide concentrations (HPLC-UV, LLOQ 5 ng/mL in both matrices); CSF drawn from the Ommaya reservoir. NONMEM 7.4.2, FOCE-I."
  )

  ini({
    # Fixed effects: Table 2 'Point estimate' column.
    lka <- log(9.64); label("First-order absorption rate constant Ka (1/h)") # Table 2 Ka = 9.64 1/h (RSE 13.33%)
    lcl <- log(3.29); label("Clearance CL at BSA 0.98 m^2 (L/h)") # Table 2 CL = 3.29 L/h (RSE 10.46%)
    lvc <- log(10.5); label("Central (plasma) volume of distribution Vc (L)") # Table 2 Vc = 10.5 L (RSE 15.82%)
    lv_csf <- fixed(log(0.09)); label("CSF volume of distribution VCSF (L)") # Table 2 VCSF = 0.09 L FIXED; Methods: 90 mL from 3 mL/kg (children) / 2 mL/kg (adolescents)
    lq_csf <- log(0.0327); label("Inter-compartmental clearance from central to CSF Q (L/h)") # Table 2 Q = 0.0327 L/h (RSE 18.21%)
    lktr <- log(0.983); label("Transit rate constant from CSF to transit and from transit to central KTR (1/h)") # Table 2 KTR = 0.983 1/h (RSE 15.23%)
    lfdepot <- fixed(log(1)); label("Oral bioavailability F (unitless)") # Methods: 'A bioavailability of 1 was assumed'

    # IIV: exponential model on CL only (Results). Table 2 reports CV%;
    # omega^2 = log(1 + CV^2) = log(1 + 0.083^2) = 0.0068654.
    etalcl ~ 0.0068654 # Table 2 IIV CL = 8.3% CV

    # Residual error: combined proportional + additive per matrix. Table 2
    # prints NONMEM SIGMA variances (see vignette 'Residual-error scale');
    # SD = sqrt(variance).
    propSd <- 0.30183; label("Proportional residual SD, plasma (fraction)") # Table 2 'Proportional error, plasma' = 0.0911 (variance); sqrt(0.0911) = 0.30183
    addSd <- 0.26870; label("Additive residual SD, plasma (mg/L)") # Table 2 'Additive error, plasma' = 0.0722 (variance); sqrt(0.0722) = 0.26870
    propSd_Ccsf <- 0.35496; label("Proportional residual SD, CSF (fraction)") # Table 2 'Proportional error, CSF' = 0.126 (variance); sqrt(0.126) = 0.35496
    addSd_Ccsf <- 0.043589; label("Additive residual SD, CSF (mg/L)") # Table 2 'Additive error, CSF' = 0.0019 (variance); sqrt(0.0019) = 0.043589
  })

  model({
    # 1. Individual parameters. Covariate model (Results): TVCL = theta1 * (BSA / 0.98)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (BSA / 0.98)
    vc <- exp(lvc)
    v_csf <- exp(lv_csf)
    q_csf <- exp(lq_csf)
    ktr <- exp(lktr)

    # 2. ODE system (Fig 2): central -> CSF at Q; CSF -> transit -> central,
    # each step at KTR. The transit compartment has no volume.
    Cc <- central / vc
    Ccsf <- csf / v_csf
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl * Cc - q_csf * Cc + ktr * transit1
    d/dt(csf) <- q_csf * Cc - ktr * csf
    d/dt(transit1) <- ktr * csf - ktr * transit1

    # 3. Bioavailability
    f(depot) <- exp(lfdepot)

    # 4. Observations: combined error, plasma and CSF
    Cc ~ add(addSd) + prop(propSd)
    Ccsf ~ add(addSd_Ccsf) + prop(propSd_Ccsf)
  })
}
