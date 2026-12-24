Barreto_2023_meropenem <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order elimination for",
    "intravenously infused meropenem in critically ill adults without",
    "stage II or higher acute kidney injury (Barreto 2023; development",
    "cohort of 19 richly sampled patients, Monolix). Clearance (11.5 L/h at",
    "the reference) is proportional to the time-varying 2021 CKD-EPI",
    "creatinine-cystatin C eGFR in absolute mL/min normalised to",
    "120 mL/min; central volume (18.2 L) is proportional to time-varying",
    "body weight normalised to 70 kg; peripheral volume fixed at 137.4 L.",
    "Log-normal between-subject variability on clearance, central volume and",
    "intercompartmental clearance; proportional residual error."
  )
  reference <- paste(
    "Barreto EF, Chang J, Rule AD, Mara KC, Meade LA, Paul J, Jannetto PJ,",
    "Athreya AP, Scheetz MH (2023). Impact of Various",
    "Estimated Glomerular Filtration Rate Equations on the Pharmacokinetics",
    "of Meropenem in Critically Ill Adults. Critical Care Explorations",
    "5(12):e1011. doi:10.1097/CCE.0000000000001011.",
    "Parameter estimates from Table 4; the eGFR equation from Table 3 and",
    "Supplemental Table S2."
  )
  vignette <- "Barreto_2023_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "meropenem", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight, time-varying",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Modelled as a time-dependent covariate on the central volume,",
        "'standardized to a 70-kg adult' (Methods). Table 2 weight at",
        "meropenem initiation in the development cohort: median 76 kg",
        "(IQR 62-93). The paper prints no weight coefficient; the effect is",
        "encoded as the linear ratio WT / 70 (see the vignette's Assumptions",
        "and deviations for why a fixed unit exponent is the reading the",
        "paper supports)."
      ),
      source_name = "weight"
    ),
    CRCL = list(
      description = paste(
        "Estimated glomerular filtration rate by the 2021 race-free CKD-EPI",
        "creatinine-cystatin C equation, de-indexed to absolute mL/min",
        "(eGFR in mL/min/1.73 m^2 multiplied by BSA / 1.73), time-varying"
      ),
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source name '2021 CKD-EPI eGFRCr-CysC (mL/min)', selected over the",
        "Cockcroft-Gault, 2012/2021 CKD-EPI creatinine, 2012 CKD-EPI cystatin",
        "C and 2012 combined equations in both mL/min/1.73 m^2 and mL/min",
        "(Table 3: BICc 446). Equation in Supplemental Table S2:",
        "135 * min(Scr/K, 1)^a * max(Scr/K, 1)^-0.544 *",
        "min(Scys/0.8, 1)^-0.323 * max(Scys/0.8, 1)^-0.778 * 0.9961^Age *",
        "0.963 [if female], K = 0.7 female / 0.9 male, a = -0.219 female /",
        "-0.144 male, Scr in mg/dL and Scys in mg/L, then multiplied by",
        "BSA / 1.73 m^2. The BSA formula is not stated. Modelled as a",
        "time-dependent covariate 'standardized to normal adult kidney",
        "function at 120 mL/min' (Methods). Development-cohort mean 67 +/- 29",
        "mL/min at the first value (Table 3). The paper prints no eGFR",
        "coefficient; the effect is encoded as the linear ratio CRCL / 120",
        "(see the vignette's Assumptions and deviations)."
      ),
      source_name = "eGFRcr-cysC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 19L,
    n_studies = 1L,
    age_range = "median 68 years (IQR 49-78); adults >= 18 years",
    weight_range = "median 76 kg (IQR 62-93) at meropenem initiation",
    sex_female_pct = 100 * 8 / 19,
    race_ethnicity = "Non-Hispanic White 95% (18 of 19)",
    disease_state = paste(
      "Critically ill adults in an ICU treated with intravenous meropenem",
      "for at least 24 h at a consistent dose and interval; sepsis in 68%,",
      "vasopressors in 68%, invasive mechanical ventilation in 37%; APACHE III",
      "median 97 (IQR 88-142), SOFA median 10 (4-12). Excluded: stage II or",
      "higher (or recovering) acute kidney injury, kidney replacement therapy",
      "and ECMO at meropenem initiation."
    ),
    renal_function = paste(
      "Serum creatinine median 1.1 mg/dL (IQR 0.6-1.3), cystatin C median",
      "1.6 mg/L (0.9-2.1) at meropenem initiation (Table 2). 2021 CKD-EPI",
      "eGFRcr-cysC 67 +/- 29 mL/min (mean +/- SD, Table 3)."
    ),
    dose_range = paste(
      "Meropenem 0.5 g (16 patients), 1 g (2) or 2 g (1) every 6 h (11) or",
      "8 h (8) as 30-minute intravenous infusions (Table 2); no extended",
      "infusions."
    ),
    regions = "United States (Mayo Clinic, Rochester, MN).",
    notes = paste(
      "Prospective single-centre study, 2021-2022 (development cohort; 72",
      "serum concentrations, up to five samples around one dose). A",
      "separate opportunistically sampled cohort of 32 patients (2018-2021,",
      "86 concentrations) qualified the model with the development",
      "estimates as a Bayesian prior; this file packages the development",
      "(final) model of Table 4. Total meropenem by LC-MS/MS, LLOQ 0.5 mg/L."
    )
  )

  ini({
    # Structural parameters -- Table 4 'Value' column (final model,
    # richly sampled development cohort).
    lcl <- log(11.5); label("Clearance at CRCL = 120 mL/min (L/h)")                         # Table 4 CL = 11.5 (SE 1.31, RSE 11.4%)
    lvc <- log(18.2); label("Central volume of distribution at WT = 70 kg (L)")             # Table 4 V1 = 18.2 (SE 3.48, RSE 19.2%)
    lq <- log(4.2); label("Intercompartmental clearance (L/h)")                             # Table 4 Q = 4.2 (SE 1.35, RSE 32.4%)
    lvp <- fixed(log(137.4)); label("Peripheral volume of distribution (L)")                # Table 4 V2 = 137.4, footnote 'Fixed value based on population estimate'

    # Between-subject variability. Table 4 prints Monolix standard deviations
    # of the random effects (omega); variances are omega^2.
    etalcl ~ 0.1849 # Table 4 omega_CL = 0.43 (SE 0.09); 0.43^2
    etalvc ~ 0.3721 # Table 4 omega_V1 = 0.61 (SE 0.15); 0.61^2
    etalq ~ 0.5041 # Table 4 omega_Q = 0.71 (SE 0.52); 0.71^2

    # Residual error. Table 4 'Error model parameters' b = 0.25 (SE 0.033);
    # Monolix proportional error y = f + b * f * e.
    propSd <- 0.25; label("Proportional residual error (fraction)")                         # Table 4 b = 0.25 (RSE 12.8%)
  })

  model({
    # 1. Individual PK parameters. Clearance scales with time-varying eGFR
    # normalised to 120 mL/min and the central volume with time-varying
    # weight normalised to 70 kg (Methods); both enter as linear ratios.
    cl <- exp(lcl + etalcl) * (CRCL / 120)
    vc <- exp(lvc + etalvc) * (WT / 70)
    q <- exp(lq + etalq)
    vp <- exp(lvp)

    # 2. Micro-constants.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment disposition with first-order elimination; doses are
    # 30-minute intravenous infusions into the central compartment.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Observation. Total serum meropenem in mg/L, proportional error.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
