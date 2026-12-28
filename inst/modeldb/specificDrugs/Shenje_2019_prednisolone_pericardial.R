Shenje_2019_prednisolone_pericardial <- function() {
  description <- paste(
    "One-compartment population PK model with first-order oral absorption for",
    "prednisolone in pericardial fluid after a single 120 mg oral dose in",
    "adults with tuberculous pericarditis undergoing pericardiocentesis",
    "(Shenje 2019, IMPI PK sub-study). Fitted independently of the plasma",
    "model (see companion Shenje_2019_prednisolone_plasma) by MLEM in ADAPT 5",
    "with log-normal inter-individual variability; the slow absorption rate",
    "constant (mean 0.0735 1/h, half-life 9.43 h, CV 99.6%) captures delayed",
    "pericardial penetration and system hysteresis relative to plasma.",
    "Residual error was not reported and is carried as fixed(0). No covariates."
  )
  reference <- paste(
    "Shenje J, Gumbo T, Wiesner L, Ntsekhe M, Mayosi B, Ross I.",
    "Detectable prednisolone is delayed in pericardial fluid, compared with",
    "plasma of patients with tuberculous pericarditis: A pilot study.",
    "Int J Cardiol Heart Vasc. 2019;22:105-110.",
    "doi:10.1016/j.ijcha.2018.12.008"
  )
  vignette <- "Shenje_2019_prednisolone"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "prednisolone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "prednisolone", units = "mg", specimen = "pericardial fluid", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "24.0-58.8 years (treatment arm); 24-59 years (all 10 enrolled)",
    age_median = "31 years (treatment arm); 30 years (all 10 enrolled)",
    weight_range = "52-72 kg (treatment arm); 40-82 kg (all 10 enrolled)",
    weight_median = "66 kg (treatment arm); 60 kg (all 10 enrolled)",
    sex_female_pct = 60,
    disease_state = "Adults with tuberculous pericarditis (3/5 definite AFB-positive, 2/5 probable; 3/5 HIV co-infected, 0/5 on HAART at enrolment) requiring pericardiocentesis for large pericardial effusion",
    dose_range = "120 mg single oral dose under supervision after pericardiocentesis (median 1.81 mg/kg, range 1.67-2.31 mg/kg)",
    regions = "South Africa (Cape Town, tertiary hospital; IMPI trial NCT00810849)",
    notes = paste(
      "IMPI trial PK sub-study (Table 1 and Supplementary Material 1). Ten",
      "patients were enrolled (5 randomized to 120 mg oral prednisolone and 5",
      "to placebo); placebo samples were all below the limit of detection, so",
      "the compartmental PK fit is based on the 5 prednisolone-treated",
      "patients. Pericardial fluid was sampled via an indwelling pigtail",
      "catheter left in the pericardial space for 24 h at 0, 0.5, 1, 2, 3, 5,",
      "8 and 24 h (LC-MS/MS cross-validated in blank pericardial fluid,",
      "calibration range 1.95-1000 ng/mL with validated 5-fold dilution).",
      "Treatment-arm baseline medians (range): CD4 139 (42-874) cells/mm^3,",
      "plasma creatinine 65 (43-97) umol/L, plasma globulin 55 (36-56) g/L,",
      "pericardial total protein 66 (55-70) g/L, pericardial ADA 51",
      "(25.9-119.4) U/L. Fitted in ADAPT 5 (MLEM) with log-normal",
      "between-subject variability."
    )
  )

  ini({
    # Shenje 2019 Table 3 ('Pericardial fluid' columns) reports the ADAPT 5
    # MLEM population arithmetic mean m and standard deviation s of each
    # log-normal parameter (Section 3.2 explicitly states CV = 0.0732 / 0.0735
    # = 99.59% for pericardial Ka). For a log-normal distribution with
    # arithmetic mean m and SD s, the log-scale median is
    # log(m / sqrt(1 + (s/m)^2)) and the log-scale variance is
    # log(1 + (s/m)^2).
    # Dosing was oral with no bioavailability term estimated, so CL and V are
    # apparent (CL/F and V/F) for the independently fitted pericardial fluid
    # compartment.
    lcl <- log(13.7 / sqrt(1 + (0.483 / 13.7)^2)); label("Apparent pericardial fluid clearance CL/F (L/h)") # Table 3 Pericardial fluid: Clearance mean 13.7, SD 0.483 L/h
    lvc <- log(25.7 / sqrt(1 + (1.58 / 25.7)^2)); label("Apparent pericardial fluid volume of distribution V/F (L)") # Table 3 Pericardial fluid: Volume of distribution mean 25.7, SD 1.58 L
    lka <- log(0.0735 / sqrt(1 + (0.0732 / 0.0735)^2)); label("First-order absorption rate constant into pericardial fluid Ka (1/h)") # Table 3 Pericardial fluid: Absorption constant mean 0.0735, SD 0.0732 1/h

    # IIV: diagonal (no off-diagonal covariances reported in Table 3);
    # omega^2 = log(1 + (SD / Mean)^2).
    etalcl ~ log(1 + (0.483 / 13.7)^2) # Table 3 Pericardial fluid: Clearance SD 0.483 on mean 13.7 L/h (CV 3.53%)
    etalvc ~ log(1 + (1.58 / 25.7)^2) # Table 3 Pericardial fluid: Volume SD 1.58 on mean 25.7 L (CV 6.15%)
    etalka ~ log(1 + (0.0732 / 0.0735)^2) # Table 3 Pericardial fluid: Absorption constant SD 0.0732 on mean 0.0735 1/h (CV 99.59%)

    # Residual error: not reported anywhere in Shenje 2019 or its supplements.
    propSd <- fixed(0); label("Proportional residual error; not published (fraction)") # Not reported in Shenje 2019 or its supplements
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg divided by volume in L yields concentration in mg/L (ug/mL).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
