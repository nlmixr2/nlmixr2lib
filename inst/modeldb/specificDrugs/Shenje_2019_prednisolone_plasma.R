Shenje_2019_prednisolone_plasma <- function() {
  description <- paste(
    "One-compartment population PK model with first-order oral absorption for",
    "prednisolone in plasma after a single 120 mg oral dose in adults with",
    "tuberculous pericarditis undergoing pericardiocentesis (Shenje 2019,",
    "IMPI PK sub-study). Fitted independently of the pericardial fluid model",
    "(see companion Shenje_2019_prednisolone_pericardial) by MLEM in ADAPT 5",
    "with log-normal inter-individual variability; residual error was not",
    "reported and is carried as fixed(0). No covariates."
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
    central = list(analyte = "prednisolone", units = "mg", specimen = "plasma", verified = TRUE)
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
      "patients. Intensive sampling at 0, 0.5, 1, 2, 3, 5, 8 and 24 h",
      "(LC-MS/MS, calibration range 1.95-1000 ng/mL with validated 5-fold",
      "dilution). Treatment-arm baseline medians (range): CD4 139 (42-874)",
      "cells/mm^3, plasma creatinine 65 (43-97) umol/L, plasma globulin 55",
      "(36-56) g/L, pericardial total protein 66 (55-70) g/L, pericardial ADA",
      "51 (25.9-119.4) U/L. Fitted in ADAPT 5 (MLEM) with log-normal",
      "between-subject variability."
    )
  )

  ini({
    # Shenje 2019 Table 3 ('Plasma' columns) reports the ADAPT 5 MLEM
    # population arithmetic mean m and standard deviation s of each log-normal
    # parameter (confirmed by Section 3.2 computing %CV = s / m = 99.59% for
    # pericardial Ka). For a log-normal distribution with arithmetic mean m and
    # SD s, the log-scale median is log(m / sqrt(1 + (s/m)^2)) and the
    # log-scale variance is log(1 + (s/m)^2).
    # Dosing was oral with no bioavailability term estimated, so CL and V are
    # apparent (CL/F and V/F).
    lcl <- log(17.2 / sqrt(1 + (7.86 / 17.2)^2)); label("Apparent plasma clearance CL/F (L/h)") # Table 3 Plasma: Clearance mean 17.2, SD 7.86 L/h
    lvc <- log(37.6 / sqrt(1 + (1.54 / 37.6)^2)); label("Apparent plasma volume of distribution V/F (L)") # Table 3 Plasma: Volume of distribution mean 37.6, SD 1.54 L
    lka <- log(0.693 / sqrt(1 + (0.039 / 0.693)^2)); label("First-order absorption rate constant into plasma Ka (1/h)") # Table 3 Plasma: Absorption constant mean 0.693, SD 0.039 1/h

    # IIV: diagonal (no off-diagonal covariances reported in Table 3);
    # omega^2 = log(1 + (SD / Mean)^2).
    etalcl ~ log(1 + (7.86 / 17.2)^2) # Table 3 Plasma: Clearance SD 7.86 on mean 17.2 L/h (CV 45.70%)
    etalvc ~ log(1 + (1.54 / 37.6)^2) # Table 3 Plasma: Volume SD 1.54 on mean 37.6 L (CV 4.10%)
    etalka ~ log(1 + (0.039 / 0.693)^2) # Table 3 Plasma: Absorption constant SD 0.039 on mean 0.693 1/h (CV 5.63%)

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
