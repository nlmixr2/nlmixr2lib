Tong_2026b_vancomycin <- function() {
  description <- paste(
    "Two-compartment IV population PK model for vancomycin in adults receiving continuous renal",
    "replacement therapy (CRRT), fitted to routine-care data pooled with matched patients not on",
    "dialysis (Tong 2026, Ther Drug Monit). Body (renal) clearance scales with fat-free mass",
    "(fixed exponent 0.75), CKD-EPI 2021 eGFR and age; an additive CRRT clearance arm with its own",
    "IIV is switched on while CRRT is running. Central and peripheral volumes scale with fat-free",
    "mass (exponent 0.6). Combined proportional and additive residual error, both SDs inflated by a",
    "common factor (1 + 0.702) while on CRRT.",
    sep = " "
  )
  reference <- paste(
    "Tong DMH, Keizer RJ, Hughes JH. Improved Prediction of Vancomycin Pharmacokinetics in Patients",
    "Receiving Continuous Renal Replacement Therapy Using a Novel Population Model Validated With",
    "Real-World Data. Ther Drug Monit. 2026;48(6):780-788. doi:10.1097/FTD.0000000000001432.",
    "(Final NONMEM code in Supplemental Digital Content 1.)",
    sep = " "
  )
  vignette <- "Tong_2026b_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass, computed from sex, total body weight and height by the Janmahasatian (2005) formula",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size descriptor on CL and Q (fixed exponent 0.75) and on V1 and V2",
        "(exponent 0.6), normalised to 70 kg (Methods 'normalized to a standard weight of 70 kg';",
        "supplement code '(FFM/70)'). Supplied as a data column, as in the authors' $INPUT.",
        "Cohort median 60 kg (Table 1)."
      ),
      source_name = "FFM"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate by the CKD-EPI 2021 creatinine equation (age, sex, serum creatinine; no race term)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on the body-clearance arm, (CRCL/100)^0.841. Not capped (the paper",
        "reports that capping at 150 mL/min/1.73 m^2 worsened the fit). Serum creatinine drawn",
        "during CRRT or within 3 days after CRRT was excluded and the last valid value carried",
        "forward, so in CRRT patients this column reflects residual renal function. Time-varying",
        "(LOCF). Cohort median 47 mL/min/1.73 m^2 (Table 1)."
      ),
      source_name = "CKDEPI"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power covariate on the body-clearance arm, (AGE/55)^-0.4. Cohort median 62 years (Table 1).",
      source_name = "AGE"
    ),
    RRT_CRRT_ACTIVE = list(
      description = "CRRT-active indicator (1 while continuous renal replacement therapy is running, 0 otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no CRRT running)",
      notes = paste(
        "Time-varying: the dataset recorded CRRT session timing, and the individual-fit figures",
        "(Supplemental Figure S3) shade the CRRT periods. Gates the additive CRRT clearance arm",
        "(CL_CRRT = 1.025 * CRRT * exp(eta)) and inflates both residual SDs by (1 + ERRFAC).",
        "Modalities were CVVH, CVVHD and CVVHDF (mostly CVVHDF); modality was not estimable as a",
        "covariate."
      ),
      source_name = "CRRT"
    )
  )

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 2409,
    n_studies = 1,
    age_range = "18-100 years",
    age_median = "62 years",
    weight_range = "28-350 kg",
    weight_median = "89 kg",
    sex_female_pct = 37.4,
    disease_state = paste(
      "Hospitalised adults on vancomycin: 821 receiving CRRT (no intermittent hemodialysis) and",
      "1588 matched patients (same hospital and time of first dose) not on dialysis"
    ),
    dose_range = "Routine IV dosing; median 1250 mg (250-3000 mg) or 13.0 mg/kg (2.12-45.3 mg/kg) per dose",
    regions = "United States (91 sites)",
    renal_function = paste(
      "CKD-EPI eGFR median 47 (1.5-220) mL/min/1.73 m^2 overall; 24 (1.5-174.5) in CRRT and",
      "67 (2.1-220) in non-CRRT patients"
    ),
    fat_free_mass = "median 60 kg (22-120 kg)",
    n_training = 1685,
    n_test = 724,
    notes = paste(
      "Routine clinical care data from the InsightRX Nova precision-dosing platform. Model fitted",
      "to a 70% training set (1685 patients, 5084 concentrations) and evaluated on the 30% test",
      "set (Supplemental Table S1). 7264 serum vancomycin concentrations overall (2586 in CRRT",
      "patients). Demographics from Table 1; female share 902/2409."
    )
  )

  ini({
    # Structural parameters; typical values at FFM 70 kg, age 55 years,
    # CKD-EPI eGFR 100 mL/min/1.73 m^2.
    lcl <- log(4.225); label("Body (renal) clearance at FFM 70 kg, age 55 y, eGFR 100 mL/min/1.73 m^2 (L/h)") # Table 2 'CL' 4.225 L/h; supplement $THETA(1) 4.225
    lcl_hemodialysis <- log(1.025); label("Additive CRRT clearance arm, active while CRRT runs (L/h)") # Table 2 'CLCRRT' 1.025 L/h; supplement $THETA(6) 1.025
    lvc <- log(72.973); label("Central volume of distribution at FFM 70 kg (L)") # Table 2 'V1' 72.973 L; supplement $THETA(2) 72.973
    lq <- log(2.438); label("Intercompartmental clearance at FFM 70 kg (L/h)") # Table 2 'Q' 2.438 L/h; supplement $THETA(3) 2.438
    lvp <- log(46.306); label("Peripheral volume of distribution at FFM 70 kg (L)") # Table 2 'V2' 46.306 L; supplement $THETA(4) 46.306

    # Covariate effects
    cov_ffm_cl <- fixed(0.75); label("Allometric exponent of FFM on CL and Q (unitless)") # Results: standard 0.75 kept for CL and Q; supplement code '(FFM/70) ** 0.75'
    cov_ffm_vc <- fixed(0.6); label("Allometric exponent of FFM on V1 and V2 (unitless)") # Results: 'resulted in a value of 0.6'; supplement code '(FFM/70) ** 0.6' (hardcoded, no THETA)
    cov_crcl_cl <- 0.841; label("Power exponent of CKD-EPI eGFR on body clearance (unitless)") # Table 2 'CKDEPICL' 0.841; supplement $THETA(5) 0.841
    cov_age_cl <- -0.4; label("Power exponent of age on body clearance (unitless)") # Table 2 'AGECL' -0.4; supplement $THETA(8) -0.4

    # IIV (variances from the supplement $OMEGA; Table 2 prints their square roots)
    etalcl + etalvc + etalcl_hemodialysis ~ c(
      0.132,
      0.046, 0.0888,
      0.115, 0.0879, 0.275
    ) # supplement $OMEGA BLOCK(3) CL, V, CL_CRRT; Table 2 %CV 36.317, 21.448, 29.804, 33.978, 29.640, 52.484 = 100*sqrt(element)
    etalvp ~ 0.706 # supplement $OMEGA 0.706 V2; Table 2 'IIV V2' 84.039 = 100*sqrt(0.706)

    # Residual error (SDs from the supplement $SIGMA variances)
    propSd <- 0.10536; label("Proportional residual SD, patients off CRRT (fraction)") # sqrt(supplement $SIGMA 0.0111 PROP); Table 2 'PROP' 0.138 = sqrt(0.0111*1.702), see vignette
    addSd <- 1.6248; label("Additive residual SD, patients off CRRT (mg/L)") # sqrt(supplement $SIGMA 2.64 ADD); Table 2 'ADD' 2.119 = sqrt(2.64*1.702), see vignette
    cov_rrt_crrt_active_sd <- 0.702; label("Fractional increase in both residual SDs while on CRRT (unitless)") # Table 2 'ERRFAC' 0.702; supplement $THETA(7) 0.702
  })
  model({
    # Body (renal) clearance plus the additive CRRT arm, assigned to cl in a
    # single statement (supplement $PK: CL = TVCL_base + TVCL_HD).
    cl_hemodialysis <- exp(lcl_hemodialysis + etalcl_hemodialysis)
    cl <- exp(lcl + etalcl) * (FFM / 70)^cov_ffm_cl * (CRCL / 100)^cov_crcl_cl * (AGE / 55)^cov_age_cl +
      RRT_CRRT_ACTIVE * cl_hemodialysis
    vc <- exp(lvc + etalvc) * (FFM / 70)^cov_ffm_vc
    q <- exp(lq) * (FFM / 70)^cov_ffm_cl
    vp <- exp(lvp + etalvp) * (FFM / 70)^cov_ffm_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    # Supplement $ERROR: ERRFAC = 1 + THETA(7)*CRRT;
    # Y = CONC*(1 + ERRFAC*EPS(1)) + ERRFAC*EPS(2)
    errfac <- 1 + cov_rrt_crrt_active_sd * RRT_CRRT_ACTIVE
    propSd_eff <- propSd * errfac
    addSd_eff <- addSd * errfac
    Cc ~ add(addSd_eff) + prop(propSd_eff)
  })
}
