vanderHoek_2022_telmisartan <- function() {
  description <- paste(
    "Two-compartment population PK model for oral telmisartan in adult",
    "patients with type 2 diabetes and albuminuria from the ROTATE-2 PK",
    "substudy (van der Hoek 2022), with a Savic analytical transit-compartment",
    "absorption chain (NN = 1.58, MTT = 0.32 h, ka = ktr = (NN + 1) / MTT),",
    "first-order elimination, correlated log-normal interindividual",
    "variability on CL/F and V2/F plus IIV on MTT, no retained covariates,",
    "and proportional residual error."
  )
  reference <- paste(
    "van der Hoek S, Mulder DJ, Willemsen ATM, Visser T, Heeres A,",
    "Slart RHJA, Elsinga PH, Heerspink HJL, Stevens J.",
    "Studying Telmisartan Plasma Exposure, Kidney Distribution,",
    "Receptor Occupancy, and Response in Patients With Type 2 Diabetes",
    "Using [11C]Telmisartan.",
    "Clin Pharmacol Ther. 2022;112(6):1264-1270. doi:10.1002/cpt.2744"
  )
  vignette <- "vanderHoek_2022_telmisartan"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "telmisartan",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "telmisartan",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "telmisartan",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened against empirical Bayesian post hoc parameter estimates (r^2 > 0.5 threshold); not retained (van der Hoek 2022 Methods and Results)."
    ),
    SEXF = list(
      description = "Biological sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Screened against post hoc parameter estimates; not retained (van der Hoek 2022 Methods and Results)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened against post hoc parameter estimates; not retained (van der Hoek 2022 Methods and Results)."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (MDRD formula)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Source name 'eGFR' (MDRD, Table 1 footnote a). Screened against post hoc parameter estimates; not retained (van der Hoek 2022 Methods and Results)."
    ),
    SBP = list(
      description = "Systolic blood pressure",
      units = "mmHg",
      type = "continuous",
      notes = "Blood pressure screened against post hoc parameter estimates; not retained (van der Hoek 2022 Methods and Results)."
    ),
    DBP = list(
      description = "Diastolic blood pressure",
      units = "mmHg",
      type = "continuous",
      notes = "Blood pressure screened against post hoc parameter estimates; not retained (van der Hoek 2022 Methods and Results)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "(model-specific)",
      type = "continuous",
      notes = "Screened against post hoc parameter estimates; not retained (van der Hoek 2022 Methods and Results)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "(model-specific)",
      type = "continuous",
      notes = "Screened against post hoc parameter estimates; not retained (van der Hoek 2022 Methods and Results)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "(model-specific)",
      type = "continuous",
      notes = "Screened against post hoc parameter estimates; not retained (van der Hoek 2022 Methods and Results)."
    ),
    BUN = list(
      description = "Blood urea nitrogen",
      units = "(model-specific)",
      type = "continuous",
      notes = "Screened against post hoc parameter estimates; not retained (van der Hoek 2022 Methods and Results)."
    ),
    LDLC = list(
      description = "Low-density lipoprotein cholesterol",
      units = "(model-specific)",
      type = "continuous",
      notes = "Screened against post hoc parameter estimates; not retained (van der Hoek 2022 Methods and Results)."
    ),
    HDLC = list(
      description = "High-density lipoprotein cholesterol",
      units = "(model-specific)",
      type = "continuous",
      notes = "Screened against post hoc parameter estimates; not retained (van der Hoek 2022 Methods and Results)."
    ),
    TCHOL = list(
      description = "Total cholesterol",
      units = "(model-specific)",
      type = "continuous",
      notes = "Screened against post hoc parameter estimates; not retained (van der Hoek 2022 Methods and Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    n_observations = 79L,
    age_range = "mean 66 (SD 9) years",
    bmi_range = "mean 32.7 (SD 2.7) kg/m^2",
    sex_female_pct = 30.0,
    disease_state = paste(
      "Adults with type 2 diabetes, eGFR > 45 mL/min/1.73 m^2 (mean 76,",
      "SD 26 mL/min/1.73 m^2; MDRD), and elevated albuminuria (screening",
      "UACR > 30 and <= 500 mg/g; baseline median 297 [IQR 139-742] mg/g;",
      "mean SBP/DBP 139/74 mmHg; mean HbA1c 62 mmol/mol)"
    ),
    dose_range = paste(
      "80 mg oral telmisartan once daily for 4 weeks (PK sampled on day 1",
      "at predose and 0.25, 0.5, 0.75, 1, 1.5, 2, 4 or 6, and 24 h)"
    ),
    regions = "The Netherlands (ROTATE-2 multicenter crossover trial, NL5459)",
    notes = paste(
      "Demographics from van der Hoek 2022 Table 1 (PK substudy column,",
      "n = 10; full ROTATE-2 trial n = 37). 79 plasma telmisartan",
      "concentrations assayed by LC-MS/MS (calibration range 0.500-1000",
      "ng/mL, LLOQ 0.500 ng/mL); pre-Tmax BLQ values set to zero.",
      "Fitted in NONMEM v7.3.0 with FOCE-I and ADVAN13."
    )
  )

  ini({
    # Structural PK parameters (Supplement Table S1, ROTATE-2 PK substudy).
    lcl <- log(37.5); label("Apparent clearance from central compartment CL/F (L/h)") # Supplement Table S1 row 'CL/F' = 37.5 L/h (RSE 25%)
    lvc <- log(570); label("Apparent central volume of distribution V2/F (L)") # Supplement Table S1 row 'V2/F' = 570 L (RSE 24.6%)
    lq <- log(80.3); label("Apparent intercompartmental clearance Q/F (L/h)") # Supplement Table S1 row 'Q/F' = 80.3 L/h (RSE 43.9%)
    lvp <- log(164); label("Apparent peripheral volume of distribution V3/F (L)") # Supplement Table S1 row 'V3/F' = 164 L (RSE 28.9%)
    lmtt <- log(0.32); label("Mean transit time MTT (h)") # Supplement Table S1 row 'MMT' = 0.32 h (RSE 20.3%)
    lntr <- log(1.58); label("Number of absorption transit compartments NN (unitless)") # Supplement Table S1 row 'NN' = 1.58 (RSE 37.4%)

    # Interindividual variability (Supplement Table S1).
    # Log-normal variances omega^2 = log(1 + CV^2) for CL/F (99.4% CV -> 0.68715),
    # V2/F (101% CV -> 0.70315), and MTT (64.2% CV -> 0.34512); reported
    # off-diagonal covariance between CL/F and V2/F is 0.619 (r = 0.891).
    etalcl + etalvc ~ c(log(1 + 0.994^2), 0.619, log(1 + 1.01^2)) # Supplement Table S1 'CL/F' CV 99.4%, 'V2/F' CV 101%, 'cov CL/F-V2/F' 0.619
    etalmtt ~ log(1 + 0.642^2) # Supplement Table S1 'MMT' CV 64.2%

    # Residual error (Supplement Table S1).
    # Table S1 reports proportional error variance sigma^2 = 0.092 -> SD = sqrt(0.092) = 0.3033.
    propSd <- sqrt(0.092); label("Proportional residual error SD (fraction)") # Supplement Table S1 row 'sigma^2' (Proportional error) = 0.092
  })

  model({
    # 1. Individual PK parameters
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    mtt <- exp(lmtt + etalmtt)
    ntr <- exp(lntr)

    # 2. Micro-constants (Savic 2007 simplified transit chain with ka = ktr)
    ktr <- (ntr + 1) / mtt
    ka <- ktr
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. ODE system (amounts in mg, time in h).
    # transit(ntr, mtt) supplies the Savic gamma-density input rate into depot;
    # f(depot) <- 0 suppresses the dose bolus so transit() is the sole input.
    d/dt(depot) <- transit(ntr, mtt) - ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- 0

    # 4. Observation and residual error:
    # central (mg) / vc (L) = mg/L = ug/mL; multiply by 1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
