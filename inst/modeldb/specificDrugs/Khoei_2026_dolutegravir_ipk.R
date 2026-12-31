Khoei_2026_dolutegravir_ipk <- function() {
  description <- "One-compartment oral population PK model with first-order absorption, absorption lag time, and first-order elimination for dolutegravir in ART-experienced adults with HIV from the prospective intensive PK study in MWCCS (Khoei 2026)"
  reference <- "Khoei A, Edmonds A, Chang Y, et al. Dolutegravir population pharmacokinetics in racially, sex- and age-diverse and antiretroviral therapy-experienced adults with HIV in the United States. HIV Med. 2026;27(9):1517-1529. doi:10.1111/hiv.70278"
  vignette <- "Khoei_2026_dolutegravir"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Evaluated in stepwise covariate search (forward alpha = 0.05, backward alpha = 0.01) in the iPK cohort; not retained in final model (Khoei 2026 Results)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Evaluated in iPK covariate search; not retained (Khoei 2026 Methods and Results)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Evaluated in iPK covariate search (reported in mg/dL in Table 1); not retained (Khoei 2026 Methods and Results)."
    ),
    AGE = list(
      description = "Age at study visit (continuous and binary >= 60 vs < 60 years)",
      units = "years",
      type = "continuous",
      notes = "Evaluated in iPK covariate search; not retained (Khoei 2026 Methods and Results)."
    ),
    EGFR = list(
      description = "Race-free estimated glomerular filtration rate",
      units = "mL/min/1.73m^2",
      type = "continuous",
      notes = "Evaluated in iPK covariate search; not retained (Khoei 2026 Methods and Results)."
    ),
    SEXF = list(
      description = "Sex at birth",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated in iPK covariate search; not retained (Khoei 2026 Abstract and Results)."
    ),
    RACE = list(
      description = "Self-reported race",
      units = "(categorical)",
      type = "categorical",
      notes = "Evaluated in iPK covariate search; not retained (Khoei 2026 Methods and Results)."
    ),
    ETHNIC = list(
      description = "Self-reported Hispanic vs non-Hispanic ethnicity",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated in iPK covariate search; not retained (Khoei 2026 Methods and Results)."
    ),
    SMOKE = list(
      description = "Current smoking status vs former/never smoker",
      units = "(binary)",
      type = "binary",
      notes = "Retained in forward selection (alpha = 0.05) in iPK, but eliminated in backward elimination (alpha = 0.01) (Khoei 2026 Discussion)."
    ),
    FASTING_HOURS = list(
      description = "Fasting duration prior to observed dose",
      units = "h",
      type = "continuous",
      notes = "Evaluated in iPK covariate search; not retained (Khoei 2026 Methods and Results)."
    ),
    HIV_RNA = list(
      description = "HIV viral load (continuous and detectable vs undetectable)",
      units = "copies/mL",
      type = "continuous",
      notes = "Evaluated in iPK covariate search; not retained (Khoei 2026 Methods and Results)."
    ),
    NRTI_BACKBONE = list(
      description = "Concomitant nucleoside reverse transcriptase inhibitor backbone (3TC/ABC, 3TC, FTC/TAF, FTC/TDF)",
      units = "(categorical)",
      type = "categorical",
      notes = "Evaluated in iPK covariate search; not retained (Khoei 2026 Methods and Results)."
    ),
    CONMED_DDI = list(
      description = "Concomitant medications with potential UGT1A1/CYP3A4 inhibition/induction, chelation, or protein displacement",
      units = "(categorical)",
      type = "categorical",
      notes = "Five iPK participants took potential DDI medications (Table S1); evaluated in covariate search and not retained (Khoei 2026 Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 44L,
    n_studies = 1L,
    n_observations = 349L,
    age_median = "57.5 years (IQR 47.5-63.2; 40.9% >= 60 years)",
    weight_median = "90.3 kg (IQR 79.3-109.8)",
    sex_female_pct = 56.8,
    race_ethnicity = c(Black = 72.7, White = 15.9, MultiRacial = 11.4, Other = 0),
    ethnicity_hispanic_pct = 9.1,
    disease_state = "Antiretroviral therapy-experienced, virally suppressed (viral load < 50 copies/mL for >= 6 months) adults with HIV",
    dose_range = "50 mg dolutegravir orally once daily",
    regions = "United States (4 MWCCS sites: UNC, Emory, JHU, UCSF)",
    tbili_median = "0.4 mg/dL (IQR 0.3-0.5)",
    egfr_median = "71.6 mL/min/1.73 m^2 (IQR 51.1-81.8)",
    smoking_pct = "29.5% current smoker, 68.2% non-smoker, 2.3% missing",
    notes = "Prospective intensive PK study (iPK) nested within the MACS/WIHS Combined Cohort Study (MWCCS). Samples collected pre-dose and at 0.5, 1, 2, 4, 6, 10, 12, and 24 h post-observed dose (0 BLQ < 30 ng/mL). Baseline demographics per Khoei 2026 Table 1."
  )

  ini({
    # Structural PK parameters -- Khoei 2026 Table 2 and Supplement 1A/1B/1C ($THETAP)
    lcl   <- log(1.21);  label("Apparent oral clearance CL/F (L/h)")          # Table 2: CL/F = 1.21 L/h (5.1% RSE); Supplement 1B/1C $THETAP = 1.21
    lvc   <- log(21.24); label("Apparent central volume V/F (L)")             # Table 2: V/F = 21.24 L (4.7% RSE); Table 3 and Supplement 1B/1C $THETAP round to 21.2
    lka   <- log(1.97);  label("First-order absorption rate constant ka (1/h)") # Table 2: KA = 1.97 1/h (22.8% RSE); Supplement 1B/1C $THETAP = 1.97
    ltlag <- log(0.353); label("Absorption lag time tlag (h)")                # Supplement 1B/1C $THETAP = 0.353 h; Table 2 rounds to 0.35 h (7.3% RSE)

    # Correlated IIV -- Supplement 1A specifies '$OMEGA BLOCK(3)'; full 3x3 final iPK
    # variance-covariance matrix is reported in Supplement 1B/1C '$OMEGAP BLOCK(3)'
    # (diagonals 0.0999, 0.0551, 1.95 match Table 2 truncated variances 0.09, 0.05, 1.95
    # and Table 3 truncated SDs 0.31, 0.23, 1.39).
    etalcl + etalvc + etalka ~ c(
      0.0999,
      0.0351, 0.0551,
      0.169,  0.234,  1.95
    ) # Supplement 1A '$OMEGA BLOCK(3)' and Supplement 1B/1C '$OMEGAP BLOCK(3)'

    # Proportional residual error -- Supplement 1B/1C $SIGMAP = 5.64E-02 (SD = 0.2375);
    # matches Table 2 truncated variance 0.05 (20.0% RSE) and Table 3 / prose SD 0.23.
    propSd <- sqrt(0.0564); label("Proportional residual error (fraction)")   # Supplement 1B/1C $SIGMAP = 0.0564 (Table 2: sigma^2 = 0.05; Table 3: SD = 0.23)
  })

  model({
    ka   <- exp(lka + etalka)
    cl   <- exp(lcl + etalcl)
    vc   <- exp(lvc + etalvc)
    tlag <- exp(ltlag)

    kel <- cl / vc

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    alag(depot) <- tlag

    # Dose in mg, V in L => central / vc is in mg/L = ug/mL (matches Supplement 1A S2 = V and Figure 1)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
