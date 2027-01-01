Khoei_2026_dolutegravir_wihs <- function() {
  description <- "One-compartment oral population PK model with first-order absorption, absorption lag time, and first-order elimination for dolutegravir in ART-experienced women with HIV from the Women's Interagency HIV Study (WIHS) retrospective cohort (Khoei 2026)"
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

  covariateData <- list(
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying power effect on CL/F. Input is in canonical SI umol/L and converted inline to US-convention mg/dL (TBILI / 17.1). Reference value 0.41 mg/dL per Supplement 1B $PK (Table 2 footnote b prints rounded 0.4 mg/dL). Cohort median last non-missing value 0.6 mg/dL (IQR 0.5-0.8; Table 1).",
      source_name = "BILI"
    ),
    SMOKE = list(
      description = "Current cigarette smoking indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-smoker or former smoker)",
      notes = "Multiplicative effect on CL/F: current smokers have 21% higher CL/F (1.21^SMOKE; Khoei 2026 Table 2 and Supplement 1B $PK).",
      source_name = "CURSMOKE"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying power effect on V/F with reference weight 77.38 kg per Supplement 1B $PK (Table 2 footnote c prints 81.6 kg; Table 1 median last non-missing value 81.2 kg, IQR 65.3-99.8).",
      source_name = "WEIGHT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at visit (continuous and binary >= 60 vs < 60 years)",
      units = "years",
      type = "continuous",
      notes = "Evaluated in WIHS stepwise covariate search; not retained (Khoei 2026 Methods and Results)."
    ),
    EGFR = list(
      description = "Race-free estimated glomerular filtration rate",
      units = "mL/min/1.73m^2",
      type = "continuous",
      notes = "Evaluated in WIHS covariate search; not retained (Khoei 2026 Methods and Results)."
    ),
    RACE = list(
      description = "Self-reported race",
      units = "(categorical)",
      type = "categorical",
      notes = "Evaluated in WIHS covariate search; not retained (Khoei 2026 Methods and Results)."
    ),
    ETHNIC = list(
      description = "Self-reported Hispanic vs non-Hispanic ethnicity",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated in WIHS covariate search; not retained (Khoei 2026 Methods and Results)."
    ),
    FASTING_HOURS = list(
      description = "Hours fasting prior to blood draw",
      units = "h",
      type = "continuous",
      notes = "Evaluated in WIHS covariate search; not retained (Khoei 2026 Methods and Results)."
    ),
    HIV_RNA = list(
      description = "HIV viral load (continuous and detectable vs undetectable)",
      units = "copies/mL",
      type = "continuous",
      notes = "Evaluated in WIHS covariate search; not retained (Khoei 2026 Methods and Results)."
    ),
    NRTI_BACKBONE = list(
      description = "Concomitant NRTI backbone",
      units = "(categorical)",
      type = "categorical",
      notes = "Evaluated in WIHS covariate search; not retained (Khoei 2026 Methods and Results)."
    ),
    CONMED_DDI = list(
      description = "Concomitant medications with potential UGT1A1/CYP3A4 inhibition/induction, chelation, or protein displacement",
      units = "(categorical)",
      type = "categorical",
      notes = "45 unique WIHS participants (23.3%) reported >= 1 potential DDI medication (Table S2); none were significant in covariate search (Khoei 2026 Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 193L,
    n_studies = 1L,
    n_observations = 920L,
    age_median = "55.0 years (IQR 50.0-60.0; 25.4% >= 60 years)",
    weight_median = "81.2 kg (IQR 65.3-99.8)",
    sex_female_pct = 100,
    race_ethnicity = c(Black = 52.8, White = 20.2, MultiRacial = 16.6, Other = 10.4),
    ethnicity_hispanic_pct = 15.5,
    disease_state = "Antiretroviral therapy-experienced, virally suppressed (viral load < 200 copies/mL) women with HIV who switched to a dolutegravir-based regimen in 2014 or later",
    dose_range = "50 mg dolutegravir orally once daily",
    regions = "United States (WIHS multicenter cohort)",
    tbili_median = "0.6 mg/dL (IQR 0.5-0.8)",
    egfr_median = "69.5 mL/min/1.73 m^2 (IQR 61.1-79.8)",
    notes = "Retrospective sparse PK cohort in WIHS women (median 4 post-switch semi-annual visits, IQR 3-6, range 1-10; 45/920 samples [4.9%] BLQ < 30 ng/mL excluded). Fitted using sequential ITS-I/SAEM-I/IMP-I with Bayesian priors from iPK and absorption parameters fixed to iPK estimates. Baseline demographics per Khoei 2026 Table 1."
  )

  ini({
    # Structural PK parameters -- Khoei 2026 Table 2 and Supplement 1B
    # Reference covariates per Supplement 1B $PK: TBILI = 0.41 mg/dL (7.011 umol/L),
    # SMOKE = 0 (non-smoker / former smoker), WT = 77.38 kg.
    lcl   <- log(1.26);         label("Apparent oral clearance CL/F at reference covariates (L/h)")   # Table 2: CL/F = 1.26 L/h (4.1% RSE)
    lvc   <- log(38.95);        label("Apparent central volume V/F at reference weight (L)")          # Table 2: V/F = 38.95 L (12.2% RSE); Table 4 and prose round to 38.9 L
    lka   <- fixed(log(1.97));  label("First-order absorption rate constant ka, transferred from iPK (1/h)") # Table 2: KA = 1.97 (FIX); Supplement 1B: 1.97 FIX
    ltlag <- fixed(log(0.353)); label("Absorption lag time tlag, transferred from iPK (h)")           # Supplement 1B: ALAG1 = 0.353 FIX; Table 2 rounds to 0.35 (FIX)

    # Covariate effects -- Khoei 2026 Table 2 and Supplement 1B $PK
    cov_tbili_cl <- -0.20;     label("Power exponent of total bilirubin on CL/F (unitless)")                           # Table 2: Total bilirubin on CL/F = -0.20 (34.2% RSE)
    cov_smoke_cl <- log(1.21); label("Log-scale multiplier of current smoking on CL/F; exp(cov_smoke_cl) = 1.21 (unitless)") # Table 2: Smoking status on CL/F = 1.21 (5.3% RSE)
    cov_wt_vc    <- 0.58;      label("Power exponent of body weight on V/F (unitless)")                                # Table 2: Body Weight on V/F = 0.58 (52.5% RSE)

    # Diagonal IIV variances -- Khoei 2026 Table 2 and Supplement 1B '$OMEGA'
    # (KA and ALAG IIV fixed to 0 in Supplement 1B; Table 4 reports SD scale 0.39 and 0.55)
    etalcl ~ 0.15 # Table 2: omega^2 CL/F = 0.15 (13.3% RSE)
    etalvc ~ 0.39 # Table 2: omega^2 V/F = 0.39 (33.3% RSE)

    # Combined proportional + additive residual error -- Khoei 2026 Table 2 and Supplement 1B '$ERROR'
    # Table 2 reports variances sigma^2 prop = 0.15 (SD 0.3873) and sigma^2 add = 0.02 (SD 0.1414 ug/mL).
    propSd <- sqrt(0.15); label("Proportional residual error (fraction)") # Table 2: sigma^2 proportional = 0.15 (6.6% RSE); Table 4 SD = 0.39
    addSd  <- sqrt(0.02); label("Additive residual error (ug/mL)")        # Table 2: sigma^2 additive = 0.02 (45.0% RSE); Table 4 SD = 0.19
  })

  model({
    # Inline unit conversion: canonical TBILI (umol/L) -> US-convention mg/dL (Supplement 1B $PK)
    tbili_mgdL <- TBILI / 17.1

    ka   <- exp(lka)
    cl   <- exp(lcl + etalcl) * (tbili_mgdL / 0.41)^cov_tbili_cl * exp(cov_smoke_cl * SMOKE)
    vc   <- exp(lvc + etalvc) * (WT / 77.38)^cov_wt_vc
    tlag <- exp(ltlag)

    kel <- cl / vc

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    alag(depot) <- tlag

    # Dose in mg, V in L => central / vc is in mg/L = ug/mL (matches Supplement 1B S2 = V and Figure 2)
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
