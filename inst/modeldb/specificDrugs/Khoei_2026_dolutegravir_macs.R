Khoei_2026_dolutegravir_macs <- function() {
  description <- "One-compartment oral population PK model with first-order absorption, absorption lag time, and first-order elimination for dolutegravir in ART-experienced men with HIV from the Multicenter AIDS Cohort Study (MACS) retrospective cohort with imputed time-after-dose (Khoei 2026)"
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
      notes = "Time-varying power effect on CL/F. Input is in canonical SI umol/L and converted inline to US-convention mg/dL (TBILI / 17.1). Reference value 0.6 mg/dL per Supplement 1C $PK and Table 2 footnote b. Cohort median last non-missing value 0.5 mg/dL (IQR 0.4-0.6; Table 1).",
      source_name = "TBILI"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying power effect on CL/F with reference weight 79.6 kg per Supplement 1C $PK (Table 2 footnote b prints 80.8 kg; Table 1 median last non-missing value 80.8 kg, IQR 69.8-91.4). Body weight on V/F was excluded from the final MACS model.",
      source_name = "WEIGHT"
    ),
    AGE = list(
      description = "Age at study visit",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying power effect on CL/F with reference age 60.9 years per Supplement 1C $PK (Table 2 footnote b prints 61.3 years; Table 1 median last non-missing value 60.3 years, IQR 55.4-67.4).",
      source_name = "age"
    ),
    RACE_BLACK = list(
      description = "Black / African American race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White reference when RACE_OTHER = 0)",
      notes = "Multiplicative effect on CL/F (0.97 vs White reference; Khoei 2026 Table 2 and Supplement 1C $PK where RACE_NIH == 4 is Black and RACE_NIH == 5 is White). Mutually exclusive with RACE_OTHER.",
      source_name = "RACE_NIH"
    ),
    RACE_OTHER = list(
      description = "Non-White, non-Black race indicator (pools multiracial, Asian, American Indian/Alaska Native, Native Hawaiian/Pacific Islander, and Other)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White reference when RACE_BLACK = 0)",
      notes = "Multiplicative effect on CL/F (1.03 vs White reference; Khoei 2026 Table 2 and Supplement 1C $PK where RACE_NIH in {1, 3, 6, 7} maps to Other and RACE_NIH == 5 is White). Mutually exclusive with RACE_BLACK.",
      source_name = "RACE_NIH"
    ),
    RACE_HISPANIC = list(
      description = "Hispanic / Latino ethnicity indicator (reported as ethnicity separately from race)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Hispanic)",
      notes = "Multiplicative effect on CL/F (0.93 vs non-Hispanic; Khoei 2026 Table 2 and Supplement 1C $PK where HISP == 2 is Hispanic and HISP == 1 is non-Hispanic). Evaluated as a separate dimension independent of race.",
      source_name = "HISP"
    )
  )

  covariatesDataExcluded <- list(
    SMOKE = list(
      description = "Current smoking status",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated across the 30 TAD-imputed MACS datasets on CL/F (mean theta 0.96, SD 0.04); excluded from the final MACS model because the direction was inconsistent with the expected enzyme-inducing effect of smoking (Khoei 2026 Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 137L,
    n_studies = 1L,
    n_observations = 455L,
    age_median = "60.3 years (IQR 55.4-67.4; 53.3% >= 60 years)",
    weight_median = "80.8 kg (IQR 69.8-91.4)",
    sex_female_pct = 0,
    race_ethnicity = c(White = 70.8, Black = 19.7, Other = 5.8, MultiRacial = 3.6),
    ethnicity_hispanic_pct = 14.6,
    disease_state = "Antiretroviral therapy-experienced, virally suppressed (viral load < 200 copies/mL) men with HIV who switched to a dolutegravir-based regimen in 2014 or later",
    dose_range = "50 mg dolutegravir orally once daily",
    regions = "United States (MACS multicenter cohort)",
    tbili_median = "0.5 mg/dL (IQR 0.4-0.6)",
    egfr_median = "70.2 mL/min/1.73 m^2 (IQR 60.7-85.7)",
    notes = "Retrospective sparse PK cohort in MACS men (12/455 samples [2.6%] BLQ < 30 ng/mL excluded). Time-after-dose (TAD) was unrecorded in MACS and multiply imputed across 30 datasets via an LSTM model trained on MWCCS men; parameters are pooled means across the 30 sequential ITS-I/SAEM-I/IMP-I runs with iPK Bayesian priors and fixed iPK absorption kinetics. Baseline demographics per Khoei 2026 Table 1."
  )

  ini({
    # Structural PK parameters -- Khoei 2026 Table 2 and Supplement 1C
    # Reference covariates per Supplement 1C $PK: TBILI = 0.6 mg/dL (10.26 umol/L),
    # WT = 79.6 kg, AGE = 60.9 years, White (RACE_BLACK = 0, RACE_OTHER = 0),
    # non-Hispanic (RACE_HISPANIC = 0).
    lcl   <- log(0.95);         label("Apparent oral clearance CL/F at reference covariates (L/h)")   # Table 2: CL/F = 0.95 L/h (4.8% RSE; mean across 30 runs)
    lvc   <- log(20.04);        label("Apparent central volume V/F (L)")                              # Table 2: V/F = 20.04 L (17.2% RSE); abstract and prose report 19.8 L
    lka   <- fixed(log(1.97));  label("First-order absorption rate constant ka, transferred from iPK (1/h)") # Table 2: KA = 1.97 (FIX); Supplement 1C: 1.97 FIXED
    ltlag <- fixed(log(0.353)); label("Absorption lag time tlag, transferred from iPK (h)")           # Supplement 1C: THETA Tlag = 0.353 FIXED; Table 2 rounds to 0.35 (FIX)

    # Covariate effects on CL/F -- Khoei 2026 Table 2 and Supplement 1C $PK
    cov_tbili_cl         <- -0.18;     label("Power exponent of total bilirubin on CL/F (unitless)")                                    # Table 2: Total bilirubin on CL/F = -0.18 (38.4% RSE); prose gives -0.187
    cov_wt_cl            <- 0.34;      label("Power exponent of body weight on CL/F (unitless)")                                        # Table 2: Body Weight on CL/F = 0.34 (68.6% RSE); prose gives 0.342
    cov_age_cl           <- 0.24;      label("Power exponent of age on CL/F (unitless)")                                                # Table 2: Age on CL/F = 0.24 (74.3% RSE)
    cov_race_black_cl    <- log(0.97); label("Log-scale multiplier of Black race vs White on CL/F; exp(cov_race_black_cl) = 0.97 (unitless)")    # Table 2: Race Black on CL/F = 0.97 (9.1% RSE)
    cov_race_other_cl    <- log(1.03); label("Log-scale multiplier of Other race vs White on CL/F; exp(cov_race_other_cl) = 1.03 (unitless)")    # Table 2: Race other on CL/F = 1.03 (14.1% RSE)
    cov_race_hispanic_cl <- log(0.93); label("Log-scale multiplier of Hispanic ethnicity on CL/F; exp(cov_race_hispanic_cl) = 0.93 (unitless)")  # Table 2: Ethnicity on CL/F = 0.93 (12.1% RSE)

    # Diagonal IIV variances -- Khoei 2026 Table 2 and Supplement 1C '$OMEGA'
    # (KA and ALAG IIV fixed to 0 in Supplement 1C)
    etalcl ~ 0.10 # Table 2: omega^2 CL/F = 0.10 (22.2% RSE); prose 0.10 (0.01)
    etalvc ~ 0.48 # Table 2: omega^2 V/F = 0.48 (94.1% RSE); prose 0.46 (0.25)

    # Combined proportional + additive residual error -- Khoei 2026 Table 2 and Supplement 1C '$ERROR'
    propSd <- sqrt(0.14); label("Proportional residual error (fraction)") # Table 2: sigma^2 proportional = 0.14 (13.0% RSE; SD = 0.3742)
    addSd  <- sqrt(0.09); label("Additive residual error (ug/mL)")        # Table 2: sigma^2 additive = 0.09 (41.4% RSE; SD = 0.30 ug/mL)
  })

  model({
    # Inline unit conversion: canonical TBILI (umol/L) -> US-convention mg/dL (Supplement 1C $PK)
    tbili_mgdL <- TBILI / 17.1

    ka <- exp(lka)
    cl <- exp(lcl + etalcl) *
      (tbili_mgdL / 0.6)^cov_tbili_cl *
      (WT / 79.6)^cov_wt_cl *
      (AGE / 60.9)^cov_age_cl *
      exp(cov_race_black_cl * RACE_BLACK) *
      exp(cov_race_other_cl * RACE_OTHER) *
      exp(cov_race_hispanic_cl * RACE_HISPANIC)
    vc   <- exp(lvc + etalvc)
    tlag <- exp(ltlag)

    kel <- cl / vc

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    alag(depot) <- tlag

    # Dose in mg, V in L => central / vc is in mg/L = ug/mL (matches Supplement 1C S2 = V)
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
