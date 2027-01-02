Frazee_2014_vancomycin_creatinine_cystatinc <- function() {
  description <- "Empirical multiple linear regression (Frazee 2014 Table 3, Model 3) predicting the steady-state intravenous vancomycin trough, drawn immediately before the fourth dose, from the cumulative dose of the first three doses, the dosing interval (every 8, 12 or 24 h) and serum creatinine and serum cystatin C (both natural log), age, sex and body weight, in 173 hospitalized adults (R^2 = 0.575; expected target-trough attainment 53% (45%-60%)). There is no PK model, no ODE and no between-subject random effect: each record is one patient, the output Cc is the predicted trough in mg/L and the residual error is the regression residual. The linear predictor is not bounded below and can fall below zero at high renal function."
  reference <- "Frazee EN, Rule AD, Herrmann SM, Kashani KB, Leung N, Virk A, Voskoboev N, Lieske JC. Serum cystatin C predicts vancomycin trough levels better than serum creatinine in hospitalized patients: a cohort study. Crit Care. 2014;18(3):R110. doi:10.1186/cc13899. PMCID PMC4075252."
  vignette <- "Frazee_2014_vancomycin"
  units <- list(
    time = "n/a (static landmark regression; the output is the steady-state trough drawn immediately before the fourth dose)",
    dosing = "g (cumulative dose of the first three doses, carried in the DOSE_VANCOMYCIN_CUM_G covariate; no dose events)",
    concentration = "mg/L"
  )

  covariateData <- list(
    AGE = list(
      description = "Age at vancomycin initiation",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred (Table 3). Cohort 59 +/- 16 years (Table 1).",
      source_name = "Age, years"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "The source codes a male indicator (Table 3 row 'Male'); the model uses (1 - SEXF) so the printed coefficient keeps its sign and the printed intercept stays the female value. 54% of the cohort was male (Table 1).",
      source_name = "Male"
    ),
    WT = list(
      description = "Actual body weight at vancomycin initiation",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred (Table 3). Not reported directly; a body mass index of 25.5 +/- 3.6 kg/m^2 and a Du Bois BSA of 1.86 +/- 0.2 m^2 (Table 1) imply a mean near 73 kg. Patients with BMI > 32 kg/m^2 were excluded.",
      source_name = "Weight, kg"
    ),
    CREAT = list(
      description = "Serum creatinine at vancomycin initiation (IDMS-traceable Roche enzymatic assay; rate-Jaffe in patients on intravenous catecholamines)",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as its natural logarithm (Methods, Data analysis: 'Logarithmic transformation of serum creatinine and cystatin C improved model fit'; JMP's Log() is the natural logarithm). Cohort 0.8 +/- 0.4 mg/dL (Table 1). Multiply by 88.4 for umol/L.",
      source_name = "Log baseline creatinine"
    ),
    CYSC = list(
      description = "Serum cystatin C at vancomycin initiation, measured on the stored creatinine sample (Gentian particle-enhanced turbidimetric assay, traceable to ERM-DA471/IFCC)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as its natural logarithm (Methods, Data analysis). Cohort 1.1 +/- 0.5 mg/L (Table 1).",
      source_name = "Log baseline cystatin C"
    ),
    DOSE_VANCOMYCIN_CUM_G = list(
      description = "Cumulative intravenous vancomycin dose given before the steady-state trough was drawn: the sum of the first three doses, loading dose included when one was given",
      units = "g",
      type = "continuous",
      reference_category = NULL,
      notes = "Frazee 2014 Table 3 footnote a: 'Vancomycin total dose represents the cumulative grams of vancomycin given prior to trough level being drawn. Per the study definition, this represents three doses of vancomycin therapy.' Troughs were drawn immediately before the fourth dose. Maintenance doses were 1,206 +/- 263 mg (16.3 +/- 2.4 mg/kg) and 37% of patients received a loading dose of 20-30 mg/kg (Table 1), so a typical value is about 3.6-3.9 g.",
      source_name = "Vancomycin total dose, g"
    ),
    REGIMEN_Q8H = list(
      description = "Vancomycin dosing-interval indicator: 1 = every 8 hours, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (the every-12-hour interval is the reference level of the three-level interval factor)",
      notes = "Frazee 2014 Table 3 rows 'Every 8-hour interval' / 'Every 12-hour interval' (REF) / 'Every 24-hour interval'. 8 of 173 patients (5%) were dosed every 8 hours (Table 1). REGIMEN_Q8H and REGIMEN_Q24H must not both be 1.",
      source_name = "Every 8-hour interval"
    ),
    REGIMEN_Q24H = list(
      description = "Vancomycin dosing-interval indicator: 1 = every 24 hours, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (the every-12-hour interval is the reference level of the three-level interval factor)",
      notes = "Frazee 2014 Table 3 row 'Every 24-hour interval'. 17 of 173 patients (10%) were dosed every 24 hours and 148 (86%) every 12 hours (Table 1).",
      source_name = "Every 24-hour interval"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 173L,
    n_studies = 1L,
    n_observations = "173 steady-state trough concentrations, one per patient",
    age_range = "Adults; 59 +/- 16 years (mean +/- SD)",
    weight_range = "Not reported; BMI 25.5 +/- 3.6 kg/m^2 (BMI > 32 kg/m^2 excluded), Du Bois BSA 1.29-2.52 m^2",
    sex_female_pct = 46,
    race_ethnicity = "95% Caucasian",
    disease_state = "Hospitalized adults on scheduled intravenous vancomycin for suspected or documented infection (pulmonary 29%, bacteremia 21%, intra-abdominal 16%, skin and soft tissue 16%, musculoskeletal 16%); 22% in an intensive care unit; patients with KDIGO stage 2-3 acute kidney injury excluded",
    renal_function = "Serum creatinine 0.8 +/- 0.4 mg/dL, cystatin C 1.1 +/- 0.5 mg/L; eGFR (absolute mL/min) Cockcroft-Gault 108 +/- 48, CKD-EPI creatinine 98 +/- 29, CKD-EPI cystatin C 84 +/- 37, CKD-EPI creatinine-cystatin C 91 +/- 33; 20% with CKD-EPI creatinine-cystatin C eGFR below 60 mL/min",
    dose_range = "Maintenance 1,206 +/- 263 mg (16.3 +/- 2.4 mg/kg) every 8 h (5%), 12 h (86%) or 24 h (10%); loading dose 20-30 mg/kg in 37%",
    regions = "United States (Mayo Clinic, Rochester, Minnesota), March-October 2012",
    notes = "Frazee 2014 Methods and Table 1. Troughs drawn immediately before the fourth dose; 12 undetectable troughs (< 5.0 mg/L) were recorded as 2.5 mg/L. Observed trough 12.5 +/- 6.0 mg/L."
  )

  ini({
    e0 <- 11.5; label("Regression intercept: predicted trough with every regressor at zero (mg/L)") # Frazee 2014 Table 3, Model 3, row 'Intercept' = 11.5
    cov_age_cc <- 0.00582; label("Change in trough per year of age (mg/L/year)") # Frazee 2014 Table 3, Model 3, row 'Age, years' = 0.00582
    cov_male_cc <- -2.64; label("Change in trough in males relative to females (mg/L)") # Frazee 2014 Table 3, Model 3, row 'Male' = -2.64
    cov_wt_cc <- -0.0931; label("Change in trough per kg of body weight (mg/L/kg)") # Frazee 2014 Table 3, Model 3, row 'Weight, kg' = -0.0931
    cov_dose_cc <- 2.70; label("Change in trough per gram of cumulative pre-trough vancomycin dose (mg/L/g)") # Frazee 2014 Table 3, Model 3, row 'Vancomycin total dose, g' = 2.70
    cov_regimen_q8h_cc <- 4.15; label("Change in trough with every-8-hour vs every-12-hour dosing (mg/L)") # Frazee 2014 Table 3, Model 3, row 'Every 8-hour interval' = 4.15
    cov_regimen_q24h_cc <- -7.90; label("Change in trough with every-24-hour vs every-12-hour dosing (mg/L)") # Frazee 2014 Table 3, Model 3, row 'Every 24-hour interval' = -7.90
    cov_creat_cc <- 2.89; label("Change in trough per unit natural-log serum creatinine (mg/L)") # Frazee 2014 Table 3, Model 3, row 'Log baseline creatinine' = 2.89
    cov_cysc_cc <- 11.3; label("Change in trough per unit natural-log serum cystatin C (mg/L)") # Frazee 2014 Table 3, Model 3, row 'Log baseline cystatin C' = 11.3

    addSd <- 4.01; label("Additive residual SD of the trough regression (mg/L)") # Not printed; back-solved from the OLS identity SSE = (1 - R^2) x SST with Table 3 R^2 = 0.575, Table 1 trough SD 6.0 mg/L and n = 173: sqrt((1 - 0.575) x 6.0^2 x 172 / (173 - 8 - 1))
  })
  model({
    Cc <- e0 +
      cov_age_cc * AGE +
      cov_male_cc * (1 - SEXF) +
      cov_wt_cc * WT +
      cov_dose_cc * DOSE_VANCOMYCIN_CUM_G +
      cov_regimen_q8h_cc * REGIMEN_Q8H +
      cov_regimen_q24h_cc * REGIMEN_Q24H +
      cov_creat_cc * log(CREAT) +
      cov_cysc_cc * log(CYSC)
    Cc ~ add(addSd)
  })
}
