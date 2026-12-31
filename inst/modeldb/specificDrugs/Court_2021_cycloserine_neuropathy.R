Court_2021_cycloserine_neuropathy <- function() {
  description <- paste0(
    "Cox proportional-hazards model for INCIDENT OR WORSENING PERIPHERAL ",
    "NEUROPATHY during the first 12 weeks of terizidone (cycloserine) ",
    "treatment in South African adults with multidrug-resistant ",
    "tuberculosis (Court 2021, Table 3, adjusted hazard ratios). The log ",
    "relative hazard is log(0.31) * CL_INDIV + log(1.03) * AGE + ",
    "log(1.67) * HIV_POS + log(2.79) * [DOSE_PYRIDOXINE_MG >= 200] + ",
    "log(1.92) * DOSE_PYRIDOXINE_MISSING, where CL_INDIV is the individual ",
    "cycloserine clearance (L/h) from the authors' population PK model ",
    "(Chirehwa 2020). Higher cycloserine clearance (lower exposure) lowers ",
    "the hazard. Outputs lhr and hr. NO BASELINE HAZARD IS ENCODED: the Cox ",
    "fit leaves it nonparametric and the paper does not print it. There is ",
    "no PK layer and no ODE; CL_INDIV is supplied as data."
  )
  reference <- paste(
    "Court R, Centner CM, Chirehwa M, Wiesner L, Denti P, de Vries N,",
    "Harding J, Gumbo T, Maartens G, McIlleron H. Neuropsychiatric toxicity",
    "and cycloserine concentrations during treatment for multidrug-resistant",
    "tuberculosis. Int J Infect Dis. 2021;105:688-694.",
    "doi:10.1016/j.ijid.2021.03.001. Coefficients are the natural logarithms",
    "of the adjusted hazard ratios in Table 3.",
    sep = " "
  )
  vignette <- "Court_2021_cycloserine_neuropathy"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit; follow-up was 12 weeks)",
    dosing = "n/a (no dose events; cycloserine exposure enters as the CL_INDIV covariate column)",
    concentration = "hr (relative hazard of incident or worsening peripheral neuropathy, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CL_INDIV = list(
      description = "Individual cycloserine clearance at steady state. Supplied as data: this model has no PK layer.",
      units = "L/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Empirical-Bayes clearance from the population PK model of the same cohort (Chirehwa MT et al. Antimicrob Agents Chemother 2020;64(11):e01381-20, doi:10.1128/AAC.01381-20): one-compartment model with transit-compartment absorption and clearance = non-renal (fat-free mass, smoking) + renal (creatinine clearance) pathways (Court 2021 Results). Enters LINEARLY and UNCENTRED, per 1 L/h (Table 3 row 'Clearance, l/h'). Cohort median 0.8 L/h (IQR 0.6-1.1, Table 1); medians 0.7 L/h with and 0.9 L/h without neuropathy (Table 4). For typical-value simulations without the PK model, use the cohort median.",
      source_name = "Clearance"
    ),
    AGE = list(
      description = "Age at recruitment",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred, per 1-year increase (Table 3 row 'Age (per 1-year increase)'). Cohort median 35.7 years (IQR 29.7-43.8, Table 1).",
      source_name = "Age"
    ),
    HIV_POS = list(
      description = "HIV infection (1 = HIV-positive, 0 = HIV-negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-negative)",
      notes = "Table 3 row 'HIV'. 91 of 144 participants (63.2%) HIV-positive, 52 negative and 1 unknown (Table 1); how the unknown status was coded is not reported.",
      source_name = "HIV"
    ),
    DOSE_PYRIDOXINE_MG = list(
      description = "Daily prophylactic pyridoxine dose",
      units = "mg",
      type = "continuous",
      notes = paste(
        "The fit is a categorical contrast of 200 mg versus 150 mg daily (Table 3, 150 mg = 'Ref.'); every participant with a known dose received one of these two (Table 1: 200 mg in 12, 150 mg in 121). The model applies the 200 mg hazard ratio to any dose >= 200 mg and the reference to any lower dose, so doses other than 150 and 200 mg are extrapolation. When the dose is unknown set DOSE_PYRIDOXINE_MISSING = 1 and DOSE_PYRIDOXINE_MG to any value below 200.",
        "Reference: 150 mg daily.",
        sep = " "
      ),
      source_name = "Pyridoxine dose"
    ),
    DOSE_PYRIDOXINE_MISSING = list(
      description = "Pyridoxine dose not recorded (1 = unknown, 0 = known)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (dose recorded)",
      notes = "Table 3 row 'Pyridoxine dose, Unknown' (11 of 144 participants, Table 1). A missing-data category of the fit, not a clinical exposure; set to 0 when simulating patients with a known dose.",
      source_name = "Pyridoxine dose: Unknown"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened univariately (Table 3, male vs female HR 1.03, P = 0.912); P >= 0.2 so not carried into the multivariable model.",
      source_name = "Sex"
    ),
    DIS_DIAB = list(
      description = "Diabetes mellitus",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no diabetes)",
      notes = "Screened univariately (Table 3, HR 1.29, P = 0.621); not retained.",
      source_name = "Diabetes"
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened univariately (Table 3, HR 1.00 per cm, P = 0.949); not retained.",
      source_name = "Height"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 144L,
    n_studies = 1L,
    n_observations = "One time-to-neuropathy per participant with at least two Brief Peripheral Neuropathy Screen assessments (14 of 144 with only the recruitment assessment excluded); 50 events in 12 weeks",
    age_range = "median 35.7 years (IQR 29.7-43.8); adults >= 18 years",
    weight_range = "not reported; BMI median 17.2 kg/m^2 (IQR 15.6-18.9)",
    sex_female_pct = 40.3,
    race_ethnicity = "not reported (South African cohort)",
    disease_state = "Pulmonary rifampicin-resistant or multidrug-resistant tuberculosis; 63.2% HIV-positive; 6.9% diabetic",
    dose_range = "Terizidone 750 mg (81.8%), 500 mg (16.7%) or 250 mg (1.5%) daily, weight-banded; pyridoxine 150 or 200 mg daily; with pyrazinamide, moxifloxacin, kanamycin and ethionamide or isoniazid",
    regions = "South Africa (Brooklyn Chest Hospital and DP Marais Hospital, Cape Town)",
    renal_function = "creatinine clearance median 99.2 mL/min (IQR 78.8-119.6)",
    notes = "Prospective observational study, recruitment July 2015 to September 2017 (Methods). Neuropathy (incident or worsening) = increase of >= 2 points in a BPNS symptom score after recruitment, assessed monthly to 12 weeks. Cycloserine PK available for 132 participants (Results). Multivariable model: covariates with univariate P < 0.2, keeping only the strongest PK measure (clearance). Depression and psychosis (Table 5) had no covariate associated and no multivariable model."
  )

  ini({
    # Court 2021 Table 3, 'aHR (95% CI)' column (multivariable Cox model
    # for incident or worsening peripheral neuropathy). Coefficients are
    # log(aHR); reference = HIV-negative patient on 150 mg pyridoxine daily,
    # at CL_INDIV = 0 and AGE = 0 (covariates uncentred).
    cov_cl_indiv_haz <- log(0.31); label("Log hazard ratio for neuropathy per 1 L/h of individual cycloserine clearance (h/L)") # Table 3 'Clearance, l/h': aHR 0.31 (0.11-0.87), P = 0.026
    cov_age_haz <- log(1.03); label("Log hazard ratio for neuropathy per year of age (1/year)") # Table 3 'Age (per 1-year increase)': aHR 1.03 (1.00-1.07), P = 0.036
    cov_hiv_pos_haz <- log(1.67); label("Log hazard ratio for neuropathy in HIV-positive patients (unitless)") # Table 3 'HIV': aHR 1.67 (0.81-3.44), P = 0.161
    cov_dose_pyridoxine_200mg_haz <- log(2.79); label("Log hazard ratio for neuropathy with pyridoxine 200 mg versus 150 mg daily (unitless)") # Table 3 'Pyridoxine dose, 200 mg': aHR 2.79 (1.26-6.20), P = 0.012
    cov_dose_pyridoxine_missing_haz <- log(1.92); label("Log hazard ratio for neuropathy with unknown pyridoxine dose versus 150 mg daily (unitless)") # Table 3 'Pyridoxine dose, Unknown': aHR 1.92 (0.54-6.86), P = 0.314
  })

  model({
    # Linear predictor of the Cox model. Under proportional hazards hr is
    # constant in time: h(t) = h0(t) * hr for the unreported baseline h0(t).
    pyridoxine_200mg <- (DOSE_PYRIDOXINE_MG >= 200) * (1 - DOSE_PYRIDOXINE_MISSING)
    lhr <- cov_cl_indiv_haz * CL_INDIV + cov_age_haz * AGE + cov_hiv_pos_haz * HIV_POS +
      cov_dose_pyridoxine_200mg_haz * pyridoxine_200mg +
      cov_dose_pyridoxine_missing_haz * DOSE_PYRIDOXINE_MISSING
    hr <- exp(lhr)
  })
}
