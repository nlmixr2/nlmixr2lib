Zufferey_2021_enoxaparin <- function() {
  description <- paste(
    "One-compartment first-order absorption population PK model of anti-factor Xa",
    "activity after subcutaneous enoxaparin in 95 critically ill adult ICU",
    "patients with laboratory-confirmed COVID-19 (Zufferey 2021). Apparent",
    "clearance CL/F scales with CKD-EPI estimated glomerular filtration rate",
    "(power exponent 0.18, reference 87 mL/min); apparent volume of distribution",
    "V/F scales proportionally with actual body weight (exponent fixed to 1,",
    "reference 85 kg). Exponential inter-individual variability on CL/F and V/F",
    "and proportional residual error; no inter-individual variability on ka."
  )
  reference <- paste(
    "Zufferey PJ, Dupont A, Lanoiselee J, Bauters A, Poissy J, Goutay J,",
    "Jean L, Caplan M, Levy L, Susen S, Delavenne X. Pharmacokinetics of",
    "enoxaparin in COVID-19 critically ill patients. Thromb Res.",
    "2021;205:120-127. doi:10.1016/j.thromres.2021.07.010"
  )
  vignette <- "Zufferey_2021_enoxaparin"
  units <- list(time = "h", dosing = "IU", concentration = "IU/mL")

  compartmentData <- list(
    depot = list(
      analyte = "enoxaparin",
      units = "IU",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "enoxaparin",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Actual body weight at ICU admission",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed at ICU admission (Table 1: mean 88 +/- 17 kg, range",
        "55-150 kg). Scales V/F linearly as (WT / 85)^1 per Table 2 equation",
        "V (L) = theta3 * (Wt/85). Note that the Results text states an actual",
        "body weight of 88 kg (the cohort mean), whereas the Table 2 equation",
        "uses 85 kg; the printed Table 2 equation is followed."
      ),
      source_name = "Wt"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate at ICU admission by the CKD-EPI formula",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed at ICU admission (Table 1: mean 87 +/- 22, range 14-138;",
        "14% < 60). Table 1 and Table 2 label the unit as mL/min while the",
        "Discussion uses mL/min/1.73 m^2 (standard CKD-EPI BSA-normalized",
        "scale). Stored under the canonical CRCL column per",
        "inst/references/covariate-columns.md. Power scaling on CL/F as",
        "(CRCL / 87)^0.18 per Table 2. Cockcroft-Gault CrCl (Table 1: mean",
        "115 +/- 54 mL/min) was also screened and not retained."
      ),
      source_name = "eGFR"
    )
  )

  covariatesDataExcluded <- list(
    LBM = list(
      description = "Lean body weight at ICU admission",
      units = "kg",
      type = "continuous",
      notes = "Screened during stepwise covariate modelling (p < 0.001 threshold) and not retained; actual body weight provided a better fit (Methods and Discussion)."
    ),
    AGE = list(
      description = "Age at ICU admission",
      units = "years",
      type = "continuous",
      notes = "Table 1: mean 63 +/- 11 years (range 29-82). Screened during stepwise covariate modelling and not retained."
    ),
    HT = list(
      description = "Height at ICU admission",
      units = "cm",
      type = "continuous",
      notes = "Screened during stepwise covariate modelling and not retained (Methods)."
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Table 1: 22 female (23%). Screened as categorical covariate during stepwise covariate modelling and not retained."
    ),
    SOFA = list(
      description = "Sequential Organ Failure Assessment score at ICU admission",
      units = "score",
      type = "continuous",
      notes = paste(
        "Table 1: mean 4.6 +/- 2.7 (range 1-12). Screened as a categorical",
        "disease-severity covariate alongside the WHO Ordinal Scale for",
        "Clinical Improvement (OSCI; Table 1: score 4 in 35%, 5 in 18%, 6 in",
        "29%, 7 in 18%, n = 94) and neither was retained."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 95L,
    n_studies = 1L,
    n_observations = 391L,
    age_range = "29-82 years",
    age_mean_sd = "63 +/- 11 years",
    weight_range = "55-150 kg",
    weight_mean_sd = "88 +/- 17 kg",
    bmi_mean_sd = "29 +/- 6 kg/m^2 (40% >= 30 kg/m^2; n = 90)",
    sex_female_pct = 23,
    race_ethnicity = "Not reported (two French university-hospital ICU cohorts)",
    disease_state = paste(
      "Critically ill adult ICU patients with laboratory-confirmed SARS-CoV-2",
      "infection receiving subcutaneous enoxaparin for VTE prophylaxis or",
      "treatment; SOFA score 4.6 +/- 2.7 (range 1-12), WHO OSCI score 4 (35%),",
      "5 (18%), 6 (29%), 7 (18%) (n = 94), 47% requiring invasive mechanical",
      "ventilation; D-Dimer 3047 +/- 3651 ng/mL (range 0-20000), fibrinogen",
      "6.9 +/- 1.6 g/L (range 2.8-11); VTE in 25 patients (26%, 20 pulmonary",
      "embolism), major bleeding in 3 patients (3.2%)."
    ),
    dose_range = paste(
      "Subcutaneous enoxaparin: prophylactic <=60 mg qd (36%), intermediate",
      "40 or 60 mg bid (38%), or therapeutic 1 mg/kg bid (26%) at ICU",
      "admission (1 mg = 100 IU anti-Xa; mean 19.5 doses per patient)."
    ),
    regions = "France (University Hospitals of Lille and Saint-Etienne)",
    renal_function = paste(
      "CKD-EPI eGFR mean 87 +/- 22 mL/min (range 14-138; 14% < 60 mL/min);",
      "Cockcroft-Gault CrCl mean 115 +/- 54 mL/min."
    ),
    notes = paste(
      "Retrospective multicenter ICU cohort from February to April 2020",
      "(Zufferey 2021 Table 1). A total of 391 plasma anti-Xa samples (mean",
      "3.9 per patient, range 1-13) were measured by chromogenic assay (LLOQ",
      "0.05 IU/mL; 24 samples [6.1%] BLQ handled via right-truncated Gaussian",
      "in MonolixSuite 2020 SAEM)."
    )
  )

  ini({
    # Structural PK parameters (Zufferey 2021 Table 2; MonolixSuite 2020 SAEM).
    # Anti-Xa activity units throughout (dose in IU where 1 mg = 100 IU;
    # concentration in IU/mL; V in L; CL in L/h).
    lka <- log(0.48); label("First-order absorption rate constant (1/h)")                          # Table 2: Ka = 0.48 h^-1 (RSE 20.9%)
    lcl <- log(1.1);  label("Apparent clearance CL/F at CKD-EPI eGFR of 87 mL/min (L/h)")          # Table 2: theta1 = 1.1 L/h (RSE 5.3%)
    lvc <- log(17.9); label("Apparent central volume V/F at 85 kg body weight (L)")                # Table 2: theta3 = 17.9 L (RSE 9.2%)

    # Covariate effects (Zufferey 2021 Table 2 and Methods/Results).
    cov_crcl_cl <- 0.18;    label("Power exponent of CKD-EPI eGFR on CL/F (unitless)")               # Table 2: theta2 = 0.18 (RSE 8.3%)
    cov_wt_vc   <- fixed(1); label("Allometric exponent of body weight on V/F (unitless)")           # Methods and Results: regression coefficient of body weight fixed to 1 for V; Table 2: V = theta3 * (Wt/85)

    # Inter-individual variability (Zufferey 2021 Table 2).
    # Monolix reports log-normal omega as the standard deviation of eta
    # (0.40 for CL/F, 0.44 for V/F); nlmixr2 ini() uses variance (omega^2).
    # No IIV was estimated on Ka (Results: IIVs estimated for Cl and V only).
    etalcl ~ 0.16   # Table 2: CL IIV = 0.40 (RSE 20.3%), Monolix omega SD; variance = 0.40^2 = 0.16
    etalvc ~ 0.1936 # Table 2: V IIV = 0.44 (RSE 9.8%), Monolix omega SD; variance = 0.44^2 = 0.1936

    # Residual variability (Zufferey 2021 Methods and Table 2).
    # Methods define aXa = f + (a_PK + b_PK * f) * eps with eps ~ N(0, 1);
    # Results select proportional error (a_PK = 0). Table 2 prints row label
    # 'sigma^2 proportional (CV%)' = 0.28 (RSE 4.9%), corresponding to Monolix
    # proportional error SD b_PK = 0.28 (28% CV).
    propSd <- 0.28; label("Proportional residual error on anti-Xa activity (fraction)")            # Table 2: proportional error b_PK = 0.28 (RSE 4.9%)
  })

  model({
    # Individual PK parameters (Zufferey 2021 Table 2).
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (CRCL / 87)^cov_crcl_cl
    vc <- exp(lvc + etalvc) * (WT / 85)^cov_wt_vc

    # Micro-constant and one-compartment first-order absorption ODEs.
    kel <- cl / vc

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # Dose in IU anti-Xa (1 mg enoxaparin = 100 IU) and vc in L give central/vc
    # in IU/L; divide by 1000 mL/L to obtain plasma anti-Xa activity in IU/mL.
    Cc <- central / (vc * 1000)
    Cc ~ prop(propSd)
  })
}
