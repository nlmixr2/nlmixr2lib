Lv_2026_doxycycline <- function() {
  description <- paste(
    "One-compartment population PK model for intravenous doxycycline in",
    "Chinese children aged 1.8-13.2 years with severe refractory Mycoplasma",
    "pneumoniae pneumonia (Lv 2026). First-order elimination; body weight",
    "enters a priori by allometric scaling to 70 kg with fixed exponents",
    "(0.75 on CL, 1 on V). Exponential IIV on CL only (IIV on V fixed to",
    "zero by the authors); proportional residual error."
  )
  reference <- paste(
    "Lv M, Zhou Y, Xu S, Su Y, Tang Y, Zhang S, Chang Z, Xie F, Tao X.",
    "Population Pharmacokinetic Modeling and Exposure Assessment for",
    "Doxycycline in Chinese Pediatric Patients with Severe Refractory",
    "Mycoplasma pneumoniae Pneumonia. Pharmaceutics. 2026;18(11):1477.",
    "doi:10.3390/pharmaceutics18111477."
  )
  vignette <- "Lv_2026_doxycycline"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "doxycycline", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL as (WT / 70)^0.75 and V as (WT / 70)^1, both exponents",
        "fixed a priori (Methods 2.3.2; Table 3 footnote equations",
        "CL = 5.08 x (BW/70)^0.75 x exp(eta_CL), V = 56.57 x (BW/70)).",
        "Observed range 12-73 kg, median 26.5 kg (Table 1). The 70 kg",
        "reference is an adult anchor, outside most of the observed range."
      ),
      source_name = "BW"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened (Methods 2.3.2) but not retained: collinear with body",
        "weight (r > 0.8); no maturation function was tested because only",
        "one patient was younger than 2 years (Results 3.2.2)."
      )
    ),
    HT = list(
      description = "Height.",
      units = "cm",
      type = "continuous",
      notes = "Screened; not retained (collinear with body weight, Results 3.2.2)."
    ),
    SEXF = list(
      description = "Female-sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      notes = "Screened; not retained (Results 3.2.2)."
    ),
    AST = list(
      description = "Aspartate aminotransferase.",
      units = "U/L",
      type = "continuous",
      notes = "Screened; not retained (Results 3.2.2)."
    ),
    ALT = list(
      description = "Alanine aminotransferase.",
      units = "U/L",
      type = "continuous",
      notes = "Screened; not retained (Results 3.2.2)."
    ),
    TBILI = list(
      description = "Total bilirubin.",
      units = "umol/L",
      type = "continuous",
      notes = "Screened; not retained (Results 3.2.2)."
    ),
    DBIL = list(
      description = "Direct bilirubin.",
      units = "umol/L",
      type = "continuous",
      notes = "Screened; not retained (Results 3.2.2)."
    ),
    ALP = list(
      description = "Alkaline phosphatase.",
      units = "U/L",
      type = "continuous",
      notes = "Screened; not retained (Results 3.2.2)."
    ),
    ALB = list(
      description = "Serum albumin.",
      units = "g/L",
      type = "continuous",
      notes = "Screened; not retained (Results 3.2.2)."
    ),
    BUN = list(
      description = "Blood urea nitrogen.",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened; not retained (Results 3.2.2)."
    ),
    CREAT = list(
      description = "Serum creatinine.",
      units = "umol/L",
      type = "continuous",
      notes = "Screened; not retained (Results 3.2.2)."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (bedside Schwartz).",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = paste(
        "eGFR from the modified (bedside) Schwartz equation with k = 0.413,",
        "height in cm and serum creatinine in umol/L converted to mg/dL",
        "(Methods Eq. 1). Screened; not retained (Results 3.2.2)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 68,
    n_studies = 1,
    n_observations = 81,
    age_range = "1.8-13.2 years (mean 8.00, median 8.10 years)",
    age_median = "8.10 years",
    weight_range = "12-73 kg",
    weight_median = "26.5 kg",
    sex_female_pct = 45.6,
    race_ethnicity = "Chinese (single centre, China)",
    disease_state = paste(
      "severe refractory Mycoplasma pneumoniae pneumonia (persistent fever,",
      "progressive radiological findings and severe pneumonia despite at",
      "least 7 days of macrolide therapy); all patients received",
      "concomitant glucocorticoids"
    ),
    dose_range = paste(
      "2.2 mg/kg intravenous every 12 h as a 1-2 h syringe-pump infusion,",
      "at most 200 mg/day (observed daily dose 48-200 mg, median 4.00",
      "mg/kg/day)"
    ),
    regions = "China (Children's Hospital Affiliated to Zhengzhou University)",
    notes = paste(
      "Prospective opportunistic sampling of residual blood, April 2023 to",
      "April 2025 (Methods 2.1-2.2); 81 samples, 1.3-15.8 h after dose.",
      "Total plasma doxycycline by HPLC-MS/MS (linear range 0.0625-10",
      "mg/L); all concentrations (0.45-5.06 mg/L) were quantifiable.",
      "37 male / 31 female (Table 1). Phoenix NLME 8.4, FOCE ELS."
    )
  )

  ini({
    lcl <- log(5.08)
    label("Clearance at 70 kg (L/h)")
    # Table 3 'thetaCL (L/h/70 kg)' = 5.08 (RSE 4.71%); Table 2 row PK8 CLpop = 5.08

    lvc <- log(56.57)
    label("Volume of distribution at 70 kg (L)")
    # Table 3 'thetaV (L/70 kg)' = 56.57 (RSE 15.54%); Table 2 row PK8 V1pop = 56.57

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL (unitless)")
    # Methods 2.3.2 and Results 3.2.2: exponent fixed at 0.75 for CL

    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V (unitless)")
    # Methods 2.3.2 and Results 3.2.2: exponent fixed at 1 for V

    etalcl ~ 0.018 # Table 3 'CL (omega2)' = 0.018 (variance; RSE 28.42%, eta-shrinkage 44.41%)

    propSd <- 0.268
    label("Proportional residual error (fraction)")
    # Table 3 'Proportional error (%)' = 26.8 (RSE 7.72%); Table 2 row PK8 residual error = 0.27
  })

  model({
    # Table 3 footnote: CL = 5.08 x (BW/70)^0.75 x exp(eta_CL); V = 56.57 x (BW/70)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    kel <- cl / vc

    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
