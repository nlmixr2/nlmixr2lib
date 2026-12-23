Huang_2019_busulfan <- function() {
  description <- paste(
    "One-compartment IV population PK model with first-order elimination for",
    "a 0.8 mg/kg intravenous busulfan test dose in adults (19-58 years)",
    "receiving a twice-daily intravenous busulfan-based conditioning regimen",
    "before haematopoietic cell transplantation (Ruijin Hospital, Shanghai).",
    "No covariates were retained; log-normal between-subject variability on",
    "CL and V and a proportional residual error. The model was the Bayesian",
    "prior for a 2- and 6-hour limited-sampling scheme (Huang 2019)."
  )
  reference <- paste(
    "Huang J, Li Z, Liang W, Chen B, Hu J, Yang W. Accurate Prediction of",
    "Initial Busulfan Exposure Using a Test Dose With 2- and 6-Hour Blood",
    "Sampling in Adult Patients Receiving a Twice-Daily Intravenous",
    "Busulfan-Based Conditioning Regimen. J Clin Pharmacol.",
    "2019;59(5):638-645. doi:10.1002/jcph.1354."
  )
  vignette <- "Huang_2019_busulfan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Busulfan plasma concentrations by LC-ESI-MS/MS (Methods, 'Blood Sampling
  # and Analysis'); intravenous infusion straight into the systemic
  # circulation through a peripherally inserted central catheter.
  compartmentData <- list(
    central = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  # Screened by stepwise selection (Methods, 'Pharmacokinetic Analysis and
  # PPK-Based Limited Sampling Model') and not retained: 'There were no
  # significant covariables relating to busulfan CL' (Results) and 'No
  # covariables had a significant impact on busulfan CL' (Discussion).
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Screened and not retained. The Table 2 footnote says 'PPK parameters",
        "were normalized to a 60-kg adult', but no scaling form or exponent is",
        "given anywhere in the paper and Methods, Results and Discussion all",
        "state no covariate was retained. The unscaled CL of 12.015 L/h at",
        "the cohort mean weight of 65.5 kg is 3.057 mL/min/kg, matching the",
        "noncompartmental CLT of 3.05 mL/min/kg, so the estimates are used",
        "without weight scaling. Cohort weight 65.5 +/- 7.1 kg (Table 1)."
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened and not retained. Median 32 years (range 19-58; Table 1)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened and not retained. 9 of 20 subjects (45%) were female (Table 1: 11 male)."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened and not retained; the paper reports no BSA summary."
    ),
    DIS_PRIMARY = list(
      description = "Primary disease category",
      units = "(categorical)",
      type = "categorical",
      notes = paste(
        "Screened and not retained. Name is descriptive only (never enters",
        "model()). Lymphoma 7, MDS 4, ALL 3, AML 3, CLL 1, CML 1, severe",
        "aplastic anaemia 1 (Table 1)."
      )
    ),
    REGIMEN = list(
      description = "Conditioning regimen",
      units = "(categorical)",
      type = "categorical",
      notes = paste(
        "Screened and not retained. Name is descriptive only (never enters",
        "model()). BU-FLU-ATG 9, CBV-gemcitabine 7, BU-FLU-CY 2, BU-CY 1,",
        "CLA-BU 1 (Table 1). The Discussion adds that fludarabine was not a",
        "significant covariate on busulfan clearance."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    n_observations = 280L,
    age_range = "19-58 years",
    age_median = "32 years",
    weight_mean_sd = "65.5 +/- 7.1 kg",
    height_mean_sd = "169.1 +/- 7.9 cm",
    sex_female_pct = 45,
    race_ethnicity = "Chinese (single centre in Shanghai; not tabulated)",
    disease_state = paste(
      "Adults receiving intravenous busulfan as part of the conditioning",
      "regimen for haematopoietic cell transplantation: 13 allogeneic (10",
      "matched sibling, 3 matched unrelated donor) and 7 autologous. Lymphoma",
      "7, myelodysplastic syndrome 4, acute lymphoblastic leukaemia 3, acute",
      "myeloid leukaemia 3, chronic lymphocytic leukaemia 1, chronic myeloid",
      "leukaemia 1, severe aplastic anaemia 1. BMI normal 14, overweight 6."
    ),
    dose_range = paste(
      "Test dose of 0.8 mg/kg intravenous busulfan once, 2 days before the",
      "conditioning regimen, then 1.6 mg/kg twice daily (not adjusted) for 6",
      "or 8 doses. Dosing on actual body weight, or ideal body weight when",
      "BMI > 24 kg/m^2. Fixed infusion rate, 2 h for the 1.6 mg/kg dose. Only",
      "the test-dose data were used to fit the model."
    ),
    regions = "China (Ruijin Hospital, Shanghai Jiaotong University School of Medicine)",
    notes = paste(
      "Enrolled March-August 2017. Samples before and 0.5, 1, 2, 3, 4, 6 and",
      "10 h after the start of the test-dose and first-dose infusions (7 per",
      "profile x 2 profiles x 20 patients = 280 concentrations); LC-ESI-MS/MS,",
      "linear 25-2500 ng/mL. Phoenix NLME 1.4, extended least squares.",
      "Concomitant phenytoin 100 mg twice daily (all) and oral metronidazole",
      "200 mg three times daily."
    )
  )

  ini({
    # Typical values. Table 2 prints 12.02 L/h and 50.94 L; the Results text
    # gives the same estimates to more digits (12.015 L/h and 50.936 L).
    lcl <- log(12.015); label("Clearance (L/h)")  # Results p. 640 '12.015 L/h'; Table 2 CL 12.02 (bootstrap 12.01, 95% CI 11.18-12.92)
    lvc <- log(50.936); label("Volume of distribution (L)")  # Results p. 640 '50.936 L'; Table 2 Vd 50.94 (bootstrap 50.99, 95% CI 46.46-55.87)

    # Between-subject variability, P = Ppop * exp(eta) (Methods). Table 2
    # prints 'Omega1 CL' = 0.15 and 'Omega1 Vd' = 0.19 with no scale. They are
    # read as standard deviations of eta: the SD reading reproduces the
    # noncompartmental dispersion (CLT CV 18.4%, Vd CV 20.9%) and the Figure 2C
    # VPC band, whereas a variance reading roughly doubles both. The Results
    # '4.44%' CV of CL is the relative standard error of the CL estimate, not
    # an IIV (see the article's Assumptions and deviations).
    etalcl ~ 0.0225  # Table 2 'Omega1 CL' = 0.15 read as SD; 0.15^2
    etalvc ~ 0.0361  # Table 2 'Omega1 Vd' = 0.19 read as SD; 0.19^2

    # 'Residual variability was described by a proportion error model'
    # (Methods).
    propSd <- 0.203; label("Proportional residual error (fraction)")  # Table 2 sigma 0.203 (bootstrap 0.202, 95% CI 0.151-0.264)
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    # One compartment with first-order elimination (Methods); the dose is a
    # zero-order intravenous infusion into central.
    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
