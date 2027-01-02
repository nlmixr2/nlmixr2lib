MedinaAymerich_2026_rocuronium <- function() {
  description <- "Two-compartment IV population PK model for rocuronium in infants, children and adolescents (3 days to 17.6 years) receiving rocuronium as standard of care (Medina-Aymerich 2026). Clearance scales allometrically with total body weight (exponent 0.75, reference 70 kg) and as a power function of bedside-Schwartz estimated GFR (exponent 0.65, reference 91.43 mL/min/1.73 m^2); central volume scales linearly with body weight; intercompartmental clearance and peripheral volume are not weight-scaled. IIV on clearance only; proportional residual error."
  reference <- "Medina-Aymerich L, Ngo NB, Gonzalez D, Hornik CD, Al-Uzri A, Macintosh I, Goldstein SL, Vaughns J, T'Jong G, Turdalieva S, Greenberg RG, Benjamin DK Jr, Balevic SJ; Best Pharmaceuticals for Children Act - Pediatric Trials Network Steering Committee. Population Pharmacokinetics of Rocuronium in Infants, Children, and Adolescents. J Clin Pharmacol. 2026. doi:10.1002/jcph.70348"
  vignette <- "MedinaAymerich_2026_rocuronium"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Rocuronium was given intravenously, so the dose enters `central` directly.
  # Concentrations were measured in plasma by LC-MS/MS (Methods, Analytical
  # Methods). The peripheral compartment is a mathematical distribution space.
  compartmentData <- list(
    central = list(analyte = "rocuronium", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "rocuronium", units = "mg", specimen = "plasma", verified = FALSE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of CL (exponent 0.75) and V (exponent 1), normalized to 70 kg (Methods, PopPK Model Development; Equations 8-9). WT was not retained on Q or V2 (Results). Table 1 median 4.7 kg (range 3.28-105.30).",
      source_name = "WT"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate from the bedside Schwartz equation, BSA-normalized: eGFR (mL/min/1.73 m^2) = 0.413 * height (cm) / serum creatinine (mg/dL)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL normalized to the population median 91.43 mL/min/1.73 m^2 (Equation 8; Table 1 'All' median 91.43, range 31.29-330.40). Schwartz equation of Methods Equation 2 used for all ages in the primary analysis; a sensitivity analysis with 0.45 * HT / SCr for infants <= 1 year changed the estimates by <= 3.2% (Table S3). Missing serum creatinine (11 of 29 samples) was imputed with the median of the first valid values; when height was missing the population median eGFR was imputed. Stored under canonical CRCL (BSA-normalized creatinine-based GFR estimate).",
      source_name = "eGFR"
    )
  )

  # Screened on CL in the covariate search but not retained in the final model.
  covariatesDataExcluded <- list(
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "Recorded in days in the source (PNADY). Tested as a sigmoid maturation function (Equation 3; dOFV -9.09, TM50 confidence interval included zero), as a power function and as PNA-based categories (Methods S1; four-level grouping dOFV -11.1). Did not improve the fit after eGFR entered the model (Results).",
      source_name = "PNA"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "Recorded in the source as completed weeks of postnatal plus gestational age (PNA + 40 weeks when gestational age was missing; Table 1 footnote). Tested in the maturation and power functions of Equations 3-4; not retained.",
      source_name = "PMA"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "male",
      notes = "Tested as a multiplicative categorical effect on CL (Equation 5; Figures S1-S4); not retained.",
      source_name = "SEX"
    ),
    RACE_WHITE = list(
      description = "White race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "non-White (including unknown or not reported)",
      notes = "Tested as White vs non-White on CL (Equation 5; Methods); not retained.",
      source_name = "RACEW"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Evaluated with fat-free mass and lean body mass as alternative body-size descriptors to WT; WT was retained.",
      source_name = "BMI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 23L,
    n_studies = 1L,
    n_concentrations = 29L,
    age_range = "3 days to 17.6 years (postnatal age 0.01-17.62 years)",
    age_median = "0.23 years (84 days)",
    weight_range = "3.28-105.30 kg",
    weight_median = "4.7 kg",
    sex_female_pct = 34.8,
    race_ethnicity = c(
      White = 69.6,
      `Black or African American` = 8.7,
      `American Indian or Alaska Native` = 4.4,
      `Multiple races` = 4.4,
      `Unknown or not reported` = 13.0,
      `Hispanic or Latino` = 4.4
    ),
    age_group_counts = "8 birth to <28 days, 4 28 days to <=3 months, 3 >3 months to <=2 years, 2 >2 to <=11 years, 5 >11 to <=17 years, 1 >17 to <=20 years (Table 1)",
    disease_state = "Infants, children and adolescents receiving IV rocuronium as part of routine clinical care (clinical setting not collected); 3 of 23 received vasopressors on the PK day; 1 participant had below-normal age-specific eGFR",
    dose_range = "PK-day IV dose median 1 mg/kg (range 0.01-2.54 mg/kg); 89.3% of administrations completed within 5 min (median 2 min)",
    renal_function = "Bedside-Schwartz eGFR median 91.43 mL/min/1.73 m^2 (range 31.29-330.40)",
    regions = "United States, Canada and United Kingdom (Pediatric Trials Network sites)",
    notes = "Opportunistic sparse sampling in a Best Pharmaceuticals for Children Act - Pediatric Trials Network study; 28 participants contributed 38 samples, of which 23 participants and 29 concentrations entered the analysis (91.3% one sample each; sampling up to 32.3 h post-infusion). LC-MS/MS assay, LLOQ 20.04 ng/mL. NONMEM 7.5.1, FOCE-I."
  )

  ini({
    # Final-model estimates, Table 2 and Equations 8-11.
    lcl <- log(4.46); label("Clearance at WT = 70 kg and eGFR = 91.43 mL/min/1.73 m^2 (L/h)") # Table 2: CL 4.46 L/h/70 kg (RSE 10.2%)
    lvc <- log(12.7); label("Central volume at WT = 70 kg (L)") # Table 2: V 12.7 L/70 kg (RSE 22.8%)
    lq <- log(0.204); label("Intercompartmental clearance, not weight-scaled (L/h)") # Table 2: Q 0.204 L/h (RSE 27.2%)
    lvp <- log(3.44); label("Peripheral volume, not weight-scaled (L)") # Table 2: V2 3.44 L (RSE 36.9%)

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT on CL (unitless)") # Table 2: WT on CL exponent 0.75 fixed
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT on V (unitless)") # Table 2: WT on V exponent 1 fixed
    cov_crcl_cl <- 0.65; label("Power exponent of eGFR/91.43 on CL (unitless)") # Table 2: eGFR on CL exponent 0.65 (RSE 22%)

    # Table 2 footnote: CV% = sqrt(exp(OMEGA) - 1) * 100, so OMEGA = log(CV^2 + 1).
    etalcl ~ 0.155366 # log(0.410^2 + 1); Table 2: IIV CL 41.0% CV (RSE 35.4%, shrinkage 13.7%)

    # Table 2 footnote: proportional error % = sqrt(SIGMA) * 100.
    propSd <- 0.462; label("Proportional residual error (fraction)") # Table 2: proportional error 46.2% (RSE 33.9%, shrinkage 22.1%)
  })
  model({
    # Equations 8-11:
    #   CL (L/h) = 4.46 * (WT/70)^0.75 * (eGFR/91.43)^0.65
    #   V  (L)   = 12.7 * (WT/70)^1
    #   Q  (L/h) = 0.204
    #   V2 (L)   = 3.44
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (CRCL / 91.43)^cov_crcl_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volume in L give mg/L; x 1000 converts to ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
