Webb_2016_azilsartan <- function() {
  description <- "Two-compartment population PK model with first-order absorption, a fixed absorption lag time and first-order elimination for azilsartan (AZL), the active moiety of the oral prodrug azilsartan medoxomil (AZL-M), in hypertensive children and adolescents aged 4-16 years and healthy adults given a single oral dose (Webb 2016). Body weight scales CL/F (exponent 0.75) and the central volume V2/F (exponent 1) at a 70 kg reference; Q/F and V3/F are fixed and not weight-scaled. The pediatric granule-for-oral-suspension formulation has a 4.9-fold faster absorption rate and a fixed relative bioavailability of 1.2 versus the tablet. Dose amounts are azilsartan equivalents (mg AZL-M x 456.45/568.53)."
  reference <- "Webb NJA, Wells T, Tsai M, Zhao Z, Juhasz A, Dudkowski C. Single-dose pharmacokinetics and safety of azilsartan medoxomil in children and adolescents with hypertension as compared to healthy adults. Eur J Clin Pharmacol. 2016;72(4):447-457. doi:10.1007/s00228-015-1987-8"
  vignette <- "Webb_2016_azilsartan"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  compartmentData <- list(
    depot = list(analyte = "azilsartan", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "azilsartan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "azilsartan", units = "mg", specimen = "plasma", verified = TRUE)
  )
  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric power scaling P_i = P_pop * (WT_i / 70)^b with b = 0.75 for systemic clearance CL/F and b = 1.0 for the volume of distribution V2/F; part of the structural base model, not estimated (Webb 2016 Methods 'Model-based PK simulation', equation 1 and following text). Q/F and V3/F carry no weight term (the text names only CL/F and the volume of distribution, and the model's own VPC median for the 4-5-year cohort reproduces only with Q/F and V3/F unscaled). Analysis population 13.9-96.5 kg (Webb 2016 Supplementary Table S1).",
      source_name = "WT"
    ),
    FORM_GRANULE = list(
      description = "Pediatric granule-for-oral-suspension formulation indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (AZL-M 20 mg / 40 mg tablet)",
      notes = "1 = cohort 3 children (4-5 years) dosed with AZL-M 0.66 mg/kg as a suspension of reconstituted granules (10 mg AZL-M sachets) in water; 0 = cohorts 1a, 1b and 2 dosed with 1-2 AZL-M tablets. The granules multiply ka by the estimated factor 4.9 and F1 by the fixed relative bioavailability 1.2 (Webb 2016 Supplementary Table S4 'Formulation on KA' and 'Formulation on Relative Bioavailability [F]'; Methods 'Model-based PK simulation'). In the source data the formulation is confounded with the youngest cohort.",
      source_name = "Cohort 3 / formulation"
    )
  )
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Evaluated on top of the weight scaling; did not improve the fit significantly and was not retained (Webb 2016 Methods 'Model-based PK simulation')."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Gender on CL/F was significant at p = 0.05 (about 25% difference between males and females, about 10% reduction in the IIV of CL/F) but judged not clinically relevant and not retained (Webb 2016 Results 'Modeling and simulation'). No estimate is printed."
    ),
    RACE_WHITE = list(
      description = "White race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Race was evaluated and not retained (Webb 2016 Methods 'Model-based PK simulation'); the paper does not say which race contrast was tested."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (Schwartz formula)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "eGFR estimated from serum creatinine with the Schwartz formula was evaluated and not retained (Webb 2016 Methods 'Model-based PK simulation')."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Initial models used BSA instead of body weight for the size scaling and gave similar results; body weight was kept (Webb 2016 Methods and Discussion)."
    )
  )
  population <- list(
    species = "human",
    n_subjects = 29L,
    n_studies = 1L,
    age_range = "4-16 years (pediatric cohorts) and 18-45 years (healthy adults)",
    weight_range = "13.9-96.5 kg",
    sex_female_pct = 37.9,
    race_ethnicity = c(White = 72.4, Black = 24.1, Asian = 3.4),
    disease_state = "Hypertension (SBP and/or DBP >= 95th percentile for gender, age and height) in the pediatric cohorts; healthy normotensive adults in cohort 1b.",
    dose_range = "Single oral dose of AZL-M. Cohorts 1a and 2 (6-16 years) by weight band: 20 mg (20 to <40 kg), 40 mg (40 to <80 kg) or 60 mg (80-100 kg) as tablets; cohort 3 (4-5 years) 0.66 mg/kg as granules for oral suspension; cohort 1b adults 80 mg as tablets. Individual pediatric doses 0.51-0.97 mg/kg.",
    regions = "United Kingdom (3 centres) and United States (6 centres).",
    notes = "Phase 1 open-label single-dose study NCT01078376: cohort 1a adolescents 12-16 years (n = 9), cohort 1b gender-matched healthy adults (n = 9), cohort 2 children 6-11 years (n = 8), cohort 3 children 4-5 years (n = 3). Plasma AZL sampled predose and to 24 h postdose (10 samples in cohorts 1 and 2; 6 in cohort 3). Demographics from Webb 2016 Supplementary Table S1; the paper does not state whether every enrolled subject entered the population PK dataset."
  )
  ini({
    # Structural parameters, typical values for a 70 kg subject (Webb 2016
    # Supplementary Table S4, 'Final Parameter Estimate, Typical Value').
    lcl <- log(1.4); label("Apparent clearance CL/F at 70 kg (L/h)") # Webb 2016 Table S4: CL/F = 1.4 L/h (%SEM 8.6)
    lvc <- log(8.4); label("Apparent central volume V2/F at 70 kg (L)") # Webb 2016 Table S4: V2/F = 8.4 L (%SEM 4.0)
    lq <- fixed(log(0.6)); label("Apparent intercompartmental clearance Q/F (L/h)") # Webb 2016 Table S4: Q/F = 0.6 L/h FIXED
    lvp <- fixed(log(15.5)); label("Apparent peripheral volume V3/F (L)") # Webb 2016 Table S4: V3/F = 15.5 L FIXED
    lka <- log(1.0); label("Absorption rate constant ka, tablet (1/h)") # Webb 2016 Table S4: KA = 1.0 1/h (%SEM 24.1)
    ltlag <- fixed(log(0.2)); label("Absorption lag time ALAG1 (h)") # Webb 2016 Table S4: ALAG1 = 0.2 h FIXED

    # Allometric weight exponents, fixed (reference 70 kg)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Webb 2016 Methods 'Model-based PK simulation': b = 0.75 for systemic clearance
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V2/F (unitless)") # Webb 2016 Methods 'Model-based PK simulation': b = 1.0 for volume of distribution

    # Granule formulation effects relative to the tablet
    cov_form_granule_ka <- 4.9; label("Ratio of ka for the granule suspension vs the tablet (unitless)") # Webb 2016 Table S4: Formulation on KA = 4.9 (%SEM 66.0)
    cov_form_granule_fdepot <- fixed(1.2); label("Relative bioavailability F1 of the granule suspension vs the tablet (unitless)") # Webb 2016 Table S4: Formulation on Relative Bioavailability [F] = 1.2 FIXED; Methods: from an adult granule-vs-tablet bioequivalence study (AUC ratio 118%)

    # IIV (log-normal variances)
    etalcl ~ 0.116 # Webb 2016 Results 'Modeling and simulation': CL/F IIV 0.116 (34 %CV); Table S4: 34.1 %CV (%SEM 42.0)
    etalka ~ 0.490 # Webb 2016 Results 'Modeling and simulation': ka IIV 0.490 (70 %CV); Table S4: 70.0 %CV (%SEM 36.6)

    # Residual error. Table S4 prints the residual error 0.04 (a NONMEM SIGMA
    # variance, so proportional SD = sqrt(0.04) = 0.2) and the 'Ratio of
    # Additive to Proportional Residual Error' 488 ng/mL, so the additive SD is
    # 488 * 0.2 = 97.6 ng/mL.
    propSd <- 0.2; label("Proportional residual error (fraction)") # Webb 2016 Table S4: Residual Error = 0.04 (%SEM 14.7); sqrt(0.04) = 0.2
    addSd <- 97.6; label("Additive residual error (ng/mL)") # Webb 2016 Table S4: Ratio of Additive to Proportional Residual Error = 488 (%SEM 8.3); 488 * 0.2 = 97.6
  })
  model({
    # Individual parameters; CL/F and V2/F scale allometrically with weight
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp)
    # Granules multiply the tablet ka by cov_form_granule_ka
    ka <- exp(lka + etalka) * (1 + (cov_form_granule_ka - 1) * FORM_GRANULE)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(depot) <- exp(ltlag)
    # F1 = 1 for the tablet; the granule suspension carries the fixed ratio
    f(depot) <- 1 + (cov_form_granule_fdepot - 1) * FORM_GRANULE

    # mg / L = ug/mL; x 1000 for ng/mL
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
