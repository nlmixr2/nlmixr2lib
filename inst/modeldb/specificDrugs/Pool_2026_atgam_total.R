Pool_2026_atgam_total <- function() {
  description <- "Two-compartment linear population PK model for intravenous total (horse IgG) anti-thymocyte globulin (ATGAM) in adult patients with immune-mediated aplastic anemia (Pool 2026)."
  reference <- "Pool ES, Pothast CR, Gennesse SM, van Egmond EHM, Giezen JM, Veld SAJ, Toes REM, Koning F, Halkes CJM, Heemskerk MHM, Moes DJAR, Tjon JML. Selective lymphodepletion underlies the efficacy of horse anti-thymocyte globulin-based immunosuppressive therapy in aplastic anemia. Haematologica. 2026;111(7):2353-2365. doi:10.3324/haematol.2025.300002"
  vignette <- "Pool_2026_atgam"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "equine anti-thymocyte globulin (total horse IgG)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "equine anti-thymocyte globulin (total horse IgG)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight at diagnosis",
      units = "kg",
      type = "continuous",
      notes = "Screened as a power covariate on CL and Vc (Online Supplementary Table S3 Model 6: CL = THETA1 * (WT/MWT)^THETA5, Vc = THETA2 * (WT/MWT)^THETA6); increased OFV by +6.48 vs final Model 4 and was not retained. Cohort median 80 kg (range 51-120 kg; Table 1)."
    ),
    AGE = list(
      description = "Age at diagnosis",
      units = "years",
      type = "continuous",
      notes = "Screened visually during covariate evaluation (Online Supplementary Methods, p. 4); not retained. Cohort median 54 years (range 20-79 years; Table 1)."
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "categorical",
      notes = "Screened visually during covariate evaluation (Online Supplementary Methods, p. 4); not retained. Cohort 18 female / 26 male (40.9% female; Table 1)."
    ),
    LYMPH_ABS = list(
      description = "Absolute peripheral-blood lymphocyte count prior to ATGAM infusion",
      units = "10^6 cells/L",
      type = "continuous",
      notes = "Screened during covariate evaluation (Online Supplementary Methods, p. 4); not retained. Cohort median 1375 x 10^6/L (range 260-2890 x 10^6/L, missing in 2 patients; Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 44L,
    n_studies = 1L,
    n_observations = 381L,
    age_range = "20-79 years",
    age_median = "54 years",
    weight_range = "51-120 kg",
    weight_median = "80 kg",
    bmi_range = "17.6-34.3 kg/m^2",
    bmi_median = "24.7 kg/m^2",
    height_range = "156-198 cm",
    height_median = "176 cm",
    sex_female_pct = 40.9,
    race_ethnicity = "Not reported",
    disease_state = "Treatment-naive adult immune-mediated aplastic anemia (7 non-severe, 23 severe, 14 very severe AA); baseline median total lymphocyte count 1375 x 10^6/L (range 260-2890 x 10^6/L, n = 42)",
    dose_range = "40 mg/kg/day IV infused over 12 hours for 4 consecutive days (standard Dutch guideline regimen; exceptions: one patient 2 days ATGAM, UPN9 4 days with 2-day break after day 2), combined with oral ciclosporin 5 mg/kg/day for at least 6 months",
    regions = "The Netherlands (Leiden University Medical Center, Leiden)",
    notes = "Table 1 and Online Supplementary Methods/Tables S3, S5 of Pool 2026. Total ATGAM (all horse IgG) plasma concentrations quantified by sandwich ELISA in ug/mL. Samples collected before each infusion and up to 82 days after first infusion (median 9, range 4-13 samples/patient). Fitted in NONMEM v7.4.4 (FOCE+I) and externally validated against Pfizer ATGAM prescribing-information peak concentrations (10 and 20 mg/kg/day x 8 days; Online Supplementary Figure S12)."
  )

  ini({
    # Structural PK parameters: final estimates from Online Supplementary Table S5 (p. 11).
    # Note: the printed NONMEM control stream (p. 16) carries prior-iteration initial values
    # (CL = 0.424, V1 = 3.23, Q = 0.0299, Prop = 0.353, Add = 0.00001 FIX); final Table S5
    # estimates are used here. Dose in mg, volume in L -> central/vc in mg/L = ug/mL.
    lcl <- log(0.426);        label("Clearance of total ATGAM (L/day)")                    # Table S5 Mean CL = 0.426 L/day (RSE 8%, bootstrap median 0.42, 95% CI 0.36-0.50)
    lvc <- log(3.22);         label("Central volume of distribution of total ATGAM (L)")   # Table S5 Mean Vc = 3.22 L (RSE 8%, bootstrap median 3.17, 95% CI 2.65-3.67)
    lq  <- log(0.032);        label("Intercompartmental clearance of total ATGAM (L/day)") # Table S5 Mean Q = 0.032 L/day (RSE 12%, bootstrap median 0.03, 95% CI 0.01-0.15)
    lvp <- fixed(log(0.949)); label("Peripheral volume of distribution of total ATGAM (L)") # Table S5 Mean Vp = 0.949 L (fixed; bootstrap 0.95-0.95); Supp p. 16 THETA(4) = (0.949) FIX

    # Inter-individual variability: diagonal OMEGA (Table S3 Model 4; adding CL-Vc block in
    # Model 5 gave delta-OFV -4.79, not meeting p <= 0.01 threshold of -6.63). Converted from
    # Table S5 IIV% using omega^2 = (CV%/100)^2 matching the authors' sqrt(omega^2) convention
    # verified in the active and total NONMEM control streams (p. 16 prints 0.194, 0.318, 8.74).
    etalcl ~ 0.1936   # Table S5 IIV CL = 44% (RSE 14%, shrinkage 10%); 0.44^2 = 0.1936 (Supp p. 16 $OMEGA = 0.194)
    etalvc ~ 0.327184 # Table S5 IIV Vc = 57.2% (RSE 10%, shrinkage 4%); 0.572^2 = 0.327184 (Supp p. 16 $OMEGA = 0.318)
    etalq  ~ 8.41     # Table S5 IIV Q = 290% (RSE 17%, shrinkage 41%); 2.90^2 = 8.41 (Supp p. 16 $OMEGA = 8.74)

    # Residual variability (Online Supplementary Table S5 and Table S3 Model 4).
    propSd <- 0.355;        label("Proportional residual SD for total ATGAM (fraction)") # Table S5 'Proportional error (CV%)' = 0.355 (RSE 10%, bootstrap median 0.35, 95% CI 0.28-0.42)
    addSd  <- fixed(0.0001); label("Additive residual SD for total ATGAM (ug/mL)")       # Table S5 'Additional error (ug/mL)' = 0.0001 fixed (bootstrap 0.0001-0.0001); Table S3 Model 4 'Additive error fixed to 0.0001'
  })

  model({
    # Individual PK parameters (Online Supplementary p. 15 $PK)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q  <- exp(lq + etalq)
    vp <- exp(lvp)

    # Micro-rate constants (Online Supplementary p. 15 $PK)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment linear ODE system (Online Supplementary p. 15 $DES, Figure S7)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Central concentration in ug/mL (dose in mg, vc in L; 1 mg/L = 1 ug/mL)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
