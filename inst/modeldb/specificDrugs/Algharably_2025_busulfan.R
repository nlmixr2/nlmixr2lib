Algharably_2025_busulfan <- function() {
  description <- "Two-compartment population PK model for intravenous busulfan in pediatric patients undergoing hematopoietic stem cell transplantation, with body-weight allometric scaling normalized to 17.1 kg (fixed exponents 0.75 on CL and Q, 1 on Vc and Vp), sigmoidal postmenstrual-age maturation on CL, diagonal log-normal BSV on all disposition parameters, between-occasion variability (Days 1-4) on CL, and proportional residual error (Algharably 2025, PAGE 33 Abstr 11319)."
  reference <- "Algharably E, Gross J, Alasfar L, Kreutz R, Schulte J, Abulfathi A. Population Pharmacokinetics of Busulfan in Pediatric Patients Undergoing Hematopoietic Stem Cell Transplantation. PAGE 33 (2025) Abstr 11319 [www.page-meeting.org/?abstract=11319]."
  vignette <- "Algharably_2025_busulfan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Neither the PAGE abstract nor the poster explicitly states the bioanalytical
  # matrix (plasma vs whole blood); plasma is assumed as standard for clinical
  # busulfan TDM (Bartelink et al., 2012) and verified is set to FALSE on
  # central to record that the matrix was not printed in the source.
  compartmentData <- list(
    central = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "busulfan", units = "mg", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline total body weight normalized to the cohort median of 17.1 kg (range 4.8-78 kg; Poster Table 'Patients Characteristics' and 'Pop PK Summary Results'). Drives fixed allometric power scaling: (WT / 17.1)^0.75 on CL and Q (CL2), and (WT / 17.1)^1 on Vc (V) and Vp (V2).",
      source_name = "TBW"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Declared in YEARS (not the register default of months). The poster table and equation do not print a unit for PMA or PMA50, but 0.93^2.64 = 0.8256 matches the 0.82 constant in the poster equation CL_i = CL_pop * (TBW/17.1)^0.75 * PMA^2.64 / (PMA^2.64 + 0.82), and 0.93 years (~48.5 weeks) matches canonical pediatric busulfan hepatic maturation (~46-48 weeks PMA). For term-born children, PAGE (years) = postnatal age (years) + 40 / 52.14.",
      source_name = "PMA"
    ),
    OCC = list(
      description = "Treatment-day occasion index for between-occasion variability (BOV) on CL",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Four conditioning-day occasions, OCC = 1, 2, 3, 4 corresponding to Days 1-4 (Poster 'Pop PK Model Structure': 'Between occasion variability (BOV) (Day 1-4) on CL improved the model fit'). Records outside a defined occasion should carry OCC = 0, which zeroes every indicator and leaves CL at its between-subject value.",
      source_name = "OCC"
    )
  )

  # Covariates screened during model development (Abstract Methods/Results and
  # Poster Methods/Results) that did not improve model performance and were not
  # retained in the final model. Normal fat mass (NFM) was also screened as an
  # alternative body-size descriptor alongside BSA and FFM.
  covariatesDataExcluded <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened as an alternative body-size descriptor (Abstract Methods, Poster Methods); total body weight was retained instead."
    ),
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      notes = "Screened (alongside normal fat mass) as an alternative body-size descriptor (Abstract Methods, Poster Methods); total body weight was retained instead."
    ),
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      notes = "Screened as a covariate (Abstract Methods, Poster Methods); postmenstrual age (PAGE) carried the CL maturation signal instead. Cohort median 4.3 years (range 0.25-20.25 years; Poster Table 'Patients Characteristics')."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened but did not improve model performance (Abstract Results, Poster 'Pop PK Summary Results'). Cohort was 39% female (Abstract Results; Poster Table reports 38 [61%] male)."
    ),
    DIS_CANCER_PED = list(
      description = "Pediatric malignancy indication indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened as 'malignancy' (18/62 patients, 29%; Poster Table 'Patients Characteristics') but did not improve model performance (Abstract Results, Poster 'Pop PK Summary Results').",
      source_name = "malignancy"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened but did not improve model performance (Abstract Results, Poster 'Pop PK Summary Results'). Poster Table 'Patients Characteristics' reports median 38.7 (range 30.5-47.2) with printed unit 'mg/L', which is a typographical error for g/L.",
      source_name = "Baseline albumin"
    ),
    CONMED_PARA = list(
      description = "Concomitant paracetamol (acetaminophen) indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened as an interacting co-medication but did not improve model performance (Abstract Methods/Results, Poster Methods/'Pop PK Summary Results').",
      source_name = "paracetamol"
    ),
    CONMED_METRONIDAZOLE = list(
      description = "Concomitant metronidazole indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened as an interacting co-medication but did not improve model performance (Abstract Methods/Results, Poster Methods/'Pop PK Summary Results').",
      source_name = "metronidazole"
    ),
    CONMED_FLUDARABINE = list(
      description = "Concomitant fludarabine indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened as an interacting co-medication but did not improve model performance (Abstract Methods/Results, Poster Methods/'Pop PK Summary Results').",
      source_name = "fludarabine"
    ),
    CONMED_VORICONAZOLE = list(
      description = "Concomitant voriconazole indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened as an interacting co-medication in the poster analysis (not listed in the earlier abstract) and did not improve model performance (Poster Methods/'Pop PK Summary Results').",
      source_name = "voriconazole"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 62L,
    n_studies = 1L,
    n_observations = 1531L,
    age_range = "0.25-20.25 years",
    age_median = "4.3 years",
    weight_range = "4.8-78 kg",
    weight_median = "17.1 kg",
    sex_female_pct = 39,
    disease_state = "Pediatric patients undergoing hematopoietic stem cell transplantation (HSCT); 18/62 (29%) with malignancy.",
    dose_range = "Initial IV busulfan dose 3.1-5.2 mg/kg per Bartelink et al. (2012) weight-band nomogram over 3-4 consecutive days (Poster: q12h, median 8 doses, range 2-9; Abstract: once daily), with TDM-guided adjustments targeting cumulative AUC 50-70 mg*h/L (reduced-intensity conditioning) or 80-105 mg*h/L (myeloablative conditioning).",
    regions = "Germany (Department of Pediatric Oncology and Hematology, Charite - Universitaetsmedizin Berlin)",
    baseline_albumin = "median 38.7 (range 30.5-47.2) g/L (printed as 'mg/L' on poster)",
    notes = "Consecutive retrospective pediatric HSCT cohort treated March 2017 to October 2023 (Poster Table 'Patients Characteristics', Abstract Methods/Results). 1,531 concentrations (9 BLQ in 4 patients); median 4 TDM occasions per patient (range 1-8), sampled pre-infusion and at 0, 0.5, 1, 2, 4, 6, and 9 h post-infusion (Poster: after 1st, 3rd, 5th, and 7th doses). Source prints '6.3 samples/individual (range: 5.9-49)' in both abstract and poster."
  )

  ini({
    # Structural PK parameters for a 17.1 kg reference individual at full
    # maturation (Poster Table 'Pop PK Model Parameters', Phoenix NLME v8.4
    # FOCE-ELS). Note: the earlier PAGE abstract reported preliminary values
    # (CL 3.34 L/h, V1 10.14 L, Q 0.57 L/h, V2 22.91 L); the poster carries
    # the final model with BOV, maturation, BSV, and residual error.
    lcl <- log(3.52); label("Typical clearance at 17.1 kg reference weight and full maturation (L/h)")       # Poster Table 'Pop PK Model Parameters': CL = 3.52 L/h (RSE 4.97%)
    lvc <- log(9.98); label("Central volume of distribution at 17.1 kg reference weight (L)")               # Poster Table 'Pop PK Model Parameters': V = 9.98 L (RSE 4.15%)
    lq  <- log(0.38); label("Intercompartmental clearance at 17.1 kg reference weight (L/h)")               # Poster Table 'Pop PK Model Parameters': CL2 = 0.38 L/h (RSE 12.57%)
    lvp <- log(6.96); label("Peripheral volume of distribution at 17.1 kg reference weight (L)")            # Poster Table 'Pop PK Model Parameters': V2 = 6.96 L (RSE 35.3%)

    # Fixed theory-based allometric exponents on (WT / 17.1).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT on CL (unitless)")                             # Poster 'Pop PK Summary Results' and Abstract Results: 0.75 on CL
    cov_wt_vc <- fixed(1);    label("Allometric exponent of WT on Vc (unitless)")                             # Poster 'Pop PK Summary Results' and Abstract Results: 1 on V
    cov_wt_q  <- fixed(0.75); label("Allometric exponent of WT on Q (unitless)")                              # Poster 'Pop PK Summary Results' and Abstract Results: 0.75 on CL2
    cov_wt_vp <- fixed(1);    label("Allometric exponent of WT on Vp (unitless)")                             # Poster 'Pop PK Summary Results' and Abstract Results: 1 on V2

    # Sigmoidal Hill maturation of CL on postmenstrual age in years.
    ltmat50 <- log(0.93); label("Postmenstrual age at 50% of mature CL, PMA50 (year)")                      # Poster Table 'Pop PK Model Parameters': PMA50 = 0.93 (RSE 12%); years confirmed by 0.93^2.64 = 0.8256 vs 0.82 in CL equation
    hill    <- 2.64;      label("Hill coefficient of the CL maturation function (unitless)")                # Poster Table 'Pop PK Model Parameters': Hill coefficient = 2.64 (RSE 31.7%)

    # Between-subject variability (Poster Table 'Pop PK Model Parameters').
    # Reported as %BSV (log-normal CV%); converted via omega^2 = log(1 + CV^2).
    # No off-diagonal covariances were reported, so IIV is diagonal.
    etalcl ~ 0.086178 # Poster Table 'Pop PK Model Parameters': CL BSV 30% [shrinkage 6.3%], log(1 + 0.30^2) = 0.086178
    etalvc ~ 0.102181 # Poster Table 'Pop PK Model Parameters': V BSV 32.8% [shrinkage 10.8%], log(1 + 0.328^2) = 0.102181
    etalq  ~ 0.277044 # Poster Table 'Pop PK Model Parameters': CL2 BSV 56.5% [shrinkage 30%], log(1 + 0.565^2) = 0.277044
    etalvp ~ 0.139561 # Poster Table 'Pop PK Model Parameters': V2 BSV 38.7% [shrinkage 80%], log(1 + 0.387^2) = 0.139561

    # Between-occasion variability on CL across conditioning Days 1-4
    # (Poster 'Pop PK Model Structure' and Table 'Pop PK Model Parameters').
    # Single BOV estimate of 2.6% shared across occasions: log(1 + 0.026^2) = 0.0006758.
    etaiov_cl_1 ~ 0.0006758        # Poster Table 'Pop PK Model Parameters': BOV (%) = 2.6 on CL (Day 1-4), log(1 + 0.026^2)
    etaiov_cl_2 ~ fixed(0.0006758) # Same variance across occasions (Days 1-4)
    etaiov_cl_3 ~ fixed(0.0006758) # Same variance across occasions (Days 1-4)
    etaiov_cl_4 ~ fixed(0.0006758) # Same variance across occasions (Days 1-4)

    # Residual error (Poster Table 'Pop PK Model Parameters').
    propSd <- 0.224; label("Proportional residual error SD (fraction)")                                     # Poster Table 'Pop PK Model Parameters': Proportional error = 22.4% (RSE 7.9%, eps shrinkage 9.2%)
  })

  model({
    # 1. Derived covariate terms: allometric scaling to 17.1 kg, sigmoidal PMA
    #    maturation on CL (PAGE in years), and Day 1-4 occasion indicators.
    wt_ratio <- WT / 17.1
    tmat50   <- exp(ltmat50)
    fmat     <- PAGE^hill / (PAGE^hill + tmat50^hill)

    oc1    <- (OCC == 1)
    oc2    <- (OCC == 2)
    oc3    <- (OCC == 3)
    oc4    <- (OCC == 4)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3 + oc4 * etaiov_cl_4

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl + iov_cl) * wt_ratio^cov_wt_cl * fmat
    vc <- exp(lvc + etalvc)          * wt_ratio^cov_wt_vc
    q  <- exp(lq  + etalq)           * wt_ratio^cov_wt_q
    vp <- exp(lvp + etalvp)          * wt_ratio^cov_wt_vp

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 4. ODE system (two-compartment IV infusion, linear elimination)
    d/dt(central)     <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Observation and error (central in mg, vc in L -> mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
