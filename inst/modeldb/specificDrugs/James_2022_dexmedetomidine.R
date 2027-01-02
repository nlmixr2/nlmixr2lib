James_2022_dexmedetomidine <- function() {
  description <- "Two-compartment IV population PK model for dexmedetomidine in pediatric post-cardiac surgery patients (age 0 to 22 years, median 15.7 months) developed from real-world electronic health record dosing data and opportunistically sampled remnant plasma specimens (James 2022 Table 2A). Fixed theory-based allometric weight scaling (reference 70 kg, exponents 0.75 on CL and Q, 1 on V1 and V2) and sigmoid Hill postmenstrual-age maturation on CL (TM50 = 41.9 weeks, Hill = 7.04); correlated log-normal IIV on CL and V1 (r = 0.923), independent log-normal IIV on Q and V2, and proportional residual error."
  reference <- paste(
    "James NT, Breeyear JH, Caprioli R, Edwards T, Hachey B,",
    "Kannankeril PJ, Keaton JM, Marshall MD, Van Driest SL, Choi L.",
    "Population pharmacokinetic analysis of dexmedetomidine in children",
    "using real-world data from electronic health records and remnant",
    "specimens. Br J Clin Pharmacol. 2022;88(6):2885-2898.",
    "doi:10.1111/bcp.15194",
    sep = " "
  )
  vignette <- "James_2022_dexmedetomidine"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  compartmentData <- list(
    central = list(
      analyte = "dexmedetomidine",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "dexmedetomidine",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying (baseline demographic weight updated when measurements were available at dosing events; Table 1 median 9.4 kg, IQR 6.0-18.2, range 2.0-138.0 kg). Enters all four PK parameters with fixed allometric exponents (0.75 on CL and Q; 1 on V1 and V2) referenced to 70 kg.",
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Declared in WEEKS (not the register default of months) because James 2022 Table 2A and Results equations parameterise CL maturation in postmenstrual weeks with TM50 = 41.9 weeks (Table 1 median 104.6 weeks, IQR 61.7-303.7, range 39.1-1200.0 weeks). Enters CL via 1 / (1 + (TM50 / PAGE)^Hill).",
      source_name = "PMA"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "James 2022 Methods and Results: sex (48.3% female; 183/354 male per Table 1) was screened a priori and not retained in the final model."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "James 2022 Methods and Results: time-varying serum creatinine (Table 1 median 0.49 mg/dL, IQR 0.44-0.56, range 0.24-1.12 mg/dL; closest value within 7 days) was screened a priori and not retained in the final model."
    ),
    T_CPB = list(
      description = "Cardiac bypass time",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = "James 2022 Methods and Results: cardiac bypass time (Table 1 median 1.66 h, IQR 1.2-2.4, range 0-7.1 h) was screened a priori and not retained in the final model."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "James 2022 Methods 'Data Processing': albumin within a 7-day window was available for only 48 of 354 subjects, precluding evaluation as a covariate."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 354L,
    n_studies = 1L,
    n_observations = 1400L,
    age_range = "Postnatal age 0.03-270.9 months (0-22 years); postmenstrual age 39.1-1200.0 weeks",
    age_median = "Postnatal age 15.7 months (IQR 5.3-61.8); postmenstrual age 104.6 weeks (IQR 61.7-303.7)",
    weight_range = "2.0-138.0 kg",
    weight_median = "9.4 kg (IQR 6.0-18.2)",
    sex_female_pct = 48.3,
    race_ethnicity = c(
      White = 83,
      Black = 11,
      "American Indian or Alaska Native" = 1,
      Asian = 2,
      Other = 1,
      Unknown = 2
    ),
    disease_state = "Pediatric patients admitted to the pediatric cardiac ICU after surgery for congenital heart disease (STAT mortality scores: 1 = 43%, 2 = 31%, 3 = 12%, 4 = 13%, 5 = 1%); patients requiring ECMO or not surviving to hospital discharge were excluded.",
    dose_range = "2386 total IV dosing events (2351 infusions, 35 boluses; median 5 events/subject, IQR 3-8, range 1-37). IV infusion rate median 0.6 ug/kg/h (IQR 0.5-1.0, range 0.03-2.0 ug/kg/h) over median duration 2.0 h (IQR 1.0-5.1, range 0.02-125.6 h); IV bolus median 1.00 ug/kg (IQR 0.96-1.01, range 0.06-4.21 ug/kg).",
    regions = "USA (single-center observational cohort at Vanderbilt University Medical Center, Nashville, TN; July 2012 to October 2017).",
    renal_function = "Serum creatinine median 0.49 mg/dL (IQR 0.44-0.56, range 0.24-1.12; Table 1)",
    cpb_time = "Median 1.66 h (IQR 1.2-2.4, range 0-7.1; Table 1)",
    icu_los = "Median 4 days (IQR 2-6, range 1-120; Table 1)",
    pharmacogenetics = "Screened in Stage 2 and not retained (not statistically significant at alpha = 0.05): UGT1A4 variants (0: 74%, 1: 25%, 2: 1%), UGT2B10 variants (0: 53%, 1: 33%, 2-3: 14%), CYP2A6 predicted activity score (n = 350; median 2.04, IQR 2.00-2.21, range 1.58-2.43).",
    notes = "James 2022 Table 1 and Results. 1400 remnant plasma concentrations (120 below LLOQ of 0.005 ng/mL; ULOQ 5 ng/mL; median 3 specimens/subject, IQR 2-5, range 1-18). Fitted in Monolix 2020R1 using SAEM with M3 likelihood interval censoring for BLQ samples; 5 random-seed runs per model with median OFV selected. STAT score, ICU length of stay, and UGT1A4/UGT2B10/CYP2A6 genotype variables were also tested and not retained."
  )

  ini({
    # Structural PK parameters standardized to 70 kg adult weight and full maturation (Table 2A)
    lcl <- log(27.3)  ; label("Total clearance at 70 kg and full maturation (L/h)")          # Table 2A: theta1 = 27.3 L/h (SE 1.82; 95% CI 24.0-31.1; RSE 6.64%)
    lvc <- log(161)   ; label("Central volume of distribution at 70 kg (L)")                 # Table 2A: theta2 = 161 L (SE 12.1; 95% CI 139-187; RSE 7.47%)
    lq  <- log(26.0)  ; label("Intercompartmental clearance at 70 kg (L/h)")                 # Table 2A: theta3 = 26.0 L/h (SE 1.90; 95% CI 22.5-30.0; RSE 7.29%)
    lvp <- log(7903)  ; label("Peripheral volume of distribution at 70 kg (L)")              # Table 2A: theta4 = 7903 L (SE 1408; 95% CI 5617-11119; RSE 17.8%)

    # Fixed theory-based allometric weight scaling exponents (Table 2A header and Results equations)
    cov_wt_cl <- fixed(0.75) ; label("Allometric weight exponent on CL (unitless)")            # Table 2A: (WT/70)^0.75, fixed
    cov_wt_vc <- fixed(1)    ; label("Allometric weight exponent on V1 (unitless)")            # Table 2A: (WT/70)^1, fixed
    cov_wt_q  <- fixed(0.75) ; label("Allometric weight exponent on Q (unitless)")             # Table 2A: (WT/70)^0.75, fixed
    cov_wt_vp <- fixed(1)    ; label("Allometric weight exponent on V2 (unitless)")            # Table 2A: (WT/70)^1, fixed

    # Sigmoid Hill postmenstrual-age maturation on CL: 1 / (1 + (TM50 / PMA)^Hill) (Table 2A)
    # Note: Table 2A reports TM50 = 41.9 weeks (SE 0.28, 95% CI 41.4-42.5, RSE 0.65%);
    # the Abstract prints a slightly rounded 42.0 weeks (95% CI 41.5-42.5). Table 2A value used.
    ltmat50 <- log(41.9) ; label("Postmenstrual age at 50% of adult CL, TM50 (week)")        # Table 2A: TM50 = 41.9 weeks (SE 0.28; 95% CI 41.4-42.5; RSE 0.65%)
    hill    <- 7.04      ; label("Hill slope coefficient for CL maturation (unitless)")      # Table 2A: Hill = 7.04 (SE 0.022; 95% CI 6.99-7.08; RSE 0.30%); natural-scale Monolix estimate

    # Inter-individual variability (Table 2A; footnote: CV% = 100 * sqrt(exp(omega^2) - 1),
    # so omega^2 = log((CV%/100)^2 + 1) and cov(CL, V1) = rho * sqrt(omega_CL^2 * omega_V1^2)).
    # Correlations rho_CL,V2, rho_CL,Q, rho_V1,V2, rho_V1,Q, and rho_V2,Q were fixed to 0.
    etalcl + etalvc ~ c(0.723143, 0.810473, 1.066227) # Table 2A: omega_CL 103% CV -> 0.723143; omega_V1 138% CV -> 1.066227; rho_CL_V1 = 0.923 -> cov 0.810473
    etalq           ~ 0.514260                        # Table 2A: omega_Q 82% CV (SE 9; 95% CI 65-102; RSE 11.6%) -> log(0.82^2 + 1) = 0.514260
    etalvp          ~ 3.687318                        # Table 2A: omega_V2 624% CV (SE 157; 95% CI 391-1048; RSE 25.1%) -> log(6.24^2 + 1) = 3.687318

    # Residual error: proportional only (Table 2A: sigma_add = 0 fixed; sigma_prop = 50.5% CV)
    propSd <- 0.505 ; label("Proportional residual error (fraction)")                        # Table 2A: sigma_prop = 50.5% CV (SE 1.6; 95% CI 47.5-53.5; RSE 3.16%)
  })

  model({
    # 1. Sigmoid postmenstrual-age maturation on CL (PAGE in weeks)
    tmat50        <- exp(ltmat50)
    maturation_cl <- 1 / (1 + (tmat50 / PAGE)^hill)

    # 2. Individual PK parameters with fixed allometric weight scaling (reference 70 kg)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * maturation_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q  <- exp(lq  + etalq)  * (WT / 70)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vp

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 4. Two-compartment IV disposition (doses administered into central in ug)
    d/dt(central)     <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <-   k12 * central        - k21 * peripheral1

    # 5. Plasma dexmedetomidine concentration: central in ug, vc in L -> ug/L = ng/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
