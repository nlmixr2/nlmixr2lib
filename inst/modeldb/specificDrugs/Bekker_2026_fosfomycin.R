Bekker_2026_fosfomycin <- function() {
  description <- paste(
    "Two-compartment IV population PK model of fosfomycin in hospitalized",
    "neonates with suspected clinical sepsis (Bekker 2026, NeoSep1 Part 1,",
    "South Africa and Kenya; predominantly preterm). Clearance and",
    "intercompartmental clearance scale allometrically with body weight to",
    "70 kg (fixed exponent 0.75), and central and peripheral volumes scale",
    "linearly with weight (fixed exponent 1.0). Clearance incorporates fixed",
    "Rhodin postmenstrual-age renal maturation (TM50 47.7 weeks, Hill 3.4)",
    "and an estimated exponential postnatal-age maturation starting at 54.2%",
    "of its postnatally matured value at birth. Inter-individual variability",
    "on CL and Vc; additive residual error on the natural-log scale."
  )
  reference <- paste(
    "Bekker A, Panjasawatwong N, Hill LF, Stohr W, Walker AS, Ellis S,",
    "Dramowski A, Whitelaw A, Obiero C, Berkley JA, et al. Pharmacokinetics",
    "and safety of fosfomycin and flomoxef administered as part of neonatal",
    "sepsis treatment (NeoSep1 Part 1). Antimicrob Agents Chemother.",
    "2026;70(2):e01126-25. doi:10.1128/aac.01126-25. PMID: 41459929.",
    "PMCID: PMC12888880. Parameter estimates from Supplementary Table S5.",
    "Postmenstrual-age maturation per Rhodin MM, et al. Pediatr Nephrol.",
    "2009;24(1):67-76. doi:10.1007/s00467-008-0997-5."
  )
  vignette <- "Bekker_2026_fosfomycin_flomoxef"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central")

  compartmentData <- list(
    central = list(analyte = "fosfomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fosfomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Current body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; scales CL and Q as (WT / 70)^0.75 and Vc and Vp as",
        "(WT / 70)^1.0 with exponents fixed (Methods; Supplementary Table S5",
        "and Final Pharmacokinetic Parameter Equations, where the symbol is",
        "BW_i). Eligibility required weight >= 1000 g at enrollment; Table 1",
        "birth weight medians (range) were 1285 g (875-3105) in Cohort 1 and",
        "1682 g (1180-2970) in Cohort 3."
      ),
      source_name = "BW"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age plus postnatal age)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; drives the fixed Rhodin renal maturation sigmoid",
        "PMA^3.4 / (47.7^3.4 + PMA^3.4) on CL (Methods Eq. 1; Supplementary",
        "Table S5 final CL equation). Supplied in WEEKS to match the Rhodin",
        "constants (register default for PAGE is months; check units before",
        "supplying). Table 1 gestational age medians (range) at birth were",
        "31 weeks (27-38) in Cohort 1 and 32 weeks (30-42) in Cohort 3."
      ),
      source_name = "PMA"
    ),
    PNA = list(
      description = "Postnatal (chronological) age since birth",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; drives the exponential postnatal-age maturation of CL,",
        "theta_M + (1 - theta_M) * (1 - exp(-PNA_days * theta_N)) (Methods",
        "Eq. 2; Supplementary Table S5 final CL equation). The paper uses PNA",
        "in DAYS (calculated with day of birth as day 1); canonical PNA is in",
        "months, so model() recovers days as PNA * 30.4375. Table 1 PNA at",
        "enrollment medians (range) were 3 days (1-23) in Cohort 1 and 2 days",
        "(1-8) in Cohort 3."
      ),
      source_name = "PNA"
    )
  )

  covariatesDataExcluded <- list(
    CREAT = list(
      description = "Serum creatinine concentration",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested on CL standardized by typical age-expected creatinine",
        "(Methods Eqs. 3-4, delta OFV = -22.70 alone), but not retained in",
        "the final model because age better reflects neonatal renal maturation",
        "immediately after birth and SCR was not significant once PNA was",
        "included (Results). Table 1 baseline medians (range): 63 umol/L",
        "(32-119) in Cohort 1 and 83 umol/L (34-116) in Cohort 3."
      ),
      source_name = "SCR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    n_observations = 138L,
    age_range = "Postnatal age at enrollment 1-23 days (Cohort 1) and 1-8 days (Cohort 3); overall trial 1-28 days (Table 1)",
    age_median = "3 days (Cohort 1), 2 days (Cohort 3); overall trial 2 days",
    weight_range = "Birth weight 0.875-3.105 kg (Cohort 1) and 1.180-2.970 kg (Cohort 3); eligibility weight >= 1.0 kg at enrollment (Table 1)",
    weight_median = "Birth weight 1.285 kg (Cohort 1), 1.682 kg (Cohort 3); overall trial 1.478 kg",
    gestational_age_range = "27-38 weeks (median 31) in Cohort 1; 30-42 weeks (median 32) in Cohort 3 (Table 1)",
    sex_female_pct = 53.7,
    race_ethnicity = NULL,
    disease_state = paste(
      "Hospitalized neonates (<= 28 days, weight >= 1000 g, predominantly",
      "preterm) with suspected clinical sepsis and NeoSep Severity Score >= 5",
      "receiving IV fosfomycin plus amikacin (Cohort 1) or fosfomycin plus",
      "flomoxef (Cohort 3)."
    ),
    dose_range = paste(
      "Fosfomycin IV q12h: 100 mg/kg for preterm (< 37 weeks GA) if PNA <=",
      "7 days or weight < 1.5 kg; 150 mg/kg for preterm if PNA >= 8 days and",
      "weight >= 1.5 kg, and for all term neonates."
    ),
    regions = "South Africa (Cape Town, Johannesburg) and Kenya (Kilifi)",
    notes = paste(
      "NeoSep1 Part 1 (ISRCTN48721236), March to November 2023. Forty-one",
      "neonates were enrolled in Cohorts 1 (n = 21) and 3 (n = 20; 22/41 =",
      "53.7% female); 138 plasma concentrations were available (LC-MS/MS,",
      "LLOQ 5.0 mg/L), and two twins in Cohort 1 with extremely low day-1",
      "concentrations were excluded as outliers, leaving 39 neonates in the",
      "final PK analysis (Table 2, Fig. 2A; 16 contributed day-5 pre-dose",
      "samples). Estimation in NONMEM 7.5 (FOCEI) on natural-log transformed",
      "concentrations with SIR uncertainty (Supplementary Table S5)."
    )
  )

  ini({
    # Structural PK parameters scaled to a 70 kg fully mature individual (Supplementary Table S5)
    lcl <- log(10.6)
    label("Clearance at 70 kg, fully mature (L/h)")
    # Supplement Table S5 'CL (L/hr/70 kg)' = 10.6 (RSE 17.7%, SIR 10.6 [8.7-12.7])

    lvc <- log(14.8)
    label("Central volume of distribution at 70 kg (L)")
    # Supplement Table S5 'Vc (L/70 kg)' = 14.8 (RSE 33.2%, SIR 15.0 [8.2-24.6])

    lq <- log(29.4)
    label("Intercompartmental clearance at 70 kg (L/h)")
    # Supplement Table S5 'Q (L/hr/70 kg)' = 29.4 (RSE 23.3%, SIR 30.2 [18.9-46.8])

    lvp <- log(22.0)
    label("Peripheral volume of distribution at 70 kg (L)")
    # Supplement Table S5 'Vp (L/70 kg)' = 22.0 (RSE 17.0%, SIR 22.2 [17.9-25.7])

    # Allometric exponents, fixed a priori (Methods; Supplementary Table S5)
    cov_wt_cl_q <- fixed(0.75)
    label("Allometric exponent of body weight on CL and Q (unitless)")
    # Methods; Supplement Table S5 'WT' on CL = 0.75 FIX; Table S5 final Q equation exponent 0.75

    cov_wt_vc_vp <- fixed(1)
    label("Allometric exponent of body weight on Vc and Vp (unitless)")
    # Methods; Supplement Table S5 'WT' on Vc = 1.0 FIX; Table S5 final Vp equation exponent 1

    # Postmenstrual-age renal maturation (Rhodin 2009), fixed (Methods Eq. 1)
    tmat50 <- fixed(47.7)
    label("Postmenstrual age at 50% of mature renal function (week)")
    # Methods Eq. 1; Supplement Table S5 final CL equation TM50 = 47.7 weeks

    hill_mat <- fixed(3.4)
    label("Hill coefficient of postmenstrual-age maturation (unitless)")
    # Methods Eq. 1; Supplement Table S5 final CL equation Hill = 3.4

    # Postnatal-age maturation (Methods Eq. 2):
    #   theta_M + (1 - theta_M) * (1 - exp(-PNA_days * theta_N))
    # written algebraically as:
    #   1 + cl_pna_famp * exp(-cl_pna_kdes * PNA_days)
    # with cl_pna_famp = theta_M - 1 and cl_pna_kdes = theta_N.
    cl_pna_famp <- 0.542 - 1
    label("Fractional deficit of CL at birth relative to postnatally matured value, theta_M - 1 (unitless)")
    # Methods Eq. 2; Supplement Table S5 'Fraction of CL on the 1st day of life (theta_M)' = 0.542 (RSE 20.3%, SIR 0.539 [0.316-0.752])

    lcl_pna_kdes <- log(0.361)
    label("Postnatal maturation rate constant of CL, theta_N (1/day)")
    # Methods Eq. 2; Supplement Table S5 'Post-natal maturation rate constant (/day) (theta_N)' = 0.361 (RSE 92.0%, SIR 0.367 [0.186-0.708])

    # Inter-individual variability (diagonal; Supplementary Table S5 reports %CV;
    # converted to log-normal variance via log(CV^2 + 1). IIV on Q and Vp not estimated.)
    etalcl ~ log(0.444^2 + 1) # Supplement Table S5 'IIV CL, %CV' = 44.4 (RSE 14.8%, SIR 44.7 [34.5-58.4])
    etalvc ~ log(2.301^2 + 1) # Supplement Table S5 'IIV Vc, %CV' = 230.1 (RSE 24.5%, SIR 232.0 [149.5-375.5])

    # Residual variability: additive on natural-log concentration scale (Methods);
    # Supplementary Table S5 reports NONMEM $SIGMA variance 0.0293 -> SD = sqrt(0.0293) = 0.1712
    expSd <- sqrt(0.0293)
    label("Log-scale additive (exponential) residual error SD (unitless)")
    # Methods; Supplement Table S5 'Residual variability' = 0.0293 (variance; RSE 27.8%, SIR 0.0299 [0.0217-0.0383])
  })

  model({
    # 1. Covariate functions (Methods Eqs. 1-2; Supplementary Table S5 final CL equation)
    pna_days <- PNA * 30.4375
    f_pma <- PAGE^hill_mat / (tmat50^hill_mat + PAGE^hill_mat)
    cl_pna_kdes <- exp(lcl_pna_kdes)
    f_pna <- 1 + cl_pna_famp * exp(-cl_pna_kdes * pna_days)

    # 2. Individual PK parameters (Supplementary Table S5)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q * f_pma * f_pna
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 70)^cov_wt_cl_q
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc_vp

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system (two-compartment IV)
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation and error (mg / L = mg/L; additive on ln scale -> lnorm)
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
