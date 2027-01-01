Bekker_2026_flomoxef <- function() {
  description <- paste(
    "One-compartment IV population PK model of flomoxef in hospitalized",
    "neonates with suspected clinical sepsis (Bekker 2026, NeoSep1 Part 1,",
    "South Africa and Kenya; predominantly preterm). Clearance scales",
    "allometrically with body weight to 70 kg (fixed exponent 0.75) and",
    "volume of distribution scales linearly with weight (fixed exponent 1.0).",
    "Clearance incorporates fixed Rhodin postmenstrual-age renal maturation",
    "(TM50 47.7 weeks, Hill 3.4) and an exponential postnatal-age maturation",
    "function with birth fraction (0.449) and maturation rate constant",
    "(0.117 /day) fixed to values from the NeoFosfo trial (Kane 2021).",
    "Inter-individual variability on CL and Vd; additive residual error on",
    "the natural-log scale."
  )
  reference <- paste(
    "Bekker A, Panjasawatwong N, Hill LF, Stohr W, Walker AS, Ellis S,",
    "Dramowski A, Whitelaw A, Obiero C, Berkley JA, et al. Pharmacokinetics",
    "and safety of fosfomycin and flomoxef administered as part of neonatal",
    "sepsis treatment (NeoSep1 Part 1). Antimicrob Agents Chemother.",
    "2026;70(2):e01126-25. doi:10.1128/aac.01126-25. PMID: 41459929.",
    "PMCID: PMC12888880. Parameter estimates from Supplementary Table S6.",
    "Postmenstrual-age maturation per Rhodin MM, et al. Pediatr Nephrol.",
    "2009;24(1):67-76. doi:10.1007/s00467-008-0997-5. Postnatal-age",
    "maturation constants (theta_M = 0.449, theta_N = 0.117 /day) taken",
    "from Kane Z, et al. J Antimicrob Chemother. 2021;76(7):1855-1864.",
    "doi:10.1093/jac/dkab083; see modellib('Kane_2021_fosfomycin')."
  )
  vignette <- "Bekker_2026_fosfomycin_flomoxef"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central")

  compartmentData <- list(
    central = list(analyte = "flomoxef", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Current body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; scales CL as (WT / 70)^0.75 and Vd as (WT / 70)^1.0",
        "with exponents fixed (Methods; Supplementary Table S6 and Final",
        "Pharmacokinetic Parameter Equations, where the symbol is BW_i).",
        "Eligibility required weight >= 1000 g at enrollment; Table 1 birth",
        "weight medians (range) were 1670 g (870-3310) in Cohort 2 and",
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
        "Table S6 final CL equation). Supplied in WEEKS to match the Rhodin",
        "constants (register default for PAGE is months; check units before",
        "supplying). Table 1 gestational age medians (range) at birth were",
        "34 weeks (26-40) in Cohort 2 and 32 weeks (30-42) in Cohort 3."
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
        "theta_M + (1 - theta_M) * (1 - exp(-PNA_days * theta_N)) with",
        "theta_M = 0.449 and theta_N = 0.117 /day fixed from the NeoFosfo",
        "trial (Methods Eq. 2; Results; Supplementary Table S6). The paper",
        "uses PNA in DAYS (calculated with day of birth as day 1); canonical",
        "PNA is in months, so model() recovers days as PNA * 30.4375. Table 1",
        "PNA at enrollment medians (range) were 2 days (2-28) in Cohort 2 and",
        "2 days (1-8) in Cohort 3."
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
        "(Methods Eqs. 3-4), but showed no statistically significant",
        "improvement after inclusion of the PNA maturation function (Results).",
        "Table 1 baseline medians (range): 81 umol/L (46-151) in Cohort 2 and",
        "83 umol/L (34-116) in Cohort 3."
      ),
      source_name = "SCR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 40L,
    n_studies = 1L,
    n_observations = 134L,
    age_range = "Postnatal age at enrollment 2-28 days (Cohort 2) and 1-8 days (Cohort 3); overall trial 1-28 days (Table 1)",
    age_median = "2 days (Cohort 2), 2 days (Cohort 3); overall trial 2 days",
    weight_range = "Birth weight 0.870-3.310 kg (Cohort 2) and 1.180-2.970 kg (Cohort 3); eligibility weight >= 1.0 kg at enrollment (Table 1)",
    weight_median = "Birth weight 1.670 kg (Cohort 2), 1.682 kg (Cohort 3); overall trial 1.478 kg",
    gestational_age_range = "26-40 weeks (median 34) in Cohort 2; 30-42 weeks (median 32) in Cohort 3 (Table 1)",
    sex_female_pct = 63.4,
    race_ethnicity = NULL,
    disease_state = paste(
      "Hospitalized neonates (<= 28 days, weight >= 1000 g, predominantly",
      "preterm) with suspected clinical sepsis and NeoSep Severity Score >= 5",
      "receiving IV flomoxef plus amikacin (Cohort 2) or fosfomycin plus",
      "flomoxef (Cohort 3)."
    ),
    dose_range = paste(
      "Flomoxef IV q8h: 40 mg/kg if PNA <= 7 days, and 50 mg/kg if PNA >=",
      "8 days, regardless of gestational age."
    ),
    regions = "South Africa (Cape Town, Johannesburg) and Kenya (Kilifi)",
    notes = paste(
      "NeoSep1 Part 1 (ISRCTN48721236), March to November 2023. Forty-one",
      "neonates were enrolled in Cohorts 2 (n = 21) and 3 (n = 20; 26/41 =",
      "63.4% female); one neonate in Cohort 2 was excluded due to phlebotomy",
      "difficulties leading to missing samples, leaving 40 neonates (20 in",
      "Cohort 2, 20 in Cohort 3) contributing 134 plasma concentrations",
      "(LC-MS/MS, LLOQ 0.1 mg/L, none below LLOQ; 14 contributed day-5",
      "pre-dose samples; Table 2, Fig. 2B). Estimation in NONMEM 7.5 (FOCEI)",
      "on natural-log transformed concentrations with SIR uncertainty",
      "(Supplementary Table S6)."
    )
  )

  ini({
    # Structural PK parameters scaled to a 70 kg fully mature individual (Supplementary Table S6)
    lcl <- log(12.6)
    label("Clearance at 70 kg, fully mature (L/h)")
    # Supplement Table S6 'CL (L/hr/70 kg)' = 12.6 (RSE 5.6%, SIR 12.6 [11.2-14.0])

    lvc <- log(23.9)
    label("Volume of distribution at 70 kg (L)")
    # Supplement Table S6 'Vd (L/70 kg)' = 23.9 (RSE 8.4%, SIR 23.8 [20.3-28.1])

    # Allometric exponents, fixed a priori (Methods; Supplementary Table S6)
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL (unitless)")
    # Methods; Supplement Table S6 'WT' on CL = 0.75 FIX

    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on Vd (unitless)")
    # Methods; Supplement Table S6 'WT' on Vd = 1.0 FIX

    # Postmenstrual-age renal maturation (Rhodin 2009), fixed (Methods Eq. 1)
    tmat50 <- fixed(47.7)
    label("Postmenstrual age at 50% of mature renal function (week)")
    # Methods Eq. 1; Supplement Table S6 final CL equation TM50 = 47.7 weeks

    hill_mat <- fixed(3.4)
    label("Hill coefficient of postmenstrual-age maturation (unitless)")
    # Methods Eq. 1; Supplement Table S6 final CL equation Hill = 3.4

    # Postnatal-age maturation (Methods Eq. 2), fixed to NeoFosfo trial values (Kane 2021):
    #   theta_M + (1 - theta_M) * (1 - exp(-PNA_days * theta_N))
    # written algebraically as:
    #   1 + cl_pna_famp * exp(-cl_pna_kdes * PNA_days)
    # with cl_pna_famp = theta_M - 1 and cl_pna_kdes = theta_N.
    cl_pna_famp <- fixed(0.449 - 1)
    label("Fractional deficit of CL at birth relative to postnatally matured value, theta_M - 1, from Kane 2021 (unitless)")
    # Results; Methods Eq. 2; Supplement Table S6 'Fraction of CL on the 1st day of life (theta_M)' = 0.449 fixed (NeoFosfo, Kane 2021)

    lcl_pna_kdes <- fixed(log(0.117))
    label("Postnatal maturation rate constant of CL, theta_N, from Kane 2021 (1/day)")
    # Results; Methods Eq. 2; Supplement Table S6 'Post-natal maturation rate constant (/day) (theta_N)' = 0.117 fixed (NeoFosfo, Kane 2021)

    # Inter-individual variability (diagonal; Supplementary Table S6 reports %CV;
    # converted to log-normal variance via log(CV^2 + 1))
    etalcl ~ log(0.278^2 + 1) # Supplement Table S6 'IIV CL, %CV' = 27.8 (RSE 14.7%, SIR 27.9 [22.4-32.1])
    etalvc ~ log(0.523^2 + 1) # Supplement Table S6 'IIV Vd, %CV' = 52.3 (RSE 18.2%, SIR 52.6 [42.9-70.6])

    # Residual variability: additive on natural-log concentration scale (Methods);
    # Supplementary Table S6 reports NONMEM $SIGMA variance 0.0634 -> SD = sqrt(0.0634) = 0.2518
    expSd <- sqrt(0.0634)
    label("Log-scale additive (exponential) residual error SD (unitless)")
    # Methods; Supplement Table S6 'Residual variability' = 0.0634 (variance; RSE 31.7%, SIR 0.0642 [0.0475-0.0926])
  })

  model({
    # 1. Covariate functions (Methods Eqs. 1-2; Supplementary Table S6 final CL equation)
    pna_days <- PNA * 30.4375
    f_pma <- PAGE^hill_mat / (tmat50^hill_mat + PAGE^hill_mat)
    cl_pna_kdes <- exp(lcl_pna_kdes)
    f_pna <- 1 + cl_pna_famp * exp(-cl_pna_kdes * pna_days)

    # 2. Individual PK parameters (Supplementary Table S6)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * f_pma * f_pna
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc

    # 3. Micro-constant
    kel <- cl / vc

    # 4. ODE system (one-compartment IV)
    d/dt(central) <- -kel * central

    # 5. Observation and error (mg / L = mg/L; additive on ln scale -> lnorm)
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
