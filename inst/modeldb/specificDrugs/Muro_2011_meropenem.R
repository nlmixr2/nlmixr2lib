Muro_2011_meropenem <- function() {
  description <- paste(
    "One-compartment IV population PK model for meropenem in Japanese adult",
    "inpatients (Muro 2011). Clearance scales inversely with modified serum",
    "creatinine (mSCR = max(CREAT, 0.4) mg/dL, normalized to the cohort median",
    "0.7 mg/dL) with a fixed exponent of -1; central volume of distribution is",
    "33.6 L with no estimated inter-individual variability. Exponential IIV is",
    "included on CL and residual variability is additive."
  )
  reference <- paste(
    "Muro T, Sasaki T, Hosaka N, Umeda Y, Takemoto S, Yamamoto H, Kamimura H,",
    "Higuchi S, Karube Y (2011). Population pharmacokinetic analysis of",
    "meropenem in Japanese adult patients.",
    "J Clin Pharm Ther 36(2):230-236. doi:10.1111/j.1365-2710.2010.01171.x"
  )
  vignette <- "Muro_2011_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "meropenem", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CREAT = list(
      description = "Serum creatinine concentration",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source column SCR (Table 1, p. 232: mean 1.1, SD 0.9, median 0.7,",
        "range 0.1-4.5 mg/dL). Values below the Iizuka Hospital lower normal",
        "limit of 0.4 mg/dL are floored to 0.4 mg/dL inside model() to form",
        "modified serum creatinine (mSCR = max(CREAT, 0.4)); supply raw serum",
        "creatinine in mg/dL. Normalized to the cohort median 0.7 mg/dL in",
        "CL = 11.1 * (mSCR / 0.7)^(-1) (Table 2, p. 233; Results, p. 234)."
      ),
      source_name = "SCR"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Source column SEX (0 = female, 1 = male; 47 male / 21 female, Table 1).",
        "Screened on CL as CL = theta1 * theta2^SEX (Table 2, p. 233: dOFV = -3.281, NS);",
        "not retained in the final model."
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Source column AGE (Table 1, p. 232: mean 71.5, SD 13.5, median 74.0,",
        "range 25-91 years). Significant on CL in first forward selection",
        "(Table 2, p. 233: dOFV = -5.507, P < 0.05), but not significant after",
        "inclusion of mSCR (second selection dOFV = -0.015, NS); not retained."
      )
    ),
    WT = list(
      description = "Actual body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Source column ABW (actual body weight; Table 1, p. 232: mean 52.1,",
        "SD 13.9, median 49.2, range 30.7-107 kg). Screened on CL (Table 2,",
        "p. 233: dOFV = -1.959, NS); not tested on V because inter-individual",
        "variability on V could not be estimated (Discussion, p. 236)."
      )
    ),
    CRCL = list(
      description = "Creatinine clearance estimated by the Cockcroft-Gault equation",
      units = "mL/min",
      type = "continuous",
      notes = paste(
        "Source columns CLCR / mCLCR (Table 1, p. 232: mean 65.5, SD 55.8,",
        "median 51.8, range 8.8-406 mL/min; calculated using actual body weight",
        "and modified serum creatinine mSCR, Methods Eq. 7, p. 232). Significant",
        "on CL in first forward selection (Table 2, p. 233: dOFV = -73.056,",
        "P < 0.001), but superseded by mSCR (dOFV = -101.13)."
      )
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = paste(
        "Source column ALB (Table 1, p. 232: mean 2.4, SD 0.6, median 2.3,",
        "range 1.1-4.0 g/dL; canonical ALB unit is g/L). Screened on CL",
        "(Table 2, p. 233: dOFV = -1.488, NS); not retained in the final model."
      )
    ),
    TPRO = list(
      description = "Serum total protein",
      units = "g/dL",
      type = "continuous",
      notes = paste(
        "Source column TPR (Table 1, p. 232: mean 5.5, SD 0.9, median 5.5,",
        "range 3.6-8.2 g/dL). Screened on CL (Table 2, p. 233: dOFV = -0.231, NS);",
        "not retained in the final model."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 68L,
    n_observations = 68L,
    n_studies = 1L,
    age_range = "25-91 years",
    age_median = "74.0 years",
    age_mean_sd = "71.5 +/- 13.5 years",
    weight_range = "30.7-107 kg",
    weight_median = "49.2 kg",
    weight_mean_sd = "52.1 +/- 13.9 kg",
    sex_female_pct = 30.9,
    race_ethnicity = c(Japanese = 100),
    disease_state = "Hospitalized Japanese adult patients prescribed meropenem for infections",
    dose_range = "Not reported; blood samples collected after the third dose interval of IV meropenem (0-25 h post-dose)",
    renal_function = paste(
      "SCR median 0.7 mg/dL (mean 1.1, SD 0.9, range 0.1-4.5 mg/dL);",
      "Cockcroft-Gault CLCR median 51.8 mL/min (mean 65.5, SD 55.8, range 8.8-406 mL/min)"
    ),
    serum_albumin = "median 2.3 g/dL (mean 2.4, SD 0.6, range 1.1-4.0 g/dL)",
    serum_total_protein = "median 5.5 g/dL (mean 5.5, SD 0.9, range 3.6-8.2 g/dL)",
    regions = "Japan (Iizuka Hospital, Fukuoka)",
    notes = paste(
      "Table 1 (p. 232): 68 adult inpatients (47 male, 21 female) contributing",
      "68 serum samples between August 2007 and July 2008 after the third",
      "meropenem dose interval."
    )
  )

  ini({
    # Structural PK parameters (Table 3, p. 233; final model equations, p. 234)
    lcl <- log(11.1); label("Typical clearance at median mSCR 0.7 mg/dL (L/h)") # Table 3, p. 233: CL = 11.1 L/h (RSE 8.59%; bootstrap median 11.2, 95% CI 9.10-13.2)
    lvc <- log(33.6); label("Central volume of distribution (L)") # Table 3, p. 233: V = 33.6 L (RSE 12.1%; bootstrap median 33.7, 95% CI 24.2-42.1)

    # Covariate effect of modified serum creatinine on CL (Table 2 & Table 3, p. 233; Results, p. 234)
    # Estimated exponent was -0.997, then fixed to -1 without significant OFV change (dOFV = +0.001).
    cov_creat_cl <- fixed(-1); label("Power exponent of modified serum creatinine on CL (unitless)") # Table 3, p. 233: PWSCR = -1 Fixed

    # Inter-individual variability (exponential, Methods Eq. 2, p. 231; Table 3, p. 233)
    # Reported as 52.1% CV (RSE 21.4%; bootstrap median 50.4%, 95% CI 39.6-61.7%);
    # converted to log-normal variance via omega^2 = log(CV^2 + 1) = log(0.521^2 + 1) = 0.240151.
    # No IIV on V (Results, p. 233: inter-individual variability of V could not be estimated).
    etalcl ~ 0.240151 # Table 3, p. 233: IIV CL = 52.1% CV -> log(0.521^2 + 1)

    # Residual variability (additive, Methods Eq. 3, p. 231; Results, p. 233; Table 3, p. 233)
    # Table 3 reports 0.827 ug/mL (RSE 48.7%; bootstrap median 0.806, 95% CI 0.315-1.16)
    # on the SD scale in ug/mL.
    addSd <- 0.827; label("Additive residual error (ug/mL)") # Table 3, p. 233: residual variability = 0.827 ug/mL (RSE 48.7%)
  })

  model({
    # 1. Derived covariate term: modified serum creatinine (Methods, p. 232; Results, p. 234)
    # Values below Iizuka Hospital lower normal limit (0.4 mg/dL) are floored to 0.4 mg/dL.
    mscr <- max(CREAT, 0.4)

    # 2. Individual PK parameters (Methods Eq. 2, p. 231; final model, p. 234)
    cl <- exp(lcl + etalcl) * (mscr / 0.7)^cov_creat_cl
    vc <- exp(lvc)

    # 3. Micro-constant
    kel <- cl / vc

    # 4. ODE system (one-compartment IV model; Results, p. 233)
    d/dt(central) <- -kel * central

    # 5. Observation and error (Methods Eq. 3, p. 231; Results, p. 233)
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
