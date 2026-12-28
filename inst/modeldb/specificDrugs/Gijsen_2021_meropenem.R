Gijsen_2021_meropenem <- function() {
  description <- paste(
    "Two-compartment population PK model with linear elimination for",
    "intermittently infused meropenem (30-minute infusions) in critically ill",
    "adults with or without extracorporeal membrane oxygenation (ECMO)",
    "(Gijsen 2021; matched cohort, 22 patients and 24 dosing intervals,",
    "no renal replacement therapy). Clearance (14.7 L/h at 70 kg and",
    "eGFR CKD-EPI 105 mL/min/1.73 m^2) scales with body weight (fixed",
    "exponent 0.75) and as a power function of CKD-EPI eGFR (exponent",
    "1.29); volumes scale linearly and Q with exponent 0.75 on weight. ECMO",
    "was tested and not retained. Correlated interindividual variability on",
    "clearance and central volume and proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Gijsen M, Dreesen E, Annaert P, Nicolai J, Debaveye Y, Wauters J,",
    "Spriet I (2021). Meropenem Pharmacokinetics and Target Attainment in",
    "Critically Ill Patients Are Not Affected by Extracorporeal Membrane",
    "Oxygenation: A Matched Cohort Analysis. Microorganisms 9(6):1310.",
    "doi:10.3390/microorganisms9061310.",
    "Fixed-effect estimates from Table 2; random-effect and residual",
    "variances from the NONMEM control stream in Supplementary File S3,",
    "which reproduce the Table 2 %CV values exactly.",
    sep = " "
  )
  vignette <- "Gijsen_2021_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Actual (total) body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source column BW in the File S3 $INPUT block. Allometric scaling",
        "normalised to 70 kg with FIXED exponents: 0.75 on CL and Q, 1 on Vc",
        "and Vp (Table 2 'BWT on CL/Vc/Q/Vp', File S3 THETA(5)-THETA(8)).",
        "Body weight was also a matching criterion ('(actual) body weight',",
        "Methods 2.3)."
      ),
      source_name = "BW"
    ),
    CRCL = list(
      description = paste(
        "Estimated glomerular filtration rate by the Chronic Kidney Disease",
        "Epidemiology Collaboration (CKD-EPI) creatinine equation,",
        "BSA-normalised"
      ),
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source column CKDEPI in the File S3 $INPUT block; eGFRCKD-EPI in the",
        "text. Enters clearance as (CRCL / 105)^1.29 (Equation 1; File S3",
        "'(CKDEPI/105)**THETA(9)'). Value on the day of PK sampling. It",
        "explained 20.5% of the IIV on clearance (Results 3.3). Measured",
        "24-hour urinary creatinine clearance, Cockcroft-Gault and MDRD",
        "estimates were screened as alternatives and not retained."
      ),
      source_name = "CKDEPI"
    )
  )

  covariatesDataExcluded <- list(
    ECMO_STATUS = list(
      description = "Extracorporeal membrane oxygenation during the sampled dosing interval (1 = yes)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "The study's covariate of interest. Tested as a categorical shift and",
        "not retained: mean estimated CL 13.7 vs 17.4 L/h and Vc 31.3 vs 29.7 L",
        "in non-ECMO vs ECMO patients (p = 0.462 and 0.837, Results 3.3)."
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in the stepwise covariate search (Methods 2.5) and not retained. Median 47 (ECMO) and 68 (non-ECMO) years (Table 1)."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Screened as a categorical covariate (Methods 2.5) and not retained. 36% female in both cohorts (Table 1)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened (Methods 2.5) and not retained. Cohort distribution not reported."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 22L,
    n_studies = 1L,
    n_dosing_intervals = 24L,
    age_median = "47 years (IQR 39-56) ECMO; 68 years (IQR 63-71) non-ECMO",
    weight_median = "84 kg (IQR 54.6-90) ECMO; 70 kg (IQR 61-77.5) non-ECMO",
    sex_female_pct = 36,
    disease_state = paste(
      "Critically ill adults in the intensive care unit treated with",
      "meropenem: 12 dosing intervals on ECMO (mostly veno-venous; 2 of 14",
      "ECMO patients veno-arterial) matched 1:1 on renal function and body",
      "weight with 12 dosing intervals from septic non-ECMO patients with",
      "preserved renal function. Three ECMO dosing intervals on continuous",
      "renal replacement therapy were excluded from the popPK analysis.",
      "Infection focus mainly respiratory."
    ),
    renal_function = paste(
      "eGFR CKD-EPI 106 [80; 117] (ECMO) and 97 [92; 106] (non-ECMO)",
      "mL/min/1.73 m^2; measured 24-hour creatinine clearance 57 [47; 120]",
      "and 70 [46; 112] (Table 1). Non-ECMO patients with eGFR CKD-EPI < 70",
      "mL/min/1.73 m^2 were excluded."
    ),
    dose_range = paste(
      "Meropenem 1000 mg q8h (18 of 27 sampled dosing intervals) or 2000 mg",
      "q8h, one ECMO patient 1000 mg q12h; all 30-minute intravenous",
      "infusions. Daily dose 3000 [3000; 6000] mg."
    ),
    regions = "Belgium (University Hospitals Leuven, single centre).",
    notes = paste(
      "Prospective observational matched cohort, October 2013 to October 2017.",
      "Sampling over one dosing interval at predose, 30, 120 and 240 minutes",
      "after infusion start and 15 minutes before the next dose, on an early",
      "(day 2 +/- 1) and/or a late (day >= 4) day of therapy. Total",
      "concentrations treated as unbound (2% protein binding). Samples stored",
      "at -20 C in year one were corrected with a degradation model. NONMEM",
      "7.5, FOCE with interaction, ADVAN13. Demographics from Table 1 (per",
      "patient, all 25 enrolled patients)."
    )
  )

  ini({
    # Structural parameters at WT = 70 kg and CRCL = 105 mL/min/1.73 m^2.
    # Table 2 final estimates. File S3 $THETA carries the same values except
    # THETA(2) = 25.5 for V1 (Table 2: 25.6); the table is used.
    lcl <- log(14.7); label("Clearance (L/h)")                       # Table 2 CL = 14.7 L/h (RSE 11%); File S3 THETA(1) = 14.7
    lvc <- log(25.6); label("Central volume of distribution (L)")    # Table 2 Vc = 25.6 L (RSE 15%); File S3 THETA(2) = 25.5
    lq <- log(5.51); label("Intercompartmental clearance (L/h)")     # Table 2 Q = 5.51 L/h (RSE 29%); File S3 THETA(4) = 5.51
    lvp <- log(8.02); label("Peripheral volume of distribution (L)") # Table 2 Vp = 8.02 L (RSE 23%); File S3 THETA(3) = 8.02

    # Allometric exponents on (WT/70), all fixed (Table 2 'FIX'; File S3
    # THETA(5)-THETA(8) '0.75 FIX', '1.00 FIX', '1.00 FIX', '0.75 FIX').
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT on clearance (unitless)")                   # Table 2 'BWT on CL' = 0.75 FIX
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT on central volume (unitless)")                 # Table 2 'BWT on Vc' = 1 FIX
    cov_wt_q <- fixed(0.75); label("Allometric exponent of WT on intercompartmental clearance (unitless)") # Table 2 'BWT on Q' = 0.75 FIX
    cov_wt_vp <- fixed(1); label("Allometric exponent of WT on peripheral volume (unitless)")              # Table 2 'BWT on Vp' = 1 FIX

    # Power exponent of CKD-EPI eGFR (normalised to 105 mL/min/1.73 m^2) on CL.
    cov_crcl_cl <- 1.29; label("Power exponent of CRCL on clearance (unitless)") # Table 2 'eGFRCKD-EPI on CL' = 1.29 (RSE 16%); Equation 1; File S3 THETA(9) = 1.29

    # Interindividual variability, exponential (File S3: CL = TVCL*EXP(ETA(1)),
    # V1 = TVV1*EXP(ETA(2))). File S3 $OMEGA BLOCK(2) variances 0.219 and 0.38
    # with covariance 0.203. Table 2 reports %CV = sqrt(omega^2) x 100:
    # sqrt(0.219) = 46.8%, sqrt(0.38) = 61.6%, and correlation
    # 0.203 / sqrt(0.219 x 0.38) = 70.4%. ETA(3) (V2) and ETA(4) (Q) are
    # '$OMEGA 0 FIX' and are omitted.
    etalcl + etalvc ~ c(0.219, 0.203, 0.38) # File S3 $OMEGA BLOCK(2) 0.219 / 0.203 / 0.38; Table 2 IIV CL 46.8%, IIV Vc 61.6%, corr 70.4%

    # Residual error. File S3 $ERROR Y = IPRED*(1+EPS(1)) + EPS(2) with $SIGMA
    # 0.083 (proportional, variance) and 0 FIX (additive), so proportional
    # only: SD = sqrt(0.083) = 0.288 (Table 2 28.8%).
    propSd <- 0.288; label("Proportional residual error (fraction)") # Table 2 'Proportional error (%CV)' = 28.8; File S3 $SIGMA 0.083 -> sqrt = 0.288
  })

  model({
    # 1. Individual PK parameters (File S3 $PK; Equation 1 for CL).
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (CRCL / 105)^cov_crcl_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_q
    vp <- exp(lvp) * (WT / 70)^cov_wt_vp

    # 2. Micro-constants (File S3: K = CL/V1, K12 = Q/V1, K21 = Q/V2).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment disposition with linear elimination (File S3 $DES).
    # 30-minute intravenous infusions into the central compartment (DEFDOS).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Observation: plasma meropenem in mg/L (S1 = V1); total concentrations
    # were reported as unbound (2% protein binding).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
