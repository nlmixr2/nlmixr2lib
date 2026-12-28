Wu_2022_linezolid <- function() {
  description <- paste(
    "One-compartment population PK model with first-order elimination for",
    "intravenous linezolid in Chinese critically ill adults (Wu 2022).",
    "Clearance is the sum of a non-renal intercept and a term linear in",
    "Cockcroft-Gault creatinine clearance, CL = 3.66 + 2.18 * CRCL/65.38",
    "L/h (control stream; the article prints the divisor rounded to 65),",
    "with exponential inter-individual variability on CL only. The volume",
    "of distribution is 54 L with no inter-individual variability.",
    "Residual variability is proportional. Fitted to sparse therapeutic",
    "drug monitoring troughs and peaks; a companion logistic model",
    "(Wu_2022_linezolid_myelosuppression) links the steady-state trough to",
    "the probability of myelosuppression.",
    sep = " "
  )
  reference <- paste(
    "Wu F, Zhang XS, Dai Y, Zhou ZY, Zhang CH, Han L, Xu FM, Wang YX,",
    "Shi DW, Lin GY, Yu XB, Chen F.",
    "Dosage Strategy of Linezolid According to the Trough Concentration",
    "Target and Renal Function in Chinese Critically Ill Patients.",
    "Front Pharmacol. 2022;13:844567.",
    "doi:10.3389/fphar.2022.844567.",
    "PMCID PMC9035989.",
    sep = " "
  )
  vignette <- "Wu_2022_linezolid"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  compartmentData <- list(
    central = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance (raw, NOT BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Wu 2022 Methods: 'CrCL was calculated using the Cockcroft-Gault",
        "equation'; no body-surface-area normalisation, and Table 1 reports",
        "it in ml/min, so this is raw mL/min (the CRCL register entry",
        "accepts raw Cockcroft-Gault when the source does not BSA-normalise).",
        "Enters clearance linearly as CRCL/65.38, where 65.38 mL/min is the",
        "study median (Table 1: median 65.38, range 9.99-195.60). The",
        "deposited modelling dataset carries CRCL as time-varying, updated",
        "with each serum creatinine draw. Patients on renal replacement",
        "therapy or ECMO were excluded.",
        sep = " "
      ),
      source_name = "CRCL"
    )
  )

  # Candidate covariates tested in the stepwise covariate search (Methods;
  # Supplementary Table S3 'Covariates tested') but not retained.
  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened, not retained (Supplementary Table S3). 29 of 83 patients female (Table 1)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened, not retained (Supplementary Table S3). Table 1: median 62 years, range 16-99."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Screened, not retained (Supplementary Table S3). Table 1: median 165 cm, range 143-181."
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened, not retained (Supplementary Table S3). Table 1: median 64 kg, range 40-110."
    ),
    WBC = list(
      description = "White blood cell count",
      units = "10^9/L",
      type = "continuous",
      notes = "Screened, not retained (Supplementary Table S3). Table 1: median 8.68, range 3.11-87.86."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened, not retained (Supplementary Table S3; Discussion: 'none of them improved the PK model'). Table 1: median 10, range 2.5-87."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened, not retained (Supplementary Table S3). Table 1: median 30 g/L, range 12-42."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened, not retained (Supplementary Table S3). Table 1: median 32, range 1-2449."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened, not retained (Supplementary Table S3). Table 1: median 29, range 10-5742."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened, not retained in favour of CRCL (Supplementary Table S3). Table 1: median 81, range 33-687."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 83L,
    n_studies = 1L,
    n_observations = "127 plasma linezolid concentrations (0.25-21.61 mg/L), mostly steady-state troughs with some peaks",
    age_range = "16-99 years (median 62; mean 60.57 +/- 14.64) (Table 1, Results)",
    weight_range = "40-110 kg (median 64; mean 64.11 +/- 11.21) (Table 1, Results)",
    sex_female_pct = 34.94,
    race_ethnicity = "Chinese (single-centre study in China)",
    renal_function = paste(
      "Cockcroft-Gault creatinine clearance 9.99-195.60 mL/min, median",
      "65.38 (Table 1). Renal replacement therapy and ECMO excluded.",
      sep = " "
    ),
    disease_state = paste(
      "Critically ill adults in intensive care with confirmed or suspected",
      "multiresistant Gram-positive infection receiving intravenous",
      "linezolid for at least 3 days; MRSA-positive 15 (16.85%).",
      sep = " "
    ),
    dose_range = paste(
      "Intravenous linezolid chosen by the attending physician, median",
      "20.17 mg/kg/day (range 11.33-33.27), mostly 600 mg every 12 h",
      "(deposited dataset: 1558 doses of 600 mg and 16 of 400 mg).",
      sep = " "
    ),
    regions = "China (single centre: First Affiliated Hospital of Wenzhou Medical University)",
    notes = paste(
      "Retrospective analysis of routine therapeutic drug monitoring data,",
      "January 2018 to December 2019 (ChiCTR2100047882). Plasma linezolid",
      "by LC-MS/MS, LLOQ 0.1 mg/L. Fitted in NONMEM 7.4 with FOCE-I.",
      "Myelosuppression (thrombocytopenia or anaemia) developed in 34 of",
      "83 patients (40.97%).",
      sep = " "
    )
  )

  ini({
    # Final-model estimates: Wu 2022 Table 2 and Supplementary Table S2,
    # confirmed by the $THETA / $OMEGA / $SIGMA blocks of the deposited
    # 'Control file of simulation' (Supplementary 'Control stream.docx'),
    # which carries the final estimates: THETA 3.66, 54, 2.18; OMEGA
    # 0.132; SIGMA 0.0363. The estimation stream's $PK:
    #   TVCL = THETA(1) + THETA(3) * CRCL / 65.38
    #   CL   = TVCL * EXP(ETA(1));  V = THETA(2)
    lcl_nonrenal <- log(3.66); label("Non-renal clearance intercept (L/h)") # Table 2 TVCL = 3.66 L/h (RSE 15%); Table S2 bootstrap median 3.72 (2.75-4.58); simulation stream THETA(1) = 3.66
    lcl_renal <- log(2.18); label("Renal clearance at CRCL = 65.38 mL/min (L/h)") # Table 2 'CrCL on CL' = 2.18 (RSE 21%); Table S2 bootstrap median 2.19 (1.33-3.03); simulation stream THETA(3) = 2.18
    lvc <- log(54); label("Volume of distribution (L)") # Table 2 TVV = 54 L (RSE 17%); Table S2 bootstrap median 54.66 (40.00-68.08); Eq. 2; simulation stream THETA(2) = 54

    # Exponential IIV on CL only; the article states the variability on V
    # 'was fixed as 0' and the control stream has a single ETA. Table 2
    # prints BSV_CL = 36.30% with the footnote sqrt(exp(omega^2) - 1), but
    # the deposited simulation stream has OMEGA = 0.132 and
    # sqrt(0.132) = 0.3633, so the printed 36.30% is sqrt(omega^2), not the
    # footnote formula (which would give 37.6%). The control-stream
    # variance is used.
    etalcl ~ 0.132 # Simulation stream $OMEGA 0.132 (IIV on CL); Table 2 BSV_CL 36.30% = sqrt(0.132) x 100 (RSE 10%, shrinkage 3%)

    # Proportional residual error, Y = F + F * EPS(1). Simulation stream
    # $SIGMA 0.0363, sqrt(0.0363) = 0.1905 = Table 2 'Proportional error
    # 19.05%'.
    propSd <- 0.1905; label("Proportional residual error (fraction)") # Table 2 proportional error 19.05% (shrinkage 24%); simulation stream $SIGMA 0.0363 = 0.1905^2
  })

  model({
    # Wu 2022 Eq. 1 with the control-stream divisor: the article prints
    # CrCL/65, the deposited $PK uses CRCL/65.38 (the Table 1 median).
    cl_nonrenal <- exp(lcl_nonrenal)
    cl_renal <- exp(lcl_renal) * (CRCL / 65.38)
    cl <- (cl_nonrenal + cl_renal) * exp(etalcl)
    vc <- exp(lvc)

    kel <- cl / vc

    # One-compartment model (ADVAN1 TRANS2). Linezolid is given
    # intravenously into `central`; supply the infusion rate or duration on
    # the dosing record (the paper's Monte Carlo dataset infuses at
    # 600 mg/h).
    d/dt(central) <- -kel * central

    # mg / L = mg/L
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
