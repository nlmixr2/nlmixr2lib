Fang_2021_linezolid <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "first-order elimination for intravenous and oral linezolid in",
    "hospitalized Chinese adults with confirmed or suspected multiresistant",
    "Gram-positive infection (Fang 2021). Clearance is the sum of an",
    "intercept and two terms linear in Cockcroft-Gault creatinine clearance",
    "and white blood cell count, CL = 3.07 + 2.37 * CRCL/73 + 0.559 *",
    "WBC/9.63 L/h; the volume of distribution falls linearly with serum",
    "albumin, V = 93.1 - 1.33 * ALB L (functional form of Eqs. 3-4 with the",
    "Table 3 estimates). Oral bioavailability 0.731 and absorption rate",
    "constant 0.87 1/h carry no variability; exponential inter-individual",
    "variability on CL and V; proportional residual error. Fitted to sparse",
    "therapeutic drug monitoring concentrations. The paper's exposure-",
    "toxicity logistic regressions report odds ratios only (no intercepts)",
    "and are not packaged.",
    sep = " "
  )
  reference <- paste(
    "Fang J, Zhang XS, Zhang CH, Zhou ZY, Han L, Wang YX, He XS, Bian XL,",
    "Lin GY, Jiao Z, Dai Y, Yu XB, Pan JY.",
    "Model Based Identification of Linezolid Exposure-toxicity Thresholds",
    "in Hospitalized Patients.",
    "Front Pharmacol. 2021;12:732503.",
    "doi:10.3389/fphar.2021.732503.",
    "PMID 34675806; PMCID PMC8525462.",
    sep = " "
  )
  vignette <- "Fang_2021_linezolid"
  dosing <- c("depot", "central")
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  compartmentData <- list(
    depot = list(analyte = "linezolid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance (raw, NOT BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Fang 2021 Methods: 'creatinine clearance (CrCL) estimated by the",
        "Cockcroft-Gault formula'; Table 2 reports it in ml/min with no",
        "body-surface-area normalisation, so this is raw mL/min (the CRCL",
        "register entry accepts raw Cockcroft-Gault when the source does not",
        "BSA-normalise; same convention as Wu_2022_linezolid). Enters",
        "clearance linearly as CRCL/73 (Eq. 3). Table 2 gives the cohort",
        "CrCL as mean 76.24 +/- 41.03 mL/min without a median; 73 is not",
        "otherwise explained in the paper.",
        sep = " "
      ),
      source_name = "CrCL"
    ),
    WBC = list(
      description = "White blood cell count",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters clearance linearly as WBC/9.63 (Eq. 3). Table 2: median",
        "10.33 [IQR 6.95, 15.83] x10^9/L in the PK analysis set; 9.63 is not",
        "otherwise explained in the paper. The Discussion attributes the",
        "effect to an increased metabolic rate in severe infection, so the",
        "term is placed in the non-renal clearance arm.",
        sep = " "
      ),
      source_name = "WBC"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the volume of distribution linearly and uncentred,",
        "V = THETA_V + THETA_3 * ALB (Eq. 4). Table 2: mean 30.09 +/- 5.84",
        "g/L. V reaches zero at ALB = 93.1/1.33 = 70 g/L, far above the",
        "observed range.",
        sep = " "
      ),
      source_name = "ALB"
    )
  )

  # Primary covariates screened by stepwise forward selection / backward
  # elimination (Methods; Supplementary Tables S2-S3) but not retained.
  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened, not retained (Methods; Table S2). 53 of 152 patients female (Table 2)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened, not retained (Methods; Table S2). Table 2: 65 [14, 99] years."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Screened, not retained (Methods; Table S2). Table 2: median 167 [IQR 160, 170] cm."
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened, not retained (Methods; Table S2). Table 2: 64.26 +/- 15.82 kg."
    ),
    HGB = list(
      description = "Haemoglobin",
      units = "g/L",
      type = "continuous",
      notes = "Screened, not retained (Methods). Table 2: 104.86 +/- 21.21 g/L."
    ),
    PLT = list(
      description = "Platelet count",
      units = "10^9 cells/L",
      type = "continuous",
      notes = "Screened, not retained (Methods). Table 2: 265.58 +/- 122.44 x10^9/L."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened, not retained (Methods). Table 2: median 10 [IQR 7, 13] umol/L."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened, not retained (Methods). Table 2: median 31 [IQR 14.5, 47] U/L."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened, not retained (Methods). Table 2: median 28 [IQR 19, 46] U/L."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened, not retained in favour of CRCL (Methods). Table 2: median 73 [IQR 58.5, 120] umol/L."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 152L,
    n_studies = 1L,
    n_observations = "270 plasma linezolid concentrations (0.25-24.79 mg/L) from opportunistic steady-state therapeutic drug monitoring sampling",
    age_range = "65 [14, 99] years (Table 2, printed as median [IQR] but reads as median [range])",
    weight_range = "64.26 +/- 15.82 kg (mean +/- SD; Table 2)",
    sex_female_pct = 34.87,
    race_ethnicity = "Chinese (two hospitals in China)",
    renal_function = paste(
      "Cockcroft-Gault creatinine clearance 76.24 +/- 41.03 mL/min (Table 2).",
      "Renal replacement therapy and ECMO excluded.",
      sep = " "
    ),
    albumin = "30.09 +/- 5.84 g/L (Table 2)",
    white_cell_count = "median 10.33 [IQR 6.95, 15.83] x10^9/L (Table 2)",
    disease_state = paste(
      "Hospitalized adults with confirmed or suspected multiresistant",
      "Gram-positive bacterial infection receiving intravenous and/or oral",
      "linezolid for at least 10 days.",
      sep = " "
    ),
    dose_range = paste(
      "Intravenous and/or oral linezolid chosen by the attending physician;",
      "median daily dose 18.83 mg/kg/day.",
      sep = " "
    ),
    regions = paste(
      "China (First Affiliated Hospital of Wenzhou Medical University and",
      "Ruijin Hospital, Shanghai Jiaotong University School of Medicine)",
      sep = " "
    ),
    notes = paste(
      "Multicentre retrospective analysis of routine therapeutic drug",
      "monitoring data, January 2018 to December 2019 (ChiCTR2100047882).",
      "Plasma linezolid by LC-MS/MS, LLOQ 0.1 mg/L. Fitted in NONMEM 7.4",
      "with FOCE-I. 141 patients were evaluable for toxicity; the overall",
      "toxicity rate (thrombocytopenia, anaemia, leukopenia,",
      "hyperlactacidaemia) was 43.26%.",
      sep = " "
    )
  )

  ini({
    # Final-model estimates: Fang 2021 Table 3, identical to the 'Final
    # model Estimate' column of Supplementary Table S4. Eqs. 1-4 and the
    # Results prose print a second, different set of values (F 80.6%,
    # KA 0.753, CL = 2.93 + 2.33 * CrCL/73 + 0.685 * WBC/9.63,
    # V = 97.5 - 1.42 * ALB); Table 3 is used and the equations supply
    # only the functional form (see the vignette's Assumptions and
    # deviations). Covariate forms are 'Linear' (Supplementary Table S3).
    lka <- log(0.87); label("Absorption rate constant (1/h)") # Table 3 TVKA = 0.87 h-1 (RSE 23%); Table S4 thetaKA = 0.87
    lfdepot <- log(0.731); label("Oral bioavailability (fraction)") # Table 3 TVF = 0.731 (RSE 9%); Table S4 thetaF = 0.731
    lcl_nonrenal <- log(3.07); label("Non-renal clearance at WBC = 0 (L/h)") # Table 3 TVCL = 3.07 L/h (RSE 12%); Table S4 thetaCL = 3.07
    lcl_renal <- log(2.37); label("Renal clearance at CRCL = 73 mL/min (L/h)") # Table 3 'CrCL on CL' = 2.37 (RSE 15%); Table S4 theta1 = 2.37
    cov_wbc_cl <- 0.559; label("Additive clearance per WBC/9.63 (L/h)") # Table 3 'WBC on CL' = 0.559 (RSE 23%); Table S4 theta2 = 0.559
    lvc <- log(93.1); label("Volume of distribution at ALB = 0 (L)") # Table 3 TVV = 93.1 L (RSE 15%); Table S4 thetaV = 93.1
    cov_alb_vc <- -1.33; label("ALB slope on V (L/(g/L))") # Table 3 'ALB on V' = -1.33 (RSE 26%); Table S4 theta3 = -1.33

    # Exponential BSV; Table 3 footnote: BSV = sqrt(exp(omega^2) - 1), so
    # omega^2 = log(1 + CV^2). No BSV on KA or F (Results).
    etalcl ~ 0.09983 # Table 3 BSV_CL 32.40% CV (RSE 8%, shrinkage 10%); log(1 + 0.324^2) = 0.09983
    etalvc ~ 0.10697 # Table 3 BSV_V 33.6% CV (RSE 24%, shrinkage 18%); log(1 + 0.336^2) = 0.10697

    propSd <- 0.1609; label("Proportional residual error (fraction)") # Table 3 proportional error 16.09% CV (RSE 16%, shrinkage 14%)
  })

  model({
    # Fang 2021 Eq. 3 form: CL = THETA_CL + THETA_1 * CrCL/73 + THETA_2 * WBC/9.63
    cl_renal <- exp(lcl_renal) * (CRCL / 73)
    cl_nonrenal <- exp(lcl_nonrenal) + cov_wbc_cl * (WBC / 9.63)
    cl <- (cl_nonrenal + cl_renal) * exp(etalcl)
    # Fang 2021 Eq. 4 form: V = THETA_V + THETA_3 * ALB
    vc <- (exp(lvc) + cov_alb_vc * ALB) * exp(etalvc)
    ka <- exp(lka)

    kel <- cl / vc

    # One-compartment model with first-order absorption. Oral doses go into
    # `depot` (bioavailability fdepot); intravenous doses go into `central`
    # with the infusion rate or duration on the dosing record.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- exp(lfdepot)

    # mg / L = mg/L
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
