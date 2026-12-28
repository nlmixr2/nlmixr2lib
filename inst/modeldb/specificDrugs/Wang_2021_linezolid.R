Wang_2021_linezolid <- function() {
  description <- paste(
    "One-compartment population PK model with zero-order intravenous input",
    "and first-order elimination for linezolid in Chinese critically ill",
    "adults (Wang 2021). Clearance scales with Cockcroft-Gault creatinine",
    "clearance as the power function CL = 5.60 * (CRCL/61)^0.386 (Table 2,",
    "footnote a); CrCL was the only covariate retained of the eleven",
    "screened (Supplementary Table S1). Inter-individual variability on",
    "clearance (63.9% CV) and volume (17.6% CV); combined additive",
    "(0.055 mg/L) and proportional (36.2%) residual error.",
    sep = " "
  )
  reference <- paste(
    "Wang X, Wang Y, Yao F, Chen S, Hou Y, Zheng Z, Luo J, Qiu B, Li Z,",
    "Wang Y, Wu Z, Lan J, Chen C.",
    "Pharmacokinetics of Linezolid Dose Adjustment for Creatinine Clearance",
    "in Critically Ill Patients: A Multicenter, Prospective, Open-Label,",
    "Observational Study.",
    "Drug Des Devel Ther. 2021;15:2129-2141.",
    "doi:10.2147/DDDT.S303497.",
    "PMID 34040351; PMCID PMC8142937.",
    sep = " "
  )
  vignette <- "Wang_2021_linezolid"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = paste(
        "Creatinine clearance by the Cockcroft-Gault formula (raw mL/min,",
        "NOT BSA-normalized)."
      ),
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Wang 2021 Table 2 footnote b gives the estimating equation as",
        "CrCL = (140 - AGE) x WT / (0.815 x sCr), with sCr in umol/L, WT",
        "total body weight in kg, and a factor 0.85 for women. Enters CL as",
        "the power function (CRCL / 61)^0.386 (Table 2 footnote a). The",
        "Methods describe the centring value COVave as the average",
        "covariate value, so 61 mL/min is taken as the cohort mean; Table 1",
        "reports the model-building median as 47.4 mL/min (range",
        "8.75-222.4), consistent with a right-skewed distribution. The",
        "paper treats CrCL as a per-patient value and does not state",
        "whether it was updated over the course; no cap is described.",
        "For augmented renal clearance the paper's simulations used three",
        "times the normal (CRCL = 80 mL/min) clearance rather than a CrCL",
        "value (Methods, Simulations and Target Attainment).",
        sep = " "
      ),
      source_name = "CrCL"
    )
  )

  # Covariates screened univariately (Supplementary Table S1, Models 3-15)
  # but not retained in the final model. Documented so the screen is
  # preserved without declaring covariates model() never references.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Screened on CL (dOFV -7.8, Table S1 Model 3) and on V (dOFV -1.9,",
        "Model 10); not retained. Adding WT on V to the CrCL model raised",
        "the OFV (Model 17). Table 1 median 63.0 kg (43.8-115.0). WT enters",
        "the model only through the Cockcroft-Gault CrCL.",
        sep = " "
      )
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened on CL (dOFV -7.3, Table S1 Model 4); not retained. Table 1 median 125.9 umol/L (24.9-520.6)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened on CL (dOFV -2.8, Table S1 Model 5); not retained. Table 1 median 62 years (19-90)."
    ),
    RRT_CRRT_STATUS = list(
      description = "Continuous renal replacement therapy during linezolid therapy (1 = yes)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened on CL (Table S1 Models 6 and 11, dOFV -4.1 and +1.2);",
        "not retained. Table 1: 42/117 patients on CRRT during therapy.",
        sep = " "
      )
    ),
    SOFA = list(
      description = "Baseline Sequential Organ Failure Assessment score",
      units = "(score)",
      type = "continuous",
      notes = "Screened on CL (dOFV -5.7, Table S1 Model 7); not retained. Table 1 median 10 (2-18)."
    ),
    APACHE_II = list(
      description = "Baseline APACHE II score",
      units = "(score)",
      type = "continuous",
      notes = "Screened on CL (dOFV -1.5, Table S1 Model 8); not retained. Table 1 median 21 (10-40)."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened on CL (dOFV -0.3, Table S1 Model 9); not retained. The",
        "paper codes COVgender as 1 for male and 0 for female. Results:",
        "34/117 (29.1%) female.",
        sep = " "
      )
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened on CL (dOFV -4.1, Table S1 Model 12); not retained. Table 1 median 24 U/L (2-953)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened on CL (dOFV -0.4, Table S1 Model 13); not retained. Table 1 median 36 U/L (3.8-4134)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened on CL (dOFV -2.0, Table S1 Model 14); not retained. Table 1 median 19.5 umol/L (2.7-336)."
    ),
    DBIL = list(
      description = "Direct bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened on CL (dOFV -2.7, Table S1 Model 15); not retained. Table 1 median 5.7 umol/L (0.8-187)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 117L,
    n_studies = 1L,
    n_observations = 241L,
    age_range = "19-90 years",
    age_median = "62 years",
    weight_range = "43.8-115.0 kg",
    weight_median = "63.0 kg",
    sex_female_pct = 29.1,
    race_ethnicity = c(Asian = 100),
    disease_state = paste(
      "Critically ill adults in intensive care treated with intravenous",
      "linezolid, mainly for pneumonia (89/117, 76%); also intra-abdominal,",
      "CNS, skin and soft-tissue, bloodstream and bone and joint",
      "infections. MRSA isolated in 23 (20%). Creatinine clearance",
      "8.75-222.4 mL/min (median 47.4), five patients with augmented renal",
      "clearance; 42 received continuous renal replacement therapy.",
      "Median APACHE II 21 and SOFA 10.",
      sep = " "
    ),
    dose_range = "Intravenous linezolid, usually 600 mg q12h; median treatment duration 8 days (1-27).",
    regions = paste(
      "China (four ICUs in Guangdong: Guangdong Provincial People's",
      "Hospital, Nanfang Hospital, Guangzhou First People's Hospital and",
      "Guangzhou 999 Brain Hospital)."
    ),
    renal_function = "Cockcroft-Gault CrCL median 47.4 mL/min (8.75-222.4)",
    notes = paste(
      "Multicenter prospective open-label observational study. Of 152",
      "eligible patients, 117 enrolled before 30 October 2018 built the",
      "model (241 concentrations; peak at the end of infusion and trough",
      "before the next dose) and the remaining 35 (72 concentrations)",
      "formed an external validation group. Total plasma linezolid by",
      "LC-MS/MS (0.05-20 mg/L). NONMEM 7.3, FOCE-I. Demographics from",
      "Wang 2021 Table 1.",
      sep = " "
    )
  )

  ini({
    # Final-model estimates, Wang 2021 Table 2 (Estimates column). The
    # reference subject has CRCL = 61 mL/min (Table 2 footnote a).
    lcl <- log(5.60); label("Clearance at CRCL = 61 mL/min (L/h)") # Wang 2021 Table 2 CL = 5.60 L/h (RSE 7.1%; bootstrap 95% CI 4.50-6.41)
    lvc <- log(43.4); label("Volume of distribution (L)") # Wang 2021 Table 2 V = 43.4 L (RSE 5.9%; bootstrap 95% CI 38.4-49.1)

    cov_crcl_cl <- 0.386; label("Power exponent of (CRCL/61) on CL (unitless)") # Wang 2021 Table 2 theta CrCL-CL = 0.386 (RSE 20.3%; bootstrap 95% CI 0.26-0.61); footnote a equation

    # Inter-individual variability. Table 2 reports 'CL INTER VAR' and
    # 'V INTER VAR' as percentages; they are read as lognormal CVs and
    # converted with omega^2 = log(CV^2 + 1):
    # CL: log(1 + 0.639^2) = 0.3424; V: log(1 + 0.176^2) = 0.0305.
    etalcl ~ 0.3424 # Wang 2021 Table 2 CL INTER VAR 63.9% (RSE 8.9%; bootstrap 95% CI 48.6-69.1)
    etalvc ~ 0.0305 # Wang 2021 Table 2 V INTER VAR 17.6% (RSE 44.5%; bootstrap 95% CI 11.1-25.6)

    # Residual error: combined additive and proportional (Results, Population
    # PK Model: 'combined error model with proportional error of 36.2% and an
    # additive residual error of 0.055 mg/L').
    addSd <- 0.055; label("Additive residual SD (mg/L)") # Wang 2021 Table 2 Additive error 0.055 mg/L (RSE 56.1%)
    propSd <- 0.362; label("Proportional residual SD (fraction)") # Wang 2021 Table 2 Proportional error 36.2% (RSE 8.8%)
  })

  model({
    # Wang 2021 Table 2 footnote a: CL = 5.60 x (CrCL/61)^theta CrCL-CL. The
    # footnote prints 'CL/F', but linezolid was given intravenously and the
    # model has no bioavailability term, so it is the systemic clearance.
    cl <- exp(lcl + etalcl) * (CRCL / 61)^cov_crcl_cl
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    # One-compartment model with zero-order (infusion) input into central
    # (Supplementary Table S1, Model 2: 'One-compartment model with a
    # zero-order input rate'); supply the infusion through the dose rate.
    d/dt(central) <- -kel * central

    # Dose in mg and vc in L give mg/L.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
