Amann_2022_tigecycline_meld <- function() {
  description <- paste(
    "Two-compartment population pharmacokinetic model for intravenous tigecycline",
    "in critically ill surgical ICU adults with acute or chronic liver impairment",
    "(Amann 2022, Model B; Supplementary Table S2). Clearance scales as a power",
    "function of the Model for End-Stage Liver Disease (MELD) score normalized to",
    "18 (exponent -0.453), central volume scales linearly with body weight",
    "centered at 80 kg, and residual variability is proportional."
  )
  reference <- paste(
    "Amann LF, Alraish R, Broeker A, Kaffarnik M, Wicha SG.",
    "Tigecycline Dosing Strategies in Critically Ill Liver-Impaired Patients.",
    "Antibiotics (Basel). 2022;11(4):479.",
    "doi:10.3390/antibiotics11040479"
  )
  vignette <- "Amann_2022_tigecycline"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "tigecycline", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tigecycline", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    SCORE_MELD = list(
      description = "Model for End-Stage Liver Disease (MELD) score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate effect on clearance normalized to the cohort median of 18:",
        "CL = TVCL * (SCORE_MELD / 18)^(-0.453) (Amann 2022 Table S2, Eq. 3).",
        "Cohort median 18, range 9.00-37.0 (Table 1). Higher MELD scores reflect",
        "worse hepatic and renal function and correspond to lower tigecycline",
        "clearance. Treated as a baseline covariate per patient."
      ),
      source_name = "MELD-score"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear covariate effect on central volume centered at the cohort median",
        "of 80 kg: Vc = TVVc * (1 + 0.024 * (WT - 80)) (Amann 2022 Table S2,",
        "Eq. 4). Cohort median 80.0 kg, range 44.5-119 kg (Table 1). Note that the",
        "unclamped linear term becomes non-positive below WT <= 38.3 kg, outside",
        "the observed adult cohort range."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested on Vc in forward inclusion (linear dOFV -7.08, p = 0.008; Table 2) but not retained in Model B. Cohort median 62 years, range 34-85 (Table 1)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Tested on Vc in forward inclusion (categorical dOFV -3.9, p = 0.048; Table 2) but not retained in Model B."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened graphically; no trend with individual PK parameters (Section 2.2.2). Median 55.0 U/L, range 13.0-1300 (Table 1)."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened graphically; no trend with individual PK parameters (Section 2.2.2). Median 33.5 U/L, range 7.00-928 (Table 1)."
    ),
    GGT = list(
      description = "Gamma-glutamyltransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened graphically; no trend with individual PK parameters (Section 2.2.2). Median 120 U/L, range 23.0-1670 (Table 1)."
    ),
    PLT = list(
      description = "Platelet count (thrombocytes)",
      units = "10^9/L",
      type = "continuous",
      notes = "Screened graphically; no trend with individual PK parameters (Section 2.2.2). Table 1 median 148 g/L, range 15.0-777."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Excluded from stepwise covariate analysis in favor of CKD-EPI eGFR (Section 2.2.2). Median 1.09 mg/dL, range 0.330-3.31 (Table 1)."
    ),
    HEPIMP_MOD = list(
      description = "Child-Pugh class B indicator",
      units = "(binary)",
      type = "binary",
      notes = "Alternative composite CL covariate implemented in sibling Model A (Amann_2022_tigecycline_childpugh); not included in Model B."
    ),
    HEPIMP_SEV = list(
      description = "Child-Pugh class C indicator",
      units = "(binary)",
      type = "binary",
      notes = "Alternative composite CL covariate implemented in sibling Model A (Amann_2022_tigecycline_childpugh); not included in Model B."
    ),
    CRCL = list(
      description = "CKD-EPI estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Raw renal CL covariate implemented in sibling Model C (Amann_2022_tigecycline_egfr_bilirubin); excluded from composite Model B."
    ),
    TBILI = list(
      description = "Total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Raw hepatic CL covariate implemented in sibling Model C (Amann_2022_tigecycline_egfr_bilirubin); excluded from composite Model B."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    n_observations = 283L,
    age_range = "34-85 years",
    age_median = "62 years",
    weight_range = "44.5-119 kg",
    weight_median = "80.0 kg",
    sex_female_pct = 67.5,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Critically ill surgical ICU adults with acute (n = 22) or chronic (n = 17)",
      "liver impairment treated with intravenous tigecycline; Child-Pugh A 21",
      "(53.8%), B 15 (38.5%), C 3 (7.7%); ascites none 7, grade 1 16, grade 2 16;",
      "clinical cure 8 (20%), intermediate cure 5 (13%), failure/death 26 (67%)."
    ),
    dose_range = paste(
      "100 mg IV loading dose (30 min infusion) followed by 50 mg q12h",
      "maintenance (31 patients) or 100 mg q12h high-dose maintenance (8",
      "patients, physician-directed)."
    ),
    regions = "Single centre: surgical ICU, Charite University Hospital, Berlin, Germany (ethics approval EA4/022/13).",
    hepatic_function = paste(
      "Total bilirubin median 2.64 mg/dL (range 0.190-18.6 mg/dL; 45.1 umol/L,",
      "range 3.25-318 umol/L); MELD score median 18 (range 9-37); LiMAx median",
      "170 ug/h/kg (range 18.0-596); INR median 1.44 (range 0.970-2.69); AST",
      "median 55.0 U/L (13.0-1300); ALT median 33.5 U/L (7.00-928); GGT median",
      "120 U/L (23.0-1670). Child-Pugh score calculated from bilirubin, albumin,",
      "INR, and ascites assuming no encephalopathy due to missing assessment in",
      "mechanically ventilated ICU patients."
    ),
    renal_function = paste(
      "CKD-EPI eGFR median 68.8 mL/min/1.73 m^2 (range 17.2-149.8); serum",
      "creatinine median 1.09 mg/dL (range 0.330-3.31). Two patients received",
      "renal replacement therapy (not treated as a covariate based on Broeker",
      "2018)."
    ),
    notes = paste(
      "Baseline demographics from Amann 2022 Table 1 (note: Table 1 prints Male",
      "13 [32.5%] and Female 27 [67.5%], summing to 40 despite n = 39 throughout",
      "the article and across all other Table 1 strata). 283 plasma tigecycline",
      "concentrations sampled at 0.3, 2, 5, 8, and 11.5 h after infusion at",
      "least 36 h after therapy start. Built in NONMEM 7.5 (FOCE+I) via PsN 5.0;",
      "parameter uncertainty by LLP-SIR; three alternative final covariate models",
      "reported in Supplementary Tables S1-S3 (this file is Model B, Table S2)."
    )
  )

  ini({
    # Structural parameters -- Amann 2022 Supplementary Table S2 (Model B, Eq. 3-4)
    lcl <- log(8.57); label("Typical clearance at MELD score 18 (L/h)") # Table S2: CL = 8.57 L/h (95% CI 7.58-9.63, RSE 6.11%); Eq. 3
    lvc <- log(64.2); label("Typical central volume of distribution at 80 kg (L)") # Table S2: VC = 64.2 L (95% CI 50.8-83.4, RSE 12.93%); Eq. 4
    lq <- log(48.7); label("Intercompartmental clearance (L/h)") # Table S2: Q = 48.7 L/h (95% CI 42.2-56.0, RSE 7.23%)
    lvp <- log(119); label("Peripheral volume of distribution (L)") # Table S2: VP = 119 L (95% CI 100-141, RSE 8.75%)

    # Covariate effects -- Amann 2022 Supplementary Table S2 (Eq. 3-4)
    cov_score_meld_cl <- -0.453; label("Power exponent of MELD score normalized to 18 on clearance (unitless)") # Table S2: theta_CL-MELD = -0.453 (95% CI printed 6.35e-1 to 2.78e-1 with minus signs dropped, i.e. -0.635 to -0.278; RSE 20.1%); Eq. 3
    cov_wt_vc <- 0.024; label("Linear body-weight slope on central volume centered at 80 kg (1/kg)") # Table S2: theta_Vc-weight = 0.024 (95% CI 0.019-0.028, RSE 9.42%); Eq. 4

    # Inter-individual variability -- Amann 2022 Supplementary Table S2; log-normal omega^2 = log(1 + CV^2)
    etalcl ~ log(1 + 0.379^2) # Table S2: 'IIVCL [%]' = 37.9 (95% CI 30.4-48.3, RSE 25.1%); omega^2 = log(1 + CV^2)
    etalvc ~ log(1 + 0.691^2) # Table S2: 'IIVVc [%]' = 69.1 (95% CI 51.6-89.4, RSE 28.5%); omega^2 = log(1 + CV^2)
    etalvp ~ log(1 + 0.291^2) # Table S2: 'IIVVp [%]' = 29.1 (95% CI 17.8-40.3, RSE 39.4%); omega^2 = log(1 + CV^2)

    # Residual error -- Amann 2022 Supplementary Table S2
    propSd <- 0.139; label("Proportional residual error (fraction)") # Table S2: RUV = 13.9 %CV (95% CI 12.6-15.6, RSE 5.59%)
  })

  model({
    # Individual parameters (Amann 2022 Table S2, Eq. 3-4)
    cl <- exp(lcl + etalcl) * (SCORE_MELD / 18)^cov_score_meld_cl
    vc <- exp(lvc + etalvc) * (1 + cov_wt_vc * (WT - 80))
    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment ODE system (IV infusion into central)
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Plasma observation and proportional residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
