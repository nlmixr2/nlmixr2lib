Amann_2022_tigecycline_childpugh <- function() {
  description <- paste(
    "Two-compartment population pharmacokinetic model for intravenous tigecycline",
    "in critically ill surgical ICU adults with acute or chronic liver impairment",
    "(Amann 2022, Model A; Supplementary Table S1). Clearance is stratified by",
    "Child-Pugh class (11.3, 7.69, and 4.81 L/h for Child-Pugh A, B, and C;",
    "encoded via HEPIMP_MOD and HEPIMP_SEV with Child-Pugh A as reference),",
    "central volume scales linearly with body weight centered at 80 kg, and",
    "residual variability is proportional."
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
    HEPIMP_MOD = list(
      description = "Child-Pugh class B (moderate hepatic impairment) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Child-Pugh A or C; Child-Pugh A is the model reference when HEPIMP_MOD = HEPIMP_SEV = 0)",
      notes = paste(
        "Child-Pugh score computed from total bilirubin, albumin, INR, and ascites",
        "(none, grade 1, grade 2), assuming no encephalopathy due to missing",
        "documentation in mechanically ventilated ICU patients (Amann 2022 Section",
        "4.1). All 39 subjects had acute or chronic liver impairment (Child-Pugh A",
        "n = 21, B n = 15, C n = 3; Table 1). Model A (Table S1, Eq. 1) estimates",
        "separate typical clearances CLCPS-A = 11.3, CLCPS-B = 7.69, and CLCPS-C =",
        "4.81 L/h, encoded here as Child-Pugh A reference plus log-scale shifts",
        "log(7.69 / 11.3) and log(4.81 / 11.3). HEPIMP_MOD and HEPIMP_SEV are",
        "mutually exclusive."
      ),
      source_name = "CPS = B"
    ),
    HEPIMP_SEV = list(
      description = "Child-Pugh class C (severe hepatic impairment) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Child-Pugh A or B; Child-Pugh A is the model reference when HEPIMP_MOD = HEPIMP_SEV = 0)",
      notes = paste(
        "Child-Pugh class C (n = 3 of 39; Table 1). Encoded as log-scale CL shift",
        "log(4.81 / 11.3) relative to Child-Pugh A (Table S1, Eq. 1), yielding",
        "typical CL = 4.81 L/h (~50.1% lower than Child-Pugh A/B; Section 2.2.2).",
        "HEPIMP_MOD and HEPIMP_SEV are mutually exclusive."
      ),
      source_name = "CPS = C"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear covariate effect on central volume centered at the cohort median",
        "of 80 kg: Vc = TVVc * (1 + 0.0244 * (WT - 80)) (Amann 2022 Table S1,",
        "Eq. 2). Cohort median 80.0 kg, range 44.5-119 kg (Table 1). Note that the",
        "unclamped linear term becomes non-positive below WT <= 39.0 kg, outside",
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
      notes = "Tested on Vc in forward inclusion (linear dOFV -7.08, p = 0.008; Table 2) but not retained in Model A. Cohort median 62 years, range 34-85 (Table 1)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Tested on Vc in forward inclusion (categorical dOFV -3.9, p = 0.048; Table 2) but not retained in Model A."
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
    SCORE_MELD = list(
      description = "Model for End-Stage Liver Disease (MELD) score",
      units = "(score)",
      type = "continuous",
      notes = "Alternative composite CL covariate implemented in sibling Model B (Amann_2022_tigecycline_meld); not included in Model A."
    ),
    CRCL = list(
      description = "CKD-EPI estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Raw renal CL covariate implemented in sibling Model C (Amann_2022_tigecycline_egfr_bilirubin); excluded from composite Model A."
    ),
    TBILI = list(
      description = "Total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Raw hepatic CL covariate implemented in sibling Model C (Amann_2022_tigecycline_egfr_bilirubin); excluded from composite Model A."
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
      "reported in Supplementary Tables S1-S3 (this file is Model A, Table S1)."
    )
  )

  ini({
    # Structural parameters -- Amann 2022 Supplementary Table S1 (Model A, Eq. 1-2)
    lcl <- log(11.3); label("Typical clearance for Child-Pugh score A (L/h)") # Table S1: CLCPS-A = 11.3 L/h (95% CI 9.3-13.6, RSE 9.71%); Eq. 1
    lvc <- log(64.7); label("Typical central volume of distribution at 80 kg (L)") # Table S1: VC = 64.7 L (95% CI 49.6-85.0, RSE 14.0%); Eq. 2
    lq <- log(48.4); label("Intercompartmental clearance (L/h)") # Table S1: Q = 48.4 L/h (95% CI 42.1-56.3, RSE 7.46%)
    lvp <- log(119); label("Peripheral volume of distribution (L)") # Table S1: VP = 119 L (95% CI 100-142, RSE 9.08%)

    # Covariate effects -- Amann 2022 Supplementary Table S1 (Eq. 1-2)
    cov_hepimp_mod_cl <- log(7.69 / 11.3); label("Log-scale clearance shift for Child-Pugh score B vs A (unitless)") # Table S1: CLCPS-B = 7.69 L/h (95% CI 6.61-9.16, RSE 8.46%) vs CLCPS-A = 11.3 L/h; Eq. 1
    cov_hepimp_sev_cl <- log(4.81 / 11.3); label("Log-scale clearance shift for Child-Pugh score C vs A (unitless)") # Table S1: CLCPS-C = 4.81 L/h (95% CI 2.96-7.68, RSE 25.0%) vs CLCPS-A = 11.3 L/h; Eq. 1
    cov_wt_vc <- 0.0244; label("Linear body-weight slope on central volume centered at 80 kg (1/kg)") # Table S1: theta_Vc-weight = 2.44e-2 (95% CI 1.87e-2 to 2.77e-2, RSE 9.46%); Eq. 2

    # Inter-individual variability -- Amann 2022 Supplementary Table S1; log-normal omega^2 = log(1 + CV^2)
    etalcl ~ log(1 + 0.418^2) # Table S1: 'IIVCHP-CL [%]' = 41.8 (95% CI 34.3-50.6, RSE 20.3%); omega^2 = log(1 + CV^2)
    etalvc ~ log(1 + 0.700^2) # Table S1: 'IIVVc [%]' = 70.0 (95% CI 52.6-85.5, RSE 24.6%); omega^2 = log(1 + CV^2)
    etalvp ~ log(1 + 0.305^2) # Table S1: 'IIVVp [%]' = 30.5 (95% CI 19.7-40.6, RSE 34.5%); omega^2 = log(1 + CV^2)

    # Residual error -- Amann 2022 Supplementary Table S1
    propSd <- 0.135; label("Proportional residual error (fraction)") # Table S1: RUV = 13.5 %CV (95% CI 12.2-15.0, RSE 5.21%)
  })

  model({
    # Individual parameters (Amann 2022 Table S1, Eq. 1-2)
    cl <- exp(lcl + cov_hepimp_mod_cl * HEPIMP_MOD + cov_hepimp_sev_cl * HEPIMP_SEV + etalcl)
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
