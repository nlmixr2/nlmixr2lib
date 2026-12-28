Amann_2022_tigecycline_egfr_bilirubin <- function() {
  description <- paste(
    "Two-compartment population pharmacokinetic model for intravenous tigecycline",
    "in critically ill surgical ICU adults with acute or chronic liver impairment",
    "(Amann 2022, Model C; Supplementary Table S3, statistically best-fitting",
    "raw-covariate model). Clearance depends linearly on CKD-EPI eGFR centered at",
    "68.8 mL/min/1.73 m^2 and as a power function of total bilirubin normalized",
    "to 2.64 mg/dL (exponent -0.212), central volume scales linearly with body",
    "weight centered at 80 kg, and residual variability is proportional."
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
    CRCL = list(
      description = "CKD-EPI estimated glomerular filtration rate (eGFR)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Estimated glomerular filtration rate calculated by the CKD-EPI formula",
        "(Amann 2022 Section 4.1). Linear covariate effect on clearance centered at",
        "the cohort median of 68.8: (1 + 0.00492 * (CRCL - 68.8)) (Table S3,",
        "Eq. 5). Cohort median 68.8, range 17.2-149.8 (Table 1; Figure 2 labels",
        "the cutoff as eGFR < 30 mL/min)."
      ),
      source_name = "eGFR"
    ),
    TBILI = list(
      description = "Total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate effect on clearance normalized to the cohort median of",
        "2.64 mg/dL: (bilirubin_tot / 2.64)^(-0.212) (Amann 2022 Table S3, Eq. 5).",
        "UNITS: the paper reports total bilirubin in US-convention mg/dL (Table 1",
        "median 2.64 mg/dL, range 0.190-18.6 mg/dL); this column carries the",
        "register's canonical SI umol/L, so model() converts inline via",
        "tbili_mgdL <- TBILI / 17.1 (1 mg/dL = 17.1 umol/L, reference 45.1 umol/L).",
        "SIGN: Table S3 prints 2.12e-1 with reversed CI95% 3.09e-1 to 1.13e-1;",
        "the negative sign (-0.212) is encoded per Results ('higher bilirubintot",
        "values corresponded to a lower CL'), Discussion, the same lost-minus CI",
        "pattern as Table S2 MELD, and the bilirubin >= 10 mg/dL dose-reduction",
        "simulations (Figures 2-3)."
      ),
      source_name = "bilirubintot"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear covariate effect on central volume centered at the cohort median",
        "of 80 kg: Vc = TVVc * (1 + 0.0245 * (WT - 80)) (Amann 2022 Table S3,",
        "Eq. 6). Cohort median 80.0 kg, range 44.5-119 kg (Table 1). Note that the",
        "unclamped linear term becomes non-positive below WT <= 39.2 kg, outside",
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
      notes = "Tested on Vc in forward inclusion (linear dOFV -7.08, p = 0.008; Table 2) but not retained after backward elimination in Model C. Cohort median 62 years, range 34-85 (Table 1)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Tested on Vc in forward inclusion (categorical dOFV -3.9, p = 0.048; Table 2) but not retained after backward elimination in Model C."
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
      notes = "Composite CL covariate excluded from raw-covariate Model C by design; implemented in sibling Model A (Amann_2022_tigecycline_childpugh)."
    ),
    HEPIMP_SEV = list(
      description = "Child-Pugh class C indicator",
      units = "(binary)",
      type = "binary",
      notes = "Composite CL covariate excluded from raw-covariate Model C by design; implemented in sibling Model A (Amann_2022_tigecycline_childpugh)."
    ),
    SCORE_MELD = list(
      description = "Model for End-Stage Liver Disease (MELD) score",
      units = "(score)",
      type = "continuous",
      notes = "Composite CL covariate excluded from raw-covariate Model C by design; implemented in sibling Model B (Amann_2022_tigecycline_meld)."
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
      "reported in Supplementary Tables S1-S3 (this file is Model C, Table S3)."
    )
  )

  ini({
    # Structural parameters -- Amann 2022 Supplementary Table S3 (Model C, Eq. 5-6)
    lcl <- log(7.52); label("Typical clearance at eGFR 68.8 mL/min/1.73 m^2 and total bilirubin 2.64 mg/dL (L/h)") # Table S3: CL = 7.52 L/h (95% CI 6.68-8.46, RSE 6.03%); Eq. 5
    lvc <- log(63.4); label("Typical central volume of distribution at 80 kg (L)") # Table S3: Vc = 63.4 L (95% CI 49.8-83.0, RSE 13.4%); Eq. 6
    lq <- log(48.0); label("Intercompartmental clearance (L/h)") # Table S3: Q = 48.0 L/h (95% CI 43.0-54.7, RSE 6.25%)
    lvp <- log(120); label("Peripheral volume of distribution (L)") # Table S3: Vp = 120 L (95% CI 102-144, RSE 8.84%)

    # Covariate effects -- Amann 2022 Supplementary Table S3 (Eq. 5-6)
    cov_crcl_cl <- 0.00492; label("Linear CKD-EPI eGFR slope on clearance centered at 68.8 mL/min/1.73 m^2 (1/(mL/min))") # Table S3: theta_CL-eGFR = 4.92e-3 (95% CI 2.48e-3 to 7.83e-3, RSE 27.8%); Eq. 5
    cov_tbili_cl <- -0.212; label("Power exponent of total bilirubin normalized to 2.64 mg/dL on clearance (unitless)") # Table S3: theta_CL-bilirubin printed 2.12e-1 (95% CI 3.09e-1 to 1.13e-1, RSE 23.7%); minus sign restored per Results text, Discussion, reversed CI ordering, and dose-reduction simulations; Eq. 5
    cov_wt_vc <- 0.0245; label("Linear body-weight slope on central volume centered at 80 kg (1/kg)") # Table S3: theta_Vc-WT = 2.45e-2 (95% CI 2.0e-2 to 2.8e-2, RSE 8.43%); Eq. 6

    # Inter-individual variability -- Amann 2022 Supplementary Table S3; log-normal omega^2 = log(1 + CV^2)
    etalcl ~ log(1 + 0.383^2) # Table S3: 'IIVCL [%]' = 38.3 (95% CI 31.4-45.8, RSE 19.4%); omega^2 = log(1 + CV^2)
    etalvc ~ log(1 + 0.724^2) # Table S3: 'IIV(Vc) [%]' = 72.4 (95% CI 54.0-90.7, RSE 25.8%); omega^2 = log(1 + CV^2)
    etalvp ~ log(1 + 0.299^2) # Table S3: 'IIVVp [%]' = 29.9 (95% CI 20.7-37.1, RSE 27.0%); omega^2 = log(1 + CV^2)

    # Residual error -- Amann 2022 Supplementary Table S3
    propSd <- 0.124; label("Proportional residual error (fraction)") # Table S3: RUV = 12.4 % (95% CI 11.3-13.8, RSE 5.21%)
  })

  model({
    # Unit conversion: canonical TBILI (umol/L) -> paper's mg/dL (1 mg/dL = 17.1 umol/L)
    tbili_mgdL <- TBILI / 17.1

    # Individual parameters (Amann 2022 Table S3, Eq. 5-6)
    cl <- exp(lcl + etalcl) *
      (1 + cov_crcl_cl * (CRCL - 68.8)) *
      (tbili_mgdL / 2.64)^cov_tbili_cl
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
