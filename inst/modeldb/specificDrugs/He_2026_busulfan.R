He_2026_busulfan <- function() {
  description <- paste(
    "One-compartment IV population PK model with first-order elimination for",
    "intravenous busulfan in Chinese children (<13 years) undergoing",
    "hematopoietic stem cell transplantation (HSCT). Clearance scales as a",
    "power function of body weight (exponent 0.671, referenced to 23 kg) and",
    "aspartate aminotransferase (exponent -0.442, referenced to 22.2 U/L),",
    "with exponential inter-individual variability on CL and V and a",
    "proportional residual error model (He 2026)."
  )
  reference <- paste(
    "He S, Han Y, Ding G, Li X, Zhang X, Dong Z, Wang H, Shi H, Li Y.",
    "Towards Precision Dosing: A Population Pharmacokinetic Model to Optimize",
    "Busulfan Exposure in Chinese Children Undergoing HSCT. Drug Des Devel",
    "Ther. 2026;20:648167. doi:10.2147/DDDT.S648167.",
    sep = " "
  )
  vignette <- "He_2026_busulfan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Verified against Methods ('Sample Collection' and 'Study Design and
  # Population'): busulfan is administered as a 2-hour constant-rate IV
  # infusion every 6 hours into the central compartment, and concentrations
  # were measured in plasma (not whole blood) by pre-column derivatization
  # HPLC (standard curve 0.05-10 ug/mL; 1 ug/mL = 1 mg/L).
  compartmentData <- list(
    central = list(
      analyte = "busulfan",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL referenced to the training-cohort median of",
        "23 kg (Table 1; Equation 4; exponent 0.671, Table 3). Also screened",
        "on V in forward selection (delta OFV 4.576, Table 2) but not",
        "retained in the final model. Training cohort median 23 kg (IQR",
        "17.00-35.75 kg); external validation cohort median 18.9 kg (IQR",
        "13.93-23.93 kg); no patients <9 kg were included (Discussion)."
      ),
      source_name = "WT"
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL referenced to the training-cohort median of",
        "22.2 U/L (Table 1; Equation 4; exponent -0.442). Higher AST is",
        "associated with lower busulfan clearance and higher AUC. Table 3",
        "reports the parameter magnitude (0.442, RSE 43.0%, bootstrap 5th-95th",
        "0.134-0.841), whereas Equation 4 explicitly writes (AST/22.2)^(-0.442).",
        "Training cohort median 22.2 U/L (IQR 16.9-29.9 U/L); external",
        "validation cohort median 19.7 U/L (IQR 15.33-25.50 U/L)."
      ),
      source_name = "AST"
    )
  )

  # Covariates screened during stepwise covariate modeling (Methods and Table 2)
  # but not retained in the final model (WT was also screened on V and is
  # documented in covariateData above because it enters model() on CL).
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened on CL (first forward step delta OFV -0.62; second forward",
        "step after WT delta OFV 5.562) and on V (delta OFV 2.876) in Table 2;",
        "not retained in the final model."
      )
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened on V (delta OFV 0.031, Table 2); not retained."
    ),
    SCR = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened on CL as 'CR' (delta OFV -0.055, Table 2); not retained."
    ),
    CYSC = list(
      description = "Cystatin C",
      units = "mg/L",
      type = "continuous",
      notes = "Screened on CL as 'CYSC' (delta OFV 0.604, Table 2); not retained."
    ),
    EGFR = list(
      description = "Estimated glomerular filtration rate",
      units = "mL/min/1.73m^2",
      type = "continuous",
      notes = "Screened on CL as 'EGFR' (delta OFV 2.248, Table 2); not retained."
    ),
    TBIL = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened on CL as 'TBIL' (delta OFV -0.929, Table 2); not retained."
    ),
    HCT = list(
      description = "Hematocrit",
      units = "fraction",
      type = "continuous",
      notes = "Screened on CL as 'HCT' (delta OFV -0.411, Table 2); not retained."
    ),
    HGB = list(
      description = "Hemoglobin",
      units = "g/L",
      type = "continuous",
      notes = "Screened on CL as 'HGB' (delta OFV -0.255, Table 2); not retained."
    ),
    RBC = list(
      description = "Red blood cell count",
      units = "10^12/L",
      type = "continuous",
      notes = "Screened on CL as 'RBC' (delta OFV -0.264, Table 2); not retained."
    ),
    DISEASE = list(
      description = "Underlying disease type (malignant vs non-malignant)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened on CL as 'DISEASE' (first forward step delta OFV 5.857;",
        "second forward step after WT delta OFV 8.752, Table 2); no longer",
        "significant after AST inclusion and not retained (Discussion)."
      )
    ),
    CONMED_FLUDARABINE = list(
      description = "Concomitant fludarabine",
      units = "(binary)",
      type = "binary",
      notes = "Screened on CL as 'FLU' (delta OFV 0.433, Table 2); not retained."
    ),
    CONMED_ITRACONAZOLE = list(
      description = "Concomitant itraconazole",
      units = "(binary)",
      type = "binary",
      notes = "Screened on CL as 'ITZ' (delta OFV 0.662, Table 2); not retained."
    ),
    CONMED_CLONAZEPAM = list(
      description = "Concomitant clonazepam",
      units = "(binary)",
      type = "binary",
      notes = "Screened on CL as 'CLZ' (delta OFV 0.59, Table 2); not retained."
    ),
    CONMED_POSACONAZOLE = list(
      description = "Concomitant posaconazole",
      units = "(binary)",
      type = "binary",
      notes = "Screened on CL as 'POS' (delta OFV 0.293, Table 2); not retained."
    ),
    CONMED_PHENYTOIN = list(
      description = "Concomitant phenytoin",
      units = "(binary)",
      type = "binary",
      notes = "Screened on CL as 'PHT' (delta OFV 0.721, Table 2); not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 61L,
    n_subjects_validation = 16L,
    n_studies = 1L,
    n_observations = 229L,
    age_range = "<13 years (training IQR 3.81-10.05 years; validation IQR 2.94-5.50 years)",
    age_median = "6.615 years (training); 4.08 years (validation)",
    weight_range = ">=9 kg (training IQR 17.00-35.75 kg; validation IQR 13.93-23.93 kg)",
    weight_median = "23 kg (training); 18.9 kg (validation)",
    sex_female_pct = 37.7,
    race_ethnicity = c(Chinese = 100),
    disease_state = paste(
      "Chinese pediatric patients (<13 years) undergoing HSCT with preoperative",
      "myeloablative busulfan conditioning. Training set (n=61): 29 (47.54%)",
      "malignant diseases (MDS, acute mixed-cell leukemia, ALL, AML,",
      "hemophagocytic syndrome, JMML) and 32 (52.46%) non-malignant diseases",
      "(pure red cell aplastic anemia, galactosemia, CAEBV, CD40LG",
      "immunodeficiency, adrenoleukodystrophy, Wiskott-Aldrich syndrome,",
      "aplastic anemia). Validation set (n=16): 10 (62.5%) malignant,",
      "6 (37.5%) non-malignant (Table 1)."
    ),
    dose_range = paste(
      "Intravenous busulfan infused over 2 h every 6 h for 3-4 consecutive",
      "days starting 7 days before HSCT, with EMA weight-stratified initial",
      "dosing; Monte Carlo simulations evaluated 0.5-1.3 mg/kg q6h (0.1 mg/kg",
      "increments) targeting AUC6h 900-1500 umol*min/L (Methods)."
    ),
    regions = paste(
      "China (single center: First Affiliated Hospital of Shandong First",
      "Medical University / Shandong Provincial Qianfoshan Hospital, Jinan,",
      "Shandong)"
    ),
    notes = paste(
      "Retrospective single-center TDM study (March 2018 - May 2025; 77",
      "patients total: 61 training, 16 external validation; Table 1). 229",
      "total plasma busulfan concentrations (80.57-3437.7 ng/mL; 44 samples",
      "from the 16 validation patients). Sampling at 1-2 h, 3-4 h, and 5-6 h",
      "after infusion; pre-column derivatization HPLC assay (LLOQ 0.05 ug/mL,",
      "range 0.05-10 ug/mL). NONMEM 7.4 FOCE. External validation: MPE 2.95%,",
      "MAPE 14.38%, F20 72.73%, F30 90.91%. Training cohort sex: 38 male",
      "(62.3%), 23 female (37.7%); validation cohort: 6 male (37.5%), 10",
      "female (62.5%). Training AST median 22.2 U/L (IQR 16.9-29.9 U/L);",
      "validation AST median 19.7 U/L (IQR 15.33-25.50 U/L)."
    )
  )

  ini({
    # ---- Structural parameters --------------------------------------------
    # Table 3 final model estimates and Equations 4-5, referenced to training
    # cohort medians WT = 23 kg and AST = 22.2 U/L (Table 1).
    lcl <- log(4.300); label("Typical busulfan clearance at WT 23 kg and AST 22.2 U/L (L/h)") # Table 3 final model 'CL(L/h)' = 4.300 (RSE 6.2%, shrinkage 7.8%, bootstrap median 4.210, 5th-95th 3.810-4.675); Eq. 4
    lvc <- log(20.400); label("Typical busulfan volume of distribution (L)") # Table 3 final model 'V(L)' = 20.400 (RSE 16.0%, shrinkage 36.7%, bootstrap median 20.600, 5th-95th 15.400-28.700); Eq. 5

    # ---- Covariate effects on clearance -----------------------------------
    # Equation 4: CL = 4.3 * (WT/23)^0.671 * (AST/22.2)^(-0.442) * exp(eta_CL).
    # Table 3 reports the magnitude 0.442 for AST on CL (RSE 43.0%), while Eq. 4
    # specifies the negative exponent -0.442 (higher AST decreases CL).
    cov_wt_cl <- 0.671; label("Power exponent of body weight on CL (unitless)") # Table 3 final model 'Weight on CL' = 0.671 (RSE 18.0%, bootstrap median 0.658, 5th-95th 0.468-0.874); Eq. 4
    cov_ast_cl <- -0.442; label("Power exponent of aspartate aminotransferase on CL (unitless)") # Eq. 4 exponent -0.442; Table 3 final model 'AST on CL' magnitude = 0.442 (RSE 43.0%, bootstrap median 0.446, 5th-95th 0.134-0.841)

    # ---- Inter-individual variability -------------------------------------
    # Equations 4 and 5 print the NONMEM omega^2 variance estimates directly
    # inside the exponential terms (e^0.141 on CL, e^0.190 on V), and Table 3
    # reports CV% computed via the linear approximation sqrt(omega^2)*100%:
    #   sqrt(0.141) = 37.55% (Table 3 'IIV-CL (%)' = 37.600, RSE 19.5%)
    #   sqrt(0.190) = 43.59% (Table 3 'IIV-V (%)'  = 43.600, RSE 47.6%)
    etalcl ~ 0.141 # Eq. 4 prints omega^2 = 0.141; Table 3 'IIV-CL (%)' = 37.600 (RSE 19.5%, bootstrap median 34.800, 5th-95th 24.240-46.065)
    etalvc ~ 0.190 # Eq. 5 prints omega^2 = 0.190; Table 3 'IIV-V (%)' = 43.600 (RSE 47.6%, bootstrap median 0.700, 5th-95th 0.300-70.765)

    # ---- Residual variability ---------------------------------------------
    # Proportional residual error model (Results 'Selection of Foundation Model').
    propSd <- 0.287; label("Proportional residual error (fraction)") # Table 3 final model 'RSV-CV (%)' = 28.700 (RSE 14.2%, bootstrap median 30.200, 5th-95th 22.600-35.200)
  })

  model({
    # 1. Individual PK parameters (Equations 4 and 5)
    cl <- exp(lcl + etalcl) * (WT / 23)^cov_wt_cl * (AST / 22.2)^cov_ast_cl
    vc <- exp(lvc + etalvc)

    # 2. Micro-constant
    kel <- cl / vc

    # 3. ODE system (one-compartment IV infusion into central)
    d/dt(central) <- -kel * central

    # 4. Observation and proportional residual error (mg / L = mg/L = ug/mL)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
