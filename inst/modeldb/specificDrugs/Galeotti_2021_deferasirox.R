Galeotti_2021_deferasirox <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption for oral",
    "once-daily deferasirox in children (2-17 years) with post-transplant iron",
    "overload after allogeneic haematopoietic stem cell transplantation",
    "(Galeotti 2021). Lean body mass sets a quadratic bioavailability and an",
    "exponential decline in the absorption rate constant; volume scales with",
    "body weight to the 0.75 power; clearance falls exponentially with the",
    "product of direct-bilirubin, ALT and creatinine ratios to their clinical",
    "thresholds (creatinine threshold by age and sex), with the slope tripled",
    "when any of direct bilirubin, ALT, AST or creatinine is at or above its",
    "threshold.",
    sep = " "
  )
  reference <- paste(
    "Galeotti L, Ceccherini F, Fucile C, Marini V, Di Paolo A, Maximova N,",
    "Mattioli F. Evaluation of Pharmacokinetics and Pharmacodynamics of",
    "Deferasirox in Pediatric Patients. Pharmaceutics. 2021;13(8):1238.",
    "doi:10.3390/pharmaceutics13081238 (PMID 34452199; PMCID PMC8401444).",
    sep = " "
  )
  vignette <- "Galeotti_2021_deferasirox"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    LBM = list(
      description = "Lean body mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives bioavailability F1 = 0.7 - 1.2 * (LBM/60 - 0.5)^2 (Eq. 1) and",
        "ka = theta3 * exp(-LBM/60) (Eq. 4). Cohort median 26.0 kg, IQR",
        "17.0-39.2 kg (Table 1). The paper does not name the body-composition",
        "formula used to compute LBM. F1 peaks at 0.7 at LBM = 30 kg and",
        "becomes negative above about 75.8 kg, outside the studied range."
      ),
      source_name = "LBM"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "V = theta2 * WT^0.75 (Eq. 3), with no reference weight. Cohort median",
        "30.0 kg, IQR 18.6-45.8 kg (Table 1)."
      ),
      source_name = "WT"
    ),
    DBIL = list(
      description = "Direct (conjugated) serum bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The paper uses mg/dL with a threshold Bil_dir,th = 0.2 mg/dL (Eq. 2",
        "text). The model converts the canonical umol/L column back to mg/dL",
        "inline (DBIL / 17.1). Cohort median 0.2 mg/dL (3.42 umol/L), IQR",
        "0.1-0.3 mg/dL (Table 1)."
      ),
      source_name = "Bil_dir (BIL_DIR in Figure 1)"
    ),
    ALT = list(
      description = "Serum alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Ratio to the threshold ALT_th = 45 U/L enters the clearance exponent",
        "and the all-normal condition (Eq. 2). Cohort median 31.0 U/L, IQR",
        "24.0-52.8 U/L (Table 1)."
      ),
      source_name = "ALT"
    ),
    AST = list(
      description = "Serum aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters only the all-normal condition of Eq. 2 (AST/45 < 1), not the",
        "clearance exponent itself. Threshold AST_th = 45 U/L. Cohort median",
        "31.5 U/L, IQR 22.0-42.0 U/L (Table 1)."
      ),
      source_name = "AST"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Ratio to an age- and sex-specific threshold Crea_th (Table 2: males",
        "0.4 mg/dL at <=2 y rising to 1.3 mg/dL at >=16 y; females 0.4 mg/dL",
        "at <=3 y rising to 1.1 mg/dL at >=16 y), computed in model() from AGE",
        "and SEXF. Cohort median 0.5 mg/dL, IQR 0.3-0.9 mg/dL (Table 1)."
      ),
      source_name = "Crea"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only to select the creatinine threshold of Table 2. Table 2",
        "lists integer-year bands; the model reads them as completed years",
        "(e.g. the male '3-4' band covers 3 <= AGE < 5). Cohort median 9.5",
        "years, IQR 5.3-14.0 (Table 1)."
      ),
      source_name = "Age"
    ),
    SEXF = list(
      description = "Biological sex, female indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Selects the male or female creatinine-threshold column of Table 2.",
        "26 males and 13 females (Section 3.1)."
      ),
      source_name = "gender"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "deferasirox", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "deferasirox", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    age_range = "2-17 years",
    age_median = "9.5 years (IQR 5.3-14.0)",
    weight_median = "30.0 kg (IQR 18.6-45.8)",
    lbm_median = "26.0 kg (IQR 17.0-39.2)",
    sex_female_pct = 33.3,
    disease_state = paste(
      "Paediatric allogeneic haematopoietic stem cell transplant recipients",
      "(myeloablative conditioning) with severe systemic iron overload",
      "diagnosed by abdominal MRI, chelated with deferasirox after transplant"
    ),
    dose_range = "Deferasirox 406-1000 mg/day oral once daily (median 500 mg/day)",
    regions = "Italy (IRCCS Burlo Garofolo, Trieste)",
    notes = paste(
      "Retrospective TDM study (NCT04423237). Steady-state trough samples at",
      "routine monthly visits in all patients, plus a dense 24-h profile",
      "(1, 2, 4, 6, 9, 12, 22 h and pre-dose) in 7 patients. HPLC-UV assay,",
      "LLOQ 0.5 mg/L. Demographics in Table 1; NONMEM 7.3 ADVAN2 TRANS2."
    )
  )

  ini({
    lcl <- log(1.39); label("Clearance with all lab ratios at zero (L/h)") # Table 3, theta1 = 1.39 L/h
    lvc <- log(1.40); label("Volume of distribution per kg^0.75 of body weight (L/kg^0.75)") # Table 3, theta2 = 1.40 'L/Kg'; Eq. 3 V = theta2 * WT^0.75
    lka <- log(1.02); label("Absorption rate constant extrapolated to zero lean body mass (1/h)") # Table 3, theta3 = 1.02 1/h; Eq. 4
    cov_dbil_alt_creat_cl <- 0.0916; label("Exponential coefficient of the direct bilirubin x ALT x creatinine threshold-ratio product on clearance (unitless)") # Table 3, theta4 = 9.16 x 10^-2 (printed unit 'L/h', but it multiplies a unitless ratio product inside exp())
    cov_wt_vc <- fixed(0.75); label("Allometric exponent of body weight on volume (unitless)") # Eq. 3, exponent 0.75 printed as a constant with no estimate

    # Table 3 prints omega and sigma (not omega^2). omega1's printed RSE 11.9% matches
    # the SD reading (1/sqrt(2*39) = 11.3%) rather than the variance reading (22.6%),
    # so the omegas are SDs and are squared here.
    etalcl ~ 0.3025 # Table 3, omega1 = 0.55 (SD) -> 0.55^2
    etalvc ~ 0.2304 # Table 3, omega2 = 0.48 (SD) -> 0.48^2
    etalka ~ 0.2304 # Table 3, omega3 = 0.48 (SD) -> 0.48^2

    propSd <- 0.48; label("Proportional residual error (fraction)") # Table 3, sigma1 proportional = 0.48
    addSd <- 1.32; label("Additive residual error (mg/L)") # Table 3, sigma2 additive = 1.32
  })

  model({
    # Lab values on the paper's scale and thresholds (Eq. 2 text): direct bilirubin
    # 0.2 mg/dL, ALT 45 U/L, AST 45 U/L. DBIL is stored in umol/L (1 mg/dL = 17.1 umol/L).
    dbil_mgdl <- DBIL / 17.1
    ratio_dbil <- dbil_mgdl / 0.2
    ratio_alt <- ALT / 45
    ratio_ast <- AST / 45

    # Table 2: creatinine threshold (mg/dL) by completed years of age and sex.
    creat_th_male <- 0.4 + 0.1 * (AGE >= 3) + 0.1 * (AGE >= 5) + 0.1 * (AGE >= 10) +
      0.1 * (AGE >= 12) + 0.1 * (AGE >= 14) + 0.4 * (AGE >= 16)
    creat_th_female <- 0.4 + 0.1 * (AGE >= 4) + 0.1 * (AGE >= 6) + 0.1 * (AGE >= 9) +
      0.4 * (AGE >= 16)
    creat_th <- SEXF * creat_th_female + (1 - SEXF) * creat_th_male
    ratio_creat <- CREAT / creat_th

    # Eq. 2: theta4 applies when all four ratios are below 1, 3 * theta4 otherwise.
    # AST enters only this condition, not the exponent.
    all_normal <- (ratio_dbil < 1) * (ratio_alt < 1) * (ratio_creat < 1) * (ratio_ast < 1)
    slope_mult <- 3 - 2 * all_normal
    lab_product <- ratio_dbil * ratio_alt * ratio_creat

    cl <- exp(lcl + etalcl - slope_mult * cov_dbil_alt_creat_cl * lab_product)
    vc <- exp(lvc + etalvc) * WT^cov_wt_vc
    # Eq. 4: ka = theta3 * exp(-LBM / 60)
    ka <- exp(lka + etalka - LBM / 60)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Eq. 1: F1 = 0.7 - 1.2 * (LBM / 60 - 0.5)^2, no estimated parameter or IIV.
    fdepot <- 0.7 - 1.2 * (LBM / 60 - 0.5)^2
    f(depot) <- fdepot

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
