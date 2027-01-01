Zhao_2022_meropenem <- function() {
  description <- "Two-compartment IV population PK model for meropenem in 64 Chinese critically ill adults with pneumonia (Zhao 2022). Serum uric acid enters CL (power exponent -0.537) and the peripheral volume (power exponent 1.799), and Cockcroft-Gault creatinine clearance enters CL (power exponent 0.636), all centred at 245.24 umol/L and 80.67 mL/min. The paper reports only the typical values; inter-individual variances and the log-additive residual magnitude are not reported and are fixed to zero, so the model simulates typical-value profiles."
  reference <- paste(
    "Zhao YC, Zou Y, Xiao YW, Wang F, Zhang BK, Xiang DX, Yu F, Luo H,",
    "Sandaradura I, Yan M.",
    "Does Prolonged Infusion Time Really Improve the Efficacy of Meropenem",
    "Therapy? A Prospective Study in Critically Ill Patients.",
    "Infect Dis Ther. 2022;11(1):201-216.",
    "doi:10.1007/s40121-021-00551-2.",
    sep = " "
  )
  vignette <- "Zhao_2022_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "meropenem", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    URIC_ACID = list(
      description = "Serum uric acid concentration",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Recorded on the day of serum sampling (Zhao 2022 Methods 'Study",
        "Design and Patients'). Power effects on CL, (URIC_ACID / 245.24)^-0.537,",
        "and on the peripheral volume, (URIC_ACID / 245.24)^1.799 (Zhao 2022",
        "Eqs. 1 and 4). The centring value 245.24 umol/L is not tabulated;",
        "Table 1 gives the cohort median 187.0 (IQR 133.0-345.7) umol/L, so",
        "245.24 is presumably the analysis-dataset mean. The paper's Monte",
        "Carlo simulations used 40, 400 and 800 umol/L (Tables S1-S3)."
      ),
      source_name = "Uric Acid"
    ),
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance (raw, not BSA-normalised)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Endogenous creatinine clearance calculated with the Cockcroft-Gault",
        "formula on the day of serum sampling (Zhao 2022 Methods). Power",
        "effect on CL, (CRCL / 80.67)^0.636 (Eq. 1). The centring value",
        "80.67 mL/min is not tabulated; Table 1 gives the cohort median 75.9",
        "(IQR 40.3-100.1) mL/min. The Monte Carlo simulations used 30, 60",
        "and 120 mL/min (Tables S1-S3). Stored under canonical CRCL with",
        "raw mL/min as the source paper does not BSA-normalise, following",
        "Zou_2026_meropenem.R."
      ),
      source_name = "CG-CLCR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 64L,
    n_studies = 1L,
    n_concentrations = "210 (Results); the Abstract says 209",
    age_mean = "63.5 +/- 14.5 years (Table 1)",
    weight_mean = "62.5 +/- 13.3 kg (Table 1)",
    sex_female_pct = 26.57,
    race_ethnicity = "Chinese (single-centre, The Second Xiangya Hospital of Central South University, Changsha, Hunan, China)",
    disease_state = paste(
      "Adults (> 18 years) admitted to the Department of Respiratory and",
      "Critical Care Medicine with pneumonia (31.25% community-acquired,",
      "65.63% nosocomial, 3.1% other) treated with meropenem for more than",
      "2 days. Mean APACHE II score 17.2 +/- 7.8; mean PaO2/FiO2 162.6.",
      "Gram-negative isolates in 71.86% of patients, 56.3% of them",
      "multidrug-resistant (Tables 1 and 2)."
    ),
    dose_range = "1 g IV every 8 h (0.5 g every 8 h in poor renal function), infused over 0.5, 1 or 2 h; dose adjustment after >= 48 h guided by concentrations",
    regions = "China",
    crcl_range = "median 75.9 (IQR 40.3-100.1) mL/min, Cockcroft-Gault (Table 1)",
    uric_acid_range = "median 187.0 (IQR 133.0-345.7) umol/L (Table 1)",
    albumin_mean = "27.1 +/- 4.4 g/L (Table 1)",
    notes = paste(
      "Prospective study, January-December 2019 (ChiCTR1900020672).",
      "Samples pre-dose and 0.5, 1, 2, 4, 6, 8 and 12 h after infusion, at",
      "least two per patient, mostly troughs. Serum meropenem by automatic",
      "two-dimensional HPLC, LLOQ 0.1 ug/mL. Model fitted in Phoenix NLME",
      "8.1 by FOCE-ELS with a log-additive residual error."
    )
  )

  ini({
    # ===== Structural PK (Zhao 2022 Abstract Results) =====
    # The Abstract lists 'Clearance (CL), volume (V), clearance of peripheral
    # compartment (CL2), and volume of peripheral compartment (V2) were
    # 6.15 l/h, 2.83 l/h, 17.40 l, and 17.48 l, respectively'. The names and
    # the values are in different orders; read by unit, the two clearances
    # are 6.15 and 2.83 L/h and the two volumes 17.40 and 17.48 L. The vignette
    # shows that this reading (CL = 6.15, CL2 = 2.83, V = 17.40, V2 = 17.48)
    # reproduces the paper's PTA tables and the alternative does not.
    lcl <- log(6.15); label("Typical clearance at URIC_ACID = 245.24 umol/L and CRCL = 80.67 mL/min (L/h)") # Abstract Results: CL = 6.15 l/h
    lvc <- log(17.40); label("Typical central volume of distribution (L)") # Abstract Results: V = 17.40 l (third value, the first volume)
    lq <- log(2.83); label("Typical intercompartmental clearance, Phoenix CL2 (L/h)") # Abstract Results: CL2 = 2.83 l/h (second value, the second clearance)
    lvp <- log(17.48); label("Typical peripheral volume at URIC_ACID = 245.24 umol/L (L)") # Abstract Results: V2 = 17.48 l

    # ===== Covariate effects (Zhao 2022 Eqs. 1 and 4) =====
    cov_uric_acid_cl <- -0.537; label("Power exponent of serum uric acid on CL (unitless)") # Eq. 1: (Uric Acid/245.24)^-0.537
    cov_crcl_cl <- 0.636; label("Power exponent of Cockcroft-Gault CRCL on CL (unitless)") # Eq. 1: (CG-CLCR/80.67)^0.636
    cov_uric_acid_vp <- 1.799; label("Power exponent of serum uric acid on the peripheral volume (unitless)") # Eq. 4: (Uric Acid/245.24)^1.799

    # ===== Inter-individual variability (Zhao 2022 Eqs. 1-4) =====
    # Eqs. 1-4 carry exp(eta) on CL, V, CL2 and V2, but no variance is
    # reported anywhere in the paper or its supplement.
    etalcl ~ fixed(0) # Eq. 1 exp(eta CL); variance not reported
    etalvc ~ fixed(0) # Eq. 2 exp(eta V); variance not reported
    etalq ~ fixed(0) # Eq. 3 exp(eta CL2); variance not reported
    etalvp ~ fixed(0) # Eq. 4 exp(eta V2); variance not reported

    # ===== Residual error =====
    # Methods 'Pharmacokinetic Study': 'logarithmic additive residual'; the
    # magnitude is not reported.
    expSd <- fixed(0); label("Log-additive residual error; not reported by the source (unitless)") # Methods: log-additive residual, value not reported
  })

  model({
    # ----- Individual PK parameters (Zhao 2022 Eqs. 1-4) -----
    cl <- exp(lcl + etalcl) * (URIC_ACID / 245.24)^cov_uric_acid_cl * (CRCL / 80.67)^cov_crcl_cl
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp) * (URIC_ACID / 245.24)^cov_uric_acid_vp

    # ----- Micro-constants -----
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ----- ODE system: IV infusion into central, linear elimination -----
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ----- Output: dose mg, volume L -> serum meropenem in mg/L -----
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
