Zahr_2022_cefiderocol <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous cefiderocol in",
    "critically ill adults with ventilator-associated pneumonia (Zahr 2022;",
    "n = 55, 205 total plasma concentrations). The disposition parameters",
    "describe the UNBOUND drug (CLU, V1U, QU, V2U), and the observed total",
    "plasma concentration is the unbound concentration times",
    "(1 + KBIND * ALB), a non-saturable albumin binding with KBIND fixed to",
    "0.036 L/g. Unbound clearance scales as a power of CKD-EPI eGFR",
    "normalised to 100 mL/min/1.73 m^2. Exponential IIV on CLU and QU and an",
    "exponential (log-additive) residual error."
  )
  reference <- paste(
    "Zahr N, Urien S, Llopis B, Noe G, Tissot N, Bihan K, Junot H, Marin C,",
    "Mansour B, Luyt C-E, Bleibtreu A, Funck-Brentano C.",
    "Total and Unbound Pharmacokinetics of Cefiderocol in",
    "Critically Ill Patients. Pharmaceutics. 2022;14(12):2786.",
    "doi:10.3390/pharmaceutics14122786"
  )
  vignette <- "Zahr_2022_cefiderocol"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    CRCL = list(
      description = paste(
        "Glomerular filtration rate estimated with the CKD-EPI (Chronic Kidney",
        "Disease Epidemiology Collaboration) creatinine equation, BSA-indexed"
      ),
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on unbound clearance, CLU = 7.38 * (CKD/100)^0.426",
        "(Results; Table 3 footnote). Table 1: mean 79.6, median 70, range",
        "6-170 mL/min/1.73 m^2. Recorded at the time of each cefiderocol",
        "sample. The paper calls the column 'CKD'."
      ),
      source_name = "CKD"
    ),
    ALB = list(
      description = "Serum (plasma) albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sets the linear albumin binding of cefiderocol: total concentration",
        "CT = CU * (1 + KBIND * ALB), fU = 1 / (1 + KBIND * ALB), KBIND fixed",
        "0.036 L/g (Methods 2.2; Table 3 and footnote). Table 1: mean 22.6,",
        "median 22, range 11.5-37.9 g/L. The Table 3 footnote prints the",
        "albumin unit as 'L/g', a typo for g/L (KBIND is in L/g, so ALB must",
        "be in g/L for KBIND * ALB to be dimensionless; 0.036 * 40.5 g/L gives",
        "the stated 41% free fraction)."
      ),
      source_name = "ALB"
    )
  )

  covariatesDataExcluded <- list(
    FFM = list(
      description = "Fat-free mass (Janmahasatian equation)",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Allometric (FFM/54)^0.75 on clearances and ^1 on volumes was",
        "significant alone (Table 2 model 3) but did not improve the final",
        "CKD + albumin-binding model (Table 2 model 5: CLU = 7.33 *",
        "(FFM/54)^0.75 * (CKD/100)^0.416, cBIC 1686 vs 1682) and was not",
        "retained. Table 1: mean 55.6, median 53.6, range 23.6-79 kg."
      )
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Allometric scaling on total body weight was tested and not retained",
        "(Table 2 model 4, cBIC 1689). Table 1: mean 79.9, median 76, range",
        "29-120 kg."
      )
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      notes = "Tested (Methods 2.2); not retained. 18 of 55 patients were female."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested (Methods 2.2); not retained. Table 1: mean 55.5, median 60, range 14-80 years."
    )
  )

  compartmentData <- list(
    central = list(analyte = "cefiderocol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cefiderocol", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 55L,
    n_studies = 1L,
    n_observations = "205 total plasma cefiderocol concentrations, none below the limit of quantification",
    age_range = "14-80 years (mean 55.5, median 60)",
    weight_range = "29-120 kg (mean 79.9, median 76)",
    sex_female_pct = 32.7,
    race_ethnicity = "Not reported (single French centre)",
    disease_state = paste(
      "Critically ill ICU patients treated with cefiderocol (with other",
      "antibiotics) for ventilator-associated pneumonia due to",
      "carbapenem-resistant Gram-negative bacteria: Pseudomonas aeruginosa",
      "(52), Stenotrophomonas maltophilia (2), Acinetobacter baumannii (1).",
      "All had ICU-induced malnutrition (albumin median 22 g/L)."
    ),
    dose_range = "750-2000 mg intravenous infusions every 6, 8 or 12 h",
    renal_function = paste(
      "CKD-EPI eGFR 6-170 mL/min/1.73 m^2 (mean 79.6, median 70); severe",
      "renal impairment (< 30) in 10 patients and augmented function (> 120)",
      "in 16 patients"
    ),
    albumin = "11.5-37.9 g/L (mean 22.6, median 22)",
    regions = "France (Pitie-Salpetriere hospital ICUs, Paris)",
    assay = "Total plasma concentration by UPLC-MS/MS (Llopis et al.); unbound concentration was not measured",
    notes = paste(
      "Retrospective steady-state sampling: one trough before an infusion",
      "and others during and after it, on one or more occasions per patient.",
      "Fitted in Monolix 2020R1 (SAEM). Demographics from Table 1."
    )
  )

  ini({
    # Disposition parameters of the UNBOUND drug: Table 3 'Cefiderocol
    # population parameters estimates for the unbound drug pharmacokinetics'.
    lvc <- log(17); label("Central volume of distribution of unbound drug V1U (L)") # Table 3 V1U = 17 L (RSE 22%)
    lcl <- log(7.38); label("Unbound clearance CLU at CKD-EPI eGFR 100 mL/min/1.73 m^2 (L/h)") # Table 3 CLU per CKD = 100 = 7.38 L/h (RSE 6.8%); Results equation CLU = 7.38 * (CKD/100)^0.426
    lq <- log(34); label("Intercompartmental clearance of unbound drug QU (L/h)") # Table 3 QU = 34 L/h (RSE 39%)
    lvp <- log(46); label("Peripheral volume of distribution of unbound drug V2U (L)") # Table 3 V2U = 46 L (RSE 12%)
    cov_crcl_cl <- 0.426; label("Power exponent of CKD-EPI eGFR/100 on unbound clearance (unitless)") # Table 3 'CKD effect on CLU' = 0.426 (RSE 8.8%)
    cov_alb_kns <- fixed(0.036); label("Linear albumin binding constant KBIND (L/g)") # Table 3 KBIND FIXED = 0.036 L/g; Results: 41% free at 40.5 g/L albumin

    # IIV: exponential (log-normal); Table 3 reports omega as the SD, so the
    # variance is omega^2.
    etalcl ~ 0.218089 # Table 3 omega CLu = 0.467 (RSE 10.4%); 0.467^2
    etalq ~ 0.498436 # Table 3 omega Qu = 0.706 (RSE 44%); 0.706^2

    # Residual error: exponential, Table 3 'log-additive residual variability'.
    expSd <- 0.183; label("Exponential (log-additive) residual error SD on total concentration (unitless)") # Table 3 log-additive residual variability = 0.183 (RSE 6%)
  })
  model({
    # Unbound-drug disposition (Methods 2.2 ODEs; Table 3 footnote)
    cl <- exp(lcl + etalcl) * (CRCL / 100)^cov_crcl_cl
    vc <- exp(lvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Non-saturable albumin binding: CB = CU * KBIND * ALB, CT = CU + CB,
    # fU = 1 / (1 + KBIND * ALB) (Methods 2.2; Table 3 footnote)
    kns <- cov_alb_kns * ALB
    fu <- 1 / (1 + kns)

    Cc_unbound <- central / vc
    Cc <- Cc_unbound * (1 + kns)
    Cc ~ lnorm(expSd)
  })
}
