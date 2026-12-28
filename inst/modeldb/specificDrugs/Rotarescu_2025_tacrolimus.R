Rotarescu_2025_tacrolimus <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption, an",
    "absorption lag time and linear elimination for oral twice-daily",
    "tacrolimus (whole-blood trough concentrations) in Romanian adult kidney",
    "transplant recipients during the first post-transplant year (Rotarescu",
    "2025, Monolix 2019R2). Apparent clearance is lower in CYP3A4*1.001",
    "(rs2740574) carriers (exponential coefficient -0.259) and the",
    "apparent intercompartmental clearance falls exponentially with",
    "haematocrit (coefficient -0.0382 per %). Log-normal IIV on all six",
    "structural parameters and proportional residual error. The model was",
    "fitted with time in days and volumes in units of 1000 L (dose in mg,",
    "concentration in ng/mL), although the paper labels them h and L; see",
    "the vignette for the evidence."
  )
  reference <- paste(
    "Rotarescu CA, Maruntelu I, Rotarescu I, Constantinescu AE,",
    "Constantinescu I (2025).",
    "Analysis of Tacrolimus Clearance in Patients with Kidney Transplants",
    "from Romania.",
    "Biomedicines 13(6):1501.",
    "doi:10.3390/biomedicines13061501."
  )
  vignette <- "Rotarescu_2025_tacrolimus"
  # The estimates were obtained with the data time column in days (the
  # Figure 3 VPC axis is 'time (days)' spanning 0-365) and with dose in mg
  # against concentrations in ng/mL, so volumes and clearances carry
  # mg/(ng/mL) = 1000 L. Only this reading reproduces the paper's own mean
  # trough (Table 1); see the vignette 'Units' section.
  units <- list(time = "day", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "tacrolimus", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    SNP_CYP3A4_RS2740574 = list(
      description = "CYP3A4*1.001 (*1B, rs2740574) carrier indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CYP3A4 *1/*1 non-carrier)",
      notes = paste(
        "Time-fixed germline genotype, TaqMan real-time PCR (Methods 2.2,",
        "'CYP3A4*1.001 (rs2740574)'). 1 = carries at least one *1.001",
        "allele; 0 = *1/*1. Table 2: *1/*1 91 (85.8%), *1/*1.001 15",
        "(14.2%), *1.001/*1.001 0, so the Table 6 coefficient",
        "'beta_Cl_CYP3A4*1/*1.001' was estimated from heterozygotes only and",
        "applying it to a homozygote is an extrapolation. Enters CL as",
        "exp(-0.259 * SNP_CYP3A4_RS2740574), i.e. 0.772-fold, matching the",
        "Results statement 'typical clearance is approximately 23% lower in",
        "patients with the *1/*1.001 genotype'."
      ),
      source_name = "CYP3A4*1/*1.001"
    ),
    HCT = list(
      description = "Haematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Percent scale (Table 1 'Hematocrit (%)' 35.38 +/- 7.32). The",
        "Discussion and Conclusions name it 'pre-transplant hematocrit',",
        "while Methods 2.4 lists hematocrit among the per-patient laboratory",
        "values; supply the baseline value per subject unless a",
        "time-varying use is intended. Enters Q untransformed as",
        "exp(-0.0382 * HCT), the Monolix form for a covariate named",
        "'Hematocrit' with no 't' or 'log' transform prefix on its",
        "coefficient 'beta_Q_Hematocrit'. At the cohort mean (35.38%) this",
        "gives Q = 2.26 * exp(-1.351) = 0.585, close to the base-model Q of",
        "0.72, which supports the uncentred reading."
      ),
      source_name = "Hematocrit"
    )
  )

  covariatesDataExcluded <- list(
    CYP3A5_EXPR = list(
      description = "CYP3A5 expresser (*1 carrier) indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Significant on C0, dose and C0/Dose in the univariate tests",
        "(Tables 3-4) and retained in the stepwise linear regression of C0",
        "(Table 5), but not retained in the population PK model (Table 6).",
        "Genotypes: *1/*1 7, *1/*3 18, *3/*3 81 (Table 2)."
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Retained in the C0 linear regression (Table 5) but not in the population PK model."
    ),
    SEXF = list(
      description = "Sex, female indicator",
      units = "(binary)",
      type = "binary",
      notes = "Tested (Results 3.3); not retained. 39 of 106 female (Table 1)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested (Results 3.3); not retained; no allometric scaling. Table 1 68.05 +/- 14.65 kg."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Tested (Results 3.3); not retained. Table 1 prints '44.4 +/- 0.54' with units g/dL, which reads as g/L."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (Cockcroft-Gault)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Tested (Results 3.3); not retained. Table 1 45.18 +/- 18.78."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Tested (Results 3.3); not retained."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Tested (Results 3.3); not retained."
    ),
    SNP_CYP3A4_RS35599367 = list(
      description = "CYP3A4*22 carrier indicator",
      units = "(binary)",
      type = "binary",
      notes = "Genotyped (Table 2); no significant association with C0, dose or C0/Dose (Table 3)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 106L,
    n_studies = 1L,
    age_range = paste(
      "adults over 18 years; Table 1 gives 18-39 years 29.94 +/- 6.41 and",
      "40-66 years 48.04 +/- 5.98 (53.77% over 40)"
    ),
    weight_range = "Table 1 mean +/- SD 68.05 +/- 14.65 kg",
    sex_female_pct = 36.8,
    race_ethnicity = "Romanian (Eastern European); race not tabulated",
    disease_state = "Adult kidney transplant recipients within the first year after transplantation",
    dose_range = paste(
      "Oral tacrolimus every 12 h; initial 0.15-0.20 mg/kg/day, then",
      "adjusted to trough targets 12-15 ng/mL (days 1-14), 10-12 (15-30),",
      "8-10 (31-60) and 6-8 ng/mL after day 60. Table 1 mean dose",
      "0.127 mg/kg/day."
    ),
    regions = "Romania (Fundeni Clinical Institute, Bucharest), 2022-2024",
    sampling_design = "Steady-state whole-blood trough concentrations (C0) by immunoassay (Abbott Architect)",
    hematocrit = "Table 1 mean +/- SD 35.38 +/- 7.32 %",
    cyp3a4_rs2740574_genotype = c(`*1/*1` = 85.8, `*1/*1.001` = 14.2),
    cyp3a5_genotype = c(`*1/*1` = 6.6, `*1/*3` = 17.0, `*3/*3` = 76.4),
    notes = "Demographics from Table 1; genotype counts from Table 2."
  )

  ini({
    # Final model, Rotarescu 2025 Table 6 (fixed effects) and Table 7 (random
    # effects). The paper labels the units h, 1/h, L/h and L; the values are
    # kept as printed and labelled day, 1/day, kL/day and kL (see units above).
    ltlag <- log(0.541); label("Absorption lag time (day)") # Table 6 final, Tlag = 0.541 (SE 0.0512, RSE 9.46%)
    lka <- log(4.03); label("First-order absorption rate constant (1/day)") # Table 6 final, ka = 4.03 (SE 0.684, RSE 17%)
    lcl <- log(0.759); label("Apparent clearance CL/F, CYP3A4 *1/*1 (kL/day)") # Table 6 final, Cl = 0.759 (SE 0.0559, RSE 7.36%)
    lvc <- log(0.396); label("Apparent central volume V1/F (kL)") # Table 6 final, V1 = 0.396 (SE 0.0452, RSE 11.4%)
    lq <- log(2.26); label("Apparent intercompartmental clearance Q/F at HCT = 0 (kL/day)") # Table 6 final, Q = 2.26 (SE 0.227, RSE 10%)
    lvp <- log(39.1); label("Apparent peripheral volume V2/F (kL)") # Table 6 final, V2 = 39.1 (SE 5.4, RSE 13.8%)

    cov_snp_cyp3a4_rs2740574_cl <- -0.259; label("Log-scale effect of CYP3A4*1.001 carriage on CL (unitless)") # Table 6 final, beta_Cl_CYP3A4*1/*1.001 = -0.259 (SE 0.0307, RSE 11.8%)
    cov_hct_q <- -0.0382; label("Log-scale effect of haematocrit on Q (1/%)") # Table 6 final, beta_Q_Hematocrit = -0.0382 (SE 0.00235, RSE 6.14%)

    # Table 7 reports omega as the SD of the random effect; variance = omega^2.
    etaltlag ~ 0.057121 # Table 7 final, omega_Tlag = 0.239 (0.239^2)
    etalka ~ 0.310249 # Table 7 final, omega_ka = 0.557 (0.557^2)
    etalcl ~ 0.154449 # Table 7 final, omega_Cl = 0.393 (0.393^2)
    etalvc ~ 0.399424 # Table 7 final, omega_V1 = 0.632 (0.632^2)
    etalq ~ 0.1444 # Table 7 final, omega_Q = 0.38 (0.38^2)
    etalvp ~ 1.3456 # Table 7 final, omega_V2 = 1.16 (1.16^2)

    # Table 7 lists a single error parameter 'b', the Monolix proportional
    # error coefficient (y = f + b * f * e).
    propSd <- 0.307; label("Proportional residual error (fraction)") # Table 7 final, b = 0.307 (SE 0.00523, RSE 1.7%)
  })

  model({
    tlag <- exp(ltlag + etaltlag)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl + cov_snp_cyp3a4_rs2740574_cl * SNP_CYP3A4_RS2740574)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq + cov_hct_q * HCT)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # mg / kL = ug/L = ng/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
