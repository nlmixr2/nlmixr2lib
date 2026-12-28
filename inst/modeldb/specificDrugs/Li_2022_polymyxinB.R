Li_2022_polymyxinB <- function() {
  description <- "Two-compartment intravenous population PK model for polymyxin B in adult ICU patients with multidrug-resistant Gram-negative infections (Li 2022). Linear elimination from the central compartment, no covariates retained (age, sex, weight, height, liver tests, serum creatinine and creatinine clearance were screened). Exponential IIV on CL, V, Q and V2 without correlation; proportional residual error. Fit in Phoenix NLME (FOCE-ELS) as the simulation engine for a limited-sampling-strategy evaluation."
  reference <- paste(
    "Li X, Zhang B, Cheng Y, Chen M, Lin H, Huang B, Que W, Liu M, Zhou L,",
    "Weng Q, Zhang H, Qiu H.",
    "Evaluation and validation of the limited sampling strategy of polymyxin B",
    "in patients with multidrug-resistant Gram-negative infection.",
    "Pharmaceutics. 2022;14(11):2323.",
    "doi:10.3390/pharmaceutics14112323. PMCID PMC9698835.",
    sep = " "
  )
  vignette <- "Li_2022_polymyxinB"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Li 2022 Methods 2.3: polymyxin B1 and B2 were measured in plasma by
  # LC-MS/MS and summed to the total polymyxin B concentration (ug/mL = mg/L).
  compartmentData <- list(
    central = list(analyte = "polymyxinB", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "polymyxinB", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      notes = "Screened (Li 2022 Methods 2.7.1, stepwise forward p < 0.05 / backward p < 0.01) and not retained; Results 3.4.1: 'age, sex, TBW, HT, TBIL, TP, ALT, AST, GGT, Scr, and CrCl did not exhibit a systematic relationship with PK'. Table 1: 58.86 +/- 17.01 years."
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened and not retained (Results 3.4.1). Table 1: 9 of 30 (30%) female."
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened as TBW and not retained (Results 3.4.1). Table 1: 58.73 +/- 10.93 kg."
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      notes = "Screened and not retained (Results 3.4.1). Table 1: 166.17 +/- 6.79 cm."
    ),
    TBILI = list(
      description = "Total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened as TBIL and not retained (Results 3.4.1). Table 1: 47.06 +/- 48.30 umol/L."
    ),
    TPRO = list(
      description = "Total serum protein",
      units = "g/L",
      type = "continuous",
      notes = "Screened as TP and not retained (Results 3.4.1). Table 1: 56.94 +/- 9.15 g/L."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened and not retained (Results 3.4.1). Table 1: 35.28 +/- 33.47 U/L."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened and not retained (Results 3.4.1). Table 1: 45.17 +/- 29.00 U/L."
    ),
    GGT = list(
      description = "Gamma-glutamyl transpeptidase",
      units = "U/L",
      type = "continuous",
      notes = "Screened and not retained (Results 3.4.1). Table 1: 74.55 +/- 85.18 U/L."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened as Scr and not retained (Results 3.4.1). Table 1: 123.21 +/- 83.10 umol/L."
    ),
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      notes = "Screened and not retained (Results 3.4.1). Table 1 footnote: Cockcroft-Gault; 66.37 +/- 45.84 mL/min."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "adults >= 18 years; 58.86 +/- 17.01 years (mean +/- SD)",
    weight_range = "58.73 +/- 10.93 kg (mean +/- SD, total body weight)",
    sex_female_pct = 30,
    race_ethnicity = "Chinese Han (single-centre cohort; Discussion limitations)",
    disease_state = "Adult ICU patients receiving intravenous polymyxin B for multidrug-resistant Gram-negative bacterial infections (severe pneumonia and other infections, including lung transplant recipients); patients on continuous renal replacement therapy or ECMO for the whole sampling period were included, patients starting or stopping renal replacement therapy during sampling were excluded.",
    dose_range = "Polymyxin B sulfate IV every 12 h as a ~1 h infusion (+/- 5 min); loading dose 100-150 mg in clinical practice; maintenance 40 mg q12h (n = 1), 50 mg q12h (n = 18) or 75 mg q12h (n = 11).",
    regions = "China (Fujian Medical University Union Hospital, Fuzhou)",
    renal_function = "Cockcroft-Gault CrCL 66.37 +/- 45.84 mL/min; serum creatinine 123.21 +/- 83.10 umol/L.",
    n_observations = "180 plasma samples (6 per patient) at steady state (after >= 4 doses): pre-dose (C0) and 1 (end of infusion), 2, 4, 8 and 12 h after the start of infusion.",
    notes = "Single-centre study, October 2021 - July 2022. Baseline demographics in Li 2022 Table 1. Total polymyxin B (B1 + B2) by LC-MS/MS. Estimation in Phoenix NLME (reported as version 7.5) with FOCE-ELS; final estimates and 1000-sample bootstrap in Supplementary Table S5."
  )

  ini({
    # Structural parameters -- Li 2022 Supplementary Table S5 (final model).
    lcl <- log(2.29); label("Clearance CL (L/h)") # Table S5: tvCL = 2.29 L/h (SE 0.22, %CV 9.66; bootstrap 2.27, 95% CI 1.89-2.54)
    lvc <- log(15.6); label("Central volume of distribution V (L)") # Table S5: tvV = 15.6 L (SE 3.6, %CV 23.10; bootstrap 15.78, 95% CI 9.64-18.02)
    lq <- log(6.81); label("Inter-compartmental clearance Cl2 (L/h)") # Table S5: tvCL2 = 6.81 L/h (SE 1.59, %CV 23.39; bootstrap 6.64, 95% CI 5.57-7.59)
    lvp <- log(11.8); label("Peripheral volume of distribution V2 (L)") # Table S5: tvV2 = 11.8 L (SE 2.82, %CV 23.89; bootstrap 11.26, 95% CI 9.01-22.59)

    # Inter-individual variability, exponential (Methods 2.7.1); no correlation
    # between random effects (Results 3.4.1). Table S5 labels the column
    # 'omega2', i.e. variances.
    etalcl ~ 0.07 # Table S5: omega2 CL = 0.07 (shrinkage 39.91%)
    etalvc ~ 0.14 # Table S5: omega2 V = 0.14 (shrinkage 5.68%)
    etalq ~ 0.29 # Table S5: omega2 CL2 = 0.29 (shrinkage 41.12%)
    etalvp ~ 0.11 # Table S5: omega2 V2 = 0.11 (shrinkage 3.30%)

    # Residual variability -- proportional (Results 3.4.1). Phoenix NLME reports
    # the residual epsilon on the SD scale.
    propSd <- 0.28; label("Proportional residual error (fraction)") # Table S5: proportional error = 0.28 (SE 0.05; bootstrap 0.28, 95% CI 0.20-0.33)
  })
  model({
    # Individual parameters -- exponential IIV on every structural parameter.
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment disposition; polymyxin B is infused directly into the
    # central compartment (Results 3.4.1: two-compartment base model selected
    # by AIC/BIC over one compartment).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
