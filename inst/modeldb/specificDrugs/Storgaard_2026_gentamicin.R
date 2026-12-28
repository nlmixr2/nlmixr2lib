Storgaard_2026_gentamicin <- function() {
  description <- "Two-compartment population PK model for a single intravenous dose of gentamicin (5 mg/kg) in 52 older medical patients (aged 65 years or older) with poor appetite and a body mass index of 26 kg/m^2 or less (Storgaard 2026). Clearance (2.31 L/h at the cohort median) scales with measured glomerular filtration rate (99mTc-DTPA plasma clearance, absolute mL/min, power exponent 1.06, reference 55 mL/min); central volume (9.69 L) scales with body weight (power exponent 1.39, reference 63 kg). Log-normal IIV on CL, V1, Q and V2 and a combined proportional and additive residual error."
  reference <- paste(
    "Storgaard IK, Houlind MB, Christensen LWS, Nielsen RL, Andersen AL, Bornaes O,",
    "Juul-Larsen HG, Dang JKH, Jawad BN, Altintas I, Tavenier J, Porrini E, Iversen E,",
    "Damgaard M, Andersen O, Hornum M, Lund TM. Impact of mGFR Versus eGFR on the",
    "Pharmacokinetics of a Renally Excreted Model Drug in Older Medical Patients: A",
    "Proof-of-Concept Trial. Kidney Int Rep. 2026;11(11):107020.",
    "doi:10.1016/j.ekir.2026.107020."
  )
  vignette <- "Storgaard_2026_gentamicin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "gentamicin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "gentamicin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = paste(
        "Measured glomerular filtration rate (mGFR) by 99mTc-DTPA plasma",
        "clearance, in ABSOLUTE mL/min (NOT indexed to 1.73 m^2)."
      ),
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source name mGFR. Methods 'Trial Day': 20 MBq 99mTc-DTPA i.v. with",
        "venous samples at 180-240 min (eGFR > 30) or 180-300 min (eGFR <= 30",
        "mL/min/1.73 m^2). Table 3: mGFR in mL/min gave the largest OFV drop",
        "of all 22 renal-function candidates (-dOFV 115.0) and beat the",
        "BSA-indexed mGFR (-dOFV 81.4); the final model (Table 2) carries the",
        "absolute value. Methods equation (1): (COV / COVref)^theta with COVref",
        "the cohort median; Table 1: median 55 mL/min, IQR 44-71, range",
        "13-109 (n = 51). Supplying the BSA-indexed value (median 59",
        "mL/min/1.73 m^2) in this column mis-predicts clearance whenever BSA",
        "differs from 1.73 m^2 (cohort median 1.69 m^2)."
      ),
      source_name = "mGFR"
    ),
    WT = list(
      description = "Total body weight on the trial day.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on the central volume, centred on the cohort median",
        "63 kg (Table 1: IQR 50-70, range 35-89). Methods equation (1) and",
        "Results 'Final Model'."
      ),
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 52L,
    n_studies = 1L,
    n_observations = 460L,
    age_range = "67-96 years",
    age_median = "79.5 years",
    weight_range = "35-89 kg",
    weight_median = "63 kg",
    sex_female_pct = 56,
    race_ethnicity = NULL,
    disease_state = paste(
      "Older medical patients recruited at an emergency department after an",
      "acute admission (trial day at least 2 weeks later), with poor appetite",
      "(SNAQ score <= 14; median 12) and BMI <= 26 kg/m^2 (median 22.6). 75%",
      "at nutritional risk (NRS-2002 >= 3), 69% with low appendicular muscle",
      "mass; no acute kidney injury and no immunosuppressants on the trial day."
    ),
    dose_range = "Single intravenous dose of 5 mg/kg gentamicin (Hexamycin 40 mg/mL).",
    regions = "Denmark (single centre: Copenhagen University Hospital, Hvidovre)",
    renal_function = paste(
      "Measured GFR (99mTc-DTPA) median 55 mL/min (IQR 44-71, range 13-109);",
      "BSA-indexed median 59 mL/min/1.73 m^2 (range 13-121). Patients with",
      "eGFR <= 15 mL/min/1.73 m^2 for more than 3 months or on dialysis were",
      "excluded."
    ),
    notes = paste(
      "Prospective single-centre proof-of-concept trial (NCT05503147, substudy",
      "II), February 2022 to January 2025. Gentamicin sampled at 10, 15, 30,",
      "180, 240, 330, 345 and 360 min and about 22 h after dosing; 465",
      "samples, 2 outliers removed and 3 below the 0.3 mg/L LLOQ treated as",
      "missing (M1), leaving 460 observations. NONMEM 7.5, FOCE with",
      "interaction; 1000-sample bootstrap (Supplementary Table S5).",
      "Demographics: Table 1."
    )
  )

  ini({
    # Structural parameters: Storgaard 2026 Table 2 'Final model' (identical
    # in Supplementary Table S5). Typical values are at the cohort medians
    # mGFR = 55 mL/min and WT = 63 kg (Methods equation (1): COVref = median).
    lcl <- log(2.31); label("Elimination clearance at mGFR = 55 mL/min (L/h)") # Table 2 final: CL = 2.31 L/h (RSE 2.0%)
    lvc <- log(9.69); label("Central volume of distribution at WT = 63 kg (L)") # Table 2 final: V1 = 9.69 L (RSE 4.8%)
    lq <- log(8.05); label("Intercompartmental clearance (L/h)") # Table 2 final: Q = 8.05 L/h (RSE 16.5%)
    lvp <- log(7.70); label("Peripheral volume of distribution (L)") # Table 2 final: V2 = 7.70 L (RSE 7.6%)

    # Covariate effects (power functions, Methods equation (1))
    cov_crcl_cl <- 1.06; label("Power exponent of absolute mGFR (mL/min, reference 55) on CL (unitless)") # Table 2 final: theta CL-mGFR = 1.06 (RSE 7.9%)
    cov_wt_vc <- 1.39; label("Power exponent of body weight (kg, reference 63) on V1 (unitless)") # Table 2 final: theta V1-WT = 1.39 (RSE 38%)

    # IIV: exponential (Methods equation (1), CL_i = theta x exp(eta_i)).
    # Table 2 reports IIV as CV%; omega^2 = log(1 + CV^2). No covariances
    # are reported, so the block is diagonal.
    etalcl ~ 0.015016 # Table 2 final: IIV CL 12.3% CV -> log(1 + 0.123^2)
    etalvc ~ 0.18291 # Table 2 final: IIV V1 44.8% CV -> log(1 + 0.448^2)
    etalq ~ 0.13822 # Table 2 final: IIV Q 38.5% CV -> log(1 + 0.385^2)
    etalvp ~ 0.05922 # Table 2 final: IIV V2 24.7% CV -> log(1 + 0.247^2)

    # Residual error: combined proportional and additive (Results 'Base
    # Model'). Table 2 prints RUVCV as a fraction and RUVSD in mg/L, i.e.
    # both as standard deviations.
    propSd <- 0.0847; label("Proportional residual error (fraction)") # Table 2 final: RUVCV = 0.0847 (RSE 8.5%)
    addSd <- 0.238; label("Additive residual error (mg/L)") # Table 2 final: RUVSD = 0.238 mg/L (RSE 18.8%)
  })

  model({
    # Methods equation (1) power covariate model, Results 'Final Model'
    cl <- exp(lcl + etalcl) * (CRCL / 55)^cov_crcl_cl
    vc <- exp(lvc + etalvc) * (WT / 63)^cov_wt_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Intravenous dose into the central compartment (Supplementary Figure S2)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
