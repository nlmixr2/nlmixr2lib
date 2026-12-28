Sulaiman_2025_meropenem <- function() {
  description <- "Two-compartment intravenous population PK model for meropenem in 37 critically ill Malaysian adults without significant renal impairment (Sulaiman 2025), sampled on day 1 (occasion 1) and day 3 (occasion 2) of therapy. Clearance scales with CKD-EPI eGFR as a power function referenced to 97 mL/min/1.73 m^2 (exponent 0.58) and is multiplied by exp(0.51) in patients who had surgery within the 24 h before the first PK sampling. Between-subject variability on CL, V1 and Q, between-occasion variability on CL, and a combined additive plus proportional residual error."
  reference <- "Sulaiman H, Rozali MA, Adiraju SKS, Hasan MS, Jamal JA, Liu X, Mat-Nor MB, Mazlan MZ, Othman-Jailani MI, Salmuna ZN, Wallis SC, Roberts JA, Abdul-Aziz MH. Meropenem dosing optimization on day 1 and steady state in critically ill patients without significant renal impairment. Sci Rep. 2025;15:37781. doi:10.1038/s41598-025-20630-5"
  vignette <- "Sulaiman_2025_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Meropenem was given intravenously as an intermittent (30-60 min), extended
  # (3-4 h) or continuous infusion (Methods, Meropenem dosing and sample
  # collection), so the dose enters `central` directly. Total meropenem was
  # measured in PLASMA by UHPLC-MS/MS (Methods, Bioanalysis).
  compartmentData <- list(
    central = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "CKD-EPI estimated glomerular filtration rate, BSA-indexed",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "CKD-EPI creatinine eGFR in its usual BSA-INDEXED form. The Results text after the CL equation labels the value 'in mL/min', but Supplementary Table 2 separates 'CKD-EPI eGFR on CL' (model 3, OFV 1967.79, the one carried forward into the final model) from 'Non-indexed CKD-EPI eGFR on CL' (model 4, OFV 1974.41), so the retained covariate is the indexed eGFR, and Table 1 reports it in mL/min/1.73 m2. Power effect (CRCL / 97)^0.58 on CL (Results, Pharmacokinetic model building). The reference 97 is described as 'the population median value', although Table 1 prints a cohort median CKD-EPI eGFR on ICU admission of 78.2 (IQR 48.7-112.9); the printed equation's 97 is used here. Patients with CLcr < 30 mL/min, plasma creatinine > 200 umol/L or receiving renal replacement therapy were excluded, so predictions below ~30 mL/min/1.73 m^2 are extrapolations.",
      source_name = "CKD-EPI eGFR"
    ),
    SURG_24H = list(
      description = "Surgery within the 24 h before the first PK sampling (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Methods, Data collection: 'Surgery in this study refers to any surgical procedures occurring within 24 h prior to the first PK sampling (Occasion 1).' Time-fixed per subject: the Discussion states no patient had surgery within 24 h of the second sampling occasion and that the effect 'was not tested on between-occasion variability', and Supplementary Table 5 applies it to both occasions ('Occasion 1 and Occasion 2 have similar PTA'). Exponential effect CL = CLpop * exp(0.51 * SURG_24H), i.e. a 66.5% higher clearance in surgical patients (Results equation and Table 4). Surgery type was not stratified. Cohort prevalence: 8 of 29 patients assessable on occasion 1 and 9 of 26 on occasion 2 (Table 3).",
      source_name = "Surgery in previous 24 h"
    ),
    OCC = list(
      description = "Sampling occasion index for the between-occasion variability on CL",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "1 = day 1 of meropenem therapy (Occasion 1), 2 = day 3 (Occasion 2) (Methods, Meropenem dosing and sample collection). Decomposed inside model() into the indicators occ1 and occ2 that select the per-occasion BOV etas on CL. Records with any other value contribute no BOV (typical occasion). 26 of the 37 patients were sampled on both occasions (Results)."
    )
  )

  # Screened in the stepwise covariate search (Methods, Covariate model
  # development lists fifteen candidates; Supplementary Table 2 lists those
  # actually tested after the correlation pre-screen) but NOT retained.
  covariatesDataExcluded <- list(
    CRCL_CG = list(
      description = "Cockcroft-Gault creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = "Tested on CL (Supplementary Table 2 model 2, dOFV -28.86) but CKD-EPI eGFR gave the larger drop (-38.14) and was retained instead. Cohort median 68.6 (IQR 41.4-99.6) mL/min (Table 1).",
      source_name = "CG CLcr"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Age on V1 was added in the forward step (Supplementary Table 2 model 10, dOFV -4.3) but is absent from the final model, which retains only CKD-EPI eGFR and surgery on CL. Cohort median 52 (IQR 40-62) years (Table 1).",
      source_name = "Age"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 37L,
    n_studies = 1L,
    age_range = "Adults >= 18 years; median 52 (IQR 40-62) years",
    weight_range = "Median 63 (IQR 60-70) kg; BMI median 24 (IQR 21-26) kg/m^2",
    sex_female_pct = 45.9,
    race_ethnicity = "Malaysian ICU patients; race/ethnicity breakdown not reported",
    disease_state = "Critically ill adults meeting Sepsis-3 criteria with confirmed or suspected infection (pneumonia 67.6%, genitourinary 10.8%, intra-abdominal 8.1%, skin and soft tissue 8.1%, other 5.4%; bacteraemia 32.4%). Median APACHE II 14 (IQR 12-20), SOFA 6 (IQR 4-9); 76% mechanically ventilated. Excluded: renal replacement therapy, CLcr < 30 mL/min or plasma creatinine > 200 umol/L.",
    dose_range = "0.5-2 g meropenem every 8 or 12 h (1 g q8h in 86%), as extended infusion over 3-4 h (54%) or continuous infusion after a 1 g loading dose over 30-60 min (46%) (Table 1)",
    regions = "Malaysia (three ICUs: SASMEC, Hospital USM, UMMC)",
    renal_function = "Serum creatinine median 97 (IQR 60-118) umol/L; Cockcroft-Gault CLcr median 68.6 (IQR 41.4-99.6) mL/min; CKD-EPI eGFR median 78.2 (IQR 48.7-112.9) mL/min/1.73 m^2 (Table 1)",
    notes = "Multicentre prospective PK study, March 2017 - March 2018. 337 total-meropenem plasma concentrations (UHPLC-MS/MS, LLOQ 0.2 mg/L) from up to seven samples per occasion on day 1 (occasion 1) and day 3 (occasion 2); 26 patients were sampled on both occasions. Estimated by SAEM in Monolix 2021R2; 1000-run bootstrap with Rsmlx. Protein binding taken as 2% for free-concentration targets."
  )

  ini({
    # Structural parameters -- Sulaiman 2025 Table 4 (final model).
    lcl <- log(7.40); label("Clearance at CKD-EPI eGFR 97 mL/min/1.73 m^2, no recent surgery (L/h)") # Table 4 'CL (L/hr)' 7.40 (RSE 8.75%)
    lvc <- log(7.5); label("Central volume of distribution V1 (L)") # Table 4 'V1 (L)' 7.5 (RSE 38.2%)
    lvp <- log(17.92); label("Peripheral volume of distribution V2 (L)") # Table 4 'V2 (L)' 17.92 (RSE 12.1%)
    lq <- log(28.29); label("Intercompartmental clearance Q (L/h)") # Table 4 'Q (L/h)' 28.29 (RSE 10.64%)

    # Covariate effects on CL -- Results, Pharmacokinetic model building
    # equations CL = CLpop x (eGFR/97)^0.58 and CLsurgery = CLpop * e^0.51.
    cov_crcl_cl <- 0.58; label("Power exponent of (CRCL / 97) on CL (unitless)") # Table 4 'CKD-EPI eGFR effect on CL' 0.58 (RSE 17.2%)
    cov_surg_24h_cl <- 0.51; label("Log-scale effect of surgery within the previous 24 h on CL (unitless)") # Table 4 'Surgery effect on CL' 0.51 (RSE 26.9%)

    # Between-subject variability. Monolix reports omega as the SD of the
    # normally distributed eta; Table 4's 'BSV (%)' rows are 100 * omega (the
    # BOV bootstrap CI '0.17 to 0.43' is printed on the raw omega scale beside
    # a median of 34.12), so the variances are omega^2.
    etalcl ~ 0.07371225 # Table 4 BSV 'CL (%)' 27.15 -> omega 0.2715; 0.2715^2
    etalvc ~ 0.92025649 # Table 4 BSV 'V1 (%)' 95.93 -> omega 0.9593; 0.9593^2
    etalq ~ 0.87403801 # Table 4 BSV 'Q (%)' 93.49 -> omega 0.9349; 0.9349^2

    # Between-occasion variability on CL, one slot per sampling occasion
    # (day 1 and day 3). The occasion-2 slot repeats the occasion-1 variance
    # (the analogue of NONMEM's SAME) and is therefore fixed().
    etaiov_cl_1 ~ 0.08369449 # Table 4 BOV 'CL (%)' 28.93 -> omega 0.2893; 0.2893^2
    etaiov_cl_2 ~ fixed(0.08369449) # SAME-equivalent: equal to the occasion-1 BOV variance

    # Residual error: combined additive plus proportional (Results; Table 4
    # 'Random error'). Encoded as Monolix's default combined1 form,
    # sd = a + b * f.
    addSd <- 1.33; label("Additive residual error (mg/L)") # Table 4 'Additive (mg/L)' 1.33 (RSE 17.0%)
    propSd <- 0.17; label("Proportional residual error (fraction)") # Table 4 'Proportional (%)' 0.17 (RSE 7.23%)
  })
  model({
    # Between-occasion variability on CL selected by the occasion index.
    occ1 <- (OCC == 1)
    occ2 <- (OCC == 2)
    iov_cl <- occ1 * etaiov_cl_1 + occ2 * etaiov_cl_2

    # Individual parameters -- Results equations:
    #   CL = CLpop * (eGFR / 97)^0.58,  CLsurgery = CLpop * exp(0.51)
    cl <- exp(lcl + etalcl + iov_cl) * (CRCL / 97)^cov_crcl_cl * exp(cov_surg_24h_cl * SURG_24H)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L -> total meropenem in mg/L.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
