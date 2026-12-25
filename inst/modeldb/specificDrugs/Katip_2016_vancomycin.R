Katip_2016_vancomycin <- function() {
  description <- paste(
    "Two-compartment intravenous pharmacokinetic model for vancomycin during the initial loading dose",
    "(30 mg/kg over 2 h) in 12 adult Thai patients with early-phase septic shock (Katip 2016).",
    "Individual serum concentration-time profiles over the first 12 h were fitted in Phoenix WinNonlin",
    "(standard two-stage analysis, linear first-order elimination) and summarized as cohort means +/- SD",
    "(CL 3.70 +/- 1.25 L/h, CLd 22.67 +/- 5.50 L/h, Vc 8.34 +/- 4.36 L, Vp 30.99 +/- 7.84 L).",
    "No covariate was retained in the final two-compartment model. Between-subject variability is",
    "encoded as an independent log-normal approximation derived from each parameter's Table 3 SD/mean",
    "ratio (omega^2 = log(1 + (SD/mean)^2)); residual unexplained variability was not reported by the",
    "two-stage analysis and is carried as fixed(0).",
    sep = " "
  )
  reference <- paste(
    "Katip W, Jaruratanasirikul S, Pattharachayakul S, Wongpoowarak W, Jitsurong A, Lucksiri A.",
    "The pharmacokinetics of vancomycin during the initial loading dose in patients with septic shock.",
    "Infect Drug Resist. 2016;9:253-260. doi:10.2147/IDR.S121513. PMID: 27920562. PMCID: PMC5125998.",
    sep = " "
  )
  vignette <- "Katip_2016_vancomycin"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  # Verified against Katip 2016 Methods ('Blood sampling' and 'Vancomycin assays':
  # serum vancomycin measured by FPIA) and Discussion (peripheral compartment
  # represents extravascular / interstitial tissue distribution).
  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  # Demographic and clinical variables recorded at septic shock onset (Table 1,
  # Methods 'Subjects') and screened via simple linear regression against PK
  # parameters (Results), none of which were retained in the two-compartment model.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Actual body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Screened via simple linear regression and not retained in the two-compartment model",
        "(Vc vs weight r^2 = 0.275; Results). In the companion NCA, Vss correlated modestly",
        "with weight (Vss = 0.2554 * weight + 42.794, r^2 = 0.330). Table 3 also tabulates",
        "weight-normalized descriptive summaries Vc = 0.13 +/- 0.06 L/kg and Vp = 0.50 +/- 0.14 L/kg.",
        "Cohort mean 62 +/- 9 kg (exact Table 1 mean 62.42, median 61.0, range 50-80 kg).",
        sep = " "
      )
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      notes = "Recorded at baseline (Table 1: mean 57 +/- 19 years, median 56, range 26-86 years) and explored in correlation analyses; not retained."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "categorical",
      notes = "Recorded at baseline (Table 1: 3 female, 9 male; 25.0% female) and explored in correlation analyses; not retained."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Recorded at baseline (Table 1: mean 1.55 +/- 0.99 mg/dL, median 1.27, range 0.62-4.01 mg/dL) and used to compute Cockcroft-Gault CLCr; not retained."
    ),
    CRCL = list(
      description = "Creatinine clearance estimated by the Cockcroft-Gault equation (raw mL/min, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      notes = paste(
        "Screened via simple linear regression against vancomycin clearance and poorly correlated",
        "(r^2 = 0.280; Results); not retained. Table 1: mean 58.1 +/- 33.8 mL/min, median 43.5,",
        "range 22-109 mL/min.",
        sep = " "
      )
    ),
    SOFA = list(
      description = "Sequential (Sepsis-related) Organ Failure Assessment score",
      units = "(score)",
      type = "continuous",
      notes = paste(
        "Screened via simple linear regression and found weakly negatively correlated with systemic",
        "clearance (r^2 = 0.286) and distributive clearance (r^2 = 0.370; Results); not incorporated",
        "into the two-compartment model. Table 1: mean 13.3 +/- 3.6, median 13, range 9-19.",
        sep = " "
      )
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Recorded during septic shock per Methods ('Subjects') and screened; summary values are not tabulated in Table 1 and the variable was not retained."
    ),
    CONMED_INOTROPE = list(
      description = "Concomitant vasoactive / inotropic agent indicator",
      units = "(binary)",
      type = "categorical",
      notes = "Recorded at baseline (Table 1: 8/12 patients on norepinephrine, 4/12 on dopamine; 100% on vasoactive support); not retained as a model covariate."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "26-86 years",
    age_median = "56 years (mean 57 +/- 19 years)",
    weight_range = "50-80 kg",
    weight_median = "61 kg (mean 62 +/- 9 kg)",
    sex_female_pct = 25.0,
    race_ethnicity = "Not reported (single-centre Thai cohort)",
    disease_state = paste(
      "Critically ill adults (> 18 years) in the initial phase of septic shock with suspected MRSA",
      "infection (SOFA score 9-19, median 13; all 12 patients receiving norepinephrine [n = 8] or",
      "dopamine [n = 4]). Excluded: IV vancomycin within prior 7 days, hemodialysis or continuous",
      "renal replacement therapy, pregnancy, burns, hematologic malignancy, or vancomycin allergy.",
      sep = " "
    ),
    renal_function = "Cockcroft-Gault CLCr mean 58.1 +/- 33.8 mL/min (median 43.5, range 22-109 mL/min); serum creatinine mean 1.55 +/- 0.99 mg/dL (range 0.62-4.01 mg/dL)",
    dose_range = "Single loading dose of vancomycin 30 mg/kg actual body weight (1500-2400 mg; mean 1867 mg, median 1800 mg) infused IV over 2 h via central line",
    regions = "Thailand (Songklanagarind Hospital, Southern Thailand; January-December 2012)",
    notes = paste(
      "Prospective, non-comparative PK study (n = 12; baseline demographics in Table 1). Blood sampled",
      "at 0, 30, 60, 120, 130, 140, 160, 180, 210, 240, 360, 540, and 720 min after start of the 2-h",
      "infusion (10 patients completed 12 h; subjects 6 and 10 died before completion with last samples",
      "at 4 h and 9 h post-infusion). Serum vancomycin assayed by FPIA (AxSYM, Abbott; LOD 2 ug/mL,",
      "intraday/interday CV < 7% over 7-75 ug/mL). Individual profiles fitted in Phoenix WinNonlin 6.3",
      "(1-, 2-, and 3-compartment models compared by AIC/SBC; 2-compartment best in 9/12 and 3-compartment",
      "in subjects 7, 8, and 9; 2-compartment summary across all 12 patients reported in Table 3).",
      "Companion NCA for the 10 completers in Table 2. Monte Carlo PTA simulations (10,000 patients,",
      "Figure 5) evaluated 30 mg/kg loading + 20 mg/kg every 8, 12, or 24 h for AUC24/MIC >= 400.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Structural PK parameters -- Katip 2016 Table 3 ('Mean +/- SD' column),
    # summarizing individual two-compartment WinNonlin fits across n = 12
    # septic shock patients. Abstract and Discussion cite the arithmetic means;
    # medians (min-max) are recorded in each comment and compared in the vignette.
    # ------------------------------------------------------------------------
    lcl <- log(3.70); label("Total clearance CL (L/h)") # Table 3: CL mean 3.70 +/- 1.25 L/h; median 3.87 (range 1.73-5.97 L/h)
    lq <- log(22.67); label("Intercompartmental clearance CLd (L/h)") # Table 3: CLd mean 22.67 +/- 5.50 L/h; median 23.25 (range 14.17-30.83 L/h)
    lvc <- log(8.34); label("Central compartment volume of distribution Vc (L)") # Table 3: Vc mean 8.34 +/- 4.36 L (0.13 +/- 0.06 L/kg); median 7.33 (range 3.60-18.71 L)
    lvp <- log(30.99); label("Peripheral compartment volume of distribution Vp (L)") # Table 3: Vp mean 30.99 +/- 7.84 L (0.50 +/- 0.14 L/kg); median 31.60 (range 19.02-45.61 L)

    # ------------------------------------------------------------------------
    # Inter-individual variability -- standard two-stage log-normal
    # approximation from Katip 2016 Table 3 SD/mean ratios:
    #   omega^2 = log(1 + (SD / mean)^2).
    # No parameter correlations were reported, so etas are independent.
    # ------------------------------------------------------------------------
    etalcl ~ 0.108078 # Table 3 'CL' SD 1.25 on mean 3.70 (CV 33.78%) -> log(1 + (1.25/3.70)^2)
    etalq ~ 0.057193 # Table 3 'CLd' SD 5.50 on mean 22.67 (CV 24.26%) -> log(1 + (5.50/22.67)^2)
    etalvc ~ 0.241613 # Table 3 'Vc' SD 4.36 on mean 8.34 (CV 52.28%) -> log(1 + (4.36/8.34)^2)
    etalvp ~ 0.062037 # Table 3 'Vp' SD 7.84 on mean 30.99 (CV 25.30%) -> log(1 + (7.84/30.99)^2)

    # ------------------------------------------------------------------------
    # Residual error -- NOT reported in Katip 2016 (individual fits in Phoenix
    # WinNonlin 6.3; Methods reports only FPIA assay CV < 7% over 7-75 ug/mL
    # and LOD 2 ug/mL). Carried as fixed(0) rather than invented; see vignette
    # Assumptions and deviations.
    # ------------------------------------------------------------------------
    propSd <- fixed(0); label("Proportional residual SD; not reported (fraction)") # Not reported in Katip 2016 (Methods assay CV < 7%)
  })

  model({
    # 1. Individual PK parameters (no covariates retained in the final model)
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)

    # 2. Micro-rate constants (1/h)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment IV infusion model with first-order elimination
    #    (Katip 2016 Methods 'PK analyses' and Results). Set infusion duration
    #    (2 h in the study) via dur or rate on the dosing record.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Serum vancomycin concentration in mg/L (= ug/mL): dose in mg, vc in L.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
