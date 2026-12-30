Cao_2013_levofloxacin_sd <- function() {
  description <- paste(
    "Two-compartment intravenous pharmacokinetic model for levofloxacin in",
    "healthy Chinese male adults after a single 750 mg intravenous infusion",
    "over 1.5 h (Cao 2013, single-dose phase). The authors fitted each of the",
    "nine subjects separately in WinNonlin (two-compartment model, first-order",
    "elimination from the central compartment, weight 1/C) and published only",
    "the mean and SD of the individual estimates (Table 1, compartmental",
    "columns). The packaged typical values are the Table 1 means of CL, Q, V1",
    "and V2. No between-subject variability or residual-error magnitude was",
    "estimated by the two-stage analysis, so none is carried and the residual",
    "SD is fixed at zero. The multiple-dose (750 mg once daily for 7 days) fit",
    "of the same paper, whose parameters differ significantly, is",
    "modellib('Cao_2013_levofloxacin_md').",
    sep = " "
  )
  reference <- paste(
    "Cao G, Zhang J, Wu X, Yu J, Chen Y, Ye X, Zhu D, Zhang Y, Guo B, Shi Y.",
    "Pharmacokinetics and pharmacodynamics of levofloxacin injection in",
    "healthy Chinese volunteers and dosing regimen optimization.",
    "J Clin Pharm Ther. 2013;38(5):394-400. doi:10.1111/jcpt.12074.",
    "PMCID: PMC4285945.",
    sep = " "
  )
  vignette <- "Cao_2013_levofloxacin"

  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "levofloxacin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "levofloxacin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 9L,
    n_studies = 1L,
    age_mean_sd = "23.51 +/- 2.00 years",
    weight_mean_sd = "65.67 +/- 4.60 kg",
    sex_female_pct = 0,
    race_ethnicity = "Chinese (100%)",
    renal_function = "Creatinine clearance 138.0 +/- 13.28 mL/min",
    disease_state = "Healthy adult male volunteers",
    dose_range = paste(
      "Levofloxacin 750 mg (150 mL) single intravenous infusion at constant",
      "rate over 1.5 h",
      sep = " "
    ),
    regions = "China (Huashan Hospital, Shanghai)",
    notes = paste(
      "Open-label single-dose phase. Plasma sampled before infusion, at",
      "0.75 h after infusion start, at the end of infusion and 0.25, 0.5, 1,",
      "1.5, 2, 3, 4, 8, 12, 24, 36, 48, 60 and 72 h after the end of",
      "infusion; urine collected to 72 h. Levofloxacin assayed by HPLC with",
      "fluorescence detection (plasma LLOQ 0.010 ug/mL). Demographics from",
      "Methods 'Subjects'.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Table 1, compartmental columns, 'Single-dose PK' (n = 9,
    # mean +/- SD). Each value is the arithmetic mean of nine individual
    # WinNonlin two-compartment fits, not a population estimate. The table
    # prints both the macro set (CL, Q, V1, V2) and micro constants (K12, K21,
    # T1/2,Ke). The macro set is used: it reproduces the printed T1/2,alpha /
    # T1/2,beta of 1.02 / 7.19 h as 0.95 / 7.11 h; the micro set gives
    # 0.94 / 7.36 h. See the vignette for both.
    # ------------------------------------------------------------------------
    lcl <- fixed(log(10.2))
    label("Clearance from the central compartment CL (L/h)")
    # Table 1, compartmental 'CL (L/h)', single-dose = 10.2 +/- 1.89

    lvc <- fixed(log(67.8))
    label("Central volume of distribution V1 (L)")
    # Table 1, compartmental 'V1 (L)', single-dose = 67.8 +/- 13.2

    lq <- fixed(log(13.8))
    label("Intercompartmental clearance Q (L/h)")
    # Table 1, compartmental 'Q (L/h)', single-dose = 13.8 +/- 5.60

    lvp <- fixed(log(29.2))
    label("Peripheral volume of distribution V2 (L)")
    # Table 1, compartmental 'V2 (L)', single-dose = 29.2 +/- 7.61

    # ------------------------------------------------------------------------
    # Residual error. Methods 'Pharmacokinetic calculation': 'The weight of
    # 1/C was used in the calculation', i.e. residual variance proportional
    # to C (SD proportional to C^0.5) in each individual least-squares fit.
    # No residual variance was reported, so the SD is fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Power-error SD coefficient; not reported ((ug/mL)^0.5)")
    powExp <- fixed(0.5)
    label("Power-error exponent; weight 1/C gives SD proportional to C^0.5 (unitless)")
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment model, constant-rate infusion into central, first-order
    # elimination and distribution (Methods 'Pharmacokinetic calculation').
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg over L gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ pow(propSd, powExp)
  })
}
