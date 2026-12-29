Cao_2013_levofloxacin_md <- function() {
  description <- paste(
    "Two-compartment intravenous pharmacokinetic model for levofloxacin in",
    "healthy Chinese male adults given 750 mg by intravenous infusion over",
    "1.5 h once daily for 7 days (Cao 2013, multiple-dose phase). The authors",
    "fitted each of the nine levofloxacin-treated subjects separately in WinNonlin (two-compartment model, first-order",
    "elimination from the central compartment, weight 1/C) and published only",
    "the mean and SD of the individual estimates (Table 1, compartmental",
    "columns). The packaged typical values are the Table 1 means of CL, Q, V1",
    "and V2. No between-subject variability or residual-error magnitude was",
    "estimated by the two-stage analysis, so none is carried and the residual",
    "SD is fixed at zero. The single-dose fit of the same paper, in a",
    "different cohort and with significantly different parameters, is",
    "modellib('Cao_2013_levofloxacin_sd').",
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
    age_mean_sd = "24.56 +/- 2.41 years",
    weight_mean_sd = "60.39 +/- 4.61 kg",
    sex_female_pct = 0,
    race_ethnicity = "Chinese (100%)",
    renal_function = "Creatinine clearance 125.9 +/- 16.5 mL/min",
    disease_state = "Healthy adult male volunteers",
    dose_range = paste(
      "Levofloxacin 750 mg (150 mL) intravenous infusion at constant rate",
      "over 1.5 h once daily for 7 consecutive days",
      sep = " "
    ),
    regions = "China (Huashan Hospital, Shanghai)",
    notes = paste(
      "Randomized, double-blind multiple-dose phase: 12 subjects randomized",
      "3:1 to levofloxacin (n = 9, modelled) or placebo (n = 3). Plasma",
      "sampled on Day 1 before infusion, at 0.75 h after infusion start, at",
      "the end of infusion and 0.25-12 h after it; before and at the end of",
      "each infusion on Days 2-6; and on Day 7 as in the single-dose phase",
      "(to 72 h after the end of infusion). Levofloxacin assayed by HPLC with",
      "fluorescence detection (plasma LLOQ 0.010 ug/mL). Demographics from",
      "Methods 'Subjects'.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Table 1, compartmental columns, 'Multiple-dose PK' (n = 9,
    # mean +/- SD); every value differs from the single-dose column at
    # P < 0.01 (footnote e). Each value is the arithmetic mean of nine individual
    # WinNonlin two-compartment fits, not a population estimate. The table
    # prints both the macro set (CL, Q, V1, V2) and micro constants (K12, K21,
    # T1/2,Ke). The macro set is used: it reproduces the printed T1/2,alpha /
    # T1/2,beta of 0.305 / 7.22 h as 0.317 / 7.12 h; the micro set gives
    # 0.300 / 7.25 h. Both sets are within 4% here; the macro set is kept so
    # that CL, Q, V1 and V2 are the printed values and both phases use the
    # same parameterisation. See the vignette for both.
    # ------------------------------------------------------------------------
    lcl <- fixed(log(7.84))
    label("Clearance from the central compartment CL (L/h)")
    # Table 1, compartmental 'CL (L/h)', multiple-dose = 7.84 +/- 1.10

    lvc <- fixed(log(31.6))
    label("Central volume of distribution V1 (L)")
    # Table 1, compartmental 'V1 (L)', multiple-dose = 31.6 +/- 9.68

    lq <- fixed(log(37.2))
    label("Intercompartmental clearance Q (L/h)")
    # Table 1, compartmental 'Q (L/h)', multiple-dose = 37.2 +/- 6.05

    lvp <- fixed(log(43.4))
    label("Peripheral volume of distribution V2 (L)")
    # Table 1, compartmental 'V2 (L)', multiple-dose = 43.4 +/- 9.97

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

    # Two-compartment model fitted to all 7 days of each subject's profile
    # (Figure 1), constant-rate infusion into central, first-order
    # elimination and distribution (Methods 'Pharmacokinetic calculation').
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg over L gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ pow(propSd, powExp)
  })
}
