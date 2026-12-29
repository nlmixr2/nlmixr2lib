Hou_2010_mangiferin_rat <- function() {
  description <- paste(
    "Preclinical (rat). Two-compartment intravenous pharmacokinetic model for",
    "mangiferin, a naturally occurring xanthone antioxidant, in plasma of adult",
    "male Sprague-Dawley rats given a single intravenous dose of 10, 25 or",
    "50 mg/kg (Hou 2010). Disposition was fitted separately in each dose group",
    "with the Drug and Statistics (DAS) 2.0 program, so clearance and the",
    "volumes are selected from the covariate DOSE (mg/kg) rather than through a",
    "dose-covariate function the authors did not fit; mangiferin plasma kinetics",
    "were dose dependent. The paper reports the two-compartment micro-rate",
    "constants K10, K12, K21 and clearance CL in Table 4; the central volume vc",
    "= CL/K10, intercompartmental clearance q = K12*vc and peripheral volume vp",
    "= q/K21 are the exact algebraic equivalents and the model recomputes kel,",
    "k12 and k21 back to the published values. No between-subject variability or",
    "residual error was reported (mean +/- SD by dose group only); every",
    "parameter is fixed at the published mean and the residual SD is fixed at",
    "zero. Mangiferin also crossed the blood-retina barrier (retina to plasma",
    "ratio 2.80%); the independent descriptive retina fit (Hou 2010 Tables 5-6)",
    "lacks a reported input amount and so is documented in the vignette rather",
    "than encoded as a separate runnable model."
  )
  reference <- paste(
    "Hou J, Zheng D, Fan K, Yu B, Xiao W, Ma J, Jin W, Tan Y, Wu J (2010).",
    "Pharmacokinetic study of mangiferin in rat plasma and retina using",
    "high-performance liquid chromatography. Mol Vis 16:1659-1668.",
    "PMID:20806037, PMCID:PMC2927378."
  )
  vignette <- "Hou_2010_mangiferin"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  covariateData <- list(
    DOSE = list(
      description = "Administered intravenous mangiferin dose; selects the dose-group-specific two-compartment disposition",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Use case (a): per-subject assigned dose level used as a group selector.",
        "Hou 2010 Table 4 fits three single-dose IV groups - 10, 25 and 50 mg/kg -",
        "each as an independent two-compartment model with the DAS 2.0 program, so",
        "this column selects a fitted parameter set rather than driving an estimated",
        "dose-covariate exponent. The model assigns the 10 mg/kg set below",
        "17.5 mg/kg, the 25 mg/kg set from 17.5 to below 37.5 mg/kg and the",
        "50 mg/kg set at or above 37.5 mg/kg (midpoints of the studied levels);",
        "values outside 10-50 mg/kg are extrapolations of the nearest fitted group.",
        "Carried in mg/kg (the model's amt and ug/mL concentration unit), so the",
        "general DOSE canonical documents mg/kg here. Keep this column AFTER amt in",
        "the event table - rxode2 reads a DOSE column placed before amt as the dose",
        "amount."
      ),
      source_name = "dose (mg/kg)"
    )
  )

  compartmentData <- list(
    central = list(analyte = "mangiferin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "mangiferin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 18,
    n_studies = 1,
    sex = "male",
    weight_range = "280-320 g",
    disease_state = "healthy",
    dose_range = "mangiferin 10, 25 or 50 mg/kg as a single intravenous dose",
    regions = "China",
    notes = paste(
      "Hou 2010 Methods (Animal treatment; Pharmacokinetic analysis): adult male",
      "specific-pathogen-free Sprague-Dawley rats, 280-320 g, fasted 24 h with",
      "free access to water, given a single intravenous dose of mangiferin",
      "suspended in 2 mL dimethyl sulphoxide at 10, 25 or 50 mg/kg (n = 6 per",
      "dose group, 18 rats total). Plasma was sampled from the cervical artery at",
      "0.5, 1.0, 1.5, 2, 2.5, 3.5, 4.5, 5.5, 7.5, 9.5, 11.5 and 24 h post-dose.",
      "Parameters were computed with the DAS 2.0 (Drug and Statistics 2.0) program.",
      "No age or race/ethnicity data apply."
    )
  )

  ini({
    # Two-compartment disposition, fitted independently per IV dose group with
    # DAS 2.0 (Hou 2010 Table 4). The paper reports micro-rate constants K10,
    # K12, K21 (1/h) and clearance CL (L/h/kg). The structural parameters below
    # are the exact algebraic equivalents: vc = CL/K10, q = K12*vc, vp = q/K21;
    # model() recomputes kel = cl/vc, k12 = q/vc, k21 = q/vp back to the
    # published K10, K12, K21.
    # --- 10 mg/kg (K10 = 0.18, K12 = 0.17, K21 = 0.09, CL = 0.06) ---
    lcl_d10 <- fixed(log(0.06)); label("Clearance CL, 10 mg/kg (L/h/kg)")  # Table 4, CL, 10 mg/kg = 0.06
    lvc_d10 <- fixed(log(0.3333333)); label("Central volume vc, 10 mg/kg (L/kg)")  # Table 4: CL/K10 = 0.06/0.18
    lq_d10 <- fixed(log(0.05666667)); label("Intercompartmental clearance q, 10 mg/kg (L/h/kg)")  # Table 4: K12*vc = 0.17*0.3333333
    lvp_d10 <- fixed(log(0.6296296)); label("Peripheral volume vp, 10 mg/kg (L/kg)")  # Table 4: q/K21 = 0.05666667/0.09
    # --- 25 mg/kg (K10 = 0.35, K12 = 0.22, K21 = 0.37, CL = 0.13) ---
    lcl_d25 <- fixed(log(0.13)); label("Clearance CL, 25 mg/kg (L/h/kg)")  # Table 4, CL, 25 mg/kg = 0.13
    lvc_d25 <- fixed(log(0.3714286)); label("Central volume vc, 25 mg/kg (L/kg)")  # Table 4: CL/K10 = 0.13/0.35
    lq_d25 <- fixed(log(0.08171429)); label("Intercompartmental clearance q, 25 mg/kg (L/h/kg)")  # Table 4: K12*vc = 0.22*0.3714286
    lvp_d25 <- fixed(log(0.2208494)); label("Peripheral volume vp, 25 mg/kg (L/kg)")  # Table 4: q/K21 = 0.08171429/0.37
    # --- 50 mg/kg (K10 = 0.58, K12 = 1.28, K21 = 0.60, CL = 0.07) ---
    lcl_d50 <- fixed(log(0.07)); label("Clearance CL, 50 mg/kg (L/h/kg)")  # Table 4, CL, 50 mg/kg = 0.07
    lvc_d50 <- fixed(log(0.1206897)); label("Central volume vc, 50 mg/kg (L/kg)")  # Table 4: CL/K10 = 0.07/0.58
    lq_d50 <- fixed(log(0.1544828)); label("Intercompartmental clearance q, 50 mg/kg (L/h/kg)")  # Table 4: K12*vc = 1.28*0.1206897
    lvp_d50 <- fixed(log(0.2574713)); label("Peripheral volume vp, 50 mg/kg (L/kg)")  # Table 4: q/K21 = 0.1544828/0.60

    addSd <- fixed(0); label("Additive residual SD on mangiferin plasma concentration; not reported (ug/mL)")  # Hou 2010 reports no residual-error model
  })

  model({
    # Dose-group selectors; exactly one is 1 for any DOSE (midpoints 17.5, 37.5).
    isD10 <- (DOSE < 17.5)
    isD25 <- (DOSE >= 17.5) * (DOSE < 37.5)
    isD50 <- (DOSE >= 37.5)

    # Disposition parameters for the rat's dose group.
    cl <- isD10 * exp(lcl_d10) + isD25 * exp(lcl_d25) + isD50 * exp(lcl_d50)
    vc <- isD10 * exp(lvc_d10) + isD25 * exp(lvc_d25) + isD50 * exp(lvc_d50)
    q <- isD10 * exp(lq_d10) + isD25 * exp(lq_d25) + isD50 * exp(lq_d50)
    vp <- isD10 * exp(lvp_d10) + isD25 * exp(lvp_d25) + isD50 * exp(lvp_d50)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    Cc ~ add(addSd)
  })
}
