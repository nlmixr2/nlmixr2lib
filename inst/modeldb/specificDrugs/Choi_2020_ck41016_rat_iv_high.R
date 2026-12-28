Choi_2020_ck41016_rat_iv_high <- function() {
  description <- paste(
    "Preclinical (rat, Sprague-Dawley).",
    "Two-compartment intravenous pharmacokinetic model for CK41016, a novel",
    "eye-drop candidate for dry age-related macular degeneration, after a",
    "single 905.50 ug/kg intravenous bolus in male Sprague-Dawley rats",
    "(Choi 2020). The authors fitted each group separately in WinNonlin",
    "(two-compartment model without lag time) and published only the group",
    "mean and SE of the estimates (Table 2). CK41016 shows dose-nonlinear",
    "elimination in rats, so the three intravenous dose groups (350.80,",
    "694.00 and 905.50 ug/kg) are packaged as three separate typical-value",
    "models; this is the 905.50 ug/kg (high-dose) model. No between-animal",
    "variability or residual-error magnitude was reported, so none is carried",
    "and the proportional residual SD is fixed at zero.",
    sep = " "
  )
  reference <- paste(
    "Choi J, Kim H, Kim Y, Jang DJ, Maeng HJ, Lee KW, Jo W, Park JW,",
    "Kim MS, Chae Y-J, Hong J-T, Yang H-M.",
    "A Novel Eye Drop Candidate for Age-Related Macular Degeneration",
    "Treatment: Studies on its Pharmacokinetics and Distribution in Rats",
    "and Rabbits.",
    "Molecules. 2020;25(3):663.",
    "doi:10.3390/molecules25030663.",
    sep = " "
  )
  vignette <- "Choi_2020_ck41016"

  units <- list(time = "min", dosing = "ug/kg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(
      analyte = "CK41016",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "CK41016",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 3L,
    n_studies = 1L,
    age_range = "8-12 weeks",
    weight_range = "250-270 g",
    sex_female_pct = 0,
    disease_state = "Healthy normal male Sprague-Dawley rats",
    dose_range = "CK41016 905.50 ug/kg single intravenous bolus via tail vein",
    regions = "South Korea",
    notes = paste(
      "Plasma sampled at 5, 10, 20, 30, 45, 60, 240, 480 and 720 min after",
      "the intravenous bolus (Table 5). CK41016 was assayed by UPLC-MS/MS",
      "(LLOQ 0.1 ng/mL). PK fitted by compartmental analysis in WinNonlin",
      "8.1.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Table 2, IV 905.50 ug/kg column (group mean of individual
    # WinNonlin two-compartment fits). Self-consistent: Dose / CL =
    # 905.50 / 11.88 = 76.22 ug*min/mL (Table 2 AUC0-inf 76.25); derived
    # terminal half-life 266 min (Table 2 t1/2 265.68). Volumes in L/kg,
    # clearances in mL/min/kg (converted in model()).
    # ------------------------------------------------------------------------
    lcl <- fixed(log(11.88))
    label("Clearance CL (mL/min/kg)")
    # Table 2, row 'CL (mL/min/kg)', IV 905.50 ug/kg = 11.88 (SE 0.31)

    lvc <- fixed(log(0.82))
    label("Central volume V (L/kg)")
    # Table 2, row 'V (L/kg)', IV 905.50 ug/kg = 0.82 (SE 0.05)

    lq <- fixed(log(9.54))
    label("Intercompartmental clearance CLD (mL/min/kg)")
    # Table 2, row 'CLD (mL/min/kg)', IV 905.50 ug/kg = 9.54 (SE 0.81)

    lvp <- fixed(log(1.85))
    label("Peripheral volume V2 (L/kg)")
    # Table 2, row 'V2 (L/kg)', IV 905.50 ug/kg = 1.85 (SE 0.18)

    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    cl <- exp(lcl) / 1000 # mL/min/kg -> L/min/kg
    vc <- exp(lvc) # L/kg
    q <- exp(lq) / 1000 # mL/min/kg -> L/min/kg
    vp <- exp(lvp) # L/kg

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
