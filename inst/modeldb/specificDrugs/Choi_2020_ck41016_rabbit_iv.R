Choi_2020_ck41016_rabbit_iv <- function() {
  description <- paste(
    "Preclinical (rabbit, New Zealand White).",
    "Two-compartment intravenous pharmacokinetic model for CK41016, a novel",
    "eye-drop candidate for dry age-related macular degeneration, after a",
    "single 66.00 ug/kg intravenous bolus in male New Zealand White rabbits",
    "(Choi 2020). The authors fitted the group in WinNonlin (two-compartment",
    "model without lag time) and published only the group mean and SE of the",
    "estimates (Table 3). No between-animal variability or residual-error",
    "magnitude was reported, so none is carried and the proportional residual",
    "SD is fixed at zero.",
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
    species = "rabbit (New Zealand White)",
    n_subjects = 5L,
    n_studies = 1L,
    sex_female_pct = 0,
    disease_state = "Healthy normal male New Zealand White rabbits",
    dose_range = "CK41016 66.00 ug/kg single intravenous bolus via ear vein",
    regions = "South Korea",
    notes = paste(
      "Plasma sampled at 5, 10, 20, 30, 45, 60, 120 and 240 min after the",
      "intravenous bolus (Table 6). CK41016 was assayed by UPLC-MS/MS",
      "(LLOQ 0.1 ng/mL). PK fitted by compartmental analysis in WinNonlin",
      "8.1. The reported terminal half-life (104.38 min) has a large SE",
      "(57.41 min); the AUC0-inf (1.50 ug*min/mL) equals Dose / CL exactly.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Table 3, IV 66.00 ug/kg column (group mean of individual
    # WinNonlin two-compartment fits). Dose / CL = 66.00 / 43.90 = 1.50
    # ug*min/mL (Table 3 AUC0-inf exact). The derived terminal half-life
    # (190 min) differs from the separately-tabulated mean t1/2 (104.38 min,
    # SE 57.41) because both are means of individual nonlinear transforms;
    # the four disposition means are taken as the primary set. Volumes in
    # L/kg, clearances in mL/min/kg (converted in model()).
    # ------------------------------------------------------------------------
    lcl <- fixed(log(43.90))
    label("Clearance CL (mL/min/kg)")
    # Table 3, row 'CL (mL/min/kg)', IV 66.00 ug/kg = 43.90 (SE 6.36)

    lvc <- fixed(log(2.35))
    label("Central volume V (L/kg)")
    # Table 3, row 'V (L/kg)', IV 66.00 ug/kg = 2.35 (SE 0.29)

    lq <- fixed(log(51.70))
    label("Intercompartmental clearance CLD (mL/min/kg)")
    # Table 3, row 'CLD (mL/min/kg)', IV 66.00 ug/kg = 51.70 (SE 9.54)

    lvp <- fixed(log(5.74))
    label("Peripheral volume V2 (L/kg)")
    # Table 3, row 'V2 (L/kg)', IV 66.00 ug/kg = 5.74 (SE 0.38)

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
