Choi_2020_ck41016_rat_iv_low <- function() {
  description <- paste(
    "Preclinical (rat, Sprague-Dawley).",
    "Two-compartment intravenous pharmacokinetic model for CK41016, a novel",
    "eye-drop candidate for dry age-related macular degeneration, after a",
    "single 350.80 ug/kg intravenous bolus in male Sprague-Dawley rats",
    "(Choi 2020). The authors fitted each group separately in WinNonlin",
    "(two-compartment model without lag time) and published only the group",
    "mean and SE of the estimates (Table 2). CK41016 shows dose-nonlinear",
    "elimination in rats, so the three intravenous dose groups (350.80,",
    "694.00 and 905.50 ug/kg) are packaged as three separate typical-value",
    "models; this is the 350.80 ug/kg (low-dose) model. No between-animal",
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

  # Table 2 reports clearances in mL/min/kg and volumes in L/kg; the plasma
  # assay is in ng/mL (calibration 0.1-200 ng/mL). Carrying the dose in ug/kg
  # and the volumes in L/kg makes central/vc have units ug/L = ng/mL (and
  # reproduces the reported C0 = Dose/V: 350.80 / 1.07 = 328 ng/mL = 0.33
  # ug/mL, Table 2 Cmax).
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
    dose_range = "CK41016 350.80 ug/kg single intravenous bolus via tail vein",
    regions = "South Korea",
    notes = paste(
      "Plasma sampled at 5, 10, 20, 30, 45, 60, 240, 480 and 720 min after",
      "the intravenous bolus (Table 5). CK41016 was assayed by UPLC-MS/MS",
      "(LLOQ 0.1 ng/mL). PK fitted by compartmental analysis in WinNonlin",
      "8.1. Clearance fell nonlinearly from 27.88 to 11.88 mL/min/kg across",
      "the 350.80-905.50 ug/kg IV dose range, attributed to saturable",
      "enzyme-dependent elimination.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Table 2, 'PK parameters of CK41016 following IV or eye
    # drop administration in rats', IV 350.80 ug/kg column. Each value is the
    # group mean of the individual WinNonlin two-compartment fits. The four
    # disposition means are mutually self-consistent for this IV group:
    # Dose / CL = 350.80 / 27.88 = 12.58 ug*min/mL (Table 2 AUC0-inf exact),
    # and the derived terminal half-life is 161 min (Table 2 t1/2 160.70).
    # Volumes are in L/kg and clearances in mL/min/kg (converted to L/min/kg
    # in model()).
    # ------------------------------------------------------------------------
    lcl <- fixed(log(27.88))
    label("Clearance CL (mL/min/kg)")
    # Table 2, row 'CL (mL/min/kg)', IV 350.80 ug/kg = 27.88 (SE 1.18)

    lvc <- fixed(log(1.07))
    label("Central volume V (L/kg)")
    # Table 2, row 'V (L/kg)', IV 350.80 ug/kg = 1.07 (SE 0.10)

    lq <- fixed(log(10.03))
    label("Intercompartmental clearance CLD (mL/min/kg)")
    # Table 2, row 'CLD (mL/min/kg)', IV 350.80 ug/kg = 10.03 (SE 1.35)

    lvp <- fixed(log(1.63))
    label("Peripheral volume V2 (L/kg)")
    # Table 2, row 'V2 (L/kg)', IV 350.80 ug/kg = 1.63 (SE 0.16)

    # ------------------------------------------------------------------------
    # Residual error. The two-stage WinNonlin analysis reported no residual
    # variance or IIV, so the proportional SD is fixed at 0.
    # ------------------------------------------------------------------------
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

    # Two-compartment model with intravenous bolus into central, no lag time
    # (Results 2.3; WinNonlin two-compartment fit).
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ug/kg over L/kg gives ug/L = ng/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
