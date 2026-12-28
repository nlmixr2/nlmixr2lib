Sawaguchi_2016_diclofenac_cattle <- function() {
  description <- paste(
    "Preclinical (cattle, castrated male Holstein).",
    "Two-compartment pharmacokinetic model with first-order oral absorption",
    "for diclofenac in castrated male Holstein cattle given 1 mg/kg",
    "intravenously and orally (nasogastric) in a crossover design",
    "(Sawaguchi 2016). The authors fitted the intravenous and oral profiles",
    "of each of the five animals simultaneously by nonlinear least squares",
    "(MULTI) and published only the mean and SD of the individual estimates",
    "(Table 1). The packaged typical values are the Table 1 means of ka,",
    "F and CL, with the central volume, peripheral volume and",
    "intercompartmental clearance back-solved so that the model reproduces",
    "the Table 1 means of alpha, beta, CL and Vdss exactly. Volumes and",
    "clearances are per kg body weight, so the dose is entered in mg/kg and",
    "central/vc is mg/L (= ug/mL). No between-animal variability or",
    "residual-error magnitude was estimated by the two-stage analysis, so",
    "none is carried.",
    sep = " "
  )
  reference <- paste(
    "Sawaguchi A, Sasaki K, Miyanaga K, Nakayama M, Nagasue M, Shimoda M.",
    "Rapid absorption of diclofenac and acetaminophen after their oral",
    "administration to cattle.",
    "J Vet Med Sci. 2016;78(9):1481-1485.",
    "doi:10.1292/jvms.16-0202.",
    sep = " "
  )
  vignette <- "Sawaguchi_2016_diclofenac_acetaminophen_cattle"

  # Table 1 gives volumes in L/kg and clearance in L/hr/kg, so the dose is
  # carried per kg (1 mg/kg). central/vc is then mg/L, numerically equal to the
  # ug/mL of the HPLC assay and of Figure 1.
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/L")

  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "diclofenac",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "diclofenac",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "diclofenac",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "cattle (Holstein, castrated male)",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "1.5-2 years",
    weight_range = "600-810 kg (all ten study animals)",
    sex_female_pct = 0,
    disease_state = "Healthy fattening steers",
    dose_range = paste(
      "Diclofenac (sodium salt) 1 mg/kg as a single intravenous jugular",
      "bolus (50 mg/mL in water:DMSO 99:1) and 1 mg/kg orally by nasogastric",
      "catheter (2.5 mg/mL in water), crossover with a 4-week washout",
      sep = " "
    ),
    regions = "Japan (Hitachi farm, Ibaraki)",
    notes = paste(
      "Ten castrated male Holsteins were studied; five received diclofenac",
      "and the other five acetaminophen. Feed: rice straw 0.5 kg and mixed",
      "feed 5.5 kg twice daily; rice straw was given after the 4 h sample.",
      "Plasma was sampled before and at 0.5, 1, 2, 3, 4, 6, 8 and 10 h after",
      "the intravenous dose and at 1, 2, 4, 7, 10, 24 and 32 h after the",
      "oral dose (Methods 'Pharmacokinetic study'). Diclofenac was assayed",
      "by HPLC-UV.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Table 1, 'Pharmacokinetic parameters of DF and AAP in male cattle
    # determined after their single intravenous and oral administration',
    # column 'DF (1 mg/kg)'. Every row is the mean of five individual fits,
    # not a population estimate. Eqs. 1 and 2 (the two-compartment
    # biexponential IV and triexponential oral solutions) were fitted with
    # V, k21, alpha, beta, ka and F, but Table 1 prints neither V nor k21.
    # With CL (= V1 * k10) and Vdss (= V1 * (1 + k12 / k21)) also printed,
    # the four relations
    #   alpha + beta = k10 + k12 + k21, alpha * beta = k10 * k21,
    #   CL = V1 * k10, Vdss = V1 * (1 + k12 / k21)
    # have a single positive root for (V1, k10, k12, k21); the vignette
    # re-derives it and checks it.
    # ------------------------------------------------------------------------
    lka <- fixed(log(0.481))
    label("Absorption rate constant ka (1/h)")
    # Table 1, row 'ka' = 0.481 hr-1 (SD 0.109)

    lcl <- fixed(log(0.0121))
    label("Total body clearance CL (L/h/kg)")
    # Table 1, row 'CL' = 0.0121 l/hr/kg (SD 0.0032)

    lvc <- fixed(log(0.044383))
    label("Central volume of distribution V1 (L/kg)")
    # Derived: root of Table 1 alpha 1.18, beta 0.123, CL 0.0121, Vdss 0.0859

    lvp <- fixed(log(0.041517))
    label("Peripheral volume of distribution (L/kg)")
    # Derived: Vdss 0.0859 - V1 0.044383 = 0.041517 L/kg

    lq <- fixed(log(0.022103))
    label("Intercompartmental clearance (L/h/kg)")
    # Derived: V1 0.044383 x k12 0.49800 = 0.022103 L/h/kg

    lfdepot <- fixed(log(0.954))
    label("Oral bioavailability F, compartmental (fraction)")
    # Table 1, row 'F (%)' = 95.4 (SD 24.8)

    # ------------------------------------------------------------------------
    # Residual error. Methods 'Pharmacokinetic analysis': 'non-linear
    # least-squares method using the curve fitting program, MULTI'. Neither
    # the weighting scheme nor a residual variance is reported, so both a
    # proportional and an additive component are carried at fixed zero.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
    addSd <- fixed(0)
    label("Additive residual SD; not reported (mg/L)")
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment model with intravenous bolus into central (Eq. 1) and
    # first-order absorption from the oral dose (Eq. 2, no lag time).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)

    # mg/kg over L/kg gives mg/L (= ug/mL).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
