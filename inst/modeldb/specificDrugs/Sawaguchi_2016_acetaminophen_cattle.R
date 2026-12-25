Sawaguchi_2016_acetaminophen_cattle <- function() {
  description <- paste(
    "Preclinical (cattle, castrated male Holstein).",
    "Two-compartment pharmacokinetic model with first-order oral absorption",
    "for acetaminophen in castrated male Holstein cattle given 10 mg/kg",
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
  # carried per kg (10 mg/kg). central/vc is then mg/L, numerically equal to the
  # ug/mL of the HPLC assay and of Figure 2.
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/L")

  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "acetaminophen",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "acetaminophen",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "acetaminophen",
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
      "Acetaminophen 10 mg/kg (50 mg/mL; propylene glycol diluted with",
      "water) as a single intravenous jugular bolus and orally by nasogastric",
      "catheter, crossover with a 4-week washout",
      sep = " "
    ),
    regions = "Japan (Hitachi farm, Ibaraki)",
    notes = paste(
      "Ten castrated male Holsteins were studied; five received diclofenac",
      "and the other five acetaminophen. Feed: rice straw 0.5 kg and mixed",
      "feed 5.5 kg twice daily. Plasma was sampled before and at 1, 2, 3, 4,",
      "6 and 8 h after the intravenous dose and at 1, 2, 4, 7 and 10 h after",
      "the oral dose (Methods 'Pharmacokinetic study'). Acetaminophen was",
      "assayed by HPLC-UV; it was stable in rumen juice in vitro (96.0%",
      "recovered after 24 h at 39 C).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Table 1, 'Pharmacokinetic parameters of DF and AAP in male cattle
    # determined after their single intravenous and oral administration',
    # column 'AAP (10 mg/kg)'. Every row is the mean of five individual fits,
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
    lka <- fixed(log(0.472))
    label("Absorption rate constant ka (1/h)")
    # Table 1, row 'ka' = 0.472 hr-1 (SD 0.106)

    lcl <- fixed(log(0.310))
    label("Total body clearance CL (L/h/kg)")
    # Table 1, row 'CL' = 0.310 l/hr/kg (SD printed 0.460, see vignette)

    lvc <- fixed(log(0.35540))
    label("Central volume of distribution V1 (L/kg)")
    # Derived: root of Table 1 alpha 1.57, beta 0.282, CL 0.310, Vdss 0.686

    lvp <- fixed(log(0.33060))
    label("Peripheral volume of distribution (L/kg)")
    # Derived: Vdss 0.686 - V1 0.35540 = 0.33060 L/kg

    lq <- fixed(log(0.16781))
    label("Intercompartmental clearance (L/h/kg)")
    # Derived: V1 0.35540 x k12 0.47216 = 0.16781 L/h/kg

    lfdepot <- fixed(log(0.701))
    label("Oral bioavailability F, compartmental (fraction)")
    # Table 1, row 'F (%)' = 70.1 (SD 10.6)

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
