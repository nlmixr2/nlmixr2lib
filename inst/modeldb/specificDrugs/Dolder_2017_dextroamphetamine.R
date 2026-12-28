Dolder_2017_dextroamphetamine <- function() {
  description <- paste(
    "One-compartment pharmacokinetic model of plasma amphetamine after a",
    "single oral dose of D-amphetamine (dextroamphetamine sulfate) in healthy",
    "adults (Dolder 2017), with first-order absorption after an absorption lag",
    "time and first-order elimination. Clearance and volume are apparent",
    "(CL/F, Vd/F); only the oral route was studied. Dolder 2017 fitted every",
    "subject individually in Phoenix WinNonlin (no population model) and",
    "reported the geometric means of the individual estimates (Table 1,",
    "n = 23); the model carries no between-subject variability and the",
    "proportional residual error, which was not reported, is fixed at zero.",
    "The equimolar lisdexamfetamine arm of the same crossover study is",
    "Dolder_2017_lisdexamfetamine. Doses are mg of D-amphetamine base and",
    "concentrations ng/mL."
  )
  reference <- paste(
    "Dolder PC, Strajhar P, Vizeli P, Odermatt A, Liechti ME (2017).",
    "Pharmacokinetics and Pharmacodynamics of Lisdexamfetamine Compared with",
    "D-Amphetamine in Healthy Subjects. Front Pharmacol 8:617.",
    "doi:10.3389/fphar.2017.00617"
  )
  vignette <- "Dolder_2017_amphetamine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "amphetamine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "amphetamine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "21-34 years",
    age_mean = "25.3 +/- 3.0 years",
    sex_female_pct = 50,
    disease_state = "healthy volunteers",
    dose_range = paste(
      "Single oral dose of 40.3 mg D-amphetamine sulfate (= 29.6 mg",
      "D-amphetamine base), given as a gelatin capsule. The plasma amphetamine",
      "profile was collected in 23 of the 24 subjects (an intravenous catheter",
      "could not be placed in one subject in the D-amphetamine condition)."
    ),
    regions = "Switzerland (University of Basel)",
    notes = paste(
      "Twenty-four healthy subjects (12 men, 12 women; body mass index",
      "18-27 kg/m^2) in a randomised, double-blind, placebo-controlled,",
      "three-period crossover study (D-amphetamine, lisdexamfetamine, placebo;",
      "washout of at least 7 days). Subjects were fasted and resting. Plasma",
      "amphetamine was sampled to 24 h. The D-amphetamine and lisdexamfetamine",
      "doses are equimolar in D-amphetamine base (29.6 mg). No sex difference",
      "in the pharmacokinetics was found."
    )
  )

  ini({
    # Table 1: geometric means (95% CI) of the individual one-compartment
    # Phoenix WinNonlin fits with first-order input and lag time, D-amphetamine
    # condition (n = 23). The elimination rate constant and volume are the
    # primary fit outputs; CL/F is the derived product. Encoding
    # CL/F = lambda x Vd/F = 0.088 x 195 = 17.16 L/h (Table 1 rounds CL/F to
    # 17) reproduces the fitted lambda (and so t1/2 and AUCinf) exactly:
    # Dose/CL = 29.6 mg / 17.16 L/h = 1725 ng*h/mL (Table 1 AUCinf = 1727).
    lka <- fixed(log(1.3)); label("First-order absorption rate constant k01 (1/h)") # Table 1 D-amphetamine: k01 = 1.3 (0.84-1.95) 1/h
    ltlag <- fixed(log(0.8)); label("Absorption lag time (h)") # Table 1 D-amphetamine: tlag = 0.8 (0.6-1.0) h
    lcl <- fixed(log(17.16)); label("Apparent clearance CL/F (L/h)") # Table 1 D-amphetamine: CL/F = 17 (15-19) L/h = lambda 0.088 x Vd 195
    lvc <- fixed(log(195)); label("Apparent volume of distribution Vd/F (L)") # Table 1 D-amphetamine: Vd = 195 (172-220) L

    propSd <- fixed(0); label("Proportional residual error on plasma amphetamine; not reported (fraction)") # Not reported; fixed to 0
  })

  model({
    ka <- exp(lka)
    tlag <- exp(ltlag)
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    alag(depot) <- tlag

    # Dose in mg and volume in L give mg/L; x 1000 gives ng/mL as reported.
    Cc <- 1000 * central / vc

    Cc ~ prop(propSd)
  })
}
