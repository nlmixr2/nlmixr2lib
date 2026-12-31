Dolder_2017_lisdexamfetamine <- function() {
  description <- paste(
    "One-compartment pharmacokinetic model of plasma amphetamine after a",
    "single oral dose of the prodrug lisdexamfetamine (lisdexamfetamine",
    "dimesylate) in healthy adults (Dolder 2017), with first-order absorption",
    "after an absorption lag time and first-order elimination. The single",
    "first-order input is an empirical description of the combined prodrug",
    "conversion and absorption of amphetamine, not a mechanistic hydrolysis",
    "model. Clearance and volume are apparent (CL/F, Vd/F); only the oral",
    "route was studied. Dolder 2017 fitted every subject individually in",
    "Phoenix WinNonlin (no population model) and reported the geometric means",
    "of the individual estimates (Table 1, n = 24); the model carries no",
    "between-subject variability and the proportional residual error, which",
    "was not reported, is fixed at zero. The equimolar D-amphetamine arm of",
    "the same crossover study is Dolder_2017_dextroamphetamine. Doses are mg",
    "of D-amphetamine base and concentrations ng/mL."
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
      "Single oral dose of 100 mg lisdexamfetamine dimesylate (= 29.6 mg",
      "D-amphetamine base, equimolar to the D-amphetamine arm), given as a",
      "gelatin capsule. The plasma amphetamine profile was collected in all",
      "24 subjects. The 100 mg dose is above the 70 mg upper recommended daily",
      "dose and was chosen to mimic misuse."
    ),
    regions = "Switzerland (University of Basel)",
    notes = paste(
      "Twenty-four healthy subjects (12 men, 12 women; body mass index",
      "18-27 kg/m^2) in a randomised, double-blind, placebo-controlled,",
      "three-period crossover study (D-amphetamine, lisdexamfetamine, placebo;",
      "washout of at least 7 days). Subjects were fasted and resting. Plasma",
      "amphetamine was sampled to 24 h; lisdexamfetamine itself was not",
      "measured. The D-amphetamine and lisdexamfetamine doses are equimolar in",
      "D-amphetamine base (29.6 mg). No sex difference in the pharmacokinetics",
      "was found."
    )
  )

  ini({
    # Table 1: geometric means (95% CI) of the individual one-compartment
    # Phoenix WinNonlin fits with first-order input and lag time,
    # lisdexamfetamine condition (n = 24). The elimination rate constant and
    # volume are the primary fit outputs; CL/F is the derived product.
    # Encoding CL/F = lambda x Vd/F = 0.088 x 186 = 16.37 L/h (Table 1 rounds
    # CL/F to 16) reproduces the fitted lambda (and so t1/2 and AUCinf): Dose/CL
    # = 29.6 mg / 16.37 L/h = 1808 ng*h/mL (Table 1 AUCinf = 1817).
    lka <- fixed(log(0.78)); label("First-order absorption rate constant k01 (1/h)") # Table 1 lisdexamfetamine: k01 = 0.78 (0.63-0.98) 1/h
    ltlag <- fixed(log(1.5)); label("Absorption lag time (h)") # Table 1 lisdexamfetamine: tlag = 1.5 (1.3-1.7) h
    lcl <- fixed(log(16.37)); label("Apparent clearance CL/F (L/h)") # Table 1 lisdexamfetamine: CL/F = 16 (15-18) L/h = lambda 0.088 x Vd 186
    lvc <- fixed(log(186)); label("Apparent volume of distribution Vd/F (L)") # Table 1 lisdexamfetamine: Vd = 186 (166-209) L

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
