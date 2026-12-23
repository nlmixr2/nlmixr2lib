Eydelman_2026_cannabidiol_iv_rat <- function() {
  description <- paste(
    "Preclinical (rat). Two-compartment intravenous PK model for cannabidiol (CBD)",
    "solution given as an IV bolus: a central compartment (plasma) with first-order",
    "elimination (kel) exchanging bidirectionally with a brain compartment",
    "(k_central_brain / k_brain_central), with no elimination from the brain. This",
    "is the companion intravenous arm of the Eydelman 2026 nose-to-brain study and",
    "the source of the elimination rate constant and central volume reused by the",
    "intranasal model (Eydelman_2026_cannabidiol_intranasal_rat). Identified by",
    "naive averaging of destructive single-timepoint mean plasma concentrations",
    "with PKSolver compartmental analysis (Eydelman 2026 Table 2, 'IV Plasma'",
    "column).",
    sep = " "
  )
  reference <- paste(
    "Eydelman I, Ben-Shabat S, Sintov AC. Pharmacokinetic Modeling of the",
    "'Nose-to-Brain' Pathway as Demonstrated by Intranasal Administration of",
    "Cannabidiol-Loaded Nanoparticles. Pharmaceuticals (Basel). 2026;19(3):456.",
    "doi:10.3390/ph19030456",
    sep = " "
  )
  vignette <- "Eydelman_2026_cannabidiol"
  units <- list(time = "min", dosing = "ng", concentration = "ng/mL")
  dosing <- "central"

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "cannabidiol", units = "ng", specimen = "plasma", verified = TRUE),
    brain = list(analyte = "cannabidiol", units = "ng", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley, male)",
    n_subjects = NA_integer_,
    n_studies = 1,
    age_range = "not reported",
    weight_range = "250-300 g",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = "single intravenous (tail vein) bolus of 100 ug CBD (0.36 +/- 0.01 mg/kg) in 5% ethanol / 0.75% Tween-80 saline",
    regions = "Israel",
    notes = paste(
      "Destructive design: each animal provides a single plasma (and brain)",
      "timepoint, 6-12 animals per timepoint per route (Section 2). Parameters are",
      "a naive-pooled PKSolver compartmental fit to the per-timepoint MEAN plasma",
      "concentrations ('plasma CBD after the IV route was best fit by the",
      "two-compartmental model', Section 2); no between-animal variability or",
      "residual-error magnitude is reported, so the model is a typical-value model",
      "(propSd fixed at 0)."
    )
  )

  ini({
    # Eydelman 2026 Table 2, 'IV Plasma' column (naive-pooled PKSolver fit).
    # Rate constants are 1/min; amounts in ng (dose 100 ug = 100000 ng), V1 in
    # mL, so Cc is in ng/mL (matching Figure 2).
    lkel <- log(0.0275); label("Elimination rate constant from central, paper K10 (1/min)") # Table 2 IV 'K10' 0.0275
    lk_central_brain <- log(0.0897); label("Central-to-brain distribution rate constant, paper K12 (1/min)") # Table 2 IV 'K12' 0.0897
    lk_brain_central <- log(0.0146); label("Brain-to-central distribution rate constant, paper K21 (1/min)") # Table 2 IV 'K21' 0.0146
    lvc <- log(276); label("Central volume of distribution, paper V1 (mL)") # Table 2 IV 'V1' 276 mL

    # No residual-error magnitude is reported (PKSolver fit to mean data).
    propSd <- fixed(0); label("Proportional residual error on plasma concentration; 0 -- not reported in the source (fraction)") # Section 3.10: compartmental analysis of mean data; no residual error reported
  })
  model({
    kel <- exp(lkel)
    k_central_brain <- exp(lk_central_brain)
    k_brain_central <- exp(lk_brain_central)
    vc <- exp(lvc)

    # Standard two-compartment IV disposition with the brain as the outer
    # (peripheral) compartment (Section 2, 'the specific two-compartmental model
    # in which the brain is the outer compartment'); elimination from central
    # only.
    d/dt(central) <- k_brain_central * brain - (kel + k_central_brain) * central
    d/dt(brain) <- k_central_brain * central - k_brain_central * brain

    # Plasma concentration is the fitted output (Figure 2). The brain amount is a
    # structural output: its disposition constants are identified from the plasma
    # profile, not fitted to the measured brain-tissue data (Figure 4), so it is
    # exposed as an amount rather than as a validated brain concentration.
    Cc <- central / vc
    Abrain <- brain
    Cc ~ prop(propSd)
  })
}
