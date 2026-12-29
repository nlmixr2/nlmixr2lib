Wimbish_2024_hydromorphone_dog <- function() {
  description <- paste(
    "Preclinical (dog, Beagle).",
    "Two-compartment PK model for hydromorphone after a 0.1 mg/kg",
    "intravenous bolus immediately followed by a 0.01 mg/kg/h intravenous",
    "constant rate infusion for 48 h in healthy Beagle dogs.",
    "Individual compartmental fits in Phoenix WinNonlin 8.0 (two-stage,",
    "no population model), parameterised by micro-rate constants exactly",
    "as the authors report: a central volume Vc (L/kg), first-order",
    "elimination k10 and inter-compartmental rate constants k12 and k21.",
    "Typical values are the medians of the six individual fits (Table 1).",
    "Doses and volumes are per kilogram of body weight, so the dosed",
    "amount is ug/kg and central/vc is ng/mL. No between-animal",
    "variability or residual-error magnitude was reported.",
    sep = " "
  )
  reference <- paste(
    "Wimbish C, Lynch AM, Knych HK, Ueda Y, Messenger KM.",
    "Pharmacokinetics of a continuous intravenous infusion of",
    "hydromorphone in healthy dogs.",
    "Front Vet Sci. 2024;11:1362730.",
    "doi:10.3389/fvets.2024.1362730.",
    sep = " "
  )
  vignette <- "Wimbish_2024_hydromorphone_dog"
  units <- list(
    time = "h",
    dosing = "ug/kg",
    concentration = "ng/mL"
  )

  # Per-kg normalisation: the source reports doses in mg/kg and volumes in
  # L/kg, so the state amounts are ug/kg and central/vc is ug/L == ng/mL.
  compartmentData <- list(
    central = list(analyte = "hydromorphone", units = "ug/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "hydromorphone", units = "ug/kg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "dog (Beagle)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "5.8 +/- 2.6 years (mean +/- SD)",
    weight_range = "12.2 +/- 2.6 kg (mean +/- SD)",
    sex_female_pct = 100 * 2 / 6,
    disease_state = "Healthy, purpose-bred (4 male neutered, 2 female spayed)",
    dose_range = paste(
      "0.1 mg/kg intravenous bolus of hydromorphone into a cephalic",
      "catheter, immediately followed by an intravenous constant rate",
      "infusion of 0.01 mg/kg/h for 48 h."
    ),
    regions = "United States (NC State University, Raleigh, NC)",
    notes = paste(
      "Jugular blood samples at 0, 0.08, 1, 2, 4, 8, 12, 18, 24, 30, 32,",
      "40 and 48 h during the infusion and at 50, 52, 55 and 58 h after it",
      "stopped. Hydromorphone quantified by LC-MS/MS (LOQ 0.1 ng/mL).",
      "Samples drawn while an infusion line was occluded were kept in the",
      "fits. Sedation, nausea, heart and respiratory rates were recorded",
      "and summarised descriptively; no PK/PD model was fitted. See",
      "Wimbish 2024 Materials and methods and Table 1."
    )
  )

  ini({
    # Table 1 'Median (range)' column; two-compartment IV bolus + IV
    # infusion model "parameterized by microrate constants" (Methods,
    # Blood sampling and PK analysis), fitted separately to each dog. The
    # paper's K10 is the canonical kel. The four primary values reproduce
    # Table 1's secondary rows: CL = 0.9 * 2.0 = 1.8 L/h/kg = 30.0
    # mL/min/kg (printed 30.4), Q = 0.08 * 2.0 = 0.16 L/h/kg = 2.67
    # mL/min/kg (printed 2.7), bolus intercept 100 / 2.0 = 50 ng/mL
    # (printed A + B = 50.0) and T1/2k10 = log(2) / 0.9 = 0.77 h
    # (printed 0.8).
    lvc <- log(2.0); label("Central volume of distribution Vc (L/kg)") # Table 1: Vc = 2.0 (1.7-2.0) L/kg
    lkel <- log(0.9); label("Elimination rate constant from central K10 (1/h)") # Table 1: K10 = 0.9 (0.7-1.1) 1/h
    lk12 <- log(0.08); label("Rate constant central -> peripheral1 K12 (1/h)") # Table 1: K12 = 0.08 (0.06-0.15) 1/h
    lk21 <- log(0.07); label("Rate constant peripheral1 -> central K21 (1/h)") # Table 1: K21 = 0.07 (0.03-0.10) 1/h

    # Weighting 1/Y*Y (Methods) is a proportional error model; its
    # magnitude was not reported.
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # Not reported; fixed to 0
  })

  model({
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    d/dt(central) <- k21 * peripheral1 - k12 * central - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Amount in ug/kg over volume in L/kg gives ug/L == ng/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
