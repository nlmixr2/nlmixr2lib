Itami_2016_tramadol_young_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Two-compartment intravenous-bolus pharmacokinetic",
    "model for tramadol in young (2-year-old) healthy beagle dogs given a single",
    "4 mg/kg IV bolus (Itami 2016). Each dog was fitted individually by weighted",
    "(1/y^2) least squares in the MULTI program and the group parameters are the",
    "per-group summaries of Table 1: the central volume V1 (median) and the",
    "elimination (Kel) and distribution (K12, K21) rate constants (means), which",
    "are the quantities the authors used for their own dosing simulations.",
    "Parameters are per kg body weight. No between-subject variability or",
    "residual-error model was reported (two-stage individual fits), so the",
    "parameters are the published group values and the residual SD is fixed at",
    "zero. The middle-aged (8-10-year-old) group of the same paper is the",
    "separate model Itami_2016_tramadol_middleAged_dog."
  )
  reference <- paste(
    "Itami T, Saito Y, Ishizuka T, Tamura J, Umar MA, Inoue H, Miyoshi K,",
    "Yamashita K (2016). Comparison of pharmacokinetics of tramadol between young",
    "and middle-aged dogs. J Vet Med Sci 78(6):1031-1034.",
    "doi:10.1292/jvms.15-0638"
  )
  vignette <- "Itami_2016_tramadol_dog"

  # Volumes are L/kg and the dose is mg/kg, so central/vc is mg/L; the factor
  # 1000 converts to the ng/mL of the HPLC assay and of Table 1 / Figure 1.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "tramadol", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tramadol", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 6,
    n_studies = 1,
    age_range = "2 years",
    weight_range = "13.1 +/- 1.0 kg (mean +/- SD)",
    sex_female_pct = 33.3,
    disease_state = "healthy (physical examination, complete blood count and serum biochemistry normal)",
    dose_range = "4 mg/kg single intravenous bolus (cephalic vein)",
    regions = "Japan",
    notes = paste(
      "Itami 2016 Materials and Methods: young group of six beagles, 2 years old,",
      "four males and two females, 13.1 +/- 1.0 kg, fasted 12 h. Tramadol (Tramal)",
      "4 mg/kg IV bolus; jugular-vein plasma at 2, 5, 10, 15, 20, 30, 45 min and 1,",
      "1.5, 2, 3, 4, 5, 6, 12, 24, 48, 72 h; HPLC-fluorescence assay with a",
      "detection limit of 168 ng/mL in plasma (16.8-fold dilution of a 10 ng/mL",
      "extract LOQ). All young dogs were below that limit from 4 h onward."
    )
  )

  ini({
    # Two-compartment IV-bolus disposition fitted per dog (MULTI, weighting
    # 1/y^2) and summarised per group in Itami 2016 Table 1, young dogs (n = 6).
    # V1 is printed as median [range] (non-normal); the rate constants as
    # mean +/- SD. Kel x V1 = 0.78 x 2.30 = 1.794 L/h/kg = 29.9 mL/min/kg
    # reproduces the printed CLtot exactly, and the authors' own CRI design
    # (0.72 mg/kg/h for 400 ng/mL, Discussion) is 0.72 / 1.794 = 0.401 mg/L, so
    # this is the set the paper simulates with.
    lvc <- fixed(log(2.30)); label("Central volume V1 (L/kg)") # Table 1, V1, young = 2.30 [1.97-3.31] (median [range])
    lkel <- fixed(log(0.78)); label("Elimination rate constant Kel (1/h)") # Table 1, Kel, young = 0.78 +/- 0.17
    lk12 <- fixed(log(3.32)); label("Central-to-peripheral rate constant K12 (1/h)") # Table 1, K12, young = 3.32 +/- 1.84
    lk21 <- fixed(log(3.43)); label("Peripheral-to-central rate constant K21 (1/h)") # Table 1, K21, young = 3.43 +/- 1.48

    propSd <- fixed(0); label("Proportional residual SD; not reported (fraction)") # Itami 2016 reports no residual-error model (two-stage individual fits, 1/y^2 weighting)
  })

  model({
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    cl <- kel * vc
    vp <- vc * k12 / k21

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- 1000 * central / vc

    Cc ~ prop(propSd)
  })
}
