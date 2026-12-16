Diez_2024_menbutone_cattle_im <- function() {
  description <- paste(
    "Preclinical (cattle). One-compartment first-order-absorption",
    "pharmacokinetic model for menbutone (genabilic acid) in 4-month-old",
    "female Holstein calves after a single 10 mg/kg intramuscular injection",
    "into the neck (Diez 2024). Diez 2024 fitted each calf individually in",
    "Phoenix WinNonlin (1/y weighting) and reported only the mean and SD of",
    "the individual estimates, so no between-subject variability or",
    "residual-error magnitude is available; every parameter is fixed at a",
    "published mean and the residual SD is fixed at zero. Because only the",
    "intramuscular route is modelled, clearance and volume are apparent",
    "(Cl/F and V/F); the compartmental fraction of the dose absorbed was 83.5",
    "percent. All states are per kg body weight (volume in mL/kg, clearance in",
    "mL/h/kg, amounts in ug/kg). The intravenous route was fitted separately",
    "with a two-compartment model; see",
    "modellib('Diez_2024_menbutone_cattle_iv')."
  )
  reference <- paste(
    "Diez R, Rodriguez JM, Lopez C, de la Puente R, Sierra M, Diez MJ,",
    "Fernandez N, Garcia JJ, Sahagun AM (2024). Pharmacokinetic Pattern of",
    "Menbutone in Calves after Single Intravenous and Intramuscular",
    "Administration. Animals (Basel) 14(17):2540. doi:10.3390/ani14172540"
  )
  vignette <- "Diez_2024_menbutone"
  units <- list(time = "h", dosing = "ug/kg", concentration = "ug/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "menbutone", units = "ug/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "menbutone", units = "ug/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "cattle (Holstein calves)",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "4 months",
    weight_range = "95.4 +/- 21.0 kg (mean +/- SD)",
    sex_female_pct = 100,
    disease_state = "clinically healthy ruminant calves",
    dose_range = "menbutone 10 mg/kg as a single intramuscular injection into the neck (Digestosyva 100 mg/mL)",
    regions = "Spain (commercial farm, province of Leon)",
    notes = paste(
      "Diez 2024 Sections 2.2-2.3: twelve clinically healthy female Holstein",
      "ruminant calves, 4 months old, 95.4 +/- 21.0 kg, in a randomised",
      "two-period crossover (IV then IM, or IM then IV; n = 6 per sequence)",
      "with a 14-day washout, so every calf contributes both an intravenous",
      "and an intramuscular profile. The same twelve calves support the",
      "companion model Diez_2024_menbutone_cattle_iv. Plasma was sampled",
      "predose and at 0.5, 1, 1.5, 2, 3, 4, 6, 8, 10, 12 and 24 h after the",
      "intramuscular dose and assayed by HPLC-PDA (LLOQ 0.2 ug/mL).",
      "Individual concentrations are in supplementary Table S3. No",
      "race/ethnicity data apply."
    )
  )

  ini({
    # One-compartment first-order absorption. Diez 2024 Table 2
    # ('One-Compartmental' column) reports the mean +/- SD of the twelve
    # individual fits: k01 1.63 /h, k10 0.18 /h, V/F 535.9 mL/kg and
    # Cl/F 88.2 mL/kg/h. Means of individual fits are not mutually
    # consistent (V/F * k10 = 96.5 mL/kg/h against the reported Cl/F 88.2),
    # so the three printed rate/volume/clearance means k01, V/F and Cl/F are
    # carried and the elimination rate constant follows as Cl/F / (V/F) =
    # 0.1646 /h (t1/2 4.21 h; Table 2 t1/2k10 4.30 h, NCA t1/2lambda 4.67 h).
    # This set reproduces the mean concentrations of supplementary Table S3
    # more closely than V/F, k01 and k10 do (median error -2.9 vs -7.1
    # percent; Dose / (Cl/F) = 113.4 vs 103.7 ug*h/mL against the reported
    # compartmental AUC0-inf of 115.6 ug*h/mL).
    lka <- fixed(log(1.63)); label("First-order absorption rate constant k01 (1/h)")  # Table 2, k01 1.63 /h
    lcl <- fixed(log(88.2)); label("Apparent clearance Cl/F (mL/h/kg)")  # Table 2, Cl/F, one-compartmental 88.2 mL/kg/h
    lvc <- fixed(log(535.9)); label("Apparent volume of distribution V/F (mL/kg)")  # Table 2, V/F 535.9 mL/kg

    propSd <- fixed(0); label("Proportional residual SD on menbutone plasma concentration; not reported (fraction)")  # Section 2.6: 1/y weighting, magnitude not reported
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc

    Cc ~ prop(propSd)
  })
}
