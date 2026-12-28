Diez_2024_menbutone_cattle_iv <- function() {
  description <- paste(
    "Preclinical (cattle). Two-compartment intravenous pharmacokinetic model",
    "for menbutone (genabilic acid) in 4-month-old female Holstein calves",
    "after a single 10 mg/kg intravenous injection (Diez 2024). Diez 2024",
    "fitted each calf individually in Phoenix WinNonlin (1/y weighting) and",
    "reported only the mean and SD of the individual estimates, so no",
    "between-subject variability or residual-error magnitude is available;",
    "every parameter is fixed at a published mean and the residual SD is",
    "fixed at zero. Clearance, central volume and peripheral volume are the",
    "Table 1 means; the intercompartmental clearance, which is not printed, is",
    "the product of the Table 1 mean k21 and peripheral volume. All states are",
    "per kg body weight (volumes in mL/kg, clearances in mL/h/kg, amounts in",
    "ug/kg). The intramuscular route was fitted separately with a",
    "one-compartment model; see modellib('Diez_2024_menbutone_cattle_im')."
  )
  reference <- paste(
    "Diez R, Rodriguez JM, Lopez C, de la Puente R, Sierra M, Diez MJ,",
    "Fernandez N, Garcia JJ, Sahagun AM (2024). Pharmacokinetic Pattern of",
    "Menbutone in Calves after Single Intravenous and Intramuscular",
    "Administration. Animals (Basel) 14(17):2540. doi:10.3390/ani14172540"
  )
  vignette <- "Diez_2024_menbutone"
  units <- list(time = "h", dosing = "ug/kg", concentration = "ug/mL")
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "menbutone", units = "ug/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "menbutone", units = "ug/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "cattle (Holstein calves)",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "4 months",
    weight_range = "95.4 +/- 21.0 kg (mean +/- SD)",
    sex_female_pct = 100,
    disease_state = "clinically healthy ruminant calves",
    dose_range = "menbutone 10 mg/kg as a single intravenous injection over 50-70 s (Digestosyva 100 mg/mL)",
    regions = "Spain (commercial farm, province of Leon)",
    notes = paste(
      "Diez 2024 Sections 2.2-2.3: twelve clinically healthy female Holstein",
      "ruminant calves, 4 months old, 95.4 +/- 21.0 kg, in a randomised",
      "two-period crossover (IV then IM, or IM then IV; n = 6 per sequence)",
      "with a 14-day washout, so every calf contributes both an intravenous",
      "and an intramuscular profile. The same twelve calves support the",
      "companion model Diez_2024_menbutone_cattle_im. Plasma was sampled",
      "predose and at 0.33, 0.66, 1, 1.5, 2, 3, 4, 6, 8, 10, 12 and 24 h after",
      "the intravenous dose and assayed by HPLC-PDA (LLOQ 0.2 ug/mL).",
      "Individual concentrations are in supplementary Table S2. No",
      "race/ethnicity data apply."
    )
  )

  ini({
    # Two-compartment intravenous-bolus disposition. Diez 2024 Table 1
    # ('Two-Compartmental' column) reports the mean +/- SD of the twelve
    # individual fits: Cl 71.9 mL/kg/h, V1 165.4 mL/kg, V2 145.0 mL/kg,
    # k10 1.31 /h, k12 2.11 /h, k21 0.47 /h, alpha 3.71 /h, beta 0.18 /h.
    # Means of individual fits are not mutually consistent (V1*k10 = 216.7
    # mL/kg/h against the reported Cl 71.9, and V1*k12/k21 = 742.5 mL/kg
    # against the reported V2 145.0), so one primary set is carried: the
    # printed Cl, V1 and V2 (V1 + V2 = 310.4 mL/kg = the reported Vss
    # exactly). The intercompartmental clearance is not printed; it is taken
    # as mean k21 * mean V2 = 0.47 * 145.0 = 68.15 mL/kg/h. With that Q the
    # terminal rate constant is 0.180 /h (Table 1 beta 0.18 /h; NCA lambda
    # 0.18 /h), and the model reproduces the mean concentrations of
    # supplementary Table S2 with the smallest error of the candidates the
    # vignette compares (Q = k12 * V1, Q back-solved from t1/2beta, the mean
    # micro-constants, the mean macro-constants).
    lcl <- fixed(log(71.9)); label("Total body clearance Cl (mL/h/kg)")  # Table 1, Cl, two-compartmental 71.9 mL/kg/h
    lvc <- fixed(log(165.4)); label("Central volume of distribution V1 (mL/kg)")  # Table 1, V1 165.4 mL/kg
    lvp <- fixed(log(145.0)); label("Peripheral volume of distribution V2 (mL/kg)")  # Table 1, V2 145.0 mL/kg
    lq <- fixed(log(68.15)); label("Intercompartmental clearance Q (mL/h/kg)")  # Table 1, k21 0.47 /h x V2 145.0 mL/kg

    propSd <- fixed(0); label("Proportional residual SD on menbutone plasma concentration; not reported (fraction)")  # Section 2.6: 1/y weighting, magnitude not reported
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    Cc ~ prop(propSd)
  })
}
