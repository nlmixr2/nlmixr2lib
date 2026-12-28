Jariyapamornkoon_2023_fosfomycin_oral_dog <- function() {
  description <- paste(
    "Veterinary (dog). One-compartment pharmacokinetic model of oral",
    "fosfomycin tromethamine in healthy male beagles (Jariyapamornkoon",
    "2023), with first-order absorption without lag time and first-order",
    "elimination. Every dog was fitted individually in PKanalix (no",
    "population model) and the arithmetic means of the individual",
    "estimates were reported separately for 40 mg/kg and 80 mg/kg",
    "fosfomycin (75 and 150 mg/kg fosfomycin tromethamine); DOSE_HIGH",
    "selects between the two parameter sets. Clearance and volume are",
    "apparent (Cl/F, Vd/F) and refer to the dose of the tromethamine",
    "SALT, so the dose supplied to this model is mg of fosfomycin",
    "tromethamine per kg (75 mg/kg salt = 40 mg/kg fosfomycin);",
    "concentrations are plasma fosfomycin in ug/mL. The model carries no",
    "between-subject variability and the residual error, which was not",
    "reported, is fixed at zero. The intravenous fosfomycin disodium arm",
    "is Jariyapamornkoon_2023_fosfomycin_iv_dog."
  )
  reference <- paste(
    "Jariyapamornkoon N, Patthanachai K, Suanpairintr N. (2023).",
    "Plasma and Urine Pharmacokinetics of Oral Fosfomycin Tromethamine in",
    "Dogs. Veterinary Sciences 10(6):391. doi:10.3390/vetsci10060391"
  )
  vignette <- "Jariyapamornkoon_2023_fosfomycin_dog"

  # Amounts are mg of fosfomycin tromethamine per kg of body weight and
  # volumes are L/kg, so central / vc is mg/L = ug/mL of fosfomycin, the
  # reported plasma unit. Table 3 prints volumes in mL/kg and clearances in
  # mL/kg/h; they are divided by 1000 below.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(analyte = "fosfomycin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "fosfomycin", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    DOSE_HIGH = list(
      description = "Dose level of the oral occasion: 1 = 80 mg/kg fosfomycin (150 mg/kg fosfomycin tromethamine), 0 = 40 mg/kg fosfomycin (75 mg/kg fosfomycin tromethamine).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (40 mg/kg fosfomycin = 75 mg/kg fosfomycin tromethamine, single oral dose)",
      notes = paste(
        "Time-fixed within an occasion. Jariyapamornkoon 2023 gave both oral",
        "doses to the same six dogs in a three-period crossover (7-day",
        "washout), fitted every dog and dose individually and summarised the",
        "estimates separately per dose; the indicator selects the 40 mg/kg",
        "or the 80 mg/kg column of Table 3. Only the two studied doses are",
        "represented: the model does not interpolate between or extrapolate",
        "beyond them."
      ),
      source_name = "Treatment (Table 3 column: PO 40 mg/kg / PO 80 mg/kg)"
    )
  )

  population <- list(
    species = "dog (beagle)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "5.7 +/- 2.5 years (mean +/- SD)",
    weight_range = "10.3-15.1 kg (mean 12.7 kg)",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = paste(
      "Single oral dose of fosfomycin tromethamine (Monurol granules",
      "dissolved in drinking water, at least 30 min before a meal) of",
      "75 mg/kg (40 mg/kg fosfomycin) or 150 mg/kg (80 mg/kg fosfomycin);",
      "n = 6 per dose."
    ),
    regions = "Thailand (Faculty of Veterinary Science, Chulalongkorn University)",
    notes = paste(
      "Three-period, three-treatment crossover in the same six male beagles",
      "with a 7-day washout; the third period was 57 mg/kg fosfomycin",
      "(75 mg/kg fosfomycin disodium) IV, the bioavailability reference.",
      "Plasma sampled at 0, 0.25, 0.5, 0.75, 1, 2, 3, 4, 6, 8, 12, 24, 36",
      "and 48 h; fosfomycin assayed by LC-MS/MS (plasma LLOQ 0.05 ug/mL).",
      "Urine was also sampled by catheter but no urine volumes were",
      "recorded, so only descriptive urine concentration parameters",
      "(Table 4) are available."
    )
  )

  ini({
    # Table 3 (PO columns): arithmetic means +/- SE of the individual
    # one-compartment (first-order absorption, no lag, linear elimination)
    # PKanalix fits, n = 6 dogs per dose. Cl/F and Vd/F were computed from the
    # tromethamine-salt dose: Cl/F * AUC0-inf = 0.5305 * 145.75 = 77 mg/kg and
    # 0.47535 * 358.16 = 170 mg/kg, against salt doses of 75 and 150 mg/kg
    # (fosfomycin doses 40 and 80 mg/kg would give half that).
    lka <- fixed(log(1.91)); label("First-order absorption rate constant Ka, 40 mg/kg (1/h)") # Table 3 PO 40 mg/kg: Ka = 1.91 +/- 0.44 1/h
    lka_highdose <- fixed(log(1.31)); label("First-order absorption rate constant Ka, 80 mg/kg (1/h)") # Table 3 PO 80 mg/kg: Ka = 1.31 +/- 0.30 1/h
    lcl <- fixed(log(0.53050)); label("Apparent clearance Cl/F per kg, 40 mg/kg (L/h/kg)") # Table 3 PO 40 mg/kg: Cl/F = 530.50 +/- 40.65 mL/kg x h
    lcl_highdose <- fixed(log(0.47535)); label("Apparent clearance Cl/F per kg, 80 mg/kg (L/h/kg)") # Table 3 PO 80 mg/kg: Cl/F = 475.35 +/- 22.81 mL/kg x h
    lvc <- fixed(log(2.07655)); label("Apparent volume of distribution Vd/F per kg, 40 mg/kg (L/kg)") # Table 3 PO 40 mg/kg: Vd/F = 2076.55 +/- 205.39 mL/kg
    lvc_highdose <- fixed(log(1.72836)); label("Apparent volume of distribution Vd/F per kg, 80 mg/kg (L/kg)") # Table 3 PO 80 mg/kg: Vd/F = 1728.36 +/- 130.17 mL/kg

    propSd <- fixed(0); label("Proportional residual error on plasma fosfomycin; not reported (fraction)") # Not reported (individual fits only); fixed to 0
  })

  model({
    # DOSE_HIGH selects the 80 mg/kg column of Table 3, 0 the 40 mg/kg column.
    hi <- DOSE_HIGH
    lo <- 1 - DOSE_HIGH
    ka <- exp(lo * lka + hi * lka_highdose)
    cl <- exp(lo * lcl + hi * lcl_highdose)
    vc <- exp(lo * lvc + hi * lvc_highdose)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg/kg of fosfomycin tromethamine and volume in L/kg give mg/L
    # = ug/mL of fosfomycin, the reported unit.
    Cc <- central / vc

    Cc ~ prop(propSd)
  })
}
