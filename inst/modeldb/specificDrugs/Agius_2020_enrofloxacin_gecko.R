Agius_2020_enrofloxacin_gecko <- function() {
  description <- paste(
    "Veterinary (Asian house gecko, Hemidactylus frenatus).",
    "Two-compartment PK model with first-order oral absorption for",
    "enrofloxacin after a single 10 mg/kg oral dose in adult geckos kept at",
    "24-26 degC. Agius 2020 sampled destructively (three geckos euthanised",
    "per time point, 1-72 h) and fitted the two-compartment model to the",
    "mean concentration-time profile in PKSolver (naive pooled), so the",
    "model has no between-animal variability and no residual error. Dose",
    "and volumes are body-weight normalised (mg/kg, L/kg), so amt is given",
    "in mg/kg and Cc is returned in ug/mL. Disposition micro-constants and",
    "the apparent central volume come from Table 3 (k10 0.33 1/h, k12 0.37",
    "1/h, k21 0.063 1/h, V/F 0.35 L/kg). The absorption rate constant is not",
    "printed anywhere in the paper; ka = 1.00 1/h is fixed at the value",
    "back-solved by the maintainers from the Table 3 MRT0-inf and the",
    "Supplement 1 mean profile (see the vignette). The metabolite",
    "ciprofloxacin was analysed by NCA only and is not modelled.",
    sep = " "
  )
  reference <- paste(
    "Agius JE, Kimble B, Govendir M, Rose K, Pollard CL, Phalen DN. (2020).",
    "Pharmacokinetic profile of enrofloxacin and its metabolite",
    "ciprofloxacin in Asian house geckos (Hemidactylus frenatus) after",
    "single-dose oral administration of enrofloxacin. Veterinary and Animal",
    "Science 9:100116. doi:10.1016/j.vas.2020.100116.",
    sep = " "
  )
  vignette <- "Agius_2020_enrofloxacin_gecko"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )
  dosing <- "depot"

  # All three states hold enrofloxacin as body-weight-normalised amounts
  # (mg/kg), because the dose is 10 mg/kg and Table 3 reports V/F and V2/F in
  # L/kg. verified = TRUE: the analyte is enrofloxacin (Experimental design:
  # Enrotril 25 mg/mL given orally) and the sampled matrix is plasma from
  # carotid whole blood (Experimental design; Quantification).
  compartmentData <- list(
    depot = list(analyte = "enrofloxacin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "enrofloxacin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "enrofloxacin", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "Asian house gecko (Hemidactylus frenatus)",
    n_subjects = 24L,
    n_studies = 1L,
    weight_range = "3.0-4.5 g",
    weight_mean = "3.4 g",
    sex_female_pct = 41.7,
    disease_state = "healthy, wild-caught adults (body condition score >= 3 of 5)",
    dose_range = "single 10 mg/kg oral dose of enrofloxacin (Enrotril 25 mg/mL) placed in the back of the oral cavity with a blunt 29G insulin syringe",
    regions = "Australia (captured on Christmas Island; housed in a biosecure facility)",
    housing = "individually housed; 24-26 degC ambient, 80-85% relative humidity, 12 h photoperiod; fasted for three days before dosing and throughout the study",
    design = "Destructive sampling: 24 geckos (10 female, 14 male) randomised to eight groups of three; one group euthanised at baseline and one at each of 1, 2, 6, 12, 24, 48 and 72 h after dosing. 21 geckos were dosed.",
    bioanalysis = "HPLC with fluorescence detection (excitation 280 nm, emission 450 nm); standard curves 0.039-10 ug/mL in water; enrofloxacin LLOQ 2.53 ng/mL.",
    protein_binding = "Preliminary plasma protein binding 51.33% for enrofloxacin and 27.92% for ciprofloxacin (ultrafiltration, one concentration in duplicate).",
    notes = "Animals and housing; Experimental design; Results. Individual and mean plasma concentrations are in Table 2 and Supplement 1. No per-animal weights are published."
  )

  ini({
    # Disposition parameters: Agius 2020 Table 3, enrofloxacin column, from the
    # PKSolver two-compartment fit to the mean profile. Table 3 labels V/F
    # 'apparent volume of distribution during terminal phase' and V2/F 'volume
    # of distribution for central compartment', but the printed numbers
    # require the opposite: CL/F / k10 = 0.12 / 0.33 = 0.36 ~ V/F (0.35),
    # and CL2/F / k21 = 0.13 / 0.063 = 2.06 ~ V2/F (2.04). V/F is therefore
    # the central volume. The micro-constants are encoded, rather than CL/F
    # and CL2/F, because the latter are rounded to two decimals (CL/F = 0.12
    # vs Dose / AUC0-inf = 10 / 86.16 = 0.116).
    lkel <- log(0.33)
    label("Elimination rate constant from the central compartment k10 (1/h)") # Table 3, row 'k10' = 0.33 1/h
    lk12 <- log(0.37)
    label("Central-to-peripheral rate constant k12 (1/h)") # Table 3, row 'k12' = 0.37 1/h
    lk21 <- log(0.063)
    label("Peripheral-to-central rate constant k21 (1/h)") # Table 3, row 'k21' = 0.063 1/h
    lvc <- log(0.35)
    label("Apparent central volume of distribution V/F (L/kg)") # Table 3, row 'V/F' = 0.35 L/kg (central volume; see the footnote note above)

    # Absorption rate constant: NOT REPORTED in Agius 2020 (absent from
    # Table 3, the text, Figure 1 and Supplement 1). Back-solved by the
    # maintainers: (i) a one-parameter least-squares fit of ka to the
    # Supplement 1 mean concentrations, holding the Table 3 values above,
    # gives ka = 1.000 1/h; (ii) MRT0-inf = 1/ka + MRT_iv with Table 3
    # MRT0-inf = 21.60 h gives 0.99-1.02 1/h depending on which rounded
    # Table 3 values form MRT_iv. Fixed at 1.00 1/h; recorded as an author
    # query in the vignette.
    lka <- fixed(log(1.00))
    label("First-order oral absorption rate constant, back-solved (1/h)") # not in source; maintainers' back-solve from Table 3 MRT0-inf and Supplement 1 mean profile

    # Residual error: none reported. PKSolver fitted the mean profile of three
    # destructively sampled geckos per time point, so no error model or
    # variability estimate is available. Fixed at zero.
    propSd <- fixed(0)
    label("Proportional residual error; not reported in source (fraction)") # Pharmacokinetic analysis: naive-pooled PKSolver fit of mean concentrations, no error model reported
  })

  model({
    # 1. Parameters. No between-animal variability: each gecko contributed a
    #    single sample, and the authors fitted the mean profile.
    ka <- exp(lka)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    vc <- exp(lvc)

    # 2. Two-compartment model with first-order absorption and no lag
    #    (Pharmacokinetic analysis: two-compartment model, calculations as in
    #    Riviere 2011, fitted in PKSolver). Table 3 parameters are apparent
    #    (per bioavailability), so no f() is applied.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 3. Observation: mg/kg / (L/kg) = mg/L = ug/mL, the paper's unit.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
