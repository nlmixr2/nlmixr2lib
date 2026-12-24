Jariyapamornkoon_2023_fosfomycin_iv_dog <- function() {
  description <- paste(
    "Veterinary (dog). One-compartment pharmacokinetic model of",
    "intravenous bolus fosfomycin disodium in healthy male beagles",
    "(Jariyapamornkoon 2023), with first-order elimination. Every dog was",
    "fitted individually in PKanalix (no population model) and the",
    "arithmetic means of the individual estimates (n = 5) are used as",
    "typical values. The dose supplied to this model is mg of fosfomycin",
    "disodium per kg (75 mg/kg salt = 57 mg/kg fosfomycin), the salt basis",
    "on which the paper's oral apparent parameters were computed;",
    "concentrations are plasma fosfomycin in ug/mL. The published",
    "one-compartment fit does not reproduce the early post-injection",
    "concentrations (observed mean 364 ug/mL at 15 min against about",
    "95 ug/mL simulated); see the vignette. The model carries no",
    "between-subject variability and the residual error, which was not",
    "reported, is fixed at zero. The oral fosfomycin tromethamine arms are",
    "Jariyapamornkoon_2023_fosfomycin_oral_dog."
  )
  reference <- paste(
    "Jariyapamornkoon N, Patthanachai K, Suanpairintr N. (2023).",
    "Plasma and Urine Pharmacokinetics of Oral Fosfomycin Tromethamine in",
    "Dogs. Veterinary Sciences 10(6):391. doi:10.3390/vetsci10060391"
  )
  vignette <- "Jariyapamornkoon_2023_fosfomycin_dog"

  # Amounts are mg of fosfomycin disodium per kg of body weight and volumes
  # are L/kg, so central / vc is mg/L = ug/mL of fosfomycin, the reported
  # plasma unit. Table 3 prints the volume in mL/kg and the clearance in
  # mL/kg/h; they are divided by 1000 below.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "fosfomycin", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "dog (beagle)",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "5.7 +/- 2.5 years (mean +/- SD, all six study dogs)",
    weight_range = "10.3-15.1 kg (mean 12.7 kg, all six study dogs)",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = paste(
      "Single IV bolus of fosfomycin disodium (Fosmicin) 75 mg/kg",
      "(57 mg/kg fosfomycin) through a cephalic venous catheter."
    ),
    regions = "Thailand (Faculty of Veterinary Science, Chulalongkorn University)",
    notes = paste(
      "Third period of a three-period crossover in six male beagles (7-day",
      "washout); plasma and urine from one dog were excluded for a sample",
      "collection problem, leaving n = 5. Plasma sampled at 0, 0.25, 0.5,",
      "0.75, 1, 2, 3, 4, 6, 8, 12, 24, 36 and 48 h; fosfomycin assayed by",
      "LC-MS/MS (plasma LLOQ 0.05 ug/mL); all dogs were below the limit of",
      "quantification after 24 h."
    )
  )

  ini({
    # Table 3 (IV 57 mg/kg column, n = 5): arithmetic means +/- SE of the
    # individual one-compartment IV-bolus PKanalix fits. The same table's
    # Kel = 0.36 1/h (t1/2beta 1.91 h) is not Cl / Vd (0.246 1/h); the
    # packaged elimination follows Cl / Vd. See the vignette for the dose-basis
    # and consistency checks.
    lcl <- fixed(log(0.18186)); label("Clearance Cl per kg (L/h/kg)") # Table 3 IV 57 mg/kg: Cl = 181.86 +/- 17.55 mL/kg x h
    lvc <- fixed(log(0.73916)); label("Volume of distribution of the central compartment Vd per kg (L/kg)") # Table 3 IV 57 mg/kg: Vd = 739.16 +/- 73.39 mL/kg

    propSd <- fixed(0); label("Proportional residual error on plasma fosfomycin; not reported (fraction)") # Not reported (individual fits only); fixed to 0
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(central) <- -kel * central

    # Dose in mg/kg of fosfomycin disodium and volume in L/kg give mg/L
    # = ug/mL of fosfomycin, the reported unit.
    Cc <- central / vc

    Cc ~ prop(propSd)
  })
}
