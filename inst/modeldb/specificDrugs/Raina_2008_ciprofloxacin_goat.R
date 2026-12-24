Raina_2008_ciprofloxacin_goat <- function() {
  description <- paste(
    "Preclinical (goat).",
    "Two-compartment PK model for ciprofloxacin after a single 4 mg/kg",
    "intravenous bolus in healthy goats, with a urinary-excretion",
    "compartment. Individual compartmental fits in TopFit 2.0 (two-stage,",
    "no population model), parameterised by micro-rate constants exactly",
    "as the authors report: a central volume Vc (L/kg), first-order",
    "elimination Kel and inter-compartmental rate constants K12 and K21.",
    "Typical values are the means of the six individual fits (Table 1).",
    "The fraction of the dose excreted unchanged in urine (29.7%, Table 2,",
    "a separate group of four goats) splits Kel into a urinary arm.",
    "Doses and volumes are per kilogram of body weight, so the dosed",
    "amount is mg/kg and central/vc is ug/mL. No between-animal",
    "variability or residual-error magnitude was reported.",
    sep = " "
  )
  reference <- paste(
    "Raina R, Prawez S, Dimitrova DJ, Pankaj NK, Verma PK.",
    "Disposition kinetics and urinary excretion of ciprofloxacin in goats",
    "following single intravenous administration.",
    "J Vet Sci. 2008;9(3):241-245.",
    "doi:10.4142/jvs.2008.9.3.241.",
    sep = " "
  )
  vignette <- "Raina_2008_ciprofloxacin_goat"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  # Per-kg normalisation: the source reports the dose in mg/kg and volumes
  # in L/kg, so the state amounts are mg/kg and central/vc is mg/L == ug/mL.
  compartmentData <- list(
    central = list(analyte = "ciprofloxacin", units = "mg/kg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "ciprofloxacin", units = "mg/kg", specimen = "serum", verified = FALSE),
    urine = list(analyte = "ciprofloxacin", units = "mg/kg", specimen = "urine", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "goat",
    n_subjects = 10L,
    n_studies = 1L,
    weight_range = "15-20 kg",
    disease_state = "Clinically healthy, de-wormed goats; breed and sex not reported",
    dose_range = paste(
      "Single 4 mg/kg intravenous bolus of ciprofloxacin hydrochloride",
      "monohydrate into the jugular vein."
    ),
    regions = "India (Jammu)",
    notes = paste(
      "Phase I (serum disposition): six goats, jugular blood at 0, 2.5, 5,",
      "10, 20, 30, 45, 60 and 90 min and 2, 3, 4, 6, 9 and 12 h. Phase II",
      "(urinary excretion): four goats in metabolic stalls, total urine",
      "collected over 0-3, 3-6, 6-9, 9-12, 12-24, 24-36 and 36-48 h.",
      "Ciprofloxacin quantified by agar-well microbiological assay",
      "(E. coli ATCC 25922; LLOQ 0.015 ug/mL). In vitro serum protein",
      "binding 41.0 +/- 13.1%. See Raina 2008 Materials and Methods."
    )
  )

  ini({
    # Table 1 'Compartmental analysis' rows (Mean +/- SD of the six
    # individual two-compartment fits, TopFit 2.0). The paper's Kel is the
    # canonical kel. The four primary values reproduce Table 1's hybrid rows
    # to within 3%: C0 = 4 / 0.918 = 4.36 ug/mL (printed Cop 4.470),
    # alpha = 8.13 1/h (printed 8.224), beta = 0.434 1/h (printed 0.446),
    # t1/2beta = 1.60 h (printed 1.630).
    lvc <- log(0.918); label("Central volume of distribution Vc (L/kg)") # Table 1: Vc = 0.918 +/- 0.06 L/kg
    lkel <- log(0.926); label("Elimination rate constant from central Kel (1/h)") # Table 1: Kel = 0.926 +/- 0.13 1/h
    lk12 <- log(3.826); label("Rate constant central -> peripheral1 K12 (1/h)") # Table 1: K12 = 3.826 +/- 0.89 1/h
    lk21 <- log(3.814); label("Rate constant peripheral1 -> central K21 (1/h)") # Table 1: K21 = 3.814 +/- 1.22 1/h

    # Cumulative urinary recovery of unchanged ciprofloxacin by the 36-48 h
    # collection; a measured mass-balance fraction, not a fitted value.
    fe <- fixed(0.297); label("Fraction of the dose excreted unchanged in urine (fraction)") # Table 2: cumulative recovery 29.70 +/- 10.34% (36-48 h row)

    # Residual-error model and weighting were not reported.
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # Not reported; fixed to 0
  })

  model({
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    d/dt(central) <- k21 * peripheral1 - k12 * central - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # Unchanged drug excreted in urine: the renal share fe of total elimination.
    d/dt(urine) <- fe * kel * central

    # Amount in mg/kg over volume in L/kg gives mg/L == ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
