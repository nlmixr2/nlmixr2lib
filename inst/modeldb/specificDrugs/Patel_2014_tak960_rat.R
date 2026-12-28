Patel_2014_tak960_rat <- function() {
  description <- paste(
    "Preclinical (rat). One-compartment oral (first-order absorption) PK",
    "model for the investigational Polo-like kinase (PLK) inhibitor TAK-960",
    "in male Sprague-Dawley rats, fitted by Patel 2014 and used to derive",
    "exposure metrics (Cmax, AUC) for an in vivo neutropenia schedule",
    "experiment. Apparent volume and clearance are per kilogram body weight.",
    "Parameters are typical values from the Phoenix fit (Figure S4C); the",
    "reported CV% are estimate precision, not between-rat variability, so no",
    "IIV is encoded.",
    sep = " "
  )
  reference <- paste(
    "Patel M, Palani S, Chakravarty A, Yang J, Shyu WC, Mettetal JT.",
    "Dose schedule optimization and the pharmacokinetic driver of",
    "neutropenia. PLoS One. 2014;9(10):e109892.",
    "doi:10.1371/journal.pone.0109892. PMCID: PMC4215876.",
    "Rat PK parameters: Figure S4C (Supplement); Methods, Rat PK and ANC",
    "measurements.",
    sep = " "
  )
  vignette <- "Patel_2014_neutropenia_schedule"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "mg/L"
  )

  compartmentData <- list(
    depot = list(analyte = "TAK-960", units = "mg/kg", specimen = "not applicable", verified = TRUE),
    central = list(analyte = "TAK-960", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley, male)",
    n_subjects = 3L,
    disease_state = "Healthy male Sprague-Dawley rats, 8-10 weeks of age",
    dose_range = "Single oral (gavage) doses of 7 and 14 mg/kg for PK; 1, 2, 7 and 14 mg/kg on various schedules for the neutropenia experiment",
    regions = "In vivo rat study (Millennium Pharmaceuticals; IACUC protocol 08-009)",
    notes = paste(
      "PK estimated in Phoenix (Pharsight) from plasma samples at 0, 0.5, 1,",
      "2, 4, 8 and 24 h. Concentration unit in Figure S4A is ng/mL",
      "(1 mg/L = 1000 ng/mL). Absorption is rate-limiting here (Ka < Ke),",
      "giving a tmax near 4 h as in Figure S4A."
    )
  )

  ini({
    # Rat TAK-960 one-compartment oral PK (Figure S4C). Apparent (oral)
    # parameters per kg: dose in mg/kg, Vc in L/kg, Cc in mg/L. The source
    # reports Ke directly; CL/F is derived as Ke * Vc/F.
    lka <- log(0.17)
    label("TAK-960 first-order absorption rate Ka (1/h)") # Figure S4C: Ka = 0.17 1/h (CV 37.14%)
    lvc <- log(8.16719)
    label("TAK-960 apparent central volume Vc/F (L/kg)") # Figure S4C: V = 8167.19 mL/kg (CV 39.50%)
    lcl <- log(0.29 * 8.16719)
    label("TAK-960 apparent clearance CL/F = Ke * Vc/F (L/h/kg)") # Figure S4C: Ke = 0.29 1/h (CV 32.77%), Vc/F = 8.16719 L/kg

    # Placeholder residual so rxode2 accepts the observation; Figure S4B
    # shows a fit but the residual error magnitude is not reported.
    propSd <- fixed(0.1)
    label("Placeholder proportional residual error on concentration (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    cl <- exp(lcl)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
