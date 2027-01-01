Roelofsen_2022_flucloxacillin_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female CD-1; thigh infection model).",
    "Population pharmacokinetic model of total flucloxacillin in infected",
    "mice from Roelofsen 2022 (Table 1): a one-compartment model with",
    "first-order absorption and saturable (Michaelis-Menten) elimination,",
    "with between-subject variability on the Michaelis-Menten constant KM",
    "and a combined (additive plus proportional) residual error. The",
    "authors present the model assuming 100% bioavailability and for a 1 kg",
    "mouse, so V, Vmax and KM are the apparent values on that basis and",
    "doses are entered in mg (a mg/kg dose times a 1 kg mouse). This PK",
    "model provides the unbound concentration-time profile used to compute",
    "the PK/PD index (%fT > MIC) that drives the per-isolate sigmoid Emax",
    "dose-response models in modellib() (for example",
    "modellib('Roelofsen_2022_flucloxacillin_Saureus_ATCC29213')). Unbound",
    "concentrations follow a non-linear plasma protein binding relationship",
    "measured in mouse plasma (Results 2.2): free fraction fu = 0.0005 *",
    "Ctotal + 0.0409 over the 20.1-303.9 mg/L calibration range."
  )
  reference <- paste(
    "Roelofsen EE, de Winter BCM, van der Spek H, Snijders S, Koch BCP,",
    "van den Berg S, Muller AE. Pharmacodynamics of Flucloxacillin in a",
    "Neutropenic Murine Thigh Infection Model: A Piece of the Puzzle",
    "towards Evidence-Based Dosing. Antibiotics (Basel). 2022;11(8):1049.",
    "doi:10.3390/antibiotics11081049"
  )
  vignette <- "Roelofsen_2022_flucloxacillin"
  units <- list(
    time = "h",
    dosing = "mg (mg/kg dose on a 1 kg mouse basis)",
    concentration = "mg/L"
  )

  compartmentData <- list(
    depot = list(analyte = "flucloxacillin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "flucloxacillin (total)", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "mouse (CD-1, outbred, female; neutropenic)",
    n_studies = 1L,
    age_range = "7-8 weeks",
    weight_range = "25 +/- 5 g at infection",
    sex_female_pct = 100,
    disease_state = paste(
      "Neutropenic (two intraperitoneal cyclophosphamide doses, 150 mg/kg",
      "at day -4 and 100 mg/kg at day -1) mice infected intramuscularly in",
      "each thigh with about 10^8 CFU/mL and treated from 2 h after",
      "infection."
    ),
    dose_range = paste(
      "single subcutaneous doses of 1-128 mg/kg (in duplicate) for the PK",
      "characterisation"
    ),
    regions = "The Netherlands (Erasmus MC / EDC, Rotterdam)",
    notes = paste(
      "Total flucloxacillin concentrations were measured by UPLC-MS/MS in",
      "plasma sampled at 0, 5, 10, 20, 30, 40 min and 1, 1.5, 2, 4, 6 h",
      "after a single subcutaneous dose. The population model was developed",
      "in NONMEM 7.4.2 (FOCE) with a 1000-sample bootstrap (485 successful",
      "runs); all estimates fell within the bootstrap 95% percentiles",
      "(Table 1). BLQ samples were set to 0.5 mg/L with extra error up to",
      "the first time both duplicates were below the limit of",
      "quantification. The model is presented assuming 100% bioavailability",
      "and for a 1 kg mouse."
    )
  )

  ini({
    # Population PK, Roelofsen 2022 Table 1 'Model Estimate' column. The
    # model is parameterised for a 1 kg mouse at 100% bioavailability, so
    # V, Vmax and KM are apparent values on that basis and doses are given
    # in mg. All four structural parameters were estimated (relative SE in
    # the table), so none is fixed.
    lka <- log(9.78)
    label("First-order absorption rate constant ka (1/h)") # Table 1 'Ka (h-1)' = 9.78 (RSE 28%)
    lvc <- log(0.511)
    label("Apparent central volume of distribution V for a 1 kg mouse (L)") # Table 1 'V (L)' = 0.511 (RSE 17%)
    lvmax <- log(98.8)
    label("Apparent maximum elimination rate Vmax for a 1 kg mouse (mg/h)") # Table 1 'Vmax (mg/h)' = 98.8 (RSE 4%)
    lkm <- log(7.51)
    label("Michaelis-Menten constant KM (mg/L)") # Table 1 'KM (mg/L)' = 7.51 (RSE 18%)

    # Between-subject variability on KM, reported as 41.2% CV; the model
    # uses a log-normal eta, so OMEGA = log(CV^2 + 1).
    etalkm ~ 0.156785 # Table 1 'Variability on KM (%)' = 41.2 (RSE 60%); log(0.412^2 + 1)

    # Combined residual error (both estimated; Table 1 relative SE 4% / 16%).
    addSd <- 0.0477
    label("Additive residual error SD (mg/L)") # Table 1 'Additive error (mg/L)' = 0.0477 (RSE 4%)
    propSd <- 0.425
    label("Proportional residual error SD (fraction)") # Table 1 'Proportional error (%)' = 42.5 (RSE 16%)
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    vmax <- exp(lvmax)
    km <- exp(lkm + etalkm)

    Cc <- central / vc

    # One-compartment, first-order absorption, Michaelis-Menten elimination
    # (Results 2.1, Discussion). 100% bioavailability is assumed, so no
    # bioavailability term is applied to the depot.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - vmax * Cc / (km + Cc)

    # Unbound (free) concentration from the mouse plasma protein-binding
    # relationship (Results 2.2): fu = 0.0005 * Ctotal + 0.0409, fitted over
    # total concentrations of 20.1-303.9 mg/L (R^2 = 0.8173). Reported for
    # computing the PK/PD exposures; it is a derived output, not fitted here.
    fu <- 0.0005 * Cc + 0.0409
    Cc_unbound <- fu * Cc

    Cc ~ add(addSd) + prop(propSd)
  })
}
