Jeong_2026_enrofloxacin_blackRockfish_22C <- function() {
  description <- paste(
    "Veterinary (black rockfish, Sebastes schlegelii) at 22 degC.",
    "Two-compartment PK model with first-order absorption from the peritoneal",
    "cavity for enrofloxacin in serum after a single 10 mg/kg body-weight",
    "intraperitoneal dose in black rockfish held at 22 +/- 0.5 degC. Jeong 2026",
    "fitted the model in PKSolver 2.0 by a naive-pooled approach to the mean",
    "serum concentrations of six destructively sampled fish at each of 13 times",
    "(0.5-168 h), with uniform weighting. Dose and volume are body-weight",
    "normalised in the source (dose in mg/kg, V/F in L/kg), so the model is",
    "driven with amt in mg/kg and returns Cc directly in ug/mL. Parameters are",
    "the Table 1 micro-constants at 22 degC: Ka 31.16 1/h, V/F 1.39 L/kg,",
    "K10 0.12 1/h, K12 0.37 1/h, K21 0.18 1/h. Volume and clearance are",
    "apparent (relative to the unknown intraperitoneal bioavailability).",
    "A naive-pooled fit has no between-fish variability, and the residual",
    "error of the unweighted fit was not published, so the additive residual",
    "SD is carried at fixed(0). The 13 degC fit is the companion model",
    "Jeong_2026_enrofloxacin_blackRockfish_13C. The metabolite ciprofloxacin",
    "and the liver, kidney and muscle concentrations were analysed only",
    "descriptively (non-compartmental) and are not modelled.",
    sep = " "
  )
  reference <- paste(
    "Jeong EH, Bae JS. (2026). Pharmacokinetics and Tissue Distribution of",
    "Enrofloxacin and Its Metabolite Ciprofloxacin After a Single",
    "Intraperitoneal Administration in Black Rockfish (Sebastes schlegelii) at",
    "Two Water Temperatures. Animals 16(19):3034. doi:10.3390/ani16193034.",
    sep = " "
  )
  vignette <- "Jeong_2026_enrofloxacin_blackRockfish"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  # Every state holds enrofloxacin; amounts are body-weight normalised (mg/kg)
  # because Jeong 2026 doses in mg/kg BW and reports V/F in L/kg. The sampled
  # matrix is serum (Section 2.3: caudal-vein blood in serum separator tubes).
  # `depot` is the peritoneal cavity (Section 2.3: injection into the
  # peritoneal cavity); `peripheral1` is a mathematical distribution
  # compartment with no assayed tissue.
  compartmentData <- list(
    depot = list(analyte = "enrofloxacin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "enrofloxacin", units = "mg/kg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "enrofloxacin", units = "mg/kg", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "black rockfish (Sebastes schlegelii)",
    n_subjects = 78L,
    n_studies = 1L,
    weight_mean = "54.4 +/- 5.0 g (all 156 fish across both temperatures; Section 2.2)",
    dose_range = "single 10 mg/kg body weight intraperitoneal injection (Enpro 20 Solution, 20% enrofloxacin, diluted in sterile saline to 0.1 mL per fish)",
    disease_state = "healthy",
    regions = "Republic of Korea (fish from a commercial farm in Boryeong; study at Kunsan National University)",
    water_temperature = "22 +/- 0.5 degC",
    water_quality = "600 L tank; pH 7.0-8.0, salinity 30 +/- 3 ppt, dissolved oxygen 6-7 mg/L",
    design = "78 fish in one temperature-controlled tank, 2 weeks of acclimation; feed withheld from 2 days before dosing to the end of the study. Destructive sampling: six fish per time point at 0.5, 1, 2, 3, 6, 9, 12, 24, 48, 72, 96, 120 and 168 h (Sections 2.2 and 2.3).",
    sampling = "Naive-pooled: the PKSolver fit used the mean serum concentration of the six fish at each time (Section 2.6).",
    bioanalysis = "HPLC-MS/MS (QSight 420, ESI+); calibration 0.01-0.4 ug/mL with dilution of high samples; ENR LOQ 0.002-0.007 ug/mL (Section 2.4).",
    notes = "The same design at 13 +/- 0.5 degC is the companion model Jeong_2026_enrofloxacin_blackRockfish_13C. Temperature and tank are fully confounded (one tank per temperature; Discussion). Mean serum, liver, kidney and muscle concentrations of enrofloxacin and ciprofloxacin are tabulated in Supplementary Tables S1 and S2."
  )

  ini({
    # Table 1, 22 degC column. PKSolver reports the two-compartment
    # first-order-absorption fit as micro-constants plus V/F; those five
    # printed values are used directly. All are rounded to 2 dp in the
    # source, which limits how closely the printed secondary parameters
    # (t1/2beta, AUC, CL/F) can be reproduced; see the vignette.
    lka <- log(31.16)
    label("Absorption rate constant from the peritoneal cavity Ka (1/h)") # Table 1, 22 degC: Ka = 31.16 1/h (t1/2Ka = 0.02 h)
    lvc <- log(1.39)
    label("Apparent central volume of distribution V/F (L/kg)") # Table 1, 22 degC: V/F = 1.39 L/kg
    lkel <- log(0.12)
    label("Elimination rate constant from the central compartment K10 (1/h)") # Table 1, 22 degC: K10 = 0.12 1/h
    lk12 <- log(0.37)
    label("Central-to-peripheral rate constant K12 (1/h)") # Table 1, 22 degC: K12 = 0.37 1/h
    lk21 <- log(0.18)
    label("Peripheral-to-central rate constant K21 (1/h)") # Table 1, 22 degC: K21 = 0.18 1/h

    # Naive-pooled fit to mean concentrations with uniform weighting (W = 1,
    # Discussion paragraph 1), i.e. unweighted least squares, which is an
    # additive residual error. Its SD was not reported.
    addSd <- fixed(0)
    label("Additive residual SD, not published (ug/mL)") # Discussion para 1: uniform weighting; no residual SD, SE or CI reported
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # Section 2.6 / Results: two-compartment model with first-order
    # absorption, fitted with V/F and CL/F as apparent parameters, so no
    # bioavailability term is applied to the peritoneal dose.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg/kg and vc in L/kg, so central/vc is mg/L == ug/mL.
    Cc <- central / vc

    Cc ~ add(addSd)
  })
}
