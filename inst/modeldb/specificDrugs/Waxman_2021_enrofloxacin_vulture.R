Waxman_2021_enrofloxacin_vulture <- function() {
  description <- paste0(
    "Preclinical (American black vulture, Coragyps atratus). ",
    "One-compartment PK model with first-order absorption and first-order elimination for ",
    "enrofloxacin after a single 10 mg/kg intramuscular dose in six healthy adult black vultures ",
    "(Waxman 2021). Waxman 2021 fitted the monocompartmental model to each bird separately in ",
    "PCNonlin 4.0 and reported the across-bird summaries in Table 1: absorption half-life ",
    "T1/2K01 0.24 h and elimination half-life T1/2K10 18.16 h (harmonic means) and AUCinf ",
    "75.79 ug*h/mL (arithmetic mean). The packaged typical values are ka = ln(2)/0.24, ",
    "CL/F = dose/AUCinf and V/F = CL/F divided by ln(2)/18.16. Closed-form, these reproduce the ",
    "Table 1 compartmental Tmax (1.52 h vs 1.53 h) and Cmax (2.73 vs 2.72 ug/mL). Clearance and ",
    "volume are apparent (per unit of bioavailable dose); the Discussion estimates the ",
    "intramuscular bioavailability at about 90% from an earlier intravenous study, which is not ",
    "part of this model. Waxman 2021 fitted no population model: between-bird variability is ",
    "reported only as the CV of the individual estimates and residual error is not reported, so ",
    "the model has no etas and the additive residual SD is fixed at 0. The ciprofloxacin ",
    "metabolite was detected in only three birds and was not modelled."
  )
  reference <- paste(
    "Waxman S, de Lucas JJ, Wiemeyer G, Torres Bianchini L, San Andres MI, Rodriguez C. (2021).",
    "Pharmacokinetic Behaviour of Enrofloxacin after Single Intramuscular Dosage in American",
    "Black Vultures (Coragyps atratus). Antibiotics (Basel) 10(8):957.",
    "doi:10.3390/antibiotics10080957.",
    sep = " "
  )
  vignette <- "Waxman_2021_enrofloxacin_vulture"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  compartmentData <- list(
    depot = list(
      analyte = "enrofloxacin",
      units = "mg/kg",
      specimen = "tissue",
      notes = "Intramuscular injection site (Waxman 2021 does not state the muscle used).",
      verified = TRUE
    ),
    central = list(
      analyte = "enrofloxacin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "American black vulture (Coragyps atratus)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "adult",
    weight_range = "1.8-2.2 kg",
    disease_state = "Healthy captive birds (physical examination, haematology, stable body weight and normal feeding); no drugs for at least two months before the study",
    dose_range = "Single 10 mg/kg intramuscular dose of 5% enrofloxacin injectable solution (Baytril, Bayer, Argentina)",
    sampling = "Medial tarsal vein blood at 0, 10, 15 and 35 min and 1, 2, 4, 6, 8, 11, 24, 29, 34 and 48 h after dosing; plasma enrofloxacin and ciprofloxacin by HPLC-UV (LOQ 0.025 ug/mL enrofloxacin, 0.05 ug/mL ciprofloxacin; linear to 5 ug/mL)",
    regions = "Argentina (Buenos Aires Zoological Garden)",
    notes = paste0(
      "Ethics: Institutional Animal Care and Use Committee of the Veterinary Sciences School, ",
      "University of Buenos Aires (2008/19). Table 1 non-compartmental results (mean +/- SD): ",
      "Cmax 3.26 +/- 0.23 ug/mL, Tmax 1.75 +/- 0.53 h, terminal half-life 19.58 h (harmonic ",
      "mean), AUC0-t 60.41 +/- 7.49 ug*h/mL, MRT0-t 17.00 h, Clast 0.55 ug/mL at Tlast 48.62 h. ",
      "Ciprofloxacin was quantifiable in only three birds (0.051-0.064 ug/mL between 2 and 8 h ",
      "in one bird), so no metabolite analysis was performed."
    )
  )

  ini({
    # Waxman 2021 Table 1, 'Monocompartmental' block. The half-lives are
    # harmonic means, so ln(2)/T1/2 is the arithmetic mean of the
    # individual rate constants.
    lka <- log(log(2) / 0.24)
    label("First-order intramuscular absorption rate constant (1/h)") # Table 1, 'T1/2K01 (h)' harmonic mean = 0.24 h; ka = ln(2)/0.24 = 2.888 1/h

    # CL/F = dose / AUCinf = 10 mg/kg / 75.79 mg*h/L.
    lcl <- log(10 / 75.79)
    label("Apparent clearance CL/F (L/h/kg)") # Table 1, 'AUCinf (ug*h/mL)' mean = 75.79 at the 10 mg/kg dose (Methods); CL/F = 0.1319 L/h/kg

    # V/F = (CL/F) / k10 with k10 = ln(2)/18.16 1/h.
    lvc <- log((10 / 75.79) / (log(2) / 18.16))
    label("Apparent volume of distribution V/F (L/kg)") # Table 1, 'T1/2K10 (h)' harmonic mean = 18.16 h with the AUCinf above; V/F = 3.457 L/kg

    # Waxman 2021 reports no residual error model (individual
    # least-squares fits, no population model).
    addSd <- fixed(0)
    label("Additive residual SD on plasma enrofloxacin; not reported in Waxman 2021 (ug/mL)") # not reported in Waxman 2021; held at 0 for typical-value simulation
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
