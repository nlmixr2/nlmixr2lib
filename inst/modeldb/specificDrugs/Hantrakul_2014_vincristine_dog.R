Hantrakul_2014_vincristine_dog <- function() {
  description <- paste(
    "Veterinary (dog, crossbred).",
    "Two-compartment PK model for vincristine after a single 0.7 mg/m2",
    "intravenous bolus of vincristine sulfate in six crossbred dogs with",
    "naturally occurring canine transmissible venereal tumour (TVT).",
    "Individual two-compartment fits in PK Solutions 2.0 (two-stage, no",
    "population model); typical values are the Table 3 means of the six",
    "individual estimates. The model is parameterised by the printed",
    "clearance and micro-rate constants K12 and K21, with the central",
    "volume taken from the printed clearance, AUC and back-extrapolated",
    "initial concentration Cp0 (Vc = CL x AUC / Cp0). Doses and volumes",
    "are per kilogram of body weight, so the dosed amount is ug/kg and",
    "central/vc is ng/mL. The printed distribution and elimination",
    "half-lives cannot be reproduced together with Cp0 and AUC by any",
    "biexponential (see the vignette). No between-animal variability or",
    "residual error was reported.",
    sep = " "
  )
  reference <- paste(
    "Hantrakul S, Klangkaew N, Kunakornsawat S, Tansatit T,",
    "Poapolathep A, Kumagai S, Poapolathep S.",
    "Clinical pharmacokinetics and effects of vincristine sulfate in dogs",
    "with transmissible venereal tumor (TVT).",
    "J Vet Med Sci. 2014;76(12):1549-1553.",
    "doi:10.1292/jvms.14-0180.",
    sep = " "
  )
  vignette <- "Hantrakul_2014_vincristine_dog"
  units <- list(
    time = "min",
    dosing = "ug/kg",
    concentration = "ng/mL"
  )

  # Per-kg normalisation: Table 3 reports clearance in L/min/kg and volume
  # in L/kg, so the state amounts are ug/kg and central/vc is ug/L == ng/mL.
  compartmentData <- list(
    central = list(analyte = "vincristine", units = "ug/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vincristine", units = "ug/kg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "dog (crossbred)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "2-5 years",
    weight_range = "11-29 kg",
    sex_female_pct = 50,
    disease_state = "Naturally occurring canine transmissible venereal tumour (TVT), confirmed cytologically and histologically",
    dose_range = paste(
      "0.7 mg/m2 body surface area of vincristine sulfate as a single",
      "intravenous dose for the PK profile; the same dose was repeated",
      "weekly (3-8 administrations) until the tumour disappeared."
    ),
    regions = "Thailand (Kasetsart University, Bangkok)",
    notes = paste(
      "Three male and three female dogs from a dog-welfare community",
      "(Dog Chance, Ratchaburi Province). Cephalic-vein samples at 0,",
      "5, 10, 15, 30, 45 min and 1, 2, 4, 6, 8, 12, 24, 48 h after the",
      "first dose; vincristine was quantifiable to 120 min only.",
      "LC-MS/MS, LLOQ 0.5 ng/mL. Tumour response was summarised",
      "descriptively (5 of 6 complete remission); no PK/PD model was",
      "fitted. See Hantrakul 2014 Materials and methods and Table 3."
    )
  )

  ini({
    # Table 3 'Average +/- SD' column (n = 6), two-compartment model fitted
    # to each dog in PK Solutions 2.0 (Methods, Pharmacokinetic study).
    lcl <- log(0.010); label("Clearance CL (L/min/kg)") # Table 3: Cl = 0.010 +/- 0.001 L/min/kg
    # Vc is not printed. For an IV bolus into a two-compartment model
    # AUC = Cp0 / k10, so k10 = Cp0 / AUC and Vc = CL / k10 = CL x AUC / Cp0
    # = 0.010 L/min/kg x 2349 ng.min/mL / 119 ng/mL = 0.1974 L/kg. This is
    # dose-free: it is the same as Dose / Cp0 for the dose implied by
    # CL x AUC (23.5 ug/kg).
    lvc <- log(0.010 * 2349 / 119); label("Central volume of distribution Vc (L/kg)") # Derived from Table 3: Cl = 0.010 L/min/kg, AUC = 2349 ng.min/mL, Cp0 = 119 ng/mL
    lk12 <- log(0.094); label("Rate constant central -> peripheral1 K12 (1/min)") # Table 3: K12 = 0.094 +/- 0.035 1/min
    lk21 <- log(0.029); label("Rate constant peripheral1 -> central K21 (1/min)") # Table 3: K21 = 0.029 +/- 0.012 1/min

    # Individual curve fits; no residual-error model or magnitude reported.
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # Not reported; fixed to 0
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- cl / vc

    d/dt(central) <- k21 * peripheral1 - k12 * central - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Amount in ug/kg over volume in L/kg gives ug/L == ng/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
