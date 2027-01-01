Belubbi_2023_basmisanil <- function() {
  description <- paste(
    "Two-compartment intravenous disposition model for basmisanil",
    "(RO5186582, a GABA-A alpha5 negative allosteric modulator) in healthy",
    "adults, fitted to the mean plasma profile of a 0.1 mg [13C]-labelled",
    "intravenous microdose (15-min infusion) and used as the systemic",
    "disposition layer of the authors' GastroPlus physiologically based",
    "biopharmaceutics food-effect model (Belubbi 2023). Clearances and volumes",
    "are body-weight normalised (per kg, linear in body weight) as printed in",
    "Table 1. The oral absorption layer of the paper (GastroPlus ACAT with the",
    "Johnson dissolution model, bile-salt solubilisation ratios and the",
    "fasted/fed physiology models) is NOT reproduced: its segmental physiology",
    "is internal to the commercial platform, so only intravenous dosing into",
    "the central compartment is meaningful with this model. No between-subject",
    "variability or residual error was reported; parameters are fixed at the",
    "published typical values and the residual SD is fixed at zero."
  )
  reference <- paste(
    "Belubbi T, Bassani D, Stillhart C, Parrott N (2023).",
    "Physiologically Based Biopharmaceutics Modeling of Food Effect for",
    "Basmisanil: A Retrospective Case Study of the Utility for Formulation",
    "Bridging. Pharmaceutics 15(1):191. doi:10.3390/pharmaceutics15010191"
  )
  vignette <- "Belubbi_2023_basmisanil"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Belubbi 2023 Table 1 prints CL, CL2, Vc and V2 per kg of body weight",
        "(L/h/kg, L/kg), so each is multiplied by WT (linear scaling, exponent",
        "1, no reference weight). The intravenous study cohort had a mean body",
        "weight of 83 kg (Section 2.2)."
      ),
      source_name = "body weight"
    )
  )

  compartmentData <- list(
    central = list(analyte = "basmisanil", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "basmisanil", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 6,
    n_studies = 1,
    age_mean = "41 years",
    weight_mean = "83 kg",
    bmi_mean = "26.5 kg/m^2",
    sex_female_pct = 0,
    race_ethnicity = "4 of 6 white or Asian (as printed); remainder not stated",
    disease_state = "healthy adult volunteers",
    dose_range = paste(
      "0.1 mg [13C]-basmisanil intravenous microdose as a 15-min constant-rate",
      "infusion, started 3.75 h after an unlabelled 160 mg oral capsule"
    ),
    regions = "not stated",
    notes = paste(
      "Belubbi 2023 Section 2.2 (absolute-bioavailability study) and Section",
      "2.3: a two-compartment model was fitted to the MEAN labelled-drug",
      "plasma concentration-time profile of six healthy male volunteers",
      "(samples pre-dose and 5, 15, 20, 25, 30, 45 min and 2.25, 4.25, 8.25 h",
      "after the start of the infusion). The paper's food-effect studies (660",
      "mg uncoated tablet in 8 male subjects, fed vs fasted; 120 mg granules",
      "in 18 healthy adults, fed vs fasted) informed only the GastroPlus",
      "absorption layer, which is not part of this model."
    )
  )

  ini({
    # Belubbi 2023 Table 1, 'Disposition model parameters'. The table prints
    # both the macro (CL, CL2, Vc, V2) and the micro (k10, k12, k21) form of
    # the same fit; the macro form is encoded, and the micro constants it
    # implies (k10 = CL/Vc = 0.247, k12 = CL2/Vc = 1.294, k21 = CL2/V2 =
    # 0.977 1/h) agree with the printed 0.245 / 1.294 / 0.979 1/h to within
    # rounding. The terminal half-life they imply, 6.95 h, matches the printed
    # 7.0 h.
    lcl <- fixed(log(0.058)); label("Clearance per kg body weight (L/h/kg)") # Table 1, 'CL/kg 0.058 L/h/kg'
    lvc <- fixed(log(0.235)); label("Central volume per kg body weight (L/kg)") # Table 1, 'Vc/kg 0.235 L/kg'
    lq <- fixed(log(0.304)); label("Intercompartmental clearance per kg body weight (L/h/kg)") # Table 1, 'CL2/kg 0.304 L/h/kg'
    lvp <- fixed(log(0.311)); label("Peripheral volume per kg body weight (L/kg)") # Table 1, 'V2/kg 0.311 L/kg'

    addSd <- fixed(0); label("Additive residual SD; not reported (ng/mL)") # Belubbi 2023 reports no residual-error model (fit to the mean profile)
  })

  model({
    cl <- exp(lcl) * WT
    vc <- exp(lvc) * WT
    q <- exp(lq) * WT
    vp <- exp(lvp) * WT

    d/dt(central) <- -(cl / vc) * central - (q / vc) * central + (q / vp) * peripheral1
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1

    # central in mg and vc in L give mg/L = ug/mL; x 1000 gives ng/mL, the
    # unit of every concentration and AUC the paper reports (Tables 2 and 4).
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
