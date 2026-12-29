OsmanovicOmerdic_2025_clopidogrel_pbbm <- function() {
  description <- paste(
    "PBBM (GastroPlus 9.8.2000) clopidogrel solid-dispersion paper,",
    "compartmental disposition layer. Three-compartment intravenous",
    "clopidogrel model in a 70 kg adult with body-weight-proportional",
    "central volume and clearance, fitted with the GastroPlus PKPlus module",
    "to published mean plasma concentrations after intravenous clopidogrel",
    "doses. The paper's physiologically based biopharmaceutics absorption",
    "model (the GastroPlus Advanced Compartmental Absorption and Transit",
    "model with experimental solid-dispersion dissolution profiles as",
    "inputs) and its oral first-pass metabolism are platform features and",
    "are not included (see the vignette). Deterministic typical-value model",
    "with no between-subject or residual variability.",
    sep = " "
  )
  reference <- paste(
    "Osmanovic Omerdic E, Cvijic S, Ignjatovic J, Ivkovic B, Vasiljevic D.",
    "In Vitro-In Silico Approach in the Development of Clopidogrel Solid",
    "Dispersion Formulations. Bioengineering (Basel). 2025;12(4):357.",
    "doi:10.3390/bioengineering12040357.",
    "Disposition parameters are from Table 2 (GastroPlus PKPlus module,",
    "fitted to the intravenous data of reference 29).",
    sep = " "
  )
  vignette <- "OsmanovicOmerdic_2025_clopidogrel"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  dosing <- c("central")

  compartmentData <- list(
    central = list(analyte = "clopidogrel", units = "mg", specimen = "plasma", verified = TRUE),
    # Peripheral compartments are kinetic compartments of the PKPlus
    # compartmental fit; the paper does not assign them to a biological matrix.
    peripheral1 = list(analyte = "clopidogrel", units = "mg", specimen = "tissue", verified = FALSE),
    peripheral2 = list(analyte = "clopidogrel", units = "mg", specimen = "tissue", verified = FALSE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "GastroPlus compartmental parameters are entered per kg and scale",
        "linearly with the simulated patient's weight; the paper simulated",
        "the GastroPlus default body weight of 70 kg (Section 2.2.4)."
      ),
      source_name = "Body weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "Adults (healthy; literature intravenous mean data, ages not reported in this paper)",
    weight_range = "70 kg reference individual (GastroPlus default healthy adult, Section 2.2.4)",
    disease_state = paste(
      "Healthy adults (model development); the authors state the model is",
      "intended to be adapted to patients with cardiovascular disease."
    ),
    dose_range = paste(
      "1, 10, 100 and 300 mg intravenous clopidogrel (this model, Table 5);",
      "75 and 300 mg oral immediate-release tablets and 75 mg solid",
      "dispersions (paper, absorption layer not included)"
    ),
    regions = "Not reported",
    notes = paste(
      "No individual data were fitted. The three-compartment disposition",
      "model was estimated with the GastroPlus PKPlus module from mean",
      "plasma concentrations after intravenous clopidogrel doses (reference",
      "29). The intravenous predictions were validated against mean in vivo",
      "data (Table 5); the oral predictions and solid-dispersion",
      "simulations use the GastroPlus absorption model and are not included.",
      sep = " "
    )
  )

  ini({
    lvc <- fixed(log(0.073))
    label("Central volume per kg body weight (L/kg)") # Table 2 'Volume of distribution, Vd' = 0.073 L/kg (PKPlus, note k)
    lcl <- fixed(log(1.2))
    label("Systemic clearance per kg body weight (L/h/kg)") # Table 2 'Clearance, CL' = 1.2 L/h/kg (PKPlus, note k)
    lk12 <- fixed(log(9.285))
    label("Central-to-peripheral-1 rate constant k12 (1/h)") # Table 2 'Distribution rate constant, k12' = 9.285 1/h (PKPlus, note k)
    lk21 <- fixed(log(2.058))
    label("Peripheral-1-to-central rate constant k21 (1/h)") # Table 2 'Distribution rate constant, k21' = 2.058 1/h (PKPlus, note k)
    lk13 <- fixed(log(1.243))
    label("Central-to-peripheral-2 rate constant k13 (1/h)") # Table 2 'Distribution rate constant, k13' = 1.243 1/h (PKPlus, note k)
    lk31 <- fixed(log(0.17))
    label("Peripheral-2-to-central rate constant k31 (1/h)") # Table 2 'Distribution rate constant, k31' = 0.17 1/h (PKPlus, note k)
  })

  model({
    vc <- exp(lvc) * WT
    cl <- exp(lcl) * WT
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    k13 <- exp(lk13)
    k31 <- exp(lk31)
    kel <- cl / vc

    d/dt(central) <- -(kel + k12 + k13) * central +
      k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Plasma clopidogrel concentration, mg/L (= ug/mL).
    Cc <- central / vc
  })
}
