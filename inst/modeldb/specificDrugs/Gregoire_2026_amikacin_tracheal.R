Gregoire_2026_amikacin_tracheal <- function() {
  description <- paste(
    "Two-compartment population PK model for amikacin concentrations in tracheal",
    "aspirates after vibrating-mesh nebulisation (20 mg/kg ideal body weight, maximum",
    "2 g, once daily for 3 days) in intubated, mechanically ventilated ICU adults",
    "(Gregoire 2026). The nebulised dose enters a tracheal-aspirate (central)",
    "compartment whose volume is expressed in grams of aspirate, exchanges with a",
    "peripheral compartment through first-order k12 / k21, and is eliminated by",
    "first-order ke. Log-normal inter-individual and inter-occasion (per",
    "nebulisation) variability on all four parameters; proportional residual error;",
    "no covariates. Fit independently of the companion plasma model",
    "(Gregoire_2026_amikacin_plasma)."
  )
  reference <- paste(
    "Gregoire N, Barbier F, Quenot JP, Herbrecht JE, Roux D, Landais M, Schnell D,",
    "Veinstein A, Dahyot-Fizelier C, Heuze Vourc'h N, Respaud R, Tavernier E,",
    "Ehrmann S. Amikacin pharmacokinetics after nebulization among intubated",
    "patients. Crit Care. 2026. doi:10.1186/s13054-026-05965-3.",
    "Parameter estimates from Additional File 1, Table S2.",
    sep = " "
  )
  vignette <- "Gregoire_2026_amikacin"
  units <- list(time = "h", dosing = "mg", concentration = "ug/g")

  compartmentData <- list(
    central = list(
      analyte = "amikacin",
      units = "mg",
      specimen = "tracheal aspirate",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "amikacin",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    OCC = list(
      description = "Nebulisation occasion index (1, 2 or 3) selecting the inter-occasion etas",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Each daily nebulisation is one occasion: patients received up to three",
        "nebulisations on consecutive days, with one tracheal aspirate sampled per",
        "day (main text Methods 'Sampling and bioanalytical assay'). Give every",
        "record from the start of nebulisation k until the next nebulisation",
        "OCC = k. Records with OCC outside 1-3 carry no inter-occasion variability."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened (BIC); no covariate was retained on any tracheal-aspirate parameter (Additional File 1, Results)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened (BIC); not retained (Additional File 1, Results)."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Screened (BIC); not retained (Additional File 1, Results)."
    ),
    CREAT = list(
      description = "Serum creatinine at inclusion",
      units = "umol/L",
      type = "continuous",
      notes = paste(
        "Screened (BIC); not retained for the tracheal-aspirate model. Ventilation",
        "and circuit settings (mode, inspiratory flow, tidal volume, respiratory rate,",
        "circuit type, a combined 'optimal nebulisation' score), oxygenation (SpO2,",
        "FiO2, PaO2), sedation, muscle relaxation and nebulisation side effects were",
        "also screened and none was retained (main text Results; Figures S8-S13)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 261L,
    n_studies = 1L,
    n_observations = 498L,
    age_range = "median 65 years (IQR 54-73)",
    weight_range = "median 79 kg (IQR 68-95)",
    sex_female_pct = 33.3,
    disease_state = paste(
      "Adult ICU patients on invasive mechanical ventilation for 72-96 h without",
      "suspected or confirmed ventilator-associated pneumonia, chronic renal disease,",
      "acute renal failure, renal replacement therapy, tracheostomy or systemic",
      "aminoglycoside therapy; amikacin arm of the AMIKINHAL trial (NCT03149640),",
      "nebulised amikacin for prevention of ventilator-associated pneumonia."
    ),
    dose_range = paste(
      "20 mg/kg ideal body weight (protocol maximum 2 g) placed in a vibrating-mesh",
      "nebuliser (Aerogen Solo) once daily for 3 days; administered doses 625-2500 mg",
      "(median 1625 mg); nebulisation duration median 49 min (IQR 40-56)."
    ),
    creatinine_summary = "Serum creatinine at inclusion median 68 umol/L (IQR 52-106).",
    regions = "9 ICUs in France (ancillary pharmacokinetic study of AMIKINHAL).",
    notes = paste(
      "Demographics from main-text Table 1. 498 tracheal-aspirate concentrations",
      "(1-4 per patient, 44 below the 10 ug/g LLOQ and treated as censored) over",
      "730 nebulisations. Tracheal aspirate was weighed, homogenised in water and",
      "assayed by LC-MS/MS, so concentrations are ug per g of aspirate. Monolix",
      "2023R1, SAEM. Time zero is the start of the first sampled nebulisation."
    )
  )

  ini({
    # Typical values: Additional File 1, Table S2 'Population mean'.
    lvc <- log(168); label("Volume of the tracheal-aspirate (central) compartment (g)") # Table S2, Vd = 168 g (RSE 8%)
    lkel <- log(0.29); label("Elimination rate constant from the tracheal-aspirate compartment (1/h)") # Table S2, Ke = 0.29 h-1 (RSE 9%)
    lk12 <- log(0.18); label("Transfer rate constant, tracheal-aspirate to peripheral compartment (1/h)") # Table S2, K12 = 0.18 h-1 (RSE 44%)
    lk21 <- log(0.21); label("Transfer rate constant, peripheral to tracheal-aspirate compartment (1/h)") # Table S2, K21 = 0.21 h-1 (RSE 47%)

    # Inter-individual variability: Table S2 'Inter-individual variability
    # Estimate (CV)', converted with omega^2 = log(CV^2 + 1).
    etalvc ~ 0.37080 # Table S2, Vd IIV 67% CV
    etalkel ~ 0.25588 # Table S2, Ke IIV 54% CV
    etalk12 ~ 9.28250 # Table S2, K12 IIV 10367% CV
    etalk21 ~ 6.46470 # Table S2, K21 IIV 2532% CV

    # Inter-occasion variability (one occasion per nebulisation, three
    # occasions): Table S2 'Intra-individual variability Estimate (%CV)',
    # omega^2 = log(CV^2 + 1). Occasions 2 and 3 share occasion 1's variance.
    etaiov_lvc_1 ~ 0.12186 # Table S2, Vd IOV 36% CV
    etaiov_lvc_2 ~ fixed(0.12186) # same variance as occasion 1
    etaiov_lvc_3 ~ fixed(0.12186) # same variance as occasion 1
    etaiov_lkel_1 ~ 0.51426 # Table S2, Ke IOV 82% CV
    etaiov_lkel_2 ~ fixed(0.51426) # same variance as occasion 1
    etaiov_lkel_3 ~ fixed(0.51426) # same variance as occasion 1
    etaiov_lk12_1 ~ 6.01380 # Table S2, K12 IOV 2020% CV
    etaiov_lk12_2 ~ fixed(6.01380) # same variance as occasion 1
    etaiov_lk12_3 ~ fixed(6.01380) # same variance as occasion 1
    etaiov_lk21_1 ~ 2.45900 # Table S2, K21 IOV 327% CV
    etaiov_lk21_2 ~ fixed(2.45900) # same variance as occasion 1
    etaiov_lk21_3 ~ fixed(2.45900) # same variance as occasion 1

    propSd <- 0.34; label("Proportional residual error (fraction)") # Table S2, proportional error 34% (RSE 10%)
  })
  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_lvc <- oc1 * etaiov_lvc_1 + oc2 * etaiov_lvc_2 + oc3 * etaiov_lvc_3
    iov_lkel <- oc1 * etaiov_lkel_1 + oc2 * etaiov_lkel_2 + oc3 * etaiov_lkel_3
    iov_lk12 <- oc1 * etaiov_lk12_1 + oc2 * etaiov_lk12_2 + oc3 * etaiov_lk12_3
    iov_lk21 <- oc1 * etaiov_lk21_1 + oc2 * etaiov_lk21_2 + oc3 * etaiov_lk21_3

    vc <- exp(lvc + etalvc + iov_lvc)
    kel <- exp(lkel + etalkel + iov_lkel)
    k12 <- exp(lk12 + etalk12 + iov_lk12)
    k21 <- exp(lk21 + etalk21 + iov_lk21)

    # The nebulised dose (mg) is placed in the tracheal-aspirate compartment.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / g -> ug / g
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
