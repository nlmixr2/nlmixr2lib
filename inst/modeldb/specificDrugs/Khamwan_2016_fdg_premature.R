Khamwan_2016_fdg_premature <- function() {
  description <- paste(
    "Whole-body compartmental radiotracer PK model for",
    "[18F]fluorodeoxyglucose (FDG) in PREMATURE INFANTS, fitted by Khamwan",
    "et al. 2016 to published very-low-birth-weight infant PET data (Niven",
    "and Nahmias) by restructuring the adult FDG model of Hays and Segall,",
    "for radiation-dosimetry use. Eleven-compartment closed system: plasma",
    "exchanges bidirectionally with erythrocytes, a rapidly-exchanging",
    "(fast) brain pool feeding a slowly-exchanging (deep) brain pool,",
    "lungs, heart wall, kidneys, a fast liver pool feeding a slow (deep)",
    "liver sink, and a fast 'other tissues' pool feeding a slow (deep)",
    "'other' sink. States carry DECAY-CORRECTED percent-injected-activity",
    "(%IA); measured/actual activity is the state times physical 18F decay",
    "exp(-log(2) * time / 110 min). Organ outputs add the blood physically",
    "contained in each organ (fractional blood volume x plasma+erythrocyte",
    "activity). Deterministic: no between-subject variability and no",
    "residual error were reported (SAAM II least-squares fit). The",
    "premature liver fractional blood volume was not reported (Table 4),",
    "so no liver output is provided; the liver compartments are retained",
    "for plasma mass balance. Companion model from the same paper:",
    "Khamwan_2016_fdg_pediatric.R (newborns through 5-year-olds). NOTE:",
    "the published fast/slow BRAIN rate constants (Table 2) do not",
    "reproduce the paper's own brain TIAC (Table 3) or brain curve",
    "(Fig. 2); all other organs reproduce Table 3 to 3 significant",
    "figures. See the validation vignette Errata.",
    sep = " "
  )
  reference <- paste(
    "Khamwan K, Krofcheck D, Lekdee K, Pasawang P, Tocharoenchai C,",
    "Pusuwan P, Vutrapongwatana U, Chaudakshetrin P, Treerutkuarkul A,",
    "Sgouros G. Pharmacokinetic modeling of [18F]fluorodeoxyglucose (FDG)",
    "for premature infants, and newborns through 5-year-olds.",
    "EJNMMI Res. 2016;6(1):28. doi:10.1186/s13550-016-0179-6",
    sep = " "
  )
  vignette <- "Khamwan_2016_fdg"
  units <- list(
    time = "min",
    dosing = "%IA (percent of injected activity; set the plasma bolus to 100)",
    concentration = "%IA (organ outputs are percent injected activity, not a concentration)"
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "premature (very low birth weight) infants",
    disease_state = paste(
      "Premature very-low-birth-weight infants imaged in the Niven and",
      "Nahmias study; some suffered from lung infections, which the",
      "authors note inflates the premature lung uptake relative to the",
      "paediatric cohort.",
      sep = " "
    ),
    dose_range = "Intravenous [18F]-FDG bolus; two consecutive 45-min dynamic PET scans (head then chest).",
    regions = "Literature data (Niven and Nahmias)",
    notes = paste(
      "The structural model and the fast/slow tissue kinetics were",
      "developed on these premature-infant data and then carried into the",
      "paediatric (newborns-to-5-year-olds) fit. Time-activity curves were",
      "available for brain, heart wall, lungs and kidneys; no liver data",
      "were reported for premature infants (Tables 3-4).",
      sep = " "
    )
  )

  compartmentData <- list(
    central = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "plasma", verified = TRUE),
    erythrocytes = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "blood cell", verified = TRUE),
    brain = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    brain_deep = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    liver_deep = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    other = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    other_deep = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE)
  )

  ini({
    # ================================================================
    # First-order transfer rate constants (1/min). Table 2, column
    # 'Premature'. Held fixed to the published point estimates (the
    # SAAM II fit reported no uncertainty, no BSV and no residual
    # error). Named by the k_<from>_<to> directional-transfer
    # convention; brain_deep / liver_deep / other_deep are the
    # slowly-exchanging pools (registered <organ>_deep suffix).
    # ================================================================
    lk_central_erythrocytes <- fixed(log(5.82e-02)) ; label("Plasma to erythrocytes, k1 (1/min)")      # Table 2 'Premature' k1 = 5.82E-02
    lk_erythrocytes_central <- fixed(log(1.16e-01)) ; label("Erythrocytes to plasma, k2 (1/min)")       # Table 2 'Premature' k2 = 1.16E-01
    lk_central_brain        <- fixed(log(6.12e-02)) ; label("Plasma to fast brain, k3 (1/min)")         # Table 2 'Premature' k3 = 6.12E-02
    lk_brain_central        <- fixed(log(1.30e-01)) ; label("Fast brain to plasma, k4 (1/min)")         # Table 2 'Premature' k4 = 1.30E-01
    lk_brain_brain_deep     <- fixed(log(6.62e-02)) ; label("Fast brain to slow brain, k5 (1/min)")     # Table 2 'Premature' k5 = 6.62E-02
    lk_brain_deep_brain     <- fixed(log(9.57e-04)) ; label("Slow brain to fast brain, k6 (1/min)")     # Table 2 'Premature' k6 = 9.57E-04
    lk_central_lung         <- fixed(log(7.20e-04)) ; label("Plasma to lungs, k7 (1/min)")              # Table 2 'Premature' k7 = 7.20E-04
    lk_lung_central         <- fixed(log(6.46e-04)) ; label("Lungs to plasma, k8 (1/min)")              # Table 2 'Premature' k8 = 6.46E-04
    lk_central_heart        <- fixed(log(1.72e-04)) ; label("Plasma to heart wall, k9 (1/min)")         # Table 2 'Premature' k9 = 1.72E-04
    lk_heart_central        <- fixed(log(1.16e-07)) ; label("Heart wall to plasma, k10 (1/min)")        # Table 2 'Premature' k10 = 1.16E-07
    lk_central_kidney       <- fixed(log(7.57e-04)) ; label("Plasma to kidneys, k11 (1/min)")           # Table 2 'Premature' k11 = 7.57E-04
    lk_kidney_central       <- fixed(log(2.26e-02)) ; label("Kidneys to plasma, k12 (1/min)")           # Table 2 'Premature' k12 = 2.26E-02
    lk_central_liver        <- fixed(log(1.72e-02)) ; label("Plasma to fast liver, k13 (1/min)")        # Table 2 'Premature' k13 = 1.72E-02
    lk_liver_central        <- fixed(log(2.19e-02)) ; label("Fast liver to plasma, k14 (1/min)")        # Table 2 'Premature' k14 = 2.19E-02
    lk_liver_liver_deep     <- fixed(log(1.20e-06)) ; label("Fast liver to slow liver, k15 (1/min)")    # Table 2 'Premature' k15 = 1.20E-06
    lk_central_other        <- fixed(log(1.32e+00)) ; label("Plasma to fast 'other' tissues, k16 (1/min)")  # Table 2 'Premature' k16 = 1.32E+00
    lk_other_central        <- fixed(log(2.76e+00)) ; label("Fast 'other' tissues to plasma, k17 (1/min)")  # Table 2 'Premature' k17 = 2.76E+00
    lk_other_other_deep     <- fixed(log(3.62e-03)) ; label("Fast 'other' to slow 'other', k18 (1/min)")    # Table 2 'Premature' k18 = 3.62E-03
  })

  model({
    k_central_erythrocytes <- exp(lk_central_erythrocytes)
    k_erythrocytes_central <- exp(lk_erythrocytes_central)
    k_central_brain        <- exp(lk_central_brain)
    k_brain_central        <- exp(lk_brain_central)
    k_brain_brain_deep     <- exp(lk_brain_brain_deep)
    k_brain_deep_brain     <- exp(lk_brain_deep_brain)
    k_central_lung         <- exp(lk_central_lung)
    k_lung_central         <- exp(lk_lung_central)
    k_central_heart        <- exp(lk_central_heart)
    k_heart_central        <- exp(lk_heart_central)
    k_central_kidney       <- exp(lk_central_kidney)
    k_kidney_central       <- exp(lk_kidney_central)
    k_central_liver        <- exp(lk_central_liver)
    k_liver_central        <- exp(lk_liver_central)
    k_liver_liver_deep     <- exp(lk_liver_liver_deep)
    k_central_other        <- exp(lk_central_other)
    k_other_central        <- exp(lk_other_central)
    k_other_other_deep     <- exp(lk_other_other_deep)

    # Closed 11-compartment system (Fig. 1; Additional file 1 ODEs). Set
    # the intravenous plasma bolus to 100 to read outputs as %IA. Slow
    # liver and slow 'other' are one-way sinks.
    d/dt(central) <- -(k_central_erythrocytes + k_central_brain + k_central_lung +
      k_central_heart + k_central_kidney + k_central_liver + k_central_other) * central +
      k_erythrocytes_central * erythrocytes + k_brain_central * brain +
      k_lung_central * lung + k_heart_central * heart + k_kidney_central * kidney +
      k_liver_central * liver + k_other_central * other
    d/dt(erythrocytes) <- k_central_erythrocytes * central - k_erythrocytes_central * erythrocytes
    d/dt(brain)        <- k_central_brain * central - (k_brain_central + k_brain_brain_deep) * brain +
      k_brain_deep_brain * brain_deep
    d/dt(brain_deep)   <- k_brain_brain_deep * brain - k_brain_deep_brain * brain_deep
    d/dt(lung)         <- k_central_lung * central - k_lung_central * lung
    d/dt(heart)        <- k_central_heart * central - k_heart_central * heart
    d/dt(kidney)       <- k_central_kidney * central - k_kidney_central * kidney
    d/dt(liver)        <- k_central_liver * central - (k_liver_central + k_liver_liver_deep) * liver
    d/dt(liver_deep)   <- k_liver_liver_deep * liver
    d/dt(other)        <- k_central_other * central - (k_other_central + k_other_other_deep) * other
    d/dt(other_deep)   <- k_other_other_deep * other

    # Physical 18F decay (half-life 110 min, Additional file 1).
    fdecay <- exp(-log(2) * time / 110)

    # Organ outputs as DECAY-CORRECTED %IA. Premature fractional blood
    # volumes (Table 4 'Premature'): brain 0.022, lungs 0.090, heart
    # 0.025. Plasma/erythrocyte split a = 0.6 for brain and lungs; heart
    # uses total blood. Kidneys carry no blood term. No liver output: the
    # premature liver fractional blood volume was not reported (Table 4).
    # The brain blood term is read as an addition (see pediatric model).
    s_brain  <- brain + brain_deep + 0.022 * (0.6 * central + 0.4 * erythrocytes)
    s_lung   <- lung + 0.090 * (0.6 * central + 0.4 * erythrocytes)
    s_heart  <- heart + 0.025 * (central + erythrocytes)
    s_kidney <- kidney

    # Measured (actual) organ activity in %IA (Fig. 2; Table 3 TIAC).
    pct_brain  <- s_brain * fdecay
    pct_lung   <- s_lung * fdecay
    pct_heart  <- s_heart * fdecay
    pct_kidney <- s_kidney * fdecay
  })
}
