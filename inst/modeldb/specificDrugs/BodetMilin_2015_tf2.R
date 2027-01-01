BodetMilin_2015_tf2 <- function() {
  description <- paste(
    "Two-compartment population PK model for the trivalent anti-CEA x anti-HSG bispecific",
    "antibody TF2 in adults with CEA-expressing metastatic lung cancer receiving pretargeted",
    "radioimmunotherapy (Bodet-Milin 2015). Rate-constant parameterisation (kel, k12, k21) with",
    "the central volume proportional to body surface area. Serum TF2 in nmol/L. Typical-value",
    "model: the between-subject and residual variances were not reported. The circulating TF2",
    "amount at the time of hapten injection sets the molar-ratio covariate of the companion",
    "IMP288 models.",
    sep = " "
  )
  reference <- paste(
    "Bodet-Milin C, Ferrer L, Rauscher A, Masson D, Rbah-Vidal L, Faivre-Chauvet A, Cerato E,",
    "Rousseau C, Hureaux J, Couturier O, Salaun PY, Goldenberg DM, Sharkey RM, Kraeber-Bodere F,",
    "Barbet J. Pharmacokinetics and Dosimetry Studies for Optimization of Pretargeted",
    "Radioimmunotherapy in CEA-Expressing Advanced Lung Cancer Patients. Front Med (Lausanne).",
    "2015;2:84. doi:10.3389/fmed.2015.00084",
    sep = " "
  )
  vignette <- "BodetMilin_2015_pretargeted_radioimmunotherapy"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Central volume is directly proportional to BSA (Vc = volume per m^2 * BSA; Bodet-Milin",
        "2015 Methods 'Pharmacokinetics' and Table 4 footnote a). BSA formula not stated. Per-patient",
        "BSA is not tabulated; Vc / (volume per m^2) in Table 4 implies 1.49-2.69 m^2.",
        sep = " "
      ),
      source_name = "BSA"
    )
  )

  compartmentData <- list(
    central = list(analyte = "TF2", units = "nmol", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "TF2", units = "nmol", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 8,
    n_studies = 1,
    age_range = "53-80 years (9 treated patients)",
    age_median = "65 years (9 treated patients)",
    sex_female_pct = 22.2,
    disease_state = paste(
      "CEA-expressing metastatic lung cancer (6 small-cell, 3 non-small-cell of 9 treated),",
      "after at least one (NSCLC) or two (SCLC) prior lines of therapy",
      sep = " "
    ),
    dose_range = paste(
      "Two i.v. infusions of TF2 (30-60 min) 7-8 days apart: imaging session S1 44 or 88 nmol/m^2",
      "(7 or 14 mg/m^2) and therapy session S2 240 or 480 nmol/m^2 (37.5 or 75 mg/m^2); each",
      "followed 24 or 48 h later by radiolabelled IMP288",
      sep = " "
    ),
    regions = "France (six centres; NCT01221675, EudraCT 200800603096)",
    notes = paste(
      "Bodet-Milin 2015 Table 3 (demographics of the 9 treated patients; 7 male / 2 female).",
      "Eight patients completed both sessions and contribute the TF2 PK; the two infusions per",
      "patient were fitted simultaneously with one parameter set. Cohorts: I = 44 / 240 nmol/m^2",
      "with a 48-h pretargeting delay; II = 88 / 480 nmol/m^2, 48 h; III = 88 / 480 nmol/m^2, 24 h",
      "(Table 1). Fitted with the authors' in-house population PK software, validated against Monolix.",
      sep = " "
    )
  )

  ini({
    # Bodet-Milin 2015 Table 4, 'Population values / Estimation' row. The 'SD' row beneath
    # it is the estimation uncertainty (Table 5 footnote a wording), not a between-subject SD.
    # Table 4 labels k2,1 = 0.034 and k1,2 = 0.0075. Only k(central->peripheral) = 0.0075 and
    # k(peripheral->central) = 0.034 reproduce the reported alpha / beta half-lives (3.7 / 21.3 h)
    # and the Table 5 molar ratios, so k2,1 is the peripheral-to-central constant.
    lkel <- log(0.182)
    label("Elimination rate constant from the central compartment (1/h)") # Table 4 'kel' Estimation = 0.182 (SD 0.003)
    lk12 <- log(0.0075)
    label("Central-to-peripheral rate constant (1/h)") # Table 4 'k1,2' Estimation = 0.0075 (SD 0.0005)
    lk21 <- log(0.034)
    label("Peripheral-to-central rate constant (1/h)") # Table 4 'k2,1' Estimation = 0.034 (SD 0.002)
    lvc <- log(1.86)
    label("Central volume per unit body surface area (L/m^2)") # Table 4 'Volume/m2' Estimation = 1.86 L/m2 (SD 0.04)

    # Residual error not reported; fixed at zero so the model is a typical-value predictor.
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)") # not reported in Bodet-Milin 2015
  })

  model({
    # Vc = volume/m^2 * BSA (Table 4 footnote a); clearance = Vc * kel.
    vc <- exp(lvc) * BSA
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    cl <- vc * kel

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
