Wang_2012_pamidronate <- function() {
  description <- paste(
    "Two-compartment population PK model for pamidronate after intravenous",
    "administration, parameterised in rate-constant form because the",
    "dependent variable is the amount of drug retained in bone, not a",
    "concentration (Wang 2012, Figure 3b, Eq. 3-4). Drug is dosed into the",
    "central blood compartment (m2), exchanges with a bone compartment (m3)",
    "by inter-compartmental rate constants k12 (blood -> bone) and k21",
    "(bone -> blood), and is eliminated renally from blood (kel). Both",
    "states hold drug mass (mg); the very small k21 reproduces the long",
    "skeletal retention of bisphosphonate. This is the pamidronate PK",
    "sub-model of an in-silico investigation of pamidronate and denosumab",
    "in multiple-myeloma-induced bone disease, simplified by the authors",
    "from the three-compartment model of Cremers 2002. It was calibrated",
    "(deterministic least-squares, patternsearch in MATLAB) to digitised",
    "skeletal retention and carries typical values only (no IIV, no",
    "residual error). The integrated MM-bone quantitative systems",
    "pharmacology model this PK feeds is not packaged here (see the",
    "vignette).",
    sep = " "
  )
  reference <- paste(
    "Wang Y, Pivonka P, Buenzli PR, Smith DW, Dunstan CR.",
    "In silico investigations of the anti-catabolic effects of pamidronate",
    "and denosumab on multiple myeloma-induced bone disease.",
    "PLoS One. 2012;7(9):e44868. doi:10.1371/journal.pone.0044868.",
    sep = " "
  )
  vignette <- "Wang_2012_pamidronate_denosumab"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "mg (amount; Vc not fitted, blood and bone masses)"
  )

  # What each ODE state holds. Both states carry drug mass (mg); no volume
  # of distribution is fitted (the data are skeletal-retention amounts).
  # peripheral1 is the skeletal (bone) compartment.
  compartmentData <- list(
    central = list(
      analyte = "pamidronate",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "pamidronate",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 40L,
    n_studies = 1L,
    disease_state = paste(
      "Breast-cancer-related bone metastases (calibration). The validation",
      "dataset is 22 patients with osteoporosis. The authors assume disease",
      "state does not materially affect pamidronate PK."
    ),
    dose_range = paste(
      "Calibration: single 90 mg pamidronate i.v. Validation: 15 mg",
      "pamidronate i.v. every day for 5 days."
    ),
    notes = paste(
      "Skeletal retention digitised (WinDIG 2.5) from Cremers 2005",
      "(calibration, 90 mg i.v. in breast-cancer bone metastases) and",
      "Cremers 2002 (validation, 15 mg i.v. daily in osteoporosis). The",
      "two-compartment model is a simplification of the Cremers 2002",
      "three-compartment model, assuming pamidronate on the bone surface",
      "and buried in the matrix both act on osteoclasts. Wang 2012 Methods",
      "'Data sources' and 'Pharmacokinetic models', Table 2, Figure 4c-d."
    )
  )

  ini({
    # ----------------------------------------------------------------
    # Calibrated PK parameters -- Wang 2012 Table 2 (pamidronate rows).
    # Deterministic least-squares point estimates (no uncertainty, no
    # IIV, no residual error reported). States are drug masses (mg).
    # Paper's Ke2 / K23 / K32 map to canonical kel / k12 / k21.
    # ----------------------------------------------------------------
    lkel <- log(3.05)
    label("Renal elimination rate from blood; paper's Ke2 (1/day)") # Wang 2012 Table 2: Ke2 = 3.05 /day
    lk12 <- log(4.89)
    label("Rate constant blood -> bone; paper's K23 (1/day)") # Wang 2012 Table 2: K23 = 4.89 /day
    lk21 <- log(2.41e-2)
    label("Rate constant bone -> blood; paper's K32 (1/day)") # Wang 2012 Table 2: K32 = 2.41e-2 /day
  })

  model({
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # Eq. 3-4 (Wang 2012). m2 = blood, m3 = bone; both mg. Dose i.v. into
    # central.
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Observed quantity (Figure 4c-d) is pamidronate retained in bone (mg).
    # blood holds the plasma mass. Deterministic model: no residual error.
    bone <- peripheral1
    Cc <- central
  })
}
