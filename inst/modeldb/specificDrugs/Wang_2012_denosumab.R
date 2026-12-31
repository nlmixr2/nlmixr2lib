Wang_2012_denosumab <- function() {
  description <- paste(
    "One-disposition-compartment population PK model for denosumab after",
    "subcutaneous administration, with parallel first-order (linear) and",
    "Michaelis-Menten (target-mediated) elimination from the central",
    "(blood) compartment (Wang 2012, Figure 3a, Eq. 1-2). A subcutaneous",
    "depot (the paper's muscle compartment m1) feeds the central blood",
    "compartment m2 by first-order absorption ka; the central compartment",
    "is cleared linearly (kel) in parallel with a saturable",
    "Michaelis-Menten route (vmax, km). States hold concentration (nM).",
    "This is the denosumab PK sub-model of an in-silico investigation of",
    "pamidronate and denosumab in multiple-myeloma-induced bone disease;",
    "it was calibrated (deterministic least-squares, patternsearch in",
    "MATLAB) to digitised serum denosumab from a dose-ranging study and",
    "validated against a fixed-dose study, so it carries typical values",
    "only (no IIV, no residual error). The integrated MM-bone quantitative",
    "systems pharmacology model this PK feeds is not packaged here (its",
    "bone-remodelling backbone is inherited from Pivonka et al. 2008 and",
    "the Wang 2011 Supporting Information equations, which are not",
    "machine-readable on disk; see the vignette).",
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
  units <- list(time = "day", dosing = "mg/kg", concentration = "nM")

  # What each ODE state holds, in what units, in what matrix. The states
  # are concentrations (nM), as written in Eq. 1-2.
  compartmentData <- list(
    depot = list(
      analyte = "denosumab",
      units = "nM",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "denosumab",
      units = "nM",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 1L,
    disease_state = paste(
      "Multiple myeloma (calibration). The validation dataset is 255",
      "patients with breast-cancer-related bone metastases. The authors",
      "assume disease state does not materially affect denosumab PK."
    ),
    dose_range = paste(
      "Calibration: single 0.1, 0.3, 1.0 or 3.0 mg/kg denosumab s.c.",
      "Validation: 30, 120 or 180 mg denosumab s.c. every 4 weeks."
    ),
    notes = paste(
      "Serum denosumab digitised (WinDIG 2.5) from Body 2006 (calibration,",
      "0.1-3 mg/kg s.c. in myeloma) and Lipton 2007 (validation, 30-180 mg",
      "s.c. every 4 weeks in breast-cancer bone metastases). Wang 2012",
      "Methods 'Data sources' and 'Pharmacokinetic models', Table 2,",
      "Figure 4a-b."
    )
  )

  ini({
    # ----------------------------------------------------------------
    # Calibrated PK parameters -- Wang 2012 Table 2 (denosumab rows).
    # Deterministic least-squares point estimates (no uncertainty, no
    # IIV, no residual error reported). States are concentrations (nM).
    # ----------------------------------------------------------------
    lka <- log(1.73e-1)
    label("Absorption rate ka, muscle depot -> blood (1/day)") # Wang 2012 Table 2: Ka = 1.73e-1 /day
    lkel <- log(2.02e-2)
    label("Linear elimination rate kel from blood (1/day)") # Wang 2012 Table 2: Ke = 2.02e-2 /day
    lvmax <- log(5.6e-2)
    label("Maximal velocity Vmax of Michaelis-Menten elimination (nM/day)") # Wang 2012 Table 2: Vmax = 5.6e-2 nM/day
    lkm <- log(5e-1)
    label("Half-maximal concentration Km of Michaelis-Menten elimination (nM)") # Wang 2012 Table 2: Km = 5e-1 nM
    lvc <- log(1.06e-1)
    label("Apparent central volume/F, VcF, converting mg/kg dose to blood concentration (L/kg)") # Wang 2012 Table 2: VcF = 1.06e-1 L/kg ('transforms the dosage from mg/kg into mg/l')
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    vmax <- exp(lvmax)
    km <- exp(lkm)
    vc <- exp(lvc)

    # Denosumab molar mass (g/mol); IgG2 monoclonal antibody, ~147 kDa.
    # A physical constant (not fitted) used to turn the mg/kg dose into the
    # nM depot concentration implied by VcF: dose (mg/kg) / VcF (L/kg) gives
    # mg/L, and 1e6 / MWden converts mg/L to nM. Fixed-mg doses (e.g. 120
    # mg) must first be divided by body weight to obtain mg/kg.
    MWden <- 147000
    f(depot) <- (1e6 / MWden) / vc

    # Eq. 1-2 (Wang 2012). m1 = muscle/s.c. depot, m2 = blood; both nM.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - vmax * central / (km + central)

    # Serum denosumab concentration (nM). Multiply by MWden/1000 (= 147)
    # for ng/mL (1 nM of a 147 kDa antibody is 147 ng/mL). Deterministic
    # model: no residual error term.
    Cc <- central
  })
}
