AbarcaVargas_2014_galphimineA_mouse_brain <- function() {
  description <- paste(
    "Preclinical (mouse, ICR albino). Standalone one-compartment oral",
    "pharmacokinetic model fitted directly to galphimine-A concentrations",
    "in mouse brain tissue homogenate following a single 200 mg/kg oral",
    "dose in 5% beta-cyclodextrin, selected by AIC in PKSolver (Abarca",
    "Vargas 2014, Table 6). Brain water content determined by lyophilization",
    "was used to express brain tissue concentrations in ug/mL. Deterministic",
    "typical-value model fitted to mean concentration-time data from",
    "destructive sampling (no between-subject random effects or",
    "residual-error estimate reported). Doses are in mg/kg, apparent volume",
    "in L/kg, apparent clearance in L/min/kg, and brain concentrations in",
    "ug/mL. Companion plasma models from the same paper:",
    "modellib('AbarcaVargas_2014_galphimineA_mouse_plasma_1cmt') and",
    "modellib('AbarcaVargas_2014_galphimineA_mouse_plasma_2cmt').",
    sep = " "
  )
  reference <- paste(
    "Abarca Vargas R, Zamilpa A, Alarcon Aguilar F, Herrera-Ruiz M,",
    "Tortoriello J, Jimenez-Ferrer E. Pharmacokinetic Study in Mice of",
    "Galphimine-A, an Anxiolytic Compound from Galphimia glauca.",
    "Molecules. 2014;19(3):3120-3134.",
    "doi:10.3390/molecules19033120. PMID: 24625685. PMCID: PMC6270976.",
    sep = " "
  )
  vignette <- "AbarcaVargas_2014_galphimineA"
  units <- list(
    time = "min",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "galphimine-A",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "galphimine-A",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (ICR albino)",
    n_subjects = 88L,
    n_studies = 1L,
    weight_range = "30-36 g",
    disease_state = "healthy",
    dose_range = "200 mg/kg single oral dose in 5% beta-cyclodextrin solution",
    regions = "Mexico (Centro de Investigacion Biomedica del Sur, IMSS, Xochitepec, Morelos)",
    notes = paste(
      "88 ICR albino mice (Harlan Mexico, 30-36 g) randomly divided into",
      "11 groups of 8 mice each for destructive blood and brain sampling at",
      "0, 5, 10, 15, 30, 60, 120, 240, 480, 720, and 1440 min (Sections",
      "3.4 and 3.7; Table 4). Mice were perfused with isotonic saline via",
      "cardiac puncture before brain removal; brains were lyophilized and",
      "water mass lost was used to express brain concentration in ug/mL.",
      "Mean brain concentrations were fitted independently in PKSolver as a",
      "one-compartment extravascular model (Section 2.3; Table 6). Sex was",
      "not reported.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters -- Abarca Vargas 2014 Table 6,
    # 'Pharmacokinetic parameters of G-A in brain tissue ICR mice'. Table
    # units (mg/kg)/(ug/mL) = L/kg and (mg/kg)/(ug/mL)/min = L/min/kg.
    lka <- log(0.051); label("Apparent first-order brain uptake rate constant ka (1/min)")      # Table 6: ka = 0.051 1/min
    lcl <- log(0.057); label("Apparent brain tissue clearance CL/F (L/min/kg)")                 # Table 6: CL/F = 0.057 (mg/kg)/(ug/mL)/min
    lvc <- log(68.16); label("Apparent brain tissue volume of distribution V/F (L/kg)")         # Table 6: V/F = 68.16 (mg/kg)/(ug/mL)

    # Deterministic mean-profile fit in PKSolver; no IIV or residual-error
    # variance was reported (Section 3.16). Set to zero to preserve exact
    # typical-value predictions without inventing variability.
    addSd <- fixed(0); label("Additive residual error on brain concentration; not reported (ug/mL)")  # not reported (PKSolver mean-profile fit)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # Dose in mg/kg divided by V/F in L/kg gives mg/L = ug/mL of brain water.
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
